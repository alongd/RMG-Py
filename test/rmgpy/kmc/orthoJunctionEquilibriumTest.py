"""The J_ortho ring junction pair, alone in the real SSA engine.

The records come from the real compiler (``_ortho_junction_records``) with the
live group-additivity reference thermo.  The state holds only copies of the one
reactant pair the records were compiled for.
"""

import math
import os
from pathlib import Path

import numpy as np
import pytest

from rmgpy.kmc.compiler import EventSetCompiler
from rmgpy.kmc.met import N_A
from rmgpy.kmc.ssa import IsothermalSSA, SiteIndex, eligible_candidates
from rmgpy.kmc.state import AtomRef, KMCState, Strand, _parse_adjacency

REPO_ROOT = Path(__file__).resolve().parents[3]
DATABASE_PATH = Path(
    os.environ.get("RMG_DATABASE_PATH", str(REPO_ROOT.parent / "RMG-database"))
)
GRID = (600.0, 800.0)

pytestmark = pytest.mark.skipif(
    not (DATABASE_PATH / "input" / "thermo").is_dir(),
    reason=f"needs the RMG database at {DATABASE_PATH}",
)


def slow(test_function):
    """Mark a test slow and skip it unless ``RMG_KMC_SLOW=1``."""
    test_function = pytest.mark.slow(test_function)
    return pytest.mark.skipif(
        os.environ.get("RMG_KMC_SLOW") != "1", reason="set RMG_KMC_SLOW=1"
    )(test_function)


@pytest.fixture(scope="module")
def ortho_records():
    """The S7 and S6 captures and their dissociations, from the real compiler."""
    from rmgpy.data.thermo import ThermoDatabase

    database = ThermoDatabase()
    database.load(
        str(DATABASE_PATH / "input" / "thermo"),
        libraries=["primaryThermoLibrary"],
        depository=True,
    )
    compiler = EventSetCompiler(
        None,
        [],
        ["R_Recombination"],
        thermo_database=database,
        temperature_grid=GRID,
        rmgpy_sha="t",
        rmg_database_sha="t",
    )
    records = compiler._ortho_junction_records({})
    assert [r.junction_ops[0]["junction_kind"] for r in records] == [
        "J_ortho_S7",
        "J_ortho_S7",
        "J_ortho_S6",
        "J_ortho_S6",
    ]
    assert [r.orientation == "reversed" for r in records] == [False, True] * 2
    return records


def _strand(name, adjacency):
    """One strand that holds exactly the atom graph of ``adjacency``."""
    graph = _parse_adjacency(adjacency)
    refs = {local: AtomRef(f"{name}-{local}", name, local) for local in graph}
    atom_graph = {
        refs[local].uuid: {
            "element": node["element"],
            "radical": int(node.get("radical", 0)),
            "charge": int(node.get("charge", 0)),
            "lone_pairs": int(node.get("lone_pairs", 0)),
            "implicit_hydrogens": int(node.get("implicit_hydrogens", 0)),
            "edges": {refs[other].uuid: order for other, order in node["edges"].items()},
        }
        for local, node in graph.items()
    }
    formula = {}
    for node in graph.values():
        formula[node["element"]] = formula.get(node["element"], 0) + 1
    radicals = sum(int(node.get("radical", 0)) for node in graph.values())
    return Strand(name, max(8, len(graph) + 1), {}, formula, radicals, refs, atom_graph)


def _pair_state(records, copies):
    """``copies`` free ring radicals A and ``copies`` free benzylic radicals B."""
    ring, benzyl = records[0].reactant_graphs
    return KMCState(
        [_strand(f"a{i}", ring) for i in range(copies)]
        + [_strand(f"b{i}", benzyl) for i in range(copies)]
    )


def _by_kind(records):
    """Map (junction kind, action) to its record."""
    return {
        (r.junction_ops[0]["junction_kind"], r.junction_ops[0]["action"]): r
        for r in records
    }


def test_site_index_cache_keeps_reverse_candidates_of_the_open_capture(ortho_records):
    """A junction re-formed through the other label dissociates through its own reverse.

    S7 capture, S7 dissociation and S6 capture return the atom graph to the one
    the S7 capture made, so the state hash repeats; only the open capture
    differs.  The index must offer the S6 dissociation and not the S7 one.
    """
    kinds = _by_kind(ortho_records)
    state = _pair_state(ortho_records, 1)
    index = SiteIndex(state, ortho_records)
    for key in (
        ("J_ortho_S7", "create"),
        ("J_ortho_S7", "dissociate"),
        ("J_ortho_S6", "create"),
    ):
        candidates = eligible_candidates(state, index, kinds[key])
        assert len(candidates) == 1, key
        index.apply(kinds[key], candidates[0])
    s6_reverse, s7_reverse = (
        eligible_candidates(state, index, kinds[(kind, "dissociate")])
        for kind in ("J_ortho_S6", "J_ortho_S7")
    )
    assert (len(s6_reverse), len(s7_reverse)) == (1, 0)
    index.assert_index_consistency()


def _equilibrium_ratio(records, temperature, copies, events, seed, batches=10):
    """Run the SSA; return N_A*V*<n_P>/<n_A*n_B> over Kc, with its batch-means error.

    The state starts with ``copies`` of A and of B and no junction.  The volume
    sets N_A*V = Kc*copies, so <n_A*n_B> and <n_P> are of one order.  The first
    tenth of the events is burn-in; the rest of the time is split into
    ``batches`` equal windows, and the ratio of the time integrals is taken per
    window.  The error is the standard error of the window ratios.
    """
    i = list(records[0].k_table["T"]).index(temperature)
    kc = records[1].thermo_provenance["equilibrium_constant_table"]["Kc"][i]
    state = _pair_state(records, copies)
    engine = IsothermalSSA(
        state,
        records,
        temperature=temperature,
        volume=kc * copies / N_A,
        rng=np.random.default_rng(seed),
        inventory="R1",
    )
    result = engine.run(max_events=events)
    assert result.total_events == events
    forward_ids = {r.event_id for r in records if r.orientation != "reversed"}
    times, bound = [0.0], [0]
    for event in result.events:
        times.append(event.time)
        bound.append(bound[-1] + (1 if event.event_id in forward_ids else -1))
    assert bound[-1] == len(state.junctions)
    start = times[events // 10]
    width = (times[-1] - start) / batches
    ratios = []
    for b in range(batches):
        low, high = start + b * width, start + (b + 1) * width
        sum_p = sum_ab = 0.0
        for j in range(len(times) - 1):
            dt = min(times[j + 1], high) - max(times[j], low)
            if dt > 0.0:
                sum_p += bound[j] * dt
                sum_ab += (copies - bound[j]) ** 2 * dt
        ratios.append(copies * sum_p / sum_ab)
    mean = float(np.mean(ratios))
    error = float(np.std(ratios, ddof=1) / math.sqrt(batches))
    return mean, error


def _assert_species_kc(records, temperature, copies, events, seed):
    """The measured ratio meets Kc within 4 standard errors and excludes 2*Kc.

    Each labelled capture fires at (k_f,total/2)*n_A*n_B/(N_A*V): S6 and S7
    each match every A-B pair once.  A junction dissociates only through the
    reverse bound to its own capture, at k_r.  At stationarity the two fluxes
    balance, k_f,total*<n_A*n_B>/(N_A*V) = k_r*<n_P>, so
    N_A*V*<n_P>/<n_A*n_B> = k_f,total/k_r.  The species equilibrium needs this
    to be Kc, so each labelled reverse must be k_r = k_f,total/Kc.  A reverse
    balanced against its own half rate, k_r = (k_f,total/2)/Kc, gives 2*Kc.
    """
    mean, error = _equilibrium_ratio(records, temperature, copies, events, seed)
    print(
        f"T={temperature} copies={copies} events={events} seed={seed} "
        f"ratio/Kc={mean:.4f} +- {error:.4f}"
    )
    assert abs(mean - 2.0) > 8.0 * error, (mean, error)
    assert abs(mean - 1.0) < 4.0 * error, (mean, error)


@pytest.mark.parametrize("temperature", GRID)
def test_one_reactant_pair_equilibrates_at_the_species_kc(ortho_records, temperature):
    """One A and one B: N_A*V*<n_P>/<n_A*n_B> from the bound fraction is Kc."""
    _assert_species_kc(ortho_records, temperature, 1, 4000, seed=7 + int(temperature))


@slow
@pytest.mark.parametrize("temperature", GRID)
def test_three_reactant_pairs_equilibrate_at_the_species_kc(ortho_records, temperature):
    """Three A and three B: competing pairs give the same species Kc."""
    _assert_species_kc(ortho_records, temperature, 3, 6000, seed=11 + int(temperature))
