"""The J_ortho ring junction pair, alone in the real SSA engine.

The records come from the real compiler (``_ortho_junction_records``) with the
live group-additivity reference thermo.  The state holds only copies of the one
reactant pair the records were compiled for.
"""

import os
from pathlib import Path

import pytest

from rmgpy.kmc.compiler import EventSetCompiler
from rmgpy.kmc.ssa import SiteIndex, eligible_candidates
from rmgpy.kmc.state import AtomRef, KMCState, Strand, _parse_adjacency

REPO_ROOT = Path(__file__).resolve().parents[3]
DATABASE_PATH = Path(
    os.environ.get("RMG_DATABASE_PATH", str(REPO_ROOT.parent / "RMG-database"))
)
GRID = (600.0, 800.0)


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
