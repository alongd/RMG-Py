"""I-363: the inverted reverse of an own-reverse template and its weight.

``add_inverted_reverses`` (``rmgpy/kmc/template_emission.py``) adds to the catalog,
for every loaded template of an own-reverse family, its executable inverted
(``invert_template``): bond orders before <-> after, each edited atom's
attributes <-> its final ones, the participants re-split on the product side.
Its window is the forward's own window on its product, so it embeds wherever
the forward fired (a chain end, a short donor: I-357, I-361); it defers to every
loaded template of its family and direction, so it fires only where none of
them makes the same transition.  Its weight follows the forward by detailed
balance on the forward's stored witness: a primary forward by the ``derived``
rule (Kc from the forward's own thermo), a derived forward by the same-side
copy rule (a counts-scaled copy of its primary's table).

The fixtures are those of ``emitterReversePairingGapTest.py`` (I-357, forward
``18051aac0d0c`` primary, its partners ``c7562c0ad1a3`` and ``d30f453ede1b``
derived) and ``emitterChainEndGapTest.py`` (I-361, forward ``837b751137c8``
derived from ``704f98848600``).
"""

import copy
import json
import math
from pathlib import Path

import pytest

from emitterChainEndGapTest import FORWARD as CHAIN_END_FORWARD
from emitterChainEndGapTest import LONG_CHAIN, _with_witness
from rmgpy.kmc import emit
from rmgpy.kmc import template_emission as te
from rmgpy.kmc import window_matcher as wm

HERE = Path(__file__).parent
I357 = HERE / "fixtures" / "i357_emitter_gap.json"
I362 = HERE / "fixtures" / "i362_chain_end_gap.json"
FAMILIES = ("H_Abstraction", "intra_H_migration")
I357_PRIMARY = "18051aac0d0c"
# their reverse record (1d888f8e7224) is not in the I-357 cut
I357_NO_REVERSE_RECORD = ("c7562c0ad1a3", "d30f453ede1b")
# detailed balance is checked to the cycle check's own tolerance
RTOL = te.CYCLE_RTOL
OFF_GRID = (312.5, 487.25, 641.9, 777.7, 993.1)


@pytest.fixture(scope="module")
def counter():
    """The emitter's independent count (``RmgCounter``) over RMG's two own-reverse
    families of the fixtures."""
    import rmg_moves_harness as harness
    if not harness.DATABASE.is_dir():
        pytest.skip(f"needs the RMG database at {harness.DATABASE}")
    import rmgpy.data.rmg as rmg_data
    resident = rmg_data.database     # RMGDatabase() replaces the process-global database
    db = rmg_data.RMGDatabase()
    try:
        db.load_kinetics(str(harness.DATABASE / "input" / "kinetics"), reaction_libraries=[],
                         seed_mechanisms=None, kinetics_families=list(FAMILIES),
                         kinetics_depositories=[])
        yield te.RmgCounter(db.kinetics.families)
    finally:
        rmg_data.database = resident


def _i362_payloads():
    """The chain-end payloads with the forward's long-chain witness and its catalog
    derivation (the fixture's primaries carry no thermo)."""
    fx = json.loads(I362.read_text())
    payloads = _with_witness(fx, LONG_CHAIN)
    fwd = [t for p in payloads for t in p["templates"] if t["key"][:12] == CHAIN_END_FORWARD[1]]
    src = [t for p in fx["payloads"] for t in p["templates"]
           if t["key"][:12] == CHAIN_END_FORWARD[1]]
    fwd[0]["derived"] = copy.deepcopy(src[0]["derived"])
    return payloads


@pytest.fixture(scope="module")
def i357(counter):
    payloads = json.loads(I357.read_text())["payloads"]
    out = te.derive_weights(payloads, counter=counter)
    return out, te.add_inverted_reverses(out, counter=counter)


@pytest.fixture(scope="module")
def i362(counter):
    out = te.derive_weights(_i362_payloads(), counter=counter)
    return out, te.add_inverted_reverses(out, counter=counter)


def _originals(payloads):
    return [(p, t) for p in payloads for t in p["templates"]
            if t.get("status") == "emitted" and not t.get("inverted_from")]


def _emitted(payloads):
    return [(p, t) for p in payloads for t in p["templates"] if t.get("status") == "emitted"]


def _inverse_of(payloads, key12):
    found = [(p, t) for p in payloads for t in p["templates"]
             if (t.get("inverted_from") or {}).get("key", "")[:12] == key12]
    assert len(found) == 1, f"inverted reverses of {key12}: {len(found)}"
    return found[0]


def _template(payloads, record, key):
    (t,) = [t for p in payloads if p["record_event_id"] == record for t in p["templates"]
            if t["key"] == key and t.get("status") == "emitted"]
    return t


def _primary(payloads, t):
    d = t.get("derived")
    return None if d is None else _template(payloads, d["primary"]["record"], d["primary"]["key"])


def _species_count(counter, template, rows, target_rows):
    """Transitions of ``template`` alone on ``rows`` whose products are the species of
    ``target_rows`` (an independent count: whole-state species, not the channel keys)."""
    m = te.matcher_from_payload(template, 0.0, weight=1.0, name="X")
    state = te.melt_state(rows)
    want = counter.species_of_rows(target_rows)
    n = 0
    for tr in te.loaded_transitions([m], state):
        after = dict(rows)
        after.update(wm.product_rows(state, tr))
        n += counter.species_of_rows(after) == want
    return n


def _temperatures(t):
    grid = [float(x) for x in t["weight"]["T"]]
    mids = [(a + b) / 2.0 for a, b in zip(grid, grid[1:])]
    return sorted(set(grid + mids + list(OFF_GRID)))


# --------------------------------------------------------------------------
# the construction
# --------------------------------------------------------------------------
@pytest.mark.parametrize("fixture", [I357, I362])
def test_inversion_is_an_involution(fixture):
    """Inverting twice gives the template back (its canonical executable and key);
    the inverted template edits the same atoms and keeps every port's exterior."""
    for p in json.loads(fixture.read_text())["payloads"]:
        for t in p["templates"]:
            # the canonical order is cut_template's: a catalog executable is its own
            assert te.canonical_executable(t["executable"]) == t["executable"]
            inv = te.invert_template(t, record=p["record_event_id"])
            back = te.invert_template(inv)
            assert back["executable"] == t["executable"] and back["key"] == t["key"]
            assert back["key"] == te.sha256_json(back["executable"])
            assert inv["key"] == te.sha256_json(inv["executable"]) != t["key"]
            assert inv["inverted_from"] == {"record": p["record_event_id"], "key": t["key"]}
            ports = sorted(json.dumps(a["exterior"]) for a in t["executable"]["atoms"]
                           if a["kind"] == "port")
            assert sorted(json.dumps(a["exterior"]) for a in inv["executable"]["atoms"]
                          if a["kind"] == "port") == ports
            assert inv["executable"]["participants"] == t["executable"]["participants"]


def test_own_reverse_families_are_read_from_the_record_directions():
    """Both records of an I-357 and an I-361 pair run ``forward`` (own-reverse); the
    R_Recombination rows of the assembly fixture run one record of each pair
    ``reverse``, so nothing is inverted there (and no counter is read)."""
    assert te.own_reverse_families(json.loads(I357.read_text())["payloads"]) == \
        {"H_Abstraction"}
    assert te.own_reverse_families(_i362_payloads()) == {"intra_H_migration"}
    rows = [json.loads(line) for line in
            (HERE / "fixtures" / "i155_rows_dp8.jsonl").read_text().splitlines()]
    payloads = [r["payload"] for r in rows if r.get("payload")]
    assert {p.get("family") for p in payloads} - {None} == {"R_Recombination"}
    assert te.own_reverse_families(payloads) == set()
    out, table = te.add_inverted_reverses(payloads, counter=None)
    assert out == payloads and table["templates"] == 0 and not table["refused"]


def test_every_template_gets_one_inverted_reverse_or_a_named_refusal(i357, i362):
    """Each loaded template of the own-reverse families has exactly one inverted
    reverse, or its refusal is written on it and counted, never dropped.  Each
    inverted reverse defers to every loaded original of its family and direction,
    lives in the forward's reverse record, and is marked ``inverted_from``."""
    for before, (out, table) in (i357, i362):
        originals = _originals(before)
        refused = {(r["record"], r["key"]) for r in table["refused"]}
        identical = {(r["record"], r["key"]): r["inverse"] for r in table["identical"]}
        assert table["templates"] + len(identical) + len(refused) == len(originals)
        loaded_keys = {t["key"] for _p, t in originals}
        assert all(k in loaded_keys for k in identical.values())
        for p, t in _originals(out):
            ref = (p["record_event_id"], t["key"])
            mark = t.get("inverted_reverse")
            if ref in refused:
                assert mark["status"] == te.INVERTED_REFUSAL and mark["reason"]
                continue
            if ref in identical:     # a loaded template is its inverted executable
                assert mark is None
                continue
            assert mark is None
            q, inv = _inverse_of(out, t["key"][:12])
            assert q["record_event_id"] == p["reverse_of"]
            assert inv["status"] == "emitted" and inv["inverted_from"]["record"] == ref[0]
            family = t.get("family") or p["family"]
            assert sorted((d["record"], d["key"]) for d in inv["defers_to"]) == sorted(
                (pp["record_event_id"], tt["key"]) for pp, tt in originals
                if (tt.get("family") or pp["family"]) == family
                and tt["direction"] == t["direction"])
        assert table["templates"] == sum(1 for _p, t in _emitted(out) if t.get("inverted_from"))


def test_refusal_is_named_and_gated(i357):
    """The I-357 cut keeps no witness for ``f5dbdd90e0b2`` (its inverted reverse
    cannot be weighed) and not the reverse record of ``c7562c0ad1a3`` and
    ``d30f453ede1b`` (nothing to load theirs in): each forward carries
    ``refused:inverted_reverse``, the table lists it, and the emitter's gate names it."""
    after, table = i357[1]
    rows = [r for r in table["refused"] if r["key"][:12] == "f5dbdd90e0b2"]
    assert len(rows) == 1 and "witness" in rows[0]["reason"]
    for key12 in I357_NO_REVERSE_RECORD:
        (row,) = [r for r in table["refused"] if r["key"][:12] == key12]
        assert "no loaded reverse record" in row["reason"]
        (t,) = [t for p in after for t in p["templates"] if t["key"][:12] == key12]
        assert t["inverted_reverse"]["status"] == te.INVERTED_REFUSAL
    assert len(table["refused"]) == 3
    gates = te.inverted_gates(table)
    assert any("f5dbdd90e0b2" in g and te.INVERTED_REFUSAL in g for g in gates)
    assert len(gates) == len(table["refused"])


# --------------------------------------------------------------------------
# (b) detailed balance of the derived pairs
# --------------------------------------------------------------------------
def _balance(counter, out, fwd_key12):
    """(forward, inverted, temperatures, k_fwd / k_rev / expected - 1 per T): k on the
    forward's stored witness, ``N * w(T)`` with ``N`` counted independently."""
    (p, fwd), = [(p, t) for p, t in _originals(out) if t["key"][:12] == fwd_key12]
    _q, inv = _inverse_of(out, fwd_key12)
    lab = next(lab for lab in ("emitted", "context")
               if lab in ((fwd.get("maps") or {}).get("witnesses") or {}))
    wit = fwd["maps"]["witnesses"][lab]
    r_rows, p_rows = te.rows_from_json(wit["r"]), te.rows_from_json(wit["p"])
    n_f = _species_count(counter, fwd, r_rows, p_rows)
    n_i = _species_count(counter, inv, p_rows, r_rows)
    assert n_f >= 1 and n_i >= 1
    temps = _temperatures(fwd)
    d = fwd.get("derived")
    errors = []
    for T in temps:
        k_f = n_f * te.weight_at(fwd, T, _primary(out, fwd))
        k_r = n_i * te.weight_at(inv, T, _primary(out, inv))
        if d is None:       # a primary forward: its own Kc
            th = fwd["thermo"]
            want = th["ssa_ratio"] * te.kc_at(th["form"], T)
        else:               # a derived forward runs its primary's reverse
            want = 1.0 / (d["ssa_ratio"] * te.kc_at(d["thermo"], T))
        errors.append(abs(k_f / k_r / want - 1.0))
    return fwd, inv, temps, errors


def test_detailed_balance_of_a_primary_forward_and_its_inverse(counter, i357):
    """``18051aac0d0c`` is primary: its inverse carries the ``derived`` rule from it
    (its own thermo), and ``k_fwd / k_rev = ssa_ratio * Kc(T)`` on its witness at the
    grid, the grid midpoints and off the grid, to ``CYCLE_RTOL``."""
    out, _table = i357[1]
    fwd, inv, temps, errors = _balance(counter, out, I357_PRIMARY)
    assert "derived" not in fwd
    assert inv["derived"]["primary"]["key"] == fwd["key"] and "counts_ratio" in inv["derived"]
    assert any(T not in set(float(x) for x in fwd["weight"]["T"]) for T in temps)
    assert max(errors) <= RTOL, errors


def test_detailed_balance_of_a_derived_forward_and_its_inverse(counter, i362):
    """The I-361 forward ``837b751137c8`` is derived (from ``704f98848600``): its
    inverse is a same-side copy of the primary (``scale`` on the primary's table, no
    Kc), and ``k_fwd / k_rev = 1 / (ssa_ratio * Kc_primary(T))`` on the forward's
    witness at the grid, the grid midpoints and off the grid, to ``CYCLE_RTOL``."""
    out, _table = i362[1]
    fwd, inv, temps, errors = _balance(counter, out, CHAIN_END_FORWARD[1])
    assert fwd["derived"]["primary"]["key"][:12] == "704f98848600"
    assert inv["derived"]["primary"] == fwd["derived"]["primary"]
    assert "scale" in inv["derived"] and "thermo" not in inv["derived"]
    assert any(T not in set(float(x) for x in fwd["weight"]["T"]) for T in temps)
    assert max(errors) <= RTOL, errors


def _stored_kc(payloads, counter):
    """``Kc`` of each stored ``emitted`` witness reaction from its pair's stored
    thermo form and ssa ratio (the derivation's own, not independent thermo: the
    cut keeps no thermo database), in ``check_cycles``' convention."""
    forms = {}
    for p in payloads:
        for t in p["templates"]:
            wit = ((t.get("maps") or {}).get("witnesses") or {}).get("emitted")
            if wit is None:
                continue
            r, q = te.rows_from_json(wit["r"]), te.rows_from_json(wit["p"])
            f = te.ssa_of_rows(r, counter) / te.ssa_of_rows(q, counter)
            key = (te.rm._signature(r), te.rm._signature(q))
            if t.get("thermo"):
                th = t["thermo"]
                forms[key] = lambda T, th=th, f=f: th["ssa_ratio"] / f * te.kc_at(th["form"], T)
            elif "thermo" in (t.get("derived") or {}):
                d = t["derived"]
                forms[key] = lambda T, d=d, f=f: 1.0 / (f * d["ssa_ratio"] *
                                                         te.kc_at(d["thermo"], T))

    def kc(r, q, temps):
        form = forms[(te.rm._signature(dict(r)), te.rm._signature(dict(q)))]
        return [form(T) for T in temps]
    return kc


def _cycle_rows(payloads, counter):
    x = copy.deepcopy(payloads)
    for p in x:                  # the catalog strips "base": the first template is
        for k, t in enumerate(p["templates"]):
            t.setdefault("base", k == 0)
    _out, table = te.check_cycles(x, counter=counter, kc=_stored_kc(x, counter), complete=False)
    return [{k: r[k] for k in ("forward", "reverse", "status", "rows", "bijection_failures",
                               "max_grid_error", "max_offgrid_error", "temperatures")}
            for r in table]


@pytest.mark.parametrize("name", ["i357", "i362"])
def test_the_cycle_check_is_unchanged(counter, i357, i362, name):
    """``check_cycles``, unchanged, on the catalog with the inverted reverses: every
    pair's row (status, rows, bijection failures, grid and off-grid error) is the
    row without them; the I-361 pair balances to ``CYCLE_RTOL`` on and off the grid.
    (The I-357 cut drops the templates' ``counts``, so its stored derivation of
    ``d30f453ede1b`` misses by a factor of 2 with or without the inverses.)"""
    before, (after, _table) = {"i357": i357, "i362": i362}[name]
    rows, rows0 = _cycle_rows(after, counter), _cycle_rows(before, counter)
    # the random off-grid temperatures are seeded by the records' content, which the
    # inverted reverses change: the errors agree to CYCLE_RTOL, the rest exactly
    errors = ("max_grid_error", "max_offgrid_error")
    assert [{k: v for k, v in r.items() if k not in errors} for r in rows] == \
        [{k: v for k, v in r.items() if k not in errors} for r in rows0]
    for r, r0 in zip(rows, rows0):
        assert all(abs(r[k] - r0[k]) <= RTOL for k in errors), (r, r0)
    if name == "i362":
        (row,) = [r for r in rows if r["rows"]]
        assert row["status"] == "ok" and row["bijection_failures"] == 0
        # check_cycles names a pair's records by sorted id (forward < reverse), so the
        # record holding the I-361 forward is whichever of the two holds its key
        ((rec, key),) = [(p["record_event_id"], t["key"]) for p in after
                         if p["record_event_id"] in (row["forward"], row["reverse"])
                         for t in p["templates"] if t["key"][:12] == CHAIN_END_FORWARD[1]]
        assert row["temperatures"] > len(_template(after, rec, key)["weight"]["T"])
        assert max(row["max_grid_error"], row["max_offgrid_error"]) <= RTOL


# --------------------------------------------------------------------------
# the catalog and the runtime
# --------------------------------------------------------------------------
def test_marker_and_weight_survive_the_catalog(i357):
    """The stripped catalog keeps the mark (``inverted_from``) and loads the inverted
    reverse at the runtime path (``loaded_templates``) with its deferrals."""
    out, table = i357[1]
    stripped = emit.stripped_payloads(out)
    marked = [t for p in stripped for t in p["templates"] if t.get("inverted_from")]
    assert len(marked) == table["templates"] >= 1
    loaded = te.loaded_templates(stripped, 650.0)
    assert len(loaded) == sum(len(p["templates"]) for p in stripped)
    by_key = {m.name.split(":")[1]: m for m in loaded}
    for t in marked:
        m = by_key[t["key"][:12]]
        assert len(m.defers) == len(t["defers_to"]) and math.isfinite(m.weight) and m.weight > 0
