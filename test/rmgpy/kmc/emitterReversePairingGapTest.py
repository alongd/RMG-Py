"""I-357: the emitter's reverse-pairing check misses a short-chain product.

``derive_weights`` and ``check_cycles`` (``rmgpy/kmc/template_emission.py``) test
whether a forward template's transitions are undone only on the template's
stored witnesses (``CHECK_LABELS = ("context", "emitted")``).  Those witnesses
hold the emission's long chains, where every reverse window fits.  No state is
built where a component is only as large as the forward window needs, so a
reverse whose window there is larger than the forward's is never tested.

The minimal case (PP catalog sha256 ea440fbd..., the pp_table runs' catalog):

- forward ``9bf40ccf95c4:18051aac0d0c`` (H_Abstraction, a tertiary interior
  radical takes an H from a CH2) needs 12 heavy atoms on its donor;
- on a pristine 4-period donor of the declared chain type (12 heavy atoms) it
  makes its transitions, and the product radical has 12 heavy atoms;
- the reverses the catalog derives from it, ``b6fe3341ac28:c7562c0ad1a3`` and
  ``:d30f453ede1b``, need 13 heavy atoms on their radical side, so neither
  embeds on that product: nothing undoes the forward there;
- donors of 1-3 periods give no forward transition; on a 5-period donor the
  reverse undoes every one.

The fixture ``fixtures/i357_emitter_gap.json`` is cut from the catalog by
``emitter_gap_fixture.py`` (its provenance block names every source and its
sha256).  It stays cut from the old catalog on purpose: the new catalog
(e109e1f1...) moves these reverse channels into merged records (I-363 phase 3b),
and the whole-PP reverse-pairing check covers it (0 unpaired of 108,930).
The tests use the emitter's own matcher (``_Loaded.matchers``,
``loaded_transitions``) and its own check (``derive_weights``, and
``_inverse_counts``, the bijection count ``check_cycles`` runs).  The fix
(I-363) adds to the catalog each own-reverse template's inverted reverse
(``add_inverted_reverses``), deferring to every loaded template;
``test_each_forward_transition_is_undone_exactly_once`` states the property on
the minimal and the 5-period donor.
"""

import json
from pathlib import Path

import pytest

from rmgpy.kmc import rmg_moves as rm
from rmgpy.kmc import template_emission as te
from rmgpy.kmc import window_matcher as wm
from rmgpy.kmc.melt_engine import participant_embeddings
from rmgpy.molecule import Molecule

HERE = Path(__file__).parent
FIXTURE = HERE / "fixtures" / "i357_emitter_gap.json"
FAMILY = "H_Abstraction"
FORWARD = "18051aac0d0c"
REVERSES = ("c7562c0ad1a3", "d30f453ede1b")
MINIMAL_PERIODS = 4
DONOR_ID0 = 10000          # the donor's atom ids start here; the radical side's at 1
GAP = ("I-357 emitter gap: derive_weights and check_cycles test the reverse pairing only on "
       "the stored long-chain witnesses (CHECK_LABELS = ('context', 'emitted')); they never "
       "build the state where the donor is only as large as the forward window needs (a "
       "4-period chain, 12 heavy atoms), where the paired reverses (13 heavy atoms on their "
       "radical side) cannot embed, so the forward is reported paired")


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _rows(smiles, start):
    """Rows of the molecules of ``smiles`` (explicit H), atom ids from ``start``."""
    rows, nxt = {}, start
    for s in smiles:
        mol = Molecule().from_smiles(s)
        for atom in mol.atoms:
            atom.id = nxt
            nxt += 1
        rows.update(rm.molecule_rows(mol))
    return rows


def _heavy_need(template, p):
    """Heavy atoms participant ``p`` needs on its component: its window's heavy
    atoms plus the heavy neighbours its ports read (``heavy_of`` of
    ~/runs/pk-i356/diag_lost.py)."""
    return sum(1 for a in template.atoms if a.participant == p and a.element != "H") + \
        sum(1 for a in template.atoms if a.participant == p for e in a.exterior if e[1] != "H")


def _radical_participant(template):
    (p,) = {a.participant for a in template.atoms if a.radical}
    return p


def _site(transition, template):
    """The state atoms of a transition's edited template atoms (C, H, C for H_Abstraction)."""
    return frozenset(transition.mapping[k] for edited in template.edited for k in edited)


def _heavy(rows, atoms):
    return sum(1 for a in atoms if rows[a][0] != "H")


def _apply(rows, state, transition):
    after = dict(rows)
    after.update(wm.product_rows(state, transition))
    return after, te.melt_state(after)


@pytest.fixture(scope="module")
def fx():
    return json.loads(FIXTURE.read_text())


@pytest.fixture(scope="module")
def matchers(fx):
    """{key[:12]: matcher} of the fixture's loaded templates, as the emitter loads them."""
    loaded = te._Loaded(fx["payloads"])
    entries = loaded.by[(FAMILY, "forward")]
    return {e["key"][:12]: m for e, m in zip(entries, loaded.matchers(FAMILY, entries))}


@pytest.fixture(scope="module")
def counter():
    """The emitter's independent count (``RmgCounter``) over RMG's H_Abstraction."""
    import rmg_moves_harness as harness
    if not harness.DATABASE.is_dir():
        pytest.skip(f"needs the RMG database at {harness.DATABASE}")
    import rmgpy.data.rmg as rmg_data
    resident = rmg_data.database     # RMGDatabase() replaces the process-global database
    db = rmg_data.RMGDatabase()
    try:
        db.load_kinetics(str(harness.DATABASE / "input" / "kinetics"), reaction_libraries=[],
                         seed_mechanisms=None, kinetics_families=[FAMILY],
                         kinetics_depositories=[])
        yield te.RmgCounter(db.kinetics.families)
    finally:
        rmg_data.database = resident


def _donor(fx, periods):
    (d,) = [d for d in fx["probes"]["donors"] if d["probe"][1] == periods]
    return d


def _firings(fx, matchers, periods):
    """Per forward transition on (radical side, ``periods``-period donor): its site,
    the heavy atoms of the product radical's component, the transitions of the
    paired reverses that undo it (same C, H, C), and the reverses' radical-side
    embeddings on the product radical's component."""
    fwd = matchers[FORWARD]
    revs = {matchers[k].name: matchers[k] for k in REVERSES}
    rows = _rows([fx["probes"]["radical_side"]["smiles"]], 1)
    rows.update(_rows([_donor(fx, periods)["smiles"]], DONOR_ID0))
    state = te.melt_state(rows)
    out = []
    for tr in te.loaded_transitions([fwd], state):
        site = _site(tr, fwd)
        after, check = _apply(rows, state, tr)
        new_radical = [a for a in site if a >= DONOR_ID0 and after[a][0] == "C"]
        (cid,) = {check.components.component_of(a) for a in new_radical}
        undo = [rt for rt in te.loaded_transitions(list(revs.values()), check)
                if _site(rt, revs[rt.template]) == site]
        view = wm._view_for(check)
        embeddings = {k: sum(1 for e in participant_embeddings(
                             view, matchers[k], _radical_participant(matchers[k])) if e.cid == cid)
                      for k in REVERSES}
        out.append({"site": site, "product_heavy": _heavy(after, check.components.atoms(cid)),
                    "undo": len(undo), "embeddings": embeddings})
    return out


def _flags(template) -> list:
    """The refusals a check wrote on a template (``{"status": "refused:..."}`` fields,
    as ``split_partners``)."""
    return sorted(k for k, v in template.items()
                  if isinstance(v, dict) and str(v.get("status", "")).startswith("refused"))


def _template(payloads, key12):
    (t,) = [t for p in payloads for t in p["templates"] if t["key"][:12] == key12]
    return t


# --------------------------------------------------------------------------
# the fixture and the window sizes
# --------------------------------------------------------------------------
def test_fixture_is_the_catalog_cut(fx):
    prov = fx["provenance"]
    assert prov["catalog"]["sha256"] == \
        "ea440fbd659856ac1025892893c8549d031dd9ae23a758400c73764e663f7657"
    assert prov["extraction_script"] == "test/rmgpy/kmc/emitter_gap_fixture.py"
    assert (HERE / "emitter_gap_fixture.py").is_file()
    assert fx["forward"]["key"].startswith(FORWARD)
    # the catalog derives both reverses from the forward
    for k in REVERSES:
        assert fx["catalog_derived"][f"b6fe3341ac28:{k}"]["primary"] == fx["forward"]
    for p in fx["payloads"]:
        for t in p["templates"]:
            assert te.sha256_json(t["executable"]) == t["key"]


def test_window_sizes(fx, matchers):
    """Forward: 9 heavy atoms on the radical side, 12 on the donor.  Each reverse:
    13 on its radical side (the forward's donor, which carries the new radical)."""
    fwd = matchers[FORWARD]
    rp = _radical_participant(fwd)
    assert (_heavy_need(fwd, rp), _heavy_need(fwd, 1 - rp)) == (9, 12)
    for k in REVERSES:
        assert _heavy_need(matchers[k], _radical_participant(matchers[k])) == 13
    donor = _donor(fx, MINIMAL_PERIODS)
    assert donor["heavy_atoms"] == 12
    rows = _rows([donor["smiles"]], 1)
    assert _heavy(rows, rows) == 12


# --------------------------------------------------------------------------
# (a) the gap exists
# --------------------------------------------------------------------------
def test_gap_exists_on_the_minimal_donor(fx, matchers):
    """The forward fires on the 4-period donor; on each product no transition of the
    paired reverses undoes it, and neither embeds its radical side there."""
    firings = _firings(fx, matchers, MINIMAL_PERIODS)
    # two C-H bonds of the one CH2 the window reads (diag_lost.py: 2 per acceptor probe)
    assert len(firings) == 2
    assert len({f["site"] for f in firings}) == 2
    # the engine's index agrees: two donor sites of the forward on this donor
    assert _donor(fx, MINIMAL_PERIODS)["forward_sites_engine"] == {"0": 0, "1": 2}
    for f in firings:
        assert f["product_heavy"] == 12
        assert f["undo"] == 0
        assert f["embeddings"] == {k: 0 for k in REVERSES}


@pytest.mark.parametrize("periods", [1, 2, 3])
def test_shorter_donors_make_no_forward_transition(fx, matchers, periods):
    assert _firings(fx, matchers, periods) == []
    assert _donor(fx, periods)["forward_sites_engine"]["1"] == 0


def test_five_period_donor_gets_its_reverse(fx, matchers):
    firings = _firings(fx, matchers, MINIMAL_PERIODS + 1)
    assert len(firings) == 2
    for f in firings:
        assert f["product_heavy"] == 15
        assert f["undo"] == 1


# --------------------------------------------------------------------------
# (b) the check misses it
# --------------------------------------------------------------------------
def test_emitter_check_reports_the_forward_paired(fx, counter):
    """The emitter's own check, on these templates, finds the forward's partner on
    its stored witness and reports nothing unpaired.  This passing is the defect."""
    assert te.CHECK_LABELS == ("context", "emitted")
    fwd_in = _template(fx["payloads"], FORWARD)
    assert set(fwd_in["maps"]["witnesses"]) <= set(te.CHECK_LABELS)
    # the stored witness's donor is a long chain: 24 heavy atoms, where a 13-atom window fits
    assert fwd_in["maps"]["witnesses"]["emitted"]["r_heavy"] == [24, 15]

    out = te.derive_weights(fx["payloads"], counter=counter)
    fwd = _template(out, FORWARD)
    assert "derived" not in fwd                  # the forward is the primary
    assert _flags(fwd) == []                     # nothing names it unpaired
    assert all(_flags(t) == [] for p in out for t in p["templates"])
    # its partner is derived from it, as in the catalog
    assert _template(out, "d30f453ede1b")["derived"]["primary"] == fx["forward"]

    # check_cycles' bijection count on the same witness: each forward transition
    # undone exactly once
    loaded = te._Loaded(out)
    by_record = {p["record_event_id"]: p for p in out}
    (payload,) = [p for p in out if p["record_event_id"] == fx["forward"]["record"]]
    wit = fwd["maps"]["witnesses"]["emitted"]
    r_rows, p_rows = te.rows_from_json(wit["r"]), te.rows_from_json(wit["p"])
    _sums, inside, state = loaded.total(counter, r_rows, payload, "forward", p_rows, [])
    entries = loaded.by[(FAMILY, "forward")]
    mine = [tr for tr in inside if entries[int(tr.template[1:])]["key"] == fwd["key"]]
    reverse = by_record[payload["reverse_of"]]
    counts = te._inverse_counts(loaded, counter, r_rows, state, mine, reverse, reverse["direction"])
    assert len(counts) >= 1
    assert counts == [1] * len(counts)


# --------------------------------------------------------------------------
# (c) the property the emitted catalog must have (I-363)
# --------------------------------------------------------------------------
@pytest.mark.parametrize("periods", [MINIMAL_PERIODS, MINIMAL_PERIODS + 1])
def test_each_forward_transition_is_undone_exactly_once(fx, matchers, counter, periods):
    """After the emitter's balance stages (``derive_weights``, then
    ``add_inverted_reverses``) each transition of the forward is undone by exactly
    one loaded transition (``_inverse_counts``, every loaded template of the
    family): on the minimal donor by the forward's inverted reverse, which embeds
    wherever the forward fired; on the 5-period donor by the catalog's own reverse,
    to which the inverted reverse defers (1, not 2)."""
    firings = _firings(fx, matchers, periods)
    if len(firings) != 2 or any(f["undo"] != (periods > MINIMAL_PERIODS) for f in firings):
        # the premise (the gap on the minimal donor, none on the longer), not the property
        raise RuntimeError(f"the {periods}-period case does not hold: {firings}")
    out = te.derive_weights(fx["payloads"], counter=counter)
    out, _table = te.add_inverted_reverses(out, counter=counter)
    loaded = te._Loaded(out)
    entries = loaded.by[(FAMILY, "forward")]
    ms = loaded.matchers(FAMILY, entries)
    (fwd,) = [m for e, m in zip(entries, ms)
              if e["key"][:12] == FORWARD and not e.get("inverted_from")]
    rows = _rows([fx["probes"]["radical_side"]["smiles"]], 1)
    rows.update(_rows([_donor(fx, periods)["smiles"]], DONOR_ID0))
    state = te.melt_state(rows)
    trs = te.loaded_transitions([fwd], state)
    assert len(trs) == 2
    assert te._inverse_counts(loaded, counter, rows, state, trs, {"family": FAMILY},
                              "forward") == [1, 1]
    undone_by = {loaded.index[ref].get("inverted_from", {}).get("key", "")[:12] or ref[1][:12]
                 for ref in te._inverse_partners(loaded, counter, rows, state, trs,
                                                 {"family": FAMILY}, "forward")}
    if periods == MINIMAL_PERIODS:
        assert undone_by == {FORWARD}          # the forward's own inverted reverse
    else:
        assert len(undone_by) == 1 and undone_by <= set(REVERSES)
