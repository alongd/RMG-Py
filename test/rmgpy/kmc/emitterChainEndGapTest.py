"""I-362: the PP 1,4-H shift whose acceptor sits 3 bonds from a chain end has no undo.

The forward ``5c83217ce6ad:837b751137c8`` (intra_H_migration) is paired, in the PP
catalog (sha256 e109e1f1...), with the reverse ``a88de8b544a0:704f98848600``
(the forward's ``derived.primary``).  The reverse reads one backbone atom further
toward the chain end than the forward (I-361, REPORT.md item 2): past the closed
CH at backbone 1, its port t1 must be a CH2 with 2 heavy neighbours.  When the
forward's acceptor sits 3 bonds from a CH3-CH(CH3)- end, t1 lands on the terminal
CH3 (1 heavy neighbour), so the reverse has no embedding on the product and
nothing undoes the forward.  With one backbone atom more (acceptor 4 bonds from a
-CH2-CH3 end) the reverse undoes each transition.

``derive_weights`` and ``check_cycles`` test the pairing only on the stored
``context``/``emitted`` witnesses (long chains), so the gap is never seen.  The
fix (I-363) adds to the catalog each own-reverse template's inverted reverse
(``add_inverted_reverses``), deferring to every loaded template;
``test_each_forward_transition_is_undone_exactly_once`` states the property 3
and 4 bonds from the chain end and on the long chain.

The fixture ``fixtures/i362_chain_end_gap.json`` holds the four catalog records the
pair links to, found by template key (record ids are not stable across
emissions; ``reverse_of`` and ``derived`` links, closed), verbatim except the
catalog's inverted reverses: they are named in its provenance (``left_out``),
and ``test_left_out_inverses_are_the_emitters_construction`` checks that they
are exactly the emitter's inverses of the fixture's templates.  Its provenance
names the catalog and its sha256.  The catalog keeps no witnesses, so
the states here are built from SMILES.  The helpers, the undo rule and the flag
reader are those of ``emitterReversePairingGapTest.py``.
"""

import copy
import hashlib
import json
from pathlib import Path

import pytest

from emitterReversePairingGapTest import (_apply, _flags, _heavy, _radical_participant, _rows,
                                          _site, _template)
from rmgpy.kmc import template_emission as te
from rmgpy.kmc import window_matcher as wm
from rmgpy.kmc.melt_engine import participant_embeddings

HERE = Path(__file__).parent
FIXTURE = HERE / "fixtures" / "i362_chain_end_gap.json"
FIXTURE_SHA256 = "f781582268e4e5bf3a4d380f557d2a158805799e08ad47e2e4546092fb38c0c6"
FAMILY = "intra_H_migration"
FORWARD = ("5c83217ce6ad", "837b751137c8")
REVERSE = ("a88de8b544a0", "704f98848600")
ACCEPTOR = 13              # atom id of the radical C in the SMILES below (ids from 1)
# acceptor 3 bonds from the CH3-CH(CH3)- end (terminal CH3 = atom 18); 18 heavy atoms
THREE_BOND = "CCCC(C)CC(C)CC(C)C[C](C)CC(C)C"
# one backbone atom more: acceptor 4 bonds from a -CH2-CH3 end (atom 19); 19 heavy atoms
FOUR_BOND = "CCCC(C)CC(C)CC(C)C[C](C)CC(C)CC"
# a long-chain witness: two periods more past the acceptor (7 bonds from that end)
LONG_CHAIN = "CCCC(C)CC(C)CC(C)C[C](C)CC(C)CC(C)CC(C)C"
GAP = ("I-361 chain-end window gap: the 1,4-H shift 5c83217ce6ad:837b751137c8 with its acceptor "
       "3 bonds from a CH3-CH(CH3)- chain end makes 2 transitions that no loaded template undoes: "
       "its paired reverse a88de8b544a0:704f98848600 reads one backbone atom further toward the "
       "end (port t1 needs 2 heavy neighbours and lands on the terminal CH3).  derive_weights "
       "tests the pairing only on the stored long-chain witnesses (CHECK_LABELS = ('context', "
       "'emitted')), never at a chain end, so the forward is reported paired")


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _bonds(rows, a, b):
    """Heavy-atom bonds on the shortest path from atom ``a`` to atom ``b``."""
    dist, todo = {a: 0}, [a]
    while todo:
        u = todo.pop(0)
        for v, _order in rows[u][5]:
            if v not in dist and rows[v][0] != "H":
                dist[v] = dist[u] + 1
                todo.append(v)
    return dist[b]


def _heavy_neighbours(rows, a):
    return sum(1 for v, _o in rows[a][5] if rows[v][0] != "H")


def _matcher(loaded, key12):
    entries = loaded.by[(FAMILY, "forward")]
    (m,) = [m for e, m in zip(entries, loaded.matchers(FAMILY, entries)) if e["key"][:12] == key12]
    return m


def _firings(loaded, smiles):
    """Per forward transition on the molecule of ``smiles``: its site, the heavy atoms
    of the product, the transitions of the paired reverse that undo it (same edited
    atoms: the rule of ``emitterReversePairingGapTest._firings``), the reverse's
    embeddings on the product, and the emitter's own bijection count
    (``_inverse_counts``, which ``check_cycles`` runs, over every loaded template of
    the family)."""
    fwd, rev = _matcher(loaded, FORWARD[1]), _matcher(loaded, REVERSE[1])
    rows = _rows([smiles], 1)
    state = te.melt_state(rows)
    trs = te.loaded_transitions([fwd], state)
    # _inverse_counts reads only the family of the reverse record (an own-reverse family)
    counts = te._inverse_counts(loaded, None, rows, state, trs, {"family": FAMILY}, "forward")
    out = []
    for tr, count in zip(trs, counts):
        site = _site(tr, fwd)
        after, check = _apply(rows, state, tr)
        undo = [rt for rt in te.loaded_transitions([rev], check) if _site(rt, rev) == site]
        embeddings = sum(1 for _e in participant_embeddings(wm._view_for(check), rev,
                                                            _radical_participant(rev)))
        out.append({"site": site, "product_heavy": _heavy(after, after), "undo": len(undo),
                    "embeddings": embeddings, "inverse_count": count})
    return rows, out


def _with_witness(fx, smiles):
    """The payloads ``derive_weights`` reads for the forward before the catalog
    stripped them: the forward without the ``derived`` block ``derive_weights``
    wrote, carrying an ``emitted`` witness (the reactant ``smiles`` and the product
    of the forward's first transition on it) with an ``ok`` locality row; each
    record's ``direction``, which the catalog drops, is ``forward`` (an own-reverse
    family, ``template_emission.record_direction``; the fixture of
    ``emitterReversePairingGapTest.py`` sets it alike)."""
    payloads = copy.deepcopy(fx["payloads"])
    for p in payloads:
        if "direction" in p:
            raise RuntimeError(f"the catalog kept a record direction: {p['direction']}")
        p["direction"] = "forward"
    fwd = _template(payloads, FORWARD[1])
    fwd.pop("derived")
    rows = _rows([smiles], 1)
    state = te.melt_state(rows)
    trs = te.loaded_transitions([_matcher(te._Loaded(payloads), FORWARD[1])], state)
    if not trs:
        raise RuntimeError(f"the forward makes no transition on the witness {smiles}")
    after, _check = _apply(rows, state, trs[0])
    fwd["maps"] = {"witnesses": {"emitted": {"r": te.rows_json(rows), "p": te.rows_json(after)}}}
    fwd["locality"] = {"rows": [{"label": "emitted", "status": "ok"}]}
    return payloads


def _partners_on_witness(payloads, counter):
    """(record[:12], key[:12]) of the templates the emitter's own partner search finds
    on the forward's stored witness, called as ``derive_weights`` calls it."""
    loaded = te._Loaded(payloads)
    by_record = {p["record_event_id"]: p for p in payloads}
    (payload,) = [p for p in payloads if p["record_event_id"][4:16] == FORWARD[0]]
    fwd = _template(payloads, FORWARD[1])
    wit = fwd["maps"]["witnesses"]["emitted"]
    r_rows, p_rows = te.rows_from_json(wit["r"]), te.rows_from_json(wit["p"])
    _s, inside, state = loaded.total(counter, r_rows, payload, fwd["direction"], p_rows, [])
    entries = loaded.by[(FAMILY, fwd["direction"])]
    mine = [tr for tr in inside if entries[int(tr.template[1:])] is fwd]
    if not mine:
        raise RuntimeError("the forward makes no counted transition on its witness")
    reverse = te._reverse_side(payload, fwd, by_record)
    found = te._inverse_partners(loaded, counter, r_rows, state, mine, reverse,
                                 reverse["direction"])
    return {(r[4:16], k[:12]) for r, k in found}


@pytest.fixture(scope="module")
def fx():
    return json.loads(FIXTURE.read_text())


@pytest.fixture(scope="module")
def loaded(fx):
    return te._Loaded(fx["payloads"])


@pytest.fixture(scope="module")
def counter():
    """The emitter's independent count (``RmgCounter``) over RMG's intra_H_migration."""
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


# --------------------------------------------------------------------------
# the fixture
# --------------------------------------------------------------------------
def test_fixture_is_the_cleared_catalog_cut(fx, loaded):
    assert hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == FIXTURE_SHA256
    assert fx["provenance"]["catalog"]["sha256"] == \
        "e109e1f15ff773c7feb2cfd3ae7ce3841762329e88e9a1143ebb09b4f0277294"
    assert sorted(p["record_event_id"][4:16] for p in fx["payloads"]) == \
        ["5c83217ce6ad", "6f8c8530e43f", "829c09fa8539", "a88de8b544a0"]
    for p in fx["payloads"]:
        for t in p["templates"]:
            assert te.sha256_json(t["executable"]) == t["key"]
    assert sorted(e["key"][:12] for e in loaded.by[(FAMILY, "forward")]) == \
        ["704f98848600", "74dfa6e08727", "83360e62d182", "837b751137c8", "ae55a03a97a3",
         "e34cd8d621f9"]
    # the catalog pairs the forward with the reverse: it is derived from it
    primary = _template(fx["payloads"], FORWARD[1])["derived"]["primary"]
    assert (primary["record"][4:16], primary["key"][:12]) == REVERSE


def test_left_out_inverses_are_the_emitters_construction(fx):
    """The cut leaves out the catalog's inverted reverses (a small cut cannot load
    them: each defers to every loaded template of its family) and names them in its
    provenance.  They are exactly the emitter's own construction
    (``te.invert_template``) of the fixture's templates, less the inverses that are
    templates of the fixture already (``identical``): same keys, each marked with the
    record and key it inverts."""
    left_out = {x["key"]: x["inverted_from"] for x in fx["provenance"]["left_out"]}
    assert sorted(k[:12] for k in left_out) == ["756ba06b1e03", "9d3f72569e5a"]
    loaded = {t["key"] for p in fx["payloads"] for t in p["templates"]}
    built = {}
    for p in fx["payloads"]:
        for t in p["templates"]:
            assert not t.get("inverted_from")
            inv = te.invert_template(dict(t, family=t.get("family") or p["family"]),
                                     record=p["record_event_id"])
            if inv["key"] not in loaded:
                built[inv["key"]] = inv["inverted_from"]
    assert built == left_out


# --------------------------------------------------------------------------
# (a) the gap exists
# --------------------------------------------------------------------------
def test_gap_exists_three_bonds_from_the_chain_end(loaded):
    """On the 18-atom radical the forward makes 2 transitions; on each product the
    paired reverse has no embedding, and no loaded template undoes it."""
    rows, firings = _firings(loaded, THREE_BOND)
    assert _heavy(rows, rows) == 18
    assert rows[ACCEPTOR][3] == 1 and _heavy_neighbours(rows, 18) == 1    # radical; end CH3
    assert _bonds(rows, ACCEPTOR, 18) == 3
    assert len(firings) == 2
    assert len({f["site"] for f in firings}) == 2
    for f in firings:
        assert ACCEPTOR in f["site"]
        assert f["product_heavy"] == 18
        assert f["undo"] == 0
        assert f["embeddings"] == 0
        assert f["inverse_count"] == 0


# --------------------------------------------------------------------------
# (b) the boundary
# --------------------------------------------------------------------------
def test_four_bonds_from_the_chain_end_gets_its_reverse(loaded):
    """One backbone atom more: the reverse undoes each of the forward's 2 transitions,
    and the emitter's bijection count is 1 for each."""
    rows, firings = _firings(loaded, FOUR_BOND)
    assert _heavy(rows, rows) == 19
    assert rows[ACCEPTOR][3] == 1 and _heavy_neighbours(rows, 19) == 1
    assert _bonds(rows, ACCEPTOR, 19) == 4
    assert len(firings) == 2
    assert len({f["site"] for f in firings}) == 2
    for f in firings:
        assert ACCEPTOR in f["site"]
        assert f["product_heavy"] == 19
        assert f["undo"] == 1
        assert f["embeddings"] >= 1
        assert f["inverse_count"] == 1


# --------------------------------------------------------------------------
# the check, on a long-chain witness
# --------------------------------------------------------------------------
def test_emitter_check_pairs_the_forward_on_a_long_chain_witness(fx, counter):
    """On a long-chain witness the emitter's partner search finds the paired reverse,
    and ``derive_weights`` writes no refusal anywhere.  This passing is the defect."""
    # an own-reverse family: every record runs "forward" (what _with_witness sets)
    assert te.record_direction({}, counter.family(FAMILY)) == "forward"
    payloads = _with_witness(fx, LONG_CHAIN)
    assert _partners_on_witness(payloads, counter) == {REVERSE}
    out = te.derive_weights(payloads, counter=counter)
    assert _flags(_template(out, FORWARD[1])) == []
    assert all(_flags(t) == [] for p in out for t in p["templates"])


# --------------------------------------------------------------------------
# (c) the property the emitted catalog must have (I-363)
# --------------------------------------------------------------------------
@pytest.mark.parametrize("smiles, by", [(THREE_BOND, "inverted"), (FOUR_BOND, REVERSE[1]),
                                        (LONG_CHAIN, REVERSE[1])])
def test_each_forward_transition_is_undone_exactly_once(fx, loaded, counter, smiles, by):
    """After the emitter's balance stages (``derive_weights``, then
    ``add_inverted_reverses``) each transition of the forward is undone by exactly
    one loaded transition (``_inverse_counts``, every loaded template of the
    family): 3 bonds from the chain end by the forward's inverted reverse, which
    embeds wherever the forward fired; 4 bonds from it and on the long chain by the
    paired reverse, to which the inverted reverse defers (1, not 2).  The payloads
    are ``_with_witness``'s with the forward's catalog derivation kept (the
    fixture's primaries carry no thermo, so ``derive_weights`` cannot re-derive it)."""
    _rows3, firings = _firings(loaded, THREE_BOND)
    if len(firings) != 2 or any(f["undo"] or f["inverse_count"] for f in firings):
        # the premise of the property, not the property
        raise RuntimeError(f"the chain-end case does not hold: {firings}")
    payloads = _with_witness(fx, LONG_CHAIN)
    _template(payloads, FORWARD[1])["derived"] = copy.deepcopy(
        _template(fx["payloads"], FORWARD[1])["derived"])
    out = te.derive_weights(payloads, counter=counter)
    out, _table = te.add_inverted_reverses(out, counter=counter)
    after = te._Loaded(out)
    fwd = _matcher(after, FORWARD[1])
    rows = _rows([smiles], 1)
    state = te.melt_state(rows)
    trs = te.loaded_transitions([fwd], state)
    assert len(trs) == (4 if smiles == LONG_CHAIN else 2)     # two acceptors on the long chain
    assert te._inverse_counts(after, counter, rows, state, trs, {"family": FAMILY},
                              "forward") == [1] * len(trs)
    undone_by = {"inverted" if after.index[ref].get("inverted_from") else ref[1][:12]
                 for ref in te._inverse_partners(after, counter, rows, state, trs,
                                                 {"family": FAMILY}, "forward")}
    assert undone_by == {by}
    if by == "inverted":
        (inv,) = [t for p in out for t in p["templates"] if t.get("inverted_from") and
                  t["inverted_from"]["key"][:12] == FORWARD[1] and t.get("status") == "emitted"]
        assert inv["inverted_from"]["record"][4:16] == FORWARD[0]
