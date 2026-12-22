"""One status per template across the records that emit it (I-237).

A template is cut from one record's witness, but its key (its executable
content) is shared by every record that cuts the same window, and the
catalog loads it by key.  The checks after the cut (locality, orbit,
spread) run on each record's own witnesses, so two records can disagree:
on the full PE catalog, Disproportionation template e06bf2aa493546b3 was
refused ``refused:non_transferable`` on one record and emitted on three, and
its reverse likewise.  Assembly kept the status of the LAST copy it read, so
the catalog depended on the shard order (a reciprocal split in some orders,
a template both loaded and refused in others).

The rule: a template refused at emission on any record's witnesses is
refused on every record, and so is the reciprocal partner it is decided
with; the refusal names the records whose witnesses refused it.
"""

import dataclasses
import gzip
import itertools
import json
from collections import Counter
from pathlib import Path

import pytest

from rmgpy.kmc import rmg_moves as rm
from rmgpy.kmc import template_emission as te

import rmg_moves_harness as harness
import templateEmissionTest as tet

ROWS = Path(__file__).resolve().parent / "fixtures" / "reciprocal_split" / \
    "pe_disproportionation_rows.jsonl.gz"
FORWARD, REVERSE = "e06bf2aa493546b3", "a859581e53b180dd"
# per key, the record whose own witnesses refuse it (the two are each other's reverse)
REFUSING = {FORWARD: {"evt_56574907b51fda5ab0a4"}, REVERSE: {"evt_83be647047c53854d9a8"}}


def _rows():
    with gzip.open(ROWS, "rt") as handle:
        return [json.loads(line) for line in handle]


def _statuses(payloads):
    out = {}
    for p in payloads:
        for t in p["templates"]:
            out.setdefault(t["key"], set()).add("emitted" if t["status"] == "merged"
                                                else t["status"])
    return out


def _refuse(payload, reason="port 0:tail +1: not one orbit"):
    p = json.loads(json.dumps(payload))
    t = tet.base_template(p)
    t["status"] = "refused"
    t["refusal"] = {"status": "refused:non_transferable", "reason": reason}
    p["status"], p["refusal"] = te.record_status(p["templates"])
    return te.finish(p)


def test_a_template_refused_on_one_record_is_refused_on_every_record_in_any_order():
    """Three forward records share a key, one refuses it on its own
    witnesses; their reverses share another key, all emitted.  In every
    input order both keys are refused on every record, naming the refusing
    record, and the pair is never split."""
    kf, kr = "a" * 64, "b" * 64
    payloads = tet._reciprocal([kf, kf, kf], [kr, kr, kr])
    payloads[1] = _refuse(payloads[1])
    canon = set()
    for order in itertools.permutations(payloads):
        out, table = te.resolve_collisions(list(order))
        assert _statuses(out) == {kf: {"refused"}, kr: {"refused"}}
        assert not [r for r in table if r["disposition"] != "merged"]
        for p in out:
            t = tet.base_template(p)
            assert t["refusal"]["status"] == "refused:non_transferable"
            assert t["refusal"]["records"] == [tet._rid(2)]
            te.validate_payload(p)
        canon.add(tet._canon(out))
    assert len(canon) == 1


def test_the_full_pe_split_rows_give_one_status_per_template_in_any_order():
    """The eight Zeus rows of the PE N=2e4 catalog that split the
    Disproportionation pair: in shard order, reversed and rotated, each of
    the two keys has one status on every record (refused, naming the record
    whose witnesses refuse it); the other templates keep theirs."""
    payloads = [r["payload"] for r in _rows()]
    orders = [payloads, payloads[::-1]] + [payloads[k:] + payloads[:k] for k in range(1, 8)]
    for order in orders:
        out, _table = te.resolve_collisions(list(order))
        by = {k[:16]: v for k, v in _statuses(out).items()}
        assert by[FORWARD] == by[REVERSE] == {"refused"}
        assert all(v == {"emitted"} for k, v in by.items() if k not in (FORWARD, REVERSE))
        for p in out:
            for t in p["templates"]:
                if t["key"][:16] in (FORWARD, REVERSE):
                    assert {r[:24] for r in t["refusal"]["records"]} == REFUSING[t["key"][:16]]
                    assert t["refusal"]["status"] == "refused:non_transferable"
            te.validate_payload(p)


needs_database = pytest.mark.skipif(not harness.DATABASE.is_dir(),
                                    reason=f"needs the RMG database at {harness.DATABASE}")


@pytest.fixture(scope="module")
def disproportionation_db():
    """The database with the Disproportionation family loaded the compile's
    way (kinetics and thermo), once per module."""
    from rmgpy.kmc import emit
    return emit.load_database(["Disproportionation"], harness.DATABASE)


@pytest.fixture(scope="module")
def disproportionation(disproportionation_db):
    return disproportionation_db.kinetics.families


@needs_database
def test_the_refusal_is_the_record_witness_not_the_run(disproportionation):
    """The disagreement is the witnesses, not nondeterminism: on the refusing
    record's port 0:tail +1 witness (hept-3-yl + hept-4-yl) the H transfer in
    either role gives heptane + hept-3-ene, so the channel holds the
    template's transitions of both roles, not one orbit; on an emitting
    record's witness of the same label the channel is one orbit."""
    families = disproportionation
    family = families["Disproportionation"]
    counter = te.RmgCounter(families)
    verdict = {}
    for row in _rows():
        if not row["event_id"].startswith(("evt_56574907", "evt_20bdc63f")):
            continue
        payload = row["payload"]
        t = next(t for t in payload["templates"] if t["key"].startswith(FORWARD))
        w = t["maps"]["witnesses"]["port 0:tail +1"]
        r, p = te.rows_from_json(w["r"]), te.rows_from_json(w["p"])
        count, inside, _channel = te.count_on(
            [te.matcher_from_payload(t, 700.0, weight=1.0)], r, p, family=family,
            direction=payload["direction"], counter=counter,
            pathway=te.count_pathway(family, payload["pathway"], te.template_on_products(payload)))
        verdict[row["event_id"][:12]] = (count.matcher, count.equal,
                                         te.orbit_problem(r, [tr.edits for tr, _k in inside]) is None)
    assert verdict == {"evt_56574907": (6, True, False), "evt_20bdc63f": (2, True, True)}


# ---------------------------------------------------------------------------
# I-242: a channel that is not one orbit, but that RMG rates alike
# ---------------------------------------------------------------------------
class _StoredWitness:
    """A stored witness (template direction) as ``witness_row`` reads it."""

    def __init__(self, stored):
        self.r, self.p = te.rows_from_json(stored["r"]), te.rows_from_json(stored["p"])

    def reactant_rows(self):
        return dict(self.r)

    def product_rows(self):
        return dict(self.p)

    def heavy_count(self):
        return sum(1 for row in self.r.values() if row[0] != "H")


def _stored_rates(row, kind=None):
    """The production rate the emission stored on a locality row (its own
    T, k, ssa and selection), as the ``rates`` callable of ``witness_row``;
    ``kind`` replaces the selection's kind."""
    provenance = json.loads(json.dumps(row["provenance"]))
    if kind is not None:
        provenance["selection"] = {"kind": kind, "reference": "constructed for the test"}
    return lambda _request: te.RateResult(tuple(row["T"]), tuple(row["k"]), row["ssa"],
                                          provenance)


def _refusing_rows(families, counter_for=None, kind=None):
    """``witness_row`` on the witness that refuses each key of the pair
    (``port 0:tail +1`` of the two records in ``REFUSING``), each with the
    rate the emission stored on that row: {key: (row, stored locality)}.
    ``counter_for(template, witness, pathway, direction)`` gives the RMG
    counter per witness (default: ``RmgCounter``)."""
    family = families["Disproportionation"]
    out = {}
    refusing = {e for ids in REFUSING.values() for e in ids}
    for row in _rows():
        if row["event_id"][:24] not in refusing:
            continue
        payload = row["payload"]
        t = next(t for t in payload["templates"] if t["key"][:16] in (FORWARD, REVERSE))
        label = "port 0:tail +1"
        stored = next(x for x in t["locality"]["rows"] if x["label"] == label)
        template = te.matcher_from_payload(t, 700.0, weight=1.0)
        witness = _StoredWitness(t["maps"]["witnesses"][label])
        pathway = te.count_pathway(family, payload["pathway"], te.template_on_products(payload))
        counter = (counter_for(template, witness, pathway, payload["direction"]) if counter_for
                   else te.RmgCounter(families))
        got = te.witness_row(
            template, witness, label=label, vector=stored["vector"],
            family=family, direction=payload["direction"], pathway=pathway,
            reverse=False, counter=counter, rates=_stored_rates(stored, kind),
            record={"template": ";".join(payload["pathway"]), "orientation": row["orientation"]})
        out[t["key"][:16]] = (got, t["locality"])
    return out


@needs_database
def test_the_fixture_pair_is_transferable_where_rmg_rates_its_roles_alike(disproportionation):
    """On the witness that refused the pair (hept-3-yl + hept-4-yl, and its
    reverse) the channel's six transitions are two roles, not one orbit, but
    RMG reads every one of them at the record's node and merges them into
    one reaction of degeneracy 6, so each transition's own rate is the
    channel rate / 6, the weight the row stores: the row has no orbit
    problem (the symmetry verdict is kept as ``automorphism``), the same
    counts and weight as stored, and the pair's locality is otherwise
    accepted, so neither key is refused on any record."""
    rows = _refusing_rows(disproportionation)
    assert sorted(rows) == sorted((FORWARD, REVERSE))
    for key, (row, locality) in rows.items():
        stored = next(x for x in locality["rows"] if x["label"] == "port 0:tail +1")
        assert row["status"] == "ok", row.get("reason")
        assert row["counts"] == stored["counts"] and row["counts"]["matcher"] == 6
        assert row["w"] == stored["w"]
        assert row["orbit"]["problem"] is None, row["orbit"]
        assert row["orbit"]["automorphism"] == stored["orbit"]["problem"]
        assert locality["accepted"], key


def _one_role_also_at(families, node):
    """``_refusing_rows`` with RMG reading one of the two roles (the
    transitions an automorphism relates to transition 0) also at ``node``
    (a tuple of node labels): each of that role's moves gets a copy carrying
    ``node``, the same mapped product.  The channel count (moves at the
    record's node) is unchanged."""
    family = families["Disproportionation"]

    class OneRoleAlsoAt(te.RmgCounter):
        def __init__(self, role):
            super().__init__(families)
            self.role = role

        def moves(self, family, molecules, direction):
            real = tuple(super().moves(family, molecules, direction))
            return real + tuple(dataclasses.replace(m, template=tuple(node))
                                for m in real if m.status == "kept"
                                and rm.product_key(m) in self.role)

    def counter_for(template, witness, pathway, direction):
        _count, inside, _ch = te.count_on([template], witness.r, witness.p, family=family,
                                          direction=direction, pathway=pathway,
                                          counter=te.RmgCounter(families))
        first = inside[0][0]
        role = {k for tr, k in inside if te.orbit_problem(
            witness.r, [first.edits, tr.edits],
            [(first.form_bonds, first.form_radicals), (tr.form_bonds, tr.form_radicals)]) is None}
        assert 0 < len(role) < len(inside)
        return OneRoleAlsoAt(role)

    return _refusing_rows(families, counter_for=counter_for)


def _assert_rows_keep_their_refusal(rows):
    assert sorted(rows) == sorted((FORWARD, REVERSE))
    for key, (row, locality) in rows.items():
        stored = next(x for x in locality["rows"] if x["label"] == "port 0:tail +1")
        assert row["status"] == "ok" and row["counts"] == stored["counts"]
        assert row["orbit"] == stored["orbit"], key
        assert row["orbit"]["problem"]


@needs_database
def test_roles_read_at_different_nodes_are_still_not_transferable(disproportionation):
    """A constructed case: the same witness, with RMG reading one of the two
    roles also at a label that is not a tree node.  The roles no longer
    share RMG's rate, so the row keeps the orbit problem it had before the
    narrowing, unchanged."""
    _assert_rows_keep_their_refusal(
        _one_role_also_at(disproportionation, ("constructed:another_node",)))


# The witness's reaction and the record's node (the RMG node of every one of
# its six transitions), and a second real node of the same Disproportionation
# tree whose rate rule, rated on that reaction, equals the record node's at
# one grid temperature (``EQUAL_AT``) to ``EQUAL_RTOL``.
RECORD_NODE = ("Root_Ext-1R!H-R_N-4R->O_N-Sp-5R!H=1R!H_Ext-4CHNS-R_N-6R!H->S_4CHNS->C_N-Sp-"
               "6BrBrBrCCCClClClFFFIIINNNOOOPPPSiSiSi#4C_6BrCClFINOPSi->C_N-1R!H-inRing_Ext-4C-R_"
               "2R!H->C")
EQUAL_RATE_NODE = "Root_Ext-2R!H-R_N-2R!H->C_N-4R->H"
EQUAL_AT, EQUAL_RTOL = 575.0, 1e-3


def _witness_reaction(db):
    """RMG's own reaction of the refusing forward witness (hept-3-yl +
    hept-4-yl -> heptane + hept-3-ene), species thermo assigned, and the
    witness rows (reactants, products)."""
    from rmgpy.species import Species
    row = next(r for r in _rows() if r["event_id"][:24] in REFUSING[FORWARD])
    t = next(t for t in row["payload"]["templates"] if t["key"].startswith(FORWARD))
    w = t["maps"]["witnesses"]["port 0:tail +1"]
    r, p = te.rows_from_json(w["r"]), te.rows_from_json(w["p"])
    species = []
    for mol in te.molecules_of(r):
        spc = Species(molecule=[mol.copy(deep=True)])
        spc.generate_resonance_structures(keep_isomorphic=False)
        species.append(spc)
    want = tuple(sorted(m.to_smiles() for m in te.molecules_of(p)))
    (rxn,) = [x for x in db.kinetics.generate_reactions_from_families(
        species, only_families=["Disproportionation"])
        if x.is_forward and tuple(sorted(s.molecule[0].to_smiles() for s in x.products)) == want]
    for spc in list(rxn.reactants) + list(rxn.products):
        if spc.thermo is None:
            spc.thermo = db.thermo.get_thermo_data(spc)
    return rxn, r, p


def _node_rate(db, rxn, node, temperatures, degeneracy=1):
    """``node``'s rate rule on ``rxn`` as the compiler rates a family estimate
    (``family.get_kinetics``' rule at ``degeneracy``, then
    ``fix_barrier_height`` on the reaction: ArrheniusBM at its dH298)."""
    import copy
    family = db.kinetics.families["Disproportionation"]
    kinetics, _entry = family.get_kinetics_for_template(family.retrieve_template([node]),
                                                        degeneracy=degeneracy)
    on = copy.deepcopy(rxn)
    on.kinetics = copy.deepcopy(kinetics)
    on.fix_barrier_height()
    return [on.kinetics.get_rate_coefficient(T) for T in temperatures]


@needs_database
def test_two_real_nodes_with_equal_rates_are_still_not_transferable(disproportionation_db):
    """A CONSTRUCTED case, not one found in data: no channel of the 61
    real-data payload fixtures of this folder (with the I-237 split rows), nor
    any of the 334 orbit-check decisions, reads two nodes.  A channel is
    built from RMG's moves at the record's node only, so a second node can
    appear only where one mapped product is also reached at another node,
    and none does there.

    The test attaches a second REAL node of the Disproportionation tree,
    ``EQUAL_RATE_NODE``, to one role of the refusing witness (both keys of
    the pair).  Rated on the witness's own reaction, its rate equals the
    record node's at ``EQUAL_AT`` (575 K) to ``EQUAL_RTOL`` (relative 1e-3),
    and differs elsewhere on the grid.  The row keeps its orbit problem:
    equal numbers are not the same node."""
    db = disproportionation_db
    family = db.kinetics.families["Disproportionation"]
    for node in (RECORD_NODE, EQUAL_RATE_NODE):
        assert node in family.groups.entries and family.rules.entries.get(node), node
    rxn, _r, _p = _witness_reaction(db)
    assert tuple(rxn.template) == (RECORD_NODE,) and rxn.degeneracy == 6
    temperatures = (300.0, EQUAL_AT, 1000.0)
    k_record = _node_rate(db, rxn, RECORD_NODE, temperatures)
    k_other = _node_rate(db, rxn, EQUAL_RATE_NODE, temperatures)
    # at 575 K: 3.1949692e6 (record node) vs 3.1971687e6 m^3/(mol s) per transition
    assert k_other[1] == pytest.approx(k_record[1], rel=EQUAL_RTOL)
    assert abs(k_other[0] / k_record[0] - 1) > 10 * EQUAL_RTOL
    assert abs(k_other[2] / k_record[2] - 1) > 10 * EQUAL_RTOL
    _assert_rows_keep_their_refusal(
        _one_role_also_at(db.kinetics.families, (EQUAL_RATE_NODE,)))


@needs_database
def test_a_rate_rmg_does_not_split_by_node_is_still_not_transferable(disproportionation):
    """A constructed case: the same witness, rated by a library entry (one
    rate for the whole reaction, which RMG never splits over the roles):
    the row keeps the orbit problem it had before the narrowing."""
    rows = _refusing_rows(disproportionation, kind="Library")
    for key, (row, locality) in rows.items():
        stored = next(x for x in locality["rows"] if x["label"] == "port 0:tail +1")
        assert row["orbit"] == stored["orbit"], key


@pytest.fixture(scope="module")
def restored(disproportionation):
    """The eight fixture records with the two refusing copies decided again
    the way ``emit_candidate`` decides them: their refusing row re-run by
    ``witness_row`` (the rate stored on it), every other row as stored; a
    ``refused:non_transferable`` copy whose rows keep no orbit problem and
    whose locality is accepted is emitted, flagged by ``orbit_waiver``.  Then
    the one-status rule and the merge (``resolve_collisions``)."""
    rerun = _refusing_rows(disproportionation)
    payloads = []
    for record in _rows():
        p = json.loads(json.dumps(record["payload"]))
        for t in p["templates"]:
            if t["status"] != "refused" or t["key"][:16] not in rerun:
                continue
            assert t["refusal"]["status"] == "refused:non_transferable"
            row, _locality = rerun[t["key"][:16]]
            # the re-run row as emit_candidate stores it: its witness lives in the maps
            fresh = {k: v for k, v in row.items() if k != "witness"}
            rows = [fresh if x["label"] == row["label"] else x for x in t["locality"]["rows"]]
            assert not [x for x in rows if (x.get("orbit") or {}).get("problem")]
            assert t["locality"]["accepted"]
            t["locality"]["rows"] = rows
            t["status"], t["refusal"] = "emitted", None
            t["orbit_waiver"] = te.orbit_waiver(rows, t["status"])
        p["status"], p["refusal"] = te.record_status(p["templates"])
        payloads.append(te.finish(p))
    out, _table = te.resolve_collisions(payloads)
    return out


GRID_AT = {600.0: 12, 700.0: 16, 800.0: 20}
MERGED_RTOL = 1e-9


@needs_database
def test_the_restored_pair_loads_k_rxn_over_six_per_transition(restored, disproportionation_db):
    """Both restored keys are live on all eight records (one emitted copy,
    the others merged into it), and the weight every copy loads is RMG's
    own rate of the refusing witness's reaction per transition, k_rxn / 6,
    at 600, 700 and 800 K, to a relative 1e-9 (``MERGED_RTOL``):
    forward, the record node's rule at degeneracy 6 (as the compiler rates
    it); reverse, that rate over the compile's thermo Kc (the
    reference-thermo reverse), on the same six transitions."""
    from rmgpy.kmc.reference_thermo import GasPhaseRMGReferenceThermo
    db = disproportionation_db
    rxn, r, p = _witness_reaction(db)
    temperatures = tuple(GRID_AT)
    k_forward = _node_rate(db, rxn, RECORD_NODE, temperatures, degeneracy=rxn.degeneracy)
    kc = te.ThermoKc(GasPhaseRMGReferenceThermo(db.thermo, "test-only-database-commit"))(
        r, p, temperatures)
    want = {FORWARD: [k / 6 for k in k_forward],
            REVERSE: [k / c / 6 for k, c in zip(k_forward, kc)]}
    live = {FORWARD: Counter(), REVERSE: Counter()}
    for payload in restored:
        for t in payload["templates"]:
            if t["key"][:16] not in want:
                continue
            live[t["key"][:16]][t["status"]] += 1
            got = [t["weight"]["w"][i] for i in GRID_AT.values()]
            assert [t["weight"]["T"][i] for i in GRID_AT.values()] == list(temperatures)
            assert got == pytest.approx(want[t["key"][:16]], rel=MERGED_RTOL), t["key"][:16]
    assert live == {FORWARD: Counter(emitted=1, merged=3), REVERSE: Counter(emitted=1, merged=3)}


def test_a_class_passes_by_the_waiver_only_with_its_flag():
    """``orbit_waiver``: a template emitted with a waived row carries the
    rule, the node and the waived rows; an emitted template with none, or a
    refused one, carries no flag; one template's waived rows on two nodes is
    an error."""
    ok = {"label": "a", "status": "ok", "orbit": {"transitions": 2, "problem": None}}
    waived = {"label": "b", "status": "ok",
              "orbit": {"transitions": 6, "problem": None, "automorphism": "not one orbit",
                        "rmg_alike": te.RMG_ALIKE_RULE, "node": ["n1"]}}
    assert te.orbit_waiver([ok, waived], "emitted") == {"rule": "rmg_alike", "node": ["n1"],
                                                         "rows": ["b"]}
    assert te.orbit_waiver([ok], "emitted") is None
    assert te.orbit_waiver([ok, waived], "refused") is None
    other = dict(waived, label="c", orbit=dict(waived["orbit"], node=["n2"]))
    with pytest.raises(te.EmissionError):
        te.orbit_waiver([waived, other], "emitted")


def test_emission_writes_the_waiver_flag_on_the_template_it_emits_by_it():
    """End to end through ``emit_record`` on the toy family: a class whose
    transitions are not one orbit (``templateEmissionTest``'s forced
    channel), with every transition read by RMG at the record's node and an
    RMG family estimate, is emitted carrying ``orbit_waiver`` (the node and
    the waived rows); with a rate that is not an estimate the same class is
    refused ``refused:non_transferable`` and carries no flag."""
    from rmgpy.kmc import window_matcher as wm

    class AllAtTheRecordNode(tet.ForcedCounter):
        def moves(self, family, molecules, direction):
            rows = {}
            for m in molecules:
                rows.update(rm.molecule_rows(m))
            state = te.melt_state(rows)
            return tuple(rm.Move("toy_cc", direction, (0,), (0,), (True,), (), (), "kept", "",
                                 ("toy",), tuple(sorted(wm.product_rows(state, x).items())), ())
                         for x in wm.match([self.template], state).transitions)

    def emitted(kind):
        w = tet.homolysis(12, (5, 6))
        counter = AllAtTheRecordNode(tet.cut(w).matcher(1.0, "t"))
        stub = tet.stub_rates(counter)

        def rates(request):
            result = stub(request)
            return te.RateResult(result.temperatures, result.k, result.ssa_multiplier,
                                 {"selection": {"kind": kind, "source": "rate rules"}}, ())
        case, row, ctx = tet.member(w)
        # the record's k carries the forced channel's transitions, so the
        # locality rows agree and only the orbit decides
        forced = counter.channel(tet.ToyFamily, te.molecules_of(dict(w.reactant_rows())),
                                 "reverse", None, None).transitions
        assert forced > 1
        record = tet.toy_record(w, forced)
        return tet.base_template(te.emit_record(record, family=tet.ToyFamily,
                                                members=[(case, row, ctx)], counter=counter,
                                                rates=rates, check_upstream=False))

    t = emitted("RMG family estimate")
    assert t["status"] == "emitted", t.get("refusal")
    assert t["orbit_waiver"]["rule"] == "rmg_alike" and t["orbit_waiver"]["node"] == ["toy"]
    assert t["orbit_waiver"]["rows"]
    t = emitted("stub")
    assert t["status"] == "refused" and t["refusal"]["status"] == "refused:non_transferable"
    assert "orbit_waiver" not in t


@needs_database
def test_the_waived_classes_on_the_pe_fixture_are_the_pair_alone(restored):
    """Counted from the flag on the catalog rows: on the PE fixture exactly
    two template copies pass by the waiver, one per key of the pair (the two
    copies that refused before), each naming the record node and its one
    waived row."""
    flagged = [(p["record_event_id"][:24], t["key"][:16], t["orbit_waiver"])
               for p in restored for t in p["templates"] if t.get("orbit_waiver")]
    assert sorted((rid, key) for rid, key, _w in flagged) == sorted(
        (rid, key) for key, ids in REFUSING.items() for rid in ids)
    for _rid, _key, waiver in flagged:
        assert waiver == {"rule": "rmg_alike", "node": [RECORD_NODE], "rows": ["port 0:tail +1"]}


# ---------------------------------------------------------------------------
# I-387: the waiver reads the selection's source, not only its kind label
# ---------------------------------------------------------------------------
class _NodeMove:
    """What ``rmg_alike_problem`` reads of an RMG move: kept, at ``node``, with
    product key ``key`` (``rmg_moves.product_key`` is patched to read it)."""

    def __init__(self, key, node):
        self.key, self.template = key, node
        self.status, self.products = "kept", ()


WAIVER_NODE = ("Root_n1",)
RATE_RULES = {"kind": "RMG family estimate", "reference": "forward RMG family estimate",
              "source": "rate rules", "entry": "Root_n1", "rank": 11,
              "family_template_direction": "forward"}
DEPOSITORY = dict(RATE_RULES, source="Disproportionation/training", entry="a training reaction",
                  rank=3)


@pytest.mark.parametrize("name, selection, kept", [
    ("rate rules", RATE_RULES, True),
    # a forward family estimate over RMG's own Kc keeps the node's selection
    ("rate rules over Kc", dict(RATE_RULES, reference="reverse from RMG gas-phase Kc"), True),
    ("reverse of rate rules", {"kind": "reference-thermo reverse", "reference": "k_family / Kc",
                               "forward": RATE_RULES}, True),
    # get_kinetics(return_all_kinetics=False) labels a depository rate an estimate too
    ("depository", DEPOSITORY, False),
    ("attached", dict(RATE_RULES, source="attached", entry=None, rank=None), False),
    ("reverse of a depository rate", {"kind": "reference-thermo reverse",
                                      "reference": "k_family / Kc", "forward": DEPOSITORY}, False),
    ("library reverse", {"kind": "reference-thermo reverse", "reference": "k_library / Kc",
                         "forward": {"kind": "kMC kinetics library", "entry": {"id": "x"}}},
     False),
    ("reverse naming no forward", {"kind": "reference-thermo reverse",
                                   "reference": "k_family / Kc"}, False),
    ("library", {"kind": "kMC kinetics library"}, False),
])
def test_the_waiver_needs_a_rate_rules_node_estimate(monkeypatch, name, selection, kept):
    """``rmg_alike_problem`` waives a channel only when its row's rate is the
    record node's own rate-rules estimate (or the reference-thermo reverse of
    one): a depository or attached rate the compiler labels "RMG family
    estimate", and a library rate's reverse, are RMG's rate of the whole
    reaction, so the waiver is refused before RMG's moves are read."""
    monkeypatch.setattr(te.rm, "product_key", lambda m: m.key)
    read = []

    def moves():
        read.append(True)
        return (_NodeMove("k0", WAIVER_NODE), _NodeMove("k1", WAIVER_NODE))
    problem = te.rmg_alike_problem(moves, ["k0", "k1"], WAIVER_NODE, selection)
    assert (problem is None) == kept, (name, problem)
    assert bool(read) == kept, name
