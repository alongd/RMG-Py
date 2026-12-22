"""I-387: the catalog contract of an inverted reverse after the cycle check.

Two review findings on ``add_inverted_reverses`` (I-363):

* A1.  Each inverted reverse defers (``defers_to``) to every loaded template of
  its family and direction.  ``check_cycles`` may then refuse one of those
  templates by name (``CYCLE_NAMED_REFUSALS``), which is not an assembly gate,
  so assembly goes on; but ``loaded_templates`` refused the whole catalog with
  "orphaned deferring template" for the surviving inverted reverse that still
  named the refused template.  The same holds for a deduplicated template of a
  class overlap (``resolve_overlaps``, ``DEDUPLICATION_RULE``) whose
  as_generated partner the cycle check refuses.  After the cycle check every
  surviving ``defers_to`` names only loaded templates.
* A2.  An inverted reverse is ``emitted`` with no ``locality`` table (it has no
  witnesses of its own: its weight is its forward's, by detailed balance), and
  ``validate_payload`` read ``t["locality"]`` unguarded: a payload carrying one
  raised a bare ``KeyError``.  It validates by its own contract (its forward,
  its derivation, its counts); an emitted template that is neither an inverted
  reverse nor carries a locality table is an ``EmissionError``.

The A1 catalog is synthetic: executables of the H_Abstraction records of the
I-251 fixture (``classOverlapNamedRefusalTest.py``; an own-reverse family),
cut to the fields the cycle check and the loader read, in two reciprocal pairs.
No template carries a locality row, so the cycle check reads no witness, no
counter and no thermo: the one refusal it makes is the named
``refused:class_overlap`` of a pair whose reverse record loads nothing because
a class overlap refused its template.
"""

import copy
import gzip
import json
from pathlib import Path

import pytest

from rmgpy.kmc import template_emission as te

FIXTURE = Path(__file__).resolve().parent / "fixtures/i251/neither_nested_cascade_payloads.json.gz"
FAMILY = "H_Abstraction"
# pair (A, A'): A as_generated holds the forward, A' the template that defers
A, A_REV = "evt_" + "a" * 64, "evt_" + "b" * 64
# pair (B, B'): B as_generated loads; B' loads nothing (a class overlap refused it)
B, B_REV = "evt_" + "c" * 64, "evt_" + "d" * 64
FORWARD_KEY, OTHER_KEY, REFUSED_KEY, PLAIN_KEY = (
    "bee00028af2b", "e4f980463bb2", "1fd63df94565", "32d4fbb08a52")
TEMPERATURE = 700.0


def _fixture():
    with gzip.open(FIXTURE, "rt") as handle:
        return json.load(handle)


@pytest.fixture(scope="module")
def sources():
    """The fixture's templates by their 12-character key."""
    return {t["key"][:12]: t for p in _fixture() for t in p["templates"]}


def _template(src):
    """A loaded base template: the source's executable and weight, nothing else."""
    return {"name": src["name"], "key": src["key"], "family": FAMILY, "direction": "forward",
            "status": "emitted", "base": True, "executable": copy.deepcopy(src["executable"]),
            "weight": copy.deepcopy(src["weight"])}


def _payload(rid, rev, orientation, templates):
    p = {"schema": te.SCHEMA, "record_event_id": rid, "reverse_of": rev, "family": FAMILY,
         "direction": "forward", "orientation": orientation, "pathway": [],
         "templates": templates}
    p["status"], p["refusal"] = te.record_status(templates)
    return te.finish(p)


def _same_side_inverse(forward, record, defers_to):
    """The inverted reverse of ``forward`` (``invert_template``) with the same-side
    derivation ``_inverted_weight`` gives a derived forward's (``SAME_SIDE_RULE``,
    scale 1)."""
    inv = te.invert_template(forward, record=record, defers_to=defers_to)
    grid = list(forward["weight"]["T"])
    inv["derived"] = {"primary": {"record": record, "key": forward["key"]}, "scale": 1.0,
                      "rule": te.SAME_SIDE_RULE}
    inv["counts"] = {"inverted": {"witness": "emitted", "forward": 1, "inverse": 1}}
    inv["weight"] = {"T": grid, "w": [te.weight_at(dict(inv, weight={"T": grid}), T, forward)
                                      for T in grid]}
    return inv


def _catalog(sources, deferring, refused=True):
    """The four records.  ``deferring``: ``inverse`` (A' loads the forward's
    inverted reverse, deferring to every loaded template of the family and
    direction, as ``inverted_reverses`` builds it) or ``deduplicated`` (A' loads
    a plain template deferring to B's, as ``resolve_overlaps`` leaves the
    reversed side of a deduplicated component).  ``refused``: B' loads nothing
    (its template refused by a class overlap); else it loads its template."""
    forward, other = _template(sources[FORWARD_KEY]), _template(sources[OTHER_KEY])
    if deferring == "inverse":
        refs = sorted([(A, forward["key"]), (B, other["key"])])
        held = _same_side_inverse(forward, A, [{"record": r, "key": k} for r, k in refs])
    else:
        held = dict(_template(sources[PLAIN_KEY]),
                    defers_to=[{"record": B, "key": other["key"]}])
    last = _template(sources[REFUSED_KEY])
    if refused:
        last.update(status="refused",
                    refusal={"status": "refused:class_overlap", "reason": "constructed"})
    return [_payload(A, A_REV, "as_generated", [forward]),
            _payload(A_REV, A, "reversed", [held]),
            _payload(B, B_REV, "as_generated", [other]),
            _payload(B_REV, B, "reversed", [last])]


def _template_of(payloads, record):
    (t,) = [t for p in payloads if p["record_event_id"] == record for t in p["templates"]]
    return t


@pytest.mark.parametrize("deferring", ["inverse", "deduplicated"])
def test_a_named_cycle_refusal_leaves_no_deferral_to_a_refused_template(sources, deferring):
    """``check_cycles`` refuses (B, B') by name; B's template no longer loads.
    The catalog still loads, and no surviving template defers to a refused one
    (before I-387: ``loaded_templates`` raised "orphaned deferring template")."""
    payloads = _catalog(sources, deferring)
    assert len(te.loaded_templates(payloads, TEMPERATURE)) == 3
    out, table = te.check_cycles(payloads, counter=None, kc=None)
    status = {(r["forward"], r["reverse"]): r["status"] for r in table}
    assert status == {(A, A_REV): "ok", (B, B_REV): "refused:class_overlap"}
    assert te.cycle_gates(table, out) == []
    assert _template_of(out, B)["status"] == "refused"
    # the catalog loads: A's forward and A's deferring template
    names = {t.name for t in te.loaded_templates(out, TEMPERATURE)}
    assert len(names) == 2
    held = _template_of(out, A_REV)
    assert held["status"] == "emitted"
    live = {(p["record_event_id"], t["key"]) for p in out for t in p["templates"]
            if t["status"] == "emitted"}
    deferrals = [d for p in out for t in p["templates"] if t["status"] == "emitted"
                 for d in t.get("defers_to") or ()]
    assert all((d["record"], d["key"]) in live for d in deferrals)
    if deferring == "inverse":
        # the deferral to the loaded forward stays: only the refused one is dropped
        assert held["defers_to"] == [{"record": A, "key": _template_of(out, A)["key"]}]
    else:
        assert "defers_to" not in held


@pytest.mark.parametrize("deferring", ["inverse", "deduplicated"])
def test_the_deferrals_of_a_catalog_without_refusals_are_unchanged(sources, deferring):
    """With no refusal the cycle check changes no ``defers_to``, and no byte."""
    payloads = _catalog(sources, deferring, refused=False)
    out, table = te.check_cycles(payloads, counter=None, kc=None)
    assert [r["status"] for r in table] == ["ok", "ok"]
    assert [te.canonical_json(p) for p in out] == [te.canonical_json(p) for p in payloads]


# --------------------------------------------------------------------------
# A2: validation of a payload carrying an inverted reverse
# --------------------------------------------------------------------------
@pytest.fixture(scope="module")
def augmented():
    """A reverse record of the I-251 fixture as emitted (d89a, reversed), with the
    inverted reverse of its reverse record's forward (bee0 of 1a22) loaded in it,
    derived as ``_inverted_weight`` derives a primary forward's
    (``INVERTED_DERIVED_RULE``: the forward's own thermo form; N_F = N_I here)."""
    payloads = _fixture()
    (p,) = [p for p in payloads if p["record_event_id"].startswith("evt_d89ab32993d5")]
    (src_p,) = [q for q in payloads if q["record_event_id"] == p["reverse_of"]]
    forward = next(t for t in src_p["templates"] if t["key"].startswith(FORWARD_KEY))
    rid = src_p["record_event_id"]
    inv = te.invert_template(dict(forward, family=FAMILY), record=rid,
                             defers_to=[{"record": rid, "key": forward["key"]}])
    th = forward["thermo"]
    inv["derived"] = {"primary": {"record": rid, "key": forward["key"]}, "counts_ratio": 1.0,
                      "ssa_ratio": th["ssa_ratio"], "thermo": th["form"],
                      "rule": te.INVERTED_DERIVED_RULE}
    inv["counts"] = {"inverted": {"witness": "emitted", "forward": 1, "inverse": 1}}
    grid = list(forward["weight"]["T"])
    inv["weight"] = {"T": grid, "w": [te.weight_at(dict(inv, weight={"T": grid}), T, forward)
                                      for T in grid]}
    te.validate_payload(p)      # the payload as emitted validates
    out = json.loads(json.dumps(p))
    out["templates"].append(inv)
    return te.finish(out)


def test_a_payload_carrying_an_inverted_reverse_validates(augmented):
    """No ``KeyError``: the inverted reverse validates by its own contract."""
    assert any(t.get("inverted_from") and "locality" not in t for t in augmented["templates"])
    te.validate_payload(augmented)


@pytest.mark.parametrize("drop", ["derived", "counts", "inverted_from"])
def test_an_inverted_reverse_without_its_contract_is_an_emission_error(augmented, drop):
    """An inverted reverse that lost its derivation, its counts or its forward
    (then an ordinary emitted template with no locality table) is an
    ``EmissionError``, never a ``KeyError``."""
    p = json.loads(json.dumps(augmented))
    next(t for t in p["templates"] if t.get("inverted_from")).pop(drop)
    with pytest.raises(te.EmissionError):
        te.validate_payload(te.finish(p))


def test_an_emitted_template_without_a_locality_table_is_an_emission_error(augmented):
    p = json.loads(json.dumps(augmented))
    next(t for t in p["templates"] if not t.get("inverted_from")).pop("locality")
    with pytest.raises(te.EmissionError):
        te.validate_payload(te.finish(p))


# --------------------------------------------------------------------------
# I-392: every field the loader reads is part of the validated contract
# --------------------------------------------------------------------------
def _inverse_of(p):
    return next(t for t in p["templates"] if t.get("inverted_from"))


def _drop(path):
    def mutate(inv):
        *head, last = path
        node = inv
        for k in head:
            node = node[k]
        node.pop(last)
    return mutate


def _set(path, value):
    def mutate(inv):
        *head, last = path
        node = inv
        for k in head:
            node = node[k]
        node[last] = value
    return mutate


RECIPROCAL_CASES = {
    "primary.record missing": (_drop(["derived", "primary", "record"]), "record"),
    "counts_ratio missing": (_drop(["derived", "counts_ratio"]), "counts_ratio"),
    "ssa_ratio missing": (_drop(["derived", "ssa_ratio"]), "ssa_ratio"),
    "thermo missing": (_drop(["derived", "thermo"]), "thermo"),
    "counts.inverted empty": (_set(["counts", "inverted"], {}), "counts.inverted"),
}
for _field in ("counts_ratio", "ssa_ratio"):
    for _label, _bad in (("zero", 0.0), ("negative", -1.0), ("string", "1.0")):
        RECIPROCAL_CASES[f"{_field} {_label}"] = (_set(["derived", _field], _bad), _field)


def _mutated(payload, mutate):
    # finish re-seals, so the sha256 check cannot be what raises
    p = json.loads(json.dumps(payload))
    mutate(_inverse_of(p))
    return te.finish(p)


@pytest.mark.parametrize("case", sorted(RECIPROCAL_CASES))
def test_an_incomplete_inverted_contract_is_an_emission_error(augmented, case):
    """A reciprocal inverted reverse missing a field ``loaded_templates`` or
    ``weight_at`` reads, or carrying a zero, negative, non-finite or non-numeric
    ratio, is an ``EmissionError`` naming the field (before I-392 it validated,
    then the loader raised a bare ``KeyError``)."""
    mutate, field = RECIPROCAL_CASES[case]
    p = _mutated(augmented, mutate)
    with pytest.raises(te.EmissionError, match=field.replace(".", r"\.")):
        te.validate_payload(p)


@pytest.fixture(scope="module")
def same_side():
    """The ``augmented`` record with a same-side inverted reverse
    (``_same_side_inverse``: ``scale`` only, as ``_inverted_weight`` writes for a
    derived forward) in place of the reciprocal one."""
    payloads = _fixture()
    (p,) = [p for p in payloads if p["record_event_id"].startswith("evt_d89ab32993d5")]
    (src_p,) = [q for q in payloads if q["record_event_id"] == p["reverse_of"]]
    forward = dict(next(t for t in src_p["templates"] if t["key"].startswith(FORWARD_KEY)),
                   family=FAMILY)
    rid = src_p["record_event_id"]
    inv = _same_side_inverse(forward, rid, [{"record": rid, "key": forward["key"]}])
    out = json.loads(json.dumps(p))
    out["templates"].append(inv)
    return te.finish(out)


def test_a_same_side_inverted_reverse_validates(same_side):
    inv = _inverse_of(same_side)
    assert set(inv["derived"]) == {"primary", "scale", "rule"}
    te.validate_payload(same_side)


@pytest.mark.parametrize("bad", [0.0, -1.0, "1.0"])
def test_a_same_side_inverted_reverse_with_a_bad_scale_is_an_emission_error(same_side, bad):
    p = _mutated(same_side, _set(["derived", "scale"], bad))
    with pytest.raises(te.EmissionError, match="scale"):
        te.validate_payload(p)


@pytest.mark.parametrize("field", ["counts_ratio", "ssa_ratio"])
@pytest.mark.parametrize("bad", [float("inf"), float("nan")])
def test_a_non_finite_ratio_cannot_be_sealed(augmented, field, bad):
    """A non-finite ratio never reaches the contract check: the canonical JSON
    the seal hashes refuses it, in ``finish`` and in ``validate_payload``'s seal
    check alike (``validate_payload`` still refuses one, for a caller that
    bypasses the seal)."""
    p = json.loads(json.dumps(augmented))
    _inverse_of(p)["derived"][field] = bad
    with pytest.raises(ValueError, match="JSON compliant"):
        te.finish(p)
    with pytest.raises(ValueError, match="JSON compliant"):
        te.validate_payload(p)
