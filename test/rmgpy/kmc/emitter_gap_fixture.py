"""Extraction script of ``fixtures/i357_emitter_gap.json`` (test support for
``emitterReversePairingGapTest.py``; I-357).

usage: python test/rmgpy/kmc/emitter_gap_fixture.py DECK CATALOG WITNESS_LOG OUT

- ``CATALOG``: the PP template catalog the pp_table kMC runs read
  (``~/runs/pk-i276/final/zeus/pp.catalog.json``, sha256 ea440fbd...).  The
  fixture keeps three of its records, cut to the templates of the minimal case:
  ``9bf40ccf95c4`` (the forward ``18051aac0d0c``), ``7627ca42557e`` (its
  ``reverse_of`` record, which ``derive_weights`` needs loaded to search for
  partners) and ``b6fe3341ac28`` (the two reverse templates ``c7562c0ad1a3``
  and ``d30f453ede1b`` the catalog derives from the forward).
- The catalog keeps no witnesses (no ``maps``/``locality``).  ``WITNESS_LOG``
  (``~/runs/pk-i356/witnesses.stdout.log``) holds the SMILES of the stored
  ``emitted`` witnesses of the forward and of the two reverses, read from the
  emission shard rows that carry the same executable keys; this script
  rebuilds each witness from those SMILES (graph identity, atom ids its own).
- The forward's stored thermo form is not in the catalog; it is the
  ``derived.thermo`` (with ``ssa_ratio``) that the catalog's two derived
  reverses carry from it, which must agree.
- The catalog drops the payload ``direction`` and ``pathway``; ``direction``
  is ``forward`` (own-reverse family), ``pathway`` stays absent.
- ``DECK`` (``~/runs/pk-i276/final/zeus/pp_n3000.py``): the probe states of
  the minimal case, built as ``~/runs/pk-i356/diag_lost.py`` builds them
  (``kernel_rates._Probes``): the declared-type ``radical_interior`` probe of
  25 periods at x = 47 (the radical side) and the declared-type ``chain``
  donors of 1..5 periods, stored as SMILES.  This is the one engine load.

Paths are written relative to the home folder.
"""
import ast
import hashlib
import json
import math
import os
import re
import sys

T = 700.0
FORWARD = ("9bf40ccf95c4", "18051aac0d0c")
REVERSES = (("b6fe3341ac28", "c7562c0ad1a3"), ("b6fe3341ac28", "d30f453ede1b"))
REVERSE_OF_FORWARD = ("7627ca42557e", "f5dbdd90e0b2")
KEEP = {FORWARD[0]: {FORWARD[1]}, REVERSE_OF_FORWARD[0]: {REVERSE_OF_FORWARD[1]},
        REVERSES[0][0]: {k for _r, k in REVERSES}}
# I-356 REPORT.md item 1 (record evt_9bf40ccf95c4..., orientation as_generated); the catalog
# payloads carry no orientation
ORIENTATION = {FORWARD[0]: "as_generated"}
RADICAL_SIDE = ("radical_interior", 25, 47, None)
DONOR_PERIODS = (1, 2, 3, 4, 5)
SCRIPT = "test/rmgpy/kmc/emitter_gap_fixture.py"


def home_relative(path):
    path = os.path.abspath(path)
    home = os.path.expanduser("~")
    return "~" + path[len(home):] if path.startswith(home + os.sep) else path


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def witnesses_from_log(path):
    """{template key[:12]: (reactant SMILES, product SMILES, heavy atoms of each)} of the
    ``emitted`` witnesses in the log."""
    out, current = {}, None
    for line in open(path):
        m = re.match(r"TEMPLATE (\S+):(\w{12})", line)
        if m:
            current = m.group(2)
            continue
        m = re.match(r"\s+WITNESS 'emitted' \[[^\]]*\]: reactants (\[.*\]) -> products (\[.*\])$",
                     line.rstrip("\n"))
        if m and current:
            r, p = (ast.literal_eval(g) for g in m.groups())
            out[current] = ([s for s, _h in r], [s for s, _h in p], [h for _s, h in r],
                            [h for _s, h in p])
    return out


def rows_of_smiles(smiles, start=1):
    """Rows (``template_emission.rows_json`` form) of one state: the molecules of
    ``smiles``, explicit hydrogens, atom ids from ``start``, disjoint."""
    from rmgpy.kmc import rmg_moves as rm
    from rmgpy.kmc import template_emission as te
    from rmgpy.molecule import Molecule
    rows, nxt = {}, start
    for s in smiles:
        mol = Molecule().from_smiles(s)
        for atom in mol.atoms:
            atom.id = nxt
            nxt += 1
        rows.update(rm.molecule_rows(mol))
    return te.rows_json(rows)


def probe_smiles(deck_path, payloads):
    """SMILES and heavy atoms of the minimal case's probe states, built as diag_lost.py does."""
    import numpy as np
    from rmgpy.kmc import kernel_rates as kr
    from rmgpy.kmc import melt_engine as me
    from rmgpy.kmc import rmg_moves as rm
    from rmgpy.kmc import run as krun
    from rmgpy.kmc.declared_chain import ChainGeometry
    spec = krun.read_deck(deck_path).spec
    catalog = me.PayloadCatalog(payloads)
    templates = list(catalog.templates(T))
    geometry = ChainGeometry.of(spec)
    ppu = geometry.d_rep // geometry.period
    window = max(sum(1 for a in t.atoms if a.element != "H") for t in templates)
    bb_per_unit = len(geometry.backbone_keys)
    units_hi = max(2 * kr.EXACT_POINTS + 2,
                   math.ceil((2 * window + kr.EXTRA_UNITS) / bb_per_unit) + 1)
    engine = me.MeltEngine(kr._single_chain_spec(spec, units_hi), catalog, T,
                           np.random.default_rng(0))
    nbb = bb_per_unit // ppu
    n_hi = units_hi * ppu
    probes = kr._Probes(spec, engine, ppu, nbb, 2 * units_hi + 3)
    names = [t.name for t in engine.templates]
    yi = names.index(":".join(FORWARD))

    def built(fam, n, x, tau, chain):
        seg, _feature, entry = probes.entry(fam, n, x, chain=chain, tau=tau)
        state, paths = probes.melt()
        probes.put(state, paths[chain], fam, n, x, tau)
        cid = state.components.component_of(seg[0])
        smiles = rm.molecule_from_rows(me._first_rows(state, cid)).to_smiles()
        heavy = sum(1 for a in state.components.atoms(cid) if state.atoms[a].element != "H")
        sites = {p: sum(len(ss) for (c, pp, _k), ss in entry.sites.items() if c == yi and pp == p)
                 for p in (0, 1)}
        return {"probe": [fam, n, x, tau], "smiles": smiles, "heavy_atoms": heavy,
                "forward_sites_engine": sites}

    return {"n_hi": n_hi, "declared_type": str(probes.declared),
            "radical_side": built(*RADICAL_SIDE, chain=0),
            "donors": [built("chain", m, None, None, chain=1) for m in DONOR_PERIODS]}


def main(argv):
    deck_path, cat_path, wit_path, out_path = argv
    doc = json.load(open(cat_path))
    kept, catalog_derived = [], {}
    for pl in doc["payloads"]:
        rid = pl["record_event_id"][4:16]
        if rid not in KEEP:
            continue
        p = {k: v for k, v in pl.items() if k != "templates"}
        if rid in ORIENTATION:
            p["orientation"] = ORIENTATION[rid]
        # the catalog drops the payload direction; H_Abstraction is its own reverse, so every
        # record runs "forward" (template_emission.record_direction)
        p.setdefault("direction", "forward")
        p["templates"] = []
        for t in pl["templates"]:
            if t["key"][:12] not in KEEP[rid]:
                continue
            t = dict(t)
            d = t.pop("derived", None)       # derive_weights re-derives it from the witnesses
            if d is not None:
                catalog_derived[f"{rid}:{t['key'][:12]}"] = d
            p["templates"].append(t)
        kept.append(p)
    if sorted(p["record_event_id"][4:16] for p in kept) != sorted(KEEP):
        raise SystemExit("a kept record is missing from the catalog")
    wit = witnesses_from_log(wit_path)
    forward_ref = None
    for p in kept:
        rid = p["record_event_id"][4:16]
        for t in p["templates"]:
            k12 = t["key"][:12]
            if (rid, k12) == FORWARD:
                forward_ref = {"record": p["record_event_id"], "key": t["key"]}
            if k12 in wit:
                r, q, rh, qh = wit[k12]
                t["maps"] = {"witnesses": {"emitted": {"r": rows_of_smiles(r), "p": rows_of_smiles(q),
                                                       "r_smiles": r, "p_smiles": q,
                                                       "r_heavy": rh, "p_heavy": qh}}}
                t["locality"] = {"rows": [{"label": "emitted", "status": "ok"}]}
    # the forward's stored thermo, as the catalog's reverses carry it
    forms = {json.dumps({"form": d["thermo"], "ssa_ratio": d["ssa_ratio"]}, sort_keys=True)
             for name, d in catalog_derived.items()
             if tuple(name.split(":")) in REVERSES and d["primary"] == forward_ref}
    if len(forms) != 1:
        raise SystemExit(f"the reverses carry {len(forms)} thermo forms of the forward")
    for p in kept:
        for t in p["templates"]:
            if t["key"] == forward_ref["key"]:
                t["thermo"] = json.loads(forms.pop())
    probes = probe_smiles(deck_path, doc["payloads"])
    out = {
        "issue": "I-357",
        "what": "minimal case of the emitter reverse-pairing gap: forward 9bf40ccf95c4:18051aac0d0c "
                "and the reverses derive_weights pairs with it, b6fe3341ac28:c7562c0ad1a3 and "
                ":d30f453ede1b",
        "provenance": {
            "extraction_script": SCRIPT,
            "catalog": {"path": home_relative(cat_path), "sha256": sha256_file(cat_path),
                        "artifact_sha256": doc["provenance"].get("artifact_sha256"),
                        "database_content_sha256": doc["provenance"].get("database_content_sha256")},
            "witness_log": {"path": home_relative(wit_path), "sha256": sha256_file(wit_path),
                            "note": "SMILES of the stored emitted witnesses (I-356 witnesses.py over "
                                    "the restage-67e emission shard rows with the same executable "
                                    "keys); the witnesses here are rebuilt from them"},
            "deck": {"path": home_relative(deck_path), "sha256": sha256_file(deck_path)},
            "templates_kept": {rid: sorted(keys) for rid, keys in sorted(KEEP.items())},
            "derived_removed": "each kept template's catalog 'derived' block is moved to "
                               "catalog_derived; derive_weights re-derives it",
            "forward_thermo": "the derived.thermo and ssa_ratio the catalog's two reverses carry "
                              "from the forward",
            "orientation": ORIENTATION,
            "direction": "payload 'direction' set to forward (own-reverse family, "
                         "template_emission.record_direction); the catalog drops it",
            "pathway": "absent: the catalog keeps no record pathway, so the channel count of "
                       "derive_weights is not filtered by the record's tree node",
        },
        "forward": forward_ref,
        "catalog_derived": catalog_derived,
        "probes": probes,
        "payloads": kept,
    }
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    print(f"wrote {out_path}: records {[p['record_event_id'][4:16] for p in kept]}; "
          f"templates {[t['key'][:12] for p in kept for t in p['templates']]}; "
          f"radical side {probes['radical_side']}; donors "
          f"{[(d['probe'][1], d['smiles'], d['heavy_atoms'], d['forward_sites_engine']) for d in probes['donors']]}")


if __name__ == "__main__":
    main(sys.argv[1:])
