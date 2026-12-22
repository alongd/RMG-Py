"""Transitions an emitted catalog makes more than once, read at the level of sites.

A transition is what the melt engine fires on one of the declared probe states that
``kernel_rates`` builds: for a unimolecular class, its concrete edits; for a
bimolecular class, the two participant sites (each on its probe state) with the
concrete edits the template makes on them.  The edits name the reacting atoms, so one
transition key fixes the sites, the direction and the products.  Two templates of a
catalog that give one key make that transition twice.  A template that defers to
another leaves it the shared transitions (``melt_engine._suppressed``), and kind pairs
that leak are no transition (``melt_engine._pair_leak``).
"""

import copy
import hashlib
import math
from collections import defaultdict

import numpy as np

from rmgpy.kmc import kernel_rates as kr
from rmgpy.kmc import melt_engine as me
from rmgpy.kmc import window_matcher as wm
from rmgpy.kmc.declared_chain import ChainGeometry
from rmgpy.kmc.melt_state import SetBond, SetRadical


def _edit_key(edits, atom):
    out = []
    for e in edits:
        if isinstance(e, SetBond):
            a, b = sorted((atom(e.a), atom(e.b)), key=repr)
            out.append(("bond", a, b, e.old, e.new))
        elif isinstance(e, SetRadical):
            out.append(("radical", atom(e.atom), e.old, e.new))
        else:
            out.append((type(e).__name__, repr(e)))
    return frozenset(out)


def _probe_states(probes, n_hi):
    types = [None] + sorted(t for t in probes.sr if t != probes.declared)
    states = []
    for tau in types:
        for m in range(1, n_hi + 1):
            states.append(("chain", m, None, tau))
            for family in kr.END_FAMILIES:
                states += [(family, m, x, tau) for x in probes.positions(family, m, tau)]
        for family in kr.INTERIOR_FAMILIES:
            states += [(family, n_hi, x, tau) for x in probes.positions(family, n_hi, tau)]
    return states


def transitions_by_template(payloads, spec, temperature):
    """({transition key: {template name}} over the declared probe states, the
    number of probe states built)."""
    catalog = me.PayloadCatalog(payloads)
    templates = list(catalog.templates(temperature))
    geometry = ChainGeometry.of(spec)
    per_unit = geometry.d_rep // geometry.period
    window = max(sum(1 for a in t.atoms if a.element != "H") for t in templates)
    backbone = len(geometry.backbone_keys)
    units_hi = max(2 * kr.EXACT_POINTS + 2,
                   math.ceil((2 * window + kr.EXTRA_UNITS) / backbone) + 1)
    engine = me.MeltEngine(kr._single_chain_spec(spec, units_hi), catalog, temperature,
                           np.random.default_rng(0))
    n_hi = units_hi * per_unit
    probes = kr._Probes(spec, engine, per_unit, backbone // per_unit, 2 * units_hi + 3)
    made = defaultdict(set)
    sites = defaultdict(lambda: defaultdict(set))
    built = 0
    for state in _probe_states(probes, n_hi):
        family, m, x, tau = state
        try:
            _segment, feature, entry = probes.entry(family, m, x, tau=tau)
        except kr._OffDeclared:
            continue
        built += 1
        feature = set(feature or ())
        for (ci, p, kind), found in entry.sites.items():
            for site in found:
                if not feature or set(site) & feature:
                    sites[ci][(p, kind)].add((state, tuple(site)))
        for ci, (allowed, _leak) in kr._uni_all(entry).items():
            for tr in allowed:
                if not feature or kr._heavy_touched(tr) & feature:
                    made[("uni", state, _edit_key(tr.edits, lambda a: a))].add(ci)
    for ci, by_kind in sites.items():
        cls, t = engine.classes[ci], engine.templates[ci]
        for (p0, k0), first in by_kind.items():
            for (p1, k1), second in by_kind.items():
                if (p0, p1) != (0, 1) or me._suppressed(k0, k1) or me._pair_leak(cls, k0, k1):
                    continue
                for a in first:
                    for b in second:
                        halves = sorted([(a, 0), (b, 1)], key=repr)
                        orders = [halves] if halves[0][0] != halves[1][0] else [halves, halves[::-1]]
                        keys = []
                        for order in orders:
                            mapping = {}
                            for slot, ((state, site), p) in enumerate(order):
                                for template_atom, atom in zip(t.edited[p], site):
                                    mapping[template_atom] = (slot, state, atom)
                            keys.append(_edit_key(wm._concrete_edits(t, mapping), lambda v: v))
                        key = min(keys, key=lambda k: sorted(map(repr, k)))
                        made[("bi", tuple(h[0] for h in halves), key)].add(ci)
    names = [t.name for t in engine.templates]
    return {key: {names[ci] for ci in cis} for key, cis in made.items()}, built


def repeated_transitions(made):
    """{(template names): number of transitions all of them make}, for every
    transition of ``made`` (``transitions_by_template``) two or more templates make."""
    out = defaultdict(int)
    for names in made.values():
        if len(names) > 1:
            out[tuple(sorted(names))] += 1
    return dict(out)


def twin(payloads, record_prefix, defers):
    """``payloads`` and a copy of the payload of record ``evt_<record_prefix>…``
    under new template keys; ``defers``: each copied template defers to its
    original."""
    (original,) = [p for p in payloads if p["record_event_id"][4:].startswith(record_prefix)]
    copied = copy.deepcopy(original)
    copied["record_event_id"] = "evt_twin" + original["record_event_id"][8:]
    for t in copied["templates"]:
        key = t["key"]
        t["key"] = hashlib.sha256(f"twin:{key}".encode()).hexdigest()
        if defers:
            t["defers_to"] = [{"record": original["record_event_id"], "key": key}]
    return payloads + [copied]
