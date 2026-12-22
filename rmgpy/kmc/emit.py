"""Template catalog emission (I-155): a compiled event-set artifact plus a roster
of declared reference systems becomes one versioned, provenance-stamped,
gate-checked ``kmc-template-catalog/1`` file the melt engine can load.

Two steps, both from the command line::

    python -m rmgpy.kmc.emit ARTIFACT ROSTER --database DB --out rows.jsonl
        [--chunk i/n] [--family F]... [--limit N] [--no-contexts] [--legacy-artifact]
        [--prepared DIR] [--resume]
    python -m rmgpy.kmc.emit index ARTIFACT --out INDEX
    python -m rmgpy.kmc.emit prepare ARTIFACT ROSTER --database DB --shards N --out DIR
        [--family F]... [--index INDEX] [--legacy-artifact]
    python -m rmgpy.kmc.emit prepare-plan ARTIFACT ROSTER --database DB --blocks J --run RUN
        [--family F]... [--index INDEX] [--legacy-artifact]
    python -m rmgpy.kmc.emit prepare-block RUN --block j
    python -m rmgpy.kmc.emit prepare-finish RUN --shards N
    python -m rmgpy.kmc.emit assemble ROWS... --out catalog.json [--database DB]
    python -m rmgpy.kmc.emit catalog-set CATALOG... --out SET.json

A one-family artifact (``compile --family F``) emits and assembles into a
complete catalog; ``--family`` naming every family of the artifact is the same
full selection.  ``catalog-set`` ties per-family catalogs into one
``kmc-catalog-set/1`` manifest (``rmgpy.kmc.catalog_set``) that the runner
accepts wherever it accepts catalogs.

**Emit.** For each record (or the shard ``--chunk i/n``: the records whose
artifact ids are ``i::n`` of the artifact's sorted ids, read before anything is
computed, a record certification republished under a new id staying with its
source id): certify the records, match the reference cases of the
roster's systems, ``template_emission.emit_record`` with the production rates
and the reference Kc.  One JSON line per record: the payload plus status,
refusal and timing.  An error is a row (``status: error``), never silent; a
resource error (``resource_errors``) fails the shard instead.  The
first line of a rows file is its header (artifact, database, code, roster and
shard identity, and the partition: the artifact's ids and each assigned
record's source id, from which assembly names every record no shard or two
shards assign).

**Resume (I-321).** A shard killed at any point (a cluster job's wall-time
limit) and run again with ``--resume`` and the same inputs keeps the complete
rows of its ``--out``, when that file's header is this run's own, and emits
only the records after them; the result is the uninterrupted run's rows, the
wall-clock fields aside.  Lines from the first incomplete or out-of-order one
on are dropped (appended to ``<out>.resume-dropped``) and the kept prefix is
rewritten atomically.  A file with another header, or no rows header, is
refused by the keys that differ and left untouched.

**Prepared shards (I-295).** Without ``--prepared`` every shard parses the
whole artifact and certifies every record, so its memory and time are the
whole catalog's.  ``prepare`` (``emit_prepare``) certifies the artifact once,
streaming, in artifact order, and writes each shard's input: its published
records, their certificates and the records they link.  A shard run with
``--prepared DIR`` reads only its input (the artifact's bytes are only
hashed) and emits the same rows.  ``index`` writes the artifact's streaming
index (``artifact_stream``) once, for ``prepare --index``.  ``prepare-plan``,
``prepare-block`` (one process per block, any order) and ``prepare-finish`` are
the same prepare in J blocks (I-304b): finish writes a new generation
directory ``RUN/prepared/<generation>`` (``RUN/current`` points at the last),
the ``--prepared`` directory of the shards.

**Roster.** A JSON file ``{"schema": "kmc-reference-roster/2", "polymer":
<LinearHomopolymerSpec mapping>, "systems": {name: [participant, ...]}}``.  A
participant is ``{"chain": {"owner", "dp", "head", "tail", "radical_unit"}}``
(a chain of the declared repeat unit; ``owner`` names the exact registered provider whose
``END_CHEMISTRIES`` vocabulary owns ``head``/``tail``, ``null`` the artificial H-capped end),
``{"smiles": ...}`` or ``{"adjacency_list": ...}``.  The declared repeat unit is
rebuilt by a declaration provider registered from the embedded polymer; each chain's vocabulary
owner must be registered and declare that repeat unit, or it is refused (``refused:owner``).
A ``kmc-reference-roster/3`` roster holds a declared artifact's compile structures
(``{"declared_chain": ChainSpec}`` participants); a ``kmc-reference-roster/4`` roster those
of an artifact compiled from a schema-v2 (copolymer) declaration, with the pairs its compile
recorded (``{"declared_sequence": SequenceChainSpec}`` participants).

**Binding.** An artifact compiled from a deck carries the declaration's
``chemistry_sha256`` and ``declaration_sha256`` (``rmgpy.kmc.run``) in
``provenance.proxy_source``; the roster's embedded declaration must have the
same ones, or the run is refused (``refused:declaration``) before anything is
built, whatever the flags.  An artifact carrying neither (a compile without a
deck) is refused (``refused:unbound_artifact``) unless ``--legacy-artifact``.
Of the digests that bound, ``chemistry_sha256`` is written into each shard
header and from there into the catalog's ``provenance``, which is how the
runner ties the catalog to a deck.  It is the only one: emission reads the
declaration's chemistry, never its population or transport block, so the
catalog runs on every deck of that chemistry (``run.CHEMISTRY_EXCLUDED``).
Shards bound to different chemistries do not assemble into a complete catalog,
and an unbound emission writes no digest.

**Assemble.** Merge the shards, then ``resolve_collisions``, ``resolve_overlaps``,
``derive_weights``, ``add_inverted_reverses`` (each own-reverse template's inverted reverse,
I-363; counted in ``gates.inverted`` and the ``INVERTED`` log line) and ``check_cycles`` over the
whole set.  The catalog is written even when a gate
fails; ``complete`` is true only when every gate passes and no record errored.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
import traceback
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from itertools import combinations
from pathlib import Path
from typing import Any, Callable, Optional

from rmgpy.kmc import artifact_stream as astream
from rmgpy.kmc import boundaries as b
from rmgpy.kmc.catalog_set import CatalogSetError, build_catalog_set  # noqa: F401
from rmgpy.kmc import template_emission as te
from rmgpy.kmc import windows as win
from rmgpy.kmc.resource_errors import reraise_resource

SCHEMA = "kmc-template-catalog/1"
ROWS_SCHEMA = "kmc-emit-rows/1"
ROSTER_SCHEMA = "kmc-reference-roster/2"
# a declared artifact's roster: its compile structures (``declared_reference_systems``)
ROSTER_SCHEMA_V3 = "kmc-reference-roster/3"
# the roster of an artifact compiled from a schema-v2 (copolymer) declaration:
# its compile structures and the pairs the compile recorded
ROSTER_SCHEMA_V4 = "kmc-reference-roster/4"
# Kept equal to the acceptance harness' labels so that rows of the two agree
# (neither string selects data: the Kc label tags the reference thermo, the
# rate label tags the production-rate provenance)
REFERENCE_THERMO_LABEL = "i147-reference"
REFERENCE_RATES_LABEL = "i138-reference"
PAYLOAD_FIELDS = ("key", "name", "family", "status", "direction", "executable", "weight", "derived",
                  "overrides", "defers_to", "inverted_from")
# the declaration digests an artifact compiled from a deck carries in
# ``provenance.proxy_source`` and a deck or roster must match
BINDING_KEYS = ("chemistry_sha256", "declaration_sha256")
# the one a catalog carries: emission depends on the chemistry fields only
CATALOG_BINDING_KEYS = ("chemistry_sha256",)
HEADER_MATCH = ("schema", "artifact_id", "artifact_sha256", "artifact_records", "families",
                "database_path", "database_head", "database_content_sha256", "code_sha",
                "code_sources_sha256", "code_extensions_sha256", "roster_sha256", "temperatures",
                "selection") + CATALOG_BINDING_KEYS
CYCLE_REFUSED_FRACTION = 0.05
MIDPOINT_THRESHOLD = 0.01     # the harness' gate on the primary-weight midpoint error


# ---------------------------------------------------------------------------
# reference systems from a declaration
# ---------------------------------------------------------------------------
class RosterRefusal(ValueError):
    """A roster participant that cannot be built (``status`` names why)."""

    def __init__(self, status, reason):
        super().__init__(f"{status}: {reason}")
        self.status = status
        self.reason = reason


@dataclass(frozen=True)
class Roster:
    polymer: Any
    systems: dict
    sha256: str
    path: str
    schema: str = ROSTER_SCHEMA
    # v3: the proxy units of the compile whose structures the roster holds
    proxy_units: Optional[int] = None
    # v4: the pair proxies the compile recorded, per depth
    pairs: Optional[dict] = None

    def digests(self) -> dict:
        """The digests of the declaration the roster carries (``run``'s
        ``chemistry_sha256`` and ``declaration_sha256``; a deck of the same
        declaration has the same ones)."""
        from rmgpy.kmc.run import chemistry_sha256, declaration_sha256
        return {"chemistry_sha256": chemistry_sha256(self.polymer),
                "declaration_sha256": declaration_sha256(self.polymer)}


@dataclass
class Participant:
    """One reference participant: the spec the windows machinery reads and the
    builder of its fresh proxy build (a build is made per use, as the
    acceptance harness does)."""

    label: str
    spec: Any
    make: Callable

    def build(self, name):
        return self.make(name)


ROSTER_FIELDS = {ROSTER_SCHEMA: {"schema", "polymer", "systems"},
                 ROSTER_SCHEMA_V3: {"schema", "polymer", "proxy_units", "systems"},
                 ROSTER_SCHEMA_V4: {"schema", "polymer", "proxy_units", "pairs", "systems"}}


def load_roster(path) -> Roster:
    """A roster file.  A v4 roster carries a schema-v2 declaration and every
    other schema a v1 one; the other combination is refused by name."""
    from rmgpy.polymer_spec import (
        is_schema_v2,
        normalized_linear_homopolymer_spec,
        normalized_polymer_spec,
        refuse_schema_v2,
    )
    raw = Path(path).read_bytes()
    data = json.loads(raw)
    schema = data.get("schema") if isinstance(data, dict) else None
    if schema not in ROSTER_FIELDS:
        raise RosterRefusal("refused:roster", f"roster schema must be one of "
                                              f"{sorted(ROSTER_FIELDS)}, got {schema!r}")
    if set(data) != ROSTER_FIELDS[schema]:
        raise RosterRefusal("refused:roster", f"a {schema} roster has exactly "
                                              f"{', '.join(sorted(ROSTER_FIELDS[schema]))}")
    units = data.get("proxy_units")
    if schema == ROSTER_SCHEMA_V3 and (isinstance(units, bool) or not isinstance(units, int)
                                       or units < 2):
        raise RosterRefusal("refused:roster", f"proxy_units must be an integer >= 2, got {units!r}")
    if schema == ROSTER_SCHEMA_V4:
        if isinstance(units, bool) or not isinstance(units, int) or units < 1:
            raise RosterRefusal("refused:roster", f"proxy_units must be an integer >= 1, got "
                                                  f"{units!r}")
        if not is_schema_v2(data["polymer"]):
            raise RosterRefusal("refused:roster", f"a {ROSTER_SCHEMA_V4} roster carries a "
                                                  "schema-v2 declaration; this one is schema v1")
        pairs = data["pairs"]
        if not isinstance(pairs, dict) or not all(
                isinstance(v, list) and all(isinstance(p, list) and len(p) == 2 for p in v)
                for v in pairs.values()):
            raise RosterRefusal("refused:roster", "pairs must map a depth to a list of "
                                                  "participant-name pairs")
        polymer = normalized_polymer_spec(data["polymer"])
    else:
        polymer = normalized_linear_homopolymer_spec(refuse_schema_v2(data["polymer"],
                                                                      "emit.load_roster"))
    systems = data["systems"]
    if not isinstance(systems, dict) or not all(isinstance(v, list) for v in systems.values()):
        raise RosterRefusal("refused:roster", "systems must map a name to a participant list")
    declared_provider(polymer)
    return Roster(polymer, systems, hashlib.sha256(raw).hexdigest(), str(path), schema, units,
                  data.get("pairs"))


LEGACY_ARTIFACT_FLAG = "--legacy-artifact"


class PreparedRefusal(ValueError):
    """A prepared shard input that is not this shard's (``emit_prepare``)."""

    def __init__(self, status, reason):
        super().__init__(f"{status}: {reason}")
        self.status = status
        self.reason = reason


class ArtifactBindingRefusal(ValueError):
    """An artifact that cannot be combined with the given declaration
    (``status`` names why)."""

    def __init__(self, status, reason):
        super().__init__(f"{status}: {reason}")
        self.status = status
        self.reason = reason


def artifact_declaration(artifact: dict) -> dict:
    """The declaration digests the artifact's proxies were built from (empty
    for a compile without a deck: the built-in proxy set or no ``proxy_source``)."""
    provenance = artifact.get("provenance")
    source = provenance.get("proxy_source") if isinstance(provenance, dict) else None
    source = source if isinstance(source, dict) else {}
    return {key: source[key] for key in BINDING_KEYS if key in source}


def bind_artifact(artifact: dict, digests: dict, against: str, legacy_artifact: bool = False) -> tuple:
    """The declaration digests the artifact carries and ``digests`` (those of
    ``against``, a deck or roster) match.  A carried digest that differs is
    refused whatever the flags; an artifact carrying none (a legacy compile)
    is refused unless ``legacy_artifact``, and then binds nothing."""
    carried = artifact_declaration(artifact)
    differ = [f"{key} {str(value)[:16]}... against {str(digests.get(key))[:16]}..."
              for key, value in carried.items() if value != digests.get(key)]
    if differ:
        raise ArtifactBindingRefusal(
            "refused:declaration",
            f"the artifact's declaration digests differ from {against}'s ({'; '.join(differ)}): "
            "the artifact was compiled from another declaration")
    if not carried and not legacy_artifact:
        raise ArtifactBindingRefusal(
            "refused:unbound_artifact",
            f"the artifact carries no declaration digest ({' / '.join(BINDING_KEYS)} in "
            f"provenance.proxy_source), so nothing ties it to {against}'s declaration; pass "
            f"{LEGACY_ARTIFACT_FLAG} to use it unbound")
    return tuple(carried)


def certification_rules(artifact: dict, spec) -> dict:
    """The ``certificates.Certifier`` rules an artifact is certified under:
    for an artifact compiled from a deck (it carries the declaration's
    digests, ``artifact_declaration``), the declaration's own species domain
    (``windows.declared_interim`` over its elements, the domain its windows
    are evaluated under), its depository growth unit and the declared chain
    whose growth sites decide the depository exclusion by construction; for
    a legacy artifact none (the v1 rules).  ``spec`` is the declaration bound
    to the artifact (``bind_artifact``)."""
    if not artifact_declaration(artifact):
        return {}
    if spec is None:
        raise ArtifactBindingRefusal("refused:declaration",
                                     "an artifact compiled from a deck is certified under its "
                                     "declaration, and none was given")
    declared = declared_provider(spec)
    policy = win.declared_interim(declared.declared_elements())
    return {"domain": win.certificate_domain(policy), "repeat": declared.unit_formula(),
            "growth": declared}


def make_certifier(fam, rules: dict, thermo):
    """The record certifier of emission and of the mapping check.  It keeps
    64 channel sets: an artifact's certification revisits its reactant sets
    after other records (one sampled artifact: 790 builds of 165 sets under
    8, half of its initialisation; the same peak memory under 64).  ``thermo``
    (``reference_thermo``; None only where no reaction needs it) decides the
    direction RMG keeps for a family that is its own reverse."""
    from rmgpy.kmc import certificates as cm
    return cm.Certifier(fam, max_channel_sets=64, max_entries=1024, thermo=thermo, **rules)


def reference_thermo(db):
    """The compiler's reference thermo on ``db`` (``SharedThermoAssignment``):
    the certifier's (``make_certifier``), which decides the direction RMG
    keeps for a family that is its own reverse as the compile decided it."""
    from rmgpy.kmc.reference_thermo import SharedThermoAssignment
    return SharedThermoAssignment(db.thermo, REFERENCE_THERMO_LABEL)


def roster_bytes(roster: Roster) -> bytes:
    """Canonical bytes of a reference roster, used for both writing and its
    provenance hash."""
    document = {"schema": roster.schema, "polymer": roster.polymer.as_mapping(),
                "systems": roster.systems}
    if roster.schema in (ROSTER_SCHEMA_V3, ROSTER_SCHEMA_V4):
        document["proxy_units"] = roster.proxy_units
    if roster.schema == ROSTER_SCHEMA_V4:
        document["pairs"] = roster.pairs
    return (json.dumps(document, sort_keys=True, separators=(",", ":")) + "\n").encode()


def declared_roster_units(artifact: dict) -> Optional[int]:
    """The proxy units of an artifact compiled from a deck (its roster is
    built from those compile structures); None for a legacy artifact."""
    if not artifact_declaration(artifact):
        return None
    units = artifact["provenance"]["proxy_source"].get("proxy_units")
    if isinstance(units, bool) or not isinstance(units, int):
        raise RosterRefusal("refused:roster", f"an artifact compiled from a deck carries no "
                                              f"proxy_units in its proxy_source ({units!r})")
    return units


def declared_roster_pairs(artifact: dict) -> Optional[dict]:
    """The pair proxies, per depth, an artifact compiled from a schema-v2
    deck recorded (None: an artifact of a v1 deck or a legacy one)."""
    if not artifact_declaration(artifact):
        return None
    return artifact["provenance"]["proxy_source"].get("pairs")


def check_roster_for_artifact(roster: Roster, artifact: dict) -> None:
    """A declared artifact is emitted against the roster of its own compile
    structures (same proxy units): v3 for a v1 deck, v4 (the same recorded
    pairs too) for a schema-v2 deck; a legacy artifact against a v2 roster;
    refused by name otherwise."""
    units = declared_roster_units(artifact)
    if units is None and roster.schema != ROSTER_SCHEMA:
        raise RosterRefusal("refused:roster", f"a legacy artifact takes a {ROSTER_SCHEMA} roster, "
                                              f"got {roster.schema}")
    pairs = declared_roster_pairs(artifact)
    schema = ROSTER_SCHEMA_V3 if pairs is None else ROSTER_SCHEMA_V4
    if units is not None and (roster.schema != schema or roster.proxy_units != units):
        raise RosterRefusal("refused:roster", f"an artifact compiled from a deck takes the "
                                              f"{schema} roster of its compile structures "
                                              f"at proxy_units {units}, got {roster.schema} at "
                                              f"{roster.proxy_units}")
    if units is not None and pairs is not None and roster.pairs != pairs:
        raise RosterRefusal("refused:roster", "the roster's pairs are not the pairs the artifact's "
                                              "compile recorded")


def declared_reference_systems(spec, units: int, pairs: Optional[dict] = None) -> Roster:
    """The roster of a declared artifact: one system per compile proxy (its
    participants; both orders for two different structures), every chain
    participant its exact witness spec, a monomer an explicit species.  A v1
    declaration gives the v3 roster of
    ``declared_proxies.declared_structures(spec, units)`` (``declared_chain``
    participants); a schema-v2 one the v4 roster of
    ``declared_proxies.sequence_declared_structures(spec, units, pairs)``
    (``declared_sequence`` participants), ``pairs`` the pair proxies its
    compile recorded (``declared_roster_pairs``)."""
    from dataclasses import asdict
    from rmgpy.kmc.declared_proxies import declared_structures, sequence_declared_structures
    from rmgpy.polymer_spec import (
        is_schema_v2,
        normalized_linear_homopolymer_spec,
        normalized_polymer_spec,
    )

    if is_schema_v2(spec):
        if pairs is None:
            raise RosterRefusal("refused:roster", "the roster of a schema-v2 artifact holds the "
                                                  "pairs its compile recorded; none were given")
        spec = normalized_polymer_spec(spec)
        structures, proxies = sequence_declared_structures(spec, units, pairs)
        kind, schema = "declared_sequence", ROSTER_SCHEMA_V4
    else:
        if pairs is not None:
            raise RosterRefusal("refused:roster", "a v1 declaration's roster takes no recorded "
                                                  "pairs")
        spec = normalized_linear_homopolymer_spec(spec)
        structures, proxies = declared_structures(spec, units)
        kind, schema = "declared_chain", ROSTER_SCHEMA_V3
    declared = declared_provider(spec)
    entries = {}
    for name, (witness, build) in structures.items():
        if witness is None:
            entries[name] = _adjacency_entry(build.molecule)
        elif isinstance(witness, win.DeclaredSpec) and witness.provider == declared.name:
            entries[name] = {kind: asdict(witness.chain)}
        else:
            raise RosterRefusal("refused:roster", f"{name}: a compile structure that is not a "
                                                  f"chain of the declaration ({witness!r})")
    systems = {}
    for site_type, names in proxies.items():
        if len(names) == 1:
            systems[f"single:{site_type}"] = [entries[names[0]]]
        else:
            systems[f"pair:{site_type}:left"] = [entries[n] for n in names]
            if len(set(names)) > 1:
                systems[f"pair:{site_type}:right"] = [entries[n] for n in reversed(names)]
    provisional = Roster(spec, systems, "", "", schema, units,
                         None if pairs is None else {k: [list(p) for p in v]
                                                     for k, v in pairs.items()})
    return replace(provisional, sha256=hashlib.sha256(roster_bytes(provisional)).hexdigest())


def write_roster(roster: Roster, path) -> Roster:
    """Write ``roster`` in the emit CLI's input format and return the loaded
    file-backed roster (whose hash is therefore the exact file hash)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(roster_bytes(roster))
    return load_roster(path)


def _adjacency_entry(molecule) -> dict:
    return {"adjacency_list": molecule.to_adjacency_list()}


def centred_radical_unit(dp: int) -> int:
    """The unit of a ``dp``-unit chain the declared compile proxies put
    their interior radical on (``declared_proxies``); the roster offers it too."""
    return dp // 2


def _chain_entry(owner, dp, head=None, tail=None, radical_unit=None) -> dict:
    return {"chain": {"owner": owner, "dp": dp, "head": head, "tail": tail,
                      "radical_unit": radical_unit}}


def _reference_chain_entries(provider, dps, phases, declared=None) -> list:
    """``(label, roster entry, radical)`` for the provider's capped,
    physical-end and interior-radical reference chains."""
    out = []

    def add(label, dp, head=None, tail=None, radical_unit=None):
        entry = _chain_entry(provider.name, dp, head, tail, radical_unit)
        spec = provider.spec_for_declared_provider(
            declared, dp, head, tail, radical_unit)
        participant = Participant(label, spec, lambda name, s=spec: win.build_spec(s, name))
        built = participant.build("reference_check")
        out.append((label, entry, bool(built.molecule.get_radical_count())))

    def add_interior_radical(dp):
        first = None
        for unit in range(dp):
            entry = _chain_entry(provider.name, dp, radical_unit=unit)
            try:
                spec = provider.spec_for_declared_provider(
                    declared, dp, interior_radical=unit)
                built = win.build_spec(spec, "reference_check")
            except (b.BoundaryError, ValueError):
                continue
            rows = dict(b.rows_of_molecule(built.molecule))
            indices = declared.witness_backbone_indices(rows, built.metadata)
            radicals = [atom for atom, row in rows.items()
                        if row[0] != "H" and row[3] and atom in indices]
            if any({indices[atom] - 1, indices[atom] + 1} <=
                   {indices[n] for n, _order in rows[atom][5] if n in indices}
                   for atom in radicals):
                out.append((f"chain:dp{dp}:interior-radical", entry, True))
                first = unit
                break
        # the compile proxies' own interior radical (centred), when it differs
        centred = centred_radical_unit(dp)
        if centred != first:
            try:
                add(f"chain:dp{dp}:interior-radical:centred", dp, radical_unit=centred)
            except (b.BoundaryError, ValueError):
                pass

    end_table = getattr(provider, "END_CHEMISTRIES", {})
    head_ends = tuple(end_table.get("backbone_head", ()))
    tail_ends = tuple(end_table.get("backbone_tail", ()))
    radical_ends = set(getattr(provider, "RADICAL_END_CHEMISTRIES", ()))
    alkene_ends = set(getattr(provider, "ALKENE_END_CHEMISTRIES", ()))
    closed_head = next((end for end in head_ends
                        if end not in radical_ends | alkene_ends), None)
    closed_tail = next((end for end in tail_ends
                        if end not in radical_ends | alkene_ends), None)
    for dp in dps:
        add(f"chain:dp{dp}:capped", dp)
        if phases and closed_head is not None and closed_tail is not None:
            add(f"chain:dp{dp}:declared", dp, "declared", "declared")
            for end in head_ends:
                if end in radical_ends:
                    add(f"chain:dp{dp}:end-radical:head:{end}", dp, end, closed_tail)
                elif end in alkene_ends:
                    add(f"chain:dp{dp}:alkene:head:{end}", dp, end, closed_tail)
            for end in tail_ends:
                if end in radical_ends:
                    add(f"chain:dp{dp}:end-radical:tail:{end}", dp, closed_head, end)
                elif end in alkene_ends:
                    add(f"chain:dp{dp}:alkene:tail:{end}", dp, closed_head, end)
        add_interior_radical(dp)
    if phases:
        for label, dp, head, tail, radical_unit in provider.reference_special_declarations():
            add(f"chain:special:{label}", dp, head, tail, radical_unit)
    return out


def _reference_small_entries(spec, small) -> list:
    """``(label, roster entry, radical, declared)`` for built-ins and the
    declaration's physical small species."""
    if small is False:
        return []
    selected = None if small is True else set(small)
    declared = {name: graph for name, graph, _disposition in spec.small_species}
    collisions = sorted(set(declared) & {"H", "H2"})
    if collisions:
        raise RosterRefusal("refused:small_name_collision",
                            f"declared small species shadow built-ins: {collisions}")
    out = []
    builtins = {
        "H": "1 H u1 p0 c0\n",
        "H2": "1 H u0 p0 c0 {2,S}\n2 H u0 p0 c0 {1,S}\n",
    }
    for name, adjacency in builtins.items():
        if selected is None or name in selected:
            out.append((f"small:{name}", {"adjacency_list": adjacency}, name == "H", False))
    for name, graph in declared.items():
        if selected is not None and name not in selected:
            continue
        molecule = graph.to_legacy_molecule({})
        molecule.multiplicity = graph.multiplicity
        out.append((f"small:{name}", _adjacency_entry(molecule),
                    bool(molecule.get_radical_count()), True))
    return out


def reference_systems(spec, provider, *, dps=(1, 2, 3, 8), phases=True,
                      small=True, monomer=True, molecularity=frozenset((1, 2))) -> Roster:
    """Generate an emit roster solely from a chain declaration and provider.

    Singles cover every requested chain length and end role.  Bimolecular
    systems contain every ordered radical pair (including two copies for
    identical species), both orders of chain plus H or a declared small
    species, and both orders of chain plus the provider-built monomer.
    """
    from rmgpy.polymer_spec import normalized_linear_homopolymer_spec, refuse_schema_v2
    spec = normalized_linear_homopolymer_spec(refuse_schema_v2(spec, "emit.reference_systems"))
    declared = declared_provider(spec)
    provider = declared if provider is None else provider
    dps = tuple(dps)
    if not dps or any(isinstance(dp, bool) or not isinstance(dp, int) or dp < 1 for dp in dps):
        raise RosterRefusal("refused:roster", f"reference DPs must be positive integers: {dps!r}")
    molecularity = frozenset(molecularity)
    if not molecularity <= {1, 2} or not molecularity:
        raise RosterRefusal("refused:roster", "molecularity must contain 1, 2, or both")

    chains = _reference_chain_entries(provider, dps, bool(phases), declared)
    small_entries = _reference_small_entries(spec, small)
    participants = [(label, entry, radical, "chain") for label, entry, radical in chains]
    participants += [(label, entry, radical, "declared-small" if declared else "small")
                     for label, entry, radical, declared in small_entries]

    monomer_item = None
    if monomer:
        try:
            molecule = provider.reference_monomer(spec)
        except b.BoundaryError as error:
            raise RosterRefusal("refused:monomer", str(error)) from error
        if molecule is not None:
            monomer_item = ("monomer", _adjacency_entry(molecule),
                            bool(molecule.get_radical_count()), "monomer")
            participants.append(monomer_item)

    systems = {}
    if 1 in molecularity:
        for label, entry, _radical, _kind in participants:
            systems[f"single:{label}"] = [entry]
    if 2 in molecularity:
        chains = [item for item in participants if item[3] == "chain"]
        radicals = [item for item in chains if item[2]]
        for radical in radicals:
            for chain in chains:
                prefix = f"pair:radical:{radical[0]}:{chain[0]}"
                systems[f"{prefix}:left"] = [radical[1], chain[1]]
                systems[f"{prefix}:right"] = [chain[1], radical[1]]
        h_item = next((item for item in participants if item[0] == "small:H"), None)
        for chain in [item for item in participants if item[3] == "chain"]:
            if h_item is not None:
                systems[f"pair:H:{chain[0]}:left"] = [chain[1], h_item[1]]
                systems[f"pair:H:{chain[0]}:right"] = [h_item[1], chain[1]]
            for species in [item for item in participants if item[3] == "declared-small"]:
                systems[f"pair:{species[0]}:{chain[0]}:left"] = [chain[1], species[1]]
                systems[f"pair:{species[0]}:{chain[0]}:right"] = [species[1], chain[1]]
            if monomer_item is not None:
                systems[f"pair:monomer:{chain[0]}:left"] = [chain[1], monomer_item[1]]
                systems[f"pair:monomer:{chain[0]}:right"] = [monomer_item[1], chain[1]]

    provisional = Roster(spec, systems, "", "")
    raw = roster_bytes(provisional)
    return Roster(spec, systems, hashlib.sha256(raw).hexdigest(), "")


def _normal_graph(graph):
    """(atom label by key, bond order by key pair, port atom by name) of a graph
    declaration with explicit single-bonded terminal H atoms folded into their
    neighbour's hydrogen count."""
    ports = {name: port.atom for name, port in graph.ports}
    edges = defaultdict(dict)
    for bond in graph.bonds:
        left, right = bond.atoms
        edges[left][right] = bond.order
        edges[right][left] = bond.order
    hydrogens = {atom.key: atom.hydrogens for atom in graph.atoms}
    folded = set()
    for atom in graph.atoms:
        if (atom.element == "H" and atom.isotope == -1 and atom.key not in ports.values()
                and len(edges[atom.key]) == 1 and atom.radical_electrons == 0):
            (other, order), = edges[atom.key].items()
            if order == 1.0:
                hydrogens[other] += 1
                folded.add(atom.key)
    labels = {a.key: (a.element, a.isotope, a.charge, a.radical_electrons, hydrogens[a.key])
              for a in graph.atoms if a.key not in folded}
    bonds = {k: {o: v for o, v in edges[k].items() if o not in folded} for k in labels}
    return labels, bonds, ports


def isomorphic(first, second) -> bool:
    """Whether two graph declarations are the same repeat unit: a bijection of
    atoms preserving element, isotope, charge, radicals, hydrogen count, bond
    orders, and the head and tail ports."""
    (la, ba, pa), (lb, bb, pb) = _normal_graph(first), _normal_graph(second)
    if set(pa) != set(pb) or len(la) != len(lb) or sorted(la.values()) != sorted(lb.values()):
        return False
    if any(first_port.bond_order != second_port.bond_order for (_n, first_port), (_m, second_port)
           in zip(first.ports, second.ports)):
        return False
    order, seen = [], set()
    stack = [pa["head"]]
    while stack:
        key = stack.pop()
        if key not in seen:
            seen.add(key)
            order.append(key)
            stack.extend(sorted(set(ba[key]) - seen, reverse=True))
    if len(order) != len(la):
        return False

    def extend(index, mapping, used):
        if index == len(order):
            return True
        key = order[index]
        for candidate in sorted(lb):
            if candidate in used or lb[candidate] != la[key]:
                continue
            if index == 0 and candidate != pb["head"]:
                continue
            if len(ba[key]) != len(bb[candidate]):
                continue
            if any(mapping[other] not in bb[candidate] or bb[candidate][mapping[other]] != order_
                   for other, order_ in ba[key].items() if other in mapping):
                continue
            if sum(1 for other in ba[key] if other in mapping) != \
                    sum(1 for other in bb[candidate] if other in used):
                continue
            mapping[key] = candidate
            used.add(candidate)
            if extend(index + 1, mapping, used):
                return True
            del mapping[key]
            used.discard(candidate)
        return False
    mapping = {}
    if not extend(0, mapping, set()):
        return False
    return mapping[pa["tail"]] == pb["tail"]


def match_provider(graph, declaration=None):
    """The registered provider whose ``REPEAT_UNIT`` is the declared repeat unit,
    preferring the provider of this exact declaration when supplied, or None.

    Only the named providers match by repeat unit alone.  A provider constructed
    for a declaration stays registered for the life of the process (its name must
    keep resolving), so matching one by repeat unit would hand a caller whichever
    declaration of that unit the process built before (I-270)."""
    from rmgpy.polymer_spec import GraphDeclaration
    if declaration is not None:
        exact = [provider for provider in b.PROVIDERS.values()
                 if getattr(provider, "spec", None) == declaration]
        if exact:
            return min(exact, key=lambda provider: provider.name)
    for name in sorted(name for name, provider in b.PROVIDERS.items()
                       if not win._is_declared(provider)):
        unit = getattr(b.PROVIDERS[name], "REPEAT_UNIT", None)
        if unit is not None and isomorphic(
                graph, GraphDeclaration.from_mapping(unit, required_ports=("head", "tail"))):
            return b.PROVIDERS[name]
    return None


def declared_provider(spec):
    """The chain provider owned by this exact normalized declaration: the
    residue-sequence provider of a schema-v2 declaration
    (``declared_sequence``)."""
    from rmgpy.polymer_spec import is_schema_v2
    if is_schema_v2(spec):
        from rmgpy.kmc.declared_sequence import sequence_provider
        return sequence_provider(spec)
    exact = match_provider(spec.repeat_unit, spec)
    if exact is not None and getattr(exact, "spec", None) == spec:
        return exact
    from rmgpy.kmc.declared_chain import DeclaredChainProvider
    return DeclaredChainProvider(spec)


def explicit_build(name, smiles=None, adjacency_list=None):
    """A provider-free build of an explicit small molecule: no ports, one
    repeat coordinate per heavy atom."""
    return b.explicit_species_build(name, smiles=smiles, adjacency_list=adjacency_list)


CHAIN_KEYS = {"owner", "dp", "head", "tail", "radical_unit"}


def _owns_declaration(provider, graph):
    exact = getattr(provider, "spec", None)
    if exact is not None:
        return exact == graph
    unit = getattr(provider, "REPEAT_UNIT", None)
    if unit is None:
        return False
    from rmgpy.polymer_spec import GraphDeclaration
    return isomorphic(graph.repeat_unit,
                      GraphDeclaration.from_mapping(unit, required_ports=("head", "tail")))


def _participant(provider, graph, entry, label):
    if not isinstance(entry, dict) or len(entry) != 1:
        raise RosterRefusal("refused:roster", f"{label}: exactly one of chain, declared_chain, "
                                              "smiles, adjacency_list")
    (kind, value), = entry.items()
    if kind in ("declared_chain", "declared_sequence"):
        # a v3 (v4) participant: the exact chain of the roster's declaration
        from rmgpy.kmc.declared_chain import ChainSpec
        from rmgpy.kmc.declared_sequence import SequenceChainProvider, SequenceChainSpec
        chain_type = SequenceChainSpec if isinstance(provider, SequenceChainProvider) else ChainSpec
        if kind != ("declared_sequence" if chain_type is SequenceChainSpec else "declared_chain"):
            raise RosterRefusal("refused:roster", f"{label}: a {kind} participant is not a chain "
                                                  "of this roster's declaration")
        try:
            spec = win.DeclaredSpec(provider.name, chain_type.from_mapping(value))
            participant = Participant(label, spec, lambda name, s=spec: win.build_spec(s, name))
            participant.build("roster_check")
        except Exception as error:   # reported as a refusal, never dropped
            reraise_resource(error)
            raise RosterRefusal("refused:variant", f"{label}: {type(error).__name__}: {error}")
        return participant
    if kind == "chain":
        if not isinstance(value, dict) or not {"owner", "dp"} <= set(value) or \
                set(value) - CHAIN_KEYS:
            raise RosterRefusal("refused:roster", f"{label}: a chain declares owner, dp and "
                                                  f"optionally head, tail, radical_unit")
        owner_name = value["owner"]
        if not isinstance(owner_name, str) or not owner_name:
            raise RosterRefusal("refused:owner", f"{label}: owner must be a non-empty name")
        owner = b.PROVIDERS.get(owner_name)
        if owner is None:
            raise RosterRefusal("refused:owner", f"{label}: vocabulary owner {owner_name!r} "
                                                 "is not registered")
        if not _owns_declaration(owner, graph):
            raise RosterRefusal("refused:owner", f"{label}: vocabulary owner {owner_name!r} "
                                                 "does not declare this roster's repeat unit")
        try:
            spec = owner.spec_for_declared_provider(
                provider, value["dp"], value.get("head"), value.get("tail"),
                value.get("radical_unit"))
            participant = Participant(label, spec, lambda name, s=spec: win.build_spec(s, name))
            participant.build("roster_check")
        except RosterRefusal:
            raise
        except Exception as error:   # reported as a refusal, never dropped
            reraise_resource(error)
            raise RosterRefusal("refused:variant", f"{label}: {type(error).__name__}: {error}")
        return participant
    if kind in ("smiles", "adjacency_list"):
        try:
            def make(name, kind=kind, value=value):
                return explicit_build(name, **{kind: value})
            make("roster_check")
        except Exception as error:
            reraise_resource(error)
            raise RosterRefusal("refused:variant", f"{label}: {type(error).__name__}: {error}")
        return Participant(label, ("small", kind, value), make)
    raise RosterRefusal("refused:roster", f"{label}: unknown participant kind {kind!r}")


def build_reference_systems(roster: Roster):
    """(systems, refusals): ``systems`` maps a name to its participants; a
    system with a refused participant is left out and each refusal is a row
    (``kind: roster_refusal``, system, participant, status, reason)."""
    from rmgpy.polymer_spec import GraphDeclaration  # noqa: F401  (documents the declaration)
    provider = declared_provider(roster.polymer)
    systems, refusals = {}, []
    for name, entries in roster.systems.items():
        built, bad = [], []
        for index, entry in enumerate(entries):
            try:
                built.append(_participant(provider, roster.polymer, entry,
                                          f"{name}[{index}]"))
            except RosterRefusal as error:
                bad.append({"kind": "roster_refusal", "system": name, "participant": index,
                            "status": error.status, "reason": error.reason})
        if bad:
            refusals.extend(bad)
        elif built:
            systems[name] = built
        else:
            refusals.append({"kind": "roster_refusal", "system": name, "participant": None,
                             "status": "refused:roster", "reason": "an empty system"})
    return systems, refusals


# ---------------------------------------------------------------------------
# emission (the acceptance harness' path, on declared systems)
# ---------------------------------------------------------------------------
def load_database(families, path):
    """The compile's own load (``rmgpy.kmc.compile.compile_artifact``)."""
    from rmgpy.data.rmg import RMGDatabase
    from rmgpy.kmc.compiler import prepare_rate_rules
    path = Path(path)
    db = RMGDatabase()
    db.load_kinetics(str(path / "input/kinetics"), reaction_libraries=[], seed_mechanisms=None,
                     kinetics_families=list(families), kinetics_depositories=["training"])
    db.load_thermo(str(path / "input/thermo"), thermo_libraries=["primaryThermoLibrary"],
                   depository=True)
    prepare_rate_rules(db.kinetics, db.thermo)
    return db


def rss_mb():
    try:
        with open("/proc/self/status") as handle:
            for line in handle:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) // 1024
    except OSError:
        pass
    return -1


def molecularity(family, direction):
    from rmgpy.kmc import template_emission as te
    return te._molecularity(family, direction)


def component_formulas(molecules) -> tuple:
    """The element counts of every connected component of ``molecules``,
    sorted: ((element, isotope), count) pairs per component.  Resonance forms,
    the aromatic root and a relabelling keep every atom and every bond, so a
    molecule and each of its forms have the same component formulas."""
    out = []
    for mol in molecules:
        seen = set()
        for start in mol.atoms:
            if id(start) in seen:
                continue
            seen.add(id(start))
            stack, counts = [start], Counter()
            while stack:
                atom = stack.pop()
                counts[(atom.element.symbol, atom.element.isotope)] += 1
                for other in atom.edges:
                    if id(other) not in seen:
                        seen.add(id(other))
                        stack.append(other)
            out.append(tuple(sorted(counts.items())))
    return tuple(sorted(out))


@dataclass(frozen=True)
class CaseFilter:
    """The reference cases some records can read: their keys (``record_key``)
    and, per (family, direction), the component formulas the chosen roster
    participants of a case with one of those keys must have.

    A case of direction ``forward`` has the participants as its template side
    (``template_molecules(witness, "forward")``: the reactant rows, the
    participants' forms); a ``reverse`` case has them as its other side (the
    template side is the generated products).  A case is kept under key K only
    when its sides' species are K's, species are isomorphic modulo resonance
    (``SpeciesKeys``), so the participants' component formulas are those of
    K's template side (forward) or K's other side (reverse): a subset with any
    other formulas yields no kept case and is not enumerated."""

    keys: frozenset
    sides: dict

    def admits(self, family, direction, formulas) -> bool:
        return formulas in self.sides.get((family, direction), ())


def case_filter(certifier, records, species) -> CaseFilter:
    """The ``CaseFilter`` of ``records`` (their keys as ``run_record`` computes
    them).  A record whose key cannot be computed reads no case (``run_record``
    fails on the same call) and adds nothing."""
    keys, sides = set(), defaultdict(set)
    for record in records:
        try:
            key, mols, others = record_parts(certifier, record, species)
        except Exception as error:   # the row reports it
            reraise_resource(error)
            continue
        keys.add(key)
        sides[(key[0], "forward")].add(component_formulas(mols))
        sides[(key[0], "reverse")].add(component_formulas(others))
    return CaseFilter(frozenset(keys), {k: frozenset(v) for k, v in sides.items()})


def participant_formulas(participant) -> tuple:
    """The component formulas of one roster participant's build."""
    molecules, _participants = b.witness_reactants([participant.build("formula")])
    return component_formulas(molecules)


def roster_subsets(fam, systems):
    """(family name, family, direction, chosen participants, subset) for every
    family direction (sorted by name; forward, then reverse when the family
    has one) on every subset of every system's participants of the
    direction's molecularity: the enumeration order of ``reference_cases``."""
    for name, family in sorted(fam.items()):
        directions = ["forward"] + (["reverse"] if family.reverse_template is not None else [])
        for direction in directions:
            n = molecularity(family, direction)
            for participants in systems.values():
                for subset in sorted(set(combinations(range(len(participants)), n))):
                    yield name, family, direction, [participants[i] for i in subset], subset


def subset_formulas(chosen, memo) -> tuple:
    """The component formulas of the participants ``chosen`` (``memo``: per
    participant object)."""
    for p in chosen:
        if id(p) not in memo:
            memo[id(p)] = participant_formulas(p)
    return tuple(sorted(f for p in chosen for f in memo[id(p)]))


def reference_cases(certifier, fam, systems, species, wanted: Optional[CaseFilter] = None):
    """Every member case of every family direction on every subset of every
    system's participants of the direction's molecularity, keyed by (family,
    template-side species, template, other-side species).

    With ``wanted`` only the keys it names are kept, and a subset whose
    participants it does not admit is skipped before ``member_cases``; the
    kept keys' case lists are the unfiltered ones, in the same order (the
    enumeration order is unchanged).  ``stats`` then also counts the subsets
    enumerated and skipped."""
    out = defaultdict(list)
    stats = Counter()
    formulas = {}
    if wanted is not None:
        names = {key[0] for key in wanted.keys}
        fam = {name: family for name, family in fam.items() if name in names}
    for name, family, direction, chosen, subset in roster_subsets(fam, systems):
        if wanted is not None:
            if not wanted.admits(name, direction, subset_formulas(chosen, formulas)):
                stats["subsets_skipped"] += 1
                continue
            stats["subsets_enumerated"] += 1
        builds = [p.build(f"p{k}") for k, p in enumerate(chosen)]
        specs = [p.spec for p in chosen]
        cases = win.member_cases(certifier, family, builds, direction,
                                 label=f"{name}|{direction}|{subset}")
        stats[f"{name}|{direction}"] += len(cases)
        for case in cases:
            mols = win.template_molecules(case.witness, case.direction)
            other = win.template_molecules(
                case.witness, "reverse" if case.direction == "forward" else "forward")
            key = (name, tuple(sorted(species(m) for m in mols)),
                   ";".join(case.pathway), tuple(sorted(species(m) for m in other)))
            if wanted is not None and key not in wanted.keys:
                stats["cases_dropped"] += 1
                continue
            out[key].append((case, specs))
    return out, dict(stats)


def certified_records(records, fam, certifier):
    """The artifact's records as the certified compile publishes them
    (``certify_records`` with ``required``: a required record that does not
    certify is republished refused by status under a new event id).  Returns
    (record dicts in input order, certificate store, replacements old id ->
    new id)."""
    from rmgpy.kmc import certificates as cm
    from rmgpy.kmc.event_record import EventRecord
    records = [EventRecord.from_dict(r) for r in records]
    certified, store, replacements = cm.certify_records(records, fam, certifier, required=True)
    return ([r.to_dict() if hasattr(r, "to_dict") else r for r in certified], store,
            replacements)


def record_certificate(record, store):
    """The stored certificate a certified record references (None: none)."""
    return store.get((record.get("rate_certificate") or {}).get("sha256"))


def record_parts(certifier, record, species):
    """(``record_key``, template-side molecules, other-side molecules)."""
    _side, mols, others = certifier.template_side(record)
    return (record["family"], tuple(sorted(species(m) for m in mols)), record["template"],
            tuple(sorted(species(m) for m in others))), mols, others


def record_key(certifier, record, species):
    """(family, template-side species, template, other-side species): the
    record's channel (members of other channels on the same species and
    template are other sites)."""
    return record_parts(certifier, record, species)[0]


def one_isomorphism(a, b, strict: bool = False) -> Optional[dict]:
    """One isomorphism {atom of a: atom of b} (``find_isomorphism``'s
    semantics at ``strict``), or None.  ``find_isomorphism`` enumerates them
    all, and a chain with k methyls has over 6^k (hydrogen permutations
    alone).  Here RMG's first-match ``is_isomorphic`` decides, then atoms are
    pinned one at a time in breadth-first order, each onto a free neighbour of
    its pinned neighbour's image, kept while the pins stay valid and still
    extend to an isomorphism, so a whole one is reached without backtracking."""
    from rmgpy.molecule.graph import Graph
    if len(a.atoms) != len(b.atoms) or not a.is_isomorphic(b, strict=strict):
        return None
    pins, used = {}, set()
    order, seen = [], set()
    for start in a.atoms:
        if start in seen:
            continue
        seen.add(start)
        queue = [start]
        while queue:
            x = queue.pop(0)
            order.append(x)
            for y in x.edges:
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
    for x in order:
        anchor = next((y for y in x.edges if y in pins), None)
        candidates = list(pins[anchor].edges) if anchor is not None else b.atoms
        for c in candidates:
            if c in used:
                continue
            trial = dict(pins)
            trial[x] = c
            if Graph.is_mapping_valid(a, b, trial, True, strict) and \
                    Graph.is_isomorphic(a, b, trial, False, False, strict):
                pins = trial
                used.add(c)
                break
        else:
            raise ValueError("isomorphic molecules left an atom without an image")
    return pins


def match_sides(mols, proxy) -> Optional[tuple]:
    """(atom-id map, proxy order): each of ``mols`` onto a distinct ``proxy``
    molecule of its size through ``one_isomorphism`` (non-strict), in
    ``mols``' order; None when one has no isomorphic proxy molecule."""
    amap, order = {}, []
    for mr in mols:
        for k, mp in enumerate(proxy):
            if k in order or len(mp.atoms) != len(mr.atoms):
                continue
            found = one_isomorphism(mr, mp)
            if found is not None:
                order.append(k)
                amap.update({a.id: c.id for a, c in found.items()})
                break
        else:
            return None
    return amap, order


def bind(certifier, record, rc, case, owner):
    """``recertify`` the record on the member's template side through an RMG
    isomorphism of the template sides (``windows_acceptance.bind_record``,
    any direction)."""
    from rmgpy.kmc import certificates as cm
    from rmgpy.kmc import windows as win
    _side, mols, _others = certifier.template_side(record)
    proxy = win.template_molecules(case.witness, case.direction)
    matched = match_sides([cm.aromatic_root(m) for m in mols],
                          [cm.aromatic_root(m) for m in proxy])
    if matched is None:
        return {"same_selection": False, "reason": "no isomorphic member fragment"}
    amap, order = matched
    # the member's molecules in the record's reactant order: a certificate
    # mapping's identity carries the reactant index, so an unequal order
    # (the member's components go by least atom id) swaps the roles
    proxy = [proxy[k] for k in order]
    res = certifier.recertify(record, proxy, amap, certificate=rc, rate_owner=owner)
    return {"same_selection": res["same_selection"], "same_support": res["same_support"],
            "refusals": res["refusals"][:2]}


def select_records(records, chunk=None, limit=None, *, artifact_ids=None, replacements=None):
    """The records of shard ``chunk`` ("i/n"), then at most ``limit``.  The
    partition is the artifact's own record ids (``artifact_ids``; default the
    records' source ids), sorted, ``i::n``, so it depends on nothing a shard
    computes: a record certification republished under a new id
    (``replacements``, old id -> new id) is emitted by the shard owning its
    source id, and shards whose certification differed still partition the
    artifact.  In source-id order; every source id has exactly one record."""
    by_source = {}
    for record, source in zip(records, source_ids(records, replacements)):
        if source in by_source:
            raise ValueError(f"refused:partition: two records of source id {source}")
        by_source[source] = record
    ids = sorted(by_source if artifact_ids is None else artifact_ids)
    if set(ids) != set(by_source):
        raise ValueError(f"refused:partition: the certified records are not the artifact's "
                         f"({len(set(ids) - set(by_source))} without a record, "
                         f"{len(set(by_source) - set(ids))} not in the artifact)")
    if chunk:
        k, n = parse_chunk(chunk)
        ids = ids[k::n]
    picked = [by_source[i] for i in ids]
    if limit:
        picked = picked[:limit]
    return picked


def source_ids(records, replacements=None) -> list:
    """The artifact id each record was certified from (``replacements``,
    old id -> new id, undone)."""
    back = {new: old for old, new in (replacements or {}).items()}
    return [back.get(r["event_id"], r["event_id"]) for r in records]


def parse_chunk(chunk):
    if chunk is None:
        return 0, 1
    k, n = (int(x) for x in str(chunk).split("/"))
    if not 0 <= k < n:
        raise ValueError(f"bad chunk {chunk!r}: need 0 <= i < n")
    return k, n


def git_head(path) -> Optional[str]:
    try:
        out = subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True,
                             text=True, timeout=60)
        return out.stdout.strip() or None if out.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def code_sha() -> Optional[str]:
    """HEAD of the code repository, ``-dirty`` when tracked files differ."""
    here = Path(__file__).resolve().parent
    head = git_head(here)
    if head is None:
        return None
    try:
        dirty = subprocess.run(["git", "-C", str(here), "status", "--porcelain", "-uno"],
                               capture_output=True, text=True, timeout=60).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        dirty = ""
    return head + ("-dirty" if dirty else "")


CODE_SOURCE_SUFFIXES = (".py", ".pyx", ".pxd")


def code_sources_sha256(root=None) -> str:
    """sha256 over the sorted relative paths and bytes of every ``.py``,
    ``.pyx`` and ``.pxd`` file under ``root`` (default: the ``rmgpy``
    package, whose code beyond ``rmgpy/kmc`` also decides the chemistry:
    reactions, families, thermo).  The code's identity where git is not
    available (``code_sha`` null).  About 230 files, 8 MB: well under a
    second per shard header or assemble."""
    root = Path(root) if root is not None else Path(__file__).resolve().parent.parent
    digest = hashlib.sha256()
    for path in sorted(p for p in root.rglob("*") if p.suffix in CODE_SOURCE_SUFFIXES
                       and "__pycache__" not in p.parts and p.is_file()):
        digest.update(path.relative_to(root).as_posix().encode("utf-8"))
        digest.update(b"\0")
        digest.update(path.read_bytes())
        digest.update(b"\0")
    return digest.hexdigest()


def code_extensions_sha256(root=None, modules=None) -> Optional[str]:
    """sha256 over the sorted relative paths and bytes of every compiled
    extension module file under ``root`` (default: the ``rmgpy`` package):
    the code that actually runs where sources were edited next to binaries
    built from another revision.  None (unknown) when a loaded ``rmgpy``
    extension module (``modules``, default ``sys.modules``) comes from a file
    outside that set.  About 50 files, 18 MB: well under a second."""
    import importlib.machinery
    import sys
    root = Path(root) if root is not None else Path(__file__).resolve().parent.parent
    suffixes = tuple(importlib.machinery.EXTENSION_SUFFIXES)
    files = sorted(p for p in root.rglob("*") if p.name.endswith(suffixes)
                   and "__pycache__" not in p.parts and p.is_file())
    known = {p.resolve() for p in files}
    for module in list(modules if modules is not None else sys.modules.values()):
        name, path = getattr(module, "__name__", ""), getattr(module, "__file__", None)
        if (name == "rmgpy" or str(name).startswith("rmgpy.")) and path and \
                str(path).endswith(suffixes) and Path(path).resolve() not in known:
            return None
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.relative_to(root).as_posix().encode("utf-8"))
        digest.update(b"\0")
        digest.update(path.read_bytes())
        digest.update(b"\0")
    return digest.hexdigest()


def database_content_sha256(path) -> Optional[str]:
    """The database's content digest (``database_provenance``), known where
    git is not (``database_head`` null); None if the tree cannot be read."""
    from rmgpy.kmc.database_provenance import database_content_digest
    try:
        return database_content_digest(path)[0]
    except (OSError, ValueError):
        return None


class RatesByGrid:
    """``ProductionRates`` per temperature grid (cached): the midpoint check
    regenerates a record's own kinetics on the grid midpoints."""

    def __init__(self, database, families, database_path):
        self.database = database
        self.families = list(families)
        self.database_path = database_path
        self._cache = {}

    def __call__(self, grid):
        grid = tuple(grid)
        if grid not in self._cache:
            self._cache[grid] = te.ProductionRates(
                self.database, self.families, database_path=self.database_path,
                database_sha=REFERENCE_RATES_LABEL, temperature_grid=grid)
        return self._cache[grid]


def midpoint_entries(record, payload, rates_for) -> dict:
    """Per emitted primary template with a weight table, the worst error of the
    runtime interpolation at the grid midpoints against the record's OWN
    kinetics there (the harness' ``midpoint_table``, one record): the weight
    table interpolated linearly in 1/T at (T_i + T_i+1) / 2 against ``ssa * k /
    T_ch`` with ``k`` regenerated at the midpoints for the emitted witness's
    channel.  {key: {status: ok, worst, worst_T, n} or {status: unavailable,
    reason}}; a derived template is not entered (its weight follows from its
    primary's)."""
    out = {}
    for t in payload.get("templates", []):
        if t.get("status") != "emitted" or not t.get("weight") or t.get("derived"):
            continue
        wit = ((t.get("maps") or {}).get("witnesses") or {}).get("emitted")
        lrow = next((r for r in (t.get("locality") or {}).get("rows", [])
                     if r.get("label") == "emitted" and r.get("status") == "ok"), None)
        if record is None or wit is None or lrow is None:
            out[t["key"]] = {"status": "unavailable",
                             "reason": "no emitted witness or record to regenerate on"}
            continue
        if not isinstance(t.get("member_reverse"), bool):
            out[t["key"]] = {"status": "unavailable",
                             "reason": "the template names no generation side for its witness"}
            continue
        temps = t["weight"]["T"]
        mids = tuple((a + b) / 2.0 for a, b in zip(temps, temps[1:]))
        r_rows, p_rows = te.rows_from_json(wit["r"]), te.rows_from_json(wit["p"])
        # the witness is stored in template direction: regenerate on the side
        # the template's own member was generated on
        gen, prods = (p_rows, r_rows) if t["member_reverse"] else (r_rows, p_rows)
        # the regenerated k is the EMITTED witness's, so its own count (the one the
        # weight was calibrated with) is the denominator, not the record's
        tch = (lrow.get("counts") or {}).get("matcher")
        try:
            result = rates_for(mids)(te.RateRequest(record["family"], record["template"],
                                                    record["orientation"], gen, prods))
            if result.problems or tuple(result.temperatures) != mids:
                raise te.EmissionError("; ".join(result.problems) or "grid mismatch")
            truth = te.weight_table(mids, result.k, result.ssa_multiplier, tch)
        except Exception as error:   # reported, never hidden
            reraise_resource(error)
            out[t["key"]] = {"status": "unavailable",
                             "reason": f"{type(error).__name__}: {str(error)[:120]}"}
            continue
        worst, at = 0.0, None
        for T, w in zip(mids, truth):
            err = abs(te._interpolate(temps, t["weight"]["w"], T) / w - 1.0)
            if err > worst:
                worst, at = err, T
        out[t["key"]] = {"status": "ok", "worst": worst, "worst_T": at, "n": len(mids)}
    return out


class Emitter:
    """The emission session of one artifact against a roster's systems."""

    def __init__(self, artifact, database, systems, families=None, contexts=True, polymer=None):
        self.artifact = Path(artifact)
        self.database = Path(database)
        self.systems = systems
        # the roster's declaration: a declared artifact is certified under it
        self.polymer = polymer
        self.only = list(families) if families else None
        self.contexts = contexts
        self.state = {}

    def init(self, prepared=None):
        """Load the database, certify and build the reference cases.  With
        ``prepared`` (``emit_prepare.read_shard``: a shard's records already
        certified with the whole artifact) nothing is parsed or certified, and
        only the reference cases of its own records' keys are built
        (``case_filter``)."""
        from rmgpy.kmc import certificates as cm
        from rmgpy.kmc import channels as chm
        from rmgpy.kmc.reference_thermo import GasPhaseRMGReferenceThermo
        S = self.state
        if prepared is None:
            art = json.loads(self.artifact.read_text())
            S["artifact_records"] = len(art["records"])
            if self.only:
                # one family's records (certified among themselves: a reversed
                # record's rate owner is in its own family)
                art["records"] = [r for r in art["records"] if r["family"] in self.only]
            families = sorted({r["family"] for r in art["records"]})
        else:
            art = prepared.head
            S.update(artifact_records=prepared.artifact_records, artifact_sha256=prepared.sha256)
            families = prepared.families
        t = time.time()
        db = load_database(families, self.database)
        fam = db.kinetics.families
        S.update(db=db, fam=fam, families=families, load_s=round(time.time() - t, 1))
        certifier = make_certifier(fam, certification_rules(art, self.polymer),
                                   reference_thermo(db))
        t = time.time()
        if prepared is None:
            certified, store, replacements = certified_records(art["records"], fam, certifier)
        else:
            certified, store, replacements = prepared.records, prepared.store, \
                prepared.replacements
        del art
        S.update(certify_s=round(time.time() - t, 1), records=certified, store=store,
                 replacements=replacements,
                 by_id={r["event_id"]: r for r in certified}, certifier=certifier)
        species = chm.SpeciesKeys()
        t = time.time()
        if prepared is None:
            cases, stats = reference_cases(certifier, fam, self.systems, species)
        else:
            # a prepared shard builds only the reference cases its own records read
            wanted = case_filter(certifier, prepared.picked, species)
            cases, stats = reference_cases(certifier, fam, self.systems, species, wanted=wanted)
            stats["wanted_keys"] = len(wanted.keys)
        S.update(cases=cases, case_stats=stats, cases_s=round(time.time() - t, 1), species=species,
                 bounds={n: win.span_bound(win.family_constants(f)) for n, f in fam.items()},
                 counter=te.RmgCounter(fam),
                 kc=te.ThermoKc(GasPhaseRMGReferenceThermo(db.thermo, REFERENCE_THERMO_LABEL)),
                 rates=te.ProductionRates(db, families, database_path=self.database,
                                          database_sha=REFERENCE_RATES_LABEL),
                 rates_by_grid=RatesByGrid(db, families, self.database))

    @property
    def records(self):
        return self.state["records"]

    def run_record(self, record):
        from rmgpy.kmc import certificates as cm
        S = self.state
        contexts = self.contexts
        certifier, fam = S["certifier"], S["fam"]
        start, cpu = time.time(), time.process_time()
        rc = record_certificate(record, S["store"])
        row = {"kind": "row", "event_id": record["event_id"][:24], "family": record["family"],
               "orientation": record["orientation"], "template": record["template"][:100],
               "record_status": record["status"], "rate_kind": (record.get("rate_source") or {})
               .get("kind"), "certified": (rc or {}).get("certified")}
        family = fam[record["family"]]
        why = te.upstream_refusal(record, rc, S["by_id"])
        members, member_rows = [], []
        try:
            if why is None:
                key = record_key(certifier, record, S["species"])
                found = S["cases"].get(key, [])
                row["members"] = len(found)
                if found:
                    owner = cm._rate_owner(record, S["by_id"])
                    row["bind"] = bind(certifier, record, rc, found[0][0], owner)
                    if not row["bind"].get("same_selection"):
                        why = f"refused:recertify: {row['bind']}"[:300]
                if why is None:
                    for case, specs in found:
                        out = []
                        keep = []
                        res = win.run_member(certifier, family, case,
                                             bound=S["bounds"][record["family"]],
                                             contexts=contexts, specs=specs, keep=keep,
                                             contexts_out=out)
                        if out:
                            ctx = out[0]
                        elif keep:
                            fp = keep[0]
                            ctx = ((win.ContextResult(tuple((p, None) for p in
                                                            win.b.vector_ports(case.witness)),
                                                      fp.status, fp.reason, fp.witness, fp.window,
                                                      fp.observation, fp),), ())
                        else:
                            ctx = ((), ())
                        members.append((case, res, ctx))
                        member_rows.append({k: res.get(k) for k in (
                            "label", "status", "reason", "window_atoms", "context_classes",
                            "covered", "seconds")})
            if why is not None:
                payload = te.finish({"schema": te.SCHEMA, "status": "refused",
                                     "record_event_id": record["event_id"],
                                     "refusal": {"by": "upstream", "status": te.status_of(why),
                                                 "reason": why}, "templates": [],
                                     "contexts": []})
            else:
                payload = te.emit_record(record, family=family, members=members,
                                         counter=S["counter"], rates=S["rates"],
                                         record_certificate=rc, by_id=S["by_id"],
                                         check_upstream=False, kc=S["kc"])
            row["payload"] = payload
            row["status"] = payload["status"]
            row["refusal"] = (payload.get("refusal") or {}).get("status")
            row["midpoint"] = midpoint_entries(record, payload, S["rates_by_grid"])
        except te.EmissionError as error:
            row.update(status="error", refusal="error:emission", reason=str(error)[:400])
        except Exception as error:   # reported, never hidden
            reraise_resource(error)
            row.update(status="error", refusal="error:exception",
                       reason=traceback.format_exc()[-1500:])
        row["member_rows"] = member_rows
        row["seconds"] = round(time.time() - start, 1)
        row["cpu"] = round(time.process_time() - cpu, 1)
        row["rss_mb"] = rss_mb()
        return row


def shard_header(emitter, roster, refusals, picked, chunk, partial, bound_by=(),
                 artifact_ids=None):
    """The rows file's header.  With ``artifact_ids`` (the ids the shards
    partition) it carries the partition: those ids and the source id of each
    assigned record, so assembly names every record no shard or two shards
    assign."""
    from rmgpy.kmc.compiler import DEFAULT_T_GRID
    S = emitter.state
    artifact = emitter.artifact
    partition = {} if artifact_ids is None else {"partition": {
        "basis": "artifact_event_ids", "artifact_ids": sorted(artifact_ids),
        "sources": source_ids(picked, S.get("replacements"))}}
    sha = S.get("artifact_sha256") or astream.artifact_digest(artifact)[0]
    return {"kind": "header", "schema": ROWS_SCHEMA, "artifact_id": artifact.stem,
            "artifact_sha256": sha,
            "artifact_records": S["artifact_records"], "families": S["families"],
            "database_path": str(emitter.database), "database_head": git_head(emitter.database),
            "database_content_sha256": database_content_sha256(emitter.database),
            "code_sha": code_sha(), "code_sources_sha256": code_sources_sha256(),
            "code_extensions_sha256": code_extensions_sha256(),
            "roster_sha256": roster.sha256,
            "temperatures": [float(t) for t in DEFAULT_T_GRID], "chunk": chunk,
            "selection": "partial" if partial else "all",
            "assigned": [r["event_id"] for r in picked], "roster_refusals": refusals,
            "systems": {n: [p.label for p in ps] for n, ps in emitter.systems.items()},
            **{key: roster.digests()[key] for key in bound_by if key in CATALOG_BINDING_KEYS},
            **partition}


def is_partial_selection(only, limit, artifact_records, selected_records) -> bool:
    """Whether the emitted records are less than the artifact: ``--limit``, or
    ``--family`` selecting fewer records than the artifact holds (a one-family
    artifact, or ``--family`` naming all its families, is the whole artifact)."""
    if limit:
        return True
    return bool(only) and selected_records != artifact_records


class ResumeRefusal(ValueError):
    """A rows file ``--resume`` must not continue: written with another
    header, not a rows file, or changed while it was being resumed."""


@dataclass
class ResumePrefix:
    """What ``resume_prefix`` keeps of an existing rows file: the first
    ``kept`` picked records' rows (``errors`` of them error rows), the bytes to
    keep (``prefix``) and to drop (``dropped``), and the file's ``stat`` when
    it was read (None: no file)."""

    kept: int
    errors: int
    prefix: bytes
    dropped: bytes
    stat: Any


def _is_row_of(line: bytes, record) -> Optional[dict]:
    """The row ``line`` when it is a complete row of ``record``, else None."""
    if not line.endswith(b"\n"):
        return None
    try:
        row = json.loads(line)
    except ValueError:
        return None
    if not isinstance(row, dict) or row.get("kind") != "row":
        return None
    if (row.get("event_id"), row.get("orientation")) != (record["event_id"][:24],
                                                         record["orientation"]):
        return None
    return row


def resume_prefix(out, fixed_lines, picked) -> ResumePrefix:
    """The part of the rows file ``out`` a resumed run keeps: its header and
    roster refusal lines (``fixed_lines``, as this run writes them) and then
    the complete rows of ``picked`` in order, up to the first incomplete or
    out-of-order line.  Refuses (``ResumeRefusal``) a file whose first line is
    not this run's header, naming the header keys that differ.  An absent or
    empty file, or one holding only the start of this run's header, keeps
    nothing."""
    path = Path(out)
    fixed = [line.encode() for line in fixed_lines]
    try:
        stat = path.stat()
    except FileNotFoundError:
        return ResumePrefix(0, 0, b"".join(fixed), b"", None)
    data = path.read_bytes()
    if not data:
        return ResumePrefix(0, 0, b"".join(fixed), b"", stat)
    if not data.endswith(b"\n") and b"\n" not in data and fixed[0].startswith(data):
        # this run's own header cut short: a long header is on disk before the
        # first row flushes the rest
        return ResumePrefix(0, 0, b"".join(fixed), data, stat)
    lines = data.splitlines(keepends=True)
    if lines[0] != fixed[0]:
        try:
            old = json.loads(lines[0]) if lines[0].endswith(b"\n") else None
        except ValueError:
            old = None
        if not isinstance(old, dict) or old.get("kind") != "header":
            raise ResumeRefusal(f"{out}: its first line is not a complete rows header")
        new = json.loads(fixed[0])
        keys = sorted(k for k in set(old) | set(new)
                      if k not in old or k not in new or old[k] != new[k])
        raise ResumeRefusal(f"{out} was written with another header; the keys that differ: "
                            f"{', '.join(keys) or '(none: the same values, other bytes)'}")
    kept, errors, at = 0, 0, len(fixed)
    if lines[:len(fixed)] != fixed:
        at = 1     # a roster refusal line cut short: no row is kept
    else:
        for line in lines[at:]:
            row = kept < len(picked) and _is_row_of(line, picked[kept])
            if not row:
                break
            kept += 1
            errors += row.get("status") == "error"
        at += kept
    prefix = b"".join(fixed) + b"".join(lines[len(fixed):len(fixed) + kept])
    return ResumePrefix(kept, errors, prefix, b"".join(lines[at:]), stat)


def rewrite_prefix(out, resume: ResumePrefix) -> None:
    """Make ``out`` hold exactly ``resume.prefix``: unchanged when it already
    does; else, after checking the file is as ``resume_prefix`` read it, the
    dropped bytes appended to ``<out>.resume-dropped`` and the prefix written
    to a temporary file moved onto ``out`` (atomic)."""
    import tempfile
    path = Path(out)
    if resume.stat is not None and not resume.dropped and \
            resume.stat.st_size == len(resume.prefix):
        return
    try:
        now = path.stat()
    except FileNotFoundError:
        now = None
    same = (now is None and resume.stat is None) or (
        now is not None and resume.stat is not None and
        (now.st_ino, now.st_size, now.st_mtime_ns) ==
        (resume.stat.st_ino, resume.stat.st_size, resume.stat.st_mtime_ns))
    if not same:
        raise ResumeRefusal(f"{out} changed while it was being resumed")
    if resume.dropped:
        with open(path.with_name(path.name + ".resume-dropped"), "ab") as dropped:
            dropped.write(resume.dropped)
            dropped.flush()
            os.fsync(dropped.fileno())
    fd, temp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".resume-tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(resume.prefix)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp, path)
    except BaseException:
        if os.path.exists(temp):
            os.unlink(temp)
        raise


def run_emit(args):
    roster = load_roster(args.roster)
    prepared_dir = getattr(args, "prepared", None)
    prepared = None
    # the roster's declaration must be the artifact's, before anything is built
    try:
        if prepared_dir is None:
            artifact = json.loads(Path(args.artifact).read_text())
        else:
            from rmgpy.kmc import emit_prepare
            manifest = emit_prepare.open_manifest(prepared_dir, args.artifact, roster,
                                                  args.database, args.chunk, args.family)
            artifact = manifest["head"]
        bound_by = bind_artifact(artifact, roster.digests(), f"the roster {args.roster}",
                                 args.legacy_artifact)
        check_roster_for_artifact(roster, artifact)
        if prepared_dir is not None:
            prepared = emit_prepare.read_shard(prepared_dir, manifest, args.chunk)
    except (ArtifactBindingRefusal, RosterRefusal, PreparedRefusal) as error:
        print("REFUSED", error, flush=True)
        return 1
    print("BINDING", {"bound_by": list(bound_by), "legacy_artifact": not bound_by}, flush=True)
    # the partition: the artifact's own record ids (of the selected families),
    # read before anything this shard computes
    if prepared is None:
        artifact_ids = [r["event_id"] for r in artifact.get("records", [])
                        if not args.family or r.get("family") in args.family]
    else:
        artifact_ids = prepared.artifact_ids
    del artifact
    systems, refusals = build_reference_systems(roster)
    for refusal in refusals:
        print("ROSTER", json.dumps(refusal), flush=True)
    emitter = Emitter(args.artifact, args.database, systems, families=args.family,
                      contexts=not args.no_contexts, polymer=roster.polymer)
    t0 = time.time()
    if prepared is None:
        emitter.init()
        picked = select_records(emitter.records, args.chunk, args.limit,
                                artifact_ids=artifact_ids,
                                replacements=emitter.state.get("replacements"))
        selected = len(emitter.records)
    else:
        emitter.init(prepared)
        picked = prepared.picked[:args.limit] if args.limit else prepared.picked
        selected = len(artifact_ids)
        del prepared
    header = shard_header(emitter, roster, refusals, picked, args.chunk,
                          partial=is_partial_selection(args.family, args.limit,
                                                       emitter.state["artifact_records"],
                                                       selected),
                          bound_by=bound_by, artifact_ids=artifact_ids)
    print("INIT", {k: emitter.state.get(k) for k in ("load_s", "certify_s", "cases_s", "case_stats")},
          len(emitter.records), "records, selected", len(picked), flush=True)
    errors = 0
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    start, mode = 0, "w"
    if getattr(args, "resume", False):
        fixed = [json.dumps(header, default=str) + "\n"] + \
            [json.dumps(refusal) + "\n" for refusal in refusals]
        try:
            resume = resume_prefix(out, fixed, picked)
            rewrite_prefix(out, resume)
        except ResumeRefusal as error:
            print("REFUSED resume:", error, flush=True)
            return 1
        print(f"RESUME kept={resume.kept} of {len(picked)}", flush=True)
        start, mode, errors = resume.kept, "a", resume.errors
    with open(out, mode) as log:
        if mode == "w":
            log.write(json.dumps(header, default=str) + "\n")
            for refusal in refusals:
                log.write(json.dumps(refusal) + "\n")
        for k, record in enumerate(picked[start:], start):
            row = emitter.run_record(record)
            errors += row["status"] == "error"
            log.write(json.dumps(row, default=str) + "\n")
            log.flush()
            print(f"[{time.time() - t0:6.0f}s] {k + 1}/{len(picked)} {row['event_id'][:16]} "
                  f"{row['family']} {row['orientation']} -> {row['status']} "
                  f"{row.get('refusal') or ''} t={row['seconds']}s rss={row['rss_mb']}MB",
                  flush=True)
    return 1 if errors else 0


# ---------------------------------------------------------------------------
# assembly
# ---------------------------------------------------------------------------
@dataclass
class Services:
    """What the balance functions need from the database."""

    counter: Any
    kc: Any
    # the content digest of the database the counter and thermo come from
    database_content_sha256: Optional[str] = None
    # RMG's production rates (``te.ProductionRates``): the depository overrides
    rates: Any = None


class LazyRates:
    """``te.ProductionRates`` on the services' database, built on first use
    (only a catalog with depository matches asks for a rate)."""

    def __init__(self, db, families, database):
        self.args = (db, families, database)
        self.rates = None

    def __call__(self, request):
        if self.rates is None:
            db, families, database = self.args
            self.rates = te.ProductionRates(db, families, database_path=database,
                                            database_sha=REFERENCE_RATES_LABEL)
        return self.rates(request)


def load_services(database, families):
    from rmgpy.kmc.reference_thermo import GasPhaseRMGReferenceThermo
    db = load_database(families, database)
    return Services(te.RmgCounter(db.kinetics.families),
                    te.ThermoKc(GasPhaseRMGReferenceThermo(db.thermo, REFERENCE_THERMO_LABEL)),
                    database_content_sha256(database), LazyRates(db, families, database))


def dumps(catalog) -> str:
    return json.dumps(catalog, sort_keys=True, indent=1, allow_nan=False) + "\n"


def _canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def read_rows(paths):
    """([(path, header or None, rows)], failures): rows files in a stable order."""
    files, failures = [], []
    for path in paths:
        header, rows, refusals = None, [], []
        for number, line in enumerate(Path(path).read_text().splitlines(), 1):
            if not line.strip():
                continue
            try:
                item = json.loads(line)
            except ValueError as error:
                failures.append(f"{path}:{number}: unreadable row ({error})")
                continue
            kind = item.get("kind")
            if kind == "header":
                if header is not None:
                    failures.append(f"{path}: more than one header")
                header = item
            elif kind == "roster_refusal":
                refusals.append(item)
            else:
                rows.append(item)
        files.append({"path": str(path), "header": header, "rows": rows})
        if header is None:
            failures.append(f"{path}: no shard header (artifact, database, roster and shard "
                            f"identity unknown)")

    def order(f):
        h = f["header"] or {}
        return (parse_chunk(h.get("chunk")) if h else (10 ** 9, 1), _canon(h), f["path"])
    files.sort(key=order)
    return files, failures


def stripped_payloads(payloads):
    """The fields ``loaded_templates`` reads, emitted templates only."""
    out = []
    for p in payloads:
        templates = [{k: t[k] for k in PAYLOAD_FIELDS if k in t}
                     for t in p.get("templates", []) if t.get("status") == "emitted"]
        if templates:
            out.append({"record_event_id": p["record_event_id"], "family": p.get("family"),
                        "reverse_of": p.get("reverse_of"), "templates": templates})
    return sorted(out, key=lambda p: p["record_event_id"])


def _refusal_reason(row):
    payload = row.get("payload") or {}
    if row.get("reason"):
        return row["reason"]
    if (payload.get("refusal") or {}).get("reason"):
        return payload["refusal"]["reason"]
    refused = Counter((t.get("refusal") or {}).get("status") for t in payload.get("templates", [])
                      if t.get("status") == "refused")
    return ", ".join(f"{k} x{v}" for k, v in sorted(refused.items(), key=str)) or None


def midpoint_gate(rows, payloads):
    """Aggregate the rows' midpoint entries over the final emitted templates:
    the worst error, the templates above the threshold, and every template
    whose check is not evaluable (a gate that evaluates nothing must not pass).
    Derived templates are counted ``unavailable`` and not gated, as in the
    harness.  Returns the gate table plus ``failures``."""
    by_record = {(r.get("payload") or {}).get("record_event_id"): r for r in rows if r.get("payload")}
    worst, at, who, n = 0.0, None, None, 0
    unavailable, unverified, failing, failures = Counter(), [], [], []
    for p in payloads:
        rid = p.get("record_event_id") or ""
        entries = (by_record.get(rid) or {}).get("midpoint") or {}
        for t in p.get("templates", []):
            if t.get("status") != "emitted" or not t.get("weight"):
                continue
            name = f"{rid[:16]}:{t['key'][:12]}"
            if t.get("derived"):
                unavailable["derived"] += 1
                continue
            entry = entries.get(t["key"])
            if entry is None:
                unverified.append([name, "no midpoint entry in the row (not computed)"])
            elif entry.get("status") != "ok":
                unverified.append([name, entry.get("reason", "unavailable")])
            else:
                n += 1
                if entry["worst"] > worst:
                    worst, at, who = entry["worst"], entry["worst_T"], name
                if entry["worst"] > MIDPOINT_THRESHOLD:
                    failing.append([name, entry["worst"], entry["worst_T"]])
    for name, error, T in failing:
        failures.append(f"primary-weight midpoint error {error:.3g} > "
                        f"{MIDPOINT_THRESHOLD:.0%} at {T} K ({name})")
    for name, reason in unverified:
        failures.append(f"primary-weight midpoint check not evaluable for {name}: {reason}")
    return {"evaluated": not unverified, "threshold": MIDPOINT_THRESHOLD, "templates": n,
            "worst": worst, "worst_T": at, "worst_template": who, "failing": failing,
            "unverified": unverified, "unavailable": dict(unavailable), "failures": failures}


class AssembleRefused(RuntimeError):
    """Rows that this assemble cannot vouch for: emitted with another code or
    database than the one deriving and checking them here."""


IDENTITY_FIELDS = ("database_content_sha256", "code_sources_sha256", "code_extensions_sha256")


def assembler_identity(database) -> dict:
    """This process's own database content digest and code digest."""
    return {"database_content_sha256": database_content_sha256(database),
            "code_sources_sha256": code_sources_sha256(),
            "code_extensions_sha256": code_extensions_sha256()}


def partition_failures(headers) -> list:
    """Every artifact record no shard assigns, every one two or more shards
    assign, and every assigned source that is not an artifact record, named:
    read from the partition the shard headers carry (``shard_header``: the
    artifact's ids and each assigned record's source id; ids compared on
    their first 24 characters, as ``assigned`` is)."""
    if not all(h.get("partition") for h in headers):
        return ["some shard headers carry the artifact's partition and some do not"]
    ids = {_canon(sorted(i[:24] for i in h["partition"]["artifact_ids"])) for h in headers}
    if len(ids) > 1:
        return ["shard headers disagree on the artifact's record ids"]
    artifact = set(json.loads(ids.pop()))
    owners = defaultdict(list)
    for h in headers:
        for source in h["partition"]["sources"]:
            owners[source[:24]].append(str(h.get("chunk")))
    out = [f"record {i} is assigned by no shard" for i in sorted(artifact - set(owners))]
    out += [f"record {i} is assigned by {len(chunks)} shards ({', '.join(chunks)})"
            for i, chunks in sorted(owners.items()) if len(chunks) > 1]
    out += [f"record {i} is assigned but is not an artifact record"
            for i in sorted(set(owners) - artifact)]
    return out


def assemble(paths, *, database=None, services=None) -> dict:
    """The catalog of the rows files ``paths`` (see the module docstring).
    Refused (``AssembleRefused``) unless every shard header carries the
    database content digest and the code digest of this process: the
    derivation and the cycle check run here, with this code and database."""
    failures = []
    files, read_failures = read_rows(paths)
    failures += read_failures
    headers = [f["header"] for f in files if f["header"]]
    first = headers[0] if headers else {}
    own = assembler_identity(database or first.get("database_path"))
    for field in IDENTITY_FIELDS:
        theirs = sorted({str(h.get(field)) for h in headers})
        if own[field] is None or any(h.get(field) != own[field] for h in headers):
            raise AssembleRefused(
                f"{field}: the shards were emitted with {theirs}, this assemble runs with "
                f"{own[field]!r}; derivation and the balance check would use other code or data "
                "than the rows record (emit and assemble with the same code and database)")
    if services is not None and \
            getattr(services, "database_content_sha256", None) != own["database_content_sha256"]:
        raise AssembleRefused(
            f"database_content_sha256: the supplied services were built from "
            f"{getattr(services, 'database_content_sha256', None)!r}, this assemble checks "
            f"{own['database_content_sha256']!r}; the balance check would run on another database "
            "than the provenance names")
    for field in HEADER_MATCH:
        values = {_canon(h.get(field)) for h in headers}
        if len(values) > 1:
            failures.append(f"shard headers disagree on {field}: {sorted(values)}")
    # coverage: every shard once, every assigned record a row, the whole artifact assigned
    ns = {parse_chunk(h.get("chunk"))[1] for h in headers}
    complete_coverage = bool(headers)
    if len(ns) > 1:
        failures.append(f"shard counts disagree: {sorted(ns)}")
        complete_coverage = False
    elif ns:
        (n,) = ns
        seen = Counter(parse_chunk(h.get("chunk"))[0] for h in headers)
        missing = [k for k in range(n) if not seen[k]]
        if len(missing) <= 8:
            failures += [f"missing shard {k}/{n}" for k in missing]
        elif missing:
            failures.append(f"missing shards {missing[0]}/{n} .. {missing[-1]}/{n} "
                            f"({len(missing)} of {n})")
        complete_coverage = complete_coverage and not missing
        for k in range(n):
            if seen[k] > 1:
                failures.append(f"duplicate shard {k}/{n} ({seen[k]} files)")
                complete_coverage = False
    if first.get("selection", "all") != "all":
        failures.append("the rows are a partial selection (--family or --limit)")
        complete_coverage = False
    by_id = {}
    for f in files:
        for row in f["rows"]:
            by_id.setdefault(row["event_id"], row)
    assigned = {i[:24] for h in headers for i in h.get("assigned", [])}
    if headers and first.get("selection", "all") == "all" and \
            len(assigned) != first.get("artifact_records"):
        failures.append(f"the shards assign {len(assigned)} of the artifact's "
                        f"{first.get('artifact_records')} records")
        complete_coverage = False
    partitioned = [h for h in headers if h.get("partition")]
    if partitioned:
        named = partition_failures(headers)
        failures += named
        complete_coverage = complete_coverage and not named
    if headers:
        absent = sorted(assigned - set(by_id))
        if absent:
            failures.append(f"{len(absent)} assigned record(s) have no row: {', '.join(absent)}")
            complete_coverage = False
        extra = sorted(set(by_id) - assigned)
        if extra:
            failures.append(f"{len(extra)} row(s) were not assigned to any shard: "
                            f"{', '.join(extra)}")
    roster_refusals = {}
    for f in files:
        for h in ([f["header"]] if f["header"] else []):
            for item in h.get("roster_refusals", []):
                roster_refusals[_canon(item)] = item
    for item in sorted(roster_refusals.values(), key=_canon):
        failures.append(f"roster {item.get('status')}: system {item.get('system')} "
                        f"participant {item.get('participant')}: {item.get('reason')}")
    rows = [by_id[k] for k in sorted(by_id)]
    for row in rows:
        if row.get("status") == "error":
            failures.append(f"error {row['event_id']}: {str(row.get('reason', ''))[:300]}")
    if rows and not any(r.get("status") in ("emitted", "partial") for r in rows):
        failures.append("every record was refused (a vacuous catalog)")

    have = [k for k, r in enumerate(rows) if r.get("payload")]
    payloads = [rows[k]["payload"] for k in have]
    # every key that enters collision resolution (refused copies included): a
    # catalog set compares them across its members (catalog_set)
    entry_keys = sorted({t["key"] for p in payloads for t in p.get("templates", [])
                         if t.get("status") == "emitted"})
    collisions = []
    try:
        merged, collisions = te.resolve_collisions(payloads)
    except Exception as error:    # a split reciprocal pair, a bad weight
        reraise_resource(error)
        # the catalog is refused: unmerged copies would load as independent
        # templates and fail (or fake) every gate after this one
        failures.append(f"catalog consistency: {type(error).__name__}: {error}"[:600])
        have, merged = [], []
    refused_collisions = [c for c in collisions if c["disposition"] != "merged"]
    for c in refused_collisions:
        failures.append(f"{c['disposition']} {c['key'][:16]}: {c['copies']} copies, "
                        f"log10 diameter {c['log10_diameter']} (records {c['records']})")
    overlaps = []
    if merged:
        try:
            merged, overlaps = te.resolve_overlaps(merged)
        except Exception as error:    # two templates would make one transition unchecked
            reraise_resource(error)
            failures.append(f"class overlap: {type(error).__name__}: {error}"[:600])
            have, merged = [], []
    refused_overlaps = [o for o in overlaps if o["disposition"] not in ("covered", "deduplicated")]
    failures += te.overlap_gates(overlaps)
    payloads = merged
    cycle_table = []
    inverted = {"templates": 0, "identical": [], "refused": [], "by_family": {}}
    if payloads:
        try:
            services = services or load_services(database or first.get("database_path"),
                                                 first.get("families", []))
            payloads = te.derive_weights(payloads, counter=services.counter)
            # I-363: each own-reverse template's inverted reverse, before the cycle check
            payloads, inverted = te.add_inverted_reverses(payloads, counter=services.counter)
            failures += te.inverted_gates(inverted)
            payloads, cycle_table = te.check_cycles(payloads, counter=services.counter,
                                                    kc=services.kc, complete=complete_coverage)
        except Exception as error:   # reported, never hidden
            reraise_resource(error)
            failures.append(f"balance check could not run: {type(error).__name__}: "
                            f"{str(error)[:500]}")
    override_table = []
    if payloads:
        # the matched sizes at RMG's depository rate, on the loaded catalog
        try:
            payloads, override_table, override_failures = te.depository_overrides(
                payloads, counter=services.counter, rates=getattr(services, "rates", None),
                kc=services.kc)
            failures += override_failures
        except Exception as error:   # reported, never hidden
            reraise_resource(error)
            failures.append(f"depository overrides could not run: {type(error).__name__}: "
                            f"{str(error)[:500]}")
    for k, payload in zip(have, payloads):
        rows[k]["payload"] = payload
        rows[k]["status"] = payload["status"]
        rows[k]["refusal"] = (payload.get("refusal") or {}).get("status")
    refused_pairs = [r for r in cycle_table if r.get("status") == "refused:cycle"]
    failures += te.cycle_gates(cycle_table, payloads, complete_coverage)
    if cycle_table and len(refused_pairs) > CYCLE_REFUSED_FRACTION * len(cycle_table):
        failures.append(f"more than {CYCLE_REFUSED_FRACTION:.0%} of the loaded reciprocal pairs are "
                        f"refused by the cycle check: {len(refused_pairs)} of {len(cycle_table)}")
    calibration = []
    for row in rows:
        p = row.get("payload") or {}
        for where, cal in [("record", p.get("calibration"))] + \
                [(f"template {t.get('key', '')[:12]}", t.get("calibration"))
                 for t in p.get("templates", []) if t.get("status") == "emitted"]:
            for c in cal or []:
                calibration.append(c)
                if not c.get("ok"):
                    failures.append(f"calibration {row['event_id']} {where} at {c.get('T')} K: {c}")
    checked = [r for r in cycle_table if r.get("status") != "not_evaluable" and r.get("rows")]
    balance = {
        "calibration_rows": len(calibration),
        "calibration_max_relative_error": max([c["relative_error"] for c in calibration
                                               if c.get("relative_error") is not None], default=None),
        "calibration_ok": all(c.get("ok") for c in calibration),
        "worst_ratio_error": max([r["max_ratio_error"] for r in checked], default=None),
        "worst_grid_error": max([r.get("max_grid_error", 0.0) for r in cycle_table], default=0.0),
        "worst_offgrid_error": max([r.get("max_offgrid_error", 0.0) for r in cycle_table],
                                   default=0.0),
        "self_inverse_templates": sum(1 for p in payloads for t in p.get("templates", [])
                                      if t.get("status") == "emitted" and t.get("self_inverse"))}
    midpoint = midpoint_gate(rows, payloads)
    failures += midpoint.pop("failures")
    out_payloads = stripped_payloads(payloads)
    expected = sum(1 for p in payloads for t in p.get("templates", [])
                   if t.get("status") == "emitted")
    temperatures = [float(t) for t in first.get("temperatures", [])]
    round_trip = {"temperatures": len(temperatures), "templates": expected, "ok": True}
    for T in temperatures:
        try:
            loaded = len(te.loaded_templates(out_payloads, T))
        except Exception as error:
            reraise_resource(error)
            round_trip["ok"] = False
            failures.append(f"round trip at {T} K: {type(error).__name__}: {str(error)[:300]}")
            break
        if loaded != expected:
            round_trip["ok"] = False
            failures.append(f"round trip at {T} K loads {loaded} templates, rows emitted {expected}")
            break
    if not temperatures:
        round_trip["ok"] = False
        failures.append("round trip: no provenance temperatures")
    completeness = defaultdict(Counter)
    refusals = []
    for row in rows:
        completeness[f"{row.get('family')}|{row.get('orientation')}"][row.get("status")] += 1
        if row.get("status") != "emitted":
            full = (row.get("payload") or {}).get("record_event_id") or row["event_id"]
            refusals.append({"record_event_id": full, "family": row.get("family"),
                             "orientation": row.get("orientation"), "status": row.get("status"),
                             "refusal": row.get("refusal"), "reason": _refusal_reason(row)})
    completeness = {k: {s: v.get(s, 0) for s in ("emitted", "partial", "refused", "error")}
                    for k, v in sorted(completeness.items())}
    failures = list(dict.fromkeys(failures))
    return {
        "schema": SCHEMA,
        "provenance": {k: first.get(k) for k in (
            "artifact_id", "artifact_sha256", "artifact_records", "database_path", "database_head",
            "database_content_sha256", "code_sha", "code_sources_sha256",
            "code_extensions_sha256", "roster_sha256",
            "families", "temperatures", "systems")} |
                      {key: first[key] for key in CATALOG_BINDING_KEYS if key in first},
        "payloads": out_payloads,
        "refusals": refusals,
        "gates": {
            "collisions": {"keys": len(collisions),
                           "merged": len(collisions) - len(refused_collisions),
                           "refused": len(refused_collisions),
                           "copies": sum(c["copies"] for c in collisions),
                           "tolerance_log10": te.LOCALITY_TOLERANCE_LOG10,
                           "entry_keys": entry_keys},
            "overlaps": {"components": len(overlaps),
                         "covered": sum(len(o["covered"]) for o in overlaps),
                         "deduplicated": sum(1 for o in overlaps
                                             if o["disposition"] == "deduplicated"),
                         "refused": len(refused_overlaps),
                         "named": sum(1 for o in refused_overlaps if o.get("named")),
                         "table": overlaps},
            "cycles": {"pairs": len(cycle_table), "refused": len(refused_pairs),
                       "not_evaluable": len(te.cycle_not_evaluable(cycle_table)),
                       "by_status": dict(Counter(r.get("status") for r in cycle_table))},
            "balance": balance,
            "inverted": {"templates": inverted["templates"],
                         "identical": len(inverted["identical"]),
                         "refused": len(inverted["refused"]),
                         "by_family": dict(inverted["by_family"]),
                         "refusals": inverted["refused"]},
            "overrides": {"overrides": len(override_table),
                          "refused": sum(1 for r in override_table if r.get("status") != "ok"),
                          "table": override_table},
            "round_trip": round_trip,
            "coverage": {"complete": complete_coverage, "rows": len(rows),
                         "assigned": len(assigned)},
            "midpoint": midpoint,
            "failures": failures},
        "completeness": completeness,
        "complete": not failures,
    }


def run_assemble(args):
    services = None
    try:
        catalog = assemble(args.rows, database=args.database, services=services)
    except AssembleRefused as error:
        print("REFUSED", error, flush=True)
        return 1
    Path(args.out).write_text(dumps(catalog))
    print("CATALOG", args.out, "complete" if catalog["complete"] else "INCOMPLETE",
          len(catalog["payloads"]), "payloads", flush=True)
    inv = catalog["gates"]["inverted"]
    print("INVERTED", inv["templates"], "derived reverses (inverted_from),", inv["identical"],
          "identical to a loaded template,", inv["refused"], "refused", inv["by_family"],
          flush=True)
    for failure in catalog["gates"]["failures"]:
        print("GATE", failure, flush=True)
    return 0 if catalog["complete"] else 1


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "assemble":
        parser = argparse.ArgumentParser(prog="python -m rmgpy.kmc.emit assemble")
        parser.add_argument("rows", nargs="+", help="rows files (shards) of one artifact")
        parser.add_argument("--out", required=True)
        parser.add_argument("--database", default=None,
                            help="RMG-database path for the balance check (default: the "
                                 "shard headers')")
        return run_assemble(parser.parse_args(argv[1:]))
    if argv and argv[0] == "index":
        parser = argparse.ArgumentParser(prog="python -m rmgpy.kmc.emit index")
        parser.add_argument("artifact")
        parser.add_argument("--out", required=True)
        args = parser.parse_args(argv[1:])
        index = astream.build_index(args.artifact)
        astream.write_index(index, args.out)
        print("INDEX", args.out, len(index.entries), "records", index.size, "bytes",
              index.sha256, f"rss={rss_mb()}MB", flush=True)
        return 0
    if argv and argv[0] == "prepare":
        from rmgpy.kmc import emit_prepare
        return emit_prepare.main(argv[1:])
    if argv and argv[0] in ("prepare-plan", "prepare-block", "prepare-finish"):
        from rmgpy.kmc import emit_prepare
        return {"prepare-plan": emit_prepare.main_plan, "prepare-block": emit_prepare.main_block,
                "prepare-finish": emit_prepare.main_finish}[argv[0]](argv[1:])
    if argv and argv[0] == "catalog-set":
        parser = argparse.ArgumentParser(prog="python -m rmgpy.kmc.emit catalog-set")
        parser.add_argument("catalogs", nargs="+", help="one kmc-template-catalog/1 file per family")
        parser.add_argument("--out", required=True)
        args = parser.parse_args(argv[1:])
        try:
            doc = build_catalog_set(args.catalogs, args.out)
        except CatalogSetError as error:
            print("REFUSED", error, flush=True)
            return 1
        print("CATALOG-SET", args.out, len(doc["catalogs"]), "catalogs,",
              len(doc["dependencies"]), "dependencies", flush=True)
        return 0
    parser = argparse.ArgumentParser(prog="python -m rmgpy.kmc.emit")
    parser.add_argument("artifact")
    parser.add_argument("roster")
    parser.add_argument("--database", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--chunk", default=None, help="i/n: records i::n of the sorted list")
    parser.add_argument("--family", action="append", default=None,
                        help="only these families' records (repeatable; a partial catalog unless "
                             "they are all the artifact's records)")
    parser.add_argument("--limit", type=int, default=None, help="at most N records (a partial catalog)")
    parser.add_argument("--no-contexts", action="store_true")
    parser.add_argument(LEGACY_ARTIFACT_FLAG, action="store_true",
                        help="emit an artifact that carries no declaration digest (a compile "
                             "without --deck) against the roster's declaration, unbound")
    parser.add_argument("--prepared", default=None,
                        help="the directory emit prepare wrote: read this shard's certified "
                             "records from it instead of parsing and certifying the artifact")
    parser.add_argument("--resume", action="store_true",
                        help="keep the complete rows of an existing --out written with this "
                             "run's header and emit only the records after them; refuse a "
                             "file with another header")
    return run_emit(parser.parse_args(argv[1:] if argv and argv[0] == "run" else argv))


if __name__ == "__main__":
    sys.exit(main())
