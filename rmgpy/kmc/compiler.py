"""Offline compilation of RMG family reactions into kMC rewrite records.

The compiler asks RMG's public ``generate_reactions_from_families`` API for
merged reaction paths and serializes their graphs and kinetics as a stable,
content-addressed JSON artifact.  Owner-approved J-ring capture channels use
frozen reactions and kinetics reconstructed from their archived RMG runs.
"""

from __future__ import annotations

import copy
from contextlib import contextmanager
from contextvars import ContextVar
import hashlib
import json
import logging
import math
import os
import subprocess
import tempfile
import threading
import time
from dataclasses import dataclass, field, replace
from itertools import combinations, permutations, product
from pathlib import Path
from typing import Any, Iterable, Sequence
from types import SimpleNamespace

from rmgpy.kmc.atom_map import extract_atom_map
from rmgpy.kmc.barrier_e0 import BarrierE0Error, FixedBBarrierE0Provider
from rmgpy.kmc.boundaries import PROVIDERS as BOUNDARY_PROVIDERS, ps_structure_specs
from rmgpy.kmc.event_record import EventRecord, same_species, ssa_multiplier_for
from rmgpy.kmc.kinetics_library import (
    load_plpsec_entry,
    matches_head_to_tail,
    plpsec_rate_table,
)
from rmgpy.kmc.proxy_padding import (
    BoundaryPort,
    PaddingLimitExceeded,
    ReactionNotPaddable,
    RepeatUnitGraph,
    pad_reaction_witness,
    pad_reaction_witness_verified,
)
from rmgpy.kmc.resource_errors import reraise_resource
from rmgpy.kmc.reference_thermo import (
    FROZEN_THERMO_PROPERTY,
    GasPhaseRMGReferenceThermo,
    ReferenceThermoProvider,
    SharedThermoAssignment,
    ThermoUnavailable,
)
from rmgpy.kmc.database_provenance import database_provenance
from rmgpy.kmc.database_provenance import (
    DATABASE_IDENTITY_KEYS,
    check_database_identity,
    reject_external_library_paths,
)
from rmgpy.kinetics.arrhenius import ArrheniusBM, ArrheniusEP
from rmgpy.kinetics.model import get_rate_coefficient_units_from_reaction_order
from rmgpy.exceptions import ActionError


_PAIR_MOLECULE_CACHE = ContextVar("pair_molecule_cache", default=None)
# id(molecule) -> (molecule, atom order) for the reaction being serialized.
_ATOM_ORDER_FRAME = ContextVar("atom_order_frame", default=None)
_APPLICABILITY_GENERATION_CACHE = ContextVar(
    "applicability_generation_cache", default=None
)
_APPLICABILITY_GENERATION_STATS = ContextVar(
    "applicability_generation_stats", default=None
)
SCHEMA_VERSION = "kmc_event_set/0.2"
LEGACY_SCHEMA_VERSION = "kmc_event_set/0.1"
DATABASE_MANIFEST_FIELD = "rmg_database_content_manifest"
DATABASE_MANIFEST_REFERENCE = "artifact.provenance.rmg_database_content_files"
DEFAULT_T_GRID = tuple(float(temperature) for temperature in range(300, 1001, 25))
ATOMIC_MASS_NUMBERS = {"H": 1, "C": 12, "N": 14, "O": 16, "S": 32}
PS_PROXY_UNITS = 3
PS_FAMILY_CANDIDATES = (
    "Disproportionation",
    "H_Abstraction",
    "R_Addition_MultipleBond",
    "R_Recombination",
    "intra_H_migration",
)
PS_FAMILY_FILTER_REASON = (
    "outside the documented PS radical-growth family filter "
    "(H transfer, radical addition/recombination/disproportionation, and migration)"
)
# the family filter of a compile whose candidates are the requested families
REQUESTED_FAMILY_FILTER_REASON = "outside the requested family candidates"
LINK_PLACEHOLDER = "evt_" + "0" * 64
PERSISTENT_CARBENE_POLICY_VERSION = "persistent-carbene-applicability/2"
APPLICABILITY_GENERATION_CACHE_LIMIT = 4
KEKULE_DRAWING_LIMIT = 64
KEKULE_MATCHING_SEARCH_NODE_LIMIT = 100_000
PROXY_PADDING_DISTANCE = None
PROXY_PADDING_TOLERANCE_LOG10 = 0.01
PROXY_PADDING_MAX_HEAVY_ATOMS = 512
R1_JUNCTION_LABELS = {
    "J_para": {
        "attacked_atom_label": "S9",
        "chosen_resonance_localisation": "para:S9",
        "reflection": None,
    },
    "J_ortho_S7": {
        "attacked_atom_label": "S7",
        "chosen_resonance_localisation": "ortho:S7",
        "reflection": None,
    },
    "J_ortho_S6": {
        "attacked_atom_label": "S6",
        "chosen_resonance_localisation": "ortho:S6-reflection",
        "reflection": {"S6": "S7", "S7": "S6", "S8": "S10", "S10": "S8"},
    },
}
ARCHIVED_J_PARA_RULE = (
    "Root_N-1R->H_N-1CNOS->N_N-1COS->O_1CS->C_1C-inRing_"
    "Ext-1C-R_Sp-3R!H-1C_N-2R-inRing_Ext-2R-R"
)
ARCHIVED_J_PARA_RATE_PROVENANCE = {
    "channel_id": "J_para",
    "reaction_label": "para J_ring",
    "family": "R_Recombination",
    "rule_entry_index": 176,
    "rule_entry_label": ARCHIVED_J_PARA_RULE,
    "rule_rank": 11,
    "direction": "forward",
    "degeneracy": 1.0,
    "arrhenius": {
        "A_m3_mol_s": 1.76793e10,
        "n": -1.00291,
        "Ea_J_mol": 0.0,
        "T0_K": 1.0,
    },
    "extraction_database_sha": "4a12d36fcdc193ede82c8d1ab5c1653495d445bc",
    "compile_database_sha": "cd86d4e1c187a132109e16cd86f624ed9fb217df",
    "extraction_script": "polymer-pm/reports/R-009_sources/R-009_v8_rmg_archive.py",
    "archive_record": "polymer-pm/reports/R-009_sources/R-009_v8_rmg_archive.txt",
}


class KekuleEnumerationLimitError(ValueError):
    """Raised before an aromatic-radical drawing set exceeds its bound."""

    def __init__(self, evidence):
        self.evidence = evidence
        bound = evidence["kekule_enumeration"]["bound"]
        super().__init__(f"Kekulé enumeration exceeds bound {bound}")


class KekuleMatchingSearchLimitError(ValueError):
    """Raised when perfect-matching backtracking exceeds its node budget."""

    def __init__(self, evidence):
        self.evidence = evidence
        bound = evidence["kekule_enumeration"]["search_node_bound"]
        super().__init__(f"Kekulé matching search exceeds node bound {bound}")


def _thermo_assignment_identities(assignments):
    """Return the identity-bearing part of a thermo assignment list."""
    return tuple(
        (
            item.get("role"),
            item.get("index"),
            item.get("chemical_identity_sha256"),
        )
        for item in assignments or ()
    )


def _validate_thermo_assignment_consistency(records):
    """Reject records whose published kinetics and Kc use different thermo."""
    for record in records:
        conversion = (record.get("rate_source") or {}).get("kinetics_conversion")
        if conversion is None:
            conversion = (record.get("rate_source") or {}).get(
                "forward_kinetics_conversion"
            )
        reference_assignments = (record.get("thermo_provenance") or {}).get(
            "species_thermo_assignments"
        )
        if conversion is None or reference_assignments is None:
            continue
        barrier_assignments = conversion.get("species_thermo_assignments")
        if _thermo_assignment_identities(
            barrier_assignments
        ) != _thermo_assignment_identities(reference_assignments):
            raise ValueError(
                "published kinetics conversion and Kc use different thermo assignments"
            )


def canonical_json_bytes(value: Any) -> bytes:
    """Return the one canonical representation used for artifact identity."""
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("utf-8")


def _write_canonical_json(value: Any, stream) -> str:
    """Stream canonical JSON to a binary file while computing its digest."""
    digest = hashlib.sha256()
    encoder = json.JSONEncoder(
        sort_keys=True, separators=(",", ":"), ensure_ascii=True
    )
    for chunk in encoder.iterencode(value):
        payload = chunk.encode("utf-8")
        stream.write(payload)
        digest.update(payload)
    return digest.hexdigest()


def _compact_database_manifest_references(value: Any, manifest: dict) -> Any:
    """Replace inline database file lists with a digest-bound manifest link."""
    if isinstance(value, dict):
        if "rmg_database_content_files" in value:
            if (
                value.get("rmg_database_content_sha256")
                != manifest.get("rmg_database_content_sha256")
                or value["rmg_database_content_files"]
                != manifest.get("rmg_database_content_files")
            ):
                raise ValueError("record database identity differs from artifact manifest")
            compact = {
                key: _compact_database_manifest_references(item, manifest)
                for key, item in value.items()
                if key != "rmg_database_content_files"
            }
            compact[DATABASE_MANIFEST_FIELD] = DATABASE_MANIFEST_REFERENCE
            return compact
        return {
            key: _compact_database_manifest_references(item, manifest)
            for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [
            _compact_database_manifest_references(item, manifest) for item in value
        ]
    return value


def _replace_event_ids(value: Any, replacements: dict[str, str]) -> Any:
    if isinstance(value, dict):
        return {
            key: _replace_event_ids(item, replacements)
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [_replace_event_ids(item, replacements) for item in value]
    if isinstance(value, tuple):
        return tuple(_replace_event_ids(item, replacements) for item in value)
    return replacements.get(value, value) if isinstance(value, str) else value


def _replace_event_ids_in_place(value: Any, replacements: dict[str, str]) -> Any:
    """Remap artifact links without allocating another whole artifact."""
    if isinstance(value, dict):
        for key, item in value.items():
            value[key] = _replace_event_ids_in_place(item, replacements)
        return value
    if isinstance(value, list):
        for index, item in enumerate(value):
            value[index] = _replace_event_ids_in_place(item, replacements)
        return value
    return replacements.get(value, value) if isinstance(value, str) else value


def _compact_event_records(
    records: Iterable[EventRecord], manifest: dict
) -> tuple[list[EventRecord], dict[str, str]]:
    """Compact record identities and return the resulting event-ID mapping."""
    records = list(records)
    provisional = [
        replace(
            record,
            provenance=_compact_database_manifest_references(
                record.provenance, manifest
            ),
            rate_source=_compact_database_manifest_references(
                record.rate_source, manifest
            ),
            thermo_provenance=_compact_database_manifest_references(
                record.thermo_provenance, manifest
            ),
            event_id="",
        )
        for record in records
    ]
    replacements = {
        original.event_id: compact.event_id
        for original, compact in zip(records, provisional)
    }
    compact_records = []
    for original, record in zip(records, provisional):
        data = _replace_event_ids(record.to_dict(), replacements)
        data["event_id"] = ""
        compact = EventRecord.from_dict(data)
        if compact.event_id != replacements[original.event_id]:
            raise ValueError("event ID changed while remapping compact record links")
        compact_records.append(compact)
    return compact_records, replacements


def compact_artifact(artifact: dict[str, Any]) -> dict[str, Any]:
    """Compact a legacy artifact in place using the production record schema."""
    schema_version = artifact.get("schema_version")
    if schema_version == SCHEMA_VERSION:
        validate_artifact(artifact)
        return artifact
    if schema_version != LEGACY_SCHEMA_VERSION:
        raise ValueError("unknown event-set schema")
    manifest = artifact.get("provenance", {})
    if not isinstance(manifest.get("rmg_database_content_files"), list):
        raise ValueError("legacy artifact database content manifest is missing")

    replacements = {}
    records = artifact.get("records", [])
    for data in records:
        old_event_id = data["event_id"]
        for field_name in ("provenance", "rate_source", "thermo_provenance"):
            data[field_name] = _compact_database_manifest_references(
                data.get(field_name, {}), manifest
            )
        data["event_id"] = ""
        replacements[old_event_id] = EventRecord.from_dict(data).event_id
        data["event_id"] = replacements[old_event_id]

    _replace_event_ids_in_place(artifact, replacements)
    legacy_records = []
    ortho_records = []
    for record in records:
        operations = record.get("junction_ops") or []
        operation = operations[0] if operations else {}
        destination = (
            ortho_records
            if operation.get("junction_kind", "").startswith("J_ortho")
            else legacy_records
        )
        destination.append(record)
    artifact["records"] = sorted(
        legacy_records, key=lambda record: record["event_id"]
    ) + sorted(ortho_records, key=lambda record: record["event_id"])
    for index, record in enumerate(artifact["records"]):
        record["canonical_index"] = index
    artifact["schema_version"] = SCHEMA_VERSION
    validate_artifact(artifact)
    return artifact


def _validate_database_manifest_references(value: Any, manifest: dict) -> int:
    """Validate compact database links and reject any re-inlined record list."""
    if isinstance(value, dict):
        if "rmg_database_content_files" in value:
            raise ValueError("compact record re-inlines database content manifest")
        references = 0
        database_identity_keys = set(DATABASE_IDENTITY_KEYS) - {
            "rmg_database_content_files"
        }
        if (
            database_identity_keys.intersection(value)
            and DATABASE_MANIFEST_FIELD not in value
        ):
            raise ValueError("database identity lacks a database manifest reference")
        if DATABASE_MANIFEST_FIELD in value:
            if value[DATABASE_MANIFEST_FIELD] != DATABASE_MANIFEST_REFERENCE:
                raise ValueError("invalid database manifest reference")
            for key in DATABASE_IDENTITY_KEYS:
                if key == "rmg_database_content_files":
                    continue
                if key not in value or value[key] != manifest.get(key):
                    raise ValueError(
                        f"database manifest reference identity differs: {key}"
                    )
            references += 1
        return references + sum(
            _validate_database_manifest_references(item, manifest)
            for item in value.values()
        )
    if isinstance(value, (list, tuple)):
        return sum(
            _validate_database_manifest_references(item, manifest) for item in value
        )
    return 0


def sha256_json(value: Any) -> str:
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def compiler_source_hash() -> str:
    """Fingerprint the code loaded by this interpreter, not later file edits."""
    return _LOADED_SOURCE_HASH


_LOADED_SOURCE_HASH = hashlib.sha256(
    b"".join(
        (Path(__file__).parent / filename).read_bytes()
        for filename in (
            "compiler.py",
            "reference_thermo.py",
            "event_record.py",
            "atom_map.py",
            "kinetics_library.py",
            "database_provenance.py",
            "proxy_padding.py",
            "barrier_e0.py",
        )
    )
).hexdigest()
_LOADED_COMPILER_HASH = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def _git_sha(path: str | Path | None) -> str | None:
    if not path:
        return None
    try:
        return subprocess.check_output(
            ["git", "-C", str(path), "rev-parse", "HEAD"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def prepare_rate_rules(
    kinetics_database,
    thermo_database,
    *,
    kinetics_depositories=("training",),
    verbose=False,
):
    """Apply RMG.load_database's non-ATG rate-rule preparation once per family.

    Averaged rules keep RMG's short comments (``verboseComments`` defaults to
    False): a verbose average nests every child's comment, so it grows
    combinatorially up a hand-built tree.  Comments carry no rate.

    Training reactions must not inherit model-growth species/polymer limits.
    Keep the caller's global input and constraints intact, including on failure.
    Existing family methods perform all rule construction and averaging.
    """
    from rmgpy.rmg import input as rmg_input

    families = getattr(kinetics_database, "families", {})
    add_training = "!training" not in kinetics_depositories
    policy = {"training_requested": add_training, "verbose": verbose}
    prepared = {}
    original_input = rmg_input.rmg
    owner = original_input or SimpleNamespace(
        species_constraints={},
        polymer_constraints=None,
        quantum_mechanics=None,
        ml_estimator=None,
        ml_settings=None,
        thermo_central_database=None,
    )
    species_constraints = owner.species_constraints
    polymer_constraints = owner.polymer_constraints
    try:
        rmg_input.rmg = owner
        owner.species_constraints = {}
        owner.polymer_constraints = None
        for label, family in sorted(families.items()):
            # Lightweight compiler fixtures may have no RMG family objects.
            if not hasattr(family, "auto_generated") or family.auto_generated:
                continue
            previous = getattr(family, "_kmc_rate_rule_preparation", None)
            if previous is not None:
                if previous["policy"] != policy:
                    raise ValueError(
                        "rate-rule preparation policy changed on a loaded family"
                    )
                prepared[label] = copy.deepcopy(previous)
                continue
            if add_training and thermo_database is None:
                raise ValueError("training rate rules require a thermo database")
            count = lambda: sum(
                len(entries) for entries in family.rules.entries.values()
            )
            before = count()
            if add_training:
                logging.getLogger(__name__).info(
                    "adding training rate rules: %s", label
                )
                family.add_rules_from_training(thermo_database=thermo_database)
            after_training = count()
            # RMG restores constraints before averaging the resulting rules.
            owner.species_constraints = species_constraints
            owner.polymer_constraints = polymer_constraints
            family.fill_rules_by_averaging_up(verbose=verbose)
            owner.species_constraints = {}
            owner.polymer_constraints = None
            result = {
                "policy": policy,
                "training_rules_added": add_training,
                "rules_before": before,
                "rules_after_training": after_training,
                "rules_after_averaging": count(),
            }
            family._kmc_rate_rule_preparation = copy.deepcopy(result)
            prepared[label] = result
    finally:
        owner.species_constraints = species_constraints
        owner.polymer_constraints = polymer_constraints
        rmg_input.rmg = original_input
    return {
        "procedure": "RMG add_rules_from_training then fill_rules_by_averaging_up",
        "families": prepared,
        "auto_generated_families_untouched": sorted(
            label
            for label, family in families.items()
            if getattr(family, "auto_generated", False)
        ),
    }


def _rate_rule_source(family, reaction):
    """Serialize RMG's own source extraction without replacing its comment."""
    training, source = family.extract_source_from_comments(reaction)

    def entry_data(entry):
        return {
            "index": entry.index,
            "label": entry.label,
            "rank": entry.rank,
            "short_desc": entry.short_desc,
        }

    result = {"template": _template(reaction), "comment": reaction.kinetics.comment}
    if training:
        result["training"] = [
            {"entry": entry_data(source[1]), "reverse": source[2], "weight": 1.0}
        ]
        result["rules"] = []
    else:
        details = source[1]
        result["exact"] = details["exact"]
        result["rules"] = [
            {"entry": entry_data(entry), "weight": weight}
            for entry, weight in details["rules"]
        ]
        result["training"] = [
            {"rule": entry_data(rule), "entry": entry_data(entry), "weight": weight}
            for rule, entry, weight in details["training"]
        ]
    return result


class KeptDirectionUndecided(ValueError):
    """The direction RMG keeps depends on dG298 and no reference thermo was given."""


class OwnReverseUnidentified(KeptDirectionUndecided):
    """No reverse candidate of an own-reverse reaction is its own transition."""


def _side_molecule(participant):
    """The molecule of a reaction participant (a Species or a Molecule)."""
    return participant.molecule[0] if hasattr(participant, "molecule") else participant


def _moved_hydrogen(reaction):
    """(donor id, H id, acceptor id) of the one hydrogen ``reaction`` moves
    from one heavy atom to another, read from the atom ids its two sides
    share; None when the ids do not identify exactly one such hydrogen."""

    def hydrogens(side):
        atoms = [atom for p in side for atom in _side_molecule(p).atoms]
        if len({atom.id for atom in atoms}) != len(atoms):
            return None
        return {
            atom.id: tuple(neighbour.id for neighbour in atom.bonds)
            for atom in atoms
            if atom.is_hydrogen()
        }

    before, after = hydrogens(reaction.reactants), hydrogens(reaction.products)
    if before is None or after is None or set(before) != set(after):
        return None
    moved = [
        (before[h][0], h, after[h][0])
        for h in before
        if before[h] != after[h] and len(before[h]) == 1 and len(after[h]) == 1
    ]
    return moved[0] if len(moved) == 1 else None


def _resonance_forms(molecule):
    """Copies of ``molecule`` and of its resonance forms (isomorphic ones
    kept), atom ids kept."""
    from rmgpy.species import Species

    species = Species(molecule=[molecule.copy(deep=True)])
    species.generate_resonance_structures(keep_isomorphic=True)
    return list(species.molecule)


def _same_transition(roles, target, participants):
    """Whether the hydrogen transfer ``roles`` (donor, H, acceptor atom ids in
    ``participants``) is ``target`` up to an automorphism of the participants'
    resonance hybrids."""
    if roles[0] == target[0] and roles[2] == target[2]:
        # hydrogens on one heavy atom are equivalent
        return True
    molecules = [_side_molecule(p) for p in participants]

    def owner(atom_id):
        return next(
            (m for m in molecules if any(atom.id == atom_id for atom in m.atoms)), None
        )

    if any(owner(atom_id) is None for atom_id in roles + target):
        return False
    if (owner(roles[0]) is owner(roles[2])) != (owner(target[0]) is owner(target[2])):
        return False
    if owner(roles[0]) is owner(roles[2]):
        groups = [(roles, target)]
    else:
        groups = [(roles[:2], target[:2]), (roles[2:], target[2:])]
    for role_ids, target_ids in groups:
        molecule = owner(role_ids[0])
        by_id = {atom.id: atom for atom in molecule.atoms}
        mapped = False
        for form in _resonance_forms(owner(target_ids[0])):
            form_by_id = {atom.id: atom for atom in form.atoms}
            initial = {by_id[r]: form_by_id[t] for r, t in zip(role_ids, target_ids)}
            if molecule.is_isomorphic(form, initial_map=initial):
                mapped = True
                break
        if not mapped:
            return False
    return True


def _reverse_candidates(family, reaction):
    """The reverse reactions ``KineticsFamily.add_reverse_attribute`` chooses
    among for ``reaction``, generated as it generates them."""
    from rmgpy.data.kinetics.common import find_degenerate_reactions

    products = reaction.products
    same_reactants = 0
    if len(products) == 2 and products[0].is_isomorphic(products[1]):
        same_reactants = 2
    elif len(products) == 3:
        same_01 = products[0].is_isomorphic(products[1])
        same_02 = products[0].is_isomorphic(products[2])
        if same_01 and same_02:
            same_reactants = 3
        elif same_01 or same_02 or products[1].is_isomorphic(products[2]):
            same_reactants = 2
    generated = family._generate_reactions(
        [species.molecule for species in products],
        products=reaction.reactants,
        forward=True,
        react_non_reactive=True,
    )
    return find_degenerate_reactions(generated, same_reactants, kinetics_family=family)


_OWN_REVERSE_PICK_LOCK = threading.Lock()
_OWN_REVERSE_PICKS: dict[tuple[str, str], int] = {}
_OWN_REVERSE_PICK_CASES: dict[tuple[str, str, str, str, str], int] = {}
_OWN_REVERSE_CASE_PATHS = ("no_single_moved_h", "refused")


def _side_smiles(side) -> str:
    """The SMILES of a reaction side's molecules, joined by '.'; a molecule
    without one is named by its formula, as ``?<formula>``."""

    def smiles(molecule):
        """The molecule's SMILES, or ``?<formula>`` when it has none."""
        try:
            return molecule.to_smiles()
        except Exception as error:
            reraise_resource(error)
            return "?" + molecule.get_formula()

    return ".".join(smiles(_side_molecule(p)) for p in side)


def _count_own_reverse_pick(family, reaction, path) -> None:
    """Count one return of ``own_transition_reverse`` under ``(family label,
    path)``; a ``no_single_moved_h`` or ``refused`` pick also counts its
    reaction (reactant and product SMILES and template)."""
    label = getattr(family, "label", str(family))
    case = None
    if path in _OWN_REVERSE_CASE_PATHS:
        case = (
            label,
            path,
            _side_smiles(reaction.reactants),
            _side_smiles(reaction.products),
            ";".join(getattr(reaction, "template", None) or []),
        )
    with _OWN_REVERSE_PICK_LOCK:
        _OWN_REVERSE_PICKS[label, path] = _OWN_REVERSE_PICKS.get((label, path), 0) + 1
        if case is not None:
            _OWN_REVERSE_PICK_CASES[case] = _OWN_REVERSE_PICK_CASES.get(case, 0) + 1


def own_reverse_pick_counts() -> dict[tuple[str, str], int]:
    """A copy of the ``own_transition_reverse`` counts since the last reset,
    keyed (family label, path).  The paths: ``attached_own``,
    ``single_candidate``, ``swapped``, ``no_single_moved_h`` and ``refused``."""
    with _OWN_REVERSE_PICK_LOCK:
        return dict(_OWN_REVERSE_PICKS)


def own_reverse_pick_cases() -> list[dict[str, Any]]:
    """The ``no_single_moved_h`` and ``refused`` reactions since the last
    reset, in first-seen order, each with its number of picks."""
    with _OWN_REVERSE_PICK_LOCK:
        cases = list(_OWN_REVERSE_PICK_CASES.items())
    return [
        {
            "family": family,
            "path": path,
            "reactants": reactants,
            "products": products,
            "template": template,
            "count": count,
        }
        for (family, path, reactants, products, template), count in cases
    ]


def reset_own_reverse_picks() -> None:
    """Empty the ``own_transition_reverse`` counts and cases."""
    with _OWN_REVERSE_PICK_LOCK:
        _OWN_REVERSE_PICKS.clear()
        _OWN_REVERSE_PICK_CASES.clear()


def log_own_reverse_picks() -> None:
    """Log one ``own-reverse-pick`` line per (family, path) count and one per
    ``no_single_moved_h`` or ``refused`` reaction."""
    logger = logging.getLogger(__name__)
    counts = own_reverse_pick_counts()
    if not counts:
        logger.info("own-reverse-pick none")
    for (family, path), count in sorted(counts.items()):
        logger.info("own-reverse-pick %s %s %d", family, path, count)
    for case in own_reverse_pick_cases():
        logger.info(
            "own-reverse-pick case %s %s %s -> %s template=%s calls=%d",
            case["family"], case["path"], case["reactants"], case["products"],
            case["template"], case["count"],
        )


def own_transition_reverse(family, reaction):
    """The reverse of ``reaction``'s own transition: the reverse that moves
    the same hydrogen back, from the forward's acceptor to its donor, up to
    the products' symmetry.

    RMG attaches the first of its species-isomorphic reverse candidates
    (``add_reverse_attribute``), which belongs to another transition when
    several join one species pair.  The attached reverse is returned when it
    is the reaction's own, when it is the only candidate, or when the
    reaction moves no single hydrogen by atom id; otherwise the own one among
    the candidates, attached to ``reaction`` in its place.  Raises
    ``OwnReverseUnidentified`` when no candidate is the reaction's own.  Each
    return and refusal is counted by path (``own_reverse_pick_counts``)."""
    attached = reaction.reverse
    forward = _moved_hydrogen(reaction)
    if forward is None:
        _count_own_reverse_pick(family, reaction, "no_single_moved_h")
        return attached
    target = (forward[2], forward[1], forward[0])
    roles = _moved_hydrogen(attached)
    if roles is not None and _same_transition(roles, target, attached.reactants):
        _count_own_reverse_pick(family, reaction, "attached_own")
        return attached
    candidates = _reverse_candidates(family, reaction)
    if len(candidates) <= 1:
        _count_own_reverse_pick(family, reaction, "single_candidate")
        return attached
    for candidate in candidates:
        roles = _moved_hydrogen(candidate)
        if roles is not None and _same_transition(roles, target, candidate.reactants):
            reaction.reverse = candidate
            _count_own_reverse_pick(family, reaction, "swapped")
            return candidate
    _count_own_reverse_pick(family, reaction, "refused")
    raise OwnReverseUnidentified(
        f"none of the {len(candidates)} reverse candidates of this {family.label} "
        "reaction moves its hydrogen back"
    )


def kept_own_reverse_kinetics(family, reaction, kinetics, source, entry, is_forward,
                              thermo_assignment):
    """The kinetics RMG's model keeps for ``reaction``
    (``CoreEdgeReactionModel.generate_kinetics``), given its generated
    direction's ``family.get_kinetics`` result: a family that is its own
    reverse estimates the reaction in both directions (the reverse of its own
    transition, ``own_transition_reverse``) and keeps one by
    ``own_reverse_keeps_reverse`` (an exact entry, then the lower rank, then
    the exergonic direction at 298 K, on ``thermo_assignment``, the reference
    thermo).  A kept reverse returns with ``is_forward`` False and
    ``reaction`` carrying the reverse template and degeneracy, as
    ``apply_kinetics_to_reaction`` writes them.  The two records RMG
    generates for one reaction (one per direction) then carry one kinetics.

    The one decision of the compiler and of rate certification
    (``certificates.Certifier``), so both keep the same direction.  An exact
    tie (dG298 = 0, the two directions' estimates alike) is RMG's own: its
    ``G298 > -1e-8`` counts it endergonic, so the reverse of the generated
    direction is kept.  ``thermo_assignment`` None decides only a reaction
    whose choice does not read the thermo (an entry or a rank decides it)
    and raises ``KeptDirectionUndecided`` otherwise, or
    ``OwnReverseUnidentified`` when the reaction's own reverse is not found."""
    reverse = getattr(reaction, "reverse", None)
    if (
        not getattr(family, "own_reverse", False)
        or not reverse
        or len(reaction.products) != len(reaction.reactants)
    ):
        return kinetics, source, entry, is_forward
    from rmgpy.rmg.model import own_reverse_keeps_reverse

    reverse = own_transition_reverse(family, reaction)

    rev_kinetics, rev_source, rev_entry, rev_is_forward = family.get_kinetics(
        reverse,
        template_labels=reverse.template,
        degeneracy=reverse.degeneracy,
        return_all_kinetics=False,
    )

    def keeps_reverse(gibbs_is_positive):
        return own_reverse_keeps_reverse(
            reaction.family, entry, rev_entry, is_forward, rev_is_forward,
            gibbs_is_positive,
        )[0]

    if thermo_assignment is None:
        keep_reverse = keeps_reverse(True)
        if keep_reverse != keeps_reverse(False):
            raise KeptDirectionUndecided(
                "the direction RMG keeps is decided by dG298 and no reference thermo "
                "was given"
            )
    else:
        try:
            thermo_assignment.assign_reaction(reaction)
        except ThermoUnavailable:
            # no thermo, no choice: the reference-thermo reverse fails the same
            # way and decides the record
            return kinetics, source, entry, is_forward
        keep_reverse = keeps_reverse(reaction.get_free_energy_of_reaction(298) > -1e-8)
    if not keep_reverse:
        return kinetics, source, entry, is_forward
    reaction.template = reverse.template
    reaction.degeneracy = reverse.degeneracy
    return rev_kinetics, rev_source, rev_entry, not rev_is_forward


def _persistent_labeled_u2(molecule, atom) -> tuple[bool, int]:
    """Return whether one labeled triplet u2 carbon survives every resonance form."""
    from rmgpy.species import Species

    if not (
        atom.element.number == 6
        and atom.charge == 0
        and atom.radical_electrons == 2
        and math.isclose(sum(bond.order for bond in atom.edges.values()), 2.0)
    ):
        return False, 0
    copied = molecule.copy(deep=True)
    marker = "*kmc_applicability_root"
    copied.atoms[molecule.atoms.index(atom)].label = marker
    species = Species(molecule=[copied])
    species.generate_resonance_structures()
    roots = []
    for form in species.molecule:
        matches = [candidate for candidate in form.atoms if candidate.label == marker]
        if len(matches) != 1:
            raise ValueError(
                "resonance generation did not preserve mapped root identity"
            )
        roots.append(matches[0])
    return (
        all(
            root.element.number == 6
            and root.charge == 0
            and root.radical_electrons == 2
            and math.isclose(sum(bond.order for bond in root.edges.values()), 2.0)
            for root in roots
        ),
        len(species.molecule),
    )


def _touched_atom_indices(operations) -> set[int]:
    """Return every stored atom index named by rewrite operations."""
    return {
        index
        for operation in operations
        for index in (
            operation.get("atoms", [])
            + ([operation["atom"]] if "atom" in operation else [])
        )
    }


def _templates_equivalent(first: str, second: str) -> bool:
    """Compare template participants independently of family reordering."""
    return sorted(first.split(";")) == sorted(second.split(";"))


def _stored_form_molecule(participant):
    """Return a participant's fired graph without resonance normalization."""
    return (
        participant.molecule[0]
        if hasattr(participant, "molecule")
        else participant
    )


def _participant_label_attributions(
    labeled_participants,
    stored_participants,
    recipe_labels: set[str],
    *,
    strict: bool = True,
) -> set[tuple[tuple[int, str], ...]]:
    """Project labelled participants onto stored atom indices.

    An attribution is a sorted tuple of ``(stored atom index, label)`` pairs,
    so a label repeated on several atoms (R_Recombination's ``*``) is kept.
    """
    labeled_molecules = [
        _stored_form_molecule(item) for item in labeled_participants
    ]
    stored_molecules = [
        _stored_form_molecule(item) for item in stored_participants
    ]
    if len(labeled_molecules) != len(stored_molecules):
        return set()
    expected = sorted(
        atom.label
        for molecule in labeled_molecules
        for atom in molecule.atoms
        if atom.label in recipe_labels
    )
    stored_indices = {
        atom: index
        for index, atom in enumerate(
            atom for molecule in stored_molecules for atom in molecule.atoms
        )
    }
    pair_projections: dict[tuple[int, int], set[tuple[tuple[int, str], ...]]] = {}
    for labeled_index, labeled_molecule in enumerate(labeled_molecules):
        labeled_atoms = list(labeled_molecule.atoms)
        for stored_index, stored_molecule in enumerate(stored_molecules):
            labeled_match = labeled_molecule.copy(deep=True)
            stored_match = stored_molecule.copy(deep=True)
            labeled_by_match = dict(zip(labeled_match.atoms, labeled_atoms))
            stored_by_match = dict(zip(stored_match.atoms, stored_molecule.atoms))
            pair_projections[labeled_index, stored_index] = {
                tuple(
                    sorted(
                        (stored_indices[stored_by_match[mapping[match_atom]]], atom.label)
                        for match_atom, atom in labeled_by_match.items()
                        if atom.label in recipe_labels
                    )
                )
                for mapping in labeled_match.find_isomorphism(
                    stored_match, save_order=False, strict=strict
                )
            }

    results: set[tuple[tuple[int, str], ...]] = set()

    def assign_participant(index, unused, attributed):
        if index == len(labeled_molecules):
            if sorted(label for _, label in attributed) == expected:
                results.add(tuple(sorted(attributed)))
            return
        for stored_index in sorted(unused):
            for projection in pair_projections[index, stored_index]:
                assign_participant(
                    index + 1, unused - {stored_index}, attributed + projection
                )

    assign_participant(0, set(range(len(stored_molecules))), ())
    return results


def _stored_u2_roles(data, reactants, products, reactant_atom_index):
    """Return stored sides where a mapped heavy atom is neutral u2 carbon."""
    reactant_atoms = [
        atom for molecule in reactants for atom in molecule.atoms
    ]
    if not 0 <= reactant_atom_index < len(reactant_atoms):
        return set()
    root = reactant_atoms[reactant_atom_index]
    if root.element.number == 1:
        return set()
    reactant_heavy = [
        atom for atom in reactant_atoms if atom.element.number != 1
    ]
    product_atoms = [atom for molecule in products for atom in molecule.atoms]
    product_heavy = [
        atom for atom in product_atoms if atom.element.number != 1
    ]
    atom_map = {
        int(key): int(value)
        for key, value in data.get("atom_map", {}).items()
    }
    product_index = atom_map.get(reactant_heavy.index(root))
    mapped_product = (
        product_heavy[product_index]
        if product_index is not None
        and 0 <= product_index < len(product_heavy)
        else None
    )

    def is_neutral_u2_carbon(atom):
        return (
            atom is not None
            and atom.element.number == 6
            and atom.charge == 0
            and atom.radical_electrons == 2
        )

    roles = set()
    if is_neutral_u2_carbon(root):
        roles.add("reactant")
    if is_neutral_u2_carbon(mapped_product):
        roles.add("product")
    return roles


def _tag_atom_ids(molecules) -> None:
    """Give every atom its zero-based position in the concatenated order."""
    index = 0
    for molecule in molecules:
        for atom in molecule.atoms:
            atom.id = index
            index += 1


def _identity_state(molecule) -> tuple[dict[int, tuple], dict[tuple[int, int], float]]:
    """Return per-atom electrons and per-pair bond orders keyed by atom id."""
    atoms = {
        atom.id: (
            atom.element.number,
            atom.radical_electrons,
            atom.charge,
            atom.lone_pairs,
        )
        for atom in molecule.atoms
    }
    bonds = {
        tuple(sorted((atom.id, other.id))): float(bond.order)
        for atom in molecule.atoms
        for other, bond in atom.edges.items()
    }
    return atoms, bonds


def _identity_resonance_states(molecule) -> list[tuple[dict, dict]]:
    """Return the identity-tracked states of a molecule's resonance forms."""
    from rmgpy.exceptions import AtomTypeError, ResonanceError

    states = [_identity_state(molecule)]
    try:
        forms = molecule.copy(deep=True).generate_resonance_structures(
            keep_isomorphic=True, filter_structures=False
        )
    except (AtomTypeError, ResonanceError, ValueError):
        return states
    ids = sorted(atom.id for atom in molecule.atoms)
    for form in forms:
        if sorted(atom.id for atom in form.atoms) == ids:
            state = _identity_state(form)
            if state not in states:
                states.append(state)
    return states


def _new_kekule_evidence() -> dict[str, dict[str, int]]:
    """Return counters attached to stored-transition attribution evidence."""
    return {
        "kekule_enumeration": {
            "bound": KEKULE_DRAWING_LIMIT,
            "search_node_bound": KEKULE_MATCHING_SEARCH_NODE_LIMIT,
            "search_nodes": 0,
            "candidate_drawings": 0,
            "accepted_drawings": 0,
            "atomtype_rejections": 0,
            "no_matching_components": 0,
        }
    }


def _update_kekule_atomtypes(drawing) -> None:
    """Validate a generated drawing at a patchable test seam."""
    drawing.update_atomtypes(log_species=False)


def _radical_aromatic_kekule_forms(
    molecule, evidence, drawing_limit=None, search_node_limit=None
) -> list[Any]:
    """Return every Kekule drawing of the radical-bearing aromatic rings.

    Automatic resonance never Kekulizes aryl radicals, but RMG fires reverse
    recipes on Kekule drawings and selects templates there (a single bond at
    the accepting centre reaches Ext-4C-R, a benzene bond Ext-7C-R).  Each
    benzene bond in a component that carries a radical becomes single or
    double so that every component atom has exactly one double bond.  Atom
    order and ids are kept; other aromatic rings stay as drawn.
    """
    from rmgpy.exceptions import AtomTypeError

    atoms = molecule.atoms
    index = {atom: position for position, atom in enumerate(atoms)}
    adjacency: dict[Any, list[tuple[int, int]]] = {}
    for bond in molecule.get_all_edges():
        if bond.is_benzene():
            pair = tuple(sorted((index[bond.atom1], index[bond.atom2])))
            adjacency.setdefault(bond.atom1, []).append(pair)
            adjacency.setdefault(bond.atom2, []).append(pair)
    components, seen = [], set()
    for start in adjacency:
        if start in seen:
            continue
        component, stack = set(), [start]
        while stack:
            atom = stack.pop()
            if atom not in component:
                component.add(atom)
                stack.extend(
                    atoms[other]
                    for pair in adjacency[atom]
                    for other in pair
                    if atoms[other] is not atom
                )
        seen |= component
        if any(atom.radical_electrons for atom in component):
            components.append(sorted(index[atom] for atom in component))
    if not components:
        return []

    summary = evidence["kekule_enumeration"]
    search_start = summary["search_nodes"]
    node_limit = (
        KEKULE_MATCHING_SEARCH_NODE_LIMIT
        if search_node_limit is None
        else search_node_limit
    )
    summary["search_node_bound"] = KEKULE_MATCHING_SEARCH_NODE_LIMIT

    def perfect_matchings(component):
        def extend(remaining, chosen):
            summary["search_nodes"] += 1
            if summary["search_nodes"] - search_start > node_limit:
                raise KekuleMatchingSearchLimitError(evidence)
            if not remaining:
                yield chosen
                return
            first = remaining[0]
            for pair in adjacency[atoms[first]]:
                other = pair[0] if pair[1] == first else pair[1]
                if other in remaining:
                    yield from extend(
                        [i for i in remaining if i not in pair], chosen | {pair}
                    )

        yield from extend(component, frozenset())

    limit = KEKULE_DRAWING_LIMIT if drawing_limit is None else drawing_limit
    summary["bound"] = KEKULE_DRAWING_LIMIT
    candidate_count = 1
    component_assignments = []
    for component in components:
        allowance = limit // candidate_count
        matching_count = 0
        for _ in perfect_matchings(component):
            matching_count += 1
            if matching_count > allowance:
                summary["candidate_drawings"] += candidate_count * matching_count
                raise KekuleEnumerationLimitError(evidence)
        if matching_count == 0:
            summary["no_matching_components"] += 1
            component_assignments.append((None,))
            continue
        candidate_count *= matching_count
        component_assignments.append(perfect_matchings(component))

    # No-matching components contribute one no-op assignment without
    # multiplying candidate_count, so this guard is reachable when limit is 0.
    if candidate_count > limit:
        summary["candidate_drawings"] += candidate_count
        raise KekuleEnumerationLimitError(evidence)
    summary["candidate_drawings"] += candidate_count
    component_bonds = [
        {pair for i in component for pair in adjacency[atoms[i]]}
        for component in components
    ]

    drawings = []
    for assignment in product(*component_assignments):
        drawing = molecule.copy(deep=True)
        for bonds, doubles in zip(component_bonds, assignment):
            if doubles is None:
                continue
            for first, second in bonds:
                drawing.get_bond(
                    drawing.atoms[first], drawing.atoms[second]
                ).order = 2 if (first, second) in doubles else 1
        try:
            _update_kekule_atomtypes(drawing)
        except AtomTypeError:
            summary["atomtype_rejections"] += 1
            continue
        summary["accepted_drawings"] += 1
        drawings.append(drawing)
    return drawings


def _stored_resonance_forms(reactants) -> tuple[list[list[Any]], dict[str, Any]]:
    """Return id-tracked resonance forms of each stored reactant, stored form first.

    Kekule drawings of radical-bearing aromatic rings are added to every form
    (see ``_radical_aromatic_kekule_forms``).
    """
    from rmgpy.exceptions import AtomTypeError, ResonanceError

    forms = []
    evidence = _new_kekule_evidence()
    for molecule in reactants:
        molecule_candidate_start = evidence["kekule_enumeration"][
            "candidate_drawings"
        ]
        molecule_search_start = evidence["kekule_enumeration"]["search_nodes"]
        stored = molecule.copy(deep=True)
        group = [stored]
        states = [_identity_state(stored)]
        try:
            alternatives = molecule.copy(deep=True).generate_resonance_structures(
                keep_isomorphic=True, filter_structures=True
            )
        except (AtomTypeError, ResonanceError, ValueError):
            alternatives = []
        ids = sorted(atom.id for atom in molecule.atoms)
        for form in alternatives:
            if sorted(atom.id for atom in form.atoms) != ids:
                continue
            state = _identity_state(form)
            if state not in states:
                states.append(state)
                group.append(form)
        for form in list(group):
            molecule_candidates = (
                evidence["kekule_enumeration"]["candidate_drawings"]
                - molecule_candidate_start
            )
            molecule_search_nodes = (
                evidence["kekule_enumeration"]["search_nodes"]
                - molecule_search_start
            )
            for drawing in _radical_aromatic_kekule_forms(
                form,
                evidence,
                drawing_limit=KEKULE_DRAWING_LIMIT - molecule_candidates,
                search_node_limit=(
                    KEKULE_MATCHING_SEARCH_NODE_LIMIT - molecule_search_nodes
                ),
            ):
                state = _identity_state(drawing)
                if state not in states:
                    states.append(state)
                    group.append(drawing)
        forms.append(group)
    return forms, evidence


def _products_correspond(candidate_products, stored_products, stored_states) -> bool:
    """Match generated and stored products atom-for-atom, up to resonance.

    Both sides carry stored reactant indices as atom ids.  Components and
    connectivity must agree exactly; electrons and bond orders may differ
    only by a resonance form of the same component.
    """
    candidate = {
        frozenset(atom.id for atom in molecule.atoms): molecule
        for molecule in candidate_products
    }
    stored = {
        frozenset(atom.id for atom in molecule.atoms): molecule
        for molecule in stored_products
    }
    if len(candidate) != len(candidate_products) or set(candidate) != set(stored):
        return False
    for key, stored_molecule in stored.items():
        candidate_state = _identity_state(candidate[key])
        stored_state = _identity_state(stored_molecule)
        if set(candidate_state[1]) != set(stored_state[1]):
            return False
        if candidate_state == stored_state:
            continue
        if key not in stored_states:
            stored_states[key] = _identity_resonance_states(stored_molecule)
        if candidate_state in stored_states[key]:
            continue
        if stored_state in _identity_resonance_states(candidate[key]):
            continue
        return False
    return True


def _attribution_satisfies_template(family, fired_forms, labels, template) -> bool:
    """Ask the family which template the labelled fired atoms select.

    ``labels`` maps atom ids to every template label (recipe and auxiliary,
    e.g. intra_H_migration's ring path), as carried by the candidate products.
    """
    from rmgpy.exceptions import UndeterminableKineticsError
    from rmgpy.reaction import Reaction

    labeled = []
    for form in fired_forms:
        copied = form.copy(deep=True)
        for atom in copied.atoms:
            atom.label = labels.get(atom.id, "")
        labeled.append(copied)
    try:
        entries = family.get_reaction_template(Reaction(reactants=labeled, products=[]))
    except (UndeterminableKineticsError, KeyError, ValueError, IndexError):
        return False
    return _templates_equivalent(
        ";".join(entry.label for entry in entries), template
    )


def _generated_forward_transitions(family, data, forms, generation_cache, generation_stats):
    """Run the family forward on id-tracked stored forms, through a bounded LRU."""
    label = getattr(family, "label", "")
    key = (label, tuple(data.get("reactant_graphs", [])))
    stats = None
    if generation_stats is not None:
        stats = generation_stats.setdefault(
            label,
            {
                "requests": 0,
                "generation_calls": 0,
                "cache_hits": 0,
                "evictions": 0,
                "seconds": 0.0,
            },
        )
        stats.setdefault("evictions", 0)
        stats["requests"] += 1
    if generation_cache is not None and key in generation_cache:
        cached = generation_cache.pop(key)
        generation_cache[key] = cached
        if stats is not None:
            stats["cache_hits"] += 1
        return cached
    started = time.perf_counter()
    error = None
    try:
        # Deliberately NOT routed through the compiler's generation hook: this
        # is the attribution check on one family, it replays id-tracked stored
        # forms and relies on the identity of the objects it passes in, which
        # the public ``generate_reactions_from_families`` pipeline copies.
        generated = family._generate_reactions(
            forms,
            forward=True,
            prod_resonance=True,
            delete_labels=False,
            relabel_atoms=False,
        )
    except ActionError as raised:
        generated, error = [], f"family generation raised ActionError: {raised}"
    if stats is not None:
        stats["generation_calls"] += 1
        stats["seconds"] += time.perf_counter() - started
    result = (forms, generated, error)
    if generation_cache is not None:
        generation_cache[key] = result
        while len(generation_cache) > APPLICABILITY_GENERATION_CACHE_LIMIT:
            generation_cache.pop(next(iter(generation_cache)))
            if stats is not None:
                stats["evictions"] += 1
    return result


def _verified_attributions(
    family, data, reactants, stored_products, recipe_labels, generation_cache, generation_stats
) -> tuple[set[tuple[tuple[int, str], ...]], str | None, dict[str, Any]]:
    """Return attributions bound to the stored transition, or why there are none.

    An attribution is verified only when a family-generated forward candidate
    fired on (a resonance form of) the stored reactants, its template equals
    the stored template, the attributed atoms select that template, and its
    products equal the stored rewrite atom-for-atom up to product resonance.
    """
    try:
        forms, evidence = _stored_resonance_forms(reactants)
    except (KekuleEnumerationLimitError, KekuleMatchingSearchLimitError) as error:
        return set(), str(error), error.evidence
    forms, generated, error = _generated_forward_transitions(
        family,
        data,
        forms,
        generation_cache,
        generation_stats,
    )
    if error is not None:
        return set(), error, evidence
    fired = [form for group in forms for form in group]
    template = data.get("template") or ""
    stored_states: dict[frozenset, list] = {}
    attributions = set()
    counts = {"forward": 0, "template": 0}
    for candidate in generated:
        if getattr(candidate, "is_forward", True) is False or not all(
            any(participant is form for form in fired)
            for participant in candidate.reactants
        ):
            continue
        counts["forward"] += 1
        if not _templates_equivalent(_template(candidate), template):
            continue
        counts["template"] += 1
        # Candidate reactants are shared, re-labelled molecule objects inside
        # RMG generation; only the per-candidate products keep its own labels.
        labels = {
            atom.id: atom.label
            for product in candidate.products
            for atom in product.atoms
            if atom.label
        }
        attribution = tuple(
            sorted(
                (atom_id, label)
                for atom_id, label in labels.items()
                if label in recipe_labels
            )
        )
        if {label for _, label in attribution} != recipe_labels:
            continue
        if not _products_correspond(candidate.products, stored_products, stored_states):
            continue
        if not _attribution_satisfies_template(
            family, candidate.reactants, labels, template
        ):
            continue
        attributions.add(attribution)
    if attributions:
        return attributions, None, evidence
    if counts["forward"] == 0:
        return (
            attributions,
            "no family-generated forward candidate fired on the stored reactants",
            evidence,
        )
    if counts["template"] == 0:
        return (
            attributions,
            "no family-generated candidate matched the stored template",
            evidence,
        )
    return (
        attributions,
        "no template-matched candidate reproduces the stored rewrite "
        "up to product resonance",
        evidence,
    )


def _heavy_state(atoms: dict[int, tuple], bonds: dict[tuple[int, int], float]):
    """Project an identity state onto heavy atoms, folding hydrogens into counts."""
    hydrogens = {index for index, state in atoms.items() if state[0] == 1}
    counts = dict.fromkeys(atoms, 0)
    for (first, second) in bonds:
        if first in hydrogens and second not in hydrogens:
            counts[second] += 1
        elif second in hydrogens and first not in hydrogens:
            counts[first] += 1
    return (
        {
            index: (*state, counts[index])
            for index, state in atoms.items()
            if index not in hydrogens
        },
        {
            pair: order
            for pair, order in bonds.items()
            if not hydrogens & set(pair)
        },
    )


def _hashable_state(atoms, bonds):
    return frozenset(atoms.items()), frozenset(bonds.items())


def _species_states(molecules) -> dict[frozenset, set]:
    """Return every resonance form's heavy-atom state, per id-tracked component."""
    return {
        frozenset(atom.id for atom in molecule.atoms if atom.element.number != 1): {
            _hashable_state(*_heavy_state(*state))
            for state in _identity_resonance_states(molecule)
        }
        for molecule in molecules
    }


def _permutation_preserves_species(sigma, molecules, species_states) -> bool:
    """Check that permuting one drawn form lands on a resonance form of each species."""
    atoms, bonds = {}, {}
    for molecule in molecules:
        molecule_atoms, molecule_bonds = _heavy_state(*_identity_state(molecule))
        atoms.update(molecule_atoms)
        bonds.update(molecule_bonds)
    permuted_atoms = {sigma[index]: state for index, state in atoms.items()}
    permuted_bonds = {
        tuple(sorted((sigma[first], sigma[second]))): order
        for (first, second), order in bonds.items()
    }
    for component, states in species_states.items():
        image = _hashable_state(
            {index: permuted_atoms[index] for index in component},
            {
                pair: order
                for pair, order in permuted_bonds.items()
                if pair[0] in component
            },
        )
        if image not in states:
            return False
    return True


def _transition_automorphism_exists(first, second, reactants, products=None) -> bool:
    """Return whether one automorphism maps ``first`` onto ``second``.

    The automorphism permutes heavy atoms (hydrogens on one heavy atom are
    interchangeable), carries every recipe role onto the same role, and maps
    each reactant species, and when ``products`` are given each id-tracked
    product species, onto itself up to resonance: it preserves the complete
    mapped transition, not merely one drawn resonance form.
    """
    from itertools import permutations, product as cartesian

    if sorted(label for _, label in first) != sorted(label for _, label in second):
        return False
    if first == second:
        return True
    atoms = {atom.id: atom for molecule in reactants for atom in molecule.atoms}
    parent = {
        index: next(iter(atom.edges)).id
        for index, atom in atoms.items()
        if atom.element.number == 1 and len(atom.edges) == 1
    }
    skeletons = []
    for molecule in reactants:
        skeleton = molecule.copy(deep=True)
        for atom in list(skeleton.atoms):
            if atom.id in parent:
                skeleton.remove_atom(atom)
        skeletons.append(skeleton)
    left = [skeleton.copy(deep=True) for skeleton in skeletons]
    right = [skeleton.copy(deep=True) for skeleton in skeletons]
    left_atoms = {atom.id: atom for molecule in left for atom in molecule.atoms}
    right_atoms = {atom.id: atom for molecule in right for atom in molecule.atoms}
    left_combined, right_combined = left[0], right[0]
    for molecule in left[1:]:
        left_combined = left_combined.merge(molecule)
    for molecule in right[1:]:
        right_combined = right_combined.merge(molecule)
    reactant_states = _species_states(reactants)
    product_states = _species_states(products) if products is not None else None

    def heavy(index):
        return parent.get(index, index)

    by_label: dict[str, tuple[list[int], list[int]]] = {}
    for index, label in first:
        by_label.setdefault(label, ([], []))[0].append(index)
    for index, label in second:
        by_label[label][1].append(index)
    choices = [
        [list(zip(sources, ordering)) for ordering in permutations(targets)]
        for sources, targets in by_label.values()
    ]
    for selection in cartesian(*choices):
        pinned = {}
        for pairs in selection:
            for source, target in pairs:
                if (source in parent) != (target in parent):
                    break
                if pinned.setdefault(heavy(source), heavy(target)) != heavy(target):
                    break
            else:
                continue
            break
        else:
            initial_map = {
                left_atoms[source]: right_atoms[target]
                for source, target in pinned.items()
            }
            def preserves(mapping):
                sigma = {atom.id: image.id for atom, image in mapping.items()}
                return _permutation_preserves_species(
                    sigma, reactants, reactant_states
                ) and (
                    products is None
                    or _permutation_preserves_species(sigma, products, product_states)
                )

            # the first mapping that preserves the species decides: the
            # others (exponential in the symmetric branches) are never listed
            if left_combined.find_first_isomorphism(
                right_combined, initial_map=initial_map, save_order=True, strict=False,
                accept=preserves,
            ) is not None:
                return True
    return False


def _collapse_automorphic_attributions(attributions, reactants, products=None):
    """Keep one deterministic representative per transition-automorphism orbit."""
    representatives = []
    for attribution in sorted(attributions):
        if not any(
            _transition_automorphism_exists(representative, attribution, reactants, products)
            for representative in representatives
        ):
            representatives.append(attribution)
    return representatives


def _u2_roots_from_attributions(
    data, reactants, products, attributions, collapsed, attribution_evidence=None
) -> list[dict[str, Any]]:
    """Bind u2 centres to recipe roles across verified attribution orbits.

    Ambiguity is declared only when the orbits disagree about the roles of a
    u2 centre; disagreement on other labels (equivalent H atoms, resonance-
    equivalent ``*3`` choices) does not matter to the policy.
    """
    roles_by_root: dict[tuple[int, str], set[str | None]] = {}
    for attribution in collapsed:
        for atom_index, label in attribution:
            for side in _stored_u2_roles(data, reactants, products, atom_index):
                roles_by_root.setdefault((atom_index, side), set()).add(label)
    for key, labels in roles_by_root.items():
        for attribution in collapsed:
            if key[0] not in {atom_index for atom_index, _ in attribution}:
                labels.add(None)
    roots = []
    for (atom_index, side), labels in sorted(roles_by_root.items()):
        recipe_labels = sorted(label for label in labels if label is not None)
        root = {
            "reactant_atom_index": atom_index,
            "recipe_label": "|".join(recipe_labels),
            "record_role": side,
            "family_forward_role": side,
            "attribution": "verified",
            "attribution_count": len(attributions),
            "attribution_orbits": len(collapsed),
            "admissible_roles": [
                {"recipe_label": label, "family_forward_role": side}
                for label in recipe_labels
            ],
        }
        if attribution_evidence is not None:
            root["attribution_evidence"] = copy.deepcopy(attribution_evidence)
        if len(labels) > 1:
            root.update(
                attribution="ambiguous",
                attribution_caveat=(
                    "verified attributions disagree on the recipe role of this "
                    "u2 centre: "
                    + ", ".join(label or "spectator" for label in sorted(labels, key=str))
                ),
            )
        roots.append(root)
    return roots


def _unverified_u2_roots(
    data, reactants, products, reason, attribution_evidence=None
) -> list[dict[str, Any]]:
    """Keep every touched stored u2 centre in-policy when attribution fails."""
    touched = _touched_atom_indices(data.get("bond_ops", []))
    roots = [
        {
            "reactant_atom_index": atom_index,
            "recipe_label": "__runtime_recipe_root_unresolved__",
            "record_role": side,
            "family_forward_role": side,
            "mapping_verified": False,
            "mapping_error": reason,
            "attribution": "unverified",
            "admissible_roles": None,
        }
        for atom_index in sorted(touched)
        for side in sorted(_stored_u2_roles(data, reactants, products, atom_index))
    ]
    if attribution_evidence is not None:
        for root in roots:
            root["attribution_evidence"] = copy.deepcopy(attribution_evidence)
    return roots


def _mapped_reaction_u2_roots(
    family,
    reaction,
    record: EventRecord | dict[str, Any] | None = None,
    generation_cache: dict[Any, Any] | None = None,
    generation_stats: dict[str, dict[str, float | int]] | None = None,
) -> list[dict[str, Any]]:
    """Map recipe-labelled u2 centres onto a stored or source transition.

    With ``record`` the roots are bound to the stored transition by
    :func:`_verified_attributions`; an empty list means the verified reacting
    centre carries no u2 carbon.  When no attribution verifies, every touched
    stored u2 centre is returned unverified with no admissible role, so the
    policy can never mistake an attribution failure for support.  Without
    ``record`` (training sources) the family labels the reaction itself.
    """
    mapping_reaction = (
        _reaction_from_record(record) if record is not None else reaction
    )
    if not any(
        atom.element.number == 6 and atom.radical_electrons == 2
        for participant in (
            mapping_reaction.reactants + mapping_reaction.products
        )
        for atom in _stored_form_molecule(participant).atoms
    ):
        return []
    original_reactants = [
        _stored_form_molecule(participant).copy(deep=True)
        for participant in mapping_reaction.reactants
    ]
    recipe_labels = {
        token
        for action in family.forward_recipe.actions
        for token in action
        if isinstance(token, str) and token.startswith("*")
    }
    stored_products = [
        _stored_form_molecule(participant).copy(deep=True)
        for participant in mapping_reaction.products
    ]
    if record is None:
        labeled = copy.deepcopy(mapping_reaction)
        family.add_atom_labels_for_reaction(
            labeled, output_with_resonance=False, save_order=True
        )
        _tag_atom_ids(original_reactants)
        collapsed = _collapse_automorphic_attributions(
            _participant_label_attributions(
                labeled.reactants, original_reactants, recipe_labels
            ),
            original_reactants,
        )
        label_indices: dict[str, set[int]] = {}
        for attribution in collapsed:
            for atom_index, label in attribution:
                label_indices.setdefault(label, set()).add(atom_index)
        roots = []
        for side in ("reactant", "product"):
            for participant in getattr(labeled, f"{side}s"):
                molecule = _stored_form_molecule(participant)
                for atom in molecule.atoms:
                    if (
                        atom.label not in recipe_labels
                        or atom.element.number != 6
                        or atom.radical_electrons != 2
                    ):
                        continue
                    indices = label_indices.get(atom.label, set())
                    persistent, resonance_count = _persistent_labeled_u2(
                        molecule, atom
                    )
                    root = {
                        "reactant_atom_index": min(indices) if indices else -1,
                        "recipe_label": atom.label,
                        "record_role": side,
                        "family_forward_role": side,
                        "persistent_neutral_divalent_carbon": persistent,
                        "resonance_form_count": resonance_count,
                        "attribution_orbits": len(collapsed),
                    }
                    if len(indices) != 1:
                        root.update(
                            mapping_verified=False,
                            mapping_error=(
                                f"mapped recipe root {atom.label} is ambiguous "
                                "across participant correspondences"
                            ),
                        )
                    roots.append(root)
        return roots

    data = record.to_dict() if isinstance(record, EventRecord) else record
    if generation_cache is None:
        generation_cache = _APPLICABILITY_GENERATION_CACHE.get()
    if generation_stats is None:
        generation_stats = _APPLICABILITY_GENERATION_STATS.get()
    _tag_atom_ids(original_reactants)
    try:
        tracked_products, _ = _apply_record(data, original_reactants)
    except ValueError as error:
        return _unverified_u2_roots(
            data,
            original_reactants,
            stored_products,
            f"stored rewrite is invalid: {error}",
        )
    attributions, failure, attribution_evidence = _verified_attributions(
        family,
        data,
        original_reactants,
        tracked_products,
        recipe_labels,
        generation_cache,
        generation_stats,
    )
    if not attributions:
        return _unverified_u2_roots(
            data,
            original_reactants,
            stored_products,
            failure,
            attribution_evidence,
        )
    roots = _u2_roots_from_attributions(
        data,
        original_reactants,
        stored_products,
        attributions,
        _collapse_automorphic_attributions(
            attributions, original_reactants, tracked_products
        ),
        attribution_evidence,
    )
    # A persistent u2 carbon the rewrite touches must hold a recipe role; one
    # that no verified attribution labels stays in-policy, unverified.
    labelled = {atom_index for attribution in attributions for atom_index, _ in attribution}
    return roots + [
        root
        for root in _unverified_u2_roots(
            data,
            original_reactants,
            stored_products,
            "persistent u2 centre touched by the stored rewrite carries no "
            "verified recipe role",
            attribution_evidence,
        )
        if root["reactant_atom_index"] not in labelled
        and _stored_u2_persistence(data, original_reactants, stored_products, root)
    ]


def _stored_u2_persistence(data, reactants, products, root) -> bool:
    """Return whether a stored u2 centre keeps u2 in every resonance form."""
    atoms = [atom for molecule in reactants for atom in molecule.atoms]
    atom = atoms[root["reactant_atom_index"]]
    molecule = next(item for item in reactants if atom in item.atoms)
    if root["record_role"] == "product":
        heavy = [item for item in atoms if item.element.number != 1]
        product_heavy = [
            item
            for product in products
            for item in product.atoms
            if item.element.number != 1
        ]
        atom_map = {int(key): int(value) for key, value in data.get("atom_map", {}).items()}
        atom = product_heavy[atom_map[heavy.index(atom)]]
        molecule = next(item for item in products if atom in item.atoms)
    return _persistent_labeled_u2(molecule, atom)[0]


def _training_source_domain(
    family, reaction, cache
) -> list[dict[str, Any]] | None:
    """Serialize calibrated contributors selected by an RMG estimate."""
    if getattr(family, "auto_generated", True):
        return None
    training, source = family.extract_source_from_comments(reaction)
    rule_entries = []
    if training:
        entries = [(source[1], 1.0, source[2], None)]
    else:
        details = source[1]
        entries = [
            (entry, float(weight), False, rule)
            for rule, entry, weight in details.get("training", [])
        ]
        rule_entries = details.get("rules", [])
    domain = []
    for entry, weight, reverse, rule in entries:
        key = (family.label, entry.index, bool(reverse))
        if key not in cache:
            source_reaction = copy.deepcopy(entry.item)
            if reverse:
                source_reaction.reactants, source_reaction.products = (
                    source_reaction.products,
                    source_reaction.reactants,
                )
            cache[key] = _mapped_reaction_u2_roots(family, source_reaction)
        mapped_roots = copy.deepcopy(cache[key])
        domain.append(
            {
                "source": {
                    "kind": "training",
                    "entry_index": entry.index,
                    "entry_label": entry.label,
                    "rule_index": getattr(rule, "index", None),
                    "weight": weight,
                    "stored_reverse": bool(reverse),
                },
                "mapped_roots": mapped_roots,
            }
        )
    domain.extend(
        {
            "source": {
                "kind": "rule",
                "entry_index": entry.index,
                "entry_label": entry.label,
                "weight": float(weight),
            },
            "mapped_roots": None,
        }
        for entry, weight in rule_entries
    )
    return domain or None


def _reaction_from_record(record: EventRecord | dict[str, Any]):
    """Reconstruct the exact stored direction for family root labeling."""
    from rmgpy.molecule.molecule import Molecule
    from rmgpy.reaction import Reaction
    from rmgpy.species import Species

    def make_side(graphs):
        participants = []
        for graph in graphs:
            participant = Species()
            participant.molecule = [Molecule().from_adjacency_list(graph)]
            participants.append(participant)
        return participants

    data = record.to_dict() if isinstance(record, EventRecord) else record
    return Reaction(
        reactants=make_side(data["reactant_graphs"]),
        products=make_side(data["product_graphs"]),
    )


def _stored_u2_root_fallback(
    record: EventRecord | dict[str, Any]
) -> list[dict[str, Any]]:
    """Bind touched u2 atoms when family relabeling cannot survive normalization."""
    from rmgpy.molecule.molecule import Molecule

    data = record.to_dict() if isinstance(record, EventRecord) else record
    reactant_atoms = [
        atom
        for graph in data.get("reactant_graphs", [])
        for atom in Molecule().from_adjacency_list(graph).atoms
    ]
    touched = _touched_atom_indices(data.get("bond_ops", []))
    roots = []
    reactant_u2 = {
        index
        for index in touched
        if reactant_atoms[index].element.number == 6
        and reactant_atoms[index].charge == 0
        and reactant_atoms[index].radical_electrons == 2
    }
    product_u2 = {
        operation["atom"]
        for operation in data.get("bond_ops", [])
        if operation.get("action") == "set_radical" and operation.get("value") == 2
    }
    for side, indices in (("reactant", reactant_u2), ("product", product_u2)):
        for index in sorted(indices):
            roots.append(
                {
                    "reactant_atom_index": index,
                    "recipe_label": "__runtime_recipe_root_unresolved__",
                    "record_role": side,
                    "family_forward_role": side,
                    "mapping_verified": False,
                    "mapping_error": (
                        "family relabeling failed; exact touched atom is bound to "
                        "the stored rewrite"
                    ),
                    "attribution": "unverified",
                    "admissible_roles": None,
                }
            )
    return roots


def _atom_total_order(atom) -> tuple[Any, ...]:
    """Explicit order for RMG atoms; never inherit container iteration order."""
    identifier = getattr(atom, "id", None)
    if not isinstance(identifier, int):
        identifier = -1
    neighbors = tuple(
        sorted(
            (
                getattr(neighbor.element, "number", 0),
                getattr(neighbor, "id", -1),
                str(bond.order),
            )
            for neighbor, bond in getattr(atom, "edges", {}).items()
        )
    )
    return (
        getattr(atom.element, "number", 0),
        getattr(atom.element, "isotope", -1),
        getattr(atom, "radical_electrons", 0),
        getattr(atom, "lone_pairs", 0),
        getattr(atom, "charge", 0),
        getattr(atom, "label", ""),
        neighbors,
        identifier,
    )


def _label_map_number(label: str) -> int:
    """A stable positive RDKit atom-map number standing for an RMG label."""
    if not label:
        return 0
    return 1 + int.from_bytes(hashlib.sha256(label.encode()).digest()[:3], "big")


def _rdkit_atom_ranks(molecule, *, faithful: bool, break_ties: bool = True):
    """RDKit canonical ranks in ``molecule.atoms`` order, with the RDKit view.

    ``faithful`` ranks RMG's own graph: labels as atom-map numbers and bond
    orders as written, without aromaticity perception (which would equate
    the two mirror Kekule drawings of a ring).  Otherwise RDKit's sanitized
    view is ranked, as every artifact before I-122 did.
    """
    from rdkit import Chem
    from rmgpy.molecule.converter import to_rdkit_mol

    rdkit_molecule, mapping = to_rdkit_mol(
        molecule,
        remove_h=False,
        return_mapping=True,
        sanitize=not faithful,
        save_order=True,
    )
    if faithful:
        for atom in molecule.atoms:
            if atom.label:
                rdkit_molecule.GetAtomWithIdx(mapping[atom]).SetAtomMapNum(
                    _label_map_number(atom.label)
                )
        rdkit_molecule.UpdatePropertyCache(strict=False)
    ranks = list(
        Chem.CanonicalRankAtoms(
            rdkit_molecule,
            breakTies=break_ties,
            includeChirality=True,
            includeIsotopes=True,
            includeAtomMaps=True,
        )
    )
    return [ranks[mapping[atom]] for atom in molecule.atoms], rdkit_molecule, mapping


def _rdkit_view_is_faithful(molecule, rdkit_molecule, mapping) -> bool:
    """True when RDKit's sanitized graph sees everything RMG's adjacency prints."""
    if any(atom.label for atom in molecule.atoms):
        return False
    for bond in molecule.get_all_edges():
        rdkit_bond = rdkit_molecule.GetBondBetweenAtoms(
            mapping[bond.vertex1], mapping[bond.vertex2]
        )
        if rdkit_bond is None or rdkit_bond.GetIsAromatic() != (bond.order == 1.5):
            return False
    return True


def _canonical_rmg_order(molecule) -> list[Any]:
    """A canonical atom order of an RMG molecule as RMG writes it.

    RDKit's sanitized ranking is kept whenever it already sees RMG's whole
    graph, so unlabelled molecules RDKit perceives exactly as RMG draws them
    keep their pre-I-122 order.  A labelled molecule, or a Kekule ring RDKit
    would aromatize, is ranked on its faithful graph instead: otherwise
    symmetry-equivalent atoms tie for RDKit, the tie is broken by input atom
    order (generator traversal order), and the label or double bond lands on
    either equivalent atom.
    """
    ranks, rdkit_molecule, mapping = _rdkit_atom_ranks(molecule, faithful=False)
    if not _rdkit_view_is_faithful(molecule, rdkit_molecule, mapping):
        ranks, _, _ = _rdkit_atom_ranks(molecule, faithful=True)
    if len(ranks) != len(set(ranks)):
        raise ValueError("RDKit did not produce a canonical total atom order")
    rank = {id(atom): value for atom, value in zip(molecule.atoms, ranks)}
    return sorted(molecule.atoms, key=lambda atom: rank[id(atom)])


def _ordered_atoms(molecule) -> list[Any]:
    """The canonical atom order of ``molecule`` (the active reaction frame's, if any)."""
    frame = _ATOM_ORDER_FRAME.get()
    if frame is not None and id(molecule) in frame:
        return list(frame[id(molecule)][1])
    if molecule.__class__.__module__.startswith("rmgpy."):
        return _canonical_rmg_order(molecule)
    return sorted(molecule.atoms, key=_atom_total_order)


# --- reaction frames -------------------------------------------------------------
#
# A canonical order fixes each molecule's adjacency text, but a molecule with
# symmetry has several orders giving that same text (one per automorphism of
# its labelled graph).  Which one RDKit returns depends on the input atom
# order.  Fields that relate atoms ACROSS molecules (the atom map, the bond
# rewrite) differ between those orders, so they would depend on generator
# traversal order and on which degenerate path RMG kept.  A reaction frame
# picks, among all text-preserving orders, the one minimizing the rewrite
# (reactant side) and then the atom map (product side): a function of the
# reaction alone.

REACTION_FRAME_AUTOMORPHISM_LIMIT = 4096
REACTION_FRAME_SEARCH_LIMIT = 1 << 16


def _automorphic_orders(molecule, base: list[Any]) -> list[list[Any]]:
    """Every atom order with the same labelled adjacency text as ``base``.

    Automorphisms are enumerated on the heavy-atom graph, coloured by RDKit's
    faithful symmetry classes (labels, charges, radicals, hydrogen counts) and
    RMG bond orders; hydrogens follow their heavy atom.  The base order is
    first.
    """
    from networkx import Graph
    from networkx.algorithms.isomorphism import GraphMatcher

    classes, _, _ = _rdkit_atom_ranks(molecule, faithful=True, break_ties=False)
    colour = {id(atom): value for atom, value in zip(molecule.atoms, classes)}
    position = {id(atom): index for index, atom in enumerate(base)}
    heavy = [atom for atom in base if atom.element.number != 1]
    if len(heavy) < 2:
        return [list(base)]
    graph = Graph()
    for atom in heavy:
        graph.add_node(id(atom), colour=colour[id(atom)])
    for atom in heavy:
        for neighbour, bond in atom.edges.items():
            if neighbour.element.number != 1:
                graph.add_edge(id(atom), id(neighbour), order=bond.order)
    hydrogens = {
        id(atom): sorted(
            (neighbour for neighbour in atom.edges if neighbour.element.number == 1),
            key=lambda hydrogen: (colour[id(hydrogen)], position[id(hydrogen)]),
        )
        for atom in heavy
    }
    by_id = {id(atom): atom for atom in heavy}
    matcher = GraphMatcher(
        graph,
        graph,
        node_match=lambda first, second: first["colour"] == second["colour"],
        edge_match=lambda first, second: first["order"] == second["order"],
    )
    orders = []
    for mapping in matcher.isomorphisms_iter():
        if len(orders) >= REACTION_FRAME_AUTOMORPHISM_LIMIT:
            raise ValueError(
                "reaction frame: more than "
                f"{REACTION_FRAME_AUTOMORPHISM_LIMIT} automorphisms of one molecule"
            )
        image = {}
        for atom in heavy:
            target = mapping[id(atom)]
            image[id(atom)] = by_id[target]
            for hydrogen, target_hydrogen in zip(
                hydrogens[id(atom)], hydrogens[target]
            ):
                if colour[id(hydrogen)] != colour[id(target_hydrogen)]:
                    raise ValueError("reaction frame: hydrogen classes disagree")
                image[id(hydrogen)] = target_hydrogen
        orders.append([image.get(id(atom), atom) for atom in base])
    identity = [id(atom) for atom in base]
    orders.sort(key=lambda order: [id(atom) for atom in order] != identity)
    return orders


def _side_orders(molecules, bases) -> list[tuple[list[Any], ...]]:
    alternatives = [_automorphic_orders(molecule, bases[id(molecule)]) for molecule in molecules]
    total = math.prod(len(item) for item in alternatives)
    if total > REACTION_FRAME_SEARCH_LIMIT:
        raise ValueError(
            f"reaction frame: {total} symmetric orders exceed "
            f"{REACTION_FRAME_SEARCH_LIMIT}"
        )
    return list(product(*alternatives))


def _rewrite_ops(reactant_atoms, product_by_id, before, after) -> list[dict[str, Any]]:
    """The bond and atom-state rewrite, in artifact (reactant index) order.

    Bonds are listed by their sorted artifact index pair, never by raw atom id:
    ids come from RMG's process-global counter and wrap from 32767 to -32768.
    """
    reactant_index = {atom.id: index for index, atom in enumerate(reactant_atoms)}
    changed = []
    for pair in set(before) | set(after):
        old, new = before.get(pair), after.get(pair)
        if old == new:
            continue
        if not all(identifier in reactant_index for identifier in pair):
            raise ValueError(
                "bond rewrite references an atom absent from the reactants"
            )
        changed.append((sorted(reactant_index[identifier] for identifier in pair), old, new))
    ops = []
    for atoms, old, new in sorted(changed, key=lambda item: item[0]):
        if old is not None:
            ops.append({"action": "break", "atoms": list(atoms), "order": old})
        if new is not None:
            ops.append({"action": "form", "atoms": list(atoms), "order": new})
    attributes = (
        ("radical_electrons", "set_radical"),
        ("charge", "set_charge"),
        ("lone_pairs", "set_lone_pairs"),
        ("implicit_hydrogens", "set_implicit_hydrogens"),
    )
    for index, reactant_atom in enumerate(reactant_atoms):
        product_atom = product_by_id[reactant_atom.id]
        for attribute, action in attributes:
            old = getattr(reactant_atom, attribute, 0)
            new = getattr(product_atom, attribute, 0)
            if old != new:
                ops.append({"action": action, "atom": index, "value": int(new)})
    return ops


def _ops_key(ops) -> tuple:
    return tuple(
        (op["action"], tuple(op.get("atoms", ())), op.get("atom", -1), str(op.get("order", op.get("value"))))
        for op in ops
    )


def _heavy_map_key(reactant_atoms, product_atoms) -> tuple[int, ...]:
    product_index = {
        atom.id: index
        for index, atom in enumerate(
            atom for atom in product_atoms if atom.element.number != 1
        )
    }
    return tuple(
        product_index.get(atom.id, -1)
        for atom in reactant_atoms
        if atom.element.number != 1
    )


def _settle_hydrogens(choice, colour, before, after, states):
    """Order interchangeable hydrogens by what the reaction does to them.

    Hydrogens of one colour on one heavy atom are interchangeable for the
    adjacency text, so heavy-atom symmetry alone leaves which of them is the
    one that moves to their input order.  Here the group's positions go to
    its hydrogens sorted by their change: partner positions and the bond
    orders and atom states before and after.
    """
    atoms = [atom for order in choice for atom in order]
    position = {atom.id: index for index, atom in enumerate(atoms)}
    changes = {}
    for pair in set(before) | set(after):
        if before.get(pair) == after.get(pair):
            continue
        for identifier, partner in (pair, pair[::-1]):
            changes.setdefault(identifier, []).append(
                (position.get(partner, -1), str(before.get(pair)), str(after.get(pair)))
            )

    def signature(hydrogen):
        return (
            tuple(sorted(changes.get(hydrogen.id, ()))),
            tuple(str(value) for value in states.get(hydrogen.id, ())),
        )

    settled = []
    for order in choice:
        order = list(order)
        index_of = {id(atom): index for index, atom in enumerate(order)}
        for atom in order:
            if atom.element.number == 1:
                continue
            groups = {}
            for neighbour in atom.edges:
                if neighbour.element.number == 1:
                    groups.setdefault(colour[id(neighbour)], []).append(neighbour)
            for group in groups.values():
                if len(group) < 2:
                    continue
                slots = sorted(index_of[id(hydrogen)] for hydrogen in group)
                ranked = sorted(
                    group,
                    key=lambda hydrogen: (signature(hydrogen), index_of[id(hydrogen)]),
                )
                for slot, hydrogen in zip(slots, ranked):
                    order[slot] = hydrogen
                index_of = {id(item): index for index, item in enumerate(order)}
        settled.append(order)
    return tuple(settled)


def _atom_states(reactants, products) -> dict[int, tuple]:
    """Per atom id: radicals, charge and lone pairs on both sides."""
    attributes = ("radical_electrons", "charge", "lone_pairs", "implicit_hydrogens")
    states = {}
    for side, molecules in enumerate((reactants, products)):
        for molecule in molecules:
            for atom in molecule.atoms:
                states.setdefault(atom.id, [None, None])[side] = tuple(
                    getattr(atom, name, 0) for name in attributes
                )
    return {key: tuple(value) for key, value in states.items() if value[0] != value[1]}


def _reaction_frame(reaction) -> dict[int, tuple[Any, list[Any]]] | None:
    """Canonical text-preserving orders of every molecule of ``reaction``.

    The reactant orders minimize the bond rewrite; the product orders then
    minimize the heavy-atom map.  Returns None for non-RMG test doubles.
    """
    reactants = [_molecule(item) for item in reaction.reactants]
    products = [_molecule(item) for item in reaction.products]
    molecules = reactants + products
    if not all(
        molecule.__class__.__module__.startswith("rmgpy.") for molecule in molecules
    ) or len({id(molecule) for molecule in molecules}) != len(molecules):
        return None
    bases = {id(molecule): _canonical_rmg_order(molecule) for molecule in molecules}
    before, after = _bonds(reaction.reactants), _bonds(reaction.products)
    product_by_id = {atom.id: atom for molecule in products for atom in molecule.atoms}
    colour = {}
    for molecule in molecules:
        classes, _, _ = _rdkit_atom_ranks(molecule, faithful=True, break_ties=False)
        colour.update(
            {id(atom): value for atom, value in zip(molecule.atoms, classes)}
        )
    states = _atom_states(reactants, products)
    best_key, reactant_choices = None, []
    for choice in _side_orders(reactants, bases):
        choice = _settle_hydrogens(choice, colour, before, after, states)
        atoms = [atom for order in choice for atom in order]
        key = _ops_key(_rewrite_ops(atoms, product_by_id, before, after))
        if best_key is None or key < best_key:
            best_key, reactant_choices = key, [choice]
        elif key == best_key:
            reactant_choices.append(choice)
    product_choices = _side_orders(products, bases)
    if len(reactant_choices) * len(product_choices) > REACTION_FRAME_SEARCH_LIMIT:
        # Every reactant order tying on the rewrite preserves the whole
        # reaction, so it is carried onto a product symmetry: one reactant
        # order and every product order reach the same minimal map.
        reactant_choices = reactant_choices[:1]
    best = None
    for reactant_choice in reactant_choices:
        reactant_atoms = [atom for order in reactant_choice for atom in order]
        for product_choice in product_choices:
            key = _heavy_map_key(
                reactant_atoms, [atom for order in product_choice for atom in order]
            )
            if best is None or key < best[0]:
                best = (key, reactant_choice, product_choice)
    _, reactant_choice, product_choice = best
    # Hydrogens are outside the heavy-atom map; settle them for the reverse
    # rewrite, which reads the product order.
    product_choice = _settle_hydrogens(product_choice, colour, after, before, states)
    return {
        id(molecule): (molecule, list(order))
        for molecule, order in zip(
            reactants + products, list(reactant_choice) + list(product_choice)
        )
    }


@contextmanager
def _reaction_frame_scope(reaction):
    """Fix the molecule representatives and atom orders of ``reaction``.

    Inside the scope ``_molecule`` is memoized (so the frame's molecules are
    the ones every field reads) and ``_ordered_atoms`` returns the frame's
    orders.  An enclosing frame covering the same molecules is reused, which
    is how a forward record and its reverse share one frame.
    """
    cache_token = (
        _PAIR_MOLECULE_CACHE.set({}) if _PAIR_MOLECULE_CACHE.get() is None else None
    )
    frame_token = None
    try:
        participants = list(getattr(reaction, "reactants", ()) or ()) + list(
            getattr(reaction, "products", ()) or ()
        )
        current = _ATOM_ORDER_FRAME.get() or {}
        if participants and not all(
            id(_molecule(item)) in current for item in participants
        ):
            frame = _reaction_frame(reaction)
            if frame is not None:
                frame_token = _ATOM_ORDER_FRAME.set({**current, **frame})
        yield
    finally:
        if frame_token is not None:
            _ATOM_ORDER_FRAME.reset(frame_token)
        if cache_token is not None:
            _PAIR_MOLECULE_CACHE.reset(cache_token)


def _canonical_adjacency(molecule) -> str:
    clone = molecule.copy(deep=True)
    clone.atoms = _ordered_atoms(clone)
    return clone.to_adjacency_list(remove_h=False)


def _perceived_smiles(molecule) -> str:
    """RDKit's canonical SMILES of the sanitized (aromaticity-perceived) graph.

    RMG's filtered resonance set depends on the starting atom order, but the
    sanitized view collapses the Kekule-level differences between its members:
    the set of these strings is a function of the species alone.
    """
    if molecule.__class__.__module__.startswith("rmgpy."):
        try:
            from rdkit import Chem
            from rmgpy.molecule.converter import to_rdkit_mol

            return Chem.MolToSmiles(
                to_rdkit_mol(molecule, remove_h=False, sanitize=True, save_order=False)
            )
        except Exception:
            pass
    clone = molecule.copy(deep=True)
    return clone.to_smiles() if hasattr(clone, "to_smiles") else ""


def _molecule_total_order(molecule) -> tuple[str, str]:
    return _perceived_smiles(molecule), _canonical_adjacency(molecule)


def _canonical_resonance_representative(molecule):
    """Collapse arbitrary Kekule localization to RMG's aromatic graph form."""
    if not molecule.__class__.__module__.startswith("rmgpy."):
        return molecule
    from rmgpy.molecule.resonance import generate_aromatic_resonance_structure

    aromatic = generate_aromatic_resonance_structure(
        molecule, copy=True, save_order=True
    )
    return aromatic[0] if aromatic else molecule


def _molecule(species_or_molecule):
    cache = _PAIR_MOLECULE_CACHE.get()
    identity = id(species_or_molecule)
    if cache is not None and identity in cache:
        return cache[identity][1]
    if not hasattr(species_or_molecule, "molecule"):
        selected = _canonical_resonance_representative(species_or_molecule)
    else:
        molecules = species_or_molecule.molecule
        if not molecules:
            raise ValueError("compiled species has no molecular graph")
        candidates = [_canonical_resonance_representative(item) for item in molecules]
        selected = min(candidates, key=_molecule_total_order)
    if cache is not None:
        cache[identity] = species_or_molecule, selected
    return selected


def _formula(molecules: Iterable) -> dict[str, int]:
    result: dict[str, int] = {}
    for item in molecules:
        for element, count in _molecule(item).get_element_count().items():
            result[element] = result.get(element, 0) + int(count)
    return dict(sorted(result.items()))


def _radicals(molecules: Iterable) -> int:
    return sum(
        atom.radical_electrons for item in molecules for atom in _molecule(item).atoms
    )


def _implicit_h(molecules: Iterable) -> int:
    return sum(
        getattr(atom, "implicit_hydrogens", 0)
        for item in molecules
        for atom in _molecule(item).atoms
    )


def _bonds(molecules: Iterable) -> dict[tuple[int, int], str]:
    result = {}
    for item in molecules:
        for bond in _molecule(item).get_all_edges():
            a, b = sorted((bond.vertex1.id, bond.vertex2.id))
            result[(a, b)] = str(bond.order)
    return result


def _canonical_atom_map(reaction) -> dict[int, int]:
    with _reaction_frame_scope(reaction):
        return _canonical_atom_map_in_frame(reaction)


def _canonical_atom_map_in_frame(reaction) -> dict[int, int]:
    reactant_atoms = [
        atom
        for item in reaction.reactants
        for atom in _ordered_atoms(_molecule(item))
        if atom.element.number != 1
    ]
    product_atoms = [
        atom
        for item in reaction.products
        for atom in _ordered_atoms(_molecule(item))
        if atom.element.number != 1
    ]
    reactant_index = {atom.id: index for index, atom in enumerate(reactant_atoms)}
    product_index = {atom.id: index for index, atom in enumerate(product_atoms)}
    if set(reactant_index) != set(product_index):
        raise ValueError("heavy-atom ids are not conserved by the generated reaction")
    return {
        reactant_index[identifier]: product_index[identifier]
        for identifier in sorted(reactant_index)
    }


def _bond_ops(reaction) -> list[dict[str, Any]]:
    with _reaction_frame_scope(reaction):
        reactant_atoms = [
            atom
            for item in reaction.reactants
            for atom in _ordered_atoms(_molecule(item))
        ]
        product_by_id = {
            atom.id: atom
            for item in reaction.products
            for atom in _ordered_atoms(_molecule(item))
        }
        return _rewrite_ops(
            reactant_atoms,
            product_by_id,
            _bonds(reaction.reactants),
            _bonds(reaction.products),
        )


def _template(reaction) -> str:
    template = getattr(reaction, "template", None) or []
    return ";".join(getattr(item, "label", str(item)) for item in template)


def _proxy_fingerprint(proxy, *, include_padding: bool = False) -> dict[str, Any]:
    """Structural, rather than object-identity, provenance for a proxy input."""
    def declared_molecule(participant):
        molecules = getattr(participant, "molecule", None)
        return molecules[0] if molecules else participant

    fingerprint = {
        "site_type": proxy.site_type,
        "frontier": proxy.frontier,
        "metadata": proxy.metadata,
        "participant_site_types": list(proxy.participant_site_types),
        "reactants": [
            _canonical_adjacency(_molecule(item)) for item in proxy.reactants
        ],
    }
    if include_padding:
        fingerprint["artificial_boundaries"] = [
            {
                "participant_index": boundary.participant_index,
                "atom_index": [
                    atom.id for atom in _ordered_atoms(
                        declared_molecule(
                            proxy.reactants[boundary.participant_index]
                        )
                    ) if atom.element.number != 1
                ].index(boundary.atom_id),
                "orientation": boundary.orientation,
                "kind": boundary.kind,
            }
            for boundary in proxy.artificial_boundaries
        ]
        fingerprint["repeat_unit"] = (
            proxy.repeat_unit.provenance() if proxy.repeat_unit is not None else None
        )
    return fingerprint


def _graph_adjacencies(participants: Iterable[Any]) -> list[str]:
    """Serialize participant graphs as stable, explicit-H adjacency lists."""
    return [_canonical_adjacency(_molecule(item)) for item in participants]


def _side_isomorphic(expected, actual) -> bool:
    """Match participant multisets without relying on process-global atom IDs."""
    if len(expected) != len(actual):
        return False
    return any(
        all(
            _molecule(expected[index]).is_isomorphic(
                _molecule(actual[target]), strict=False
            )
            for index, target in enumerate(order)
        )
        for order in permutations(range(len(actual)))
    )


def _side_isomorphism(expected, actual):
    """Return canonical participant and heavy-atom correspondence."""
    if len(expected) != len(actual):
        raise ReactionNotPaddable("production witness participant count changed")
    candidates = []
    for order in permutations(range(len(actual))):
        participant_maps = []
        for expected_index, actual_index in enumerate(order):
            expected_molecule = _molecule(expected[expected_index])
            actual_molecule = _molecule(actual[actual_index])
            mappings = expected_molecule.find_isomorphism(
                actual_molecule, save_order=True, strict=False
            )
            if not mappings:
                break
            expected_heavy = [
                atom for atom in _ordered_atoms(expected_molecule)
                if atom.element.number != 1
            ]
            actual_heavy = [
                atom for atom in _ordered_atoms(actual_molecule)
                if atom.element.number != 1
            ]
            actual_indices = {atom: index for index, atom in enumerate(actual_heavy)}
            canonical_maps = [
                tuple(actual_indices[mapping[atom]] for atom in expected_heavy)
                for mapping in mappings
            ]
            participant_maps.append(min(canonical_maps))
        else:
            candidates.append((order, tuple(participant_maps)))
    if not candidates:
        raise ReactionNotPaddable("production witness graph correspondence changed")
    return min(candidates)


def _remap_witness_projection(projection, expected, actual):
    """Move pre-generation witness indices onto regenerated witness graphs."""
    remapped = copy.deepcopy(projection)
    for side in ("reactants", "products"):
        order, atom_maps = _side_isomorphism(
            getattr(expected, side), getattr(actual, side)
        )
        for item in remapped[side]:
            expected_participant = item["witness_participant_index"]
            item["witness_participant_index"] = order[expected_participant]
            item["witness_atom_index"] = atom_maps[expected_participant][
                item["witness_atom_index"]
            ]
    return remapped


def _remap_padding_references(padding, expected, actual):
    """Move distance-audit references onto regenerated published graphs."""
    remapped = copy.deepcopy(padding)
    for side in ("reactants", "products"):
        order, atom_maps = _side_isomorphism(
            getattr(expected, side), getattr(actual, side)
        )
        references = list(remapped["reacting_atoms"][side]) + [
            boundary[side] for boundary in remapped["artificial_boundaries"]
        ]
        for reference in references:
            expected_participant = reference["participant_index"]
            reference["participant_index"] = order[expected_participant]
            reference["atom_index"] = atom_maps[expected_participant][
                reference["atom_index"]
            ]
    return remapped


def _reverse_padding_references(padding):
    """Reverse two-sided distance references with the rate witness direction."""
    reversed_padding = copy.deepcopy(padding)
    reacting = reversed_padding["reacting_atoms"]
    reacting["reactants"], reacting["products"] = (
        reacting["products"], reacting["reactants"]
    )
    for boundary in reversed_padding["artificial_boundaries"]:
        boundary["reactants"], boundary["products"] = (
            boundary["products"], boundary["reactants"]
        )
    return reversed_padding


def _proxy_padding_summary(records) -> dict[str, int]:
    """Count record dispositions exposed by an enabled padding compile."""
    statuses = [
        (
            record.proxy_padding
            if isinstance(record, EventRecord)
            else record.get("proxy_padding", {})
        ).get("status")
        for record in records
    ]
    return {
        "padded": statuses.count("padded"),
        "not_paddable": statuses.count("not_paddable"),
        "excluded": statuses.count("excluded_unchanged"),
    }


def _padding_exclusion(reason: str) -> dict[str, str]:
    """Describe a rate source that enabled padding deliberately preserves."""
    return {"status": "excluded_unchanged", "reason": reason}


def _resolve_generator(kinetics_database, generation_provider):
    """The explicit generation hook, or else the database's own generator."""
    if generation_provider is not None:
        return generation_provider
    return kinetics_database.generate_reactions_from_families


def _production_padded_root(kinetics_database, reaction, generation_provider):
    """Re-derive one exact padded reaction through RMG's production generator.

    ``generation_provider`` is required so a caller cannot silently omit the
    hook: it has the signature of ``generate_reactions_from_families``; pass
    None explicitly to use the database's own method.
    """
    from rmgpy.species import Species

    if generation_provider is None:
        if not hasattr(kinetics_database, "generate_reactions_from_families"):
            raise ReactionNotPaddable("production family generator is unavailable")
        generation_provider = kinetics_database.generate_reactions_from_families

    generated = generation_provider(
        [
            Species(molecule=[_molecule(item).copy(deep=True)])
            for item in reaction.reactants
        ],
        products=[
            Species(molecule=[_molecule(item).copy(deep=True)])
            for item in reaction.products
        ],
        only_families=[reaction.family],
        # Padding preserves the selected resonance forms. Re-enumerating resonance
        # here is both unnecessary and unbounded for the enlarged witness graphs.
        resonance=False,
    )
    matches = [
        candidate for candidate in generated
        if _side_isomorphic(reaction.reactants, candidate.reactants)
        and _side_isomorphic(reaction.products, candidate.products)
    ]
    if len(matches) != 1:
        raise ReactionNotPaddable(
            f"production root validation found {len(matches)} exact padded reactions"
        )
    return matches[0], len(generated)


def _copy_participant(item):
    """Give the public generator a pristine participant on every invocation."""
    return item.copy(deep=True) if hasattr(item, "copy") else item


def _without_reaction_labels(reaction):
    """Clear RMG's reaction labels from every form of every participant.

    RMG labels the atoms a family template matched (``*``, ``*1``...) while it
    generates, and which participants and resonance forms of a returned
    reaction still carry them is generation state, not chemistry: two
    identical runs return the same reactions with different subsets labelled.
    A label picks a participant's canonical atom order, the resonance form the
    compiler keeps, and the text of its graph, so a surviving label reaches
    the artifact.  The compiler never reads a generated reaction's labels (its
    own label-dependent steps relabel stored forms themselves), so the
    generator's output is cleared once, at the boundary.
    """
    for participant in list(reaction.reactants) + list(reaction.products):
        for molecule in getattr(participant, "molecule", None) or [participant]:
            if hasattr(molecule, "clear_labeled_atoms"):
                molecule.clear_labeled_atoms()
    return reaction


def _is_resonance_derived(reaction) -> bool:
    """RMG exposes resonance products as multi-structure Species objects."""
    return any(
        len(getattr(product, "molecule", ())) > 1 for product in reaction.products
    )


def _cyclic_carbon_ids(participants: Iterable[Any]) -> set[int]:
    result = set()
    for participant in participants:
        molecule = _molecule(participant)
        if not hasattr(molecule, "is_atom_in_cycle"):
            continue
        result.update(
            atom.id
            for atom in molecule.atoms
            if atom.element.number == 6 and molecule.is_atom_in_cycle(atom)
        )
    return result


def _inventory_class(reaction) -> str | None:
    family = getattr(reaction, "family", "")
    before = _bonds(reaction.reactants)
    aromatic_atoms = _cyclic_carbon_ids(reaction.reactants)
    changed_aromatic = False
    formed_at_aromatic = False
    after = _bonds(reaction.products)
    for pair in set(before) | set(after):
        if before.get(pair) != after.get(pair) and any(
            atom in aromatic_atoms for atom in pair
        ):
            changed_aromatic = True
        if (
            pair not in before
            and pair in after
            and any(atom in aromatic_atoms for atom in pair)
        ):
            formed_at_aromatic = True
    if family == "R_Recombination" and formed_at_aromatic:
        return "R1:J_ring"
    if (
        family == "Disproportionation"
        and changed_aromatic
        and _is_resonance_derived(reaction)
    ):
        return "R1:quinoid_disproportionation"
    return None


def _junction_rewrite(
    action: str, attacked: str, attacker: str
) -> list[dict[str, Any]]:
    if action == "create":
        return [
            {"action": "form", "atoms": [attacked, attacker], "order": "1.0"},
            {"action": "set_radical", "atom": attacked, "value": 0},
            {"action": "set_radical", "atom": attacker, "value": 0},
        ]
    if action == "dissociate":
        return [
            {"action": "break", "atoms": [attacked, attacker], "order": "1.0"},
            {"action": "set_radical", "atom": attacked, "value": 1},
            {"action": "set_radical", "atom": attacker, "value": 1},
        ]
    raise ValueError(f"unknown junction action: {action}")


def _junction_ops(
    inventory_class: str | None,
    metadata: dict[str, Any],
    *,
    action: str = "create",
    reverse_event_handle: str = LINK_PLACEHOLDER,
) -> list[dict[str, Any]] | None:
    if inventory_class != "R1:J_ring":
        return None
    junction_kind = metadata.get("junction_kind", "J_para")
    try:
        localisation = R1_JUNCTION_LABELS[junction_kind]
    except KeyError as error:
        raise ValueError(f"unknown R1 junction kind: {junction_kind}") from error
    attacked = localisation["attacked_atom_label"]
    attacker = metadata.get("attacker_site_label", "P9")
    inverse_action = "dissociate" if action == "create" else "create"
    return [
        {
            "action": action,
            "junction_kind": junction_kind,
            "attacker_site_label": attacker,
            "attacked_atom_label": attacked,
            "formed_bond": {"label_pair": [attacked, attacker], "order": "1.0"},
            "chosen_resonance_localisation": localisation[
                "chosen_resonance_localisation"
            ],
            "reflection": localisation["reflection"],
            "reverse_event_handle": reverse_event_handle,
            "exact_inverse_rewrite": _junction_rewrite(
                inverse_action, attacked, attacker
            ),
            "aromaticity": "dearomatised" if action == "create" else "restore",
            "eligibility_refresh": True,
            "subsequent_chemistry_eligible": True,
        }
    ]


def _partition_degeneracy(record: EventRecord, divisor: int) -> EventRecord:
    """Partition one degeneracy-inclusive channel among equivalent records."""
    if divisor < 1:
        raise ValueError("degeneracy divisor must be positive")
    k_table = copy.deepcopy(record.k_table)
    if k_table is not None:
        k_table["k"] = [value / divisor for value in k_table["k"]]
    return replace(
        record,
        raw_path_degeneracy=record.raw_path_degeneracy / divisor,
        degeneracy=record.degeneracy / divisor,
        k_table=k_table,
        event_id="",
    )


def _reverse_view(reaction):
    source = getattr(reaction, "source_reaction", reaction)
    return SimpleNamespace(
        reactants=reaction.products,
        products=reaction.reactants,
        family=getattr(reaction, "family", ""),
        template=getattr(reaction, "template", []),
        degeneracy=getattr(reaction, "degeneracy", 1.0),
        reversible=True,
        kinetics=None,
        source_reaction=source,
    )


def _pair_convention(reactants: Sequence[Any]) -> str:
    if len(reactants) != 2:
        return "ordered-unimolecular"
    same = same_species(*reactants)
    return "unordered-identical-pair N(N-1)/2" if same else "distinct-pair N_A*N_B"


def _participant_inventory(proxy, reaction) -> tuple[list[str], list[int]]:
    declared = list(
        proxy.participant_site_types or [proxy.site_type] * len(reaction.reactants)
    )
    if len(declared) != len(reaction.reactants):
        raise ValueError("proxy participant site types do not match reaction arity")
    site_types = []
    multiplicities = []
    for site_type in declared:
        if site_type in site_types:
            multiplicities[site_types.index(site_type)] += 1
        else:
            site_types.append(site_type)
            multiplicities.append(1)
    return site_types, multiplicities


def _same_participants(first: Sequence[Any], second: Sequence[Any]) -> bool:
    if len(first) != len(second):
        return False
    remaining = list(second)
    for item in first:
        for index, candidate in enumerate(remaining):
            left, right = _molecule(item), _molecule(candidate)
            same = item is candidate or left is right
            if not same and hasattr(item, "is_isomorphic"):
                same = (
                    item.is_isomorphic(candidate, save_order=True)
                    if item.__class__.__module__.startswith("rmgpy.")
                    else item.is_isomorphic(candidate)
                )
            if not same and hasattr(left, "is_isomorphic"):
                same = (
                    left.is_isomorphic(right, save_order=True)
                    if left.__class__.__module__.startswith("rmgpy.")
                    else left.is_isomorphic(right)
                )
            if (
                not same
                and hasattr(left, "to_adjacency_list")
                and hasattr(right, "to_adjacency_list")
            ):
                same = left.to_adjacency_list(
                    remove_h=False
                ) == right.to_adjacency_list(remove_h=False)
            if same:
                del remaining[index]
                break
        else:
            return False
    return True


def _graph_lists_isomorphic(first: Sequence[str], second: Sequence[str]) -> bool:
    from rmgpy.molecule.molecule import Molecule

    if len(first) != len(second):
        return False
    remaining = [Molecule().from_adjacency_list(adjacency) for adjacency in second]
    for adjacency in first:
        molecule = Molecule().from_adjacency_list(adjacency)
        for index, candidate in enumerate(remaining):
            if molecule.is_isomorphic(candidate):
                del remaining[index]
                break
        else:
            return False
    return True


def _graph_list_key(graphs: Sequence[str]) -> tuple[str, ...]:
    """Canonical lookup key; candidate matches are still checked isomorphically."""
    from rmgpy.molecule.molecule import Molecule

    return tuple(
        sorted(Molecule().from_adjacency_list(graph).to_smiles() for graph in graphs)
    )


def _orient_to_proxy(proxy, reaction):
    """Return the generated reaction in the direction initiated by the proxy."""
    if _same_participants(proxy.reactants, reaction.reactants):
        return reaction, "as_generated"
    reverse = _same_participants(proxy.reactants, reaction.products)
    if not reverse and getattr(reaction, "is_forward", None) is False:
        # RMG canonicalizes own_reverse=False families.  A resonance structure
        # of the initiating proxy may then be non-isomorphic to either stored
        # side, but is_forward still records that the input fired in reverse.
        reverse = True
    if reverse:
        attributes = {
            name: getattr(reaction, name)
            for name in ("family", "template", "degeneracy", "reversible", "is_forward")
            if hasattr(reaction, name)
        }
        return (
            SimpleNamespace(
                reactants=reaction.products,
                products=reaction.reactants,
                kinetics=None,
                source_reaction=reaction,
                **attributes,
            ),
            "reversed",
        )
    if getattr(reaction, "is_forward", None) is True:
        return reaction, "as_generated"
    raise ValueError(
        f"generated {reaction.family} reaction does not contain its centred proxy"
    )


def _map_proxy_boundaries_to_reaction(proxy, reaction):
    """Carry annotated proxy ports onto the generated reaction's atom IDs.

    The participant assignment is found on the port atoms (unique up to the
    ports it implies, else ``ambiguous``).  Construction metadata (ports,
    declared caps, repeat coordinates) is then transported through a FULL
    explicit-H isomorphism of each source participant onto its generated
    participant (RMG ``find_isomorphism``, hydrogens included, ports pinned):
    a cap is never kept because its id survived, and a remapped port never
    drops its cap.  Construction-sourced ports whose metadata cannot be
    transported are refused (``ValueError``), never demoted to inference.
    Legacy (inferred) ports keep the old behaviour: no caps."""
    if not proxy.artificial_boundaries:
        return proxy
    initiated, _ = _orient_to_proxy(proxy, reaction)
    targets = list(initiated.reactants)
    boundaries_by_participant = {
        index: [
            boundary
            for boundary in proxy.artificial_boundaries
            if boundary.participant_index == index
        ]
        for index in range(len(proxy.reactants))
    }
    candidates = []
    for source_index, source_participant in enumerate(proxy.reactants):
        source_molecule = _molecule(source_participant)
        matches = []
        source_boundaries = boundaries_by_participant[source_index]
        source_atoms = [
            next(
                atom
                for atom in source_molecule.atoms
                if atom.id == boundary.atom_id
            )
            for boundary in source_boundaries
        ]
        for target_index, target_participant in enumerate(targets):
            target_molecule = _molecule(target_participant)
            if not source_boundaries:
                if source_molecule.is_isomorphic(
                    target_molecule, save_order=True, strict=False
                ):
                    matches.append((target_index, {}))
                continue
            target_by_id = {
                atom.id: atom
                for atom in target_molecule.atoms
                if atom.element.number != 1
            }
            if all(boundary.atom_id in target_by_id for boundary in source_boundaries):
                direct_map = {
                    source_atom: target_by_id[boundary.atom_id]
                    for boundary, source_atom in zip(source_boundaries, source_atoms)
                }
                if source_molecule.is_isomorphic(
                    target_molecule,
                    initial_map=direct_map,
                    save_order=True,
                    strict=False,
                ):
                    matches.append(
                        (
                            target_index,
                            {
                                boundary.atom_id: target_by_id[boundary.atom_id].id
                                for boundary in source_boundaries
                            },
                        )
                    )
                    continue
            candidate_atoms = [
                atom
                for atom in target_molecule.atoms
                if atom.element.number != 1
                and any(
                    atom.element.number == source_atom.element.number
                    and sum(n.element.number != 1 for n in atom.edges)
                    == sum(n.element.number != 1 for n in source_atom.edges)
                    for source_atom in source_atoms
                )
            ]
            for target_atoms in permutations(candidate_atoms, len(source_atoms)):
                initial_map = dict(zip(source_atoms, target_atoms))
                if source_molecule.is_isomorphic(
                    target_molecule,
                    initial_map=initial_map,
                    save_order=True,
                    strict=False,
                ):
                    matches.append(
                        (
                            target_index,
                            {
                                boundary.atom_id: target_atom.id
                                for boundary, target_atom in zip(
                                    source_boundaries, target_atoms
                                )
                            },
                        )
                    )
        candidates.append((source_index, matches))

    assignments = []

    def choose(source_position, used, selected):
        if source_position == len(candidates):
            assignments.append(tuple(selected))
            return
        _, matches = candidates[source_position]
        for target_index, mapping in matches:
            if target_index not in used:
                choose(
                    source_position + 1,
                    used | {target_index},
                    selected + [(target_index, mapping)],
                )

    choose(0, set(), [])
    if not assignments:
        raise ValueError("annotated proxy cannot be mapped onto generated reaction")
    port_options = {}
    for assignment in assignments:
        option = tuple(
            sorted(
                (
                    assignment[boundary.participant_index][0],
                    assignment[boundary.participant_index][1][boundary.atom_id],
                    boundary.orientation,
                    boundary.kind,
                )
                for boundary in proxy.artificial_boundaries
            )
        )
        port_options.setdefault(option, assignment)
    if len(port_options) != 1:
        raise ValueError("artificial boundary mapping is ambiguous")
    (assignment,) = port_options.values()
    construction = any(
        getattr(boundary, "source", None) == "construction"
        for boundary in proxy.artificial_boundaries
    )
    builds = tuple(getattr(proxy, "boundary_builds", ()) or ())
    if construction and len(builds) != len(proxy.reactants):
        raise ValueError(
            "construction boundary metadata lost: the proxy carries no build per participant"
        )
    explicit = {}
    participants = []
    if construction:
        from rmgpy.kmc.boundaries import Participant

        for source_index, source_participant in enumerate(proxy.reactants):
            target_index, port_map = assignment[source_index]
            source_molecule = _molecule(source_participant)
            target_molecule = _molecule(targets[target_index])
            full = _explicit_h_map(source_molecule, target_molecule, port_map)
            metadata = builds[source_index].metadata
            missing = sorted(metadata.atom_ids() - set(full))
            if missing:
                raise ValueError(
                    f"construction boundary metadata lost: atoms {missing} of participant "
                    f"{source_index} are not in the proxy molecule"
                )
            explicit[source_index] = full
            participants.append(
                Participant(
                    target_index,
                    metadata.relabel(full),
                    tuple(atom.id for atom in target_molecule.atoms),
                )
            )
    mapped = []
    for boundary in proxy.artificial_boundaries:
        target_index, port_map = assignment[boundary.participant_index]
        if boundary.source == "construction":
            full = explicit[boundary.participant_index]
            caps = tuple(sorted(full[cap] for cap in boundary.cap_atom_ids))
            source = "construction"
        else:
            caps, source = (), "inferred"
        mapped.append(
            (
                target_index,
                port_map[boundary.atom_id],
                boundary.orientation,
                boundary.kind,
                caps,
                source,
            )
        )
    boundaries = tuple(
        BoundaryPort(
            atom_id=atom_id,
            orientation=orientation,
            participant_index=participant_index,
            kind=kind,
            cap_atom_ids=cap_atom_ids,
            source=source,
        )
        for participant_index, atom_id, orientation, kind, cap_atom_ids, source in sorted(
            mapped
        )
    )
    return replace(
        proxy,
        reactants=tuple(initiated.reactants),
        artificial_boundaries=boundaries,
        boundary_participants=tuple(sorted(participants, key=lambda p: p.index)),
    )


def _pad_production_witness(reaction, proxy, distance, max_heavy_atoms):
    """Production padding of a construction-annotated proxy: the verified
    explicit-H extension path (``proxy_padding.pad_reaction_witness_verified``
    over ``rmgpy.kmc.boundaries``) with the metadata transported by
    ``_map_proxy_boundaries_to_reaction``; the declared repeat unit (named in
    the provenance) and the ports' orientations and caps must agree with
    what the metadata's providers execute."""
    return pad_reaction_witness_verified(
        reaction,
        proxy.artificial_boundaries,
        tuple(getattr(proxy, "boundary_participants", ()) or ()),
        distance,
        max_heavy_atoms=max_heavy_atoms,
        providers=BOUNDARY_PROVIDERS,
        repeat_unit=getattr(proxy, "repeat_unit", None),
    )


def _explicit_h_map(source_molecule, target_molecule, port_map) -> dict[int, int]:
    """Source atom id -> target atom id over EVERY atom (hydrogens included):
    an RMG isomorphism with the port atoms pinned (``port_map``: source port
    id -> target port id).  Deterministic: RMG's first isomorphism with the
    atom order kept (``find_first_isomorphism``: the others, over 6**k for k
    methyl groups, are never listed)."""
    by_id = {atom.id: atom for atom in target_molecule.atoms}
    source_by_id = {atom.id: atom for atom in source_molecule.atoms}
    initial = {source_by_id[a]: by_id[b] for a, b in port_map.items()}
    first = source_molecule.find_first_isomorphism(
        target_molecule, initial_map=initial, save_order=True, strict=False
    )
    if first is None:
        raise ValueError(
            "construction boundary metadata lost: no explicit-H isomorphism of the proxy "
            "participant onto the generated participant"
        )
    full = {a.id: b.id for a, b in first.items()}
    if len(full) != len(source_molecule.atoms) or len(set(full.values())) != len(full):
        raise ValueError("construction boundary metadata lost: the explicit-H map is partial")
    return full


def ps_repeat_unit() -> RepeatUnitGraph:
    """Return the oriented graph extension used by linear PS proxies."""
    return RepeatUnitGraph.from_smiles(
        "polystyrene",
        "CC(c1ccccc1)",
        head_atom_index=0,
        tail_atom_index=1,
    )


_ORIENTATION_OF_TAG = {"backbone_head": "head", "backbone_tail": "tail"}


def construction_ports(name: str, molecule, participant_index: int, metadata):
    """The artificial truncation ports of one participant, read from its
    construction ``metadata`` (``rmgpy.kmc.boundaries``): orientation from
    the port tag, the declared caps, in the molecule's atom order; physical
    ends are not ports."""
    position = {atom.id: index for index, atom in enumerate(molecule.atoms)}
    ports = []
    for port in metadata.ports:
        if not port.artificial:
            continue
        if port.tag not in _ORIENTATION_OF_TAG:
            raise ValueError(f"{name} port {port.port_id} has no chain orientation")
        ports.append(
            BoundaryPort(
                atom_id=port.atom_id,
                orientation=_ORIENTATION_OF_TAG[port.tag],
                participant_index=participant_index,
                cap_atom_ids=tuple(port.cap_atom_ids),
                source="construction",
            )
        )
    return tuple(sorted(ports, key=lambda port: position[port.atom_id]))


def _ps_artificial_ports(
    name: str, molecule, participant_index: int, metadata=None
):
    """Annotate truncation ports; chemical end radicals remain physical.

    With construction ``metadata`` (``rmgpy.kmc.boundaries``) the artificial
    ports, their orientation and their declared caps are read from it, in the
    molecule's atom order (the legacy port order).  Without metadata the old
    inference from phenyl attachment and proxy names is used, and every port
    it returns is flagged ``source="inferred"``."""
    if metadata is not None:
        return construction_ports(name, molecule, participant_index, metadata)
    if name == "styrene":
        return ()
    backbone = [
        atom
        for atom in molecule.atoms
        if atom.element.symbol == "C" and not molecule.is_atom_in_cycle(atom)
    ]
    endpoints = [
        atom
        for atom in backbone
        if sum(neighbor in backbone for neighbor in atom.edges) == 1
    ]
    if len(endpoints) != 2:
        raise ValueError(f"{name} proxy does not have two linear backbone ends")
    physical_ids = {
        atom.id for atom in endpoints if atom.radical_electrons
    } if name.startswith(("end_radical", "benzylic_end_radical")) else set()
    ports = []
    for atom in endpoints:
        if atom.id in physical_ids:
            continue
        phenyl_bearing = any(
            neighbor.element.symbol == "C" and molecule.is_atom_in_cycle(neighbor)
            for neighbor in atom.edges
        )
        ports.append(
            BoundaryPort(
                atom_id=atom.id,
                orientation="tail" if phenyl_bearing else "head",
                participant_index=participant_index,
            )
        )
    return tuple(ports)


def ps_proxy_set(units: int = PS_PROXY_UNITS) -> tuple[SiteProxy, ...]:
    """Centred PS structures; discover firing families through RMG generation.

    Retain the original three-unit structures and add full five-unit contexts
    for the radius-one completeness bound.  All five candidate families are
    tried on every structure, including radical/closed-chain donor pairs.
    """
    from rmgpy.molecule.molecule import Molecule
    from rmgpy.species import Species

    if units < 3:
        raise ValueError("PS proxy contexts require at least three repeat units")
    structures = {
        "pristine": linear_ps_smiles(units),
        "interior_radical": linear_ps_smiles(units, radical_unit=units // 2),
        "doubly_featured": linear_ps_smiles(units, radical_units=(0, 1)),
        "end_radical": linear_ps_smiles(units, radical_end=True),
        "end_radical_short": linear_ps_smiles(units - 1, radical_end=True),
        "benzylic_end_radical": benzylic_ps_end_smiles(units),
        "benzylic_end_radical_short": benzylic_ps_end_smiles(units - 1),
        "junction_radical": linear_ps_smiles(units).replace(
            "c1ccccc1", "c1cc[c]cc1", 1
        ),
        "styrene": "C=Cc1ccccc1",
    }
    species = {}
    builds = {}
    specs = ps_structure_specs(units)
    provider = BOUNDARY_PROVIDERS["polystyrene"]
    for name, smiles in structures.items():
        # the provider builds exactly this molecule (SMILES, update,
        # assign_atom_ids) and records its boundary metadata on the way
        if provider.smiles(specs[name]) != smiles:
            raise ValueError(f"PS boundary provider would change the {name} proxy")
        build = provider.build(name, specs[name])
        builds[name] = build
        species[name] = Species(molecule=[build.molecule])
    unimolecular_candidates = PS_FAMILY_CANDIDATES
    radical_pair_candidates = PS_FAMILY_CANDIDATES
    declarations = (
        (
            (
                "pristine",
                ("pristine",),
                ("pristine",),
                "pristine",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "interior_radical",
                ("interior_radical",),
                ("interior_radical",),
                "featured",
                unimolecular_candidates,
            ),
            (
                "doubly_featured",
                ("doubly_featured",),
                ("doubly_featured",),
                "featured",
                unimolecular_candidates,
            ),
            (
                "end_radical",
                ("end_radical",),
                ("end_radical",),
                "end-proximal",
                unimolecular_candidates,
            ),
            (
                "junction_radical",
                ("junction_radical",),
                ("junction_radical",),
                "junction",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "end_radical+end_radical",
                ("end_radical", "end_radical"),
                ("end_radical", "end_radical"),
                "end-proximal",
                radical_pair_candidates,
            ),
            (
                "junction_radical+end_radical",
                ("junction_radical", "end_radical"),
                ("junction_radical", "end_radical"),
                "junction",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "end_radical+styrene",
                ("end_radical_short" if units == 3 else "end_radical", "styrene"),
                ("end_radical", "styrene"),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
        )
        + (
            (
                "benzylic_end_radical",
                ("benzylic_end_radical",),
                ("benzylic_end_radical",),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "benzylic_end_radical+styrene",
                ("benzylic_end_radical_short", "styrene"),
                ("benzylic_end_radical", "styrene"),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "benzylic_end_radical+pristine",
                ("benzylic_end_radical", "pristine"),
                ("benzylic_end_radical", "pristine"),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "benzylic_end_radical+end_radical",
                ("benzylic_end_radical", "end_radical"),
                ("benzylic_end_radical", "end_radical"),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "benzylic_end_radical+benzylic_end_radical",
                ("benzylic_end_radical", "benzylic_end_radical"),
                ("benzylic_end_radical", "benzylic_end_radical"),
                "end-proximal",
                PS_FAMILY_CANDIDATES,
            ),
            (
                "junction_radical+benzylic_end_radical",
                ("junction_radical", "benzylic_end_radical"),
                ("junction_radical", "benzylic_end_radical"),
                "junction",
                PS_FAMILY_CANDIDATES,
            ),
        )
        + tuple(
            (
                f"{radical}+pristine",
                (radical, "pristine"),
                (radical, "pristine"),
                "junction" if radical == "junction_radical" else "featured",
                PS_FAMILY_CANDIDATES,
            )
            for radical in (
                "interior_radical",
                "end_radical",
                "junction_radical",
            )
        )
    )
    proxies = []
    repeat_unit = ps_repeat_unit()
    for (
        site_type,
        participants,
        participant_site_types,
        context_class,
        proxy_candidates,
    ) in declarations:
        boundaries = tuple(
            boundary
            for participant_index, name in enumerate(participants)
            for boundary in _ps_artificial_ports(
                name,
                species[name].molecule[0],
                participant_index,
                metadata=builds[name].metadata,
            )
        )
        proxies.append(
            SiteProxy(
                site_type,
                tuple(species[name] for name in participants),
                participant_site_types=participant_site_types,
                artificial_boundaries=boundaries,
                repeat_unit=repeat_unit if boundaries else None,
                boundary_builds=tuple(builds[name] for name in participants),
                metadata={
                    "centred": True,
                    "context_class": context_class,
                    "proxy_units": units,
                    "family_candidates": list(proxy_candidates),
                    **(
                        {
                            "junction_kind": "J_para",
                            "attacker_site_label": "P9",
                        }
                        if site_type == "junction_radical+end_radical"
                        else {}
                    ),
                },
            )
        )
    proxies = tuple(proxies)
    if units == 3:
        extended = tuple(
            replace(
                proxy,
                site_type=f"{proxy.site_type}@5",
                metadata={**proxy.metadata, "coverage_site_type": proxy.site_type},
            )
            for proxy in ps_proxy_set(5)
        )
        return proxies + extended
    return proxies


def _archived_junction_proxy(junction_kind: str) -> SiteProxy:
    """Return the mapped cage pair used by an archived R-009 junction oracle."""
    from rmgpy.molecule.molecule import Molecule
    from rmgpy.species import Species

    secondary_smiles = (
        "CCCC=C1C=C[CH]C=C1" if junction_kind == "J_para" else "CCCC=C1[CH]C=CC=C1"
    )
    reactants = []
    for smiles in (secondary_smiles, "[CH2]C(C)c1ccccc1"):
        molecule = Molecule(smiles=smiles)
        molecule.update()
        molecule.assign_atom_ids()
        reactants.append(Species(molecule=[molecule]))
    return SiteProxy(
        "junction_radical+end_radical",
        tuple(reactants),
        participant_site_types=("junction_radical", "end_radical"),
        metadata={
            "centred": True,
            "context_class": "junction",
            "proxy_units": PS_PROXY_UNITS,
            "family_candidates": ["R_Recombination"],
            "junction_kind": junction_kind,
            "attacker_site_label": "P9",
        },
    )


def _ortho_junction_proxy(junction_kind: str = "J_ortho_S7") -> SiteProxy:
    """Return the mapped cage pair used by the archived J_ortho oracle."""
    return _archived_junction_proxy(junction_kind)


def _para_junction_proxy() -> SiteProxy:
    """Return the mapped cage pair used by the archived J_para oracle."""
    return _archived_junction_proxy("J_para")


def _archived_junction_reaction(
    proxy: SiteProxy,
    *,
    preexponential: float,
    degeneracy: float,
    template: Sequence[str],
    product_join: float,
    product_low: Sequence[float],
    product_high: Sequence[float],
):
    """Reconstruct one frozen RMG-mapped R-009 junction reaction."""
    from rmgpy.data.kinetics.family import TemplateReaction
    from rmgpy.kinetics.arrhenius import Arrhenius
    from rmgpy.molecule.molecule import Bond
    from rmgpy.species import Species
    from rmgpy.thermo.nasa import NASA, NASAPolynomial

    def nasa(join, low, high):
        return NASA(
            polynomials=[
                NASAPolynomial(coeffs=low, Tmin=(300.0, "K"), Tmax=(join, "K")),
                NASAPolynomial(coeffs=high, Tmin=(join, "K"), Tmax=(3000.0, "K")),
            ],
            Tmin=(300.0, "K"),
            Tmax=(3000.0, "K"),
            comment="R-009 archived RMG group-additivity thermo",
        )

    secondary = _molecule(proxy.reactants[0]).copy(deep=True)
    primary = _molecule(proxy.reactants[1]).copy(deep=True)
    attacked = next(
        atom
        for atom in secondary.atoms
        if atom.radical_electrons and secondary.is_atom_in_cycle(atom)
    )
    attacker = next(atom for atom in primary.atoms if atom.radical_electrons)
    product = secondary.merge(primary)
    product.add_bond(Bond(attacked, attacker, order=1.0))
    attacked.radical_electrons = 0
    attacker.radical_electrons = 0
    product.update(sort_atoms=False)
    proxy.reactants[0].thermo = nasa(
        1254.2536410728535,
        (
            -0.9486839628215864,
            0.08486284068971323,
            -3.938637982344858e-05,
            2.2192613672944045e-09,
            1.9058827184182995e-12,
            13488.681882038003,
            32.230444564008096,
        ),
        (
            2.8546259360984383,
            0.08172943981695815,
            -4.6397539366542894e-05,
            1.1664266596876454e-08,
            -1.1165136655519307e-12,
            11827.021589717222,
            10.199278347265654,
        ),
    )
    proxy.reactants[1].thermo = nasa(
        1177.6065961907934,
        (
            -5.607484013799355,
            0.09820532625745784,
            -7.478953987950637e-05,
            2.784763043057718e-08,
            -3.6642297619144356e-12,
            22890.317829865562,
            55.06864760491035,
        ),
        (
            12.837928688294944,
            0.04618929187592041,
            -2.208327352961384e-05,
            5.680597353073413e-09,
            -5.868026777213613e-13,
            17808.42272068456,
            -40.067143782909014,
        ),
    )
    product_species = Species(molecule=[product])
    product_species.thermo = nasa(product_join, product_low, product_high)
    for species in [*proxy.reactants, product_species]:
        species.props[FROZEN_THERMO_PROPERTY] = True
    return TemplateReaction(
        reactants=list(proxy.reactants),
        products=[product_species],
        kinetics=Arrhenius(
            A=(preexponential, "m^3/(mol*s)"),
            n=-1.00291,
            Ea=(0.0, "J/mol"),
            T0=(1.0, "K"),
        ),
        reversible=True,
        degeneracy=degeneracy,
        family="R_Recombination",
        template=list(template),
        is_forward=True,
    )


def _archived_para_reaction(proxy: SiteProxy):
    """Reconstruct the frozen RMG-mapped g=1 para capture reaction."""
    return _archived_junction_reaction(
        proxy,
        preexponential=1.76793e10,
        degeneracy=1.0,
        template=(ARCHIVED_J_PARA_RULE,),
        product_join=1403.6826169506783,
        product_low=(
            -10.949627764777754,
            0.20969652550530965,
            -0.00015924632577030666,
            6.232354330618766e-08,
            -9.94128604215258e-12,
            11636.982987189213,
            85.42480168403608,
        ),
        product_high=(
            22.36559012247251,
            0.11475767839669494,
            -5.779061059436066e-05,
            1.4136912533315018e-08,
            -1.3589033989204612e-12,
            2284.404766054439,
            -86.59824668710979,
        ),
    )


def _archived_ortho_reaction(proxy: SiteProxy):
    """Reconstruct the frozen RMG-mapped g=2 ortho capture reaction."""
    return _archived_junction_reaction(
        proxy,
        preexponential=3.53586e10,
        degeneracy=2.0,
        template=(),
        product_join=1171.6898321871104,
        product_low=(
            -8.455190642047764,
            0.19501882679191176,
            -0.00013017705248095492,
            3.885484757972701e-08,
            -3.261608985996416e-12,
            13316.25635917201,
            75.03280013132829,
        ),
        product_high=(
            18.46952197543009,
            0.12343415887301927,
            -6.45643901319227e-05,
            1.633326197511283e-08,
            -1.6163446936598018e-12,
            5611.067403002024,
            -65.08547018371374,
        ),
    )


def _reflect_ortho_reaction(reaction):
    """Apply the archived S6/S7 and S8/S10 graph automorphism."""
    from rmgpy.molecule.molecule import Bond

    secondary = _molecule(reaction.reactants[0])
    attacked = next(
        atom
        for atom in secondary.atoms
        if atom.radical_electrons and secondary.is_atom_in_cycle(atom)
    )
    ring = set(
        next(
            cycle
            for cycle in secondary.get_smallest_set_of_smallest_rings()
            if attacked in cycle
        )
    )
    attacked_ring_neighbors = [atom for atom in attacked.edges if atom in ring]
    ipso = next(
        atom
        for atom in attacked_ring_neighbors
        if any(
            neighbor not in ring and neighbor.element.number != 1
            for neighbor in atom.edges
        )
    )
    attacked_meta = next(atom for atom in attacked_ring_neighbors if atom is not ipso)
    reflected_ortho = next(
        atom for atom in ipso.edges if atom in ring and atom is not attacked
    )
    reflected_meta = next(
        atom for atom in reflected_ortho.edges if atom in ring and atom is not ipso
    )
    reflection = {
        attacked.id: reflected_ortho.id,
        reflected_ortho.id: attacked.id,
        attacked_meta.id: reflected_meta.id,
        reflected_meta.id: attacked_meta.id,
    }
    reflected = reaction.copy()
    for participant in [*reflected.reactants, *reflected.products]:
        reflected_molecules = []
        for molecule in participant.molecule:
            source_by_id = {atom.id: atom for atom in molecule.atoms}
            edge_specs = []
            for bond in molecule.get_all_edges():
                edge_specs.append(
                    (
                        reflection.get(bond.vertex1.id, bond.vertex1.id),
                        reflection.get(bond.vertex2.id, bond.vertex2.id),
                        float(bond.order),
                    )
                )
            clone = molecule.copy(deep=True)
            clone_by_id = {atom.id: atom for atom in clone.atoms}
            for bond in list(clone.get_all_edges()):
                clone.remove_bond(bond)
            for first, second, order in edge_specs:
                clone.add_bond(Bond(clone_by_id[first], clone_by_id[second], order))
            for source_id, source_atom in source_by_id.items():
                target = clone_by_id[reflection.get(source_id, source_id)]
                for attribute in (
                    "radical_electrons",
                    "charge",
                    "lone_pairs",
                ):
                    setattr(target, attribute, getattr(source_atom, attribute, 0))
            clone.update(sort_atoms=False)
            reflected_molecules.append(clone)
        participant.molecule = reflected_molecules
    return reflected


def linear_ps_smiles(
    units: int,
    *,
    radical_unit: int | None = None,
    radical_units: Sequence[int] = (),
    radical_end: bool = False,
) -> str:
    """Build an H-capped constitution-only linear PS oligomer."""
    if units < 1:
        raise ValueError("a PS oligomer must contain at least one repeat unit")
    if radical_unit is not None and radical_units:
        raise ValueError("use one multiple-feature specification at a time")
    if radical_end and (radical_unit is not None or radical_units):
        raise ValueError("primary end and unit radical choices are incompatible")
    radical_sites = set(radical_units)
    if radical_unit is not None:
        radical_sites.add(radical_unit)
    if any(index < 0 or index >= units for index in radical_sites):
        raise ValueError("radical unit lies outside the oligomer")
    pieces = []
    for index in range(units):
        pieces.append("[CH2]" if radical_end and index == 0 else "C")
        pieces.append("[C](c1ccccc1)" if index in radical_sites else "C(c1ccccc1)")
    return "".join(pieces)


def benzylic_ps_end_smiles(units: int) -> str:
    """Build an H-capped head-to-tail PS chain with terminal CH•(Ph)."""
    if units < 1:
        raise ValueError("a PS oligomer must contain at least one repeat unit")
    return "CC(c1ccccc1)" * (units - 1) + "C[CH](c1ccccc1)"


def short_ps_molecule_catalogue(radius: int, feature_cap: int = 2) -> dict[str, Any]:
    """Finite whole-molecule catalogue for the PS homopolymer under span ``r``."""
    from rmgpy.molecule.molecule import Molecule

    if radius < 0:
        raise ValueError("radius must be non-negative")
    if feature_cap < 0:
        raise ValueError("feature cap must be non-negative")
    maximum = 2 * radius + 1
    molecules = []
    termination_bound = 0
    for units in range(1, maximum + 1):
        base = Molecule(smiles=linear_ps_smiles(units))
        backbone = [
            atom
            for atom in base.atoms
            if atom.element.symbol == "C" and not base.is_atom_in_cycle(atom)
        ]
        backbone_sites = len(backbone)
        if backbone_sites != 2 * units:
            raise ValueError("linear PS builder produced the wrong backbone size")
        for feature_count in range(min(feature_cap, backbone_sites) + 1):
            candidates = list(combinations(range(backbone_sites), feature_count))
            termination_bound += len(candidates)
            seen: dict[str, list[Any]] = {}
            for sites in candidates:
                molecule = base.copy(deep=True)
                molecule_backbone = [
                    atom
                    for atom in molecule.atoms
                    if atom.element.symbol == "C"
                    and not molecule.is_atom_in_cycle(atom)
                ]
                for site in sites:
                    atom = molecule_backbone[site]
                    hydrogens = [
                        neighbor
                        for neighbor in atom.edges
                        if neighbor.element.number == 1
                    ]
                    if not hydrogens:
                        raise ValueError(
                            "radical feature exceeds the site's hydrogen inventory"
                        )
                    molecule.remove_atom(hydrogens[0])
                    atom.radical_electrons += 1
                molecule.update(sort_atoms=False)
                # Index reflection swaps phenyl-bearing and plain backbone C.
                # Quotient only actual featured graphs, never index tuples.
                key = molecule.to_smiles()
                equivalent = seen.setdefault(key, [])
                if any(molecule.is_isomorphic(other) for other in equivalent):
                    continue
                equivalent.append(molecule)
                molecules.append(
                    {
                        "repeat_units": units,
                        "formula": dict(sorted(molecule.get_element_count().items())),
                        "radical_sites": list(sites),
                        "state": (
                            "closed_shell_linear"
                            if feature_count == 0
                            else "radical_linear"
                        ),
                        "adjacency_list": molecule.to_adjacency_list(remove_h=False),
                    }
                )
    return {
        "radius": radius,
        "feature_cap": feature_cap,
        "max_units": maximum,
        "termination_bound": termination_bound,
        "terminates": len(molecules) <= termination_bound,
        "molecules": molecules,
        "size": len(molecules),
    }


def ceiling_temperature(
    propagation: dict[str, Any],
    depropagation: dict[str, Any],
    monomer_concentration: float,
) -> float | None:
    """Return the tabulated crossing of k_prop[M] and k_deprop, if bracketed."""
    prop, dep = propagation.get("k_table"), depropagation.get("k_table")
    if not prop or not dep or prop["T"] != dep["T"]:
        return None
    if monomer_concentration <= 0:
        raise ValueError("monomer concentration must be positive")
    residual = [
        math.log(kp * monomer_concentration / kd) for kp, kd in zip(prop["k"], dep["k"])
    ]
    for index in range(len(residual) - 1):
        if residual[index] == 0:
            return prop["T"][index]
        if residual[index] * residual[index + 1] < 0:
            fraction = -residual[index] / (residual[index + 1] - residual[index])
            return prop["T"][index] + fraction * (
                prop["T"][index + 1] - prop["T"][index]
            )
    return None


def validate_artifact(artifact: dict[str, Any], families=None, thermo=None) -> None:
    """Reject structural corruption in a compiled event-set artifact.

    ``families``: the loaded RMG kinetics families a certified artifact's
    rate certificates are re-derived against (without them a certified
    artifact is unverified and refused); ``thermo``: the reference thermo
    that decides the direction RMG keeps (``certificates.Certifier``)."""
    schema_version = artifact.get("schema_version")
    if schema_version not in {SCHEMA_VERSION, LEGACY_SCHEMA_VERSION}:
        raise ValueError("unknown event-set schema")
    records = artifact.get("records", [])
    by_id = {record.get("event_id"): record for record in records}
    ortho_records = []
    for record in records:
        operations = record.get("junction_ops")
        if not isinstance(operations, list) or not operations:
            continue
        operation = operations[0]
        if not isinstance(operation, dict):
            continue
        if operation.get("junction_kind") in {"J_ortho_S6", "J_ortho_S7"}:
            ortho_records.append((record, operation))
    # a compile that leaves out the built-in set's archived ring junctions
    # says so (``archived_junctions: false``) and carries none of them
    archived = (artifact.get("provenance") or {}).get("archived_junctions", True)
    if archived is not True and (
        archived is not False
        or ortho_records
        or "archived_j_para_rate" in artifact.get("provenance", {})
    ):
        raise ValueError(
            "an artifact without archived ring junctions carries archived junction "
            "records or their rate provenance"
        )
    if (archived and "R_Recombination" in artifact.get("families", [])) or ortho_records:
        expected_labels = {"S6", "S7"}
        forwards_by_label = {
            label: [
                (record, operation)
                for record, operation in ortho_records
                if operation.get("action") == "create"
                and operation.get("attacked_atom_label") == label
            ]
            for label in expected_labels
        }
        incomplete = [
            label
            for label, forwards in sorted(forwards_by_label.items())
            if len(forwards) != 1
        ]
        if incomplete:
            raise ValueError(
                "J_ortho completeness requires exactly one forward record for "
                f"S6 and S7; invalid or missing {', '.join(incomplete)}"
            )
        for label, forwards in sorted(forwards_by_label.items()):
            forward, _ = forwards[0]
            partner = by_id.get(forward.get("reverse_of"))
            partner_operations = partner.get("junction_ops") if partner else None
            partner_operation = (
                partner_operations[0]
                if isinstance(partner_operations, list) and partner_operations
                else {}
            )
            if (
                partner is None
                or partner.get("reverse_of") != forward.get("event_id")
                or partner_operation.get("action") != "dissociate"
                or partner_operation.get("attacked_atom_label") != label
            ):
                raise ValueError(
                    f"J_ortho completeness requires S6 and S7 reverse_of partners; "
                    f"invalid or missing {label} reverse"
                )
    event_ids = [record.get("event_id") for record in records]
    legacy_ids = [
        record.get("event_id")
        for record in records
        if not (
            record.get("junction_ops")
            and record["junction_ops"][0].get("junction_kind", "").startswith("J_ortho")
        )
    ]
    ortho_ids = [event_id for event_id in event_ids if event_id not in legacy_ids]
    expected_order = sorted(legacy_ids) + sorted(ortho_ids)
    if event_ids != expected_order or len(event_ids) != len(set(event_ids)):
        raise ValueError("records must have unique canonical event-id ordering")
    provenance = artifact.get("provenance", {})
    if schema_version == SCHEMA_VERSION:
        if not isinstance(provenance.get("rmg_database_content_files"), list):
            raise ValueError("artifact database content manifest is missing")
        compact_provenance = _compact_database_manifest_references(
            provenance, provenance
        )
    padding_enabled = "proxy_boundary_padding" in provenance
    if padding_enabled:
        expected_summary = _proxy_padding_summary(records)
        if artifact.get("proxy_padding_summary") != expected_summary:
            raise ValueError("proxy padding disposition summary is inconsistent")
    elif "proxy_padding_summary" in artifact:
        raise ValueError("disabled padding artifact has a disposition summary")
    for index, data in enumerate(records):
        if schema_version == SCHEMA_VERSION:
            reference_count = _validate_database_manifest_references(
                data, provenance
            )
            if reference_count == 0:
                raise ValueError("record lacks a database manifest reference")
        record = EventRecord.from_dict(data)
        record.validate()
        if record.canonical_index != index:
            raise ValueError("record canonical_index does not match canonical ordering")
        expected_provenance = (
            compact_provenance
            if schema_version == SCHEMA_VERSION
            else provenance
        )
        if record.provenance != expected_provenance:
            raise ValueError("record provenance does not match artifact provenance")
    _validate_thermo_assignment_consistency(records)
    for record in records:
        partner = record.get("reverse_of")
        if partner is not None and (
            partner not in by_id
            or by_id[partner].get("reverse_of") != record["event_id"]
        ):
            raise ValueError("reverse_of links must be reciprocal")
        if record.get("inventory_class") == "R1:J_ring":
            if partner is None or partner not in by_id:
                raise ValueError("R1 J_ring reverse-event handle does not resolve")
            operations = record.get("junction_ops")
            if not isinstance(operations, list) or len(operations) != 1:
                raise ValueError("R1 J_ring record requires one provenance operation")
            operation = operations[0]
            required = {
                "junction_kind",
                "attacker_site_label",
                "attacked_atom_label",
                "formed_bond",
                "chosen_resonance_localisation",
                "reverse_event_handle",
                "exact_inverse_rewrite",
            }
            if not required <= set(operation):
                raise ValueError("R1 J_ring provenance is incomplete")
            kind = operation["junction_kind"]
            if kind not in R1_JUNCTION_LABELS:
                raise ValueError("R1 J_ring provenance has an unknown junction kind")
            expected_attacked = R1_JUNCTION_LABELS[kind]["attacked_atom_label"]
            if operation["attacked_atom_label"] != expected_attacked:
                raise ValueError("R1 J_ring attacked atom label is inconsistent")
            attacker = operation["attacker_site_label"]
            if attacker != "P9" or attacker == expected_attacked:
                raise ValueError("R1 J_ring attacker must be external label P9")
            if operation["formed_bond"] != {
                "label_pair": [expected_attacked, attacker],
                "order": "1.0",
            }:
                raise ValueError("R1 J_ring formed bond labels are inconsistent")
            if operation["reverse_event_handle"] != partner:
                raise ValueError("R1 J_ring reverse-event handle does not resolve")
            action = operation.get("action")
            inverse_action = "dissociate" if action == "create" else "create"
            if action not in {"create", "dissociate"} or operation[
                "exact_inverse_rewrite"
            ] != _junction_rewrite(inverse_action, expected_attacked, attacker):
                raise ValueError("R1 J_ring inverse rewrite is inconsistent")
            partner_operations = by_id[partner].get("junction_ops")
            if not isinstance(partner_operations, list) or len(partner_operations) != 1:
                raise ValueError("R1 J_ring partner provenance is incomplete")
            partner_operation = partner_operations[0]
            if partner_operation.get("action") != inverse_action:
                raise ValueError("R1 J_ring linked actions are not inverse")
    # rate certificates: declared mode, coverage, ownership, derived summary
    from rmgpy.kmc.certificates import validate_certification

    validate_certification(artifact, families=families, thermo=thermo)
    linked_records = [record for record in records if record.get("reverse_of") in by_id]
    duplicates = duplicate_transition_groups(linked_records)
    if duplicates:
        raise ValueError(f"duplicate reciprocal transitions: {duplicates}")
    catalogue = artifact.get("short_molecule_catalogue", {})
    if catalogue.get("size") != len(catalogue.get("molecules", [])):
        raise ValueError("short-molecule catalogue size is inconsistent")
    if catalogue.get("termination_bound", -1) < catalogue.get(
        "size", 0
    ) or not catalogue.get("terminates"):
        raise ValueError("short-molecule catalogue has no valid termination bound")
    if provenance.get("family_list_sha256") != sha256_json(
        tuple(artifact.get("families", []))
    ):
        raise ValueError("family-list provenance hash mismatch")


def _apply_record(
    record: EventRecord | dict[str, Any],
    participants: Sequence[Any],
    tracked_atom_index: int | None = None,
) -> tuple[list[Any], Any | None]:
    """Apply a rewrite and optionally retain one copied atom's identity.

    Atom references in rewrite operations are zero-based positions in the
    concatenated participant atom order.
    """
    from rmgpy.molecule.molecule import Bond

    data = record.to_dict() if isinstance(record, EventRecord) else record
    atom_map = {int(key): int(value) for key, value in data.get("atom_map", {}).items()}
    if len(atom_map) != len(set(atom_map.values())):
        raise ValueError("atom_map must be a bijection")

    molecules = [_molecule(item).copy(deep=True) for item in participants]
    atoms = [atom for molecule in molecules for atom in molecule.atoms]
    tracked_atom = (
        atoms[tracked_atom_index]
        if tracked_atom_index is not None and 0 <= tracked_atom_index < len(atoms)
        else None
    )
    heavy_atoms = [atom for atom in atoms if atom.element.number != 1]
    if atom_map and set(atom_map) != set(range(len(heavy_atoms))):
        raise ValueError("atom_map reactant indices must be canonical")
    if atom_map and set(atom_map.values()) != set(range(len(heavy_atoms))):
        raise ValueError("atom_map product indices must be canonical")
    combined = molecules[0]
    for molecule in molecules[1:]:
        combined = combined.merge(molecule)

    for operation in data.get("bond_ops", []):
        action = operation.get("action")
        if action in {"break", "form", "change"}:
            first, second = (atoms[index] for index in operation["atoms"])
            existing = first.edges.get(second)
            if action == "break":
                if existing is None:
                    raise ValueError("cannot break a missing bond")
                combined.remove_bond(existing)
            elif action == "form":
                if existing is not None:
                    raise ValueError("cannot form an existing bond")
                combined.add_bond(Bond(first, second, order=float(operation["order"])))
            else:
                if existing is None:
                    raise ValueError("cannot change a missing bond")
                existing.order = float(operation["order"])
        elif action == "set_radical":
            atoms[operation["atom"]].radical_electrons = int(operation["value"])
        elif action == "set_charge":
            atoms[operation["atom"]].charge = int(operation["value"])
        elif action == "set_lone_pairs":
            atoms[operation["atom"]].lone_pairs = int(operation["value"])
        elif action == "set_implicit_hydrogens":
            atoms[operation["atom"]].implicit_hydrogens = int(operation["value"])
        else:
            raise ValueError(f"unknown rewrite action: {action!r}")

    products = combined.split()
    try:
        for product in products:
            product.update(sort_atoms=False)
    except Exception as error:
        reraise_resource(error)
        raise ValueError("rewrite produced an invalid molecular graph") from error
    return sorted(
        products, key=lambda molecule: molecule.to_adjacency_list(remove_h=False)
    ), tracked_atom


def apply_record(
    record: EventRecord | dict[str, Any], participants: Sequence[Any]
) -> list[Any]:
    """Apply a record rewrite and return independently rebuilt components."""
    products, _ = _apply_record(record, participants)
    return products


def _molecules_from_graphs(graphs: Sequence[str]) -> list[Any]:
    """Deserialize graphs without importing Molecule during compiler import."""
    from rmgpy.molecule.molecule import Molecule

    return [Molecule().from_adjacency_list(graph) for graph in graphs]


def _record_structure_error(data: dict[str, Any], reactants) -> tuple[str | None, bool]:
    """Return a demonstrated structural inconsistency and rewrite status."""
    try:
        rewritten = apply_record(data, reactants)
    except ValueError as error:
        return f"stored rewrite is invalid: {error}", False
    expected_products = data.get("product_graphs", [])
    rewritten_graphs = [
        molecule.to_adjacency_list(remove_h=False) for molecule in rewritten
    ]
    if not _graph_lists_isomorphic(rewritten_graphs, expected_products):
        return "stored rewrite does not reproduce the stored products", False

    heavy_before = [
        atom
        for molecule in reactants
        for atom in molecule.atoms
        if atom.element.number != 1
    ]
    product_molecules = _molecules_from_graphs(expected_products)
    heavy_after = [
        atom
        for molecule in product_molecules
        for atom in molecule.atoms
        if atom.element.number != 1
    ]
    atom_map = {int(key): int(value) for key, value in data.get("atom_map", {}).items()}
    expected_indices = set(range(len(heavy_before)))
    if (
        len(heavy_before) != len(heavy_after)
        or set(atom_map) != expected_indices
        or set(atom_map.values()) != expected_indices
    ):
        return "stored atom map is not a complete heavy-atom bijection", True
    if any(
        heavy_before[before].element.number != heavy_after[after].element.number
        for before, after in atom_map.items()
    ):
        return "stored atom map changes a mapped atom element", True
    return None, True


def _record_mapping_root(record, mapped_root: dict[str, Any]) -> dict[str, Any]:
    """Bind an applicability root to the stored rewrite and its resonance set."""
    attribution_unresolved = mapped_root.get("mapping_verified") is False
    data = record.to_dict() if isinstance(record, EventRecord) else record
    reactants = _molecules_from_graphs(data.get("reactant_graphs", []))
    structure_error, rewrite_verified = _record_structure_error(data, reactants)
    if structure_error is not None:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": structure_error,
            "structural_inconsistency": True,
            "product_rewrite_verified": rewrite_verified,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    root_index = int(mapped_root["reactant_atom_index"])
    reactant_atoms = [atom for molecule in reactants for atom in molecule.atoms]
    if root_index < 0 or root_index >= len(reactant_atoms):
        if attribution_unresolved:
            return {
                **mapped_root,
                "persistent_neutral_divalent_carbon": None,
                "resonance_form_count": 0,
            }
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": (
                "mapped applicability root is outside the reactant atom map"
            ),
            "structural_inconsistency": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    root_before = reactant_atoms[root_index]
    root_side = mapped_root.get("record_role", mapped_root["family_forward_role"])
    if root_side not in {"reactant", "product"}:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": (
                "mapped applicability root role must be reactant or product"
            ),
            "persistent_neutral_divalent_carbon": None,
            "resonance_form_count": 0,
        }

    touched_indices = _touched_atom_indices(data.get("bond_ops", []))
    if root_index not in touched_indices:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": "mapped recipe root is not touched by the stored rewrite",
            "persistent_neutral_divalent_carbon": None,
            "resonance_form_count": 0,
        }

    expected_products = data.get("product_graphs", [])
    try:
        rewritten, rewritten_root = _apply_record(data, reactants, root_index)
    except ValueError as error:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": f"stored rewrite is invalid: {error}",
            "structural_inconsistency": True,
            "product_rewrite_verified": False,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    if rewritten_root is None:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": "stored rewrite did not preserve the mapped root identity",
            "structural_inconsistency": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    rewritten_graphs = [
        molecule.to_adjacency_list(remove_h=False) for molecule in rewritten
    ]
    rewrite_verified = _graph_lists_isomorphic(rewritten_graphs, expected_products)
    if not rewrite_verified:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": (
                "mapped applicability root does not reproduce the stored products"
            ),
            "structural_inconsistency": True,
            "product_rewrite_verified": False,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }

    selected_atom = root_before
    selected_molecule = next(
        molecule for molecule in reactants if root_before in molecule.atoms
    )
    if root_before.element.number == 1:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": "persistent-carbene roots must be heavy atoms",
            "product_rewrite_verified": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    heavy_before = [
        atom
        for molecule in reactants
        for atom in molecule.atoms
        if atom.element.number != 1
    ]
    reactant_heavy_index = heavy_before.index(root_before)
    atom_map = {int(key): int(value) for key, value in data.get("atom_map", {}).items()}
    product_heavy_index = atom_map.get(reactant_heavy_index)
    product_molecules = _molecules_from_graphs(expected_products)
    heavy_after = [
        atom
        for molecule in product_molecules
        for atom in molecule.atoms
        if atom.element.number != 1
    ]
    if product_heavy_index is None or not 0 <= product_heavy_index < len(heavy_after):
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": "stored atom map does not contain the mapped root",
            "structural_inconsistency": True,
            "product_rewrite_verified": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    mapped_product_atom = heavy_after[product_heavy_index]
    mapped_product_molecule = next(
        molecule
        for molecule in product_molecules
        if mapped_product_atom in molecule.atoms
    )
    if mapped_product_atom.element.number != root_before.element.number:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": "stored atom map changes the mapped root element",
            "structural_inconsistency": True,
            "product_rewrite_verified": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    rewritten_molecule = next(
        molecule for molecule in rewritten if rewritten_root in molecule.atoms
    )
    # one isomorphism with the root pinned, never every one (6^k with k methyls)
    correspondence_verified = rewritten_molecule.is_isomorphic(
        mapped_product_molecule,
        initial_map={rewritten_root: mapped_product_atom},
        save_order=True,
    )
    if not correspondence_verified:
        return {
            **mapped_root,
            "mapping_verified": False,
            "mapping_error": (
                "stored atom map disagrees with the recipe-labelled rewrite root"
            ),
            "structural_inconsistency": True,
            "product_rewrite_verified": True,
            "persistent_neutral_divalent_carbon": False,
            "resonance_form_count": 0,
        }
    if root_side == "product":
        selected_atom = mapped_product_atom
        selected_molecule = mapped_product_molecule

    persistent, resonance_form_count = False, 0
    if root_index in touched_indices:
        persistent, resonance_form_count = _persistent_labeled_u2(
            selected_molecule, selected_atom
        )

    return {
        **mapped_root,
        "mapping_verified": not attribution_unresolved,
        "product_rewrite_verified": rewrite_verified,
        "resonance_form_count": resonance_form_count,
        "persistent_neutral_divalent_carbon": persistent,
    }


def _reciprocal_mapping_root(
    record, mapped_root: dict[str, Any]
) -> dict[str, Any] | None:
    """Carry a mapped reactant root into the reciprocal reactant ordering."""
    data = record.to_dict() if isinstance(record, EventRecord) else record
    reactants = _molecules_from_graphs(data.get("reactant_graphs", []))
    reactant_atoms = [atom for molecule in reactants for atom in molecule.atoms]
    root_index = int(mapped_root["reactant_atom_index"])
    if root_index < 0 or root_index >= len(reactant_atoms):
        return None
    root_before = reactant_atoms[root_index]
    if root_before.element.number == 1:
        return None
    heavy_before = [atom for atom in reactant_atoms if atom.element.number != 1]
    atom_map = {int(key): int(value) for key, value in data.get("atom_map", {}).items()}
    product_heavy_index = atom_map.get(heavy_before.index(root_before))
    product_molecules = _molecules_from_graphs(data.get("product_graphs", []))
    product_atoms = [atom for molecule in product_molecules for atom in molecule.atoms]
    heavy_after = [atom for atom in product_atoms if atom.element.number != 1]
    if product_heavy_index is None or not 0 <= product_heavy_index < len(heavy_after):
        return None
    record_role = mapped_root.get("record_role", mapped_root["family_forward_role"])
    reciprocal_role = {
        "reactant": "product",
        "product": "reactant",
    }.get(record_role, record_role)
    return {
        **mapped_root,
        "reactant_atom_index": product_atoms.index(heavy_after[product_heavy_index]),
        "record_role": reciprocal_role,
    }


_ROLE_SEVERITY = {"supported": 0, "unresolved": 1, "refused": 2}


def _admissible_roles(root: dict[str, Any]) -> list[tuple[str, str]] | None:
    """Return the recipe roles a root may hold, or ``None`` when any role may."""
    if "admissible_roles" in root:
        roles = root["admissible_roles"]
        if roles is None:
            return None
        return sorted(
            {(role["recipe_label"], role["family_forward_role"]) for role in roles}
        )
    label = root.get("recipe_label")
    if label is None or label == "__runtime_recipe_root_unresolved__":
        return None
    return [(label, root["family_forward_role"])]


def _role_support(contributors, role: tuple[str, str] | None) -> str:
    """Grade one admissible role against the selected positive-weight contributors."""
    matches = (
        []
        if role is None
        else [
            contributor
            for contributor in contributors
            if any(
                source_root.get("recipe_label") == role[0]
                and source_root.get("family_forward_role") == role[1]
                and source_root.get("persistent_neutral_divalent_carbon") is True
                for source_root in contributor.get("mapped_roots") or []
            )
        ]
    )
    if contributors and len(matches) == len(contributors):
        return "supported"
    if matches or any(
        contributor.get("mapped_roots") is None for contributor in contributors
    ):
        return "unresolved"
    return "refused"


def classify_persistent_carbene(
    record,
    mapped_root: dict[str, Any],
    rate_source_domain: list[dict[str, Any]] | None,
) -> dict[str, Any]:
    """Classify one mapped reacting centre against selected-rate contributors.

    Order (policy version 2, fail-closed):

    1. a demonstrated structural inconsistency refuses the pair;
    2. a centre that is definitively not a persistent u2 carbon is not
       applicable (an unverifiable centre is never assumed non-persistent);
    3. every admissible recipe role is graded against the contributor domain
       *before* attribution status is consulted.  Admissible roles are the
       one verified role, every role over the verified automorphism orbits
       when they disagree, or any role at all when no attribution verified.
       If any admissible role is unsupported by the whole domain the pair is
       refused, so an unverified or ambiguous root can never hide a refusal;
    4. only then is an unverified attribution retained as unresolved, and a
       verified one graded unresolved (no calibrated domain, or a partial one)
       or supported (every contributor supports every admissible role).
    """
    root = _record_mapping_root(record, mapped_root)
    attribution_verified = root.get("mapping_verified", True) is not False
    result = {
        "policy_version": PERSISTENT_CARBENE_POLICY_VERSION,
        "mapped_root": root,
        "rate_source": copy.deepcopy(rate_source_domain),
        "attribution": root.get(
            "attribution", "verified" if attribution_verified else "unverified"
        ),
    }
    if root.get("structural_inconsistency"):
        return {
            **result,
            "disposition": "refused-structural-inconsistency",
            "reason": f"structural-inconsistency: {root['mapping_error']}",
        }
    if root.get("persistent_neutral_divalent_carbon") is False:
        return {**result, "disposition": "not-applicable"}
    roles = _admissible_roles(root)
    if rate_source_domain is None:
        grades = {}
        worst = "unresolved"
        contributors = []
    else:
        contributors = [
            contributor
            for contributor in rate_source_domain
            if float(
                contributor.get("source", {}).get("weight", 1.0)
                if isinstance(contributor.get("source"), dict)
                else 1.0
            )
            > 0.0
        ]
        grades = {
            role: _role_support(contributors, role)
            for role in (roles if roles is not None else [None])
        }
        worst = max(grades.values(), key=_ROLE_SEVERITY.__getitem__)
    if worst == "refused":
        if not attribution_verified:
            reason = (
                "stored-transition attribution unverified "
                f"({root.get('mapping_error')}); an admissible persistent-u2 role "
                "is not supported by any selected rate contributor"
            )
        elif result["attribution"] == "ambiguous":
            reason = (
                "ambiguous stored-transition attribution admits persistent-u2 "
                "role(s) "
                + ", ".join(
                    f"{role[0]}/{role[1]}"
                    for role, grade in sorted(grades.items())
                    if grade == "refused"
                )
                + " that no selected rate contributor supports"
            )
        else:
            reason = (
                "no selected rate contributor supports persistent u2 in the "
                "mapped role"
            )
        return {
            **result,
            "disposition": "refused-unsupported-transfer",
            "reason": reason,
        }
    if not attribution_verified:
        return {
            **result,
            "disposition": "retained-unresolved-applicability",
            "reason": root["mapping_error"],
        }
    if root.get("mapping_caveat"):
        return {
            **result,
            "disposition": "retained-unresolved-applicability",
            "reason": root["mapping_caveat"],
        }
    if rate_source_domain is None:
        return {
            **result,
            "disposition": "retained-unresolved-applicability",
            "reason": "selected rate has no serialized calibrated contributor domain",
        }
    if worst == "unresolved":
        return {
            **result,
            "disposition": "retained-unresolved-applicability",
            "reason": "the whole selected contributor domain is not approved",
        }
    return {
        **result,
        "disposition": "retained-supported-transfer",
        "supporting_contributors": copy.deepcopy(contributors),
        "caveat": "same reacting role; donor/acceptor environment may differ",
        **(
            {"attribution_caveat": root["attribution_caveat"]}
            if root.get("attribution_caveat")
            else {}
        ),
    }


def apply_persistent_carbene_policy(
    pair: Sequence[Any],
    mapped_root: dict[str, Any],
    rate_source_domain: list[dict[str, Any]] | None,
) -> tuple[list[Any], dict[str, Any] | None]:
    """Apply one decision atomically before or after reciprocal pair linking.

    The decision rule (structural check, persistence, fail-closed grading of
    every admissible role before attribution status) is documented on
    :func:`classify_persistent_carbene`; ``PERSISTENT_CARBENE_POLICY_VERSION``
    names it.
    """
    if len(pair) != 2:
        raise ValueError("applicability policy requires exactly one reciprocal pair")
    records = [
        record.to_dict() if isinstance(record, EventRecord) else copy.deepcopy(record)
        for record in pair
    ]
    by_id = {record["event_id"]: record for record in records}
    prepublication = all(record.get("reverse_of") is None for record in records)
    linked = all(
        record.get("reverse_of") in by_id
        and by_id[record["reverse_of"]].get("reverse_of") == record["event_id"]
        for record in records
    )
    if len(by_id) != 2 or not (prepublication or linked):
        raise ValueError("applicability policy requires reciprocal reverse links")
    for record in records:
        reactants = _molecules_from_graphs(record.get("reactant_graphs", []))
        structure_error, rewrite_verified = _record_structure_error(record, reactants)
        if structure_error is not None:
            decision = {
                "policy_version": PERSISTENT_CARBENE_POLICY_VERSION,
                "mapped_root": {
                    **mapped_root,
                    "mapping_verified": False,
                    "mapping_error": structure_error,
                    "structural_inconsistency": True,
                    "product_rewrite_verified": rewrite_verified,
                    "persistent_neutral_divalent_carbon": False,
                    "resonance_form_count": 0,
                },
                "rate_source": copy.deepcopy(rate_source_domain),
                "disposition": "refused-structural-inconsistency",
                "reason": f"structural-inconsistency: {structure_error}",
                "structural_record_id": record["event_id"],
            }
            return [], {
                **decision,
                "record_ids": [item["event_id"] for item in records],
            }
    decision = classify_persistent_carbene(records[0], mapped_root, rate_source_domain)
    if decision["disposition"] != "refused-structural-inconsistency":
        reciprocal_root = _reciprocal_mapping_root(records[0], mapped_root)
        if reciprocal_root is not None:
            reciprocal_decision = classify_persistent_carbene(
                records[1], reciprocal_root, rate_source_domain
            )
            if reciprocal_decision["disposition"] == "refused-structural-inconsistency":
                decision = reciprocal_decision
    if decision["disposition"] == "not-applicable":
        return records, None
    if decision["disposition"] in {
        "refused-unsupported-transfer",
        "refused-structural-inconsistency",
    }:
        return [], {
            **decision,
            "record_ids": [record["event_id"] for record in records],
        }
    for record in records:
        record["rate_source"] = {
            **record.get("rate_source", {}),
            "applicability": copy.deepcopy(decision),
        }
    return records, None


def _pair_relative_record(record: dict[str, Any]) -> dict[str, Any]:
    """Remove concrete link identities while retaining reciprocal semantics."""
    ignored = {"event_id", "reverse_of", "canonical_index"}
    result = {
        key: copy.deepcopy(value) for key, value in record.items() if key not in ignored
    }
    for operation in result.get("junction_ops") or []:
        if operation.get("reverse_event_handle") is not None:
            operation["reverse_event_handle"] = "__pair_partner__"
    return result


# family and template are part of the shape: two reciprocal pathways of
# different templates (or families) with equal species sides are distinct
# transitions (the compiler's pair key keeps both), never duplicates.
_TRANSITION_SHAPE_FIELDS = {
    "family",
    "template",
    "reactant_graphs",
    "bond_ops",
    "inventory_class",
    "junction_ops",
}


def _transition_shape_record(record: dict[str, Any]) -> dict[str, Any]:
    """Return a compact prefilter for potentially duplicate transitions."""
    return _pair_relative_record(
        {key: value for key, value in record.items() if key in _TRANSITION_SHAPE_FIELDS}
    )


def duplicate_transition_groups(
    records: Sequence[dict[str, Any]]
) -> list[list[tuple[str, str]]]:
    """Return duplicate reciprocal transitions using pair-relative identities."""
    by_id = {record["event_id"]: record for record in records}
    seen = set()
    groups: dict[str, list[tuple[str, str]]] = {}
    for event_id in sorted(by_id):
        if event_id in seen:
            continue
        record = by_id[event_id]
        partner_id = record.get("reverse_of")
        partner = by_id.get(partner_id)
        if partner is None or partner.get("reverse_of") != event_id:
            raise ValueError("duplicate audit requires complete reciprocal pairs")
        pair_ids = tuple(sorted((event_id, partner_id)))
        seen.update(pair_ids)
        shape_views = sorted(
            canonical_json_bytes(_transition_shape_record(item)).decode("ascii")
            for item in (record, partner)
        )
        groups.setdefault(sha256_json(shape_views), []).append(pair_ids)
    return sorted([sorted(group) for group in groups.values() if len(group) > 1])


@dataclass(frozen=True)
class SiteProxy:
    """A centred finite proxy and its declared kMC site type."""

    site_type: str
    reactants: Sequence[Any]
    frontier: bool = False
    metadata: dict[str, Any] = field(default_factory=dict)
    participant_site_types: Sequence[str] = field(default_factory=tuple)
    artificial_boundaries: Sequence[BoundaryPort] = field(default_factory=tuple)
    repeat_unit: RepeatUnitGraph | None = None
    # per participant: the provider ``ProxyBuild`` (molecule + boundary
    # metadata); not part of any fingerprint or record
    boundary_builds: Sequence[Any] = field(default_factory=tuple)
    # after ``_map_proxy_boundaries_to_reaction``: the construction metadata
    # transported onto the generated reaction's atom ids (``boundaries.
    # Participant`` per participant, explicit-H); not part of any fingerprint
    boundary_participants: Sequence[Any] = field(default_factory=tuple)


PAIR_BALANCE_RTOL = 1e-12
PAIR_BALANCE_CONVENTION = (
    "S_f/S_r = (ssa_f/ssa_r)*Kc with S = ssa_multiplier*k and Kc from the "
    "reference thermo in the primary direction; the derived record takes "
    "S_d = S_p/((ssa_p/ssa_d)*Kc), k_d = S_d/ssa_d"
)
PAIR_PRIMARY_RULE = (
    "the primary record is the direction RMG generated and rated from its own "
    "family estimate, rate rule or archived rule; it keeps its k"
)


def _refuse_pair(primary: EventRecord, partner: EventRecord, reason: str):
    reason = f"pair cannot be balanced: {reason}"
    return (
        replace(primary, status="refused", status_reason=reason, event_id=""),
        replace(
            partner, status="refused", status_reason=reason, k_table=None, event_id=""
        ),
    )


def balance_reciprocal_pair(
    primary: EventRecord,
    partner: EventRecord,
    provider: ReferenceThermoProvider,
    temperatures: Sequence[float],
    *,
    forward_total: Sequence[float] | None = None,
) -> tuple[EventRecord, EventRecord]:
    """Detailed balance by construction: keep ``primary``'s k, derive ``partner``.

    ``primary`` is the direction RMG generated and rated from its own estimate;
    ``partner`` is derived from it with the same reference thermo the template
    emission cycle check uses (``provider``), under the convention
    ``S_f/S_r = (ssa_f/ssa_r) * Kc``, ``S = ssa_multiplier * k``.  The pair is
    refused, with a reason on both records, if the thermo cannot be evaluated.

    ``forward_total`` is for a channel split into labelled records that each
    make one microstate of the same product species, where each product
    microstate can only return through its own labelled reverse.  It is the
    k table of the primary summed with its labelled siblings, on the primary's
    grid.  Species-level balance then needs ``k_d = forward_total / Kc`` for
    every labelled reverse, and that is what is derived and checked.
    """
    if primary.k_table is None:
        return _refuse_pair(primary, partner, "the primary record has no rate table")
    grid = [float(t) for t in primary.k_table["T"]]
    if forward_total is None:
        forward = [float(rate) for rate in primary.k_table["k"]]
    else:
        forward = [float(rate) for rate in forward_total]
        if len(forward) != len(grid) or any(
            not total >= rate for total, rate in zip(forward, primary.k_table["k"])
        ):
            raise ValueError("the split forward total does not contain the primary")
    try:
        reaction = _reaction_from_record(primary)
        if hasattr(provider, "evaluate"):
            result = provider.evaluate(reaction, grid)
            constants = [float(c) for c in result.equilibrium_constants]
        else:
            result = None
            constants = [
                float(c) for c in provider.equilibrium_constants(reaction, grid)
            ]
    except (ThermoUnavailable, AttributeError) as error:
        return _refuse_pair(primary, partner, str(error))
    if len(constants) != len(grid) or any(
        not math.isfinite(c) or c <= 0 for c in constants
    ):
        return _refuse_pair(
            primary, partner, "reference Kc is missing, non-positive or non-finite"
        )
    ssa_p, ssa_d = float(primary.ssa_multiplier), float(partner.ssa_multiplier)
    derived = []
    for rate, constant in zip(forward, constants):
        # S_d = S_p/((ssa_p/ssa_d)*Kc) and k_d = S_d/ssa_d: the ssa factors
        # cancel, so k_d = k_forward/Kc (no intermediate can overflow).
        derived.append(rate / constant)
    if any(not math.isfinite(rate) or rate <= 0 for rate in derived):
        return _refuse_pair(
            primary, partner, "derived reverse rates are not positive and finite"
        )
    for rate_p, rate_d, constant in zip(forward, derived, constants):
        # the convention in logs: ln S_p - ln S_d - (ln ssa_p - ln ssa_d) - ln Kc
        miss = (
            (math.log(ssa_p) + math.log(rate_p))
            - (math.log(ssa_d) + math.log(rate_d))
            - (math.log(ssa_p) - math.log(ssa_d))
            - math.log(constant)
        )
        if abs(math.expm1(miss)) > PAIR_BALANCE_RTOL:
            raise ValueError("derived pair misses the detailed-balance convention")
    thermo = {
        **provider.provenance,
        **(
            {
                "reaction_enthalpy_298_J_per_mol": (
                    result.reaction_enthalpy_298_J_per_mol
                ),
                "species_thermo_assignments": list(result.species_thermo_assignments),
            }
            if result is not None
            else {}
        ),
        "equilibrium_constant_table": {"T": grid, "Kc": constants},
    }
    note = {
        "convention": PAIR_BALANCE_CONVENTION,
        "primary_rule": PAIR_PRIMARY_RULE,
        "primary_orientation": primary.orientation,
        "ssa_primary": ssa_p,
        "ssa_derived": ssa_d,
        **(
            {}
            if forward_total is None
            else {
                "balance_level": "species: k_d = k_forward_total/Kc",
                "forward_total_k": list(forward),
            }
        ),
    }
    stale = {"equilibrium_constant_table", "reference", "error"}
    partner_source = {
        key: value for key, value in partner.rate_source.items() if key not in stale
    }
    primary_new = replace(
        primary,
        rate_source={**primary.rate_source, "pair_balance": {**note, "role": "primary"}},
        thermo_provenance=copy.deepcopy(thermo),
        event_id="",
    )
    partner_new = replace(
        partner,
        k_table={**copy.deepcopy(primary.k_table), "k": derived},
        rate_source={
            **partner_source,
            "available": True,
            "reference": (
                "k_primary / Kc" if forward_total is None else "k_forward_total / Kc"
            ),
            "pair_balance": {**note, "role": "derived"},
        },
        thermo_provenance=copy.deepcopy(thermo),
        status="enabled",
        status_reason="",
        event_id="",
    )
    return primary_new, partner_new


def compile_candidates(reactions) -> list[tuple[Any, tuple]]:
    """A proxy's generated reactions in compile order, each with its sides (the
    sorted pair of sorted reactant and product graphs)."""
    candidates = []
    for reaction in reactions:
        reactant_side = tuple(sorted(_graph_adjacencies(reaction.reactants)))
        product_side = tuple(sorted(_graph_adjacencies(reaction.products)))
        candidates.append(
            (
                (
                    reaction.family,
                    _template(reaction),
                    reactant_side,
                    product_side,
                    float(reaction.degeneracy),
                ),
                reaction,
                tuple(sorted((reactant_side, product_side))),
            )
        )
    return [
        (reaction, sides)
        for _, reaction, sides in sorted(candidates, key=lambda item: item[0])
    ]


def initiating_record(pair_records, reactant_graphs):
    """The record of an already compiled pair that a later candidate initiates:
    the one whose reactants are the candidate's oriented reactant graphs
    (``reactant_graphs``, or a callable computing them), else the first."""
    if not pair_records:
        return None
    if callable(reactant_graphs):
        reactant_graphs = reactant_graphs()
    return next(
        (
            record
            for record in pair_records
            if _graph_lists_isomorphic(record.reactant_graphs, reactant_graphs)
        ),
        pair_records[0],
    )


def discovery_entry(proxy, reaction, coverage_site, event_id) -> dict[str, Any]:
    """The artifact's discovery line of one compiled candidate."""
    return {
        "site_type": coverage_site,
        "proxy_site_type": proxy.site_type,
        "proxy_units": proxy.metadata.get("proxy_units"),
        "family": reaction.family,
        "template": _template(reaction),
        "raw_path_degeneracy": float(reaction.degeneracy),
        "event_id": event_id,
    }


class EventSetCompiler:
    """Compile declared family reactions on finite, centred polymer proxies."""

    @property
    def barrier_e0_provider(self):
        return self._barrier_e0_provider

    @barrier_e0_provider.setter
    def barrier_e0_provider(self, provider):
        if provider is not None and not isinstance(provider, FixedBBarrierE0Provider):
            raise TypeError(
                "barrier_e0_provider must be FixedBBarrierE0Provider or None"
            )
        changed = getattr(self, "_barrier_e0_provider", None) != provider
        self._barrier_e0_provider = provider
        if changed and hasattr(self, "_compiled_artifact"):
            self._compiled_artifact = None

    def __init__(
        self,
        kinetics_database,
        proxies: Iterable[SiteProxy],
        families: Iterable[str],
        *,
        rmgpy_path: str | Path | None = None,
        database_path: str | Path | None = None,
        temperature_grid: Iterable[float] = DEFAULT_T_GRID,
        excluded_families: dict[str, str] | None = None,
        span_radius: int = 1,
        rmgpy_sha: str | None = None,
        rmg_database_sha: str | None = None,
        thermo_database=None,
        reference_thermo_provider: ReferenceThermoProvider | None = None,
        ceiling_monomer_concentration_mol_m3: float = 1000.0,
        reaction_cache: dict[str, Sequence[Any]] | None = None,
        family_candidates: Iterable[str] = PS_FAMILY_CANDIDATES,
        kinetics_depositories: Iterable[str] = ("training",),
        use_plpsec_library: bool | None = None,
        proxy_padding_distance: int | None = PROXY_PADDING_DISTANCE,
        proxy_padding_tolerance_log10: float = PROXY_PADDING_TOLERANCE_LOG10,
        proxy_padding_max_heavy_atoms: int = PROXY_PADDING_MAX_HEAVY_ATOMS,
        barrier_e0_provider: FixedBBarrierE0Provider | None = None,
        generation_provider=None,
        certify_rates: bool = False,
        family_filter_reason: str = PS_FAMILY_FILTER_REASON,
        proxy_source: dict | None = None,
        archived_junctions: bool = True,
    ):
        # ``proxy_source``: where the proxies came from (a declaration and its
        # digests, or the built-in set), recorded in the provenance when given;
        # ``family_filter_reason``: why a loaded family outside the candidates
        # is excluded (the artifact's ``inputs.family_filter``).
        self.proxy_source = None if proxy_source is None else dict(proxy_source)
        self.family_filter_reason = family_filter_reason
        # ``archived_junctions``: add the built-in proxy set's archived
        # ring-junction records (and their rate provenance) to an
        # R_Recombination compile; off for proxies of another declaration
        self.archived_junctions = bool(archived_junctions)
        # ``certify_rates``: attach a rate-selection certificate reference to
        # every published record (rmgpy.kmc.certificates), certified from the
        # record's actual rate source (the padded rate witness when padded),
        # and publish the certificates as ``artifact["rate_certificates"]``.
        self.certify_rates = bool(certify_rates)
        # ``generation_provider`` has the signature of
        # ``generate_reactions_from_families``; every reaction generation of a
        # compile (``_generate``, padded-root regeneration) goes through it.
        # Default: the database's own method.
        self.generation_provider = generation_provider
        # Constructor selection takes precedence over the environment. Invalid
        # values must fail rather than silently selecting a sensitivity arm.
        if use_plpsec_library is None:
            selection = os.environ.get("RMG_KMC_PLPSEC_LIBRARY", "1")
            if selection not in {"0", "1"}:
                raise ValueError("RMG_KMC_PLPSEC_LIBRARY must be 0 or 1")
            use_plpsec_library = selection == "1"
        self.use_plpsec_library = bool(use_plpsec_library)
        self.barrier_e0_provider = barrier_e0_provider
        self.kinetics_database = kinetics_database
        self.proxies = tuple(copy.deepcopy(tuple(proxies)))
        self.families = tuple(sorted(set(families)))
        self.rmgpy_path = (
            Path(rmgpy_path) if rmgpy_path else Path(__file__).resolve().parents[2]
        )
        self.database_path = Path(database_path) if database_path else None
        self.temperature_grid = tuple(float(t) for t in temperature_grid)
        self.excluded_families = dict(sorted((excluded_families or {}).items()))
        self.span_radius = span_radius
        self.rmgpy_sha = rmgpy_sha
        self.rmg_database_sha = rmg_database_sha
        self.thermo_database = thermo_database
        self.rate_rule_preparation = prepare_rate_rules(
            kinetics_database,
            thermo_database,
            kinetics_depositories=tuple(kinetics_depositories),
        )
        self.database_provenance = database_provenance(
            self.database_path, rmg_database_sha
        )
        reject_external_library_paths(
            self.database_path, kinetics_database, thermo_database
        )
        database_commit = self.database_provenance["rmg_database_sha"]
        injected_assignment = getattr(reference_thermo_provider, "assignment", None)
        if injected_assignment is not None:
            check_database_identity(
                injected_assignment.provenance, self.database_provenance
            )
        if reference_thermo_provider is not None and self.database_path is not None:
            check_database_identity(
                getattr(reference_thermo_provider, "provenance", {}),
                self.database_provenance,
            )
        self.thermo_assignment = injected_assignment or SharedThermoAssignment(
            thermo_database,
            database_commit,
            database_provenance_data=self.database_provenance,
        )
        self.reference_thermo_provider = reference_thermo_provider or (
            GasPhaseRMGReferenceThermo(
                thermo_database,
                database_commit,
                database_provenance_data=self.database_provenance,
                assignment=self.thermo_assignment,
            )
        )
        self.ceiling_monomer_concentration_mol_m3 = float(
            ceiling_monomer_concentration_mol_m3
        )
        self.reaction_cache = dict(reaction_cache or {})
        self.family_candidates = tuple(sorted(set(family_candidates)))
        self.proxy_padding_distance = (
            None if proxy_padding_distance is None else int(proxy_padding_distance)
        )
        self.proxy_padding_tolerance_log10 = float(
            proxy_padding_tolerance_log10
        )
        self.proxy_padding_max_heavy_atoms = int(proxy_padding_max_heavy_atoms)
        if self.proxy_padding_distance is not None and self.proxy_padding_distance < 0:
            raise ValueError("proxy padding distance must be non-negative")
        if self.proxy_padding_tolerance_log10 <= 0:
            raise ValueError("proxy padding tolerance must be positive")
        if self.proxy_padding_max_heavy_atoms < 1:
            raise ValueError("proxy padding graph ceiling must be positive")
        self._applicability_source_cache: dict[
            tuple[str, int, bool], list[dict[str, Any]]
        ] = {}
        self._applicability_refusals: list[dict[str, Any]] = []
        self._applicability_generation_cache: dict[Any, Any] = {}
        self._applicability_generation_stats: dict[str, dict[str, float | int]] = {}
        self._compiled_artifact: dict[str, Any] | None = None

    def _generate(self, proxy: SiteProxy):
        """Use RMG's public merged-path pipeline (the C2 degeneracy oracle).

        Every reaction leaves here without RMG's reaction labels.
        """
        if proxy.site_type in self.reaction_cache:
            return (
                self.compile_input(reaction)
                for reaction in self.reaction_cache[proxy.site_type]
                if reaction.family in self.families
            )
        reactions = []
        for family in self.families:
            reactions.extend(
                _resolve_generator(
                    self.kinetics_database, self.generation_provider
                )(
                    [_copy_participant(item) for item in proxy.reactants],
                    only_families=[family],
                    resonance=True,
                )
            )
        return [self.compile_input(reaction) for reaction in reactions]

    def compile_input(self, reaction):
        """A generated reaction as the compiler takes it: RMG's reaction labels
        cleared and the participants of a single-Root bimolecular family in
        canonical order.  Every path from the generator to the candidate loop
        goes through here (``_generate``, and the sharded build stage)."""
        return self._canonical_participants(_without_reaction_labels(reaction))

    def _canonical_participants(self, reaction):
        """Order the two participants of a single-Root bimolecular family.

        A family whose template has one Root group and two reactants (R_Recombination,
        Disproportionation) assigns the two roles only through labels, so RMG
        returns A+B or B+A by atom order.  Every participant-ordered field of
        a record follows that order, so each two-member side is sorted by its
        canonical structure text.  Read from the loaded family, not named.
        """
        family = (getattr(self.kinetics_database, "families", None) or {}).get(
            getattr(reaction, "family", "")
        )
        template = getattr(family, "forward_template", None)
        if (
            template is None
            or len(template.reactants) != 1
            or getattr(family, "reactant_num", None) != 2
        ):
            return reaction
        token = _PAIR_MOLECULE_CACHE.set({})
        try:
            for side in ("reactants", "products"):
                members = list(getattr(reaction, side))
                if len(members) == 2:
                    members.sort(key=lambda item: _graph_adjacencies([item])[0])
                    setattr(reaction, side, members)
        finally:
            _PAIR_MOLECULE_CACHE.reset(token)
        return reaction

    def _rate_table(self, reaction) -> tuple[dict[str, Any] | None, dict[str, Any]]:
        source_reaction = getattr(reaction, "source_reaction", reaction)
        kinetics = getattr(source_reaction, "kinetics", None)
        source = None
        entry = None
        if kinetics is None:
            family = self.kinetics_database.families[
                getattr(source_reaction, "family", "")
            ]
            try:
                kinetics, source, entry, _ = family.get_kinetics(
                    source_reaction,
                    template_labels=source_reaction.template,
                    degeneracy=source_reaction.degeneracy,
                    return_all_kinetics=False,
                )
            except Exception as error:
                reraise_resource(error)
                return None, {
                    "kind": "RMG family estimate",
                    "available": False,
                    "error": str(error),
                }
        if kinetics is None:
            return None, {"kind": "RMG family estimate", "available": False}
        evaluated_kinetics = kinetics
        kinetics_conversion = None
        if isinstance(kinetics, (ArrheniusBM, ArrheniusEP)):
            try:
                species_thermo_assignments = self.thermo_assignment.assign_reaction(
                    source_reaction
                )
                reaction_enthalpy = float(source_reaction.get_enthalpy_of_reaction(298))
                model_generation_reaction = copy.deepcopy(source_reaction)
                model_generation_reaction.kinetics = copy.deepcopy(kinetics)
                barrier_e0_assignments = None
                if self.barrier_e0_provider is not None:
                    (
                        model_generation_reaction,
                        barrier_e0_assignments,
                    ) = self.barrier_e0_provider.prepare_reaction(
                        model_generation_reaction
                    )
                model_generation_reaction.fix_barrier_height()
                evaluated_kinetics = model_generation_reaction.kinetics
                kinetics_conversion = {
                    "input_model": type(kinetics).__name__,
                    "method": "to_arrhenius(reaction.get_enthalpy_of_reaction(298))",
                    "post_conversion": "reaction.fix_barrier_height()",
                    "output_model": type(evaluated_kinetics).__name__,
                    "reaction_enthalpy_J_per_mol": reaction_enthalpy,
                    "species_thermo_assignments": species_thermo_assignments,
                    **(
                        {
                            "barrier_e0_provider": (
                                self.barrier_e0_provider.provenance
                            ),
                            "barrier_e0_assignments": barrier_e0_assignments,
                        }
                        if self.barrier_e0_provider is not None
                        else {}
                    ),
                    "activation_energy_J_per_mol": float(
                        evaluated_kinetics.Ea.value_si
                    ),
                }
            except Exception as error:
                reraise_resource(error)
                if isinstance(error, BarrierE0Error):
                    raise
                return None, {
                    "kind": "RMG family estimate",
                    "available": False,
                    "error": f"enthalpy-dependent kinetics conversion failed: {error}",
                }
        values = [
            float(evaluated_kinetics.get_rate_coefficient(t))
            for t in self.temperature_grid
        ]
        reference = "forward RMG family estimate"
        equilibrium_constants = None
        if source_reaction is not reaction:
            if self.thermo_database is None:
                return None, {
                    "kind": "RMG family estimate",
                    "available": False,
                    "error": "reverse rate requires gas-phase thermochemistry",
                }
            try:
                self.thermo_assignment.assign_reaction(source_reaction)
                equilibrium_constants = [
                    float(
                        source_reaction.get_equilibrium_constant(temperature, type="Kc")
                    )
                    for temperature in self.temperature_grid
                ]
                values = [
                    value / equilibrium_constant
                    for value, equilibrium_constant in zip(
                        values, equilibrium_constants
                    )
                ]
                reference = "reverse from RMG gas-phase Kc"
            except Exception as error:
                reraise_resource(error)
                return None, {
                    "kind": "RMG gas-phase reverse",
                    "available": False,
                    "error": str(error),
                }
        units = get_rate_coefficient_units_from_reaction_order(len(reaction.reactants))
        if any(not math.isfinite(value) or value <= 0 for value in values):
            return None, {
                "kind": "RMG family estimate",
                "available": False,
                "error": "non-finite or non-positive rate coefficient",
            }
        return (
            {
                "T": list(self.temperature_grid),
                "k": values,
                "interpolation": "linear-ln-k",
                "extrapolation": "refuse",
            },
            {
                "kind": "RMG family estimate",
                "available": True,
                "units": units,
                "reference": reference,
                "source": str(source) if source is not None else "attached",
                "entry": str(entry) if entry else None,
                "rank": getattr(entry, "rank", None),
                "uncertainty": str(getattr(kinetics, "uncertainty", None) or "UNKNOWN"),
                **(
                    {"kinetics_conversion": kinetics_conversion}
                    if kinetics_conversion is not None
                    else {}
                ),
                "source_temperature_range_K": [
                    getattr(getattr(kinetics, bound, None), "value_si", None)
                    for bound in ("Tmin", "Tmax")
                ],
                "equilibrium_constant_table": (
                    {"T": list(self.temperature_grid), "Kc": equilibrium_constants}
                    if equilibrium_constants is not None
                    else None
                ),
                "lifetime_s": (
                    [1.0 / value if value > 0 else None for value in values]
                    if source_reaction is not reaction and len(reaction.reactants) == 1
                    else None
                ),
            },
        )

    def _record(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
        orientation: str = "as_generated",
        rate_override=None,
    ) -> EventRecord:
        """Serialize ``reaction`` inside its (or an enclosing pair's) frame."""
        with _reaction_frame_scope(reaction):
            return self._record_in_frame(
                proxy, reaction, provenance, orientation, rate_override
            )

    def _record_in_frame(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
        orientation: str = "as_generated",
        rate_override=None,
    ) -> EventRecord:
        # The public pipeline returns Species.  atom_map accepts molecule lists.
        graph_reaction = SimpleNamespace(
            reactants=[_molecule(item) for item in reaction.reactants],
            products=[_molecule(item) for item in reaction.products],
        )
        mapping = extract_atom_map(graph_reaction)
        reactant_formula, product_formula = (
            mapping["reactant_element_counts"],
            mapping["product_element_counts"],
        )
        formula_delta = {
            key: product_formula.get(key, 0) - reactant_formula.get(key, 0)
            for key in sorted(set(reactant_formula) | set(product_formula))
        }
        family = getattr(reaction, "family", "")
        participant_site_types, reactant_multiplicities = _participant_inventory(
            proxy, reaction
        )
        inventory_class = _inventory_class(reaction)
        if (
            proxy.metadata.get("generic_reference_pair")
            and inventory_class == "R1:J_ring"
        ):
            inventory_class = None
        is_ring = inventory_class == "R1:J_ring"
        template = _template(reaction)
        arity = len(reaction.reactants)
        degeneracy = float(getattr(reaction, "degeneracy", 1.0))
        atom_map = _canonical_atom_map(reaction)
        bond_ops = _bond_ops(reaction)
        radical_delta = _radicals(reaction.products) - _radicals(reaction.reactants)
        implicit_h_delta = _implicit_h(reaction.products) - _implicit_h(
            reaction.reactants
        )
        reactant_graphs = _graph_adjacencies(reaction.reactants)
        product_graphs = _graph_adjacencies(reaction.products)
        coproducts = [{"formula": _formula([p])} for p in reaction.products[1:]]
        junction_ops = _junction_ops(inventory_class, proxy.metadata)
        pair_convention = _pair_convention(reaction.reactants)
        ssa_multiplier = ssa_multiplier_for(list(reaction.reactants))
        resonance_derived = _is_resonance_derived(reaction)
        # Kinetics estimation is allowed to normalize resonance forms in-place.
        # Capture the generated structural oracle first so the record always
        # represents the public pipeline reaction that actually fired.
        k_table, rate_source = (
            rate_override if rate_override is not None else self._rate_table(reaction)
        )
        status, reason = (
            ("refused", "frontier channel") if proxy.frontier else ("enabled", "")
        )
        if not proxy.frontier and not getattr(reaction, "reversible", True):
            status, reason = "irreversible", "RMG reaction is declared irreversible"
        if not rate_source["available"]:
            status, reason = "refused", "RMG family kinetics unavailable"
        return EventRecord(
            family=family,
            template=template,
            arity=arity,
            participant_site_types=participant_site_types,
            reactant_multiplicities=reactant_multiplicities,
            raw_path_degeneracy=degeneracy,
            degeneracy=degeneracy,
            ssa_multiplier=ssa_multiplier,
            rate_order=arity,
            rate_units=rate_source.get("units", ""),
            k_table=k_table,
            atom_map=atom_map,
            bond_ops=bond_ops,
            element_delta=formula_delta,
            formula_delta=formula_delta,
            radical_delta=radical_delta,
            implicit_h_delta=implicit_h_delta,
            mass_delta=sum(
                ATOMIC_MASS_NUMBERS.get(k, 0) * v for k, v in formula_delta.items()
            ),
            reactant_pair_convention=pair_convention,
            resonance_derived=resonance_derived,
            status=status,
            status_reason=reason,
            orientation=orientation,
            rate_source=rate_source,
            site_type=proxy.site_type,
            coproducts=coproducts,
            inventory_class=inventory_class,
            thermo_provenance=(
                {
                    "gas_phase": "RMG Kc reference",
                    "condensed_phase_constraint": "UNKNOWN",
                }
                if is_ring
                else self.reference_thermo_provider.provenance
            ),
            provenance=provenance,
            reactant_graphs=reactant_graphs,
            product_graphs=product_graphs,
            feature_ops=[
                operation
                for operation in bond_ops
                if operation["action"].startswith("set_")
            ],
            junction_ops=junction_ops,
        )

    def _direction_proxy(self, proxy, reaction):
        if _same_participants(proxy.reactants, reaction.reactants):
            return proxy
        labels = []
        for participant in reaction.reactants:
            radical_count = _radicals([participant])
            molecule = _molecule(participant)
            radicals = [atom for atom in molecule.atoms if atom.radical_electrons]
            if radical_count > 1:
                label = "doubly_featured"
            elif (
                radical_count
                and hasattr(molecule, "is_atom_in_cycle")
                and molecule.is_atom_in_cycle(radicals[0])
            ):
                label = "junction_radical"
            elif radical_count:
                carbons = [
                    neighbor
                    for neighbor in getattr(radicals[0], "edges", {})
                    if neighbor.element.number == 6
                ]
                ring_neighbors = [
                    neighbor
                    for neighbor in carbons
                    if hasattr(molecule, "is_atom_in_cycle")
                    and molecule.is_atom_in_cycle(neighbor)
                ]
                backbone_degree = len(carbons) - len(ring_neighbors)
                label = (
                    "interior_radical"
                    if backbone_degree >= 2
                    else "benzylic_end_radical" if ring_neighbors else "end_radical"
                )
            else:
                label = (
                    "styrene"
                    if hasattr(molecule, "to_smiles")
                    and molecule.to_smiles() == "C=Cc1ccccc1"
                    else "pristine"
                )
            labels.append(label)
        return replace(
            proxy, reactants=reaction.reactants, participant_site_types=tuple(labels)
        )

    def _linked_family_pair(self, proxy, reaction, provenance):
        """Reuse immutable structural representatives only within this pair."""
        token = _PAIR_MOLECULE_CACHE.set({})
        generation_cache_token = _APPLICABILITY_GENERATION_CACHE.set(
            getattr(self, "_applicability_generation_cache", None)
        )
        generation_stats_token = _APPLICABILITY_GENERATION_STATS.set(
            getattr(self, "_applicability_generation_stats", None)
        )
        try:
            reaction = copy.deepcopy(reaction)
            # One frame for the forward record and its reverse, fixed by the
            # generated direction, so their maps stay exact inverses.
            with _reaction_frame_scope(getattr(reaction, "source_reaction", reaction)):
                return self._build_linked_family_pair(proxy, reaction, provenance)
        finally:
            _APPLICABILITY_GENERATION_STATS.reset(generation_stats_token)
            _APPLICABILITY_GENERATION_CACHE.reset(generation_cache_token)
            _PAIR_MOLECULE_CACHE.reset(token)

    def _ledger_unresolved(self, decisions, published, initiating):
        """Record retained-unresolved decisions under the published final IDs."""
        for decision in decisions:
            self._applicability_refusals.append(
                {**decision, "record_ids": [record.event_id for record in published]}
            )
        return published, initiating

    def _own_reverse_kinetics(self, family, reaction, kinetics, source, entry, is_forward):
        """The kinetics RMG's model keeps for ``reaction``
        (``kept_own_reverse_kinetics`` on the compiler's reference thermo)."""
        return kept_own_reverse_kinetics(
            family, reaction, kinetics, source, entry, is_forward, self.thermo_assignment
        )

    def _build_linked_family_pair(self, proxy, reaction, provenance):
        """Estimate exactly one direction, then invert its reference-state Kc."""
        source = getattr(reaction, "source_reaction", reaction)
        if getattr(self, "proxy_padding_distance", None) is not None:
            proxy = _map_proxy_boundaries_to_reaction(proxy, source)
        proxy = replace(
            proxy, metadata={**proxy.metadata, "generic_reference_pair": True}
        )
        structural_forward = self._record(
            self._direction_proxy(proxy, source),
            source,
            provenance,
            rate_override=(None, {"available": True}),
        )
        estimate = copy.deepcopy(source)
        kinetics = getattr(estimate, "kinetics", None)
        estimated_forward = True
        source_name, entry = "attached", None
        if kinetics is None:
            family = self.kinetics_database.families[estimate.family]
            try:
                kinetics, source_name, entry, estimated_forward = family.get_kinetics(
                    estimate,
                    template_labels=estimate.template,
                    degeneracy=estimate.degeneracy,
                    return_all_kinetics=False,
                )
                kinetics, source_name, entry, estimated_forward = (
                    self._own_reverse_kinetics(
                        family, estimate, kinetics, source_name, entry, estimated_forward
                    )
                )
            except Exception as error:
                reraise_resource(error)
                refused = replace(
                    structural_forward,
                    status="refused",
                    status_reason=f"RMG family kinetics unavailable: {error}",
                    event_id="",
                )
                return [refused], refused
        estimate.kinetics = kinetics
        if not estimated_forward:
            estimate.reactants, estimate.products = (
                estimate.products,
                estimate.reactants,
            )
        family = getattr(self.kinetics_database, "families", {}).get(estimate.family)
        reverse_view = _reverse_view(source)
        structural_reverse = self._record(
            self._direction_proxy(proxy, reverse_view),
            reverse_view,
            provenance,
            "reversed",
            rate_override=(None, {"available": True}),
        )
        forward, reverse = (
            (structural_forward, structural_reverse)
            if estimated_forward
            else (structural_reverse, structural_forward)
        )
        rate_reaction = estimate
        padding_distance = getattr(self, "proxy_padding_distance", None)
        padding_metadata = (
            {}
            if padding_distance is None
            else {
                "status": "not_applicable",
                "reason": "proxy has no annotated artificial continuation ports",
            }
        )
        witness_reactants = []
        witness_products = []
        is_library_pair = getattr(self, "use_plpsec_library", True) and (
            matches_head_to_tail(forward) or matches_head_to_tail(reverse)
        )
        if padding_distance is not None and is_library_pair:
            padding_metadata = _padding_exclusion(
                "owner-approved PLP-SEC library rate is not re-derived"
            )
        elif (
            padding_distance is not None
            and proxy.artificial_boundaries
            and proxy.repeat_unit is not None
        ):
            try:
                if getattr(family, "own_reverse", False) and not estimated_forward:
                    raise ReactionNotPaddable(
                        "RMG keeps the reverse direction of this own-reverse reaction; "
                        "its padded production root is not re-derived"
                    )
                if any(
                    getattr(port, "source", None) == "construction"
                    for port in proxy.artificial_boundaries
                ):
                    padded = _pad_production_witness(
                        estimate,
                        proxy,
                        padding_distance,
                        self.proxy_padding_max_heavy_atoms,
                    )
                else:
                    padded = pad_reaction_witness(
                        estimate,
                        proxy.artificial_boundaries,
                        proxy.repeat_unit,
                        padding_distance,
                        max_heavy_atoms=self.proxy_padding_max_heavy_atoms,
                    )
                derived, generated_count = _production_padded_root(
                    self.kinetics_database,
                    padded.reaction,
                    self.generation_provider,
                )
                if _template(derived) != _template(estimate):
                    raise ReactionNotPaddable(
                        "production root template changed on padded graph"
                    )
                derived_kinetics, derived_source, derived_entry, derived_forward = (
                    self.kinetics_database.families[derived.family].get_kinetics(
                        derived,
                        template_labels=derived.template,
                        degeneracy=derived.degeneracy,
                        return_all_kinetics=False,
                    )
                )
                if derived_kinetics is None:
                    raise ReactionNotPaddable(
                        "production root kinetics unavailable on padded graph"
                    )
                if bool(derived_forward) != bool(estimated_forward):
                    raise ReactionNotPaddable(
                        "production root direction changed on padded graph"
                    )
                derived.kinetics = derived_kinetics
                if not derived_forward:
                    derived.reactants, derived.products = (
                        derived.products, derived.reactants
                    )
                rate_reaction = derived
                source_name, entry = derived_source, derived_entry
                padding_metadata = padded.provenance(
                    proxy.repeat_unit,
                    padding_distance,
                    self.proxy_padding_tolerance_log10,
                )
                if not derived_forward:
                    padding_metadata = _reverse_padding_references(
                        padding_metadata
                    )
                    projection = padding_metadata[
                        "executable_to_witness_projection"
                    ]
                    projection["reactants"], projection["products"] = (
                        projection["products"], projection["reactants"]
                    )
                    expected_witness = copy.deepcopy(padded.reaction)
                    expected_witness.reactants, expected_witness.products = (
                        expected_witness.products,
                        expected_witness.reactants,
                    )
                else:
                    expected_witness = padded.reaction
                padding_metadata["executable_to_witness_projection"] = (
                    _remap_witness_projection(
                        padding_metadata["executable_to_witness_projection"],
                        expected_witness,
                        rate_reaction,
                    )
                )
                padding_metadata = _remap_padding_references(
                    padding_metadata, expected_witness, rate_reaction
                )
                padding_metadata["root_validation"] = {
                    "method": "RMGDatabase.generate_reactions_from_families",
                    "generated_reaction_count": generated_count,
                    "matched_reaction_count": 1,
                    "template": _template(derived),
                    "rooted_degeneracy": float(derived.degeneracy),
                    "recipe": (
                        "production family recipe reapplied by exact product "
                        "generation"
                    ),
                }
                witness_reactants = _graph_adjacencies(rate_reaction.reactants)
                witness_products = _graph_adjacencies(rate_reaction.products)
            except ReactionNotPaddable as error:
                padding_metadata = {
                    "status": "not_paddable",
                    "reason": str(error),
                }
                rate_reaction = estimate
        forward = replace(
            forward,
            rate_witness_reactant_graphs=witness_reactants,
            rate_witness_product_graphs=witness_products,
            proxy_padding=copy.deepcopy(padding_metadata),
            event_id="",
        )
        reverse_padding_metadata = (
            _reverse_padding_references(padding_metadata)
            if padding_metadata.get("status") == "padded"
            else copy.deepcopy(padding_metadata)
        )
        projection = reverse_padding_metadata.get(
            "executable_to_witness_projection"
        )
        if projection:
            projection["reactants"], projection["products"] = (
                projection["products"], projection["reactants"]
            )
        reverse = replace(
            reverse,
            rate_witness_reactant_graphs=witness_products,
            rate_witness_product_graphs=witness_reactants,
            proxy_padding=reverse_padding_metadata,
            event_id="",
        )
        applicability = None
        unresolved_decisions: list[dict[str, Any]] = []
        has_selected_u2 = any(
            " u2 " in graph
            for graph in forward.reactant_graphs + forward.product_graphs
        )
        if family is not None and has_selected_u2:
            try:
                mapped_roots = _mapped_reaction_u2_roots(
                    family, _reaction_from_record(forward), forward
                )
            except ActionError:
                if not getattr(family, "auto_generated", False):
                    raise
                mapped_roots = _stored_u2_root_fallback(forward)
            if mapped_roots:
                rate_source_domain = _training_source_domain(
                    family, estimate, self._applicability_source_cache
                )
                policy_results = [
                    apply_persistent_carbene_policy(
                        (forward, reverse), mapped_root, rate_source_domain
                    )
                    for mapped_root in mapped_roots
                ]
                refused = next(
                    (refusal for _, refusal in policy_results if refusal is not None),
                    None,
                )
                if refused is not None:
                    refusal = {
                        **refused,
                        "family": estimate.family,
                        "template": _template(estimate),
                    }
                    self._applicability_refusals.append(refusal)
                    return [], None
                decisions = [
                    published[0]["rate_source"]["applicability"]
                    for published, _ in policy_results
                    if published[0]["rate_source"].get("applicability") is not None
                ]
                # Ledger entries take the published records' final identities
                # once rates are installed; structural IDs never reach the ledger.
                unresolved_decisions = [
                    {
                        **copy.deepcopy(decision),
                        "family": estimate.family,
                        "template": _template(estimate),
                    }
                    for decision in decisions
                    if decision.get("disposition")
                    == "retained-unresolved-applicability"
                ]
                applicability = next(
                    (
                        decision
                        for decision in decisions
                        if decision.get("disposition")
                        == "retained-unresolved-applicability"
                    ),
                    decisions[0] if decisions else None,
                )

        # Applicability is decided before evaluating kinetics or reference thermo.
        forward_table, rate_source = self._rate_table(rate_reaction)
        rate_source = {
            **rate_source,
            "source": str(source_name),
            "entry": str(entry) if entry else None,
            "rank": getattr(entry, "rank", None),
            "generated_is_forward": getattr(source, "is_forward", None),
            "family_template_direction": "forward" if estimated_forward else "reverse",
            "reference_thermo": self.reference_thermo_provider.provenance,
            **({"applicability": applicability} if applicability is not None else {}),
        }
        if family is not None and getattr(family, "auto_generated", True) is False:
            rate_source.update(_rate_rule_source(family, rate_reaction))
        forward = replace(
            forward,
            k_table=forward_table,
            rate_source=rate_source,
            rate_units=rate_source.get("units", ""),
            event_id="",
        )
        initiated_forward = _same_participants(proxy.reactants, estimate.reactants)
        if forward_table is None:
            refused = replace(
                forward,
                status="refused",
                status_reason="RMG family kinetics unavailable",
                event_id="",
            )
            return self._ledger_unresolved(unresolved_decisions, [refused], refused)
        if not getattr(source, "reversible", True):
            irreversible = replace(
                forward,
                status="refused" if proxy.frontier else "irreversible",
                status_reason=(
                    "frontier channel"
                    if proxy.frontier
                    else "RMG reaction is declared irreversible"
                ),
                event_id="",
            )
            return self._ledger_unresolved(
                unresolved_decisions, [irreversible], irreversible
            )
        reference_result = None
        try:
            if hasattr(self.reference_thermo_provider, "evaluate"):
                reference_result = self.reference_thermo_provider.evaluate(
                    rate_reaction, self.temperature_grid
                )
                constants = list(reference_result.equilibrium_constants)
            else:
                constants = self.reference_thermo_provider.equilibrium_constants(
                    rate_reaction, self.temperature_grid
                )
        except (ThermoUnavailable, AttributeError) as error:
            irreversible = replace(
                forward,
                status="refused" if proxy.frontier else "irreversible",
                status_reason="frontier channel" if proxy.frontier else str(error),
                event_id="",
            )
            return self._ledger_unresolved(
                unresolved_decisions, [irreversible], irreversible
            )
        if self.use_plpsec_library and (
            matches_head_to_tail(forward) or matches_head_to_tail(reverse)
        ):
            replaced_table = copy.deepcopy(forward_table)
            replaced_source = copy.deepcopy(rate_source)
            # RMG may estimate the unimolecular family direction. Normalize to
            # physical propagation before installing the library coefficient.
            if not matches_head_to_tail(forward):
                forward, reverse = reverse, forward
                if reference_result is not None:
                    reference_result = reference_result.reversed_direction()
                    constants = list(reference_result.equilibrium_constants)
                else:
                    constants = [1.0 / constant for constant in constants]
                replaced_table["k"] = [
                    rate * constant
                    for rate, constant in zip(forward_table["k"], constants)
                ]
                initiated_forward = not initiated_forward
            library_entry = load_plpsec_entry()
            rate_source = {
                "kind": "kMC kinetics library",
                "available": True,
                "units": library_entry["output_units"],
                "library_entry": library_entry["entry_id"],
                "citation": library_entry["citation"],
                "entry": library_entry,
                "replaced_rmg_estimate": {
                    "template": forward.template,
                    "source": replaced_source,
                    "k_table": copy.deepcopy(forward_table),
                    "units": replaced_source["units"],
                    "propagation_k_table": replaced_table,
                    "propagation_units": library_entry["output_units"],
                },
                "reference_thermo": self.reference_thermo_provider.provenance,
            }
            forward_table = plpsec_rate_table(self.temperature_grid)
            forward = replace(
                forward,
                k_table=forward_table,
                rate_source=rate_source,
                rate_units=library_entry["output_units"],
                event_id="",
            )
        reverse_table = {
            **forward_table,
            "k": [
                rate / constant for rate, constant in zip(forward_table["k"], constants)
            ],
        }
        if any(not math.isfinite(rate) or rate <= 0 for rate in reverse_table["k"]):
            raise ValueError(
                "reference-thermo reverse rates must be positive and finite"
            )
        thermo = {
            **self.reference_thermo_provider.provenance,
            **(
                {
                    "reaction_enthalpy_298_J_per_mol": (
                        reference_result.reaction_enthalpy_298_J_per_mol
                    ),
                    "species_thermo_assignments": (
                        list(reference_result.species_thermo_assignments)
                    ),
                }
                if reference_result is not None
                else {}
            ),
            "equilibrium_constant_table": {
                "T": list(self.temperature_grid),
                "Kc": constants,
            },
        }
        forward = replace(
            forward, thermo_provenance=thermo, reverse_of=LINK_PLACEHOLDER, event_id=""
        )
        reverse = replace(
            reverse,
            k_table=reverse_table,
            rate_source={
                "kind": "reference-thermo reverse",
                "available": True,
                "units": reverse.rate_units
                or get_rate_coefficient_units_from_reaction_order(reverse.arity),
                "reference": (
                    "k_library / Kc"
                    if rate_source["kind"] == "kMC kinetics library"
                    else "k_family / Kc"
                ),
                **self.reference_thermo_provider.provenance,
                **(
                    {"forward_kinetics_conversion": rate_source["kinetics_conversion"]}
                    if "kinetics_conversion" in rate_source
                    else {}
                ),
                **(
                    {"forward_rate_source": rate_source}
                    if "comment" in rate_source
                    or rate_source["kind"] == "kMC kinetics library"
                    else {}
                ),
                **(
                    {"applicability": applicability}
                    if applicability is not None
                    else {}
                ),
            },
            rate_units=get_rate_coefficient_units_from_reaction_order(reverse.arity),
            thermo_provenance=thermo,
            reverse_of=forward.event_id,
            event_id="",
        )
        forward = replace(forward, reverse_of=reverse.event_id, event_id="")
        reverse = replace(reverse, reverse_of=forward.event_id, event_id="")
        return self._ledger_unresolved(
            unresolved_decisions,
            [forward, reverse],
            forward if initiated_forward else reverse,
        )

    def _balanced_junction_pair(self, forward, reverse, forward_total=None):
        """Balance an archived junction pair against the reference thermo.

        ``forward_total`` is the summed k table of a split channel's labelled
        forwards; see ``balance_reciprocal_pair``.
        """
        return balance_reciprocal_pair(
            forward,
            reverse,
            self.reference_thermo_provider,
            self.temperature_grid,
            forward_total=forward_total,
        )

    def _ortho_forward(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
    ) -> EventRecord:
        """Compile one labelled half-rate ortho capture, not yet linked."""
        with _reaction_frame_scope(reaction):
            forward = _partition_degeneracy(
                self._record(proxy, reaction, provenance), 2
            )
        if forward.inventory_class != "R1:J_ring":
            raise ValueError("archived J_ortho reaction is not a ring capture")
        return forward

    def _linked_ortho_pair(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
        forward_total: Sequence[float],
    ) -> tuple[EventRecord, EventRecord]:
        """Compile one half-rate ortho capture and its exact dissociation.

        ``forward_total`` is the k table summed over the labelled captures.
        """
        # The capture and its dissociation share one frame (inverse maps).
        with _reaction_frame_scope(reaction):
            return self._linked_ortho_pair_in_frame(
                proxy, reaction, provenance, forward_total
            )

    def _linked_ortho_pair_in_frame(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
        forward_total: Sequence[float],
    ) -> tuple[EventRecord, EventRecord]:
        """Build, link and balance one labelled ortho pair inside its frame.

        The capture keeps its half-rate k.  Its dissociation is the only way
        back for the junction it made, so it is derived from the summed
        labelled captures: k_r = ``forward_total`` / Kc.
        """
        forward = self._ortho_forward(proxy, reaction, provenance)
        forward = replace(forward, reverse_of=LINK_PLACEHOLDER, event_id="")
        reverse_proxy = SiteProxy(
            "J_ring",
            reaction.products,
            participant_site_types=("J_ring",),
            metadata={
                "inventory_class": "R1",
                "reference_thermo": "RMG gas-phase Kc",
                "junction_kind": proxy.metadata["junction_kind"],
                "attacker_site_label": "P9",
            },
        )
        reverse = self._record(
            reverse_proxy,
            _reverse_view(reaction),
            provenance,
            "reversed",
            rate_override=(
                None,
                {
                    "kind": "RMG family estimate",
                    "available": True,
                    "units": get_rate_coefficient_units_from_reaction_order(
                        len(reaction.products)
                    ),
                },
            ),
        )
        reverse = replace(
            reverse,
            inventory_class="R1:J_ring",
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        forward, reverse = self._balanced_junction_pair(
            forward, reverse, forward_total
        )
        forward = replace(
            forward,
            junction_ops=_junction_ops(
                "R1:J_ring",
                proxy.metadata,
                action="create",
                reverse_event_handle=reverse.event_id,
            ),
            reverse_of=reverse.event_id,
            event_id="",
        )
        reverse = replace(
            reverse,
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        if self.proxy_padding_distance is not None:
            exclusion = _padding_exclusion(
                "owner-approved archived junction record is not re-derived"
            )
            forward = replace(forward, proxy_padding=exclusion, event_id="")
            reverse = replace(reverse, proxy_padding=exclusion, event_id="")
        forward = replace(
            forward,
            junction_ops=_junction_ops(
                "R1:J_ring",
                proxy.metadata,
                action="create",
                reverse_event_handle=reverse.event_id,
            ),
            reverse_of=reverse.event_id,
            event_id="",
        )
        reverse = replace(
            reverse,
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        return forward, reverse

    def _linked_para_pair(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
    ) -> tuple[EventRecord, EventRecord]:
        """Compile the archived para capture and its exact dissociation."""
        # The capture and its dissociation share one frame (inverse maps).
        with _reaction_frame_scope(reaction):
            return self._linked_para_pair_in_frame(proxy, reaction, provenance)

    def _linked_para_pair_in_frame(
        self,
        proxy: SiteProxy,
        reaction,
        provenance: dict[str, Any],
    ) -> tuple[EventRecord, EventRecord]:
        forward = self._record(proxy, reaction, provenance)
        if forward.inventory_class != "R1:J_ring":
            raise ValueError("archived J_para reaction is not a ring capture")
        forward_source = {
            **forward.rate_source,
            **ARCHIVED_J_PARA_RATE_PROVENANCE,
            "kind": "R-009 archived RMG rate rule",
            "source": ARCHIVED_J_PARA_RATE_PROVENANCE["archive_record"],
            "entry": ARCHIVED_J_PARA_RULE,
            "rank": ARCHIVED_J_PARA_RATE_PROVENANCE["rule_rank"],
        }
        forward = replace(
            forward,
            rate_source=forward_source,
            reverse_of=LINK_PLACEHOLDER,
            event_id="",
        )
        reverse_proxy = SiteProxy(
            "J_ring",
            reaction.products,
            participant_site_types=("J_ring",),
            metadata={
                "inventory_class": "R1",
                "reference_thermo": "RMG gas-phase Kc",
                "junction_kind": "J_para",
                "attacker_site_label": "P9",
            },
        )
        reverse = self._record(
            reverse_proxy,
            _reverse_view(reaction),
            provenance,
            "reversed",
            rate_override=(
                None,
                {
                    "kind": "RMG family estimate",
                    "available": True,
                    "units": get_rate_coefficient_units_from_reaction_order(
                        len(reaction.products)
                    ),
                },
            ),
        )
        reverse_source = {
            **reverse.rate_source,
            **ARCHIVED_J_PARA_RATE_PROVENANCE,
            "kind": "R-009 archived RMG gas-phase reverse",
            "reference": "reverse from archived RMG gas-phase Kc",
            "source": ARCHIVED_J_PARA_RATE_PROVENANCE["archive_record"],
            "entry": ARCHIVED_J_PARA_RULE,
            "rank": ARCHIVED_J_PARA_RATE_PROVENANCE["rule_rank"],
            "direction": "reverse through Kc",
        }
        reverse = replace(
            reverse,
            rate_source=reverse_source,
            inventory_class="R1:J_ring",
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        # The archived rate rule keeps its k; the dissociation is derived from
        # it with the reference thermo, not the archived NASA Kc.
        forward, reverse = self._balanced_junction_pair(forward, reverse)
        forward = replace(
            forward,
            junction_ops=_junction_ops(
                "R1:J_ring",
                proxy.metadata,
                action="create",
                reverse_event_handle=reverse.event_id,
            ),
            reverse_of=reverse.event_id,
            event_id="",
        )
        reverse = replace(
            reverse,
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        if self.proxy_padding_distance is not None:
            exclusion = _padding_exclusion(
                "owner-approved archived junction record is not re-derived"
            )
            forward = replace(forward, proxy_padding=exclusion, event_id="")
            reverse = replace(reverse, proxy_padding=exclusion, event_id="")
        forward = replace(
            forward,
            junction_ops=_junction_ops(
                "R1:J_ring",
                proxy.metadata,
                action="create",
                reverse_event_handle=reverse.event_id,
            ),
            reverse_of=reverse.event_id,
            event_id="",
        )
        reverse = replace(
            reverse,
            junction_ops=_junction_ops(
                "R1:J_ring",
                reverse_proxy.metadata,
                action="dissociate",
                reverse_event_handle=forward.event_id,
            ),
            reverse_of=forward.event_id,
            event_id="",
        )
        return forward, reverse

    def _para_junction_records(self, provenance: dict[str, Any]) -> list[EventRecord]:
        """Compile the archived g=1 para capture and exact reverse."""
        if "R_Recombination" not in self.families or not self.archived_junctions:
            return []
        proxy = _para_junction_proxy()
        return list(
            self._linked_para_pair(proxy, _archived_para_reaction(proxy), provenance)
        )

    def _ortho_junction_records(self, provenance: dict[str, Any]) -> list[EventRecord]:
        """Compile the archived g=2 ortho channel as S6/S7 half-rate records.

        Each labelled dissociation is balanced against the sum of the labelled
        captures, so the ortho junction species sits at Kc.
        """
        if "R_Recombination" not in self.families or not self.archived_junctions:
            return []
        proxy = _ortho_junction_proxy()
        reaction = _archived_ortho_reaction(proxy)
        labelled = [
            (
                replace(proxy, metadata={**proxy.metadata, "junction_kind": kind}),
                reaction if kind == "J_ortho_S7" else _reflect_ortho_reaction(reaction),
            )
            for kind in ("J_ortho_S7", "J_ortho_S6")
        ]
        tables = [
            self._ortho_forward(localised, labelled_reaction, provenance).k_table
            for localised, labelled_reaction in labelled
        ]
        if any(table is None for table in tables) or any(
            table["T"] != tables[0]["T"] for table in tables
        ):
            raise ValueError("J_ortho labelled captures need rate tables on one grid")
        forward_total = [math.fsum(rates) for rates in zip(*(t["k"] for t in tables))]
        records = []
        for localised, labelled_reaction in labelled:
            records.extend(
                self._linked_ortho_pair(
                    localised, labelled_reaction, provenance, forward_total
                )
            )
        return records

    @classmethod
    def discover_family_reactions(
        cls,
        kinetics_database,
        proxies: Iterable[SiteProxy],
        candidate_families: Iterable[str] = PS_FAMILY_CANDIDATES,
        family_universe: Iterable[str] | None = None,
        generation_provider=None,
        proxy_set_name: str | None = None,
    ) -> tuple[list[str], dict[str, str], dict[str, Sequence[Any]]]:
        """Account for every database family, generating only the loaded PS filter.

        ``proxy_set_name`` names a proxy set other than the built-in one (a
        declared polymer's): the exclusion reasons then name it and the
        requested candidates instead of the built-in filter.

        ``generation_provider`` has the signature of
        ``generate_reactions_from_families`` and defaults to the database's
        own method; all generation here goes through it.

        A family is active only if the public merged-path pipeline produces a
        reaction on the bounded proxy set.  Loaded families outside the explicit
        PS radical-growth filter remain visible with a stable exclusion reason;
        callers may cheaply enumerate that full universe from the database tree.
        """
        universe, candidates = cls.discovery_candidates(
            kinetics_database, candidate_families, family_universe
        )
        active_set: set[str] = set()
        scheduled_set: set[str] = set()
        reaction_cache = {}
        for proxy in proxies:
            logging.getLogger(__name__).info(
                "generating all candidate families on %s", proxy.site_type
            )
            proxy_candidates = cls.proxy_family_candidates(proxy, candidates)
            scheduled_set.update(proxy_candidates)
            reactions = []
            for family in proxy_candidates:
                reactions.extend(
                    cls.generate_on_proxy(
                        kinetics_database, proxy, family, generation_provider
                    )
                )
            proxy.metadata["generated_families"] = sorted(
                {reaction.family for reaction in reactions}
            )
            reaction_cache[proxy.site_type] = reactions
            logging.getLogger(__name__).info(
                "generated %d reactions on %s", len(reactions), proxy.site_type
            )
            active_set.update(reaction.family for reaction in reactions)
        active, excluded = cls.family_accounting(
            universe, candidates, scheduled_set, active_set, proxy_set_name
        )
        return active, excluded, reaction_cache

    @staticmethod
    def discovery_candidates(
        kinetics_database, candidate_families, family_universe=None
    ) -> tuple[set[str], list[str]]:
        """(the accounted universe, the loaded candidates) of a discovery."""
        loaded = set(kinetics_database.families)
        universe = set(family_universe) if family_universe is not None else loaded
        declared_candidates = set(candidate_families)
        missing_candidates = (universe & declared_candidates) - loaded
        if missing_candidates:
            raise ValueError(
                "PS family candidates were enumerated but not loaded: "
                + ", ".join(sorted(missing_candidates))
            )
        return universe, sorted(loaded & declared_candidates)

    @staticmethod
    def proxy_family_candidates(proxy, candidates) -> list[str]:
        """The candidate families a discovery generates on ``proxy``, in order."""
        return sorted(
            set(proxy.metadata.get("family_candidates", candidates)) & set(candidates)
        )

    @staticmethod
    def generate_on_proxy(kinetics_database, proxy, family, generation_provider=None):
        """One discovery generation: ``family`` on (copies of) ``proxy``'s reactants."""
        logging.getLogger(__name__).info("generating %s on %s", family, proxy.site_type)
        generated = _resolve_generator(kinetics_database, generation_provider)(
            [_copy_participant(item) for item in proxy.reactants],
            only_families=[family],
            resonance=True,
        )
        logging.getLogger(__name__).info(
            "generated %d %s reactions on %s", len(generated), family, proxy.site_type
        )
        return generated

    @staticmethod
    def family_accounting(
        universe, candidates, scheduled_set, active_set, proxy_set_name=None
    ) -> tuple[list[str], dict[str, str]]:
        """(the firing families, the reason for every other family of the universe)."""
        active = sorted(active_set)
        excluded = {}
        for family in sorted(universe - active_set):
            if proxy_set_name is not None:
                excluded[family] = (
                    REQUESTED_FAMILY_FILTER_REASON
                    if family not in candidates
                    else f"no proxy of the {proxy_set_name} is offered this family"
                    if family not in scheduled_set
                    else f"no reaction on the {proxy_set_name} with resonance enabled"
                )
                continue
            excluded[family] = (
                PS_FAMILY_FILTER_REASON
                if family not in candidates
                else (
                    "no compatible bounded L=3 proxy declaration in the "
                    "PS family filter"
                    if family not in scheduled_set
                    else "no reaction on bounded L=3 PS proxy set with "
                    "resonance enabled"
                )
            )
        return active, excluded

    @classmethod
    def discover_families(
        cls,
        kinetics_database,
        proxies: Iterable[SiteProxy],
        candidate_families: Iterable[str] = PS_FAMILY_CANDIDATES,
        family_universe: Iterable[str] | None = None,
    ) -> tuple[list[str], dict[str, str]]:
        """Return firing filtered families plus reasons for every loaded exclusion."""
        active, excluded, _ = cls.discover_family_reactions(
            kinetics_database, proxies, candidate_families, family_universe
        )
        return active, excluded

    def compile(self) -> dict[str, Any]:
        """Compile and return an independently owned artifact."""
        return copy.deepcopy(self._compile_artifact())

    def _compile_artifact(self) -> dict[str, Any]:
        """Compile once and retain the publication copy internally."""
        if self._compiled_artifact is not None:
            return self._compiled_artifact
        self._reset_applicability()
        proxy_inputs, provenance = self._compile_provenance()
        records = []
        discovery = []
        excluded_channels = []
        pairs = {}
        for proxy in sorted(self.proxies, key=lambda p: p.site_type):
            logging.getLogger(__name__).info("compiling pairs on %s", proxy.site_type)
            for reaction, sides in compile_candidates(self._generate(proxy)):
                oriented, coverage_site, excluded = self._candidate_channel(
                    proxy, reaction
                )
                if excluded is not None:
                    excluded_channels.append(excluded)
                    continue
                pair_key = (reaction.family, _template(reaction), proxy.frontier, sides)
                if pair_key not in pairs:
                    pair_records, initiating = self._linked_family_pair(
                        proxy, reaction, provenance
                    )
                    pairs[pair_key] = pair_records
                    records.extend(pair_records)
                else:
                    initiating = initiating_record(
                        pairs[pair_key], lambda: _graph_adjacencies(oriented.reactants)
                    )
                discovery.append(
                    discovery_entry(
                        proxy,
                        reaction,
                        coverage_site,
                        initiating.event_id if initiating else None,
                    )
                )
        return self._finish_artifact(
            proxy_inputs, provenance, records, discovery, excluded_channels
        )

    def _reset_applicability(self) -> None:
        """Start a compile's applicability ledger and generation caches empty."""
        self._applicability_refusals = []
        self._applicability_generation_cache = {}
        self._applicability_generation_stats = {}

    def _candidate_channel(self, proxy, reaction):
        """(the reaction oriented to ``proxy``, its coverage site, the excluded
        channel entry when the candidate is replaced rather than compiled)."""
        oriented, _ = _orient_to_proxy(proxy, reaction)
        coverage_site = proxy.metadata.get("coverage_site_type", proxy.site_type)
        if (
            _inventory_class(oriented) == "R1:J_ring"
            and coverage_site == "junction_radical+end_radical"
        ):
            return (
                oriented,
                coverage_site,
                {
                    "site_type": coverage_site,
                    "family": reaction.family,
                    "template": _template(reaction),
                    "reason": "bounded J_ring capture replaced by immutable R-009 archived para/ortho pairs",
                },
            )
        return oriented, coverage_site, None

    def _padding_repeat_unit(self) -> dict[str, Any] | None:
        """The repeat unit the padding extends by: the one the proxies carry
        (the declared polymer's own), ``None`` when no proxy carries one.
        Proxies of different repeat units are refused: one summary cannot
        name two."""
        units = {}
        for proxy in self.proxies:
            if proxy.repeat_unit is not None:
                record = proxy.repeat_unit.provenance()
                units[sha256_json(record)] = record
        if len(units) > 1:
            raise ValueError(
                "proxy padding names one repeat unit; the proxies carry "
                f"{sorted(record['name'] for record in units.values())}"
            )
        return next(iter(units.values()), None)

    def _compile_provenance(self) -> tuple[list[dict[str, Any]], dict[str, Any]]:
        """(the proxy fingerprints, the provenance every record carries)."""
        proxy_inputs = [
            _proxy_fingerprint(
                p, include_padding=self.proxy_padding_distance is not None
            )
            for p in sorted(self.proxies, key=lambda p: p.site_type)
        ]
        provenance = {
            "compiler_sha256": _LOADED_COMPILER_HASH,
            "compiler_sources_sha256": compiler_source_hash(),
            "family_list_sha256": sha256_json(self.families),
            "family_filter_sha256": sha256_json(self.family_candidates),
            "rmgpy_sha": self.rmgpy_sha or _git_sha(self.rmgpy_path),
            **self.database_provenance,
            "proxy_set_sha256": sha256_json(proxy_inputs),
            "kinetics_libraries": {
                "styrene_plpsec": {
                    "enabled": self.use_plpsec_library,
                    "entry": load_plpsec_entry(),
                    "entry_sha256": sha256_json(load_plpsec_entry()),
                    "precedence": "exact forward chemical rewrite replaces RMG family estimate; inverse remains k_forward/Kc",
                },
            },
            "rate_rule_preparation": {
                **self.rate_rule_preparation,
                "database_sha": self.database_provenance["rmg_database_sha"],
            },
            "applicability_policy_version": PERSISTENT_CARBENE_POLICY_VERSION,
            **({} if self.archived_junctions else {"archived_junctions": False}),
            **(
                {"proxy_source": self.proxy_source}
                if self.proxy_source is not None
                else {}
            ),
            **(
                {
                    "proxy_boundary_padding": {
                        "minimum_heavy_bond_distance": self.proxy_padding_distance,
                        "tolerance_max_abs_log10": (
                            self.proxy_padding_tolerance_log10
                        ),
                        "maximum_heavy_atoms": self.proxy_padding_max_heavy_atoms,
                        "repeat_unit": self._padding_repeat_unit(),
                        "enabled": True,
                        "selection_basis": (
                            "explicit caller configuration; no production k selected"
                        ),
                        "excluded_rate_sources": [
                            "styrene_plpsec",
                            "R-009 archived para/ortho junction records",
                        ],
                    }
                }
                if self.proxy_padding_distance is not None
                else {}
            ),
            **(
                {"barrier_e0_provider": self.barrier_e0_provider.provenance}
                if self.barrier_e0_provider is not None
                else {}
            ),
        }
        if "R_Recombination" in self.families and self.archived_junctions:
            provenance["archived_j_para_rate"] = copy.deepcopy(
                ARCHIVED_J_PARA_RATE_PROVENANCE
            )
        return proxy_inputs, provenance

    def _finish_artifact(
        self, proxy_inputs, provenance, records, discovery, excluded_channels
    ) -> dict[str, Any]:
        """The artifact of the compiled candidate pairs: the archived junction
        records, compaction, canonical order, certification and ceiling pairs.
        ``self._applicability_refusals`` holds the pairs' refusals in order."""
        records = list(records)
        records.extend(self._para_junction_records(provenance))
        records, event_id_replacements = _compact_event_records(records, provenance)
        records.sort(key=lambda record: record.event_id)
        records = [
            replace(record, canonical_index=index)
            for index, record in enumerate(records)
        ]
        ortho_records, ortho_id_replacements = _compact_event_records(
            self._ortho_junction_records(provenance), provenance
        )
        event_id_replacements.update(ortho_id_replacements)
        discovery = _replace_event_ids(discovery, event_id_replacements)
        self._applicability_refusals = _replace_event_ids(
            self._applicability_refusals, event_id_replacements
        )
        ortho_records.sort(key=lambda record: record.event_id)
        first_ortho_index = len(records)
        records.extend(
            replace(record, canonical_index=first_ortho_index + index)
            for index, record in enumerate(ortho_records)
        )
        rate_certificates = None
        if getattr(self, "certify_rates", False):
            from rmgpy.kmc.certificates import (
                Certifier,
                certification_declaration as _certification_declaration,
                certify_records,
            )

            # certification required: a record of the required population whose
            # certification failed is published refused (with its partner); the
            # renamed records take their canonical places again
            families = getattr(self.kinetics_database, "families", {})
            records, rate_certificates, certification_ids = certify_records(
                records, families, Certifier(families, thermo=self.thermo_assignment),
                required=True,
            )
            if certification_ids:

                def is_ortho(record):
                    operations = record.junction_ops or []
                    return bool(operations) and str(
                        operations[0].get("junction_kind", "")
                    ).startswith("J_ortho")

                legacy = sorted(
                    (r for r in records if not is_ortho(r)), key=lambda r: r.event_id
                )
                ortho = sorted(
                    (r for r in records if is_ortho(r)), key=lambda r: r.event_id
                )
                records = [
                    replace(record, canonical_index=index)
                    for index, record in enumerate(legacy + ortho)
                ]
                discovery = _replace_event_ids(discovery, certification_ids)
                self._applicability_refusals = _replace_event_ids(
                    self._applicability_refusals, certification_ids
                )
        artifact = {
            "schema_version": SCHEMA_VERSION,
            "families": list(self.families),
            "excluded_families": self.excluded_families,
            "provenance": provenance,
            **(
                {"proxy_padding_summary": _proxy_padding_summary(records)}
                if self.proxy_padding_distance is not None
                else {}
            ),
            "inventory_arms": {
                "selected": None,
                "R0": "resonance-derived ring-site capture omitted",
                "R1": "full resonance with reversible J_ring",
            },
            "inputs": {
                "families": list(self.families),
                "family_filter": {
                    "candidates": list(self.family_candidates),
                    "excluded_loaded_family_reason": self.family_filter_reason,
                },
                "proxies": proxy_inputs,
                "temperature_grid": list(self.temperature_grid),
                "span_radius": self.span_radius,
                **(
                    {"barrier_e0_provider": self.barrier_e0_provider.provenance}
                    if self.barrier_e0_provider is not None
                    else {}
                ),
            },
            "records": [record.to_dict() for record in records],
            "discovery": discovery,
            "excluded_channels": excluded_channels,
            "applicability_refusals": copy.deepcopy(self._applicability_refusals),
            "irreversible_pairs": [
                {
                    "event_id": r.event_id,
                    "family": r.family,
                    "reactant_graphs_sha256": sha256_json(r.reactant_graphs),
                    "product_graphs_sha256": sha256_json(r.product_graphs),
                    "reason": r.status_reason,
                }
                for r in records
                if r.status == "irreversible"
            ],
            "short_molecule_catalogue": short_ps_molecule_catalogue(self.span_radius),
            "ps_ceiling_temperature_K": None,
            **(
                {
                    "rate_certificates": rate_certificates,
                    "rate_certification": _certification_declaration(),
                }
                if rate_certificates is not None
                else {}
            ),
        }
        by_id = {record.event_id: record for record in records}
        pair_fields = {
            "benzylic_end_radical": "ps_ceiling_pairs",
            "end_radical": "ps_primary_end_ceiling_pairs",
        }
        from rmgpy.molecule.molecule import Molecule

        end_contexts = {label: [] for label in pair_fields}
        for proxy in self.proxies:
            label = proxy.metadata.get("coverage_site_type", proxy.site_type)
            units = proxy.metadata.get("proxy_units")
            if label not in end_contexts or units is None:
                continue
            products = _graph_adjacencies(proxy.reactants)
            reactants = (
                _graph_adjacencies(
                    [
                        Molecule(smiles=benzylic_ps_end_smiles(units - 1)),
                        Molecule(smiles="C=Cc1ccccc1"),
                    ]
                )
                if label == "benzylic_end_radical"
                else None
            )
            end_contexts[label].append(
                (units, products, reactants, _graph_list_key(products))
            )
        for end_label, field in pair_fields.items():
            pairs = []
            for prop in records:
                if (
                    prop.family != "R_Addition_MultipleBond"
                    or prop.arity != 2
                    or not prop.k_table
                    or prop.status != "enabled"
                ):
                    continue
                if "C=Cc1ccccc1" not in _graph_list_key(prop.reactant_graphs):
                    continue
                product_key = _graph_list_key(prop.product_graphs)
                product_units = next(
                    (
                        units
                        for units, products, reactants, key in end_contexts[end_label]
                        if product_key == key
                        and _graph_lists_isomorphic(prop.product_graphs, products)
                        and (
                            reactants is None
                            or _graph_lists_isomorphic(prop.reactant_graphs, reactants)
                        )
                    ),
                    None,
                )
                if product_units is None:
                    continue
                dep = by_id.get(prop.reverse_of)
                if (
                    dep is None
                    or dep.reverse_of != prop.event_id
                    or dep.arity != 1
                    or not dep.k_table
                    or dep.status != "enabled"
                    or not _graph_lists_isomorphic(
                        prop.reactant_graphs, dep.product_graphs
                    )
                    or not _graph_lists_isomorphic(
                        prop.product_graphs, dep.reactant_graphs
                    )
                ):
                    continue
                temperature = ceiling_temperature(
                    prop.to_dict(),
                    dep.to_dict(),
                    self.ceiling_monomer_concentration_mol_m3,
                )
                if temperature is None and end_label == "end_radical":
                    continue
                pairs.append(
                    {
                        "propagation_event_id": prop.event_id,
                        "depropagation_event_id": dep.event_id,
                        "monomer_concentration_mol_m3": self.ceiling_monomer_concentration_mol_m3,
                        "temperature_K": temperature,
                        **(
                            {
                                "reactant_repeat_units": product_units - 1,
                                "product_repeat_units": product_units,
                            }
                            if end_label == "benzylic_end_radical"
                            else {}
                        ),
                    }
                )
            pairs.sort(
                key=(
                    (
                        lambda pair: (
                            pair["product_repeat_units"],
                            pair["propagation_event_id"],
                        )
                    )
                    if end_label == "benzylic_end_radical"
                    else (
                        lambda pair: (
                            pair["temperature_K"],
                            pair["propagation_event_id"],
                        )
                    )
                )
            )
            artifact[field] = pairs
        # Explicit chemical anchor: n=2→3 benzylic growth, never the minimum
        # ceiling across chain lengths or unrelated primary-end channels.
        anchor = next(
            (
                pair
                for pair in artifact["ps_ceiling_pairs"]
                if pair["product_repeat_units"] == PS_PROXY_UNITS
            ),
            None,
        )
        artifact["ps_ceiling_anchor_event_id"] = (
            anchor["propagation_event_id"] if anchor else None
        )
        artifact["ps_ceiling_temperature_K"] = (
            anchor["temperature_K"] if anchor else None
        )
        validate_artifact(
            artifact,
            families=(
                getattr(self.kinetics_database, "families", {})
                if rate_certificates is not None
                else None
            ),
            thermo=self.thermo_assignment,
        )
        self._compiled_artifact = artifact
        return artifact

    def _write_artifact_file(self, directory: str | Path) -> tuple[Path, str]:
        """Stream the retained publication artifact without copying it."""
        artifact = self._compile_artifact()
        output = Path(directory)
        output.mkdir(parents=True, exist_ok=True)
        descriptor, temporary_name = tempfile.mkstemp(
            prefix=".kmc-artifact-", suffix=".json.tmp", dir=output
        )
        temporary = Path(temporary_name)
        try:
            with os.fdopen(descriptor, "wb") as stream:
                artifact_id = _write_canonical_json(artifact, stream)
            target = output / f"{artifact_id}.json"
            os.replace(temporary, target)
        finally:
            temporary.unlink(missing_ok=True)
        return target, artifact_id

    def write_artifact(self, directory: str | Path) -> tuple[Path, dict[str, Any]]:
        target, _ = self._write_artifact_file(directory)
        return target, self.compile()
