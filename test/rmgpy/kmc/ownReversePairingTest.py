"""Each transition of an own-reverse family is rated with its own reverse.

Two transitions can join one species pair: 1-octyl -> 3-octyl by a 1,3 shift
(H C3 -> C1) and by a 1,6 shift (H C6 -> C1, C6 being C3 from the other end).
The compiler applies RMG's kept-direction rule to a transition and its
reverse.  That reverse must be the transition's own: the reverse whose donor,
H and acceptor are the forward's acceptor, H and donor, up to the symmetry of
the products.  The rate of the species pair is then the sum over its
transitions.

The cases compile small real reactants with the real compiler and database
(``RMG_DATABASE_PATH``).  Expected k(700 K) values are the kept-direction rule
applied to each transition and its own reverse; the single-transition
controls are pinned to the values the compiler gave before pairing by atoms.
"""

import functools
import os
from pathlib import Path

import pytest

DATABASE = Path(os.environ.get("RMG_DATABASE_PATH", "/nonexistent"))
SLOW = os.environ.get("RMG_KMC_SLOW") == "1"
needs_database = pytest.mark.skipif(
    not (DATABASE / "input/kinetics/families").is_dir(),
    reason="RMG_DATABASE_PATH is not a database checkout",
)
FAMILIES = ("H_Abstraction", "intra_H_migration")
RTOL = 0.01


@functools.lru_cache(maxsize=None)
def _database():
    """The two own-reverse families with training, and the thermo database."""
    from rmgpy.data.rmg import RMGDatabase

    database = RMGDatabase()
    database.load_kinetics(
        str(DATABASE / "input/kinetics"),
        reaction_libraries=[],
        seed_mechanisms=None,
        kinetics_families=list(FAMILIES),
        kinetics_depositories=["training"],
    )
    database.load_thermo(
        str(DATABASE / "input/thermo"),
        thermo_libraries=["primaryThermoLibrary"],
        depository=True,
    )
    return database


@functools.lru_cache(maxsize=None)
def _compiled(family, generated):
    """Records the compiler publishes for one family on the reactants
    ``generated`` (SMILES joined by '.')."""
    from rmgpy.kmc.compiler import EventSetCompiler, SiteProxy
    from rmgpy.species import Species

    database = _database()
    compiler = EventSetCompiler(
        database.kinetics,
        [SiteProxy("probe", [Species().from_smiles(s) for s in generated.split(".")])],
        [family],
        database_path=DATABASE,
        thermo_database=database.thermo,
        temperature_grid=[600.0, 700.0, 800.0],
        family_candidates=(family,),
        proxy_padding_distance=None,
        use_plpsec_library=False,
    )
    return tuple(compiler.compile()["records"])


def _species(items, graphs=False):
    """Resonance-complete species of SMILES, or of adjacency lists when ``graphs``."""
    from rmgpy.molecule.molecule import Molecule
    from rmgpy.species import Species

    out = []
    for item in items:
        molecule = Molecule().from_adjacency_list(item) if graphs else Molecule().from_smiles(item)
        species = Species(molecule=[molecule])
        species.generate_resonance_structures()
        out.append(species)
    return out


def _same_species(first, second):
    """Whether two species lists are one multiset by isomorphism."""
    rest = list(second)
    if len(first) != len(rest):
        return False
    for species in first:
        match = next((i for i, other in enumerate(rest) if species.is_isomorphic(other)), None)
        if match is None:
            return False
        rest.pop(match)
    return True


def _pair_records(records, reactants, products):
    """Enabled records that turn the species ``reactants`` into ``products``."""
    reactants, products = _species(reactants.split(".")), _species(products.split("."))
    return [
        record
        for record in records
        if record["status"] == "enabled"
        and _same_species(_species(record["reactant_graphs"], graphs=True), reactants)
        and _same_species(_species(record["product_graphs"], graphs=True), products)
    ]


def _k700(record):
    """The record's tabulated k at 700 K."""
    table = record["k_table"]
    return table["k"][table["T"].index(700.0)]


def _partner(records, record):
    """The record's reverse-pair partner."""
    return next(r for r in records if r["event_id"] == record["reverse_of"])


def _rate_template(records, record):
    """The template the family estimate of ``record``'s pair came from."""
    partner = _partner(records, record)
    owner = record if record["rate_source"]["kind"] == "RMG family estimate" else partner
    return owner["rate_source"]["template"]


def _transition(records, reactants, products, template):
    """The one enabled record of the species pair whose generated template is
    ``template``."""
    pair = _pair_records(records, reactants, products)
    found = [record for record in pair if record["template"] == template]
    assert len(found) == 1, [(r["orientation"], r["template"]) for r in pair]
    return found[0]


OCTYL = ("[CH2]CCCCCCC", "CC[CH]CCCCC")
R3H_OCTYL = "R3H_SS_Cs;C_rad_out_2H;Cs_H_out_H/(NonDeC/Cs)"
R6H_OCTYL = "R6H_SSSSS;C_rad_out_2H;Cs_H_out_H/(NonDeC/Cs)"


@needs_database
def test_octyl_one_six_shift_carries_its_own_reverse():
    """1-octyl -> 3-octyl at 700 K: the 1,6 shift is rated by an R6H
    template, not by the 1,3 shift's reverse, and the pair's total is the sum
    of both transitions, 9.234 + 9.515e5 s^-1."""
    records = _compiled("intra_H_migration", OCTYL[0])
    record = _transition(records, *OCTYL, R6H_OCTYL)
    assert record["orientation"] == "as_generated"
    assert _rate_template(records, record).startswith("R6H_SSSSS;")
    assert _k700(record) == pytest.approx(9.515e5, rel=RTOL)
    total = sum(_k700(r) for r in _pair_records(records, *OCTYL))
    assert total == pytest.approx(9.234 + 9.515e5, rel=RTOL)


@needs_database
def test_decyl_one_seven_shift_carries_its_own_reverse():
    """4-decyl -> 1-decyl (H C10 -> C4) at 700 K is the 1,7 shift with its own
    R7H reverse: 996 s^-1, not the 1.25e4 of the 1,4 shift's reverse."""
    records = _compiled("intra_H_migration", "[CH2]CCCCCCCCC")
    record = _transition(
        records, "CCC[CH]CCCCCC", "[CH2]CCCCCCCCC", "R7H;C_rad_out_2H;Cs_H_out_H/(NonDeC/Cs)"
    )
    assert record["orientation"] == "reversed"
    assert _rate_template(records, record).startswith("R7H;")
    assert _k700(record) == pytest.approx(995.634, rel=RTOL)


# name: (generated reactants, record reactants, record products, the record's
# generated template or None, the true transition's template, its k at 700 K)
PS_CASES = {
    "dimer_methyl": (
        "[CH2]C(CCc1ccccc1)c1ccccc1.CC(C[CH]c1ccccc1)c1ccccc1",
        "CC(CCc1ccccc1)c1ccccc1.[CH2]C(C[CH]c1ccccc1)c1ccccc1",
        "CC(C[CH]c1ccccc1)c1ccccc1.[CH2]C(CCc1ccccc1)c1ccccc1",
        "C/H3/Cs;C_rad/H2/Cs", "C/H3/Cs;C_rad/H2/Cs", 17.642,
    ),
    "dimer_aryl": (
        "CC(CCc1ccccc1)c1cc[c]cc1.CC(C[CH]c1ccccc1)c1ccccc1",
        "CC(CCc1ccccc1)c1ccccc1.CC(C[CH]c1ccccc1)c1cc[c]cc1",
        "CC(CCc1ccccc1)c1cc[c]cc1.CC(C[CH]c1ccccc1)c1ccccc1",
        "Cb_H;Cb_rad", "Cb_H;Cb_rad", 710.21,
    ),
    "025f099f8121": (
        "[CH2]C(CC(CCc1ccccc1)c1ccccc1)c1ccccc1.CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1",
        "CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1.[CH2]C(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1",
        "CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1.[CH2]C(CC(CCc1ccccc1)c1ccccc1)c1ccccc1",
        "C/H3/Cs;C_rad/H2/Cs", "C/H3/Cs;C_rad/H2/Cs", 17.642,
    ),
    "26b932c2bbc3": (
        "CC(CC(CCc1ccccc1)c1ccccc1)c1cc[c]cc1.CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1",
        "CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1.CC(CC(C[CH]c1ccccc1)c1ccccc1)c1cc[c]cc1",
        "CC(CC(CCc1ccccc1)c1ccccc1)c1cc[c]cc1.CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1",
        "Cb_H;Cb_rad", "Cb_H;Cb_rad", 710.21,
    ),
    "e38dac8c853e": (
        "[CH2]C(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1"
        ".CC(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1",
        "CC(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1"
        ".[CH2]C(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1",
        "[CH2]C(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1"
        ".CC(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1",
        "C/H3/Cs;C_rad/H2/Cs", "C/H3/Cs;C_rad/H2/Cs", 17.642,
    ),
    "a5f572c26585": (
        "CC(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1cc[c]cc1"
        ".CC(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1",
        "CC(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1"
        ".CC(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1cc[c]cc1",
        "CC(CC(CC(CC(CCc1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1cc[c]cc1"
        ".CC(CC(CC(CC(C[CH]c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1)c1ccccc1",
        "Cb_H;Cb_rad", "Cb_H;Cb_rad", 710.21,
    ),
}
PS_SLOW = {"e38dac8c853e", "a5f572c26585"}

PP_CASES = {
    "423ce1de93ec": (
        "[CH2]C(C)CC(C)CCC.C[CH]CC(C)CC(C)C",
        "CCCC(C)CC(C)C.[CH2]C(C)CC(C)C[CH]C",
        "C[CH]CC(C)CC(C)C.[CH2]C(C)CC(C)CCC",
        "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "4c2e2965cd44": (
        "[CH2]C(C)CC(C)CCC.CCCC(C)[CH]C(C)C",
        "CCCC(C)CC(C)C.[CH2]C(C)[CH]C(C)CCC",
        "CCCC(C)[CH]C(C)C.[CH2]C(C)CC(C)CCC",
        "C/H3/Cs;C_rad/H2/Cs", "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "2a48e5c8c4e7": (
        "[CH2]C(C)CC(C)CCC.CCC[C](C)CC(C)C",
        "CCCC(C)CC(C)C.[CH2]C(C)C[C](C)CCC",
        "CCC[C](C)CC(C)C.[CH2]C(C)CC(C)CCC",
        "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "cdc396576c49": (
        "C[CH]CC(C)CC(C)C.CCC[C](C)CC(C)C",
        "CCCC(C)CC(C)C.C[CH]C[C](C)CC(C)C",
        "CCC[C](C)CC(C)C.C[CH]CC(C)CC(C)C",
        "C/H2/NonDeC;C_rad/H/NonDeC", "C/H2/NonDeC;C_rad/H/NonDeC", 16.149,
    ),
    "1d2abb7cb13f": (
        "[CH2]C(C)CC(C)CC(C)CC(C)CCC.C[CH]CC(C)CC(C)CC(C)CC(C)C",
        "CCCC(C)CC(C)CC(C)CC(C)C.[CH2]C(C)CC(C)CC(C)CC(C)C[CH]C",
        "C[CH]CC(C)CC(C)CC(C)CC(C)C.[CH2]C(C)CC(C)CC(C)CC(C)CCC",
        "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "dc1d67b6db5f": (
        "[CH2]C(C)CC(C)CC(C)CC(C)CCC.CCCC(C)CC(C)[CH]C(C)CC(C)C",
        "CCCC(C)CC(C)CC(C)CC(C)C.[CH2]C(C)CC(C)[CH]C(C)CC(C)CCC",
        "CCCC(C)CC(C)[CH]C(C)CC(C)C.[CH2]C(C)CC(C)CC(C)CC(C)CCC",
        None, "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "2ede3b436e69": (
        "[CH2]C(C)CC(C)CC(C)CC(C)CCC.CCCC(C)C[C](C)CC(C)CC(C)C",
        "CCCC(C)CC(C)CC(C)CC(C)C.[CH2]C(C)CC(C)C[C](C)CC(C)CCC",
        "CCCC(C)C[C](C)CC(C)CC(C)C.[CH2]C(C)CC(C)CC(C)CC(C)CCC",
        None, "C/H3/Cs\\TwoNonDe;C_rad/H2/Cs", 35.284,
    ),
    "886a9ed9027b": (
        "C[CH]CC(C)CC(C)CC(C)CC(C)C.CCCC(C)C[C](C)CC(C)CC(C)C",
        "CCCC(C)CC(C)CC(C)CC(C)C.C[CH]CC(C)C[C](C)CC(C)CC(C)C",
        "CCCC(C)C[C](C)CC(C)CC(C)C.C[CH]CC(C)CC(C)CC(C)CC(C)C",
        None, "C/H2/NonDeC;C_rad/H/NonDeC", 16.149,
    ),
}


def _abstraction_case(case):
    """The record of the true transition, in the record direction, carries the
    true transition's template and k(700 K)."""
    generated, reactants, products, template, true_template, k700 = case
    records = _compiled("H_Abstraction", generated)
    if template is None:
        pair = _pair_records(records, reactants, products)
        found = [r for r in pair if _rate_template(records, r) == true_template]
        assert len(found) == 1, [
            (r["template"], _rate_template(records, r), _k700(r)) for r in pair
        ]
        record = found[0]
    else:
        record = _transition(records, reactants, products, template)
    assert _rate_template(records, record) == true_template
    assert _k700(record) == pytest.approx(k700, rel=RTOL)


def _slow_if(names):
    """Parameters over ``names``, gated by RMG_KMC_SLOW for the slow ones."""
    slow = [pytest.mark.slow, pytest.mark.skipif(not SLOW, reason="set RMG_KMC_SLOW=1")]
    return lambda cases: [
        pytest.param(name, marks=slow if name in names else []) for name in cases
    ]


@needs_database
@pytest.mark.parametrize("name", _slow_if(PS_SLOW)(PS_CASES))
def test_polystyrene_biradical_abstraction_carries_its_own_reverse(name):
    """An alkyl-PS donor and a same-backbone PS biradical join one product pair
    by two H sites; the end-methyl and para-aryl transitions keep their own
    reverse (17.6 and 710 s^-1 at 700 K, not the benzylic site's 1.60)."""
    _abstraction_case(PS_CASES[name])


@needs_database
@pytest.mark.parametrize("name", list(PP_CASES))
def test_polypropylene_biradical_abstraction_carries_its_own_reverse(name):
    """A PP oligomer and a same-backbone PP biradical: each H site's transition
    keeps its own reverse (35.3 s^-1 for end CH3 -> CH2., 16.1 s^-1 for
    CH2 -> CH. at 700 K)."""
    _abstraction_case(PP_CASES[name])


@needs_database
@pytest.mark.parametrize(
    "family, generated",
    [
        ("intra_H_migration", OCTYL[0]),
        ("intra_H_migration", "[CH2]CCCC"),
        ("H_Abstraction", "CC.[CH2]CC"),
        ("H_Abstraction", PP_CASES["423ce1de93ec"][0]),
    ],
)
def test_every_own_reverse_record_is_published(family, generated):
    """Every record of these compiles is enabled: choosing the reverse never
    refuses a reaction."""
    refused = [
        (r["template"], r.get("status_reason", "")[:160])
        for r in _compiled(family, generated)
        if r["status"] != "enabled"
    ]
    assert not refused, refused


@needs_database
def test_octyl_transition_with_its_own_reverse_is_unchanged():
    """The 1,3 shift of 1-octyl -> 3-octyl already carried its own reverse:
    its rate and template stay exactly what they were."""
    records = _compiled("intra_H_migration", OCTYL[0])
    record = _transition(records, *OCTYL, R3H_OCTYL)
    assert _rate_template(records, record) == R3H_OCTYL
    assert _k700(record) == 9.233551899115149


@needs_database
def test_single_transition_intra_h_pair_is_unchanged():
    """1-pentyl -> 3-pentyl has one transition: same template and rates as
    before, in both directions."""
    records = _compiled("intra_H_migration", "[CH2]CCCC")
    pair = _pair_records(records, "[CH2]CCCC", "CC[CH]CC")
    assert len(pair) == 1
    record = pair[0]
    assert _rate_template(records, record) == R3H_OCTYL
    assert _k700(record) == 9.233551899115149
    assert _k700(_partner(records, record)) == 1.6290135665173662


@needs_database
def test_single_transition_abstraction_pair_keeps_its_reverse_unchanged():
    """Ethane + 1-propyl -> ethyl + propane has one transition, whose reverse
    RMG keeps: same template and rates as before, in both directions."""
    records = _compiled("H_Abstraction", "CC.[CH2]CC")
    pair = _pair_records(records, "CC.[CH2]CC", "C[CH2].CCC")
    assert len(pair) == 1
    record = pair[0]
    partner = _partner(records, record)
    assert partner["rate_source"]["kind"] == "RMG family estimate"
    assert partner["rate_source"]["template"] == "C/H3/Cs\\H2\\Cs;C_rad/H2/Cs\\H3"
    assert _k700(record) == 16.832993679805128
    assert _k700(partner) == 16.495138480495115


def _pick_paths(family_label, generated, products):
    """The path of ``own_transition_reverse`` on each reaction RMG generates
    from the SMILES ``generated`` (joined by '.') to ``products``, keyed by
    its template, with the counts the picks left."""
    from rmgpy.kmc import compiler

    database = _database()
    family = database.kinetics.families[family_label]
    reactions = database.kinetics.generate_reactions_from_families(
        _species(generated.split(".")), only_families=[family_label]
    )
    products = _species(products.split("."))
    compiler.reset_own_reverse_picks()
    paths = {}
    for reaction in reactions:
        if not _same_species(reaction.products, products):
            continue
        before = compiler.own_reverse_pick_counts()
        compiler.own_transition_reverse(family, reaction)
        after = compiler.own_reverse_pick_counts()
        (key,) = [key for key in after if after[key] != before.get(key, 0)]
        paths[";".join(reaction.template)] = key[1]
    return paths, compiler.own_reverse_pick_counts()


def _unidentified_reaction(shared_ids):
    """1-butyl -> 2-butyl with an attached reverse, whose atom ids repeat
    (none assigned) or, with ``shared_ids`` False, differ between its sides."""
    from rmgpy.data.kinetics.family import TemplateReaction
    from rmgpy.species import Species

    reactant, product = Species().from_smiles("[CH2]CCC"), Species().from_smiles("C[CH]CC")
    if not shared_ids:
        reactant.molecule[0].assign_atom_ids()
        product.molecule[0].assign_atom_ids()
    reverse = TemplateReaction(reactants=[product], products=[reactant], template=["back"])
    return TemplateReaction(
        reactants=[reactant], products=[product], template=["R3H_SS", "C_rad_out_2H"],
        reverse=reverse,
    )


@pytest.mark.parametrize("shared_ids", [True, False], ids=["repeated", "unshared"])
def test_reaction_without_one_moved_hydrogen_is_counted_as_fallback(shared_ids):
    """A reaction whose atom ids do not identify one moved hydrogen keeps its
    attached reverse, and the pick is counted under ``no_single_moved_h``
    with the reaction named."""
    from types import SimpleNamespace

    from rmgpy.kmc import compiler

    compiler.reset_own_reverse_picks()
    reaction = _unidentified_reaction(shared_ids)
    attached = reaction.reverse
    family = SimpleNamespace(label="intra_H_migration")
    assert compiler.own_transition_reverse(family, reaction) is attached
    assert compiler.own_reverse_pick_counts() == {
        ("intra_H_migration", "no_single_moved_h"): 1
    }
    assert compiler.own_reverse_pick_cases() == [
        {
            "family": "intra_H_migration",
            "path": "no_single_moved_h",
            "reactants": "[CH2]CCC",
            "products": "C[CH]CC",
            "template": "R3H_SS;C_rad_out_2H",
            "count": 1,
        }
    ]


def test_own_reverse_pick_counts_reset():
    """The counts are a copy, and a reset empties the counts and the cases."""
    from types import SimpleNamespace

    from rmgpy.kmc import compiler

    compiler.reset_own_reverse_picks()
    family = SimpleNamespace(label="intra_H_migration")
    compiler.own_transition_reverse(family, _unidentified_reaction(True))
    counts = compiler.own_reverse_pick_counts()
    counts[("intra_H_migration", "swapped")] = 5
    assert compiler.own_reverse_pick_counts() == {
        ("intra_H_migration", "no_single_moved_h"): 1
    }
    compiler.reset_own_reverse_picks()
    assert compiler.own_reverse_pick_counts() == {}
    assert compiler.own_reverse_pick_cases() == []


def test_own_reverse_picks_are_logged_per_family_path_and_case():
    """The log writes one ``own-reverse-pick`` line per (family, path) and one
    per fallback or refused case, naming the reaction."""
    import logging
    from types import SimpleNamespace

    from rmgpy.kmc import compiler

    compiler.reset_own_reverse_picks()
    family = SimpleNamespace(label="intra_H_migration")
    compiler.own_transition_reverse(family, _unidentified_reaction(True))
    compiler.own_transition_reverse(family, _unidentified_reaction(False))
    lines = []
    handler = logging.Handler()
    handler.emit = lambda record: lines.append(record.getMessage())
    logger = logging.getLogger("rmgpy.kmc.compiler")
    level = logger.level
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    try:
        compiler.log_own_reverse_picks()
    finally:
        logger.removeHandler(handler)
        logger.setLevel(level)
    assert lines == [
        "own-reverse-pick intra_H_migration no_single_moved_h 2",
        "own-reverse-pick case intra_H_migration no_single_moved_h [CH2]CCC -> C[CH]CC "
        "template=R3H_SS;C_rad_out_2H calls=2",
    ]


def test_compile_logs_own_reverse_picks_at_its_end(monkeypatch):
    """``compile_artifact`` starts from empty counts and logs them at its end,
    also when the compile fails."""
    import logging
    from types import SimpleNamespace

    from rmgpy.kmc import compile as kmc_compile
    from rmgpy.kmc import compiler

    family = SimpleNamespace(label="H_Abstraction")
    compiler.own_transition_reverse(family, _unidentified_reaction(True))

    def failing_inputs(request):
        """One fallback pick, then a failure."""
        compiler.own_transition_reverse(family, _unidentified_reaction(True))
        raise RuntimeError("stop")

    monkeypatch.setattr(kmc_compile, "load_compile_inputs", failing_inputs)
    lines = []
    handler = logging.Handler()
    handler.emit = lambda record: lines.append(record.getMessage())
    logger = logging.getLogger("rmgpy.kmc.compiler")
    level = logger.level
    logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    try:
        with pytest.raises(RuntimeError, match="stop"):
            kmc_compile.compile_artifact(None)
    finally:
        logger.removeHandler(handler)
        logger.setLevel(level)
    assert lines[0] == "own-reverse-pick H_Abstraction no_single_moved_h 1"
    assert len(lines) == 2 and lines[1].startswith(
        "own-reverse-pick case H_Abstraction no_single_moved_h [CH2]CCC -> C[CH]CC"
    )


@needs_database
def test_octyl_picks_are_counted_by_path():
    """1-octyl -> 3-octyl: the 1,3 shift keeps its attached reverse and the
    1,6 shift swaps to its own; both are counted by path."""
    paths, counts = _pick_paths("intra_H_migration", OCTYL[0], OCTYL[1])
    assert paths == {R3H_OCTYL: "attached_own", R6H_OCTYL: "swapped"}
    assert counts == {
        ("intra_H_migration", "attached_own"): 1,
        ("intra_H_migration", "swapped"): 1,
    }


@needs_database
def test_single_transition_pick_is_counted():
    """1-pentyl -> 3-pentyl has one transition: its pick keeps the attached
    reverse and is counted as ``attached_own`` or ``single_candidate``."""
    paths, counts = _pick_paths("intra_H_migration", "[CH2]CCCC", "CC[CH]CC")
    assert list(paths) == [R3H_OCTYL]
    assert paths[R3H_OCTYL] in ("attached_own", "single_candidate")
    assert sum(counts.values()) == 1


def test_fallback_pick_without_smiles_names_the_formula():
    """A fallback reaction whose molecule has no SMILES still returns its
    attached reverse; its case names the molecule by formula."""
    from types import SimpleNamespace

    from rmgpy.kmc import compiler

    def no_smiles():
        """A SMILES writer that fails."""
        raise ValueError("no SMILES")

    molecule = SimpleNamespace(atoms=[], to_smiles=no_smiles, get_formula=lambda: "C4H9")
    attached = object()
    reaction = SimpleNamespace(
        reactants=[molecule], products=[molecule], template=["R3H_SS"], reverse=attached
    )
    compiler.reset_own_reverse_picks()
    family = SimpleNamespace(label="intra_H_migration")
    assert compiler.own_transition_reverse(family, reaction) is attached
    (case,) = compiler.own_reverse_pick_cases()
    assert (case["reactants"], case["products"]) == ("?C4H9", "?C4H9")
