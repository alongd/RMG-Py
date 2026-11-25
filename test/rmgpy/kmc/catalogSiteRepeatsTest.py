"""The site-level repeat check of an emitted catalog on the toy PE catalog.

``catalog_site_repeats`` keys a transition by its sites, direction and products on
the declared probe states.  The toy catalog makes no transition twice.  A copy of a
template under a new key makes every transition of the original a second time, and
the check names the two templates with that count; the same copy deferring to its
original makes none twice.  One unimolecular and one bimolecular template are
copied, so both halves of the check are exercised.
"""

import pytest

import melt_engine_support as S
from catalog_site_repeats import repeated_transitions, transitions_by_template, twin
from meltRunTest import PE_LIVE, toy_payloads

from rmgpy.polymer_spec import LinearHomopolymerSpec

T = 700.0


def _spec():
    return LinearHomopolymerSpec.from_mapping(S.pe_mapping({10: 1}))


def _payloads():
    return toy_payloads([t for t in S.pe_templates() if t.name in PE_LIVE])


def _made_by(made, name):
    return sum(1 for names in made.values() if name in names)


def test_the_toy_catalog_makes_no_transition_twice():
    """Every transition of the toy catalog is made by one template, and the check
    sees unimolecular and bimolecular transitions both."""
    made, built = transitions_by_template(_payloads(), _spec(), T)
    assert built > 0
    assert {key[0] for key in made} == {"uni", "bi"}
    assert repeated_transitions(made) == {}


@pytest.mark.parametrize("name", ["homolysis", "h_abstraction"])
def test_a_copied_template_repeats_every_transition_unless_it_defers(name):
    """A copy under a new key repeats each transition of its original once, and the
    repeat names both templates; a deferring copy repeats nothing."""
    payloads = _payloads()
    base, _ = transitions_by_template(payloads, _spec(), T)
    (original,) = {n for names in base.values() for n in names if n.startswith(name[:12] + ":")}
    count = _made_by(base, original)
    assert count > 0
    copied, _ = transitions_by_template(twin(payloads, name, defers=False), _spec(), T)
    repeats = repeated_transitions(copied)
    assert list(repeats.values()) == [count]
    (pair,) = repeats
    assert original in pair and len(pair) == 2
    deferring, _ = transitions_by_template(twin(payloads, name, defers=True), _spec(), T)
    assert repeated_transitions(deferring) == {}
