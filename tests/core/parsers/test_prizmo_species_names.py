# ABOUTME: PRIZMO species-name normalisation, one species at a time: the electron
# ABOUTME: (E, e, e-) becomes e-, HE becomes He, and no other name is touched

import pytest

from jaff.core.parsers.network._formats.prizmo.reaction import PrizmoReaction


def _species(line):
    fields = PrizmoReaction().parse(line, 1, {}, "n.dat")

    return fields["reactants"], fields["products"]


@pytest.mark.parametrize("electron", ["E", "e", "e-"])
def test_every_electron_spelling_becomes_e_minus(electron):
    assert _species(f"H+ + {electron} -> H [] 1e-12") == (["H+", "e-"], ["H"])


@pytest.mark.parametrize("name", ["NE", "CE", "NE+"])
def test_a_name_ending_in_capital_e_is_not_an_electron(name):
    reactants, _ = _species(f"{name} + H -> H + H [] 1e-10")

    assert reactants == [name, "H"]


def test_he_becomes_helium():
    assert _species("HE+ + E -> HE [] 1e-12") == (["He+", "e-"], ["He"])


def test_dummy_species_are_normalised_the_same_way(make_network):
    net = make_network(["H + H -> H2 [] 1e-17", "H2 -> H + H [] 1e-17", "DUMMY{e, CO}"])

    assert list(net.species.names())[2:] == ["e-", "CO"]
