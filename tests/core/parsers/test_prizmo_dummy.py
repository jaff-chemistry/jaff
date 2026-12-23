# ABOUTME: PRIZMO DUMMY{...} lines add species no reaction uses: plain names, after the
# ABOUTME: reaction species, zero rate of change, densities usable by .jfunc functions

import pytest

from jaff.core.parsers.network._engine import NetworkParser
from jaff.errors import NetworkCheckError, ParserError

REACTIONS = ["H + H -> H2 [] 1e-17", "H2 -> H + H [] 1e-17"]


def test_species_are_added_after_the_reaction_species(make_network):
    net = make_network(["DUMMY{CO, O+}", *REACTIONS])

    assert list(net.species.names()) == ["H", "H2", "CO", "O+"]


def test_their_rate_of_change_is_zero(make_network):
    net = make_network([*REACTIONS, "DUMMY{CO}"])

    assert net.kinetics.odes()[2] == pytest.approx(0.0)


def test_several_lines_add_up(make_network):
    net = make_network([*REACTIONS, "DUMMY{CO}", "DUMMY{ O, C+ }"])

    assert list(net.species.names())[2:] == ["CO", "O", "C+"]


def test_species_already_in_a_reaction_are_not_repeated(make_network):
    net = make_network([*REACTIONS, "DUMMY{H2, CO, CO}"])

    assert list(net.species.names()) == ["H", "H2", "CO"]


def test_names_are_normalised_as_in_reactions(make_network):
    net = make_network([*REACTIONS, "DUMMY{E, HE+}"])

    assert list(net.species.names())[2:] == ["e-", "He+"]


def test_a_block_over_several_lines_is_an_error(make_network):
    with pytest.raises(ParserError, match="one line"):
        make_network([*REACTIONS, "DUMMY{CO,", "O}"])


def test_their_densities_can_be_used_in_functions(make_network, tmp_path):
    jfunc = tmp_path / "f.jfunc"
    jfunc.write_text(
        "@function heatingCoolingRate(n_CO)\n    @return -1e-30 * n_CO\n",
        encoding="utf-8",
    )
    net = make_network([*REACTIONS, "DUMMY{CO}"], funcfile=str(jfunc))

    assert "nden[2]" in str(net.thermodynamics.heating_cooling.total())


def test_strict_networks_report_them_as_sinks_and_sources(make_network):
    with pytest.raises(NetworkCheckError, match="CO"):
        make_network([*REACTIONS, "DUMMY{CO}"], strict=True)


def test_the_parser_declares_them(tmp_path):
    path = tmp_path / "n.dat"
    path.write_text("\n".join([*REACTIONS, "DUMMY{CO, O}"]) + "\n", encoding="utf-8")
    with NetworkParser(str(path)) as parser:
        assert parser.get_species() == ["CO", "O"]
