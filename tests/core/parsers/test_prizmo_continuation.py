# ABOUTME: PRIZMO "&" line continuation: a reaction or VARIABLES line ending in "&" goes on
# ABOUTME: with the next line; comment lines inside it are kept as "!" comments

import pytest

from jaff.core.network import NetworkSymbols
from jaff.core.parsers.network._formats.prizmo.parser import PrizmoParser
from jaff.errors import ParserError


def _rate_at(net, tgas: float) -> float:
    return float(net.reactions[0].rate.coefficient.subs(NetworkSymbols.tgas, tgas))


@pytest.mark.parametrize(
    ("line", "body"),
    [
        ("1e-12 * &", "1e-12 * "),
        ("1e-12 * &  \n", "1e-12 * "),
        ("1e-12 * & ! the rest", "1e-12 * "),
    ],
)
def test_a_line_ending_in_ampersand_continues(line, body):
    assert PrizmoParser().continuation(line) == body


@pytest.mark.parametrize("line", ["1e-12 * Tgas", "# a comment &", "! a comment &"])
def test_other_lines_do_not_continue(line):
    assert PrizmoParser().continuation(line) is None


@pytest.mark.parametrize(
    ("line", "comment"),
    [("# grain", "! grain"), ("  #grain\n", "! grain"), ("! note", "! note")],
)
def test_comment_lines_become_end_of_line_comments(line, comment):
    assert PrizmoParser().comment(line) == comment


def test_a_reaction_is_not_a_comment_line():
    assert PrizmoParser().comment("H + H -> H2 [] 1e-17") is None


def test_a_rate_over_two_lines(make_network):
    net = make_network(["H + H -> H2 [] 1d-17 * &", "    Tgas"])

    assert _rate_at(net, 100) == pytest.approx(1e-15)


def test_a_rate_over_three_lines(make_network):
    net = make_network(["H + H -> H2 [] 1d-17 * &", "  Tgas * &", "  Tgas"])

    assert _rate_at(net, 10) == pytest.approx(1e-15)


def test_a_reaction_split_after_the_arrow(make_network):
    net = make_network(["H + H -> &", "    H2 [] 1e-17"])

    assert net.reactions[0].verbatim == "H + H -> H2"


def test_a_comment_line_inside_a_continuation(make_network):
    net = make_network(["H + H -> H2 [] 1d-17 * &", "# per gas temperature", "  Tgas"])

    assert _rate_at(net, 100) == pytest.approx(1e-15)


def test_a_continued_variable(make_network):
    net = make_network(
        ["VARIABLES{", "    myvar = 2d0 * &", "        3d0", "}", "H + H -> H2 [] myvar"]
    )

    assert float(net.reactions[0].rate.coefficient) == pytest.approx(6.0)


def test_a_reaction_split_before_the_arrow_is_an_error(make_network):
    with pytest.raises(ParserError, match="continuation"):
        make_network(["H + &", "    H -> H2 [] 1e-17"])
