# ABOUTME: PRIZMO end-of-line "!" comments: stripped from reaction rates and VARIABLES
# ABOUTME: expressions, as Fortran (where PRIZMO pastes both verbatim) ignores them

import pytest

from jaff.core.network import NetworkSymbols
from jaff.core.parsers.network._formats.prizmo.reaction import PrizmoReaction

LINE = "H2+ + E -> H + H [, 3.0e+02] 1.60e-08 * Tgas32_m04  ! Tgas32**(-0.43)"


def _parse(line: str) -> dict:
    return PrizmoReaction().parse(line, 1, {}, "net.dat")


def test_comment_is_stripped_from_the_rate():
    assert _parse(LINE)["rate"] == "1.60e-08 * Tgas32_m04"


def test_the_source_line_keeps_its_comment():
    assert _parse(LINE)["line"] == LINE


def test_comment_after_a_photo_rate_is_stripped():
    fields = _parse("H -> H+ + E [] PHOTO, 13.60 ! H photoionisation")

    assert fields["rate"] == "prizmo_photo(13.6, 1e+99)"


def test_commented_rate_evaluates(make_network):
    net = make_network("H + H -> H2 [] 1d-17 * Tgas ! on grains\n")

    rate = net.reactions[0].rate.coefficient
    assert float(rate.subs(NetworkSymbols.tgas, 100)) == pytest.approx(1e-15)


def test_comment_is_stripped_from_a_variable(make_network):
    net = make_network(
        [
            "VARIABLES{",
            "    myvar = 2d0 ! a custom factor",
            "}",
            "H + H -> H2 [] 1e-17 * myvar",
        ]
    )

    assert float(net.reactions[0].rate.coefficient) == pytest.approx(2e-17)
