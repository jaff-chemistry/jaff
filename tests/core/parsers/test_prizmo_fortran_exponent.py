# ABOUTME: PRIZMO rates written as Fortran: the d exponent marker (5.5d-29) and dexp(
# ABOUTME: are converted to Python syntax, as PRIZMO pastes the rate into Fortran verbatim

import pytest

from jaff.core.network import NetworkSymbols
from jaff.core.parsers.network._formats.prizmo.reaction import PrizmoReaction


def _rate(rate: str) -> str:
    return PrizmoReaction().parse(f"H + H -> H2 [] {rate}", 1, {}, "net.dat")["rate"]


@pytest.mark.parametrize(
    ("rate", "expected"),
    [
        ("5.5d-29 / Tgas", "5.5e-29 / Tgas"),
        ("5.5d-29 / Tgas / 8d0", "5.5e-29 / Tgas / 8e0"),
        ("1.0d+3", "1.0e+3"),
        ("1.0d0 * dexp(-1d2 / Tgas)", "1.0e0 * exp(-1e2 / Tgas)"),
    ],
)
def test_fortran_exponent_is_converted(rate, expected):
    assert _rate(rate) == expected


def test_identifiers_with_d_are_untouched():
    assert _rate("2.121e-17 * d2g / 1d-2") == "2.121e-17 * d2g / 1e-2"


def test_fortran_exponent_rate_evaluates(make_network):
    net = make_network("H + H + H -> H2 + H [] 5.5d-29 / Tgas\n")

    rate = net.reactions[0].rate.coefficient
    assert float(rate.subs(NetworkSymbols.tgas, 100)) == pytest.approx(5.5e-31)
