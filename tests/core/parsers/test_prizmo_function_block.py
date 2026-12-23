# ABOUTME: PRIZMO FUNCTION{} blocks (custom Fortran functions) are unsupported: detected,
# ABOUTME: warned about by default (pointing to .jfunc / plugins), an error when strict

import logging

import pytest

from jaff.errors import ParserError

NETWORK = [
    "H + H -> H2 [] 1e-17",
    "FUNCTION{",
    "function ftest(Tgas, x, pp) result(f)",
    "    implicit none",
    "    real*8,intent(in)::tgas, x(nspecies), pp",
    "    real*8::f",
    "    f = pp * exp(-1.223e4 / Tgas)",
    "end function ftest",
    "}",
    "H2 -> H + H [] 1e-17",
]


def _warnings(make_network, caplog, lines):
    logging.disable(logging.NOTSET)  # conftest globally disables logging
    try:
        with caplog.at_level(logging.WARNING, logger="JAFF"):
            net = make_network(lines)
    finally:
        logging.disable(logging.CRITICAL)

    return net, [r.message for r in caplog.records if "FUNCTION{}" in r.message]


def test_the_block_is_skipped(make_network, caplog):
    net, _ = _warnings(make_network, caplog, NETWORK)

    assert [r.verbatim for r in net.reactions] == ["H + H -> H2", "H2 -> H + H"]


def test_the_block_is_warned_about(make_network, caplog):
    _, warnings = _warnings(make_network, caplog, NETWORK)

    assert len(warnings) == 1
    assert "ftest" in warnings[0]
    assert "line 2" in warnings[0]
    assert ".jfunc" in warnings[0]


def test_the_block_is_an_error_when_strict(make_network):
    with pytest.raises(ParserError, match=r"FUNCTION\{\}"):
        make_network(NETWORK, strict=True)


def test_an_unclosed_block_is_an_error(make_network):
    with pytest.raises(ParserError, match="end of file"):
        make_network(NETWORK[:-2])
