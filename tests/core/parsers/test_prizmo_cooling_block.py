# ABOUTME: PRIZMO COOLING{} blocks (custom Fortran cooling) are unsupported: skipped,
# ABOUTME: warned about by default (pointing to heatingCoolingRate / plugins), strict errors

import logging

import pytest

from jaff.core.parsers.network._engine import NetworkParser
from jaff.errors import ParserError

NETWORK = [
    "H + H -> H2 [] 1e-17",
    "COOLING{",
    "    cool = 1d-30 * x(idx_H)",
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

    return net, [r.message for r in caplog.records if "COOLING{}" in r.message]


def test_the_block_is_skipped(make_network, caplog):
    net, _ = _warnings(make_network, caplog, NETWORK)

    assert [r.verbatim for r in net.reactions] == ["H + H -> H2", "H2 -> H + H"]


def test_the_body_defines_nothing(tmp_path):
    path = tmp_path / "n.dat"
    path.write_text("\n".join(NETWORK) + "\n", encoding="utf-8")
    with NetworkParser(str(path)) as parser:
        _, globals_ = parser.get_parsed()

    assert "cool" not in globals_


def test_the_block_is_warned_about(make_network, caplog):
    _, warnings = _warnings(make_network, caplog, NETWORK)

    assert len(warnings) == 1
    assert "line 2" in warnings[0]
    assert "heatingCoolingRate" in warnings[0]
    assert "heating_cooling_rate" in warnings[0]


def test_the_block_is_an_error_when_strict(make_network):
    with pytest.raises(ParserError, match=r"COOLING\{\}"):
        make_network(NETWORK, strict=True)
