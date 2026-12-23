# ABOUTME: PRIZMO dust lines (species with DUST) while grain physics is unsupported:
# ABOUTME: typed freeze / desorption_thermal with rate 0, warned about (an error if strict)

import logging

import pytest

from jaff.errors import ParserError

FREEZE = "CO -> CO_DUST         []"
EVAPORATE = "CO_DUST -> CO         []    1390."


def _rxn(net, verbatim):
    return next(r for r in net.reactions if r.verbatim == verbatim)


def test_freeze_out_is_typed_with_a_zero_rate(make_network):
    rxn = _rxn(make_network([FREEZE, EVAPORATE]), "CO -> CO_DUST")

    assert rxn.type == "freeze"
    assert float(rxn.rate.coefficient) == pytest.approx(0.0)


def test_evaporation_is_typed_with_a_zero_rate(make_network):
    rxn = _rxn(make_network([FREEZE, EVAPORATE]), "CO_DUST -> CO")

    assert rxn.type == "desorption_thermal"
    assert float(rxn.rate.coefficient) == pytest.approx(0.0)


def test_evaporation_keeps_its_binding_energy(make_network):
    rxn = _rxn(make_network([FREEZE, "CO_DUST -> CO [] 1.39d3"]), "CO_DUST -> CO")

    assert rxn._metadata["binding_energy"] == pytest.approx(1390.0)


def test_evaporation_needs_a_binding_energy(make_network):
    with pytest.raises(ParserError, match="binding energy"):
        make_network([FREEZE, "CO_DUST -> CO [] 1e3 * Tgas"])


def test_dust_on_both_sides_is_an_error(make_network):
    with pytest.raises(ParserError, match="dust reaction"):
        make_network(["CO_DUST + H_DUST -> HCO_DUST [] 1e-10"])


def test_an_empty_rate_is_an_error(make_network):
    with pytest.raises(ParserError, match="empty rate") as error:
        make_network(["H + H -> H2 [] 1e-17", "H + H -> H2 []"])

    assert "Line number: 2" in str(error.value)


def test_dust_reactions_are_warned_about(make_network, caplog):
    logging.disable(logging.NOTSET)  # conftest globally disables logging
    try:
        with caplog.at_level(logging.WARNING, logger="JAFF"):
            make_network([FREEZE, EVAPORATE])
    finally:
        logging.disable(logging.CRITICAL)

    warnings = [r.message for r in caplog.records if "grain physics" in r.message]
    assert len(warnings) == 1
    assert "CO -> CO_DUST" in warnings[0]
    assert "CO_DUST -> CO" in warnings[0]


def test_dust_reactions_are_an_error_when_strict(make_network):
    with pytest.raises(ParserError, match="grain physics"):
        make_network([FREEZE, EVAPORATE], strict=True)


def test_no_warning_without_dust_reactions(make_network, caplog):
    logging.disable(logging.NOTSET)
    try:
        with caplog.at_level(logging.WARNING, logger="JAFF"):
            make_network(["H + H -> H2 [] 1e-17", "H2 -> H + H [] 1e-17"])
    finally:
        logging.disable(logging.CRITICAL)

    assert not [r for r in caplog.records if "grain physics" in r.message]
