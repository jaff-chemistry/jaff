# ABOUTME: PRIZMO PROTOTYPE[...]{ } blocks (a Fortran vectorisation hint) are ignored with
# ABOUTME: one warning: their reactions are parsed as written, temperature limits kept

import logging

import pytest

NETWORK = [
    "PROTOTYPE[VAR1_01 * Tgas32**(VAR2_01)]{",
    "  H + CH -> C + H2    [3.0e+02, 2.0e+03]  2.70e-11 * (Tgas/3e2)**(0.38)",
    "  He+ + C -> C+ + He  [, 3.0e+02]         6.30e-15 * (Tgas/3e2)**(0.75)",
    "}",
    "",
    "PROTOTYPE[VAR1_08]{",
    "  H+ + CH2 -> CH+ + H2  []  1.40e-09",
    "}",
]


#: No sinks or sources, so a strict network passes its other checks.
BALANCED = [
    "PROTOTYPE[VAR1_08]{",
    "  H + H -> H2  []  1e-17",
    "}",
    "H2 -> H + H [] 1e-17",
]


def _load(make_network, caplog, lines=NETWORK, **kwargs):
    logging.disable(logging.NOTSET)  # conftest globally disables logging
    try:
        with caplog.at_level(logging.WARNING, logger="JAFF"):
            net = make_network(lines, **kwargs)
    finally:
        logging.disable(logging.CRITICAL)

    return net, [r.message for r in caplog.records if "PROTOTYPE" in r.message]


def test_the_reactions_inside_are_parsed(make_network, caplog):
    net, _ = _load(make_network, caplog)

    assert [r.verbatim for r in net.reactions] == [
        "H + CH -> C + H2",
        "He+ + C -> C+ + He",
        "H+ + CH2 -> CH+ + H2",
    ]


def test_temperature_limits_inside_are_kept(make_network, caplog):
    net, _ = _load(make_network, caplog)

    segments = [(s.tmin, s.tmax) for r in net.reactions[:2] for s in r.rate_segments]
    assert segments == [
        (pytest.approx(300.0), pytest.approx(2000.0)),
        (None, pytest.approx(300.0)),
    ]


def test_one_warning_lists_every_block(make_network, caplog):
    _, warnings = _load(make_network, caplog)

    assert len(warnings) == 1
    assert "lines 1, 6" in warnings[0]
    assert "temperature limits" in warnings[0]


def test_strict_does_not_make_it_an_error(make_network, caplog):
    net, warnings = _load(make_network, caplog, BALANCED, strict=True)

    assert len(net.reactions) == 2
    assert len(warnings) == 1
