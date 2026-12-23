# ABOUTME: End-to-end load of tests/fixtures/prizmo/features.dat, a PRIZMO network using
# ABOUTME: every PRIZMO feature JAFF reads: species, types, symbols, warnings, rates

import collections
import logging
import math

import pytest

from jaff import Network
from jaff.errors import ParserError
from tests._paths import FIXTURES_DIR

FEATURES = str(FIXTURES_DIR / "prizmo" / "features.dat")


def _load(**kwargs):
    return Network(FEATURES, funcfile=False, **kwargs)


def _value(net, verbatim, tgas):
    rea = next(r for r in net.reactions if r.verbatim == verbatim)

    return float(rea.rate.coefficient.subs(net.symbols.tgas, tgas))


def test_species_end_with_the_dummy_species():
    assert list(_load().species.names()) == [
        "H", "H2", "H+", "e-", "He+", "He", "H2_DUST", "CO", "O",
    ]  # fmt: skip


def test_reaction_types():
    types = collections.Counter(r.type for r in _load().reactions)

    assert types == {
        "unknown": 6,
        "photo": 3,
        "cosmic_ray": 1,
        "freeze": 1,
        "desorption_thermal": 1,
    }


def test_only_runtime_parameters_are_left_free():
    net = _load()
    free = set().union(*(r.rate.coefficient.free_symbols for r in net.reactions))

    assert {s.name for s in free} == {"tgas", "crate", "d2g", "av"}


def test_continued_line_and_shortcuts():
    tgas = 1000.0
    expected = 3.7e-14 * math.exp(-35.0 * 300.0 / tgas)

    assert _value(_load(), "H2 + He+ -> He + H + H+", tgas) == pytest.approx(expected)


def test_prototype_reactions_keep_their_limits():
    rea = next(r for r in _load().reactions if r.verbatim == "H + He+ -> He + H+")

    assert [s.tmax for s in rea.rate_segments] == [pytest.approx(1000.0)]


def test_duplicates_add_up_with_sum():
    net = _load(reactions={"duplicate_policy": "sum"})

    value = _value(net, "He+ + e- -> He", 100.0)
    assert value == pytest.approx(1.2e-11 / math.sqrt(100.0))


def test_unsupported_parts_are_warned_about_once_each(caplog):
    logging.disable(logging.NOTSET)  # conftest globally disables logging
    try:
        with caplog.at_level(logging.WARNING, logger="JAFF"):
            _load()
    finally:
        logging.disable(logging.CRITICAL)

    messages = [r.message for r in caplog.records]
    for part in ("FUNCTION{}", "COOLING{}", "PROTOTYPE", "dust reactions"):
        assert sum(part in m for m in messages) == 1, part


def test_strict_rejects_the_unsupported_blocks():
    with pytest.raises(ParserError, match=r"FUNCTION\{\}"):
        _load(strict=True)
