# ABOUTME: Per-reaction rate_coefficient plugins: selected by [...reaction."<s>"]
# ABOUTME: rate_coefficient; the .jfunc chemRateCoeff<N> wins, then the plugin, then the file

import logging

import pytest
from pydantic import ValidationError
from sympy import Float, Symbol

from jaff import Network
from jaff.codegen import Codegen
from jaff.core.reaction.config import ReactionsConfig
from jaff.errors import ParserError
from tests.helpers.rate_coefficient_plugins import install

KEY = "D.H__He"
tgas = Symbol("tgas")


@pytest.fixture(autouse=True)
def test_plugins(monkeypatch):
    """Only the test plugins are registered, for each test."""
    install(monkeypatch)


LINES = (
    "@format:idx, R, R, P, tmin, tmax, rate\n"
    "1, H, D, He, 10, 100, 1e-12\n"
    "2, H, D, He, 100, 1000, 2e-12\n"
    "3, H, H, H2, NONE, NONE, 3e-12\n"
)


def _network(tmp_path, table=None, key=KEY, jfunc=None):
    path = tmp_path / "net.dat"
    path.write_text(LINES, encoding="utf-8")
    if jfunc is not None:
        (tmp_path / "net.jfunc").write_text(jfunc, encoding="utf-8")
    reactions = {"reaction": {key: {"rate_coefficient": table}}} if table else {}

    return Network(str(path), reactions=reactions)


def _reaction(net, key=KEY):
    return net.reactions[key]


def test_plugin_replaces_the_rate_with_one_segment(tmp_path):
    reaction = _reaction(_network(tmp_path, {"type": "scaled_test", "factor": 1e-13}))

    assert reaction.rate.coefficient == Float(1e-13) * tgas
    assert len(reaction.rate_segments) == 1
    assert reaction.tmin is None
    assert reaction.tmax is None


def test_other_reactions_keep_their_rate(tmp_path):
    net = _network(tmp_path, {"type": "scaled_test", "factor": 1e-13})

    assert float(net.reactions["H.H__H2"].rate.coefficient) == pytest.approx(3e-12)


def test_rc_reference_in_the_plugin_rate_is_linked(tmp_path):
    reaction = _reaction(_network(tmp_path, {"type": "link_test"}))

    assert float(reaction.rate.coefficient) == pytest.approx(6e-12)


def test_shorthand_symbols_in_the_plugin_rate_are_standardized(tmp_path):
    net = _network(tmp_path, {"type": "shorthand_test"})
    coefficient = _reaction(net).rate.coefficient

    assert Symbol("n_H") not in coefficient.free_symbols
    assert coefficient == Float(1e-10) * net.symbols.standardize(Symbol("n_H"))


def test_a_plugin_bound_to_the_reaction_applies(tmp_path):
    reaction = _reaction(_network(tmp_path, {"type": "bound_test"}))

    assert reaction.rate.coefficient == Float(1e-10)


def test_the_jfunc_chemRateCoeff_wins_with_a_warning(tmp_path, caplog):
    jfunc = "@function chemRateCoeff2()\n    @return 4e-12\n"
    table = {"type": "scaled_test", "factor": 1e-13}
    with caplog.at_level(logging.WARNING, logger="jaff"):
        net = _network(tmp_path, table, key="H.H__H2", jfunc=jfunc)

    assert float(_reaction(net, "H.H__H2").rate.coefficient) == pytest.approx(4e-12)
    assert any("scaled_test" in record.getMessage() for record in caplog.records)


def test_model_resolver_returns_the_plugin_rate(tmp_path):
    net = _network(tmp_path, {"type": "scaled_test", "factor": 1e-13})

    assert _reaction(net).model("rate_coefficient") == Float(1e-13) * tgas


def test_model_resolver_returns_none_without_a_plugin(tmp_path):
    assert _reaction(_network(tmp_path)).model("rate_coefficient") is None


def test_codegen_prints_the_plugin_rate(tmp_path):
    net = _network(tmp_path, {"type": "scaled_test", "factor": 1e-13})
    rates = Codegen(net, lang="python").get_rates_str()

    assert "1.0e-13*tgas" in rates


def test_unknown_type_is_rejected(tmp_path):
    with pytest.raises((ParserError, ValidationError), match="missing_model"):
        _network(tmp_path, {"type": "missing_model"})


def test_a_missing_required_setting_is_rejected(tmp_path):
    with pytest.raises((ParserError, ValidationError), match="factor"):
        _network(tmp_path, {"type": "scaled_test"})


def test_a_plugin_bound_to_another_reaction_is_rejected():
    other = {"reaction": {"H.H__H2": {"rate_coefficient": {"type": "bound_test"}}}}

    with pytest.raises(ValidationError, match="bound_test"):
        ReactionsConfig.model_validate(other)


def test_rate_coefficient_is_per_reaction_only():
    with pytest.raises(ValidationError, match="rate_coefficient"):
        ReactionsConfig.model_validate({"rate_coefficient": {"type": "bound_test"}})


def test_type_is_required():
    entry = {"reaction": {KEY: {"rate_coefficient": {"factor": 1.0}}}}

    with pytest.raises(ValidationError, match="type is required"):
        ReactionsConfig.model_validate(entry)


def test_photo_reaction_with_a_plugin_rate_keeps_it(monkeypatch):
    net = Network(
        "h_photoionization",
        radiation={"bands": [1.0, 13.6, 100.0]},
        reactions={
            "reaction": {
                "H._PHOTON__H+.e-": {
                    "rate_coefficient": {"type": "scaled_test", "factor": 1e-13}
                }
            }
        },
    )
    reaction = net.reactions["H._PHOTON__H+.e-"]

    assert reaction.photo.custom_rad_rate
    assert reaction.rate.coefficient == Float(1e-13) * tgas
