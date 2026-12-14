# ABOUTME: GET reaction_rate_coefficient / reaction_energy_change IN <reaction>: what the
# ABOUTME: reaction uses (network file, .jfunc or plugin), and aux_func on any prescription

from pathlib import Path

import pytest

from jaff.codegen.codegen import Codegen
from jaff.codegen.templating.commands import Get
from jaff.codegen.templating.context import RenderContext
from jaff.codegen.templating.errors import TemplateError
from jaff.codegen.templating.options import Options
from jaff.codegen.templating.resolve import Resolved, compile_replacements
from tests.helpers import (
    energy_change_plugins,
    prescription_helpers,
    rate_coefficient_plugins,
)

LINES = ["H + e- -> H+ + e- + e-  []  1e-10*tgas", "H+ + e- -> H  []  2.6e-13"]
H_ION = "H.e-__H+.e-.e-"


def _render(net, props, entity, line):
    ctx = RenderContext(net, Codegen(network=net, lang="python"), Path("t.py"))
    opts = Options()
    get = Get(props, entity)
    resolved = Resolved(opts, compile_replacements(opts))
    get.validate([], resolved, ctx)

    return get.render([line + "\n"], resolved, ctx).rstrip("\n")


@pytest.fixture(autouse=True)
def test_plugins(monkeypatch):
    """Only the test plugins and helpers are registered, for each test."""
    energy_change_plugins.install(monkeypatch)
    rate_coefficient_plugins.install(monkeypatch)
    prescription_helpers.install(monkeypatch)


def _code(net, expr):
    """*expr* as the Python printer writes it."""
    return Codegen(network=net, lang="python").lang.code(expr)


def _rate(net, name):
    return net.reactions[name].rate.coefficient


def _energy(net, name):
    return net.reactions[name].energy.per_event


def test_rate_coefficient_from_the_network_file(make_network):
    net = make_network(LINES, funcfile=False)
    out = _render(
        net, ("reaction_rate_coefficient",), H_ION, "$reaction_rate_coefficient$"
    )

    assert out == _code(net, _rate(net, H_ION))
    assert float(_rate(net, H_ION).subs(net.symbols.tgas, 2.0)) == pytest.approx(2e-10)


def test_rate_coefficient_by_verbatim_name(make_network):
    net = make_network(LINES, funcfile=False)
    out = _render(
        net, ("reaction_rate_coefficient",), "H+ + e- -> H", "$reaction_rate_coefficient$"
    )

    assert float(out) == pytest.approx(2.6e-13)


def test_rate_coefficient_from_a_plugin(make_network):
    table = {"rate_coefficient": {"type": "scaled_test", "factor": 3.0}}
    net = make_network(LINES, funcfile=False, reactions={"reaction": {H_ION: table}})
    out = _render(
        net, ("reaction_rate_coefficient",), H_ION, "$reaction_rate_coefficient$"
    )
    tgas = net.symbols.tgas

    assert out == _code(net, _rate(net, H_ION))
    assert float(_rate(net, H_ION).subs(tgas, 2.0)) == pytest.approx(6.0)


def test_energy_change_from_a_plugin(make_network):
    table = {
        "thermodynamics": {"energy_change": {"type": "constant_test", "value": -2e-12}}
    }
    net = make_network(LINES, funcfile=False, reactions={"reaction": {H_ION: table}})
    out = _render(net, ("reaction_energy_change",), H_ION, "$reaction_energy_change$")

    assert float(out) == pytest.approx(-2e-12, rel=1e-12, abs=0)


def test_energy_change_without_one_is_zero(make_network):
    net = make_network(LINES, funcfile=False)
    out = _render(net, ("reaction_energy_change",), H_ION, "$reaction_energy_change$")

    assert float(out) == pytest.approx(0.0)


def test_both_in_one_get(make_network):
    net = make_network(LINES, funcfile=False)
    line = "$reaction_rate_coefficient$ | $reaction_energy_change$"
    props = ("reaction_rate_coefficient", "reaction_energy_change")

    assert _render(net, props, H_ION, line) == (
        f"{_code(net, _rate(net, H_ION))} | {_code(net, _energy(net, H_ION))}"
    )


def test_unknown_reaction_is_rejected(make_network):
    net = make_network(LINES, funcfile=False)

    with pytest.raises(TemplateError, match="needs a reaction; H -> H2 is not one"):
        _render(net, ("reaction_energy_change",), "H -> H2", "$reaction_energy_change$")


def test_aux_func_reads_a_plugin_helper(make_network):
    net = make_network(LINES, funcfile=False)

    out = _render(net, ("aux_func",), "no_parameters", "$aux_func$")

    assert out == _code(net, net.prescriptions["no_parameters"].value())
    assert "tgas" in out
