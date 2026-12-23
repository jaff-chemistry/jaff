# ABOUTME: PRIZMO's built-in temperature shortcuts (prizmo_rates.f90 compute_rates): each
# ABOUTME: one means what PRIZMO defines; names PRIZMO does not define (t32) are not built in

import math

import pytest

EV_PER_K = 8.617343e-5

#: PRIZMO's shortcut -> its definition as a function of the gas temperature.
SHORTCUTS = {
    "te": lambda t: t * EV_PER_K,
    "lnte": lambda t: math.log(t * EV_PER_K),
    "invte": lambda t: 1.0 / (t * EV_PER_K),
    "invsqrTe": lambda t: 1.0 / math.sqrt(t * EV_PER_K),
    "Tgas32": lambda t: t / 300.0,
    "Tgas14": lambda t: t / 1e4,
    "invTgas32": lambda t: 300.0 / t,
    "log_tgas": lambda t: math.log10(t),
    "invTgas": lambda t: 1.0 / t,
    "sqrTgas32": lambda t: math.sqrt(t / 300.0),
    "sqrTgas": lambda t: math.sqrt(t),
    "invsqrTgas32": lambda t: 1.0 / math.sqrt(t / 300.0),
    "invsqrTgas": lambda t: 1.0 / math.sqrt(t),
    "Tgas32_m06": lambda t: (t / 300.0) ** -0.6,
    "Tgas32_m05": lambda t: (t / 300.0) ** -0.5,
    "Tgas32_m04": lambda t: (t / 300.0) ** -0.4,
    "Tgas32_m03": lambda t: (t / 300.0) ** -0.3,
    "invTgas14_065": lambda t: 1.0 / (t / 1e4) ** 0.65,
}


def _coefficient(make_network, rate, tgas):
    net = make_network([f"H + H -> H2 [] {rate}", "H2 -> H + H [] 1e-17"], funcfile=False)
    expr = net.reactions[0].rate.coefficient

    return expr, float(expr.subs(net.symbols.tgas, tgas))


@pytest.mark.parametrize("name", SHORTCUTS)
@pytest.mark.parametrize("tgas", [50.0, 2.0e4])
def test_shortcut_means_what_prizmo_defines(make_network, name, tgas):
    _, value = _coefficient(make_network, f"1e-10 * {name}", tgas)

    assert value == pytest.approx(1e-10 * SHORTCUTS[name](tgas))


@pytest.mark.parametrize("name", ["t32", "invt32"])
def test_names_prizmo_does_not_define_are_not_built_in(make_network, name):
    net = make_network([f"H + H -> H2 [] 1e-10 * {name}"], funcfile=False)

    assert name in {s.name for s in net.reactions[0].rate.coefficient.free_symbols}


def test_a_variable_overrides_a_shortcut(make_network):
    net = make_network(
        ["VARIABLES{", "    tgas32 = 2d0", "}", "H + H -> H2 [] 1e-10 * Tgas32"],
        funcfile=False,
    )

    assert float(net.reactions[0].rate.coefficient) == pytest.approx(2e-10)
