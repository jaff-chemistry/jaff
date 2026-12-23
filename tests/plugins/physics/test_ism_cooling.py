# ABOUTME: Tests of the ism_cooling plugin: reference values of an independent evaluation, the CMB
# ABOUTME: floor, the molecule-free limit, and its selection by a network

from types import SimpleNamespace

import pytest
from sympy import Float, Symbol

from jaff import Network
from jaff.physics.thermodynamics.heating_cooling_rate import heating_cooling_rate_function

INPUTS = {
    "G0": 1.7,
    "cmb_temperature": 2.725,
    "cr_ionization_rate_HI": 1.78e-18,
    "ism_metallicity": 1.0,
    "molecular_temperature": 3000.0,
    "recombination_temperature_dependent": 1.0,
    "shielding_length_max": 3.086e20,
}


def rate(n_h: float, n_hp: float, tgas: float, molecules: bool, **inputs) -> float:
    """The plugin's rate at numbers; every switch is 1 and the CO table 0."""
    plugin = heating_cooling_rate_function("ism_cooling")
    species = {name: SimpleNamespace(index=i) for i, name in enumerate(("H", "H+", "e-"))}
    symbols = SimpleNamespace(
        ndens=[Float(n_h), Float(n_hp), Float(n_hp)], tgas=Float(tgas)
    )
    params = plugin.config_model()(molecules=molecules)
    expr = plugin.heating_cooling_rate(
        SimpleNamespace(species=species, symbols=symbols), params
    )
    expr = expr.replace(
        lambda e: getattr(e, "name", "") == "co_cooling_interp", lambda *a: Float(0)
    )
    rho = 2.34e-24 * (n_h + n_hp)
    values = {**INPUTS, "rho_gas": rho, **inputs}

    return float(expr.subs({s: values.get(str(s), 1.0) for s in expr.free_symbols}))


@pytest.mark.parametrize(
    ("state", "molecules", "expected"),
    [
        ((90.0, 10.0, 8000.0), False, -9.8434888019538528e-22),
        ((1e3, 1e-2, 30.0), False, -4.5582051190177001e-23),
        ((90.0, 10.0, 8000.0), True, -1.4257311824909721e-21),
        ((1e3, 1e-2, 30.0), True, 3.7205136093907397e-23),
    ],
)
def test_reference_values(state, molecules, expected):
    """Reference: the ISM networks of Quokka (quokka-astro/quokka#2507), run in C++."""
    assert rate(*state, molecules) == pytest.approx(expected, rel=1e-9)


def test_no_cooling_at_the_cmb_temperature():
    names = ("pe_heating", "cr_heating", "recombination_cooling", "ion_ff_cooling")
    off = {f"{name}_switch": 0.0 for name in names}

    assert rate(1e3, 1e-2, 20.0, False, cmb_temperature=20.0, **off) == pytest.approx(
        0.0, abs=1e-35
    )
    assert rate(1e3, 1e-2, 20.0, False, cmb_temperature=0.0, **off) < 0.0


def test_a_strong_fuv_field_leaves_no_molecules():
    atomic, molecular = (rate(10.0, 1.0, 100.0, m, G0=1e4) for m in (False, True))

    assert molecular == pytest.approx(atomic, rel=1e-12)


@pytest.mark.parametrize("molecules", [False, True])
def test_selected_by_a_network(tmp_path, molecules):
    network = tmp_path / "net.jet"
    network.write_text("H+ + E -> H [] 2.6e-13\n", encoding="utf-8")
    entry = {"type": "ism_cooling", "molecules": molecules}
    net = Network(network, thermodynamics={"heating_cooling_rate": [entry]})

    assert net.symbols.interp_functions == ({"co_cooling_interp"} if molecules else set())
    assert Symbol("ism_metallicity") in net.symbols.variables
    assert (Symbol("rho_gas") in net.symbols.variables) == molecules
