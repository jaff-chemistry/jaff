# ABOUTME: hollenbach_mckee_1979 energy change of H2 formation on grains (H.H._GRAIN__H2):
# ABOUTME: matches GOW's deltaE14 and follows the network's own H2 photodissociation rate

import random
import shutil

import pytest
from sympy import Indexed, Symbol

from jaff import Network
from jaff.errors import ParserError
from tests._paths import REPO_ROOT

GOW = REPO_ROOT / "networks" / "GOW"
GRAIN_H2 = "H.H._GRAIN__H2"
PHOTO_H2 = "H2._PHOTON__H.H"
PLUGIN = {"thermodynamics": {"energy_change": {"type": "hollenbach_mckee_1979"}}}


def _without_deltae14(tmp_path):
    """A copy of GOW whose .jfunc lacks deltaE14, so the plugin is used."""
    folder = tmp_path / "GOW"
    shutil.copytree(GOW, folder)
    jfunc = folder / "GOW.jfunc"
    text = jfunc.read_text(encoding="utf-8")
    start = text.index("@function deltaE14(")
    end = text.index("@function", start + 1)
    jfunc.write_text(text[:start] + text[end:], encoding="utf-8")

    return folder / "GOW.jet"


def _values(*exprs):
    """Random positive values for every input of *exprs* (symbols and densities)."""
    rng = random.Random(7)
    inputs = set()
    for expr in exprs:
        inputs |= {s for s in expr.free_symbols if isinstance(s, Symbol)}
        inputs |= expr.atoms(Indexed)
    inputs -= {i.base.label for i in inputs if isinstance(i, Indexed)}

    values = {s: rng.uniform(0.1, 10.0) for s in inputs}
    for s in inputs:
        if str(s) == "tgas":
            values[s] = 150.0
        elif str(s) == "ncol_H2":
            values[s] = 1e18

    return values


@pytest.fixture(scope="module")
def reference():
    """GOW's own deltaE14 (the .jfunc function)."""
    return Network("GOW").reactions[GRAIN_H2].energy.per_event


@pytest.fixture(scope="module")
def plugin_network(tmp_path_factory):
    path = _without_deltae14(tmp_path_factory.mktemp("gow"))

    return Network(str(path), reactions={"reaction": {GRAIN_H2: PLUGIN}})


def test_matches_gow_deltae14(plugin_network, reference):
    energy = plugin_network.reactions[GRAIN_H2].energy.per_event
    values = _values(energy, reference)

    assert float(energy.xreplace(values)) == pytest.approx(
        float(reference.xreplace(values))
    )


def test_uses_the_networks_h2_photodissociation_rate(plugin_network):
    energy = plugin_network.reactions[GRAIN_H2].energy.per_event
    k_photo = plugin_network.reactions[PHOTO_H2].rate.coefficient

    assert energy.has(k_photo)
    assert not any(str(s).startswith("rc[") for s in energy.free_symbols)


def test_dense_cold_limit_is_4_4_ev(plugin_network):
    # f -> 1 when n_H_nuc >> n_cr: 0.2 + 4.2 eV deposited per formation
    energy = plugin_network.reactions[GRAIN_H2].energy.per_event
    values = _values(energy)
    for s in values:
        if isinstance(s, Indexed):
            values[s] = 1e12
        elif str(s) in ("chi", "av"):
            values[s] = 0.0 if str(s) == "chi" else 10.0

    assert float(energy.xreplace(values)) == pytest.approx(
        4.4 * 1.602176634e-12, rel=1e-6
    )


def test_unknown_critical_density_is_rejected(tmp_path):
    path = _without_deltae14(tmp_path)
    table = {
        "thermodynamics": {
            "energy_change": {"type": "hollenbach_mckee_1979", "critical_density": "x"}
        }
    }

    with pytest.raises(ParserError, match="critical_density"):
        Network(str(path), reactions={"reaction": {GRAIN_H2: table}})


def test_network_without_h2_photodissociation_is_rejected(make_network):
    with pytest.raises(ParserError, match=r"rc\[H2\._PHOTON__H\.H\].*not in the network"):
        make_network(
            ["H + H + _GRAIN -> H2 [] 1e-17"],
            funcfile=False,
            reactions={"reaction": {GRAIN_H2: PLUGIN}},
        )
