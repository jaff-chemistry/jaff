# ABOUTME: glassgold_2012_krumholz_2014 energy change of H2 cosmic-ray ionization
# ABOUTME: (H2._CR__H2+.e-): matches GOW's deltaE1; heat per primary, secondaries divided out

import shutil

import pytest

from jaff import Network
from jaff.errors import ParserError
from tests._paths import REPO_ROOT

GOW = REPO_ROOT / "networks" / "GOW"
H2_CR = "H2._CR__H2+.e-"
TYPE = "glassgold_2012_krumholz_2014"
EV = 1.602176634e-12


def _plugin(**settings):
    return {"thermodynamics": {"energy_change": {"type": TYPE, **settings}}}


def _without_deltae1(tmp_path):
    """A copy of GOW whose .jfunc lacks deltaE1, so the plugin is used."""
    folder = tmp_path / "GOW"
    shutil.copytree(GOW, folder)
    jfunc = folder / "GOW.jfunc"
    text = jfunc.read_text(encoding="utf-8")
    start = text.index("@function deltaE1(")
    end = text.index("@function", start + 1)
    jfunc.write_text(text[:start] + text[end:], encoding="utf-8")

    return folder / "GOW.jet"


@pytest.fixture(scope="module")
def reference():
    """GOW's own deltaE1 (the .jfunc function)."""
    return Network("GOW").reactions[H2_CR].energy.per_event


@pytest.fixture(scope="module")
def plugin_network(tmp_path_factory):
    path = _without_deltae1(tmp_path_factory.mktemp("gow"))

    return Network(str(path), reactions={"reaction": {H2_CR: _plugin()}})


def test_is_gow_deltae1_exactly(plugin_network, reference):
    # The same expression tree, not only the same values: generated code is identical
    assert plugin_network.reactions[H2_CR].energy.per_event == reference


def _energy_in_molecular_gas(make_network, log_n, **settings):
    """The energy per event (erg) in pure H2 gas of n_H_nuc = 10**log_n."""
    net = make_network(
        ["H2 + CR -> H2+ + e- [] 1e-17", "H + H -> H2 [] 0.0"],
        funcfile=False,
        reactions={"reaction": {H2_CR: _plugin(**settings)}},
    )
    energy = net.reactions[H2_CR].energy.per_event
    densities = {"H2": 10.0**log_n / 2}
    values = {
        net.symbols.ndens[sp.index]: densities.get(sp.name, 0.0) for sp in net.species
    }

    return float(energy.subs(values))


# Krumholz (2014)'s fit to Glassgold et al. (2012), eV per primary ionization
@pytest.mark.parametrize(
    ("log_n", "q_ev"),
    [(1.0, 10.0), (3.0, 11.5), (5.0, 13.0 + 4 / 3), (8.0, 17.0 + 1 / 3), (11.0, 18.0)],
)
def test_heat_per_primary_follows_the_fit(make_network, log_n, q_ev):
    # Pure H2: x_H2 = 0.5, so 2.3 x_H2 = 1.15 ionizations per primary divided out
    energy = _energy_in_molecular_gas(make_network, log_n)

    assert energy == pytest.approx(q_ev * EV / 1.15, rel=1e-12, abs=0)


def test_without_secondaries_is_the_heat_per_primary(make_network):
    energy = _energy_in_molecular_gas(make_network, 3.0, secondary_ionizations="none")

    assert energy == pytest.approx(11.5 * EV, rel=1e-12, abs=0)


def test_unknown_secondary_ionizations_is_rejected(make_network):
    with pytest.raises(ParserError, match="secondary_ionizations"):
        _energy_in_molecular_gas(make_network, 3.0, secondary_ionizations="x")
