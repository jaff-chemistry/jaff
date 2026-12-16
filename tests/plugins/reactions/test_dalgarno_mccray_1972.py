# ABOUTME: dalgarno_mccray_1972 energy change of H cosmic-ray ionization (H._CR__H+.e-):
# ABOUTME: matches GOW's deltaE0; heat per primary, rising with the ionization fraction

import shutil

import pytest

from jaff import Network
from jaff.errors import ParserError
from tests._paths import REPO_ROOT

GOW = REPO_ROOT / "networks" / "GOW"
H_CR = "H._CR__H+.e-"
TYPE = "dalgarno_mccray_1972"
EV = 1.602176634e-12


def _plugin(**settings):
    return {"thermodynamics": {"energy_change": {"type": TYPE, **settings}}}


def _without_deltae0(tmp_path):
    """A copy of GOW whose .jfunc lacks deltaE0, so the plugin is used."""
    folder = tmp_path / "GOW"
    shutil.copytree(GOW, folder)
    jfunc = folder / "GOW.jfunc"
    text = jfunc.read_text(encoding="utf-8")
    start = text.index("@function deltaE0(")
    end = text.index("@function", start + 1)
    jfunc.write_text(text[:start] + text[end:], encoding="utf-8")

    return folder / "GOW.jet"


def test_is_gow_deltae0_exactly(tmp_path):
    # The same expression tree, not only the same values: generated code is identical
    reference = Network("GOW").reactions[H_CR].energy.per_event
    path = _without_deltae0(tmp_path)
    net = Network(str(path), reactions={"reaction": {H_CR: _plugin()}})

    assert net.reactions[H_CR].energy.per_event == reference


def _energy_in_atomic_gas(make_network, x_e, **settings):
    """The energy per event (erg) in atomic H gas of ionization fraction *x_e*."""
    net = make_network(
        ["H + CR -> H+ + e- [] 1e-17", "H + H -> H2 [] 0.0"],
        funcfile=False,
        reactions={"reaction": {H_CR: _plugin(**settings)}},
    )
    energy = net.reactions[H_CR].energy.per_event
    densities = {"H": 1.0 - x_e, "H+": x_e, "e-": x_e}
    values = {
        net.symbols.ndens[sp.index]: densities.get(sp.name, 0.0) for sp in net.species
    }

    return float(energy.subs(values))


# 6.5 + 26.4 sqrt(x_e / (x_e + 0.07)) eV per primary ionization
@pytest.mark.parametrize(
    ("x_e", "q_ev"),
    [(0.0, 6.5), (0.07, 6.5 + 26.4 * 0.5**0.5), (0.5, 6.5 + 26.4 * (0.5 / 0.57) ** 0.5)],
)
def test_heat_per_primary_follows_the_fit(make_network, x_e, q_ev):
    # Atomic gas: x_H = 1 - x_e, so 1.5 x_H ionizations per primary divided out
    energy = _energy_in_atomic_gas(make_network, x_e)

    assert energy == pytest.approx(q_ev * EV / (1.5 * (1.0 - x_e)), rel=1e-12, abs=0)


def test_without_secondaries_is_the_heat_per_primary(make_network):
    energy = _energy_in_atomic_gas(make_network, 0.0, secondary_ionizations="none")

    assert energy == pytest.approx(6.5 * EV, rel=1e-12, abs=0)


def test_unknown_secondary_ionizations_is_rejected(make_network):
    with pytest.raises(ParserError, match="secondary_ionizations"):
        _energy_in_atomic_gas(make_network, 0.0, secondary_ionizations="x")
