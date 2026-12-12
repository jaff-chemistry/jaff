# ABOUTME: glassgold_langer_1974 rate coefficient of H cosmic-ray ionization (H._CR__H+.e-):
# ABOUTME: matches GOW's chemRateCoeff0 and scales the primary rate by secondary ionizations

import shutil

import pytest

from jaff import Network
from tests._paths import REPO_ROOT

GOW = REPO_ROOT / "networks" / "GOW"
H_CR = "H._CR__H+.e-"
PLUGIN = {"rate_coefficient": {"type": "glassgold_langer_1974"}}


def _without_chem_rate_coeff0(tmp_path):
    """A copy of GOW whose .jfunc lacks chemRateCoeff0, so the plugin is used."""
    folder = tmp_path / "GOW"
    shutil.copytree(GOW, folder)
    jfunc = folder / "GOW.jfunc"
    text = jfunc.read_text(encoding="utf-8")
    start = text.index("@function chemRateCoeff0(")
    end = text.index("@function", start + 1)
    jfunc.write_text(text[:start] + text[end:], encoding="utf-8")

    return folder / "GOW.jet"


@pytest.fixture(scope="module")
def reference():
    """GOW's own chemRateCoeff0 (the .jfunc function)."""
    return Network("GOW").reactions[H_CR].rate.coefficient


@pytest.fixture(scope="module")
def plugin_network(tmp_path_factory):
    path = _without_chem_rate_coeff0(tmp_path_factory.mktemp("gow"))

    return Network(str(path), reactions={"reaction": {H_CR: PLUGIN}})


def test_is_gow_chem_rate_coeff0_exactly(plugin_network, reference):
    # The same expression tree, not only the same values: generated code is identical
    assert plugin_network.reactions[H_CR].rate.coefficient == reference


@pytest.mark.parametrize(
    ("n_h", "n_h2", "factor"),
    [(1.0, 0.0, 1.5), (0.0, 0.5, 0.5 * 2.3), (0.5, 0.25, 0.5 * 1.5 + 0.25 * 2.3)],
)
def test_scales_the_primary_rate_by_secondary_ionizations(
    make_network, n_h, n_h2, factor
):
    # 1.5 x_H + 2.3 x_H2, abundances per H nucleus (x_H2 = 0.5 in pure H2)
    net = make_network(
        ["H + CR -> H+ + e- [] 0.0", "H + H -> H2 [] 0.0"],
        funcfile=False,
        reactions={"reaction": {H_CR: PLUGIN}},
    )
    k = net.reactions[H_CR].rate.coefficient
    densities = {"H": n_h, "H2": n_h2}
    values = {net.symbols.crate: 1e-16}
    values |= {
        net.symbols.ndens[sp.index]: densities.get(sp.name, 0.0) for sp in net.species
    }

    assert float(k.subs(values)) == pytest.approx(factor * 1e-16, rel=1e-12, abs=0)
