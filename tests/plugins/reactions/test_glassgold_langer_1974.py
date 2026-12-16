# ABOUTME: glassgold_langer_1974 rate coefficients of H and H2 cosmic-ray ionization: match
# ABOUTME: GOW's chemRateCoeff0/1 and scale the primary rate by secondary ionizations

import shutil

import pytest

from jaff import Network
from tests._paths import REPO_ROOT

GOW = REPO_ROOT / "networks" / "GOW"
H_CR = "H._CR__H+.e-"
H2_CR = "H2._CR__H2+.e-"
PLUGIN = {"rate_coefficient": {"type": "glassgold_langer_1974"}}

#: Reaction -> (its GOW .jfunc function, H atoms ionized per molecule).
REACTIONS = {H_CR: ("chemRateCoeff0", 1), H2_CR: ("chemRateCoeff1", 2)}


def _without(tmp_path, function):
    """A copy of GOW whose .jfunc lacks *function*, so the plugin is used."""
    folder = tmp_path / "GOW"
    shutil.copytree(GOW, folder)
    jfunc = folder / "GOW.jfunc"
    text = jfunc.read_text(encoding="utf-8")
    start = text.index(f"@function {function}(")
    end = text.index("@function", start + 1)
    jfunc.write_text(text[:start] + text[end:], encoding="utf-8")

    return folder / "GOW.jet"


@pytest.fixture(scope="module")
def reference():
    """GOW's own network (the .jfunc functions)."""
    return Network("GOW")


@pytest.mark.parametrize("serialized", REACTIONS)
def test_is_gow_chem_rate_coeff_exactly(tmp_path, reference, serialized):
    # The same expression tree, not only the same values: generated code is identical
    path = _without(tmp_path, REACTIONS[serialized][0])
    net = Network(str(path), reactions={"reaction": {serialized: PLUGIN}})

    expected = reference.reactions[serialized].rate.coefficient
    assert net.reactions[serialized].rate.coefficient == expected


@pytest.mark.parametrize("serialized", REACTIONS)
@pytest.mark.parametrize(
    ("n_h", "n_h2", "factor"),
    [(1.0, 0.0, 1.5), (0.0, 0.5, 0.5 * 2.3), (0.5, 0.25, 0.5 * 1.5 + 0.25 * 2.3)],
)
def test_scales_the_primary_rate_by_secondary_ionizations(
    make_network, serialized, n_h, n_h2, factor
):
    # 1.5 x_H + 2.3 x_H2, abundances per H nucleus (x_H2 = 0.5 in pure H2); twice
    # that for H2, as the primary rate is per H
    net = make_network(
        ["H + CR -> H+ + e- [] 0.0", "H2 + CR -> H2+ + e- [] 0.0", "H + H -> H2 [] 0.0"],
        funcfile=False,
        reactions={"reaction": {serialized: PLUGIN}},
    )
    k = net.reactions[serialized].rate.coefficient
    densities = {"H": n_h, "H2": n_h2}
    values = {net.symbols.crate: 1e-16}
    values |= {
        net.symbols.ndens[sp.index]: densities.get(sp.name, 0.0) for sp in net.species
    }
    per_molecule = REACTIONS[serialized][1]

    assert float(k.subs(values)) == pytest.approx(
        per_molecule * factor * 1e-16, rel=1e-12, abs=0
    )
