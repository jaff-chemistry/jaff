# ABOUTME: Tests of cooling_jacobian = "numerical": the analytic Jacobian without the heatingCoolingRate
# ABOUTME: term, and the cooling, cooling_species and cooling_eos properties a template differentiates it with

import pytest
from jaff import Network
from jaff.codegen import Codegen
from jaff.codegen.templating import TemplateParser
from jaff.errors import ParserError

JET = """H -> H+ + E                   []         1e-10
H+ + E -> H                    []         2.6e-13*(tgas/1e4)**(-0.7)
"""

JFUNC = """@function deltaE1()
    @return -1.0e-12

@function heatingCoolingRate(tgas, n_H, n_e, n_Hj, crate)
    @return 3.0e-27 * crate * n_H - 7.0e-23 * sqrt(tgas) * n_e * n_Hj
"""


@pytest.fixture
def make_net(tmp_path):
    def _make(**kwargs):
        (tmp_path / "net.jet").write_text(JET)
        (tmp_path / "net.jet.jfunc").write_text(JFUNC)
        return Network(str(tmp_path / "net.jet"), **kwargs)

    return _make


def _energy_row(net) -> dict:
    """The energy row of the analytic Jacobian, column -> code."""
    jac = Codegen(network=net, lang="c++").get_indexed_jacobian(
        thermal="dedt", use_cse=False
    )
    nspec = net.species.count
    return {idx[1]: code for idx, code in jac["expressions"] if idx[0] == nspec}


def test_cooling_jacobian_defaults_to_analytic_and_rejects_other_values(make_net):
    assert make_net().cooling_jacobian == "analytic"
    assert make_net(cooling_jacobian="numerical").cooling_jacobian == "numerical"
    with pytest.raises(ParserError, match="cooling_jacobian"):
        make_net(cooling_jacobian="finite")


def test_numerical_cooling_leaves_the_term_out_of_the_analytic_jacobian(make_net):
    analytic = _energy_row(make_net())
    numerical = _energy_row(make_net(cooling_jacobian="numerical"))
    # the term's crate and sqrt(tgas) dependence is only in the analytic row
    assert any("crate" in code for code in analytic.values())
    assert not any("crate" in code or "sqrt" in code for code in numerical.values())
    # the reaction's energy term (deltaE1 times its rate, in tgas^-0.7) stays
    assert any(
        "std::pow(tgas, -0.69999999999999996)" in code for code in numerical.values()
    )


def test_numerical_cooling_needs_the_volumetric_energy_row(make_net):
    cg = Codegen(network=make_net(cooling_jacobian="numerical"), lang="c++")
    with pytest.raises(ValueError, match="volumetric"):
        cg.get_indexed_jacobian(thermal="dedt", energy="specific")
    with pytest.raises(ValueError, match="dedt"):
        cg.get_indexed_jacobian(thermal="dtdt")


def test_cooling_is_the_heating_cooling_rate(make_net):
    net = make_net(cooling_jacobian="numerical")
    ir = Codegen(network=net, lang="c++").get_indexed_cooling(use_cse=False)
    assert len(ir["expressions"]) == 1
    code = ir["expressions"][0][1]
    assert "crate" in code and "std::sqrt(tgas)" in code


def test_cooling_species_are_those_the_term_depends_on(make_net):
    net = make_net(cooling_jacobian="numerical")
    expected = sorted(net.species[name].index for name in ("H", "H+", "e-"))
    assert Codegen(network=net, lang="c++").get_cooling_species() == expected


def test_cooling_eos_gives_dE_dn_then_dE_dT(make_net):
    net = make_net(cooling_jacobian="numerical")
    ir = Codegen(network=net, lang="c++").get_indexed_cooling_eos(use_cse=False)
    nspec = net.species.count
    assert [idx[0] for idx, _ in ir["expressions"]] == list(range(nspec + 1))
    codes = [code for _, code in ir["expressions"]]
    # for an ideal gas dE/dn_j = k T / (gamma_j - 1) and dE/dT = sum_j n_j k / (gamma_j - 1)
    assert all("tgas" in code and "nden" not in code for code in codes[:nspec])
    assert "nden" in codes[nspec] and "tgas" not in codes[nspec]


def test_template_properties_render(make_net, tmp_path):
    net = make_net(cooling_jacobian="numerical")
    template = tmp_path / "t.cpp"
    template.write_text(
        "$$JAFF SUB numerical_cooling\n"
        "n = $numerical_cooling$\n"
        "$$JAFF END\n"
        "$$JAFF REPEAT idx, species_index IN cooling_species\n"
        "s $species_index$\n"
        "$$JAFF END\n"
        "$$JAFF REPEAT idx, expr, cse IN cooling\n"
        "c$idx$ = $cse$;\n"
        "x = $expr$;\n"
        "$$JAFF END\n"
        "$$JAFF REPEAT idx, expr IN cooling_eos\n"
        "d[$idx$] = $expr$;\n"
        "$$JAFF END\n"
    )
    out = TemplateParser(net, template, echo_directives=False).parse_file()
    assert "n = 1" in out
    assert out.count("s ") == 3
    assert "x = " in out
    assert out.count("d[") == net.species.count + 1


def test_cooling_properties_are_empty_without_numerical_cooling(make_net, tmp_path):
    template = tmp_path / "t.cpp"
    template.write_text(
        "$$JAFF REPEAT idx, species_index IN cooling_species\n"
        "s $species_index$\n"
        "$$JAFF END\n"
        "$$JAFF REPEAT idx, expr, cse IN cooling\n"
        "c$idx$ = $cse$;\n"
        "x = $expr$;\n"
        "$$JAFF END\n"
    )
    out = TemplateParser(make_net(), template, echo_directives=False).parse_file()
    assert out == ""
