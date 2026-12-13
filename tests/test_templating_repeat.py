# ABOUTME: Tests for the REPEAT command rendered through the new engine's TemplateParser
# ABOUTME: Vertical/horizontal expansion, which lines expand, CSE naming and options

from pathlib import Path

import pytest

from jaff import Network
from jaff.codegen.codegen import Codegen
from jaff.codegen.templating import TemplateParser
from jaff.errors import ParserError
from jaff.physics.photo_reactions._radiation_props import RadiationProps

FIXTURES = Path(__file__).parent / "fixtures"
REPO = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def net() -> Network:
    # species H, e-, H+, He++, He+
    return Network(str(FIXTURES / "react_cie_hepp.jet"))


def render(net, tmp_path, text) -> str:
    template = tmp_path / "t.py"
    template.write_text(text)
    return TemplateParser(net, template, echo_directives=False).parse_file()


def block(header: str, *body: str) -> str:
    return "\n".join([f"$$JAFF {header}", *body, "$$JAFF END", ""])


def test_vertical_writes_one_line_per_item(net, tmp_path):
    out = render(
        net, tmp_path, block("REPEAT idx, specie IN species", '  s[$idx$] = "$specie$"')
    )
    assert out == "".join(
        f'  s[{i}] = "{name}"\n'
        for i, name in enumerate(["H", "e-", "H+", "He++", "He+"])
    )


def test_horizontal_without_idx_builds_an_inline_list(net, tmp_path):
    out = render(net, tmp_path, block("REPEAT specie IN species", 'n = ["$specie$", ]'))
    assert out == 'n = ["H", "e-", "H+", "He++", "He+"]\n'


NAMES = ["H", "e-", "H+", "He++", "He+"]


def test_line_naming_a_variable_without_a_placeholder_is_copied_once(net, tmp_path):
    text = block("REPEAT idx, specie IN species", "# one line per specie", "x")
    assert render(net, tmp_path, text) == "# one line per specie\nx\n"


def test_upper_idx_alone_is_repeated(net, tmp_path):
    text = block("REPEAT idx, specie IN species", "u[$IDX$] = $specie$")
    expected = "".join(f"u[{i}] = {name}\n" for i, name in enumerate(NAMES))
    assert render(net, tmp_path, text) == expected


def test_idx_without_the_item_is_repeated(net, tmp_path):
    text = block("REPEAT idx, specie IN species", "a[$idx$] = 0")
    assert render(net, tmp_path, text) == "".join(f"a[{i}] = 0\n" for i in range(5))


def test_item_without_idx_is_repeated(net, tmp_path):
    text = block("REPEAT idx, specie IN species", "print($specie$)")
    assert render(net, tmp_path, text) == "".join(f"print({n})\n" for n in NAMES)


def test_horizontal_line_without_a_bracketed_placeholder_is_copied(net, tmp_path):
    text = block('REPEAT specie IN species { REPLACE { "n" -> "N" } }', "  n = $specie$")
    assert render(net, tmp_path, text) == "  N = $specie$\n"


def test_replace_also_runs_on_copied_lines(net, tmp_path):
    text = block('REPEAT idx, specie IN species { REPLACE { "x" -> "y" } }', "  x = 1")
    assert render(net, tmp_path, text) == "  y = 1\n"


def test_vertical_replace_does_not_see_the_indentation(net, tmp_path):
    text = block(
        'REPEAT idx, specie IN species { REPLACE { "^s" -> "S" } }',
        "  s[$idx$] = $specie$",
    )
    assert render(net, tmp_path, text) == "".join(
        f"  S[{i}] = {name}\n" for i, name in enumerate(NAMES)
    )


def test_horizontal_replace_sees_only_the_content(net, tmp_path):
    text = block(
        'REPEAT specie IN species { REPLACE { "^n" -> "N" } }', "  n = [$specie$]"
    )
    assert render(net, tmp_path, text) == "  N = [H, e-, H+, He++, He+]\n"


def test_cse_block_names_temporaries(net, tmp_path):
    odes = Codegen(network=net, lang="python").get_indexed_odes(cse_var="t")
    text = block("REPEAT idx, ode, cse IN odes", "t$idx$ = $cse$", "dy[$idx$] = $ode$")
    temporaries = "".join(f"t{i[0]} = {v}\n" for i, v in odes["extras"]["cse"])
    odes_lines = "".join(f"dy[{i[0]}] = {v}\n" for i, v in odes["expressions"])
    assert render(net, tmp_path, text) == temporaries + odes_lines


def test_cse_line_without_shared_terms_produces_nothing(net, tmp_path):
    rates = Codegen(network=net, lang="python").get_indexed_rates(cse_var="c")
    assert not rates["extras"]["cse"]
    text = block("REPEAT idx, rate, cse IN rates", "c$idx$ = $cse$", "k[$idx$] = $rate$")
    expected = "".join(f"k[{i[0]}] = {v}\n" for i, v in rates["expressions"])
    assert render(net, tmp_path, text) == expected


def test_cse_line_is_not_special_unless_cse_is_declared(net, tmp_path):
    text = block("REPEAT idx, rate IN rates", "# c = $cse$")
    assert render(net, tmp_path, text) == "# c = $cse$\n"


@pytest.mark.parametrize(
    "body, message",
    [
        (["k[$idx$] = $rate$", "c$idx$ = $cse$"], "must be the first line"),
        (["c$idx+1$ = $cse$"], "cannot use arithmetic on"),
        (["[$idx$] = $cse$"], "must be an identifier"),
    ],
)
def test_bad_cse_line_is_an_error_at_that_line(net, tmp_path, body, message):
    text = block("REPEAT idx, rate, cse IN rates", "x", *body)
    with pytest.raises(ParserError, match=message) as err:
        render(net, tmp_path, text)
    assert err.value.nline == 3


def test_idx_count_must_match_the_dimension(net, tmp_path):
    text = block("REPEAT idx, element IN element_density_matrix", "d[$idx$] = $element$")
    with pytest.raises(ParserError, match="expected 2 \\$idx\\$ placeholders") as err:
        render(net, tmp_path, text)
    assert err.value.nline == 2


def test_unknown_property_and_variable_are_rejected(net, tmp_path):
    with pytest.raises(ParserError, match="REPEAT has no property specis"):
        render(net, tmp_path, block("REPEAT idx IN specis", "x"))
    with pytest.raises(ParserError, match="REPEAT IN species has no variable spec"):
        render(net, tmp_path, block("REPEAT idx, spec IN species", "x"))


def test_option_group_from_use_is_checked_against_the_property(net, tmp_path):
    text = "$$JAFF DEFINE t { THERMAL { MODE -> dtdt } }\n" + block(
        "REPEAT idx, rate IN rates {\n    USE t\n}", "k[$idx$] = $rate$"
    )
    with pytest.raises(ParserError, match="REPEAT IN rates takes no option group") as e:
        render(net, tmp_path, text)
    assert e.value.nline == 3


def test_sign_options_reach_normalized_names(net, tmp_path):
    text = block(
        "REPEAT idx, specie_with_normalized_sign IN species_with_normalized_sign "
        "{ SIGN { POS -> p  NEG -> m } }",
        "i_$specie_with_normalized_sign$ = $idx$",
    )
    names = net.species.normalized_names(pos="p", neg="m")
    assert render(net, tmp_path, text) == "".join(
        f"i_{name} = {i}\n" for i, name in enumerate(names)
    )


def test_radodes_takes_the_radiation_order(tmp_path):
    photo = Network(
        str(REPO / "networks" / "h_photoionization" / "h_photo.jet"),
        radiation_props=RadiationProps(
            bands=[13.6, float("inf")], profile_index=0, mode="nph"
        ),
    )
    radodes = Codegen(network=photo, lang="python").get_indexed_radodes(
        order=1, use_cse=False
    )
    text = block(
        "REPEAT idx, radode IN radodes { RADIATION { ORDER -> 1 } }",
        "r[$idx$] = $radode$",
    )
    assert render(photo, tmp_path, text) == "".join(
        f"r[{i[0]}] = {v}\n" for i, v in radodes["expressions"]
    )


def test_parameters_give_each_name_its_default_on_one_line(tmp_path):
    network = tmp_path / "params.dat"
    network.write_text(
        "@format:idx,R,R,P,rate\n1,H,H,H2,1e-10*av\n2,H2,H,H,1e-10*crate\n"
    )
    params = Network(str(network), funcfile=False, parameter_defaults={"crate": 2.5e-17})
    template = tmp_path / "t.cpp"
    template.write_text(
        block(
            "REPEAT idx, parameter, parameter_default IN parameters",
            "double $parameter$ = $parameter_default$;",
        )
    )
    out = TemplateParser(params, template, echo_directives=False).parse_file()
    assert out == "double av = NAN;\ndouble crate = 2.5e-17;\n"


def test_state_variables_repeat_their_names(tmp_path):
    network = tmp_path / "state.dat"
    network.write_text("@format:idx,R,R,P,rate\n1,H,H,H2,1e-10*av\n2,H2,H,H,1e-10*fuv\n")
    net = Network(str(network), funcfile=False, state_variables=["fuv"])
    template = tmp_path / "t.cpp"
    template.write_text(
        block(
            "REPEAT idx, state_variable, state_member IN state_variables",
            "double $state_variable$ = state.$state_member$;",
        )
    )
    out = TemplateParser(net, template, echo_directives=False).parse_file()
    assert out == "double fuv = state.fuv;\n"
    # a table maps each name to the member of the host's state it is read from
    renamed = Network(str(network), funcfile=False, state_variables={"fuv": "G0"})
    out = TemplateParser(renamed, template, echo_directives=False).parse_file()
    assert out == "double fuv = state.G0;\n"


def test_jacobian_is_empty_without_an_analytic_jacobian(tmp_path):
    network = tmp_path / "nojac.dat"
    network.write_text("@format:idx,R,R,P,rate\n1,H,H,H2,1e-10*av\n")
    net = Network(str(network), funcfile=False, analytic_jacobian=False)
    template = tmp_path / "t.cpp"
    template.write_text(block("REPEAT idx, expr IN jacobian", "jac($idx$) = $expr$;"))
    out = TemplateParser(net, template, echo_directives=False).parse_file()
    assert out == ""
