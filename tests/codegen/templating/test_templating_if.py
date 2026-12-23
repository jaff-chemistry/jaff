# ABOUTME: Tests for rendering $$JAFF IF: a true IF expands its body, a false one copies
# ABOUTME: it raw with its directive lines commented; conditions, echo and CSE checks

import pytest

from jaff import Network
from jaff.codegen.templating import TemplateParser
from jaff.codegen.templating.conditions import CONDITIONS
from jaff.errors import ParserError
from tests._paths import FIXTURES_DIR

NETWORK = FIXTURES_DIR / "react_cie_hepp.jet"


@pytest.fixture(scope="module")
def plain() -> Network:
    return Network(str(NETWORK))


@pytest.fixture(scope="module")
def full() -> Network:
    return Network(str(NETWORK), radiation={"bands": [6.0, 13.6, 100.0]}, dust={})


def render(net, tmp_path, text, name="t.py", echo=False) -> str:
    template = tmp_path / name
    template.write_text(text, encoding="utf-8")
    return TemplateParser(net, template, echo_directives=echo).parse_file()


SUB = "a\n$$JAFF IF {cond}\nn = $nspec$\n$$JAFF SUB nspec\nm = $nspec$\n$$JAFF END\n"
SUB += "$$JAFF END\nb\n"

RAW = "a\nn = $nspec$\nm = $nspec$\nb\n"


@pytest.mark.parametrize("cond", ["RADIATION", "DUST"])
def test_conditions_read_the_network_tables(plain, full, cond):
    assert CONDITIONS[cond](full, None) is True
    assert CONDITIONS[cond](plain, None) is False


def test_jacobian_conditions_read_the_settings():
    def conditions(**settings) -> tuple[bool, bool]:
        net = Network("GOW", **settings)
        return tuple(
            CONDITIONS[c](net, None) for c in ("ANALYTIC_JACOBIAN", "NUMERICAL_COOLING")
        )

    assert conditions() == (True, False)
    assert conditions(cooling_jacobian="numerical") == (True, True)
    assert conditions(cooling_jacobian="numerical", analytic_jacobian=False) == (
        False,
        False,
    )


@pytest.mark.parametrize("cond", ["RADIATION", "DUST", "NOT RADIATION", "NOT DUST"])
def test_true_if_expands_its_body(plain, full, tmp_path, cond):
    net = plain if cond.startswith("NOT") else full
    out = render(net, tmp_path, SUB.format(cond=cond))
    assert out == "a\nn = $nspec$\nm = 5\nb\n"


@pytest.mark.parametrize("cond", ["RADIATION", "DUST", "NOT RADIATION", "NOT DUST"])
def test_false_if_copies_its_body_without_its_directives(plain, full, tmp_path, cond):
    net = full if cond.startswith("NOT") else plain
    assert render(net, tmp_path, SUB.format(cond=cond)) == RAW


def test_echo_of_true_if(full, tmp_path):
    out = render(full, tmp_path, SUB.format(cond="DUST"), echo=True)
    assert out == (
        "a\n# $$JAFF IF DUST\nn = $nspec$\n# $$JAFF SUB nspec\nm = 5\n# $$JAFF END\n"
        "# $$JAFF END\nb\n"
    )


def test_echo_of_false_if(plain, tmp_path):
    out = render(plain, tmp_path, SUB.format(cond="DUST"), echo=True)
    assert out == (
        "a\n# $$JAFF IF DUST\nn = $nspec$\n# $$JAFF SUB nspec\nm = $nspec$\n"
        "# $$JAFF END\n# $$JAFF END\nb\n"
    )


def test_false_if_comments_every_inner_header_line_with_its_indent(plain, tmp_path):
    text = (
        '$$JAFF COMMENT "//"\n'
        "$$JAFF IF RADIATION\n"
        "  $$JAFF REPEAT idx, rhs IN rhses {\n"
        '      REPLACE { "a" -> "b" }\n'
        "  }\n"
        "  f[$idx$] = $rhs$;\n"
        "  $$JAFF END\n"
        "$$JAFF END\n"
    )
    out = render(plain, tmp_path, text, name="t.cpp", echo=True)
    assert out == (
        '// $$JAFF COMMENT "//"\n'
        "// $$JAFF IF RADIATION\n"
        "  // $$JAFF REPEAT idx, rhs IN rhses {\n"
        '      // REPLACE { "a" -> "b" }\n'
        "  // }\n"
        "  f[$idx$] = $rhs$;\n"
        "  // $$JAFF END\n"
        "// $$JAFF END\n"
    )


def test_false_if_body_is_not_validated(plain, tmp_path):
    text = "$$JAFF IF RADIATION\n$$JAFF GET specie_mass IN Xx\nm = $specie_mass$\n"
    text += (
        "$$JAFF END\n$$JAFF REPEAT idx, rhs IN rhses { RADIATION { ENABLED -> True } }\n"
    )
    text += "$$JAFF END\n$$JAFF END\n"
    out = render(plain, tmp_path, text)
    assert "m = $specie_mass$\n" in out


def test_true_if_body_is_validated(full, tmp_path):
    text = "$$JAFF IF RADIATION\n$$JAFF GET specie_mass IN Xx\nm = $specie_mass$\n"
    text += "$$JAFF END\n$$JAFF END\n"
    with pytest.raises(ParserError) as err:
        render(full, tmp_path, text)
    assert err.value.nline == 2


def test_unknown_condition_is_an_error_at_the_if_line(plain, tmp_path):
    text = "x\n$$JAFF IF THERMAL\ny\n$$JAFF END\n"
    with pytest.raises(ParserError, match="Unknown IF condition THERMAL") as err:
        render(plain, tmp_path, text)
    assert err.value.nline == 2
    assert ", ".join(sorted(CONDITIONS)) in err.value.message


def test_unknown_condition_is_an_error_even_without_a_true_branch(full, tmp_path):
    with pytest.raises(ParserError, match="Unknown IF condition"):
        render(full, tmp_path, "$$JAFF IF NOT dust\n$$JAFF END\n")


CSE_DECL = "$$JAFF REPEAT idx, cse IN cses { GROUP { NAME -> g } }\n"
CSE_DECL += "cse$idx$ = $cse$\n$$JAFF END\n"
CSE_MEMBER = "$$JAFF REPEAT idx, rhs IN rhses { CSE { GROUP -> g } }\n"
CSE_MEMBER += "f[$idx$] = $rhs$\n$$JAFF END\n"


def test_cse_group_in_a_false_if_is_not_checked(plain, tmp_path):
    text = f"$$JAFF IF RADIATION\n{CSE_DECL}$$JAFF END\n"
    out = render(plain, tmp_path, text, echo=True)
    assert out.startswith("# $$JAFF IF RADIATION\n# $$JAFF REPEAT idx, cse IN cses")


def test_live_member_of_a_group_declared_in_a_false_if_is_an_error(plain, tmp_path):
    text = f"$$JAFF IF RADIATION\n{CSE_DECL}$$JAFF END\n{CSE_MEMBER}"
    with pytest.raises(ParserError, match="CSE group g has no REPEAT idx, cse IN cses"):
        render(plain, tmp_path, text)


def test_cse_group_split_across_a_true_if(full, tmp_path):
    text = f"$$JAFF IF RADIATION\n{CSE_DECL}$$JAFF END\n{CSE_MEMBER}"
    out = render(full, tmp_path, text)
    assert "f[0] = " in out


DEFINES = (
    '$$JAFF IF RADIATION\n$$JAFF DEFINE m {\n    REPLACE { "n" -> "R" }\n}\n$$JAFF END\n'
    '$$JAFF IF NOT RADIATION\n$$JAFF DEFINE m { REPLACE { "n" -> "P" } }\n$$JAFF END\n'
    "$$JAFF SUB nspec { USE m }\nn = $nspec$\n$$JAFF END\n"
)


def test_define_in_each_branch_uses_the_true_one(plain, full, tmp_path):
    assert render(full, tmp_path, DEFINES) == "R = 5\n"
    assert render(plain, tmp_path, DEFINES) == "P = 5\n"


def test_define_in_a_false_if_is_not_registered(plain, tmp_path):
    text = "$$JAFF IF RADIATION\n$$JAFF DEFINE m { }\n$$JAFF END\n"
    text += "$$JAFF SUB nspec { USE m }\nn = $nspec$\n$$JAFF END\n"
    with pytest.raises(ParserError, match="m") as err:
        render(plain, tmp_path, text)
    assert err.value.nline == 4


def test_define_in_a_true_if_and_outside_is_given_twice(full, tmp_path):
    text = "$$JAFF DEFINE m { }\n$$JAFF IF RADIATION\n$$JAFF DEFINE m { }\n$$JAFF END\n"
    with pytest.raises(ParserError, match="DEFINE m given twice"):
        render(full, tmp_path, text)
