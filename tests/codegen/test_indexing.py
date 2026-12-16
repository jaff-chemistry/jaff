# ABOUTME: Tests for the array index base of printed code: shift_indices and
# ABOUTME: Language.code print nden[0] as nden(1) in Fortran, nden[1] in Julia and R

import pytest
import sympy as sp

from jaff import Network
from jaff.codegen import Codegen, Language
from jaff.codegen._indexing import shift_indices
from jaff.common.optimizations import RULES, optimize

nden = sp.IndexedBase("nden", shape=(3,))
jac = sp.IndexedBase("J")
x = sp.Symbol("x")
i = sp.Symbol("i", integer=True)


def test_shift_moves_every_subscript():
    expr = nden[0] * nden[2] + jac[0, 1] * x
    assert optimize(expr, (shift_indices(1),)) == nden[1] * nden[3] + jac[1, 2] * x


def test_shift_of_a_symbolic_subscript():
    assert optimize(nden[i], (shift_indices(1),)) == nden[i + 1]


def test_shift_does_not_chain_on_shared_subscripts():
    # nden[0] -> nden[1] must not then become nden[2] because nden[1] also appears
    expr = nden[0] + 2 * nden[1]
    assert optimize(expr, (shift_indices(1),)) == nden[1] + 2 * nden[2]


def test_shift_leaves_other_nodes_alone():
    expr = x**2 + sp.Integer(3)
    assert optimize(expr, (shift_indices(1),)) == expr


@pytest.mark.parametrize(
    "lang, printed",
    [
        ("fortran", "x + nden(1)*nden(3)"),
        ("julia", "x + nden[1] .* nden[3]"),
        ("r", "x + nden[1]*nden[3]"),
        ("cxx", "x + nden[0]*nden[2]"),
        ("c", "x + nden[0]*nden[2]"),
        ("python", "x + nden[0]*nden[2]"),
        ("rust", "x + nden[0]*nden[2]"),
    ],
)
def test_language_code_prints_the_language_index_base(lang, printed):
    assert Language(lang).code(nden[0] * nden[2] + x) == printed


def test_language_code_applies_extra_rules_in_the_same_pass():
    code = Language("fortran").code(nden[0] ** 3, rules=RULES)
    assert code == "(nden(1)*nden(1))*nden(1)"


@pytest.fixture(scope="module")
def net() -> Network:
    return Network("h_photoionization", radiation={"bands": [1.0, 13.6, 100.0]})


def _printed(cg: Codegen) -> str:
    rhs = cg.get_indexed_rhs()
    parts = [v for _, v in rhs["extras"]["cse"]] + [v for _, v in rhs["expressions"]]
    return " ".join(parts)


@pytest.mark.parametrize("lang, lb", [("fortran", "("), ("julia", "["), ("r", "[")])
def test_codegen_output_is_one_based(net, lang, lb):
    code = _printed(Codegen(net, lang=lang))
    assert f"nden{lb}1" in code
    assert f"nden{lb}0" not in code
    assert f"photden{lb}0" not in code


def test_codegen_output_is_zero_based_in_cxx(net):
    code = _printed(Codegen(net, lang="cxx"))
    assert "nden[0]" in code
