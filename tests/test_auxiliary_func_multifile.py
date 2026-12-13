# ABOUTME: Tests of auxiliary functions read from several .jfunc files, in order, as one set
# ABOUTME: Shared parts of networks go in a common file; a function defined twice is an error

from pathlib import Path

import pytest
import sympy as sp

from jaff import Network
from jaff.core.parsers.auxiliary_func import AuxiliaryFunctionParser
from jaff.errors import ParserError

COMMON = """@var k0 = 2.0

@function base(x)
    @return k0 * x
"""

SPECIFIC = """@var k1 = 3.0

@function top(x, y)
    @return base(x) + k1 * y
"""

JET = """H -> H+ + E                   []         1e-10
H+ + E -> H                    []         2.6e-13*(tgas/1e4)**(-0.7)
"""


def _files(tmp_path: Path) -> list[Path]:
    (tmp_path / "common.jfunc").write_text(COMMON)
    (tmp_path / "specific.jfunc").write_text(SPECIFIC)
    return [tmp_path / "common.jfunc", tmp_path / "specific.jfunc"]


def test_later_file_calls_functions_and_globals_of_an_earlier_one(tmp_path: Path) -> None:
    with AuxiliaryFunctionParser(_files(tmp_path)) as afp:
        funcs = afp.get_dict()
    x, y = sp.symbols("x y")
    assert set(funcs) == {"base", "top"}
    assert sp.simplify(funcs["top"].expr - (2.0 * x + 3.0 * y)) == 0


def test_a_single_file_in_a_list_parses_as_the_file(tmp_path: Path) -> None:
    common = _files(tmp_path)[0]
    with AuxiliaryFunctionParser([common]) as afp:
        assert set(afp.get_dict()) == {"base"}


def test_a_function_defined_in_two_files_is_an_error(tmp_path: Path) -> None:
    (tmp_path / "again.jfunc").write_text("@function base(x)\n    @return x\n")
    files = [_files(tmp_path)[0], tmp_path / "again.jfunc"]
    with pytest.raises(ParserError, match="base.*defined in"):
        AuxiliaryFunctionParser(files)


def test_a_missing_file_in_the_list_is_an_error(tmp_path: Path) -> None:
    files = [_files(tmp_path)[0], tmp_path / "missing.jfunc"]
    with pytest.raises(FileNotFoundError):
        AuxiliaryFunctionParser(files)


def test_network_takes_a_list_of_funcfiles(tmp_path: Path) -> None:
    files = _files(tmp_path)
    (tmp_path / "net.jet").write_text(JET)
    net = Network(str(tmp_path / "net.jet"), funcfile=[str(f) for f in files])
    assert {"base", "top"} <= set(net.spec.aux_funcs)
    assert net.spec.funcfile == files


def test_network_rejects_an_empty_funcfile_list(tmp_path: Path) -> None:
    (tmp_path / "net.jet").write_text(JET)
    with pytest.raises(ParserError, match="funcfile"):
        Network(str(tmp_path / "net.jet"), funcfile=[])
