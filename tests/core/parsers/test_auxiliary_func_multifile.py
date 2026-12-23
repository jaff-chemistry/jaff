# ABOUTME: Tests of auxiliary functions read from several .jfunc files, in order, as one set
# ABOUTME: Networks share a common file; a function defined in two files is an error

from pathlib import Path

import pytest
import sympy as sp

from jaff import Network
from jaff.core.parsers.auxiliary_func import AuxiliaryFunctionParser
from jaff.errors import ParserError


@pytest.fixture
def files(tmp_path: Path) -> list[Path]:
    common, specific = tmp_path / "common.jfunc", tmp_path / "specific.jfunc"
    common.write_text("@var k0 = 2.0\n@function base(x)\n    @return k0 * x\n")
    specific.write_text(
        "@var k1 = 3.0 * k0\n@function top(x, y)\n    @return base(x) + k1 * y\n"
    )
    (tmp_path / "net.jet").write_text("H+ + E -> H [] 2.6e-13\n")

    return [common, specific]


def test_a_later_file_uses_the_functions_and_globals_of_an_earlier_one(files):
    with AuxiliaryFunctionParser(files) as afp:
        funcs = afp.get_dict()
        x, y = sp.symbols("x y")

        assert list(funcs) == ["base", "top"]
        assert sp.simplify(funcs["top"].expr - (2.0 * x + 6.0 * y)) == 0


def test_a_function_defined_in_two_files_is_an_error(files, tmp_path):
    again = tmp_path / "again.jfunc"
    again.write_text("@function base(x)\n    @return x\n")

    with pytest.raises(ParserError, match="'base' is already defined in .*common.jfunc"):
        AuxiliaryFunctionParser([files[0], again])


def test_no_file_is_an_error():
    with pytest.raises(ValueError, match="No .jfunc file"):
        AuxiliaryFunctionParser([])


def test_network_reads_a_list_of_funcfiles(files, tmp_path):
    net = Network(tmp_path / "net.jet", funcfile=files)

    assert net.prescriptions.filepaths == tuple(files)
    assert {"base", "top"} <= {p.name for p in net.prescriptions}


def test_config_paths_are_relative_to_the_config_file(files, tmp_path):
    config = tmp_path / "jaff.toml"
    config.write_text('[network]\nfuncfile = ["common.jfunc", "specific.jfunc"]\n')

    assert Network(tmp_path / "net.jet").prescriptions.filepaths == tuple(files)


def test_a_missing_file_or_an_empty_list_is_an_error(files, tmp_path):
    with pytest.raises(FileNotFoundError):
        Network(tmp_path / "net.jet", funcfile=[files[0], tmp_path / "missing.jfunc"])
    with pytest.raises(ParserError, match="funcfile"):
        Network(tmp_path / "net.jet", funcfile=[])
