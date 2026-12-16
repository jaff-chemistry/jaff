# ABOUTME: The GOW benchmark's table functions (Python, Fortran and C++) reproduce the
# ABOUTME: Gong+17 reference interpolation to round-off, extrapolation included
"""GOW table functions against the reference interpolation.

The values are those of the reference (Gong+17 ``gow17``: ``interp.cpp``
``LinearInterpIndex_`` / ``LP2Di_``, ``thermo.cpp`` ``CoolingCOR`` / ``CoolingDust``),
17 significant digits, given in ``tests/fixtures/GOW_benchmark/reference/
interpolation.md`` section 7: every port must match them to the last digit or one
ulp. The points cover the table interior, both edges extrapolated, the 2000 K cap on
the CO temperature and ``x = 0`` (``log10(x + 1e13) = 13``, below the CO table).
"""

import shutil
import subprocess
import sys

import pytest

from tests._paths import FIXTURES_DIR
from tests.helpers import gow_tables

BENCHMARK = FIXTURES_DIR / "GOW_benchmark"

#: Relative tolerance: two ulp
ULP2 = 4.5e-16

#: (function, arguments) -> reference value
VALUES = {
    ("l0_co_interp1d", (5.0,)): 1.0839269140212039e-25,
    ("l0_co_interp1d", (10.0,)): 1.6982436524617461e-25,
    ("l0_co_interp1d", (62.75,)): 1.0702863829113818e-24,
    ("l0_co_interp1d", (150.0,)): 1.9925295803972894e-24,
    ("l0_co_interp1d", (2500.0,)): 3.6525093806869952e-23,
    ("llte_co_interp2d", (10.0, 0.0)): 8.7096358995609034e-22,
    ("llte_co_interp2d", (62.75, 1e14)): 5.4575786109126881e-20,
    ("llte_co_interp2d", (62.75, 3.7e16)): 3.5289545882337144e-20,
    ("llte_co_interp2d", (150.0, 2e18)): 2.8395978564684131e-20,
    ("llte_co_interp2d", (2500.0, 1e20)): 2.5703955308701292e-19,
    ("llte_co_interp2d", (5.0, 5e12)): 3.7994196301427644e-22,
    ("nhalf_co_interp2d", (10.0, 0.0)): 2.1379620895022326e03,
    ("nhalf_co_interp2d", (62.75, 1e14)): 1.2875792942610042e04,
    ("nhalf_co_interp2d", (62.75, 3.7e16)): 3.7205137071129866e03,
    ("nhalf_co_interp2d", (150.0, 2e18)): 5.7077879841543017e02,
    ("nhalf_co_interp2d", (2500.0, 1e20)): 7.0794571358956844e01,
    ("nhalf_co_interp2d", (5.0, 5e12)): 1.7029246698572547e03,
    ("alpha_co_interp2d", (10.0, 0.0)): 4.4500000000000001e-01,
    ("alpha_co_interp2d", (62.75, 1e14)): 3.6600942925936708e-01,
    ("alpha_co_interp2d", (62.75, 3.7e16)): 3.3208708531968700e-01,
    ("alpha_co_interp2d", (150.0, 2e18)): 4.3953412162117345e-01,
    ("alpha_co_interp2d", (2500.0, 1e20)): 3.1900000026057668e-01,
    ("alpha_co_interp2d", (5.0, 5e12)): 4.5976736118661027e-01,
    ("psigd_coll_interp2d", (10.0, 100.0)): 3.0980829896881313e-30,
    ("psigd_coll_interp2d", (100.0, 62.75)): 1.4922391965162275e-29,
    ("psigd_coll_interp2d", (900.0, 30.0)): 3.9763695562630878e-29,
    ("psigd_coll_interp2d", (1e7, 2e4)): 9.0384507679760826e-21,
    ("psigd_coll_interp2d", (0.5, 2.0)): 2.7918209879421115e-35,
}

CALLS = list(VALUES)


def _id(call: tuple[str, tuple[float, ...]]) -> str:
    name, args = call
    return f"{name}{args}"


def _assert_all(values: list[float]) -> None:
    for call, value in zip(CALLS, values, strict=True):
        assert value == pytest.approx(VALUES[call], rel=ULP2, abs=0), _id(call)


@pytest.mark.parametrize("call", CALLS, ids=_id)
def test_python_tables_match_the_reference(call):
    name, args = call

    value = gow_tables.FUNCTIONS[name](*args)

    assert value == pytest.approx(VALUES[call], rel=ULP2, abs=0)


@pytest.mark.skipif(
    not sys.platform.startswith("linux") or shutil.which("gfortran") is None,
    reason="needs Linux with gfortran",
)
def test_fortran_tables_match_the_reference(tmp_path):
    shutil.copy(BENCHMARK / "user_functions.f90", tmp_path)
    lines = "\n".join(
        f"    print '(es26.17e3)', {name}({', '.join(f'{a:.17e}'.replace('e', 'd') for a in args)})"
        for name, args in CALLS
    )
    driver = f"program tables\n    use user_functions\n{lines}\nend program tables\n"
    (tmp_path / "tables.f90").write_text(driver, encoding="utf-8")
    subprocess.run(
        ["gfortran", "-O2", "-ffree-line-length-none", "user_functions.f90", "tables.f90"]
        + ["-o", "tables"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )

    proc = subprocess.run(["./tables"], cwd=tmp_path, capture_output=True, text=True)

    assert proc.returncode == 0, proc.stdout + proc.stderr
    _assert_all([float(v.replace("d", "e")) for v in proc.stdout.split()])


@pytest.mark.skipif(
    not sys.platform.startswith("linux") or shutil.which("g++") is None,
    reason="needs Linux with g++",
)
def test_cpp_tables_match_the_reference(tmp_path):
    lines = "\n".join(
        f'    std::printf("%.17e\\n", {name}({", ".join(repr(a) for a in args)}));'
        for name, args in CALLS
    )
    source = (
        f'#include <cstdio>\n#include "user_functions.hpp"\nint main() {{\n{lines}\n}}\n'
    )
    (tmp_path / "tables.cpp").write_text(source, encoding="utf-8")
    subprocess.run(
        ["g++", "-std=c++17", "-O2", f"-I{BENCHMARK}", "tables.cpp", "-o", "tables"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )

    proc = subprocess.run(["./tables"], cwd=tmp_path, capture_output=True, text=True)

    assert proc.returncode == 0, proc.stdout + proc.stderr
    _assert_all([float(v) for v in proc.stdout.split()])
