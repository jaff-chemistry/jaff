# ABOUTME: Benchmark: the generated Python, Fortran, C++, Microphysics and FLASH solvers: GOW
# ABOUTME: to equilibrium at n_H = 10-900, chi = 0.1, 1, 10: Athena++ gow17 to 1e-12 (T),
# ABOUTME: 2e-11 (abundances) above 100 K, 1e-6 below (H2-electron cooling differs there)
"""GOW one-zone equilibrium against Athena++'s own GOW network.

The network is ``tests/fixtures/GOW_benchmark``: ``networks/GOW`` without the
He + CR heating term (``deltaE2``), and with the H2 formation heating on grains
(``deltaE14``), the H and H2 cosmic-ray ionization rates (``chemRateCoeff0/1``) and
their heating (``deltaE0/1``) given by the ``hollenbach_mckee_1979``,
``glassgold_langer_1974``, ``dalgarno_mccray_1972`` and
``glassgold_2012_krumholz_2014`` plugins (selected in its ``jaff.toml``) instead of
the ``.jfunc`` functions; they build the same expressions, so the generated code is
identical. The reference (``reference/equilibrium_chi*.txt``,
set-up in ``reference/README.md``) is the equilibrium of Athena++'s hand-written
Gong+17 network (``gow17``, CVODE at rtol 1e-12) at 26 densities n_H = 10-900 cm^-3
for each FUV field chi: T and the abundances per H nucleus. Every run starts from the
same abundances per H nucleus (:data:`START`) at 100 K; the reference reaches
equilibrium by 8.1e14 s.

The RHS and Jacobian are generated from the network by the current code, for
the ``python_solve_ivp``, ``fortran_dlsodes``, ``rosenbrock_cpp``, ``kokkos_ode``,
``microphysics`` and ``flash`` templates; the test supplies only the table functions
(:mod:`tests.helpers.gow_tables`, and the same tables in
``tests/fixtures/GOW_benchmark/user_functions.f90`` and ``.hpp``), the start state
and the parameters below. The Python solver runs every case, the compiled ones the
densities in :data:`SAMPLE_N_H`. The Rosenbrock integrator
evolves the specific internal energy instead of the temperature; VODE
(``kokkos_ode``) evolves the temperature, at rtol 1e-8 (it stalls below ~1e-10);
Microphysics evolves the specific energy with the generated EOS (rtol 1e-8, one
burn in the one-zone test, ``tests/fixtures/microphysics_cell``); FLASH burns the
generated network with its DLSODES once per FLASH step (rtol 1e-8), in a temporary
overlay of the checkout named by ``FLASH_HOME`` (:mod:`tests.helpers.flash_overlay`).
The gas sits at the cloud face: no extinction, all column densities 0, so every
shielding factor is 1.

Solvers run at rtol 1e-12 match the reference temperature to 1e-12 and the
abundances to 2e-11: the reference stops once the relative change of every species
over an interval is below 1e-11, and the smallest abundances (OHx, HCO+, ~1e-17 per
H nucleus) are only that close. Those run at rtol 1e-8 match to
:data:`AGREEMENT_RTOL_1E_8`. Below 100 K every solver is held to
:data:`AGREEMENT_COLD` only: Athena++ extrapolates the H2-electron cooling fit of
Glover (2015) below its range, where it diverges; the network sets it to 0.
"""

import functools
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from tests.helpers import flash_overlay, gow_tables, kokkos_build, microphysics_cell
from tests._paths import FIXTURES_DIR
from tests.helpers.python_solver import generate, load

BENCHMARK = FIXTURES_DIR / "GOW_benchmark"

#: Reference file name tag -> FUV field chi (Draine units)
CHI = {"0_10": 0.1, "1_00": 1.0, "10_00": 10.0}

#: Densities n_H [cm^-3] the compiled solvers run (the Python one runs all 26)
SAMPLE_N_H = (10.0, 100.0, 900.0)

#: Start abundances per H nucleus, n_i / n_H (``reference/README.md``)
START = {
    "H+": 1.0e-4, "H2": 1.0e-10, "H2+": 1.0e-40, "H3+": 2.681411e-7,
    "He+": 1.450654e-8, "CO": 1.0e-7, "C+": 1.599e-4, "C": 1.0e-40, "HCO+": 1.0e-40,
    "CHx": 1.0e-40, "OHx": 1.0e-40, "O+": 1.0e-40, "Si+": 1.0e-40,
    "H": 0.9998991953767, "He": 0.09999998549346, "O": 3.199e-4, "Si": 1.7e-6,
    "e-": 2.6018264764e-4,
}  # fmt: skip
#: Start temperature [K]
START_TEMPERATURE = 100.0

#: Reference column -> (species, factor): the column is factor * n(species) / n_H
COLUMNS = {
    "CO": ("CO", 1), "C": ("C", 1), "C+": ("C+", 1), "HCO+": ("HCO+", 1),
    "OHx": ("OHx", 1), "CHx": ("CHx", 1), "O": ("O", 1), "O+": ("O+", 1),
    "2H2": ("H2", 2), "H+": ("H+", 1), "H2+": ("H2+", 1), "H3+": ("H3+", 1),
    "He+": ("He+", 1), "Si+": ("Si+", 1), "e": ("e-", 1),
}  # fmt: skip

#: End of the integration [s]: 12x the slowest reference case (8.1e14 s)
T_END = 1.0e16

RTOL = 1e-12
ATOL = 1e-20
#: Required agreement with the reference temperature (relative), solvers at rtol 1e-12
AGREEMENT = 1e-12
#: Required agreement with the reference abundances: twice the reference's stopping
#: criterion (every species changing by less than 1e-11 over an interval)
AGREEMENT_SPECIES = 2e-11
#: Required agreement of the solvers run at rtol 1e-8 (VODE, Microphysics, FLASH)
AGREEMENT_RTOL_1E_8 = 1e-6
#: Temperature [K] below which the network drops the H2-electron cooling Athena++ keeps
COLD = 100.0
#: Required agreement with the reference equilibria colder than :data:`COLD` (the
#: dropped term moves them by up to 7.4e-8 in T and 4.5e-7 in the abundances)
AGREEMENT_COLD = 1e-6


def _parameters(chi: float) -> dict[str, float]:
    return {
        "av": 0.0,
        "chi": chi,
        "crate": 2e-16,
        "d2g": 0.01,
        "gradv": 3.0 * 3.0e-14,
        "vdisp": 3.0 * 1.0e5 / 2**0.5,
        "ncol_C": 0.0,
        "ncol_CO": 0.0,
        "ncol_H": 0.0,
        "ncol_H2": 0.0,
    }


@functools.cache
def _reference(tag: str) -> dict[float, dict[str, float]]:
    """The reference equilibria for *tag* as ``{n_H: {column: value}}``."""
    path = BENCHMARK / "reference" / f"equilibrium_chi{tag}.txt"
    header = path.read_text(encoding="utf-8").splitlines()[0].replace("#", "").split()

    return {float(row[0]): dict(zip(header, map(float, row))) for row in np.loadtxt(path)}


def _start(n_h: float) -> dict[str, float]:
    """The start densities [cm^-3] at *n_h*."""
    return {name: x * n_h for name, x in START.items()}


def _check(
    temperature: float,
    densities: dict[str, float],
    tag: str,
    n_h: float,
    loose: float | None = None,
) -> None:
    """Assert that *temperature* and *densities* are the reference equilibrium, to
    :data:`AGREEMENT` and :data:`AGREEMENT_SPECIES`, or both to *loose* (at least
    :data:`AGREEMENT_COLD` for a reference colder than :data:`COLD`)."""
    ref = _reference(tag)[n_h]
    if ref["T"] < COLD:
        loose = max(loose or 0.0, AGREEMENT_COLD)
    assert temperature == pytest.approx(ref["T"], rel=loose or AGREEMENT, abs=0)
    for column, (name, factor) in COLUMNS.items():
        value = factor * densities[name] / n_h
        expected = pytest.approx(ref[column], rel=loose or AGREEMENT_SPECIES, abs=0)
        assert value == expected, column


def _cases(densities) -> list:
    return [
        pytest.param(tag, n_h, id=f"chi{tag}-nH{n_h:g}")
        for tag in CHI
        for n_h in densities
    ]


#: (tag, n_H) of every reference case, and of the compiled solvers' cases
ALL_CASES = _cases(_reference("1_00"))
CASES = _cases(SAMPLE_N_H)


@pytest.fixture(scope="module")
def solver(tmp_path_factory) -> SimpleNamespace:
    folder = generate(str(BENCHMARK / "GOW.jet"), tmp_path_factory.mktemp("gow"))
    modules = load(folder)
    gow_tables.install(modules.chemistry, folder)

    return modules


@pytest.mark.parametrize(("tag", "n_h"), ALL_CASES)
def test_equilibrium_matches_the_reference(solver, tag, n_h):
    result = solver.solver.solve(
        _start(n_h),
        START_TEMPERATURE,
        T_END,
        _parameters(CHI[tag]),
        evolve_temperature=True,
        t_eval=[T_END],
        rtol=RTOL,
        atol=ATOL,
    )

    final = {name: values[-1] for name, values in result.n.items()}
    _check(result.temperature[-1], final, tag, n_h)


@pytest.mark.parametrize("temperature", [10.0, 11.0, 12.0, 13.0, 20.0, 50.0, 99.0])
def test_rhs_and_jacobian_are_finite_when_cold(solver, temperature):
    # The H2-electron cooling fit overflowed below ~13 K: the Jacobian held NaN.
    chemistry = solver.chemistry
    nden = np.zeros(chemistry.NSPEC)
    for name, value in _start(100.0).items():
        nden[chemistry.SPECIES[name]] = value

    with np.errstate(all="ignore"):
        dydt = chemistry.rhs(nden, np.float64(temperature), _parameters(1.0))
        jac = chemistry.jacobian(nden, np.float64(temperature), _parameters(1.0))

    assert np.isfinite(dydt).all()
    assert np.isfinite(jac).all()


# --------------------------------------------------------------------------- #
# Fortran (fortran_dlsodes)                                                    #
# --------------------------------------------------------------------------- #

needs_gfortran = pytest.mark.skipif(
    not sys.platform.startswith("linux")
    or shutil.which("gfortran") is None
    or shutil.which("make") is None,
    reason="needs Linux with gfortran and make",
)

FFLAGS = ["-ffree-line-length-none", "-O2", "-fallow-argument-mismatch"]


def _real(value: float) -> str:
    """*value* as a Fortran double-precision literal."""
    return f"{value:.17e}".replace("e", "d")


def _fortran_driver(tag: str, n_h: float, species: list[str]) -> str:
    """A program solving the benchmark for *tag* at *n_h* and printing T then the
    densities."""
    start = _start(n_h)
    densities = "\n".join(
        f"    n({i + 1}) = {_real(start[name])}  ! {name}"
        for i, name in enumerate(species)
    )
    parameters = "\n".join(
        f"    {name} = {_real(value)}" for name, value in _parameters(CHI[tag]).items()
    )

    return f"""
program benchmark
    use chemistry
    use solver
    implicit none
    real*8 :: n(nspecs), temperature
{densities}
{parameters}
    temperature = {_real(START_TEMPERATURE)}
    evolve_temperature = .true.
    call solve(n, temperature, {_real(T_END)}, "benchmark.dat", noutput=2, &
               rtol={_real(RTOL)}, atol={_real(ATOL)})
    print '(*(es25.16e3))', temperature, n
end program benchmark
"""


@pytest.fixture(scope="module")
def fortran(tmp_path_factory) -> SimpleNamespace:
    """The generated Fortran, built with the benchmark's table functions."""
    folder = generate(
        str(BENCHMARK / "GOW.jet"), tmp_path_factory.mktemp("gow_f90"), "fortran_dlsodes"
    )
    shutil.copy(BENCHMARK / "user_functions.f90", folder / "user_functions.f90")
    subprocess.run(["make"], cwd=folder, check=True, capture_output=True, text=True)
    species = [name for _, name in sorted((i, n) for n, i in _species_index(folder))]

    return SimpleNamespace(folder=folder, species=species)


def _species_index(folder) -> list[tuple[str, int]]:
    """(name, 1-based index) of every species, from the generated species_name()."""
    source = (folder / "chemistry.f90").read_text(encoding="utf-8")
    return [
        (name, int(i))
        for i, name in re.findall(r'case \((\d+)\); name = "([^"]+)"', source)
    ]


@needs_gfortran
@pytest.mark.parametrize(("tag", "n_h"), CASES)
def test_fortran_equilibrium_matches_the_reference(fortran, tag, n_h):
    name = f"benchmark_{tag}_{n_h:g}"
    source = fortran.folder / f"{name}.f90"
    source.write_text(_fortran_driver(tag, n_h, fortran.species), encoding="utf-8")
    objects = [str(p) for p in fortran.folder.glob("*.o") if p.name != "main.o"]
    exe = fortran.folder / name
    subprocess.run(
        ["gfortran", *FFLAGS, source.name, *objects, "-o", str(exe)],
        cwd=fortran.folder,
        check=True,
        capture_output=True,
        text=True,
    )

    proc = subprocess.run([str(exe)], cwd=fortran.folder, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    final = [float(v) for v in proc.stdout.split()]
    temperature, densities = final[0], dict(zip(fortran.species, final[1:]))

    _check(temperature, densities, tag, n_h)


# --------------------------------------------------------------------------- #
# C++ (rosenbrock_cpp)                                                         #
# --------------------------------------------------------------------------- #

needs_gxx = pytest.mark.skipif(
    not sys.platform.startswith("linux") or shutil.which("g++") is None,
    reason="needs Linux with g++",
)


def _cpp_driver(tag: str, n_h: float, lu: str) -> str:
    """A program solving the benchmark for *tag* at *n_h* with linear solver *lu*
    and printing the status, T, then the densities."""
    densities = "\n".join(
        f'    n[chem::species_index("{name}")] = {value!r};'
        for name, value in _start(n_h).items()
    )
    parameters = "\n".join(
        f"    p.{name} = {value!r};" for name, value in _parameters(CHI[tag]).items()
    )

    return f"""#include <cstdio>
#include "solver.hpp"

int main() {{
    chem::Parameters p;
{parameters}
    double n[chem::nspecs] = {{}};
{densities}
    double e = chem::energy(n, {START_TEMPERATURE!r});
    chem::Options options;
    options.rtol = {RTOL!r};
    options.atol = {ATOL!r};
    options.lu = chem::LinearSolver::{lu};
    const chem::Status status = chem::solve(n, e, {T_END!r}, p, options);
    std::printf("%d %.17e", static_cast<int>(status), chem::temperature(n, e));
    for (int i = 0; i < chem::nspecs; ++i) std::printf(" %.17e", n[i]);
    std::printf("\\n");
}}
"""


@pytest.fixture(scope="module")
def cpp(tmp_path_factory) -> SimpleNamespace:
    """The generated C++, with the benchmark's table functions."""
    folder = generate(
        str(BENCHMARK / "GOW.jet"), tmp_path_factory.mktemp("gow_cpp"), "rosenbrock_cpp"
    )
    shutil.copy(BENCHMARK / "user_functions.hpp", folder / "user_functions.hpp")
    names = re.findall(r'^\s*"([^"]+)",$', (folder / "chemistry.hpp").read_text(), re.M)

    return SimpleNamespace(folder=folder, species=names)


@needs_gxx
@pytest.mark.parametrize("lu", ["sparse", "dense"])
@pytest.mark.parametrize(("tag", "n_h"), CASES)
def test_cpp_equilibrium_matches_the_reference(cpp, tag, n_h, lu):
    name = f"benchmark_{tag}_{n_h:g}_{lu}"
    source = cpp.folder / f"{name}.cpp"
    source.write_text(_cpp_driver(tag, n_h, lu), encoding="utf-8")
    exe = cpp.folder / name
    subprocess.run(
        ["g++", "-std=c++17", "-O2", f"-I{cpp.folder}", str(source), "-o", str(exe)],
        check=True,
        capture_output=True,
        text=True,
    )

    proc = subprocess.run([str(exe)], cwd=cpp.folder, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    status, temperature, *values = [float(v) for v in proc.stdout.split()]
    densities = dict(zip(cpp.species, values))

    assert status == 0, proc.stdout
    _check(temperature, densities, tag, n_h)


# --------------------------------------------------------------------------- #
# C++ (kokkos_ode: header-only-integrators VODE)                               #
# --------------------------------------------------------------------------- #

needs_clang = pytest.mark.skipif(
    not sys.platform.startswith("linux")
    or shutil.which("cmake") is None
    or shutil.which("clang++") is None,
    reason="needs Linux with cmake and clang++ (and network access, or a local "
    "header-only-integrators in FETCHCONTENT_SOURCE_DIR_HEADER_ONLY_INTEGRATORS)",
)

#: This VODE stalls at order 1 below rtol ~ 1e-10, so it runs at the template's 1e-8
KOKKOS_RTOL = 1e-8


def _kokkos_driver(tag: str, n_h: float, parameters: list[str]) -> str:
    """A program solving the benchmark for *tag* at *n_h* with VODE and printing the
    result code, T, then the densities; *parameters* are the generated ones."""
    values = _parameters(CHI[tag])
    densities = "\n".join(
        f'    y[ChemistryODE::species_index("{name}")] = {value!r};'
        for name, value in _start(n_h).items()
    )
    assignments = "\n".join(
        f"    ChemistryODE::params.{name} = {values[name]!r};" for name in parameters
    )

    return f"""#include <cstdio>
#include "chemistry_ode.hpp"
using namespace integrators;

int main() {{
{assignments}
    ChemistryODE::evolve_temperature = true;
    ChemistryODE::state_type y{{}};
{densities}
    y[ChemistryODE::nspecs] = {START_TEMPERATURE!r};
    VODE<ChemistryODE> integrator{{}};
    VODEState<ChemistryODE::neqs> state{{}};
    state.t = 0.0;
    state.tout = {T_END!r};
    state.y = y;
    state.rtol = {KOKKOS_RTOL!r};
    state.atol = {ATOL!r};
    state.max_steps = 1000000;
    state.jacobian_analytic = true;
    ChemistryODE::state_type problem{{}};
    const auto result = integrator.integrate(problem, state);
    std::printf("%d %.17e", static_cast<int>(result), state.y[ChemistryODE::nspecs]);
    for (int i = 0; i < ChemistryODE::nspecs; ++i) std::printf(" %.17e", state.y[i]);
    std::printf("\\n");
}}
"""


@pytest.fixture(scope="module")
def kokkos(tmp_path_factory) -> SimpleNamespace:
    """The generated kokkos_ode C++, with the benchmark's table functions."""
    network = str(BENCHMARK / "GOW.jet")
    folder = generate(network, tmp_path_factory.mktemp("gow_kokkos"), "kokkos_ode")
    shutil.copy(BENCHMARK / "user_functions.hpp", folder / "user_functions.hpp")
    configure = kokkos_build.configure(folder)
    assert configure.returncode == 0, configure.stdout + configure.stderr
    source = (folder / "chemistry_ode.hpp").read_text(encoding="utf-8")
    block = source[source.index("struct ChemistryParameters") : source.index("};")]

    return SimpleNamespace(
        folder=folder,
        include=kokkos_build.include_dir(folder),
        species=re.findall(r'^\s*"([^"]+)",$', source, re.M),
        parameters=re.findall(r"double (\w+) = std::numeric_limits", block),
    )


@needs_clang
@pytest.mark.parametrize(("tag", "n_h"), CASES)
def test_kokkos_equilibrium_matches_the_reference(kokkos, tag, n_h):
    name = f"benchmark_{tag}_{n_h:g}"
    source = kokkos.folder / f"{name}.cpp"
    source.write_text(_kokkos_driver(tag, n_h, kokkos.parameters), encoding="utf-8")
    exe = kokkos.folder / name
    subprocess.run(
        ["clang++", "-std=c++20", "-O2", f"-I{kokkos.folder}", f"-I{kokkos.include}"]
        + [str(source), "-o", str(exe)],
        check=True,
        capture_output=True,
        text=True,
    )

    proc = subprocess.run([str(exe)], cwd=kokkos.folder, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    status, temperature, *values = [float(v) for v in proc.stdout.split()]
    densities = dict(zip(kokkos.species, values))

    assert status == 1, proc.stdout  # IntegratorResult::SUCCESS
    _check(temperature, densities, tag, n_h, AGREEMENT_RTOL_1E_8)


# --------------------------------------------------------------------------- #
# AMReX Microphysics (microphysics: network + its EOS, one-zone VODE)          #
# --------------------------------------------------------------------------- #

needs_microphysics = pytest.mark.skipif(
    not sys.platform.startswith("linux") or not microphysics_cell.available(),
    reason="needs Linux, make, and MICROPHYSICS_HOME and AMREX_HOME set",
)


@pytest.fixture(scope="module")
def microphysics(tmp_path_factory):
    """The one-zone Microphysics test built with the generated network and tables."""
    network = str(BENCHMARK / "GOW.jet")
    folder = generate(network, tmp_path_factory.mktemp("gow_mp"), "microphysics")
    shutil.copy(BENCHMARK / "user_functions.hpp", folder / "user_functions.H")
    workdir = tmp_path_factory.mktemp("gow_mp_cell")
    build = microphysics_cell.build(folder, workdir)
    assert build.returncode == 0, build.stdout[-3000:] + build.stderr[-3000:]

    return workdir


@needs_microphysics
@pytest.mark.parametrize(("tag", "n_h"), CASES)
def test_microphysics_equilibrium_matches_the_reference(microphysics, tag, n_h):
    proc = microphysics_cell.run(
        microphysics,
        _start(n_h),
        _parameters(CHI[tag]),
        f"unit_test.temperature={START_TEMPERATURE!r}",
        f"unit_test.tmax={T_END!r}",
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    success, temperature, densities = microphysics_cell.final_state(proc.stdout)

    assert success
    _check(temperature, densities, tag, n_h, AGREEMENT_RTOL_1E_8)


# --------------------------------------------------------------------------- #
# FLASH (flash: KromeChemistry network + one-zone simulation, in an overlay)   #
# --------------------------------------------------------------------------- #

needs_flash = pytest.mark.skipif(
    not sys.platform.startswith("linux") or not flash_overlay.available(),
    reason="needs Linux, make, mpif90 and FLASH_HOME naming a FLASH checkout",
)


@pytest.fixture(scope="module")
def flash(tmp_path_factory):
    """FLASH's one-zone simulation built with the generated network and tables."""
    folder = generate(
        str(BENCHMARK / "GOW.jet"), tmp_path_factory.mktemp("gow_fl"), "flash"
    )
    unit = folder / "source/physics/sourceTerms/KromeChemistry/KromeChemistryMain/GOW"
    shutil.copy(BENCHMARK / "user_functions.f90", unit / "user_functions.f90")
    home = flash_overlay.overlay(
        folder, tmp_path_factory.mktemp("gow_fl_home") / "f", "GOW"
    )
    build = flash_overlay.build(home, "GOW")
    assert build.returncode == 0, build.stdout[-3000:] + build.stderr[-3000:]

    return home / "obj"


@needs_flash
@pytest.mark.parametrize(("tag", "n_h"), CASES)
def test_flash_equilibrium_matches_the_reference(flash, tag, n_h, tmp_path):
    settings = {f"jaff_{k}": v for k, v in _parameters(CHI[tag]).items()}
    settings |= {"sim_initTemp": START_TEMPERATURE, "tmax": T_END}

    proc = flash_overlay.run(flash, _start(n_h), settings, tmp_path)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    t, temperature, densities = flash_overlay.final_state(tmp_path)

    assert t == pytest.approx(T_END)
    _check(temperature, densities, tag, n_h, AGREEMENT_RTOL_1E_8)
