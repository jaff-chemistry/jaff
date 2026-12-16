# ABOUTME: Builds Nautilus 2.1.4's own rate routines and evaluates kida.uva.2024 with
# ABOUTME: them, writing the reference table tests/fixtures/kida/nautilus_rates.csv.gz
"""Reference rate coefficients of kida.uva.2024 from Nautilus, the code it ships with.

kida.uva.2024 (Wakelam et al. 2024) was released together with the Nautilus
astrochemistry code, whose Fortran turns each row of the network into a rate
coefficient.  This script downloads Nautilus 2.1.4 from PyPI (the sdist,
sha256-checked), compiles its global, input and rate modules with ``gfortran``
together with a small driver, runs Nautilus's own initialisation on the bundled
network and evaluates ``set_work_arrays`` (``set_constant_rates`` +
``set_dependant_rates``) at each temperature of :data:`TEMPERATURES`.

Nothing of Nautilus is changed: the only replaced module is its output module
(``nautilus_io``, which needs NetCDF), by one whose routines do nothing, since
the driver writes no model output.  The run is gas phase only: no grain
network, no self-shielding, fixed physical conditions (:data:`PARAMETERS`,
:data:`ABUNDANCES`).

The table (gzip-compressed CSV) has one line per network row in Nautilus's
order: the KIDA ID, ``itype``, formula, ``Tmin``, ``Tmax``, alpha, beta, gamma
as Nautilus read them, then the rate coefficient at each temperature, all with
17 significant digits.  ``tests/e2e/test_kida_nautilus_rates.py`` compares JAFF
with it.

Nautilus is MIT licensed (Copyright (c) 2016 Valentine Wakelam); publications
using it cite Ruaud et al. (2016, MNRAS 459, 3756).

Usage
-----
::

    python -m jaff._utils.nautilus_kida_rates [--workdir DIR]

Needs ``gfortran`` and network access (PyPI).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]

SDIST_URL = (
    "https://files.pythonhosted.org/packages/45/86/"
    "db814ab11b49787d4c245f7ecae25dc87a36b592f0b4798f773c23df0fc1/"
    "nautilus_astrochem_code-2.1.4.tar.gz"
)
SDIST_SHA256 = "1bf8c9c7f4f2f29b403a82e455d33e18d0a4e40c98343384c6da9831215cec89"

NETWORK = REPO / "networks" / "kida_uva_2024" / "gas_reactions_kida.uva.2024.jet"
FIXTURES = REPO / "tests" / "fixtures" / "kida"
SPECIES = FIXTURES / "gas_species_kida.uva.2024.in"
OUTPUT = FIXTURES / "nautilus_rates.csv.gz"

#: Gas temperatures [K]: below every range (5), range edges and interiors, and
#: above the "not relevant" bound 9999 (20000).
TEMPERATURES = (5.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 5000.0, 20000.0)

#: Fixed physical conditions; the tests evaluate JAFF at the same values.
PARAMETERS = """\
is_3_phase = 0
is_compute_zeta = 0
is_dust_1D = 0
is_grain_reactions = 0
is_h2_adhoc_form = 0
preliminary_test = 0
is_absorption_h2 = 0
is_absorption_co = 0
is_absorption_n2 = 0
is_photodesorb = 0
is_er_cir = 0
structure_type = 0D
spatial_resolution = 1
is_structure_evolution = 0
grain_temperature_type = fixed
initial_gas_density = 2.0E+04
initial_gas_temperature = 1.0E+01
initial_visual_extinction = 2.5E+00
initial_cr_ionisation_rate = 3.0E-17
uv_flux = 1.7E+00
initial_dust_temperature = 1.0E+01
initial_dtg_mass_ratio = 1.0E-02
grain_density = 3.0E+00
grain_radius = 1.0E-05
nb_outputs = 2
start_time = 1.0E+00
stop_time = 1.0E+01
output_type = log
"""

#: Abundances relative to H nuclei: n(H2) / n_H = 0.4 tests the CRP factor.
ABUNDANCES = """\
H           = 2.000000D-01
H2          = 4.000000D-01
He          = 9.000000D-02
"""

#: The 13 elements of the KIDA species file, in its column order (mass in amu).
ELEMENTS = """\
H            1.000
He           4.000
C           12.000
N           14.000
O           16.000
Si          28.000
S           32.000
Fe          56.000
Na          23.000
Mg          24.000
Cl          35.000
P           31.000
F           19.000
"""

#: Nautilus needs a grain species file whose element columns match ELEMENTS.
GRAIN_SPECIES = "JH           0  1  0  0  0  0  0  0  0  0  0  0  0  0\n"

#: Nautilus sources compiled, in dependency order (paths inside the sdist's src/).
SOURCES = (
    "nautilus_global/numerical_types.f90",
    "nautilus_global/utilities.f90",
    "nautilus_global/configuration.f90",
    "nautilus_global/global_variables.f90",
    "git_infos/git_infos.f90",
    None,  # the no-op nautilus_io (IO_STUB)
    "nautilus_core/shielding.f90",
    "nautilus_core/structure.f90",
    "nautilus_core/dust_temperature_module.f90",
    "nautilus_core/input_output.f90",
    "nautilus_core/ode_solver.f90",
    "nautilus_core/nautilus_main.f90",
)

IO_STUB = """\
! No-op stand-in for nautilus_io (NetCDF output): the rate driver writes no output.
module nautilus_io
   implicit none
contains
   subroutine write_species()
   end subroutine write_species
   subroutine write_elemental_abundances(filename, el_abundances)
      use numerical_types
      character(len=*), intent(in) :: filename
      real(double_precision), dimension(:), intent(in) :: el_abundances
   end subroutine write_elemental_abundances
end module nautilus_io
"""

DRIVER = """\
! Nautilus's own initialisation and rate routines at each temperature of
! temperatures.txt; writes every network row and its rate coefficients.
program kida_rates
   use global_variables
   use nautilus_main
   use ode_solver
   implicit none
   integer :: i, j, ios, nt
   real(double_precision) :: temps(100)
   real(double_precision), allocatable :: rates(:, :)

   call initialisation()
   call initialize_work_arrays()

   open (20, file='temperatures.txt', status='old')
   nt = 0
   do
      read (20, *, iostat=ios) temps(nt + 1)
      if (ios /= 0) exit
      nt = nt + 1
   end do
   close (20)

   allocate (rates(nb_reactions, nt))
   do j = 1, nt
      actual_gas_temp = temps(j)
      call set_work_arrays(Y=abundances(1:nb_species, 1))
      rates(:, j) = reaction_rates(1:nb_reactions)
   end do

   open (30, file='conditions.txt')
   write (30, '(es24.16e3)') actual_zeta, actual_av, UV_FLUX, actual_gas_density, &
      abundances(INDH2, 1)
   close (30)
   open (30, file='rates.txt')
   do i = 1, nb_reactions
      write (30, '(3(i6,1x),*(es24.16e3,1x))') REACTION_ID(i), REACTION_TYPE(i), &
         RATE_FORMULA(i), REACTION_TMIN(i), REACTION_TMAX(i), RATE_A(i), RATE_B(i), &
         RATE_C(i), rates(i, :)
   end do
   close (30)
end program kida_rates
"""

COLUMNS = ("id", "itype", "formula", "tmin", "tmax", "alpha", "beta", "gamma")


def _download(dest: Path) -> Path:
    """The Nautilus sdist, checked against :data:`SDIST_SHA256`."""
    data = urllib.request.urlopen(SDIST_URL, timeout=120).read()  # noqa: S310
    digest = hashlib.sha256(data).hexdigest()
    if digest != SDIST_SHA256:
        raise RuntimeError(f"Nautilus sdist sha256 {digest} != {SDIST_SHA256}")

    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        tar.extractall(dest, filter="data")

    return next(dest.glob("nautilus_astrochem_code-*")) / "src"


def _build(src: Path, build: Path) -> Path:
    """Compile :data:`SOURCES` and the driver; the executable's path."""
    build.mkdir()
    (build / "nautilus_io_stub.f90").write_text(IO_STUB, encoding="utf-8")
    (build / "kida_rates.f90").write_text(DRIVER, encoding="utf-8")
    files = [src / s if s else build / "nautilus_io_stub.f90" for s in SOURCES]
    for f in [*files, build / "kida_rates.f90"]:
        subprocess.run(
            ["gfortran", "-O0", "-ffree-line-length-none", "-c", str(f)],
            cwd=build,
            check=True,
        )
    objects = sorted(str(p) for p in build.glob("*.o"))
    subprocess.run(["gfortran", *objects, "-o", "kida_rates"], cwd=build, check=True)

    return build / "kida_rates"


def _run(executable: Path, run: Path) -> tuple[list[str], list[list[str]]]:
    """Run Nautilus in *run*; the conditions and the per-row output fields."""
    run.mkdir()
    inputs = {
        "parameters.in": PARAMETERS,
        "abundances.in": ABUNDANCES,
        "element.in": ELEMENTS,
        "grain_species.in": GRAIN_SPECIES,
        "grain_reactions.in": "",
        "surface_parameters.in": "",
        "activation_energies.in": "",
        "temperatures.txt": "".join(f"{t!r}\n" for t in TEMPERATURES),
    }
    for name, text in inputs.items():
        (run / name).write_text(text, encoding="utf-8")
    shutil.copy(NETWORK, run / "gas_reactions.in")
    shutil.copy(SPECIES, run / "gas_species.in")
    subprocess.run([str(executable)], cwd=run, check=True, stdout=subprocess.DEVNULL)

    conditions = (run / "conditions.txt").read_text(encoding="utf-8").split()
    rows = [
        line.split()
        for line in (run / "rates.txt").read_text(encoding="utf-8").splitlines()
    ]

    return conditions, rows


def _write(conditions: list[str], rows: list[list[str]], output: Path) -> None:
    """The gzip-compressed CSV table, with provenance and conditions in its header."""
    zeta, av, uv, n_h, y_h2 = (float(c) for c in conditions)
    header = [
        "# Rate coefficients of kida.uva.2024 computed by Nautilus 2.1.4",
        f"# (PyPI sdist sha256 {SDIST_SHA256}); made by",
        "# python -m jaff._utils.nautilus_kida_rates.  Gas phase, no shielding.",
        f"# zeta={zeta!r} av={av!r} uv_flux={uv!r} n_H={n_h!r} y_H2={y_h2!r}",
    ]
    text = io.StringIO()
    text.write("\n".join(header) + "\n")
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow([*COLUMNS, *(f"k_{t:g}" for t in TEMPERATURES)])
    for fields in rows:
        ints, floats = fields[:3], fields[3:]
        writer.writerow([*ints, *(repr(float(v)) for v in floats)])

    output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output, "wt", encoding="utf-8", compresslevel=9) as f:
        f.write(text.getvalue())


def main(argv: list[str] | None = None) -> int:
    """Build Nautilus, evaluate the network and write :data:`OUTPUT`."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workdir", type=Path, help="keep the build here")
    args = parser.parse_args(argv)
    if shutil.which("gfortran") is None:
        print("gfortran not found", file=sys.stderr)
        return 1

    with tempfile.TemporaryDirectory() as tmp:
        work = args.workdir or Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        src = _download(work / "sdist")
        executable = _build(src, work / "build")
        conditions, rows = _run(executable, work / "run")
        _write(conditions, rows, OUTPUT)

    print(f"{len(rows)} rows x {len(TEMPERATURES)} temperatures -> {OUTPUT}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
