# ABOUTME: The quokka template (network.hpp for Quokka's burner): its contents, and its
# ABOUTME: rhs and Jacobian compiled against AMReX stand-ins and checked numerically
"""End-to-end tests of the generated Quokka network (``quokka``).

``network.hpp`` is compiled on the CPU against the stand-in AMReX headers of
``tests/fixtures/quokka_amrex``. Its ``rhs`` is compared with JAFF's symbolic
system, and its ``jac`` with central differences of ``rhs`` in Quokka's state: the
densities, the specific internal energy e at a fixed mass density, and the photon
density and flux of each band. Table functions are stubs that return 1.
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import sympy as sp

from jaff import Network
from tests._paths import FIXTURES_DIR, REPO_ROOT
from tests.helpers.jaffgen_run import run_jaffgen

needs_compiler = pytest.mark.skipif(
    sys.platform == "win32" or shutil.which("g++") is None, reason="needs g++"
)

RADIATION = """
[network.radiation]
bands = [13.6, 24.6, "inf"]
profile_index = [0, 1]
mode = "nph"
c = "c_hat"
"""
H_PHOTO = REPO_ROOT / "networks" / "h_photoionization" / "h_photo.jet"
NETWORKS = {
    "h_photo": (H_PHOTO, RADIATION),
    "COthin": (REPO_ROOT / "networks" / "COthin" / "react_COthin.jet", ""),
    "GOW": (FIXTURES_DIR / "GOW_benchmark" / "GOW.jet", ""),
    "GOW_numerical_cooling": (
        FIXTURES_DIR / "GOW_benchmark" / "GOW.jet",
        'cooling_jacobian = "numerical"\n',
    ),
}
VALUES = {"crate": 1e-16, "d2g": 0.01, "gradv": 1e-14, "tdust": 20.0, "vdisp": 1e5}
C_HAT = 3e9
TEMPERATURE = 1000.0
K_B = 1.380649e-16

DRIVER = """
#include <cstdio>
#include "network.hpp"
using Net = quokka::networks::TestNet;
constexpr int nspec = Net::NumSpec;
constexpr int nrad = 2 * Net::NumChemBands;
constexpr int neq = nspec + 1 + nrad;
struct Burn { double xn[nspec]; double rn[nrad + 1]; double T, rho, e, c_hat; };
struct Matrix {
  double a[neq][neq] = {};
  double &operator()(int i, int j) { return a[i][j]; }
};
// Ideal gas at fixed rho: T from e and the densities
void set_temperature(Burn &s) {
  const auto gamma = Net::SpeciesGamma();
  double cv = 0.0;
  for (int i = 0; i < nspec; ++i) { cv += s.xn[i] * K_B / (gamma[i] - 1.0); }
  s.T = s.rho * s.e / cv;
}
double &variable(Burn &s, int j) {
  return j < nspec ? s.xn[j] : (j == nspec ? s.e : s.rn[j - nspec - 1]);
}
int main() {
  PARAMETERS
  const auto p = Net::Parameters();
  const auto mass = Net::SpeciesMass();
  const auto gamma = Net::SpeciesGamma();
  Burn s{};
  s.c_hat = C_HAT;
  double cv = 0.0;
  for (int i = 0; i < nspec; ++i) {
    s.xn[i] = 1.0 + 0.1 * i;
    s.rho += mass[i] * s.xn[i];
    cv += s.xn[i] * K_B / (gamma[i] - 1.0);
  }
  s.e = cv * TEMPERATURE / s.rho;
  for (int i = 0; i < nrad; ++i) { s.rn[i] = 0.5 + 0.1 * i; }
  set_temperature(s);
  double ydot[neq] = {};
  Net::rhs(s, p, ydot);
  for (double v : ydot) { std::printf("%.17g ", v); }
  std::printf("%.17g\\n", s.rho);
  Matrix jac;
  Net::jac(s, p, jac);
  for (int j = 0; j < neq; ++j) {
    const double h = 1e-5 * variable(s, j);
    Burn hi = s, lo = s;
    variable(hi, j) += h;
    variable(lo, j) -= h;
    set_temperature(hi);
    set_temperature(lo);
    double up[neq] = {}, down[neq] = {};
    Net::rhs(hi, p, up);
    Net::rhs(lo, p, down);
    // scaled to d ydot / d ln y, comparable along a row
    for (int i = 0; i < neq; ++i) {
      std::printf("%.17g %.17g\\n", jac(i, j) * variable(s, j),
                  (up[i] - down[i]) / (2.0 * h) * variable(s, j));
    }
  }
}
"""


def _generate(network: Path, radiation: str, tmp: Path) -> SimpleNamespace:
    config = tmp / "jaffgen.toml"
    config.write_text(
        '[network]\nlabel = "TestNet"\n' + radiation,
        encoding="utf-8",
    )
    options = dict.fromkeys(
        ("label", "funcfile", "duplicate_policy", "expand_nuclei", "strict")
        + ("network_config", "indir", "files")
    )
    folder = run_jaffgen(
        SimpleNamespace(
            network=str(network),
            config=str(config),
            outdir=str(tmp / "out"),
            template="quokka",
            **options,
        )
    ).output_dir

    return SimpleNamespace(
        net=Network(str(network), config=str(config)),
        folder=folder,
        header=(folder / "network.hpp").read_text(encoding="utf-8"),
    )


@pytest.fixture(scope="module", params=list(NETWORKS))
def generated(request, tmp_path_factory) -> SimpleNamespace:
    network, radiation = NETWORKS[request.param]
    return _generate(network, radiation, tmp_path_factory.mktemp(request.param))


def _parameters(net: Network) -> list[str]:
    names = map(str, net.ode_system(thermal="dedt").parameters)
    return [name for name in names if name != "c_hat"]


def _write_tables(generated: SimpleNamespace) -> None:
    """tables.hpp: every function the network calls is 1, its derivatives 0."""
    lines = ["#pragma once", "namespace quokka::networks {"]
    arities = {
        c.func.__name__: len(c.args) for c in generated.net.symbols.applied_functions
    }
    for name, nargs in arities.items():
        arguments = ", ".join(["double"] * nargs)
        lines.append(f"inline double {name}({arguments}) {{ return 1.0; }}")
        for i in range(nargs):
            lines.append(
                f"inline double {name}_partial_{i}({arguments}) {{ return 0.0; }}"
            )
    (generated.folder / "tables.hpp").write_text("\n".join([*lines, "}"]) + "\n")


def _run(generated: SimpleNamespace, parameters: list[str]):
    _write_tables(generated)
    setting = "\n".join(
        f'amrex::ParmParse::table["network.{n}"] = {VALUES.get(n, 1.0)!r};'
        for n in parameters
    )
    source = DRIVER.replace("PARAMETERS", setting).replace("C_HAT", repr(C_HAT))
    source = source.replace("TEMPERATURE", repr(TEMPERATURE)).replace("K_B", repr(K_B))
    path = generated.folder / "driver.cpp"
    path.write_text(source, encoding="utf-8")
    exe = generated.folder / "driver"
    build = subprocess.run(
        ["g++", "-std=c++20", "-O1"]
        + [f"-I{FIXTURES_DIR / 'quokka_amrex'}", str(path), "-o", str(exe)],
        capture_output=True,
        text=True,
    )
    assert build.returncode == 0, build.stderr[-3000:]

    return subprocess.run([str(exe)], capture_output=True, text=True)


def _symbolic_rhs(net: Network) -> np.ndarray:
    """JAFF's own rhs at the driver's state; the energy row is dE/dt per volume."""
    system = net.ode_system(thermal="dedt", radiation=net.radiation is not None)
    values = {"tgas": TEMPERATURE, "c_hat": C_HAT}
    values |= {n: VALUES.get(n, 1.0) for n in _parameters(net)}

    def value(expr) -> float:
        at = {}
        for atom in expr.atoms(sp.Indexed):
            i = int(atom.indices[0])
            offset = {"nden": 1.0 + 0.1 * i, "photden": 0.5 + 0.2 * i}
            at[atom] = offset.get(str(atom.base), 0.6 + 0.2 * i)
        for call in expr.atoms(sp.core.function.AppliedUndef):
            at[call] = 1.0
        expr = expr.xreplace(at)
        return float(expr.subs({s: values[str(s)] for s in expr.free_symbols}))

    return np.array([value(sp.sympify(e)) for e in system.rhs])


def test_writes_only_the_header(generated):
    names = {p.name for p in generated.folder.iterdir()}

    assert "network.hpp" in names
    assert "jaffgen_template_functions.py" not in names


def test_open_band_edge_and_spectral_indices(tmp_path):
    header = _generate(H_PHOTO, RADIATION, tmp_path).header

    assert "return {{13.6, 24.6, INFINITY}};" in header
    assert "return {{0.0, 1.0}};" in header
    assert "NumChemBands = 2;" in header


def test_parameters_leave_out_the_burn_state(generated):
    declared = re.findall(r"amrex::Real (\w+) = NAN;", generated.header)

    assert declared == _parameters(generated.net)
    assert "c_hat" not in declared


def test_tables_are_included_only_when_called(generated):
    called = bool(generated.net.symbols.applied_functions)

    assert ('#include "tables.hpp"' in generated.header) == called


def test_a_parameter_named_like_a_template_variable_is_an_error(tmp_path):
    network = tmp_path / "clash.dat"
    network.write_text("H+ + e- -> H [10,1e4] 1e-10*small_x\n", encoding="utf-8")

    with pytest.raises(Exception, match="small_x"):
        _generate(network, "", tmp_path)


@needs_compiler
def test_rhs_and_jacobian(generated):
    run = _run(generated, _parameters(generated.net))
    assert run.returncode == 0, run.stderr
    first, *rest = run.stdout.splitlines()
    *ydot, rho = map(float, first.split())
    expected = _symbolic_rhs(generated.net)
    expected[generated.net.species.count] /= rho

    np.testing.assert_allclose(ydot, expected, rtol=1e-9)

    n = len(ydot)
    pairs = np.array([[float(v) for v in line.split()] for line in rest])
    jac, differences = pairs.reshape(n, n, 2).transpose(2, 1, 0)
    # Each row relative to its largest entry: differences lose the small ones
    scale = np.abs(jac).max(axis=1, keepdims=True)
    assert np.isfinite(jac).all()
    assert (np.abs(jac - differences) <= 1e-6 * scale).all()


def _cooling_network(tmp: Path, rate: str) -> Path:
    """A one-reaction network whose .jfunc cools by *rate*."""
    network = tmp / "net.jet"
    network.write_text("H+ + E -> H [] 2.6e-13*boost\n", encoding="utf-8")
    network.with_suffix(".jfunc").write_text(
        f"@function heatingCoolingRate(tgas, n_H, G0)\n    @return {rate}\n",
        encoding="utf-8",
    )

    return network


def test_state_variables_are_read_from_the_burn_state(tmp_path):
    network = _cooling_network(tmp_path, "-1e-27*G0*n_H*tgas")
    header = _generate(
        network, 'state_variables = { G0 = "fuv", boost = "boost" }\n', tmp_path
    ).header

    assert "const amrex::Real G0 = state.fuv;" in header
    assert "const amrex::Real boost = state.boost;" in header
    assert "NAN;" not in header


def test_state_variables_as_a_list_keep_their_names(tmp_path):
    network = _cooling_network(tmp_path, "-1e-27*G0*n_H*tgas")
    header = _generate(network, 'state_variables = ["G0"]\n', tmp_path).header

    assert "const amrex::Real G0 = state.G0;" in header
    assert re.findall(r"amrex::Real (\w+) = NAN;", header) == ["boost"]


def test_an_unknown_state_variable_is_an_error(tmp_path):
    network = _cooling_network(tmp_path, "-1e-27*G0*n_H*tgas")

    with pytest.raises(Exception, match="chi"):
        _generate(network, 'state_variables = ["chi"]\n', tmp_path)


def test_numerical_cooling_must_not_depend_on_the_radiation(tmp_path):
    network = _cooling_network(tmp_path, "1e-27*G0*n_H*photden[0]")
    config = 'cooling_jacobian = "numerical"\n' + RADIATION

    with pytest.raises(Exception, match="photden"):
        _generate(network, config, tmp_path)


def test_numerical_cooling_without_a_cooling_term_changes_nothing(tmp_path):
    header = _generate(H_PHOTO, 'cooling_jacobian = "numerical"\n', tmp_path).header

    assert "heating_cooling_rate" not in header


@needs_compiler
def test_without_an_analytic_jacobian_there_is_no_jac(tmp_path):
    network = _cooling_network(tmp_path, "-1e-27*G0*n_H*tgas")
    config = 'analytic_jacobian = false\ncooling_jacobian = "numerical"\n'
    folder = _generate(network, config, tmp_path).folder
    (folder / "has_jac.cpp").write_text(
        """#include "network.hpp"
using Net = quokka::networks::TestNet;
struct Burn { double xn[Net::NumSpec]; double T, rho; };
struct Matrix { double &operator()(int, int); };
template <class N>
concept HasJac = requires(Burn b, Matrix m) { N::jac(b, N::Parameters(), m); };
static_assert(!HasJac<Net>);
void f(const Burn &b, double *y) { Net::rhs(b, Net::Parameters(), y); }
""",
        encoding="utf-8",
    )
    build = subprocess.run(
        ["g++", "-std=c++20", "-fsyntax-only"]
        + [f"-I{FIXTURES_DIR / 'quokka_amrex'}", str(folder / "has_jac.cpp")],
        capture_output=True,
        text=True,
    )

    assert build.returncode == 0, build.stderr[-3000:]


@needs_compiler
def test_a_missing_parameter_stops_the_run(tmp_path):
    network, radiation = NETWORKS["COthin"]
    run = _run(_generate(network, radiation, tmp_path), ["av", "crate"])

    assert run.returncode != 0
    assert "network.tdust" in run.stderr
