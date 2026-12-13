# ABOUTME: End-to-end smoke test: every built-in jaffgen template renders the GOW network
# ABOUTME: Numeric golden comparisons live in test_codegen_golden.py

from pathlib import Path
from types import SimpleNamespace

import pytest

from jaff.cli import JaffGen


def _jaffgen(network_path, template, outdir, config=None):
    """Drive the ``jaffgen`` engine in-process (same path as the CLI).

    All CLI options default to ``None`` except the ones supplied here, matching
    ``jaffgen --network <net> --template <name> --outdir <dir>``.
    """
    args = SimpleNamespace(
        network=str(network_path),
        config=str(config or FIXTURE_CONFIG),
        label=None,
        funcfile=None,
        duplicate_policy=None,
        expand_nuclei=None,
        errors=None,
        network_config=None,
        outdir=str(outdir),
        indir=None,
        files=None,
        template=template,
    )
    JaffGen(args)


REPO = Path(__file__).resolve().parent.parent
FIXTURE_CONFIG = Path(__file__).parent / "fixtures" / "jaffgen.toml"
GOW = REPO / "networks" / "GOW" / "GOW.jet"
# Built-in template collections; each file names its language ($$JAFF LANG or extension).
ALL_TEMPLATES = [
    "python_solve_ivp",
    "microphysics",
    "quokka",
    "fortran_dlsodes",
    "kokkos_ode",
]


def test_quokka_differentiates_the_cooling_numerically(tmp_path):
    """With cooling_jacobian = "numerical", the quokka jac adds finite differences of
    heating_cooling_rate, one call per species the term depends on."""
    config = tmp_path / "jaffgen.toml"
    config.write_text(
        '[network]\ncooling_jacobian = "numerical"\n\n' + FIXTURE_CONFIG.read_text()
    )
    _jaffgen(GOW, template="quokka", outdir=tmp_path, config=config)
    code = (tmp_path / "network.hpp").read_text()
    assert code.count("#if 1 // NOLINT") >= 3
    assert "add_cooling_jacobian(state, p, jac);" in code
    assert code.count("+= CoolingSpeciesDerivative(") >= 1


# --------------------------------------------------------------------------- #
# GOW generates for every template                                           #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("template", ALL_TEMPLATES)
def test_gow_generates_for_all_templates(template, tmp_path):
    """The GOW network builds without error and emits non-empty files."""
    _jaffgen(GOW, template=template, outdir=tmp_path)
    files = [p for p in tmp_path.iterdir() if p.is_file()]
    assert files, f"template {template} produced no files"
    assert all(p.stat().st_size > 0 for p in files), f"empty output file for {template}"


def test_quokka_reads_state_variables_from_the_burn_state_and_can_drop_jac(tmp_path):
    """With state_variables and analytic_jacobian = false, the quokka template reads
    the state variables from the burn state, not from Params, and has no jac."""
    config = tmp_path / "jaffgen.toml"
    config.write_text(
        '[network]\nstate_variables = ["crate"]\nanalytic_jacobian = false\n\n'
        + FIXTURE_CONFIG.read_text()
    )
    _jaffgen(GOW, template="quokka", outdir=tmp_path, config=config)
    code = (tmp_path / "network.hpp").read_text()
    assert "const amrex::Real crate = state.crate;" in code
    assert "p.crate" not in code
    assert "#if 0 // NOLINT" in code
