# ABOUTME: $$JAFF CALL functions of the quokka template: the include of the hand-written
# ABOUTME: tables.hpp, the runtime parameters, and the numerical cooling Jacobian

from __future__ import annotations

import textwrap

from jaff.codegen import Codegen, jaffgen_function
from jaff.codegen.templating.conditions import CONDITIONS

#: Symbols read from the burn state (REPLACE of quokka_state in network.hpp)
BURN_STATE = {"c_hat", "G0", "rho_gas"}
#: Names the generated struct already uses, so a parameter cannot take them
RESERVED = {"small_x", "state", "p", "ydot", "jac"}


def _parameters(net) -> list[str]:
    """Free parameters of the network, without those the burn state holds."""
    names = [str(s) for s in net.ode_system(thermal="dedt").parameters]
    names = [name for name in names if name not in BURN_STATE]
    clashes = sorted(RESERVED.intersection(names))
    if clashes:
        raise ValueError(f"network parameters with a name the template uses: {clashes}")

    return names


def _numerical_cooling(net) -> bool:
    """Whether ``jac`` takes the cooling's derivatives by finite differences."""
    return CONDITIONS["NUMERICAL_COOLING"](net, None)


@jaffgen_function
def quokka_tables_include(net) -> str:
    """Include tables.hpp when the network calls functions it does not define."""
    return '#include "tables.hpp"' if net.symbols.applied_functions else ""


@jaffgen_function
def quokka_declare_parameters(net) -> str:
    """One ``Params`` member per parameter; NAN marks a parameter not set yet."""
    return "\n".join(f"amrex::Real {name} = NAN;" for name in _parameters(net))


@jaffgen_function
def quokka_read_parameters(net) -> str:
    """Read every parameter from ``network.<name>``; ``get`` stops if one is missing."""
    return "\n".join(f'pp.get("{name}", p.{name});' for name in _parameters(net))


@jaffgen_function
def quokka_local_parameters(net) -> str:
    """Local copies of the parameters, under the names the expressions use."""
    return "\n".join(
        f"[[maybe_unused]] const amrex::Real {name} = p.{name};"
        for name in _parameters(net)
    )


@jaffgen_function
def quokka_begin_jacobian(net) -> str:
    """Leave ``jac`` out of the compiled code without an analytic Jacobian."""
    if net.config.analytic_jacobian:
        return ""

    return (
        "// [network] analytic_jacobian = false: there is no jac, so the problem must set\n"
        "// Microphysics_Traits::analytic_jacobian = false.\n"
        "#if 0"
    )


@jaffgen_function
def quokka_end_jacobian(net) -> str:
    """Close :func:`quokka_begin_jacobian`."""
    return "" if net.config.analytic_jacobian else "#endif"


@jaffgen_function
def quokka_cooling_includes(net) -> str:
    """Headers of :func:`quokka_cooling_jacobian`."""
    if not _numerical_cooling(net):
        return ""

    return "#include <limits> // the step of the finite differences\n\n#include <AMReX_Algorithm.H>"


@jaffgen_function
def quokka_add_cooling_jacobian(net) -> str:
    """Add what the analytic entries leave out (see :func:`quokka_cooling_jacobian`)."""
    if not _numerical_cooling(net):
        return ""

    return (
        "// the heating and cooling not tied to a reaction, which the entries above leave out\n"
        "add_cooling_jacobian(state, p, jac);"
    )


COOLING_JACOBIAN = """\
/// The heating minus cooling not tied to a reaction [erg cm^-3 s^-1].
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static auto heating_cooling_rate(const BurnT &state, [[maybe_unused]] const Params &p) -> amrex::Real
{{
{parameters}
{cooling}
}}

/// Add to jac, whose energy is still the volumetric E, the derivatives of heating_cooling_rate by forward differences in T
/// and in the species it depends on. At fixed E the temperature follows the species:
/// dX/dn_j|_E = dX/dn_j|_T + (dX/dT) (dT/dn_j), and dX/dE = (dX/dT) (dT/dE).
template <typename BurnT, typename MatrixType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void add_cooling_jacobian(const BurnT &state, const Params &p, MatrixType &jac)
{{
	// dT/dn_j at fixed E for each species, then dT/dE, from the EOS
	amrex::GpuArray<amrex::Real, NumSpec + 1> dT{{}};
{gradient}
	// A species step is relative to that species: one relative to the total density would change a trace species by a
	// large fraction. It is at least epsilon times the total density, so that a species at zero still gets a step.
	const amrex::Real eps = std::numeric_limits<amrex::Real>::epsilon();
	const amrex::Real rel_step = std::sqrt(eps);
	amrex::Real ntot = 0.0;
	for (int j = 0; j < NumSpec; ++j) {{
		ntot += std::abs(state.xn[j]);
	}}
	const amrex::Real x0 = heating_cooling_rate(state, p);
	BurnT s = state;
	for (const int j : {{{species}}}) {{
		s.xn[j] = state.xn[j] + rel_step * amrex::max(std::abs(state.xn[j]), eps * ntot);
		jac(NumSpec, j) += (heating_cooling_rate(s, p) - x0) / (s.xn[j] - state.xn[j]);
		s.xn[j] = state.xn[j];
	}}
	s.T = state.T * (1.0 + rel_step);
	const amrex::Real dX_dT = (heating_cooling_rate(s, p) - x0) / (s.T - state.T);
	for (int j = 0; j <= NumSpec; ++j) {{
		jac(NumSpec, j) += dX_dT * dT[j];
	}}
}}
"""


@jaffgen_function
def quokka_cooling_jacobian(net) -> str:
    """The cooling rate, and its derivatives by forward differences, as two functions."""
    if not _numerical_cooling(net):
        return ""

    symbols = net.thermodynamics.dEdt_extra.volumetric.free_symbols
    names = {str(getattr(s, "base", s)) for s in symbols}
    radiation = sorted(names & {"photden", "radeden", "rflux"})
    if radiation:
        raise ValueError(
            "cooling_jacobian = 'numerical' differentiates by the species and the "
            f"temperature only, but the heating and cooling depends on {radiation}"
        )

    cg = Codegen(net, lang="cxx")
    cooling = cg.get_indexed_heating_cooling()
    gradient = cg.get_indexed_temperature_gradient()
    ndens = net.symbols.ndens
    species = [i for i in range(net.species.count) if ndens[i] in symbols]

    return COOLING_JACOBIAN.format(
        parameters=_indent(quokka_local_parameters(net)),
        cooling=_statements(cooling, "return {expr};"),
        gradient=_statements(gradient, "dT[{i}] = {expr};"),
        species=", ".join(map(str, species)),
    )


def _statements(printed, statement: str) -> str:
    """The CSE temporaries of *printed*, then *statement* for each expression."""
    lines = [
        f"const amrex::Real cse{i} = {expr};" for [i], expr in printed["extras"]["cse"]
    ]
    lines += [statement.format(i=i, expr=expr) for [i], expr in printed["expressions"]]

    return _indent("\n".join(lines))


def _indent(text: str) -> str:
    return textwrap.indent(text, "\t")
