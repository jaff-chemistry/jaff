# ABOUTME: $$JAFF CALL functions of the quokka template: the include of the hand-written
# ABOUTME: tables.hpp, and the runtime parameters (Quokka's burn state holds c_hat)

from __future__ import annotations

from jaff.codegen import jaffgen_function

#: Names the generated struct already uses, so a parameter cannot take them
RESERVED = {"small_x", "state", "p", "ydot", "jac"}


def _parameters(net) -> list[str]:
    """Free parameters of the network, without ``c_hat``, which the burn state holds."""
    names = [str(s) for s in net.ode_system(thermal="dedt").parameters]
    names = [name for name in names if name != "c_hat"]
    clashes = sorted(RESERVED.intersection(names))
    if clashes:
        raise ValueError(f"network parameters with a name the template uses: {clashes}")

    return names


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
