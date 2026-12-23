# ABOUTME: Conditions $$JAFF IF can test, by name: each reads the network (and codegen)
# ABOUTME: An unknown name is an error, so a misspelt condition never drops code silently

from __future__ import annotations

from typing import TYPE_CHECKING, Callable

if TYPE_CHECKING:
    from ...core.network.network import Network
    from ..codegen import Codegen

__all__ = ["CONDITIONS"]

CONDITIONS: dict[str, Callable[[Network, Codegen | None], bool]] = {
    "RADIATION": lambda net, cg: net.config.radiation is not None,
    "DUST": lambda net, cg: net.config.dust is not None,
    "ANALYTIC_JACOBIAN": lambda net, cg: net.config.analytic_jacobian,
    "NUMERICAL_COOLING": lambda net, cg: (
        net.config.analytic_jacobian
        and net.config.cooling_jacobian == "numerical"
        and not net.thermodynamics.dEdt_extra.volumetric.is_zero
    ),
}
"""``$$JAFF IF`` conditions by name: ``RADIATION`` when the network has a
``[network.radiation]`` table, ``DUST`` when it has a ``[network.dust]`` table, ``ANALYTIC_JACOBIAN`` unless ``analytic_jacobian = false``,
``NUMERICAL_COOLING`` when the analytic Jacobian leaves out a heating and cooling term
that generated code differentiates numerically (``cooling_jacobian = "numerical"``)."""
