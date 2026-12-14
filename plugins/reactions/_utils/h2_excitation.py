# ABOUTME: Critical density of vibrationally excited H2 (Visser et al. 2018), shared by
# ABOUTME: the H2 formation (H.H._GRAIN__H2) and H2 photodissociation heating plugins

"""Critical density of excited H2."""

from __future__ import annotations

from typing import TYPE_CHECKING

from sympy import Expr, Float, Integer

from jaff.core.prescription import register

if TYPE_CHECKING:
    from jaff.core.network import Network


@register
def visser2018_critical_density(net: Network, k_photo: Expr) -> Expr:
    """Critical density of vibrationally excited H2, Visser et al. (2018).

    Above it, collisions de-excite H2 (heating the gas) faster than it decays
    radiatively or is photodissociated: ``(A_eff + k_photo) / (γ_H x_H + γ_H2 x_H2)``,
    with the effective radiative decay rate ``A_eff = 2e-7`` s⁻¹ and the H and H2
    collisional de-excitation rate coefficients ``γ``, fits in ``t = 1 + T/1000``.

    Parameters
    ----------
    net : Network
        The network; it must have ``H`` and ``H2``.
    k_photo : Expr
        The H2 photodissociation rate coefficient per molecule (s⁻¹).

    Returns
    -------
    Expr
        The critical H-nuclei density (cm⁻³).
    """
    s = net.symbols
    x_h = s.ndens[net.species.from_name("H").index] / s.n_hnuc
    x_h2 = s.ndens[net.species.from_name("H2").index] / s.n_hnuc
    t = 1 + s.tgas / Float(1e3)
    gamma_h = Integer(10) ** (-11.06 + 0.0555 / t - 2.390 / t**2)
    gamma_h2 = Integer(10) ** (-11.08 - 3.671 / t - 2.023 / t**2)

    return (2e-7 + k_photo) / (gamma_h * x_h + gamma_h2 * x_h2)
