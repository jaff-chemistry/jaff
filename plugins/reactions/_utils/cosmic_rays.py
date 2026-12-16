# ABOUTME: Cosmic-ray ionization helpers shared by the H and H2 plugins: secondaries per
# ABOUTME: primary (GL74), heat per primary in H (DM72) and H2 (K14); registered helpers

"""Secondary cosmic-ray ionizations and cosmic-ray heating."""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable

from sympy import Expr, Float, Integer, Piecewise, log

from jaff.core.prescription import register

if TYPE_CHECKING:
    from jaff.core.network import Network


@register
def glassgold_langer_1974_secondary_factor(net: Network) -> Expr:
    """Total over primary cosmic-ray ionizations of H, Glassgold & Langer (1974).

    The fast electron of a primary ionization ionizes further atoms and molecules:
    ``2.3 x_H2 + 1.5 x_H``, with ``x`` the abundance per H nucleus, so 1.5 in atomic
    gas and 1.15 in fully molecular gas (``x_H2 = 0.5``).

    Parameters
    ----------
    net : Network
        The network; it must have ``H`` and ``H2``.

    Returns
    -------
    Expr
        The ratio of total to primary ionizations (dimensionless).
    """
    s = net.symbols
    x_h = s.ndens[net.species.from_name("H").index] / s.n_hnuc
    x_h2 = s.ndens[net.species.from_name("H2").index] / s.n_hnuc

    return 2.3 * x_h2 + 1.5 * x_h


@register
def glassgold_2012_krumholz_2014_heat_h2(net: Network) -> Expr:
    """Heat per primary cosmic-ray ionization of H2, Krumholz (2014) fit to Glassgold+ 2012.

    The energy the primary electron and its secondaries leave in the gas rises with
    density, as collisions de-excite more of the H2 they excite: 10 eV below
    ``n_H = 1e2`` cm⁻³ to 18 eV above ``1e10``, piecewise linear in ``log10 n_H``.

    Parameters
    ----------
    net : Network
        The network.

    Returns
    -------
    Expr
        The heat per primary ionization (eV).
    """
    logn = log(net.symbols.n_hnuc, 10)

    return Piecewise(
        (Float(10), logn < 2),
        (10 + 3 * (logn - 2) / 2, (logn >= 2) & (logn < 4)),
        (13 + 4 * (logn - 4) / 3, (logn >= 4) & (logn < 7)),
        (17 + (logn - 7) / 3, (logn >= 7) & (logn < 10)),
        (Float(18), True),
    )


#: ``secondary_ionizations`` setting of the heating plugins -> ionizations per primary
#: the reaction's rate coefficient counts, divided out of the heat per primary.
SECONDARY_IONIZATIONS: dict[str, Callable[[Network], Expr]] = {
    "glassgold_langer_1974": glassgold_langer_1974_secondary_factor,
    "none": lambda net: Integer(1),
}


@register
def dalgarno_mccray_1972_heat_h(net: Network) -> Expr:
    """Heat per primary cosmic-ray ionization of H, Dalgarno & McCray (1972).

    The fast electron loses more of its energy to heat, by Coulomb collisions with
    free electrons, the more ionized the gas: ``6.5 + 26.4 sqrt(x_e / (x_e + 0.07))``,
    with ``x_e`` the electron abundance per H nucleus.

    Parameters
    ----------
    net : Network
        The network; it must have ``e-``.

    Returns
    -------
    Expr
        The heat per primary ionization (eV).
    """
    s = net.symbols
    x_e = s.ndens[net.species.from_name("e-").index] / s.n_hnuc

    return 6.5 + 26.4 * (x_e / (x_e + 0.07)) ** 0.5
