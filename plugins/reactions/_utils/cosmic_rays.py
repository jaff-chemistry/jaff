# ABOUTME: Secondary ionizations per primary cosmic-ray ionization (Glassgold & Langer
# ABOUTME: 1974), shared by the H and H2 cosmic-ray ionization plugins

"""Secondary cosmic-ray ionizations."""

from __future__ import annotations

from typing import TYPE_CHECKING

from sympy import Expr

if TYPE_CHECKING:
    from jaff.core.network import Network


def glassgold_langer_1974_secondary_factor(net: Network) -> Expr:
    """Total over primary cosmic-ray ionizations of H, Glassgold & Langer (1974).

    The fast electron of a primary ionization ionizes further atoms and molecules,
    1.5 per primary in atomic gas and 2.3 in molecular gas:
    ``2.3 x_H2 + 1.5 x_H``, with ``x`` the abundance per H nucleus.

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
