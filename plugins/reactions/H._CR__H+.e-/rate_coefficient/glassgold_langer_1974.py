# ABOUTME: Cosmic-ray ionization of H with secondary ionizations, Glassgold & Langer (1974)
# ABOUTME: (rate_coefficient.type = "glassgold_langer_1974"), bound to H._CR__H+.e-

"""
Cosmic-ray ionization of H including secondary ionizations, Glassgold & Langer (1974).
Glassgold, A. E. & Langer, W. D. 1974, ApJ, 186, 859.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from sympy import Expr

from jaff.core.reaction.rate_coefficient import RateCoefficientFunction, register

from ..._utils import glassgold_langer_1974_secondary_factor  # ty: ignore[unresolved-import]

if TYPE_CHECKING:
    from jaff.core.reaction import Reaction


@register
class GlassgoldLanger1974(RateCoefficientFunction):
    """H is ionized at the primary rate ``crate`` times ``2.3 x_H2 + 1.5 x_H``.

    ``crate`` is the primary cosmic-ray ionization rate per H; the factor counts the
    secondary ionizations by the primary's fast electron
    (``type = "glassgold_langer_1974"``).
    """

    name = "glassgold_langer_1974"
    reaction = "H._CR__H+.e-"

    def rate_coefficient(self, reaction: Reaction) -> Expr:
        net = reaction.net

        return glassgold_langer_1974_secondary_factor(net) * net.symbols.crate
