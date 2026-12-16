# ABOUTME: Cosmic-ray ionization of H2 with secondary ionizations, Glassgold & Langer (1974)
# ABOUTME: (rate_coefficient.type = "glassgold_langer_1974"), bound to H2._CR__H2+.e-

"""
Cosmic-ray ionization of H2 including secondary ionizations, Glassgold & Langer (1974).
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
    """H2 is ionized at twice the primary rate ``crate`` times ``2.3 x_H2 + 1.5 x_H``.

    ``crate`` is the primary cosmic-ray ionization rate per H, so twice it per H2; the
    factor counts the secondary ionizations by the primary's fast electron
    (``type = "glassgold_langer_1974"``).
    """

    name = "glassgold_langer_1974"
    reaction = "H2._CR__H2+.e-"

    def rate_coefficient(self, reaction: Reaction) -> Expr:
        net = reaction.net

        # 2 crate first: 2 times a sum alone would be distributed over its terms
        return 2 * net.symbols.crate * glassgold_langer_1974_secondary_factor(net)
