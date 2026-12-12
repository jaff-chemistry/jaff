# ABOUTME: Gas heating by cosmic-ray ionization of H2, Krumholz (2014) fit to Glassgold+ 2012
# ABOUTME: (energy_change.type = "glassgold_2012_krumholz_2014"), bound to H2._CR__H2+.e-

"""
Heating by cosmic-ray ionization of H2, Glassgold et al. (2012) as fit by Krumholz (2014).
Glassgold, A. E., Galli, D. & Padovani, M. 2012, ApJ, 756, 157.
Krumholz, M. R. 2014, MNRAS, 437, 1662 (DESPOTIC).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Literal, cast

from sympy import Expr, Integer

from jaff.physics.thermodynamics.energy_change import (
    EnergyChangeFunction,
    EnergyChangeParams,
    register,
)
from jaff.physics.units import eV_to_erg

from ..._utils import (  # ty: ignore[unresolved-import]
    glassgold_2012_krumholz_2014_heat_h2,
    glassgold_langer_1974_secondary_factor,
)

if TYPE_CHECKING:
    from jaff.core.network import Network
    from jaff.core.reaction import Reaction

#: ``secondary_ionizations`` setting -> ionizations per primary counted by the rate.
SECONDARY_IONIZATIONS: dict[str, Callable[[Network], Expr]] = {
    "glassgold_langer_1974": glassgold_langer_1974_secondary_factor,
    "none": lambda net: Integer(1),
}


class Glassgold2012Krumholz2014Params(EnergyChangeParams):
    """Settings of the Glassgold et al. (2012) / Krumholz (2014) H2 cosmic-ray heating.

    Attributes
    ----------
    secondary_ionizations : str
        Secondary ionizations the reaction's rate coefficient counts, divided out so
        the heat is deposited once per primary: ``"glassgold_langer_1974"`` (the rate
        is the primary rate times ``2.3 x_H2 + 1.5 x_H``, as GOW's) or ``"none"``
        (the rate counts primaries only).
    """

    secondary_ionizations: Literal["glassgold_langer_1974", "none"] = (
        "glassgold_langer_1974"
    )


@register
class Glassgold2012Krumholz2014(EnergyChangeFunction):
    """Each primary cosmic-ray ionization of H2 heats the gas by 10-18 eV.

    The heat rises with density (Krumholz 2014's fit to Glassgold et al. 2012),
    divided by the ionizations per primary the rate counts
    (``type = "glassgold_2012_krumholz_2014"``).
    """

    name = "glassgold_2012_krumholz_2014"
    reaction = "H2._CR__H2+.e-"

    @staticmethod
    def config_model() -> type[Glassgold2012Krumholz2014Params]:
        return Glassgold2012Krumholz2014Params

    def energy_change(self, reaction: Reaction) -> Expr:
        params = cast(Glassgold2012Krumholz2014Params, self.params(reaction))
        net = reaction.net
        per_primary = SECONDARY_IONIZATIONS[params.secondary_ionizations](net)

        return eV_to_erg(glassgold_2012_krumholz_2014_heat_h2(net)) / per_primary
