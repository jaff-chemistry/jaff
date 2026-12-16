# ABOUTME: Gas heating by cosmic-ray ionization of H, Dalgarno & McCray (1972)
# ABOUTME: (energy_change.type = "dalgarno_mccray_1972"), bound to H._CR__H+.e-

"""
Heating by cosmic-ray ionization of H, Dalgarno & McCray (1972).
Dalgarno, A. & McCray, R. A. 1972, ARA&A, 10, 375.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, cast

from sympy import Expr

from jaff.physics.thermodynamics.energy_change import (
    EnergyChangeFunction,
    EnergyChangeParams,
    register,
)
from jaff.physics.units import eV_to_erg

from ..._utils import (  # ty: ignore[unresolved-import]
    SECONDARY_IONIZATIONS,
    dalgarno_mccray_1972_heat_h,
)

if TYPE_CHECKING:
    from jaff.core.reaction import Reaction


class DalgarnoMcCray1972Params(EnergyChangeParams):
    """Settings of the Dalgarno & McCray (1972) H cosmic-ray heating.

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
class DalgarnoMcCray1972(EnergyChangeFunction):
    """Each primary cosmic-ray ionization of H heats the gas by 6.5-32.9 eV.

    The heat rises with the ionization fraction (Dalgarno & McCray 1972), divided by
    the ionizations per primary the rate counts (``type = "dalgarno_mccray_1972"``).
    """

    name = "dalgarno_mccray_1972"
    reaction = "H._CR__H+.e-"

    @staticmethod
    def config_model() -> type[DalgarnoMcCray1972Params]:
        return DalgarnoMcCray1972Params

    def energy_change(self, reaction: Reaction) -> Expr:
        params = cast(DalgarnoMcCray1972Params, self.params(reaction))
        net = reaction.net
        per_primary = SECONDARY_IONIZATIONS[params.secondary_ionizations](net)

        return eV_to_erg(dalgarno_mccray_1972_heat_h(net)) / per_primary
