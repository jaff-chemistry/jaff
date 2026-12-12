# ABOUTME: Gas heating by H2 formation on grains, Hollenbach & McKee (1979) eq. 6.43
# ABOUTME: (energy_change.type = "hollenbach_mckee_1979"), bound to H.H._GRAIN__H2

"""
Heating by H2 formation on grains, Hollenbach & McKee (1979), eq. 6.43.
DOI: https://doi.org/10.1086/190633
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Literal, cast

from sympy import Expr

from jaff.physics.thermodynamics.energy_change import (
    EnergyChangeFunction,
    EnergyChangeParams,
    register,
)
from jaff.physics.units import eV_to_erg

from ..._utils import visser2018_critical_density  # ty: ignore[unresolved-import]

if TYPE_CHECKING:
    from jaff.core.network import Network
    from jaff.core.reaction import Reaction

#: Serialized H2 photodissociation, whose rate sets part of the critical density.
H2_PHOTODISSOCIATION = "H2._PHOTON__H.H"

#: ``critical_density`` setting -> model, given the network and the H2
#: photodissociation rate coefficient.
CRITICAL_DENSITY: dict[str, Callable[[Network, Expr], Expr]] = {
    "visser2018": visser2018_critical_density,
}


class HollenbachMcKee1979Params(EnergyChangeParams):
    """Settings of the Hollenbach & McKee (1979) H2 formation heating.

    Attributes
    ----------
    critical_density : str
        Model of the critical density of excited H2, which splits the formation
        energy between heating (collisional de-excitation) and radiation:
        ``"visser2018"`` (Visser et al. 2018; uses the network's H2
        photodissociation rate coefficient).
    """

    critical_density: Literal["visser2018"] = "visser2018"


@register
class HollenbachMcKee1979(EnergyChangeFunction):
    """H2 formation on grains heats the gas by ``0.2 + 4.2 f`` eV per molecule.

    0.2 eV goes into kinetic energy; of the 4.2 eV left in vibrational excitation,
    the fraction ``f = 1 / (1 + n_cr / n_H)`` is collisionally de-excited (heats
    the gas) rather than radiated (``type = "hollenbach_mckee_1979"``).
    """

    name = "hollenbach_mckee_1979"
    reaction = "H.H._GRAIN__H2"

    @staticmethod
    def config_model() -> type[HollenbachMcKee1979Params]:
        return HollenbachMcKee1979Params

    def energy_change(self, reaction: Reaction) -> Expr:
        params = cast(HollenbachMcKee1979Params, self.params(reaction))
        net = reaction.net
        k_photo = net.reactions.reference(H2_PHOTODISSOCIATION)
        n_cr = CRITICAL_DENSITY[params.critical_density](net, k_photo)
        f = 1 / (1 + n_cr / net.symbols.n_hnuc)

        return eV_to_erg(0.2 + 4.2 * f)
