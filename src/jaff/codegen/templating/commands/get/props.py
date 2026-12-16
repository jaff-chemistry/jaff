# ABOUTME: GET's properties: name -> (entity kind, getter of the value for one entity)
# ABOUTME: Add a property here; the GET command validates and renders from this table

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, Tuple

if TYPE_CHECKING:
    from jaff.core.reaction import Reaction
    from jaff.physics import RadiationGroup

    from ...context import RenderContext


def _band(ctx: RenderContext, band: str) -> RadiationGroup:
    """The radiation group of band number *band* (GET has checked it exists)."""
    assert ctx.net.radiation is not None

    return ctx.net.radiation.groups[int(band)]


def _reaction(ctx: RenderContext, name: str) -> Reaction:
    """The reaction *name* (GET has checked it names exactly one)."""
    reaction = ctx.net.reactions[name]
    assert not isinstance(reaction, list)

    return reaction


# Property name -> (entity kind, getter taking the context and the entity)
_Getter = Callable[["RenderContext", str], Any]
PROPERTIES: Dict[str, Tuple[str, _Getter]] = {
    "element_idx": ("element", lambda c, e: c.net.elements.symbols().index(e)),
    "specie_idx": ("specie", lambda c, s: c.net.species[s].index),
    "reaction_idx": ("reaction", lambda c, r: _reaction(c, r).catalogue_index),
    "specie_mass": ("specie", lambda c, s: c.net.species[s].mass),
    "specie_charge": ("specie", lambda c, s: c.net.species[s].charge),
    "specie_latex": ("specie", lambda c, s: c.net.species[s].latex()),
    "reaction_tmin": ("reaction", lambda c, r: _reaction(c, r).tmin),
    "reaction_tmax": ("reaction", lambda c, r: _reaction(c, r).tmax),
    "reaction_verbatim": ("reaction", lambda c, r: _reaction(c, r).verbatim),
    # What the reaction uses, whichever source wins (.jfunc, plugin, network file)
    "reaction_rate_coefficient": (
        "reaction",
        lambda c, r: c.cg.lang.code(_reaction(c, r).rate.coefficient),
    ),
    "reaction_energy_change": (
        "reaction",
        lambda c, r: c.cg.lang.code(_reaction(c, r).energy.per_event),
    ),
    "aux_func": (
        "aux",
        lambda c, f: c.cg.lang.code(c.net.prescriptions[f].value()),
    ),
    # A band is named by its 0-based number, as $idx$ counts bands in REPEAT
    "radiation_spectral_index": ("band", lambda c, b: _band(c, b).profile_idx),
}
PROPS: Tuple[str, ...] = tuple(PROPERTIES)
