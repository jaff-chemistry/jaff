# ABOUTME: SUB's tokens: each name templates may substitute and how its value is computed
# ABOUTME: Add a token as one entry; the SUB command validates and renders from this table

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict

if TYPE_CHECKING:
    from ...context import RenderContext

# Token name -> getter of its value from the render context
Getter = Callable[["RenderContext"], Any]
TOKENS: Dict[str, Getter] = {
    "nspec": lambda c: c.net.species.count,
    "nelem": lambda c: c.net.elements.count,
    "nreact": lambda c: c.net.reactions.count,
    "nbands": lambda c: c.net.radiation.nbands if c.net.radiation else 0,
    "label": lambda c: c.net.label,
    "filename": lambda c: c.file.name,
    "filepath": lambda c: c.file,
    "dedt": lambda c: c.cg.get_dedt(),
    "dtdt": lambda c: c.cg.get_dtdt(),
    "e_idx": lambda c: c.net.species.e_idx(),
    "ninterp": lambda c: len(c.net.symbols.interp_functions),
    # the shortest decimal that reads back as the same double, like the parameter defaults
    "species_floor": lambda c: repr(c.net.species_floor),
    # 1 or 0, e.g. for a preprocessor condition around the Jacobian
    "analytic_jacobian": lambda c: int(c.net.analytic_jacobian),
    # 1 with cooling_jacobian = "numerical" and a heatingCoolingRate term, else 0
    "numerical_cooling": lambda c: int(
        c.net.cooling_jacobian == "numerical"
        and c.net.thermodynamics.dEdt_extra.volumetric != 0
    ),
}
