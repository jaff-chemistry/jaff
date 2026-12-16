# ABOUTME: RateCoefficientFunction: base of the per-reaction rate-coefficient plugins (a
# ABOUTME: reaction's whole rate coefficient as an expression), selected by name
"""Base interface of a rate-coefficient plugin."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import TYPE_CHECKING

from sympy import Expr

from .config import RateCoefficientParams

if TYPE_CHECKING:
    from ..reaction import Reaction


class RateCoefficientFunction(ABC):
    """A model of a reaction's rate coefficient.

    A plugin subclasses it, sets ``name`` (the ``rate_coefficient`` table's ``type``)
    and ``reaction`` (the serialized reaction it is bound to, or ``None`` for any
    reaction), and registers itself with
    :func:`~jaff.core.reaction.rate_coefficient.register`.  It is used only when a
    reaction's ``rate_coefficient`` table selects it; it replaces the network file's
    rate (every temperature range), and a ``.jfunc`` ``chemRateCoeff<N>`` takes
    preference over it.

    Class attributes
    ----------------
    name : str
        The ``type`` value selecting it (case-insensitive).
    reaction : str | None
        The serialized reaction it is bound to; ``None`` for any reaction.

    A model with settings overrides :meth:`config_model` to declare them.
    """

    name: str
    reaction: str | None = None

    @staticmethod
    def config_model() -> type[RateCoefficientParams]:
        """Return the model of this type's settings (its table's keys but ``type``).

        The default has no keys, so a type without settings rejects any.
        """
        return RateCoefficientParams

    def params(self, reaction: Reaction) -> RateCoefficientParams:
        """Return *reaction*'s settings for this model, typed by :meth:`config_model`.

        They were validated when the config was read.
        """
        table = reaction.config.rate_coefficient
        assert table is not None

        return table.params

    @abstractmethod
    def rate_coefficient(self, reaction: Reaction) -> Expr:
        """The rate coefficient of *reaction* (units of the reaction's order).

        An expression in the network's symbols (e.g. ``tgas``, ``n_H``, densities,
        ``rc_<N>``); shorthand symbols are standardized and ``rc_<N>`` linked after.
        """
