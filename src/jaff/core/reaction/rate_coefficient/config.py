# ABOUTME: Config of the per-reaction rate-coefficient plugins: the rate_coefficient table
# ABOUTME: (type + settings) in a reaction's own table, and its settings base
"""Config of the per-reaction rate coefficient (``rate_coefficient`` tables)."""

from __future__ import annotations

from typing import ClassVar

from ....config.base import LowerStr, dotted
from ....config.plugin_table import PluginParams, PluginTable
from ....errors import ParserError

__all__ = [
    "RateCoefficientConfig",
    "RateCoefficientParams",
    "check_rate_coefficient",
]


class RateCoefficientParams(PluginParams):
    """Base of the settings of one rate-coefficient type (every key but ``type``).

    Each plugin exposes its subclass through
    :meth:`~jaff.core.reaction.rate_coefficient.RateCoefficientFunction.config_model`;
    this base has no keys, so a plugin without settings accepts none.
    """


class RateCoefficientConfig(PluginTable):
    """Rate coefficient of one reaction (a ``rate_coefficient`` table).

    Written flat in TOML (``{ type = "<plugin>", <its settings>... }``): ``type`` names
    the rate-coefficient plugin and every other key is one of its settings.  The plugin
    replaces the network file's rate (every temperature range) with one expression; a
    ``.jfunc`` ``chemRateCoeff<N>`` takes preference over it.

    Attributes
    ----------
    type : str
        Rate-coefficient model (case-insensitive); required.
    params : RateCoefficientParams
        The plugin's settings, validated by its ``config_model()``.
    """

    registry: ClassVar = staticmethod(lambda: _registry())
    label: ClassVar[str] = "rate coefficient"
    title: ClassVar[str] = "Rate coefficient"
    summary: ClassVar[str] = (
        "Rate coefficient of the reaction, replacing the network file's formula"
    )

    type: LowerStr
    params: RateCoefficientParams = RateCoefficientParams()


def _registry():
    """The rate-coefficient plugins' registry (imported here: it imports this module)."""
    from . import _REGISTRY

    return _REGISTRY


def check_rate_coefficient(table: RateCoefficientConfig | None, reaction: str) -> None:
    """Check that a plugin of *table*'s type applies to the serialized *reaction*.

    Its settings were validated when the table was read.

    Raises
    ------
    ValueError
        If no plugin of that type applies to *reaction*, as ``"<key path>: <message>"``
        with the path relative to ``[network.reactions]``.
    """
    if table is None:
        return

    from . import rate_coefficient_function

    where = ("reaction", reaction, "rate_coefficient")
    try:
        rate_coefficient_function(table.type, reaction)
    except ParserError as e:
        raise ValueError(f"{dotted(where)}: {e}") from e
