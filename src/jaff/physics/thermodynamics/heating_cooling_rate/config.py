# ABOUTME: Config of the global heating/cooling-rate plugins: one heating_cooling_rate table
# ABOUTME: (type, optional name + settings) per entry of [network.thermodynamics] list
"""Config of the global heating/cooling rates (``heating_cooling_rate`` tables)."""

from __future__ import annotations

from typing import ClassVar

from ....config.base import LowerStr
from ....config.plugin_table import NamedPluginTable, PluginParams

__all__ = [
    "HeatingCoolingRateConfig",
    "HeatingCoolingRateParams",
]


class HeatingCoolingRateParams(PluginParams):
    """Base of the settings of one heating/cooling-rate type (every key but ``type``).

    Each plugin exposes its subclass through
    :meth:`~jaff.physics.thermodynamics.heating_cooling_rate.HeatingCoolingRateFunction.config_model`;
    this base has no keys, so a plugin without settings accepts none.
    """


class HeatingCoolingRateConfig(NamedPluginTable):
    """One global heating/cooling mechanism (an entry of ``heating_cooling_rate``).

    Written flat in TOML (``{ type = "<plugin>", name = "<name>", <its settings>... }``):
    ``type`` names the heating/cooling-rate plugin, ``name`` (optional) the entry, and
    every other key is one of its settings.  Its rate (erg cm⁻³ s⁻¹; negative cools)
    is a prescription of ``thermodynamics.heating_cooling``, added to the ``.jfunc``
    ``heatingCoolingRate`` and to the other entries.

    Attributes
    ----------
    type : str
        Heating/cooling-rate model (case-insensitive); required.
    name : str or None
        The entry's name (default its ``type``), unique in the list and among the
        network's prescriptions (case-insensitive); the same type twice needs one.
    params : HeatingCoolingRateParams
        The plugin's settings, validated by its ``config_model()``.
    """

    registry: ClassVar = staticmethod(lambda: _registry())
    label: ClassVar[str] = "heating/cooling rate"
    title: ClassVar[str] = "Heating/cooling rate"
    summary: ClassVar[str] = (
        "A global heating/cooling mechanism (erg cm⁻³ s⁻¹; negative cools)"
    )

    type: LowerStr
    params: HeatingCoolingRateParams = HeatingCoolingRateParams()


def _registry():
    """The heating/cooling-rate plugins' registry (imported here: it imports this module)."""
    from . import _REGISTRY

    return _REGISTRY
