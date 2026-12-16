# ABOUTME: Config model of the thermodynamics ([network.thermodynamics]): the
# ABOUTME: equation of state table and the global heating/cooling-rate plugins
"""Config of the thermodynamics (``[network.thermodynamics]``)."""

from __future__ import annotations

from pydantic import field_validator

from ...config.base import ConfigModel
from ...config.plugin_table import check_unique_names
from .eos.config import EosConfig, IdealEosConfig
from .heating_cooling_rate.config import HeatingCoolingRateConfig

__all__ = [
    "ThermodynamicsConfig",
]


class ThermodynamicsConfig(ConfigModel):
    """Thermodynamics (``[network.thermodynamics]``).

    Attributes
    ----------
    eos : EosConfig
        Equation of state; its ``type`` selects the model and its keys.
    heating_cooling_rate : list[HeatingCoolingRateConfig]
        Global heating/cooling mechanisms, each ``{ type = "<plugin>", ... }`` (erg
        cm⁻³ s⁻¹; negative cools), with an optional ``name`` (default its ``type``).
        Their rates are summed and added to the ``.jfunc`` ``heatingCoolingRate``;
        names are unique (case-insensitive), so the same type twice needs a ``name``.
        Empty by default.
    """

    eos: EosConfig = IdealEosConfig()
    heating_cooling_rate: list[HeatingCoolingRateConfig] = []

    @field_validator("heating_cooling_rate")
    @classmethod
    def _unique_names(
        cls, entries: list[HeatingCoolingRateConfig]
    ) -> list[HeatingCoolingRateConfig]:
        """Reject an entry whose name repeats another's (an exact copy does too)."""
        check_unique_names(entries, "heating_cooling_rate")

        return entries
