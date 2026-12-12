# ABOUTME: Helpers shared by the per-reaction plugins (not plugins themselves: the folder
# ABOUTME: starts with _, so jaff never imports it as a plugin package)
"""Helpers shared by the per-reaction plugins."""

from .cosmic_rays import (
    SECONDARY_IONIZATIONS,
    dalgarno_mccray_1972_heat_h,
    glassgold_2012_krumholz_2014_heat_h2,
    glassgold_langer_1974_secondary_factor,
)
from .h2_excitation import visser2018_critical_density

__all__ = [
    "SECONDARY_IONIZATIONS",
    "dalgarno_mccray_1972_heat_h",
    "glassgold_2012_krumholz_2014_heat_h2",
    "glassgold_langer_1974_secondary_factor",
    "visser2018_critical_density",
]
