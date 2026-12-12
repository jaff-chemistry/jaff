# ABOUTME: Helpers shared by the per-reaction plugins (not plugins themselves: the folder
# ABOUTME: starts with _, so jaff never imports it as a plugin package)
"""Helpers shared by the per-reaction plugins."""

from .cosmic_rays import glassgold_langer_1974_secondary_factor
from .h2_excitation import visser2018_critical_density

__all__ = ["glassgold_langer_1974_secondary_factor", "visser2018_critical_density"]
