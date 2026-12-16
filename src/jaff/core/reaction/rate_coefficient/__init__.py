# ABOUTME: Registry of the per-reaction rate-coefficient plugins, keyed by (name, reaction);
# ABOUTME: they live in plugins/ (none in jaff's core), found on the first lookup
"""Per-reaction rate-coefficient plugins (``rate_coefficient`` tables)."""

from __future__ import annotations

from jaff.common.registry import Registry
from jaff.config.plugin_table import check_shared_settings
from jaff.errors import ParserError

from ._base import RateCoefficientFunction
from .config import RateCoefficientConfig, RateCoefficientParams

_REGISTRY: Registry[RateCoefficientFunction] = Registry(
    "rate coefficient function", packages=[]
)
"""The rate-coefficient plugins, keyed by ``(name, reaction)``; all in ``plugins/``."""


def register(cls: type[RateCoefficientFunction]) -> type[RateCoefficientFunction]:
    """Class decorator registering a rate-coefficient plugin under ``(name, reaction)``.

    Parameters
    ----------
    cls : type[RateCoefficientFunction]
        The plugin class; one instance is registered.

    Returns
    -------
    type[RateCoefficientFunction]
        *cls*, unchanged.

    Raises
    ------
    RegistrationError
        If a plugin with the same ``(name, reaction)`` is already registered, or one
        with the same name has another ``config_model()``.
    """
    check_shared_settings(_REGISTRY, cls)
    return _REGISTRY.register(cls)


def rate_coefficient_functions() -> dict[tuple[str, str | None], RateCoefficientFunction]:
    """Every registered rate-coefficient plugin, keyed by ``(name, reaction)`` (a copy)."""
    return _REGISTRY.items()


def rate_coefficient_function(name: str, reaction: str | None) -> RateCoefficientFunction:
    """The rate-coefficient plugin of type *name* for the serialized *reaction*.

    A plugin bound to *reaction* wins over one for any reaction of the same name.

    Raises
    ------
    ParserError
        If no plugin of that type applies to *reaction*.
    """
    plugin = _REGISTRY.find(name, reaction)
    if plugin is None:
        raise ParserError(
            f"Unknown rate coefficient type {name!r} for reaction {reaction}"
        )

    return plugin


__all__ = [
    "RateCoefficientConfig",
    "RateCoefficientFunction",
    "RateCoefficientParams",
    "rate_coefficient_function",
    "rate_coefficient_functions",
    "register",
]
