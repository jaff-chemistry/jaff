# ABOUTME: PluginPrescription: one selected plugin entry (e.g. of heating_cooling_rate) as a
# ABOUTME: prescription without parameters, its expression built from its settings on use
"""The :class:`PluginPrescription` of one selected plugin entry."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable

from sympy import Expr

from .prescription import Prescription

if TYPE_CHECKING:
    from ..network import Network


class PluginPrescription(Prescription):
    """A plugin a config entry selects (e.g. one of ``heating_cooling_rate``).

    It has no parameters: the plugin builds its expression from the network and the
    entry's settings, on first use.
    """

    source = "plugin"

    def __init__(
        self,
        net: Network,
        name: str,
        build: Callable[[], Expr],
        kind: str,
        settings: Any = None,
        reference: str | None = None,
    ):
        """Wrap the plugin entry called *name*.

        Parameters
        ----------
        net : Network
            The network whose symbols standardize it.
        name : str
            The entry's name (its ``name`` key, else its ``type``).
        build : Callable[[], Expr]
            Builds the plugin's expression (called once).
        kind : str
            The role it fills (e.g. ``"heating_cooling_rate"``).
        settings : Any, optional
            The entry's validated settings.
        reference : str or None, optional
            The literature it follows.
        """
        super().__init__(net, name, kind=kind, settings=settings, reference=reference)
        self._build: Callable[[], Expr] = build

    def body(self) -> Expr:
        """The plugin's expression."""
        return self._build()
