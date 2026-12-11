# ABOUTME: Test-only energy-change plugins, installed per test into a fresh registry (never the
# ABOUTME: real one): constant_test, bound_test (D.H__He) and reference_test (a target's rate)

from __future__ import annotations

from sympy import Expr, Float

import pytest

import jaff.physics.thermodynamics.energy_change as energy_change
from jaff.common.registry import Registry
from jaff.physics.thermodynamics.energy_change import (
    EnergyChangeFunction,
    EnergyChangeParams,
)


class ConstantParams(EnergyChangeParams):
    """Settings of constant_test.

    Attributes
    ----------
    value : float
        Energy per reaction event (erg).
    """

    value: float


class ConstantTest(EnergyChangeFunction):
    """A fixed energy per event, for any reaction."""

    name = "constant_test"

    @staticmethod
    def config_model() -> type[EnergyChangeParams]:
        return ConstantParams

    def energy_change(self, reaction) -> Expr:
        params = self.params(reaction)
        assert isinstance(params, ConstantParams)
        return Float(params.value)


class BoundTest(EnergyChangeFunction):
    """-1e-12 erg per event, for D + H -> He only."""

    name = "bound_test"
    reaction = "D.H__He"

    def energy_change(self, reaction) -> Expr:
        return Float(-1e-12)


class ReferenceParams(EnergyChangeParams):
    """Settings of reference_test.

    Attributes
    ----------
    target : str
        Serialized reaction whose rate coefficient scales the energy.
    """

    target: str


class ReferenceTest(EnergyChangeFunction):
    """``1e-12 * k(target)`` erg per event: a reference to another reaction's rate."""

    name = "reference_test"

    @staticmethod
    def config_model() -> type[EnergyChangeParams]:
        return ReferenceParams

    def energy_change(self, reaction) -> Expr:
        params = self.params(reaction)
        assert isinstance(params, ReferenceParams)
        return Float(1e-12) * reaction.net.reactions.reference(params.target)


def install(monkeypatch: pytest.MonkeyPatch) -> Registry:
    """Swap in a registry holding only the test plugins (restored after the test).

    Registering into the real registry would leak them into every later test, e.g. the
    committed-schema comparison.
    """
    registry: Registry = Registry("energy change function", packages=[])
    registry._discovered = True  # no plugins/ folder: only the test plugins
    for cls in (ConstantTest, BoundTest, ReferenceTest):
        registry.register(cls)
    monkeypatch.setattr(energy_change, "_REGISTRY", registry)

    return registry
