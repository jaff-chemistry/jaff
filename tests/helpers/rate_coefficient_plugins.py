# ABOUTME: Test-only rate-coefficient plugins, installed per test into a fresh registry (never
# ABOUTME: the real one): scaled_test, link_test (2 rc_2), reference_test (2 k(target)), ...

from __future__ import annotations

import pytest
from sympy import Expr, Float, Symbol

import jaff.core.reaction.rate_coefficient as rate_coefficient
from jaff.common.registry import Registry
from jaff.core.reaction.rate_coefficient import (
    RateCoefficientFunction,
    RateCoefficientParams,
)


class ScaledParams(RateCoefficientParams):
    """Settings of scaled_test.

    Attributes
    ----------
    factor : float
        Rate coefficient per kelvin (cm^3 s^-1 K^-1).
    """

    factor: float


class ScaledTest(RateCoefficientFunction):
    """``factor * tgas``, for any reaction."""

    name = "scaled_test"

    @staticmethod
    def config_model() -> type[RateCoefficientParams]:
        return ScaledParams

    def rate_coefficient(self, reaction) -> Expr:
        params = self.params(reaction)
        assert isinstance(params, ScaledParams)
        return Float(params.factor) * Symbol("tgas")


class LinkTest(RateCoefficientFunction):
    """Twice reaction 2's rate coefficient (``2 rc_2``), for any reaction."""

    name = "link_test"

    def rate_coefficient(self, reaction) -> Expr:
        return 2 * Symbol("rc_2")


class ShorthandTest(RateCoefficientFunction):
    """``1e-10 n_H``: a shorthand symbol the network standardizes."""

    name = "shorthand_test"

    def rate_coefficient(self, reaction) -> Expr:
        return Float(1e-10) * Symbol("n_H")


class ReferenceParams(RateCoefficientParams):
    """Settings of reference_test.

    Attributes
    ----------
    target : str
        Serialized reaction whose rate coefficient is doubled.
    type : str or None
        Its reaction type, when several reactions share the serialization.
    """

    target: str
    type: str | None = None


class ReferenceTest(RateCoefficientFunction):
    """Twice the target reaction's rate coefficient, referenced by name."""

    name = "reference_test"

    @staticmethod
    def config_model() -> type[RateCoefficientParams]:
        return ReferenceParams

    def rate_coefficient(self, reaction) -> Expr:
        params = self.params(reaction)
        assert isinstance(params, ReferenceParams)
        return 2 * reaction.net.reactions.reference(params.target, type=params.type)


class BoundTest(RateCoefficientFunction):
    """1e-10 cm^3 s^-1, for D + H -> He only."""

    name = "bound_test"
    reaction = "D.H__He"

    def rate_coefficient(self, reaction) -> Expr:
        return Float(1e-10)


def install(monkeypatch: pytest.MonkeyPatch) -> Registry:
    """Swap in a registry holding only the test plugins (restored after the test).

    Registering into the real registry would leak them into every later test, e.g. the
    committed-schema comparison.
    """
    registry: Registry = Registry("rate coefficient function", packages=[])
    registry._discovered = True  # no plugins/ folder: only the test plugins
    for cls in (ScaledTest, LinkTest, ShorthandTest, ReferenceTest, BoundTest):
        registry.register(cls)
    monkeypatch.setattr(rate_coefficient, "_REGISTRY", registry)

    return registry
