# ABOUTME: Test-only prescription helpers, installed per test into a fresh registry (never
# ABOUTME: the real one): scaled_tgas(factor), electron_density(n_e), heating_twice()

from __future__ import annotations

import pytest
from sympy import Expr

import jaff.core.prescription.helper as helper
from jaff.common.registry import Registry


def scaled_tgas(net, factor) -> Expr:
    """``factor * tgas``."""
    return factor * net.symbols.tgas


def electron_density(net, n_e) -> Expr:
    """``2 n_e``: a parameter named like a network quantity."""
    return 2 * n_e


def no_parameters(net) -> Expr:
    """``3 tgas``."""
    return 3 * net.symbols.tgas


def install(monkeypatch: pytest.MonkeyPatch) -> Registry:
    """Swap in a registry holding only the test helpers (restored after the test)."""
    registry: Registry = Registry("prescription helper", packages=[])
    registry._discovered = True  # no plugins/ folder: only the test helpers
    monkeypatch.setattr(helper, "_REGISTRY", registry)
    for function in (scaled_tgas, electron_density, no_parameters):
        helper.register(function)

    return registry
