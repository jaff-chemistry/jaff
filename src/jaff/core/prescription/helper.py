# ABOUTME: Plugin helpers as prescriptions: @register on a (net, *parameters) -> Expr function
# ABOUTME: in plugins/; HelperPrescription reads it with value()/call() like a .jfunc function
"""Plugin helpers: functions of ``plugins/`` looked up by name as prescriptions."""

from __future__ import annotations

import inspect
from typing import TYPE_CHECKING, Callable, TypeVar

from sympy import Expr, Symbol

from ...common.registry import Registry
from ...errors import RegistrationError
from .prescription import Prescription

if TYPE_CHECKING:
    from ..network import Network

Helper = Callable[..., Expr]
"""A helper: ``(net, *parameters) -> Expr``."""

H = TypeVar("H", bound=Helper)

_REGISTRY: Registry[Helper] = Registry("prescription helper", packages=[])
"""The registered helpers, keyed by ``(name, None)``; all in ``plugins/``."""


def register(function: H) -> H:
    """Decorator registering a plugin helper as a prescription named after it.

    Every network then holds it in ``net.prescriptions`` (the library), read like a
    ``.jfunc`` function: its parameters are the function's arguments after ``net``.

    Parameters
    ----------
    function : Callable[..., Expr]
        ``(net, *parameters) -> Expr``: plain positional parameters, the first named
        ``net``.

    Returns
    -------
    Callable[..., Expr]
        *function*, unchanged.

    Raises
    ------
    RegistrationError
        If a helper of the same name is already registered, its first parameter is
        not ``net``, or a parameter is not plain positional (``*args``, a default,
        keyword-only).

    Examples
    --------
    ```python
    from jaff.core.prescription import register


    @register
    def secondary_factor(net): ...
    ```
    """
    _parameters(function)
    _REGISTRY.add(_name(function), None, function)

    return function


def helpers() -> dict[str, Helper]:
    """Every registered helper by name (``plugins/`` imported on first use)."""
    return {_name(function): function for function in _REGISTRY.items().values()}


def _name(function: Helper) -> str:
    """The helper's name: its function name."""
    return getattr(function, "__name__")


def _parameters(function: Helper) -> tuple[Symbol, ...]:
    """The helper's parameters after ``net``, as symbols; checks the signature."""
    name = _name(function)
    parameters = list(inspect.signature(function).parameters.values())
    if not parameters or parameters[0].name != "net":
        raise RegistrationError(
            f"Prescription helper {name}: first parameter must be net"
        )

    plain = inspect.Parameter.POSITIONAL_OR_KEYWORD
    for parameter in parameters:
        if (
            parameter.kind is not plain
            or parameter.default is not inspect.Parameter.empty
        ):
            raise RegistrationError(
                f"Prescription helper {name}: {parameter.name} must be a plain "
                "positional parameter without a default"
            )

    return tuple(Symbol(p.name) for p in parameters[1:])


class HelperPrescription(Prescription):
    """A registered plugin helper (:func:`register`), held in every network's library.

    Its parameters are the function's arguments after ``net``; the body is the
    function called with them as symbols, on first use, so a helper naming species
    the network lacks fails only when used.
    """

    source = "plugin"

    def __init__(self, net: Network, name: str, function: Helper):
        """Wrap the helper *function* called *name*.

        Parameters
        ----------
        net : Network
            The network it is built for.
        name : str
            The helper's name.
        function : Callable[..., Expr]
            The helper, ``(net, *parameters) -> Expr``.
        """
        super().__init__(net, name, parameters=_parameters(function))
        self._function: Helper = function

    def body(self) -> Expr:
        """The helper called with its parameters as symbols."""
        return self._function(self._net, *self.parameters)
