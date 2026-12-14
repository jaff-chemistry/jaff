# ABOUTME: Prescription: a named piece of physics giving an expression, read with its
# ABOUTME: parameters as network quantities (value) or with arguments substituted (call)
"""The :class:`Prescription` base class."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import TYPE_CHECKING, Any, ClassVar, Sequence, cast

from sympy import Basic, Expr, Symbol

from ...errors import ParserError

if TYPE_CHECKING:
    from ..network import Network


class Prescription(ABC):
    """A named piece of physics giving an expression, from a ``.jfunc`` file or a plugin.

    Its expression is read in one of two ways: :meth:`value` reads each parameter as
    the network quantity it names (``tgas``, ``n_e``, ...), :meth:`call` replaces
    each parameter by an argument.  Both are standardized (``n_X``, ``ntot``, ...
    become ``nden`` expressions); rate-coefficient references (``rc_<N>``,
    ``rc[<s>]``) are left for their owner to resolve.  Evaluate the result with
    :meth:`~jaff.core.analysis.Analysis.evaluate`.

    A source subclasses it, sets :attr:`source` and implements :meth:`body`.

    Attributes
    ----------
    name : str
        Its name, looked up case-insensitively.
    source : str
        Where it is defined: ``"jfunc"`` or ``"plugin"``.
    kind : str or None
        The role it fills (e.g. ``"heating_cooling_rate"``); ``None`` for a helper.
    parameters : tuple[Symbol, ...]
        Its parameters, in order.
    settings : Any
        A plugin's validated settings; ``None`` otherwise.
    reference : str or None
        The literature it follows, when known.
    """

    source: ClassVar[str]

    def __init__(
        self,
        net: Network,
        name: str,
        parameters: Sequence[Symbol] = (),
        kind: str | None = None,
        settings: Any = None,
        reference: str | None = None,
    ):
        """Hold the prescription's description; its expression is built on first use.

        Parameters
        ----------
        net : Network
            The network whose symbols standardize it.
        name : str
            Its name.
        parameters : Sequence[Symbol], optional
            Its parameters, in order; none by default.
        kind : str or None, optional
            The role it fills; ``None`` (default) for a helper.
        settings : Any, optional
            A plugin's validated settings.
        reference : str or None, optional
            The literature it follows.
        """
        self._net: Network = net
        self.name: str = name
        self.parameters: tuple[Symbol, ...] = tuple(parameters)
        self.kind: str | None = kind
        self.settings: Any = settings
        self.reference: str | None = reference
        self._body: Expr | None = None
        self._value: Expr | None = None

    @abstractmethod
    def body(self) -> Expr:
        """The standardized expression with the parameters left as symbols."""

    def value(self) -> Expr:
        """The expression with each parameter read as the network quantity it names.

        A parameter ``n_e`` becomes the electron density, ``tgas`` stays the gas
        temperature; a name that is no network quantity stays a symbol.  Cached.

        Returns
        -------
        Expr
            The standardized expression.
        """
        if self._value is None:
            standardize = self._net.symbols.standardize
            mapping = {p: standardize(p) for p in self.parameters}
            self._value = cast(Expr, self._cached_body().xreplace(mapping))

        return self._value

    @property
    def expr(self) -> Expr:
        """The expression with its parameters read as network quantities (:meth:`value`)."""
        return self.value()

    def call(self, args: Sequence[Basic]) -> Expr:
        """The expression with each parameter replaced by its argument.

        Parameters
        ----------
        args : Sequence[Basic]
            One argument per parameter, in order.

        Returns
        -------
        Expr
            The expression with the arguments substituted.

        Raises
        ------
        ParserError
            If the number of arguments does not match the parameters.
        """
        if len(args) != len(self.parameters):
            raise ParserError(
                f"Function '{self.name}' called with {len(args)} argument(s) "
                f"but expects {len(self.parameters)}"
            )

        mapping = dict(zip(self.parameters, args))

        return cast(Expr, self._cached_body().xreplace(mapping))

    def _cached_body(self) -> Expr:
        """:meth:`body`, built once."""
        if self._body is None:
            self._body = self.body()

        return self._body

    def __repr__(self) -> str:
        """``Prescription(<name>, source=..., kind=...)``."""
        return f"{type(self).__name__}({self.name!r}, kind={self.kind!r})"
