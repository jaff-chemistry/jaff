# ABOUTME: Prescriptions: an ordered catalogue of prescriptions keyed by case-insensitive
# ABOUTME: name; a name added twice is a ParserError; total() sums them on demand
"""The :class:`Prescriptions` catalogue."""

from __future__ import annotations

from typing import Iterable, Iterator

from sympy import Add, Expr, Float

from ...errors import ParserError
from .prescription import Prescription


class Prescriptions:
    """An ordered set of prescriptions, looked up by name (case-insensitive).

    Held wherever a set of prescriptions is (a role's terms, the network's index),
    never a plain list.  The terms of a summed role are added only when asked
    (:meth:`total`).

    Examples
    --------
    >>> from jaff import Network
    >>> net = Network("GOW")
    >>> heating = net.prescriptions["heatingCoolingRate"]
    >>> heating.source, heating is net.prescriptions["HEATINGCOOLINGRATE"]
    ('jfunc', True)
    """

    def __init__(self, prescriptions: Iterable[Prescription] = ()):
        """Hold *prescriptions*, in order.

        Parameters
        ----------
        prescriptions : Iterable[Prescription], optional
            The prescriptions; none by default.

        Raises
        ------
        ParserError
            If two share a name.
        """
        self._items: dict[str, Prescription] = {}
        for prescription in prescriptions:
            self.add(prescription)

    def add(self, prescription: Prescription) -> None:
        """Add *prescription* after the others.

        Parameters
        ----------
        prescription : Prescription
            The prescription to add.

        Raises
        ------
        ParserError
            If one of the same name (case-insensitive) is already held.
        """
        key = prescription.name.lower()
        if key in self._items:
            raise ParserError(
                f"A prescription named {prescription.name!r} is already defined "
                f"({self._items[key].source}); names are case-insensitive"
            )

        self._items[key] = prescription

    def __getitem__(self, name: str) -> Prescription:
        """The prescription called *name*; ``KeyError`` when there is none."""
        try:
            return self._items[name.lower()]
        except KeyError:
            raise KeyError(name) from None

    def __contains__(self, name: object) -> bool:
        """Whether a prescription is called *name* (a string)."""
        return isinstance(name, str) and name.lower() in self._items

    def __iter__(self) -> Iterator[Prescription]:
        """The prescriptions, in order."""
        return iter(self._items.values())

    def __len__(self) -> int:
        """The number of prescriptions."""
        return len(self._items)

    def names(self) -> list[str]:
        """The prescriptions' names, in order."""
        return [p.name for p in self]

    def total(self) -> Expr:
        """The sum of the prescriptions' :meth:`~Prescription.value`, ``0.0`` for none."""
        if not self._items:
            return Float(0.0)

        return Add(*(p.value() for p in self))
