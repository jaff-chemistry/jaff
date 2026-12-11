# ABOUTME: shift_indices(): the print-time rule moving every array subscript to the
# ABOUTME: target language's index base (nden[0] printed as nden(1) in Fortran)
"""Array subscripts in the target language's index base."""

from __future__ import annotations

from functools import cache

from sympy import Basic, Indexed

from ..common.optimizations.optimize import Rule

__all__ = ["shift_indices"]


@cache
def shift_indices(offset: int) -> Rule:
    """A node rule adding *offset* to every subscript of an ``Indexed``.

    Network arrays (``nden``, ``krate``, the radiation arrays) are 0-based
    symbols; a language whose arrays start at 1 prints them with this rule, at
    print time only, so CSE and the Jacobian keep seeing the 0-based symbols.
    Applied bottom-up (:func:`~jaff.common.optimizations.optimize`), each
    original subscript is shifted exactly once.

    Parameters
    ----------
    offset : int
        Index of the first array element in the target language.

    Returns
    -------
    Callable[[Basic], Basic]
        The rule: an ``Indexed`` with shifted subscripts, any other node as is.

    Examples
    --------
    >>> import sympy as sp
    >>> from jaff.codegen._indexing import shift_indices
    >>> from jaff.common.optimizations import optimize
    >>> n = sp.IndexedBase("nden")
    >>> optimize(n[0] * n[1], (shift_indices(1),))
    nden[1]*nden[2]
    """

    def shift(node: Basic) -> Basic:
        if not isinstance(node, Indexed):
            return node

        return node.base[tuple(index + offset for index in node.indices)]

    return shift
