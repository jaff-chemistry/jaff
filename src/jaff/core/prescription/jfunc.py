# ABOUTME: JfuncPrescription: one function of a network's .jfunc file as a prescription,
# ABOUTME: its body standardized on first use except for its own parameters
"""The :class:`JfuncPrescription` of one ``.jfunc`` function."""

from __future__ import annotations

from typing import TYPE_CHECKING

from sympy import Expr

from .prescription import Prescription

if TYPE_CHECKING:
    from ..network import Network
    from ..parsers.auxiliary_func import AuxiliaryFunctionProps


class JfuncPrescription(Prescription):
    """A function of the network's ``.jfunc`` file.

    Its parameters are those the file declares; calls between functions were
    already inlined by the ``.jfunc`` parser.  The body is standardized on first use,
    so a function the network never uses may name a species it does not have.
    """

    source = "jfunc"

    def __init__(
        self,
        net: Network,
        name: str,
        function: AuxiliaryFunctionProps,
        kind: str | None = None,
    ):
        """Wrap the parsed *function* called *name*.

        Parameters
        ----------
        net : Network
            The network whose symbols standardize it.
        name : str
            The function's name.
        function : AuxiliaryFunctionProps
            The parsed function: body and parameters.
        kind : str or None, optional
            The role it fills; ``None`` (default) for a helper.
        """
        super().__init__(net, name, parameters=function.args, kind=kind)
        self._function: AuxiliaryFunctionProps = function

    def body(self) -> Expr:
        """The body, standardized except for its own parameters."""
        function = self._function

        return self._net.symbols.standardize(function.expr, keep=function.args)
