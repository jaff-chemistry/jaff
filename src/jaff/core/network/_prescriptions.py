# ABOUTME: NetworkPrescriptions (net.prescriptions): the network's index of prescriptions by
# ABOUTME: name; owns the library (.jfunc functions no role uses); found from the .jfunc file
"""The :class:`NetworkPrescriptions` index of a :class:`~jaff.Network` (``net.prescriptions``)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from ..parsers import AuxiliaryFunctionParser
from ..prescription import JfuncPrescription, Prescriptions

if TYPE_CHECKING:
    from ..parsers.auxiliary_func import AuxiliaryFunctionProps
    from .network import Network


class NetworkPrescriptions(Prescriptions):
    """Every prescription of a network, by name, held as ``net.prescriptions``.

    The one place templates (``GET aux_func IN <name>``), analysis and plotting look
    a prescription up by name, whichever source defines it.  It holds the functions
    of the network's ``.jfunc`` file (:class:`~jaff.core.prescription.JfuncPrescription`),
    each read with :meth:`~jaff.core.prescription.Prescription.value` (parameters as
    network quantities, as the network reads ``chemRateCoeff<N>``, ``deltaE<N>``,
    ``heatingCoolingRate``, ...) or
    :meth:`~jaff.core.prescription.Prescription.call` (with arguments, as a
    network-file rate or global variable does: ``fselfH2(1e21*n_CO, 1e5)``).

    Names are case-insensitive.

    Attributes
    ----------
    filepath : Path or None
        The ``.jfunc`` file used: the ``funcfile`` setting when it is a path,
        else the file found next to the network file (``<file name>.jfunc``,
        then ``<stem>.jfunc``); ``None`` when there is none or ``funcfile`` is
        ``False``.

    Examples
    --------
    >>> from jaff import Network
    >>> net = Network("GOW")
    >>> "heatingCoolingRate" in net.prescriptions
    True
    >>> net.prescriptions["kcr_H_fac"].parameters
    (n_H_nuc, n_H, n_H2)
    """

    def __init__(self, net: Network, funcfile: bool | Path):
        """Find the network's ``.jfunc`` file and hold its functions.

        Parameters
        ----------
        net : Network
            The network whose symbols standardize the functions; a ``.jfunc``
            file is looked for next to its :attr:`~jaff.core.Network.filepath`.
        funcfile : bool | Path
            The ``network.funcfile`` setting: a ``.jfunc`` path, ``True`` to
            look next to the network file, or ``False`` for none.

        Raises
        ------
        FileNotFoundError
            If *funcfile* is an explicit path that does not exist.
        ParserError
            If the ``.jfunc`` file is malformed.
        """
        self.filepath: Path | None = self._find(net.filepath, funcfile)
        super().__init__(
            JfuncPrescription(net, name, function)
            for name, function in self._load(self.filepath).items()
        )

    @property
    def filename(self) -> str | None:
        """Name of the ``.jfunc`` file used (:attr:`filepath`), or ``None``."""
        return self.filepath.name if self.filepath is not None else None

    @staticmethod
    def _find(network_file: Path, funcfile: bool | Path) -> Path | None:
        """Return the ``.jfunc`` file *funcfile* selects, or ``None``.

        Raises
        ------
        FileNotFoundError
            If *funcfile* is an explicit path that does not exist.
        """
        if funcfile is False:
            return None

        if funcfile is True:
            candidates = [
                Path(f"{network_file}.jfunc"),
                network_file.with_suffix(".jfunc"),
            ]

            return next((c for c in candidates if c.exists()), None)

        if not funcfile.exists():
            raise FileNotFoundError(funcfile)

        return funcfile

    @staticmethod
    def _load(jfunc_path: Path | None) -> dict[str, AuxiliaryFunctionProps]:
        """Parse *jfunc_path* into a dict keyed by lower-cased name."""
        if jfunc_path is None:
            return {}

        with AuxiliaryFunctionParser(jfunc_path) as afp:
            return afp.get_dict()
