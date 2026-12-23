# ABOUTME: NetworkPrescriptions (net.prescriptions): the network's index of prescriptions by
# ABOUTME: name; owns the library (helpers), views the owners (heating_cooling, emission, ...)
"""The :class:`NetworkPrescriptions` index of a :class:`~jaff.Network` (``net.prescriptions``)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Iterator

from ...errors import ParserError

from ..parsers import AuxiliaryFunctionParser
from ..prescription import (
    HelperPrescription,
    JfuncPrescription,
    Prescription,
    Prescriptions,
    helpers,
)

if TYPE_CHECKING:
    from ..parsers.auxiliary_func import AuxiliaryFunctionProps
    from .network import Network

#: ``.jfunc`` function (lower-cased) -> the role it fills; its owner claims it.
ROLE_FUNCTIONS: dict[str, str] = {
    "heatingcoolingrate": "heating_cooling_rate",
    "globalemissivity": "emissivity",
    "globalabsorptioncoefficient": "absorption_coefficient",
}


class NetworkPrescriptions(Prescriptions):
    """Every prescription of a network, by name, held as ``net.prescriptions``.

    The one place templates (``GET aux_func IN <name>``), analysis and plotting look
    a prescription up by name, whichever source defines it and whoever owns it.  It
    owns the library (the network's ``.jfunc`` helpers,
    :class:`~jaff.core.prescription.JfuncPrescription`, and the registered plugin
    helpers, :class:`~jaff.core.prescription.HelperPrescription`) and views the catalogues of
    the other owners (``thermodynamics.heating_cooling``, ``radiation.emission`` /
    ``.absorption``), which claim the ``.jfunc`` functions of their role
    (``heatingCoolingRate``, ``globalEmissivity``, ``globalAbsorptionCoefficient``);
    without radiation the last two stay here, unclaimed.  Each prescription is
    read with :meth:`~jaff.core.prescription.Prescription.value` (parameters as
    network quantities, as the network reads ``chemRateCoeff<N>``, ``deltaE<N>``,
    ``heatingCoolingRate``, ...) or
    :meth:`~jaff.core.prescription.Prescription.call` (with arguments, as a
    network-file rate or global variable does: ``fselfH2(1e21*n_CO, 1e5)``).

    Names are case-insensitive and unique across the library and the owners.

    Attributes
    ----------
    filepaths : tuple[Path, ...]
        The ``.jfunc`` files used, in order: those of the ``funcfile`` setting when
        it is a path or a list, else the file found next to the network file
        (``<file name>.jfunc``, then ``<stem>.jfunc``); empty when there is none or
        ``funcfile`` is ``False``.

    Examples
    --------
    >>> from jaff import Network
    >>> net = Network("GOW")
    >>> "heatingCoolingRate" in net.prescriptions
    True
    >>> net.prescriptions["kcr_H_fac"].parameters
    (n_H_nuc, n_H, n_H2)
    """

    def __init__(self, net: Network, funcfile: bool | Path | list[Path]):
        """Find the network's ``.jfunc`` file and hold its functions.

        Parameters
        ----------
        net : Network
            The network whose symbols standardize the functions; a ``.jfunc``
            file is looked for next to its :attr:`~jaff.core.Network.filepath`.
        funcfile : bool | Path | list[Path]
            The ``network.funcfile`` setting: a ``.jfunc`` path or several, ``True``
            to look next to the network file, or ``False`` for none.

        Raises
        ------
        FileNotFoundError
            If *funcfile* is an explicit path that does not exist.
        ParserError
            If a ``.jfunc`` file is malformed, or two define the same function.
        """
        self.filepaths: tuple[Path, ...] = self._find(net.filepath, funcfile)
        self._owners: list[Prescriptions] = []
        self._unclaimed: Prescriptions = Prescriptions()
        super().__init__()
        for name, function in self._load(self.filepaths).items():
            kind = ROLE_FUNCTIONS.get(name)
            prescription = JfuncPrescription(net, name, function, kind=kind)
            (self._unclaimed if kind is not None else self).add(prescription)
        for name, function in helpers().items():
            self.add(HelperPrescription(net, name, function))

    def claim(self, kind: str) -> list[Prescription]:
        """Hand the ``.jfunc`` functions of role *kind* to their owner.

        The owner adds them to its catalogue and :meth:`attach` es it; until then they
        are found here.

        Parameters
        ----------
        kind : str
            The role (e.g. ``"heating_cooling_rate"``).

        Returns
        -------
        list[Prescription]
            The functions filling it, in file order (none without a ``.jfunc`` one).
        """
        claimed = [p for p in self._unclaimed if p.kind == kind]
        self._unclaimed = Prescriptions(p for p in self._unclaimed if p.kind != kind)

        return claimed

    def attach(self, owner: Prescriptions) -> None:
        """View *owner*'s catalogue: its prescriptions are found here by name.

        Parameters
        ----------
        owner : Prescriptions
            An owner's catalogue (e.g. ``thermodynamics.heating_cooling``).

        Raises
        ------
        ParserError
            If one of its names is already a prescription of the network.
        """
        for prescription in owner:
            self._check_free(prescription)
        self._owners.append(owner)

    def add(self, prescription: Prescription) -> None:
        """Add *prescription* to the library.

        Raises
        ------
        ParserError
            If one of the same name (case-insensitive) is already a prescription of
            the network.
        """
        self._check_free(prescription)
        super().add(prescription)

    def _check_free(self, prescription: Prescription) -> None:
        """Raise ``ParserError`` if *prescription*'s name is taken."""
        if prescription.name in self:
            other = self[prescription.name]
            raise ParserError(
                f"A prescription named {prescription.name!r} is already defined "
                f"({other.source} {other.name!r}); names are case-insensitive"
            )

    def _others(self) -> list[Prescriptions]:
        """The attached owners' catalogues, then the functions not yet claimed."""
        return [*self._owners, self._unclaimed]

    def __getitem__(self, name: str) -> Prescription:
        """The prescription called *name*, whoever owns it; ``KeyError`` if none."""
        if Prescriptions.__contains__(self, name):
            return Prescriptions.__getitem__(self, name)
        for catalogue in self._others():
            if name in catalogue:
                return catalogue[name]

        raise KeyError(name)

    def __contains__(self, name: object) -> bool:
        """Whether a prescription of the network is called *name* (a string)."""
        return Prescriptions.__contains__(self, name) or any(
            name in catalogue for catalogue in self._others()
        )

    def __iter__(self) -> Iterator[Prescription]:
        """Every prescription: the library, then each owner's, then unclaimed ones."""
        yield from Prescriptions.__iter__(self)
        for catalogue in self._others():
            yield from catalogue

    def __len__(self) -> int:
        """The number of prescriptions of the network."""
        return Prescriptions.__len__(self) + sum(len(c) for c in self._others())

    @property
    def filepath(self) -> Path | None:
        """The first ``.jfunc`` file used (:attr:`filepaths`), or ``None``."""
        return self.filepaths[0] if self.filepaths else None

    @property
    def filename(self) -> str | None:
        """Name of the first ``.jfunc`` file used (:attr:`filepath`), or ``None``."""
        return self.filepath.name if self.filepath is not None else None

    @staticmethod
    def _find(
        network_file: Path, funcfile: bool | Path | list[Path]
    ) -> tuple[Path, ...]:
        """Return the ``.jfunc`` files *funcfile* selects, in order.

        Raises
        ------
        FileNotFoundError
            If *funcfile* is an explicit path that does not exist.
        """
        if funcfile is False:
            return ()

        if funcfile is True:
            candidates = [
                Path(f"{network_file}.jfunc"),
                network_file.with_suffix(".jfunc"),
            ]

            return tuple(c for c in candidates if c.exists())[:1]

        files = tuple(funcfile) if isinstance(funcfile, list) else (funcfile,)
        for file in files:
            if not file.exists():
                raise FileNotFoundError(file)

        return files

    @staticmethod
    def _load(files: tuple[Path, ...]) -> dict[str, AuxiliaryFunctionProps]:
        """Parse *files* into one dict keyed by lower-cased name."""
        if not files:
            return {}

        with AuxiliaryFunctionParser(files) as afp:
            return afp.get_dict()
