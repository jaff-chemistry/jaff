"""The :class:`NetworkSpec` normalized parameters of a :class:`~jaff.Network`."""

from pathlib import Path
from typing import Any, Sequence

from ...config import NETWORKS_DIR, predefined_networks
from ...drivers import Toml
from ...errors import ParserError
from ..parsers import AuxiliaryFunctionParser
from ..parsers.auxiliary_func import AuxiliaryFunctionProps


class NetworkSpec:
    """Normalized construction parameters of a :class:`~jaff.Network`.

    ``Network`` bundles its constructor arguments into one of these (exposed as
    :attr:`Network.spec`) and reads them back from it.  Construction parses
    the raw arguments into their canonical forms:

    * ``fname`` is resolved to an absolute path (a filesystem path or a
      predefined network name; see :meth:`resolve_network_path`);
    * ``config`` (a ``jaff.toml`` path, or auto-detected next to the network
      file) is loaded into its parsed ``[network]`` section — a dict, since
      that is what the network actually consumes.
    * ``funcfile`` is coerced to ``bool`` / :class:`~pathlib.Path` / a list of them, then
      resolved to the actual ``.jfunc`` file (scanning next to the network
      file when ``True``) and its contents are parsed into :attr:`aux_funcs`.

    Every field is required — ``Network`` always supplies all of them, so the
    library defaults live in one place (the ``Network`` constructor signature).

    Attributes
    ----------
    fname : Path
        Resolved, absolute path to the network file.
    config : dict
        Parsed ``[network]`` section of the ``jaff.toml`` config (``{}`` when
        none is supplied or auto-detected).
    errors : bool
        If ``True``, conservation violations and duplicate reactions are fatal.
    label : str or None
        Optional human-readable label for the network.
    funcfile : bool | Path | list[Path]
        ``True`` to scan the network directory, ``False`` to skip, the
        resolved path of the ``.jfunc`` file actually used, or the paths of
        several ``.jfunc`` files parsed in order as one set.
    aux_funcs : dict[str, AuxiliaryFunctionProps]
        Parsed auxiliary functions from the ``.jfunc`` file, keyed by lower-cased
        name (``{}`` when none).
        Exposed for inspection/debugging.
    duplicate_policy : str
        How to resolve two rate coefficients sharing a reaction, mechanism, and
        temperature range: ``"preserve-first"`` (keep the first, drop later
        ones), ``"preserve-last"`` (keep the last), or ``"error"`` (raise).
        Resolved from the constructor argument, else the network ``jaff.toml``
        ``[network].duplicate_policy`` key, else ``"preserve-first"``.
    expand_nuclei : bool
        Whether density symbols are rewritten in terms of ``nH``.
    rad_bands : list
        Radiation-field band definitions.
    rad_powerlaw_index : int | float
        Spectral power-law index of the radiation field.
    rad_energy_density : bool
        Whether the radiation field is given as an energy density.
    c : float or str
        Speed of light in the unit system used by the network.
    _from_cli : bool
        Internal flag marking construction from the command-line interface.
    _metadata : dict
        Internal per-reaction/network metadata carried through construction.
    """

    DUPLICATE_POLICIES = ["preserve-first", "preserve-last", "error"]

    def __init__(
        self,
        fname: str | Path,
        config: str | Path | None,
        errors: bool,
        label: str | None,
        funcfile: bool | str | Path | Sequence[str | Path],
        duplicate_policy: str | None,
        expand_nuclei: bool,
        _from_cli: bool,
        _metadata: dict[str, Any],
    ):
        self.fname: Path = self._resolve_network_path(fname)
        self.config: dict[str, Any] = self._load_config(config, self.fname)
        self.errors: bool = errors
        self.label: str | None = label

        # True: scan the network directory.  False: skip.  Path: use as given.
        # A list of paths: parse them in order as one set of functions.
        self.funcfile: bool | Path | list[Path] = self._coerce_funcfile(funcfile)
        resolved_policy = (
            duplicate_policy or self.config.get("duplicate_policy") or "preserve-first"
        )
        if resolved_policy not in self.DUPLICATE_POLICIES:
            raise ValueError(
                f"Invalid duplicate policy: {resolved_policy}\n"
                f"Valid duplicate policies are {', '.join(self.DUPLICATE_POLICIES)}"
            )
        self.duplicate_policy: str = resolved_policy
        # Resolves funcfile to the actual .jfunc path (when True) and parses it.
        self.aux_funcs: dict[str, AuxiliaryFunctionProps] = self._load_aux_funcs()
        self.expand_nuclei: bool = expand_nuclei
        self._from_cli: bool = _from_cli
        self._metadata: dict[str, Any] = _metadata

    @staticmethod
    def _coerce_funcfile(
        funcfile: bool | str | Path | Sequence[str | Path],
    ) -> bool | Path | list[Path]:
        """Check *funcfile* and turn paths into :class:`~pathlib.Path` objects.

        Raises
        ------
        ParserError
            If *funcfile* is not a bool, a path or a non-empty list of paths.
        """
        if isinstance(funcfile, bool):
            return funcfile
        if isinstance(funcfile, (str, Path)):
            return Path(funcfile)
        if (
            isinstance(funcfile, (list, tuple))
            and funcfile
            and all(isinstance(f, (str, Path)) for f in funcfile)
        ):
            return [Path(f) for f in funcfile]
        raise ParserError(
            "funcfile accepts True/False/str/Path or a non-empty list of paths, "
            f"got {funcfile!r}"
        )

    def _load_aux_funcs(self) -> dict[str, AuxiliaryFunctionProps]:
        """Detect and parse the auxiliary ``.jfunc`` file into a dict.

        When :attr:`funcfile` is ``True``, scans next to the network file for
        ``<network>.jfunc`` (both ``<name>.jfunc`` and ``<stem>.jfunc``) and
        rewrites :attr:`funcfile` to the resolved path.  ``False`` skips loading.

        Returns
        -------
        dict[str, AuxiliaryFunctionProps]
            Parsed auxiliary functions, or ``{}`` when there is no ``.jfunc``.

        Raises
        ------
        FileNotFoundError
            If :attr:`funcfile` is an explicit path that does not exist.
        """
        if self.funcfile is False:
            return {}

        if self.funcfile is True:
            candidates = [
                Path(f"{self.fname}.jfunc"),
                self.fname.with_suffix(".jfunc"),
            ]
            for candidate in candidates:
                if candidate.exists():
                    self.funcfile = candidate
                    break
            else:
                return {}

        files = self.funcfile if isinstance(self.funcfile, list) else [self.funcfile]
        for path in files:
            assert isinstance(path, Path)
            if not path.exists():
                raise FileNotFoundError(path)

        with AuxiliaryFunctionParser(self.funcfile) as afp:
            return afp.get_dict()

    @staticmethod
    def _load_config(config: str | Path | None, fname: Path) -> dict[str, Any]:
        """Locate and parse a ``jaff.toml`` config, returning its ``[network]`` section.

        When *config* is ``None``, auto-detects ``<network_dir>/jaff.toml`` next
        to the (resolved) network file *fname*.

        Parameters
        ----------
        config : str | Path | None
            Explicit path to a ``jaff.toml`` config file, or ``None`` to
            auto-detect.
        fname : Path
            Resolved network file path, used to auto-detect a sibling config.

        Returns
        -------
        dict
            The parsed ``[network]`` section, or ``{}`` when no config exists.
        """
        if config is None:
            candidate = fname.parent / "jaff.toml"
            if not candidate.exists():
                return {}
            config = candidate

        return Toml(Path(config).resolve()).get_key("network") or {}

    @staticmethod
    def _resolve_network_path(fname: str | Path) -> Path:
        """Resolve *fname* to a network file path or a predefined network name.

        A predefined network name wins over a same-named path on disk.  A
        predefined name is a sub-directory of :data:`~jaff.config.NETWORKS_DIR`
        that contains exactly one ``.jet`` file.  Non-predefined names are
        treated as filesystem paths, with relative paths resolved against the
        current working directory.

        Parameters
        ----------
        fname : str | Path
            A filesystem path or a predefined network name.

        Returns
        -------
        Path
            The resolved, absolute network file path.

        Raises
        ------
        FileNotFoundError
            If *fname* is neither an existing file nor a predefined name, or a
            predefined network directory has no ``.jet`` file.
        ParserError
            If a predefined network directory has more than one ``.jet`` file.
        """
        p = Path(fname)
        abspath = p.resolve()

        names = predefined_networks()
        if p.name not in names:
            if not abspath.exists():
                raise FileNotFoundError(f"Network file '{fname}' not found")

            return abspath

        ndir = NETWORKS_DIR / p.name
        jets = sorted(f for f in ndir.iterdir() if f.suffix.lower() == ".jet")
        if not jets:
            raise FileNotFoundError(f"No .jet file in predefined network '{p.name}'")

        if len(jets) > 1:
            raise ParserError(
                f"Predefined network '{p.name}' has multiple .jet files: "
                f"{[j.name for j in jets]}"
            )

        return jets[0].resolve()
