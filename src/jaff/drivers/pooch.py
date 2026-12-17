# ABOUTME: Downloads JAFF data files (cross sections, shielding, radiation, dust)
# ABOUTME: with pooch into DATA_DIR/.downloads and installs them where readers look.
"""
Remote data fetching for JAFF's data directory.

:class:`Pooch` wraps a :class:`pooch.Pooch` fetcher whose file registry is
downloaded from the mirror.  Downloads are hash-verified and cached under
``DATA_DIR/.downloads/``; each is then installed at ``DATA_DIR/<filename>`` by
:func:`~jaff.drivers._install.install_file`.  Each ``download_*`` function
fetches the files of one data family.

Several processes may share one data directory (parallel test workers, batch
jobs), so the registry refresh and each download + install run under an
inter-process lock, ``DATA_DIR/.downloads/.lock``: the first process downloads
and installs, the others wait and then find the verified files in place.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

import pooch
from filelock import FileLock
from rich.filesize import decimal
from rich.progress import TaskID

from ..config import DATA_DIR
from ..io._logger import JaffLogger, jaff_progress
from ._install import file_sha256, install_file

pooch.get_logger().setLevel(logging.WARNING)


class _JaffProgressBar:
    """tqdm-compatible adapter so pooch renders downloads on ``jaff_progress``.

    pooch's :class:`~pooch.HTTPDownloader` drives any progress object through a
    tqdm-like protocol: it assigns ``.total`` (bytes) before the transfer,
    calls ``.update(n)`` per chunk, then ``.reset()``, ``.update(total)`` and
    ``.close()`` at the end.  This maps those calls onto a task on the shared
    JAFF Rich bar.  :meth:`reset` does not zero the byte counter, so the final
    ``.update(total)`` adds to the running count; the displayed percent is
    capped at 100 and the task is removed by :meth:`close` straight after.

    The shared bar's ``MofNCompleteColumn`` renders task counts as plain
    integers, which would expose raw byte totals.  To keep the bar readable the
    task is driven by completion *percent* (0-100) while the human-readable
    transferred / total size is shown in the description via
    :func:`rich.filesize.decimal`.
    """

    def __init__(self, description: str = "Downloading") -> None:
        self.description = description
        self.total: int | None = None
        self._downloaded: int = 0
        self._task_id: TaskID | None = None

    def _label(self) -> str:
        if self.total:
            return f"{self.description} ({decimal(self._downloaded)} / {decimal(self.total)})"
        return f"{self.description} ({decimal(self._downloaded)})"

    def _percent(self) -> float:
        if not self.total:
            return 0.0
        return min(100.0, 100.0 * self._downloaded / self.total)

    def _ensure_task(self) -> TaskID:
        if self._task_id is None:
            self._task_id = jaff_progress.add_task(self._label(), total=100)
        return self._task_id

    def update(self, n: int) -> None:
        task_id = self._ensure_task()
        self._downloaded += n
        jaff_progress.update(
            task_id, completed=self._percent(), description=self._label()
        )
        jaff_progress.refresh()

    def reset(self) -> None:
        if self._task_id is not None:
            jaff_progress.update(self._task_id, completed=100, description=self._label())
            jaff_progress.refresh()

    def close(self) -> None:
        if self._task_id is not None:
            jaff_progress.remove_task(self._task_id)
            self._task_id = None
            self._downloaded = 0


class Pooch:
    """Cached wrapper around a :class:`pooch.Pooch` data fetcher.

    Instances are deduplicated by ``base_url`` + ``cache_path``: constructing a
    :class:`Pooch` with the same pair returns the previously created instance
    from the class-level ``_registry``, avoiding redundant fetcher objects for
    the same remote source.

    The registry of downloadable files (names, hashes, URLs) is downloaded from
    ``registry.txt`` under ``base_url`` (fetched unverified, since its own hash
    is not known ahead of time).

    Downloads (compressed, hash-verified against the registry) are cached in
    ``<cache_path>/.downloads/``; :func:`~jaff.drivers._install.install_file`
    then installs each one at ``<cache_path>/<filename>`` -- HDF5 files
    uncompressed and contiguous for fast reads, other files as byte copies.
    """

    _registry: dict[str, Pooch] = {}

    def __new__(cls, base_url: str, cache_path: Path) -> Pooch:
        """Return the cached instance for ``base_url``/``cache_path`` if any.

        Builds a registry key from the two arguments. If the key is already
        present, the stored instance is returned; otherwise a new instance is
        created, registered under the key, and returned.
        """
        key = f"_{base_url}__{cache_path}"
        if key in cls._registry:
            return cls._registry[key]

        instance = super().__new__(cls)
        cls._registry[key] = instance

        return instance

    def __init__(self, base_url: str, cache_path: Path) -> None:
        """Create the underlying pooch fetcher and load the file registry.

        Parameters
        ----------
        base_url : str
            Root URL the registered files are downloaded from.
        cache_path : Path
            Install root: files are installed at ``cache_path/<filename>``;
            downloads are cached in ``cache_path/.downloads``.

        Notes
        -----
        ``__new__`` returns cached instances, but Python still re-invokes
        ``__init__`` on each construction. The ``_initialized`` guard makes
        repeat calls a no-op so the fetcher and registry are built only once.

        When ``JAFF_OFFLINE`` is set, the fetcher is created but no registry is
        downloaded or loaded.  Otherwise a fresh ``registry.txt`` is fetched into
        ``cache_path/.downloads``; if that fails (network error or empty file),
        the previously cached ``.downloads/registry.txt`` is used instead, and
        the error is re-raised only when no cached registry exists.

        The refresh runs under the data directory's inter-process lock,
        ``cache_path/.downloads/.lock``, as every :meth:`fetch_file` does.
        """
        if getattr(self, "_initialized", False):
            return

        self.logger = JaffLogger().get_logger()
        self.install_root: Path = Path(cache_path)
        download_dir = self.install_root / ".downloads"
        self.pooch: pooch.Pooch = pooch.create(
            path=download_dir,
            base_url=base_url,
            registry=None,
        )
        # Created here, taken (and its file made) only around downloads.
        self._lock = FileLock(download_dir / ".lock")
        if os.environ.get("JAFF_OFFLINE"):
            self._initialized = True
            return

        download_dir.mkdir(parents=True, exist_ok=True)
        with self._lock:
            self._refresh_registry(base_url, download_dir)
        self._initialized = True

    def _refresh_registry(self, base_url: str, download_dir: Path) -> None:
        """Download a fresh ``registry.txt``, falling back to the cached one."""
        cached_registry = download_dir / "registry.txt"
        # Registries cached by older versions live next to the installed files.
        legacy_registry = self.install_root / "registry.txt"
        if not cached_registry.exists() and legacy_registry.exists():
            legacy_registry.replace(cached_registry)

        (download_dir / "registry.txt.new").unlink(missing_ok=True)
        try:
            fresh_registry = Path(
                pooch.retrieve(
                    url=f"{base_url}/registry.txt",
                    known_hash=None,
                    fname="registry.txt.new",
                    path=download_dir,
                )
            )
            if fresh_registry.stat().st_size == 0:
                raise ValueError("downloaded registry.txt is empty")
            fresh_registry.replace(cached_registry)
        except Exception:
            if not cached_registry.exists():
                raise

        self.pooch.load_registry(cached_registry)

    def _registry_hash(self, filename: str) -> str:
        """Registry sha256 for *filename*, without any ``algorithm:`` prefix."""
        return self.pooch.registry[filename].split(":")[-1]

    def _migrate(self, filename: str) -> None:
        """Adopt a verified file left at the install path by older versions.

        Older versions cached downloads directly at the install path.  If the
        download cache lacks *filename* but the install path holds a file whose
        hash matches the registry, move it into the cache instead of
        downloading it again; :meth:`fetch_file` then installs a fresh copy.
        """
        cached = Path(self.pooch.abspath) / filename
        installed = self.install_root / filename
        if cached.exists() or not installed.exists():
            return
        if file_sha256(installed) != self._registry_hash(filename):
            return
        cached.parent.mkdir(parents=True, exist_ok=True)
        installed.replace(cached)

    def fetch_file(self, filename: str) -> None:
        """Download ``filename`` from the registry and install it locally.

        The compressed download is cached (and hash-verified) under
        ``.downloads/``, with progress shown on the shared JAFF Rich bar via
        :class:`_JaffProgressBar`; it is then installed at the usual path by
        :func:`~jaff.drivers._install.install_file` (HDF5 uncompressed).
        Does nothing when ``JAFF_OFFLINE`` is set.

        Runs under the data directory's inter-process lock: a process that
        finds another one downloading waits for it, then finds the verified
        download and installed file in place and downloads nothing.
        """
        if os.environ.get("JAFF_OFFLINE"):
            return
        with self._lock:
            self._fetch(filename)

    def _fetch(self, filename: str) -> None:
        """Download and install ``filename``; the caller holds the lock."""
        self._migrate(filename)
        target = self.install_root / filename
        source_hash = self._registry_hash(filename)

        def _install(fname: str, action: str, _pooch: pooch.Pooch) -> str:
            install_file(Path(fname), target, source_hash, self.logger)
            return fname

        self.pooch.fetch(
            filename,
            processor=_install,
            progressbar=_JaffProgressBar(f"Downloading {filename}"),  # ty: ignore[invalid-argument-type]
        )


def download_xsecs() -> None:
    """Fetch the photochemistry cross-section data files into ``DATA_DIR/xsecs``.

    Downloads the Leiden, NORAD, and Verner cross-section files from the ANU
    mirror. Compressed downloads are cached under ``DATA_DIR/.downloads/xsecs``
    (a cached, hash-valid download is not fetched again) and installed in
    ``DATA_DIR/xsecs`` (HDF5 files uncompressed).
    """
    pooch = Pooch(
        "https://www.mso.anu.edu.au/~anishs",
        DATA_DIR,
    )
    for file in ["xsecs/leiden.hdf5", "xsecs/norad.hdf5", "xsecs/verner_1996.csv"]:
        pooch.fetch_file(file)


def download_shielding() -> None:
    """Fetch the line-shielding data files into ``DATA_DIR/shielding``.

    Downloads the collapsed Leiden line-shielding HDF5 file from the ANU
    mirror. The compressed download is cached under
    ``DATA_DIR/.downloads/shielding`` (a cached, hash-valid download is not
    fetched again) and installed uncompressed in ``DATA_DIR/shielding``.
    """
    pooch = Pooch(
        "https://www.mso.anu.edu.au/~anishs",
        DATA_DIR,
    )

    for file in ["shielding/leiden.hdf5"]:
        pooch.fetch_file(file)


def download_background_radiation() -> None:
    """Fetch the background-radiation data file into ``DATA_DIR/background_radiation``.

    Downloads the collapsed background-radiation HDF5 file from the ANU mirror.
    The compressed download is cached under
    ``DATA_DIR/.downloads/background_radiation`` (a cached, hash-valid download
    is not fetched again) and installed uncompressed in
    ``DATA_DIR/background_radiation``.
    """
    pooch = Pooch(
        "https://www.mso.anu.edu.au/~anishs",
        DATA_DIR,
    )

    for file in ["background_radiation/radiation.hdf5"]:
        pooch.fetch_file(file)


def download_dust() -> None:
    """Fetch the dust data file into ``DATA_DIR/dust``.

    Downloads ``dust/dust.hdf5`` from the ANU mirror. The compressed download
    is cached under ``DATA_DIR/.downloads/dust`` (a cached, hash-valid download
    is not fetched again) and installed uncompressed in ``DATA_DIR/dust``.
    """
    pooch = Pooch(
        "https://www.mso.anu.edu.au/~anishs",
        DATA_DIR,
    )

    for file in ["dust/dust.hdf5"]:
        pooch.fetch_file(file)
