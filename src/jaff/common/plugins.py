# ABOUTME: load_plugins(): imports the repo-root plugins folder as the package jaff.plugins
# ABOUTME: (public packages and modules, reaction folders by exact name, once) to register
"""Loading of the repo-root ``plugins`` folder."""

from __future__ import annotations

import importlib.util
import inspect
import sys
from importlib import import_module
from pathlib import Path

from ..config._config import PLUGINS_DIR

PACKAGE = "jaff.plugins"
"""The package name the ``plugins`` folder is imported as."""

REACTIONS = "reactions"
"""The folder of ``plugins`` holding one folder per reaction, named by its serialization."""

_LOADED = False


def load_plugins() -> None:
    """Import the ``plugins`` folder (:data:`~jaff.config.PLUGINS_DIR`) once.

    The folder is imported as the package ``jaff.plugins``, then, at any depth, every
    public package (a folder with an ``__init__.py``) and every public module in it,
    so the ``register`` decorators of the plugins run.  Public means the name does not
    start with ``_``: private packages and modules (``_utils``, ``_fits.py``) are
    imported only by the plugins that use them.

    A folder of ``plugins/reactions`` is named by its reaction's serialization
    (``H.H._GRAIN__H2``) and imported as ``jaff.plugins.reactions.<module_name(folder)>``;
    there only a folder that is a valid identifier starting with ``_`` is private.  A
    missing ``plugins`` folder loads nothing.  Called by every
    :class:`~jaff.common.registry.Registry` on its first lookup, so importing jaff
    loads no plugin.
    """
    global _LOADED
    if _LOADED:
        return

    _LOADED = True
    if not (PLUGINS_DIR / "__init__.py").is_file():
        return

    _load_package(PACKAGE, PLUGINS_DIR)
    _import_tree(PACKAGE, PLUGINS_DIR)


def module_name(folder: str) -> str:
    """The module name a reaction folder is imported under: *folder*, escaped.

    Each character other than an ASCII letter or digit (``_`` included), and a leading
    digit, becomes ``_`` and its UTF-8 bytes in hex (``.`` -> ``_2e``, ``_`` -> ``_5f``),
    so different folders never share a module name (replacing ``.`` by ``_`` alone would
    give ``A__B._X`` and ``A._B__X`` the same one).

    Parameters
    ----------
    folder : str
        The folder name, a serialized reaction.

    Returns
    -------
    str
        A Python identifier, unique to *folder*.

    Examples
    --------
    >>> from jaff.common.plugins import module_name
    >>> module_name("H.H._GRAIN__H2")
    'H_2eH_2e_5fGRAIN_5f_5fH2'
    """
    return "".join(
        char
        if char.isascii() and char.isalnum() and not (i == 0 and char.isdigit())
        else "".join(f"_{byte:02x}" for byte in char.encode())
        for i, char in enumerate(folder)
    )


def reaction_folder(cls: type) -> str | None:
    """The reaction folder (``plugins/reactions/<folder>``) defining *cls*, or ``None``.

    Parameters
    ----------
    cls : type
        A plugin class.

    Returns
    -------
    str or None
        The folder name, a serialized reaction; ``None`` when *cls* is defined outside
        the reaction folders.
    """
    try:
        path = Path(inspect.getfile(cls)).resolve()
        relative = path.relative_to((PLUGINS_DIR / REACTIONS).resolve())
    except (TypeError, ValueError):
        return None

    if len(relative.parts) < 2 or _is_private_reaction_folder(relative.parts[0]):
        return None

    return relative.parts[0]


def _is_private_reaction_folder(name: str) -> bool:
    """Whether the folder *name* of ``plugins/reactions`` is a helper (``_utils``)."""
    return name.startswith("_") and name.isidentifier()


def _load_package(name: str, folder: Path) -> None:
    """Import the package at *folder* as *name*, whatever the folder is called."""
    spec = importlib.util.spec_from_file_location(
        name, folder / "__init__.py", submodule_search_locations=[str(folder)]
    )
    assert spec is not None and spec.loader is not None
    package = importlib.util.module_from_spec(spec)
    sys.modules[name] = package
    spec.loader.exec_module(package)


def _import_tree(name: str, path: Path) -> None:
    """Import the public modules and packages of the package *name* at *path*, recursively."""
    reactions = path == PLUGINS_DIR / REACTIONS
    for entry in sorted(path.iterdir()):
        if entry.is_file():
            if entry.suffix == ".py" and not entry.name.startswith("_"):
                import_module(f"{name}.{entry.stem}")
            continue

        if not (entry / "__init__.py").is_file():
            continue

        if reactions and not _is_private_reaction_folder(entry.name):
            subpackage = f"{name}.{module_name(entry.name)}"
            _load_package(subpackage, entry)
        elif entry.name.startswith("_"):
            continue
        else:
            subpackage = f"{name}.{entry.name}"
            import_module(subpackage)
        _import_tree(subpackage, entry)
