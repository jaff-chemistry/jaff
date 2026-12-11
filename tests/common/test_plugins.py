# ABOUTME: Tests for common.plugins.load_plugins: the repo-root plugins folder imported as
# ABOUTME: jaff.plugins (public packages and modules, reaction folders by exact name), once

import sys
from pathlib import Path

import pytest

import jaff.common.plugins as plugins_module
from jaff.common.plugins import load_plugins, module_name
from jaff.common.registry import Registry
from jaff.errors import RegistrationError


def _package(path: Path, body: str = "") -> None:
    """A package at *path*, with an ``__init__.py`` in every folder up to ``plugins``."""
    path.mkdir(parents=True, exist_ok=True)
    folder = path
    while folder.name != "plugins" and not (folder / "__init__.py").exists():
        (folder / "__init__.py").write_text("", encoding="utf-8")
        folder = folder.parent
    (path / "__init__.py").write_text(body, encoding="utf-8")


def _plugin_modules() -> list[str]:
    return [
        m for m in sys.modules if m == "jaff.plugins" or m.startswith("jaff.plugins.")
    ]


@pytest.fixture
def fresh(monkeypatch):
    """No plugins loaded yet; the plugin modules the test imports are dropped after it."""
    monkeypatch.setattr(plugins_module, "_LOADED", False)
    for name in _plugin_modules():
        monkeypatch.delitem(sys.modules, name)
    yield
    for name in _plugin_modules():
        sys.modules.pop(name)


@pytest.fixture
def tree(tmp_path, monkeypatch, fresh):
    """An empty plugins folder in place of the repo's."""
    root = tmp_path / "plugins"
    _package(root)
    monkeypatch.setattr(plugins_module, "PLUGINS_DIR", root)

    return root


def test_nested_packages_are_imported_as_jaff_plugins(tree):
    _package(tree / "physics" / "radiation" / "shielding", "LOADED = True\n")
    load_plugins()

    module = sys.modules["jaff.plugins.physics.radiation.shielding"]
    assert module.LOADED


def test_a_reaction_folder_is_named_by_its_serialization(tree):
    _package(tree / "reactions" / "H2._PHOTON__H.H" / "shielding", "LOADED = True\n")
    load_plugins()

    name = f"jaff.plugins.reactions.{module_name('H2._PHOTON__H.H')}.shielding"
    assert sys.modules[name].LOADED


@pytest.mark.parametrize(
    ("first", "second"),
    [("A__B._X", "A._B__X"), ("H+.e-__H", "H_2b.e-__H"), ("A.B__C", "A_B__C")],
)
def test_module_names_never_collide(first, second):
    assert module_name(first) != module_name(second)
    assert module_name(first).isidentifier()


def test_reaction_folders_with_colliding_mangled_names_both_load(tree):
    for folder in ("A__B._X", "A._B__X"):
        _package(tree / "reactions" / folder, f"FOLDER = {folder!r}\n")
    load_plugins()

    for folder in ("A__B._X", "A._B__X"):
        module = sys.modules[f"jaff.plugins.reactions.{module_name(folder)}"]
        assert module.FOLDER == folder


def test_every_public_module_is_imported(tree):
    _package(tree / "physics" / "model")
    (tree / "physics" / "model" / "simple.py").write_text("LOADED = True\n", "utf-8")
    load_plugins()

    assert sys.modules["jaff.plugins.physics.model.simple"].LOADED


def test_private_modules_are_not_imported(tree):
    _package(tree / "physics" / "model")
    helper = tree / "physics" / "model" / "_helper.py"
    helper.write_text("raise RuntimeError('imported')\n", encoding="utf-8")

    load_plugins()

    assert "jaff.plugins.physics.model._helper" not in sys.modules


def test_private_folders_are_not_imported(tree):
    _package(tree / "reactions" / "_utils", "raise RuntimeError('imported')\n")

    load_plugins()

    assert "jaff.plugins.reactions._utils" not in sys.modules


def test_relative_imports_work_inside_a_plugin(tree):
    _package(tree / "physics" / "_helpers", "VALUE = 3\n")
    _package(
        tree / "physics" / "model", "from .._helpers import VALUE\nDOUBLE = 2 * VALUE\n"
    )

    load_plugins()

    assert sys.modules["jaff.plugins.physics.model"].DOUBLE == 6


def test_plugins_load_once(tree, monkeypatch):
    monkeypatch.setattr(plugins_module, "IMPORTS", [], raising=False)
    _package(
        tree / "physics", "from jaff.common import plugins\nplugins.IMPORTS.append(1)\n"
    )

    load_plugins()
    load_plugins()

    assert plugins_module.IMPORTS == [1]


def test_a_missing_folder_loads_nothing(tmp_path, monkeypatch, fresh):
    monkeypatch.setattr(plugins_module, "PLUGINS_DIR", tmp_path / "absent")

    load_plugins()

    assert "jaff.plugins" not in sys.modules


def test_a_plugin_registers_into_a_registry_on_first_lookup(tree, monkeypatch):
    models = Registry("model", packages=[])
    monkeypatch.setattr(plugins_module, "MODELS", models, raising=False)
    _package(
        tree / "physics" / "simple",
        "from jaff.common import plugins\n"
        "@plugins.MODELS.register\n"
        "class Simple:\n"
        "    name, reaction = 'simple', None\n",
    )

    assert models.find("simple", None) is not None


def _bound_plugin(tree, monkeypatch, folder, reaction):
    """A plugin bound to *reaction*, written in the reaction folder *folder*."""
    models = Registry("model", packages=[])
    monkeypatch.setattr(plugins_module, "MODELS", models, raising=False)
    _package(tree / "reactions" / folder / "kind")
    (tree / "reactions" / folder / "kind" / "bound.py").write_text(
        "from jaff.common import plugins\n"
        "@plugins.MODELS.register\n"
        "class Bound:\n"
        f"    name, reaction = 'bound', {reaction!r}\n",
        encoding="utf-8",
    )

    return models


def test_a_plugin_in_its_reactions_folder_registers(tree, monkeypatch):
    models = _bound_plugin(tree, monkeypatch, "H.H._GRAIN__H2", "H.H._GRAIN__H2")

    assert models.find("bound", "H.H._GRAIN__H2") is not None


@pytest.mark.parametrize("reaction", ["H.H__H2", None])
def test_a_plugin_in_another_reactions_folder_is_rejected(tree, monkeypatch, reaction):
    models = _bound_plugin(tree, monkeypatch, "H.H._GRAIN__H2", reaction)

    with pytest.raises(RegistrationError, match=r"H\.H\._GRAIN__H2"):
        models.find("bound", reaction)


def test_the_repo_plugins_folder_is_used():
    from jaff.config import PLUGINS_DIR

    assert PLUGINS_DIR.name == "plugins"
    assert (PLUGINS_DIR / "__init__.py").is_file()
