# Copyright (c) 2026, Alexander Alsalihi, Robert M. Flight, Hunter N.B. Moseley.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
# * All advertising materials mentioning features or use of this software must
#   display the following acknowledgement: This product includes software
#   developed by the copyright holder.
# * Neither the name of the copyright holder nor the names of its contributors
#   may be used to endorse or promote products derived from this software
#   without specific prior written permission.
# * If the source code is used in a published work, then proper citation of the
#   source code must be included with the published work.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS AS IS AND
# ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
# WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""Checks of the package layers documented in ``CONTRIBUTING.rst``."""

from __future__ import annotations

import ast
import graphlib
import pathlib
import subprocess
import sys

import pytest

import recount3

_PACKAGE_DIR = pathlib.Path(recount3.__file__).resolve().parent
_ROOT = "__init__"

_LAYERS = {
    "foundation": {
        "errors",
        "types",
        "version",
        "_defaults",
        "_descriptions",
        "_filesystem",
        "_metadata",
        "_optional",
    },
    "files": {"_bigwig", "_cache", "_download", "_export"},
    "computation": {"compute"},
    "configuration": {"config"},
    "resources": {"resource"},
    "search": {"search"},
    "bundles": {
        "_selection",
        "_sample_metadata",
        "_ranges",
        "_stacking",
        "_experiment",
        "bundle",
    },
    "experiments": {"se"},
    "command line": {"cli", "__main__"},
}

# The layers each layer may import besides itself.
_ALLOWED = {
    "foundation": set(),
    "files": {"foundation"},
    "computation": {"foundation"},
    "configuration": {"foundation", "files"},
    "resources": {"foundation", "files", "configuration"},
    "search": {"foundation", "configuration", "resources"},
    "bundles": {
        "foundation",
        "files",
        "configuration",
        "resources",
        "search",
    },
    "experiments": {
        "foundation",
        "files",
        "computation",
        "configuration",
        "search",
        "bundles",
    },
    "command line": {
        "foundation",
        "files",
        "configuration",
        "resources",
        "search",
        "bundles",
    },
}


def _package_imports(source: str, modules: set[str]) -> set[str]:
    """Return the package modules that ``source`` imports.

    Imports inside functions and ``TYPE_CHECKING`` blocks count too. Anything
    taken from the package root is reported as ``__init__``.
    """
    found = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            base = "recount3." * bool(node.level) + (node.module or "")
            base = base.rstrip(".")
            names = [f"{base}.{alias.name}" for alias in node.names]
        else:
            continue
        for name in names:
            package, _, rest = name.partition(".")
            if package == "recount3":
                module = rest.partition(".")[0]
                found.add(module if module in modules else _ROOT)
    return found


def _import_graph() -> dict[str, set[str]]:
    """Map every package module to the package modules it imports."""
    paths = {path.stem: path for path in _PACKAGE_DIR.glob("*.py")}
    return {
        name: _package_imports(path.read_text(encoding="utf-8"), set(paths))
        for name, path in paths.items()
    }


_GRAPH = _import_graph()


@pytest.mark.parametrize(
    "source, expected",
    [
        pytest.param("import recount3", {_ROOT}, id="root"),
        pytest.param("import recount3.errors", {"errors"}, id="dotted"),
        pytest.param("from recount3 import errors", {"errors"}, id="module"),
        pytest.param("from recount3 import R3Resource", {_ROOT}, id="export"),
        pytest.param(
            "from recount3.errors import LoadError", {"errors"}, id="member"
        ),
        pytest.param("from . import errors", {"errors"}, id="relative"),
        pytest.param(
            "from .errors import LoadError", {"errors"}, id="relative-member"
        ),
        pytest.param(
            "def load():\n    from recount3 import errors",
            {"errors"},
            id="nested",
        ),
        pytest.param("import pandas\nfrom numpy import nan", set(), id="other"),
    ],
)
def test_imports_are_recognized(source: str, expected: set[str]) -> None:
    assert _package_imports(source, {"errors", _ROOT}) == expected


def test_every_module_belongs_to_one_layer() -> None:
    """A new module must be placed in a layer here and in CONTRIBUTING.rst."""
    placed = sorted(name for layer in _LAYERS.values() for name in layer)
    assert placed == sorted(_GRAPH.keys() - {_ROOT})


@pytest.mark.parametrize("layer", _LAYERS)
def test_layer_imports_only_allowed_layers(layer: str) -> None:
    allowed = set().union(
        *(_LAYERS[name] for name in {layer, *_ALLOWED[layer]})
    )
    violations = {
        name: unexpected
        for name in _LAYERS[layer]
        if (unexpected := _GRAPH[name] - allowed)
    }
    assert violations == {}


def test_there_are_no_circular_imports() -> None:
    """``static_order`` raises ``CycleError`` naming the modules of a cycle."""
    order = list(graphlib.TopologicalSorter(_GRAPH).static_order())
    assert set(order) == set(_GRAPH)


def test_each_module_can_be_imported_first(
    recount3_subprocess_env: dict[str, str],
) -> None:
    """No module relies on another one having been imported before it.

    An empty stand-in for the package keeps ``recount3/__init__.py`` from
    importing everything, and every module starts without its siblings.
    """
    code = f"""
import importlib, sys, types
for name in {sorted(_GRAPH.keys() - {_ROOT, "__main__"})!r}:
    for loaded in [key for key in sys.modules if key.startswith("recount3")]:
        del sys.modules[loaded]
    package = types.ModuleType("recount3")
    package.__path__ = [{str(_PACKAGE_DIR)!r}]
    sys.modules["recount3"] = package
    importlib.import_module("recount3." + name)
"""
    result = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
        env=recount3_subprocess_env,
    )
    assert result.returncode == 0, result.stderr
