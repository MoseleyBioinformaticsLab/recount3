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

from __future__ import annotations

import ast
import importlib
import inspect
import pathlib
import subprocess
import sys

import pytest

import recount3
from recount3 import types as r3_types


def test_package_imports_without_error() -> None:
    """Importing recount3 must not raise."""
    assert recount3 is not None


def test_version_accessible_at_top_level() -> None:
    """__version__ must be directly accessible from the package."""
    assert isinstance(recount3.__version__, str)
    assert recount3.__version__


def test_all_declared_exports_are_accessible() -> None:
    """Every name listed in __all__ must resolve on the package."""
    missing = [name for name in recount3.__all__ if not hasattr(recount3, name)]
    assert missing == [], f"Names in __all__ but not accessible: {missing}"


def test_all_is_a_non_empty_list() -> None:
    """__all__ must be a non-empty list of strings."""
    assert isinstance(recount3.__all__, list)
    assert len(recount3.__all__) > 0
    assert all(isinstance(name, str) for name in recount3.__all__)


def test_core_classes_are_exported() -> None:
    """Spot-check that the core public classes are present and are types."""
    for name in (
        "R3Resource",
        "R3ResourceDescription",
        "R3ResourceBundle",
        "BigWigFile",
        "R3Annotations",
        "R3GeneOrExonCounts",
        "R3JunctionCounts",
        "R3ProjectMetadata",
        "R3BigWig",
        "R3DataSources",
        "R3DataSourceMetadata",
        "R3CollectionMetadata",
    ):
        obj = getattr(recount3, name)
        assert isinstance(obj, type), f"{name} should be a class"


def test_search_functions_are_callable() -> None:
    """Spot-check that search helpers are callable."""
    for name in (
        "search_project_all",
        "search_annotations",
        "search_count_files_gene_or_exon",
        "search_count_files_junctions",
        "search_metadata_files",
        "search_bigwig_files",
        "search_data_sources",
        "search_data_source_metadata",
        "search_collections",
        "search_collection",
        "samples_for_project",
        "available_samples",
        "available_projects",
        "project_homes",
        "create_sample_project_lists",
        "annotation_ext",
        "annotation_label",
        "annotation_options",
    ):
        assert callable(getattr(recount3, name)), f"{name} should be callable"


def test_type_aliases_are_exported() -> None:
    """The type aliases must be re-exported, not just importable from .types."""
    for name in (
        "CacheMode",
        "CompatibilityMode",
        "FieldSpec",
        "StrPath",
        "StringOrIterable",
    ):
        assert getattr(recount3, name) is getattr(
            r3_types, name
        ), f"{name} must be the same object as recount3.types.{name}"


def test_se_submodule_is_a_declared_export() -> None:
    """``se`` is a deliberate public submodule, not an incidental attribute."""
    assert "se" in recount3.__all__
    assert recount3.se is sys.modules["recount3.se"]


def test_compute_submodule_is_a_declared_export() -> None:
    assert "compute" in recount3.__all__
    assert recount3.compute is sys.modules["recount3.compute"]


def test_submodules_are_exposed_by_a_bare_package_import(
    recount3_subprocess_env: dict[str, str],
) -> None:
    """Expose both submodules with a single ``import recount3``."""
    code = (
        "import recount3 as r3\n"
        "assert callable(r3.compute.compute_tpm)\n"
        "assert callable(r3.se.compute_tpm)\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
        env=recount3_subprocess_env,
    )
    assert result.returncode == 0, result.stderr


def test_se_submodule_is_reachable_from_the_package() -> None:
    """Keep documented ``r3.se`` paths callable during the migration."""
    for name in (
        "compute_read_counts",
        "compute_scale_factors",
        "compute_tpm",
        "expand_sra_attributes",
        "is_paired_end",
        "to_anndata",
        "transform_counts",
    ):
        assert callable(getattr(recount3.se, name)), f"r3.se.{name} missing"
        assert not hasattr(
            recount3, name
        ), f"{name} is a submodule helper, not a top-level export"


def test_error_classes_are_exported() -> None:
    """Error classes must be present and be exception subclasses."""
    for name in (
        "Recount3Error",
        "ConfigurationError",
        "CacheError",
        "DiscoveryError",
        "DownloadError",
        "LoadError",
        "CompatibilityError",
        "RangesError",
        "MissingRangesError",
        "RangesRetrievalError",
        "RangesParseError",
        "RangesCoverageError",
    ):
        assert name in recount3.__all__
        obj = getattr(recount3, name)
        assert isinstance(obj, type)
        assert issubclass(
            obj, Exception
        ), f"{name} should be an Exception subclass"


def test_config_helpers_are_exported() -> None:
    """Config class and cache helpers must be callable."""
    assert isinstance(recount3.Config, type)
    for name in (
        "default_config",
        "recount3_cache",
        "recount3_cache_files",
        "recount3_cache_rm",
    ):
        assert callable(getattr(recount3, name)), f"{name} should be callable"


def test_se_builders_are_callable() -> None:
    """SummarizedExperiment builders must be callable."""
    assert callable(recount3.build_summarized_experiment)
    assert callable(recount3.build_ranged_summarized_experiment)
    assert callable(recount3.create_rse)


def test_lazy_exports_match_the_type_checker_imports() -> None:
    """Type checkers must see each name in the module it is loaded from."""
    source = pathlib.Path(recount3.__file__).read_text(encoding="utf-8")
    block = next(
        node
        for node in ast.parse(source).body
        if isinstance(node, ast.If)
        and ast.unparse(node.test) == "TYPE_CHECKING"
    )
    static = {
        alias.name: (node.module or "").removeprefix("recount3.")
        for node in block.body
        if isinstance(node, ast.ImportFrom) and node.module != "recount3"
        for alias in node.names
    }
    assert static == recount3._MODULE_BY_NAME
    assert set(recount3.__all__) == {*static, "__version__", "compute", "se"}


@pytest.mark.parametrize("name", sorted(recount3._MODULE_BY_NAME))
def test_lazy_export_is_the_defining_modules_object(name: str) -> None:
    module = importlib.import_module(
        f"recount3.{recount3._MODULE_BY_NAME[name]}"
    )
    assert getattr(recount3, name) is getattr(module, name)


def test_public_names_are_introspectable() -> None:
    names = dir(recount3)
    assert set(recount3.__all__) <= set(names)
    assert {"bundle", "config", "errors", "search"} <= set(names)
    assert recount3.R3Resource in dict(inspect.getmembers(recount3)).values()


def test_unknown_attribute_raises_attribute_error() -> None:
    with pytest.raises(
        AttributeError, match="module 'recount3' has no attribute 'missing'"
    ):
        _ = recount3.missing


@pytest.mark.parametrize(
    "code",
    [
        pytest.param("recount3.errors.LoadError", id="submodule"),
        pytest.param("recount3.config.Config", id="submodule-class"),
        pytest.param("recount3.create_rse", id="export"),
        pytest.param("dir(recount3).index('create_rse')", id="dir"),
        pytest.param("exec('from recount3 import *; create_rse')", id="star"),
    ],
)
def test_names_resolve_after_a_bare_package_import(
    code: str, recount3_subprocess_env: dict[str, str]
) -> None:
    """Start from a fresh interpreter, where nothing has been loaded yet."""
    check = (
        "import sys, recount3\n"
        "assert not {'numpy', 'pandas', 'scipy'} & set(sys.modules)\n"
        f"{code}\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", check],
        capture_output=True,
        text=True,
        check=False,
        env=recount3_subprocess_env,
    )
    assert result.returncode == 0, result.stderr
