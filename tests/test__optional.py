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

import types
from unittest import mock

import pandas as pd
import pytest

from recount3 import _optional


def test_format_optional_dep_error_known_module() -> None:
    """Known modules use a pre-configured install command."""
    msg = _optional._format_optional_dependency_import_error("biocframe")
    assert "biocframe" in msg
    assert 'pip install "recount3[biocpy]"' in msg
    assert "Original import error" not in msg


def test_format_optional_dep_error_unknown_module() -> None:
    """Unknown modules fall back to 'pip install <name>'."""
    msg = _optional._format_optional_dependency_import_error("some_unknown_pkg")
    assert "pip install some_unknown_pkg" in msg


def test_format_optional_dep_error_with_exception() -> None:
    """When exc is provided, the original error appears in the message."""
    exc = ImportError("no module named x")
    msg = _optional._format_optional_dependency_import_error("mymod", exc)
    assert "Original import error" in msg
    assert "no module named x" in msg


def test_format_optional_dep_error_without_exception() -> None:
    """When exc is None the error detail section is absent."""
    msg = _optional._format_optional_dependency_import_error("mymod")
    assert "Original import error" not in msg


def test_format_optional_dep_failure_shows_exc_and_guidance() -> None:
    """Failure message includes the exception repr and install guidance."""
    exc = RuntimeError("shared library missing")
    msg = _optional._format_optional_dependency_import_failure("pyBigWig", exc)
    assert "could not be imported" in msg
    assert repr(exc) in msg
    assert "pip install" in msg


def test_import_optional_module_returns_real_module() -> None:
    """A genuinely installed module is returned."""
    mod = _optional.import_optional_module("pandas")
    assert mod is pd


def test_import_optional_module_not_found_raises_import_error() -> None:
    """A missing module raises ImportError with install guidance."""
    with pytest.raises(ImportError, match="pip install"):
        _optional.import_optional_module("__r3test_definitely_absent_xyz__")


def test_import_optional_module_load_failure_raises_import_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A non-ModuleNotFoundError during import raises ImportError."""
    _optional.import_optional_module.cache_clear()
    monkeypatch.setattr(
        _optional.importlib,
        "import_module",
        mock.Mock(side_effect=RuntimeError("broken native ext")),
    )
    with pytest.raises(ImportError, match="could not be imported"):
        _optional.import_optional_module("__r3test_broken_ext__")
    _optional.import_optional_module.cache_clear()


def test_get_module_attribute_returns_existing_attribute() -> None:
    """An existing attribute is returned directly."""
    result = _optional._get_module_attribute(
        pd, "DataFrame", module_name="pandas"
    )
    assert result is pd.DataFrame


def test_get_module_attribute_missing_raises_import_error() -> None:
    """A missing attribute raises ImportError with guidance."""
    fake_mod = types.ModuleType("fake_module")
    with pytest.raises(ImportError, match="pip install fake_module"):
        _optional._get_module_attribute(
            fake_mod,
            "NonExistentClass",
            module_name="fake_module",
        )


def test_get_biocframe_class_returns_biocframe() -> None:
    """get_biocframe_class returns the BiocFrame class."""
    biocframe = pytest.importorskip("biocframe")
    cls = _optional.get_biocframe_class()
    assert cls is biocframe.BiocFrame


def test_get_biocframe_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates unchanged."""
    with (
        mock.patch(
            "recount3._optional.import_optional_module",
            return_value=types.ModuleType("biocframe"),
        ),
        mock.patch(
            "recount3._optional._get_module_attribute",
            side_effect=ImportError("no BiocFrame"),
        ),
    ):
        with pytest.raises(ImportError, match="no BiocFrame"):
            _optional.get_biocframe_class()


def test_get_genomicranges_class_returns_genomicranges() -> None:
    """get_genomicranges_class returns the GenomicRanges class."""
    genomicranges = pytest.importorskip("genomicranges")
    cls = _optional.get_genomicranges_class()
    assert cls is genomicranges.GenomicRanges


def test_get_genomicranges_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._optional.import_optional_module",
            return_value=types.ModuleType("genomicranges"),
        ),
        mock.patch(
            "recount3._optional._get_module_attribute",
            side_effect=ImportError("no GenomicRanges"),
        ),
    ):
        with pytest.raises(ImportError, match="no GenomicRanges"):
            _optional.get_genomicranges_class()


def test_get_summarizedexperiment_class_returns_class() -> None:
    """get_summarizedexperiment_class returns SummarizedExperiment."""
    se = pytest.importorskip("summarizedexperiment")
    cls = _optional.get_summarizedexperiment_class()
    assert cls is se.SummarizedExperiment


def test_get_summarizedexperiment_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._optional.import_optional_module",
            return_value=types.ModuleType("summarizedexperiment"),
        ),
        mock.patch(
            "recount3._optional._get_module_attribute",
            side_effect=ImportError("no SE"),
        ),
    ):
        with pytest.raises(ImportError, match="no SE"):
            _optional.get_summarizedexperiment_class()


def test_get_ranged_summarizedexperiment_class_returns_class() -> None:
    """Returns the RangedSummarizedExperiment class."""
    se = pytest.importorskip("summarizedexperiment")
    cls = _optional.get_ranged_summarizedexperiment_class()
    assert cls is se.RangedSummarizedExperiment


def test_get_ranged_summarizedexperiment_class_propagates_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._optional.import_optional_module",
            return_value=types.ModuleType("summarizedexperiment"),
        ),
        mock.patch(
            "recount3._optional._get_module_attribute",
            side_effect=ImportError("no RSE"),
        ),
    ):
        with pytest.raises(ImportError, match="no RSE"):
            _optional.get_ranged_summarizedexperiment_class()


def test_get_pybigwig_module_delegates_to_import_optional() -> None:
    """get_pybigwig_module calls import_optional_module('pyBigWig')."""
    fake_mod = types.ModuleType("pyBigWig")
    with mock.patch(
        "recount3._optional.import_optional_module",
        return_value=fake_mod,
    ) as mock_import:
        result = _optional.get_pybigwig_module()
    mock_import.assert_called_once_with("pyBigWig")
    assert result is fake_mod


def test_get_pybigwig_module_propagates_import_error() -> None:
    """ImportError is propagated when pyBigWig is absent."""
    with mock.patch(
        "recount3._optional.import_optional_module",
        side_effect=ImportError("pyBigWig not installed"),
    ):
        with pytest.raises(ImportError, match="pyBigWig not installed"):
            _optional.get_pybigwig_module()


def test_ensure_anndata_support_probes_both_modules() -> None:
    """Both anndata and delayedarray are probed, in that order."""
    with mock.patch("recount3._optional.import_optional_module") as mock_import:
        _optional.ensure_anndata_support()

    assert [c.args[0] for c in mock_import.call_args_list] == [
        "anndata",
        "delayedarray",
    ]


def test_ensure_anndata_support_missing_delayedarray_raises() -> None:
    """delayedarray is required even when anndata is installed."""

    def _fake_import(name: str) -> types.ModuleType:
        if name == "delayedarray":
            raise ImportError('pip install "recount3[anndata]"')
        return types.ModuleType(name)

    with mock.patch(
        "recount3._optional.import_optional_module", side_effect=_fake_import
    ):
        with pytest.raises(ImportError, match=r"recount3\[anndata\]"):
            _optional.ensure_anndata_support()


def test_get_anndata_module_delegates_to_import_optional() -> None:
    """get_anndata_module calls import_optional_module('anndata')."""
    fake_mod = types.ModuleType("anndata")
    with mock.patch(
        "recount3._optional.import_optional_module",
        return_value=fake_mod,
    ) as mock_import:
        result = _optional.get_anndata_module()

    assert result is fake_mod
    mock_import.assert_called_once_with("anndata")


def test_anndata_install_command_names_the_extra() -> None:
    """A missing anndata points at the extra, not a bare pip install."""
    message = _optional._format_optional_dependency_import_error("anndata")
    assert 'pip install "recount3[anndata]"' in message
