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

import sys
import types
from unittest import mock

import pandas as pd
import pytest

from recount3 import _optional


@pytest.mark.parametrize(
    "module_name, extra",
    [
        ("anndata", "anndata"),
        ("biocframe", "biocpy"),
        ("delayedarray", "anndata"),
        ("genomicranges", "biocpy"),
        ("pyarrow", "parquet"),
        ("pyBigWig", "bigwig"),
        ("pybiocfilecache", "pybiocfilecache"),
        ("summarizedexperiment", "biocpy"),
    ],
)
def test_install_command_names_the_extra(module_name, extra) -> None:
    assert f'pip install "recount3[{extra}]"' in _optional.install_command(
        module_name
    )


def test_import_optional_module_uses_python_module_cache(monkeypatch) -> None:
    assert _optional.import_optional_module("pandas") is pd
    replacement = types.ModuleType("pandas")
    monkeypatch.setitem(sys.modules, "pandas", replacement)
    assert _optional.import_optional_module("pandas") is replacement


def test_missing_module_has_concise_install_guidance(monkeypatch) -> None:
    monkeypatch.setitem(sys.modules, "some_unknown_pkg", None)
    with pytest.raises(ImportError) as raised:
        _optional.import_optional_module("some_unknown_pkg")

    assert "pip install some_unknown_pkg" in str(raised.value)
    assert "ModuleNotFoundError" not in str(raised.value)
    assert isinstance(raised.value.__cause__, ModuleNotFoundError)


@pytest.mark.parametrize(
    "module_name, cause",
    [
        ("anndata", ModuleNotFoundError("No module named 'h5py'", name="h5py")),
        ("pyBigWig", OSError("shared library missing")),
        ("biocframe", RuntimeError("initialization failed")),
    ],
)
def test_import_failure_preserves_cause_and_guidance(
    module_name, cause
) -> None:
    with (
        mock.patch.object(
            _optional.importlib, "import_module", side_effect=cause
        ),
        pytest.raises(ImportError) as raised,
    ):
        _optional.import_optional_module(module_name)

    message = str(raised.value)
    assert message.count("Optional dependency") == 1
    assert repr(cause) in message
    assert _optional.install_command(module_name) in message
    assert raised.value.__cause__ is cause


_CLASS_ACCESSORS = [
    pytest.param(
        _optional.get_biocframe_class, "biocframe", "BiocFrame", id="biocframe"
    ),
    pytest.param(
        _optional.get_genomicranges_class,
        "genomicranges",
        "GenomicRanges",
        id="genomicranges",
    ),
    pytest.param(
        _optional.get_summarizedexperiment_class,
        "summarizedexperiment",
        "SummarizedExperiment",
        id="se",
    ),
    pytest.param(
        _optional.get_ranged_summarizedexperiment_class,
        "summarizedexperiment",
        "RangedSummarizedExperiment",
        id="rse",
    ),
]


@pytest.mark.parametrize("accessor, module_name, class_name", _CLASS_ACCESSORS)
def test_get_optional_class_returns_class(
    accessor, module_name, class_name
) -> None:
    module = pytest.importorskip(module_name)
    assert accessor() is getattr(module, class_name)


@pytest.mark.parametrize("accessor, module_name, class_name", _CLASS_ACCESSORS)
def test_missing_class_reports_export_and_extra(
    accessor, module_name, class_name, monkeypatch
) -> None:
    monkeypatch.setitem(sys.modules, module_name, types.ModuleType(module_name))
    with pytest.raises(ImportError, match=class_name) as raised:
        accessor()
    assert "does not export" in str(raised.value)
    assert 'pip install "recount3[biocpy]"' in str(raised.value)
    assert isinstance(raised.value.__cause__, AttributeError)


def test_get_pybigwig_module_delegates_to_import_optional() -> None:
    """get_pybigwig_module calls import_optional_module('pyBigWig')."""
    module = types.ModuleType("pyBigWig")
    with mock.patch(
        "recount3._optional.import_optional_module",
        return_value=module,
    ) as import_module:
        pybigwig = _optional.get_pybigwig_module()
    import_module.assert_called_once_with("pyBigWig")
    assert pybigwig is module


def test_missing_pybigwig_also_offers_conda(monkeypatch) -> None:
    monkeypatch.setitem(sys.modules, "pyBigWig", None)
    with pytest.raises(ImportError, match="conda install") as raised:
        _optional.get_pybigwig_module()
    assert 'pip install "recount3[bigwig]"' in str(raised.value)


def test_ensure_anndata_support_probes_both_modules() -> None:
    """Both anndata and delayedarray are probed, in that order."""
    with mock.patch(
        "recount3._optional.import_optional_module"
    ) as import_module:
        _optional.ensure_anndata_support()

    assert [c.args[0] for c in import_module.call_args_list] == [
        "anndata",
        "delayedarray",
    ]


def test_ensure_anndata_support_missing_delayedarray_raises(
    monkeypatch,
) -> None:
    monkeypatch.setitem(sys.modules, "anndata", types.ModuleType("anndata"))
    monkeypatch.setitem(sys.modules, "delayedarray", None)
    with pytest.raises(ImportError, match="delayedarray") as raised:
        _optional.ensure_anndata_support()
    assert 'pip install "recount3[anndata]"' in str(raised.value)
