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

import builtins
import types
from typing import Any
from unittest import mock

import pandas as pd
import pytest

from recount3 import _export


def _any_parquet_engine() -> bool:
    """Return True when pandas can resolve any Parquet engine here."""
    import importlib.util

    return any(
        importlib.util.find_spec(name) is not None
        for name in ("pyarrow", "fastparquet")
    )


def test_ensure_parquet_engine_returns_resolved_engine_name() -> None:
    """The name pandas resolved is returned, for logging."""
    pytest.importorskip("pandas.io.parquet")
    if not _any_parquet_engine():
        pytest.skip("No Parquet engine installed.")
    assert _export.ensure_parquet_engine() in {
        "pyarrow",
        "fastparquet",
    }


def test_ensure_parquet_engine_honours_fastparquet_selection() -> None:
    """A fastparquet-only installation is a supported installation."""

    class FastParquetImpl:
        pass

    with mock.patch(
        "pandas.io.parquet.get_engine", return_value=FastParquetImpl()
    ):
        assert _export.ensure_parquet_engine() == "fastparquet"


def test_ensure_parquet_engine_unknown_impl_reports_auto() -> None:
    """An engine pandas gained later is accepted, just not named."""

    class _SomeFutureImpl:
        pass

    with mock.patch(
        "pandas.io.parquet.get_engine", return_value=_SomeFutureImpl()
    ):
        assert _export.ensure_parquet_engine() == "auto"


def test_ensure_parquet_engine_missing_engine_gives_install_command() -> None:
    """A missing engine raises ImportError naming the extra to install."""
    with mock.patch(
        "pandas.io.parquet.get_engine",
        side_effect=ImportError("Unable to find a usable engine"),
    ):
        with pytest.raises(ImportError) as excinfo:
            _export.ensure_parquet_engine()

    message = str(excinfo.value)
    assert 'pip install "recount3[parquet]"' in message
    assert ".tsv" in message
    assert "Unable to find a usable engine" in message


def test_ensure_parquet_engine_reports_configured_engine() -> None:
    """An explicit io.parquet.engine option is named in the error."""
    with (
        mock.patch(
            "pandas.io.parquet.get_engine",
            side_effect=ImportError("nope"),
        ),
        mock.patch("pandas.get_option", return_value="fastparquet"),
    ):
        with pytest.raises(ImportError, match="fastparquet") as raised:
            _export.ensure_parquet_engine()
    assert "pip install fastparquet" in str(raised.value)
    assert "recount3[parquet]" not in str(raised.value)


def test_ensure_parquet_engine_propagates_bad_engine_option() -> None:
    """A bogus io.parquet.engine value stays a ValueError."""
    with mock.patch(
        "pandas.io.parquet.get_engine",
        side_effect=ValueError("engine must be one of"),
    ):
        with pytest.raises(ValueError, match="engine must be one of"):
            _export.ensure_parquet_engine()


def test_sparse_column_names_lists_only_sparse_columns() -> None:
    """Dense columns are not reported."""
    frame = pd.DataFrame({"dense": [1, 2]})
    frame["sparse"] = pd.arrays.SparseArray([0, 3])
    assert _export.sparse_column_names(frame) == ["sparse"]


def test_sparse_column_names_empty_for_dense_frame() -> None:
    """A fully dense frame reports nothing."""
    frame = pd.DataFrame({"a": [1, 2], "b": [3.0, 4.0]})
    assert _export.sparse_column_names(frame) == []


def test_densify_sparse_columns_converts_to_subtype() -> None:
    """Sparse columns become dense columns of their subtype."""
    frame = pd.DataFrame({"dense": [1, 2]})
    frame["sparse"] = pd.arrays.SparseArray([0, 3], dtype="int64")

    dense = _export.densify_sparse_columns(frame)

    assert _export.sparse_column_names(dense) == []
    assert dense["sparse"].dtype == "int64"
    assert dense["sparse"].tolist() == [0, 3]
    assert dense["dense"].tolist() == [1, 2]


def test_densify_sparse_columns_returns_dense_frame_unchanged() -> None:
    """A dense frame is returned as-is, without a copy."""
    frame = pd.DataFrame({"a": [1, 2]})
    assert _export.densify_sparse_columns(frame) is frame


class _FakeAnnData:
    """Minimal stand-in exposing the obs/var frames the helpers touch."""

    def __init__(self, obs: pd.DataFrame, var: pd.DataFrame) -> None:
        self.obs = obs
        self.var = var


def test_normalize_anndata_casts_all_missing_object_columns() -> None:
    """An all-None object column becomes all-NaN float64."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"empty": [None, None]}),
        var=pd.DataFrame({"also_empty": [None, None]}),
    )

    cast = _export.normalize_anndata_for_hdf5(adata)

    assert cast == ["obs.empty", "var.also_empty"]
    assert adata.obs["empty"].dtype == "float64"
    assert adata.obs["empty"].isna().all()
    assert adata.var["also_empty"].dtype == "float64"


def test_normalize_anndata_leaves_partly_populated_columns() -> None:
    """A column with any string still writes correctly, so it is untouched."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"mixed": pd.Series(["a", None], dtype=object)}),
        var=pd.DataFrame({"strings": ["x", "y"], "numbers": [1, 2]}),
    )

    assert _export.normalize_anndata_for_hdf5(adata) == []
    assert adata.obs["mixed"].tolist() == ["a", None]
    assert adata.var["numbers"].dtype == "int64"


def test_normalize_anndata_ignores_empty_frames() -> None:
    """An empty object column is writable as-is and is left alone."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"nothing": pd.Series([], dtype=object)}),
        var=pd.DataFrame(),
    )
    assert _export.normalize_anndata_for_hdf5(adata) == []


def test_hdf5_unsafe_column_names_finds_slashes_in_both_frames() -> None:
    """recount3 STAR QC fields are named after splice motifs."""
    adata = _FakeAnnData(
        obs=pd.DataFrame(
            {
                "recount_qc.star.number_of_splices:_gt/ag": [1],
                "clean": [2],
            }
        ),
        var=pd.DataFrame({"also/bad": [3]}),
    )

    assert _export.hdf5_unsafe_column_names(adata) == [
        "obs.recount_qc.star.number_of_splices:_gt/ag",
        "var.also/bad",
    ]


def test_hdf5_unsafe_column_names_empty_when_all_safe() -> None:
    """Nothing is reported for a frame HDF5 can already write."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"clean": [1]}),
        var=pd.DataFrame({"also_clean": [2]}),
    )
    assert _export.hdf5_unsafe_column_names(adata) == []


def test_sanitize_anndata_column_names_replaces_slashes() -> None:
    """Renames are applied in place and reported to the caller."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a/b": [1], "keep": [2]}),
        var=pd.DataFrame({"c/d/e": [3]}),
    )

    renames = _export.sanitize_anndata_column_names(adata)

    assert renames == [("a/b", "a_b"), ("c/d/e", "c_d_e")]
    assert list(adata.obs.columns) == ["a_b", "keep"]
    assert list(adata.var.columns) == ["c_d_e"]
    assert adata.obs["a_b"].tolist() == [1]


def test_sanitize_anndata_column_names_noop_when_all_safe() -> None:
    """A frame with no slashes is left untouched."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"clean": [1]}), var=pd.DataFrame({"fine": [2]})
    )
    assert _export.sanitize_anndata_column_names(adata) == []
    assert list(adata.obs.columns) == ["clean"]


def test_sanitize_anndata_column_names_refuses_to_merge_columns() -> None:
    """Renaming must not silently collapse two distinct fields."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a/b": [1], "a_b": [2]}), var=pd.DataFrame()
    )

    with pytest.raises(ValueError, match="already used by another column"):
        _export.sanitize_anndata_column_names(adata)


def test_anndata_frames_returns_both_frames_in_order() -> None:
    """obs comes before var, so reported labels are stably ordered."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a": [1]}), var=pd.DataFrame({"b": [2]})
    )

    frames = _export._anndata_frames(adata)

    assert [name for name, _ in frames] == ["obs", "var"]
    assert list(frames[0][1].columns) == ["a"]


def test_anndata_frames_skips_absent_and_non_frame_attributes() -> None:
    """A partially formed object yields only the frame-shaped attributes."""

    class _NoVar:
        obs = pd.DataFrame({"a": [1]})

    assert [name for name, _ in _export._anndata_frames(_NoVar())] == ["obs"]

    adata = _FakeAnnData(obs=pd.DataFrame({"a": [1]}), var=None)
    assert [name for name, _ in _export._anndata_frames(adata)] == ["obs"]

    assert _export._anndata_frames(object()) == []


def test_anndata_helpers_tolerate_a_missing_frame() -> None:
    """All three helpers no-op on the frame that is not there."""
    adata = _FakeAnnData(obs=pd.DataFrame({"empty": [None]}), var=None)

    assert _export.normalize_anndata_for_hdf5(adata) == ["obs.empty"]
    assert _export.hdf5_unsafe_column_names(adata) == []
    assert _export.sanitize_anndata_column_names(adata) == []


def test_ensure_parquet_engine_tolerates_missing_pandas_internals() -> None:
    """Introspection must never block an otherwise working installation."""
    real_import = builtins.__import__

    def _fake_import(name: str, *args: Any, **kwargs: Any) -> Any:
        if name == "pandas.io.parquet":
            raise ImportError("pandas internals moved")
        return real_import(name, *args, **kwargs)

    with mock.patch("builtins.__import__", _fake_import):
        assert _export.ensure_parquet_engine() == "auto"


class _FakeNamedList:
    """Stand-in for biocutils.NamedList: keyed, but not a mutable mapping."""

    def __init__(self, mapping: dict[str, object] | None) -> None:
        self._mapping = mapping

    def get_names(self) -> list[str] | None:
        return None if self._mapping is None else list(self._mapping)

    def as_dict(self) -> dict[str, object]:
        if self._mapping is None:
            raise TypeError("'NoneType' object is not iterable")
        return dict(self._mapping)


class _FakeExperiment:
    """Minimal experiment exposing the two methods the converter needs."""

    def __init__(self, metadata: object) -> None:
        self._metadata = metadata
        self.anndata = types.SimpleNamespace(uns={"replaced": True})

    def get_metadata(self) -> object:
        return self._metadata

    def set_metadata(self, metadata: object) -> _FakeExperiment:
        # BiocPy returns a copy by default; the original must be untouched.
        return _FakeExperiment(metadata)

    def to_anndata(self) -> types.SimpleNamespace:
        return self.anndata


def test_experiment_metadata_as_dict_unwraps_namedlist() -> None:
    """A NamedList becomes the plain dict AnnData requires for uns."""
    experiment = _FakeExperiment(_FakeNamedList({"project": "SRP009615"}))

    assert _export.experiment_metadata_as_dict(experiment) == {
        "project": "SRP009615"
    }


def test_experiment_metadata_as_dict_rebuilds_tuples_as_lists() -> None:
    """h5py has no writer for a tuple, so nested tuples become lists."""
    experiment = _FakeExperiment(
        _FakeNamedList(
            {
                "metadata_columns": {"qc.a": ("qc", "a")},
                "resource_urls": ("u1", "u2"),
            }
        )
    )

    converted = _export.experiment_metadata_as_dict(experiment)

    assert converted["metadata_columns"] == {"qc.a": ["qc", "a"]}
    assert converted["resource_urls"] == ["u1", "u2"]


def test_experiment_metadata_as_dict_handles_unnamed_namedlist() -> None:
    """BiocPy represents 'no metadata' as a NamedList whose as_dict raises."""
    experiment = _FakeExperiment(_FakeNamedList(None))

    assert _export.experiment_metadata_as_dict(experiment) == {}


def test_experiment_metadata_as_dict_unwraps_a_nested_namedlist() -> None:
    """BiocPy accepts a NamedList as a metadata value, not just at the top."""
    experiment = _FakeExperiment(
        _FakeNamedList({"origin": _FakeNamedList({"table": "recount_qc"})})
    )

    assert _export.experiment_metadata_as_dict(experiment) == {
        "origin": {"table": "recount_qc"}
    }


def test_experiment_metadata_as_dict_accepts_a_plain_dict() -> None:
    """get_metadata() need not return a NamedList for the result to be usable."""
    experiment = _FakeExperiment({"project": "SRP009615", "urls": ("a", "b")})

    assert _export.experiment_metadata_as_dict(experiment) == {
        "project": "SRP009615",
        "urls": ["a", "b"],
    }


def test_experiment_metadata_as_dict_handles_missing_metadata() -> None:
    assert _export.experiment_metadata_as_dict(_FakeExperiment(None)) == {}


def test_experiment_to_anndata_assigns_converted_uns() -> None:
    """uns is assigned after construction, never passed through BiocPy."""
    experiment = _FakeExperiment(_FakeNamedList({"project": "SRP009615"}))

    adata = _export.experiment_to_anndata(experiment)

    assert adata.uns == {"project": "SRP009615"}
    # The source experiment keeps its own metadata representation.
    assert isinstance(experiment.get_metadata(), _FakeNamedList)


def test_hdf5_unsafe_uns_keys_reports_nested_slashed_keys() -> None:
    """uns becomes an HDF5 group tree, so '/' breaks nested keys too."""
    adata = types.SimpleNamespace(
        uns={
            "project": "SRP009615",
            "metadata_columns": {
                "qc.star.splices:_gt/ag": ["qc", "star.splices:_gt/ag"],
                "qc.clean": ["qc", "clean"],
            },
        }
    )

    assert _export.hdf5_unsafe_uns_keys(adata) == [
        "uns.metadata_columns.qc.star.splices:_gt/ag"
    ]


def test_hdf5_unsafe_uns_keys_ignores_safe_metadata() -> None:
    adata = types.SimpleNamespace(uns={"project": "SRP009615"})

    assert _export.hdf5_unsafe_uns_keys(adata) == []


def test_sanitize_anndata_uns_keys_renames_in_place() -> None:
    """The value keeps the unsanitized name, so provenance is not lost."""
    adata = types.SimpleNamespace(
        uns={
            "metadata_columns": {
                "qc.star.splices:_gt/ag": ["qc", "star.splices:_gt/ag"],
            }
        }
    )

    renames = _export.sanitize_anndata_uns_keys(adata)

    assert renames == [("qc.star.splices:_gt/ag", "qc.star.splices:_gt_ag")]
    columns = adata.uns["metadata_columns"]
    assert list(columns) == ["qc.star.splices:_gt_ag"]
    assert columns["qc.star.splices:_gt_ag"] == [
        "qc",
        "star.splices:_gt/ag",
    ]


def test_sanitize_anndata_uns_keys_refuses_to_merge_entries() -> None:
    """Renaming onto an existing key would silently lose one of the two."""
    adata = types.SimpleNamespace(
        uns={"metadata_columns": {"a/b": ["t", "a/b"], "a_b": ["t", "a_b"]}}
    )

    with pytest.raises(ValueError, match="would merge two distinct entries"):
        _export.sanitize_anndata_uns_keys(adata)


def test_sanitize_anndata_uns_keys_tolerates_missing_uns() -> None:
    assert _export.sanitize_anndata_uns_keys(types.SimpleNamespace()) == []


def test_export_sanitization_keeps_metadata_origin_aligned() -> None:
    adata = types.SimpleNamespace(
        obs=pd.DataFrame({"a/b": [1]}),
        uns={"metadata_columns": {"a/b": ["sra", "a/b"]}},
    )
    assert _export.sanitize_anndata_column_names(adata) == [("a/b", "a_b")]
    assert _export.sanitize_anndata_uns_keys(adata) == [("a/b", "a_b")]
    assert adata.obs["a_b"].tolist() == [1]
    assert adata.uns["metadata_columns"] == {"a_b": ["sra", "a/b"]}
