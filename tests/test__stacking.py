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
#
from __future__ import annotations

import doctest
from typing import Any
from unittest import mock

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from recount3 import _stacking
from recount3 import errors
from tests import _helpers

_MERGE_FLAVORS = (
    "loader_int64",
    "loader_float64",
    "loader_float64_nan",
    "loader_mixed_subtypes",
    "dense_int64",
    "dense_float64",
    "sparse_int64",
    "sparse_int32",
    "sparse_float32",
    "sparse_uint64",
    "sparse_bool",
    "sparse_block",
    "sparse_float64_numpy_fill",
    "sparse_int64_numpy_fill",
    "mixed_dense_sparse",
)


class TestValidateCountFrame:
    def test_sparse_column_needs_a_zero_fill_value(self) -> None:
        frame = pd.DataFrame(
            {"s1": pd.arrays.SparseArray([1.0, 2.0], fill_value=3.0)}
        )
        with pytest.raises(ValueError, match="zero fill values"):
            _stacking._validate_count_frame(frame)

    def test_masked_boolean_column_with_missing_values_is_rejected(
        self,
    ) -> None:
        frame = pd.DataFrame({"s1": pd.array([True, pd.NA], dtype="boolean")})
        with pytest.raises(
            ValueError, match="finite, non-missing and nonnegative"
        ):
            _stacking._validate_count_frame(frame)


class TestValidateCountFrameColumnKinds:
    def test_sparse_column_with_zero_fill_is_accepted(self) -> None:
        frame = pd.DataFrame(
            {"S1": pd.arrays.SparseArray([0.0, 3.0], fill_value=0.0)}
        )
        assert _stacking._validate_count_frame(frame) is None

    def test_non_numeric_column_is_rejected(self) -> None:
        frame = pd.DataFrame({"S1": ["abc", "def"]})
        with pytest.raises(ValueError, match="non-numeric values"):
            _stacking._validate_count_frame(frame)


class TestMergeCountFrames:
    def test_rejects_an_unknown_join_policy(self) -> None:
        with pytest.raises(ValueError, match="join_policy must be"):
            _stacking._merge_count_frames([_helpers.gene_counts()], "left")

    def test_rejects_duplicate_feature_ids_across_projects(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2"], samples=["S2"])
        with pytest.raises(
            errors.CompatibilityError,
            match="Cannot align duplicate feature IDs",
        ):
            _stacking._merge_count_frames([first, second], "inner")


class TestMergeCountFramesAcrossFeatureSpaces:
    @staticmethod
    def _frames() -> list[pd.DataFrame]:
        return [
            _helpers.gene_counts(features=["G1", "G2"], samples=["S1"]),
            _helpers.gene_counts(features=["G2", "G3"], samples=["S2"]),
        ]

    def test_inner_join_keeps_only_shared_features(self) -> None:
        out = _stacking._merge_count_frames(self._frames(), "inner")
        assert list(out.index) == ["G2"]
        assert list(out.columns) == ["S1", "S2"]

    def test_outer_join_unions_features_and_fills_new_rows(self) -> None:
        out = _stacking._merge_count_frames(self._frames(), "outer")
        assert list(out.index) == ["G1", "G2", "G3"]
        assert out.loc["G1", "S2"] == 0
        assert out.loc["G3", "S1"] == 0


def _reference_merge_count_frames(
    frames: list[pd.DataFrame], join_policy: str
) -> pd.DataFrame:
    """Return the original ``_merge_count_frames`` result."""
    if join_policy not in ("inner", "outer"):
        raise ValueError("join_policy must be 'inner' or 'outer'.")
    if len(frames) == 1:
        return frames[0].copy(deep=False)
    if all(frame.index.equals(frames[0].index) for frame in frames[1:]):
        return pd.concat(frames, axis=1)
    if any(not frame.index.is_unique for frame in frames):
        raise errors.CompatibilityError(
            "Cannot align duplicate feature IDs across projects."
        )
    index = frames[0].index
    for frame in frames[1:]:
        index = (
            index.intersection(frame.index, sort=False)
            if join_policy == "inner"
            else index.union(frame.index, sort=False)
        )
    return pd.concat(
        [frame.reindex(index, fill_value=0) for frame in frames], axis=1
    )


def _loader_frame(
    dense: np.ndarray,
    labels: list[str],
    columns: list[str],
    *,
    stored: np.ndarray | None = None,
    dtype: Any = np.int64,
    name: str | None = None,
) -> pd.DataFrame:
    """Return a sparse frame built the way the junction loader builds one.

    ``stored`` marks entries to store even when they are zero, so the frame
    can carry explicit zeros the way a MatrixMarket file can.
    """
    mask = dense != 0 if stored is None else stored
    rows, cols = np.nonzero(mask)
    matrix = sparse.coo_matrix(
        (dense[rows, cols].astype(dtype), (rows, cols)), shape=dense.shape
    ).tocsc()
    frame = pd.DataFrame.sparse.from_spmatrix(matrix)
    frame.index = pd.Index(labels, name=name)
    frame.columns = columns
    return frame


def _merge_frame(
    rng: np.random.Generator,
    flavor: str,
    labels: list[str],
    columns: list[str],
    name: str | None,
) -> pd.DataFrame:
    """Return one random count frame of the requested storage flavor."""
    shape = (len(labels), len(columns))
    dense = rng.integers(0, 4, size=shape) * (rng.random(shape) < 0.5)
    stored = (dense != 0) | (rng.random(shape) < 0.15)
    if flavor.startswith("loader_"):
        values = dense.astype(float)
        if flavor == "loader_float64_nan":
            values[rng.random(shape) < 0.1] = np.nan
            stored |= np.isnan(values)
        if flavor == "loader_mixed_subtypes":
            frame = _loader_frame(
                values, labels, columns, stored=stored, name=name
            )
            for position in range(0, len(columns), 2):
                column = _loader_frame(
                    values[:, [position]],
                    labels,
                    [columns[position]],
                    stored=stored[:, [position]],
                    dtype=np.float64,
                    name=name,
                )
                frame.isetitem(position, column.iloc[:, 0])
            return frame
        dtype = np.int64 if flavor == "loader_int64" else np.float64
        return _loader_frame(
            values, labels, columns, stored=stored, dtype=dtype, name=name
        )
    index = pd.Index(labels, name=name)
    if flavor.startswith("dense_"):
        dtype = np.int64 if flavor == "dense_int64" else np.float64
        return pd.DataFrame(dense.astype(dtype), index=index, columns=columns)
    specs = {
        "sparse_int64": (np.int64, 0, "integer"),
        "sparse_int32": (np.int32, 0, "integer"),
        "sparse_float32": (np.float32, 0, "integer"),
        "sparse_uint64": (np.uint64, 0, "integer"),
        "sparse_bool": (bool, False, "integer"),
        "sparse_block": (np.int64, 0, "block"),
        "sparse_float64_numpy_fill": (np.float64, np.float64(0.0), "integer"),
        "sparse_int64_numpy_fill": (np.int64, np.int64(0), "integer"),
        "mixed_dense_sparse": (np.int64, 0, "integer"),
    }
    dtype, fill_value, kind = specs[flavor]
    data = {}
    for position, column in enumerate(columns):
        values = dense[:, position].astype(dtype)
        if flavor == "mixed_dense_sparse" and position % 2:
            data[column] = values
        else:
            data[column] = pd.arrays.SparseArray(
                values, fill_value=fill_value, kind=kind
            )
    return pd.DataFrame(data, index=index, columns=columns)


def _random_merge_case(seed: int) -> tuple[list[pd.DataFrame], str]:
    """Return random frames with overlapping features and a join policy."""
    rng = np.random.default_rng(seed)
    pool = [f"F{i}" for i in range(int(rng.integers(1, 25)))]
    name = [None, "gene_id"][int(rng.integers(0, 2))]
    attrs = [{}, {"origin": "test"}][int(rng.integers(0, 2))]
    frames = []
    for project in range(int(rng.integers(2, 6))):
        size = int(rng.integers(0, len(pool) + 1))
        labels = [str(x) for x in rng.choice(pool, size=size, replace=False)]
        columns = [f"P{project}S{j}" for j in range(int(rng.integers(0, 4)))]
        flavor = _MERGE_FLAVORS[int(rng.integers(0, len(_MERGE_FLAVORS)))]
        frame = _merge_frame(rng, flavor, labels, columns, name)
        frame.attrs = dict(attrs)
        frames.append(frame)
    if rng.random() < 0.2:
        frames.append(frames[0].iloc[::-1].copy())
    return frames, ["inner", "outer"][int(rng.integers(0, 2))]


class TestMergeCountFramesCharacterization:
    """Pin every observable property of the cross-project count merge."""

    @staticmethod
    def _three_loader_frames(dtype: Any = np.int64) -> list[pd.DataFrame]:
        first = _loader_frame(
            np.array([[1, 0], [0, 2], [3, 0]]),
            ["a", "b", "c"],
            ["S1", "S2"],
            dtype=dtype,
        )
        second = _loader_frame(
            np.array([[4], [5], [0]]), ["d", "b", "a"], ["S3"], dtype=dtype
        )
        third = _loader_frame(
            np.array([[6, 7], [0, 8]]), ["e", "a"], ["S4", "S5"], dtype=dtype
        )
        return [first, second, third]

    def test_outer_join_lists_features_in_first_seen_order(self) -> None:
        out = _stacking._merge_count_frames(
            self._three_loader_frames(), "outer"
        )
        assert list(out.index) == ["a", "b", "c", "d", "e"]
        assert list(out.columns) == ["S1", "S2", "S3", "S4", "S5"]
        expected = np.array(
            [
                [1, 0, 0, 0, 8],
                [0, 2, 5, 0, 0],
                [3, 0, 0, 0, 0],
                [0, 0, 4, 0, 0],
                [0, 0, 0, 6, 7],
            ]
        )
        np.testing.assert_array_equal(out.to_numpy(), expected)
        assert all(str(d) == "Sparse[int64, 0]" for d in out.dtypes)

    def test_inner_join_keeps_the_first_frames_order(self) -> None:
        frames = self._three_loader_frames()
        frames[2] = _loader_frame(
            np.array([[6], [7], [9]]), ["b", "c", "a"], ["S4"]
        )
        frames[1] = _loader_frame(
            np.array([[4], [5], [0]]), ["c", "a", "b"], ["S3"]
        )
        out = _stacking._merge_count_frames(frames, "inner")
        assert list(out.index) == ["a", "b", "c"]
        np.testing.assert_array_equal(
            out.to_numpy(),
            np.array([[1, 0, 5, 9], [0, 2, 0, 6], [3, 0, 4, 7]]),
        )

    def test_reindexed_columns_keep_rows_sorted(self) -> None:
        out = _stacking._merge_count_frames(
            self._three_loader_frames(), "outer"
        )
        for position in range(out.shape[1]):
            rows = out.iloc[:, position].array.sp_index.to_int_index().indices
            assert np.all(np.diff(rows) > 0)

    def test_reindexing_drops_stored_zeros(self) -> None:
        dense = np.array([[0, 2], [5, 0]])
        stored = np.ones_like(dense, dtype=bool)
        moved = _loader_frame(dense, ["y", "x"], ["S2", "S3"], stored=stored)
        anchor = _loader_frame(np.array([[1], [1]]), ["x", "z"], ["S1"])
        out = _stacking._merge_count_frames([anchor, moved], "outer")
        assert list(out.index) == ["x", "z", "y"]
        s2 = out["S2"].array
        assert list(s2.sp_index.to_int_index().indices) == [0]
        assert list(s2.sp_values) == [5]

    def test_a_frame_already_on_the_joined_index_keeps_stored_zeros(
        self,
    ) -> None:
        stored = np.ones((2, 1), dtype=bool)
        full = _loader_frame(
            np.array([[0], [3]]), ["x", "y"], ["S1"], stored=stored
        )
        subset = _loader_frame(np.array([[1]]), ["y"], ["S2"])
        out = _stacking._merge_count_frames([full, subset], "outer")
        assert list(out["S1"].array.sp_values) == [0, 3]
        assert list(out["S2"].array.sp_index.to_int_index().indices) == [1]

    def test_stored_missing_counts_survive_reindexing(self) -> None:
        dense = np.array([[np.nan], [2.0]])
        moved = _loader_frame(dense, ["y", "x"], ["S2"], dtype=np.float64)
        anchor = _loader_frame(
            np.array([[1.0]]), ["x"], ["S1"], dtype=np.float64
        )
        frames = [anchor, moved]
        out = _stacking._merge_count_frames(frames, "outer")
        assert list(out.index) == ["x", "y"]
        assert out["S2"].loc["x"] == 2.0
        assert pd.isna(out["S2"].loc["y"])
        _helpers.assert_identical_frames(
            out, _reference_merge_count_frames(frames, "outer")
        )

    def test_an_empty_inner_join_has_no_rows_and_keeps_dtypes(self) -> None:
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        second = _loader_frame(
            np.array([[2.0]]), ["b"], ["S2"], dtype=np.float64
        )
        out = _stacking._merge_count_frames([first, second], "inner")
        assert out.shape == (0, 2)
        _helpers.assert_identical_frames(
            out, _reference_merge_count_frames([first, second], "inner")
        )

    @pytest.mark.parametrize(
        ("names", "expected"),
        [
            (["gene_id", "gene_id", "gene_id"], "gene_id"),
            (["gene_id", None, "gene_id"], None),
            (["gene_id", "gene_id", "exon_id"], None),
        ],
    )
    def test_index_names_reconcile_like_set_operations(
        self, names: list[str | None], expected: str | None
    ) -> None:
        frames = self._three_loader_frames()
        for frame, name in zip(frames, names):
            frame.index.name = name
        for policy in ("inner", "outer"):
            out = _stacking._merge_count_frames(frames, policy)
            assert out.index.name == expected

    def test_shared_attrs_are_kept(self) -> None:
        frames = self._three_loader_frames()
        for frame in frames:
            frame.attrs = {"origin": "recount3"}
        out = _stacking._merge_count_frames(frames, "outer")
        assert out.attrs == {"origin": "recount3"}

    def test_inputs_are_not_modified(self) -> None:
        frames = self._three_loader_frames()
        before = [frame.copy() for frame in frames]
        _stacking._merge_count_frames(frames, "outer")
        for frame, copy in zip(frames, before):
            _helpers.assert_identical_frames(frame, copy)

    def test_repeated_sample_labels_across_frames_are_kept(self) -> None:
        first = _loader_frame(np.array([[1], [2]]), ["a", "b"], ["S1"])
        second = _loader_frame(np.array([[3]]), ["b"], ["S1"])
        out = _stacking._merge_count_frames([first, second], "outer")
        assert list(out.columns) == ["S1", "S1"]
        np.testing.assert_array_equal(out.to_numpy(), [[1, 0], [2, 3]])

    def test_mixed_index_dtypes_join_like_pandas(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2", "G3"], samples=["S2"])
        second.index = pd.Index(["G2", "G3"], dtype=object)
        for policy in ("inner", "outer"):
            _helpers.assert_identical_frames(
                _stacking._merge_count_frames([first, second], policy),
                _reference_merge_count_frames([first, second], policy),
            )

    def test_an_empty_frame_joins_like_pandas(self) -> None:
        empty = _loader_frame(np.zeros((0, 1)), [], ["S0"])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for frames in ([empty, first], [first, empty]):
            for policy in ("inner", "outer"):
                _helpers.assert_identical_frames(
                    _stacking._merge_count_frames(frames, policy),
                    _reference_merge_count_frames(frames, policy),
                )

    def test_frames_without_columns_join_like_pandas(self) -> None:
        bare = _loader_frame(np.zeros((2, 0)), ["b", "z"], [])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for policy in ("inner", "outer"):
            _helpers.assert_identical_frames(
                _stacking._merge_count_frames([first, bare], policy),
                _reference_merge_count_frames([first, bare], policy),
            )

    @pytest.mark.parametrize("seed", range(400))
    def test_matches_the_reference_on_random_frames(self, seed: int) -> None:
        frames, policy = _random_merge_case(seed)
        try:
            expected = _reference_merge_count_frames(frames, policy)
        except (errors.CompatibilityError, ValueError) as exc:
            with pytest.raises(type(exc)) as raised:
                _stacking._merge_count_frames(frames, policy)
            assert str(raised.value) == str(exc)
            return
        _helpers.assert_identical_frames(
            _stacking._merge_count_frames(frames, policy), expected
        )


class TestMergeCountFramesContract:
    def test_a_single_frame_is_returned_without_copying_its_data(
        self,
    ) -> None:
        frame = _helpers.gene_counts()
        out = _stacking._merge_count_frames([frame], "outer")
        assert out is not frame
        assert np.shares_memory(out.to_numpy(), frame.to_numpy())

    def test_identical_indexes_may_repeat_feature_ids(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _helpers.gene_counts(features=["G1", "G1"], samples=["S2"])
        out = _stacking._merge_count_frames([first, second], "inner")
        assert list(out.index) == ["G1", "G1"]
        assert list(out.columns) == ["S1", "S2"]

    def test_sparse_reindex_at_the_int32_row_boundary(self) -> None:
        last_row = np.iinfo(np.int32).max
        target = pd.RangeIndex(last_row + 1)
        source = pd.DataFrame.sparse.from_spmatrix(
            sparse.csc_matrix([[7], [13], [11]]),
            index=pd.Index([last_row, -1, 3], dtype=np.int64),
            columns=["S1"],
        )

        result = _stacking._reindex_sparse_frame(source, target)

        pd.testing.assert_index_equal(result.index, target)
        column = result["S1"].array
        np.testing.assert_array_equal(column.sp_index.indices, [3, last_row])
        np.testing.assert_array_equal(column.sp_values, [11, 7])

    def test_error_messages(self) -> None:
        with pytest.raises(
            ValueError, match=r"^join_policy must be 'inner' or 'outer'\.$"
        ):
            _stacking._merge_count_frames([_helpers.gene_counts()], "left")
        repeated = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        with pytest.raises(
            errors.CompatibilityError,
            match=r"^Cannot align duplicate feature IDs across projects\.$",
        ):
            _stacking._merge_count_frames(
                [repeated, _helpers.gene_counts()], "outer"
            )

    def test_object_labels_keep_their_dtype_in_an_outer_join(self) -> None:
        indexes = [
            pd.Index([1, 2], dtype=object),
            pd.Index([3, 1], dtype=object),
        ]
        joined = _stacking._join_feature_index(indexes, "outer")
        pd.testing.assert_index_equal(
            joined, indexes[0].union(indexes[1], sort=False), exact=True
        )
        frames = [
            _loader_frame(np.array([[1], [2]]), [1, 2], ["S1"]),
            _loader_frame(np.array([[3], [4]]), [3, 1], ["S2"]),
        ]
        for frame, index in zip(frames, indexes):
            frame.index = index
        _helpers.assert_identical_frames(
            _stacking._merge_count_frames(frames, "outer"),
            _reference_merge_count_frames(frames, "outer"),
        )

    @pytest.mark.parametrize(
        ("first_labels", "second_labels"),
        [
            ([2**53 + 1], [float(2**53)]),
            ([5, np.nan], [1, None]),
        ],
        ids=["integers-above-float-precision", "distinct-missing-labels"],
    )
    def test_object_labels_keep_distinct_values(
        self, first_labels: list[Any], second_labels: list[Any]
    ) -> None:
        indexes = [
            pd.Index(labels, dtype=object)
            for labels in (first_labels, second_labels)
        ]
        joined = _stacking._join_feature_index(indexes, "outer")
        pd.testing.assert_index_equal(
            joined, indexes[0].union(indexes[1], sort=False), exact=True
        )
        assert len(joined) == sum(map(len, indexes))

        frames = [
            _loader_frame(
                np.arange(1, len(index) + 1)[:, None],
                list(index),
                [f"S{position}"],
            ).set_axis(index)
            for position, index in enumerate(indexes)
        ]
        _helpers.assert_identical_frames(
            _stacking._merge_count_frames(frames, "outer"),
            _reference_merge_count_frames(frames, "outer"),
        )


class TestStackCountsFor:
    @pytest.mark.parametrize("genomic_unit", ["gene", "exon"])
    def test_stacks_gene_or_exon_resources(self, genomic_unit: str) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit=genomic_unit,
        )
        resources = [res]
        result = _stacking._stack_counts_for(
            resources,
            join_policy="inner",
            genomic_unit=genomic_unit,
            autoload=False,
        )
        assert isinstance(result, pd.DataFrame)

    def test_stacks_junction_resources(self) -> None:
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        resources = [res]
        result = _stacking._stack_counts_for(
            resources,
            join_policy="inner",
            genomic_unit="junction",
            autoload=False,
        )
        assert isinstance(result, pd.DataFrame)

    def test_raises_with_load_errors_gene(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="gene"
        )
        res.load.side_effect = RuntimeError("load failed")
        resources = [res]
        with pytest.raises(RuntimeError, match="load failed"):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=True,
            )

    def test_raises_with_load_errors_junction(self) -> None:
        res = _helpers.mock_resource(
            "count_files_junctions",
            junction_type="ALL",
            junction_extension="MM",
        )
        res.load.side_effect = RuntimeError("load failed")
        resources = [res]
        with pytest.raises(RuntimeError, match="load failed"):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="junction",
                autoload=True,
            )


class TestStackCountsForRaise:
    """Cover lines 1902, 1930: re-raise when no load errors."""

    def test_gene_reraises_value_error_no_load_errors(self) -> None:
        resources = []
        with pytest.raises(ValueError):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_junction_reraises_value_error_no_load_errors(self) -> None:
        resources = []
        with pytest.raises(ValueError):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="junction",
                autoload=False,
            )


class TestStackCountsForValidation:
    def test_rejects_an_unknown_join_policy(self) -> None:
        resources = []
        with pytest.raises(ValueError, match="join_policy must be"):
            _stacking._stack_counts_for(
                resources, genomic_unit="gene", join_policy="left"
            )

    def test_rejects_mixed_organisms(self) -> None:
        resources = [
            _helpers.mock_resource(
                "count_files_gene_or_exon",
                loaded_data=_helpers.gene_counts(),
                genomic_unit="gene",
                organism=organism,
                annotation_extension="G026",
            )
            for organism in ("human", "mouse")
        ]
        with pytest.raises(
            errors.CompatibilityError,
            match="incompatible organisms, annotations",
        ):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_unloaded_resource_without_autoload_is_an_error(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="gene"
        )
        resources = [res]
        with pytest.raises(ValueError, match="Count resource is not loaded"):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_non_dataframe_counts_are_an_error(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data="not a frame",
            genomic_unit="gene",
        )
        resources = [res]
        with pytest.raises(
            TypeError, match="Loaded counts are not a DataFrame"
        ):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_duplicate_sample_identifiers_are_an_error(self) -> None:
        counts = pd.DataFrame(
            np.ones((2, 2)), index=["G1", "G2"], columns=["S1", "S1"]
        )
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        resources = [res]
        with pytest.raises(ValueError, match="Duplicate sample identifiers in"):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_blank_sample_identifiers_are_an_error(self) -> None:
        counts = pd.DataFrame(
            np.ones((2, 2)), index=["G1", "G2"], columns=["S1", "   "]
        )
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        resources = [res]
        with pytest.raises(
            ValueError, match="Missing feature or sample identifiers"
        ):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_multiple_junction_projects_are_keyed_by_rr_coordinates(
        self,
    ) -> None:
        """Stacking two MM matrices relabels both to their RR coordinates."""
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_helpers.rr_frame()
        )
        resources = [mm1, rr1, mm2, rr2]
        out = _stacking._stack_counts_for(
            resources,
            join_policy="inner",
            genomic_unit="junction",
            autoload=False,
        )
        assert list(out.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        assert list(out.columns) == ["S1", "S2", "S3", "S4"]


class TestStackCountsForJunctionGrouping:
    def test_interleaved_projects_are_keyed_by_their_own_sidecars(
        self,
    ) -> None:
        frames = {
            "SRP001": _helpers.rr_frame(),
            "SRP002": pd.DataFrame(
                {
                    "chromosome": ["chr3", "chr1"],
                    "start": [7, 200],
                    "end": [70, 300],
                    "strand": ["-", "-"],
                }
            ),
            "SRP003": pd.DataFrame(
                {
                    "chromosome": ["chr1"],
                    "start": [1],
                    "end": [100],
                    "strand": ["+"],
                }
            ),
        }
        pairs = {
            project: _helpers.junction_resources(
                project=project, samples=[f"{project}_S"], rr_frame=coordinates
            )
            for project, coordinates in frames.items()
        }
        (mm1, rr1), (mm2, rr2), (mm3, rr3) = pairs.values()
        resources = [mm2, rr3, mm1, rr2, mm3, rr1]
        out = _stacking._stack_counts_for(
            resources,
            genomic_unit="junction",
            join_policy="outer",
            autoload=False,
        )
        assert list(out.index) == [
            "chr3:7-70:-",
            "chr1:200-300:-",
            "chr1:1-100:+",
        ]
        assert list(out.columns) == ["SRP002_S", "SRP001_S", "SRP003_S"]
        np.testing.assert_array_equal(
            out.to_numpy(),
            [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 1.0]],
        )


class TestStackCountsForGeneProjects:
    def test_gene_tables_with_different_features_are_merged(self) -> None:
        identity = {"organism": "human", "annotation_extension": "G026"}
        first = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/a.gz",
            loaded_data=_helpers.gene_counts(
                features=["G1", "G2"], samples=["S1"]
            ),
            genomic_unit="gene",
            project="SRP001",
            **identity,
        )
        second = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/b.gz",
            loaded_data=_helpers.gene_counts(
                features=["G3", "G2"], samples=["S2"]
            ),
            genomic_unit="gene",
            project="SRP002",
            **identity,
        )
        out = _stacking._stack_counts_for(
            [first, second],
            genomic_unit="gene",
            join_policy="outer",
            autoload=False,
        )
        assert list(out.index) == ["G1", "G2", "G3"]
        np.testing.assert_array_equal(
            out.to_numpy(), [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0]]
        )


class TestStackCountsForTables:
    """Validation and labels of the tables ``_stack_counts_for`` combines."""

    @staticmethod
    def _resources(counts: Any, *, url: str = "http://example.com/g.gz") -> Any:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url=url,
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
            organism="human",
        )
        return [res]

    @pytest.mark.parametrize("bad", [-1.0, np.nan, np.inf])
    def test_invalid_counts_are_rejected(self, bad: float) -> None:
        counts = _helpers.gene_counts()
        counts.iloc[0, 0] = bad
        with pytest.raises(
            ValueError,
            match=r"^Counts must be finite, non-missing and nonnegative\.$",
        ):
            _stacking._stack_counts_for(
                self._resources(counts),
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )

    def test_labels_become_text_without_touching_the_loaded_table(
        self,
    ) -> None:
        counts = pd.DataFrame(
            np.arange(4.0).reshape(2, 2), index=[7, 8], columns=[1, 2]
        )
        out = _stacking._stack_counts_for(
            self._resources(counts),
            join_policy="inner",
            genomic_unit="gene",
            autoload=False,
        )
        assert list(out.index) == ["7", "8"]
        assert list(out.columns) == ["1", "2"]
        assert list(counts.index) == [7, 8]
        assert list(counts.columns) == [1, 2]
        assert np.shares_memory(out.to_numpy(), counts.to_numpy())

    def test_missing_feature_identifiers_are_rejected(self) -> None:
        counts = _helpers.gene_counts()
        counts.index = pd.Index(["G1", np.nan], dtype=object)
        with pytest.raises(ValueError) as raised:
            _stacking._stack_counts_for(
                self._resources(counts),
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )
        assert str(raised.value) == (
            "Missing feature or sample identifiers in http://example.com/g.gz"
        )

    def test_error_messages_name_the_resource(self) -> None:
        url = "http://example.com/g.gz"
        repeated = _helpers.gene_counts(samples=["S1", "S1"])
        with pytest.raises(ValueError) as raised:
            _stacking._stack_counts_for(
                self._resources(repeated),
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )
        assert str(raised.value) == f"Duplicate sample identifiers in {url}"
        with pytest.raises(TypeError) as raised:
            _stacking._stack_counts_for(
                self._resources(np.zeros((2, 2))),
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )
        assert str(raised.value) == f"Loaded counts are not a DataFrame: {url}"
        unloaded = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url=url,
            genomic_unit="gene",
            annotation_extension="G026",
            organism="human",
        )
        resources = [unloaded]
        with pytest.raises(ValueError) as raised:
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=False,
            )
        assert str(raised.value) == (
            f"Count resource is not loaded: {url}. "
            "Load it first or use autoload=True."
        )
        unloaded.load.side_effect = OSError("disk")
        with pytest.raises(OSError, match="disk"):
            _stacking._stack_counts_for(
                resources,
                join_policy="inner",
                genomic_unit="gene",
                autoload=True,
            )


class TestMergeCountFramesStaysLinear:
    """Guard the choices that keep the count merge linear in its data.

    Each test forbids the operation whose cost grows faster than the input:
    a sparse ``take`` expands a column to the full target length, and
    pairwise unions rehash the growing union per project.
    """

    @pytest.mark.parametrize("dtype", [np.int64, np.float64])
    def test_loader_sparse_frames_are_never_expanded(self, dtype: Any) -> None:
        frames = TestMergeCountFramesCharacterization._three_loader_frames(
            dtype=dtype
        )
        if frames[0].dtypes.iloc[0].fill_value != 0:
            pytest.skip("This pandas version uses NaN fill for this dtype")
        expected = {
            policy: _reference_merge_count_frames(frames, policy)
            for policy in ("inner", "outer")
        }
        with _helpers.forbid(pd.arrays.SparseArray, "take"):
            merged = {
                policy: _stacking._merge_count_frames(frames, policy)
                for policy in expected
            }
        for policy, want in expected.items():
            _helpers.assert_identical_frames(merged[policy], want)

    @pytest.mark.parametrize("shared", [[], ["shared"]], ids=["empty", "one"])
    def test_small_inner_join_skips_full_sparse_conversion(
        self, shared: list[str]
    ) -> None:
        frames = []
        for project in range(2):
            labels = [f"P{project}F{i}" for i in range(128)] + shared
            frames.append(
                _loader_frame(
                    np.arange(len(labels)).reshape(-1, 1),
                    labels,
                    [f"S{project}"],
                )
            )
        expected = _reference_merge_count_frames(frames, "inner")
        with _helpers.forbid(pd.DataFrame.sparse, "to_coo"):
            merged = _stacking._merge_count_frames(frames, "inner")
        _helpers.assert_identical_frames(merged, expected)

    def test_the_outer_join_is_not_built_pairwise(self) -> None:
        frames = TestMergeCountFramesCharacterization._three_loader_frames()
        with _helpers.forbid(pd.Index, "union"):
            out = _stacking._merge_count_frames(frames, "outer")
        assert list(out.index) == ["a", "b", "c", "d", "e"]

    @pytest.mark.parametrize(
        "dtype", [object, pd.StringDtype(storage="python")]
    )
    @pytest.mark.parametrize("missing_first", [False, True])
    def test_overlapping_outer_join_does_not_append_numpy_labels(
        self, dtype: Any, missing_first: bool
    ) -> None:
        shared = pd.Index(
            [f"F{i}" for i in range(128)], dtype=dtype, name="feature"
        )
        subset = shared[1:].rename(None)
        indexes = [shared] * 40
        indexes.insert(0 if missing_first else len(indexes), subset)
        expected = (
            subset.union(shared, sort=False)
            if missing_first
            else shared.union(subset, sort=False)
        )
        with (
            _helpers.forbid(pd.Index, "append"),
            mock.patch.object(
                _stacking,
                "_has_duplicate_features",
                wraps=_stacking._has_duplicate_features,
            ) as duplicate_check,
        ):
            joined = _stacking._join_feature_index(indexes, "outer")
        assert duplicate_check.call_count == 2
        pd.testing.assert_index_equal(joined, expected, exact=True)

    def test_dense_merges_skip_sparse_reindexing(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2", "G3"], samples=["S2"])
        with mock.patch.object(
            _stacking, "_reindex_sparse_frame", side_effect=AssertionError
        ):
            out = _stacking._merge_count_frames([first, second], "outer")
        assert list(out.index) == ["G1", "G2", "G3"]


def test_docstring_examples_run() -> None:
    results = doctest.testmod(_stacking, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0
