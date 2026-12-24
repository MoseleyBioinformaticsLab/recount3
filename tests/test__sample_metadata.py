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
import logging
from typing import Any
from unittest import mock

import numpy as np
import pandas as pd
import pytest

from recount3 import _descriptions
from recount3 import _sample_metadata
from recount3 import _selection
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from tests import _helpers


class TestEnsureUniqueColumns:
    @pytest.mark.parametrize(
        "columns, expected",
        [
            pytest.param(["a", "b"], ["a", "b"], id="unique"),
            pytest.param(["a", "b", "a"], ["a", "b", "a__2"], id="duplicate"),
            pytest.param(
                ["x", "x", "x"], ["x", "x__2", "x__3"], id="triplicate"
            ),
            pytest.param([None, None], ["col", "col__2"], id="missing"),
            pytest.param(["a", None], ["a", "col"], id="missing-among-strings"),
            pytest.param([np.nan, "a"], ["col", "a"], id="nan"),
            pytest.param(
                ["a", "a", "a__2"], ["a", "a__3", "a__2"], id="suffix-collision"
            ),
        ],
    )
    def test_generates_unique_columns(self, columns, expected) -> None:
        frame = pd.DataFrame([range(len(columns))], columns=columns)
        assert (
            list(_sample_metadata._ensure_unique_columns(frame).columns)
            == expected
        )

    def test_none_columns_custom_prefix(self) -> None:
        frame = pd.DataFrame([[1]], columns=[None])
        out = _sample_metadata._ensure_unique_columns(
            frame, empty_prefix="myprefix"
        )
        assert list(out.columns) == ["myprefix"]

    def test_original_not_mutated(self) -> None:
        frame = pd.DataFrame([[1, 2]], columns=["z", "z"])
        _ = _sample_metadata._ensure_unique_columns(frame)
        assert list(frame.columns) == ["z", "z"]

    def test_empty_string_column_replaced(self) -> None:
        frame = pd.DataFrame([[1]], columns=[""])
        out = _sample_metadata._ensure_unique_columns(
            frame, empty_prefix="empty"
        )
        assert list(out.columns) == ["empty"]


class TestStandardizeMetadataFrame:
    def test_lowercases_columns(self) -> None:
        frame = pd.DataFrame({"RAIL_ID": ["1"], "ExTerNal_Id": ["x"]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert "rail_id" in out.columns
        assert "external_id" in out.columns

    def test_strips_whitespace_from_column_names(self) -> None:
        frame = pd.DataFrame({" rail_id ": ["1"]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert "rail_id" in out.columns

    def test_adds_missing_merge_keys(self) -> None:
        frame = pd.DataFrame({"other": [1]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        for key in ("rail_id", "external_id", "study"):
            assert key in out.columns

    def test_synonym_study_acc_renamed(self) -> None:
        frame = pd.DataFrame({"study_acc": ["SRP001"]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert "study" in out.columns
        assert "study_acc" not in out.columns

    @pytest.mark.parametrize("column", ["run_acc", "run_accession", "run"])
    def test_run_synonym_renamed(self, column: str) -> None:
        frame = pd.DataFrame({column: ["SRR001"]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert out["external_id"].tolist() == ["SRR001"]

    def test_synonym_not_renamed_when_target_already_present(self) -> None:
        frame = pd.DataFrame({"run": ["SRR001"], "external_id": ["SRR002"]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert "external_id" in out.columns
        assert "run" in out.columns

    def test_merge_key_columns_cast_to_string(self) -> None:
        frame = pd.DataFrame({"rail_id": [1], "external_id": [2], "study": [3]})
        out = _sample_metadata._standardize_metadata_frame(frame)
        assert str(out["rail_id"].dtype) == "string"

    def test_merge_key_text_is_independent_of_parsed_dtype(self) -> None:
        """An int and a float column of the same IDs render identically.

        A single blank cell widens a ``rail_id`` column to ``float64``, so
        without canonical rendering the two tables would carry ``"100"``
        and ``"100.0"`` and could never be joined.
        """
        as_int = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100]})
        )
        as_float = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100.0]})
        )
        assert list(as_int["rail_id"]) == ["100"]
        assert list(as_float["rail_id"]) == list(as_int["rail_id"])

    def test_tables_typed_differently_still_join(self) -> None:
        """An inner join must not empty out when a blank ID forces float64."""
        left = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame(
                {
                    "rail_id": [100, 101],
                    "external_id": ["S1", "S2"],
                    "study": ["P", "P"],
                    "a": [1, 2],
                }
            )
        )
        right = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame(
                {
                    "rail_id": [100.0, 101.0, np.nan],
                    "external_id": ["S1", "S2", "S3"],
                    "study": ["P", "P", "P"],
                    "b": [3, 4, 5],
                }
            )
        )
        merged = pd.merge(
            left, right, on=["rail_id", "external_id", "study"], how="inner"
        )
        assert list(merged["external_id"]) == ["S1", "S2"]

    def test_non_integral_merge_key_kept_verbatim(self) -> None:
        out = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [1.5]})
        )
        assert list(out["rail_id"]) == ["1.5"]

    def test_missing_merge_key_values_stay_missing(self) -> None:
        out = _sample_metadata._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100.0, np.nan]})
        )
        assert list(out["rail_id"])[0] == "100"
        assert pd.isna(list(out["rail_id"])[1])

    def test_original_not_mutated(self) -> None:
        frame = pd.DataFrame({"RAIL_ID": ["1"]})
        _sample_metadata._standardize_metadata_frame(frame)
        assert "RAIL_ID" in frame.columns


class TestMetadataOrigin:
    def test_uses_table_name(self) -> None:
        res = _helpers.mock_resource("metadata_files", table_name="recount_qc")
        assert _sample_metadata._metadata_origin(res) == "recount_qc"

    def test_falls_back_to_resource_type(self) -> None:
        res = _helpers.mock_resource("metadata_files")
        res.description.table_name = None
        res.description.resource_type = "custom_type"
        assert _sample_metadata._metadata_origin(res) == "custom_type"

    def test_returns_metadata_when_no_attrs(self) -> None:
        res = _helpers.mock_resource("metadata_files")
        res.description.table_name = None
        res.description.resource_type = None
        assert _sample_metadata._metadata_origin(res) == "metadata"

    def test_strips_and_lowercases(self) -> None:
        res = _helpers.mock_resource(
            "metadata_files", table_name=" Recount_QC "
        )
        assert _sample_metadata._metadata_origin(res) == "recount_qc"


class TestNamespaceMetadataColumns:
    def test_key_columns_not_renamed(self) -> None:
        frame = pd.DataFrame(
            {"rail_id": ["1"], "external_id": ["x"], "study": ["s"]}
        )
        out, prov = _sample_metadata._namespace_metadata_columns(
            frame, origin="tbl"
        )
        assert "rail_id" in out.columns
        assert "external_id" in out.columns
        assert "study" in out.columns
        assert not prov

    def test_non_key_columns_renamed(self) -> None:
        frame = pd.DataFrame({"rail_id": ["1"], "score": [5.0]})
        out, prov = _sample_metadata._namespace_metadata_columns(
            frame, origin="qc"
        )
        assert "qc.score" in out.columns
        assert "qc.score" in prov
        assert prov["qc.score"] == ("qc", "score")

    def test_only_the_table_prefix_is_added(self) -> None:
        frame = pd.DataFrame({"star.reads": [2], "score__2": [3]})
        out, prov = _sample_metadata._namespace_metadata_columns(
            frame, origin="custom"
        )
        assert list(out.columns) == ["custom.star.reads", "custom.score__2"]
        assert prov == {
            "custom.star.reads": ("custom", "star.reads"),
            "custom.score__2": ("custom", "score__2"),
        }


class TestOuterMergeMetadataFrames:
    def test_empty_list(self) -> None:
        result = _sample_metadata._outer_merge_metadata_frames([])
        assert list(result.columns) == ["rail_id", "external_id", "study"]
        assert len(result) == 0

    def test_single_frame(self) -> None:
        frame = pd.DataFrame(
            {
                "rail_id": ["1"],
                "external_id": ["SRR001"],
                "study": ["SRP001"],
                "extra": ["v"],
            }
        )
        result = _sample_metadata._outer_merge_metadata_frames([frame])
        assert len(result) == 1
        assert "extra" in result.columns

    def test_two_frames_merged(self) -> None:
        left = pd.DataFrame(
            {
                "rail_id": ["1", "2"],
                "external_id": ["A", "B"],
                "study": ["S1", "S1"],
                "col_a": [10, 20],
            }
        )
        right = pd.DataFrame(
            {
                "rail_id": ["1", "3"],
                "external_id": ["A", "C"],
                "study": ["S1", "S1"],
                "col_b": [100, 300],
            }
        )
        result = _sample_metadata._outer_merge_metadata_frames([left, right])
        assert len(result) == 3  # outer merge: rows 1, 2, 3
        assert "col_a" in result.columns
        assert "col_b" in result.columns


class TestChooseAlignmentKey:
    def test_prefers_external_id_when_better_match(self) -> None:
        merged = pd.DataFrame(
            {
                "external_id": pd.array(
                    ["SRR001", "SRR002", "SRR003"], dtype="string"
                ),
                "rail_id": pd.array(["1", "2", "99"], dtype="string"),
            }
        )
        key = _sample_metadata._choose_alignment_key(
            sample_ids=["SRR001", "SRR002"],
            merged=merged,
        )
        assert key == "external_id"

    def test_prefers_rail_id_when_better_match(self) -> None:
        merged = pd.DataFrame(
            {
                "external_id": pd.array(["XX", "YY"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
            }
        )
        key = _sample_metadata._choose_alignment_key(
            sample_ids=["1", "2"],
            merged=merged,
        )
        assert key == "rail_id"

    def test_defaults_to_external_id_when_key_absent(self) -> None:
        merged = pd.DataFrame({"other": ["a"]})
        key = _sample_metadata._choose_alignment_key(
            sample_ids=["a"], merged=merged
        )
        assert key == "external_id"


class TestCollapseRowsByKey:
    def test_key_not_in_columns_returns_frame(self) -> None:
        frame = pd.DataFrame({"a": [1, 2]})
        result = _sample_metadata._collapse_rows_by_key(
            frame, key="missing_key"
        )
        pd.testing.assert_frame_equal(result, frame)

    def test_collapse_duplicates(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A", "B"],
                "val": [1, 2, 3],
            }
        )
        result = _sample_metadata._collapse_rows_by_key(frame, key="key")
        assert len(result) == 2
        assert set(result["key"]) == {"A", "B"}

    def test_first_non_null_used(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A"],
                "val": [pd.NA, 42],
            }
        )
        result = _sample_metadata._collapse_rows_by_key(frame, key="key")
        assert result.loc[result["key"] == "A", "val"].iloc[0] == 42

    def test_all_null_returns_na(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A"],
                "val": [pd.NA, pd.NA],
            }
        )
        result = _sample_metadata._collapse_rows_by_key(frame, key="key")
        val = result.loc[result["key"] == "A", "val"].iloc[0]
        assert pd.isna(val)


class TestMaybeRelabelCountsColumnsToExternalId:
    def test_no_external_id_col(self) -> None:
        counts = _helpers.gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame({"other": ["x", "y"]}, index=["c1", "c2"])
        out_counts, out_samples = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == list(counts.columns)

    def test_length_mismatch(self) -> None:
        counts = _helpers.gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame({"external_id": ["x"]})
        out_counts, out_samples = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == list(counts.columns)

    def test_missing_external_id_values(self) -> None:
        counts = _helpers.gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", pd.NA], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["c1", "c2"]

    def test_non_unique_external_ids(self) -> None:
        counts = _helpers.gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR001"], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["c1", "c2"]

    def test_already_matching_no_rename(self) -> None:
        counts = _helpers.gene_counts(samples=["SRR001", "SRR002"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR002"], dtype="string")},
            index=["SRR001", "SRR002"],
        )
        out_counts, _ = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["SRR001", "SRR002"]

    def test_successful_relabel(self) -> None:
        counts = _helpers.gene_counts(samples=["1", "2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR002"], dtype="string")},
            index=["1", "2"],
        )
        out_counts, out_samples = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["SRR001", "SRR002"]
        assert list(out_samples.index) == ["SRR001", "SRR002"]

    def test_empty_string_external_id_treated_as_missing(self) -> None:
        counts = _helpers.gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", ""], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["c1", "c2"]


class TestRowValues:
    """Per-sample loops read columns as ``iterrows()`` presented them."""

    def test_row_values_of_a_single_row_use_the_shared_dtype(self) -> None:
        frame = pd.DataFrame({"external_id": [12], "auc": [1.5]})
        assert _sample_metadata._row_values(frame, "external_id").tolist() == [
            12.0
        ]

    @pytest.mark.parametrize(
        "frame",
        [
            pd.DataFrame({"x": pd.array([1, None], dtype="Int64")}),
            pd.DataFrame({"x": pd.array([1, None], dtype="Int64"), "y": 1.5}),
            pd.DataFrame({"x": pd.array(["a", None], dtype="string")}),
            pd.DataFrame({"x": [True, False], "y": [1, 2]}),
            pd.DataFrame({"x": pd.Categorical([12, None]), "y": ["a", "b"]}),
        ],
        ids=["masked", "masked_and_float", "text", "bool_and_int", "category"],
    )
    def test_row_values_match_iterrows(self, frame: pd.DataFrame) -> None:
        expected = [row["x"] for _, row in frame.iterrows()]
        values = list(_sample_metadata._row_values(frame, "x"))
        assert [type(v) for v in values] == [type(v) for v in expected]
        assert [str(v) for v in values] == [str(v) for v in expected]


class TestNormalizeSampleMetadata:
    def test_no_metadata_returns_external_id_only(self) -> None:
        resources = []
        result = _sample_metadata._normalize_sample_metadata(
            resources,
            metadata_join="inner",
            sample_ids=["SRR001", "SRR002"],
        )
        assert "external_id" in result.columns
        assert list(result["external_id"]) == ["SRR001", "SRR002"]

    def test_with_metadata_frames(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001", "SRR002"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [99.0, 88.0],
            }
        )
        res = _helpers.mock_resource(
            "metadata_files", loaded_data=metadata, table_name="recount_qc"
        )
        resources = [res]
        result = _sample_metadata._normalize_sample_metadata(
            resources,
            metadata_join="inner",
            sample_ids=["SRR001", "SRR002"],
        )
        assert isinstance(result, pd.DataFrame)
        assert len(result) == 2

    def test_fills_missing_external_id(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": pd.array([pd.NA, "SRR002"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
            }
        )
        res = _helpers.mock_resource(
            "metadata_files", loaded_data=metadata, table_name="recount_qc"
        )
        resources = [res]
        result = _sample_metadata._normalize_sample_metadata(
            resources, sample_ids=["1", "SRR002"], metadata_join="outer"
        )
        assert result["external_id"].notna().all()

    def test_provenance_stored_in_attrs(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001"], dtype="string"),
                "rail_id": pd.array(["1"], dtype="string"),
                "study": pd.array(["SRP001"], dtype="string"),
                "score": [1.0],
            }
        )
        res = _helpers.mock_resource(
            "metadata_files", loaded_data=metadata, table_name="qc_table"
        )
        resources = [res]
        result = _sample_metadata._normalize_sample_metadata(
            resources, metadata_join="inner", sample_ids=["SRR001"]
        )
        assert "recount3_metadata_provenance" in result.attrs

    @staticmethod
    def _meta_resource(
        external_ids: list[str],
        rail_ids: list[str],
        *,
        table_name: str,
        column: str,
    ) -> mock.MagicMock:
        """Return a loaded metadata resource for the given samples."""
        frame = pd.DataFrame(
            {
                "external_id": pd.array(external_ids, dtype="string"),
                "rail_id": pd.array(rail_ids, dtype="string"),
                "study": pd.array(
                    ["SRP001"] * len(external_ids), dtype="string"
                ),
                column: list(range(len(external_ids))),
            }
        )
        return _helpers.mock_resource(
            "metadata_files", loaded_data=frame, table_name=table_name
        )

    def test_inner_join_matching_nothing_raises(self) -> None:
        """An inner join that matches no sample must not be silent.

        The count samples would otherwise all be dropped and the caller
        handed an experiment with no columns at all.
        """
        resources = [
            self._meta_resource(
                ["SRR001", "SRR002"],
                ["1", "2"],
                table_name="sra",
                column="a",
            ),
            self._meta_resource(
                ["SRR901", "SRR902"],
                ["901", "902"],
                table_name="recount_qc",
                column="b",
            ),
        ]
        with pytest.raises(
            ValueError, match="No count sample matched the merged sample"
        ):
            _sample_metadata._normalize_sample_metadata(
                resources,
                metadata_join="inner",
                sample_ids=["SRR001", "SRR002"],
            )

    def test_outer_join_matching_nothing_keeps_count_samples(self) -> None:
        """The error message's suggested remedy actually works."""
        resources = [
            self._meta_resource(
                ["SRR001", "SRR002"],
                ["1", "2"],
                table_name="sra",
                column="a",
            ),
            self._meta_resource(
                ["SRR901", "SRR902"],
                ["901", "902"],
                table_name="recount_qc",
                column="b",
            ),
        ]
        result = _sample_metadata._normalize_sample_metadata(
            resources,
            sample_ids=["SRR001", "SRR002"],
            metadata_join="outer",
        )
        assert list(result["external_id"]) == ["SRR001", "SRR002"]

    def test_no_sample_ids_does_not_raise(self) -> None:
        """The guard is about lost samples, not about an empty request."""
        resources = []
        result = _sample_metadata._normalize_sample_metadata(
            resources, metadata_join="inner", sample_ids=[]
        )
        assert len(result) == 0


class TestNormalizeSampleMetadataNonDataFrame:
    def test_non_dataframe_metadata_is_an_error(self) -> None:
        res = _helpers.mock_resource(
            "metadata_files", loaded_data="bad table", table_name="sra"
        )
        with pytest.raises(TypeError, match="not a DataFrame"):
            _sample_metadata._normalize_sample_metadata(
                [res],
                metadata_join="inner",
                sample_ids=["SRR001"],
            )


class TestNormalizeSampleMetadataExternalIdFillback:
    def test_aligned_without_external_id_gets_filled(self) -> None:
        metadata = pd.DataFrame(
            {
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [10.0, 20.0],
            }
        )
        res = _helpers.mock_resource(
            "metadata_files", loaded_data=metadata, table_name="qc"
        )
        resources = [res]
        result = _sample_metadata._normalize_sample_metadata(
            resources, sample_ids=["1", "2"], metadata_join="outer"
        )
        assert "external_id" in result.columns


class TestNormalizeSampleMetadataValidation:
    def test_rejects_an_unknown_metadata_join(self) -> None:
        resources = []
        with pytest.raises(ValueError, match="metadata_join must be"):
            _sample_metadata._normalize_sample_metadata(
                resources, sample_ids=["S1"], metadata_join="left"
            )

    def test_unloaded_metadata_without_autoload_is_an_error(self) -> None:
        res = _helpers.mock_resource("metadata_files", table_name="recount_qc")
        resources = [res]
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            _sample_metadata._normalize_sample_metadata(
                resources,
                metadata_join="inner",
                sample_ids=["S1"],
                autoload=False,
            )

    def test_unloaded_metadata_is_loaded_when_autoload_is_on(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1"], dtype="string"),
                "rail_id": pd.array(["1"], dtype="string"),
                "study": pd.array(["SRP001"], dtype="string"),
                "score": [1.0],
            }
        )
        res = _helpers.metadata_resource(frame)
        res.is_loaded.return_value = False
        resources = [res]

        result = _sample_metadata._normalize_sample_metadata(
            resources,
            metadata_join="inner",
            sample_ids=["S1"],
            autoload=True,
        )

        res.load.assert_called_once_with()
        assert list(result.index) == ["S1"]

    def test_empty_metadata_tables_are_dropped_then_reported(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        empty = pd.DataFrame(
            {"external_id": pd.array([], dtype="string"), "score": []}
        )
        resources = [_helpers.metadata_resource(empty)]
        with caplog.at_level(logging.WARNING):
            with pytest.raises(
                ValueError,
                match="empty or could not be retrieved",
            ):
                _sample_metadata._normalize_sample_metadata(
                    resources, metadata_join="inner", sample_ids=["S1"]
                )
        assert "Dropping empty metadata table" in caplog.text

    def test_duplicate_metadata_keys_are_rejected(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1", "S1"], dtype="string"),
                "rail_id": pd.array(["1", "1"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        resources = [_helpers.metadata_resource(frame)]
        with pytest.raises(ValueError, match="Duplicate sample metadata keys"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["S1"]
            )

    def test_repeated_columns_across_tables_are_rejected(self) -> None:
        """Two tables sharing an origin namespace collide on their columns."""
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1"], dtype="string"),
                "rail_id": pd.array(["1"], dtype="string"),
                "study": pd.array(["SRP001"], dtype="string"),
                "score": [1.0],
            }
        )
        resources = [
            _helpers.metadata_resource(frame.copy(), table_name="recount_qc"),
            _helpers.metadata_resource(frame.copy(), table_name="recount_qc"),
        ]
        with pytest.raises(ValueError, match="Repeated metadata table columns"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["S1"]
            )

    def test_identifier_reused_across_rows_is_ambiguous(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["A", "B"], dtype="string"),
                "rail_id": pd.array([pd.NA, "A"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        resources = [_helpers.metadata_resource(frame)]
        with pytest.raises(ValueError, match="Ambiguous sample identifier 'A'"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["A", "B"]
            )

    def test_inner_join_rejects_metadata_rows_without_counts(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1", "S2"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        resources = [_helpers.metadata_resource(frame)]
        with pytest.raises(
            ValueError, match="samples missing from the counts matrix"
        ):
            _sample_metadata._normalize_sample_metadata(
                resources, sample_ids=["S1"], metadata_join="inner"
            )

    def test_inner_join_rejects_matched_rows_without_external_id(
        self,
    ) -> None:
        frame = pd.DataFrame(
            {
                "rail_id": pd.array(["1"], dtype="string"),
                "study": pd.array(["SRP001"], dtype="string"),
                "score": [1.0],
            }
        )
        resources = [_helpers.metadata_resource(frame)]
        with pytest.raises(ValueError, match="missing external_id values"):
            _sample_metadata._normalize_sample_metadata(
                resources, sample_ids=["1"], metadata_join="inner"
            )


class TestNormalizeSampleMetadataIdentityConflicts:
    def test_one_rail_id_mapping_to_two_external_ids_is_rejected(self) -> None:
        frame = pd.DataFrame(
            {
                "rail_id": pd.array(["1", "1"], dtype="string"),
                "external_id": pd.array(["A", "B"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        resources = [_helpers.metadata_resource(frame)]
        with pytest.raises(
            ValueError, match="Conflicting rail_id/external_id mappings"
        ):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["A", "B"]
            )


class TestNormalizeSampleMetadataLookup:
    """Sample identifiers resolve to metadata rows exactly as before."""

    @staticmethod
    def _resources(external: list[Any], rail: list[Any]) -> list[Any]:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(external, dtype="string"),
                "rail_id": pd.array(rail, dtype="string"),
                "study": pd.array(["SRP001"] * len(external), dtype="string"),
                "value": np.arange(len(external), dtype=float),
            }
        )
        return [_helpers.metadata_resource(frame)]

    def test_the_first_conflict_in_row_order_is_reported(self) -> None:
        resources = self._resources(["X", "Y"], ["Y", "X"])
        with pytest.raises(
            ValueError, match=r"^Ambiguous sample identifier 'Y' in metadata\.$"
        ):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["X", "Y"]
            )

    def test_a_rail_id_conflict_is_reported(self) -> None:
        resources = self._resources(["A", "C"], ["B", "A"])
        with pytest.raises(ValueError, match=r"identifier 'A'"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["A", "C"]
            )

    def test_one_row_may_use_the_same_identifier_twice(self) -> None:
        resources = self._resources(["Z", "W"], ["Z", "7"])
        out = _sample_metadata._normalize_sample_metadata(
            resources, metadata_join="inner", sample_ids=["7", "Z"]
        )
        assert list(out.index) == ["7", "Z"]
        assert list(out["external_id"]) == ["W", "Z"]
        assert list(out["recount_qc.value"]) == [1.0, 0.0]

    def test_samples_resolve_through_either_identifier(self) -> None:
        resources = self._resources(
            ["SRR1", "SRR2", "SRR3"], ["11", "12", "13"]
        )
        out = _sample_metadata._normalize_sample_metadata(
            resources,
            metadata_join="inner",
            sample_ids=["13", "SRR1", "12"],
        )
        assert list(out.index) == ["13", "SRR1", "12"]
        assert list(out["external_id"]) == ["SRR3", "SRR1", "SRR2"]
        assert list(out["rail_id"]) == ["13", "11", "12"]
        assert list(out["recount_qc.value"]) == [2.0, 0.0, 1.0]

    def test_missing_identifiers_are_never_matched(self) -> None:
        resources = self._resources(["SRR1", pd.NA], [pd.NA, "12"])
        out = _sample_metadata._normalize_sample_metadata(
            resources,
            sample_ids=["SRR1", "12", "<NA>"],
            metadata_join="outer",
        )
        assert list(out.index) == ["SRR1", "12", "<NA>"]
        assert list(out["recount_qc.value"].iloc[:2]) == [0.0, 1.0]
        assert pd.isna(out["recount_qc.value"].iloc[2])
        assert list(out["external_id"]) == ["SRR1", "12", "<NA>"]

    def test_identifiers_shared_across_projects_are_ambiguous(self) -> None:
        frames = [
            pd.DataFrame(
                {
                    "external_id": pd.array(["SRR1"], dtype="string"),
                    "rail_id": pd.array([rail], dtype="string"),
                    "study": pd.array([project], dtype="string"),
                }
            )
            for project, rail in (("SRP001", "1"), ("SRP002", "SRR1"))
        ]
        resources = [
            _helpers.metadata_resource(frames[0], project="SRP001"),
            _helpers.metadata_resource(frames[1], project="SRP002"),
        ]
        with pytest.raises(ValueError, match=r"identifier 'SRR1'"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["SRR1"]
            )


class TestNormalizeSampleMetadataMessages:
    @staticmethod
    def _resources(*tables: pd.DataFrame) -> list[Any]:
        return [
            _helpers.metadata_resource(table, table_name=f"t{number}")
            for number, table in enumerate(tables)
        ]

    @staticmethod
    def _table(external: list[Any], rail: list[str]) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "external_id": pd.array(external, dtype="string"),
                "rail_id": pd.array(rail, dtype="string"),
                "study": pd.array(["SRP001"] * len(rail), dtype="string"),
            }
        )

    def test_metadata_rows_without_counts(self) -> None:
        resources = self._resources(self._table(["S1", "S2"], ["1", "2"]))
        with pytest.raises(
            ValueError,
            match=(
                r"^Metadata contains samples missing from the counts "
                r"matrix\.$"
            ),
        ):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["S1"]
            )

    def test_matched_rows_without_external_ids(self) -> None:
        resources = self._resources(self._table([pd.NA], ["1"]))
        with pytest.raises(
            ValueError,
            match=r"^Matched metadata rows have missing external_id values\.$",
        ):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["1"]
            )

    def test_an_inner_join_matching_nothing(self) -> None:
        resources = self._resources(
            self._table(["S1"], ["1"]), self._table(["S9"], ["9"])
        )
        with pytest.raises(ValueError) as raised:
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["S1"]
            )
        assert str(raised.value) == (
            "No count sample matched the merged sample metadata. The "
            "metadata tables for this project share no "
            "rail_id/external_id/study rows, so the inner join produced no "
            "samples. Check that the tables describe the same samples, or "
            "pass metadata_join='outer' to keep every count sample and leave "
            "the unmatched metadata missing."
        )

    def test_no_requested_samples_and_no_shared_rows_is_empty(self) -> None:
        resources = self._resources(
            self._table(["S1"], ["1"]), self._table(["S9"], ["9"])
        )
        out = _sample_metadata._normalize_sample_metadata(
            resources, metadata_join="inner", sample_ids=[]
        )
        assert out.shape[0] == 0
        assert "external_id" in out.columns


class TestUnpublishedMetadataTables:
    """recount3 does not publish every metadata table for every project.

    R treats an unreachable table as expected: ``file_retrieve()`` warns and
    yields ``NA``, ``read_metadata()`` drops it, and the RSE is still built
    from the tables that do exist. These tests pin the same rule here.
    """

    _PROJECT = {
        "organism": "human",
        "data_source": "sra",
        "project": "SRP001",
    }

    @staticmethod
    def _unretrievable(table_name: str, **desc: Any) -> mock.MagicMock:
        res = _helpers.mock_resource(
            "metadata_files",
            url=f"http://example.com/{table_name}.MD.gz",
            table_name=table_name,
            **desc,
        )
        res.load.side_effect = errors.DownloadError(
            f"Failed to download {table_name}"
        )
        return res

    @staticmethod
    def _usable(table_name: str, **desc: Any) -> mock.MagicMock:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001", "SRR002"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        return _helpers.metadata_resource(frame, table_name=table_name, **desc)

    def test_helper_drops_an_unretrievable_table_with_a_warning(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._unretrievable("recount_pred")
        with caplog.at_level(logging.WARNING):
            assert (
                _sample_metadata._load_optional_metadata(res, autoload=True)
                is None
            )
        assert "could not be retrieved" in caplog.text
        assert "recount_pred" in caplog.text

    def test_helper_propagates_a_parse_failure(self) -> None:
        """A retrieved-but-damaged table is corruption, not absence."""
        res = _helpers.mock_resource("metadata_files", table_name="recount_qc")
        res.load.side_effect = errors.LoadError("not a TSV")
        with pytest.raises(errors.LoadError):
            _sample_metadata._load_optional_metadata(res, autoload=True)

    def test_helper_requires_loading_when_autoload_is_off(self) -> None:
        res = self._unretrievable("recount_qc")
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            _sample_metadata._load_optional_metadata(res, autoload=False)
        res.load.assert_not_called()

    def test_an_absent_table_still_yields_the_remaining_metadata(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        resources = [
            self._usable("recount_qc", **self._PROJECT),
            self._unretrievable("recount_pred", **self._PROJECT),
        ]
        with caplog.at_level(logging.WARNING):
            col = _sample_metadata._normalize_sample_metadata(
                resources,
                metadata_join="inner",
                sample_ids=["SRR001", "SRR002"],
            )
        assert list(col.index) == ["SRR001", "SRR002"]
        assert list(col["recount_qc.score"]) == [1.0, 2.0]
        assert "could not be retrieved" in caplog.text

    def test_an_absent_table_still_builds_the_experiment(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        counts = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._PROJECT,
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                counts,
                self._usable("recount_qc", **self._PROJECT),
                self._unretrievable("recount_pred", **self._PROJECT),
            ]
        )
        with caplog.at_level(logging.WARNING):
            _, _, col, _, _ = bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=True,
            )
        assert list(col.index) == ["SRR001", "SRR002"]
        assert "recount_pred" in caplog.text

    def test_every_table_absent_is_reported_rather_than_ignored(self) -> None:
        """R stops here too, rather than returning bare sample IDs."""
        resources = [
            self._unretrievable("recount_qc", **self._PROJECT),
            self._unretrievable("recount_pred", **self._PROJECT),
        ]
        with pytest.raises(ValueError, match="empty or could not be retrieved"):
            _sample_metadata._normalize_sample_metadata(
                resources, metadata_join="inner", sample_ids=["SRR001"]
            )


class TestAddBigwigUrls:
    def test_no_external_id_column_returns_na(self) -> None:
        resources = []
        samples = pd.DataFrame({"other": ["SRR001"]})
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_no_count_resources_sets_bigwig_na(self) -> None:
        resources = []
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_non_count_resource_skipped_then_returns_na(self) -> None:
        metadata_res = _helpers.mock_resource("metadata_files")
        resources = [metadata_res]
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_count_resource_missing_organism_continues_then_na(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism=None,
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_na_external_id_appends_none_url(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {"external_id": pd.array([pd.NA], dtype="string")}
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns
        assert result["BigWigURL"].iloc[0] is None

    def test_file_source_col_is_found_and_applied(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001"], dtype="string"),
                "recount_seq_qc.file_source": ["some/path/sra"],
            }
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns
        assert result["BigWigURL"].iloc[0] is not None

    def test_file_source_col_non_string_value_skips_override(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {
                "external_id": pd.array([pd.NA], dtype="string"),
                "recount_seq_qc.file_source": [42],
            }
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns

    def test_file_source_col_slash_only_skips_override(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {
                "external_id": pd.array([pd.NA], dtype="string"),
                "recount_seq_qc.file_source": ["/"],
            }
        )
        result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns

    def test_successful_bigwig_url_constructed(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        resources = [res]
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        cfg = mock.MagicMock()
        cfg.base_url = "https://duffel.example.com/recount3/"
        with mock.patch("recount3.config.default_config", return_value=cfg):
            result = _sample_metadata._add_bigwig_urls(resources, samples)
        assert "BigWigURL" in result.columns
        url = result["BigWigURL"].iloc[0]
        assert url is not None
        assert url.startswith("https://duffel.example.com/recount3/")


def _mirror_config(base_url: str) -> r3_config.Config:
    return r3_config.Config(
        base_url=base_url,
        timeout=5,
        insecure_ssl=False,
        max_retries=1,
        user_agent="test",
        cache_dir="unused-cache",
        cache_disabled=True,
    )


def _count_resource(
    project: str,
    *,
    organism: str = "human",
    data_source: str = "sra",
    genomic_unit: str = "gene",
    base_url: str = "https://mirror-a.example/recount3/",
) -> r3_resource.R3Resource:
    return r3_resource.R3Resource(
        _descriptions.R3ResourceDescription(
            resource_type="count_files_gene_or_exon",
            organism=organism,
            data_source=data_source,
            genomic_unit=genomic_unit,
            project=project,
            annotation_extension="G026",
        ),
        config=_mirror_config(base_url),
    )


def _reference_add_bigwig_urls(
    resources: list[Any], samples: pd.DataFrame
) -> pd.DataFrame:
    """Return the original row-by-row ``_add_bigwig_urls`` result."""
    out = samples.copy()
    count_types = {"count_files_gene_or_exon", "count_files_junctions"}
    candidates = [
        res
        for res in resources
        if getattr(res.description, "resource_type", None) in count_types
    ]
    urls = []
    for _, row in out.iterrows():
        study = row.get("study")
        matching = [
            res
            for res in candidates
            if pd.notna(study)
            and _selection._description_value(res, "project") == str(study)
        ]
        if (
            not matching
            and len({_selection._project_key(res) for res in candidates}) == 1
        ):
            matching = candidates[:1]
        res = matching[0] if matching else None
        external = row.get("external_id")
        if res is None or pd.isna(external) or not str(external).strip():
            urls.append(None)
            continue
        org, source, project = _selection._project_key(res)
        source_fields = [
            c for c in out.columns if c.lower().endswith("file_source")
        ]
        if source_fields and isinstance(row[source_fields[0]], str):
            source = row[source_fields[0]].rstrip("/").rsplit("/", 1)[-1]
        if not all((org, source, project)):
            urls.append(None)
            continue
        urls.append(
            r3_resource.build_url(
                "bigwig_files",
                organism=org,
                data_source=source,
                project=project,
                sample=str(external),
                config=res.config,
            )
        )
    out["BigWigURL"] = urls
    return out


class TestAddBigwigUrlsCharacterization:
    """Pin the BigWig URL column exactly, row by row."""

    @staticmethod
    def _multi_project_resources() -> list[Any]:
        mouse = _helpers.mock_resource(
            "count_files_gene_or_exon",
            organism=None,
            data_source="sra",
            project="SRP004",
        )

        return [
            _count_resource("SRP001"),
            _count_resource(
                "SRP001",
                genomic_unit="exon",
                base_url="https://mirror-b.example/r3/",
            ),
            _helpers.mock_resource("metadata_files", project="SRP003"),
            _count_resource(
                "SRP002",
                organism="mouse",
                data_source="gtex",
                base_url="https://mirror-c.example/",
            ),
            mouse,
        ]

    def test_missing_category_does_not_change_an_integer_id(self) -> None:
        resources = [_count_resource("SRP001")]
        frame = pd.DataFrame(
            {"external_id": pd.Categorical([12, None]), "study": "SRP001"}
        )
        urls = _sample_metadata._add_bigwig_urls(resources, frame)
        _helpers.assert_identical_frames(
            urls, _reference_add_bigwig_urls(resources, frame)
        )
        assert (
            urls["BigWigURL"]
            .iloc[0]
            .endswith("/12/sra.base_sums.SRP001_12.ALL.bw")
        )

    @staticmethod
    def _metadata() -> pd.DataFrame:
        return pd.DataFrame(
            {
                "external_id": pd.array(
                    ["SRR1", "SRR2", "SRR3", "SRR4", " ", "", pd.NA, "SRR8"],
                    dtype="string",
                ),
                "study": pd.array(
                    [
                        "SRP001",
                        "SRP002",
                        "SRP003",
                        pd.NA,
                        "SRP001",
                        "SRP001",
                        "SRP001",
                        "SRP004",
                    ],
                    dtype="string",
                ),
                "score": np.arange(8.0),
            },
            index=[f"row{i}" for i in range(8)],
        )

    def test_urls_follow_each_samples_study(self) -> None:
        """Samples without an ID or one matching project get no URL."""
        out = _sample_metadata._add_bigwig_urls(
            self._multi_project_resources(), self._metadata()
        )
        urls = out["BigWigURL"].tolist()
        assert urls[:2] == [
            "https://mirror-a.example/recount3/human/data_sources/sra/"
            "base_sums/01/SRP001/R1/sra.base_sums.SRP001_SRR1.ALL.bw",
            "https://mirror-c.example/mouse/data_sources/gtex/base_sums/"
            "02/SRP002/SR/gtex.base_sums.SRP002_SRR2.ALL.bw",
        ]
        assert all(pd.isna(url) for url in urls[2:])
        assert list(out.columns) == [
            "external_id",
            "study",
            "score",
            "BigWigURL",
        ]
        assert list(out.index) == [f"row{i}" for i in range(8)]

    def test_matches_the_reference(self) -> None:
        resources = self._multi_project_resources()
        _helpers.assert_identical_frames(
            _sample_metadata._add_bigwig_urls(resources, self._metadata()),
            _reference_add_bigwig_urls(resources, self._metadata()),
        )

    def test_a_single_project_supplies_samples_without_a_matching_study(
        self,
    ) -> None:
        resources = [
            _count_resource("SRP001"),
            _count_resource("SRP001", genomic_unit="exon"),
        ]
        frame = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2", "SRR3"],
                "study": pd.array([pd.NA, "SRP999", "SRP001"], dtype="string"),
            }
        )
        out = _sample_metadata._add_bigwig_urls(resources, frame)
        assert all(
            url.endswith(f"SRP001_SRR{i}.ALL.bw")
            for i, url in enumerate(out["BigWigURL"], start=1)
        )
        _helpers.assert_identical_frames(
            out, _reference_add_bigwig_urls(resources, frame)
        )

    def test_without_a_study_column_only_a_single_project_resolves(
        self,
    ) -> None:
        frame = pd.DataFrame({"external_id": ["SRR1"]})
        single = [_count_resource("SRP001")]
        multi = [_count_resource("SRP001"), _count_resource("SRP002")]
        assert _sample_metadata._add_bigwig_urls(single, frame)[
            "BigWigURL"
        ].iloc[0]
        assert pd.isna(
            _sample_metadata._add_bigwig_urls(multi, frame)["BigWigURL"].iloc[0]
        )

    @pytest.mark.parametrize(
        ("source", "expected"),
        [
            ("s3://bucket/gtex/", "gtex"),
            ("gs://bucket/data/tcga", "tcga"),
            ("tcga", "tcga"),
            ("/", None),
            ("", None),
            (42, "sra"),
            (None, "sra"),
        ],
    )
    def test_file_source_overrides_the_data_source(
        self, source: Any, expected: str | None
    ) -> None:
        resources = [_count_resource("SRP001")]
        frame = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "RECOUNT_PROJECT.FILE_SOURCE": pd.Series(
                    [source], dtype=object
                ),
                "other.file_source": ["unused"],
            }
        )
        url = _sample_metadata._add_bigwig_urls(resources, frame)[
            "BigWigURL"
        ].iloc[0]
        if expected is None:
            assert pd.isna(url)
        else:
            assert f"/data_sources/{expected}/" in url
            assert f"/{expected}.base_sums." in url
        _helpers.assert_identical_frames(
            _sample_metadata._add_bigwig_urls(resources, frame),
            _reference_add_bigwig_urls(resources, frame),
        )

    def test_identifiers_take_the_frames_common_row_dtype(self) -> None:
        """Rows are read at the dtype all columns share, as iterrows did.

        In an all-numeric frame that dtype is float, so an integer sample
        ID renders as ``12.0``; with any text column it stays ``12``.
        """
        resources = [_count_resource("SRP001")]
        numeric = pd.DataFrame({"external_id": [11, 12], "study": [1.5, 2.5]})
        out = _sample_metadata._add_bigwig_urls(resources, numeric)
        assert (
            out["BigWigURL"]
            .iloc[1]
            .endswith("/.0/sra.base_sums.SRP001_12.0.ALL.bw")
        )
        _helpers.assert_identical_frames(
            out, _reference_add_bigwig_urls(resources, numeric)
        )
        mixed = numeric.assign(note=["a", "b"])
        out = _sample_metadata._add_bigwig_urls(resources, mixed)
        assert (
            out["BigWigURL"]
            .iloc[1]
            .endswith("/12/sra.base_sums.SRP001_12.ALL.bw")
        )
        _helpers.assert_identical_frames(
            out, _reference_add_bigwig_urls(resources, mixed)
        )

    def test_an_empty_frame_gains_an_empty_column(self) -> None:
        resources = [_count_resource("SRP001")]
        frame = pd.DataFrame(
            {"external_id": pd.array([], dtype="string"), "score": []}
        )
        out = _sample_metadata._add_bigwig_urls(resources, frame)
        assert list(out.columns) == ["external_id", "score", "BigWigURL"]
        _helpers.assert_identical_frames(
            out, _reference_add_bigwig_urls(resources, frame)
        )

    def test_the_input_is_copied_not_modified(self) -> None:
        resources = self._multi_project_resources()
        frame = self._metadata()
        before = frame.copy()
        out = _sample_metadata._add_bigwig_urls(resources, frame)
        _helpers.assert_identical_frames(frame, before)
        out.loc["row0", "score"] = -1.0
        assert frame.loc["row0", "score"] == 0.0

    def test_a_non_text_column_label_fails_only_when_consulted(self) -> None:
        resources = [_count_resource("SRP001")]
        unreached = pd.DataFrame({"external_id": [pd.NA], 5: ["x"]})
        assert pd.isna(
            _sample_metadata._add_bigwig_urls(resources, unreached)[
                "BigWigURL"
            ].iloc[0]
        )
        reached = pd.DataFrame({"external_id": ["SRR1"], 5: ["x"]})
        with pytest.raises(AttributeError):
            _sample_metadata._add_bigwig_urls(resources, reached)

    def test_each_resource_uses_its_own_configuration(self) -> None:
        resources = [
            _count_resource("SRP001"),
            _count_resource("SRP002", base_url="https://mirror-z.example/x/"),
        ]
        frame = pd.DataFrame(
            {"external_id": ["SRR1", "SRR2"], "study": ["SRP001", "SRP002"]}
        )
        urls = _sample_metadata._add_bigwig_urls(resources, frame)[
            "BigWigURL"
        ].tolist()
        assert urls[0].startswith("https://mirror-a.example/recount3/")
        assert urls[1].startswith("https://mirror-z.example/x/")

    @pytest.mark.parametrize("seed", range(60))
    def test_matches_the_reference_on_random_metadata(self, seed: int) -> None:
        rng = np.random.default_rng(seed)
        projects = ["SRP001", "SRP002", "SRP003"]
        resources = [
            _count_resource(projects[int(i)])
            for i in rng.integers(0, 3, size=int(rng.integers(0, 4)))
        ]
        size = int(rng.integers(0, 8))
        choices_ext = ["SRR1", "SRR2", "", "  ", None, "ERR9"]
        choices_study = [*projects, "SRP999", None]
        frame = pd.DataFrame(
            {
                "external_id": pd.array(
                    [choices_ext[int(i)] for i in rng.integers(0, 6, size)],
                    dtype="string",
                ),
                "study": pd.array(
                    [choices_study[int(i)] for i in rng.integers(0, 5, size)],
                    dtype="string",
                ),
                "x.file_source": pd.Series(
                    [
                        ["a/sra", "gtex", "/", None][int(i)]
                        for i in rng.integers(0, 4, size)
                    ],
                    dtype=object,
                ),
            }
        )
        if rng.random() < 0.3:
            frame = frame.drop(columns="x.file_source")
        _helpers.assert_identical_frames(
            _sample_metadata._add_bigwig_urls(resources, frame),
            _reference_add_bigwig_urls(resources, frame),
        )


class TestAddBigwigUrlsCandidates:
    def test_junction_count_files_identify_their_project(self) -> None:
        junctions = r3_resource.R3Resource(
            _descriptions.R3ResourceDescription(
                resource_type="count_files_junctions",
                organism="human",
                data_source="sra",
                project="SRP001",
                junction_type="ALL",
                junction_extension="MM",
            ),
            config=_mirror_config("https://mirror-a.example/recount3/"),
        )
        frame = pd.DataFrame({"external_id": ["SRR1"], "study": ["SRP001"]})
        url = _sample_metadata._add_bigwig_urls([junctions], frame)
        assert url["BigWigURL"].iloc[0].endswith("SRP001_SRR1.ALL.bw")

    def test_metadata_files_never_supply_a_project(self) -> None:
        metadata = r3_resource.R3Resource(
            _descriptions.R3ResourceDescription(
                resource_type="metadata_files",
                organism="human",
                data_source="sra",
                table_name="recount_project",
                project="SRP003",
            )
        )
        resources = [
            metadata,
            _count_resource("SRP001"),
            _count_resource("SRP002"),
        ]
        frame = pd.DataFrame(
            {"external_id": ["SRR1", "SRR2"], "study": ["SRP003", "SRP001"]}
        )
        urls = _sample_metadata._add_bigwig_urls(resources, frame)["BigWigURL"]
        assert pd.isna(urls.iloc[0])
        assert urls.iloc[1].endswith("SRP001_SRR2.ALL.bw")

    def test_a_missing_study_matches_no_project_name(self) -> None:
        resources = [_count_resource("nan"), _count_resource("SRP002")]
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "study": [np.nan], "note": ["x"]}
        )
        assert pd.isna(
            _sample_metadata._add_bigwig_urls(resources, frame)[
                "BigWigURL"
            ].iloc[0]
        )

    def test_numeric_studies_match_projects_by_their_text(self) -> None:
        resources = [_count_resource("7"), _count_resource("SRP002")]
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "study": [7], "note": ["x"]}
        )
        url = _sample_metadata._add_bigwig_urls(resources, frame)[
            "BigWigURL"
        ].iloc[0]
        assert url.endswith("sra.base_sums.7_SRR1.ALL.bw")

    def test_only_slashes_are_trimmed_from_the_source(self) -> None:
        """A source is the last path component, other characters kept.

        An unknown source is an error, so trimming more than slashes from
        ``tcga_/`` would wrongly turn it into the valid ``tcga``.
        """
        resources = [_count_resource("SRP001")]
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "file_source": ["s3://b/tcga_/"]}
        )
        with pytest.raises(ValueError, match="Invalid data_source: 'tcga_'"):
            _sample_metadata._add_bigwig_urls(resources, frame)


class TestSampleLoopsStayLinear:
    def test_sample_loops_read_only_the_columns_they_need(self) -> None:
        resources = TestAddBigwigUrlsCharacterization._multi_project_resources()
        metadata = TestAddBigwigUrlsCharacterization._metadata()
        expected = _reference_add_bigwig_urls(resources, metadata)
        lookup = TestNormalizeSampleMetadataLookup._resources(
            ["SRR1", "SRR2"], ["11", "12"]
        )
        with _helpers.forbid(pd.DataFrame, "iterrows"):
            urls = _sample_metadata._add_bigwig_urls(resources, metadata)
            out = _sample_metadata._normalize_sample_metadata(
                lookup,
                metadata_join="inner",
                sample_ids=["12", "SRR1"],
            )
        _helpers.assert_identical_frames(urls, expected)
        assert list(out["external_id"]) == ["SRR2", "SRR1"]


class TestModuleConstants:
    def test_metadata_merge_keys(self) -> None:
        assert "rail_id" in _sample_metadata._METADATA_MERGE_KEYS
        assert "external_id" in _sample_metadata._METADATA_MERGE_KEYS
        assert "study" in _sample_metadata._METADATA_MERGE_KEYS


def test_docstring_examples_run() -> None:
    results = doctest.testmod(_sample_metadata, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0
