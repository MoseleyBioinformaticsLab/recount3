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

import dataclasses
import doctest
import gzip
import io
import logging
import pathlib
import shutil
import threading
from typing import Any
from unittest import mock
import urllib.error
import urllib.parse
import zipfile

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from recount3 import _bigwig
from recount3 import _descriptions
from recount3 import _download
from recount3 import _optional
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from tests import _helpers

_EXON_GTF_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "annotations"
    / "exon_sums"
    / "human.exon_sums.G026.gtf.gz"
)


@pytest.fixture()
def local_config(tmp_path: pathlib.Path, mirror_url: str) -> r3_config.Config:
    """Return a Config using tmp_path and the local test-data mirror."""
    return r3_config.Config(
        base_url=mirror_url,
        timeout=5,
        insecure_ssl=False,
        max_retries=1,
        user_agent="test",
        cache_dir=tmp_path / "cache",
        cache_disabled=False,
    )


def test_mirror_url_is_a_well_formed_file_url(mirror_url: str) -> None:
    """Guard the fixture that reaches the download code path.

    A "file://" URL carrying a Windows drive letter puts it in the
    authority, where urllib treats it as a remote host and refuses the
    download. This assertion is what fails first if that creeps back.
    """
    parts = urllib.parse.urlsplit(mirror_url)
    assert parts.scheme == "file"
    assert parts.netloc == ""
    assert parts.path.endswith("/")


def _mock_resource(
    resource_type: str = "count_files_gene_or_exon",
    *,
    url: str = "http://example.com/file.gz",
    url_path_val: str = "file.gz",
    loaded_data: Any = None,
    is_loaded_val: bool = False,
    **desc_attrs: Any,
) -> mock.MagicMock:
    """Return a MagicMock shaped like an R3Resource."""
    res = mock.MagicMock(spec=r3_resource.R3Resource)
    res.config = None
    res.url = url
    desc = mock.MagicMock()
    desc.resource_type = resource_type
    desc.url_path.return_value = url_path_val
    for key, val in desc_attrs.items():
        setattr(desc, key, val)
    res.description = desc
    if loaded_data is not None:
        res.is_loaded.return_value = True
        res.get_loaded.return_value = loaded_data
    else:
        res.is_loaded.return_value = is_loaded_val
        res.get_loaded.return_value = None
    return res


def _gene_counts(
    features: list[str] | None = None, samples: list[str] | None = None
) -> pd.DataFrame:
    """Return a tiny gene-counts DataFrame."""
    rows = features or ["ENSG0001", "ENSG0002"]
    cols = samples or ["SRR001", "SRR002"]
    data = np.arange(len(rows) * len(cols), dtype=float).reshape(
        len(rows), len(cols)
    )
    return pd.DataFrame(data, index=rows, columns=cols)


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
        assert list(r3_bundle._ensure_unique_columns(frame).columns) == expected

    def test_none_columns_custom_prefix(self) -> None:
        frame = pd.DataFrame([[1]], columns=[None])
        out = r3_bundle._ensure_unique_columns(frame, empty_prefix="myprefix")
        assert list(out.columns) == ["myprefix"]

    def test_original_not_mutated(self) -> None:
        frame = pd.DataFrame([[1, 2]], columns=["z", "z"])
        _ = r3_bundle._ensure_unique_columns(frame)
        assert list(frame.columns) == ["z", "z"]

    def test_empty_string_column_replaced(self) -> None:
        frame = pd.DataFrame([[1]], columns=[""])
        out = r3_bundle._ensure_unique_columns(frame, empty_prefix="empty")
        assert list(out.columns) == ["empty"]


class TestStandardizeMetadataFrame:
    def test_lowercases_columns(self) -> None:
        frame = pd.DataFrame({"RAIL_ID": ["1"], "ExTerNal_Id": ["x"]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert "rail_id" in out.columns
        assert "external_id" in out.columns

    def test_strips_whitespace_from_column_names(self) -> None:
        frame = pd.DataFrame({" rail_id ": ["1"]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert "rail_id" in out.columns

    def test_adds_missing_merge_keys(self) -> None:
        frame = pd.DataFrame({"other": [1]})
        out = r3_bundle._standardize_metadata_frame(frame)
        for key in ("rail_id", "external_id", "study"):
            assert key in out.columns

    def test_synonym_study_acc_renamed(self) -> None:
        frame = pd.DataFrame({"study_acc": ["SRP001"]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert "study" in out.columns
        assert "study_acc" not in out.columns

    @pytest.mark.parametrize("column", ["run_acc", "run_accession", "run"])
    def test_run_synonym_renamed(self, column: str) -> None:
        frame = pd.DataFrame({column: ["SRR001"]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert out["external_id"].tolist() == ["SRR001"]

    def test_synonym_not_renamed_when_target_already_present(self) -> None:
        frame = pd.DataFrame({"run": ["SRR001"], "external_id": ["SRR002"]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert "external_id" in out.columns
        assert "run" in out.columns

    def test_merge_key_columns_cast_to_string(self) -> None:
        frame = pd.DataFrame({"rail_id": [1], "external_id": [2], "study": [3]})
        out = r3_bundle._standardize_metadata_frame(frame)
        assert str(out["rail_id"].dtype) == "string"

    def test_merge_key_text_is_independent_of_parsed_dtype(self) -> None:
        """An int and a float column of the same IDs render identically.

        A single blank cell widens a ``rail_id`` column to ``float64``, so
        without canonical rendering the two tables would carry ``"100"``
        and ``"100.0"`` and could never be joined.
        """
        as_int = r3_bundle._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100]})
        )
        as_float = r3_bundle._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100.0]})
        )
        assert list(as_int["rail_id"]) == ["100"]
        assert list(as_float["rail_id"]) == list(as_int["rail_id"])

    def test_tables_typed_differently_still_join(self) -> None:
        """The regression this guards: an inner join must not empty out."""
        left = r3_bundle._standardize_metadata_frame(
            pd.DataFrame(
                {
                    "rail_id": [100, 101],
                    "external_id": ["S1", "S2"],
                    "study": ["P", "P"],
                    "a": [1, 2],
                }
            )
        )
        # Same samples, but a blank third row made pandas pick float64.
        right = r3_bundle._standardize_metadata_frame(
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
        out = r3_bundle._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [1.5]})
        )
        assert list(out["rail_id"]) == ["1.5"]

    def test_missing_merge_key_values_stay_missing(self) -> None:
        out = r3_bundle._standardize_metadata_frame(
            pd.DataFrame({"rail_id": [100.0, np.nan]})
        )
        assert list(out["rail_id"])[0] == "100"
        assert pd.isna(list(out["rail_id"])[1])

    def test_original_not_mutated(self) -> None:
        frame = pd.DataFrame({"RAIL_ID": ["1"]})
        r3_bundle._standardize_metadata_frame(frame)
        assert "RAIL_ID" in frame.columns


class TestMetadataOrigin:
    def test_uses_table_name(self) -> None:
        res = _mock_resource("metadata_files", table_name="recount_qc")
        assert r3_bundle._metadata_origin(res) == "recount_qc"

    def test_falls_back_to_resource_type(self) -> None:
        res = _mock_resource("metadata_files")
        res.description.table_name = None
        res.description.resource_type = "custom_type"
        assert r3_bundle._metadata_origin(res) == "custom_type"

    def test_returns_metadata_when_no_attrs(self) -> None:
        res = _mock_resource("metadata_files")
        res.description.table_name = None
        res.description.resource_type = None
        assert r3_bundle._metadata_origin(res) == "metadata"

    def test_strips_and_lowercases(self) -> None:
        res = _mock_resource("metadata_files", table_name=" Recount_QC ")
        assert r3_bundle._metadata_origin(res) == "recount_qc"


class TestNamespaceMetadataColumns:
    def test_key_columns_not_renamed(self) -> None:
        frame = pd.DataFrame(
            {"rail_id": ["1"], "external_id": ["x"], "study": ["s"]}
        )
        out, prov = r3_bundle._namespace_metadata_columns(frame, origin="tbl")
        assert "rail_id" in out.columns
        assert "external_id" in out.columns
        assert "study" in out.columns
        assert not prov

    def test_non_key_columns_renamed(self) -> None:
        frame = pd.DataFrame({"rail_id": ["1"], "score": [5.0]})
        out, prov = r3_bundle._namespace_metadata_columns(frame, origin="qc")
        assert "qc.score" in out.columns
        assert "qc.score" in prov
        assert prov["qc.score"] == ("qc", "score")

    def test_only_the_table_prefix_is_added(self) -> None:
        frame = pd.DataFrame({"star.reads": [2], "score__2": [3]})
        out, prov = r3_bundle._namespace_metadata_columns(
            frame, origin="custom"
        )
        assert list(out.columns) == ["custom.star.reads", "custom.score__2"]
        assert prov == {
            "custom.star.reads": ("custom", "star.reads"),
            "custom.score__2": ("custom", "score__2"),
        }


class TestOuterMergeMetadataFrames:
    def test_empty_list(self) -> None:
        result = r3_bundle._outer_merge_metadata_frames([])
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
        result = r3_bundle._outer_merge_metadata_frames([frame])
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
        result = r3_bundle._outer_merge_metadata_frames([left, right])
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
        key = r3_bundle._choose_alignment_key(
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
        key = r3_bundle._choose_alignment_key(
            sample_ids=["1", "2"],
            merged=merged,
        )
        assert key == "rail_id"

    def test_defaults_to_external_id_when_key_absent(self) -> None:
        merged = pd.DataFrame({"other": ["a"]})
        key = r3_bundle._choose_alignment_key(sample_ids=["a"], merged=merged)
        assert key == "external_id"


class TestCollapseRowsByKey:
    def test_key_not_in_columns_returns_frame(self) -> None:
        frame = pd.DataFrame({"a": [1, 2]})
        result = r3_bundle._collapse_rows_by_key(frame, key="missing_key")
        pd.testing.assert_frame_equal(result, frame)

    def test_collapse_duplicates(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A", "B"],
                "val": [1, 2, 3],
            }
        )
        result = r3_bundle._collapse_rows_by_key(frame, key="key")
        assert len(result) == 2
        assert set(result["key"]) == {"A", "B"}

    def test_first_non_null_used(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A"],
                "val": [pd.NA, 42],
            }
        )
        result = r3_bundle._collapse_rows_by_key(frame, key="key")
        assert result.loc[result["key"] == "A", "val"].iloc[0] == 42

    def test_all_null_returns_na(self) -> None:
        frame = pd.DataFrame(
            {
                "key": ["A", "A"],
                "val": [pd.NA, pd.NA],
            }
        )
        result = r3_bundle._collapse_rows_by_key(frame, key="key")
        val = result.loc[result["key"] == "A", "val"].iloc[0]
        assert pd.isna(val)


class TestMaybeRelabelCountsColumnsToExternalId:
    def test_no_external_id_col(self) -> None:
        counts = _gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame({"other": ["x", "y"]}, index=["c1", "c2"])
        out_counts, out_samples = (
            r3_bundle._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == list(counts.columns)

    def test_length_mismatch(self) -> None:
        counts = _gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame({"external_id": ["x"]})
        out_counts, out_samples = (
            r3_bundle._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == list(counts.columns)

    def test_missing_external_id_values(self) -> None:
        counts = _gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", pd.NA], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = r3_bundle._maybe_relabel_counts_columns_to_external_id(
            counts, samples
        )
        assert list(out_counts.columns) == ["c1", "c2"]

    def test_non_unique_external_ids(self) -> None:
        counts = _gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR001"], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = r3_bundle._maybe_relabel_counts_columns_to_external_id(
            counts, samples
        )
        assert list(out_counts.columns) == ["c1", "c2"]

    def test_already_matching_no_rename(self) -> None:
        counts = _gene_counts(samples=["SRR001", "SRR002"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR002"], dtype="string")},
            index=["SRR001", "SRR002"],
        )
        out_counts, _ = r3_bundle._maybe_relabel_counts_columns_to_external_id(
            counts, samples
        )
        assert list(out_counts.columns) == ["SRR001", "SRR002"]

    def test_successful_relabel(self) -> None:
        counts = _gene_counts(samples=["1", "2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", "SRR002"], dtype="string")},
            index=["1", "2"],
        )
        out_counts, out_samples = (
            r3_bundle._maybe_relabel_counts_columns_to_external_id(
                counts, samples
            )
        )
        assert list(out_counts.columns) == ["SRR001", "SRR002"]
        assert list(out_samples.index) == ["SRR001", "SRR002"]

    def test_empty_string_external_id_treated_as_missing(self) -> None:
        counts = _gene_counts(samples=["c1", "c2"])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001", ""], dtype="string")},
            index=["c1", "c2"],
        )
        out_counts, _ = r3_bundle._maybe_relabel_counts_columns_to_external_id(
            counts, samples
        )
        assert list(out_counts.columns) == ["c1", "c2"]


class TestReadRrTable:
    def test_reuses_loaded_table(self) -> None:
        frame = pd.DataFrame({"col1": [1, 2]})
        res = _mock_resource("count_files_junctions", loaded_data=frame)
        assert r3_bundle._read_rr_table(res, autoload=False) is frame
        res.ensure_cached.assert_not_called()

    @pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
    def test_cached_table(self, tmp_path: pathlib.Path, suffix: str) -> None:
        path = tmp_path / f"sidecar{suffix}"
        frame = pd.DataFrame({"a": [1, 2], "b": [3, 4]})
        frame.to_csv(path, sep="\t", index=False)
        res = _mock_resource("count_files_junctions")
        res.ensure_cached.return_value = path
        pd.testing.assert_frame_equal(
            r3_bundle._read_rr_table(res, autoload=False), frame
        )
        res.ensure_cached.assert_called_once_with(download=False)
        res.load.assert_not_called()


class TestParseGtfAttributes:
    def test_empty_series_returns_empty_frame(self) -> None:
        attrs = pd.Series([], dtype="object")
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)
        assert result.empty

    def test_no_matches_returns_empty_frame(self) -> None:
        attrs = pd.Series(["no kv pairs here"])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)

    def test_parses_key_value_pairs(self) -> None:
        attrs = pd.Series(['gene_id "ENSG001"; transcript_id "ENST001"'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert "gene_id" in result.columns
        assert result["gene_id"].iloc[0] == "ENSG001"

    def test_multiple_rows(self) -> None:
        attrs = pd.Series(
            [
                'gene_id "ENSG001"; biotype "protein_coding"',
                'gene_id "ENSG002"; biotype "lncRNA"',
            ]
        )
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert len(result) == 2
        assert result["gene_id"].iloc[1] == "ENSG002"

    def test_quoted_value_keeps_embedded_semicolon(self) -> None:
        """A quoted value is taken whole, as rtracklayer does."""
        attrs = pd.Series(['gene_id "A"; gene_name "has;semicolon";'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "has;semicolon"

    def test_quoted_value_with_separators_adds_no_columns(self) -> None:
        """The tail of a quoted value must not become its own attribute.

        Ending the value at a separator inside the quotes would leave
        ``c (d)"`` to be rescanned and parsed as ``c = (d)``, inventing a
        column that the annotation never declared.
        """
        attrs = pd.Series(['gene_id "A"; note "a, b; c (d)"; gene_name "N";'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert list(result.columns) == ["gene_id", "note", "gene_name"]
        assert result["note"].iloc[0] == "a, b; c (d)"
        assert result["gene_name"].iloc[0] == "N"

    def test_empty_quoted_value_is_empty_string(self) -> None:
        """``key ""`` is an empty value, not an absent attribute."""
        attrs = pd.Series(['gene_id "A"; gene_name "";'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == ""

    def test_unquoted_value_parsed(self) -> None:
        attrs = pd.Series(['gene_id "A"; level 2;'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["level"].iloc[0] == "2"

    def test_quoted_value_keeps_spaces(self) -> None:
        attrs = pd.Series(['gene_id "A"; gene_name "has space";'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "has space"

    def test_repeated_key_keeps_last_value(self) -> None:
        """Matches rtracklayer, which reports the final occurrence."""
        attrs = pd.Series(['gene_id "A"; tag "x"; tag "y";'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["tag"].iloc[0] == "y"

    def test_trailing_pair_without_semicolon(self) -> None:
        attrs = pd.Series(['gene_id "A"; gene_name "N"'])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "N"


class TestCoerceGtfPhase:
    def test_valid_phases(self) -> None:
        s = pd.Series(["0", "1", "2", ".", pd.NA])
        result = r3_bundle._coerce_gtf_phase_column(s)
        assert result.iloc[0] == 0
        assert result.iloc[1] == 1
        assert result.iloc[2] == 2
        assert pd.isna(result.iloc[3])
        assert pd.isna(result.iloc[4])

    def test_invalid_phase_coerced_to_na_with_warning(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        s = pd.Series(["0", "5", "9"])
        with caplog.at_level(logging.WARNING):
            result = r3_bundle._coerce_gtf_phase_column(s)
        assert pd.isna(result.iloc[1])
        assert pd.isna(result.iloc[2])
        assert "unexpected values" in caplog.text

    def test_empty_string_becomes_na(self) -> None:
        s = pd.Series([""])
        result = r3_bundle._coerce_gtf_phase_column(s)
        assert pd.isna(result.iloc[0])


class TestCoerceGtfBpLength:
    def test_dot_score_preserves_missing_length(self) -> None:
        score = pd.Series([".", ".", "."])
        starts = pd.Series([1, 100, 200])
        ends = pd.Series([10, 110, 210])
        result = r3_bundle._coerce_gtf_bp_length(
            score, starts=starts, ends=ends
        )
        assert pd.isna(result.iloc[0])
        assert pd.isna(result.iloc[1])

    def test_score_matches_width_uses_score(self) -> None:
        starts = pd.Series([1, 1, 1])
        ends = pd.Series([10, 20, 30])
        widths = ends - starts + 1  # [10, 20, 30]
        score = widths.astype(str)
        result = r3_bundle._coerce_gtf_bp_length(
            score, starts=starts, ends=ends
        )
        assert int(result.iloc[0]) == 10

    def test_score_does_not_match_width(self) -> None:
        starts = pd.Series([1, 1])
        ends = pd.Series([10, 20])
        score = pd.Series(["999", "999"])
        result = r3_bundle._coerce_gtf_bp_length(
            score, starts=starts, ends=ends
        )
        assert int(result.iloc[0]) == 999
        assert int(result.iloc[1]) == 999

    def test_score_none_comparable(self) -> None:
        starts = pd.Series([5])
        ends = pd.Series([14])
        score = pd.Series(["."])
        result = r3_bundle._coerce_gtf_bp_length(
            score, starts=starts, ends=ends
        )
        assert pd.isna(result.iloc[0])


class TestStripEnsemblVersion:
    def test_strips_version_suffix(self) -> None:
        s = pd.Series(["ENSG00000001.12", "ENSG00000002.5"])
        result = r3_bundle._strip_ensembl_version(s)
        assert result.iloc[0] == "ENSG00000001"
        assert result.iloc[1] == "ENSG00000002"

    def test_no_suffix_unchanged(self) -> None:
        s = pd.Series(["ENSG00000001", "GENE_X"])
        result = r3_bundle._strip_ensembl_version(s)
        assert result.iloc[0] == "ENSG00000001"
        assert result.iloc[1] == "GENE_X"


def _minimal_ranges(feature_ids: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "feature_id": feature_ids,
            "seqnames": ["chr1"] * len(feature_ids),
            "starts": list(range(1, len(feature_ids) + 1)),
            "ends": list(range(100, 100 + len(feature_ids))),
            "strand": ["+"] * len(feature_ids),
        }
    )


class TestAlignRangesToFeatures:
    def test_missing_required_column_raises_value_error(self) -> None:
        ranges = pd.DataFrame({"feature_id": ["A"], "seqnames": ["chr1"]})
        with pytest.raises(ValueError, match="missing required columns"):
            r3_bundle._align_ranges_to_features(ranges, feature_ids=["A"])

    def test_exact_match_all_features(self) -> None:
        ranges = _minimal_ranges(["A", "B", "C"])
        result = r3_bundle._align_ranges_to_features(
            ranges, feature_ids=["A", "B", "C"]
        )
        assert list(result.index) == ["A", "B", "C"]
        assert result["seqnames"].iloc[0] == "chr1"

    def test_partial_missing_uses_version_stripped_fallback(self) -> None:
        ranges = _minimal_ranges(["ENSG001.1", "ENSG002.3"])
        result = r3_bundle._align_ranges_to_features(
            ranges, feature_ids=["ENSG001", "ENSG002"]
        )
        assert result["seqnames"].notna().all()

    def test_conflicting_version_stripped_duplicates_raises(self) -> None:
        ranges = pd.DataFrame(
            {
                "feature_id": ["ENSG001.1", "ENSG001.2"],
                "seqnames": ["chr1", "chr2"],
                "starts": [1, 200],
                "ends": [100, 300],
                "strand": ["+", "-"],
            }
        )
        with pytest.raises(ValueError, match="conflicting coordinates"):
            r3_bundle._align_ranges_to_features(ranges, feature_ids=["ENSG001"])

    def test_fallback_still_missing_returns_partial(self) -> None:
        ranges = _minimal_ranges(["ENSG001"])
        result = r3_bundle._align_ranges_to_features(
            ranges, feature_ids=["ENSG001", "NOTFOUND"]
        )
        assert pd.isna(result.loc["NOTFOUND", "seqnames"])

    def test_version_strip_with_non_conflicting_duplicates(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        ranges = pd.DataFrame(
            {
                "feature_id": ["ENSG001.1", "ENSG001.2"],
                "seqnames": ["chr1", "chr1"],
                "starts": [100, 100],
                "ends": [200, 200],
                "strand": ["+", "+"],
            }
        )
        with caplog.at_level(logging.INFO):
            result = r3_bundle._align_ranges_to_features(
                ranges, feature_ids=["ENSG001"]
            )
        assert result.loc["ENSG001", "seqnames"] == "chr1"


class TestReadGtfDataframe:
    def test_reads_gene_gtf_gz(self) -> None:
        gtf = r3_bundle._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        assert isinstance(gtf, pd.DataFrame)
        assert len(gtf) == 2000
        expected_cols = {
            "seqname",
            "source",
            "feature",
            "start",
            "end",
            "score",
            "strand",
            "frame",
            "attributes",
        }
        assert expected_cols.issubset(set(gtf.columns))
        assert set(gtf["feature"].unique()) == {"gene"}

    def test_reads_plain_gtf(self, tmp_path: pathlib.Path) -> None:
        gtf_content = (
            "chr1\tref\tgene\t1\t100\t.\t+\t.\t"
            'gene_id "ENSG001"; biotype "pc";\n'
        )
        plain_path = tmp_path / "test.gtf"
        plain_path.write_text(gtf_content)

        gtf = r3_bundle._read_gtf_dataframe(plain_path)
        assert len(gtf) == 1
        assert gtf["feature"].iloc[0] == "gene"

    def test_skips_only_lines_starting_with_hash(
        self, tmp_path: pathlib.Path
    ) -> None:
        path = tmp_path / "annotation.gtf"
        row = "chr1\tref\tgene\t1\t100\t.\t+\t.\t"
        attributes = [
            'gene_id "G1"; note "clone #7"; gene_name "A";',
            'gene_id "G2"; gene_name "B";',
        ]
        path.write_text(
            "##description: test\n"
            f"{row}{attributes[0]}\n"
            '#\t"unbalanced quote\n'
            f"{row}{attributes[1]}\n"
        )

        gtf = r3_bundle._read_gtf_dataframe(path)

        assert gtf["attributes"].tolist() == attributes
        ranges = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert ranges["gene_name"].tolist() == ["A", "B"]

    @pytest.mark.parametrize("suffix", [".gtf", ".gtf.gz"])
    def test_normalizes_unstranded_features(
        self, tmp_path: pathlib.Path, suffix: str
    ) -> None:
        path = tmp_path / f"annotation{suffix}"
        content = "".join(
            f'chr1\tref\tgene\t1\t100\t.\t{strand}\t.\tgene_id "G{i}";\n'
            for i, strand in enumerate([".", "+", "-", "*"])
        )
        opener = gzip.open if suffix.endswith(".gz") else open
        with opener(path, "wt", encoding="utf-8") as handle:
            handle.write(content)
        gtf = r3_bundle._read_gtf_dataframe(path)

        assert gtf["strand"].tolist() == ["*", "+", "-", "*"]
        assert gtf["score"].tolist() == ["."] * 4
        assert gtf["frame"].tolist() == ["."] * 4
        ranges = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        r3_bundle._validate_coordinates(ranges)


class TestRangesFromGtf:
    def _make_gtf(self, rows: list[tuple[str, str, str]]) -> pd.DataFrame:
        """Create a minimal GTF DataFrame; rows = (feature, attrs, seqname)."""
        data = []
        for i, (feat, attrs, seqname) in enumerate(rows):
            data.append(
                {
                    "seqname": seqname,
                    "source": "ref",
                    "feature": feat,
                    "start": i * 100 + 1,
                    "end": i * 100 + 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": attrs,
                }
            )
        return pd.DataFrame(data)

    def test_empty_dataframe_for_feature_kind(self) -> None:
        gtf = self._make_gtf([("exon", 'exon_id "E1"', "chr1")])
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert result.empty

    def test_gene_with_gene_id(self) -> None:
        gtf = self._make_gtf([("gene", 'gene_id "ENSG001"', "chr1")])
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "ENSG001"

    def test_exon_with_recount_exon_id(self) -> None:
        gtf = self._make_gtf([("exon", 'recount_exon_id "RCE001"', "chr1")])
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "RCE001"

    def test_exon_with_exon_id_fallback(self) -> None:
        gtf = self._make_gtf([("exon", 'exon_id "EX001"', "chr1")])
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "EX001"

    def test_exon_coord_fallback_when_no_id(self) -> None:
        gtf = self._make_gtf([("exon", 'biotype "pc"', "chr1")])
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        feat_id = str(result["feature_id"].iloc[0])
        assert "chr1" in feat_id

    def test_duplicate_gene_ids_same_coords_preserved(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "gene",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": 'gene_id "DUP"',
                },
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "gene",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": 'gene_id "DUP"',
                },
            ]
        )
        with caplog.at_level(logging.INFO):
            result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert len(result) == 2

    def test_duplicate_gene_ids_conflicting_coords_raises(self) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "gene",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": 'gene_id "DUP"',
                },
                {
                    "seqname": "chr2",
                    "source": "ref",
                    "feature": "gene",
                    "start": 999,
                    "end": 1999,
                    "score": ".",
                    "strand": "-",
                    "frame": ".",
                    "attributes": 'gene_id "DUP"',
                },
            ]
        )
        with pytest.raises(ValueError, match="conflicting"):
            r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")

    def test_level_column_coerced_to_int64(self) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "gene",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": 'gene_id "G1"; level "2"',
                }
            ]
        )
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert "level" in result.columns
        assert result["level"].dtype == pd.Int64Dtype()

    def test_reads_gene_gtf_gz(self) -> None:
        gtf = r3_bundle._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert not result.empty
        assert len(result) == 2000
        assert "seqnames" in result.columns
        assert "feature_id" in result.columns
        assert "ENSG00000278704.1" in result["feature_id"].values


class TestPeekGtfFeatureCounts:
    def test_reads_gtf_gz(self) -> None:
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = _helpers.GENE_GTF_GZ
        counts = r3_bundle._peek_gtf_feature_counts(res)
        assert "gene" in counts
        assert counts["gene"] == 2000

    def test_autoload_is_passed_to_the_resource(self) -> None:
        """autoload is the bundle's policy; download= is the resource's."""
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = _helpers.GENE_GTF_GZ
        r3_bundle._peek_gtf_feature_counts(res, autoload=False)
        res.ensure_cached.assert_called_once_with(download=False)

    def test_max_lines_limits_scan(self, tmp_path: pathlib.Path) -> None:
        lines = [
            'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G%d"\n' % i
            for i in range(20)
        ]
        gz_path = tmp_path / "test.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.writelines(lines)

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = gz_path
        counts = r3_bundle._peek_gtf_feature_counts(res, max_lines=5)
        assert counts["gene"] == 5

    def test_comment_lines_skipped(self, tmp_path: pathlib.Path) -> None:
        content = '# comment\nchr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n'
        gz_path = tmp_path / "test.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = gz_path
        counts = r3_bundle._peek_gtf_feature_counts(res)
        assert counts.get("gene", 0) == 1
        assert counts.get("#", 0) == 0


class TestAnnotationCachePreparation:
    """Cache preparation for annotations, using real resources and caches.

    These exercise the actual contract of
    :meth:`R3Resource._cached_path`: it computes a path and never consults
    the filesystem, so a cache miss is an absent file, not an exception.
    Mocking ``_cached_path`` to raise cannot reproduce that, which is how
    the first-use ``FileNotFoundError`` warning went unnoticed.
    """

    @staticmethod
    def _gene_annotation(cfg: r3_config.Config) -> r3_resource.R3Resource:
        """Return the mirror's real human G026 gene annotation resource."""
        return r3_resource.R3Resource(
            description=_descriptions.R3ResourceDescription(
                resource_type="annotations",
                organism="human",
                genomic_unit="gene",
                annotation_extension="G026",
            ),
            config=cfg,
        )

    def test_cache_miss_is_an_absent_file_not_an_exception(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        assert not res._cached_path().exists()

    def test_ensure_cached_downloads_on_cold_cache(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        path = res.ensure_cached()
        assert path.exists()
        assert path == res._cached_path()

    def test_ensure_cached_reuses_a_warm_cache(
        self, local_config: r3_config.Config, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        res = self._gene_annotation(local_config)
        res.download(path=None, cache_mode="enable")

        def no_network(*_args: Any, **_kwargs: Any) -> None:
            raise AssertionError("a warm cache must not be re-fetched")

        monkeypatch.setattr(_download, "http_open", no_network)
        assert res.ensure_cached().exists()

    def test_ensure_cached_refuses_to_download_when_told_not_to(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        with pytest.raises(FileNotFoundError):
            res.ensure_cached(download=False)
        assert not res._cached_path().exists()

    def test_peek_succeeds_on_a_cold_cache_without_warning(
        self, local_config: r3_config.Config, caplog: pytest.LogCaptureFixture
    ) -> None:
        """The regression: first use used to warn, then work on the retry."""
        res = self._gene_annotation(local_config)
        with caplog.at_level(logging.DEBUG):
            counts = r3_bundle._peek_gtf_feature_counts(res)
        assert counts["gene"] == 2000
        assert res._cached_path().exists()
        assert _helpers.warning_messages(caplog) == []

    def test_peek_with_autoload_off_raises_and_stays_offline(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        with pytest.raises(FileNotFoundError):
            r3_bundle._peek_gtf_feature_counts(res, autoload=False)
        assert not res._cached_path().exists()

    def test_selection_on_a_cold_cache_emits_no_warning(
        self, local_config: r3_config.Config, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._gene_annotation(local_config)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.DEBUG):
            picked = r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension="G026"
            )
        assert picked is res
        assert not res._cached_path().exists()  # Selection needs no file I/O.
        assert _helpers.warning_messages(caplog) == []

    def test_selection_on_a_warm_cache_issues_no_request(
        self, local_config: r3_config.Config, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        res = self._gene_annotation(local_config)
        res.download(path=None, cache_mode="enable")

        def no_network(*_args: Any, **_kwargs: Any) -> None:
            raise AssertionError("a warm cache must not be re-fetched")

        monkeypatch.setattr(_download, "http_open", no_network)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        picked = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension="G026"
        )
        assert picked is res

    def test_selection_with_autoload_off_stays_offline(
        self, local_config: r3_config.Config, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._gene_annotation(local_config)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.DEBUG):
            picked = r3_bundle._select_gtf_resource_for_unit(
                bundle,
                genomic_unit="gene",
                annotation_extension="G026",
                autoload=False,
            )
        # Ranking alone decides; nothing is fetched and nothing is wrong.
        assert picked is res
        assert not res._cached_path().exists()
        assert _helpers.warning_messages(caplog) == []

    def test_transient_retrieval_failure_is_retried_not_warned(
        self,
        local_config: r3_config.Config,
        caplog: pytest.LogCaptureFixture,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """The download layer's existing retries cover a flaky first attempt."""
        cfg = dataclasses.replace(local_config, max_retries=3)
        res = self._gene_annotation(cfg)

        real_http_open = _download.http_open
        attempts = {"n": 0}

        def flaky_http_open(url: str, **kwargs: Any) -> Any:
            attempts["n"] += 1
            if attempts["n"] == 1:
                raise urllib.error.URLError("transient")
            return real_http_open(url, **kwargs)

        monkeypatch.setattr(_download, "http_open", flaky_http_open)
        monkeypatch.setattr(_download.time, "sleep", lambda _s: None)

        with caplog.at_level(logging.DEBUG):
            counts = r3_bundle._peek_gtf_feature_counts(res)

        assert attempts["n"] == 2
        assert counts["gene"] == 2000
        assert _helpers.warning_messages(caplog) == []

    def test_persistent_retrieval_failure_is_reported_as_retrieval(
        self,
        local_config: r3_config.Config,
        caplog: pytest.LogCaptureFixture,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        res = self._gene_annotation(local_config)

        def always_down(*_args: Any, **_kwargs: Any) -> None:
            raise urllib.error.URLError("down")

        monkeypatch.setattr(_download, "http_open", always_down)

        with pytest.raises(errors.DownloadError):
            r3_bundle._peek_gtf_feature_counts(res)

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.DEBUG):
            picked = r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension="G026"
            )
        # Unusable, but still the best-ranked candidate on offer.
        assert picked is res
        messages = _helpers.warning_messages(caplog)
        assert messages == []  # Selection uses the unambiguous descriptor.

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_corrupt_cache_entry_is_reported_as_a_parse_failure(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        res.download(path=None, cache_mode="enable")
        res._cached_path().write_bytes(b"this is not gzipped GTF")

        counts = pd.DataFrame(
            [[1.0]], index=["ENSG00000278704.1"], columns=["SRR001"]
        )
        count_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[count_res, res])

        with pytest.raises(
            errors.RangesParseError, match="could not be parsed"
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", annotation_extension="G026"
            )


class TestClassifyRangesFailure:
    """The failure modes are told apart because the user's fix differs."""

    def test_unspecified_failure_does_not_imply_a_parse_error(self) -> None:
        assert (
            r3_bundle._classify_ranges_failure(errors.RangesError("unknown"))
            == "the annotation could not provide genomic ranges"
        )

    def test_download_failure_is_retrieval(self) -> None:
        assert (
            r3_bundle._classify_ranges_failure(
                errors.RangesRetrievalError("offline")
            )
            == "the annotation could not be retrieved"
        )

    def test_parse_failure_is_content(self) -> None:
        assert (
            r3_bundle._classify_ranges_failure(
                errors.RangesParseError("bad columns")
            )
            == "the annotation could not be parsed"
        )

    def test_uncovered_features_is_a_mismatch(self) -> None:
        assert (
            r3_bundle._classify_ranges_failure(
                errors.RangesCoverageError("missing")
            )
            == "the annotation does not cover every counted feature"
        )

    def test_nothing_to_read_is_reported_as_absent(self) -> None:
        assert (
            r3_bundle._classify_ranges_failure(
                errors.MissingRangesError("none")
            )
            == "no annotation providing genomic ranges was in the bundle"
        )

    def test_source_renames_the_subject_of_the_phrase(self) -> None:
        """Junction ranges come from an RR file, not from an annotation."""
        assert (
            r3_bundle._classify_ranges_failure(
                errors.RangesRetrievalError("boom"), source="RR coordinate file"
            )
            == "the RR coordinate file could not be retrieved"
        )

    def test_ranges_errors_still_read_as_value_errors(self) -> None:
        """Callers catching ValueError keep working across this split."""
        assert issubclass(errors.RangesCoverageError, ValueError)
        assert issubclass(errors.MissingRangesError, ValueError)
        assert issubclass(errors.RangesError, ValueError)


class TestSelectGtfResourceForUnit:
    def test_no_annotation_resources_returns_none(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension=None
        )
        assert result is None

    def test_returns_candidate_containing_feature(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.url = "http://example.com/gene_sums/human.gene_sums.G026.gtf.gz"
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = (
            "human/annotations/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        desc.genomic_unit = "gene"
        desc.annotation_extension = "G026"
        res.description = desc
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension=None
        )
        assert result is res

    def test_filters_by_annotation_extension(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n')

        wrong_res = mock.MagicMock(spec=r3_resource.R3Resource)
        wrong_desc = mock.MagicMock()
        wrong_desc.resource_type = "annotations"
        wrong_desc.url_path.return_value = "ann/human.gene_sums.G999.gtf.gz"
        wrong_desc.annotation_extension = "G999"
        wrong_desc.genomic_unit = "gene"
        wrong_res.description = wrong_desc
        wrong_res.url = "http://x/G999.gtf.gz"
        wrong_res._cached_path.return_value = gz_path

        right_res = mock.MagicMock(spec=r3_resource.R3Resource)
        right_desc = mock.MagicMock()
        right_desc.resource_type = "annotations"
        right_desc.url_path.return_value = "ann/human.gene_sums.G026.gtf.gz"
        right_desc.annotation_extension = "G026"
        right_desc.genomic_unit = "gene"
        right_res.description = right_desc
        right_res.url = "http://x/G026.gtf.gz"
        right_res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[wrong_res, right_res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension="G026"
        )
        assert result is right_res

    def test_returns_best_when_no_feature_found(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "exon_only.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\texon\t1\t100\t.\t+\t.\texon_id "E1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = "ann/exon_only.gtf.gz"
        desc.annotation_extension = "G026"
        desc.genomic_unit = "gene"
        res.description = desc
        res.url = "http://x/exon_only.gtf.gz"
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension=None
        )
        assert result is res


class TestToGenomicRanges:
    def test_uses_from_pandas_when_available(self) -> None:
        gr_cls = mock.MagicMock()
        gr = mock.MagicMock()
        gr_cls.from_pandas.return_value = gr

        ranges = pd.DataFrame(
            {
                "seqnames": ["chr1"],
                "starts": [1],
                "ends": [100],
                "strand": ["+"],
            }
        )
        with mock.patch.object(
            _optional, "get_genomicranges_class", return_value=gr_cls
        ):
            result = r3_bundle._to_genomic_ranges(ranges)
        assert result is gr.set_names.return_value
        pd.testing.assert_frame_equal(
            gr_cls.from_pandas.call_args.args[0],
            ranges.reset_index(drop=True),
        )


@pytest.mark.requires_biocpy
class TestConstructSummarizedExperiment:
    def test_raises_if_not_2d(self) -> None:
        counts = pd.DataFrame({"a": [1, 2]}).iloc[:, 0]
        with pytest.raises((ValueError, AttributeError)):
            r3_bundle._construct_summarized_experiment(
                counts=counts,  # type: ignore[arg-type]
                row_data=pd.DataFrame(),
                column_data=pd.DataFrame(),
                assay_name="counts",
            )

    def test_empty_assay_is_valid(self) -> None:
        result = r3_bundle._construct_summarized_experiment(
            counts=pd.DataFrame(),
            row_data=pd.DataFrame(),
            column_data=pd.DataFrame(),
            assay_name="counts",
        )
        assert result.shape == (0, 0)

    def test_raises_non_numeric_values(self) -> None:
        counts = pd.DataFrame({"s1": ["abc", "def"]}, index=["g1", "g2"])
        row_data = pd.DataFrame({"a": [1, 2]})
        column_data = pd.DataFrame({"b": ["x"]})
        with pytest.raises(ValueError, match="non-numeric"):
            r3_bundle._construct_summarized_experiment(
                counts=counts,
                row_data=row_data,
                column_data=column_data,
                assay_name="counts",
            )

    def test_valid_construction(self) -> None:
        counts = _gene_counts()
        row_data = pd.DataFrame({"gene_name": ["g1", "g2"]})
        column_data = pd.DataFrame({"sample": ["s1", "s2"]})
        se = r3_bundle._construct_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            assay_name="raw_counts",
        )
        assert se is not None

    def test_metadata_passed_through(self) -> None:
        counts = _gene_counts()
        row_data = pd.DataFrame({"a": [1, 2]})
        column_data = pd.DataFrame({"b": ["x", "y"]})
        se = r3_bundle._construct_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            assay_name="raw",
            metadata={"project": "SRP001"},
        )
        assert se is not None


@pytest.mark.requires_biocpy
class TestConstructRangedSummarizedExperiment:
    def _ranges(self, n: int) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "seqnames": ["chr1"] * n,
                "starts": list(range(1, n + 1)),
                "ends": list(range(100, 100 + n)),
                "strand": ["+"] * n,
            }
        )

    def test_raises_if_not_2d(self) -> None:
        counts = pd.Series([1, 2])
        with pytest.raises((ValueError, AttributeError)):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,  # type: ignore[arg-type]
                row_data=pd.DataFrame(),
                column_data=pd.DataFrame(),
                ranges=pd.DataFrame(),
                assay_name="raw",
            )

    def test_empty_assay_is_valid_with_empty_ranges(self) -> None:
        result = r3_bundle._construct_ranged_summarized_experiment(
            counts=pd.DataFrame(),
            row_data=pd.DataFrame(),
            column_data=pd.DataFrame(),
            ranges=pd.DataFrame(
                columns=["seqnames", "starts", "ends", "strand"]
            ),
            assay_name="counts",
        )
        assert result.shape == (0, 0)

    def test_raises_missing_range_columns(self) -> None:
        counts = _gene_counts()
        ranges = pd.DataFrame({"seqnames": ["chr1", "chr1"]})
        with pytest.raises(ValueError, match="missing required columns"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_raises_ranges_length_mismatch(self) -> None:
        counts = _gene_counts()
        ranges = self._ranges(1)
        with pytest.raises(ValueError, match="Range table length"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_raises_missing_coordinate_values(self) -> None:
        counts = _gene_counts()
        ranges = pd.DataFrame(
            {
                "seqnames": [pd.NA, "chr1"],
                "starts": [1, 2],
                "ends": [10, 20],
                "strand": ["+", "+"],
            }
        )
        with pytest.raises(ValueError, match="missing values"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_raises_non_numeric_counts(self) -> None:
        counts = pd.DataFrame({"s1": ["abc", "def"]}, index=["g1", "g2"])
        ranges = self._ranges(2)
        with pytest.raises(ValueError, match="non-numeric"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_valid_construction(self) -> None:
        counts = _gene_counts()
        ranges = self._ranges(2)
        rse = r3_bundle._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw_counts",
        )
        assert rse is not None

    def test_metadata_passed_through(self) -> None:
        counts = _gene_counts()
        ranges = self._ranges(2)
        rse = r3_bundle._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw",
            metadata={"project": "SRP001"},
        )
        assert rse is not None


class TestCountCompatKeys:
    def test_gene_or_exon_type(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            genomic_unit="gene",
        )
        family, feature_key = r3_bundle._count_compat_keys(res)
        assert family == "gene_or_exon"
        assert "gene" in feature_key

    def test_exon_type(self) -> None:
        res = _mock_resource("count_files_gene_or_exon", genomic_unit="exon")
        family, feature_key = r3_bundle._count_compat_keys(res)
        assert family == "gene_or_exon"
        assert "exon" in feature_key

    def test_junctions_type(self) -> None:
        res = _mock_resource(
            "count_files_junctions",
            junction_type="ALL",
            junction_extension="MM",
        )
        family, feature_key = r3_bundle._count_compat_keys(res)
        assert family == "junctions"
        assert "MM" in feature_key

    def test_unknown_type_raises(self) -> None:
        res = _mock_resource("bigwig_files")
        with pytest.raises(
            ValueError, match="not a recognized count-file type"
        ):
            r3_bundle._count_compat_keys(res)


class TestMakeUniqueNames:
    def test_no_duplicates(self) -> None:
        assert r3_bundle._make_unique_names(["a", "b", "c"]) == ["a", "b", "c"]

    def test_duplicates_suffixed(self) -> None:
        result = r3_bundle._make_unique_names(["a", "b", "a"])
        assert result == ["a", "b", "a__dup2"]

    def test_triple_duplicates(self) -> None:
        result = r3_bundle._make_unique_names(["x", "x", "x"])
        assert result == ["x", "x__dup2", "x__dup3"]

    def test_empty_list(self) -> None:
        assert r3_bundle._make_unique_names([]) == []

    def test_custom_suffix(self) -> None:
        result = r3_bundle._make_unique_names(["a", "a"], suffix="_copy")
        assert result == ["a", "a_copy2"]


class TestDedupeRangesOnFeatureId:
    def _ranges(self, fids: list[str]) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "feature_id": fids,
                "seqnames": ["chr1"] * len(fids),
                "starts": list(range(1, len(fids) + 1)),
                "ends": list(range(100, 100 + len(fids))),
                "strand": ["+"] * len(fids),
            }
        )

    def test_missing_feature_id_raises(self) -> None:
        ranges = pd.DataFrame({"seqnames": ["chr1"]})
        with pytest.raises(ValueError, match="missing required column"):
            r3_bundle._dedupe_ranges_on_feature_id(ranges)

    def test_no_duplicates_returns_unchanged(self) -> None:
        ranges = self._ranges(["A", "B"])
        result = r3_bundle._dedupe_ranges_on_feature_id(ranges)
        assert len(result) == 2

    def test_missing_coord_columns_raises(self) -> None:
        ranges = pd.DataFrame(
            {"feature_id": ["A", "A"], "seqnames": ["chr1", "chr2"]}
        )
        with pytest.raises(ValueError, match="missing one or more"):
            r3_bundle._dedupe_ranges_on_feature_id(ranges)

    def test_consistent_duplicates_deduped_with_warning(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        ranges = pd.DataFrame(
            {
                "feature_id": ["A", "A"],
                "seqnames": ["chr1", "chr1"],
                "starts": [1, 1],
                "ends": [100, 100],
                "strand": ["+", "+"],
            }
        )
        with caplog.at_level(logging.WARNING):
            result = r3_bundle._dedupe_ranges_on_feature_id(ranges)
        assert len(result) == 1
        assert "duplicate feature_id" in caplog.text

    def test_inconsistent_duplicates_raises(self) -> None:
        ranges = pd.DataFrame(
            {
                "feature_id": ["A", "A"],
                "seqnames": ["chr1", "chr2"],
                "starts": [1, 999],
                "ends": [100, 1100],
                "strand": ["+", "-"],
            }
        )
        with pytest.raises(ValueError, match="different coordinates"):
            r3_bundle._dedupe_ranges_on_feature_id(ranges)


class TestR3ResourceBundleBasic:
    def test_default_empty_bundle(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        assert bundle.resources == []
        assert bundle.organism is None
        assert bundle.data_source is None
        assert bundle.project is None

    def test_add_resource(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        res = _mock_resource()
        bundle.add(res)
        assert len(bundle.resources) == 1

    def test_extend_resources(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        first_res = _mock_resource()
        second_res = _mock_resource()
        bundle.extend([first_res, second_res])
        assert len(bundle.resources) == 2

    def test_extend_with_generator(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        bundle.extend((_mock_resource() for _ in range(3)))
        assert len(bundle.resources) == 3


class TestR3ResourceBundleDiscover:
    def _fake_search(self, *args: Any, **kwargs: Any) -> list[mock.MagicMock]:
        desc = mock.MagicMock()
        desc.resource_type = "count_files_gene_or_exon"
        desc.url_path.return_value = f"{kwargs.get('project', 'P')}/counts.gz"
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.url = f"http://example.com/{kwargs.get('project', 'P')}/counts.gz"
        res.description = desc
        return [res]

    def test_empty_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="must not be empty"):
            r3_bundle.R3ResourceBundle.discover(
                organism=[], data_source="sra", project="P1"
            )

    def test_empty_data_source_raises(self) -> None:
        with pytest.raises(ValueError, match="must not be empty"):
            r3_bundle.R3ResourceBundle.discover(
                organism="human", data_source=[], project="P1"
            )

    def test_empty_project_raises(self) -> None:
        with pytest.raises(ValueError, match="must not be empty"):
            r3_bundle.R3ResourceBundle.discover(
                organism="human", data_source="sra", project=[]
            )

    def test_single_project_sets_identity(self) -> None:
        with mock.patch.object(
            search, "search_project_all", side_effect=self._fake_search
        ):
            bundle = r3_bundle.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project="SRP001",
            )
        assert bundle.organism == "human"
        assert bundle.data_source == "sra"
        assert bundle.project == "SRP001"
        assert len(bundle.resources) >= 1

    def test_multi_project_clears_identity(self) -> None:
        with mock.patch.object(
            search, "search_project_all", side_effect=self._fake_search
        ):
            bundle = r3_bundle.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project=["SRP001", "SRP002"],
            )
        assert bundle.organism is None
        assert bundle.data_source is None
        assert bundle.project is None

    def test_annotation_iterator_applies_to_every_project(self) -> None:
        projects = ["SRP014565", "DRP004088"]
        bundle = r3_bundle.R3ResourceBundle.discover(
            organism="human",
            data_source="sra",
            project=projects,
            genomic_units=("gene",),
            annotations=iter(["gencode_v26", "G029"]),
            junction_exts=(),
            include_metadata=False,
        )
        assert [
            (res.description.project, res.description.annotation_extension)
            for res in bundle.only_counts().resources
        ] == [
            (project, code) for project in projects for code in ("G026", "G029")
        ]
        assert bundle.project is None

    def test_deduplicate_removes_duplicate_urls(self) -> None:
        def same_url_search(*args: Any, **kwargs: Any) -> list[mock.MagicMock]:
            desc = mock.MagicMock()
            desc.resource_type = "count_files_gene_or_exon"
            desc.url_path.return_value = "same/path.gz"
            res = mock.MagicMock(spec=r3_resource.R3Resource)
            res.url = "http://example.com/same/path.gz"
            res.description = desc
            return [res]

        with mock.patch.object(
            search, "search_project_all", side_effect=same_url_search
        ):
            bundle = r3_bundle.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project=["SRP001", "SRP002"],
                deduplicate=True,
            )
        assert len(bundle.resources) == 1

    def test_no_resources_discovered_empty_bundle(self) -> None:
        with mock.patch.object(search, "search_project_all", return_value=[]):
            bundle = r3_bundle.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project="SRP999",
            )
        assert len(bundle.resources) == 0


class TestR3ResourceBundleLoad:
    def test_loads_all_resources(self) -> None:
        first_res = _mock_resource()
        second_res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.load()
        first_res.load.assert_called_once()
        second_res.load.assert_called_once()

    def test_returns_self_for_chaining(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        result = bundle.load()
        assert result is bundle

    @pytest.mark.parametrize(
        "failure",
        [errors.DownloadError, errors.LoadError, OSError, RuntimeError],
    )
    def test_strict_raises_on_first_error(
        self, failure: type[Exception]
    ) -> None:
        res = _mock_resource()
        cause = failure("fail")
        res.load.side_effect = cause
        other = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res, other])
        with pytest.raises(failure) as raised:
            bundle.load(strict=True)
        assert raised.value is cause
        other.load.assert_not_called()

    def test_non_strict_skips_errors(self) -> None:
        first_res = _mock_resource()
        first_res.load.side_effect = errors.LoadError("fail")
        second_res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.load(strict=False)
        second_res.load.assert_called_once()

    @pytest.mark.parametrize(
        "failure", [errors.CacheError, errors.ConfigurationError, RuntimeError]
    )
    def test_best_effort_load_propagates_unrelated_errors(self, failure):
        res = _mock_resource()
        res.load.side_effect = failure("unexpected")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(failure, match="unexpected"):
            bundle.load(strict=False)
        with pytest.raises(failure, match="unexpected"):
            list(bundle.iter_loaded(autoload=True))

    def test_force_flag_passed_through(self) -> None:
        res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.load(force=True)
        res.load.assert_called_once_with(force=True)


class TestR3ResourceBundleIterLoaded:
    def test_yields_only_loaded_resources(self) -> None:
        counts = _gene_counts()
        loaded = _mock_resource(loaded_data=counts)
        unloaded = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[loaded, unloaded])
        results = list(bundle.iter_loaded())
        assert len(results) == 1
        assert results[0][0] is loaded

    def test_autoload_triggers_load(self) -> None:
        counts = _gene_counts()
        res = _mock_resource()
        res.is_loaded.return_value = False
        res.load.side_effect = lambda: setattr(res, "_auto_loaded", True)

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        res.get_loaded.return_value = counts
        res.is_loaded.side_effect = [False, True]
        results = list(bundle.iter_loaded(autoload=True))
        res.load.assert_called_once()

    def test_autoload_skips_on_exception(self) -> None:
        res = _mock_resource()
        res.is_loaded.return_value = False
        res.load.side_effect = errors.DownloadError("fail")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_loaded(autoload=True))
        assert results == []

    def test_resource_type_filter(self) -> None:
        counts = _gene_counts()
        gene_res = _mock_resource(
            "count_files_gene_or_exon", loaded_data=counts
        )
        metadata_res = _mock_resource(
            "metadata_files", loaded_data=pd.DataFrame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        results = list(
            bundle.iter_loaded(resource_type="count_files_gene_or_exon")
        )
        assert all(
            res.description.resource_type == "count_files_gene_or_exon"
            for res, _ in results
        )

    def test_skips_none_loaded_data(self) -> None:
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "count_files_gene_or_exon"
        res.description = desc
        res.is_loaded.return_value = True
        res.get_loaded.return_value = None
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_loaded())
        assert results == []

    def test_get_loaded_returns_list(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(loaded_data=counts)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        items = bundle.get_loaded()
        assert len(items) == 1
        assert items[0] is counts


class TestR3ResourceBundleIterBigwig:
    def test_yields_bigwig_resources(self) -> None:

        reader = mock.MagicMock(spec=_bigwig.BigWigFile)
        res = _mock_resource("bigwig_files", loaded_data=reader)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_bigwig(autoload=False))
        assert len(results) == 1
        assert results[0][1] is reader

    def test_skips_non_bigwig_objects(self) -> None:
        # Loaded data is a DataFrame, not a BigWigFile
        res = _mock_resource("bigwig_files", loaded_data=_gene_counts())
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_bigwig(autoload=False))
        assert results == []


class TestR3ResourceBundleFilter:
    def test_filter_by_resource_type_string(self) -> None:
        gene_res = _mock_resource("count_files_gene_or_exon")
        metadata_res = _mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        filtered = bundle.filter(resource_type="count_files_gene_or_exon")
        assert len(filtered.resources) == 1

    def test_filter_by_resource_type_tuple(self) -> None:
        gene_res = _mock_resource("count_files_gene_or_exon")
        junction_res = _mock_resource("count_files_junctions")
        metadata_res = _mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(
            resources=[gene_res, junction_res, metadata_res]
        )
        filtered = bundle.filter(
            resource_type=("count_files_gene_or_exon", "count_files_junctions")
        )
        assert len(filtered.resources) == 2

    def test_filter_iterator_applies_to_every_resource(self) -> None:
        first = _mock_resource(project="P1")
        second = _mock_resource(project="P2")
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_mock_resource(project="P0"), first, second]
        )
        filtered = bundle.filter(
            project=iter(["P1", "P2"]), resource_type=lambda t: "count" in t
        )
        assert filtered.resources == [first, second]

    def test_filter_invert(self) -> None:
        gene_res = _mock_resource("count_files_gene_or_exon")
        metadata_res = _mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        filtered = bundle.filter(resource_type="metadata_files", invert=True)
        assert len(filtered.resources) == 1
        assert (
            filtered.resources[0].description.resource_type
            == "count_files_gene_or_exon"
        )

    def test_filter_by_predicate(self) -> None:
        first_res = _mock_resource("count_files_gene_or_exon")
        first_res.url = "http://example.com/gene.gz"
        second_res = _mock_resource("count_files_gene_or_exon")
        second_res.url = "http://example.com/other.gz"
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        filtered = bundle.filter(
            predicate=lambda res: "gene" in (res.url or "")
        )
        assert len(filtered.resources) == 1

    def test_predicate_exception_treated_as_false(self) -> None:
        res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        filtered = bundle.filter(predicate=lambda res: 1 / 0)  # type: ignore[arg-type]
        assert len(filtered.resources) == 0

    def test_preserves_bundle_identity(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_mock_resource()],
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        filtered = bundle.filter(resource_type="count_files_gene_or_exon")
        assert filtered.organism == "human"
        assert filtered.data_source == "sra"
        assert filtered.project == "SRP001"

    def test_no_criteria_returns_all(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_mock_resource(), _mock_resource()]
        )
        assert len(bundle.filter().resources) == 2


class TestR3ResourceBundleConvenienceFilters:
    def _bundle_with_types(self, *types: str) -> r3_bundle.R3ResourceBundle:
        return r3_bundle.R3ResourceBundle(
            resources=[_mock_resource(t) for t in types]
        )

    def test_only_counts(self) -> None:
        bundle = self._bundle_with_types(
            "count_files_gene_or_exon",
            "count_files_junctions",
            "metadata_files",
        )
        result = bundle.only_counts()
        assert len(result.resources) == 2

    def test_only_metadata(self) -> None:
        bundle = self._bundle_with_types(
            "count_files_gene_or_exon", "metadata_files"
        )
        result = bundle.only_metadata()
        assert len(result.resources) == 1

    def test_exclude_metadata(self) -> None:
        bundle = self._bundle_with_types(
            "count_files_gene_or_exon", "metadata_files"
        )
        result = bundle.exclude_metadata()
        assert len(result.resources) == 1
        assert result.resources[0].description.resource_type != "metadata_files"

    def test_where_delegates_to_filter(self) -> None:
        res = _mock_resource()
        res.url = "http://example.com/target.gz"
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle.where(lambda res: "target" in (res.url or ""))
        assert len(result.resources) == 1

    def test_counts_alias(self) -> None:
        bundle = self._bundle_with_types("count_files_gene_or_exon")
        assert len(bundle.counts().resources) == 1

    def test_metadata_alias(self) -> None:
        bundle = self._bundle_with_types("metadata_files")
        assert len(bundle.metadata().resources) == 1

    def test_bigwigs(self) -> None:
        bundle = self._bundle_with_types(
            "bigwig_files", "count_files_gene_or_exon"
        )
        assert len(bundle.bigwigs().resources) == 1


class TestResolveProjectIdentity:
    def test_uses_stored_identity(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            organism="human", data_source="sra", project="SRP001"
        )
        org, src, proj = bundle._resolve_project_identity(None, None, None)
        assert org == "human"
        assert src == "sra"
        assert proj == "SRP001"

    def test_explicit_overrides_stored(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            organism="human", data_source="sra", project="SRP001"
        )
        org, src, proj = bundle._resolve_project_identity(
            "human", "sra", "SRP001"
        )
        assert proj == "SRP001"

    def test_missing_organism_raises(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(data_source="sra", project="SRP001")
        with pytest.raises(ValueError, match="incomplete"):
            bundle._resolve_project_identity(None, None, None)

    def test_missing_data_source_raises(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(organism="human", project="SRP001")
        with pytest.raises(ValueError, match="incomplete"):
            bundle._resolve_project_identity(None, None, None)

    def test_missing_project_raises(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(organism="human", data_source="sra")
        with pytest.raises(ValueError, match="incomplete"):
            bundle._resolve_project_identity(None, None, None)

    @pytest.mark.parametrize(
        "organism, data_source, project",
        [
            pytest.param("mouse", None, None, id="organism"),
            pytest.param(None, "gtex", None, id="data-source"),
            pytest.param(None, None, "SRP999", id="project"),
        ],
    )
    def test_conflicting_identity_raises(
        self, organism, data_source, project
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            organism="human", data_source="sra", project="SRP001"
        )
        with pytest.raises(ValueError, match="does not match"):
            bundle._resolve_project_identity(organism, data_source, project)


class TestR3ResourceBundleSamples:
    def test_project_discovery_keeps_config_for_sample_lookup(
        self, cfg, mirror_url, monkeypatch
    ):
        cfg = dataclasses.replace(cfg, base_url=mirror_url)
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "invalid")
        bundle = r3_bundle.R3ResourceBundle.discover(
            organism="human",
            data_source="sra",
            project="SRP009615",
            include_bigwig=True,
            config=cfg,
        )
        assert all(res.config is cfg for res in bundle.resources)
        assert "SRR387777" in bundle.samples()

    def test_calls_samples_for_project(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            organism="human", data_source="sra", project="SRP001"
        )
        with mock.patch.object(
            search,
            "samples_for_project",
            return_value=["SRR001", "SRR002"],
        ) as samples_for_project:
            result = bundle.samples()
        samples_for_project.assert_called_once_with(
            organism="human", data_source="sra", project="SRP001", config=None
        )
        assert result == ["SRR001", "SRR002"]

    def test_raises_when_identity_missing(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError):
            bundle.samples()


class TestExperimentDependencies:
    @pytest.mark.parametrize(
        "ranged, missing",
        [
            (False, "BiocFrame"),
            (False, "SummarizedExperiment"),
            (True, "GenomicRanges"),
            (True, "RangedSummarizedExperiment"),
        ],
    )
    def test_missing_class_fails_before_loading_counts(self, ranged, missing):
        counts = _mock_resource(genomic_unit="gene")
        bundle = r3_bundle.R3ResourceBundle(resources=[counts])
        build = (
            bundle.to_ranged_summarized_experiment
            if ranged
            else bundle.to_summarized_experiment
        )
        module = mock.MagicMock()
        delattr(module, missing)
        with (
            mock.patch.object(
                _optional, "import_optional_module", return_value=module
            ),
            pytest.raises(ImportError, match=missing),
        ):
            build(genomic_unit="gene")
        counts.load.assert_not_called()

    @pytest.mark.parametrize(
        "join_policy, message",
        [("inner", "No count-file resources"), ("left", "join_policy")],
    )
    def test_invalid_selection_precedes_dependency_check(
        self, join_policy, message
    ):
        with (
            mock.patch.object(_optional, "ensure_biocpy_support") as check,
            pytest.raises(ValueError, match=message),
        ):
            r3_bundle.R3ResourceBundle().to_summarized_experiment(
                genomic_unit="gene", join_policy=join_policy
            )
        check.assert_not_called()

    @pytest.mark.parametrize("fallback", [False, True])
    def test_plain_experiment_needs_no_range_classes(self, fallback):
        counts = _mock_resource(genomic_unit="gene", loaded_data=_gene_counts())
        bundle = r3_bundle.R3ResourceBundle(resources=[counts])
        with (
            mock.patch.object(_optional, "get_biocframe_class"),
            mock.patch.object(
                _optional, "get_summarizedexperiment_class"
            ) as get_se,
            mock.patch.object(
                _optional, "get_genomicranges_class"
            ) as get_ranges,
            mock.patch.object(
                _optional, "get_ranged_summarizedexperiment_class"
            ) as get_rse,
        ):
            if fallback:
                result = bundle.to_ranged_summarized_experiment(
                    genomic_unit="gene",
                    autoload=False,
                    allow_fallback_to_se=True,
                )
            else:
                result = bundle.to_summarized_experiment(genomic_unit="gene")
        assert result is get_se.return_value.return_value
        get_ranges.assert_not_called()
        get_rse.assert_not_called()


class TestR3ResourceBundleStackCountMatrices:
    @pytest.mark.parametrize(
        "failure", [errors.DownloadError, errors.LoadError]
    )
    def test_failed_autoload_never_returns_partial_counts(self, failure):
        loaded = _mock_resource(genomic_unit="gene", loaded_data=_gene_counts())
        missing = _mock_resource(genomic_unit="gene")
        missing.load.side_effect = failure("second project failed")
        metadata = _mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(
            resources=[loaded, metadata, missing]
        )

        with pytest.raises(failure, match="second project failed"):
            bundle.stack_count_matrices()
        metadata.load.assert_not_called()
        pd.testing.assert_frame_equal(
            bundle.stack_count_matrices(autoload=False), loaded.get_loaded()
        )

    @pytest.mark.parametrize(
        "failure", [errors.DownloadError, errors.LoadError]
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_builders_preserve_count_failures(self, failure):
        counts = _mock_resource(genomic_unit="gene")
        counts.load.side_effect = failure("bad counts")
        bundle = r3_bundle.R3ResourceBundle(resources=[counts])
        with pytest.raises(failure, match="bad counts"):
            bundle.to_summarized_experiment(genomic_unit="gene")
        with pytest.raises(failure, match="bad counts"):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", allow_fallback_to_se=True
            )

    def test_raises_no_count_resources(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_mock_resource("metadata_files")]
        )
        with pytest.raises(ValueError, match="No count-file resources"):
            bundle.stack_count_matrices()

    def test_raises_mixed_families_compat_family(self) -> None:
        gene_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
        )
        junction_res = _mock_resource(
            "count_files_junctions",
            loaded_data=_gene_counts(),
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, junction_res])
        with pytest.raises(
            errors.CompatibilityError, match="Incompatible count families"
        ):
            bundle.stack_count_matrices(compat="family")

    def test_raises_mixed_features_compat_feature(self) -> None:
        gene_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
        )
        exon_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit="exon",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, exon_res])
        with pytest.raises(
            errors.CompatibilityError, match="Feature-level incompatibility"
        ):
            bundle.stack_count_matrices(compat="feature")

    def test_raises_unknown_compat(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Unknown compat mode"):
            bundle.stack_count_matrices(compat="invalid")  # type: ignore[arg-type]

    def test_raises_no_loaded_frames(self) -> None:
        res = _mock_resource("count_files_gene_or_exon", genomic_unit="gene")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="No loaded count matrices"):
            bundle.stack_count_matrices(autoload=False)

    def test_raises_non_dataframe_loaded(self) -> None:
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "count_files_gene_or_exon"
        desc.url_path.return_value = "x.gz"
        desc.genomic_unit = "gene"
        res.description = desc
        res.url = "http://example.com/x.gz"
        res.is_loaded.return_value = True
        res.get_loaded.return_value = "not-a-dataframe"
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(TypeError, match="not a pandas.DataFrame"):
            bundle.stack_count_matrices(autoload=False)

    def test_stacks_single_resource(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle.stack_count_matrices(autoload=False)
        assert isinstance(result, pd.DataFrame)
        assert result.shape == counts.shape

    def test_stacks_two_gene_resources(self) -> None:
        first_counts = _gene_counts(samples=["SRR001", "SRR002"])
        second_counts = _gene_counts(samples=["SRR003", "SRR004"])
        first_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=first_counts,
            genomic_unit="gene",
        )
        second_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=second_counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        result = bundle.stack_count_matrices(autoload=False, axis=1)
        assert result.shape[1] == 4


class TestR3ResourceBundleStackCountsFor:
    @pytest.mark.parametrize("genomic_unit", ["gene", "exon"])
    def test_stacks_gene_or_exon_resources(self, genomic_unit: str) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit=genomic_unit,
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._stack_counts_for(
            genomic_unit=genomic_unit, autoload=False
        )
        assert isinstance(result, pd.DataFrame)

    def test_stacks_junction_resources(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._stack_counts_for(
            genomic_unit="junction", autoload=False
        )
        assert isinstance(result, pd.DataFrame)

    def test_raises_with_load_errors_gene(self) -> None:
        res = _mock_resource("count_files_gene_or_exon", genomic_unit="gene")
        res.load.side_effect = RuntimeError("load failed")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(RuntimeError, match="load failed"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=True)

    def test_raises_with_load_errors_junction(self) -> None:
        res = _mock_resource(
            "count_files_junctions",
            junction_type="ALL",
            junction_extension="MM",
        )
        res.load.side_effect = RuntimeError("load failed")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(RuntimeError, match="load failed"):
            bundle._stack_counts_for(genomic_unit="junction", autoload=True)


class TestNormalizeSampleMetadata:
    def test_no_metadata_returns_external_id_only(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        result = bundle._normalize_sample_metadata(
            sample_ids=["SRR001", "SRR002"]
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
        res = _mock_resource(
            "metadata_files", loaded_data=metadata, table_name="recount_qc"
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._normalize_sample_metadata(
            sample_ids=["SRR001", "SRR002"]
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
        res = _mock_resource(
            "metadata_files", loaded_data=metadata, table_name="recount_qc"
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._normalize_sample_metadata(
            sample_ids=["1", "SRR002"], metadata_join="outer"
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
        res = _mock_resource(
            "metadata_files", loaded_data=metadata, table_name="qc_table"
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._normalize_sample_metadata(sample_ids=["SRR001"])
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
        return _mock_resource(
            "metadata_files", loaded_data=frame, table_name=table_name
        )

    def test_inner_join_matching_nothing_raises(self) -> None:
        """An inner join that matches no sample must not be silent.

        The count samples would otherwise all be dropped and the caller
        handed an experiment with no columns at all.
        """
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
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
        )
        with pytest.raises(
            ValueError, match="No count sample matched the merged sample"
        ):
            bundle._normalize_sample_metadata(sample_ids=["SRR001", "SRR002"])

    def test_outer_join_matching_nothing_keeps_count_samples(self) -> None:
        """The error message's suggested remedy actually works."""
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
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
        )
        result = bundle._normalize_sample_metadata(
            sample_ids=["SRR001", "SRR002"], metadata_join="outer"
        )
        assert list(result["external_id"]) == ["SRR001", "SRR002"]

    def test_no_sample_ids_does_not_raise(self) -> None:
        """The guard is about lost samples, not about an empty request."""
        bundle = r3_bundle.R3ResourceBundle()
        result = bundle._normalize_sample_metadata(sample_ids=[])
        assert len(result) == 0


@pytest.mark.requires_biocpy
class TestToSummarizedExperiment:
    def _bundle_with_gene_counts(
        self,
        counts: pd.DataFrame | None = None,
        annotation_extension: str = "G026",
    ) -> r3_bundle.R3ResourceBundle:
        if counts is None:
            counts = _gene_counts()
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension=annotation_extension,
        )
        return r3_bundle.R3ResourceBundle(resources=[res])

    def test_basic_construction(self) -> None:
        bundle = self._bundle_with_gene_counts()
        se = bundle.to_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        assert se is not None

    def test_with_annotation_extension_filter(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        se = bundle.to_summarized_experiment(
            genomic_unit="gene",
            annotation_extension="G026",
            autoload=False,
        )
        assert se is not None

    def test_duplicate_feature_ids_made_unique(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        counts = pd.DataFrame(
            [[1.0, 2.0], [3.0, 4.0]],
            index=["ENSG0001", "ENSG0001"],
            columns=["SRR001", "SRR002"],
        )
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.WARNING):
            se = bundle.to_summarized_experiment(
                genomic_unit="gene", autoload=False
            )
        assert se is not None
        assert "duplicate feature IDs" in caplog.text

    def test_sample_alignment_losing_every_sample_raises(self) -> None:
        """No code path may hand back an experiment with zero samples.

        `_normalize_sample_metadata` already refuses an inner join that
        matches nothing, so this backstop in `_prepare_experiment` is
        reached by forcing that method to return empty alignment.
        """
        bundle = self._bundle_with_gene_counts()
        empty = pd.DataFrame({"external_id": pd.array([], dtype="string")})
        empty.attrs["recount3_metadata_provenance"] = {}
        with mock.patch.object(
            r3_bundle.R3ResourceBundle,
            "_normalize_sample_metadata",
            return_value=empty,
        ):
            with pytest.raises(
                ValueError, match="Sample alignment produced no samples"
            ):
                bundle.to_summarized_experiment(
                    genomic_unit="gene", autoload=False
                )


class TestToRangedSummarizedExperiment:
    @pytest.fixture()
    def _synthetic_gtf_gz(self, tmp_path: pathlib.Path) -> pathlib.Path:
        """Write a minimal 3-gene GTF.gz and return its path."""
        gz_path = tmp_path / "genes.gtf.gz"
        content = (
            'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG001.1"\n'
            'chr1\tref\tgene\t200\t300\t.\t-\t.\tgene_id "ENSG002.1"\n'
            'chr2\tref\tgene\t500\t600\t.\t+\t.\tgene_id "ENSG003.1"\n'
        )
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)
        return gz_path

    def _bundle_with_gene_gtf(
        self, gtf_path: pathlib.Path
    ) -> r3_bundle.R3ResourceBundle:
        """Bundle with one gene count resource + GTF annotation."""
        feature_ids = ["ENSG001.1", "ENSG002.1", "ENSG003.1"]
        counts = pd.DataFrame(
            np.ones((3, 2), dtype=float),
            index=feature_ids,
            columns=["SRR001", "SRR002"],
        )
        count_res = mock.MagicMock(spec=r3_resource.R3Resource)
        count_desc = mock.MagicMock()
        count_desc.resource_type = "count_files_gene_or_exon"
        count_desc.url_path.return_value = "human/gene.gz"
        count_desc.genomic_unit = "gene"
        count_desc.annotation_extension = "G026"
        count_res.description = count_desc
        count_res.url = "http://example.com/gene.gz"
        count_res.is_loaded.return_value = True
        count_res.get_loaded.return_value = counts

        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = (
            "human/annotations/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_desc.annotation_extension = "G026"
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = (
            "http://example.com/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_res.ensure_cached.return_value = gtf_path

        return r3_bundle.R3ResourceBundle(resources=[count_res, annotation_res])

    @pytest.mark.requires_biocpy
    def test_gene_with_gtf_annotation(
        self, _synthetic_gtf_gz: pathlib.Path
    ) -> None:
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        ranges = rse.get_row_ranges().to_pandas()
        assert ranges.index.tolist() == ["ENSG001.1", "ENSG002.1", "ENSG003.1"]
        assert ranges["starts"].tolist() == [1, 200, 500]
        assert ranges["gene_id"].tolist() == ranges.index.tolist()

    @pytest.mark.requires_biocpy
    def test_gene_with_unstranded_gtf_annotation(
        self, _synthetic_gtf_gz: pathlib.Path
    ) -> None:
        with gzip.open(_synthetic_gtf_gz, "rt", encoding="utf-8") as handle:
            content = handle.read()
        content = content.replace("\t+\t", "\t.\t").replace("\t-\t", "\t.\t")
        with gzip.open(_synthetic_gtf_gz, "wt", encoding="utf-8") as handle:
            handle.write(content)
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        assert rse.shape == (3, 2)
        assert list(rse.row_ranges.strand) == [0, 0, 0]

    @pytest.mark.requires_biocpy
    def test_fallback_to_se_when_no_ranges(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene",
            autoload=False,
            allow_fallback_to_se=True,
        )
        assert result is not None

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_raises_when_no_ranges_and_no_fallback(self) -> None:
        counts = _gene_counts()
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(
            errors.MissingRangesError, match="Could not derive genomic ranges"
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene",
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_mismatched_annotation_preserves_coverage_error(
        self, _synthetic_gtf_gz
    ):
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        bundle.only_counts().resources[0].get_loaded().index = ["A", "B", "C"]
        with pytest.raises(
            errors.RangesCoverageError, match="does not cover"
        ) as raised:
            bundle.to_ranged_summarized_experiment(genomic_unit="gene")
        assert isinstance(raised.value.__cause__, errors.RangesCoverageError)

    @pytest.mark.parametrize("content", [b"", b"not a GTF", b"one\ttwo\tthree"])
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_malformed_gtf_is_a_parse_failure(self, _synthetic_gtf_gz, content):
        with gzip.open(_synthetic_gtf_gz, "wb") as handle:
            handle.write(content)
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        with pytest.raises(
            errors.RangesParseError, match="could not be parsed"
        ):
            bundle.to_ranged_summarized_experiment(genomic_unit="gene")

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_truncated_gtf_is_a_parse_failure(self, _synthetic_gtf_gz):
        _synthetic_gtf_gz.write_bytes(_synthetic_gtf_gz.read_bytes()[:-6])
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        with pytest.raises(
            errors.RangesParseError, match="could not be parsed"
        ) as raised:
            bundle.to_ranged_summarized_experiment(genomic_unit="gene")
        assert isinstance(raised.value.__cause__, EOFError)

    @pytest.mark.parametrize(
        "failure", [errors.DownloadError, FileNotFoundError, PermissionError]
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_annotation_retrieval_error(self, _synthetic_gtf_gz, failure):
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        cause = failure("unavailable")
        bundle.resources[1].ensure_cached.side_effect = cause
        with pytest.raises(
            errors.RangesRetrievalError, match="could not be retrieved"
        ) as raised:
            bundle.to_ranged_summarized_experiment(genomic_unit="gene")
        assert raised.value.__cause__ is cause

    @pytest.mark.parametrize("fallback", [False, True])
    @pytest.mark.parametrize(
        "failure",
        [
            ValueError,
            OSError,
            errors.LoadError,
            errors.DownloadError,
            errors.RangesError,
        ],
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_constructor_errors_propagate(
        self, _synthetic_gtf_gz, fallback, failure
    ):
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        cause = failure("constructor")
        with (
            mock.patch.object(
                r3_bundle,
                "_construct_ranged_summarized_experiment",
                side_effect=cause,
            ),
            mock.patch.object(
                r3_bundle, "_construct_summarized_experiment"
            ) as plain,
            pytest.raises(failure) as raised,
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", allow_fallback_to_se=fallback
            )
        assert raised.value is cause
        plain.assert_not_called()

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_gtf_metadata_join_failure_propagates(self, _synthetic_gtf_gz):
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        cause = ValueError("metadata join failed")
        with (
            mock.patch.object(pd.DataFrame, "join", side_effect=cause),
            pytest.raises(ValueError) as raised,
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", allow_fallback_to_se=True
            )
        assert raised.value is cause

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_row_metadata_conflict_does_not_trigger_fallback(self):
        mm_res, rr_res = _junction_resources(
            project="SRP001",
            samples=["S1"],
            rr_frame=_rr_frame().assign(mm_row=0),
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        with pytest.raises(ValueError, match="mm_row"):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction", allow_fallback_to_se=True
            )

    @pytest.mark.parametrize(
        "field,value", [(3, "0"), (3, "1.5"), (5, "bad"), (6, "?")]
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_invalid_gtf_values_are_parse_errors(
        self, _synthetic_gtf_gz, field, value
    ):
        with gzip.open(_synthetic_gtf_gz, "rt", encoding="utf-8") as handle:
            fields = handle.readline().split("\t")
        fields[field] = value
        with gzip.open(_synthetic_gtf_gz, "wt", encoding="utf-8") as handle:
            handle.write("\t".join(fields))
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        with pytest.raises(errors.RangesParseError) as raised:
            bundle.to_ranged_summarized_experiment(genomic_unit="gene")
        assert isinstance(raised.value.__cause__, ValueError)

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_configuration_failure_does_not_trigger_fallback(
        self, _synthetic_gtf_gz
    ):
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        bundle.resources[1].ensure_cached.side_effect = (
            errors.ConfigurationError("bad config")
        )
        with pytest.raises(errors.ConfigurationError, match="bad config"):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", allow_fallback_to_se=True
            )

    @pytest.mark.requires_biocpy
    def test_truncated_gtf_allows_fallback(self, _synthetic_gtf_gz):
        _synthetic_gtf_gz.write_bytes(_synthetic_gtf_gz.read_bytes()[:-6])
        bundle = self._bundle_with_gene_gtf(_synthetic_gtf_gz)
        result = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", allow_fallback_to_se=True
        )
        assert result.shape == (3, 2)
        assert result.get_metadata()["ranges_error"]

    @pytest.mark.requires_biocpy
    def test_junction_with_rr_coordinates(self, tmp_path: pathlib.Path) -> None:
        rr_content = (
            "seqnames\tstarts\tends\tstrand\tjunction_id\n"
            "chr1\t1\t100\t+\tJX001\n"
            "chr1\t200\t300\t+\tJX002\n"
        )
        rr_gz = tmp_path / "jxn.RR.gz"
        with gzip.open(rr_gz, "wt") as handle:
            handle.write(rr_content)

        counts = pd.DataFrame(
            np.ones((2, 2), dtype=float),
            index=["0", "1"],
            columns=["SRR001", "SRR002"],
        )

        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.is_loaded.return_value = True
        coordinates = pd.read_csv(io.StringIO(rr_content), sep="\t")
        rr_res.load.return_value = coordinates
        rr_res.get_loaded.return_value = coordinates
        rr_res._cached_path.return_value = rr_gz

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=False,
        )
        assert rse is not None

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_missing_rr_columns_raise_coverage_error(self) -> None:
        invalid_coordinates = pd.DataFrame({"col_a": [1, 2]})

        counts = _gene_counts()
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.is_loaded.return_value = True
        rr_res.load.return_value = invalid_coordinates
        rr_res.get_loaded.return_value = invalid_coordinates

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        with pytest.raises(
            errors.RangesCoverageError, match="Could not derive"
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction",
                prefer_rr_junction_coordinates=True,
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_junction_no_rr_resource_raises_when_no_fallback(self) -> None:
        counts = _gene_counts()
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res])
        with pytest.raises(errors.MissingRangesError, match="Could not derive"):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction",
                prefer_rr_junction_coordinates=True,
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.requires_biocpy
    def test_no_rr_fallback_to_se_allowed(self) -> None:
        counts = _gene_counts()
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res])
        result = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=False,
            allow_fallback_to_se=True,
        )
        assert result is not None

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_raises_with_last_ranges_error_chained(self) -> None:
        counts = _gene_counts(features=["NONEXISTENT_GENE_XYZ"])
        count_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = "ann/gene.gtf.gz"
        annotation_desc.annotation_extension = None
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = "http://example.com/gene.gtf.gz"
        annotation_res.ensure_cached.return_value = _helpers.GENE_GTF_GZ

        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )
        with pytest.raises(ValueError):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="gene",
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_rr_row_count_mismatch_raises_coverage_error(self) -> None:
        rr_content = (
            "seqnames\tstarts\tends\tstrand\tjunction_id\n"
            "chr1\t1\t100\t+\tJX001\n"
            "chr1\t200\t300\t+\tJX002\n"
            "chr1\t400\t500\t+\tJX003\n"
        )
        coordinates = pd.read_csv(io.StringIO(rr_content), sep="\t")
        counts = _gene_counts(features=["0", "1"], samples=["SRR001"])

        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.load.return_value = coordinates
        rr_res.get_loaded.return_value = coordinates
        rr_res.is_loaded.return_value = True

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        with pytest.raises(
            errors.RangesCoverageError, match="Could not derive"
        ):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction",
                prefer_rr_junction_coordinates=True,
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.requires_biocpy
    def test_rr_duplicate_row_names_made_unique(
        self, tmp_path: pathlib.Path
    ) -> None:
        rr_content = (
            "seqnames\tstarts\tends\tstrand\tjunction_id\n"
            "chr1\t1\t100\t+\tJX_DUP\n"
            "chr1\t200\t300\t+\tJX_DUP\n"
        )
        coordinates = pd.read_csv(io.StringIO(rr_content), sep="\t")
        counts = pd.DataFrame(
            np.ones((2, 1), dtype=float),
            index=["0", "1"],
            columns=["SRR001"],
        )
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.load.return_value = coordinates
        rr_res.get_loaded.return_value = coordinates
        rr_res.is_loaded.return_value = True

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=False,
        )
        assert rse is not None

    @pytest.mark.requires_biocpy
    def test_rr_without_strand_column_defaults_to_star(
        self, tmp_path: pathlib.Path
    ) -> None:
        rr_content = "seqnames\tstarts\tends\nchr1\t1\t100\nchr1\t200\t300\n"
        coordinates = pd.read_csv(io.StringIO(rr_content), sep="\t")
        counts = pd.DataFrame(
            np.ones((2, 1), dtype=float),
            index=["0", "1"],
            columns=["SRR001"],
        )
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.load.return_value = coordinates
        rr_res.get_loaded.return_value = coordinates
        rr_res.is_loaded.return_value = True

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=False,
        )
        assert rse is not None

    @pytest.mark.requires_biocpy
    def test_duplicate_feature_ids_in_counts(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        counts = pd.DataFrame(
            [[1.0], [2.0]],
            index=["GENE_DUP", "GENE_DUP"],
            columns=["SRR001"],
        )
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.WARNING):
            result = bundle.to_ranged_summarized_experiment(
                genomic_unit="gene",
                autoload=False,
                allow_fallback_to_se=True,
            )
        assert result is not None


class TestR3ResourceBundleDownload:
    def test_disabled_cache_preserves_existing_file(
        self, local_config: r3_config.Config, tmp_path: pathlib.Path
    ) -> None:
        cfg = dataclasses.replace(local_config, cache_disabled=True)
        resources = search.search_data_sources(organism="human", config=cfg)
        target = tmp_path / "homes_index"
        target.write_bytes(b"local copy")

        r3_bundle.R3ResourceBundle(resources=resources).download(dest=tmp_path)

        assert target.read_bytes() == b"local copy"

    def test_calls_download_on_each_resource(self) -> None:
        first_res = _mock_resource()
        second_res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.download(dest="/some/dir")
        first_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )
        second_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )

    def test_overwrite_flag_forwarded(self) -> None:
        res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.download(dest=".", overwrite=True)
        res.download.assert_called_once_with(
            path=".", cache_mode="enable", overwrite=True
        )

    def test_cache_mode_forwarded(self) -> None:
        res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.download(dest=".", cache="update")
        res.download.assert_called_once_with(
            path=".", cache_mode="update", overwrite=False
        )

    def test_pathlike_dest_forwarded(self) -> None:
        res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        dest = pathlib.Path("/some/dir")
        bundle.download(dest=dest)
        res.download.assert_called_once_with(
            path=dest, cache_mode="enable", overwrite=False
        )

    def test_pathlike_dest_forwarded_in_parallel(self) -> None:
        resources = [_mock_resource() for _ in range(3)]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        dest = pathlib.Path("/some/dir")
        bundle.download(dest=dest, max_workers=4)
        for res in resources:
            res.download.assert_called_once_with(
                path=dest, cache_mode="enable", overwrite=False
            )

    def test_empty_bundle_does_nothing(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        bundle.download()

    def test_parallel_calls_download_on_each_resource(self) -> None:
        resources = [_mock_resource() for _ in range(5)]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        bundle.download(dest="/some/dir", max_workers=4)
        for res in resources:
            res.download.assert_called_once_with(
                path="/some/dir", cache_mode="enable", overwrite=False
            )

    def test_max_workers_one_is_sequential(self) -> None:
        first_res = _mock_resource()
        second_res = _mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.download(dest="/some/dir", max_workers=1)
        first_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )
        second_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )

    def test_download_error_propagates(self) -> None:
        good = _mock_resource()
        bad = _mock_resource()
        bad.download.side_effect = RuntimeError("boom")
        bundle = r3_bundle.R3ResourceBundle(resources=[good, bad])
        with pytest.raises(RuntimeError, match="boom"):
            bundle.download(max_workers=4)

    def test_empty_bundle_parallel_noop(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        bundle.download(max_workers=4)

    @pytest.mark.parametrize("backend", ["filesystem", "pybiocfilecache"])
    def test_parallel_cached_transfers_overlap_and_fill_one_zip(
        self,
        local_config: r3_config.Config,
        tmp_path: pathlib.Path,
        backend: str,
    ) -> None:
        """Distinct cached transfers overlap and produce a complete ZIP.

        The barrier only trips once every transfer is in flight, so a bundle
        that serialized its downloads would hang instead of finishing. The
        archive is then written under a single writer lock, which the ZIP's
        own integrity check confirms.
        """
        if backend == "pybiocfilecache":
            pytest.importorskip("pybiocfilecache")
        local_config = dataclasses.replace(local_config, cache_backend=backend)
        barrier = threading.Barrier(4, timeout=5)
        resources = [
            r3_resource.R3Resource(
                _descriptions.R3ResourceDescription(
                    resource_type="count_files_gene_or_exon",
                    organism="human",
                    data_source="sra",
                    project=f"SRP00{index}",
                    genomic_unit="gene",
                    annotation_extension="G026",
                ),
                config=local_config,
            )
            for index in range(4)
        ]

        def transfer(url: str, path: pathlib.Path, **_: Any) -> None:
            barrier.wait()
            path.write_bytes(url.encode())

        zip_path = tmp_path / "bundle.zip"
        with mock.patch.object(_download, "download_to_file", transfer):
            r3_bundle.R3ResourceBundle(resources=resources).download(
                dest=str(zip_path), max_workers=4
            )

        with zipfile.ZipFile(zip_path) as archive:
            assert archive.testzip() is None
            assert set(archive.namelist()) == {res.arcname for res in resources}
            for res in resources:
                assert archive.read(res.arcname) == res.url.encode()


class TestModuleConstants:
    def test_gtf_attr_pair_re_matches(self) -> None:
        m = r3_bundle._GTF_ATTR_PAIR_RE.search('gene_id "ENSG001"')
        assert m is not None
        assert m.group(1) == "gene_id"
        assert m.group(2) == "ENSG001"

    def test_exon_id_re_matches(self) -> None:
        m = r3_bundle._EXON_ID_ATTR_RE.search('exon_id "E001"')
        assert m is not None
        assert m.group(1) == "E001"

    def test_recount_exon_id_re_matches(self) -> None:
        m = r3_bundle._RECOUNT_EXON_ID_ATTR_RE.search(
            'recount_exon_id "RCE001"'
        )
        assert m is not None
        assert m.group(1) == "RCE001"

    def test_metadata_merge_keys(self) -> None:
        assert "rail_id" in r3_bundle._METADATA_MERGE_KEYS
        assert "external_id" in r3_bundle._METADATA_MERGE_KEYS
        assert "study" in r3_bundle._METADATA_MERGE_KEYS


class TestParseGtfAttributesExtractedEmpty:
    def test_non_matching_attrs_returns_empty_frame(self) -> None:
        attrs = pd.Series(["."])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)

    def test_single_word_no_value_returns_empty(self) -> None:
        attrs = pd.Series(["justkey"])
        result = r3_bundle._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)


class TestRangesFromGtfAdditional:
    def test_exon_with_dot_attrs_uses_coord_fallback(self) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "exon",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": ".",
                }
            ]
        )
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        assert "chr1" in str(result["feature_id"].iloc[0])

    def test_gene_with_empty_attrs_uses_coord_fallback(self) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chrX",
                    "source": "ref",
                    "feature": "gene",
                    "start": 500,
                    "end": 600,
                    "score": ".",
                    "strand": "-",
                    "frame": ".",
                    "attributes": ".",
                }
            ]
        )
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert len(result) == 1

    def test_extra_attrs_joined_to_output(self) -> None:
        gtf = pd.DataFrame(
            [
                {
                    "seqname": "chr1",
                    "source": "ref",
                    "feature": "gene",
                    "start": 1,
                    "end": 100,
                    "score": ".",
                    "strand": "+",
                    "frame": ".",
                    "attributes": 'gene_id "G1"; gene_name "MYC"',
                }
            ]
        )
        result = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert "gene_name" in result.columns


class TestPeekGtfShortLines:

    def test_line_with_two_fields_skipped(self, tmp_path: pathlib.Path) -> None:
        gz_path = tmp_path / "short.gtf.gz"
        content = (
            "chr1\tref\n" 'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n'
        )
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = gz_path
        counts = r3_bundle._peek_gtf_feature_counts(res)
        assert counts.get("gene", 0) == 1
        assert counts.get("ref", 0) == 0


class TestSelectGtfResourceForUnitAdditional:

    def test_exon_unit_scoring(self, tmp_path: pathlib.Path) -> None:
        gz_path = tmp_path / "exons.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\texon\t1\t100\t.\t+\t.\texon_id "E1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = "ann/exon_sums.gtf.gz"
        desc.annotation_extension = "G026"
        desc.genomic_unit = "exon"
        res.description = desc
        res.url = "http://x/exon_sums.gtf.gz"
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="exon", annotation_extension=None
        )
        assert result is res

    def test_resource_url_without_gtf_still_selected(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = "ann/genes.gz"
        desc.annotation_extension = "G026"
        desc.genomic_unit = None
        res.description = desc
        res.url = "http://x/genes.gz"
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension=None
        )
        assert result is res

    def test_genomic_unit_matches_adds_score(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Cover 766->770 True branch (s += 200)."""
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = "ann/gene_sums.gtf.gz"
        desc.annotation_extension = "G026"
        desc.genomic_unit = "gene"  # matches genomic_unit
        res.description = desc
        res.url = "http://x/gene_sums.gtf.gz"
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="gene", annotation_extension=None
        )
        assert result is res


class TestDiscoverDeduplicate:
    """Cover line 1289->1297: deduplicate=False branch."""

    def test_deduplicate_false_skips_dedup_step(self) -> None:
        call_count = {"n": 0}

        def search_side_effect(
            *args: Any, **kwargs: Any
        ) -> list[mock.MagicMock]:
            call_count["n"] += 1
            desc = mock.MagicMock()
            desc.resource_type = "count_files_gene_or_exon"
            desc.url_path.return_value = f"proj/counts_{call_count['n']}.gz"
            res = mock.MagicMock(spec=r3_resource.R3Resource)
            res.url = f"http://example.com/proj/counts_{call_count['n']}.gz"
            res.description = desc
            return [res]

        with mock.patch.object(
            search, "search_project_all", side_effect=search_side_effect
        ):
            bundle = r3_bundle.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project="SRP001",
                deduplicate=False,
            )
        assert bundle.organism == "human"


class TestStackCountMatricesValueErrorContinue:
    """Cover lines 1786-1787: _count_compat_keys raises ValueError."""

    def test_compat_keys_value_error_skipped(self) -> None:
        counts = _gene_counts()
        good_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bad_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[good_res, bad_res])

        original = r3_bundle._count_compat_keys
        call_count = {"n": 0}

        def patched(res: Any) -> tuple[str, str]:
            call_count["n"] += 1
            if call_count["n"] == 2:
                raise ValueError("forced error")
            return original(res)

        with mock.patch.object(
            r3_bundle, "_count_compat_keys", side_effect=patched
        ):
            result = bundle.stack_count_matrices(autoload=False)
        assert isinstance(result, pd.DataFrame)


class TestStackCountMatricesSkipsNonCount:
    """Cover line 1824: continue when rtype not in wanted during iter_loaded."""

    def test_loaded_non_count_resource_skipped(self) -> None:
        gene_counts = _gene_counts()
        gene_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=gene_counts,
            genomic_unit="gene",
        )
        metadata_res = _mock_resource(
            "metadata_files", loaded_data=pd.DataFrame({"a": [1]})
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        result = bundle.stack_count_matrices(autoload=False)
        assert isinstance(result, pd.DataFrame)
        assert result.shape == gene_counts.shape


class TestStackCountsForRaise:
    """Cover lines 1902, 1930: re-raise when no load errors."""

    def test_gene_reraises_value_error_no_load_errors(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_junction_reraises_value_error_no_load_errors(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError):
            bundle._stack_counts_for(genomic_unit="junction", autoload=False)


class TestNormalizeSampleMetadataNonDataFrame:
    def test_non_dataframe_metadata_is_an_error(self) -> None:
        res = _mock_resource(
            "metadata_files", loaded_data="bad table", table_name="sra"
        )
        with pytest.raises(TypeError, match="not a DataFrame"):
            r3_bundle.R3ResourceBundle([res])._normalize_sample_metadata(
                sample_ids=["SRR001"]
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
        res = _mock_resource(
            "metadata_files", loaded_data=metadata, table_name="qc"
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._normalize_sample_metadata(
            sample_ids=["1", "2"], metadata_join="outer"
        )
        assert "external_id" in result.columns


class TestToRangedSEAutoload:
    @pytest.mark.requires_biocpy
    def test_autoload_true_reuses_cached_gtf(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes.gtf.gz"
        content = (
            'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG001"; gene_name "MYC"\n'
            'chr2\tref\tgene\t200\t300\t.\t-\t.\tgene_id "ENSG002"; gene_name "TP53"\n'
        )
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)

        counts = pd.DataFrame(
            np.ones((2, 1), dtype=float),
            index=["ENSG001", "ENSG002"],
            columns=["SRR001"],
        )
        count_res = mock.MagicMock(spec=r3_resource.R3Resource)
        count_desc = mock.MagicMock()
        count_desc.resource_type = "count_files_gene_or_exon"
        count_desc.url_path.return_value = "human/gene.gz"
        count_desc.genomic_unit = "gene"
        count_desc.annotation_extension = "G026"
        count_res.description = count_desc
        count_res.url = "http://example.com/gene.gz"
        count_res.is_loaded.return_value = True
        count_res.get_loaded.return_value = counts

        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = (
            "human/annotations/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_desc.annotation_extension = "G026"
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = (
            "http://example.com/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_res.ensure_cached.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=True
        )
        # The annotation is already in the cache, so no download is issued.
        annotation_res.download.assert_not_called()
        assert rse is not None

    @pytest.mark.requires_biocpy
    def test_autoload_becomes_the_resources_download_policy(
        self, tmp_path: pathlib.Path
    ) -> None:
        """autoload reaches the annotation, which is what the bug missed.

        Whether an absent file is then fetched is R3Resource.ensure_cached's
        job; see TestEnsureCached in test_resource.py.
        """
        gz_path = tmp_path / "cache" / "genes.gtf.gz"
        content = (
            'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG001"\n'
            'chr2\tref\tgene\t200\t300\t.\t-\t.\tgene_id "ENSG002"\n'
        )

        counts = pd.DataFrame(
            np.ones((2, 1), dtype=float),
            index=["ENSG001", "ENSG002"],
            columns=["SRR001"],
        )
        count_res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
        )

        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = "human/ann/gene.gtf.gz"
        annotation_desc.annotation_extension = "G026"
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = "http://example.com/ann/gene.gtf.gz"
        annotation_res.ensure_cached.return_value = gz_path

        def fake_ensure_cached(*, download: bool) -> pathlib.Path:
            assert download is True
            gz_path.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
                handle.write(content)
            return gz_path

        annotation_res.ensure_cached.side_effect = fake_ensure_cached

        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=True
        )
        annotation_res.ensure_cached.assert_called_with(download=True)
        assert rse is not None

    @pytest.mark.requires_biocpy
    def test_enrich_cols_joined_to_row_data(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes_with_name.gtf.gz"
        content = 'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG001"; gene_name "MYC"\n'
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)

        counts = pd.DataFrame([[5.0]], index=["ENSG001"], columns=["SRR001"])
        count_res = mock.MagicMock(spec=r3_resource.R3Resource)
        count_desc = mock.MagicMock()
        count_desc.resource_type = "count_files_gene_or_exon"
        count_desc.url_path.return_value = "human/gene.gz"
        count_desc.genomic_unit = "gene"
        count_desc.annotation_extension = "G026"
        count_res.description = count_desc
        count_res.url = "http://example.com/gene.gz"
        count_res.is_loaded.return_value = True
        count_res.get_loaded.return_value = counts

        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = "human/ann/gene.gtf.gz"
        annotation_desc.annotation_extension = "G026"
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = "http://example.com/ann/gene.gtf.gz"
        annotation_res.ensure_cached.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        assert rse is not None

    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_junction_prefer_rr_false(self) -> None:
        counts = _gene_counts(features=["jxn1", "jxn2"], samples=["SRR001"])
        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res])
        with pytest.raises(errors.MissingRangesError, match="Could not derive"):
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction",
                prefer_rr_junction_coordinates=False,
                autoload=False,
                allow_fallback_to_se=False,
            )

    @pytest.mark.requires_biocpy
    def test_junction_autoload_downloads_rr(self) -> None:
        rr_content = (
            "seqnames\tstarts\tends\tstrand\tjunction_id\n"
            "chr1\t1\t100\t+\tJX001\n"
        )
        coordinates = pd.read_csv(io.StringIO(rr_content), sep="\t")
        counts = pd.DataFrame([[1.0]], index=["0"], columns=["SRR001"])

        mm_res = _mock_resource(
            "count_files_junctions",
            loaded_data=counts,
            junction_type="ALL",
            junction_extension="MM",
        )
        rr_res = mock.MagicMock(spec=r3_resource.R3Resource)
        rr_desc = mock.MagicMock()
        rr_desc.resource_type = "count_files_junctions"
        rr_desc.url_path.return_value = "jxn/RR.gz"
        rr_desc.junction_extension = "RR"
        rr_desc.junction_type = "ALL"
        rr_desc.junction_type = "ALL"
        rr_res.description = rr_desc
        rr_res.url = "http://example.com/jxn/RR.gz"
        rr_res.load.return_value = coordinates
        rr_res.get_loaded.return_value = coordinates
        rr_res.is_loaded.return_value = True

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=True,
        )
        rr_res.download.assert_not_called()  # Already-loaded RR is reused.
        assert rse is not None


# Gene IDs from the first rows of the real trimmed GTF
_REAL_GENE_IDS = [
    "ENSG00000278704.1",
    "ENSG00000277400.1",
    "ENSG00000274847.1",
    "ENSG00000277428.1",
    "ENSG00000276256.1",
]


class TestRealGtfFixtureIntegration:
    """Integration tests using the real (trimmed) GTF fixture files.

    These tests confirm that the trimmed fixture GTFs contain valid data and
    that the full GTF-parsing pipeline produces correct results against real
    GENCODE v26 annotation content.
    """

    def test_gene_gtf_has_correct_row_count(self) -> None:
        gtf = r3_bundle._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        assert len(gtf) == 2000
        assert set(gtf["feature"].unique()) == {"gene"}

    def test_exon_gtf_has_correct_row_count(self) -> None:
        gtf = r3_bundle._read_gtf_dataframe(_EXON_GTF_GZ)
        assert len(gtf) == 3000
        assert "exon" in gtf["feature"].unique()

    def test_gene_gtf_attributes_parsed(self) -> None:
        """Real GTF has gene_id, gene_type, gene_name, level attributes."""
        gtf = r3_bundle._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        ranges = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        assert not ranges.empty
        assert len(ranges) == 2000
        assert "gene_name" in ranges.columns
        assert "gene_type" in ranges.columns
        assert "level" in ranges.columns
        assert ranges["level"].dtype == pd.Int64Dtype()

    def test_gene_gtf_versioned_ensembl_ids(self) -> None:
        """Real IDs like ENSG00000278704.1 are preserved (not stripped)."""
        gtf = r3_bundle._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        ranges = r3_bundle._ranges_from_gtf(gtf, feature_kind="gene")
        for gene_id in _REAL_GENE_IDS:
            assert (
                gene_id in ranges["feature_id"].values
            ), f"{gene_id} not found in GTF ranges"

    def test_exon_gtf_recount_exon_id_parsed(self) -> None:
        """Exon GTF uses recount_exon_id as the feature_id."""
        gtf = r3_bundle._read_gtf_dataframe(_EXON_GTF_GZ)
        ranges = r3_bundle._ranges_from_gtf(gtf, feature_kind="exon")
        assert not ranges.empty
        # recount_exon_id format: "seqname|start|end|strand"
        first_id = str(ranges["feature_id"].iloc[0])
        assert "|" in first_id

    @pytest.mark.requires_biocpy
    def test_end_to_end_ranged_se_with_real_gene_gtf(self) -> None:
        """Count DataFrame + real GTF -> RangedSummarizedExperiment."""
        counts = pd.DataFrame(
            np.ones((5, 3), dtype=float),
            index=_REAL_GENE_IDS,
            columns=["SRR001", "SRR002", "SRR003"],
        )

        count_res = mock.MagicMock(spec=r3_resource.R3Resource)
        count_desc = mock.MagicMock()
        count_desc.resource_type = "count_files_gene_or_exon"
        count_desc.url_path.return_value = "human/gene.gz"
        count_desc.genomic_unit = "gene"
        count_desc.annotation_extension = "G026"
        count_res.description = count_desc
        count_res.url = "http://example.com/gene.gz"
        count_res.is_loaded.return_value = True
        count_res.get_loaded.return_value = counts

        annotation_res = mock.MagicMock(spec=r3_resource.R3Resource)
        annotation_desc = mock.MagicMock()
        annotation_desc.resource_type = "annotations"
        annotation_desc.url_path.return_value = (
            "human/annotations/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_desc.annotation_extension = "G026"
        annotation_desc.genomic_unit = "gene"
        annotation_res.description = annotation_desc
        annotation_res.url = (
            "http://example.com/gene_sums/human.gene_sums.G026.gtf.gz"
        )
        annotation_res.ensure_cached.return_value = _helpers.GENE_GTF_GZ

        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )

        assert rse is not None
        # Should have 5 aligned features (all 5 IDs exist in the real GTF)
        assert rse.shape[0] == 5
        assert rse.shape[1] == 3
        assert list(rse.colnames) == ["SRR001", "SRR002", "SRR003"]  # type: ignore


class TestReadRrTableExceptionPaths:
    @pytest.mark.parametrize(
        "failure", [errors.CacheError, errors.ConfigurationError, RuntimeError]
    )
    def test_lookup_failure_propagates(self, failure: type[Exception]) -> None:
        res = _mock_resource("count_files_junctions")
        res.ensure_cached.side_effect = failure("lookup")
        with pytest.raises(failure, match="lookup"):
            r3_bundle._read_rr_table(res, autoload=True)
        res.load.assert_not_called()


class TestSelectGtfResourcePeekException:

    def test_peek_exception_is_logged_and_skipped(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When _peek_gtf_feature_counts raises, log a warning and continue."""
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write('chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n')

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        desc = mock.MagicMock()
        desc.resource_type = "annotations"
        desc.url_path.return_value = "ann/genes.gtf.gz"
        desc.annotation_extension = "G026"
        desc.genomic_unit = "gene"
        res.description = desc
        res.url = "http://x/genes.gtf.gz"
        res._cached_path.return_value = gz_path

        bundle = r3_bundle.R3ResourceBundle(resources=[res])

        with mock.patch.object(
            r3_bundle,
            "_peek_gtf_feature_counts",
            side_effect=OSError("peek fail"),
        ):
            result = r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension=None
            )
        assert result is res


class TestAddBigwigUrls:
    def test_no_external_id_column_returns_na(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        samples = pd.DataFrame({"other": ["SRR001"]})
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_no_count_resources_sets_bigwig_na(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_non_count_resource_skipped_then_returns_na(self) -> None:
        metadata_res = _mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(resources=[metadata_res])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = bundle._add_bigwig_urls(samples)
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_count_resource_missing_organism_continues_then_na(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism=None,
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        result = bundle._add_bigwig_urls(samples)
        assert pd.isna(result["BigWigURL"].iloc[0])

    def test_na_external_id_appends_none_url(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {"external_id": pd.array([pd.NA], dtype="string")}
        )
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns
        assert result["BigWigURL"].iloc[0] is None

    def test_file_source_col_is_found_and_applied(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001"], dtype="string"),
                "recount_seq_qc.file_source": ["some/path/sra"],
            }
        )
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns
        assert result["BigWigURL"].iloc[0] is not None

    def test_file_source_col_non_string_value_skips_override(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {
                "external_id": pd.array([pd.NA], dtype="string"),
                "recount_seq_qc.file_source": [42],
            }
        )
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns

    def test_file_source_col_slash_only_skips_override(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {
                "external_id": pd.array([pd.NA], dtype="string"),
                "recount_seq_qc.file_source": ["/"],
            }
        )
        result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns

    def test_successful_bigwig_url_constructed(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project="SRP001",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        samples = pd.DataFrame(
            {"external_id": pd.array(["SRR001"], dtype="string")}
        )
        cfg = mock.MagicMock()
        cfg.base_url = "https://duffel.example.com/recount3/"
        with mock.patch("recount3.config.default_config", return_value=cfg):
            result = bundle._add_bigwig_urls(samples)
        assert "BigWigURL" in result.columns
        url = result["BigWigURL"].iloc[0]
        assert url is not None
        assert url.startswith("https://duffel.example.com/recount3/")


def _annotation_resource(
    *,
    cached_path: pathlib.Path,
    url_path: str,
    url: str,
    genomic_unit: Any = None,
    annotation_extension: str = "G026",
) -> mock.MagicMock:
    """Return an annotation resource whose cache lookups hit a real file.

    ``_select_gtf_resource_for_unit`` inspects candidates by reading them, so
    ``ensure_cached`` has to yield a path that actually exists; a bare
    ``MagicMock`` return value silently turns into a file descriptor.
    """
    res = mock.MagicMock(spec=r3_resource.R3Resource)
    desc = mock.MagicMock()
    desc.resource_type = "annotations"
    desc.url_path.return_value = url_path
    desc.annotation_extension = annotation_extension
    desc.genomic_unit = genomic_unit
    res.description = desc
    res.url = url
    res.ensure_cached.return_value = cached_path
    res._cached_path.return_value = cached_path
    return res


def _write_gtf(path: pathlib.Path, *, feature: str = "gene") -> pathlib.Path:
    """Write a one-row uncompressed GTF naming ``feature`` and return its path."""
    path.write_text(
        f'chr1\tref\t{feature}\t1\t100\t.\t+\t.\t{feature}_id "F1"\n',
        encoding="utf-8",
    )
    return path


def _junction_resources(
    *,
    project: str,
    samples: list[str],
    rr_frame: pd.DataFrame,
    features: list[str] | None = None,
) -> tuple[mock.MagicMock, mock.MagicMock]:
    """Return a loaded MM/RR junction resource pair for one project."""
    counts = pd.DataFrame(
        np.ones((len(rr_frame), len(samples)), dtype=float),
        index=features or [str(i) for i in range(len(rr_frame))],
        columns=samples,
    )
    shared = {
        "junction_type": "ALL",
        "organism": "human",
        "data_source": "sra",
        "project": project,
    }
    mm_res = _mock_resource(
        "count_files_junctions",
        url=f"http://example.com/{project}.MM.gz",
        loaded_data=counts,
        junction_extension="MM",
        **shared,
    )
    rr_res = _mock_resource(
        "count_files_junctions",
        url=f"http://example.com/{project}.RR.gz",
        loaded_data=rr_frame,
        junction_extension="RR",
        **shared,
    )
    return mm_res, rr_res


def _rr_frame() -> pd.DataFrame:
    """Return a two-row RR sidecar using R's column spellings."""
    return pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1"],
            "start": [1, 200],
            "end": [100, 300],
            "strand": ["+", "-"],
        }
    )


class TestAlignRangesToFeaturesWithDuplicates:
    @staticmethod
    def _ranges(feature_ids: list[str]) -> pd.DataFrame:
        n = len(feature_ids)
        return pd.DataFrame(
            {
                "feature_id": feature_ids,
                "seqnames": [f"chr{i + 1}" for i in range(n)],
                "starts": [(i + 1) * 10 for i in range(n)],
                "ends": [(i + 1) * 10 + 5 for i in range(n)],
                "strand": ["+"] * n,
            }
        )

    def test_repeated_ids_are_matched_by_occurrence_order(self) -> None:
        ranges = self._ranges(["G1", "G1", "G2"])
        out = r3_bundle._align_ranges_to_features(
            ranges, feature_ids=["G2", "G1", "G1"]
        )
        assert list(out.index) == ["G2", "G1", "G1"]
        # The two G1 rows keep their original order after reordering.
        assert list(out["starts"]) == [30, 10, 20]

    def test_differing_duplicate_counts_are_ambiguous(self) -> None:
        ranges = self._ranges(["G1", "G1"])
        with pytest.raises(
            errors.RangesCoverageError,
            match="Ambiguous duplicate feature occurrences",
        ):
            r3_bundle._align_ranges_to_features(ranges, feature_ids=["G1"])

    def test_unannotated_feature_alongside_duplicates_is_rejected(self) -> None:
        ranges = self._ranges(["G1", "G1"])
        with pytest.raises(
            errors.RangesCoverageError, match="Cannot match duplicate feature"
        ):
            r3_bundle._align_ranges_to_features(
                ranges, feature_ids=["G1", "G1", "G2"]
            )


class TestSelectGtfResourceForUnitRanking:

    def test_two_exact_unit_matches_are_ambiguous(
        self, tmp_path: pathlib.Path
    ) -> None:
        path = _write_gtf(tmp_path / "genes.gtf")
        resources = [
            _annotation_resource(
                cached_path=path,
                url_path=f"ann/{name}.gtf.gz",
                url=f"http://example.com/{name}.gtf.gz",
                genomic_unit="gene",
            )
            for name in ("first", "second")
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(
            errors.CompatibilityError, match="Multiple matching annotations"
        ):
            r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension=None
            )

    def test_case_insensitive_unit_outranks_an_unlabelled_candidate(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        """``"Gene"`` misses the exact match but still scores highest."""
        labelled = _annotation_resource(
            cached_path=_write_gtf(tmp_path / "a.gtf"),
            url_path="ann/a.txt",
            url="http://example.com/a.txt",
            genomic_unit="Gene",
        )
        unlabelled = _annotation_resource(
            cached_path=_write_gtf(tmp_path / "b.gtf"),
            url_path="ann/b.txt",
            url="http://example.com/b.txt",
            genomic_unit=None,
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[unlabelled, labelled])
        with caplog.at_level(logging.INFO):
            result = r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension=None
            )
        assert result is labelled
        assert "Selected annotation resource for gene" in caplog.text

    def test_exon_named_gtf_scores_on_name_and_extension(
        self, tmp_path: pathlib.Path
    ) -> None:
        res = _annotation_resource(
            cached_path=_write_gtf(tmp_path / "e.gtf", feature="exon"),
            url_path="ann/human.exon_sums.G026.gtf.gz",
            url="http://example.com/human.exon_sums.G026.gtf.gz",
            genomic_unit=None,
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = r3_bundle._select_gtf_resource_for_unit(
            bundle, genomic_unit="exon", annotation_extension=None
        )
        assert result is res

    def test_uncached_candidate_is_skipped_when_autoload_is_off(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = _annotation_resource(
            cached_path=tmp_path / "absent.gz",
            url_path="ann/x.gz",
            url="http://example.com/x.gz",
            genomic_unit=None,
        )
        res.ensure_cached.side_effect = FileNotFoundError("not cached")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with caplog.at_level(logging.DEBUG):
            result = r3_bundle._select_gtf_resource_for_unit(
                bundle,
                genomic_unit="gene",
                annotation_extension=None,
                autoload=False,
            )
        # Nothing could be inspected, so the ranking alone decides.
        assert result is res
        assert "autoload is disabled" in caplog.text

    def test_unreadable_candidate_is_logged_and_skipped(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        corrupt = tmp_path / "bad.gtf.gz"
        corrupt.write_text("this is not gzip", encoding="utf-8")
        higher_scoring = _annotation_resource(
            cached_path=corrupt,
            url_path="ann/gene_sums.gtf.gz",
            url="http://example.com/gene_sums.gtf.gz",
            genomic_unit=None,
        )
        readable = _annotation_resource(
            cached_path=_write_gtf(tmp_path / "good.gtf"),
            url_path="ann/g.txt",
            url="http://example.com/g.txt",
            genomic_unit=None,
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[higher_scoring, readable]
        )
        with caplog.at_level(logging.WARNING):
            result = r3_bundle._select_gtf_resource_for_unit(
                bundle, genomic_unit="gene", annotation_extension=None
            )
        assert result is readable
        assert "Skipping annotation candidate" in caplog.text


class TestNumericAssayValidation:
    def test_sparse_counts_need_a_zero_fill_value(self) -> None:
        counts = pd.DataFrame(
            {"s1": pd.arrays.SparseArray([1.0, 2.0], fill_value=1.0)},
            index=["g1", "g2"],
        )
        with pytest.raises(ValueError, match="zero fill values"):
            r3_bundle._numeric_assay(counts)

    def test_masked_columns_with_missing_counts_are_rejected(self) -> None:
        """Mixing masked and plain integer columns yields an object matrix."""
        counts = pd.DataFrame(
            {
                "s1": pd.array([1, pd.NA], dtype="Int64"),
                "s2": np.array([3, 4]),
            },
            index=["g1", "g2"],
        )
        with pytest.raises(ValueError, match="missing or non-finite"):
            r3_bundle._numeric_assay(counts)

    def test_negative_counts_are_rejected(self) -> None:
        counts = pd.DataFrame({"s1": [1.0, -2.0]}, index=["g1", "g2"])
        with pytest.raises(ValueError, match="negative counts"):
            r3_bundle._numeric_assay(counts)


class TestValidateCountFrame:
    def test_sparse_column_needs_a_zero_fill_value(self) -> None:
        frame = pd.DataFrame(
            {"s1": pd.arrays.SparseArray([1.0, 2.0], fill_value=3.0)}
        )
        with pytest.raises(ValueError, match="zero fill values"):
            r3_bundle._validate_count_frame(frame)

    def test_masked_boolean_column_with_missing_values_is_rejected(
        self,
    ) -> None:
        frame = pd.DataFrame({"s1": pd.array([True, pd.NA], dtype="boolean")})
        with pytest.raises(
            ValueError, match="finite, non-missing and nonnegative"
        ):
            r3_bundle._validate_count_frame(frame)


@pytest.mark.requires_biocpy
class TestExperimentFrameAlignment:
    def test_rows_are_reordered_to_match_the_assay(self) -> None:
        frame = pd.DataFrame({"score": [2.0, 1.0]}, index=["s2", "s1"])
        out = r3_bundle._experiment_frame(frame, ["s1", "s2"], "column_data")
        assert list(out.get_column("score")) == [1.0, 2.0]
        assert list(out.get_row_names()) == ["s1", "s2"]


@pytest.mark.requires_biocpy
class TestConstructRangedSummarizedExperimentRangeAlignment:
    @staticmethod
    def _ranges(index: list[str]) -> pd.DataFrame:
        n = len(index)
        return pd.DataFrame(
            {
                "seqnames": ["chr1"] * n,
                "starts": [(i + 1) * 10 for i in range(n)],
                "ends": [(i + 1) * 10 + 5 for i in range(n)],
                "strand": ["+"] * n,
            },
            index=index,
        )

    def test_ranges_are_reindexed_to_the_assay_order(self) -> None:
        counts = _gene_counts()
        ranges = self._ranges(["ENSG0002", "ENSG0001"])
        rse = r3_bundle._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw",
        )
        assert list(rse.get_row_ranges().get_start()) == [20, 10]

    def test_ranges_identifiers_must_match_the_assay(self) -> None:
        counts = _gene_counts()
        ranges = self._ranges(["other1", "other2"])
        with pytest.raises(ValueError, match="Range identifiers do not match"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )


class TestValidateCoordinates:
    @staticmethod
    def _frame(**overrides: Any) -> pd.DataFrame:
        values: dict[str, Any] = {
            "seqnames": ["chr1"],
            "starts": [10],
            "ends": [20],
            "strand": ["+"],
        }
        values.update(overrides)
        return pd.DataFrame(values)

    def test_fractional_coordinates_are_rejected(self) -> None:
        with pytest.raises(ValueError, match="finite integers"):
            r3_bundle._validate_coordinates(self._frame(starts=[10.5]))

    def test_starts_below_one_are_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive inclusive intervals"):
            r3_bundle._validate_coordinates(self._frame(starts=[0]))

    def test_end_before_start_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive inclusive intervals"):
            r3_bundle._validate_coordinates(self._frame(starts=[20], ends=[10]))

    def test_unknown_strand_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="Invalid genomic strand"):
            r3_bundle._validate_coordinates(self._frame(strand=["?"]))


class TestMergeCountFrames:
    def test_rejects_an_unknown_join_policy(self) -> None:
        with pytest.raises(ValueError, match="join_policy must be"):
            r3_bundle._merge_count_frames([_gene_counts()], "left")

    def test_rejects_duplicate_feature_ids_across_projects(self) -> None:
        first = _gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _gene_counts(features=["G2"], samples=["S2"])
        with pytest.raises(
            errors.CompatibilityError,
            match="Cannot align duplicate feature IDs",
        ):
            r3_bundle._merge_count_frames([first, second], "inner")


class TestStackCountsForValidation:
    def test_rejects_an_unknown_join_policy(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError, match="join_policy must be"):
            bundle._stack_counts_for(genomic_unit="gene", join_policy="left")

    def test_rejects_mixed_organisms(self) -> None:
        resources = [
            _mock_resource(
                "count_files_gene_or_exon",
                loaded_data=_gene_counts(),
                genomic_unit="gene",
                organism=organism,
                annotation_extension="G026",
            )
            for organism in ("human", "mouse")
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(
            errors.CompatibilityError,
            match="incompatible organisms, annotations",
        ):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_unloaded_resource_without_autoload_is_an_error(self) -> None:
        res = _mock_resource("count_files_gene_or_exon", genomic_unit="gene")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Count resource is not loaded"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_non_dataframe_counts_are_an_error(self) -> None:
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data="not a frame",
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(
            TypeError, match="Loaded counts are not a DataFrame"
        ):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_duplicate_sample_identifiers_are_an_error(self) -> None:
        counts = pd.DataFrame(
            np.ones((2, 2)), index=["G1", "G2"], columns=["S1", "S1"]
        )
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Duplicate sample identifiers in"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_blank_sample_identifiers_are_an_error(self) -> None:
        counts = pd.DataFrame(
            np.ones((2, 2)), index=["G1", "G2"], columns=["S1", "   "]
        )
        res = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(
            ValueError, match="Missing feature or sample identifiers"
        ):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_multiple_junction_projects_are_keyed_by_rr_coordinates(
        self,
    ) -> None:
        """Stacking two MM matrices relabels both to their RR coordinates."""
        mm1, rr1 = _junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_rr_frame()
        )
        mm2, rr2 = _junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm1, rr1, mm2, rr2])
        out = bundle._stack_counts_for(genomic_unit="junction", autoload=False)
        assert list(out.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        assert list(out.columns) == ["S1", "S2", "S3", "S4"]


class TestJunctionRanges:
    @pytest.mark.parametrize("multiple", [True, False])
    @pytest.mark.parametrize(
        "failure", [errors.RangesParseError, errors.RangesRetrievalError]
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_sidecar_failure(self, tmp_path, multiple, failure):
        mm_res, rr_res = _junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_rr_frame()
        )
        rr_res.get_loaded.return_value = None
        rr_res.is_loaded.return_value = False
        path = tmp_path / "broken.RR.gz"
        path.write_bytes(b"corrupt gzip")
        if failure is errors.RangesParseError:
            rr_res.ensure_cached.return_value = path
        else:
            rr_res.ensure_cached.side_effect = errors.DownloadError("offline")
        resources = [mm_res, rr_res]
        if multiple:
            resources.extend(
                _junction_resources(
                    project="SRP002", samples=["S2"], rr_frame=_rr_frame()
                )
            )
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(failure, match="RR coordinate file") as raised:
            bundle.to_ranged_summarized_experiment(
                genomic_unit="junction", allow_fallback_to_se=multiple
            )
        if failure is errors.RangesParseError:
            assert isinstance(raised.value.__cause__, errors.LoadError)
            assert isinstance(
                raised.value.__cause__.__cause__, gzip.BadGzipFile
            )
        else:
            assert isinstance(raised.value.__cause__, errors.DownloadError)

    def test_requires_exactly_one_mm_matrix(self) -> None:
        mm1, rr1 = _junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_rr_frame()
        )
        mm2, rr2 = _junction_resources(
            project="SRP002", samples=["S2"], rr_frame=_rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm1, rr1, mm2, rr2])
        with pytest.raises(
            errors.CompatibilityError,
            match="needs its own project and RR sidecar",
        ):
            bundle._junction_ranges(mm1.get_loaded(), autoload=False)

    def test_uncached_rr_sidecar_is_read_from_disk(
        self, tmp_path: pathlib.Path
    ) -> None:
        rr_path = tmp_path / "jxn.RR.tsv"
        rr_path.write_text(
            "chromosome\tstart\tend\tstrand\n"
            "chr1\t1\t100\t+\n"
            "chr1\t200\t300\t-\n",
            encoding="utf-8",
        )
        mm_res, rr_res = _junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_rr_frame()
        )
        rr_res.is_loaded.return_value = False
        rr_res.get_loaded.return_value = None
        rr_res.ensure_cached.return_value = rr_path
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])

        ranges = bundle._junction_ranges(mm_res.get_loaded(), autoload=True)

        rr_res.ensure_cached.assert_called_once_with(download=True)
        assert list(ranges.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        # The parsed table is cached on the resource for later reuse.
        pd.testing.assert_frame_equal(
            rr_res._cached_data, pd.read_table(rr_path)
        )

    def test_duplicate_rr_coordinates_are_rejected(self) -> None:
        duplicated = pd.DataFrame(
            {
                "chromosome": ["chr1", "chr1"],
                "start": [1, 1],
                "end": [100, 100],
                "strand": ["+", "+"],
            }
        )
        mm_res, rr_res = _junction_resources(
            project="SRP001", samples=["S1"], rr_frame=duplicated
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        with pytest.raises(
            errors.RangesCoverageError, match="duplicate junction coordinates"
        ):
            bundle._junction_ranges(mm_res.get_loaded(), autoload=False)


def _metadata_resource(
    frame: pd.DataFrame, *, table_name: str = "recount_qc", **desc: Any
) -> mock.MagicMock:
    """Return a loaded metadata resource wrapping ``frame``."""
    return _mock_resource(
        "metadata_files", loaded_data=frame, table_name=table_name, **desc
    )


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
        res = _mock_resource(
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
        return _metadata_resource(frame, table_name=table_name, **desc)

    def test_helper_drops_an_unretrievable_table_with_a_warning(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._unretrievable("recount_pred")
        with caplog.at_level(logging.WARNING):
            assert r3_bundle._load_optional_metadata(res, autoload=True) is None
        assert "could not be retrieved" in caplog.text
        assert "recount_pred" in caplog.text

    def test_helper_propagates_a_parse_failure(self) -> None:
        """A retrieved-but-damaged table is corruption, not absence."""
        res = _mock_resource("metadata_files", table_name="recount_qc")
        res.load.side_effect = errors.LoadError("not a TSV")
        with pytest.raises(errors.LoadError):
            r3_bundle._load_optional_metadata(res, autoload=True)

    def test_helper_requires_loading_when_autoload_is_off(self) -> None:
        res = self._unretrievable("recount_qc")
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            r3_bundle._load_optional_metadata(res, autoload=False)
        res.load.assert_not_called()

    def test_an_absent_table_still_yields_the_remaining_metadata(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                self._usable("recount_qc", **self._PROJECT),
                self._unretrievable("recount_pred", **self._PROJECT),
            ]
        )
        with caplog.at_level(logging.WARNING):
            col = bundle._normalize_sample_metadata(
                sample_ids=["SRR001", "SRR002"]
            )
        assert list(col.index) == ["SRR001", "SRR002"]
        assert list(col["recount_qc.score"]) == [1.0, 2.0]
        assert "could not be retrieved" in caplog.text

    def test_an_absent_table_still_builds_the_experiment(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        counts = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                self._unretrievable("recount_qc", **self._PROJECT),
                self._unretrievable("recount_pred", **self._PROJECT),
            ]
        )
        with pytest.raises(ValueError, match="empty or could not be retrieved"):
            bundle._normalize_sample_metadata(sample_ids=["SRR001"])


class TestNormalizeSampleMetadataValidation:
    def test_rejects_an_unknown_metadata_join(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError, match="metadata_join must be"):
            bundle._normalize_sample_metadata(
                sample_ids=["S1"], metadata_join="left"
            )

    def test_unloaded_metadata_without_autoload_is_an_error(self) -> None:
        res = _mock_resource("metadata_files", table_name="recount_qc")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            bundle._normalize_sample_metadata(sample_ids=["S1"], autoload=False)

    def test_unloaded_metadata_is_loaded_when_autoload_is_on(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1"], dtype="string"),
                "rail_id": pd.array(["1"], dtype="string"),
                "study": pd.array(["SRP001"], dtype="string"),
                "score": [1.0],
            }
        )
        res = _metadata_resource(frame)
        res.is_loaded.return_value = False
        bundle = r3_bundle.R3ResourceBundle(resources=[res])

        result = bundle._normalize_sample_metadata(
            sample_ids=["S1"], autoload=True
        )

        res.load.assert_called_once_with()
        assert list(result.index) == ["S1"]

    def test_empty_metadata_tables_are_dropped_then_reported(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        empty = pd.DataFrame(
            {"external_id": pd.array([], dtype="string"), "score": []}
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(empty)]
        )
        with caplog.at_level(logging.WARNING):
            with pytest.raises(
                ValueError,
                match="empty or could not be retrieved",
            ):
                bundle._normalize_sample_metadata(sample_ids=["S1"])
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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(frame)]
        )
        with pytest.raises(ValueError, match="Duplicate sample metadata keys"):
            bundle._normalize_sample_metadata(sample_ids=["S1"])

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
            _metadata_resource(frame.copy(), table_name="recount_qc"),
            _metadata_resource(frame.copy(), table_name="recount_qc"),
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(ValueError, match="Repeated metadata table columns"):
            bundle._normalize_sample_metadata(sample_ids=["S1"])

    def test_identifier_reused_across_rows_is_ambiguous(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["A", "B"], dtype="string"),
                "rail_id": pd.array([pd.NA, "A"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(frame)]
        )
        with pytest.raises(ValueError, match="Ambiguous sample identifier 'A'"):
            bundle._normalize_sample_metadata(sample_ids=["A", "B"])

    def test_inner_join_rejects_metadata_rows_without_counts(self) -> None:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(["S1", "S2"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(frame)]
        )
        with pytest.raises(
            ValueError, match="samples missing from the counts matrix"
        ):
            bundle._normalize_sample_metadata(
                sample_ids=["S1"], metadata_join="inner"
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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(frame)]
        )
        with pytest.raises(ValueError, match="missing external_id values"):
            bundle._normalize_sample_metadata(
                sample_ids=["1"], metadata_join="inner"
            )


class TestPrepareExperimentValidation:
    def test_rejects_an_unknown_metadata_join(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        with pytest.raises(ValueError, match="metadata_join must be"):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="left",
                autoload=False,
            )

    def test_requires_count_resources(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_mock_resource("metadata_files")]
        )
        with pytest.raises(
            ValueError, match="No count-file resources available"
        ):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )

    def test_unloaded_metadata_is_reported_before_loading_counts(self) -> None:
        project = {
            "organism": "human",
            "data_source": "sra",
            "project": "SRP001",
        }
        counts = _mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
            **project,
        )
        metadata = _mock_resource(
            "metadata_files", table_name="recount_qc", **project
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[counts, metadata])
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )

    def test_samples_shared_between_projects_are_rejected(self) -> None:
        resources = [
            _mock_resource(
                "count_files_gene_or_exon",
                url=f"http://example.com/{project}.gz",
                loaded_data=_gene_counts(),
                genomic_unit="gene",
                annotation_extension="G026",
                organism="human",
                data_source="sra",
                project=project,
            )
            for project in ("SRP001", "SRP002")
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(
            ValueError,
            match="Duplicate sample identifiers across selected count",
        ):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )


class TestStackCountMatricesFeatureCompat:
    def test_a_single_feature_key_satisfies_feature_compat(self) -> None:
        resources = [
            _mock_resource(
                "count_files_gene_or_exon",
                loaded_data=_gene_counts(samples=samples),
                genomic_unit="gene",
            )
            for samples in (["SRR001", "SRR002"], ["SRR003", "SRR004"])
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        out = bundle.stack_count_matrices(
            compat="feature", axis=1, autoload=False
        )
        assert list(out.columns) == [
            "SRR001",
            "SRR002",
            "SRR003",
            "SRR004",
        ]


@pytest.mark.requires_biocpy
class TestToRangedSummarizedExperimentResourceUrls:

    def test_annotation_url_is_recorded_only_once(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An annotation already listed in the metadata is not re-appended."""
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(
                'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG001.1"\n'
                'chr1\tref\tgene\t200\t300\t.\t-\t.\tgene_id "ENSG002.1"\n'
            )
        shared_url = "http://example.com/human.gene_sums.G026.gz"
        counts = _gene_counts(features=["ENSG001.1", "ENSG002.1"])

        count_res = _mock_resource(
            "count_files_gene_or_exon",
            url=shared_url,
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
        )
        annotation_res = _annotation_resource(
            cached_path=gz_path,
            url_path="human/annotations/gene_sums/human.gene_sums.G026.gtf.gz",
            url=shared_url,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )

        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        assert rse.get_metadata()["resource_urls"] == [shared_url]


class TestNumericAssaySparseStorage:
    def test_all_sparse_counts_stay_a_sparse_matrix(self) -> None:
        counts = pd.DataFrame(
            {
                "S1": pd.arrays.SparseArray([0.0, 2.0], fill_value=0.0),
                "S2": pd.arrays.SparseArray([3.0, 0.0], fill_value=0.0),
            },
            index=["G1", "G2"],
        )
        matrix = r3_bundle._numeric_assay(counts)
        assert sparse.issparse(matrix)
        np.testing.assert_array_equal(
            matrix.toarray(), [[0.0, 3.0], [2.0, 0.0]]
        )


class TestValidateCountFrameColumnKinds:
    def test_sparse_column_with_zero_fill_is_accepted(self) -> None:
        frame = pd.DataFrame(
            {"S1": pd.arrays.SparseArray([0.0, 3.0], fill_value=0.0)}
        )
        assert r3_bundle._validate_count_frame(frame) is None

    def test_non_numeric_column_is_rejected(self) -> None:
        frame = pd.DataFrame({"S1": ["abc", "def"]})
        with pytest.raises(ValueError, match="non-numeric values"):
            r3_bundle._validate_count_frame(frame)


class TestExperimentFrameMismatch:
    def test_length_mismatch_names_both_dimensions(self) -> None:
        frame = pd.DataFrame({"a": [1]})
        with pytest.raises(
            ValueError, match=r"column_data length 1 != assay dimension 2"
        ):
            r3_bundle._experiment_frame(frame, ["s1", "s2"], "column_data")

    def test_unrelated_identifiers_are_rejected(self) -> None:
        frame = pd.DataFrame({"a": [1, 2]}, index=["x", "y"])
        with pytest.raises(
            ValueError, match="row_data identifiers do not match"
        ):
            r3_bundle._experiment_frame(frame, ["s1", "s2"], "row_data")


class TestMergeCountFramesAcrossFeatureSpaces:
    @staticmethod
    def _frames() -> list[pd.DataFrame]:
        return [
            _gene_counts(features=["G1", "G2"], samples=["S1"]),
            _gene_counts(features=["G2", "G3"], samples=["S2"]),
        ]

    def test_inner_join_keeps_only_shared_features(self) -> None:
        out = r3_bundle._merge_count_frames(self._frames(), "inner")
        assert list(out.index) == ["G2"]
        assert list(out.columns) == ["S1", "S2"]

    def test_outer_join_unions_features_and_fills_new_rows(self) -> None:
        out = r3_bundle._merge_count_frames(self._frames(), "outer")
        assert list(out.index) == ["G1", "G2", "G3"]
        # fill_value applies only to rows a frame never had.
        assert out.loc["G1", "S2"] == 0
        assert out.loc["G3", "S1"] == 0


class TestMakeUniqueNamesSuffixCollision:
    def test_generated_suffix_skips_a_real_feature_name(self) -> None:
        assert r3_bundle._make_unique_names(["a", "a", "a__dup2"]) == [
            "a",
            "a__dup3",
            "a__dup2",
        ]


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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_metadata_resource(frame)]
        )
        with pytest.raises(
            ValueError, match="Conflicting rail_id/external_id mappings"
        ):
            bundle._normalize_sample_metadata(sample_ids=["A", "B"])


class TestPrepareExperimentAssembly:
    _PROJECT = {
        "organism": "human",
        "data_source": "sra",
        "project": "SRP001",
    }

    def test_mixed_annotation_builds_are_rejected(self) -> None:
        resources = [
            _mock_resource(
                "count_files_gene_or_exon",
                url=f"http://example.com/{ext}.gz",
                loaded_data=_gene_counts(),
                genomic_unit="gene",
                annotation_extension=ext,
                **self._PROJECT,
            )
            for ext in ("G026", "G029")
        ]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        with pytest.raises(
            errors.CompatibilityError, match="Ambiguous annotation, organism"
        ):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )

    def test_already_loaded_metadata_is_merged_without_reloading(self) -> None:
        counts = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/gene.gz",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._PROJECT,
        )
        meta_frame = pd.DataFrame(
            {
                "external_id": pd.array(["SRR001", "SRR002"], dtype="string"),
                "rail_id": pd.array(["1", "2"], dtype="string"),
                "study": pd.array(["SRP001", "SRP001"], dtype="string"),
                "score": [1.0, 2.0],
            }
        )
        metadata_res = _metadata_resource(meta_frame, **self._PROJECT)
        bundle = r3_bundle.R3ResourceBundle(resources=[counts, metadata_res])

        _, _, col, ranges, metadata = bundle._prepare_experiment(
            genomic_unit="gene",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )

        metadata_res.load.assert_not_called()
        assert list(col.index) == ["SRR001", "SRR002"]
        assert list(col["recount_qc.score"]) == [1.0, 2.0]
        assert col["BigWigURL"].str.contains("SRP001").all()
        assert ranges is None
        assert metadata["annotation"] == "gencode_v26"
        assert metadata["annotation_extension"] == "G026"

    def test_junction_projects_are_aligned_on_rr_coordinates(self) -> None:
        mm1, rr1 = _junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_rr_frame()
        )
        mm2, rr2 = _junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm1, rr1, mm2, rr2])

        counts, _, _, ranges, metadata = bundle._prepare_experiment(
            genomic_unit="junction",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )

        coordinates = ["chr1:1-100:+", "chr1:200-300:-"]
        assert list(counts.index) == coordinates
        assert list(counts.columns) == ["S1", "S2", "S3", "S4"]
        # The per-project range frames are deduplicated back to one row each.
        assert list(ranges.index) == coordinates
        assert metadata["jxn_format"] == "ALL"


@pytest.mark.requires_biocpy
class TestToRangedSummarizedExperimentRangeReuse:

    def test_a_repeated_build_reuses_the_cached_alignment(
        self, tmp_path: pathlib.Path
    ) -> None:
        gz_path = tmp_path / "genes.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(
                'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG0001"\n'
                'chr1\tref\tgene\t200\t300\t.\t-\t.\tgene_id "ENSG0002"\n'
            )
        count_res = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/gene.gz",
            loaded_data=_gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
        )
        annotation_res = _annotation_resource(
            cached_path=gz_path,
            url_path="human/annotations/gene_sums/human.gene_sums.G026.gtf.gz",
            url="http://example.com/human.gene_sums.G026.gtf.gz",
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, annotation_res]
        )

        first = bundle.to_ranged_summarized_experiment(
            genomic_unit="gene", autoload=False
        )
        with mock.patch.object(r3_bundle, "_read_gtf_dataframe") as reader:
            second = bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", autoload=False
            )

        reader.assert_not_called()
        assert list(second.get_row_names()) == list(first.get_row_names())
        assert list(second.get_row_ranges().get_start()) == [1, 200]

    def test_multi_project_junctions_keep_the_prepared_ranges(self) -> None:
        mm1, rr1 = _junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_rr_frame()
        )
        mm2, rr2 = _junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm1, rr1, mm2, rr2])

        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction", autoload=False
        )

        assert list(rse.get_row_names()) == [
            "chr1:1-100:+",
            "chr1:200-300:-",
        ]
        assert list(rse.get_row_ranges().get_start()) == [1, 200]


# ---------------------------------------------------------------------------
# Characterization of the count merge, project grouping, BigWig URL, and
# sample-lookup paths. The reference implementations below are the original
# code, kept verbatim as oracles, so faster rewrites must reproduce them
# exactly (values, dtypes, sparse storage, labels, names and attrs).
# ---------------------------------------------------------------------------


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


def _assert_identical_frames(
    result: pd.DataFrame, expected: pd.DataFrame
) -> None:
    """Assert equality down to sparse storage, dtypes, names and attrs."""
    pd.testing.assert_frame_equal(result, expected, check_exact=True)
    pd.testing.assert_index_equal(result.index, expected.index, exact=True)
    pd.testing.assert_index_equal(result.columns, expected.columns, exact=True)
    assert result.index.name == expected.index.name
    assert result.columns.name == expected.columns.name
    assert result.attrs == expected.attrs
    assert [str(d) for d in result.dtypes] == [str(d) for d in expected.dtypes]
    for position in range(expected.shape[1]):
        got = result.iloc[:, position].array
        want = expected.iloc[:, position].array
        assert type(got) is type(want)
        if isinstance(want, pd.arrays.SparseArray):
            assert got.kind == want.kind
            assert type(got.fill_value) is type(want.fill_value)
            assert got.sp_values.dtype == want.sp_values.dtype
            np.testing.assert_array_equal(
                got.sp_index.to_int_index().indices,
                want.sp_index.to_int_index().indices,
            )
            np.testing.assert_array_equal(got.sp_values, want.sp_values)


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
        out = r3_bundle._merge_count_frames(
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
        out = r3_bundle._merge_count_frames(frames, "inner")
        assert list(out.index) == ["a", "b", "c"]
        np.testing.assert_array_equal(
            out.to_numpy(),
            np.array([[1, 0, 5, 9], [0, 2, 0, 6], [3, 0, 4, 7]]),
        )

    def test_reindexed_columns_keep_rows_sorted(self) -> None:
        out = r3_bundle._merge_count_frames(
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
        out = r3_bundle._merge_count_frames([anchor, moved], "outer")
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
        out = r3_bundle._merge_count_frames([full, subset], "outer")
        assert list(out["S1"].array.sp_values) == [0, 3]
        assert list(out["S2"].array.sp_index.to_int_index().indices) == [1]

    def test_stored_missing_counts_survive_reindexing(self) -> None:
        dense = np.array([[np.nan], [2.0]])
        moved = _loader_frame(dense, ["y", "x"], ["S2"], dtype=np.float64)
        anchor = _loader_frame(
            np.array([[1.0]]), ["x"], ["S1"], dtype=np.float64
        )
        frames = [anchor, moved]
        out = r3_bundle._merge_count_frames(frames, "outer")
        assert list(out.index) == ["x", "y"]
        assert out["S2"].loc["x"] == 2.0
        assert pd.isna(out["S2"].loc["y"])
        _assert_identical_frames(
            out, _reference_merge_count_frames(frames, "outer")
        )

    def test_an_empty_inner_join_has_no_rows_and_keeps_dtypes(self) -> None:
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        second = _loader_frame(
            np.array([[2.0]]), ["b"], ["S2"], dtype=np.float64
        )
        out = r3_bundle._merge_count_frames([first, second], "inner")
        assert out.shape == (0, 2)
        _assert_identical_frames(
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
            out = r3_bundle._merge_count_frames(frames, policy)
            assert out.index.name == expected

    def test_shared_attrs_are_kept(self) -> None:
        frames = self._three_loader_frames()
        for frame in frames:
            frame.attrs = {"origin": "recount3"}
        out = r3_bundle._merge_count_frames(frames, "outer")
        assert out.attrs == {"origin": "recount3"}

    def test_inputs_are_not_modified(self) -> None:
        frames = self._three_loader_frames()
        before = [frame.copy() for frame in frames]
        r3_bundle._merge_count_frames(frames, "outer")
        for frame, copy in zip(frames, before):
            _assert_identical_frames(frame, copy)

    def test_repeated_sample_labels_across_frames_are_kept(self) -> None:
        first = _loader_frame(np.array([[1], [2]]), ["a", "b"], ["S1"])
        second = _loader_frame(np.array([[3]]), ["b"], ["S1"])
        out = r3_bundle._merge_count_frames([first, second], "outer")
        assert list(out.columns) == ["S1", "S1"]
        np.testing.assert_array_equal(out.to_numpy(), [[1, 0], [2, 3]])

    def test_mixed_index_dtypes_join_like_pandas(self) -> None:
        first = _gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _gene_counts(features=["G2", "G3"], samples=["S2"])
        second.index = pd.Index(["G2", "G3"], dtype=object)
        for policy in ("inner", "outer"):
            _assert_identical_frames(
                r3_bundle._merge_count_frames([first, second], policy),
                _reference_merge_count_frames([first, second], policy),
            )

    def test_an_empty_frame_joins_like_pandas(self) -> None:
        empty = _loader_frame(np.zeros((0, 1)), [], ["S0"])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for frames in ([empty, first], [first, empty]):
            for policy in ("inner", "outer"):
                _assert_identical_frames(
                    r3_bundle._merge_count_frames(frames, policy),
                    _reference_merge_count_frames(frames, policy),
                )

    def test_frames_without_columns_join_like_pandas(self) -> None:
        bare = _loader_frame(np.zeros((2, 0)), ["b", "z"], [])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for policy in ("inner", "outer"):
            _assert_identical_frames(
                r3_bundle._merge_count_frames([first, bare], policy),
                _reference_merge_count_frames([first, bare], policy),
            )

    @pytest.mark.parametrize("seed", range(400))
    def test_matches_the_reference_on_random_frames(self, seed: int) -> None:
        frames, policy = _random_merge_case(seed)
        try:
            expected = _reference_merge_count_frames(frames, policy)
        except (errors.CompatibilityError, ValueError) as exc:
            with pytest.raises(type(exc)) as raised:
                r3_bundle._merge_count_frames(frames, policy)
            assert str(raised.value) == str(exc)
            return
        _assert_identical_frames(
            r3_bundle._merge_count_frames(frames, policy), expected
        )


class TestMergeCountFramesContract:
    def test_a_single_frame_is_returned_without_copying_its_data(
        self,
    ) -> None:
        frame = _gene_counts()
        out = r3_bundle._merge_count_frames([frame], "outer")
        assert out is not frame
        assert np.shares_memory(out.to_numpy(), frame.to_numpy())

    def test_identical_indexes_may_repeat_feature_ids(self) -> None:
        first = _gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _gene_counts(features=["G1", "G1"], samples=["S2"])
        out = r3_bundle._merge_count_frames([first, second], "inner")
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

        result = r3_bundle._reindex_sparse_frame(source, target)

        pd.testing.assert_index_equal(result.index, target)
        column = result["S1"].array
        np.testing.assert_array_equal(column.sp_index.indices, [3, last_row])
        np.testing.assert_array_equal(column.sp_values, [11, 7])

    def test_error_messages(self) -> None:
        with pytest.raises(
            ValueError, match=r"^join_policy must be 'inner' or 'outer'\.$"
        ):
            r3_bundle._merge_count_frames([_gene_counts()], "left")
        repeated = _gene_counts(features=["G1", "G1"], samples=["S1"])
        with pytest.raises(
            errors.CompatibilityError,
            match=r"^Cannot align duplicate feature IDs across projects\.$",
        ):
            r3_bundle._merge_count_frames([repeated, _gene_counts()], "outer")

    def test_object_labels_keep_their_dtype_in_an_outer_join(self) -> None:
        indexes = [
            pd.Index([1, 2], dtype=object),
            pd.Index([3, 1], dtype=object),
        ]
        joined = r3_bundle._join_feature_index(indexes, "outer")
        pd.testing.assert_index_equal(
            joined, indexes[0].union(indexes[1], sort=False), exact=True
        )
        frames = [
            _loader_frame(np.array([[1], [2]]), [1, 2], ["S1"]),
            _loader_frame(np.array([[3], [4]]), [3, 1], ["S2"]),
        ]
        for frame, index in zip(frames, indexes):
            frame.index = index
        _assert_identical_frames(
            r3_bundle._merge_count_frames(frames, "outer"),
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
        joined = r3_bundle._join_feature_index(indexes, "outer")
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
        _assert_identical_frames(
            r3_bundle._merge_count_frames(frames, "outer"),
            _reference_merge_count_frames(frames, "outer"),
        )


def _project_resources(
    project: str,
    samples: list[str],
    *,
    tables: tuple[str, ...] = ("recount_qc",),
    features: list[str] | None = None,
) -> list[mock.MagicMock]:
    """Return a loaded gene-count resource and metadata tables for a project."""
    identity = {"organism": "human", "data_source": "sra", "project": project}
    counts = _mock_resource(
        "count_files_gene_or_exon",
        url=f"http://example.com/{project}.gene.gz",
        loaded_data=_gene_counts(features=features, samples=samples),
        genomic_unit="gene",
        annotation_extension="G026",
        **identity,
    )
    tables_out = []
    for number, table in enumerate(tables):
        frame = pd.DataFrame(
            {
                "external_id": pd.array(samples, dtype="string"),
                "rail_id": pd.array(
                    [f"{project}-{s}" for s in samples], dtype="string"
                ),
                "study": pd.array([project] * len(samples), dtype="string"),
                f"value{number}": [float(i) for i in range(len(samples))],
            }
        )
        res = _metadata_resource(frame, table_name=table, **identity)
        res.url = f"http://example.com/{project}.{table}.MD.gz"
        tables_out.append(res)
    return [counts, *tables_out]


class TestPrepareExperimentProjectGrouping:
    """Projects are grouped by identity in first-seen order."""

    @staticmethod
    def _interleaved_bundle() -> tuple[r3_bundle.R3ResourceBundle, list[str]]:
        a_counts, a_qc, a_sra = _project_resources(
            "SRP00A", ["A1", "A2"], tables=("recount_qc", "sra")
        )
        b_counts, b_qc = _project_resources("SRP00B", ["B1"])
        c_counts, c_qc = _project_resources("SRP00C", ["C1", "C2", "C3"])
        unrelated = _mock_resource(
            "annotations",
            url="http://example.com/annotation.gtf.gz",
            organism="human",
            data_source="sra",
            project="SRP00A",
        )
        resources = [
            b_qc,
            a_sra,
            b_counts,
            unrelated,
            c_qc,
            a_counts,
            c_counts,
            a_qc,
        ]
        expected_urls = [
            b_counts.url,
            b_qc.url,
            a_counts.url,
            a_sra.url,
            a_qc.url,
            c_counts.url,
            c_qc.url,
        ]
        return r3_bundle.R3ResourceBundle(resources=resources), expected_urls

    def test_interleaved_projects_keep_first_seen_order(self) -> None:
        bundle, expected_urls = self._interleaved_bundle()
        counts, rows, col, ranges, metadata = bundle._prepare_experiment(
            genomic_unit="gene",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )
        samples = ["B1", "A1", "A2", "C1", "C2", "C3"]
        assert list(counts.columns) == samples
        assert list(col.index) == samples
        assert (
            list(col["study"]) == ["SRP00B"] + ["SRP00A"] * 2 + ["SRP00C"] * 3
        )
        assert metadata["resource_urls"] == expected_urls
        assert metadata["project"] == ["SRP00B", "SRP00A", "SRP00C"]
        assert list(rows["feature_id"]) == ["ENSG0001", "ENSG0002"]
        assert ranges is None

    def test_each_project_receives_only_its_own_metadata(self) -> None:
        bundle, _ = self._interleaved_bundle()
        _, _, col, _, metadata = bundle._prepare_experiment(
            genomic_unit="gene",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )
        assert list(col["recount_qc.value0"]) == [0.0, 0.0, 1.0, 0, 1, 2]
        sra = col["sra.value1"]
        assert sra.isna().tolist() == [True, False, False, True, True, True]
        assert list(sra.iloc[1:3]) == [0.0, 1.0]
        assert set(metadata["metadata_columns"]) >= {
            "recount_qc.value0",
            "sra.value1",
        }
        assert col["BigWigURL"].iloc[0].endswith("SRP00B_B1.ALL.bw")
        assert col["BigWigURL"].iloc[1].endswith("SRP00A_A1.ALL.bw")

    def test_junction_groups_carry_their_own_coordinate_sidecars(
        self,
    ) -> None:
        mm1, rr1 = _junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_rr_frame()
        )
        other = pd.DataFrame(
            {
                "chromosome": ["chr2", "chr1"],
                "start": [5, 1],
                "end": [50, 100],
                "strand": ["+", "+"],
            }
        )
        mm2, rr2 = _junction_resources(
            project="SRP002", samples=["S2"], rr_frame=other
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[rr2, mm1, mm2, rr1])
        counts, _, _, ranges, metadata = bundle._prepare_experiment(
            genomic_unit="junction",
            annotation_extension=None,
            join_policy="outer",
            metadata_join="inner",
            autoload=False,
        )
        assert list(counts.index) == [
            "chr1:1-100:+",
            "chr1:200-300:-",
            "chr2:5-50:+",
        ]
        assert metadata["resource_urls"] == [mm1.url, rr1.url, mm2.url, rr2.url]
        assert list(ranges["seqnames"]) == ["chr1", "chr1", "chr2"]
        np.testing.assert_array_equal(
            counts.to_numpy(), [[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]]
        )


class TestPrepareExperimentResourceSelection:
    _IDENTITY = {"organism": "human", "data_source": "sra", "project": "SRP001"}

    def test_a_project_split_across_count_files_is_built_once(self) -> None:
        first = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/part1.gz",
            loaded_data=_gene_counts(samples=["S1", "S2"]),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._IDENTITY,
        )
        second = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/part2.gz",
            loaded_data=_gene_counts(samples=["S3"]),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._IDENTITY,
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[first, second])
        counts, _, col, _, metadata = bundle._prepare_experiment(
            genomic_unit="gene",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )
        assert list(counts.columns) == ["S1", "S2", "S3"]
        assert list(col.index) == ["S1", "S2", "S3"]
        assert metadata["resource_urls"] == [first.url, second.url]

    def test_gene_builds_record_sidecars_but_not_junction_counts(self) -> None:
        count_res, metadata_res = _project_resources("SRP001", ["S1", "S2"])
        mm_res, rr_res = _junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(
            resources=[count_res, mm_res, metadata_res, rr_res]
        )
        _, _, _, _, metadata = bundle._prepare_experiment(
            genomic_unit="gene",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )
        assert metadata["resource_urls"] == [
            count_res.url,
            metadata_res.url,
            rr_res.url,
        ]


class TestStackCountsForJunctionGrouping:
    def test_interleaved_projects_are_keyed_by_their_own_sidecars(
        self,
    ) -> None:
        frames = {
            "SRP001": _rr_frame(),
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
            project: _junction_resources(
                project=project, samples=[f"{project}_S"], rr_frame=coordinates
            )
            for project, coordinates in frames.items()
        }
        (mm1, rr1), (mm2, rr2), (mm3, rr3) = pairs.values()
        bundle = r3_bundle.R3ResourceBundle(
            resources=[mm2, rr3, mm1, rr2, mm3, rr1]
        )
        out = bundle._stack_counts_for(
            genomic_unit="junction", join_policy="outer", autoload=False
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
        first = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/a.gz",
            loaded_data=_gene_counts(features=["G1", "G2"], samples=["S1"]),
            genomic_unit="gene",
            project="SRP001",
            **identity,
        )
        second = _mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/b.gz",
            loaded_data=_gene_counts(features=["G3", "G2"], samples=["S2"]),
            genomic_unit="gene",
            project="SRP002",
            **identity,
        )
        out = r3_bundle.R3ResourceBundle(
            resources=[first, second]
        )._stack_counts_for(
            genomic_unit="gene", join_policy="outer", autoload=False
        )
        assert list(out.index) == ["G1", "G2", "G3"]
        np.testing.assert_array_equal(
            out.to_numpy(), [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0]]
        )


class TestStackCountsForTables:
    """Validation and labels of the tables ``_stack_counts_for`` combines."""

    @staticmethod
    def _bundle(counts: Any, *, url: str = "http://example.com/g.gz") -> Any:
        res = _mock_resource(
            "count_files_gene_or_exon",
            url=url,
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
            organism="human",
        )
        return r3_bundle.R3ResourceBundle(resources=[res])

    @pytest.mark.parametrize("bad", [-1.0, np.nan, np.inf])
    def test_invalid_counts_are_rejected(self, bad: float) -> None:
        counts = _gene_counts()
        counts.iloc[0, 0] = bad
        with pytest.raises(
            ValueError,
            match=r"^Counts must be finite, non-missing and nonnegative\.$",
        ):
            self._bundle(counts)._stack_counts_for(
                genomic_unit="gene", autoload=False
            )

    def test_labels_become_text_without_touching_the_loaded_table(
        self,
    ) -> None:
        counts = pd.DataFrame(
            np.arange(4.0).reshape(2, 2), index=[7, 8], columns=[1, 2]
        )
        out = self._bundle(counts)._stack_counts_for(
            genomic_unit="gene", autoload=False
        )
        assert list(out.index) == ["7", "8"]
        assert list(out.columns) == ["1", "2"]
        assert list(counts.index) == [7, 8]
        assert list(counts.columns) == [1, 2]
        assert np.shares_memory(out.to_numpy(), counts.to_numpy())

    def test_missing_feature_identifiers_are_rejected(self) -> None:
        counts = _gene_counts()
        counts.index = pd.Index(["G1", np.nan], dtype=object)
        with pytest.raises(ValueError) as raised:
            self._bundle(counts)._stack_counts_for(
                genomic_unit="gene", autoload=False
            )
        assert str(raised.value) == (
            "Missing feature or sample identifiers in http://example.com/g.gz"
        )

    def test_error_messages_name_the_resource(self) -> None:
        url = "http://example.com/g.gz"
        repeated = _gene_counts(samples=["S1", "S1"])
        with pytest.raises(ValueError) as raised:
            self._bundle(repeated)._stack_counts_for(
                genomic_unit="gene", autoload=False
            )
        assert str(raised.value) == f"Duplicate sample identifiers in {url}"
        with pytest.raises(TypeError) as raised:
            self._bundle(np.zeros((2, 2)))._stack_counts_for(
                genomic_unit="gene", autoload=False
            )
        assert str(raised.value) == f"Loaded counts are not a DataFrame: {url}"
        unloaded = _mock_resource(
            "count_files_gene_or_exon",
            url=url,
            genomic_unit="gene",
            annotation_extension="G026",
            organism="human",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[unloaded])
        with pytest.raises(ValueError) as raised:
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)
        assert str(raised.value) == (
            f"Count resource is not loaded: {url}. "
            "Load it first or use autoload=True."
        )
        unloaded.load.side_effect = OSError("disk")
        with pytest.raises(OSError, match="disk"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=True)


class TestRowValues:
    """Per-sample loops read columns as ``iterrows()`` presented them."""

    def test_row_values_of_a_single_row_use_the_shared_dtype(self) -> None:
        frame = pd.DataFrame({"external_id": [12], "auc": [1.5]})
        assert r3_bundle._row_values(frame, "external_id").tolist() == [12.0]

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
        values = list(r3_bundle._row_values(frame, "x"))
        assert [type(v) for v in values] == [type(v) for v in expected]
        assert [str(v) for v in values] == [str(v) for v in expected]


def _reference_add_bigwig_urls(
    bundle: r3_bundle.R3ResourceBundle, samples: pd.DataFrame
) -> pd.DataFrame:
    """Return the original row-by-row ``_add_bigwig_urls`` result."""
    out = samples.copy()
    count_types = {"count_files_gene_or_exon", "count_files_junctions"}
    candidates = [
        res
        for res in bundle.resources
        if getattr(res.description, "resource_type", None) in count_types
    ]
    urls = []
    for _, row in out.iterrows():
        study = row.get("study")
        matching = [
            res
            for res in candidates
            if pd.notna(study)
            and r3_bundle._description_value(res, "project") == str(study)
        ]
        if (
            not matching
            and len({r3_bundle._project_key(res) for res in candidates}) == 1
        ):
            matching = candidates[:1]
        res = matching[0] if matching else None
        external = row.get("external_id")
        if res is None or pd.isna(external) or not str(external).strip():
            urls.append(None)
            continue
        org, source, project = r3_bundle._project_key(res)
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


class TestAddBigwigUrlsCharacterization:
    """Pin the BigWig URL column exactly, row by row."""

    @staticmethod
    def _multi_project_bundle() -> r3_bundle.R3ResourceBundle:
        mouse = _mock_resource(
            "count_files_gene_or_exon",
            organism=None,
            data_source="sra",
            project="SRP004",
        )

        return r3_bundle.R3ResourceBundle(
            resources=[
                _count_resource("SRP001"),
                _count_resource(
                    "SRP001",
                    genomic_unit="exon",
                    base_url="https://mirror-b.example/r3/",
                ),
                _mock_resource("metadata_files", project="SRP003"),
                _count_resource(
                    "SRP002",
                    organism="mouse",
                    data_source="gtex",
                    base_url="https://mirror-c.example/",
                ),
                mouse,
            ]
        )

    def test_missing_category_does_not_change_an_integer_id(self) -> None:
        bundle = r3_bundle.R3ResourceBundle([_count_resource("SRP001")])
        frame = pd.DataFrame(
            {"external_id": pd.Categorical([12, None]), "study": "SRP001"}
        )
        urls = bundle._add_bigwig_urls(frame)
        _assert_identical_frames(
            urls, _reference_add_bigwig_urls(bundle, frame)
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
        out = self._multi_project_bundle()._add_bigwig_urls(self._metadata())
        urls = out["BigWigURL"].tolist()
        assert urls[:2] == [
            "https://mirror-a.example/recount3/human/data_sources/sra/"
            "base_sums/01/SRP001/R1/sra.base_sums.SRP001_SRR1.ALL.bw",
            "https://mirror-c.example/mouse/data_sources/gtex/base_sums/"
            "02/SRP002/SR/gtex.base_sums.SRP002_SRR2.ALL.bw",
        ]
        # No count resource for SRP003; no study across several projects;
        # blank, empty or missing external IDs; SRP004 has no organism.
        assert all(pd.isna(url) for url in urls[2:])
        assert list(out.columns) == [
            "external_id",
            "study",
            "score",
            "BigWigURL",
        ]
        assert list(out.index) == [f"row{i}" for i in range(8)]

    def test_matches_the_reference(self) -> None:
        bundle = self._multi_project_bundle()
        _assert_identical_frames(
            bundle._add_bigwig_urls(self._metadata()),
            _reference_add_bigwig_urls(bundle, self._metadata()),
        )

    def test_a_single_project_supplies_samples_without_a_matching_study(
        self,
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                _count_resource("SRP001"),
                _count_resource("SRP001", genomic_unit="exon"),
            ]
        )
        frame = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2", "SRR3"],
                "study": pd.array([pd.NA, "SRP999", "SRP001"], dtype="string"),
            }
        )
        out = bundle._add_bigwig_urls(frame)
        assert all(
            url.endswith(f"SRP001_SRR{i}.ALL.bw")
            for i, url in enumerate(out["BigWigURL"], start=1)
        )
        _assert_identical_frames(out, _reference_add_bigwig_urls(bundle, frame))

    def test_without_a_study_column_only_a_single_project_resolves(
        self,
    ) -> None:
        frame = pd.DataFrame({"external_id": ["SRR1"]})
        single = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        multi = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001"), _count_resource("SRP002")]
        )
        assert single._add_bigwig_urls(frame)["BigWigURL"].iloc[0]
        assert pd.isna(multi._add_bigwig_urls(frame)["BigWigURL"].iloc[0])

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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        frame = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "RECOUNT_PROJECT.FILE_SOURCE": pd.Series(
                    [source], dtype=object
                ),
                "other.file_source": ["unused"],
            }
        )
        url = bundle._add_bigwig_urls(frame)["BigWigURL"].iloc[0]
        if expected is None:
            assert pd.isna(url)
        else:
            assert f"/data_sources/{expected}/" in url
            assert f"/{expected}.base_sums." in url
        _assert_identical_frames(
            bundle._add_bigwig_urls(frame),
            _reference_add_bigwig_urls(bundle, frame),
        )

    def test_identifiers_take_the_frames_common_row_dtype(self) -> None:
        """Rows are read at the dtype all columns share, as iterrows did.

        In an all-numeric frame that dtype is float, so an integer sample
        ID renders as ``12.0``; with any text column it stays ``12``.
        """
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        numeric = pd.DataFrame({"external_id": [11, 12], "study": [1.5, 2.5]})
        out = bundle._add_bigwig_urls(numeric)
        assert (
            out["BigWigURL"]
            .iloc[1]
            .endswith("/.0/sra.base_sums.SRP001_12.0.ALL.bw")
        )
        _assert_identical_frames(
            out, _reference_add_bigwig_urls(bundle, numeric)
        )
        mixed = numeric.assign(note=["a", "b"])
        out = bundle._add_bigwig_urls(mixed)
        assert (
            out["BigWigURL"]
            .iloc[1]
            .endswith("/12/sra.base_sums.SRP001_12.ALL.bw")
        )
        _assert_identical_frames(out, _reference_add_bigwig_urls(bundle, mixed))

    def test_an_empty_frame_gains_an_empty_column(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        frame = pd.DataFrame(
            {"external_id": pd.array([], dtype="string"), "score": []}
        )
        out = bundle._add_bigwig_urls(frame)
        assert list(out.columns) == ["external_id", "score", "BigWigURL"]
        _assert_identical_frames(out, _reference_add_bigwig_urls(bundle, frame))

    def test_the_input_is_copied_not_modified(self) -> None:
        bundle = self._multi_project_bundle()
        frame = self._metadata()
        before = frame.copy()
        out = bundle._add_bigwig_urls(frame)
        _assert_identical_frames(frame, before)
        out.loc["row0", "score"] = -1.0
        assert frame.loc["row0", "score"] == 0.0

    def test_a_non_text_column_label_fails_only_when_consulted(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        unreached = pd.DataFrame({"external_id": [pd.NA], 5: ["x"]})
        assert pd.isna(bundle._add_bigwig_urls(unreached)["BigWigURL"].iloc[0])
        reached = pd.DataFrame({"external_id": ["SRR1"], 5: ["x"]})
        with pytest.raises(AttributeError):
            bundle._add_bigwig_urls(reached)

    def test_each_resource_uses_its_own_configuration(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                _count_resource("SRP001"),
                _count_resource(
                    "SRP002", base_url="https://mirror-z.example/x/"
                ),
            ]
        )
        frame = pd.DataFrame(
            {"external_id": ["SRR1", "SRR2"], "study": ["SRP001", "SRP002"]}
        )
        urls = bundle._add_bigwig_urls(frame)["BigWigURL"].tolist()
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
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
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
        _assert_identical_frames(
            bundle._add_bigwig_urls(frame),
            _reference_add_bigwig_urls(bundle, frame),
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
        url = r3_bundle.R3ResourceBundle(
            resources=[junctions]
        )._add_bigwig_urls(frame)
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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                metadata,
                _count_resource("SRP001"),
                _count_resource("SRP002"),
            ]
        )
        frame = pd.DataFrame(
            {"external_id": ["SRR1", "SRR2"], "study": ["SRP003", "SRP001"]}
        )
        urls = bundle._add_bigwig_urls(frame)["BigWigURL"]
        assert pd.isna(urls.iloc[0])
        assert urls.iloc[1].endswith("SRP001_SRR2.ALL.bw")

    def test_a_missing_study_matches_no_project_name(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("nan"), _count_resource("SRP002")]
        )
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "study": [np.nan], "note": ["x"]}
        )
        assert pd.isna(bundle._add_bigwig_urls(frame)["BigWigURL"].iloc[0])

    def test_numeric_studies_match_projects_by_their_text(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("7"), _count_resource("SRP002")]
        )
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "study": [7], "note": ["x"]}
        )
        url = bundle._add_bigwig_urls(frame)["BigWigURL"].iloc[0]
        assert url.endswith("sra.base_sums.7_SRR1.ALL.bw")

    def test_only_slashes_are_trimmed_from_the_source(self) -> None:
        """A source is the last path component, other characters kept.

        An unknown source is an error, so trimming more than slashes from
        ``tcga_/`` would wrongly turn it into the valid ``tcga``.
        """
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_count_resource("SRP001")]
        )
        frame = pd.DataFrame(
            {"external_id": ["SRR1"], "file_source": ["s3://b/tcga_/"]}
        )
        with pytest.raises(ValueError, match="Invalid data_source: 'tcga_'"):
            bundle._add_bigwig_urls(frame)


class TestNormalizeSampleMetadataLookup:
    """Sample identifiers resolve to metadata rows exactly as before."""

    @staticmethod
    def _bundle(
        external: list[Any], rail: list[Any]
    ) -> r3_bundle.R3ResourceBundle:
        frame = pd.DataFrame(
            {
                "external_id": pd.array(external, dtype="string"),
                "rail_id": pd.array(rail, dtype="string"),
                "study": pd.array(["SRP001"] * len(external), dtype="string"),
                "value": np.arange(len(external), dtype=float),
            }
        )
        return r3_bundle.R3ResourceBundle(resources=[_metadata_resource(frame)])

    def test_the_first_conflict_in_row_order_is_reported(self) -> None:
        bundle = self._bundle(["X", "Y"], ["Y", "X"])
        with pytest.raises(
            ValueError, match=r"^Ambiguous sample identifier 'Y' in metadata\.$"
        ):
            bundle._normalize_sample_metadata(sample_ids=["X", "Y"])

    def test_a_rail_id_conflict_is_reported(self) -> None:
        bundle = self._bundle(["A", "C"], ["B", "A"])
        with pytest.raises(ValueError, match=r"identifier 'A'"):
            bundle._normalize_sample_metadata(sample_ids=["A", "C"])

    def test_one_row_may_use_the_same_identifier_twice(self) -> None:
        bundle = self._bundle(["Z", "W"], ["Z", "7"])
        out = bundle._normalize_sample_metadata(sample_ids=["7", "Z"])
        assert list(out.index) == ["7", "Z"]
        assert list(out["external_id"]) == ["W", "Z"]
        assert list(out["recount_qc.value"]) == [1.0, 0.0]

    def test_samples_resolve_through_either_identifier(self) -> None:
        bundle = self._bundle(["SRR1", "SRR2", "SRR3"], ["11", "12", "13"])
        out = bundle._normalize_sample_metadata(sample_ids=["13", "SRR1", "12"])
        assert list(out.index) == ["13", "SRR1", "12"]
        assert list(out["external_id"]) == ["SRR3", "SRR1", "SRR2"]
        assert list(out["rail_id"]) == ["13", "11", "12"]
        assert list(out["recount_qc.value"]) == [2.0, 0.0, 1.0]

    def test_missing_identifiers_are_never_matched(self) -> None:
        bundle = self._bundle(["SRR1", pd.NA], [pd.NA, "12"])
        out = bundle._normalize_sample_metadata(
            sample_ids=["SRR1", "12", "<NA>"], metadata_join="outer"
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
        bundle = r3_bundle.R3ResourceBundle(
            resources=[
                _metadata_resource(frames[0], project="SRP001"),
                _metadata_resource(frames[1], project="SRP002"),
            ]
        )
        with pytest.raises(ValueError, match=r"identifier 'SRR1'"):
            bundle._normalize_sample_metadata(sample_ids=["SRR1"])


class TestNormalizeSampleMetadataMessages:
    @staticmethod
    def _bundle(*tables: pd.DataFrame) -> r3_bundle.R3ResourceBundle:
        return r3_bundle.R3ResourceBundle(
            resources=[
                _metadata_resource(table, table_name=f"t{number}")
                for number, table in enumerate(tables)
            ]
        )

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
        bundle = self._bundle(self._table(["S1", "S2"], ["1", "2"]))
        with pytest.raises(
            ValueError,
            match=(
                r"^Metadata contains samples missing from the counts "
                r"matrix\.$"
            ),
        ):
            bundle._normalize_sample_metadata(sample_ids=["S1"])

    def test_matched_rows_without_external_ids(self) -> None:
        bundle = self._bundle(self._table([pd.NA], ["1"]))
        with pytest.raises(
            ValueError,
            match=r"^Matched metadata rows have missing external_id values\.$",
        ):
            bundle._normalize_sample_metadata(sample_ids=["1"])

    def test_an_inner_join_matching_nothing(self) -> None:
        bundle = self._bundle(
            self._table(["S1"], ["1"]), self._table(["S9"], ["9"])
        )
        with pytest.raises(ValueError) as raised:
            bundle._normalize_sample_metadata(sample_ids=["S1"])
        assert str(raised.value) == (
            "No count sample matched the merged sample metadata. The "
            "metadata tables for this project share no "
            "rail_id/external_id/study rows, so the inner join produced no "
            "samples. Check that the tables describe the same samples, or "
            "pass metadata_join='outer' to keep every count sample and leave "
            "the unmatched metadata missing."
        )

    def test_no_requested_samples_and_no_shared_rows_is_empty(self) -> None:
        bundle = self._bundle(
            self._table(["S1"], ["1"]), self._table(["S9"], ["9"])
        )
        out = bundle._normalize_sample_metadata(sample_ids=[])
        assert out.shape[0] == 0
        assert "external_id" in out.columns


class TestConstructionStaysLinear:
    """Guard the choices that keep SE/RSE construction linear in its data.

    Each test forbids the operation whose cost grows faster than the input:
    a sparse ``take`` expands a column to the full target length, pairwise
    unions rehash the growing union per project, per-project scans of the
    bundle are quadratic in projects, and ``iterrows`` builds every metadata
    column for every sample.
    """

    @staticmethod
    def _forbid(owner: Any, name: str) -> Any:
        def fail(*args: Any, **kwargs: Any) -> None:
            raise AssertionError(f"{name} must not be called here")

        return mock.patch.object(owner, name, fail)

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
        with self._forbid(pd.arrays.SparseArray, "take"):
            merged = {
                policy: r3_bundle._merge_count_frames(frames, policy)
                for policy in expected
            }
        for policy, want in expected.items():
            _assert_identical_frames(merged[policy], want)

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
        with self._forbid(pd.DataFrame.sparse, "to_coo"):
            merged = r3_bundle._merge_count_frames(frames, "inner")
        _assert_identical_frames(merged, expected)

    def test_the_outer_join_is_not_built_pairwise(self) -> None:
        frames = TestMergeCountFramesCharacterization._three_loader_frames()
        with self._forbid(pd.Index, "union"):
            out = r3_bundle._merge_count_frames(frames, "outer")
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
            self._forbid(pd.Index, "append"),
            mock.patch.object(
                r3_bundle,
                "_has_duplicate_features",
                wraps=r3_bundle._has_duplicate_features,
            ) as duplicate_check,
        ):
            joined = r3_bundle._join_feature_index(indexes, "outer")
        assert duplicate_check.call_count == 2
        pd.testing.assert_index_equal(joined, expected, exact=True)

    def test_projects_are_grouped_in_one_pass(self) -> None:
        resources = []
        for number in range(40):
            resources.extend(
                _project_resources(f"SRP{number:03d}", [f"S{number}"])
            )
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        calls = 0
        original = r3_bundle._project_key

        def counting(res: Any) -> Any:
            nonlocal calls
            calls += 1
            return original(res)

        with mock.patch.object(r3_bundle, "_project_key", counting):
            counts, *_ = bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )
        assert counts.shape[1] == 40
        # A scan of the bundle per project would make 40 * 80 calls.
        assert calls <= 10 * len(resources)

    def test_sample_loops_read_only_the_columns_they_need(self) -> None:
        bundle = TestAddBigwigUrlsCharacterization._multi_project_bundle()
        metadata = TestAddBigwigUrlsCharacterization._metadata()
        expected = _reference_add_bigwig_urls(bundle, metadata)
        lookup = TestNormalizeSampleMetadataLookup._bundle(
            ["SRR1", "SRR2"], ["11", "12"]
        )
        with self._forbid(pd.DataFrame, "iterrows"):
            urls = bundle._add_bigwig_urls(metadata)
            out = lookup._normalize_sample_metadata(sample_ids=["12", "SRR1"])
        _assert_identical_frames(urls, expected)
        assert list(out["external_id"]) == ["SRR2", "SRR1"]

    def test_dense_merges_skip_sparse_reindexing(self) -> None:
        first = _gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _gene_counts(features=["G2", "G3"], samples=["S2"])
        with mock.patch.object(
            r3_bundle, "_reindex_sparse_frame", side_effect=AssertionError
        ):
            out = r3_bundle._merge_count_frames([first, second], "outer")
        assert list(out.index) == ["G1", "G2", "G3"]


class TestCollectionBundle:
    def test_collection_downloads_study_files_and_custom_metadata(
        self, collection_mirror: pathlib.Path, tmp_path: pathlib.Path
    ) -> None:
        """Download collection files when a study metadata table is absent."""
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated", genomic_units="gene"
        )
        dest = tmp_path / "downloads"
        source = (
            collection_mirror / "human" / "data_sources" / "sra" / "metadata"
        )
        (source / "88/DRP004088/sra.recount_seq_qc.DRP004088.MD.gz").unlink()
        bundle.download(dest=dest, max_workers=2)
        assert (dest / "curated.custom.gz").is_file()
        assert (dest / "curated.recount_project.gz").is_file()
        assert (dest / "sra.gene_sums.SRP014565.G026.gz").is_file()
        assert (dest / "sra.gene_sums.DRP004088.G026.gz").is_file()
        assert (
            len(bundle.filter(resource_type="collection_metadata").resources)
            == 2
        )

    @pytest.mark.requires_biocpy
    @pytest.mark.parametrize(
        "unit,junction_exts",
        [("gene", ()), ("exon", ()), ("junction", ("MM", "RR"))],
    )
    def test_collection_experiment_uses_only_curated_samples(
        self,
        collection_mirror: pathlib.Path,
        unit: str,
        junction_exts: tuple[str, ...],
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated",
            genomic_units=(unit,),
            annotations=("G026",),
            junction_exts=junction_exts,
        )
        if unit == "gene":
            experiment = bundle.to_summarized_experiment(genomic_unit=unit)
        else:
            experiment = bundle.to_ranged_summarized_experiment(
                genomic_unit=unit
            )
        assert list(experiment.get_column_names()) == ["SRR527082", "DRR057224"]
        metadata = experiment.get_column_data()
        assert list(metadata["custom.group"]) == ["control", "case"]
        origins = experiment.get_metadata()["metadata_columns"]
        assert tuple(origins["custom.group"]) == ("custom", "group")
        assert tuple(origins["sra.sample_attributes"]) == (
            "sra",
            "sample_attributes",
        )
        assert "sra__sample_attributes" not in metadata.get_column_names()
        assert (
            experiment.get_metadata()["project_home"] == "collections/curated"
        )

    @pytest.mark.requires_biocpy
    @pytest.mark.parametrize("include_metadata", [True, False])
    def test_collection_membership_survives_missing_custom_metadata(
        self,
        collection_mirror: pathlib.Path,
        include_metadata: bool,
    ) -> None:
        metadata = collection_mirror / "human/collections/curated/metadata"
        (metadata / "curated.custom.gz").unlink()
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated",
            project="DRP004088",
            genomic_units="gene",
            include_metadata=include_metadata,
        )
        assert (bundle.organism, bundle.data_source, bundle.project) == (
            "human",
            "sra",
            "DRP004088",
        )
        assert bundle.samples() == ["DRR057224"]
        bundle.only_counts().load()
        bundle.only_metadata().load()
        experiment = bundle.to_summarized_experiment(
            genomic_unit="gene", metadata_join="outer", autoload=False
        )
        assert list(experiment.get_column_names()) == ["DRR057224"]
        assert any(
            url.endswith("curated.recount_project.gz")
            for url in experiment.get_metadata()["resource_urls"]
        )

    def test_collection_assembly_propagates_metadata_access_errors(
        self,
        local_config: r3_config.Config,
    ) -> None:
        custom = r3_resource.R3Resource.from_mapping(
            {
                "resource_type": "collection_metadata",
                "organism": "human",
                "collection": "curated",
                "table_name": "custom",
            },
            config=local_config,
        )
        failure = errors.DownloadError("Failed to download custom metadata")
        failure.__cause__ = urllib.error.HTTPError(
            custom.url, 403, "Forbidden", {}, None
        )
        with (
            mock.patch.object(
                r3_resource.R3Resource, "download", side_effect=failure
            ),
            pytest.raises(
                errors.DownloadError, match="Failed to download custom metadata"
            ),
        ):
            r3_bundle._load_optional_metadata(custom, autoload=True)

    @pytest.mark.requires_biocpy
    def test_collection_custom_rows_extend_only_membership(
        self,
        collection_mirror: pathlib.Path,
    ) -> None:
        custom = (
            collection_mirror
            / "human/collections/curated/metadata/curated.custom.gz"
        )
        with gzip.open(custom, "wt", encoding="utf-8") as handle:
            handle.write(
                "rail_id\texternal_id\tstudy\tgroup\n"
                "148551\tDRR057223\tDRP004088\toutside\n"
                "985131\t SRR527082 \tSRP014565\tcontrol\n"
            )
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated", genomic_units="gene"
        )
        experiment = bundle.to_summarized_experiment(genomic_unit="gene")
        assert list(experiment.get_column_names()) == ["SRR527082", "DRR057224"]
        first, second = experiment.get_column_data()["custom.group"]
        assert first == "control"
        assert pd.isna(second)

    @pytest.mark.requires_biocpy
    def test_two_collections_can_select_disjoint_samples_from_one_study(
        self,
        collection_mirror: pathlib.Path,
    ) -> None:
        other = collection_mirror / "human/collections/others/metadata"
        other.mkdir(parents=True)
        with gzip.open(
            other / "others.recount_project.gz", "wt", encoding="utf-8"
        ) as handle:
            handle.write(
                "rail_id\texternal_id\tproject\tfile_source\n"
                "148551\tDRR057223\tDRP004088\tdata_sources/sra\n"
            )
        options = {
            "project": "DRP004088",
            "genomic_units": "exon",
            "include_metadata": False,
        }
        curated = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated", **options
        )
        others = r3_bundle.R3ResourceBundle.discover_collection(
            collection="others", **options
        )
        bundle = r3_bundle.R3ResourceBundle(
            curated.resources + others.resources
        )
        assert (
            bundle.filter(collection="curated").resources
            == curated.filter(collection="curated").resources
        )
        filtered = bundle.filter(collection="curated")
        scoped = filtered.to_ranged_summarized_experiment(genomic_unit="exon")
        assert list(scoped.get_column_names()) == ["DRR057224"]
        experiment = bundle.to_ranged_summarized_experiment(genomic_unit="exon")
        assert list(experiment.get_column_names()) == ["DRR057224", "DRR057223"]
        assert experiment.get_metadata()["project_home"] == [
            "collections/curated",
            "collections/others",
        ]
        assert bundle.samples(
            organism="human", data_source="sra", project="DRP004088"
        ) == ["DRR057223", "DRR057224"]

    @pytest.mark.requires_biocpy
    def test_same_named_collections_keep_membership_on_their_mirrors(
        self,
        collection_mirror: pathlib.Path,
        local_config: r3_config.Config,
        tmp_path: pathlib.Path,
    ) -> None:
        other = tmp_path / "other-mirror"
        shutil.copytree(collection_mirror, other)
        membership = (
            other
            / "human/collections/curated/metadata/curated.recount_project.gz"
        )
        with gzip.open(membership, "wt", encoding="utf-8") as handle:
            handle.write(
                "rail_id\texternal_id\tproject\tfile_source\n"
                "148551\tDRR057223\tDRP004088\tdata_sources/sra\n"
            )
        options = {
            "collection": "curated",
            "project": "DRP004088",
            "genomic_units": "gene",
            "include_metadata": False,
        }
        original = r3_bundle.R3ResourceBundle.discover_collection(**options)
        second = r3_bundle.R3ResourceBundle.discover_collection(
            **options,
            config=dataclasses.replace(
                local_config, base_url=other.as_uri() + "/"
            ),
        )
        bundle = r3_bundle.R3ResourceBundle(
            original.resources + second.resources
        )
        experiment = bundle.to_summarized_experiment(genomic_unit="gene")
        assert list(experiment.get_column_names()) == ["DRR057224", "DRR057223"]
        urls = list(experiment.get_column_data()["BigWigURL"])
        assert urls[0].startswith(collection_mirror.as_uri() + "/")
        assert urls[1].startswith(other.as_uri() + "/")
        assert bundle.samples(
            organism="human", data_source="sra", project="DRP004088"
        ) == ["DRR057223", "DRR057224"]

    def test_collection_assembly_requires_membership_in_manifest(
        self,
        collection_mirror: pathlib.Path,
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated", genomic_units="gene"
        )
        with pytest.raises(
            ValueError, match="requires its membership resource"
        ):
            bundle.exclude_metadata()._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=True,
            )

    def test_collection_download_requires_membership_on_the_mirror(
        self,
        collection_mirror: pathlib.Path,
        tmp_path: pathlib.Path,
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated"
        )
        (
            collection_mirror
            / "human/collections/curated/metadata/curated.recount_project.gz"
        ).unlink()
        with pytest.raises(errors.DownloadError):
            bundle.download(dest=tmp_path / "downloads", cache="disable")

    @pytest.mark.parametrize(
        ("table_name", "content", "message"),
        [
            (
                "recount_project",
                "rail_id\texternal_id\tproject\tfile_source\n"
                "148552\tDRR057224\tDRP004088\tdata_sources/sra\n"
                "148552\tDRR057224\tDRP004088\tdata_sources/sra\n",
                "Duplicate collection sample keys",
            ),
            (
                "custom",
                "group\ncase\n",
                "Missing custom metadata keys",
            ),
        ],
    )
    def test_collection_assembly_rejects_invalid_sample_keys(
        self,
        collection_mirror: pathlib.Path,
        table_name: str,
        content: str,
        message: str,
    ) -> None:
        table = (
            collection_mirror
            / "human/collections/curated/metadata"
            / f"curated.{table_name}.gz"
        )
        with gzip.open(table, "wt", encoding="utf-8") as handle:
            handle.write(content)
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated"
        )
        with pytest.raises(ValueError, match=message):
            bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=True,
            )

    @pytest.mark.parametrize("autoload", [False, True])
    def test_collection_checks_membership_when_assembling_manifest(
        self,
        collection_mirror: pathlib.Path,
        autoload: bool,
    ) -> None:
        bundle = r3_bundle.R3ResourceBundle.discover_collection(
            collection="curated",
            genomic_units="gene",
            include_metadata=False,
        )
        (membership,) = bundle.only_metadata().resources
        counts = dataclasses.replace(
            bundle.only_counts().resources[0],
            description=_descriptions.R3ResourceDescription(
                "count_files_gene_or_exon",
                organism="human",
                data_source="sra",
                project="SRP009615",
                collection="curated",
                genomic_unit="gene",
                annotation_extension="G026",
            ),
            url=None,
        )
        rehydrated = r3_bundle.R3ResourceBundle(
            [dataclasses.replace(membership), counts]
        )
        message = (
            "No members in collection"
            if autoload
            else "membership is not loaded"
        )
        with pytest.raises(ValueError, match=message):
            rehydrated._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=autoload,
            )


def test_docstring_examples_run() -> None:

    results = doctest.testmod(r3_bundle, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0


@pytest.mark.parametrize(
    "value,expected",
    [
        ("gene", "gene"),
        ("exon", "exon"),
        ("junction", "junction"),
        ("GENE", "gene"),
        ("  Exon  ", "exon"),
        ("JUNCTION", "junction"),
    ],
)
def test_normalize_genomic_unit_valid_values(value: str, expected: str) -> None:
    """Valid genomic units are returned in lowercase / stripped."""
    result = r3_bundle._normalize_genomic_unit(value)
    assert result == expected


@pytest.mark.parametrize(
    "value",
    ["transcript", "intron", "", "  ", "gene_sums"],
)
def test_normalize_genomic_unit_invalid_raises(value: str) -> None:
    """Invalid genomic units raise ValueError."""
    with pytest.raises(ValueError, match="Invalid genomic_unit"):
        r3_bundle._normalize_genomic_unit(value)
