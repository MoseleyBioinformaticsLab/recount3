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
import gzip
import logging
import pathlib
from typing import Any
from unittest import mock

import numpy as np
import pandas as pd
import pytest

from recount3 import _descriptions
from recount3 import _download
from recount3 import _ranges
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from tests import _helpers

_EXON_GTF_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "annotations"
    / "exon_sums"
    / "human.exon_sums.G026.gtf.gz"
)
# Gene IDs from the first rows of the real trimmed GTF
_REAL_GENE_IDS = [
    "ENSG00000278704.1",
    "ENSG00000277400.1",
    "ENSG00000274847.1",
    "ENSG00000277428.1",
    "ENSG00000276256.1",
]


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


def _rr_resource(
    config: r3_config.Config, source: pathlib.Path
) -> r3_resource.R3Resource:
    """Return an unloaded RR resource for SRP001 that downloads ``source``."""
    return r3_resource.R3Resource(
        _descriptions.R3JunctionCounts(
            "count_files_junctions",
            organism="human",
            data_source="sra",
            project="SRP001",
            junction_type="ALL",
            junction_extension="RR",
        ),
        url=source.as_uri(),
        config=config,
    )


class TestParseGtfAttributes:
    def test_empty_series_returns_empty_frame(self) -> None:
        attrs = pd.Series([], dtype="object")
        result = _ranges._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)
        assert result.empty

    def test_no_matches_returns_empty_frame(self) -> None:
        attrs = pd.Series(["no kv pairs here"])
        result = _ranges._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)

    def test_parses_key_value_pairs(self) -> None:
        attrs = pd.Series(['gene_id "ENSG001"; transcript_id "ENST001"'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert "gene_id" in result.columns
        assert result["gene_id"].iloc[0] == "ENSG001"

    def test_multiple_rows(self) -> None:
        attrs = pd.Series(
            [
                'gene_id "ENSG001"; biotype "protein_coding"',
                'gene_id "ENSG002"; biotype "lncRNA"',
            ]
        )
        result = _ranges._parse_gtf_attributes(attrs)
        assert len(result) == 2
        assert result["gene_id"].iloc[1] == "ENSG002"

    def test_quoted_value_keeps_embedded_semicolon(self) -> None:
        """A quoted value is taken whole, as rtracklayer does."""
        attrs = pd.Series(['gene_id "A"; gene_name "has;semicolon";'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "has;semicolon"

    def test_quoted_value_with_separators_adds_no_columns(self) -> None:
        """The tail of a quoted value must not become its own attribute.

        Ending the value at a separator inside the quotes would leave
        ``c (d)"`` to be rescanned and parsed as ``c = (d)``, inventing a
        column that the annotation never declared.
        """
        attrs = pd.Series(['gene_id "A"; note "a, b; c (d)"; gene_name "N";'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert list(result.columns) == ["gene_id", "note", "gene_name"]
        assert result["note"].iloc[0] == "a, b; c (d)"
        assert result["gene_name"].iloc[0] == "N"

    def test_empty_quoted_value_is_empty_string(self) -> None:
        """``key ""`` is an empty value, not an absent attribute."""
        attrs = pd.Series(['gene_id "A"; gene_name "";'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == ""

    def test_unquoted_value_parsed(self) -> None:
        attrs = pd.Series(['gene_id "A"; level 2;'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["level"].iloc[0] == "2"

    def test_quoted_value_keeps_spaces(self) -> None:
        attrs = pd.Series(['gene_id "A"; gene_name "has space";'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "has space"

    def test_repeated_key_keeps_last_value(self) -> None:
        """Matches rtracklayer, which reports the final occurrence."""
        attrs = pd.Series(['gene_id "A"; tag "x"; tag "y";'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["tag"].iloc[0] == "y"

    def test_trailing_pair_without_semicolon(self) -> None:
        attrs = pd.Series(['gene_id "A"; gene_name "N"'])
        result = _ranges._parse_gtf_attributes(attrs)
        assert result["gene_name"].iloc[0] == "N"


class TestParseGtfAttributesExtractedEmpty:
    def test_non_matching_attrs_returns_empty_frame(self) -> None:
        attrs = pd.Series(["."])
        result = _ranges._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)

    def test_single_word_no_value_returns_empty(self) -> None:
        attrs = pd.Series(["justkey"])
        result = _ranges._parse_gtf_attributes(attrs)
        assert isinstance(result, pd.DataFrame)


class TestCoerceGtfPhase:
    def test_valid_phases(self) -> None:
        s = pd.Series(["0", "1", "2", ".", pd.NA])
        result = _ranges._coerce_gtf_phase_column(s)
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
            result = _ranges._coerce_gtf_phase_column(s)
        assert pd.isna(result.iloc[1])
        assert pd.isna(result.iloc[2])
        assert "unexpected values" in caplog.text

    def test_empty_string_becomes_na(self) -> None:
        s = pd.Series([""])
        result = _ranges._coerce_gtf_phase_column(s)
        assert pd.isna(result.iloc[0])


class TestCoerceGtfBpLength:
    def test_dot_score_preserves_missing_length(self) -> None:
        score = pd.Series([".", ".", "."])
        starts = pd.Series([1, 100, 200])
        ends = pd.Series([10, 110, 210])
        result = _ranges._coerce_gtf_bp_length(score, starts=starts, ends=ends)
        assert pd.isna(result.iloc[0])
        assert pd.isna(result.iloc[1])

    def test_score_matches_width_uses_score(self) -> None:
        starts = pd.Series([1, 1, 1])
        ends = pd.Series([10, 20, 30])
        widths = ends - starts + 1  # [10, 20, 30]
        score = widths.astype(str)
        result = _ranges._coerce_gtf_bp_length(score, starts=starts, ends=ends)
        assert int(result.iloc[0]) == 10

    def test_score_does_not_match_width(self) -> None:
        starts = pd.Series([1, 1])
        ends = pd.Series([10, 20])
        score = pd.Series(["999", "999"])
        result = _ranges._coerce_gtf_bp_length(score, starts=starts, ends=ends)
        assert int(result.iloc[0]) == 999
        assert int(result.iloc[1]) == 999

    def test_score_none_comparable(self) -> None:
        starts = pd.Series([5])
        ends = pd.Series([14])
        score = pd.Series(["."])
        result = _ranges._coerce_gtf_bp_length(score, starts=starts, ends=ends)
        assert pd.isna(result.iloc[0])


class TestStripEnsemblVersion:
    def test_strips_version_suffix(self) -> None:
        s = pd.Series(["ENSG00000001.12", "ENSG00000002.5"])
        result = _ranges._strip_ensembl_version(s)
        assert result.iloc[0] == "ENSG00000001"
        assert result.iloc[1] == "ENSG00000002"

    def test_no_suffix_unchanged(self) -> None:
        s = pd.Series(["ENSG00000001", "GENE_X"])
        result = _ranges._strip_ensembl_version(s)
        assert result.iloc[0] == "ENSG00000001"
        assert result.iloc[1] == "GENE_X"


class TestAlignRangesToFeatures:
    def test_missing_required_column_raises_value_error(self) -> None:
        ranges = pd.DataFrame({"feature_id": ["A"], "seqnames": ["chr1"]})
        with pytest.raises(ValueError, match="missing required columns"):
            _ranges._align_ranges_to_features(ranges, feature_ids=["A"])

    def test_exact_match_all_features(self) -> None:
        ranges = _minimal_ranges(["A", "B", "C"])
        result = _ranges._align_ranges_to_features(
            ranges, feature_ids=["A", "B", "C"]
        )
        assert list(result.index) == ["A", "B", "C"]
        assert result["seqnames"].iloc[0] == "chr1"

    def test_partial_missing_uses_version_stripped_fallback(self) -> None:
        ranges = _minimal_ranges(["ENSG001.1", "ENSG002.3"])
        result = _ranges._align_ranges_to_features(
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
            _ranges._align_ranges_to_features(ranges, feature_ids=["ENSG001"])

    def test_fallback_still_missing_returns_partial(self) -> None:
        ranges = _minimal_ranges(["ENSG001"])
        result = _ranges._align_ranges_to_features(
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
            result = _ranges._align_ranges_to_features(
                ranges, feature_ids=["ENSG001"]
            )
        assert result.loc["ENSG001", "seqnames"] == "chr1"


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
        out = _ranges._align_ranges_to_features(
            ranges, feature_ids=["G2", "G1", "G1"]
        )
        assert list(out.index) == ["G2", "G1", "G1"]
        assert list(out["starts"]) == [30, 10, 20]

    def test_differing_duplicate_counts_are_ambiguous(self) -> None:
        ranges = self._ranges(["G1", "G1"])
        with pytest.raises(
            errors.RangesCoverageError,
            match="Ambiguous duplicate feature occurrences",
        ):
            _ranges._align_ranges_to_features(ranges, feature_ids=["G1"])

    def test_unannotated_feature_alongside_duplicates_is_rejected(self) -> None:
        ranges = self._ranges(["G1", "G1"])
        with pytest.raises(
            errors.RangesCoverageError, match="Cannot match duplicate feature"
        ):
            _ranges._align_ranges_to_features(
                ranges, feature_ids=["G1", "G1", "G2"]
            )


class TestReadGtfDataframe:
    def test_reads_gene_gtf_gz(self) -> None:
        gtf = _ranges._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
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

        gtf = _ranges._read_gtf_dataframe(plain_path)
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

        gtf = _ranges._read_gtf_dataframe(path)

        assert gtf["attributes"].tolist() == attributes
        ranges = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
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
        gtf = _ranges._read_gtf_dataframe(path)

        assert gtf["strand"].tolist() == ["*", "+", "-", "*"]
        assert gtf["score"].tolist() == ["."] * 4
        assert gtf["frame"].tolist() == ["."] * 4
        ranges = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        _ranges._validate_coordinates(ranges)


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
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert result.empty

    def test_gene_with_gene_id(self) -> None:
        gtf = self._make_gtf([("gene", 'gene_id "ENSG001"', "chr1")])
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "ENSG001"

    def test_exon_with_recount_exon_id(self) -> None:
        gtf = self._make_gtf([("exon", 'recount_exon_id "RCE001"', "chr1")])
        result = _ranges._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "RCE001"

    def test_exon_with_exon_id_fallback(self) -> None:
        gtf = self._make_gtf([("exon", 'exon_id "EX001"', "chr1")])
        result = _ranges._ranges_from_gtf(gtf, feature_kind="exon")
        assert len(result) == 1
        assert str(result["feature_id"].iloc[0]) == "EX001"

    def test_exon_coord_fallback_when_no_id(self) -> None:
        gtf = self._make_gtf([("exon", 'biotype "pc"', "chr1")])
        result = _ranges._ranges_from_gtf(gtf, feature_kind="exon")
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
            result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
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
            _ranges._ranges_from_gtf(gtf, feature_kind="gene")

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
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert "level" in result.columns
        assert result["level"].dtype == pd.Int64Dtype()

    def test_reads_gene_gtf_gz(self) -> None:
        gtf = _ranges._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert not result.empty
        assert len(result) == 2000
        assert "seqnames" in result.columns
        assert "feature_id" in result.columns
        assert "ENSG00000278704.1" in result["feature_id"].values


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
        result = _ranges._ranges_from_gtf(gtf, feature_kind="exon")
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
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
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
        result = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert "gene_name" in result.columns


class TestClassifyRangesFailure:
    """The failure modes are told apart because the user's fix differs."""

    def test_unspecified_failure_does_not_imply_a_parse_error(self) -> None:
        assert (
            _ranges._classify_ranges_failure(errors.RangesError("unknown"))
            == "the annotation could not provide genomic ranges"
        )

    def test_download_failure_is_retrieval(self) -> None:
        assert (
            _ranges._classify_ranges_failure(
                errors.RangesRetrievalError("offline")
            )
            == "the annotation could not be retrieved"
        )

    def test_parse_failure_is_content(self) -> None:
        assert (
            _ranges._classify_ranges_failure(
                errors.RangesParseError("bad columns")
            )
            == "the annotation could not be parsed"
        )

    def test_uncovered_features_is_a_mismatch(self) -> None:
        assert (
            _ranges._classify_ranges_failure(
                errors.RangesCoverageError("missing")
            )
            == "the annotation does not cover every counted feature"
        )

    def test_nothing_to_read_is_reported_as_absent(self) -> None:
        assert (
            _ranges._classify_ranges_failure(errors.MissingRangesError("none"))
            == "no annotation providing genomic ranges was in the bundle"
        )

    def test_source_renames_the_subject_of_the_phrase(self) -> None:
        """Junction ranges come from an RR file, not from an annotation."""
        assert (
            _ranges._classify_ranges_failure(
                errors.RangesRetrievalError("boom"), source="RR coordinate file"
            )
            == "the RR coordinate file could not be retrieved"
        )

    def test_ranges_errors_still_read_as_value_errors(self) -> None:
        """Callers catching ValueError keep working across this split."""
        assert issubclass(errors.RangesCoverageError, ValueError)
        assert issubclass(errors.MissingRangesError, ValueError)
        assert issubclass(errors.RangesError, ValueError)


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
            _ranges._dedupe_ranges_on_feature_id(ranges)

    def test_no_duplicates_returns_unchanged(self) -> None:
        ranges = self._ranges(["A", "B"])
        result = _ranges._dedupe_ranges_on_feature_id(ranges)
        assert len(result) == 2

    def test_missing_coord_columns_raises(self) -> None:
        ranges = pd.DataFrame(
            {"feature_id": ["A", "A"], "seqnames": ["chr1", "chr2"]}
        )
        with pytest.raises(ValueError, match="missing one or more"):
            _ranges._dedupe_ranges_on_feature_id(ranges)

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
            result = _ranges._dedupe_ranges_on_feature_id(ranges)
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
            _ranges._dedupe_ranges_on_feature_id(ranges)


class TestModuleConstants:
    def test_gtf_attr_pair_re_matches(self) -> None:
        m = _ranges._GTF_ATTR_PAIR_RE.search('gene_id "ENSG001"')
        assert m is not None
        assert m.group(1) == "gene_id"
        assert m.group(2) == "ENSG001"

    def test_exon_id_re_matches(self) -> None:
        m = _ranges._EXON_ID_ATTR_RE.search('exon_id "E001"')
        assert m is not None
        assert m.group(1) == "E001"

    def test_recount_exon_id_re_matches(self) -> None:
        m = _ranges._RECOUNT_EXON_ID_ATTR_RE.search('recount_exon_id "RCE001"')
        assert m is not None
        assert m.group(1) == "RCE001"


class TestRealGtfFixtureIntegration:
    """Integration tests using the real (trimmed) GTF fixture files.

    These tests confirm that the trimmed fixture GTFs contain valid data and
    that the full GTF-parsing pipeline produces correct results against real
    GENCODE v26 annotation content.
    """

    def test_gene_gtf_has_correct_row_count(self) -> None:
        gtf = _ranges._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        assert len(gtf) == 2000
        assert set(gtf["feature"].unique()) == {"gene"}

    def test_exon_gtf_has_correct_row_count(self) -> None:
        gtf = _ranges._read_gtf_dataframe(_EXON_GTF_GZ)
        assert len(gtf) == 3000
        assert "exon" in gtf["feature"].unique()

    def test_gene_gtf_attributes_parsed(self) -> None:
        """Real GTF has gene_id, gene_type, gene_name, level attributes."""
        gtf = _ranges._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        ranges = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        assert not ranges.empty
        assert len(ranges) == 2000
        assert "gene_name" in ranges.columns
        assert "gene_type" in ranges.columns
        assert "level" in ranges.columns
        assert ranges["level"].dtype == pd.Int64Dtype()

    def test_gene_gtf_versioned_ensembl_ids(self) -> None:
        """Real IDs like ENSG00000278704.1 are preserved (not stripped)."""
        gtf = _ranges._read_gtf_dataframe(_helpers.GENE_GTF_GZ)
        ranges = _ranges._ranges_from_gtf(gtf, feature_kind="gene")
        for gene_id in _REAL_GENE_IDS:
            assert (
                gene_id in ranges["feature_id"].values
            ), f"{gene_id} not found in GTF ranges"

    def test_exon_gtf_recount_exon_id_parsed(self) -> None:
        """Exon GTF uses recount_exon_id as the feature_id."""
        gtf = _ranges._read_gtf_dataframe(_EXON_GTF_GZ)
        ranges = _ranges._ranges_from_gtf(gtf, feature_kind="exon")
        assert not ranges.empty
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
        assert rse.shape[0] == 5
        assert rse.shape[1] == 3
        assert list(rse.colnames) == ["SRR001", "SRR002", "SRR003"]  # type: ignore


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
            _ranges._validate_coordinates(self._frame(starts=[10.5]))

    def test_starts_below_one_are_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive inclusive intervals"):
            _ranges._validate_coordinates(self._frame(starts=[0]))

    def test_end_before_start_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive inclusive intervals"):
            _ranges._validate_coordinates(self._frame(starts=[20], ends=[10]))

    def test_unknown_strand_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="Invalid genomic strand"):
            _ranges._validate_coordinates(self._frame(strand=["?"]))


class TestJunctionRanges:
    @pytest.mark.parametrize("multiple", [True, False])
    @pytest.mark.parametrize(
        "failure", [errors.RangesParseError, errors.RangesRetrievalError]
    )
    @pytest.mark.usefixtures("mock_biocpy_check")
    def test_sidecar_failure(self, local_config, tmp_path, multiple, failure):
        mm_res, _ = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        path = tmp_path / "broken.RR.gz"
        if failure is errors.RangesParseError:
            path.write_bytes(b"corrupt gzip")
        resources = [mm_res, _rr_resource(local_config, path)]
        if multiple:
            resources.extend(
                _helpers.junction_resources(
                    project="SRP002",
                    samples=["S2"],
                    rr_frame=_helpers.rr_frame(),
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
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S2"], rr_frame=_helpers.rr_frame()
        )
        resources = [mm1, rr1, mm2, rr2]
        with pytest.raises(
            errors.CompatibilityError,
            match="needs its own project and RR sidecar",
        ):
            _ranges._junction_ranges(
                resources, mm1.get_loaded(), autoload=False
            )

    def test_autoload_downloads_and_loads_the_sidecar(
        self, local_config: r3_config.Config, tmp_path: pathlib.Path
    ) -> None:
        source = tmp_path / "jxn.RR.gz"
        _helpers.rr_frame().to_csv(source, sep="\t", index=False)
        mm_res, _ = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        rr_res = _rr_resource(local_config, source)
        resources = [mm_res, rr_res]

        ranges = _ranges._junction_ranges(
            resources, mm_res.get_loaded(), autoload=True
        )

        assert list(ranges.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        pd.testing.assert_frame_equal(rr_res.get_loaded(), _helpers.rr_frame())

    def test_cached_sidecar_is_read_without_side_effects(
        self, local_config: r3_config.Config, tmp_path: pathlib.Path
    ) -> None:
        source = tmp_path / "jxn.RR.gz"
        _helpers.rr_frame().to_csv(source, sep="\t", index=False)
        mm_res, _ = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        rr_res = _rr_resource(local_config, source)
        _helpers.seed_resource_cache(rr_res, source)
        resources = [mm_res, rr_res]

        with mock.patch.object(_download, "http_open") as http_open:
            ranges = _ranges._junction_ranges(
                resources, mm_res.get_loaded(), autoload=False
            )

        assert list(ranges.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        assert not rr_res.is_loaded()
        http_open.assert_not_called()

    def test_uncached_sidecar_is_not_downloaded_without_autoload(
        self, local_config: r3_config.Config, tmp_path: pathlib.Path
    ) -> None:
        mm_res, _ = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        rr_res = _rr_resource(local_config, tmp_path / "jxn.RR.gz")
        resources = [mm_res, rr_res]
        with mock.patch.object(_download, "http_open") as http_open:
            with pytest.raises(errors.RangesRetrievalError, match="not cached"):
                _ranges._junction_ranges(
                    resources, mm_res.get_loaded(), autoload=False
                )
        http_open.assert_not_called()

    @pytest.mark.parametrize(
        "failure", [errors.CacheError, errors.ConfigurationError, RuntimeError]
    )
    def test_unexpected_sidecar_failure_propagates(
        self, failure: type[Exception]
    ) -> None:
        mm_res, rr_res = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        rr_res._load_junction_ranges.side_effect = failure("lookup")
        resources = [mm_res, rr_res]
        with pytest.raises(failure, match="lookup"):
            _ranges._junction_ranges(
                resources, mm_res.get_loaded(), autoload=True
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
        mm_res, rr_res = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=duplicated
        )
        resources = [mm_res, rr_res]
        with pytest.raises(
            errors.RangesCoverageError, match="duplicate junction coordinates"
        ):
            _ranges._junction_ranges(
                resources, mm_res.get_loaded(), autoload=False
            )


def test_docstring_examples_run() -> None:
    results = doctest.testmod(_ranges, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0
