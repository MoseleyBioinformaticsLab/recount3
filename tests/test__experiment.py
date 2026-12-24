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

from recount3 import _experiment
from recount3 import _optional
from recount3 import _selection
from recount3 import errors
from tests import _helpers


class TestMakeUniqueNames:
    def test_no_duplicates(self) -> None:
        assert _experiment._make_unique_names(["a", "b", "c"]) == [
            "a",
            "b",
            "c",
        ]

    def test_duplicates_suffixed(self) -> None:
        result = _experiment._make_unique_names(["a", "b", "a"])
        assert result == ["a", "b", "a__dup2"]

    def test_triple_duplicates(self) -> None:
        result = _experiment._make_unique_names(["x", "x", "x"])
        assert result == ["x", "x__dup2", "x__dup3"]

    def test_empty_list(self) -> None:
        assert _experiment._make_unique_names([]) == []

    def test_custom_suffix(self) -> None:
        result = _experiment._make_unique_names(["a", "a"], suffix="_copy")
        assert result == ["a", "a_copy2"]


class TestMakeUniqueNamesSuffixCollision:
    def test_generated_suffix_skips_a_real_feature_name(self) -> None:
        assert _experiment._make_unique_names(["a", "a", "a__dup2"]) == [
            "a",
            "a__dup3",
            "a__dup2",
        ]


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
            result = _experiment._to_genomic_ranges(ranges)
        assert result is gr.set_names.return_value
        pd.testing.assert_frame_equal(
            gr_cls.from_pandas.call_args.args[0],
            ranges.reset_index(drop=True),
        )


class TestNumericAssayValidation:
    def test_sparse_counts_need_a_zero_fill_value(self) -> None:
        counts = pd.DataFrame(
            {"s1": pd.arrays.SparseArray([1.0, 2.0], fill_value=1.0)},
            index=["g1", "g2"],
        )
        with pytest.raises(ValueError, match="zero fill values"):
            _experiment._numeric_assay(counts)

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
            _experiment._numeric_assay(counts)

    def test_negative_counts_are_rejected(self) -> None:
        counts = pd.DataFrame({"s1": [1.0, -2.0]}, index=["g1", "g2"])
        with pytest.raises(ValueError, match="negative counts"):
            _experiment._numeric_assay(counts)


class TestNumericAssaySparseStorage:
    def test_all_sparse_counts_stay_a_sparse_matrix(self) -> None:
        counts = pd.DataFrame(
            {
                "S1": pd.arrays.SparseArray([0.0, 2.0], fill_value=0.0),
                "S2": pd.arrays.SparseArray([3.0, 0.0], fill_value=0.0),
            },
            index=["G1", "G2"],
        )
        matrix = _experiment._numeric_assay(counts)
        assert sparse.issparse(matrix)
        np.testing.assert_array_equal(
            matrix.toarray(), [[0.0, 3.0], [2.0, 0.0]]
        )


@pytest.mark.requires_biocpy
class TestExperimentFrameAlignment:
    def test_rows_are_reordered_to_match_the_assay(self) -> None:
        frame = pd.DataFrame({"score": [2.0, 1.0]}, index=["s2", "s1"])
        out = _experiment._experiment_frame(frame, ["s1", "s2"], "column_data")
        assert list(out.get_column("score")) == [1.0, 2.0]
        assert list(out.get_row_names()) == ["s1", "s2"]


class TestExperimentFrameMismatch:
    def test_length_mismatch_names_both_dimensions(self) -> None:
        frame = pd.DataFrame({"a": [1]})
        with pytest.raises(
            ValueError, match=r"column_data length 1 != assay dimension 2"
        ):
            _experiment._experiment_frame(frame, ["s1", "s2"], "column_data")

    def test_unrelated_identifiers_are_rejected(self) -> None:
        frame = pd.DataFrame({"a": [1, 2]}, index=["x", "y"])
        with pytest.raises(
            ValueError, match="row_data identifiers do not match"
        ):
            _experiment._experiment_frame(frame, ["s1", "s2"], "row_data")


@pytest.mark.requires_biocpy
class TestConstructSummarizedExperiment:
    def test_raises_if_not_2d(self) -> None:
        counts = pd.DataFrame({"a": [1, 2]}).iloc[:, 0]
        with pytest.raises((ValueError, AttributeError)):
            _experiment._construct_summarized_experiment(
                counts=counts,  # type: ignore[arg-type]
                row_data=pd.DataFrame(),
                column_data=pd.DataFrame(),
                assay_name="counts",
            )

    def test_empty_assay_is_valid(self) -> None:
        result = _experiment._construct_summarized_experiment(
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
            _experiment._construct_summarized_experiment(
                counts=counts,
                row_data=row_data,
                column_data=column_data,
                assay_name="counts",
            )

    def test_valid_construction(self) -> None:
        counts = _helpers.gene_counts()
        row_data = pd.DataFrame({"gene_name": ["g1", "g2"]})
        column_data = pd.DataFrame({"sample": ["s1", "s2"]})
        se = _experiment._construct_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            assay_name="raw_counts",
        )
        assert se is not None

    def test_metadata_passed_through(self) -> None:
        counts = _helpers.gene_counts()
        row_data = pd.DataFrame({"a": [1, 2]})
        column_data = pd.DataFrame({"b": ["x", "y"]})
        se = _experiment._construct_summarized_experiment(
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
            _experiment._construct_ranged_summarized_experiment(
                counts=counts,  # type: ignore[arg-type]
                row_data=pd.DataFrame(),
                column_data=pd.DataFrame(),
                ranges=pd.DataFrame(),
                assay_name="raw",
            )

    def test_empty_assay_is_valid_with_empty_ranges(self) -> None:
        result = _experiment._construct_ranged_summarized_experiment(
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
        counts = _helpers.gene_counts()
        ranges = pd.DataFrame({"seqnames": ["chr1", "chr1"]})
        with pytest.raises(ValueError, match="missing required columns"):
            _experiment._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_raises_ranges_length_mismatch(self) -> None:
        counts = _helpers.gene_counts()
        ranges = self._ranges(1)
        with pytest.raises(ValueError, match="Range table length"):
            _experiment._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_raises_missing_coordinate_values(self) -> None:
        counts = _helpers.gene_counts()
        ranges = pd.DataFrame(
            {
                "seqnames": [pd.NA, "chr1"],
                "starts": [1, 2],
                "ends": [10, 20],
                "strand": ["+", "+"],
            }
        )
        with pytest.raises(ValueError, match="missing values"):
            _experiment._construct_ranged_summarized_experiment(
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
            _experiment._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x"]}),
                ranges=ranges,
                assay_name="raw",
            )

    def test_valid_construction(self) -> None:
        counts = _helpers.gene_counts()
        ranges = self._ranges(2)
        rse = _experiment._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw_counts",
        )
        assert rse is not None

    def test_metadata_passed_through(self) -> None:
        counts = _helpers.gene_counts()
        ranges = self._ranges(2)
        rse = _experiment._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw",
            metadata={"project": "SRP001"},
        )
        assert rse is not None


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
        counts = _helpers.gene_counts()
        ranges = self._ranges(["ENSG0002", "ENSG0001"])
        rse = _experiment._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=pd.DataFrame({"a": [1, 2]}),
            column_data=pd.DataFrame({"b": ["x", "y"]}),
            ranges=ranges,
            assay_name="raw",
        )
        assert list(rse.get_row_ranges().get_start()) == [20, 10]

    def test_ranges_identifiers_must_match_the_assay(self) -> None:
        counts = _helpers.gene_counts()
        ranges = self._ranges(["other1", "other2"])
        with pytest.raises(ValueError, match="Range identifiers do not match"):
            _experiment._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )


class TestPrepareExperimentValidation:
    def test_rejects_an_unknown_metadata_join(self) -> None:
        resources = []
        with pytest.raises(ValueError, match="metadata_join must be"):
            _experiment._prepare_experiment(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="left",
                autoload=False,
            )

    def test_requires_count_resources(self) -> None:
        resources = [_helpers.mock_resource("metadata_files")]
        with pytest.raises(
            ValueError, match="No count-file resources available"
        ):
            _experiment._prepare_experiment(
                resources,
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
        counts = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
            **project,
        )
        metadata = _helpers.mock_resource(
            "metadata_files", table_name="recount_qc", **project
        )
        resources = [counts, metadata]
        with pytest.raises(ValueError, match="Metadata resource is not loaded"):
            _experiment._prepare_experiment(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )

    def test_samples_shared_between_projects_are_rejected(self) -> None:
        resources = [
            _helpers.mock_resource(
                "count_files_gene_or_exon",
                url=f"http://example.com/{project}.gz",
                loaded_data=_helpers.gene_counts(),
                genomic_unit="gene",
                annotation_extension="G026",
                organism="human",
                data_source="sra",
                project=project,
            )
            for project in ("SRP001", "SRP002")
        ]
        with pytest.raises(
            ValueError,
            match="Duplicate sample identifiers across selected count",
        ):
            _experiment._prepare_experiment(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )


class TestPrepareExperimentAssembly:
    _PROJECT = {
        "organism": "human",
        "data_source": "sra",
        "project": "SRP001",
    }

    def test_mixed_annotation_builds_are_rejected(self) -> None:
        resources = [
            _helpers.mock_resource(
                "count_files_gene_or_exon",
                url=f"http://example.com/{ext}.gz",
                loaded_data=_helpers.gene_counts(),
                genomic_unit="gene",
                annotation_extension=ext,
                **self._PROJECT,
            )
            for ext in ("G026", "G029")
        ]
        with pytest.raises(
            errors.CompatibilityError, match="Ambiguous annotation, organism"
        ):
            _experiment._prepare_experiment(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )

    def test_already_loaded_metadata_is_merged_without_reloading(self) -> None:
        counts = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/gene.gz",
            loaded_data=_helpers.gene_counts(),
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
        metadata_res = _helpers.metadata_resource(meta_frame, **self._PROJECT)
        resources = [counts, metadata_res]

        _, _, col, ranges, metadata = _experiment._prepare_experiment(
            resources,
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
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_helpers.rr_frame()
        )
        resources = [mm1, rr1, mm2, rr2]

        counts, _, _, ranges, metadata = _experiment._prepare_experiment(
            resources,
            genomic_unit="junction",
            annotation_extension=None,
            join_policy="inner",
            metadata_join="inner",
            autoload=False,
        )

        coordinates = ["chr1:1-100:+", "chr1:200-300:-"]
        assert list(counts.index) == coordinates
        assert list(counts.columns) == ["S1", "S2", "S3", "S4"]
        assert list(ranges.index) == coordinates
        assert metadata["jxn_format"] == "ALL"


def _project_resources(
    project: str,
    samples: list[str],
    *,
    tables: tuple[str, ...] = ("recount_qc",),
    features: list[str] | None = None,
) -> list[mock.MagicMock]:
    """Return a loaded gene-count resource and metadata tables for a project."""
    identity = {"organism": "human", "data_source": "sra", "project": project}
    counts = _helpers.mock_resource(
        "count_files_gene_or_exon",
        url=f"http://example.com/{project}.gene.gz",
        loaded_data=_helpers.gene_counts(features=features, samples=samples),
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
        res = _helpers.metadata_resource(frame, table_name=table, **identity)
        res.url = f"http://example.com/{project}.{table}.MD.gz"
        tables_out.append(res)
    return [counts, *tables_out]


class TestPrepareExperimentProjectGrouping:
    """Projects are grouped by identity in first-seen order."""

    @staticmethod
    def _interleaved_resources() -> tuple[list[Any], list[str]]:
        a_counts, a_qc, a_sra = _project_resources(
            "SRP00A", ["A1", "A2"], tables=("recount_qc", "sra")
        )
        b_counts, b_qc = _project_resources("SRP00B", ["B1"])
        c_counts, c_qc = _project_resources("SRP00C", ["C1", "C2", "C3"])
        unrelated = _helpers.mock_resource(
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
        return resources, expected_urls

    def test_interleaved_projects_keep_first_seen_order(self) -> None:
        resources, expected_urls = self._interleaved_resources()
        counts, rows, col, ranges, metadata = _experiment._prepare_experiment(
            resources,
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
        resources, _ = self._interleaved_resources()
        _, _, col, _, metadata = _experiment._prepare_experiment(
            resources,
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
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1"], rr_frame=_helpers.rr_frame()
        )
        other = pd.DataFrame(
            {
                "chromosome": ["chr2", "chr1"],
                "start": [5, 1],
                "end": [50, 100],
                "strand": ["+", "+"],
            }
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S2"], rr_frame=other
        )
        resources = [rr2, mm1, mm2, rr1]
        counts, _, _, ranges, metadata = _experiment._prepare_experiment(
            resources,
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
        first = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/part1.gz",
            loaded_data=_helpers.gene_counts(samples=["S1", "S2"]),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._IDENTITY,
        )
        second = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/part2.gz",
            loaded_data=_helpers.gene_counts(samples=["S3"]),
            genomic_unit="gene",
            annotation_extension="G026",
            **self._IDENTITY,
        )
        resources = [first, second]
        counts, _, col, _, metadata = _experiment._prepare_experiment(
            resources,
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
        mm_res, rr_res = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        resources = [count_res, mm_res, metadata_res, rr_res]
        _, _, _, _, metadata = _experiment._prepare_experiment(
            resources,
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


class TestPrepareExperimentStaysLinear:
    """Guard the grouping that keeps preparation linear in the projects."""

    def test_projects_are_grouped_in_one_pass(self) -> None:
        resources = []
        for number in range(40):
            resources.extend(
                _project_resources(f"SRP{number:03d}", [f"S{number}"])
            )
        calls = 0
        original = _selection._project_key

        def counting(res: Any) -> Any:
            nonlocal calls
            calls += 1
            return original(res)

        with mock.patch.object(_selection, "_project_key", counting):
            counts, *_ = _experiment._prepare_experiment(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )
        assert counts.shape[1] == 40
        assert calls <= 10 * len(resources)


def test_docstring_examples_run() -> None:
    results = doctest.testmod(_experiment, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0
