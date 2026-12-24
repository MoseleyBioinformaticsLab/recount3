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

import doctest
import inspect
import logging
import pathlib
import re
from unittest import mock

import numpy as np
import pandas as pd
import pytest

from recount3 import _optional
from recount3 import compute
from recount3 import se
from tests import _helpers


class _NoPandasBiocFrame:
    """BiocFrame whose to_pandas() method is absent."""


class _MockSEWithBadColData(_helpers.MockSE):
    @property
    def column_data(self) -> _NoPandasBiocFrame:
        return _NoPandasBiocFrame()


def _patch_biocpy() -> mock._patch:
    return mock.patch.multiple(
        _optional,
        get_biocframe_class=mock.DEFAULT,
        get_summarizedexperiment_class=mock.DEFAULT,
        get_ranged_summarizedexperiment_class=mock.DEFAULT,
    )


class TestResolveSraAttributesColumn:
    @pytest.mark.parametrize(
        "columns, requested, expected",
        [
            pytest.param(
                ["other", "sra.sample_attributes"],
                "sra.sample_attributes",
                "sra.sample_attributes",
                id="exact",
            ),
            pytest.param(
                ["sra__sample_attributes"],
                "sra.sample_attributes",
                "sra__sample_attributes",
                id="dotted-request",
            ),
            pytest.param(
                ["sra.sample_attributes"],
                "sra__sample_attributes",
                "sra.sample_attributes",
                id="legacy-request",
            ),
        ],
    )
    def test_resolves_actual_column_name(
        self, columns: list[str], requested: str, expected: str
    ) -> None:
        assert se._resolve_sra_attributes_column(columns, requested) == expected

    def test_no_match_returns_none(self) -> None:
        assert (
            se._resolve_sra_attributes_column(
                ["unrelated"], "sra__sample_attributes"
            )
            is None
        )


class TestExpandSraAttributesDf:
    def test_missing_column_returns_copy(self) -> None:
        samples = pd.DataFrame({"a": [1, 2]})
        result = se._expand_sra_attributes_frame(samples)
        assert list(result.columns) == ["a"]
        assert result is not samples  # copy

    def test_empty_dataframe_returns_copy(self) -> None:
        """Empty DataFrame -> `rows` list stays empty -> early return."""
        samples = pd.DataFrame(
            {"sra.sample_attributes": pd.Series([], dtype=str)}
        )
        result = se._expand_sra_attributes_frame(samples)
        assert list(result.columns) == ["sra.sample_attributes"]
        assert len(result) == 0

    def test_non_string_value_produces_empty_row(self) -> None:
        """Non-string cell (e.g., NaN) produces an empty attribute dict."""
        samples = pd.DataFrame({"sra.sample_attributes": [float("nan")]})
        result = se._expand_sra_attributes_frame(samples)
        assert set(result.columns) == {"sra.sample_attributes"}

    def test_empty_string_value_produces_empty_row(self) -> None:
        samples = pd.DataFrame({"sra.sample_attributes": [""]})
        result = se._expand_sra_attributes_frame(samples)
        assert set(result.columns) == {"sra.sample_attributes"}

    def test_basic_parsing(self) -> None:
        attrs = "age;;30|disease;;Control|tissue;;Brain"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute.age" in result.columns
        assert result["sra_attribute.age"].iloc[0] == "30"
        assert result["sra_attribute.disease"].iloc[0] == "Control"
        assert result["sra_attribute.tissue"].iloc[0] == "Brain"

    def test_entry_without_double_semicolon_skipped(self) -> None:
        """Entries lacking ';;' separator are silently dropped."""
        attrs = "age;;30|no_separator_here|tissue;;Brain"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute.no_separator_here" not in result.columns

    def test_empty_entry_in_pipe_split_skipped(self) -> None:
        """Empty string produced by trailing/double pipes is dropped."""
        attrs = "age;;30||tissue;;Brain"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute.age" in result.columns
        assert "sra_attribute.tissue" in result.columns

    def test_empty_key_after_strip_skipped(self) -> None:
        """Key that is blank after stripping ';;' is discarded."""
        attrs = " ;;value1|age;;30"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute." not in [c for c in result.columns]
        assert "sra_attribute.age" in result.columns

    def test_spaces_in_key_replaced_by_underscore(self) -> None:
        attrs = "cell type;;neuron"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute.cell_type" in result.columns
        assert result["sra_attribute.cell_type"].iloc[0] == "neuron"

    def test_value_with_double_semicolon_uses_first_split_only(self) -> None:
        """Value may itself contain ';;'; only the first split matters."""
        attrs = "key;;val;;extra"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert result["sra_attribute.key"].iloc[0] == "val;;extra"

    def test_original_column_preserved(self) -> None:
        attrs = "age;;25"
        samples = pd.DataFrame({"sra.sample_attributes": [attrs]})
        result = se._expand_sra_attributes_frame(samples)
        assert "sra.sample_attributes" in result.columns
        assert result["sra.sample_attributes"].iloc[0] == attrs

    def test_custom_column_and_prefix(self) -> None:
        samples = pd.DataFrame({"my_col": ["x;;1|y;;2"]})
        result = se._expand_sra_attributes_frame(
            samples,
            sra_attributes_column="my_col",
            attribute_column_prefix="attr.",
        )
        assert "attr.x" in result.columns
        assert result["attr.x"].iloc[0] == "1"

    def test_multiple_rows(self) -> None:
        samples = pd.DataFrame(
            {
                "sra.sample_attributes": [
                    "age;;30|disease;;Cancer",
                    "age;;45|disease;;Control",
                ]
            }
        )
        result = se._expand_sra_attributes_frame(samples)
        assert result["sra_attribute.age"].tolist() == ["30", "45"]
        assert result["sra_attribute.disease"].tolist() == ["Cancer", "Control"]

    def test_index_preserved(self) -> None:
        samples = pd.DataFrame(
            {"sra.sample_attributes": ["age;;30"]}, index=["custom_idx"]
        )
        result = se._expand_sra_attributes_frame(samples)
        assert list(result.index) == ["custom_idx"]

    def test_legacy_column_auto_detected(self) -> None:
        """The dotted default also expands legacy metadata."""
        samples = pd.DataFrame(
            {"sra__sample_attributes": ["age;;30|disease;;Cancer"]}
        )
        result = se._expand_sra_attributes_frame(samples)
        assert "sra_attribute.age" in result.columns
        assert "sra_attribute.disease" in result.columns
        assert "sra__sample_attributes" in result.columns

    def test_explicit_legacy_request_resolves_to_dotted(self) -> None:
        """Find the dotted column when the legacy name is requested."""
        samples = pd.DataFrame({"sra.sample_attributes": ["age;;42"]})
        result = se._expand_sra_attributes_frame(
            samples, sra_attributes_column="sra__sample_attributes"
        )
        assert result["sra_attribute.age"].iloc[0] == "42"


class TestResolveAnnotationExtension:
    """Tests for the private _resolve_annotation_extension helper."""

    def test_junction_unit_returns_none(self) -> None:
        result = se._resolve_annotation_extension(
            organism="human",
            genomic_unit="junction",
            annotation_label=None,
            annotation_extension=None,
        )
        assert result is None

    def test_explicit_extension_wins(self) -> None:
        result = se._resolve_annotation_extension(
            organism="human",
            genomic_unit="gene",
            annotation_label="gencode_v26",
            annotation_extension="  G029  ",
        )
        assert result == "G029"

    def test_explicit_extension_strips_whitespace(self) -> None:
        result = se._resolve_annotation_extension(
            organism="human",
            genomic_unit="exon",
            annotation_label=None,
            annotation_extension="  M023  ",
        )
        assert result == "M023"

    def test_annotation_label_calls_annotation_ext(self) -> None:
        with mock.patch(
            "recount3.search.annotation_ext", return_value="G029"
        ) as annotation_ext:
            result = se._resolve_annotation_extension(
                organism="human",
                genomic_unit="gene",
                annotation_label="gencode_v29",
                annotation_extension=None,
            )
        annotation_ext.assert_called_once_with(
            organism="human", annotation="gencode_v29"
        )
        assert result == "G029"

    def test_human_default_annotation(self) -> None:
        result = se._resolve_annotation_extension(
            organism="human",
            genomic_unit="gene",
            annotation_label=None,
            annotation_extension=None,
        )
        assert result == "G026"

    def test_human_with_whitespace(self) -> None:
        result = se._resolve_annotation_extension(
            organism="  Human  ",
            genomic_unit="gene",
            annotation_label=None,
            annotation_extension=None,
        )
        assert result == "G026"

    def test_mouse_default_annotation(self) -> None:
        result = se._resolve_annotation_extension(
            organism="mouse",
            genomic_unit="exon",
            annotation_label=None,
            annotation_extension=None,
        )
        assert result == "M023"

    def test_unsupported_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            se._resolve_annotation_extension(
                organism="zebrafish",
                genomic_unit="gene",
                annotation_label=None,
                annotation_extension=None,
            )

    def test_non_gene_exon_unit_returns_none(self) -> None:
        """Any unit besides 'gene'/'exon' (e.g. junction) returns None."""
        result = se._resolve_annotation_extension(
            organism="human",
            genomic_unit="junction",
            annotation_label="ignored",
            annotation_extension="ignored",
        )
        assert result is None


class TestBuildSummarizedExperiment:
    def test_delegates_to_bundle(self) -> None:
        bundle = mock.MagicMock()
        bundle.to_summarized_experiment.return_value = "SE_sentinel"

        result = se.build_summarized_experiment(
            bundle,
            genomic_unit="gene",
            annotation_extension="G026",
            assay_name="raw_counts",
            join_policy="inner",
            metadata_join="inner",
            autoload=True,
        )

        bundle.to_summarized_experiment.assert_called_once_with(
            genomic_unit="gene",
            annotation_extension="G026",
            assay_name="raw_counts",
            join_policy="inner",
            metadata_join="inner",
            autoload=True,
        )
        assert result == "SE_sentinel"

    def test_normalizes_genomic_unit(self) -> None:
        bundle = mock.MagicMock()
        se.build_summarized_experiment(bundle, genomic_unit="Gene")
        call_kwargs = bundle.to_summarized_experiment.call_args.kwargs
        assert call_kwargs["genomic_unit"] == "gene"

    def test_invalid_genomic_unit_raises(self) -> None:
        bundle = mock.MagicMock()
        with pytest.raises(ValueError, match="Invalid genomic_unit"):
            se.build_summarized_experiment(bundle, genomic_unit="transcript")


class TestBuildRangedSummarizedExperiment:
    def test_delegates_to_bundle(self) -> None:
        bundle = mock.MagicMock()
        bundle.to_ranged_summarized_experiment.return_value = "RSE_sentinel"

        result = se.build_ranged_summarized_experiment(
            bundle,
            genomic_unit="exon",
            annotation_extension="G026",
            prefer_rr_junction_coordinates=False,
            assay_name="raw_counts",
            join_policy="outer",
            metadata_join="inner",
            autoload=False,
            allow_fallback_to_se=True,
        )

        bundle.to_ranged_summarized_experiment.assert_called_once_with(
            genomic_unit="exon",
            annotation_extension="G026",
            prefer_rr_junction_coordinates=False,
            assay_name="raw_counts",
            join_policy="outer",
            metadata_join="inner",
            autoload=False,
            allow_fallback_to_se=True,
        )
        assert result == "RSE_sentinel"

    def test_normalizes_genomic_unit(self) -> None:
        bundle = mock.MagicMock()
        se.build_ranged_summarized_experiment(bundle, genomic_unit="Junction")
        call_kwargs = bundle.to_ranged_summarized_experiment.call_args.kwargs
        assert call_kwargs["genomic_unit"] == "junction"


def test_create_rse_checks_biocpy_before_discovery() -> None:
    with (
        mock.patch.object(
            _optional,
            "get_biocframe_class",
            side_effect=ImportError("biocframe"),
        ),
        mock.patch("recount3.bundle.R3ResourceBundle.discover") as discover,
        pytest.raises(ImportError, match="biocframe"),
    ):
        se.create_rse(project="SRP009615")
    discover.assert_not_called()


@pytest.mark.usefixtures("mock_biocpy_check")
class TestCreateRangedSummarizedExperiment:
    def _mock_bundle(self) -> mock.MagicMock:
        bundle = mock.MagicMock()
        bundle.to_ranged_summarized_experiment.return_value = "RSE"
        return bundle

    @pytest.mark.parametrize(
        "genomic_unit, junction_exts, annotations",
        [
            pytest.param("gene", ("MM",), ("G026",), id="gene"),
            pytest.param("junction", ("MM", "RR"), "default", id="junction"),
        ],
    )
    def test_discovery_defaults(self, genomic_unit, junction_exts, annotations):
        """Request the RR sidecar only for junction-level coordinates."""
        bundle = self._mock_bundle()
        with mock.patch("recount3.bundle.R3ResourceBundle") as bundle_cls:
            bundle_cls.discover.return_value = bundle
            se.create_ranged_summarized_experiment(
                project="SRP009615",
                genomic_unit=genomic_unit,
                organism="human",
            )
        call_kwargs = bundle_cls.discover.call_args.kwargs
        assert call_kwargs["junction_exts"] == junction_exts
        assert call_kwargs["annotations"] == annotations

    def test_explicit_junction_extensions(self) -> None:
        """Provided junction_extensions are tupled with strip()."""
        bundle = self._mock_bundle()
        with mock.patch("recount3.bundle.R3ResourceBundle") as bundle_cls:
            bundle_cls.discover.return_value = bundle
            se.create_ranged_summarized_experiment(
                project="SRP009615",
                genomic_unit="junction",
                organism="human",
                junction_extensions=["MM", " RR "],
            )
        call_kwargs = bundle_cls.discover.call_args.kwargs
        assert call_kwargs["junction_exts"] == ("MM", "RR")

    def test_all_kwargs_forwarded_to_rse(self) -> None:
        bundle = self._mock_bundle()
        with mock.patch("recount3.bundle.R3ResourceBundle") as bundle_cls:
            bundle_cls.discover.return_value = bundle
            result = se.create_ranged_summarized_experiment(
                project="SRP009615",
                genomic_unit="gene",
                organism="human",
                data_source="sra",
                include_metadata=False,
                include_bigwig=True,
                assay_name="counts",
                join_policy="outer",
                autoload=False,
                allow_fallback_to_se=True,
                strict=False,
            )
        rse_kwargs = bundle.to_ranged_summarized_experiment.call_args.kwargs
        assert rse_kwargs["assay_name"] == "counts"
        assert rse_kwargs["join_policy"] == "outer"
        assert rse_kwargs["autoload"] is False
        assert rse_kwargs["allow_fallback_to_se"] is True
        assert result == "RSE"


class TestCreateRse:
    def test_delegates_to_create_rse(self) -> None:
        sentinel = object()
        with mock.patch(
            "recount3.se.create_ranged_summarized_experiment",
            return_value=sentinel,
        ) as create_ranged:
            result = se.create_rse(
                project="SRP009615",
                genomic_unit="gene",
                organism="human",
                data_source="sra",
                annotation_label="gencode_v26",
                annotation_extension="G026",
                junction_type="ALL",
                junction_extensions=["MM"],
                include_metadata=True,
                include_bigwig=False,
                assay_name="raw_counts",
                join_policy="inner",
                autoload=True,
                allow_fallback_to_se=False,
                strict=True,
            )
        create_ranged.assert_called_once()
        assert result is sentinel

    def test_passes_all_kwargs_through(self) -> None:
        with mock.patch(
            "recount3.se.create_ranged_summarized_experiment",
        ) as create_ranged:
            se.create_rse(project="P1", junction_extensions=["RR"])
        call_kwargs = create_ranged.call_args.kwargs
        assert call_kwargs["project"] == "P1"
        assert call_kwargs["junction_extensions"] == ["RR"]


class TestCreateRseAgainstLocalMirror:
    """End-to-end runs against the mirrored recount3 tree in tests/data."""

    @pytest.fixture(autouse=True)
    def _use_mirror(self, monkeypatch, local_mirror_env) -> None:
        for name, value in local_mirror_env.items():
            monkeypatch.setenv(name, value)

    @pytest.mark.requires_biocpy
    def test_cold_cache_reports_only_the_real_reason(
        self,
        caplog: pytest.LogCaptureFixture,
    ) -> None:
        """The regression: a cold cache used to warn about FileNotFoundError."""
        with caplog.at_level(logging.DEBUG):
            experiment = se.create_rse(
                project="SRP014565",
                organism="human",
                annotation_extension="G026",
                allow_fallback_to_se=True,
            )

        assert experiment.shape[1] > 0
        messages = _helpers.warning_messages(caplog)
        assert len(messages) == 1
        assert "Falling back to a plain SummarizedExperiment" in messages[0]
        assert "does not cover every counted feature" in messages[0]
        assert "FileNotFoundError" not in messages[0]

    @pytest.mark.requires_biocpy
    def test_warm_cache_reports_exactly_the_same_thing(
        self,
        caplog: pytest.LogCaptureFixture,
    ) -> None:
        """Behavior must not depend on whether the cache is already filled."""
        kwargs = {
            "project": "SRP014565",
            "organism": "human",
            "annotation_extension": "G026",
            "allow_fallback_to_se": True,
        }
        with caplog.at_level(logging.DEBUG):
            se.create_rse(**kwargs)
        first = _helpers.warning_messages(caplog)

        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            se.create_rse(**kwargs)
        second = _helpers.warning_messages(caplog)

        assert first == second

    @pytest.mark.requires_biocpy
    def test_without_fallback_the_error_explains_the_option(self) -> None:
        with pytest.raises(ValueError) as raised:
            se.create_rse(
                project="SRP014565",
                organism="human",
                annotation_extension="G026",
                allow_fallback_to_se=False,
            )

        message = str(raised.value)
        assert "Could not derive genomic ranges" in message
        assert "does not cover every counted feature" in message
        assert "no genomic ranges" in message
        assert "neither retries" in message


class TestExpandSraAttributes:
    def test_dataframe_missing_column_returns_copy(self) -> None:
        samples = pd.DataFrame({"other": [1, 2]})
        result = se.expand_sra_attributes(samples)
        assert isinstance(result, pd.DataFrame)
        assert list(result.columns) == ["other"]

    def test_dataframe_with_column_expands(self) -> None:
        samples = pd.DataFrame(
            {"sra.sample_attributes": ["age;;30|disease;;Cancer"]}
        )
        result = se.expand_sra_attributes(samples)
        assert isinstance(result, pd.DataFrame)
        assert "sra_attribute.age" in result.columns

    def test_dataframe_custom_params(self) -> None:
        samples = pd.DataFrame({"my_col": ["k;;v"]})
        result = se.expand_sra_attributes(
            samples,
            sra_attributes_column="my_col",
            attribute_column_prefix="p.",
        )
        assert "p.k" in result.columns

    def _biocpy_patches(self) -> mock._patch:
        return mock.patch.multiple(
            _optional,
            get_biocframe_class=mock.MagicMock(
                return_value=_helpers.MockBiocFrame
            ),
            get_summarizedexperiment_class=mock.MagicMock(
                return_value=_helpers.MockSE
            ),
            get_ranged_summarizedexperiment_class=mock.MagicMock(
                return_value=_helpers.MockRSE
            ),
        )

    def test_se_with_column_returns_expanded_se(self) -> None:
        samples = pd.DataFrame(
            {"sra.sample_attributes": ["age;;25|disease;;Control"]},
            index=["S1"],
        )
        experiment = _helpers.MockSE(assays={}, column_data=samples)

        with self._biocpy_patches():
            result = se.expand_sra_attributes(experiment)

        assert isinstance(result, _helpers.MockSE)
        expanded = result.column_data.to_pandas()
        assert "sra_attribute.age" in expanded.columns
        assert expanded["sra_attribute.age"].iloc[0] == "25"

    def test_rse_with_column_returns_expanded_rse(self) -> None:
        samples = pd.DataFrame({"sra.sample_attributes": ["tissue;;brain"]})
        rse = _helpers.MockRSE(assays={}, column_data=samples)

        with self._biocpy_patches():
            result = se.expand_sra_attributes(rse)

        assert isinstance(result, _helpers.MockRSE)
        expanded = result.column_data.to_pandas()
        assert "sra_attribute.tissue" in expanded.columns

    def test_se_missing_column_returns_unchanged_with_warning(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        samples = pd.DataFrame({"other_col": [1]})
        experiment = _helpers.MockSE(assays={}, column_data=samples)

        with self._biocpy_patches():
            with caplog.at_level(logging.WARNING):
                result = se.expand_sra_attributes(experiment)

        assert result is experiment
        assert (
            "not present" in caplog.text.lower() or "not present" in caplog.text
        )

    def test_se_with_bad_col_data_raises_attribute_error(self) -> None:
        experiment = _MockSEWithBadColData(assays={})

        with self._biocpy_patches():
            with pytest.raises(AttributeError, match="to_pandas"):
                se.expand_sra_attributes(experiment)

    def test_invalid_type_raises_type_error(self) -> None:
        with self._biocpy_patches():
            with pytest.raises(TypeError, match="pandas DataFrame or a BiocPy"):
                se.expand_sra_attributes(42)  # type: ignore[arg-type]

    def test_custom_sra_column_and_prefix_forwarded(self) -> None:
        samples = pd.DataFrame({"my_attrs": ["x;;1"]})
        experiment = _helpers.MockSE(assays={}, column_data=samples)

        with self._biocpy_patches():
            result = se.expand_sra_attributes(
                experiment,
                sra_attributes_column="my_attrs",
                attribute_column_prefix="pfx.",
            )

        expanded = result.column_data.to_pandas()
        assert "pfx.x" in expanded.columns


# ===========================================================================
# to_anndata
# ===========================================================================


class TestToAnndata:
    """Conversion through BiocPy, with names made safe for HDF5 on request."""

    @pytest.mark.requires_anndata
    @pytest.mark.parametrize("column", ["recount_qc.auc", "recount_qc__auc"])
    def test_round_trips_orientation_assays_and_provenance(
        self, column
    ) -> None:
        """Conversion preserves sample and feature labels, counts, and provenance."""
        anndata = pytest.importorskip("anndata")
        biocframe = pytest.importorskip("biocframe")
        summarizedexperiment = pytest.importorskip("summarizedexperiment")

        feature_ids = ["ENSG00000000003.14", "ENSG00000000005.5"]
        samples = ["SRR387777", "SRR387778", "SRR387779"]
        counts = np.array([[10, 0, 7], [0, 3, 0]], dtype=np.int64)
        experiment = summarizedexperiment.SummarizedExperiment(
            assays={"raw_counts": counts},
            row_data=biocframe.BiocFrame(
                {"feature_id": feature_ids}, row_names=feature_ids
            ),
            column_data=biocframe.BiocFrame(
                {"sample": samples, column: [1, 2, 3]}, row_names=samples
            ),
            metadata={
                "project": "SRP009615",
                "resource_urls": ("http://example.org/a.gz",),
                "metadata_columns": {column: ("recount_qc", "auc")},
            },
        )

        adata = se.to_anndata(experiment)

        assert isinstance(adata, anndata.AnnData)
        assert adata.shape == (len(samples), len(feature_ids))
        assert list(adata.obs_names) == samples
        assert list(adata.var_names) == feature_ids
        np.testing.assert_array_equal(
            np.asarray(adata.layers["raw_counts"]), counts.T
        )
        assert adata.uns["project"] == "SRP009615"
        assert adata.uns["resource_urls"] == ["http://example.org/a.gz"]
        assert adata.obs[column].tolist() == [1, 2, 3]
        assert adata.uns["metadata_columns"] == {column: ["recount_qc", "auc"]}

    @pytest.mark.requires_anndata
    @pytest.mark.parametrize("ranged", [False, True], ids=["se", "rse"])
    def test_preserves_sample_ids_without_sample_metadata(
        self, ranged: bool
    ) -> None:
        summarizedexperiment = pytest.importorskip("summarizedexperiment")
        samples = ["SRR387777", "SRR387778"]
        assays = {"raw_counts": np.array([[10, 2]])}
        if ranged:
            genomicranges = pytest.importorskip("genomicranges")
            row_ranges = genomicranges.GenomicRanges.from_pandas(
                pd.DataFrame({"seqnames": ["chr1"], "starts": [1], "ends": [5]})
            )
            experiment = summarizedexperiment.RangedSummarizedExperiment(
                assays=assays, column_names=samples, row_ranges=row_ranges
            )
        else:
            experiment = summarizedexperiment.SummarizedExperiment(
                assays=assays, column_names=samples
            )

        adata = se.to_anndata(experiment)

        assert adata.obs.shape == (len(samples), 0)
        assert adata.obs_names.tolist() == samples

    @pytest.mark.requires_anndata
    def test_leaves_the_experiment_unchanged(self) -> None:
        """BiocPy adds the range columns to the row data it converts."""
        biocframe = pytest.importorskip("biocframe")
        genomicranges = pytest.importorskip("genomicranges")
        summarizedexperiment = pytest.importorskip("summarizedexperiment")
        experiment = summarizedexperiment.RangedSummarizedExperiment(
            assays={"raw_counts": np.array([[10, 2]])},
            row_data=biocframe.BiocFrame(
                {"feature_id": ["g1"]}, row_names=["g1"]
            ),
            row_ranges=genomicranges.GenomicRanges.from_pandas(
                pd.DataFrame({"seqnames": ["chr1"], "starts": [1], "ends": [5]})
            ),
            metadata={"project": "SRP009615"},
        )

        adata = se.to_anndata(experiment, sanitize_for_hdf5=True)

        assert adata.var["feature_id"].tolist() == ["g1"]
        assert list(experiment.row_data.column_names) == ["feature_id"]
        assert experiment.metadata["project"] == "SRP009615"

    @pytest.mark.requires_anndata
    def test_sanitize_for_hdf5_renames_columns_and_uns_keys(
        self, tmp_path: pathlib.Path
    ) -> None:
        """A '/' in a QC field name is a path separator to HDF5."""
        anndata = pytest.importorskip("anndata")
        biocframe = pytest.importorskip("biocframe")
        summarizedexperiment = pytest.importorskip("summarizedexperiment")

        slashed = "recount_qc.star.number_of_splices:_gt/ag"
        experiment = summarizedexperiment.SummarizedExperiment(
            assays={"raw_counts": np.array([[1, 2]], dtype=np.int64)},
            row_data=biocframe.BiocFrame(
                {"feature_id": ["g1"]}, row_names=["g1"]
            ),
            column_data=biocframe.BiocFrame(
                {slashed: [1, 2]}, row_names=["s1", "s2"]
            ),
            metadata={"metadata_columns": {slashed: ("recount_qc", slashed)}},
        )

        adata = se.to_anndata(experiment, sanitize_for_hdf5=True)

        safe = slashed.replace("/", "_")
        assert safe in adata.obs.columns
        assert slashed not in adata.obs.columns
        assert list(adata.uns["metadata_columns"]) == [safe]
        assert adata.uns["metadata_columns"][safe][1] == slashed

        out = tmp_path / "sanitized.h5ad"
        adata.write_h5ad(out)
        assert anndata.read_h5ad(out).uns["metadata_columns"][safe][1] == (
            slashed
        )

    @pytest.mark.requires_anndata
    def test_without_sanitizing_the_names_are_left_verbatim(self) -> None:
        biocframe = pytest.importorskip("biocframe")
        summarizedexperiment = pytest.importorskip("summarizedexperiment")

        slashed = "recount_qc.star.number_of_splices:_gt/ag"
        experiment = summarizedexperiment.SummarizedExperiment(
            assays={"raw_counts": np.array([[1, 2]], dtype=np.int64)},
            row_data=biocframe.BiocFrame(
                {"feature_id": ["g1"]}, row_names=["g1"]
            ),
            column_data=biocframe.BiocFrame(
                {slashed: [1, 2]}, row_names=["s1", "s2"]
            ),
            metadata={"metadata_columns": {slashed: ("recount_qc", slashed)}},
        )

        adata = se.to_anndata(experiment)

        assert slashed in adata.obs.columns
        assert list(adata.uns["metadata_columns"]) == [slashed]

    def test_requires_the_anndata_extra(self) -> None:
        with mock.patch.object(
            _optional,
            "ensure_anndata_support",
            side_effect=ImportError("install recount3[anndata]"),
        ):
            with pytest.raises(ImportError, match="recount3\\[anndata\\]"):
                se.to_anndata(mock.MagicMock())


def test_docstring_examples_run() -> None:

    results = doctest.testmod(se, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0


@pytest.mark.parametrize(
    ("name", "kwargs"),
    [
        ("compute_read_counts", {}),
        ("compute_tpm", {}),
        ("is_paired_end", {}),
        ("compute_scale_factors", {}),
        ("transform_counts", {"auc_column": "custom_auc"}),
    ],
)
def test_legacy_compute_calls_warn_and_forward(
    name: str, kwargs: dict[str, str]
) -> None:
    legacy = getattr(se, name)
    signature = inspect.signature(getattr(compute, name))
    assert inspect.signature(legacy) == signature
    args = (mock.sentinel.source,)
    expected = signature.bind(*args, **kwargs)
    expected.apply_defaults()
    message = (
        f"recount3.se.{name} is deprecated and will be removed "
        f"in v2.0.0. Use recount3.compute.{name} instead."
    )

    with mock.patch.object(compute, name, autospec=True) as replacement:
        with pytest.warns(
            DeprecationWarning, match=f"^{re.escape(message)}$"
        ) as caught:
            result = legacy(*args, **kwargs)

    assert len(caught) == 1
    assert caught[0].filename == __file__
    replacement.assert_called_once_with(*expected.args, **expected.kwargs)
    assert result is replacement.return_value
