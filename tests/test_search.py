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
import math
import pathlib
from typing import TYPE_CHECKING
from unittest import mock

import pandas as pd
import pytest

from recount3 import _descriptions
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from tests import _helpers

if TYPE_CHECKING:
    from recount3 import config as r3_config

_META_HUMAN_MD_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "metadata"
    / "sra.recount_project.MD.gz"
)
_META_MOUSE_MD_GZ = (
    _helpers.MIRROR_PATH
    / "mouse"
    / "data_sources"
    / "sra"
    / "metadata"
    / "sra.recount_project.MD.gz"
)


def _seed_desc(
    desc_params: dict, cfg: r3_config.Config, src: pathlib.Path
) -> None:
    """Seed the cache for the resource described by desc_params."""
    desc = _descriptions.R3ResourceDescription(**desc_params)
    _helpers.seed_resource_cache(r3_resource.R3Resource(desc, config=cfg), src)


def _seed_human_sra(cfg: r3_config.Config) -> None:
    _seed_desc(
        {
            "resource_type": "data_source_metadata",
            "organism": "human",
            "data_source": "sra",
        },
        cfg,
        _META_HUMAN_MD_GZ,
    )


def _seed_mouse_sra(cfg: r3_config.Config) -> None:
    _seed_desc(
        {
            "resource_type": "data_source_metadata",
            "organism": "mouse",
            "data_source": "sra",
        },
        cfg,
        _META_MOUSE_MD_GZ,
    )


class TestAsTuple:
    def test_string_becomes_single_element_tuple(self) -> None:
        assert search._normalize_to_tuple("human") == ("human",)

    def test_list_becomes_tuple(self) -> None:
        assert search._normalize_to_tuple(["a", "b", "c"]) == ("a", "b", "c")

    def test_generator_becomes_tuple(self) -> None:
        assert search._normalize_to_tuple(x for x in ["x", "y"]) == ("x", "y")

    def test_empty_list_becomes_empty_tuple(self) -> None:
        assert search._normalize_to_tuple([]) == ()


class TestMatchSpec:
    def test_none_spec_always_matches(self) -> None:
        assert search.match_spec("anything", None) is True

    def test_callable_called_with_value_true(self) -> None:
        assert search.match_spec("hello", lambda v: v == "hello") is True

    def test_callable_called_with_value_false(self) -> None:
        assert search.match_spec("world", lambda v: v == "hello") is False

    def test_callable_returns_truthy_coerced_to_bool(self) -> None:
        assert search.match_spec("x", lambda v: v) is True

    def test_callable_returns_falsy_coerced_to_bool(self) -> None:
        assert search.match_spec("", lambda v: v) is False

    def test_string_spec_value_in_tuple(self) -> None:
        assert search.match_spec("sra", "sra") is True

    def test_string_spec_value_not_in_tuple(self) -> None:
        assert search.match_spec("gtex", "sra") is False

    def test_iterable_spec_value_present(self) -> None:
        assert search.match_spec("gtex", ["sra", "gtex"]) is True

    def test_iterable_spec_value_absent(self) -> None:
        assert search.match_spec("tcga", ["sra", "gtex"]) is False

    def test_empty_iterable_spec_never_matches(self) -> None:
        assert search.match_spec("anything", []) is False

    def test_value_none_with_callable(self) -> None:
        assert search.match_spec(None, lambda v: v is None) is True


class TestBuildParamGrid:
    def test_single_value_each_produces_one_combo(self) -> None:
        grid = search._build_param_grid(
            "annotations", organism="human", genomic_unit="gene"
        )
        assert grid == [
            {
                "resource_type": "annotations",
                "organism": "human",
                "genomic_unit": "gene",
            }
        ]

    def test_multiple_values_cartesian_product(self) -> None:
        grid = search._build_param_grid(
            "annotations", organism=["human", "mouse"], genomic_unit="gene"
        )
        assert len(grid) == 2
        organisms = {g["organism"] for g in grid}
        assert organisms == {"human", "mouse"}

    def test_two_multi_value_fields(self) -> None:
        grid = search._build_param_grid(
            "count_files_gene_or_exon",
            organism=["human", "mouse"],
            genomic_unit=["gene", "exon"],
        )
        assert len(grid) == 4
        assert all(
            g["resource_type"] == "count_files_gene_or_exon" for g in grid
        )

    def test_resource_type_always_in_dict(self) -> None:
        grid = search._build_param_grid("data_sources", organism="human")
        assert grid[0]["resource_type"] == "data_sources"


class TestMakeResources:
    @pytest.mark.parametrize("include_bigwig", [False, True])
    def test_non_strict_discovery_propagates_configuration_errors(
        self, monkeypatch, include_bigwig
    ):
        monkeypatch.setenv("RECOUNT3_HTTP_TIMEOUT", "invalid")
        with pytest.raises(
            errors.ConfigurationError, match="RECOUNT3_HTTP_TIMEOUT"
        ):
            search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP014565",
                include_bigwig=include_bigwig,
                strict=False,
            )

    def test_valid_params_return_r3resource_list(self) -> None:
        params = [{"resource_type": "data_sources", "organism": "human"}]
        result = search._make_resources(params)
        assert len(result) == 1
        assert isinstance(result[0], r3_resource.R3Resource)

    def test_invalid_params_strict_raises(self) -> None:
        params = [
            {"resource_type": "data_sources", "organism": "invalid_organism"}
        ]
        with pytest.raises(ValueError):
            search._make_resources(params, strict=True)

    def test_invalid_params_not_strict_skips(self) -> None:
        params = [
            {"resource_type": "data_sources", "organism": "invalid_organism"}
        ]
        result = search._make_resources(params, strict=False)
        assert result == []

    def test_deduplication_same_url_skips_second(self) -> None:
        params = [
            {"resource_type": "data_sources", "organism": "human"},
            {"resource_type": "data_sources", "organism": "human"},
        ]
        result = search._make_resources(params, deduplicate=True)
        assert len(result) == 1

    def test_no_deduplication_allows_duplicates(self) -> None:
        params = [
            {"resource_type": "data_sources", "organism": "human"},
            {"resource_type": "data_sources", "organism": "human"},
        ]
        result = search._make_resources(params, deduplicate=False)
        assert len(result) == 2

    def test_url_none_resources_pass_through_dedup(self) -> None:
        """url=None bypasses dedup; two such resources pass through."""
        first_res = mock.MagicMock(spec=r3_resource.R3Resource)
        first_res.url = None
        second_res = mock.MagicMock(spec=r3_resource.R3Resource)
        second_res.url = None

        params = [
            {"resource_type": "data_sources", "organism": "human"},
            {"resource_type": "data_sources", "organism": "human"},
        ]
        with (
            mock.patch("recount3._descriptions.R3ResourceDescription"),
            mock.patch(
                "recount3.resource.R3Resource",
                side_effect=[first_res, second_res],
            ),
        ):
            result = search._make_resources(params, deduplicate=True)
        assert len(result) == 2

    def test_empty_input_returns_empty_list(self) -> None:
        assert search._make_resources([]) == []


class TestNormalizeOrganismName:
    def test_lowercase_human_accepted(self) -> None:
        assert search._normalize_organism_name("human") == "human"

    def test_uppercase_normalized(self) -> None:
        assert search._normalize_organism_name("HUMAN") == "human"

    def test_mixed_case_with_whitespace(self) -> None:
        assert search._normalize_organism_name("  Mouse  ") == "mouse"

    def test_invalid_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            search._normalize_organism_name("rat")


class TestStripMdPrefix:
    def test_strips_dot_prefix(self) -> None:
        frame = pd.DataFrame({"sra.study": ["a"], "sra.project": ["b"]})
        result = search._strip_metadata_column_prefix(frame)
        assert list(result.columns) == ["study", "project"]

    def test_no_prefix_unchanged(self) -> None:
        frame = pd.DataFrame({"study": ["a"], "project": ["b"]})
        result = search._strip_metadata_column_prefix(frame)
        assert list(result.columns) == ["study", "project"]

    def test_original_frame_not_mutated(self) -> None:
        frame = pd.DataFrame({"sra.col": [1]})
        search._strip_metadata_column_prefix(frame)
        assert list(frame.columns) == ["sra.col"]

    def test_multiple_dots_keeps_last_segment(self) -> None:
        frame = pd.DataFrame({"a.b.c": [1]})
        result = search._strip_metadata_column_prefix(frame)
        assert list(result.columns) == ["c"]


class TestPathHelpers:
    @pytest.mark.parametrize(
        "path, basename, dirname",
        [
            pytest.param("", "", "", id="empty"),
            pytest.param(
                "data_sources/sra", "sra", "data_sources", id="nested"
            ),
            pytest.param(
                "data_sources/sra/", "sra", "data_sources", id="trailing-slash"
            ),
            pytest.param("human", "human", "", id="single-component"),
        ],
    )
    def test_path_components(
        self, path: str, basename: str, dirname: str
    ) -> None:
        assert search._posix_basename(path) == basename
        assert search._posix_dirname(path) == dirname


class TestSearchAnnotations:
    def test_returns_r3resource_list(self) -> None:
        result = search.search_annotations(
            organism="human", genomic_unit="gene", annotation_extension="G026"
        )
        assert len(result) == 1
        assert isinstance(result[0], r3_resource.R3Resource)

    def test_url_contains_correct_path(self) -> None:
        result = search.search_annotations(
            organism="human", genomic_unit="exon", annotation_extension="G026"
        )
        assert "exon_sums" in (result[0].url or "")

    def test_multiple_annotations_cartesian_product(self) -> None:
        result = search.search_annotations(
            organism="human",
            genomic_unit="gene",
            annotation_extension=["G026", "G029"],
        )
        assert len(result) == 2

    def test_strict_false_skips_invalid(self) -> None:
        result = search.search_annotations(
            organism="invalid",
            genomic_unit="gene",
            annotation_extension="G026",
            strict=False,
        )
        assert result == []

    def test_deduplicate_false_allows_dupes(self) -> None:
        result = search.search_annotations(
            organism="human",
            genomic_unit="gene",
            annotation_extension=["G026", "G026"],
            deduplicate=False,
        )
        assert len(result) == 2


class TestSearchCountFilesGeneOrExon:
    def test_basic_gene_resource(self) -> None:
        result = search.search_count_files_gene_or_exon(
            organism="human",
            data_source="sra",
            genomic_unit="gene",
            project="SRP009615",
        )
        assert len(result) == 1
        assert "gene_sums" in (result[0].url or "")

    @pytest.mark.parametrize(
        ("extensions", "expected"),
        [
            (None, [("mouse", "M023"), ("human", "G026")]),
            (
                ["A", "B"],
                [
                    ("mouse", "A"),
                    ("mouse", "B"),
                    ("human", "A"),
                    ("human", "B"),
                ],
            ),
            ([], []),
        ],
    )
    def test_annotations_for_multiple_organisms(self, extensions, expected):
        result = search.search_count_files_gene_or_exon(
            organism=iter(["mouse", "human"]),
            data_source="sra",
            genomic_unit="gene",
            project=iter(["SRP009615"]),
            annotation_extension=extensions,
        )
        assert [
            (res.description.organism, res.description.annotation_extension)
            for res in result
        ] == expected

    def test_multiple_projects_multiple_resources(self) -> None:
        result = search.search_count_files_gene_or_exon(
            organism="human",
            data_source="sra",
            genomic_unit="gene",
            project=["SRP009615", "SRP014565"],
        )
        assert len(result) == 2

    def test_strict_false_skips_invalid(self) -> None:
        result = search.search_count_files_gene_or_exon(
            organism="bad",
            data_source="sra",
            genomic_unit="gene",
            project="SRP009615",
            strict=False,
        )
        assert result == []


class TestSearchCountFilesJunctions:
    def test_basic_junction_resource(self) -> None:
        result = search.search_count_files_junctions(
            organism="human", data_source="sra", project="SRP009615"
        )
        assert len(result) == 1
        assert "junctions" in (result[0].url or "")

    def test_multiple_extensions(self) -> None:
        result = search.search_count_files_junctions(
            organism="human",
            data_source="sra",
            project="SRP009615",
            junction_extension=["MM", "RR"],
        )
        assert len(result) == 2

    def test_strict_false_skips_invalid(self) -> None:
        result = search.search_count_files_junctions(
            organism="bad", data_source="sra", project="P", strict=False
        )
        assert result == []


class TestSearchMetadataFiles:
    def test_returns_r3resource(self) -> None:
        result = search.search_metadata_files(
            organism="human",
            data_source="sra",
            table_name="recount_project",
            project="SRP009615",
        )
        assert len(result) == 1
        assert "metadata" in (result[0].url or "")

    def test_multiple_table_names(self) -> None:
        result = search.search_metadata_files(
            organism="human",
            data_source="sra",
            table_name=["recount_project", "recount_qc"],
            project="SRP009615",
        )
        assert len(result) == 2


class TestSearchBigwigFiles:
    def test_returns_r3resource(self) -> None:
        result = search.search_bigwig_files(
            organism="human",
            data_source="sra",
            project="SRP009615",
            sample="SRR387777",
        )
        assert len(result) == 1
        assert "base_sums" in (result[0].url or "")

    def test_multiple_samples(self) -> None:
        result = search.search_bigwig_files(
            organism="human",
            data_source="sra",
            project="SRP009615",
            sample=["SRR387777", "SRR387778"],
        )
        assert len(result) == 2


class TestSearchDataSources:
    def test_returns_homes_index_resource(self) -> None:
        result = search.search_data_sources(organism="human")
        assert len(result) == 1
        assert "homes_index" in (result[0].url or "")

    def test_multiple_organisms(self) -> None:
        result = search.search_data_sources(organism=["human", "mouse"])
        assert len(result) == 2

    def test_strict_false_skips_invalid(self) -> None:
        result = search.search_data_sources(organism="invalid", strict=False)
        assert result == []

    def test_deduplicate_param_exposed(self) -> None:
        result = search.search_data_sources(
            organism=["human", "human"], deduplicate=False
        )
        assert len(result) == 2


class TestSearchDataSourceMetadata:
    def test_returns_r3resource(self) -> None:
        result = search.search_data_source_metadata(
            organism="human", data_source="sra"
        )
        assert len(result) == 1
        assert "recount_project.MD.gz" in (result[0].url or "")

    def test_multiple_sources_multiple_resources(self) -> None:
        result = search.search_data_source_metadata(
            organism="human", data_source=["sra", "gtex"]
        )
        assert len(result) == 2

    def test_strict_false_skips_invalid(self) -> None:
        result = search.search_data_source_metadata(
            organism="bad", data_source="sra", strict=False
        )
        assert result == []


class TestAnnotationOptions:
    def test_human_returns_all_annotations(self) -> None:
        options = search.annotation_options("human")
        assert options == {
            "gencode_v26": "G026",
            "gencode_v29": "G029",
            "fantom6_cat": "F006",
            "refseq": "R109",
            "ercc": "ERCC",
            "sirv": "SIRV",
        }

    def test_mouse_returns_mouse_annotations(self) -> None:
        options = search.annotation_options("mouse")
        assert options == {"gencode_v23": "M023"}

    def test_case_insensitive(self) -> None:
        assert search.annotation_options("Human") == search.annotation_options(
            "human"
        )

    def test_invalid_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            search.annotation_options("rat")

    def test_returns_new_dict_each_call(self) -> None:
        a = search.annotation_options("human")
        b = search.annotation_options("human")
        assert a is not b


class TestAnnotationExt:
    def test_canonical_name_human(self) -> None:
        assert search.annotation_ext("human", "gencode_v26") == "G026"

    def test_all_human_canonical_names(self) -> None:
        for name, ext in search.annotation_options("human").items():
            assert search.annotation_ext("human", name) == ext

    def test_extension_code_passthrough_human(self) -> None:
        assert search.annotation_ext("human", "G026") == "G026"

    def test_all_human_extension_codes(self) -> None:
        for ext in search.annotation_options("human").values():
            assert search.annotation_ext("human", ext) == ext

    def test_canonical_name_mouse(self) -> None:
        assert search.annotation_ext("mouse", "gencode_v23") == "M023"

    def test_extension_code_mouse(self) -> None:
        assert search.annotation_ext("mouse", "M023") == "M023"

    def test_case_insensitive_name(self) -> None:
        assert search.annotation_ext("human", "GENCODE_V26") == "G026"

    def test_case_insensitive_organism(self) -> None:
        assert search.annotation_ext("HUMAN", "G026") == "G026"

    def test_empty_annotation_raises(self) -> None:
        with pytest.raises(ValueError, match="non-empty"):
            search.annotation_ext("human", "")

    def test_whitespace_only_annotation_raises(self) -> None:
        with pytest.raises(ValueError, match="non-empty"):
            search.annotation_ext("human", "   ")

    def test_unknown_annotation_raises(self) -> None:
        with pytest.raises(ValueError, match="Unknown annotation"):
            search.annotation_ext("human", "ZZZ999")

    def test_invalid_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            search.annotation_ext("rat", "G026")

    def test_error_message_lists_valid_options(self) -> None:
        with pytest.raises(ValueError, match="gencode_v26"):
            search.annotation_ext("human", "bad_name")


class TestResolveAnnotationExts:
    def test_explicit_exts_win(self) -> None:
        result = search._resolve_annotation_exts(
            "human", "all", ["G029", "F006"]
        )
        assert result == ("G029", "F006")

    def test_explicit_exts_strips_whitespace(self) -> None:
        result = search._resolve_annotation_exts("human", None, [" G026 "])
        assert result == ("G026",)

    def test_annotations_none_human_default(self) -> None:
        assert search._resolve_annotation_exts("human", None, None) == ("G026",)

    def test_annotations_default_string_human(self) -> None:
        assert search._resolve_annotation_exts("human", "default", None) == (
            "G026",
        )

    def test_annotations_none_mouse_default(self) -> None:
        assert search._resolve_annotation_exts("mouse", None, None) == ("M023",)

    def test_annotations_all_human(self) -> None:
        assert search._resolve_annotation_exts("human", "all", None) == tuple(
            search.annotation_options("human").values()
        )

    def test_annotations_all_mouse(self) -> None:
        assert search._resolve_annotation_exts("mouse", "all", None) == tuple(
            search.annotation_options("mouse").values()
        )

    def test_annotations_comma_separated_string(self) -> None:
        result = search._resolve_annotation_exts("human", "G026, G029", None)
        assert result == ("G026", "G029")

    @pytest.mark.parametrize(
        ("organism", "annotations", "expected"),
        [
            (
                "human",
                "gencode_v26, G029, Custom42",
                ("G026", "G029", "Custom42"),
            ),
            ("mouse", ["GENCODE_V23", "M999"], ("M023", "M999")),
        ],
    )
    def test_labels_and_mirror_codes(self, organism, annotations, expected):
        assert (
            search._resolve_annotation_exts(organism, annotations, None)
            == expected
        )

    def test_annotations_iterable(self) -> None:
        result = search._resolve_annotation_exts(
            "human", ["G026", "G029"], None
        )
        assert result == ("G026", "G029")

    def test_invalid_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            search._resolve_annotation_exts("rat", None, None)

    def test_empty_explicit_exts_falls_through(self) -> None:
        """Empty explicit_exts is falsy -> falls through to annotations."""
        result = search._resolve_annotation_exts("human", None, [])
        assert result == ("G026",)


class TestAvailableSamples:
    def test_invalid_organism_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported organism"):
            search.available_samples(organism="dolphin")

    def test_invalid_data_source_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported data_sources"):
            search.available_samples(organism="human", data_sources=["bogus"])

    def test_empty_data_sources_strict_raises(self) -> None:
        with pytest.raises(ValueError, match="No data_sources"):
            search.available_samples(organism="human", data_sources=[])

    def test_empty_data_sources_not_strict_returns_empty(self) -> None:
        samples = search.available_samples(
            organism="human", data_sources=[], strict=False
        )
        assert samples.empty

    def test_no_resources_not_strict_returns_empty(self) -> None:
        """search_data_source_metadata returns [] with strict=False -> empty."""
        with mock.patch(
            "recount3.search.search_data_source_metadata", return_value=[]
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"], strict=False
            )
        assert samples.empty

    def test_no_resources_strict_raises(self) -> None:
        with mock.patch(
            "recount3.search.search_data_source_metadata", return_value=[]
        ):
            with pytest.raises(ValueError, match="No data-source metadata"):
                search.available_samples(organism="human", data_sources=["sra"])

    def test_load_error_raises_runtime(self, cfg: r3_config.Config) -> None:
        """All resources fail to load -> RuntimeError."""
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.side_effect = OSError("network error")
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(RuntimeError, match="Failed to load"):
                search.available_samples(organism="human", data_sources=["sra"])

    @pytest.mark.parametrize("strict", [True, False])
    def test_all_source_failures_are_retained(self, strict: bool) -> None:
        failures = (
            ("first", errors.DownloadError("offline")),
            ("second", errors.LoadError("malformed")),
            ("third", OSError("unreadable")),
        )
        resources = []
        for url, cause in failures:
            res = mock.Mock(url=url)
            res.load.side_effect = cause
            resources.append(res)
        with (
            mock.patch(
                "recount3.search.search_data_source_metadata",
                return_value=resources,
            ),
            pytest.raises(errors.DiscoveryError, match="first") as raised,
        ):
            search.available_samples(strict=strict)
        assert raised.value.__cause__ is failures[0][1]
        assert raised.value.failures == failures

    def test_partial_discovery_returns_usable_tables(self) -> None:
        bad, good = mock.Mock(), mock.Mock()
        bad.load.side_effect = errors.LoadError("broken")
        good.load.return_value = pd.DataFrame({"external_id": ["S1"]})
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[bad, good],
        ):
            assert search.available_samples()["external_id"].tolist() == ["S1"]

    @pytest.mark.parametrize(
        "failure",
        [errors.ConfigurationError, errors.CacheError, RuntimeError, TypeError],
    )
    def test_unrelated_load_failures_propagate(
        self, failure: type[Exception]
    ) -> None:
        res = mock.Mock()
        cause = failure("unexpected")
        res.load.side_effect = cause
        with (
            mock.patch(
                "recount3.search.search_data_source_metadata",
                return_value=[res],
            ),
            pytest.raises(failure) as raised,
        ):
            search.available_samples(strict=False)
        assert raised.value is cause

    def test_load_returns_non_dataframe_skipped_strict_raises(self) -> None:
        """Non-DataFrame load() skipped; empty result with strict raises."""
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = "not a dataframe"
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="no usable"):
                search.available_samples(organism="human", data_sources=["sra"])

    def test_load_returns_non_dataframe_not_strict_returns_empty(self) -> None:
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = "not a dataframe"
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"], strict=False
            )
        assert samples.empty

    def test_returns_dataframe_with_expected_columns(
        self, cfg: r3_config.Config
    ) -> None:
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert isinstance(samples, pd.DataFrame)
        assert not samples.empty
        assert "project" in samples.columns
        assert "organism" in samples.columns

    def test_organism_normalized_homo_sapiens_to_human(
        self, cfg: r3_config.Config
    ) -> None:
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert (samples["organism"] == "human").all()

    def test_organism_column_absent_filled_from_arg(self) -> None:
        """No 'organism' column in metadata -> fill from the organism arg."""
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "study": ["SRP1"],
                "project": ["SRP1"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="mouse", data_sources=["sra"]
            )
        assert (samples["organism"] == "mouse").all()

    def test_study_renamed_to_project_when_project_absent(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "study": ["SRP1"],
                "organism": ["human"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert "project" in samples.columns
        assert "study" not in samples.columns

    def test_project_and_study_identical_study_dropped(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "study": ["SRP1"],
                "organism": ["human"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert "study" not in samples.columns

    def test_project_study_mismatch_raises(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "study": ["SRP_DIFFERENT"],
                "organism": ["human"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="not identical"):
                search.available_samples(organism="human", data_sources=["sra"])

    def test_file_source_normalized_to_basename(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
                "file_source": ["data_sources/sra"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert samples["file_source"].iloc[0] == "sra"

    def test_blank_path_cells_render_the_same_on_every_pandas(self) -> None:
        """Render blank cells as text before they reach the path helpers.

        pandas 3's string dtype otherwise passes them through as floats.
        """
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2"],
                "project": ["SRP1", "SRP2"],
                "organism": ["human", math.nan],
                "file_source": ["data_sources/sra", math.nan],
                "project_home": ["data_sources/sra", math.nan],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert samples["organism"].tolist() == ["human", "nan"]
        assert samples["file_source"].tolist() == ["sra", "nan"]
        assert samples["project_type"].tolist() == ["data_sources", ""]

    def test_metadata_source_renamed_to_project_home(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
                "metadata_source": ["data_sources/sra"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert "project_home" in samples.columns
        assert "metadata_source" not in samples.columns

    def test_project_home_derives_project_type(self) -> None:
        metadata = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
                "project_home": ["data_sources/sra"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert "project_type" in samples.columns
        assert samples["project_type"].iloc[0] == "data_sources"

    def test_rail_id_dropped(self) -> None:
        metadata = pd.DataFrame(
            {
                "rail_id": [123],
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert "rail_id" not in samples.columns

    def test_preferred_columns_ordered_first(self) -> None:
        metadata = pd.DataFrame(
            {
                "extra_col": ["x"],
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
            }
        )
        res = mock.MagicMock()
        res.url = "https://example.org/fake"
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            samples = search.available_samples(
                organism="human", data_sources=["sra"]
            )
        assert samples.columns[0] == "external_id"
        assert "extra_col" in samples.columns

    def test_data_sources_none_uses_all(self, cfg: r3_config.Config) -> None:
        _seed_human_sra(cfg)
        # gtex and tcga not seeded -> strict=False
        with mock.patch("recount3.config.default_config", return_value=cfg):
            samples = search.available_samples(
                organism="human", data_sources=None, strict=False
            )
        assert isinstance(samples, pd.DataFrame)


class TestAvailableProjects:
    def test_empty_samples_returns_empty_dataframe(self) -> None:
        with mock.patch(
            "recount3.search.available_samples", return_value=pd.DataFrame()
        ):
            projects = search.available_projects(organism="human", strict=False)
        assert list(projects.columns) == [
            "project",
            "organism",
            "file_source",
            "project_home",
            "project_type",
            "n_samples",
        ]

    def test_one_row_per_project(self, cfg: r3_config.Config) -> None:
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            projects = search.available_projects(
                organism="human", data_sources=["sra"]
            )
        assert isinstance(projects, pd.DataFrame)
        assert projects["project"].nunique() == len(projects)

    def test_n_samples_correctly_counted(self) -> None:
        samples = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2", "SRR3"],
                "project": ["SRP1", "SRP1", "SRP2"],
                "organism": ["human", "human", "human"],
                "project_home": [
                    "data_sources/sra",
                    "data_sources/sra",
                    "data_sources/sra",
                ],
            }
        )
        with mock.patch(
            "recount3.search.available_samples", return_value=samples
        ):
            projects = search.available_projects(organism="human")
        row_srp1 = projects[projects["project"] == "SRP1"].iloc[0]
        assert row_srp1["n_samples"] == 2

    def test_blank_key_cells_still_count_samples(self) -> None:
        """Projects with missing keys still count their samples."""
        samples = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2", "SRR3"],
                "project": ["SRP1", "SRP1", "SRP2"],
                "organism": ["human", "human", "human"],
                "project_home": [
                    "data_sources/sra",
                    "data_sources/sra",
                    math.nan,
                ],
            }
        )
        with mock.patch(
            "recount3.search.available_samples", return_value=samples
        ):
            projects = search.available_projects(organism="human")
        counts = dict(zip(projects["project"], projects["n_samples"]))
        assert counts == {"SRP1": 2, "SRP2": 1}
        assert projects["project_type"].tolist() == ["data_sources", ""]

    def test_project_type_derived_from_project_home(self) -> None:
        samples = pd.DataFrame(
            {
                "external_id": ["SRR1"],
                "project": ["SRP1"],
                "organism": ["human"],
                "project_home": ["data_sources/sra"],
            }
        )
        with mock.patch(
            "recount3.search.available_samples", return_value=samples
        ):
            projects = search.available_projects(organism="human")
        assert projects["project_type"].iloc[0] == "data_sources"

    def test_no_key_cols_n_samples_undefined(self) -> None:
        """No key columns present -> n_samples column is populated with NA."""
        samples = pd.DataFrame(
            {
                "extra": ["foo"],
            }
        )
        with mock.patch(
            "recount3.search.available_samples", return_value=samples
        ):
            projects = search.available_projects(organism="human")
        assert "n_samples" in projects.columns


class TestProjectHomes:
    def test_empty_projects_returns_correct_columns(self) -> None:
        with mock.patch(
            "recount3.search.available_projects", return_value=pd.DataFrame()
        ):
            homes = search.project_homes(organism="human", strict=False)
        assert "project_home" in homes.columns
        assert "n_projects" in homes.columns

    def test_project_home_column_absent_returns_empty(self) -> None:
        projects = pd.DataFrame({"project": ["SRP1"], "organism": ["human"]})
        with mock.patch(
            "recount3.search.available_projects", return_value=projects
        ):
            homes = search.project_homes(organism="human")
        assert "project_home" in homes.columns
        assert homes.empty

    def test_n_projects_counts_correctly(self) -> None:
        projects = pd.DataFrame(
            {
                "project": ["SRP1", "SRP2"],
                "organism": ["human", "human"],
                "project_home": ["data_sources/sra", "data_sources/sra"],
                "project_type": ["data_sources", "data_sources"],
                "file_source": ["sra", "sra"],
            }
        )
        with mock.patch(
            "recount3.search.available_projects", return_value=projects
        ):
            homes = search.project_homes(organism="human")
        assert homes["n_projects"].iloc[0] == 2

    def test_project_type_derived_when_absent(self) -> None:
        projects = pd.DataFrame(
            {
                "project": ["SRP1"],
                "organism": ["human"],
                "project_home": ["data_sources/sra"],
                "file_source": ["sra"],
            }
        )
        with mock.patch(
            "recount3.search.available_projects", return_value=projects
        ):
            homes = search.project_homes(organism="human")
        assert "project_type" in homes.columns

    def test_file_source_added_as_na_when_absent(self) -> None:
        projects = pd.DataFrame(
            {
                "project": ["SRP1"],
                "organism": ["human"],
                "project_home": ["data_sources/sra"],
                "project_type": ["data_sources"],
            }
        )
        with mock.patch(
            "recount3.search.available_projects", return_value=projects
        ):
            homes = search.project_homes(organism="human")
        assert "file_source" in homes.columns


class TestSamplesForProject:
    def test_returns_sorted_sample_ids(self, cfg: r3_config.Config) -> None:
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            ids = search.samples_for_project(
                organism="human", data_source="sra", project="SRP009615"
            )
        assert isinstance(ids, list)
        assert ids == sorted(ids)

    def test_no_ds_meta_raises(self) -> None:
        with mock.patch(
            "recount3.search.search_data_source_metadata", return_value=[]
        ):
            with pytest.raises(ValueError, match="No data-source metadata"):
                search.samples_for_project(
                    organism="human", data_source="sra", project="SRP1"
                )

    def test_empty_dataframe_raises(self) -> None:
        res = mock.MagicMock()
        res.load.return_value = pd.DataFrame()
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="Empty"):
                search.samples_for_project(
                    organism="human", data_source="sra", project="SRP1"
                )

    def test_non_dataframe_raises(self) -> None:
        res = mock.MagicMock()
        res.load.return_value = "not a DataFrame"
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="Empty"):
                search.samples_for_project(
                    organism="human", data_source="sra", project="SRP1"
                )

    def test_project_column_not_found_raises(self) -> None:
        metadata = pd.DataFrame({"unknown_col": ["x"]})
        res = mock.MagicMock()
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="Project column not found"):
                search.samples_for_project(
                    organism="human", data_source="sra", project="SRP1"
                )

    def test_project_not_in_metadata_raises(self) -> None:
        metadata = pd.DataFrame(
            {"study": ["SRP_OTHER"], "external_id": ["SRR1"]}
        )
        res = mock.MagicMock()
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            with pytest.raises(ValueError, match="not found in metadata"):
                search.samples_for_project(
                    organism="human", data_source="sra", project="SRP1"
                )

    def test_no_sample_col_no_candidates_returns_empty(self) -> None:
        metadata = pd.DataFrame({"study": ["SRP1"], "other": ["x"]})
        res = mock.MagicMock()
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            result = search.samples_for_project(
                organism="human", data_source="sra", project="SRP1"
            )
        assert result == []

    def test_no_sample_col_falls_back_to_candidate_col(self) -> None:
        """Column matching 'run' or 'sample' used as fallback samp_col."""
        metadata = pd.DataFrame({"study": ["SRP1"], "run_count": ["SRR999"]})
        res = mock.MagicMock()
        res.load.return_value = metadata
        with mock.patch(
            "recount3.search.search_data_source_metadata",
            return_value=[res],
        ):
            result = search.samples_for_project(
                organism="human", data_source="sra", project="SRP1"
            )
        assert result == ["SRR999"]

    def test_md_prefix_stripped_before_column_lookup(
        self, cfg: r3_config.Config
    ) -> None:
        """Columns like 'sra.study' must be stripped before proj_keys lookup."""
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            ids = search.samples_for_project(
                organism="human", data_source="sra", project="SRP014565"
            )
        assert "SRR527082" in ids


class TestCreateSampleProjectLists:
    def test_empty_organism_loops_all(self, cfg: r3_config.Config) -> None:
        _seed_human_sra(cfg)
        _seed_mouse_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            sample_ids, project_ids = search.create_sample_project_lists(
                organism=""
            )
        assert isinstance(sample_ids, list)
        assert isinstance(project_ids, list)

    def test_specific_organism_filters(self, cfg: r3_config.Config) -> None:
        _seed_human_sra(cfg)
        with mock.patch("recount3.config.default_config", return_value=cfg):
            sample_ids, project_ids = search.create_sample_project_lists(
                organism="human"
            )
        assert len(project_ids) > 0
        assert isinstance(project_ids[0], str)

    def test_sample_id_column_priority(self) -> None:
        """'external_id' should be picked before fallback columns."""
        samples = pd.DataFrame(
            {
                "external_id": ["SRR1", "SRR2"],
                "run": ["RUN1", "RUN2"],
                "project": ["SRP1", "SRP1"],
            }
        )
        projects = pd.DataFrame({"project": ["SRP1"]})
        with (
            mock.patch(
                "recount3.search.available_samples", return_value=samples
            ),
            mock.patch(
                "recount3.search.available_projects", return_value=projects
            ),
        ):
            sample_ids, _ = search.create_sample_project_lists(organism="human")
        assert "SRR1" in sample_ids
        assert "SRR2" in sample_ids

    def test_no_samples_column_falls_back(self) -> None:
        """Falls back to 'run' when 'external_id' is absent."""
        samples = pd.DataFrame(
            {
                "run": ["RUN1"],
                "project": ["SRP1"],
            }
        )
        projects = pd.DataFrame({"project": ["SRP1"]})
        with (
            mock.patch(
                "recount3.search.available_samples", return_value=samples
            ),
            mock.patch(
                "recount3.search.available_projects", return_value=projects
            ),
        ):
            sample_ids, _ = search.create_sample_project_lists(organism="human")
        assert "RUN1" in sample_ids

    def test_no_recognized_sample_column_yields_empty_samples(self) -> None:
        """For-loop exhausts all priority columns without hit -> empty list."""
        samples = pd.DataFrame({"mystery_col": ["SRR1"], "project": ["SRP1"]})
        projects = pd.DataFrame({"project": ["SRP1"]})
        with (
            mock.patch(
                "recount3.search.available_samples", return_value=samples
            ),
            mock.patch(
                "recount3.search.available_projects", return_value=projects
            ),
        ):
            sample_ids, _ = search.create_sample_project_lists(organism="human")
        assert sample_ids == []

    def test_no_project_column_yields_empty_projects(self) -> None:
        samples = pd.DataFrame({"external_id": ["SRR1"], "other": ["x"]})
        projects = pd.DataFrame({"other": ["x"]})
        with (
            mock.patch(
                "recount3.search.available_samples", return_value=samples
            ),
            mock.patch(
                "recount3.search.available_projects", return_value=projects
            ),
        ):
            _, project_ids = search.create_sample_project_lists(
                organism="human"
            )
        assert project_ids == []

    def test_empty_samples_and_projects(self) -> None:
        with (
            mock.patch(
                "recount3.search.available_samples", return_value=pd.DataFrame()
            ),
            mock.patch(
                "recount3.search.available_projects",
                return_value=pd.DataFrame(),
            ),
        ):
            sample_ids, project_ids = search.create_sample_project_lists(
                organism="human"
            )
        assert sample_ids == []
        assert project_ids == []


class TestSearchProjectAll:
    def _patch_samples(self, sample_ids: list[str]):
        return mock.patch(
            "recount3.search.samples_for_project", return_value=sample_ids
        )

    def test_returns_resources_sorted(self) -> None:
        with self._patch_samples(["SRR387777"]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=False,
            )
        assert isinstance(result, list)
        assert len(result) > 0

    def test_includes_gene_and_exon_resources(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=["gene", "exon"],
                include_bigwig=False,
                include_metadata=False,
                junction_extension=(),
            )
        resource_types = {res.description.resource_type for res in result}
        assert "count_files_gene_or_exon" in resource_types
        assert "annotations" in resource_types

    def test_no_genomic_units_skips_counts(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=[],
                include_metadata=False,
                junction_extension=(),
                include_bigwig=False,
            )
        resource_types = {res.description.resource_type for res in result}
        assert "count_files_gene_or_exon" not in resource_types
        assert "annotations" not in resource_types

    def test_include_metadata_adds_metadata_resources(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_metadata=True,
                genomic_units=[],
                junction_extension=(),
                include_bigwig=False,
            )
        resource_types = {res.description.resource_type for res in result}
        assert "metadata_files" in resource_types

    def test_exclude_metadata(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_metadata=False,
                genomic_units=[],
                junction_extension=(),
                include_bigwig=False,
            )
        resource_types = {res.description.resource_type for res in result}
        assert "metadata_files" not in resource_types

    def test_include_bigwig_adds_bigwig_resources(self) -> None:
        with self._patch_samples(["SRR387777", "SRR387778"]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=True,
                include_metadata=False,
                genomic_units=[],
                junction_extension=(),
            )
        resource_types = {res.description.resource_type for res in result}
        assert "bigwig_files" in resource_types

    def test_include_bigwig_empty_samples_no_bigwig(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=True,
                include_metadata=False,
                genomic_units=[],
                junction_extension=(),
            )
        resource_types = {res.description.resource_type for res in result}
        assert "bigwig_files" not in resource_types

    def test_empty_junction_extension_skips_junctions(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                junction_extension=(),
                include_metadata=False,
                genomic_units=[],
                include_bigwig=False,
            )
        resource_types = {res.description.resource_type for res in result}
        assert "count_files_junctions" not in resource_types

    def test_annotations_all_expands(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                annotations="all",
                genomic_units=["gene"],
                include_metadata=False,
                junction_extension=(),
                include_bigwig=False,
            )
        ann_resources = [
            res
            for res in result
            if res.description.resource_type == "annotations"
        ]
        assert len(ann_resources) == len(search.annotation_options("human"))

    def test_invalid_project_raises_when_enumerating_bigwig_samples(
        self,
    ) -> None:
        with mock.patch(
            "recount3.search.samples_for_project",
            side_effect=ValueError("Project 'NOPE' not found"),
        ):
            with pytest.raises(ValueError, match="not found"):
                search.search_project_all(
                    organism="human",
                    data_source="sra",
                    project="NOPE",
                    include_bigwig=True,
                )

    def test_invalid_project_yields_no_bigwigs_when_not_strict(self) -> None:
        with mock.patch(
            "recount3.search.samples_for_project",
            side_effect=ValueError("Project 'NOPE' not found"),
        ):
            found = search.search_project_all(
                organism="human",
                data_source="sra",
                project="NOPE",
                include_bigwig=True,
                strict=False,
            )
        types = {res.description.resource_type for res in found}
        assert "bigwig_files" not in types
        assert found

    def test_sample_index_is_untouched_without_bigwig(self) -> None:
        """The data source's whole sample index is a large download.

        Nothing but BigWig discovery consumes it, and R's
        create_rse_manual() never reads it either, so a project that is
        absent from it -- or a mirror that omits it -- must not stop a
        gene, exon or junction bundle from being discovered.
        """
        with mock.patch(
            "recount3.search.samples_for_project",
            side_effect=AssertionError("sample index must not be read"),
        ) as samples_for_project:
            found = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=False,
            )
        samples_for_project.assert_not_called()
        assert found

    def test_result_is_deterministically_sorted(self) -> None:
        with self._patch_samples([]):
            first = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=False,
            )
            second = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                include_bigwig=False,
            )
        assert [res.url for res in first] == [res.url for res in second]

    def test_gene_only_genomic_unit(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=["gene"],
                include_metadata=False,
                junction_extension=(),
                include_bigwig=False,
            )
        count_resources = [
            res
            for res in result
            if res.description.resource_type == "count_files_gene_or_exon"
        ]
        genomic_units_found = {
            getattr(res.description, "genomic_unit", None)
            for res in count_resources
        }
        assert "gene" in genomic_units_found
        assert "exon" not in genomic_units_found

    def test_exon_only_genomic_unit(self) -> None:
        with self._patch_samples([]):
            result = search.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=["exon"],
                include_metadata=False,
                junction_extension=(),
                include_bigwig=False,
            )
        count_resources = [
            res
            for res in result
            if res.description.resource_type == "count_files_gene_or_exon"
        ]
        genomic_units_found = {
            getattr(res.description, "genomic_unit", None)
            for res in count_resources
        }
        assert "exon" in genomic_units_found
        assert "gene" not in genomic_units_found


class TestCollectionDiscovery:
    def test_collection_inventory(
        self, collection_mirror: pathlib.Path
    ) -> None:
        (listing,) = search.search_collections()
        assert listing.arcname == (
            "human/collections/curated/metadata/curated.recount_project.gz"
        )
        assert search.search_collections(organism="mouse") == []
        (collection_mirror / "human" / "homes_index").unlink()
        assert [res.arcname for res in search.search_collections()] == [
            listing.arcname
        ]

        samples = search.available_samples(collection="curated")
        assert samples["external_id"].tolist() == ["SRR527082", "DRR057224"]
        assert samples["project_type"].tolist() == [
            "collections",
            "collections",
        ]
        assert samples["file_source"].tolist() == ["sra", "sra"]
        projects = search.available_projects(collection="curated")
        assert projects["project"].tolist() == ["SRP014565", "DRP004088"]
        assert projects["n_samples"].tolist() == [1, 1]
        homes = search.project_homes(collection="curated")
        assert homes["project_home"].tolist() == ["collections/curated"]
        assert homes["n_projects"].tolist() == [2]

    @pytest.mark.parametrize(
        ("organism", "expected"),
        [
            ("human", ["ccle", "geuvadis_smartseq", "gtex_geuvadis"]),
            ("mouse", []),
        ],
    )
    def test_upstream_test_mirror_catalog(
        self, cfg: r3_config.Config, organism: str, expected: list[str]
    ) -> None:
        cfg = dataclasses.replace(
            cfg, base_url="https://snaptron.cs.jhu.edu/data/temp/recount3/"
        )
        assert [
            res.description.collection
            for res in search.search_collections(organism=organism, config=cfg)
        ] == expected

    def test_collection_inventory_rejects_conflicting_and_missing_inputs(
        self,
        collection_mirror: pathlib.Path,
    ) -> None:
        with pytest.raises(
            ValueError, match="either data_sources or collection"
        ):
            search.available_samples(data_sources="sra", collection="curated")
        with pytest.raises(RuntimeError, match="Failed to load any collection"):
            search.available_samples(collection="missing")

    def test_collection_search_selects_member_bigwigs(
        self,
        collection_mirror: pathlib.Path,
    ) -> None:
        options = {"collection": "curated", "genomic_units": "gene"}
        resources = search.search_collection(**options, include_bigwig=True)
        coverage = [
            res.description.sample
            for res in resources
            if res.description.resource_type == "bigwig_files"
        ]
        assert coverage == ["SRR527082", "DRR057224"]
        with pytest.raises(ValueError, match="No projects found"):
            search.search_collection(**options, project="SRP009615")

    @pytest.mark.parametrize(
        ("table", "error", "message"),
        [
            (None, TypeError, "Expected a collection membership table"),
            (pd.DataFrame(), ValueError, "membership is missing columns"),
            (
                pd.DataFrame(
                    {
                        "project": [None],
                        "file_source": [""],
                        "external_id": ["S1"],
                        "rail_id": [4],
                    }
                ),
                ValueError,
                "Missing collection project",
            ),
            (
                pd.DataFrame(
                    {
                        "project": ["P1"],
                        "file_source": ["collections/foo"],
                        "external_id": ["S1"],
                        "rail_id": [4],
                    }
                ),
                ValueError,
                "Invalid collection source home",
            ),
            (
                pd.DataFrame(
                    {
                        "project": ["P1"],
                        "study": ["P2"],
                        "file_source": ["data_sources/sra"],
                        "external_id": ["S1"],
                        "rail_id": [4],
                    }
                ),
                ValueError,
                "Collection project and study columns differ",
            ),
        ],
    )
    def test_collection_search_validates_membership(
        self, table: pd.DataFrame | None, error: type[Exception], message: str
    ) -> None:
        with mock.patch.object(
            r3_resource.R3Resource, "load", return_value=table
        ):
            with pytest.raises(error, match=message):
                search.search_collection(collection="curated")
            with pytest.raises(error, match=message):
                search.available_samples(collection="curated")


class TestAnnotationLabel:
    """The inverse of ``annotation_ext``, used to name annotations."""

    @pytest.mark.parametrize(
        "organism,extension,expected",
        [
            ("human", "G026", "gencode_v26"),
            ("human", "G029", "gencode_v29"),
            ("human", "F006", "fantom6_cat"),
            ("human", "R109", "refseq"),
            ("human", "ERCC", "ercc"),
            ("human", "SIRV", "sirv"),
            ("mouse", "M023", "gencode_v23"),
        ],
    )
    def test_known_extensions_are_named(
        self, organism: str, extension: str, expected: str
    ) -> None:
        assert search.annotation_label(organism, extension) == expected

    @pytest.mark.parametrize("organism", ["human", "mouse"])
    def test_round_trips_with_annotation_ext(self, organism: str) -> None:
        for name, extension in search.annotation_options(organism).items():
            assert search.annotation_label(organism, extension) == name
            assert search.annotation_ext(organism, name) == extension

    def test_input_is_case_and_whitespace_insensitive(self) -> None:
        assert search.annotation_label("  HUMAN ", "  g026 ") == "gencode_v26"

    def test_an_unknown_build_is_reported_rather_than_refused(self) -> None:
        """A custom mirror may publish a build this release never saw."""
        assert search.annotation_label("human", "Z999") == "Z999"
        assert search.annotation_label("mouse", "G026") == "G026"

    @pytest.mark.parametrize("organism", [None, "", "hamster"])
    def test_an_unknown_organism_returns_the_extension(
        self, organism: str | None
    ) -> None:
        assert search.annotation_label(organism, "G026") == "G026"

    @pytest.mark.parametrize("extension", ["", "   "])
    def test_a_blank_extension_is_a_caller_mistake(
        self, extension: str
    ) -> None:
        with pytest.raises(ValueError, match="non-empty"):
            search.annotation_label("human", extension)
