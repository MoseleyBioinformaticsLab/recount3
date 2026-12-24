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
from recount3 import _ranges
from recount3 import _sample_metadata
from recount3 import _selection
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from tests import _helpers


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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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


class TestR3ResourceBundleBasic:
    def test_default_empty_bundle(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        assert bundle.resources == []
        assert bundle.organism is None
        assert bundle.data_source is None
        assert bundle.project is None

    def test_add_resource(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        res = _helpers.mock_resource()
        bundle.add(res)
        assert len(bundle.resources) == 1

    def test_extend_resources(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        first_res = _helpers.mock_resource()
        second_res = _helpers.mock_resource()
        bundle.extend([first_res, second_res])
        assert len(bundle.resources) == 2

    def test_extend_with_generator(self) -> None:
        bundle = r3_bundle.R3ResourceBundle()
        bundle.extend((_helpers.mock_resource() for _ in range(3)))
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
        first_res = _helpers.mock_resource()
        second_res = _helpers.mock_resource()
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
        res = _helpers.mock_resource()
        cause = failure("fail")
        res.load.side_effect = cause
        other = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res, other])
        with pytest.raises(failure) as raised:
            bundle.load(strict=True)
        assert raised.value is cause
        other.load.assert_not_called()

    def test_non_strict_skips_errors(self) -> None:
        first_res = _helpers.mock_resource()
        first_res.load.side_effect = errors.LoadError("fail")
        second_res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.load(strict=False)
        second_res.load.assert_called_once()

    @pytest.mark.parametrize(
        "failure", [errors.CacheError, errors.ConfigurationError, RuntimeError]
    )
    def test_best_effort_load_propagates_unrelated_errors(self, failure):
        res = _helpers.mock_resource()
        res.load.side_effect = failure("unexpected")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(failure, match="unexpected"):
            bundle.load(strict=False)
        with pytest.raises(failure, match="unexpected"):
            list(bundle.iter_loaded(autoload=True))

    def test_force_flag_passed_through(self) -> None:
        res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.load(force=True)
        res.load.assert_called_once_with(force=True)


class TestR3ResourceBundleIterLoaded:
    def test_yields_only_loaded_resources(self) -> None:
        counts = _helpers.gene_counts()
        loaded = _helpers.mock_resource(loaded_data=counts)
        unloaded = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[loaded, unloaded])
        results = list(bundle.iter_loaded())
        assert len(results) == 1
        assert results[0][0] is loaded

    def test_autoload_triggers_load(self) -> None:
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource()
        res.is_loaded.return_value = False
        res.load.side_effect = lambda: setattr(res, "_auto_loaded", True)

        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        res.get_loaded.return_value = counts
        res.is_loaded.side_effect = [False, True]
        results = list(bundle.iter_loaded(autoload=True))
        res.load.assert_called_once()

    def test_autoload_skips_on_exception(self) -> None:
        res = _helpers.mock_resource()
        res.is_loaded.return_value = False
        res.load.side_effect = errors.DownloadError("fail")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_loaded(autoload=True))
        assert results == []

    def test_resource_type_filter(self) -> None:
        counts = _helpers.gene_counts()
        gene_res = _helpers.mock_resource(
            "count_files_gene_or_exon", loaded_data=counts
        )
        metadata_res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(loaded_data=counts)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        items = bundle.get_loaded()
        assert len(items) == 1
        assert items[0] is counts


class TestR3ResourceBundleIterBigwig:
    def test_yields_bigwig_resources(self) -> None:

        reader = mock.MagicMock(spec=_bigwig.BigWigFile)
        res = _helpers.mock_resource("bigwig_files", loaded_data=reader)
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_bigwig(autoload=False))
        assert len(results) == 1
        assert results[0][1] is reader

    def test_skips_non_bigwig_objects(self) -> None:
        # Loaded data is a DataFrame, not a BigWigFile
        res = _helpers.mock_resource(
            "bigwig_files", loaded_data=_helpers.gene_counts()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        results = list(bundle.iter_bigwig(autoload=False))
        assert results == []


class TestR3ResourceBundleFilter:
    def test_filter_by_resource_type_string(self) -> None:
        gene_res = _helpers.mock_resource("count_files_gene_or_exon")
        metadata_res = _helpers.mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        filtered = bundle.filter(resource_type="count_files_gene_or_exon")
        assert len(filtered.resources) == 1

    def test_filter_by_resource_type_tuple(self) -> None:
        gene_res = _helpers.mock_resource("count_files_gene_or_exon")
        junction_res = _helpers.mock_resource("count_files_junctions")
        metadata_res = _helpers.mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(
            resources=[gene_res, junction_res, metadata_res]
        )
        filtered = bundle.filter(
            resource_type=("count_files_gene_or_exon", "count_files_junctions")
        )
        assert len(filtered.resources) == 2

    def test_filter_iterator_applies_to_every_resource(self) -> None:
        first = _helpers.mock_resource(project="P1")
        second = _helpers.mock_resource(project="P2")
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_helpers.mock_resource(project="P0"), first, second]
        )
        filtered = bundle.filter(
            project=iter(["P1", "P2"]), resource_type=lambda t: "count" in t
        )
        assert filtered.resources == [first, second]

    def test_filter_invert(self) -> None:
        gene_res = _helpers.mock_resource("count_files_gene_or_exon")
        metadata_res = _helpers.mock_resource("metadata_files")
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, metadata_res])
        filtered = bundle.filter(resource_type="metadata_files", invert=True)
        assert len(filtered.resources) == 1
        assert (
            filtered.resources[0].description.resource_type
            == "count_files_gene_or_exon"
        )

    def test_filter_by_predicate(self) -> None:
        first_res = _helpers.mock_resource("count_files_gene_or_exon")
        first_res.url = "http://example.com/gene.gz"
        second_res = _helpers.mock_resource("count_files_gene_or_exon")
        second_res.url = "http://example.com/other.gz"
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        filtered = bundle.filter(
            predicate=lambda res: "gene" in (res.url or "")
        )
        assert len(filtered.resources) == 1

    def test_predicate_exception_treated_as_false(self) -> None:
        res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        filtered = bundle.filter(predicate=lambda res: 1 / 0)  # type: ignore[arg-type]
        assert len(filtered.resources) == 0

    def test_preserves_bundle_identity(self) -> None:
        bundle = r3_bundle.R3ResourceBundle(
            resources=[_helpers.mock_resource()],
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
            resources=[_helpers.mock_resource(), _helpers.mock_resource()]
        )
        assert len(bundle.filter().resources) == 2


class TestR3ResourceBundleConvenienceFilters:
    def _bundle_with_types(self, *types: str) -> r3_bundle.R3ResourceBundle:
        return r3_bundle.R3ResourceBundle(
            resources=[_helpers.mock_resource(t) for t in types]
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
        res = _helpers.mock_resource()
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
        counts = _helpers.mock_resource(genomic_unit="gene")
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
        counts = _helpers.mock_resource(
            genomic_unit="gene", loaded_data=_helpers.gene_counts()
        )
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
        loaded = _helpers.mock_resource(
            genomic_unit="gene", loaded_data=_helpers.gene_counts()
        )
        missing = _helpers.mock_resource(genomic_unit="gene")
        missing.load.side_effect = failure("second project failed")
        metadata = _helpers.mock_resource("metadata_files")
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
        counts = _helpers.mock_resource(genomic_unit="gene")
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
            resources=[_helpers.mock_resource("metadata_files")]
        )
        with pytest.raises(ValueError, match="No count-file resources"):
            bundle.stack_count_matrices()

    def test_raises_mixed_families_compat_family(self) -> None:
        gene_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
        )
        junction_res = _helpers.mock_resource(
            "count_files_junctions",
            loaded_data=_helpers.gene_counts(),
            junction_type="ALL",
            junction_extension="MM",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, junction_res])
        with pytest.raises(
            errors.CompatibilityError, match="Incompatible count families"
        ):
            bundle.stack_count_matrices(compat="family")

    def test_raises_mixed_features_compat_feature(self) -> None:
        gene_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
        )
        exon_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="exon",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[gene_res, exon_res])
        with pytest.raises(
            errors.CompatibilityError, match="Feature-level incompatibility"
        ):
            bundle.stack_count_matrices(compat="feature")

    def test_raises_unknown_compat(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Unknown compat mode"):
            bundle.stack_count_matrices(compat="invalid")  # type: ignore[arg-type]

    def test_raises_no_loaded_frames(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="gene"
        )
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
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle.stack_count_matrices(autoload=False)
        assert isinstance(result, pd.DataFrame)
        assert result.shape == counts.shape

    def test_stacks_two_gene_resources(self) -> None:
        first_counts = _helpers.gene_counts(samples=["SRR001", "SRR002"])
        second_counts = _helpers.gene_counts(samples=["SRR003", "SRR004"])
        first_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=first_counts,
            genomic_unit="gene",
        )
        second_res = _helpers.mock_resource(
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
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=_helpers.gene_counts(),
            genomic_unit=genomic_unit,
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._stack_counts_for(
            genomic_unit=genomic_unit, autoload=False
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
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        result = bundle._stack_counts_for(
            genomic_unit="junction", autoload=False
        )
        assert isinstance(result, pd.DataFrame)

    def test_raises_with_load_errors_gene(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="gene"
        )
        res.load.side_effect = RuntimeError("load failed")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(RuntimeError, match="load failed"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=True)

    def test_raises_with_load_errors_junction(self) -> None:
        res = _helpers.mock_resource(
            "count_files_junctions",
            junction_type="ALL",
            junction_extension="MM",
        )
        res.load.side_effect = RuntimeError("load failed")
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(RuntimeError, match="load failed"):
            bundle._stack_counts_for(genomic_unit="junction", autoload=True)


@pytest.mark.requires_biocpy
class TestToSummarizedExperiment:
    def _bundle_with_gene_counts(
        self,
        counts: pd.DataFrame | None = None,
        annotation_extension: str = "G026",
    ) -> r3_bundle.R3ResourceBundle:
        if counts is None:
            counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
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
        res = _helpers.mock_resource(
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
        reached by forcing that function to return empty alignment.
        """
        bundle = self._bundle_with_gene_counts()
        empty = pd.DataFrame({"external_id": pd.array([], dtype="string")})
        empty.attrs["recount3_metadata_provenance"] = {}
        with mock.patch.object(
            _sample_metadata,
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
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts()
        res = _helpers.mock_resource(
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
        mm_res, rr_res = _helpers.junction_resources(
            project="SRP001",
            samples=["S1"],
            rr_frame=_helpers.rr_frame().assign(mm_row=0),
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

        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = coordinates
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

        counts = _helpers.gene_counts()
        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = invalid_coordinates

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
        counts = _helpers.gene_counts()
        mm_res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts()
        mm_res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts(features=["NONEXISTENT_GENE_XYZ"])
        count_res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts(features=["0", "1"], samples=["SRR001"])

        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = coordinates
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
        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = coordinates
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
        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = coordinates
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
        res = _helpers.mock_resource(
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
        first_res = _helpers.mock_resource()
        second_res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.download(dest="/some/dir")
        first_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )
        second_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )

    def test_overwrite_flag_forwarded(self) -> None:
        res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.download(dest=".", overwrite=True)
        res.download.assert_called_once_with(
            path=".", cache_mode="enable", overwrite=True
        )

    def test_cache_mode_forwarded(self) -> None:
        res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        bundle.download(dest=".", cache="update")
        res.download.assert_called_once_with(
            path=".", cache_mode="update", overwrite=False
        )

    def test_pathlike_dest_forwarded(self) -> None:
        res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        dest = pathlib.Path("/some/dir")
        bundle.download(dest=dest)
        res.download.assert_called_once_with(
            path=dest, cache_mode="enable", overwrite=False
        )

    def test_pathlike_dest_forwarded_in_parallel(self) -> None:
        resources = [_helpers.mock_resource() for _ in range(3)]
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
        resources = [_helpers.mock_resource() for _ in range(5)]
        bundle = r3_bundle.R3ResourceBundle(resources=resources)
        bundle.download(dest="/some/dir", max_workers=4)
        for res in resources:
            res.download.assert_called_once_with(
                path="/some/dir", cache_mode="enable", overwrite=False
            )

    def test_max_workers_one_is_sequential(self) -> None:
        first_res = _helpers.mock_resource()
        second_res = _helpers.mock_resource()
        bundle = r3_bundle.R3ResourceBundle(resources=[first_res, second_res])
        bundle.download(dest="/some/dir", max_workers=1)
        first_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )
        second_res.download.assert_called_once_with(
            path="/some/dir", cache_mode="enable", overwrite=False
        )

    def test_download_error_propagates(self) -> None:
        good = _helpers.mock_resource()
        bad = _helpers.mock_resource()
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
        counts = _helpers.gene_counts()
        good_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bad_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=counts,
            genomic_unit="gene",
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[good_res, bad_res])

        original = _selection._count_compat_keys
        call_count = {"n": 0}

        def patched(res: Any) -> tuple[str, str]:
            call_count["n"] += 1
            if call_count["n"] == 2:
                raise ValueError("forced error")
            return original(res)

        with mock.patch.object(
            _selection, "_count_compat_keys", side_effect=patched
        ):
            result = bundle.stack_count_matrices(autoload=False)
        assert isinstance(result, pd.DataFrame)


class TestStackCountMatricesSkipsNonCount:
    """Cover line 1824: continue when rtype not in wanted during iter_loaded."""

    def test_loaded_non_count_resource_skipped(self) -> None:
        gene_counts = _helpers.gene_counts()
        gene_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            loaded_data=gene_counts,
            genomic_unit="gene",
        )
        metadata_res = _helpers.mock_resource(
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
        count_res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts(
            features=["jxn1", "jxn2"], samples=["SRR001"]
        )
        mm_res = _helpers.mock_resource(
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

        mm_res = _helpers.mock_resource(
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
        rr_res._load_junction_ranges.return_value = coordinates
        rr_res.is_loaded.return_value = True

        bundle = r3_bundle.R3ResourceBundle(resources=[mm_res, rr_res])
        rse = bundle.to_ranged_summarized_experiment(
            genomic_unit="junction",
            prefer_rr_junction_coordinates=True,
            autoload=True,
        )
        rr_res._load_junction_ranges.assert_called_once_with(download=True)
        assert rse is not None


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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
        ranges = self._ranges(["other1", "other2"])
        with pytest.raises(ValueError, match="Range identifiers do not match"):
            r3_bundle._construct_ranged_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"a": [1, 2]}),
                column_data=pd.DataFrame({"b": ["x", "y"]}),
                ranges=ranges,
                assay_name="raw",
            )


class TestMergeCountFrames:
    def test_rejects_an_unknown_join_policy(self) -> None:
        with pytest.raises(ValueError, match="join_policy must be"):
            r3_bundle._merge_count_frames([_helpers.gene_counts()], "left")

    def test_rejects_duplicate_feature_ids_across_projects(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2"], samples=["S2"])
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
            _helpers.mock_resource(
                "count_files_gene_or_exon",
                loaded_data=_helpers.gene_counts(),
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
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="gene"
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[res])
        with pytest.raises(ValueError, match="Count resource is not loaded"):
            bundle._stack_counts_for(genomic_unit="gene", autoload=False)

    def test_non_dataframe_counts_are_an_error(self) -> None:
        res = _helpers.mock_resource(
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
        res = _helpers.mock_resource(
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
        res = _helpers.mock_resource(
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
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_helpers.rr_frame()
        )
        bundle = r3_bundle.R3ResourceBundle(resources=[mm1, rr1, mm2, rr2])
        out = bundle._stack_counts_for(genomic_unit="junction", autoload=False)
        assert list(out.index) == ["chr1:1-100:+", "chr1:200-300:-"]
        assert list(out.columns) == ["S1", "S2", "S3", "S4"]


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
            resources=[_helpers.mock_resource("metadata_files")]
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
            _helpers.mock_resource(
                "count_files_gene_or_exon",
                loaded_data=_helpers.gene_counts(samples=samples),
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
        counts = _helpers.gene_counts(features=["ENSG001.1", "ENSG002.1"])

        count_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url=shared_url,
            loaded_data=counts,
            genomic_unit="gene",
            annotation_extension="G026",
        )
        annotation_res = _helpers.annotation_resource(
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
            _helpers.gene_counts(features=["G1", "G2"], samples=["S1"]),
            _helpers.gene_counts(features=["G2", "G3"], samples=["S2"]),
        ]

    def test_inner_join_keeps_only_shared_features(self) -> None:
        out = r3_bundle._merge_count_frames(self._frames(), "inner")
        assert list(out.index) == ["G2"]
        assert list(out.columns) == ["S1", "S2"]

    def test_outer_join_unions_features_and_fills_new_rows(self) -> None:
        out = r3_bundle._merge_count_frames(self._frames(), "outer")
        assert list(out.index) == ["G1", "G2", "G3"]
        assert out.loc["G1", "S2"] == 0
        assert out.loc["G3", "S1"] == 0


class TestMakeUniqueNamesSuffixCollision:
    def test_generated_suffix_skips_a_real_feature_name(self) -> None:
        assert r3_bundle._make_unique_names(["a", "a", "a__dup2"]) == [
            "a",
            "a__dup3",
            "a__dup2",
        ]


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
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_helpers.rr_frame()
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
        count_res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            url="http://example.com/gene.gz",
            loaded_data=_helpers.gene_counts(),
            genomic_unit="gene",
            annotation_extension="G026",
        )
        annotation_res = _helpers.annotation_resource(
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
        with mock.patch.object(_ranges, "_read_gtf_dataframe") as reader:
            second = bundle.to_ranged_summarized_experiment(
                genomic_unit="gene", autoload=False
            )

        reader.assert_not_called()
        assert list(second.get_row_names()) == list(first.get_row_names())
        assert list(second.get_row_ranges().get_start()) == [1, 200]

    def test_multi_project_junctions_keep_the_prepared_ranges(self) -> None:
        mm1, rr1 = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
        )
        mm2, rr2 = _helpers.junction_resources(
            project="SRP002", samples=["S3", "S4"], rr_frame=_helpers.rr_frame()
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
        _helpers.assert_identical_frames(
            out, _reference_merge_count_frames(frames, "outer")
        )

    def test_an_empty_inner_join_has_no_rows_and_keeps_dtypes(self) -> None:
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        second = _loader_frame(
            np.array([[2.0]]), ["b"], ["S2"], dtype=np.float64
        )
        out = r3_bundle._merge_count_frames([first, second], "inner")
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
            _helpers.assert_identical_frames(frame, copy)

    def test_repeated_sample_labels_across_frames_are_kept(self) -> None:
        first = _loader_frame(np.array([[1], [2]]), ["a", "b"], ["S1"])
        second = _loader_frame(np.array([[3]]), ["b"], ["S1"])
        out = r3_bundle._merge_count_frames([first, second], "outer")
        assert list(out.columns) == ["S1", "S1"]
        np.testing.assert_array_equal(out.to_numpy(), [[1, 0], [2, 3]])

    def test_mixed_index_dtypes_join_like_pandas(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2", "G3"], samples=["S2"])
        second.index = pd.Index(["G2", "G3"], dtype=object)
        for policy in ("inner", "outer"):
            _helpers.assert_identical_frames(
                r3_bundle._merge_count_frames([first, second], policy),
                _reference_merge_count_frames([first, second], policy),
            )

    def test_an_empty_frame_joins_like_pandas(self) -> None:
        empty = _loader_frame(np.zeros((0, 1)), [], ["S0"])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for frames in ([empty, first], [first, empty]):
            for policy in ("inner", "outer"):
                _helpers.assert_identical_frames(
                    r3_bundle._merge_count_frames(frames, policy),
                    _reference_merge_count_frames(frames, policy),
                )

    def test_frames_without_columns_join_like_pandas(self) -> None:
        bare = _loader_frame(np.zeros((2, 0)), ["b", "z"], [])
        first = _loader_frame(np.array([[1]]), ["a"], ["S1"])
        for policy in ("inner", "outer"):
            _helpers.assert_identical_frames(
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
        _helpers.assert_identical_frames(
            r3_bundle._merge_count_frames(frames, policy), expected
        )


class TestMergeCountFramesContract:
    def test_a_single_frame_is_returned_without_copying_its_data(
        self,
    ) -> None:
        frame = _helpers.gene_counts()
        out = r3_bundle._merge_count_frames([frame], "outer")
        assert out is not frame
        assert np.shares_memory(out.to_numpy(), frame.to_numpy())

    def test_identical_indexes_may_repeat_feature_ids(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        second = _helpers.gene_counts(features=["G1", "G1"], samples=["S2"])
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
            r3_bundle._merge_count_frames([_helpers.gene_counts()], "left")
        repeated = _helpers.gene_counts(features=["G1", "G1"], samples=["S1"])
        with pytest.raises(
            errors.CompatibilityError,
            match=r"^Cannot align duplicate feature IDs across projects\.$",
        ):
            r3_bundle._merge_count_frames(
                [repeated, _helpers.gene_counts()], "outer"
            )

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
        _helpers.assert_identical_frames(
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
        _helpers.assert_identical_frames(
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
    def _interleaved_bundle() -> tuple[r3_bundle.R3ResourceBundle, list[str]]:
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
        mm_res, rr_res = _helpers.junction_resources(
            project="SRP001", samples=["S1", "S2"], rr_frame=_helpers.rr_frame()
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
        res = _helpers.mock_resource(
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
        counts = _helpers.gene_counts()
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
        counts = _helpers.gene_counts()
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
        repeated = _helpers.gene_counts(samples=["S1", "S1"])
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
        unloaded = _helpers.mock_resource(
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


class TestConstructionStaysLinear:
    """Guard the choices that keep SE/RSE construction linear in its data.

    Each test forbids the operation whose cost grows faster than the input:
    a sparse ``take`` expands a column to the full target length, pairwise
    unions rehash the growing union per project, per-project scans of the
    bundle are quadratic in projects, and ``iterrows`` builds every metadata
    column for every sample.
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
                policy: r3_bundle._merge_count_frames(frames, policy)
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
            merged = r3_bundle._merge_count_frames(frames, "inner")
        _helpers.assert_identical_frames(merged, expected)

    def test_the_outer_join_is_not_built_pairwise(self) -> None:
        frames = TestMergeCountFramesCharacterization._three_loader_frames()
        with _helpers.forbid(pd.Index, "union"):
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
            _helpers.forbid(pd.Index, "append"),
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
        original = _selection._project_key

        def counting(res: Any) -> Any:
            nonlocal calls
            calls += 1
            return original(res)

        with mock.patch.object(_selection, "_project_key", counting):
            counts, *_ = bundle._prepare_experiment(
                genomic_unit="gene",
                annotation_extension=None,
                join_policy="inner",
                metadata_join="inner",
                autoload=False,
            )
        assert counts.shape[1] == 40
        assert calls <= 10 * len(resources)

    def test_dense_merges_skip_sparse_reindexing(self) -> None:
        first = _helpers.gene_counts(features=["G1", "G2"], samples=["S1"])
        second = _helpers.gene_counts(features=["G2", "G3"], samples=["S2"])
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
            _sample_metadata._load_optional_metadata(custom, autoload=True)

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
