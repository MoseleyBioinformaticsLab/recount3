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

import dataclasses
import doctest
import gzip
import logging
import pathlib
from typing import Any
from unittest import mock
import urllib.error
import urllib.parse

import pandas as pd
import pytest

from recount3 import _descriptions
from recount3 import _download
from recount3 import _selection
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from tests import _helpers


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
    result = _selection._normalize_genomic_unit(value)
    assert result == expected


@pytest.mark.parametrize(
    "value",
    ["transcript", "intron", "", "  ", "gene_sums"],
)
def test_normalize_genomic_unit_invalid_raises(value: str) -> None:
    """Invalid genomic units raise ValueError."""
    with pytest.raises(ValueError, match="Invalid genomic_unit"):
        _selection._normalize_genomic_unit(value)


class TestCountCompatKeys:
    def test_gene_or_exon_type(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon",
            genomic_unit="gene",
        )
        family, feature_key = _selection._count_compat_keys(res)
        assert family == "gene_or_exon"
        assert "gene" in feature_key

    def test_exon_type(self) -> None:
        res = _helpers.mock_resource(
            "count_files_gene_or_exon", genomic_unit="exon"
        )
        family, feature_key = _selection._count_compat_keys(res)
        assert family == "gene_or_exon"
        assert "exon" in feature_key

    def test_junctions_type(self) -> None:
        res = _helpers.mock_resource(
            "count_files_junctions",
            junction_type="ALL",
            junction_extension="MM",
        )
        family, feature_key = _selection._count_compat_keys(res)
        assert family == "junctions"
        assert "MM" in feature_key

    def test_unknown_type_raises(self) -> None:
        res = _helpers.mock_resource("bigwig_files")
        with pytest.raises(
            ValueError, match="not a recognized count-file type"
        ):
            _selection._count_compat_keys(res)


class TestPeekGtfFeatureCounts:
    def test_reads_gtf_gz(self) -> None:
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = _helpers.GENE_GTF_GZ
        counts = _selection._peek_gtf_feature_counts(res)
        assert "gene" in counts
        assert counts["gene"] == 2000

    def test_autoload_is_passed_to_the_resource(self) -> None:
        """autoload is the bundle's policy; download= is the resource's."""
        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = _helpers.GENE_GTF_GZ
        _selection._peek_gtf_feature_counts(res, autoload=False)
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
        counts = _selection._peek_gtf_feature_counts(res, max_lines=5)
        assert counts["gene"] == 5

    def test_comment_lines_skipped(self, tmp_path: pathlib.Path) -> None:
        content = '# comment\nchr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "G1"\n'
        gz_path = tmp_path / "test.gtf.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
            handle.write(content)

        res = mock.MagicMock(spec=r3_resource.R3Resource)
        res.ensure_cached.return_value = gz_path
        counts = _selection._peek_gtf_feature_counts(res)
        assert counts.get("gene", 0) == 1
        assert counts.get("#", 0) == 0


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
        counts = _selection._peek_gtf_feature_counts(res)
        assert counts.get("gene", 0) == 1
        assert counts.get("ref", 0) == 0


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
            counts = _selection._peek_gtf_feature_counts(res)
        assert counts["gene"] == 2000
        assert res._cached_path().exists()
        assert _helpers.warning_messages(caplog) == []

    def test_peek_with_autoload_off_raises_and_stays_offline(
        self, local_config: r3_config.Config
    ) -> None:
        res = self._gene_annotation(local_config)
        with pytest.raises(FileNotFoundError):
            _selection._peek_gtf_feature_counts(res, autoload=False)
        assert not res._cached_path().exists()

    def test_selection_on_a_cold_cache_emits_no_warning(
        self, local_config: r3_config.Config, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._gene_annotation(local_config)
        resources = [res]
        with caplog.at_level(logging.DEBUG):
            picked = _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension="G026"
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
        resources = [res]
        picked = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension="G026"
        )
        assert picked is res

    def test_selection_with_autoload_off_stays_offline(
        self, local_config: r3_config.Config, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = self._gene_annotation(local_config)
        resources = [res]
        with caplog.at_level(logging.DEBUG):
            picked = _selection._select_gtf_resource_for_unit(
                resources,
                genomic_unit="gene",
                annotation_extension="G026",
                autoload=False,
            )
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
            counts = _selection._peek_gtf_feature_counts(res)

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
            _selection._peek_gtf_feature_counts(res)

        resources = [res]
        with caplog.at_level(logging.DEBUG):
            picked = _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension="G026"
            )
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
        count_res = _helpers.mock_resource(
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


class TestSelectGtfResourceForUnit:
    def test_no_annotation_resources_returns_none(self) -> None:
        resources = []
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension=None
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

        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension=None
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

        resources = [wrong_res, right_res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension="G026"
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

        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension=None
        )
        assert result is res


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

        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="exon", annotation_extension=None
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

        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension=None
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

        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="gene", annotation_extension=None
        )
        assert result is res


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

        resources = [res]

        with mock.patch.object(
            _selection,
            "_peek_gtf_feature_counts",
            side_effect=OSError("peek fail"),
        ):
            result = _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension=None
            )
        assert result is res


def _write_gtf(path: pathlib.Path, *, feature: str = "gene") -> pathlib.Path:
    """Write a one-row uncompressed GTF naming ``feature`` and return its path."""
    path.write_text(
        f'chr1\tref\t{feature}\t1\t100\t.\t+\t.\t{feature}_id "F1"\n',
        encoding="utf-8",
    )
    return path


class TestSelectGtfResourceForUnitRanking:

    def test_two_exact_unit_matches_are_ambiguous(
        self, tmp_path: pathlib.Path
    ) -> None:
        path = _write_gtf(tmp_path / "genes.gtf")
        resources = [
            _helpers.annotation_resource(
                cached_path=path,
                url_path=f"ann/{name}.gtf.gz",
                url=f"http://example.com/{name}.gtf.gz",
                genomic_unit="gene",
            )
            for name in ("first", "second")
        ]
        with pytest.raises(
            errors.CompatibilityError, match="Multiple matching annotations"
        ):
            _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension=None
            )

    def test_case_insensitive_unit_outranks_an_unlabelled_candidate(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        """``"Gene"`` misses the exact match but still scores highest."""
        labelled = _helpers.annotation_resource(
            cached_path=_write_gtf(tmp_path / "a.gtf"),
            url_path="ann/a.txt",
            url="http://example.com/a.txt",
            genomic_unit="Gene",
        )
        unlabelled = _helpers.annotation_resource(
            cached_path=_write_gtf(tmp_path / "b.gtf"),
            url_path="ann/b.txt",
            url="http://example.com/b.txt",
            genomic_unit=None,
        )
        resources = [unlabelled, labelled]
        with caplog.at_level(logging.INFO):
            result = _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension=None
            )
        assert result is labelled
        assert "Selected annotation resource for gene" in caplog.text

    def test_exon_named_gtf_scores_on_name_and_extension(
        self, tmp_path: pathlib.Path
    ) -> None:
        res = _helpers.annotation_resource(
            cached_path=_write_gtf(tmp_path / "e.gtf", feature="exon"),
            url_path="ann/human.exon_sums.G026.gtf.gz",
            url="http://example.com/human.exon_sums.G026.gtf.gz",
            genomic_unit=None,
        )
        resources = [res]
        result = _selection._select_gtf_resource_for_unit(
            resources, genomic_unit="exon", annotation_extension=None
        )
        assert result is res

    def test_uncached_candidate_is_skipped_when_autoload_is_off(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        res = _helpers.annotation_resource(
            cached_path=tmp_path / "absent.gz",
            url_path="ann/x.gz",
            url="http://example.com/x.gz",
            genomic_unit=None,
        )
        res.ensure_cached.side_effect = FileNotFoundError("not cached")
        resources = [res]
        with caplog.at_level(logging.DEBUG):
            result = _selection._select_gtf_resource_for_unit(
                resources,
                genomic_unit="gene",
                annotation_extension=None,
                autoload=False,
            )
        assert result is res
        assert "autoload is disabled" in caplog.text

    def test_unreadable_candidate_is_logged_and_skipped(
        self, tmp_path: pathlib.Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        corrupt = tmp_path / "bad.gtf.gz"
        corrupt.write_text("this is not gzip", encoding="utf-8")
        higher_scoring = _helpers.annotation_resource(
            cached_path=corrupt,
            url_path="ann/gene_sums.gtf.gz",
            url="http://example.com/gene_sums.gtf.gz",
            genomic_unit=None,
        )
        readable = _helpers.annotation_resource(
            cached_path=_write_gtf(tmp_path / "good.gtf"),
            url_path="ann/g.txt",
            url="http://example.com/g.txt",
            genomic_unit=None,
        )
        resources = [higher_scoring, readable]
        with caplog.at_level(logging.WARNING):
            result = _selection._select_gtf_resource_for_unit(
                resources, genomic_unit="gene", annotation_extension=None
            )
        assert result is readable
        assert "Skipping annotation candidate" in caplog.text


def test_docstring_examples_run() -> None:
    results = doctest.testmod(_selection, raise_on_error=False)
    assert results.attempted > 0
    assert results.failed == 0
