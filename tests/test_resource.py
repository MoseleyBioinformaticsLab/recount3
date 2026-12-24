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

from concurrent import futures
import contextlib
import dataclasses
import errno
import gzip
import hashlib
import inspect
import io
import os
import pathlib
import shutil
import sys
import threading
from typing import Any
from unittest import mock
import urllib.error
import warnings

import pandas as pd
import pytest
from scipy import sparse
import scipy.io

from recount3 import _bigwig
from recount3 import _cache
from recount3 import _descriptions
from recount3 import _download
from recount3 import _filesystem
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from tests import _helpers

_GENE_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "gene_sums"
    / "65"
    / "SRP014565"
    / "sra.gene_sums.SRP014565.G026.gz"
)
_JXN_MM_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "junctions"
    / "65"
    / "SRP014565"
    / "sra.junctions.SRP014565.ALL.MM.gz"
)
_JXN_ID_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "junctions"
    / "65"
    / "SRP014565"
    / "sra.junctions.SRP014565.ALL.ID.gz"
)
_JXN_RR_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "junctions"
    / "65"
    / "SRP014565"
    / "sra.junctions.SRP014565.ALL.RR.gz"
)
_META_MD_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "metadata"
    / "65"
    / "SRP014565"
    / "sra.recount_qc.SRP014565.MD.gz"
)
# Stand-in remote payload for the cache tests, which never reach the network.
_CACHE_URL = "https://example.org/a.gz"


def _make(
    resource_type: str, cfg: r3_config.Config, **kwargs: object
) -> r3_resource.R3Resource:
    """Construct an R3Resource via a registered description."""
    desc = _descriptions.R3ResourceDescription(
        resource_type=resource_type, **kwargs
    )
    return r3_resource.R3Resource(description=desc, config=cfg)


def _fake_cfg(tmp_path: pathlib.Path) -> r3_config.Config:
    """Minimal Config for default_config() mock targets."""
    return r3_config.Config(
        base_url="https://fallback.org/recount3/",
        timeout=10,
        insecure_ssl=False,
        max_retries=1,
        user_agent="u/1",
        cache_dir=tmp_path / "dc",
        cache_disabled=False,
        chunk_size=512,
    )


# ===========================================================================
# _ensure_cached_url
# ===========================================================================


def test_ensure_cached_url_outer_cache_hit(cfg: r3_config.Config) -> None:
    """Returns immediately when the cached file already exists."""
    url = "https://example.org/recount3/human/thing.tsv.gz"
    cache_path = _cache._cache_path(url, cfg.cache_dir)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.touch()
    with mock.patch("recount3._download.download_to_file") as download_to_file:
        result = r3_resource._ensure_cached_url(
            url=url,
            cache_root=cfg.cache_dir,
            cfg=cfg,
            chunk_size=1024,
        )
    assert result == cache_path
    download_to_file.assert_not_called()


def test_ensure_cached_url_inner_lock_check_hit(cfg: r3_config.Config) -> None:
    """Inner lock check returns early when another thread pre-created file."""
    url = "https://example.org/recount3/human/thing2.tsv.gz"
    cache_path = _cache._cache_path(url, cfg.cache_dir)
    cache_path.parent.mkdir(parents=True, exist_ok=True)

    class _SeedOnEnter:

        def __enter__(self) -> _SeedOnEnter:
            cache_path.touch()
            return self

        def __exit__(self, *args: object) -> bool:
            return False

    with mock.patch.object(
        _filesystem, "_path_lock_for_path", return_value=_SeedOnEnter()
    ):
        with mock.patch(
            "recount3._download.download_to_file"
        ) as download_to_file:
            result = r3_resource._ensure_cached_url(
                url=url,
                cache_root=cfg.cache_dir,
                cfg=cfg,
                chunk_size=1024,
            )
    assert result == cache_path
    download_to_file.assert_not_called()


def test_ensure_cached_url_downloads_missing_file(
    cfg: r3_config.Config,
) -> None:
    """Calls download_to_file when file is absent on both checks."""
    url = "https://example.org/recount3/human/thing3.tsv.gz"
    with mock.patch("recount3._download.download_to_file") as download_to_file:
        result = r3_resource._ensure_cached_url(
            url=url,
            cache_root=cfg.cache_dir,
            cfg=cfg,
            chunk_size=512,
        )
    download_to_file.assert_called_once()
    assert download_to_file.call_args.args[0] == url
    assert "thing3.tsv.gz" in result.name


# ===========================================================================
# _read_id_rail_ids
# ===========================================================================


def test_read_id_rail_ids_rail_id_column() -> None:
    """Reads rail_id values from a real compressed junction ID file."""
    ids = r3_resource._read_id_rail_ids(_JXN_ID_GZ)
    assert isinstance(ids, list)
    assert len(ids) == 1
    assert ids[0] == "985131"


def test_read_id_rail_ids_no_rail_id_uses_first_column(
    tmp_path: pathlib.Path,
) -> None:
    """Uses the first column when no 'rail_id' header is present."""
    path = tmp_path / "noid.tsv.gz"
    identifiers = pd.DataFrame({"sample_id": ["S1", "S2"]})
    with gzip.open(path, "wt") as handle:
        identifiers.to_csv(handle, sep="\t", index=False)
    ids = r3_resource._read_id_rail_ids(path)
    assert ids == ["S1", "S2"]


def test_read_id_rail_ids_canonicalizes_widened_numeric_column(
    tmp_path: pathlib.Path,
) -> None:
    """A blank row must not turn the other rail IDs into "123488.0".

    These strings become the junction matrix's column labels and are
    matched against the rail IDs in the sample metadata, so a float
    rendering here would match nothing and drop every sample.
    """
    path = tmp_path / "ids.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("rail_id\tsample\n123488\ta\n\tb\n123474\tc\n")
    assert r3_resource._read_id_rail_ids(path) == ["123488", "<NA>", "123474"]


def test_read_id_rail_ids_empty_dataframe_raises(
    tmp_path: pathlib.Path,
) -> None:
    """Raises LoadError when the parsed DataFrame is empty."""
    path = tmp_path / "empty.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("rail_id\n")  # header only, no rows
    with pytest.raises(errors.LoadError, match="parsed empty"):
        r3_resource._read_id_rail_ids(path)


def test_read_id_rail_ids_empty_list_raises_load_error(
    tmp_path: pathlib.Path,
) -> None:
    """LoadError when rail_ids list is empty despite a non-empty DataFrame.

    This covers the empty-rail-ID guard, which is unreachable via normal
    I/O (a non-empty DataFrame always yields >= 1 items). It is reached by
    mocking pd.read_csv to return a non-empty table and by
    mocking the canonicalizer it is passed through to return a column whose
    tolist() is empty.
    """
    path = tmp_path / "data.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("rail_id\nsome_value\n")

    canonical_ids = mock.MagicMock()
    canonical_ids.astype.return_value.tolist.return_value = []

    rail_ids = mock.MagicMock()
    rail_ids.empty = False
    rail_ids.columns = ["rail_id"]
    rail_ids.__getitem__ = mock.Mock(return_value=mock.MagicMock())

    with (
        mock.patch("recount3.resource.pd.read_csv", return_value=rail_ids),
        mock.patch(
            "recount3._metadata.canonical_identifier_series",
            return_value=canonical_ids,
        ),
    ):
        with pytest.raises(errors.LoadError, match="has no rail IDs"):
            r3_resource._read_id_rail_ids(path)


def test_read_id_rail_ids_python_engine_fallback(
    tmp_path: pathlib.Path,
) -> None:
    """Python engine is used as fallback when C engine raises."""
    path = tmp_path / "data.tsv.gz"
    identifiers = pd.DataFrame({"rail_id": ["999"]})
    with gzip.open(path, "wt") as handle:
        identifiers.to_csv(handle, sep="\t", index=False)

    original = pd.read_csv
    call_count = 0

    def _patched_read_csv(*args: object, **kwargs: object) -> pd.DataFrame:
        nonlocal call_count
        call_count += 1
        if call_count == 1:
            raise pd.errors.ParserError("simulated C engine failure")
        return original(*args, **kwargs)  # type: ignore[arg-type]

    with mock.patch("recount3.resource.pd.read_csv", _patched_read_csv):
        ids = r3_resource._read_id_rail_ids(path)

    assert ids == ["999"]
    assert call_count == 2


# ===========================================================================
# _read_mm_matrix
# ===========================================================================


def test_read_mm_matrix_gz_file() -> None:
    """Reads a .MM.gz file into a CSR sparse array."""
    mat = r3_resource._read_mm_matrix(_JXN_MM_GZ)
    assert isinstance(mat, sparse.csr_array)
    assert mat.ndim == 2


def test_read_mm_matrix_plain_file(tmp_path: pathlib.Path) -> None:
    """Reads a plain (non-compressed) MatrixMarket file."""
    mm_file = tmp_path / "test.mtx"
    scipy.io.mmwrite(str(mm_file), sparse.eye(4, k=1, format="coo"))
    mat = r3_resource._read_mm_matrix(mm_file)
    assert isinstance(mat, sparse.csr_array)
    assert mat.shape == (4, 4)


def test_read_mm_matrix_emits_no_deprecation_warning() -> None:
    """Reading a MatrixMarket file is free of SciPy deprecation warnings."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        mat = r3_resource._read_mm_matrix(_JXN_MM_GZ)
    assert isinstance(mat, sparse.csr_array)


def test_read_mm_matrix_without_spmatrix_support(
    tmp_path: pathlib.Path,
) -> None:
    """Older SciPy releases lack ``spmatrix=`` and must still be supported."""
    mm_file = tmp_path / "legacy.mtx"
    scipy.io.mmwrite(str(mm_file), sparse.eye(3, format="coo"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        with mock.patch.object(r3_resource, "_MMREAD_KWARGS", {}):
            mat = r3_resource._read_mm_matrix(mm_file)
    assert isinstance(mat, sparse.csr_array)
    assert mat.shape == (3, 3)


def test_detect_mmread_kwargs_matches_installed_scipy() -> None:
    """Keyword detection agrees with the installed SciPy signature."""
    supported = "spmatrix" in inspect.signature(scipy.io.mmread).parameters
    expected = {"spmatrix": False} if supported else {}
    assert r3_resource._detect_mmread_kwargs() == expected


def test_detect_mmread_kwargs_handles_unintrospectable_mmread() -> None:
    """Detection degrades to no keywords when the signature is unavailable."""
    with mock.patch.object(
        inspect, "signature", side_effect=ValueError("no signature")
    ):
        assert r3_resource._detect_mmread_kwargs() == {}


def test_read_mm_matrix_bad_file_raises_load_error(
    tmp_path: pathlib.Path,
) -> None:
    """LoadError is raised when the file cannot be parsed."""
    bad = tmp_path / "bad.MM.gz"
    with gzip.open(bad, "wb") as handle:
        handle.write(b"not a matrix market file")
    with pytest.raises(errors.LoadError, match="Failed to read MatrixMarket"):
        r3_resource._read_mm_matrix(bad)


@pytest.mark.parametrize("failure", [PermissionError, RuntimeError, TypeError])
def test_mm_reader_propagates_non_parse_errors(tmp_path, failure):
    cause = failure("read failed")
    with (
        mock.patch.object(scipy.io, "mmread", side_effect=cause),
        pytest.raises(failure) as raised,
    ):
        r3_resource._read_mm_matrix(tmp_path / "counts.MM")
    assert raised.value is cause


def test_read_mm_matrix_non_2d_raises_load_error(
    tmp_path: pathlib.Path,
) -> None:
    """LoadError when parsed object reports ndim != 2."""

    class _FakeMat:
        ndim = 1

    plain = tmp_path / "test2.mtx"
    scipy.io.mmwrite(str(plain), sparse.eye(2, format="coo"))
    with mock.patch.object(scipy.io, "mmread", return_value=_FakeMat()):
        with pytest.raises(errors.LoadError, match="not 2-dimensional"):
            r3_resource._read_mm_matrix(plain)


# ===========================================================================
# R3Resource — construction
# ===========================================================================


def test_post_init_derives_url_from_description(cfg: r3_config.Config) -> None:
    """url=None causes __post_init__ to derive the URL from description."""
    res = _make("data_sources", cfg, organism="human")
    assert res.url is not None
    assert res.url.startswith("https://example.org/recount3/")
    assert "human/homes_index" in res.url


def test_post_init_preserves_explicit_url(cfg: r3_config.Config) -> None:
    """An explicitly-provided URL is kept unchanged."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(
        description=desc,
        url="https://custom.host/file.gz",
        config=cfg,
    )
    assert res.url == "https://custom.host/file.gz"


def test_post_init_config_none_calls_default_config(
    tmp_path: pathlib.Path,
) -> None:
    """default_config() is called when config=None in __post_init__."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    fallback = _fake_cfg(tmp_path)
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource(description=desc)
    assert res.url is not None
    assert res.url.startswith("https://fallback.org/recount3/")


def test_r3resource_defaults_are_none(cfg: r3_config.Config) -> None:
    """Filepath and _cached_data default to None on construction."""
    res = _make("data_sources", cfg, organism="human")
    assert res.filepath is None
    assert res.get_loaded() is None


# ===========================================================================
# R3Resource — arcname / cache helpers
# ===========================================================================


def test_arcname_has_no_leading_slash(cfg: r3_config.Config) -> None:
    """Arcname never starts with a slash."""
    res = _make("data_sources", cfg, organism="human")
    assert not res.arcname.startswith("/")
    assert res.arcname == "human/homes_index"


def test_cache_root_uses_config(cfg: r3_config.Config) -> None:
    """_cache_root() returns cfg.cache_dir when config is set."""
    res = _make("data_sources", cfg, organism="human")
    assert res._cache_root() == cfg.cache_dir


def test_cache_root_calls_default_config(tmp_path: pathlib.Path) -> None:
    """_cache_root() calls default_config() when config=None."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    fallback = _fake_cfg(tmp_path)
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource(description=desc)
        root = res._cache_root()
    assert root == tmp_path / "dc"


def test_cached_path_filename_contains_url_basename(
    cfg: r3_config.Config,
) -> None:
    """_cached_path() filename includes the URL basename component."""
    res = _make(
        "count_files_gene_or_exon",
        cfg,
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    cache_path = res._cached_path()
    assert "sra.gene_sums.SRP014565.G026.gz" in cache_path.name


class TestResourceEquality:
    """Equality asks which file a resource is, not what it has parsed.

    ``_cached_data`` holds whatever ``load()`` produced. For counts and
    metadata that is a ``pandas.DataFrame``, whose ``==`` is element-wise,
    so including it in the comparison made equality raise
    ``ValueError: The truth value of a DataFrame is ambiguous`` for two
    loaded resources naming the same file.
    """

    @staticmethod
    def _resource(project: str = "P1") -> r3_resource.R3Resource:
        return r3_resource.R3Resource(
            _descriptions.R3ResourceDescription(
                resource_type="count_files_gene_or_exon",
                organism="human",
                data_source="sra",
                project=project,
                genomic_unit="gene",
                annotation_extension="G026",
            )
        )

    def test_two_loaded_resources_for_the_same_file_compare_equal(
        self,
    ) -> None:
        first, second = self._resource(), self._resource()
        first._cached_data = pd.DataFrame({"x": [1, 2]})
        second._cached_data = pd.DataFrame({"x": [3, 4]})
        assert first == second
        assert first in [second]

    def test_loading_does_not_change_equality(self) -> None:
        first, second = self._resource(), self._resource()
        assert first == second
        first._cached_data = pd.DataFrame({"x": [1]})
        assert first == second

    def test_different_files_are_still_unequal(self) -> None:
        assert self._resource("P1") != self._resource("P2")

    def test_a_materialized_path_still_distinguishes_resources(self) -> None:
        first, second = self._resource(), self._resource()
        first.filepath = "/tmp/one.gz"
        assert first != second


class TestEnsureCached:
    """`_cached_path()` computes a path; `ensure_cached()` guarantees a file.

    The distinction matters because callers that read the cached file
    themselves cannot tell a cache miss from a hit by calling
    `_cached_path()`, it returns a path either way and never raises.
    """

    @staticmethod
    def _write_fetched_file(
        _url: str, out_path: pathlib.Path, **_kw: object
    ) -> None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(b"fetched")

    def test_returns_the_cached_file_without_downloading(
        self, cfg: r3_config.Config, tmp_path: pathlib.Path
    ) -> None:
        res = _make_gene_res(cfg)
        src = tmp_path / "seed.gz"
        src.write_bytes(b"payload")
        seeded = _helpers.seed_resource_cache(res, src)

        with mock.patch.object(
            _download, "download_to_file"
        ) as download_to_file:
            assert res.ensure_cached() == seeded
        download_to_file.assert_not_called()

    def test_native_cache_stat_error_never_starts_a_transfer(
        self, cfg, monkeypatch
    ):
        res = _make_gene_res(cfg)
        payload = res._cached_path()
        stat = pathlib.Path.stat

        def denied(path: pathlib.Path, **kwargs: Any) -> os.stat_result:
            if path == payload:
                raise PermissionError("access denied")
            return stat(path, **kwargs)

        monkeypatch.setattr(pathlib.Path, "stat", denied)
        with mock.patch.object(
            _download, "download_to_file"
        ) as download_to_file:
            with pytest.raises(PermissionError, match="access denied"):
                res.download()
            download_to_file.assert_not_called()

    def test_downloads_when_the_file_is_absent(
        self, cfg: r3_config.Config
    ) -> None:
        res = _make_gene_res(cfg)
        assert not res._cached_path().exists()

        with mock.patch.object(
            _download, "download_to_file", side_effect=self._write_fetched_file
        ) as download_to_file:
            path = res.ensure_cached()
        download_to_file.assert_called_once()
        assert path.read_bytes() == b"fetched"

    def test_missing_payload_after_download_is_reported(
        self, cfg: r3_config.Config
    ) -> None:
        res = _make_gene_res(cfg)
        with mock.patch.object(
            r3_resource.R3Resource, "download"
        ) as download_resource:
            with pytest.raises(FileNotFoundError):
                res.ensure_cached()
        download_resource.assert_called_once()

    def test_raises_instead_of_downloading_when_disabled(
        self, cfg: r3_config.Config
    ) -> None:
        res = _make_gene_res(cfg)
        with mock.patch.object(
            _download, "download_to_file"
        ) as download_to_file:
            with pytest.raises(FileNotFoundError):
                res.ensure_cached(download=False)
        download_to_file.assert_not_called()

    @pytest.mark.parametrize("download", [False, True])
    def test_invalid_cache_root_is_not_a_cache_miss(self, cfg, download):
        cfg.cache_dir.touch()
        res = _make_gene_res(cfg)
        with mock.patch.object(
            r3_resource.R3Resource, "download"
        ) as download_resource:
            with pytest.raises(NotADirectoryError):
                res.ensure_cached(download=download)
        download_resource.assert_not_called()

    @pytest.mark.parametrize(
        "failure",
        [
            FileNotFoundError,
            PermissionError,
            errors.CacheError,
            RuntimeError,
            ImportError,
        ],
    )
    def test_lookup_errors_propagate_without_a_download(self, cfg, failure):
        res = _make_gene_res(cfg)
        with (
            mock.patch.object(
                r3_resource.R3Resource,
                "_cached_path",
                side_effect=failure("lookup"),
            ),
            mock.patch.object(
                r3_resource.R3Resource, "download"
            ) as download_resource,
        ):
            with pytest.raises(failure, match="lookup"):
                res.ensure_cached()
        download_resource.assert_not_called()


# ===========================================================================
# R3Resource._ensure_cached
# ===========================================================================


def test_ensure_cached_disable_raises(cfg: r3_config.Config) -> None:
    """_ensure_cached('disable') raises ValueError."""
    res = _make("data_sources", cfg, organism="human")
    with pytest.raises(ValueError, match="disable.*mode"):
        res._ensure_cached(mode="disable", chunk_size=1024)


def test_ensure_cached_enable_calls_ensure_cached_url(
    cfg: r3_config.Config,
) -> None:
    """_ensure_cached('enable') delegates to _ensure_cached_url."""
    res = _make("data_sources", cfg, organism="human")
    with mock.patch(
        "recount3.resource._ensure_cached_url",
        return_value=pathlib.Path("/fake"),
    ) as ensure_cached_url:
        result = res._ensure_cached(mode="enable", chunk_size=512)
    ensure_cached_url.assert_called_once()
    assert result == pathlib.Path("/fake")


def test_ensure_cached_update_calls_download_to_file(
    cfg: r3_config.Config,
) -> None:
    """_ensure_cached('update') calls download_to_file under the lock."""
    res = _make("data_sources", cfg, organism="human")
    with mock.patch("recount3._download.download_to_file") as download_to_file:
        res._ensure_cached(mode="update", chunk_size=256)
    download_to_file.assert_called_once()
    assert download_to_file.call_args.kwargs["chunk_size"] == 256


def test_ensure_cached_unknown_mode_raises(cfg: r3_config.Config) -> None:
    """_ensure_cached raises ValueError for an unknown mode string."""
    res = _make("data_sources", cfg, organism="human")
    with pytest.raises(ValueError, match="Unknown cache mode"):
        res._ensure_cached(
            mode="bogus",  # type: ignore[arg-type]
            chunk_size=1024,
        )


def test_ensure_cached_config_none_calls_default_config(
    tmp_path: pathlib.Path,
) -> None:
    """_ensure_cached calls default_config() when config=None."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    fallback = _fake_cfg(tmp_path)
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource(description=desc)
        with mock.patch("recount3._download.download_to_file"):
            res._ensure_cached(mode="update", chunk_size=512)


# ===========================================================================
# R3Resource.download — validation / cache-only
# ===========================================================================


@pytest.mark.parametrize(
    ("status", "expected"), [(404, True), (410, True), (500, False)]
)
def test_collection_download_classifies_unpublished_metadata(
    cfg: r3_config.Config, status: int, expected: bool
) -> None:
    res = _make(
        "collection_metadata",
        cfg,
        organism="human",
        collection="curated",
        table_name="custom",
    )
    failure = urllib.error.HTTPError(res.url, status, "test", {}, None)
    assert res._is_unpublished_collection_metadata(failure) is expected


@pytest.mark.parametrize(
    ("reason", "expected"),
    [(FileNotFoundError(), True), (PermissionError(), False)],
)
def test_collection_metadata_distinguishes_missing_and_unreadable_files(
    cfg: r3_config.Config, reason: OSError, expected: bool
) -> None:
    res = _make(
        "collection_metadata",
        cfg,
        organism="human",
        collection="curated",
        table_name="custom",
    )
    failure = urllib.error.URLError(reason)
    assert res._is_unpublished_collection_metadata(failure) is expected


def test_download_invalid_cache_mode_raises(cfg: r3_config.Config) -> None:
    """download() raises ValueError for an unrecognised cache_mode."""
    res = _make("data_sources", cfg, organism="human")
    with pytest.raises(ValueError, match="Invalid cache_mode"):
        res.download(cache_mode="bogus")  # type: ignore[arg-type]


def test_download_cache_disabled_forces_disable_mode(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """When cfg.cache_disabled=True, cache_mode is overridden to 'disable'."""
    disabled_cfg = r3_config.Config(
        base_url=cfg.base_url,
        timeout=cfg.timeout,
        insecure_ssl=cfg.insecure_ssl,
        max_retries=cfg.max_retries,
        user_agent=cfg.user_agent,
        cache_dir=cfg.cache_dir,
        cache_disabled=True,
    )
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(description=desc, config=disabled_cfg)
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    with mock.patch("recount3._download.download_to_file") as download_to_file:
        res.download(str(dest_dir))
    download_to_file.assert_called_once()


def test_download_config_none_calls_default_config(
    tmp_path: pathlib.Path,
) -> None:
    """download() calls default_config() when config=None."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    fallback = _fake_cfg(tmp_path)
    (tmp_path / "out").mkdir()
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource(description=desc)
        with mock.patch("recount3._download.download_to_file"):
            with mock.patch("recount3._filesystem._hardlink_or_copy"):
                res.download(str(tmp_path / "out"))


def test_download_path_none_disable_raises(cfg: r3_config.Config) -> None:
    """path=None with cache_mode='disable' raises ValueError."""
    res = _make("data_sources", cfg, organism="human")
    with pytest.raises(ValueError, match="cache-only requires cache enabled"):
        res.download(path=None, cache_mode="disable")


def test_download_path_none_enable_returns_none(cfg: r3_config.Config) -> None:
    """path=None with cache_mode='enable' returns None."""
    res = _make("data_sources", cfg, organism="human")
    with mock.patch.object(
        r3_resource.R3Resource,
        "_ensure_cached",
        return_value=pathlib.Path("/fake"),
    ):
        result = res.download(path=None, cache_mode="enable")
    assert result is None


def test_download_path_none_update_returns_none(cfg: r3_config.Config) -> None:
    """path=None with cache_mode='update' returns None."""
    res = _make("data_sources", cfg, organism="human")
    with mock.patch.object(
        r3_resource.R3Resource,
        "_ensure_cached",
        return_value=pathlib.Path("/fake"),
    ):
        result = res.download(path=None, cache_mode="update")
    assert result is None


def test_download_unsupported_extension_raises(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Path with non-directory, non-.zip extension raises ValueError."""
    res = _make("data_sources", cfg, organism="human")
    with pytest.raises(ValueError, match="directory or a .zip"):
        res.download(str(tmp_path / "out.tar.gz"))


@pytest.mark.parametrize("size", [0, -1])
def test_invalid_chunk_size_preserves_cache(cfg, tmp_path, size):
    source = tmp_path / "source"
    source.write_bytes(b"original")
    res = _make("data_sources", cfg, organism="human")
    res.url = source.as_uri()
    res.download()
    source.write_bytes(b"replacement")
    with pytest.raises(errors.ConfigurationError, match="chunk_size"):
        res.download(chunk_size=size, cache_mode="update")
    assert res._cached_path().read_bytes() == b"original"


def test_download_chunk_size_explicit_value_used(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Explicit chunk_size is forwarded; config default is not used."""
    res = _make("data_sources", cfg, organism="human")
    (tmp_path / "out").mkdir()
    fake = tmp_path / "cf"
    fake.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=fake
    ) as ensure_cached:
        with mock.patch("recount3._filesystem._hardlink_or_copy"):
            res.download(str(tmp_path / "out"), chunk_size=128)
    assert ensure_cached.call_args.kwargs["chunk_size"] == 128


def test_download_chunk_size_defaults_to_config(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """When chunk_size=None, cfg.chunk_size is forwarded."""
    res = _make("data_sources", cfg, organism="human")
    (tmp_path / "out").mkdir()
    fake = tmp_path / "cf"
    fake.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=fake
    ) as ensure_cached:
        with mock.patch("recount3._filesystem._hardlink_or_copy"):
            res.download(str(tmp_path / "out"))
    assert ensure_cached.call_args.kwargs["chunk_size"] == cfg.chunk_size


# ===========================================================================
# R3Resource.download — ZIP archive materialization
# ===========================================================================


def test_download_to_zip_disable_streams_directly(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """ZIP + disable: calls download_stream_to_zip without caching."""
    res = _make("data_sources", cfg, organism="human")
    zip_path = tmp_path / "out.zip"
    with mock.patch(
        "recount3._download.download_stream_to_zip"
    ) as stream_to_zip:
        result = res.download(str(zip_path), cache_mode="disable")
    stream_to_zip.assert_called_once()
    assert result is None


def test_download_to_zip_enable_caches_then_writes(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """ZIP + enable: caches the file, then calls write_cached_file_to_zip."""
    res = _make("data_sources", cfg, organism="human")
    zip_path = tmp_path / "out.zip"
    cached_path = tmp_path / "cached_file"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._download.write_cached_file_to_zip"
        ) as write_cached_file:
            result = res.download(
                str(zip_path), cache_mode="enable", overwrite=True
            )
    write_cached_file.assert_called_once_with(
        cached_path, zip_path, res.arcname, overwrite=True
    )
    assert result is None


def test_download_to_zip_update_caches_then_writes(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """ZIP + update: forced cache refresh, then write_cached_file_to_zip."""
    res = _make("data_sources", cfg, organism="human")
    zip_path = tmp_path / "out.zip"
    cached_path = tmp_path / "cached_file"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._download.write_cached_file_to_zip"
        ) as write_cached_file:
            result = res.download(str(zip_path), cache_mode="update")
    write_cached_file.assert_called_once_with(
        cached_path, zip_path, res.arcname, overwrite=False
    )
    assert result is None


# ===========================================================================
# R3Resource.download — directory materialization
# ===========================================================================


def test_download_to_dir_disable_calls_download_to_file(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Directory + disable: streams directly via download_to_file."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    with mock.patch("recount3._download.download_to_file") as download_to_file:
        result = res.download(str(dest_dir), cache_mode="disable")
    download_to_file.assert_called_once()
    assert result is not None
    assert result.endswith("homes_index")
    assert res.filepath == result


@pytest.mark.parametrize("overwrite", [False, True], ids=["keep", "replace"])
def test_download_to_dir_disable_respects_overwrite(
    cfg: r3_config.Config,
    tmp_path: pathlib.Path,
    mirror_url: str,
    overwrite: bool,
) -> None:
    cfg = dataclasses.replace(cfg, base_url=mirror_url)
    res = _make("data_sources", cfg, organism="human")
    target = tmp_path / "homes_index"
    target.write_bytes(b"local copy")

    result = res.download(tmp_path, cache_mode="disable", overwrite=overwrite)

    expected = (_helpers.MIRROR_PATH / "human" / "homes_index").read_bytes()
    assert target.read_bytes() == (expected if overwrite else b"local copy")
    assert result == res.filepath == str(target)


def test_download_to_dir_rejects_directory_at_file_path(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    res = _make("data_sources", cfg, organism="human")
    (tmp_path / "homes_index").mkdir()
    with pytest.raises(IsADirectoryError, match="homes_index"):
        res.download(tmp_path, cache_mode="disable")


def test_download_to_dir_enable_hardlinks_from_cache(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Directory + enable: hardlinks cached file, sets filepath."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    cached_path = tmp_path / "cf"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._filesystem._hardlink_or_copy"
        ) as hardlink_or_copy:
            result = res.download(str(dest_dir), cache_mode="enable")
    hardlink_or_copy.assert_called_once()
    assert result is not None
    assert res.filepath == result


@pytest.mark.parametrize("mode", ["enable", "update"])
def test_download_to_dir_dest_exists_no_overwrite_returns_early(
    cfg: r3_config.Config, tmp_path: pathlib.Path, mode: str
) -> None:
    """Destination exists + overwrite=False: skips hardlink, returns path."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    (dest_dir / "homes_index").touch()
    cached_path = tmp_path / "cf"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ) as ensure_cached:
        with mock.patch(
            "recount3._filesystem._hardlink_or_copy"
        ) as hardlink_or_copy:
            result = res.download(
                str(dest_dir), cache_mode=mode, overwrite=False
            )
    ensure_cached.assert_called_once_with(mode=mode, chunk_size=cfg.chunk_size)
    hardlink_or_copy.assert_not_called()
    assert result == str(dest_dir / "homes_index")
    assert res.filepath == result


def test_download_to_dir_dest_exists_overwrite_relinks(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Destination exists + overwrite=True: hardlinks anyway."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    (dest_dir / "homes_index").touch()
    cached_path = tmp_path / "cf"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._filesystem._hardlink_or_copy"
        ) as hardlink_or_copy:
            result = res.download(
                str(dest_dir), cache_mode="enable", overwrite=True
            )
    hardlink_or_copy.assert_called_once()
    assert result == str(dest_dir / "homes_index")


def test_download_to_dir_with_suffix_uses_is_dir(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """A path that is a directory but has a suffix is treated as a directory."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out.d"  # non-empty suffix but IS a directory
    dest_dir.mkdir()
    cached_path = tmp_path / "cf"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch("recount3._filesystem._hardlink_or_copy"):
            result = res.download(str(dest_dir), cache_mode="enable")
    assert result is not None


# ===========================================================================
# R3Resource.download — os.PathLike destinations
# ===========================================================================


def test_download_to_dir_accepts_pathlike(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """A bare Path directory works like the equivalent str."""
    res = _make("data_sources", cfg, organism="human")
    dest_dir = tmp_path / "out"
    dest_dir.mkdir()
    cached_path = tmp_path / "cf"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._filesystem._hardlink_or_copy"
        ) as hardlink_or_copy:
            result = res.download(dest_dir, cache_mode="enable")
    hardlink_or_copy.assert_called_once()
    assert result == str(dest_dir / "homes_index")
    assert isinstance(res.filepath, str)


def test_download_to_zip_accepts_pathlike(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """A bare Path .zip destination works like the equivalent str."""
    res = _make("data_sources", cfg, organism="human")
    zip_path = tmp_path / "out.zip"
    cached_path = tmp_path / "cached_file"
    cached_path.touch()
    with mock.patch.object(
        r3_resource.R3Resource, "_ensure_cached", return_value=cached_path
    ):
        with mock.patch(
            "recount3._download.write_cached_file_to_zip"
        ) as write_cached_file:
            result = res.download(zip_path, cache_mode="enable")
    write_cached_file.assert_called_once_with(
        cached_path, zip_path, res.arcname, overwrite=False
    )
    assert result is None


def test_download_accepts_pathlike_from_the_packages_own_output(
    cfg: r3_config.Config,
) -> None:
    """A Path produced by the package feeds back in without conversion."""
    res = _make("data_sources", cfg, organism="human")
    res._cached_path().touch()
    cached = res.ensure_cached()
    assert isinstance(cached, pathlib.Path)
    dest_dir = cached.parent / "out"
    result = res.download(dest_dir, cache_mode="enable")
    assert result == str(dest_dir / "homes_index")


def test_filepath_pathlike_is_normalized_to_str(cfg: r3_config.Config) -> None:
    """A Path passed to the constructor is stored as a str."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(
        description=desc, config=cfg, filepath=pathlib.Path("/a/b.gz")
    )
    assert isinstance(res.filepath, str)
    assert res.filepath == str(pathlib.Path("/a/b.gz"))
    assert "PosixPath(" not in repr(res)
    assert "WindowsPath(" not in repr(res)


def test_filepath_pathlike_and_str_compare_equal(cfg: r3_config.Config) -> None:
    """Two resources naming the same file are equal regardless of spelling."""
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    as_path = r3_resource.R3Resource(
        description=desc, config=cfg, filepath=pathlib.Path("/a/b.gz")
    )
    as_str = r3_resource.R3Resource(
        description=desc, config=cfg, filepath=str(pathlib.Path("/a/b.gz"))
    )
    assert as_path == as_str


# ===========================================================================
# R3Resource.load — in-memory cache
# ===========================================================================


def test_load_returns_cached_without_force(cfg: r3_config.Config) -> None:
    """load() returns _cached_data without disk I/O when force=False."""
    res = _make("data_sources", cfg, organism="human")
    sentinel = object()
    res._cached_data = sentinel
    assert res.load() is sentinel


def test_load_force_bypasses_in_memory_cache(cfg: r3_config.Config) -> None:
    """load(force=True) re-reads from disk ignoring _cached_data."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    res._cached_data = "stale"
    _helpers.seed_resource_cache(res, _META_MD_GZ)
    result = res.load(force=True)
    assert isinstance(result, pd.DataFrame)
    assert result is not "stale"  # noqa: F632


# ===========================================================================
# R3Resource.load — bigwig_files
# ===========================================================================


@pytest.mark.requires_pybigwig
def test_load_bigwig_returns_open_bigwigfile(cfg: r3_config.Config) -> None:
    """load() for bigwig_files returns an open BigWigFile instance."""
    res = _make(
        "bigwig_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    )
    _helpers.seed_resource_cache(res, _helpers.BIGWIG_PATH)
    result = res.load()
    assert isinstance(result, _bigwig.BigWigFile)
    assert result.is_open()
    res.clear_loaded()


@pytest.mark.requires_pybigwig
def test_load_bigwig_second_call_returns_cached(cfg: r3_config.Config) -> None:
    """Second load() without force=True returns the same BigWigFile."""
    res = _make(
        "bigwig_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    )
    _helpers.seed_resource_cache(res, _helpers.BIGWIG_PATH)
    first = res.load()
    second = res.load()
    assert first is second
    res.clear_loaded()


def test_load_bigwig_file_not_found_raises(cfg: r3_config.Config) -> None:
    """FileNotFoundError when the bigwig cache file is absent post-download."""
    res = _make(
        "bigwig_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    )
    with mock.patch.object(r3_resource.R3Resource, "download"):
        with pytest.raises(FileNotFoundError):
            res.load()


# ===========================================================================
# R3Resource.load — count_files_gene_or_exon
# ===========================================================================


def _make_gene_res(cfg: r3_config.Config) -> r3_resource.R3Resource:
    return _make(
        "count_files_gene_or_exon",
        cfg,
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )


def test_load_gene_counts_returns_dataframe_indexed_by_gene_id(
    cfg: r3_config.Config,
) -> None:
    """load() for gene counts returns a DataFrame with gene_id index."""
    res = _make_gene_res(cfg)
    _helpers.seed_resource_cache(res, _GENE_GZ)
    counts = res.load()
    assert isinstance(counts, pd.DataFrame)
    assert counts.index.name == "gene_id"
    assert counts.shape[1] >= 1


def test_load_gene_counts_caches_result(cfg: r3_config.Config) -> None:
    """Second load() on gene counts returns the same DataFrame object."""
    res = _make_gene_res(cfg)
    _helpers.seed_resource_cache(res, _GENE_GZ)
    assert res.load() is res.load()


def test_load_gene_counts_file_not_found_raises(cfg: r3_config.Config) -> None:
    """FileNotFoundError when gene/exon counts file is absent post-download."""
    res = _make_gene_res(cfg)
    with mock.patch.object(r3_resource.R3Resource, "download"):
        with pytest.raises(FileNotFoundError):
            res.load()


def test_load_gene_counts_python_engine_fallback(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Python engine is used as fallback when C engine raises."""
    path = tmp_path / "fallback.tsv.gz"
    counts = pd.DataFrame({"gene_id": ["g1", "g2"], "SRR001": [1, 2]})
    with gzip.open(path, "wt") as handle:
        counts.to_csv(handle, sep="\t", index=False)

    original = pd.read_csv
    call_count = 0

    def _patched(*args: object, **kwargs: object) -> pd.DataFrame:
        nonlocal call_count
        call_count += 1
        if call_count == 1:
            raise pd.errors.ParserError("simulated C fail")
        return original(*args, **kwargs)  # type: ignore[arg-type]

    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    with mock.patch("recount3.resource.pd.read_csv", _patched):
        result = res.load()
    assert isinstance(result, pd.DataFrame)
    assert call_count == 2


def test_load_exon_counts_uses_exon_id_index(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """exon_id is used as the index column when gene_id is absent."""
    path = tmp_path / "exon.tsv.gz"
    counts = pd.DataFrame({"exon_id": ["e1", "e2"], "SRR001": [10, 20]})
    with gzip.open(path, "wt") as handle:
        counts.to_csv(handle, sep="\t", index=False)
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="exon",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    result = res.load()
    assert result.index.name == "exon_id"  # type: ignore


def test_load_counts_uses_feature_id_index(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """feature_id is used as index when gene_id and exon_id are absent."""
    path = tmp_path / "feat.tsv.gz"
    counts = pd.DataFrame({"feature_id": ["f1", "f2"], "SRR001": [5, 15]})
    with gzip.open(path, "wt") as handle:
        counts.to_csv(handle, sep="\t", index=False)
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    result = res.load()
    assert result.index.name == "feature_id"  # type: ignore


def test_load_counts_uses_first_column_as_fallback_index(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """First column is used as index when no known name is found."""
    path = tmp_path / "other.tsv.gz"
    counts = pd.DataFrame({"row_name": ["r1", "r2"], "SRR001": [1, 2]})
    with gzip.open(path, "wt") as handle:
        counts.to_csv(handle, sep="\t", index=False)
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    result = res.load()
    assert result.index.name == "row_name"  # type: ignore


def test_load_counts_empty_matrix_raises_load_error(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """LoadError when parsed counts file is completely empty (no rows)."""
    path = tmp_path / "empty.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("gene_id\n")  # header only, zero data rows
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    with pytest.raises(errors.LoadError, match="empty or 1-column"):
        res.load()


def test_load_counts_single_column_raises_load_error(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """LoadError when parsed counts file has exactly one column."""
    path = tmp_path / "onecol.tsv.gz"
    counts = pd.DataFrame({"gene_id": ["g1", "g2"]})
    with gzip.open(path, "wt") as handle:
        counts.to_csv(handle, sep="\t", index=False)
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_gene_or_exon",
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP014565",
        annotation_extension="G026",
    )
    res = r3_resource.R3Resource(description=desc, config=cfg)
    _helpers.seed_resource_cache(res, path)
    with pytest.raises(errors.LoadError, match="empty or 1-column"):
        res.load()


# ===========================================================================
# R3Resource.load — count_files_junctions (MM)
# ===========================================================================


def _make_jxn(cfg: r3_config.Config, ext: str) -> r3_resource.R3Resource:
    return _make(
        "count_files_junctions",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        junction_type="ALL",
        junction_extension=ext,
    )


def _seed_jxn_mm_and_id(
    res: r3_resource.R3Resource, cfg: r3_config.Config
) -> None:
    """Pre-seed the MM cache file and its ID sidecar."""
    _helpers.seed_resource_cache(res, _JXN_MM_GZ)
    id_url = r3_resource._derive_junction_sidecar_url(res.url or "", "ID")
    id_cache = _cache._cache_path(id_url, cfg.cache_dir)
    id_cache.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(_JXN_ID_GZ, id_cache)


def test_load_junctions_mm_returns_sparse_dataframe(
    cfg: r3_config.Config,
) -> None:
    """load() for MM junctions returns a sparse DataFrame."""
    res = _make_jxn(cfg, "MM")
    _seed_jxn_mm_and_id(res, cfg)
    counts = res.load()
    assert isinstance(counts, pd.DataFrame)
    assert counts.shape[1] == 1  # one sample in the test ID file


def test_load_junctions_mm_file_not_found_raises(cfg: r3_config.Config) -> None:
    """FileNotFoundError when the MM file is absent after download."""
    res = _make_jxn(cfg, "MM")
    with mock.patch.object(r3_resource.R3Resource, "download"):
        with pytest.raises(FileNotFoundError):
            res.load()


def test_load_junctions_mm_bad_sidecar_url_raises_load_error(
    cfg: r3_config.Config,
) -> None:
    """LoadError when _derive_junction_sidecar_url raises."""
    res = _make_jxn(cfg, "MM")
    _helpers.seed_resource_cache(res, _JXN_MM_GZ)
    with mock.patch(
        "recount3.resource._derive_junction_sidecar_url",
        side_effect=ValueError("bad url"),
    ):
        with pytest.raises(
            errors.LoadError, match="Cannot derive junction ID URL"
        ):
            res.load()


def test_load_junctions_mm_column_mismatch_raises_load_error(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """LoadError when MM column count does not match ID rail_id count."""
    res = _make_jxn(cfg, "MM")
    _helpers.seed_resource_cache(res, _JXN_MM_GZ)
    path = tmp_path / "id2.tsv.gz"
    identifiers = pd.DataFrame({"rail_id": ["111", "222"]})
    with gzip.open(path, "wt") as handle:
        identifiers.to_csv(handle, sep="\t", index=False)
    id_url = r3_resource._derive_junction_sidecar_url(res.url or "", "ID")
    id_cache = _cache._cache_path(id_url, cfg.cache_dir)
    id_cache.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, id_cache)
    with pytest.raises(errors.LoadError, match="column count does not match"):
        res.load()


def test_load_junctions_mm_undefined_shape_raises_load_error(
    cfg: r3_config.Config,
) -> None:
    """LoadError when the loaded MM matrix reports shape=None."""
    res = _make_jxn(cfg, "MM")
    _seed_jxn_mm_and_id(res, cfg)

    class _ShapeNoneMat:
        shape = None
        ndim = 2

    with mock.patch(
        "recount3.resource._read_mm_matrix",
        return_value=_ShapeNoneMat(),
    ):
        with pytest.raises(errors.LoadError, match="undefined shape"):
            res.load()


def test_load_junctions_mm_config_none_calls_default_config(
    tmp_path: pathlib.Path,
) -> None:
    """load() for MM junctions calls default_config() when config=None."""
    fallback = _fake_cfg(tmp_path)
    desc = _descriptions.R3ResourceDescription(
        resource_type="count_files_junctions",
        organism="human",
        data_source="sra",
        project="SRP014565",
        junction_type="ALL",
        junction_extension="MM",
    )
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource(description=desc)
        _helpers.seed_resource_cache(res, _JXN_MM_GZ)
        id_url = r3_resource._derive_junction_sidecar_url(res.url or "", "ID")
        id_cache = _cache._cache_path(id_url, fallback.cache_dir)
        id_cache.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(_JXN_ID_GZ, id_cache)
        counts = res.load()
    assert isinstance(counts, pd.DataFrame)


# ===========================================================================
# R3Resource.load — count_files_junctions (ID / RR / unknown)
# ===========================================================================


@pytest.mark.parametrize(
    "extension, source",
    [("ID", _JXN_ID_GZ), ("RR", _JXN_RR_GZ)],
    ids=["id", "rr"],
)
def test_load_junctions_table_returns_dataframe(
    cfg: r3_config.Config, extension: str, source: pathlib.Path
) -> None:
    res = _make_jxn(cfg, extension)
    _helpers.seed_resource_cache(res, source)
    assert isinstance(res.load(), pd.DataFrame)


@pytest.mark.parametrize("download", [True, False])
def test_load_junction_ranges_keeps_only_downloaded_tables(
    cfg: r3_config.Config, download: bool
) -> None:
    """Reading the cache alone leaves the resource unloaded."""
    res = _make_jxn(cfg, "RR")
    _helpers.seed_resource_cache(res, _JXN_RR_GZ)
    ranges = res._load_junction_ranges(download=download)
    assert res.is_loaded() is download
    pd.testing.assert_frame_equal(ranges, res.load())


def test_load_junction_ranges_reuses_loaded_table(
    cfg: r3_config.Config,
) -> None:
    res = _make_jxn(cfg, "RR")
    path = _helpers.seed_resource_cache(res, _JXN_RR_GZ)
    loaded = res.load()
    path.unlink()
    assert res._load_junction_ranges(download=False) is loaded


@pytest.mark.parametrize("kind", ["metadata", "gene", "MM", "ID", "RR"])
def test_empty_table_raises_load_error_with_cause(cfg, kind):
    match kind:
        case "metadata":
            res = _make(
                "metadata_files",
                cfg,
                organism="human",
                data_source="sra",
                project="SRP014565",
                table_name="recount_qc",
            )
        case "gene":
            res = _make_gene_res(cfg)
        case _:
            res = _make_jxn(cfg, kind)
    if kind == "MM":
        _seed_jxn_mm_and_id(res, cfg)
        path = _cache._cache_path(
            r3_resource._derive_junction_sidecar_url(res.url, "ID"),
            cfg.cache_dir,
        )
    else:
        path = res._cached_path()
    path.write_bytes(gzip.compress(b""))
    with pytest.raises(errors.LoadError) as raised:
        res.load()
    assert path.name in str(raised.value)
    assert isinstance(raised.value.__cause__, pd.errors.EmptyDataError)
    assert not res.is_loaded()


@pytest.mark.parametrize(
    "payload, cause",
    [
        (b"invalid gzip", gzip.BadGzipFile),
        (gzip.compress(b"gene_id\ts1\nA\t1\n")[:-6], EOFError),
        (gzip.compress(b"gene_id\ts1\nA\t\xff\n"), UnicodeDecodeError),
        (gzip.compress(b"gene_id\ts1\nA\t1\nB\t2\t3\n"), pd.errors.ParserError),
    ],
    ids=["bad-gzip", "truncated", "invalid-text", "ragged-rows"],
)
def test_corrupt_counts_preserve_parser_cause(cfg, payload, cause):
    res = _make_gene_res(cfg)
    res._cached_path().write_bytes(payload)
    with pytest.raises(errors.LoadError) as raised:
        res.load()
    assert isinstance(raised.value.__cause__, cause)


def test_load_junctions_unsupported_extension_raises(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """LoadError for an unrecognised junction_extension string."""
    path = tmp_path / "data.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("col\nval\n")
    res = _make_jxn(cfg, "XY")
    _helpers.seed_resource_cache(res, path)
    with pytest.raises(
        errors.LoadError, match="Unsupported junction_extension"
    ):
        res.load()


# ===========================================================================
# R3Resource.load — generic fallback (metadata, tsv.gz, tsv, unknown)
# ===========================================================================


def test_load_generic_md_gz_returns_dataframe(cfg: r3_config.Config) -> None:
    """load() for metadata (.MD.gz) reads via the generic read_table path."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    _helpers.seed_resource_cache(res, _META_MD_GZ)
    result = res.load()
    assert isinstance(result, pd.DataFrame)
    assert not result.empty


def test_load_generic_tsv_gz_returns_dataframe(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """load() for a .tsv.gz URL uses read_table via the generic path."""
    path = tmp_path / "data.tsv.gz"
    with gzip.open(path, "wt") as handle:
        pd.DataFrame({"a": [1, 2], "b": [3, 4]}).to_csv(
            handle, sep="\t", index=False
        )
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(
        description=desc,
        url="https://example.org/recount3/human/thing.tsv.gz",
        config=cfg,
    )
    _helpers.seed_resource_cache(res, path)
    result = res.load()
    assert isinstance(result, pd.DataFrame)


def test_load_generic_tsv_returns_dataframe(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """load() for a plain .tsv URL uses read_table via the generic path."""
    path = tmp_path / "data.tsv"
    pd.DataFrame({"a": [1, 2]}).to_csv(path, sep="\t", index=False)
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(
        description=desc,
        url="https://example.org/recount3/human/thing.tsv",
        config=cfg,
    )
    _helpers.seed_resource_cache(res, path)
    result = res.load()
    assert isinstance(result, pd.DataFrame)


def test_load_generic_unsupported_extension_raises(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """LoadError for a cached file whose name has an unsupported extension."""
    path = tmp_path / "data.xyz"
    path.write_bytes(b"dummy")
    desc = _descriptions.R3ResourceDescription(
        resource_type="data_sources", organism="human"
    )
    res = r3_resource.R3Resource(
        description=desc,
        url="https://example.org/recount3/human/thing.xyz",
        config=cfg,
    )
    _helpers.seed_resource_cache(res, path)
    with pytest.raises(errors.LoadError, match="Unsupported load"):
        res.load()


def test_load_generic_file_not_found_raises(cfg: r3_config.Config) -> None:
    """FileNotFoundError when generic cached file is absent post-download."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    with mock.patch.object(r3_resource.R3Resource, "download"):
        with pytest.raises(FileNotFoundError):
            res.load()


# ===========================================================================
# R3Resource.is_loaded / get_loaded / clear_loaded
# ===========================================================================


def test_is_loaded_false_initially(cfg: r3_config.Config) -> None:
    """is_loaded() returns False before any successful load call."""
    assert _make("data_sources", cfg, organism="human").is_loaded() is False


def test_is_loaded_true_after_load(cfg: r3_config.Config) -> None:
    """is_loaded() returns True after a successful load call."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    _helpers.seed_resource_cache(res, _META_MD_GZ)
    res.load()
    assert res.is_loaded() is True


def test_get_loaded_returns_none_before_load(cfg: r3_config.Config) -> None:
    """get_loaded() returns None when nothing has been loaded."""
    assert _make("data_sources", cfg, organism="human").get_loaded() is None


def test_get_loaded_returns_object_after_load(cfg: r3_config.Config) -> None:
    """get_loaded() returns the loaded object without triggering I/O."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    _helpers.seed_resource_cache(res, _META_MD_GZ)
    loaded = res.load()
    assert res.get_loaded() is loaded


def test_clear_loaded_noop_when_nothing_cached(cfg: r3_config.Config) -> None:
    """clear_loaded() is a safe no-op when nothing is in memory."""
    res = _make("data_sources", cfg, organism="human")
    res.clear_loaded()
    assert not res.is_loaded()


def test_clear_loaded_evicts_dataframe(cfg: r3_config.Config) -> None:
    """clear_loaded() removes a cached DataFrame from memory."""
    res = _make(
        "metadata_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP014565",
        table_name="recount_qc",
    )
    _helpers.seed_resource_cache(res, _META_MD_GZ)
    res.load()
    assert res.is_loaded()
    res.clear_loaded()
    assert not res.is_loaded()


@pytest.mark.requires_pybigwig
def test_clear_loaded_closes_bigwig(cfg: r3_config.Config) -> None:
    """clear_loaded() calls close() on a cached BigWigFile."""
    res = _make(
        "bigwig_files",
        cfg,
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    )
    _helpers.seed_resource_cache(res, _helpers.BIGWIG_PATH)
    res.load()
    reader = res.get_loaded()
    assert isinstance(reader, _bigwig.BigWigFile)
    res.clear_loaded()
    assert not res.is_loaded()
    assert not reader.is_open()


def test_clear_loaded_sets_none_even_if_close_raises(
    cfg: r3_config.Config,
) -> None:
    """_cached_data is cleared in the finally block even if close() raises."""
    reader = mock.MagicMock(spec=_bigwig.BigWigFile)
    reader.close.side_effect = OSError("handle gone")
    res = _make("data_sources", cfg, organism="human")
    res._cached_data = reader
    with pytest.raises(OSError, match="handle gone"):
        res.clear_loaded()
    assert not res.is_loaded()


# ===========================================================================
# R3Resource.__repr__
# ===========================================================================


def test_repr_contains_expected_fields(cfg: r3_config.Config) -> None:
    """__repr__ includes class name, url=, arcname=, and filepath=."""
    res = _make("data_sources", cfg, organism="human")
    r = repr(res)
    assert r.startswith("R3Resource(")
    assert "url=" in r
    assert "arcname=" in r
    assert "filepath=" in r
    assert "human/homes_index" in r


def test_repr_reflects_filepath_after_set(cfg: r3_config.Config) -> None:
    """__repr__ shows an updated filepath once download() sets it."""
    res = _make("data_sources", cfg, organism="human")
    res.filepath = "/some/path/homes_index"
    assert "/some/path/homes_index" in repr(res)


# ===========================================================================
# build_url
# ===========================================================================


def test_build_url_with_explicit_config(cfg: r3_config.Config) -> None:
    """Joins the description's url_path onto the supplied config's base_url."""
    url = r3_resource.build_url(
        "bigwig_files",
        config=cfg,
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    )
    expected = _descriptions.R3ResourceDescription(
        resource_type="bigwig_files",
        organism="human",
        data_source="sra",
        project="SRP009615",
        sample="SRR387777",
    ).url_path()
    assert url == cfg.base_url + expected
    assert url.endswith("sra.base_sums.SRP009615_SRR387777.ALL.bw")


def test_build_url_uses_default_config_when_omitted(
    tmp_path: pathlib.Path,
) -> None:
    """Falls back to default_config() when no config is given."""
    fallback = _fake_cfg(tmp_path)
    with mock.patch("recount3.config.default_config", return_value=fallback):
        url = r3_resource.build_url(
            "bigwig_files",
            organism="human",
            data_source="sra",
            project="SRP009615",
            sample="SRR387777",
        )
    assert url.startswith("https://fallback.org/recount3/")


def test_build_url_invalid_resource_type_raises(cfg: r3_config.Config) -> None:
    """Propagates the description factory's error for an unknown type."""
    with pytest.raises((KeyError, ValueError)):
        r3_resource.build_url("not_a_real_type", config=cfg, organism="human")


# ===========================================================================
# R3Resource.from_mapping
# ===========================================================================


def test_from_mapping_builds_configured_resource(cfg: r3_config.Config) -> None:
    """Rehydrates a resource with the right description, config, and url."""
    res = r3_resource.R3Resource.from_mapping(
        {"resource_type": "data_sources", "organism": "human"},
        config=cfg,
    )
    assert isinstance(res, r3_resource.R3Resource)
    assert res.config is cfg
    assert res.description.organism == "human"
    assert res.url == cfg.base_url + res.description.url_path()


def test_from_mapping_ignores_derived_url_and_arcname_keys(
    cfg: r3_config.Config,
) -> None:
    """Stale serialized url/arcname keys are dropped; url is recomputed."""
    res = r3_resource.R3Resource.from_mapping(
        {
            "resource_type": "data_sources",
            "organism": "human",
            "url": "STALE",
            "arcname": "STALE",
        },
        config=cfg,
    )
    assert res.url != "STALE"
    assert res.url == cfg.base_url + res.description.url_path()


def test_from_mapping_defaults_config_when_omitted(
    tmp_path: pathlib.Path,
) -> None:
    """With no config, the url derives from default_config()'s base_url."""
    fallback = _fake_cfg(tmp_path)
    with mock.patch("recount3.config.default_config", return_value=fallback):
        res = r3_resource.R3Resource.from_mapping(
            {"resource_type": "data_sources", "organism": "human"}
        )
    assert res.config is None
    assert res.url.startswith("https://fallback.org/recount3/")


def test_read_metadata_table_maps_r_logicals_to_boolean(
    tmp_path: pathlib.Path,
) -> None:
    """R writes logicals as TRUE/FALSE/T/F; they must round-trip as booleans.

    Anything else stays as written: a text column with blanks keeps them, and
    ``NA`` becomes a missing value rather than the string.
    """
    path = tmp_path / "metadata.tsv"
    path.write_text(
        "sample\tpaired\tflag\tnote\n"
        "S1\tTRUE\tT\tok\n"
        "S2\tFALSE\tF\t\n"
        "S3\tNA\tTRUE\tx\n",
        encoding="utf-8",
    )

    frame = r3_resource._read_metadata_table(path)

    assert frame["paired"].dtype == "boolean"
    assert list(frame["paired"]) == [True, False, pd.NA]
    assert frame["flag"].dtype == "boolean"
    assert list(frame["flag"]) == [True, False, True]
    assert list(frame["note"]) == ["ok", "", "x"]
    assert list(frame["sample"]) == ["S1", "S2", "S3"]


def _fetch(
    cfg: r3_config.Config, url: str = _CACHE_URL, *, refresh: bool = False
) -> pathlib.Path:
    """Drive :func:`_ensure_cached_url` with a chunk size small enough to loop."""
    return r3_resource._ensure_cached_url(
        url=url,
        cache_root=cfg.cache_dir,
        cfg=cfg,
        chunk_size=32,
        refresh=refresh,
    )


def _counts_resource(
    cfg: r3_config.Config, project: str = "SRP001"
) -> r3_resource.R3Resource:
    """Return a gene-counts resource wired to the temporary cache."""
    return r3_resource.R3Resource(
        _descriptions.R3ResourceDescription(
            resource_type="count_files_gene_or_exon",
            organism="human",
            data_source="sra",
            project=project,
            genomic_unit="gene",
            annotation_extension="G026",
        ),
        config=cfg,
    )


@pytest.mark.parametrize("refresh", [False, True])
@pytest.mark.parametrize("backend", ["filesystem", "pybiocfilecache"])
def test_ensure_cached_url_lets_distinct_destinations_overlap(
    cfg: r3_config.Config, refresh: bool, backend: str
) -> None:
    """Every transfer enters before any can finish, with either backend.

    The destination lock must not serialize unrelated URLs, so a barrier that
    only trips once all four transfers are in flight has to be reachable.
    """
    if backend == "pybiocfilecache":
        pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend=backend)
    barrier = threading.Barrier(4, timeout=5)

    def transfer(url: str, path: pathlib.Path, **_: object) -> None:
        barrier.wait()
        path.write_bytes(url.encode())

    with mock.patch.object(_download, "download_to_file", transfer):
        with futures.ThreadPoolExecutor(4) as pool:
            pending = [
                pool.submit(
                    _fetch,
                    cfg,
                    f"https://example.org/{index}",
                    refresh=refresh,
                )
                for index in range(4)
            ]
            paths = [future.result(timeout=10) for future in pending]

    assert len(set(paths)) == 4
    assert all(path.read_bytes() for path in paths)


@pytest.mark.parametrize("refresh", [False, True])
@pytest.mark.parametrize("fail", [False, True])
@pytest.mark.parametrize("backend", ["filesystem", "pybiocfilecache"])
def test_ensure_cached_url_same_destination_waits_and_recovers(
    cfg: r3_config.Config, refresh: bool, fail: bool, backend: str
) -> None:
    """A confirmed waiter deduplicates misses or performs its own refresh.

    The second caller is observed blocking on the destination lock while the
    first transfer is still running. It then downloads only when it has to: a
    forced refresh always transfers, and a failed first transfer leaves nothing
    to reuse.
    """
    if backend == "pybiocfilecache":
        pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend=backend)
    entered = threading.Event()
    waiting = threading.Event()
    release = threading.Event()
    calls: list[str] = []
    real_lock = _filesystem._path_lock_for_path

    @contextlib.contextmanager
    def observed_lock(path: pathlib.Path):
        if entered.is_set():
            waiting.set()
        with real_lock(path):
            yield

    def transfer(url: str, path: pathlib.Path, **_: object) -> None:
        calls.append(url)
        if len(calls) == 1:
            entered.set()
            assert release.wait(5)
            if fail:
                raise errors.DownloadError("controlled failure")
        path.write_bytes(str(len(calls)).encode())

    with mock.patch.object(_filesystem, "_path_lock_for_path", observed_lock):
        with mock.patch.object(_download, "download_to_file", transfer):
            with futures.ThreadPoolExecutor(2) as pool:
                first = pool.submit(_fetch, cfg, refresh=refresh)
                try:
                    assert entered.wait(5)
                    second = pool.submit(_fetch, cfg, refresh=refresh)
                    assert waiting.wait(5)
                    assert len(calls) == 1
                finally:
                    release.set()
                if fail:
                    with pytest.raises(errors.DownloadError):
                        first.result(timeout=5)
                else:
                    first.result(timeout=5)
                result = second.result(timeout=5)

    assert len(calls) == (2 if refresh or fail else 1)
    assert result.read_bytes() == str(len(calls)).encode()


def test_ensure_cached_url_failed_refresh_keeps_the_old_payload(
    cfg: r3_config.Config,
) -> None:
    """A broken stream preserves the old file and cleans its temporary file."""
    path = _cache._cache_path(_CACHE_URL, cfg.cache_dir)
    path.write_bytes(b"old")

    class BrokenStream(io.BytesIO):
        """Fails once the first chunk has been handed over."""

        def read(self, *args: object) -> bytes:
            if self.tell():
                raise OSError("broken transfer")
            return super().read(*args)

    with mock.patch(
        "recount3._download.http_open", return_value=BrokenStream(b"new")
    ):
        with pytest.raises(errors.DownloadError):
            _fetch(cfg, refresh=True)

    assert path.read_bytes() == b"old"
    assert list(cfg.cache_dir.iterdir()) == [path]

    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"new")
    ):
        _fetch(cfg, refresh=True)
    assert path.read_bytes() == b"new"


def test_ensure_cached_url_adopts_a_native_payload_into_the_registry(
    cfg: r3_config.Config,
) -> None:
    """An existing file is registered without a transfer and then re-used."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    path = _cache._cache_path(_CACHE_URL, cfg.cache_dir)
    path.write_bytes(b"native")

    with mock.patch.object(_download, "download_to_file") as download_to_file:
        assert _fetch(cfg) == path
        assert _fetch(cfg) == path
        download_to_file.assert_not_called()

    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        record = cache.get(rname=_CACHE_URL)
    assert pathlib.Path(record["rpath"]) == path
    assert record["etag"]


def test_ensure_cached_url_refresh_rechecksums_the_registry_entry(
    cfg: r3_config.Config,
) -> None:
    """A refreshed payload replaces the recorded checksum, not the row."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"old")
    ):
        path = _fetch(cfg)
    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        checksum = cache.get(rname=_CACHE_URL)["etag"]

    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"new")
    ):
        _fetch(cfg, refresh=True)

    assert path.read_bytes() == b"new"
    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        assert cache.get(rname=_CACHE_URL)["etag"] != checksum
        assert len(cache) == 1


@pytest.mark.parametrize("has_lock", [False, True])
def test_read_only_biocfilecache_supports_lookups_and_listing(
    cfg: r3_config.Config, monkeypatch: pytest.MonkeyPatch, has_lock: bool
) -> None:
    """Read an existing cache when its lock file cannot be opened for writing."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    res = _counts_resource(cfg)
    path = _cache._cache_path(res.url, cfg.cache_dir)
    path.write_bytes(b"cached")
    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        cache.add(rname=res.url, fpath=path, rtype="local", action="asis")
    lock = cfg.cache_dir / _cache._BFC_LOCK_NAME
    if has_lock:
        lock.touch()

    open_path = pathlib.Path.open

    def read_only(
        path: pathlib.Path, mode: str = "r", *args: Any, **kwargs: Any
    ):
        if path == lock and mode == "a+b":
            raise PermissionError(errno.EACCES, "read-only cache", str(path))
        return open_path(path, mode, *args, **kwargs)

    monkeypatch.setattr(pathlib.Path, "open", read_only)
    assert res.ensure_cached(download=False) == path
    assert r3_config.recount3_cache_files(cfg) == [path]
    assert lock.exists() == has_lock


def test_biocfilecache_checks_payload_presence_under_the_registry_lock(
    cfg: r3_config.Config, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Checking a cache hit must wait for the writer's commit or rollback."""
    pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    res = _counts_resource(cfg)
    path = res._cached_path()
    path.write_bytes(b"cached")
    stat = pathlib.Path.stat
    checked = False

    with _cache._biocfilecache_registry(cfg.cache_dir) as registry:

        def check_lock(candidate: pathlib.Path, **kwargs: Any):
            nonlocal checked
            if candidate == path:
                assert registry._db_lock.locked()
                checked = True
            return stat(candidate, **kwargs)

        monkeypatch.setattr(pathlib.Path, "stat", check_lock)
        assert res.ensure_cached(download=False) == path
    assert checked


def test_biocfilecache_listing_hides_staging_files(
    cfg: r3_config.Config,
) -> None:
    """Both default and exact-name listings expose only published files."""
    pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    path = _cache._cache_path(_CACHE_URL, cfg.cache_dir)

    def transfer(staged: pathlib.Path) -> None:
        staged.write_bytes(b"downloaded")
        assert r3_config.recount3_cache_files(cfg) == []
        assert r3_config.recount3_cache_files(cfg, pattern=path.name) == []

    assert (
        _cache._ensure_biocfilecache(
            _CACHE_URL, cfg.cache_dir, transfer, refresh=False
        )
        == path
    )
    assert r3_config.recount3_cache_files(cfg, pattern=path.name) == [path]


def test_biocfilecache_removes_selected_staging_files(
    cfg: r3_config.Config,
) -> None:
    """Cache removal can find files left by an interrupted download."""
    pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    staging = cfg.cache_dir / (_cache._BFC_STAGING_PREFIX + "fixture")
    staging.mkdir(parents=True)
    partial = staging / "file.downloading"
    backup = staging / "file.previous"
    partial.touch()
    backup.touch()

    assert r3_config.recount3_cache_files(cfg) == []
    assert r3_config.recount3_cache_rm(config=cfg, dry_run=True) == [
        partial,
        backup,
    ]
    assert partial.exists() and backup.exists()
    assert r3_config.recount3_cache_rm(
        config=cfg, predicate=lambda path: path == partial
    ) == [partial]
    assert not partial.exists()
    assert backup.exists()
    assert r3_config.recount3_cache_rm(config=cfg) == [backup]
    assert not backup.exists()


def test_ensure_cached_url_recovers_after_the_cache_is_emptied(
    cfg: r3_config.Config,
) -> None:
    """Clearing the cache leaves the registry usable for the next transfer."""
    pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"first")
    ):
        assert _fetch(cfg).read_bytes() == b"first"

    assert r3_config.recount3_cache_rm(config=cfg)
    assert r3_config.recount3_cache_rm(config=cfg) == []
    assert (cfg.cache_dir / "BiocFileCache.sqlite").exists()

    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"again")
    ):
        assert _fetch(cfg).read_bytes() == b"again"


def test_ensure_cached_url_registry_failure_keeps_the_payload(
    cfg: r3_config.Config,
) -> None:
    """A registry error never destroys a completed download."""
    pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"good")
    ):
        with mock.patch.object(
            _cache._BiocFileCacheRegistry,
            "register",
            side_effect=OSError,
        ):
            with pytest.raises(OSError):
                _fetch(cfg)

    with mock.patch.object(_download, "download_to_file") as download_to_file:
        assert _fetch(cfg).read_bytes() == b"good"
        download_to_file.assert_not_called()


def test_ensure_cached_url_repairs_a_failed_refresh_on_the_next_hit(
    cfg: r3_config.Config,
) -> None:
    """A completed refresh with a failed DB update recovers without network."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"old")
    ):
        _fetch(cfg)
    with mock.patch.object(
        _cache._BiocFileCacheRegistry, "register", side_effect=OSError
    ):
        with mock.patch(
            "recount3._download.http_open", return_value=io.BytesIO(b"new")
        ):
            with pytest.raises(OSError):
                _fetch(cfg, refresh=True)

    with mock.patch.object(_download, "download_to_file") as download_to_file:
        assert _fetch(cfg).read_bytes() == b"new"
        download_to_file.assert_not_called()

    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        assert cache.get(rname=_CACHE_URL)["etag"] == (
            hashlib.md5(b"new").hexdigest()
        )


def test_resource_reuses_and_repairs_an_r_created_relative_entry(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """R-style relative entries are reused and atomically repaired in place."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    res = _counts_resource(cfg)
    source = tmp_path / "from-r.tsv.gz"
    source.write_bytes(b"R bytes")
    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        row = cache.add(rname=res.url, fpath=source, rtype="relative")
        registered = pathlib.Path(row["rpath"])

    assert res._cached_path() == registered
    with mock.patch.object(_download, "download_to_file") as download_to_file:
        assert res.ensure_cached(download=False) == registered
        res.download()
        download_to_file.assert_not_called()

    registered.unlink()
    assert registered in r3_config.recount3_cache_files(cfg)
    with mock.patch(
        "recount3._download.http_open", return_value=io.BytesIO(b"fixed")
    ):
        assert res.ensure_cached().read_bytes() == b"fixed"

    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        assert cache.get(rname=res.url)["rtype"] == "relative"


def test_download_to_a_new_directory_creates_the_parent(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """Cached directory downloads work with a new destination hierarchy."""
    res = _counts_resource(cfg)
    res._cached_path().write_bytes(b"cached")

    result = res.download(str(tmp_path / "new" / "nested"))

    assert pathlib.Path(result).read_bytes() == b"cached"


def test_optional_backend_reports_the_extra_and_disable_bypasses_it(
    cfg: r3_config.Config, tmp_path: pathlib.Path
) -> None:
    """The extra is requested lazily and is unnecessary for direct downloads."""
    cfg = dataclasses.replace(cfg, cache_backend="pybiocfilecache")
    path = _cache._cache_path(_CACHE_URL, cfg.cache_dir)
    path.write_bytes(b"cached")
    with mock.patch.dict(sys.modules, pybiocfilecache=None):
        with pytest.raises(ImportError, match=r"recount3\[pybiocfilecache\]"):
            _fetch(cfg)
        path.unlink()
        with mock.patch.object(
            _download, "download_to_file"
        ) as download_to_file:
            with pytest.raises(
                ImportError, match=r"recount3\[pybiocfilecache\]"
            ):
                _fetch(cfg)
            download_to_file.assert_not_called()

        res = _counts_resource(cfg)
        with mock.patch.object(
            _download, "download_to_file"
        ) as download_to_file:
            res.download(str(tmp_path / "direct"), cache_mode="disable")
            download_to_file.assert_called_once()


_BASE_JXN_URL = (
    "http://duffel.rail.bio/recount3"
    "/human/data_sources/sra/junctions/65/SRP014565"
    "/sra.junctions.SRP014565.ALL"
)


@pytest.mark.parametrize(
    "orig_ext,new_ext,expected_suffix",
    [
        ("MM", "ID", ".ID.gz"),
        ("MM", "RR", ".RR.gz"),
        ("ID", "MM", ".MM.gz"),
        ("ID", "RR", ".RR.gz"),
        ("RR", "MM", ".MM.gz"),
        ("RR", "ID", ".ID.gz"),
    ],
)
def test_derive_junction_sidecar_url_swaps_extension(
    orig_ext: str,
    new_ext: str,
    expected_suffix: str,
) -> None:
    """Extension suffix is swapped correctly for all valid combinations."""
    url = f"{_BASE_JXN_URL}.{orig_ext}.gz"
    result = r3_resource._derive_junction_sidecar_url(url, new_ext)
    assert result.endswith(expected_suffix)
    assert result.startswith(_BASE_JXN_URL)


def test_derive_junction_sidecar_url_case_insensitive_source() -> None:
    """Lowercase extension in the source URL is matched."""
    url = f"{_BASE_JXN_URL}.mm.gz"
    result = r3_resource._derive_junction_sidecar_url(url, "ID")
    assert result.endswith(".ID.gz")


def test_derive_junction_sidecar_url_new_ext_uppercased() -> None:
    """new_ext is uppercased regardless of input case."""
    url = f"{_BASE_JXN_URL}.MM.gz"
    result = r3_resource._derive_junction_sidecar_url(url, "id")
    assert result.endswith(".ID.gz")


def test_derive_junction_sidecar_url_empty_url_raises() -> None:
    """Empty URL raises ValueError."""
    with pytest.raises(ValueError, match="non-empty"):
        r3_resource._derive_junction_sidecar_url("", "MM")


def test_derive_junction_sidecar_url_invalid_ext_raises() -> None:
    """new_ext not in {MM, ID, RR} raises ValueError."""
    with pytest.raises(ValueError, match="MM/ID/RR"):
        r3_resource._derive_junction_sidecar_url(f"{_BASE_JXN_URL}.MM.gz", "XY")


def test_derive_junction_sidecar_url_no_pattern_raises() -> None:
    """URL without a recognised .{MM,ID,RR}.gz suffix raises ValueError."""
    with pytest.raises(ValueError, match="Cannot derive"):
        r3_resource._derive_junction_sidecar_url(
            "https://example.com/file.tsv.gz", "MM"
        )
