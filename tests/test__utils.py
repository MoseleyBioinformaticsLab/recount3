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

import builtins
from concurrent import futures
import contextlib
import errno
import gc
import hashlib
import io
import multiprocessing
import os
import pathlib
import runpy
import sqlite3
import ssl
import sys
import threading
import types
from typing import Any
from unittest import mock
import urllib.error
import weakref
import zipfile

import pandas as pd
import pytest

from recount3 import errors
import recount3._utils as _utils


def _any_parquet_engine() -> bool:
    """Return True when pandas can resolve any Parquet engine here."""
    import importlib.util

    return any(
        importlib.util.find_spec(name) is not None
        for name in ("pyarrow", "fastparquet")
    )


_DATA_DIR = pathlib.Path(__file__).parent / "data"
_MIRROR = _DATA_DIR / "recount3_mirror" / "recount3"

_GTF_GZ = (
    _MIRROR
    / "human"
    / "annotations"
    / "gene_sums"
    / "human.gene_sums.G026.gtf.gz"
)

_EXON_GZ = (
    _MIRROR
    / "human"
    / "data_sources"
    / "sra"
    / "exon_sums"
    / "65"
    / "SRP014565"
    / "sra.exon_sums.SRP014565.G026.gz"
)

_SAMPLE_URL = (
    "http://duffel.rail.bio/recount3"
    "/human/data_sources/sra/gene_sums/65/SRP014565"
    "/sra.gene_sums.SRP014565.G026.gz"
)

_BASE_JXN_URL = (
    "http://duffel.rail.bio/recount3"
    "/human/data_sources/sra/junctions/65/SRP014565"
    "/sra.junctions.SRP014565.ALL"
)


def test_weakreflock_context_manager_normal() -> None:
    """_WeakRefLock enters and exits without error in normal flow."""
    lock = _utils._WeakRefLock()
    entered = []
    with lock:
        entered.append(True)
    assert entered == [True]


def test_weakreflock_context_manager_on_exception() -> None:
    """_WeakRefLock releases its inner lock even when body raises."""
    lock = _utils._WeakRefLock()
    with pytest.raises(RuntimeError, match="test error"):
        with lock:
            raise RuntimeError("test error")
    acquired = lock._lock.acquire(blocking=False)
    assert acquired
    lock._lock.release()


def test_zip_lock_for_path_creates_lock(tmp_path: pathlib.Path) -> None:
    """A new ZIP path gets its own _WeakRefLock."""
    zip_path = tmp_path / "archive.zip"
    lock = _utils._zip_lock_for_path(zip_path)
    assert isinstance(
        lock,
        _utils._WeakRefLock,
    )


def test_zip_lock_for_path_reuses_lock(tmp_path: pathlib.Path) -> None:
    """The same ZIP path always returns the identical lock object."""
    zip_path = tmp_path / "archive.zip"
    lock_a = _utils._zip_lock_for_path(zip_path)
    lock_b = _utils._zip_lock_for_path(zip_path)
    assert lock_a is lock_b


def test_zip_lock_for_path_different_paths(tmp_path: pathlib.Path) -> None:
    """Different ZIP paths produce independent lock objects."""
    lock_a = _utils._zip_lock_for_path(tmp_path / "a.zip")
    lock_b = _utils._zip_lock_for_path(tmp_path / "b.zip")
    assert lock_a is not lock_b


def test_path_lock_for_path_shares_one_lock_per_canonical_path(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Aliases of one destination must resolve to the very same lock.

    Relative paths and symlinked parents name the same payload, so writers
    reaching it by different spellings have to serialize against each other.
    """
    target = tmp_path / "target"
    target.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(target, target_is_directory=True)
    monkeypatch.chdir(tmp_path)

    lock = _utils._path_lock_for_path(target / "file")

    assert _utils._path_lock_for_path(pathlib.Path("target/file")) is lock
    assert _utils._path_lock_for_path(alias / "file") is lock


@pytest.mark.parametrize(
    ("prefixed", "plain"),
    [
        (
            r"\\?\C:\cache\BiocFileCache.sqlite",
            r"C:\cache\BiocFileCache.sqlite",
        ),
        (
            r"\\?\UNC\host\share\BiocFileCache.sqlite",
            r"\\host\share\BiocFileCache.sqlite",
        ),
        (
            r"\\?\unc\host\share\BiocFileCache.sqlite",
            r"\\host\share\BiocFileCache.sqlite",
        ),
    ],
)
def test_strip_extended_prefix_unifies_windows_spellings(
    prefixed: str, plain: str
) -> None:
    """An extended-length path reduces to the spelling it aliases.

    Windows resolution keeps the prefix while another thread holds the file
    open, so one destination reaches the lock registry under two names. Drive
    and UNC forms both collapse, in either case, onto the plain spelling,
    which is itself left alone.
    """
    assert _utils._strip_extended_prefix(prefixed) == plain
    assert _utils._strip_extended_prefix(plain) == plain


def test_strip_extended_prefix_leaves_unprefixed_paths_alone() -> None:
    """A path that never carries the prefix, as on POSIX, is unchanged."""
    assert _utils._strip_extended_prefix("/var/cache/recount3") == (
        "/var/cache/recount3"
    )


def test_path_lock_for_path_shares_one_lock_across_windows_spellings(
    monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    """Two spellings of one resolved destination take the same lock.

    Resolution is stubbed because POSIX never produces the prefixed form.
    Keying the spellings separately hands out two locks for one SQLite
    registry, letting concurrent openers race to create its schema.
    """
    payload = tmp_path / "BiocFileCache.sqlite"
    spellings = iter(
        [
            r"\\?\C:\cache\BiocFileCache.sqlite",
            r"C:\cache\BiocFileCache.sqlite",
        ]
    )
    monkeypatch.setattr(pathlib.Path, "resolve", lambda self: next(spellings))

    first = _utils._path_lock_for_path(payload)
    second = _utils._path_lock_for_path(payload)

    assert first is second


def test_path_lock_for_path_does_not_accumulate_unused_locks(
    tmp_path: pathlib.Path,
) -> None:
    """The registry holds locks weakly, so idle destinations are collected."""
    lock = _utils._path_lock_for_path(tmp_path / "file")
    ref = weakref.ref(lock)

    del lock
    gc.collect()

    assert ref() is None


def test_sha256_returns_64_char_hex_digest() -> None:
    """_sha256 returns a 64-character lowercase hex string."""
    digest = _utils._sha256("hello")
    assert len(digest) == 64
    assert all(c in "0123456789abcdef" for c in digest)


def test_sha256_deterministic() -> None:
    """Same input always produces the same digest."""
    a = _utils._sha256("recount3")
    b = _utils._sha256("recount3")
    assert a == b


def test_sha256_differs_for_different_inputs() -> None:
    """Different inputs yield different digests."""
    assert _utils._sha256("foo") != _utils._sha256("bar")


def test_sha256_empty_string() -> None:
    """_sha256 handles an empty string without error."""
    digest = _utils._sha256("")
    assert len(digest) == 64


def test_cache_key_for_url_format() -> None:
    """Key is '<16-hex>__<basename>' and basename matches the URL."""
    key = _utils._cache_key_for_url(_SAMPLE_URL)
    prefix, basename = key.split("__", 1)
    assert len(prefix) == 16
    assert all(c in "0123456789abcdef" for c in prefix)
    assert basename == "sra.gene_sums.SRP014565.G026.gz"


def test_cache_key_for_url_deterministic() -> None:
    """Same URL always produces the same key."""
    assert _utils._cache_key_for_url(_SAMPLE_URL) == _utils._cache_key_for_url(
        _SAMPLE_URL
    )


def test_cache_key_for_url_different_urls_same_basename() -> None:
    """Two URLs sharing a basename but different paths produce different keys."""
    url_a = "https://host-a.example.com/path/A/file.gz"
    url_b = "https://host-b.example.com/path/B/file.gz"
    key_a = _utils._cache_key_for_url(url_a)
    key_b = _utils._cache_key_for_url(url_b)
    assert key_a != key_b
    assert key_a.endswith("__file.gz")
    assert key_b.endswith("__file.gz")


def test_cache_path_returns_path_under_root(tmp_path: pathlib.Path) -> None:
    """Returned Path lives directly under the given cache root."""
    p = _utils._cache_path(_SAMPLE_URL, tmp_path)
    assert p.parent == tmp_path


def test_cache_path_creates_cache_root(tmp_path: pathlib.Path) -> None:
    """cache_root is created when it does not yet exist."""
    root = tmp_path / "new" / "cache"
    assert not root.exists()
    _utils._cache_path(_SAMPLE_URL, root)
    assert root.is_dir()


def test_cache_path_accepts_string_root(tmp_path: pathlib.Path) -> None:
    """cache_root may be passed as a str."""
    p = _utils._cache_path(_SAMPLE_URL, str(tmp_path))
    assert isinstance(p, pathlib.Path)
    assert p.parent == tmp_path


def test_ensure_dir_creates_nested_directories(tmp_path: pathlib.Path) -> None:
    """_ensure_dir creates a deeply nested directory tree."""
    target = tmp_path / "a" / "b" / "c"
    _utils._ensure_dir(target)
    assert target.is_dir()


def test_ensure_dir_idempotent_on_existing_dir(tmp_path: pathlib.Path) -> None:
    """_ensure_dir does not raise when the directory already exists."""
    _utils._ensure_dir(tmp_path)
    _utils._ensure_dir(tmp_path)  # Second call – must not raise.


def test_ensure_dir_raises_when_file_occupies_path(
    tmp_path: pathlib.Path,
) -> None:
    """_ensure_dir raises NotADirectoryError when a file is at path."""
    file_path = tmp_path / "regular_file"
    file_path.write_bytes(b"content")
    with pytest.raises(NotADirectoryError):
        _utils._ensure_dir(file_path)


def test_atomic_replace_replaces_content(tmp_path: pathlib.Path) -> None:
    """_atomic_replace atomically moves src_tmp over final_path."""
    src = tmp_path / "tmp_file"
    dst = tmp_path / "final_file"
    src.write_bytes(b"new content")
    dst.write_bytes(b"old content")
    _utils._atomic_replace(src, dst)
    assert dst.read_bytes() == b"new content"
    assert not src.exists()


def test_atomic_replace_creates_parent_directory(
    tmp_path: pathlib.Path,
) -> None:
    """_atomic_replace creates the parent directory if it is absent."""
    src = tmp_path / "src"
    src.write_bytes(b"data")
    dst = tmp_path / "subdir" / "final"
    _utils._atomic_replace(src, dst)
    assert dst.read_bytes() == b"data"


def test_hardlink_or_copy_hardlink_success(tmp_path: pathlib.Path) -> None:
    """_hardlink_or_copy creates a hardlink on the same filesystem."""
    dst = tmp_path / "dst.gtf.gz"
    _utils._hardlink_or_copy(_GTF_GZ, dst)
    assert dst.exists()
    assert dst.read_bytes() == _GTF_GZ.read_bytes()


def test_hardlink_or_copy_cross_device_fallback(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """EXDEV from os.link triggers shutil.copy2 fallback."""
    monkeypatch.setattr(
        _utils.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EXDEV, "cross-device")),
    )
    dst = tmp_path / "dst.gtf.gz"
    _utils._hardlink_or_copy(_GTF_GZ, dst)
    assert dst.read_bytes() == _GTF_GZ.read_bytes()


@pytest.mark.parametrize(
    "err_no",
    [errno.EPERM, errno.EACCES, errno.EMLINK],
)
def test_hardlink_or_copy_permission_errors_fall_back_to_copy(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    err_no: int,
) -> None:
    """EPERM / EACCES / EMLINK all trigger the copy fallback."""
    monkeypatch.setattr(
        _utils.os,
        "link",
        mock.Mock(side_effect=OSError(err_no, os.strerror(err_no))),
    )
    dst = tmp_path / "dst.gtf.gz"
    _utils._hardlink_or_copy(_GTF_GZ, dst)
    assert dst.read_bytes() == _GTF_GZ.read_bytes()


def test_hardlink_or_copy_unexpected_oserror_propagates(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An unhandled OSError from os.link propagates to the caller."""
    monkeypatch.setattr(
        _utils.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EIO, "I/O error")),
    )
    with pytest.raises(OSError, match="I/O error"):
        _utils._hardlink_or_copy(_GTF_GZ, tmp_path / "dst")


def test_hardlink_or_copy_tmp_cleaned_up_on_replace_failure(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Temp file is removed when _atomic_replace fails."""
    monkeypatch.setattr(
        _utils.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EXDEV, "cross-device")),
    )
    # Python 3.10's pathlib binds os.replace when the module is imported.
    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("replace failed")),
    )
    with pytest.raises(OSError, match="replace failed"):
        _utils._hardlink_or_copy(_GTF_GZ, tmp_path / "dst.gtf.gz")
    assert list(tmp_path.glob(".*.tmp")) == []


def test_hardlink_or_copy_unlink_oserror_in_finally_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError during tmp cleanup in finally is silently swallowed."""
    monkeypatch.setattr(
        _utils.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EXDEV, "cross-device")),
    )
    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("replace failed")),
    )

    original_unlink = pathlib.Path.unlink

    def _raise_for_tmp(self: pathlib.Path, missing_ok: bool = False) -> None:
        if ".tmp" in self.name:
            raise OSError("cannot unlink tmp")
        original_unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr(pathlib.Path, "unlink", _raise_for_tmp)

    with pytest.raises(OSError, match="replace failed"):
        _utils._hardlink_or_copy(_GTF_GZ, tmp_path / "dst")


def test_ssl_insecure_context_disables_verification() -> None:
    """_ssl_insecure_context returns a context with verification off."""
    ctx = _utils._ssl_insecure_context()
    assert isinstance(ctx, ssl.SSLContext)
    assert not ctx.check_hostname
    assert ctx.verify_mode == ssl.CERT_NONE


def test_http_open_raises_on_empty_url() -> None:
    """http_open raises ValueError for an empty URL."""
    with pytest.raises(ValueError, match="Empty URL"):
        _utils.http_open(
            "",
            timeout=10,
            headers=None,
            insecure_ssl=False,
            user_agent="test-agent",
        )


def test_http_open_sends_user_agent(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """http_open includes the User-Agent header in the request."""
    fake_resp = io.BytesIO(b"body")
    mock_opener = mock.MagicMock()
    mock_opener.open.return_value = fake_resp

    monkeypatch.setattr(
        _utils.urllib.request,
        "build_opener",
        mock.Mock(return_value=mock_opener),
    )

    result = _utils.http_open(
        "http://example.com/file",
        timeout=5,
        headers=None,
        insecure_ssl=False,
        user_agent="recount3-test/1.0",
    )

    assert result is fake_resp
    req = mock_opener.open.call_args[0][0]
    assert req.get_header("User-agent") == "recount3-test/1.0"


def test_http_open_merges_extra_headers_skips_none(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Extra headers are merged; None-valued entries are dropped."""
    fake_resp = io.BytesIO(b"")
    mock_opener = mock.MagicMock()
    mock_opener.open.return_value = fake_resp
    monkeypatch.setattr(
        _utils.urllib.request,
        "build_opener",
        mock.Mock(return_value=mock_opener),
    )

    _utils.http_open(
        "http://example.com/x",
        timeout=5,
        headers={
            "X-Custom": "yes",
            "X-Skip": None,  # type: ignore[dict-item]
        },
        insecure_ssl=False,
        user_agent="ua",
    )

    req = mock_opener.open.call_args[0][0]
    assert req.get_header("X-custom") == "yes"
    assert req.get_header("X-skip") is None


def test_http_open_adds_https_handler_for_insecure_ssl(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """insecure_ssl=True calls add_handler with an HTTPSHandler."""
    fake_resp = io.BytesIO(b"")
    mock_opener = mock.MagicMock()
    mock_opener.open.return_value = fake_resp
    monkeypatch.setattr(
        _utils.urllib.request,
        "build_opener",
        mock.Mock(return_value=mock_opener),
    )

    _utils.http_open(
        "https://example.com/x",
        timeout=5,
        headers=None,
        insecure_ssl=True,
        user_agent="ua",
    )

    # The handler is added via opener.add_handler(), not build_opener().
    mock_opener.add_handler.assert_called_once()
    handler = mock_opener.add_handler.call_args[0][0]
    assert isinstance(handler, _utils.urllib.request.HTTPSHandler)


def test_with_retries_success_first_attempt() -> None:
    """with_retries returns immediately when func succeeds."""
    result = _utils.with_retries(lambda: 42, attempts=3)
    assert result == 42


def test_with_retries_retries_after_url_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """with_retries retries on URLError and returns on success."""
    monkeypatch.setattr(_utils.time, "sleep", mock.Mock())
    call_count = 0

    def _flaky() -> str:
        nonlocal call_count
        call_count += 1
        if call_count == 1:
            raise urllib.error.URLError("temporary failure")
        return "ok"

    result = _utils.with_retries(_flaky, attempts=2)
    assert result == "ok"
    assert call_count == 2
    _utils.time.sleep.assert_called_once()  # type: ignore[attr-defined]


def test_with_retries_all_attempts_exhausted_reraises(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """with_retries re-raises the last exception after all attempts."""
    monkeypatch.setattr(_utils.time, "sleep", mock.Mock())
    with pytest.raises(urllib.error.URLError, match="always fails"):
        _utils.with_retries(
            mock.Mock(side_effect=urllib.error.URLError("always fails")),
            attempts=2,
        )


def test_with_retries_zero_attempts_treated_as_one(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """attempts<=0 is coerced to 1 via max(1, attempts)."""
    monkeypatch.setattr(_utils.time, "sleep", mock.Mock())
    called: list[int] = []

    def _func() -> None:
        called.append(1)
        raise urllib.error.URLError("fail")

    with pytest.raises(urllib.error.URLError):
        _utils.with_retries(_func, attempts=0)

    assert len(called) == 1


def test_with_retries_non_retryable_propagates_immediately() -> None:
    """A ValueError (not retryable) propagates on the first attempt."""
    calls: list[int] = []

    def _func() -> None:
        calls.append(1)
        raise ValueError("not retryable")

    with pytest.raises(ValueError, match="not retryable"):
        _utils.with_retries(_func, attempts=5)

    assert len(calls) == 1


def test_with_retries_sleeps_between_but_not_after_last(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Sleep fires between attempts but NOT after the final failure."""
    sleep_mock = mock.Mock()
    monkeypatch.setattr(_utils.time, "sleep", sleep_mock)

    with pytest.raises(ConnectionError):
        _utils.with_retries(
            mock.Mock(side_effect=ConnectionError("down")),
            attempts=3,
            base_sleep=0.1,
        )

    # 3 attempts, 2 sleeps.
    assert sleep_mock.call_count == 2


def test_stream_copy_empty_source_returns_zero() -> None:
    """_stream_copy returns 0 bytes for an empty source."""
    src = io.BytesIO(b"")
    dst = io.BytesIO()
    n = _utils._stream_copy(src, dst, chunk_size=1024)
    assert n == 0
    assert dst.getvalue() == b""


def test_stream_copy_single_chunk(tmp_path: pathlib.Path) -> None:
    """_stream_copy copies data smaller than one chunk correctly."""
    data = _GTF_GZ.read_bytes()
    src = io.BytesIO(data)
    dst = io.BytesIO()
    n = _utils._stream_copy(src, dst, chunk_size=len(data) + 1)
    assert n == len(data)
    assert dst.getvalue() == data


def test_stream_copy_multiple_chunks(tmp_path: pathlib.Path) -> None:
    """_stream_copy reassembles data spread over many small chunks."""
    data = _EXON_GZ.read_bytes()
    src = io.BytesIO(data)
    dst = io.BytesIO()
    n = _utils._stream_copy(src, dst, chunk_size=64)
    assert n == len(data)
    assert dst.getvalue() == data


def test_stream_copy_returns_total_byte_count() -> None:
    """Return value exactly equals the number of bytes copied."""
    payload = b"x" * 500
    assert (
        _utils._stream_copy(io.BytesIO(payload), io.BytesIO(), chunk_size=128)
        == 500
    )


def test_download_to_file_success(tmp_path: pathlib.Path) -> None:
    """download_to_file writes URL content to the output path."""
    content = _GTF_GZ.read_bytes()
    out = tmp_path / "output.gtf.gz"

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        _utils.download_to_file(
            "http://example.com/file.gtf.gz",
            out,
            chunk_size=512,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    assert out.read_bytes() == content


def test_download_to_file_raises_download_error_on_network_failure(
    tmp_path: pathlib.Path,
) -> None:
    """A network error is wrapped and re-raised as DownloadError."""
    with mock.patch(
        "recount3._utils.http_open",
        side_effect=urllib.error.URLError("connection refused"),
    ):
        with pytest.raises(errors.DownloadError):
            _utils.download_to_file(
                "http://example.com/file.gtf.gz",
                tmp_path / "out",
                chunk_size=512,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )


def test_download_to_file_cleans_up_tmp_on_replace_failure(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Temp file is deleted when _atomic_replace fails mid-download."""
    content = _GTF_GZ.read_bytes()
    out = tmp_path / "output.gtf.gz"

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("disk full")),
    )

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _utils.download_to_file(
                "http://example.com/file.gtf.gz",
                out,
                chunk_size=512,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert list(tmp_path.glob(".*.downloading")) == []


def test_download_to_file_tmp_not_created_when_http_open_fails(
    tmp_path: pathlib.Path,
) -> None:
    """If http_open fails, no temp file is created."""
    out = tmp_path / "output.gtf.gz"

    with mock.patch(
        "recount3._utils.http_open",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(errors.DownloadError):
            _utils.download_to_file(
                "http://example.com/file.gtf.gz",
                out,
                chunk_size=512,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert not out.exists()


def test_download_to_file_tmp_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError during tmp unlink in finally is silently ignored."""
    content = b"data"
    out = tmp_path / "out"

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("replace fail")),
    )

    original_unlink = pathlib.Path.unlink

    def _raise_for_downloading(
        self: pathlib.Path, missing_ok: bool = False
    ) -> None:
        if ".downloading" in self.name:
            raise OSError("unlink refused")
        original_unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr(pathlib.Path, "unlink", _raise_for_downloading)

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _utils.download_to_file(
                "http://example.com/f",
                out,
                chunk_size=512,
                timeout=30,
                insecure_ssl=False,
                user_agent="ua",
                attempts=1,
            )


def test_write_or_replace_in_zip_creates_new_zip(
    tmp_path: pathlib.Path,
) -> None:
    """Writing to a nonexistent ZIP creates the archive."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "data/gene.gtf.gz", overwrite=False
    )
    assert zip_path.exists()
    with zipfile.ZipFile(zip_path, "r") as zf:
        assert "data/gene.gtf.gz" in zf.namelist()


def test_write_or_replace_in_zip_appends_new_member(
    tmp_path: pathlib.Path,
) -> None:
    """A new member is appended to an existing ZIP."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "gene.gtf.gz", overwrite=False
    )
    _utils._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "exon.gz", overwrite=False
    )
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
    assert "gene.gtf.gz" in names
    assert "exon.gz" in names


def test_write_or_replace_in_zip_noop_when_exists_no_overwrite(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False is a no-op when the member already exists."""
    zip_path = tmp_path / "archive.zip"
    original = _GTF_GZ.read_bytes()
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "member.gz", overwrite=False
    )
    _utils._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "member.gz", overwrite=False
    )
    with zipfile.ZipFile(zip_path, "r") as zf:
        content = zf.read("member.gz")
    assert content == original


def test_write_or_replace_in_zip_overwrites_existing_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=True replaces the existing member without duplicates."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "member.gz", overwrite=False
    )
    _utils._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "member.gz", overwrite=True
    )
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
        content = zf.read("member.gz")
    assert names.count("member.gz") == 1
    assert content == _EXON_GZ.read_bytes()


def test_write_or_replace_in_zip_invalid_zip_raises_download_error(
    tmp_path: pathlib.Path,
) -> None:
    """A non-ZIP file at zip_path raises DownloadError."""
    zip_path = tmp_path / "bad.zip"
    zip_path.write_bytes(b"not a zip file at all")
    with pytest.raises(errors.DownloadError, match="not a valid ZIP"):
        _utils._write_or_replace_in_zip(
            zip_path, _GTF_GZ, "member.gz", overwrite=False
        )


def test_write_or_replace_in_zip_preserves_other_members_on_overwrite(
    tmp_path: pathlib.Path,
) -> None:
    """Overwriting one member leaves all other members intact."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "gene.gz", overwrite=False
    )
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "exon.gz", overwrite=False
    )
    _utils._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "gene.gz", overwrite=True
    )
    with zipfile.ZipFile(zip_path, "r") as zf:
        assert "exon.gz" in zf.namelist()
        assert zf.read("gene.gz") == _EXON_GZ.read_bytes()


def test_write_or_replace_in_zip_tmpzip_cleaned_up_on_replace_fail(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Temp ZIP is removed even when _atomic_replace fails."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "member.gz", overwrite=False
    )

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("disk full")),
    )

    with pytest.raises(OSError, match="disk full"):
        _utils._write_or_replace_in_zip(
            zip_path, _EXON_GZ, "member.gz", overwrite=True
        )

    assert list(tmp_path.glob(".*.tmpzip")) == []


def test_write_or_replace_in_zip_tmpzip_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError from tmp-ZIP unlink in finally is silently ignored."""
    zip_path = tmp_path / "archive.zip"
    _utils._write_or_replace_in_zip(
        zip_path, _GTF_GZ, "member.gz", overwrite=False
    )

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("replace fail")),
    )

    original_unlink = pathlib.Path.unlink

    def _raise_for_tmpzip(self: pathlib.Path, missing_ok: bool = False) -> None:
        if ".tmpzip" in self.name:
            raise OSError("unlink refused")
        original_unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr(pathlib.Path, "unlink", _raise_for_tmpzip)

    with pytest.raises(OSError, match="replace fail"):
        _utils._write_or_replace_in_zip(
            zip_path, _EXON_GZ, "member.gz", overwrite=True
        )


def test_download_stream_to_zip_creates_zip(tmp_path: pathlib.Path) -> None:
    """download_stream_to_zip creates a new ZIP from a download."""
    zip_path = tmp_path / "out.zip"
    content = _GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/f.gtf.gz",
            zip_path,
            "gene.gtf.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    with zipfile.ZipFile(zip_path, "r") as zf:
        assert zf.read("gene.gtf.gz") == content


def test_download_stream_to_zip_early_return_when_member_present(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False skips download when member already in ZIP."""
    zip_path = tmp_path / "out.zip"
    content = _GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    with mock.patch("recount3._utils.http_open") as mock_open:
        _utils.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )
    mock_open.assert_not_called()


def test_download_stream_to_zip_overwrite_replaces_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=True replaces an existing member."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(_GTF_GZ.read_bytes()),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "member.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    replacement = _EXON_GZ.read_bytes()
    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(replacement),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "member.gz",
            chunk_size=512,
            overwrite=True,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    with zipfile.ZipFile(zip_path, "r") as zf:
        assert zf.read("member.gz") == replacement


def test_download_stream_to_zip_no_overwrite_absent_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False downloads a member that is not yet in the ZIP."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(_GTF_GZ.read_bytes()),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/a.gz",
            zip_path,
            "a.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    content_b = _EXON_GZ.read_bytes()
    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content_b),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/b.gz",
            zip_path,
            "b.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    with zipfile.ZipFile(zip_path, "r") as zf:
        assert "b.gz" in zf.namelist()
        assert zf.read("b.gz") == content_b


def test_download_stream_to_zip_tmp_cleaned_up_on_failure(
    tmp_path: pathlib.Path,
) -> None:
    """Temp download file is removed when the download fails."""
    with mock.patch(
        "recount3._utils.http_open",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(urllib.error.URLError):
            _utils.download_stream_to_zip(
                "http://example.com/f.gz",
                tmp_path / "out.zip",
                "member.gz",
                chunk_size=512,
                overwrite=False,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []


def test_download_stream_to_zip_no_tmp_when_failure_before_creation(
    tmp_path: pathlib.Path,
) -> None:
    """Cleanup is a no-op when the download fails before the temp file exists."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._utils.with_retries",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(urllib.error.URLError):
            _utils.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "member.gz",
                chunk_size=512,
                overwrite=False,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []


def test_download_stream_to_zip_tmp_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError when deleting the tmp download file is swallowed."""
    zip_path = tmp_path / "out.zip"
    content = _GTF_GZ.read_bytes()

    original_unlink = pathlib.Path.unlink

    def _raise_for_r3dl(self: pathlib.Path, missing_ok: bool = False) -> None:
        if ".r3_dl_" in self.name:
            raise OSError("cannot unlink r3 tmp")
        original_unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr(pathlib.Path, "unlink", _raise_for_r3dl)

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        _utils.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            chunk_size=512,
            overwrite=False,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    with zipfile.ZipFile(zip_path, "r") as zf:
        assert zf.read("gene.gz") == content


def test_download_stream_to_zip_tmp_already_removed_on_success(
    tmp_path: pathlib.Path,
) -> None:
    """Cleanup is a no-op when the temp file is gone after successful write."""
    zip_path = tmp_path / "out.zip"
    content = _GTF_GZ.read_bytes()
    real_write = _utils._write_or_replace_in_zip

    def _write_then_remove_source(
        zp: pathlib.Path, source: pathlib.Path, arc: str, ow: bool
    ) -> None:
        real_write(zp, source, arc, ow)
        source.unlink()

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        with mock.patch(
            "recount3._utils._write_or_replace_in_zip",
            side_effect=_write_then_remove_source,
        ):
            _utils.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "gene.gz",
                chunk_size=512,
                overwrite=False,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []
    with zipfile.ZipFile(zip_path, "r") as zf:
        assert zf.read("gene.gz") == content


def test_download_stream_to_zip_invalid_zip_on_disk_raises(
    tmp_path: pathlib.Path,
) -> None:
    """An invalid ZIP on disk surfaces a DownloadError."""
    zip_path = tmp_path / "out.zip"
    zip_path.write_bytes(b"not a zip")
    content = _GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._utils.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _utils.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "member.gz",
                chunk_size=512,
                overwrite=False,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )


def test_write_cached_file_to_zip_creates_zip(tmp_path: pathlib.Path) -> None:
    """write_cached_file_to_zip creates a new ZIP from a real file."""
    zip_path = tmp_path / "out.zip"
    _utils.write_cached_file_to_zip(
        _GTF_GZ, zip_path, "gene.gtf.gz", overwrite=False
    )
    with zipfile.ZipFile(zip_path, "r") as zf:
        assert "gene.gtf.gz" in zf.namelist()
        assert zf.read("gene.gtf.gz") == _GTF_GZ.read_bytes()


def test_write_cached_file_to_zip_delegates_to_write_or_replace(
    tmp_path: pathlib.Path,
) -> None:
    """write_cached_file_to_zip is a thin wrapper over _write_or_replace."""
    zip_path = tmp_path / "out.zip"
    with mock.patch("recount3._utils._write_or_replace_in_zip") as mock_inner:
        _utils.write_cached_file_to_zip(
            _GTF_GZ, zip_path, "gene.gz", overwrite=True
        )
    mock_inner.assert_called_once_with(zip_path, _GTF_GZ, "gene.gz", True)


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
    result = _utils._normalize_genomic_unit(value)
    assert result == expected


@pytest.mark.parametrize(
    "value",
    ["transcript", "intron", "", "  ", "gene_sums"],
)
def test_normalize_genomic_unit_invalid_raises(value: str) -> None:
    """Invalid genomic units raise ValueError."""
    with pytest.raises(ValueError, match="Invalid genomic_unit"):
        _utils._normalize_genomic_unit(value)


def test_resolve_counts_assay_name_preferred_present() -> None:
    """Preferred assay is returned when it is present."""
    se = mock.MagicMock()
    se.assay_names = ["raw_counts", "counts"]
    assert _utils._resolve_counts_assay_name(se) == "raw_counts"


def test_resolve_counts_assay_name_falls_back_to_legacy(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Fallback assay is returned with a warning."""
    import logging

    se = mock.MagicMock()
    se.assay_names = ["counts"]
    with caplog.at_level(logging.WARNING):
        result = _utils._resolve_counts_assay_name(se)
    assert result == "counts"
    assert "falling back" in caplog.text


def test_resolve_counts_assay_name_raises_when_neither_present() -> None:
    """ValueError is raised when neither assay name is available."""
    se = mock.MagicMock()
    se.assay_names = ["other_assay"]
    with pytest.raises(ValueError, match="raw_counts"):
        _utils._resolve_counts_assay_name(se)


def test_resolve_counts_assay_name_raises_when_assay_names_absent() -> None:
    """ValueError when the object exposes no assay_names attribute."""
    se = mock.MagicMock(spec=[])  # No attributes at all.
    with pytest.raises(ValueError):
        _utils._resolve_counts_assay_name(se)


def test_resolve_counts_assay_name_custom_names() -> None:
    """Custom preferred and fallback names are respected."""
    se = mock.MagicMock()
    se.assay_names = ["my_counts"]
    result = _utils._resolve_counts_assay_name(
        se,
        preferred_assay_name="my_counts",
        fallback_assay_name="other",
    )
    assert result == "my_counts"


def test_coerce_col_data_to_pandas_passthrough_dataframe() -> None:
    """A pandas DataFrame is returned unchanged."""
    df = pd.DataFrame({"a": [1, 2]})
    result = _utils._coerce_col_data_to_pandas(df)
    assert result is df


def test_coerce_col_data_to_pandas_se_like_object() -> None:
    """SE-like object with col_data.to_pandas() is coerced correctly."""
    df = pd.DataFrame({"sample": ["s1", "s2"]})
    se_like = mock.MagicMock()
    se_like.col_data.to_pandas.return_value = df
    result = _utils._coerce_col_data_to_pandas(se_like)
    assert result is df


def test_coerce_col_data_to_pandas_raises_for_unsupported_type() -> None:
    """TypeError is raised for types that cannot be coerced."""
    with pytest.raises(TypeError, match="pandas.DataFrame"):
        _utils._coerce_col_data_to_pandas([1, 2, 3])


def test_coerce_numeric_column_all_numeric() -> None:
    """A purely numeric Series is returned as float64."""
    s = pd.Series(["1.0", "2.5", "3"])
    result = _utils._coerce_numeric_column(s, "score")
    assert list(result) == pytest.approx([1.0, 2.5, 3.0])


def test_coerce_numeric_column_empty_strings_become_na() -> None:
    """Whitespace-only values are coerced to NA."""
    s = pd.Series(["1.0", "  ", "", "4.0"])
    result = _utils._coerce_numeric_column(s, "score")
    assert result.isna().sum() == 2
    assert result.dropna().tolist() == pytest.approx([1.0, 4.0])


def test_coerce_numeric_column_preserves_na_values() -> None:
    """Explicit NA / NaN values propagate through."""
    s = pd.Series([1.0, None, 3.0])
    result = _utils._coerce_numeric_column(s, "score")
    assert result.isna().sum() == 1


def test_coerce_numeric_column_raises_for_non_numeric_values() -> None:
    """Non-numeric, non-NA values raise ValueError."""
    s = pd.Series(["1.0", "abc", "3.0"])
    with pytest.raises(ValueError, match="non-numeric"):
        _utils._coerce_numeric_column(s, "score")


def test_canonical_identifier_series_int_and_float_agree() -> None:
    """The same ID renders identically whichever numeric dtype it got."""
    as_int = _utils.canonical_identifier_series(pd.Series([123488]))
    as_float = _utils.canonical_identifier_series(pd.Series([123488.0]))
    assert list(as_int) == ["123488"]
    assert list(as_float) == list(as_int)


def test_canonical_identifier_series_preserves_missing() -> None:
    """Missing entries stay missing rather than becoming text."""
    result = _utils.canonical_identifier_series(pd.Series([100.0, None, 101.0]))
    assert list(result)[0] == "100"
    assert pd.isna(list(result)[1])
    assert list(result)[2] == "101"
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_keeps_non_integral_numbers() -> None:
    """A value that is not a whole number is not narrowed."""
    result = _utils.canonical_identifier_series(pd.Series([1.5, 2.0]))
    assert list(result) == ["1.5", "2.0"]


def test_canonical_identifier_series_text_unchanged() -> None:
    result = _utils.canonical_identifier_series(pd.Series(["SRR1", "SRR2"]))
    assert list(result) == ["SRR1", "SRR2"]


def test_canonical_identifier_series_booleans_unchanged() -> None:
    result = _utils.canonical_identifier_series(pd.Series([True, False]))
    assert list(result) == ["True", "False"]


def test_canonical_identifier_series_nullable_integer() -> None:
    values = pd.Series([100, None], dtype="Int64")
    result = _utils.canonical_identifier_series(values)
    assert list(result)[0] == "100"
    assert pd.isna(list(result)[1])


def test_canonical_identifier_series_all_missing() -> None:
    result = _utils.canonical_identifier_series(
        pd.Series([pd.NA, pd.NA], dtype="object")
    )
    assert result.isna().all()
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_empty() -> None:
    result = _utils.canonical_identifier_series(pd.Series([], dtype="float64"))
    assert len(result) == 0
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_inexact_float_left_alone() -> None:
    """Beyond 2**53 a float cannot be trusted as an exact integer."""
    values = pd.Series([float(2**53 + 2)])
    result = _utils.canonical_identifier_series(values)
    assert list(result) == [str(values.iloc[0])]


def test_resolve_metadata_column_exact_match() -> None:
    """An exact column name match returns the correct Series."""
    df = pd.DataFrame({"recount_qc.star.reads": [100, 200]})
    result = _utils._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [100, 200]


def test_resolve_metadata_column_case_insensitive_match() -> None:
    """Column lookup is case-insensitive."""
    df = pd.DataFrame({"RECOUNT_QC.Star.Reads": [1, 2]})
    result = _utils._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [1, 2]


def test_resolve_metadata_column_dot_to_dunder_fallback() -> None:
    """First '.' separator falls back to '__' when exact match fails."""
    df = pd.DataFrame({"recount_qc__star.reads": [10, 20]})
    result = _utils._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [10, 20]


def test_resolve_metadata_column_raises_when_not_found() -> None:
    """ValueError is raised when the column cannot be resolved."""
    df = pd.DataFrame({"other_col": [1]})
    with pytest.raises(ValueError, match="not found"):
        _utils._resolve_metadata_column(df, "missing.column")


def test_resolve_metadata_column_no_dot_raises_directly() -> None:
    """A column with no '.' and no match raises ValueError immediately."""
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError, match="not found"):
        _utils._resolve_metadata_column(df, "b")


def test_resolve_metadata_column_not_found_message() -> None:
    """The error names the column and explains the namespace separator."""
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError) as excinfo:
        _utils._resolve_metadata_column(df, "Missing.Column")
    assert str(excinfo.value) == (
        "Required metadata column 'Missing.Column' not found. If your "
        "metadata uses '__' as a namespace separator, pass the actual column "
        "name explicitly."
    )


def test_resolve_metadata_column_name_returns_the_actual_label() -> None:
    """The label is returned as stored, not as requested."""
    names = ["external_id", "RECOUNT_QC__Star.Reads"]
    assert (
        _utils._resolve_metadata_column_name(names, "recount_qc.star.reads")
        == "RECOUNT_QC__Star.Reads"
    )


def test_resolve_metadata_column_name_last_match_wins() -> None:
    """Labels that differ only in case resolve to the last one."""
    names = ["Reads", "READS"]
    assert _utils._resolve_metadata_column_name(names, "reads") == "READS"


def test_resolve_metadata_column_name_prefers_an_exact_spelling() -> None:
    """The '__' spelling is only tried when the dotted one is absent."""
    names = ["recount_qc__star.reads", "recount_qc.star.reads"]
    assert (
        _utils._resolve_metadata_column_name(names, "recount_qc.star.reads")
        == "recount_qc.star.reads"
    )


def test_format_optional_dep_error_known_module() -> None:
    """Known modules use a pre-configured install command."""
    msg = _utils._format_optional_dependency_import_error("biocframe")
    assert "biocframe" in msg
    assert 'pip install "recount3[biocpy]"' in msg
    assert "Original import error" not in msg


def test_format_optional_dep_error_unknown_module() -> None:
    """Unknown modules fall back to 'pip install <name>'."""
    msg = _utils._format_optional_dependency_import_error("some_unknown_pkg")
    assert "pip install some_unknown_pkg" in msg


def test_format_optional_dep_error_with_exception() -> None:
    """When exc is provided, the original error appears in the message."""
    exc = ImportError("no module named x")
    msg = _utils._format_optional_dependency_import_error("mymod", exc)
    assert "Original import error" in msg
    assert "no module named x" in msg


def test_format_optional_dep_error_without_exception() -> None:
    """When exc is None the error detail section is absent."""
    msg = _utils._format_optional_dependency_import_error("mymod")
    assert "Original import error" not in msg


def test_format_optional_dep_failure_shows_exc_and_guidance() -> None:
    """Failure message includes the exception repr and install guidance."""
    exc = RuntimeError("shared library missing")
    msg = _utils._format_optional_dependency_import_failure("pyBigWig", exc)
    assert "could not be imported" in msg
    assert repr(exc) in msg
    assert "pip install" in msg


def test_import_optional_module_returns_real_module() -> None:
    """A genuinely installed module is returned."""
    import pandas as pd

    mod = _utils.import_optional_module("pandas")
    assert mod is pd


def test_import_optional_module_not_found_raises_import_error() -> None:
    """A missing module raises ImportError with install guidance."""
    with pytest.raises(ImportError, match="pip install"):
        _utils.import_optional_module("__r3test_definitely_absent_xyz__")


def test_import_optional_module_load_failure_raises_import_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A non-ModuleNotFoundError during import raises ImportError."""
    _utils.import_optional_module.cache_clear()
    monkeypatch.setattr(
        _utils.importlib,
        "import_module",
        mock.Mock(side_effect=RuntimeError("broken native ext")),
    )
    with pytest.raises(ImportError, match="could not be imported"):
        _utils.import_optional_module("__r3test_broken_ext__")
    _utils.import_optional_module.cache_clear()


def test_get_module_attribute_returns_existing_attribute() -> None:
    """An existing attribute is returned directly."""
    import pandas as pd

    result = _utils._get_module_attribute(pd, "DataFrame", module_name="pandas")
    assert result is pd.DataFrame


def test_get_module_attribute_missing_raises_import_error() -> None:
    """A missing attribute raises ImportError with guidance."""
    fake_mod = types.ModuleType("fake_module")
    with pytest.raises(ImportError, match="pip install fake_module"):
        _utils._get_module_attribute(
            fake_mod,
            "NonExistentClass",
            module_name="fake_module",
        )


def test_get_biocframe_class_returns_biocframe() -> None:
    """get_biocframe_class returns the BiocFrame class."""
    biocframe = pytest.importorskip("biocframe")
    cls = _utils.get_biocframe_class()
    assert cls is biocframe.BiocFrame


def test_get_biocframe_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates unchanged."""
    with (
        mock.patch(
            "recount3._utils.import_optional_module",
            return_value=types.ModuleType("biocframe"),
        ),
        mock.patch(
            "recount3._utils._get_module_attribute",
            side_effect=ImportError("no BiocFrame"),
        ),
    ):
        with pytest.raises(ImportError, match="no BiocFrame"):
            _utils.get_biocframe_class()


def test_get_genomicranges_class_returns_genomicranges() -> None:
    """get_genomicranges_class returns the GenomicRanges class."""
    genomicranges = pytest.importorskip("genomicranges")
    cls = _utils.get_genomicranges_class()
    assert cls is genomicranges.GenomicRanges


def test_get_genomicranges_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._utils.import_optional_module",
            return_value=types.ModuleType("genomicranges"),
        ),
        mock.patch(
            "recount3._utils._get_module_attribute",
            side_effect=ImportError("no GenomicRanges"),
        ),
    ):
        with pytest.raises(ImportError, match="no GenomicRanges"):
            _utils.get_genomicranges_class()


def test_get_summarizedexperiment_class_returns_class() -> None:
    """get_summarizedexperiment_class returns SummarizedExperiment."""
    se = pytest.importorskip("summarizedexperiment")
    cls = _utils.get_summarizedexperiment_class()
    assert cls is se.SummarizedExperiment


def test_get_summarizedexperiment_class_propagates_import_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._utils.import_optional_module",
            return_value=types.ModuleType("summarizedexperiment"),
        ),
        mock.patch(
            "recount3._utils._get_module_attribute",
            side_effect=ImportError("no SE"),
        ),
    ):
        with pytest.raises(ImportError, match="no SE"):
            _utils.get_summarizedexperiment_class()


def test_get_ranged_summarizedexperiment_class_returns_class() -> None:
    """Returns the RangedSummarizedExperiment class."""
    se = pytest.importorskip("summarizedexperiment")
    cls = _utils.get_ranged_summarizedexperiment_class()
    assert cls is se.RangedSummarizedExperiment


def test_get_ranged_summarizedexperiment_class_propagates_error() -> None:
    """ImportError from _get_module_attribute propagates."""
    with (
        mock.patch(
            "recount3._utils.import_optional_module",
            return_value=types.ModuleType("summarizedexperiment"),
        ),
        mock.patch(
            "recount3._utils._get_module_attribute",
            side_effect=ImportError("no RSE"),
        ),
    ):
        with pytest.raises(ImportError, match="no RSE"):
            _utils.get_ranged_summarizedexperiment_class()


def test_get_pybigwig_module_delegates_to_import_optional() -> None:
    """get_pybigwig_module calls import_optional_module('pyBigWig')."""
    fake_mod = types.ModuleType("pyBigWig")
    with mock.patch(
        "recount3._utils.import_optional_module",
        return_value=fake_mod,
    ) as mock_import:
        result = _utils.get_pybigwig_module()
    mock_import.assert_called_once_with("pyBigWig")
    assert result is fake_mod


def test_get_pybigwig_module_propagates_import_error() -> None:
    """ImportError is propagated when pyBigWig is absent."""
    with mock.patch(
        "recount3._utils.import_optional_module",
        side_effect=ImportError("pyBigWig not installed"),
    ):
        with pytest.raises(ImportError, match="pyBigWig not installed"):
            _utils.get_pybigwig_module()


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
    result = _utils._derive_junction_sidecar_url(url, new_ext)
    assert result.endswith(expected_suffix)
    assert result.startswith(_BASE_JXN_URL)


def test_derive_junction_sidecar_url_case_insensitive_source() -> None:
    """Lowercase extension in the source URL is matched."""
    url = f"{_BASE_JXN_URL}.mm.gz"
    result = _utils._derive_junction_sidecar_url(url, "ID")
    assert result.endswith(".ID.gz")


def test_derive_junction_sidecar_url_new_ext_uppercased() -> None:
    """new_ext is uppercased regardless of input case."""
    url = f"{_BASE_JXN_URL}.MM.gz"
    result = _utils._derive_junction_sidecar_url(url, "id")
    assert result.endswith(".ID.gz")


def test_derive_junction_sidecar_url_empty_url_raises() -> None:
    """Empty URL raises ValueError."""
    with pytest.raises(ValueError, match="non-empty"):
        _utils._derive_junction_sidecar_url("", "MM")


def test_derive_junction_sidecar_url_invalid_ext_raises() -> None:
    """new_ext not in {MM, ID, RR} raises ValueError."""
    with pytest.raises(ValueError, match="MM/ID/RR"):
        _utils._derive_junction_sidecar_url(f"{_BASE_JXN_URL}.MM.gz", "XY")


def test_derive_junction_sidecar_url_no_pattern_raises() -> None:
    """URL without a recognised .{MM,ID,RR}.gz suffix raises ValueError."""
    with pytest.raises(ValueError, match="Cannot derive"):
        _utils._derive_junction_sidecar_url(
            "https://example.com/file.tsv.gz", "MM"
        )


def test_ensure_parquet_engine_returns_resolved_engine_name() -> None:
    """The name pandas resolved is returned, for logging."""
    pytest.importorskip("pandas.io.parquet")
    if not _any_parquet_engine():
        pytest.skip("No Parquet engine installed.")
    assert _utils.ensure_parquet_engine() in {
        "pyarrow",
        "fastparquet",
    }


def test_ensure_parquet_engine_honours_fastparquet_selection() -> None:
    """A fastparquet-only installation is a supported installation."""

    class FastParquetImpl:
        pass

    with mock.patch(
        "pandas.io.parquet.get_engine", return_value=FastParquetImpl()
    ):
        assert _utils.ensure_parquet_engine() == "fastparquet"


def test_ensure_parquet_engine_unknown_impl_reports_auto() -> None:
    """An engine pandas gained later is accepted, just not named."""

    class _SomeFutureImpl:
        pass

    with mock.patch(
        "pandas.io.parquet.get_engine", return_value=_SomeFutureImpl()
    ):
        assert _utils.ensure_parquet_engine() == "auto"


def test_ensure_parquet_engine_missing_engine_gives_install_command() -> None:
    """A missing engine raises ImportError naming the extra to install."""
    with mock.patch(
        "pandas.io.parquet.get_engine",
        side_effect=ImportError("Unable to find a usable engine"),
    ):
        with pytest.raises(ImportError) as excinfo:
            _utils.ensure_parquet_engine()

    message = str(excinfo.value)
    assert 'pip install "recount3[parquet]"' in message
    assert ".tsv" in message
    assert "Unable to find a usable engine" in message


def test_ensure_parquet_engine_reports_configured_engine() -> None:
    """An explicit io.parquet.engine option is named in the error."""
    with (
        mock.patch(
            "pandas.io.parquet.get_engine",
            side_effect=ImportError("nope"),
        ),
        mock.patch("pandas.get_option", return_value="fastparquet"),
    ):
        with pytest.raises(ImportError, match="fastparquet"):
            _utils.ensure_parquet_engine()


def test_ensure_parquet_engine_propagates_bad_engine_option() -> None:
    """A bogus io.parquet.engine value stays a ValueError."""
    with mock.patch(
        "pandas.io.parquet.get_engine",
        side_effect=ValueError("engine must be one of"),
    ):
        with pytest.raises(ValueError, match="engine must be one of"):
            _utils.ensure_parquet_engine()


def test_ensure_anndata_support_probes_both_modules() -> None:
    """Both anndata and delayedarray are probed, in that order."""
    with mock.patch("recount3._utils.import_optional_module") as mock_import:
        _utils.ensure_anndata_support()

    assert [c.args[0] for c in mock_import.call_args_list] == [
        "anndata",
        "delayedarray",
    ]


def test_ensure_anndata_support_missing_delayedarray_raises() -> None:
    """delayedarray is required even when anndata is installed."""

    def _fake_import(name: str) -> types.ModuleType:
        if name == "delayedarray":
            raise ImportError('pip install "recount3[anndata]"')
        return types.ModuleType(name)

    with mock.patch(
        "recount3._utils.import_optional_module", side_effect=_fake_import
    ):
        with pytest.raises(ImportError, match=r"recount3\[anndata\]"):
            _utils.ensure_anndata_support()


def test_get_anndata_module_delegates_to_import_optional() -> None:
    """get_anndata_module calls import_optional_module('anndata')."""
    fake_mod = types.ModuleType("anndata")
    with mock.patch(
        "recount3._utils.import_optional_module",
        return_value=fake_mod,
    ) as mock_import:
        result = _utils.get_anndata_module()

    assert result is fake_mod
    mock_import.assert_called_once_with("anndata")


def test_anndata_install_command_names_the_extra() -> None:
    """A missing anndata points at the extra, not a bare pip install."""
    message = _utils._format_optional_dependency_import_error("anndata")
    assert 'pip install "recount3[anndata]"' in message


def test_sparse_column_names_lists_only_sparse_columns() -> None:
    """Dense columns are not reported."""
    frame = pd.DataFrame({"dense": [1, 2]})
    frame["sparse"] = pd.arrays.SparseArray([0, 3])
    assert _utils.sparse_column_names(frame) == ["sparse"]


def test_sparse_column_names_empty_for_dense_frame() -> None:
    """A fully dense frame reports nothing."""
    frame = pd.DataFrame({"a": [1, 2], "b": [3.0, 4.0]})
    assert _utils.sparse_column_names(frame) == []


def test_densify_sparse_columns_converts_to_subtype() -> None:
    """Sparse columns become dense columns of their subtype."""
    frame = pd.DataFrame({"dense": [1, 2]})
    frame["sparse"] = pd.arrays.SparseArray([0, 3], dtype="int64")

    dense = _utils.densify_sparse_columns(frame)

    assert _utils.sparse_column_names(dense) == []
    assert dense["sparse"].dtype == "int64"
    assert dense["sparse"].tolist() == [0, 3]
    assert dense["dense"].tolist() == [1, 2]


def test_densify_sparse_columns_returns_dense_frame_unchanged() -> None:
    """A dense frame is returned as-is, without a copy."""
    frame = pd.DataFrame({"a": [1, 2]})
    assert _utils.densify_sparse_columns(frame) is frame


class _FakeAnnData:
    """Minimal stand-in exposing the obs/var frames the helpers touch."""

    def __init__(self, obs: pd.DataFrame, var: pd.DataFrame) -> None:
        self.obs = obs
        self.var = var


def test_normalize_anndata_casts_all_missing_object_columns() -> None:
    """An all-None object column becomes all-NaN float64."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"empty": [None, None]}),
        var=pd.DataFrame({"also_empty": [None, None]}),
    )

    cast = _utils.normalize_anndata_for_hdf5(adata)

    assert cast == ["obs.empty", "var.also_empty"]
    assert adata.obs["empty"].dtype == "float64"
    assert adata.obs["empty"].isna().all()
    assert adata.var["also_empty"].dtype == "float64"


def test_normalize_anndata_leaves_partly_populated_columns() -> None:
    """A column with any string still writes correctly, so it is untouched."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"mixed": pd.Series(["a", None], dtype=object)}),
        var=pd.DataFrame({"strings": ["x", "y"], "numbers": [1, 2]}),
    )

    assert _utils.normalize_anndata_for_hdf5(adata) == []
    assert adata.obs["mixed"].tolist() == ["a", None]
    assert adata.var["numbers"].dtype == "int64"


def test_normalize_anndata_ignores_empty_frames() -> None:
    """An empty object column is writable as-is and is left alone."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"nothing": pd.Series([], dtype=object)}),
        var=pd.DataFrame(),
    )
    assert _utils.normalize_anndata_for_hdf5(adata) == []


def test_hdf5_unsafe_column_names_finds_slashes_in_both_frames() -> None:
    """recount3 STAR QC fields are named after splice motifs."""
    adata = _FakeAnnData(
        obs=pd.DataFrame(
            {
                "recount_qc__star.number_of_splices:_gt/ag": [1],
                "clean": [2],
            }
        ),
        var=pd.DataFrame({"also/bad": [3]}),
    )

    assert _utils.hdf5_unsafe_column_names(adata) == [
        "obs.recount_qc__star.number_of_splices:_gt/ag",
        "var.also/bad",
    ]


def test_hdf5_unsafe_column_names_empty_when_all_safe() -> None:
    """Nothing is reported for a frame HDF5 can already write."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"clean": [1]}),
        var=pd.DataFrame({"also_clean": [2]}),
    )
    assert _utils.hdf5_unsafe_column_names(adata) == []


def test_sanitize_anndata_column_names_replaces_slashes() -> None:
    """Renames are applied in place and reported to the caller."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a/b": [1], "keep": [2]}),
        var=pd.DataFrame({"c/d/e": [3]}),
    )

    renames = _utils.sanitize_anndata_column_names(adata)

    assert renames == [("a/b", "a_b"), ("c/d/e", "c_d_e")]
    assert list(adata.obs.columns) == ["a_b", "keep"]
    assert list(adata.var.columns) == ["c_d_e"]
    assert adata.obs["a_b"].tolist() == [1]


def test_sanitize_anndata_column_names_noop_when_all_safe() -> None:
    """A frame with no slashes is left untouched."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"clean": [1]}), var=pd.DataFrame({"fine": [2]})
    )
    assert _utils.sanitize_anndata_column_names(adata) == []
    assert list(adata.obs.columns) == ["clean"]


def test_sanitize_anndata_column_names_refuses_to_merge_columns() -> None:
    """Renaming must not silently collapse two distinct fields."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a/b": [1], "a_b": [2]}), var=pd.DataFrame()
    )

    with pytest.raises(ValueError, match="already used by another column"):
        _utils.sanitize_anndata_column_names(adata)


def test_anndata_frames_returns_both_frames_in_order() -> None:
    """obs comes before var, so reported labels are stably ordered."""
    adata = _FakeAnnData(
        obs=pd.DataFrame({"a": [1]}), var=pd.DataFrame({"b": [2]})
    )

    frames = _utils._anndata_frames(adata)

    assert [name for name, _ in frames] == ["obs", "var"]
    assert list(frames[0][1].columns) == ["a"]


def test_anndata_frames_skips_absent_and_non_frame_attributes() -> None:
    """A partially formed object yields only the frame-shaped attributes."""

    class _NoVar:
        obs = pd.DataFrame({"a": [1]})

    assert [name for name, _ in _utils._anndata_frames(_NoVar())] == ["obs"]

    adata = _FakeAnnData(obs=pd.DataFrame({"a": [1]}), var=None)
    assert [name for name, _ in _utils._anndata_frames(adata)] == ["obs"]

    assert _utils._anndata_frames(object()) == []


def test_anndata_helpers_tolerate_a_missing_frame() -> None:
    """All three helpers no-op on the frame that is not there."""
    adata = _FakeAnnData(obs=pd.DataFrame({"empty": [None]}), var=None)

    assert _utils.normalize_anndata_for_hdf5(adata) == ["obs.empty"]
    assert _utils.hdf5_unsafe_column_names(adata) == []
    assert _utils.sanitize_anndata_column_names(adata) == []


def test_ensure_parquet_engine_tolerates_missing_pandas_internals() -> None:
    """Introspection must never block an otherwise working installation."""
    real_import = builtins.__import__

    def _fake_import(name: str, *args: Any, **kwargs: Any) -> Any:
        if name == "pandas.io.parquet":
            raise ImportError("pandas internals moved")
        return real_import(name, *args, **kwargs)

    with mock.patch("builtins.__import__", _fake_import):
        assert _utils.ensure_parquet_engine() == "auto"


def _fetch(
    root: pathlib.Path, url: str, *, refresh: bool = False
) -> pathlib.Path:
    return _utils._ensure_biocfilecache(
        url, root, lambda path: path.write_bytes(b"download"), refresh=refresh
    )


_REGISTRY_URL = "https://example.org/a.gz"


def _add_relative_record(
    root: pathlib.Path, url: str, source: pathlib.Path
) -> pathlib.Path:
    """Register ``source`` the way an R session would and return its payload."""
    module = pytest.importorskip("pybiocfilecache")
    with module.BiocFileCache(root) as cache:
        record = cache.add(rname=url, fpath=source, rtype="relative")
        return (
            pathlib.Path(cache.config.cache_dir) / record["rpath"]
        ).resolve()


def test_biocfilecache_path_reuses_a_registered_relative_entry(
    tmp_path: pathlib.Path,
) -> None:
    """An R-created record keeps its own destination instead of a hashed one."""
    root = tmp_path / "cache"
    source = tmp_path / "from-r.tsv.gz"
    source.write_bytes(b"R bytes")
    registered = _add_relative_record(root, _REGISTRY_URL, source)

    assert _utils._biocfilecache_path(_REGISTRY_URL, root) == registered


def test_biocfilecache_path_falls_back_to_the_native_destination(
    tmp_path: pathlib.Path,
) -> None:
    """An unregistered URL resolves to the hashed name inside the cache root."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"

    path = _utils._biocfilecache_path(_REGISTRY_URL, root)

    assert path.name == _utils._cache_key_for_url(_REGISTRY_URL)
    assert path.parent == root.resolve()


def test_biocfilecache_path_rejects_duplicate_entries_for_one_url(
    tmp_path: pathlib.Path,
) -> None:
    """Ambiguous R-created duplicate names cannot silently return wrong data."""
    module = pytest.importorskip("pybiocfilecache")
    resource_model = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"data")
    with module.BiocFileCache(root) as cache:
        for name in ("one", "two"):
            cache.add(rname=name, fpath=source, rtype="relative")
        with cache.get_session() as session:
            session.query(resource_model).update({"rname": _REGISTRY_URL})

    with pytest.raises(ValueError, match="Multiple BiocFileCache"):
        _utils._biocfilecache_path(_REGISTRY_URL, root)


def test_register_biocfilecache_keeps_web_validators_on_a_cache_hit(
    tmp_path: pathlib.Path,
) -> None:
    """A hit transfers nothing, so R's HTTP validators stay valid."""
    module = pytest.importorskip("pybiocfilecache")
    resource_model = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"web")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    with module.BiocFileCache(root) as cache:
        with cache.get_session() as session:
            row = session.query(resource_model).first()
            row.rtype = "web"
            row.fpath = _REGISTRY_URL
            row.etag = "remote-etag"

    assert _fetch(root, _REGISTRY_URL) == registered

    with contextlib.closing(sqlite3.connect(root / _utils._BFC_DB_NAME)) as db:
        assert (
            db.execute("SELECT etag FROM resource").fetchone()[0]
            == "remote-etag"
        )


def test_register_biocfilecache_clears_web_validators_after_a_transfer(
    tmp_path: pathlib.Path,
) -> None:
    """An unconditional transfer collects no validators, so stale ones go.

    The record itself stays a web record pointing at the remote URL, which is
    what an R session reads back.
    """
    module = pytest.importorskip("pybiocfilecache")
    resource_model = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"web")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    with module.BiocFileCache(root) as cache:
        with cache.get_session() as session:
            row = session.query(resource_model).first()
            row.rtype = "web"
            row.fpath = _REGISTRY_URL
            row.etag = "remote-etag"

    assert _fetch(root, _REGISTRY_URL, refresh=True) == registered

    with contextlib.closing(sqlite3.connect(root / _utils._BFC_DB_NAME)) as db:
        db.row_factory = sqlite3.Row
        row = db.execute("SELECT * FROM resource").fetchone()
    assert row["rtype"] == "web"
    assert row["fpath"] == _REGISTRY_URL
    assert row["etag"] is None
    assert row["last_modified_time"] is None


def test_register_biocfilecache_never_reuses_a_rid_after_removal(
    tmp_path: pathlib.Path,
) -> None:
    """Row ids follow the primary key, so a deletion cannot alias an old one."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"
    urls = [f"https://example.org/{index}.gz" for index in range(1, 5)]
    paths = []
    for url in urls[:3]:
        path = _utils._biocfilecache_path(url, root)
        path.write_bytes(url.encode())
        assert _fetch(root, url) == path
        paths.append(path)

    _utils._remove_biocfilecache_files(root, [paths[0], paths[2]])
    last = _utils._biocfilecache_path(urls[3], root)
    last.write_bytes(urls[3].encode())
    assert _fetch(root, urls[3]) == last

    with contextlib.closing(sqlite3.connect(root / _utils._BFC_DB_NAME)) as db:
        rows = db.execute("SELECT rid FROM resource ORDER BY id").fetchall()
    assert rows == [("BFC2",), ("BFC4",)]


def test_biocfilecache_uses_upstream_migrated_registry(
    tmp_path: pathlib.Path,
) -> None:
    """Keep legacy payloads and allocate IDs across the two cache clients."""
    module = pytest.importorskip("pybiocfilecache", minversion="0.8.1")
    database = tmp_path / _utils._BFC_DB_NAME
    urls = [f"https://example.org/{index}.gz" for index in range(1, 6)]
    access_time = "2000-01-01 00:00:00"
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executescript(_utils._BFC_SCHEMA.replace(" AUTOINCREMENT", ""))
        for index, url in enumerate(urls[:3], start=1):
            payload = tmp_path / f"file{index}.gz"
            payload.write_bytes(url.encode())
            db.execute(
                "INSERT INTO resource (rid, rname, access_time, rpath, rtype, "
                "fpath, last_modified_time, etag, expires) "
                "VALUES (?, ?, ?, ?, 'relative', ?, NULL, NULL, NULL)",
                (f"BFC{index}", url, access_time, payload.name, str(payload)),
            )

    with module.BiocFileCache(tmp_path) as cache:
        cache.remove(rid="BFC3")
        record = cache.add(rname=urls[3], fpath=tmp_path / "file1.gz")
        assert record["rid"] == "BFC4"
        record = cache.get(rname=urls[0], wait=False, update_access_time=False)
        assert record["rid"] == "BFC1"

    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute(
            "SELECT access_time FROM resource WHERE rid = 'BFC1'"
        ).fetchone() == (access_time,)
    assert _utils._biocfilecache_path(urls[0], tmp_path).read_bytes() == (
        urls[0].encode()
    )
    last = _fetch(tmp_path, urls[4])
    with module.BiocFileCache(tmp_path) as cache:
        last.unlink()
        record = cache.get(rname=urls[4], wait=False, update_access_time=False)
        assert record["rid"] == "BFC5"
        assert pathlib.Path(record["rpath"]) == last
    assert _fetch(tmp_path, urls[4]) == last
    assert last.read_bytes() == b"download"


def test_biocfilecache_paths_reports_payloads_deleted_outside_the_cache(
    tmp_path: pathlib.Path,
) -> None:
    """A registered row survives its payload so the file can be repaired."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"data")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    registered.unlink()

    assert _utils._biocfilecache_paths(root) == [registered]


def test_biocfilecache_paths_without_a_database_is_empty(
    tmp_path: pathlib.Path,
) -> None:
    """Listing an untouched cache must not create a database to answer."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"
    root.mkdir()

    assert _utils._biocfilecache_paths(root) == []
    assert list(root.iterdir()) == []


def test_remove_biocfilecache_files_drops_rows_and_native_payloads(
    tmp_path: pathlib.Path,
) -> None:
    """Selected rows and unregistered files go; unselected rows stay."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"data")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    kept = _add_relative_record(root, "https://example.org/b.gz", source)
    native = root / "unregistered"
    native.write_bytes(b"native")

    _utils._remove_biocfilecache_files(root, [registered, native])

    assert not registered.exists()
    assert not native.exists()
    assert kept.exists()
    assert _utils._biocfilecache_paths(root) == [kept]


def test_biocfilecache_rejects_an_unsupported_schema(
    tmp_path: pathlib.Path,
) -> None:
    """Opening a future schema does not overwrite its metadata."""
    pytest.importorskip("pybiocfilecache")
    _utils._biocfilecache_path(_REGISTRY_URL, tmp_path)
    database = tmp_path / _utils._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("UPDATE metadata SET value = 'future'")
    with pytest.raises(RuntimeError, match="Database version is not"):
        _utils._biocfilecache_path(_REGISTRY_URL, tmp_path)
    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute("SELECT value FROM metadata").fetchone() == (
            "future",
        )


@pytest.mark.parametrize("read_only_db", [False, True])
def test_biocfilecache_indexes_an_existing_registry_on_registration(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch, read_only_db: bool
) -> None:
    """Leave lookups free of index writes and build the index on registration."""
    source = tmp_path / "source.gz"
    source.write_bytes(b"cached")
    root = tmp_path / "cache"
    payload = _add_relative_record(root, _REGISTRY_URL, source)
    connect = sqlite3.connect

    def query_only(
        database: pathlib.Path, **kwargs: object
    ) -> sqlite3.Connection:
        db = connect(database, **kwargs)
        db.execute("PRAGMA query_only = ON")
        return db

    if read_only_db:
        monkeypatch.setattr(sqlite3, "connect", query_only)

    query = (
        "SELECT 1 FROM sqlite_master WHERE type = 'index' "
        "AND name = 'recount3_resource_rname'"
    )
    with _utils._biocfilecache_registry(root):
        assert _utils._biocfilecache_paths(root) == [payload]
        assert _utils._biocfilecache_path(_REGISTRY_URL, root) == payload
        with contextlib.closing(connect(root / _utils._BFC_DB_NAME)) as db:
            assert db.execute(query).fetchone() is None
        if read_only_db:
            with pytest.raises(sqlite3.OperationalError, match="readonly"):
                _fetch(root, _REGISTRY_URL)
        else:
            assert _fetch(root, _REGISTRY_URL) == payload
    with contextlib.closing(connect(root / _utils._BFC_DB_NAME)) as db:
        assert (db.execute(query).fetchone() is not None) == (not read_only_db)


def test_biocfilecache_recovers_an_unversioned_legacy_registry(
    tmp_path: pathlib.Path,
) -> None:
    """Restore a missing version row without replacing legacy resources."""
    source = tmp_path / "source.gz"
    source.write_bytes(b"cached")
    root = tmp_path / "cache"
    payload = _add_relative_record(root, _REGISTRY_URL, source)
    database = root / _utils._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("DELETE FROM metadata WHERE key = 'schema_version'")

    assert _utils._biocfilecache_path(_REGISTRY_URL, root) == payload
    assert payload.read_bytes() == b"cached"
    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute("SELECT value FROM metadata").fetchone() == (
            _utils._BFC_SCHEMA_VERSION,
        )


def test_cache_utils_can_load_without_fork_hooks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Load cache utilities on platforms that cannot register fork hooks."""
    monkeypatch.delattr(os, "register_at_fork", raising=False)
    utilities = runpy.run_path(_utils.__file__)
    assert utilities["_BFC_ACTIVE"] == {}


def test_cache_fork_hook_retains_only_open_connections(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reset inherited locks and keep an open connection out of child use."""
    pytest.importorskip("pybiocfilecache")
    active_lock = threading.Lock()
    path_lock_guard = threading.Lock()
    monkeypatch.setattr(_utils, "_BFC_ACTIVE_LOCK", active_lock)
    monkeypatch.setattr(_utils, "_PATH_LOCKS_GUARD", path_lock_guard)
    monkeypatch.setattr(_utils, "_BFC_ACTIVE", {})
    monkeypatch.setattr(_utils, "_PATH_LOCKS", weakref.WeakValueDictionary())
    monkeypatch.setattr(_utils, "_BFC_INHERITED_CONNECTIONS", [])

    with (
        _utils._biocfilecache_registry(tmp_path) as active,
        _utils._biocfilecache_registry(tmp_path / "idle"),
    ):
        assert active.lookup(_REGISTRY_URL) is None
        connection = active._connection
        payload = tmp_path / "payload"
        with _utils._path_lock_for_path(payload) as acquired:
            assert acquired
            _utils._reset_cache_locks_after_fork()
        assert not _utils._BFC_ACTIVE
        assert not _utils._PATH_LOCKS
        assert _utils._BFC_ACTIVE_LOCK is not active_lock
        assert _utils._PATH_LOCKS_GUARD is not path_lock_guard
        assert _utils._BFC_INHERITED_CONNECTIONS == [connection]
        assert connection.execute("SELECT 1").fetchone() == (1,)
    active.close()


def test_biocfilecache_read_only_unc_uri(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Pass UNC paths to SQLite through a URI with a local authority."""
    pytest.importorskip("pybiocfilecache")
    _utils._biocfilecache_path(_REGISTRY_URL, tmp_path)
    connect = mock.Mock(
        return_value=sqlite3.connect(tmp_path / _utils._BFC_DB_NAME)
    )
    monkeypatch.setattr(sqlite3, "connect", connect)
    monkeypatch.setattr(
        pathlib.Path,
        "as_uri",
        lambda path: "file://server/share/BiocFileCache.sqlite",
    )
    registry = _utils._BiocFileCacheRegistry(tmp_path)
    with contextlib.closing(registry._connect(read_only=True)) as db:
        assert db.execute("SELECT value FROM metadata").fetchone() == (
            _utils._BFC_SCHEMA_VERSION,
        )
    connect.assert_called_once_with(
        "file:////server/share/BiocFileCache.sqlite?mode=ro",
        uri=True,
        check_same_thread=False,
    )


@pytest.mark.parametrize(
    ("write", "error_number"), [(True, errno.EACCES), (False, errno.EIO)]
)
def test_biocfilecache_propagates_lock_errors_without_a_read_only_fallback(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    write: bool,
    error_number: int,
) -> None:
    """Surface failed writes and unexpected read lock errors."""
    pytest.importorskip("pybiocfilecache")
    lock = mock.Mock(side_effect=OSError(error_number, "lock failure"))
    monkeypatch.setattr(_utils, "_biocfilecache_file_lock", lock)
    with (
        _utils._biocfilecache_registry(tmp_path) as registry,
        pytest.raises(OSError, match="lock failure"),
        registry._database(write=write),
    ):
        pytest.fail("Opened a registry without acquiring its lock")
    lock.assert_called_once_with(tmp_path / _utils._BFC_LOCK_NAME, write=True)


def test_biocfilecache_propagates_an_unexpected_index_error(
    tmp_path: pathlib.Path,
) -> None:
    """Allow lookup and report an index creation failure on registration."""
    pytest.importorskip("pybiocfilecache")
    path = _utils._biocfilecache_path(_REGISTRY_URL, tmp_path)
    path.touch()
    with _utils._biocfilecache_registry(tmp_path) as registry:
        with registry._database(write=True) as db, db:
            db.execute("CREATE TABLE recount3_resource_rname (name TEXT)")
        assert _utils._biocfilecache_path(_REGISTRY_URL, tmp_path) == path
        with pytest.raises(sqlite3.OperationalError, match="already a table"):
            _fetch(tmp_path, _REGISTRY_URL)


@pytest.mark.parametrize("has_staged_file", [False, True])
def test_biocfilecache_verifies_the_payload_before_hashing(
    tmp_path: pathlib.Path, has_staged_file: bool
) -> None:
    """Retry a vanished cache hit and report a vanished staged download."""
    pytest.importorskip("pybiocfilecache")
    payload = tmp_path / "missing"
    with _utils._biocfilecache_registry(tmp_path) as registry:
        assert registry.lookup(_REGISTRY_URL) is None
        if has_staged_file:
            staged = tmp_path / "staged"
            with pytest.raises(FileNotFoundError):
                registry.register(_REGISTRY_URL, payload, None, staged=staged)
        else:
            assert not registry.register(_REGISTRY_URL, payload, None)


def test_biocfilecache_does_not_keep_a_download_over_a_changed_payload(
    tmp_path: pathlib.Path,
) -> None:
    """Preserve a newer payload when trying to retain an unregistered file."""
    pytest.importorskip("pybiocfilecache")
    payload = _fetch(tmp_path, _REGISTRY_URL)
    staged = tmp_path / "staged"
    staged.write_bytes(b"abandoned download")
    version = _utils._payload_version(payload)
    payload.write_bytes(b"newer payload")
    with _utils._biocfilecache_registry(tmp_path) as registry:
        previous = registry.lookup(_REGISTRY_URL)
        registry.keep_download(
            _REGISTRY_URL, payload, previous, version, staged
        )
    assert payload.read_bytes() == b"newer payload"
    assert staged.read_bytes() == b"abandoned download"


def test_cache_staging_files_excludes_non_staging_entries(
    tmp_path: pathlib.Path,
) -> None:
    """List files directly inside staging directories."""
    prefix = _utils._BFC_STAGING_PREFIX
    (tmp_path / (prefix + "file")).touch()
    directory = tmp_path / (prefix + "directory")
    directory.mkdir()
    (directory / "nested").mkdir()
    staged = directory / "staged"
    staged.touch()
    assert list(_utils._cache_staging_files(tmp_path)) == [staged]


@pytest.mark.skipif(
    "fork" not in multiprocessing.get_all_start_methods(),
    reason="requires the fork start method",
)
@pytest.mark.filterwarnings(
    "ignore:This process .* is multi-threaded, use of fork:DeprecationWarning"
)
def test_biocfilecache_forked_worker_uses_fresh_registry_and_payload_locks(
    tmp_path: pathlib.Path,
) -> None:
    """A child can use the same cache while the parent's locks are held."""
    pytest.importorskip("pybiocfilecache")
    payload = _fetch(tmp_path, _REGISTRY_URL)
    with _utils._biocfilecache_registry(tmp_path) as registry:
        assert registry.lookup(_REGISTRY_URL) is not None

        def fetch_in_child() -> None:
            with _utils._biocfilecache_registry(tmp_path) as child_registry:
                assert child_registry is not registry
                assert _fetch(tmp_path, _REGISTRY_URL) == payload

        child = multiprocessing.get_context("fork").Process(
            target=fetch_in_child
        )
        with registry._db_lock, _utils._path_lock_for_path(payload):
            child.start()
            try:
                child.join(5)
                assert child.exitcode == 0
            finally:
                if child.is_alive():
                    child.kill()
                    child.join()
                child.close()
        assert registry.lookup(_REGISTRY_URL) is not None


@pytest.mark.parametrize("failure", [None, errno.EDEADLK, errno.EBADF])
def test_biocfilecache_windows_lock_uses_r_byte(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch, failure: int | None
) -> None:
    """Lock byte zero and retry only when the Windows contention wait expires."""
    path = tmp_path / _utils._BFC_LOCK_NAME
    path.write_bytes(b"existing")
    fds = []

    def lock(fd: int, operation: int, length: int) -> None:
        assert operation == 17 and length == 1
        assert os.lseek(fd, 0, os.SEEK_CUR) == 0
        fds.append(fd)
        if failure is not None and len(fds) == 1:
            raise OSError(failure, "locking error")

    monkeypatch.setattr(_utils, "os", types.SimpleNamespace(name="nt"))
    monkeypatch.setitem(
        sys.modules, "msvcrt", types.SimpleNamespace(locking=lock, LK_LOCK=17)
    )
    if failure == errno.EBADF:
        with (
            pytest.raises(OSError, match="locking error"),
            _utils._biocfilecache_file_lock(path, write=False),
        ):
            pytest.fail("Acquired a lock with an invalid descriptor")
        assert len(fds) == 1
    else:
        with _utils._biocfilecache_file_lock(path, write=False):
            assert os.fstat(fds[0]).st_size == 8
        assert len(fds) == (2 if failure else 1)
    with pytest.raises(OSError):
        os.fstat(fds[0])


@pytest.mark.parametrize("split_batch", [False, True])
def test_biocfilecache_batches_writes_and_isolates_failed_registrations(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    split_batch: bool,
) -> None:
    """Reject a single registration while committing the rest of the batch."""
    pytest.importorskip("pybiocfilecache")
    database = tmp_path / _utils._BFC_DB_NAME
    urls = [f"https://example.org/{i}" for i in range(3)]
    _utils._biocfilecache_path(urls[0], tmp_path)
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executescript("""
            CREATE TRIGGER reject_fixture BEFORE UPDATE OF rid ON resource
            WHEN NEW.rname = 'https://example.org/1'
            BEGIN SELECT RAISE(ABORT, 'fixture rejected'); END;
            """)

    barrier = threading.Barrier(3, timeout=5)
    monkeypatch.setattr(_utils, "_BFC_BATCH_WAIT", 5)
    if split_batch:
        monkeypatch.setattr(_utils, "_BFC_BATCH_SIZE", 2)
        monkeypatch.setattr(
            _utils._BiocFileCacheRegistry,
            "_batch_ready",
            lambda registry: len(registry._pending) == 3,
        )

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"transferred")
        barrier.wait()

    with futures.ThreadPoolExecutor(3) as pool:
        pending = [
            pool.submit(
                _utils._ensure_biocfilecache,
                url,
                tmp_path,
                transfer,
                refresh=False,
            )
            for url in urls
        ]
        assert pending[0].exception(timeout=10) is None
        with pytest.raises(sqlite3.IntegrityError, match="fixture rejected"):
            pending[1].result(timeout=10)
        assert pending[2].exception(timeout=10) is None
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        rows = db.execute(
            "SELECT rname FROM resource ORDER BY rname"
        ).fetchall()
        assert rows == [(urls[0],), (urls[2],)]
        db.execute("DROP TRIGGER reject_fixture")
    monkeypatch.undo()
    for url in urls:
        transfer = mock.Mock()
        path = _utils._ensure_biocfilecache(
            url, tmp_path, transfer, refresh=False
        )
        assert path.read_bytes() == b"transferred"
        transfer.assert_not_called()
    assert len(_utils._biocfilecache_paths(tmp_path)) == 3
    assert not _utils._BFC_ACTIVE


def test_biocfilecache_failed_publish_preserves_other_web_refreshes(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A filesystem error rolls back validators only for the blocked path."""
    pytest.importorskip("pybiocfilecache")
    urls = [f"https://example.org/{name}.gz" for name in ("good", "blocked")]
    good, blocked = tmp_path / "good.gz", tmp_path / "blocked.gz"
    good.write_bytes(b"original")
    blocked.mkdir()
    _utils._biocfilecache_path(urls[0], tmp_path)
    database = tmp_path / _utils._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executemany(
            """INSERT INTO resource (rname, rpath, rtype, etag)
            VALUES (?, ?, 'web', 'original')""",
            zip(urls, [good.name, blocked.name], strict=True),
        )

    barrier = threading.Barrier(2, timeout=5)
    monkeypatch.setattr(_utils, "_BFC_BATCH_WAIT", 5)

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"refreshed")
        barrier.wait()

    with futures.ThreadPoolExecutor(2) as pool:
        ready, failing = [
            pool.submit(
                _utils._ensure_biocfilecache,
                url,
                tmp_path,
                transfer,
                refresh=True,
            )
            for url in urls
        ]
        assert ready.result(timeout=10) == good
        with pytest.raises(errors.DownloadError, match="Failed to publish"):
            failing.result(timeout=10)

    assert good.read_bytes() == b"refreshed"
    assert blocked.is_dir()
    with contextlib.closing(sqlite3.connect(database)) as db:
        rows = db.execute("SELECT etag FROM resource ORDER BY id").fetchall()
        assert rows == [(None,), ("original",)]


@pytest.mark.parametrize(
    ("previous", "split_batch"),
    [("missing", False), ("file", False), ("copy", False), ("file", True)],
)
def test_biocfilecache_batch_rollback_restores_prior_payloads(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    previous: str,
    split_batch: bool,
) -> None:
    """A SQLite rollback restores publications from the failed transaction."""
    pytest.importorskip("pybiocfilecache")
    urls = [f"https://example.org/{name}.gz" for name in ("first", "second")]
    first, second = tmp_path / "first.gz", tmp_path / "second.gz"
    if previous != "missing":
        first.write_bytes(b"original")
    second.write_bytes(b"original")
    if previous == "copy":
        monkeypatch.setattr(
            os, "link", mock.Mock(side_effect=OSError(errno.ENOTSUP, "link"))
        )
    _utils._biocfilecache_path(urls[0], tmp_path)
    database = tmp_path / _utils._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executemany(
            """INSERT INTO resource (rname, rpath, rtype, etag)
            VALUES (?, ?, 'web', 'original')""",
            zip(urls, [first.name, second.name], strict=True),
        )
        db.executescript("""
            CREATE TRIGGER abort_batch BEFORE UPDATE OF etag ON resource
            WHEN OLD.rname = 'https://example.org/second.gz'
            BEGIN SELECT RAISE(ROLLBACK, 'batch rolled back'); END;
            """)

    first_enqueued = threading.Event()
    second_started = threading.Event()

    def ready(registry):
        first_enqueued.set()
        return len(registry._pending) == 2

    def transfer_first(path):
        assert second_started.wait(5)
        path.write_bytes(b"refreshed")

    def transfer_second(path):
        second_started.set()
        assert first_enqueued.wait(5)
        path.write_bytes(b"refreshed")

    monkeypatch.setattr(_utils, "_BFC_BATCH_WAIT", 5)
    if split_batch:
        monkeypatch.setattr(_utils, "_BFC_BATCH_SIZE", 1)
    monkeypatch.setattr(_utils._BiocFileCacheRegistry, "_batch_ready", ready)
    with futures.ThreadPoolExecutor(2) as pool:
        pending = [
            pool.submit(
                _utils._ensure_biocfilecache,
                url,
                tmp_path,
                transfer,
                refresh=True,
            )
            for url, transfer in zip(
                urls, [transfer_first, transfer_second], strict=True
            )
        ]
        if split_batch:
            assert pending[0].result(timeout=10) == first
        for request in pending[1 if split_batch else 0 :]:
            with pytest.raises(
                sqlite3.IntegrityError, match="batch rolled back"
            ):
                request.result(timeout=10)

    if split_batch:
        assert first.read_bytes() == b"refreshed"
    elif previous == "missing":
        assert not first.exists()
    else:
        assert first.read_bytes() == b"original"
    assert second.read_bytes() == b"original"
    assert not list(tmp_path.glob(_utils._BFC_STAGING_PREFIX + "*"))
    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute(
            "SELECT etag FROM resource ORDER BY id"
        ).fetchall() == [
            (None if split_batch else "original",),
            ("original",),
        ]


def test_biocfilecache_batch_rollback_restores_a_symlink(
    tmp_path: pathlib.Path,
) -> None:
    """Restoring an overwritten cache path preserves the symlink itself."""
    original = tmp_path / "original"
    original.write_bytes(b"original")
    path = tmp_path / "payload"
    path.symlink_to(original.name)
    staged = tmp_path / "staged"
    staged.write_bytes(b"refreshed")

    with contextlib.ExitStack() as undo:
        _utils._BiocFileCacheRegistry._publish(
            _REGISTRY_URL, staged, path, undo
        )
        assert path.read_bytes() == b"refreshed"

    assert path.readlink() == pathlib.Path(original.name)
    assert path.read_bytes() == b"original"


@pytest.mark.parametrize("refresh", [False, True])
def test_biocfilecache_checksum_matches_payload_after_concurrent_replace(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch, refresh: bool
) -> None:
    """Replace the destination after hashing and before taking the DB lock."""
    pytest.importorskip("pybiocfilecache")
    path = _fetch(tmp_path, _REGISTRY_URL)
    competing = tmp_path / "competing"
    competing.write_bytes(b"other process")
    commit = _utils._BiocFileCacheRegistry._commit

    def replace_then_commit(registry, batch):
        if competing.exists():
            competing.replace(path)
        commit(registry, batch)

    def transfer(destination: pathlib.Path) -> None:
        assert refresh
        destination.write_bytes(b"refreshed")

    monkeypatch.setattr(
        _utils._BiocFileCacheRegistry, "_commit", replace_then_commit
    )
    assert (
        _utils._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=refresh
        )
        == path
    )
    expected = b"refreshed" if refresh else b"other process"
    assert path.read_bytes() == expected
    with contextlib.closing(
        sqlite3.connect(tmp_path / _utils._BFC_DB_NAME)
    ) as db:
        assert db.execute("SELECT etag FROM resource").fetchone() == (
            hashlib.md5(expected).hexdigest(),
        )


def test_biocfilecache_warm_registration_tolerates_output_hardlinks(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Adding an output hardlink after hashing leaves the checksum valid."""
    pytest.importorskip("pybiocfilecache")
    path = _fetch(tmp_path, _REGISTRY_URL)
    commit = _utils._BiocFileCacheRegistry._commit
    links = []

    def link_then_commit(registry, batch):
        link = tmp_path / f"output-{len(links)}"
        os.link(path, link)
        links.append(link)
        commit(registry, batch)

    monkeypatch.setattr(
        _utils._BiocFileCacheRegistry, "_commit", link_then_commit
    )
    assert _fetch(tmp_path, _REGISTRY_URL) == path
    assert len(links) == 1
    assert links[0].samefile(path)


def test_biocfilecache_adopts_an_entry_registered_during_a_transfer(
    tmp_path: pathlib.Path,
) -> None:
    """A newly registered R destination wins over the native fallback."""
    pytest.importorskip("pybiocfilecache")
    other = tmp_path / "registered.gz"

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"native")
        other.write_bytes(b"from R")
        with (
            contextlib.closing(
                sqlite3.connect(tmp_path / _utils._BFC_DB_NAME)
            ) as db,
            db,
        ):
            db.execute(
                """INSERT INTO resource (rname, rpath, rtype, fpath)
                VALUES (?, ?, 'web', ?)""",
                (_REGISTRY_URL, other.name, _REGISTRY_URL),
            )

    assert (
        _utils._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=False
        )
        == other
    )
    assert other.read_bytes() == b"from R"
    _utils._remove_biocfilecache_files(tmp_path, [other])
    fallback = tmp_path / _utils._cache_key_for_url(_REGISTRY_URL)
    assert not fallback.exists()
    assert _fetch(tmp_path, _REGISTRY_URL) == fallback
    assert fallback.read_bytes() == b"download"


def test_biocfilecache_rechecksums_when_a_web_entry_becomes_local(
    tmp_path: pathlib.Path,
) -> None:
    """A changed type triggers another lookup before a checksum can be saved."""
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"web")
    path = _add_relative_record(root, _REGISTRY_URL, source)
    database = root / _utils._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("UPDATE resource SET rtype = 'web'")

    def transfer(destination: pathlib.Path) -> None:
        destination.write_bytes(b"download")
        with contextlib.closing(sqlite3.connect(database)) as db, db:
            db.execute("UPDATE resource SET rtype = 'local'")

    assert (
        _utils._ensure_biocfilecache(
            _REGISTRY_URL, root, transfer, refresh=True
        )
        == path
    )
    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute("SELECT rtype, etag FROM resource").fetchone() == (
            "local",
            hashlib.md5(b"download").hexdigest(),
        )


def test_biocfilecache_duplicate_discovered_before_commit(
    tmp_path: pathlib.Path,
) -> None:
    """A duplicate added during transfer still surfaces the ambiguity."""
    pytest.importorskip("pybiocfilecache")

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"download")
        with (
            contextlib.closing(
                sqlite3.connect(tmp_path / _utils._BFC_DB_NAME)
            ) as db,
            db,
        ):
            db.executemany(
                "INSERT INTO resource (rname) VALUES (?)",
                [(_REGISTRY_URL,), (_REGISTRY_URL,)],
            )

    with pytest.raises(ValueError, match="Multiple BiocFileCache"):
        _utils._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=False
        )


def test_biocfilecache_reports_a_continuously_changing_entry(
    tmp_path: pathlib.Path,
) -> None:
    """A conflicting registry stays bounded by a small number of attempts."""
    pytest.importorskip("pybiocfilecache")
    with (
        mock.patch.object(
            _utils._BiocFileCacheRegistry, "register", return_value=False
        ) as register,
        pytest.raises(RuntimeError, match="entry changed during download"),
    ):
        _fetch(tmp_path, _REGISTRY_URL)
    assert register.call_count == 3


# ===========================================================================
# AnnData metadata conversion
# ===========================================================================


class _FakeNamedList:
    """Stand-in for biocutils.NamedList: keyed, but not a mutable mapping."""

    def __init__(self, mapping: dict[str, object] | None) -> None:
        self._mapping = mapping

    def get_names(self) -> list[str] | None:
        return None if self._mapping is None else list(self._mapping)

    def as_dict(self) -> dict[str, object]:
        if self._mapping is None:
            raise TypeError("'NoneType' object is not iterable")
        return dict(self._mapping)


class _FakeExperiment:
    """Minimal experiment exposing the two methods the converter needs."""

    def __init__(self, metadata: object) -> None:
        self._metadata = metadata
        self.anndata = types.SimpleNamespace(uns={"replaced": True})

    def get_metadata(self) -> object:
        return self._metadata

    def set_metadata(self, metadata: object) -> _FakeExperiment:
        # BiocPy returns a copy by default; the original must be untouched.
        return _FakeExperiment(metadata)

    def to_anndata(self) -> types.SimpleNamespace:
        return self.anndata


def test_experiment_metadata_as_dict_unwraps_namedlist() -> None:
    """A NamedList becomes the plain dict AnnData requires for uns."""
    experiment = _FakeExperiment(_FakeNamedList({"project": "SRP009615"}))

    assert _utils.experiment_metadata_as_dict(experiment) == {
        "project": "SRP009615"
    }


def test_experiment_metadata_as_dict_rebuilds_tuples_as_lists() -> None:
    """h5py has no writer for a tuple, so nested tuples become lists."""
    experiment = _FakeExperiment(
        _FakeNamedList(
            {
                "metadata_columns": {"qc__a": ("qc", "a")},
                "resource_urls": ("u1", "u2"),
            }
        )
    )

    converted = _utils.experiment_metadata_as_dict(experiment)

    assert converted["metadata_columns"] == {"qc__a": ["qc", "a"]}
    assert converted["resource_urls"] == ["u1", "u2"]


def test_experiment_metadata_as_dict_handles_unnamed_namedlist() -> None:
    """BiocPy represents 'no metadata' as a NamedList whose as_dict raises."""
    experiment = _FakeExperiment(_FakeNamedList(None))

    assert _utils.experiment_metadata_as_dict(experiment) == {}


def test_experiment_metadata_as_dict_unwraps_a_nested_namedlist() -> None:
    """BiocPy accepts a NamedList as a metadata value, not just at the top."""
    experiment = _FakeExperiment(
        _FakeNamedList({"origin": _FakeNamedList({"table": "recount_qc"})})
    )

    assert _utils.experiment_metadata_as_dict(experiment) == {
        "origin": {"table": "recount_qc"}
    }


def test_experiment_metadata_as_dict_accepts_a_plain_dict() -> None:
    """get_metadata() need not return a NamedList for the result to be usable."""
    experiment = _FakeExperiment({"project": "SRP009615", "urls": ("a", "b")})

    assert _utils.experiment_metadata_as_dict(experiment) == {
        "project": "SRP009615",
        "urls": ["a", "b"],
    }


def test_experiment_metadata_as_dict_handles_missing_metadata() -> None:
    assert _utils.experiment_metadata_as_dict(_FakeExperiment(None)) == {}


def test_experiment_to_anndata_assigns_converted_uns() -> None:
    """uns is assigned after construction, never passed through BiocPy."""
    experiment = _FakeExperiment(_FakeNamedList({"project": "SRP009615"}))

    adata = _utils.experiment_to_anndata(experiment)

    assert adata.uns == {"project": "SRP009615"}
    # The source experiment keeps its own metadata representation.
    assert isinstance(experiment.get_metadata(), _FakeNamedList)


def test_hdf5_unsafe_uns_keys_reports_nested_slashed_keys() -> None:
    """uns becomes an HDF5 group tree, so '/' breaks nested keys too."""
    adata = types.SimpleNamespace(
        uns={
            "project": "SRP009615",
            "metadata_columns": {
                "qc__star.splices:_gt/ag": ["qc", "star.splices:_gt/ag"],
                "qc__clean": ["qc", "clean"],
            },
        }
    )

    assert _utils.hdf5_unsafe_uns_keys(adata) == [
        "uns.metadata_columns.qc__star.splices:_gt/ag"
    ]


def test_hdf5_unsafe_uns_keys_ignores_safe_metadata() -> None:
    adata = types.SimpleNamespace(uns={"project": "SRP009615"})

    assert _utils.hdf5_unsafe_uns_keys(adata) == []


def test_sanitize_anndata_uns_keys_renames_in_place() -> None:
    """The value keeps the unsanitized name, so provenance is not lost."""
    adata = types.SimpleNamespace(
        uns={
            "metadata_columns": {
                "qc__star.splices:_gt/ag": ["qc", "star.splices:_gt/ag"],
            }
        }
    )

    renames = _utils.sanitize_anndata_uns_keys(adata)

    assert renames == [("qc__star.splices:_gt/ag", "qc__star.splices:_gt_ag")]
    columns = adata.uns["metadata_columns"]
    assert list(columns) == ["qc__star.splices:_gt_ag"]
    assert columns["qc__star.splices:_gt_ag"] == [
        "qc",
        "star.splices:_gt/ag",
    ]


def test_sanitize_anndata_uns_keys_refuses_to_merge_entries() -> None:
    """Renaming onto an existing key would silently lose one of the two."""
    adata = types.SimpleNamespace(
        uns={"metadata_columns": {"a/b": ["t", "a/b"], "a_b": ["t", "a_b"]}}
    )

    with pytest.raises(ValueError, match="would merge two distinct entries"):
        _utils.sanitize_anndata_uns_keys(adata)


def test_sanitize_anndata_uns_keys_tolerates_missing_uns() -> None:
    assert _utils.sanitize_anndata_uns_keys(types.SimpleNamespace()) == []
