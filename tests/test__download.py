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

from collections.abc import Iterator
import http.server
import io
import pathlib
import socketserver
import ssl
import threading
from unittest import mock
import urllib.error
import zipfile

import pytest

from recount3 import _download
from recount3 import _filesystem
from recount3 import errors
from tests import _helpers

_EXON_GZ = (
    _helpers.MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "exon_sums"
    / "65"
    / "SRP014565"
    / "sra.exon_sums.SRP014565.G026.gz"
)

_STREAM_DOWNLOAD_OPTIONS = {
    "chunk_size": 512,
    "timeout": 30,
    "insecure_ssl": False,
    "user_agent": "test",
    "attempts": 1,
}

_SELF_SIGNED_PEM = """\
-----BEGIN PRIVATE KEY-----
MIGHAgEAMBMGByqGSM49AgEGCCqGSM49AwEHBG0wawIBAQQg1WA7MDgUrmNLuUCe
jDy4ufleU8OCA0gh4IhcT9fTkbGhRANCAAQOjlM9GnILY65h032Eaj8fJCGBOFRk
4Pz6PpvZ2D08iAXlawkopgQ9j+1bsZu08ylsLW8UiKl1d8TQEPTePaJE
-----END PRIVATE KEY-----
-----BEGIN CERTIFICATE-----
MIIBnDCCAUGgAwIBAgIUX5YP84ZNoUIX+gwAeWKgla5cISIwCgYIKoZIzj0EAwIw
FDESMBAGA1UEAwwJbG9jYWxob3N0MCAXDTI2MTIyNDE1MjQxOFoYDzIxMjYxMTMw
MTUyNDE4WjAUMRIwEAYDVQQDDAlsb2NhbGhvc3QwWTATBgcqhkjOPQIBBggqhkjO
PQMBBwNCAAQOjlM9GnILY65h032Eaj8fJCGBOFRk4Pz6PpvZ2D08iAXlawkopgQ9
j+1bsZu08ylsLW8UiKl1d8TQEPTePaJEo28wbTAdBgNVHQ4EFgQUayAqP5ObPENd
NGtvxsQLt4Qf+14wHwYDVR0jBBgwFoAUayAqP5ObPENdNGtvxsQLt4Qf+14wDwYD
VR0TAQH/BAUwAwEB/zAaBgNVHREEEzARgglsb2NhbGhvc3SHBH8AAAEwCgYIKoZI
zj0EAwIDSQAwRgIhAJhnvxjdmwL1bV55AMfeB+mU2PYgKkfk2wOi8Tfobc+BAiEA
6NI6Wtth8mr34ZgECQs7i67hcoP92S4fBz/4/cFUDYc=
-----END CERTIFICATE-----
"""


class _BodyHandler(http.server.BaseHTTPRequestHandler):
    """Answer every GET request with a fixed body."""

    def do_GET(self) -> None:
        self.send_response(200)
        self.end_headers()
        self.wfile.write(b"body")

    def log_message(self, *args: object) -> None:
        """Keep request logs out of the test output."""


@pytest.fixture()
def self_signed_url(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> Iterator[str]:
    """Yield the URL of a local HTTPS server with a self-signed certificate."""
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    pem_path = tmp_path / "localhost.pem"
    pem_path.write_text(_SELF_SIGNED_PEM)
    context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    context.load_cert_chain(pem_path)

    with socketserver.TCPServer(("127.0.0.1", 0), _BodyHandler) as server:
        server.socket = context.wrap_socket(server.socket, server_side=True)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        yield f"https://127.0.0.1:{server.server_address[1]}/file"
        server.shutdown()
        thread.join()


def _assert_zip_member(
    zip_path: pathlib.Path, member: str, content: bytes
) -> None:
    with zipfile.ZipFile(zip_path) as archive:
        assert archive.read(member) == content


def test_zip_lock_for_path_creates_lock(tmp_path: pathlib.Path) -> None:
    """A new ZIP path gets its own _WeakRefLock."""
    zip_path = tmp_path / "archive.zip"
    lock = _download._zip_lock_for_path(zip_path)
    assert isinstance(
        lock,
        _filesystem._WeakRefLock,
    )


def test_zip_lock_for_path_reuses_lock(tmp_path: pathlib.Path) -> None:
    """The same ZIP path always returns the identical lock object."""
    zip_path = tmp_path / "archive.zip"
    lock_a = _download._zip_lock_for_path(zip_path)
    lock_b = _download._zip_lock_for_path(zip_path)
    assert lock_a is lock_b


def test_zip_lock_for_path_different_paths(tmp_path: pathlib.Path) -> None:
    """Different ZIP paths produce independent lock objects."""
    lock_a = _download._zip_lock_for_path(tmp_path / "a.zip")
    lock_b = _download._zip_lock_for_path(tmp_path / "b.zip")
    assert lock_a is not lock_b


def test_ssl_insecure_context_disables_verification() -> None:
    """_ssl_insecure_context returns a context with verification off."""
    ctx = _download._ssl_insecure_context()
    assert isinstance(ctx, ssl.SSLContext)
    assert not ctx.check_hostname
    assert ctx.verify_mode == ssl.CERT_NONE


def test_http_open_raises_on_empty_url() -> None:
    """http_open raises ValueError for an empty URL."""
    with pytest.raises(ValueError, match="Empty URL"):
        _download.http_open(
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
    response = io.BytesIO(b"body")
    opener = mock.MagicMock()
    opener.open.return_value = response

    monkeypatch.setattr(
        _download.urllib.request,
        "build_opener",
        mock.Mock(return_value=opener),
    )

    result = _download.http_open(
        "http://example.com/file",
        timeout=5,
        headers=None,
        insecure_ssl=False,
        user_agent="recount3-test/1.0",
    )

    assert result is response
    req = opener.open.call_args[0][0]
    assert req.get_header("User-agent") == "recount3-test/1.0"


def test_http_open_merges_extra_headers_skips_none(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Extra headers are merged; None-valued entries are dropped."""
    response = io.BytesIO(b"")
    opener = mock.MagicMock()
    opener.open.return_value = response
    monkeypatch.setattr(
        _download.urllib.request,
        "build_opener",
        mock.Mock(return_value=opener),
    )

    _download.http_open(
        "http://example.com/x",
        timeout=5,
        headers={
            "X-Custom": "yes",
            "X-Skip": None,  # type: ignore[dict-item]
        },
        insecure_ssl=False,
        user_agent="ua",
    )

    req = opener.open.call_args[0][0]
    assert req.get_header("X-custom") == "yes"
    assert req.get_header("X-skip") is None


def test_http_open_rejects_self_signed_certificate(
    self_signed_url: str,
) -> None:
    """insecure_ssl=False refuses a certificate that cannot be verified."""
    with pytest.raises(urllib.error.URLError) as raised:
        _download.http_open(
            self_signed_url,
            timeout=5,
            headers=None,
            insecure_ssl=False,
            user_agent="ua",
        )
    assert isinstance(raised.value.reason, ssl.SSLCertVerificationError)


def test_http_open_insecure_ssl_accepts_self_signed_certificate(
    self_signed_url: str,
) -> None:
    """insecure_ssl=True reads from a server with an unverified certificate."""
    with _download.http_open(
        self_signed_url,
        timeout=5,
        headers=None,
        insecure_ssl=True,
        user_agent="ua",
    ) as response:
        assert response.read() == b"body"


def test_with_retries_success_first_attempt() -> None:
    """with_retries returns immediately when func succeeds."""
    result = _download.with_retries(lambda: 42, attempts=3)
    assert result == 42


def test_with_retries_retries_after_url_error(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """with_retries retries on URLError and returns on success."""
    monkeypatch.setattr(_download.time, "sleep", mock.Mock())
    call_count = 0

    def _flaky() -> str:
        nonlocal call_count
        call_count += 1
        if call_count == 1:
            raise urllib.error.URLError("temporary failure")
        return "ok"

    result = _download.with_retries(_flaky, attempts=2)
    assert result == "ok"
    assert call_count == 2
    _download.time.sleep.assert_called_once()  # type: ignore[attr-defined]


def test_with_retries_all_attempts_exhausted_reraises(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """with_retries re-raises the last exception after all attempts."""
    monkeypatch.setattr(_download.time, "sleep", mock.Mock())
    with pytest.raises(urllib.error.URLError, match="always fails"):
        _download.with_retries(
            mock.Mock(side_effect=urllib.error.URLError("always fails")),
            attempts=2,
        )


def test_with_retries_zero_attempts_treated_as_one(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """attempts<=0 is coerced to 1 via max(1, attempts)."""
    monkeypatch.setattr(_download.time, "sleep", mock.Mock())
    called: list[int] = []

    def _func() -> None:
        called.append(1)
        raise urllib.error.URLError("fail")

    with pytest.raises(urllib.error.URLError):
        _download.with_retries(_func, attempts=0)

    assert len(called) == 1


def test_with_retries_non_retryable_propagates_immediately() -> None:
    """A ValueError (not retryable) propagates on the first attempt."""
    calls: list[int] = []

    def _func() -> None:
        calls.append(1)
        raise ValueError("not retryable")

    with pytest.raises(ValueError, match="not retryable"):
        _download.with_retries(_func, attempts=5)

    assert len(calls) == 1


def test_with_retries_sleeps_between_but_not_after_last(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Sleep fires between attempts but NOT after the final failure."""
    sleep = mock.Mock()
    monkeypatch.setattr(_download.time, "sleep", sleep)

    with pytest.raises(ConnectionError):
        _download.with_retries(
            mock.Mock(side_effect=ConnectionError("down")),
            attempts=3,
            base_sleep=0.1,
        )

    # 3 attempts, 2 sleeps.
    assert sleep.call_count == 2


def test_stream_copy_empty_source_returns_zero() -> None:
    """_stream_copy returns 0 bytes for an empty source."""
    src = io.BytesIO(b"")
    dst = io.BytesIO()
    n = _download._stream_copy(src, dst, chunk_size=1024)
    assert n == 0
    assert dst.getvalue() == b""


def test_stream_copy_single_chunk(tmp_path: pathlib.Path) -> None:
    """_stream_copy copies data smaller than one chunk correctly."""
    data = _helpers.GENE_GTF_GZ.read_bytes()
    src = io.BytesIO(data)
    dst = io.BytesIO()
    n = _download._stream_copy(src, dst, chunk_size=len(data) + 1)
    assert n == len(data)
    assert dst.getvalue() == data


def test_stream_copy_multiple_chunks(tmp_path: pathlib.Path) -> None:
    """_stream_copy reassembles data spread over many small chunks."""
    data = _EXON_GZ.read_bytes()
    src = io.BytesIO(data)
    dst = io.BytesIO()
    n = _download._stream_copy(src, dst, chunk_size=64)
    assert n == len(data)
    assert dst.getvalue() == data


def test_stream_copy_returns_total_byte_count() -> None:
    """Return value exactly equals the number of bytes copied."""
    payload = b"x" * 500
    assert (
        _download._stream_copy(
            io.BytesIO(payload), io.BytesIO(), chunk_size=128
        )
        == 500
    )


def test_download_to_file_success(tmp_path: pathlib.Path) -> None:
    """download_to_file writes URL content to the output path."""
    content = _helpers.GENE_GTF_GZ.read_bytes()
    output_path = tmp_path / "output.gtf.gz"

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        _download.download_to_file(
            "http://example.com/file.gtf.gz",
            output_path,
            chunk_size=512,
            timeout=30,
            insecure_ssl=False,
            user_agent="test",
            attempts=1,
        )

    assert output_path.read_bytes() == content


def test_download_to_file_raises_download_error_on_network_failure(
    tmp_path: pathlib.Path,
) -> None:
    """A network error is wrapped and re-raised as DownloadError."""
    with mock.patch(
        "recount3._download.http_open",
        side_effect=urllib.error.URLError("connection refused"),
    ):
        with pytest.raises(errors.DownloadError):
            _download.download_to_file(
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
    content = _helpers.GENE_GTF_GZ.read_bytes()
    output_path = tmp_path / "output.gtf.gz"

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("disk full")),
    )

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _download.download_to_file(
                "http://example.com/file.gtf.gz",
                output_path,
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
    output_path = tmp_path / "output.gtf.gz"

    with mock.patch(
        "recount3._download.http_open",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(errors.DownloadError):
            _download.download_to_file(
                "http://example.com/file.gtf.gz",
                output_path,
                chunk_size=512,
                timeout=30,
                insecure_ssl=False,
                user_agent="test",
                attempts=1,
            )

    assert not output_path.exists()


def test_download_to_file_tmp_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError during tmp unlink in finally is silently ignored."""
    content = b"data"
    output_path = tmp_path / "out"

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
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _download.download_to_file(
                "http://example.com/f",
                output_path,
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
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "data/gene.gtf.gz", overwrite=False
    )
    assert zip_path.exists()
    with zipfile.ZipFile(zip_path, "r") as archive:
        assert "data/gene.gtf.gz" in archive.namelist()


def test_write_or_replace_in_zip_appends_new_member(
    tmp_path: pathlib.Path,
) -> None:
    """A new member is appended to an existing ZIP."""
    zip_path = tmp_path / "archive.zip"
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "gene.gtf.gz", overwrite=False
    )
    _download._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "exon.gz", overwrite=False
    )
    with zipfile.ZipFile(zip_path, "r") as archive:
        names = archive.namelist()
    assert "gene.gtf.gz" in names
    assert "exon.gz" in names


def test_write_or_replace_in_zip_noop_when_exists_no_overwrite(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False is a no-op when the member already exists."""
    zip_path = tmp_path / "archive.zip"
    original = _helpers.GENE_GTF_GZ.read_bytes()
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "member.gz", overwrite=False
    )
    _download._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "member.gz", overwrite=False
    )
    with zipfile.ZipFile(zip_path, "r") as archive:
        content = archive.read("member.gz")
    assert content == original


def test_write_or_replace_in_zip_overwrites_existing_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=True replaces the existing member without duplicates."""
    zip_path = tmp_path / "archive.zip"
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "member.gz", overwrite=False
    )
    _download._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "member.gz", overwrite=True
    )
    with zipfile.ZipFile(zip_path, "r") as archive:
        names = archive.namelist()
        content = archive.read("member.gz")
    assert names.count("member.gz") == 1
    assert content == _EXON_GZ.read_bytes()


def test_write_or_replace_in_zip_invalid_zip_raises_download_error(
    tmp_path: pathlib.Path,
) -> None:
    """A non-ZIP file at zip_path raises DownloadError."""
    zip_path = tmp_path / "bad.zip"
    zip_path.write_bytes(b"not a zip file at all")
    with pytest.raises(errors.DownloadError, match="not a valid ZIP"):
        _download._write_or_replace_in_zip(
            zip_path, _helpers.GENE_GTF_GZ, "member.gz", overwrite=False
        )


def test_write_or_replace_in_zip_preserves_other_members_on_overwrite(
    tmp_path: pathlib.Path,
) -> None:
    """Overwriting one member leaves all other members intact."""
    zip_path = tmp_path / "archive.zip"
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "gene.gz", overwrite=False
    )
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "exon.gz", overwrite=False
    )
    _download._write_or_replace_in_zip(
        zip_path, _EXON_GZ, "gene.gz", overwrite=True
    )
    with zipfile.ZipFile(zip_path, "r") as archive:
        assert "exon.gz" in archive.namelist()
        assert archive.read("gene.gz") == _EXON_GZ.read_bytes()


def test_write_or_replace_in_zip_tmpzip_cleaned_up_on_replace_fail(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Temp ZIP is removed even when _atomic_replace fails."""
    zip_path = tmp_path / "archive.zip"
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "member.gz", overwrite=False
    )

    monkeypatch.setattr(
        pathlib.Path,
        "replace",
        mock.Mock(side_effect=OSError("disk full")),
    )

    with pytest.raises(OSError, match="disk full"):
        _download._write_or_replace_in_zip(
            zip_path, _EXON_GZ, "member.gz", overwrite=True
        )

    assert list(tmp_path.glob(".*.tmpzip")) == []


def test_write_or_replace_in_zip_tmpzip_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError from tmp-ZIP unlink in finally is silently ignored."""
    zip_path = tmp_path / "archive.zip"
    _download._write_or_replace_in_zip(
        zip_path, _helpers.GENE_GTF_GZ, "member.gz", overwrite=False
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
        _download._write_or_replace_in_zip(
            zip_path, _EXON_GZ, "member.gz", overwrite=True
        )


def test_download_stream_to_zip_creates_zip(tmp_path: pathlib.Path) -> None:
    """download_stream_to_zip creates a new ZIP from a download."""
    zip_path = tmp_path / "out.zip"
    content = _helpers.GENE_GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        _download.download_stream_to_zip(
            "http://example.com/f.gtf.gz",
            zip_path,
            "gene.gtf.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    _assert_zip_member(zip_path, "gene.gtf.gz", content)


def test_download_stream_to_zip_early_return_when_member_present(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False skips download when member already in ZIP."""
    zip_path = tmp_path / "out.zip"
    content = _helpers.GENE_GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        _download.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    with mock.patch("recount3._download.http_open") as http_open:
        _download.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )
    http_open.assert_not_called()


def test_download_stream_to_zip_overwrite_replaces_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=True replaces an existing member."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(_helpers.GENE_GTF_GZ.read_bytes()),
    ):
        _download.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "member.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    replacement = _EXON_GZ.read_bytes()
    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(replacement),
    ):
        _download.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "member.gz",
            overwrite=True,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    _assert_zip_member(zip_path, "member.gz", replacement)


def test_download_stream_to_zip_no_overwrite_absent_member(
    tmp_path: pathlib.Path,
) -> None:
    """overwrite=False downloads a member that is not yet in the ZIP."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(_helpers.GENE_GTF_GZ.read_bytes()),
    ):
        _download.download_stream_to_zip(
            "http://example.com/a.gz",
            zip_path,
            "a.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    content_b = _EXON_GZ.read_bytes()
    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content_b),
    ):
        _download.download_stream_to_zip(
            "http://example.com/b.gz",
            zip_path,
            "b.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    _assert_zip_member(zip_path, "b.gz", content_b)


def test_download_stream_to_zip_tmp_cleaned_up_on_failure(
    tmp_path: pathlib.Path,
) -> None:
    """Temp download file is removed when the download fails."""
    with mock.patch(
        "recount3._download.http_open",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(errors.DownloadError, match="f.gz") as raised:
            _download.download_stream_to_zip(
                "http://example.com/f.gz",
                tmp_path / "out.zip",
                "member.gz",
                overwrite=False,
                **_STREAM_DOWNLOAD_OPTIONS,
            )

    assert isinstance(raised.value.__cause__, urllib.error.URLError)
    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []


def test_download_stream_to_zip_no_tmp_when_failure_before_creation(
    tmp_path: pathlib.Path,
) -> None:
    """Cleanup is a no-op when the download fails before the temp file exists."""
    zip_path = tmp_path / "out.zip"

    with mock.patch(
        "recount3._download.with_retries",
        side_effect=urllib.error.URLError("refused"),
    ):
        with pytest.raises(errors.DownloadError) as raised:
            _download.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "member.gz",
                overwrite=False,
                **_STREAM_DOWNLOAD_OPTIONS,
            )

    assert isinstance(raised.value.__cause__, urllib.error.URLError)
    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []


def test_download_stream_to_zip_tmp_unlink_error_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError when deleting the tmp download file is swallowed."""
    zip_path = tmp_path / "out.zip"
    content = _helpers.GENE_GTF_GZ.read_bytes()

    original_unlink = pathlib.Path.unlink

    def _raise_for_r3dl(self: pathlib.Path, missing_ok: bool = False) -> None:
        if ".r3_dl_" in self.name:
            raise OSError("cannot unlink r3 tmp")
        original_unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr(pathlib.Path, "unlink", _raise_for_r3dl)

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        _download.download_stream_to_zip(
            "http://example.com/f.gz",
            zip_path,
            "gene.gz",
            overwrite=False,
            **_STREAM_DOWNLOAD_OPTIONS,
        )

    _assert_zip_member(zip_path, "gene.gz", content)


def test_download_stream_to_zip_tmp_already_removed_on_success(
    tmp_path: pathlib.Path,
) -> None:
    """Cleanup is a no-op when the temp file is gone after successful write."""
    zip_path = tmp_path / "out.zip"
    content = _helpers.GENE_GTF_GZ.read_bytes()
    real_write = _download._write_or_replace_in_zip

    def _write_then_remove_source(
        zip_path: pathlib.Path,
        source: pathlib.Path,
        arcname: str,
        overwrite: bool,
    ) -> None:
        real_write(zip_path, source, arcname, overwrite)
        source.unlink()

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        with mock.patch(
            "recount3._download._write_or_replace_in_zip",
            side_effect=_write_then_remove_source,
        ):
            _download.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "gene.gz",
                overwrite=False,
                **_STREAM_DOWNLOAD_OPTIONS,
            )

    assert list(tmp_path.glob(".r3_dl_*.tmp")) == []
    _assert_zip_member(zip_path, "gene.gz", content)


def test_download_stream_to_zip_invalid_zip_on_disk_raises(
    tmp_path: pathlib.Path,
) -> None:
    """An invalid ZIP on disk surfaces a DownloadError."""
    zip_path = tmp_path / "out.zip"
    zip_path.write_bytes(b"not a zip")
    content = _helpers.GENE_GTF_GZ.read_bytes()

    with mock.patch(
        "recount3._download.http_open",
        return_value=io.BytesIO(content),
    ):
        with pytest.raises(errors.DownloadError):
            _download.download_stream_to_zip(
                "http://example.com/f.gz",
                zip_path,
                "member.gz",
                overwrite=False,
                **_STREAM_DOWNLOAD_OPTIONS,
            )


def test_write_cached_file_to_zip_creates_zip(tmp_path: pathlib.Path) -> None:
    """write_cached_file_to_zip creates a new ZIP from a real file."""
    zip_path = tmp_path / "out.zip"
    _download.write_cached_file_to_zip(
        _helpers.GENE_GTF_GZ, zip_path, "gene.gtf.gz", overwrite=False
    )
    _assert_zip_member(
        zip_path, "gene.gtf.gz", _helpers.GENE_GTF_GZ.read_bytes()
    )


def test_write_cached_file_to_zip_delegates_to_write_or_replace(
    tmp_path: pathlib.Path,
) -> None:
    """write_cached_file_to_zip is a thin wrapper over _write_or_replace."""
    zip_path = tmp_path / "out.zip"
    with mock.patch(
        "recount3._download._write_or_replace_in_zip"
    ) as write_or_replace:
        _download.write_cached_file_to_zip(
            _helpers.GENE_GTF_GZ, zip_path, "gene.gz", overwrite=True
        )
    write_or_replace.assert_called_once_with(
        zip_path, _helpers.GENE_GTF_GZ, "gene.gz", True
    )


def test_download_stream_retry_discards_partial_member(
    tmp_path: pathlib.Path,
) -> None:
    class BrokenStream(io.BytesIO):
        def read(self, size: int = -1) -> bytes:
            if self.tell():
                raise urllib.error.URLError("connection dropped")
            return super().read(size)

    zip_path = tmp_path / "data.zip"
    with zipfile.ZipFile(zip_path, "w") as archive:
        archive.writestr("previous", b"keep")
    with (
        mock.patch.object(
            _download,
            "http_open",
            side_effect=[BrokenStream(b"partial"), io.BytesIO(b"ok")],
        ) as http_open,
        mock.patch.object(_download.time, "sleep"),
    ):
        _download.download_stream_to_zip(
            "https://example.org/data",
            zip_path,
            "counts",
            chunk_size=3,
            overwrite=False,
            timeout=1,
            insecure_ssl=False,
            user_agent="test",
            attempts=2,
        )
    assert http_open.call_count == 2
    with zipfile.ZipFile(zip_path) as archive:
        assert archive.namelist() == ["previous", "counts"]
        assert archive.read("counts") == b"ok"
        assert archive.read("previous") == b"keep"
    assert list(tmp_path.iterdir()) == [zip_path]
