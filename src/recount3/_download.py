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
"""Transfer resources from HTTP(S) or local file mirrors to files and ZIPs.

Downloads stream in chunks and retry network errors with exponential backoff.
A standalone download replaces its destination only after the temporary file
is complete. ZIP downloads also finish the transfer before opening the archive
for writing. Callers with a cached file can add it directly.

Threads writing to the same archive share a process-local lock. An existing
member is skipped unless overwrite is requested, in which case the archive is
rebuilt so the member name appears only once.
"""

from __future__ import annotations

from collections.abc import Callable
import contextlib
import http.client
import os
import pathlib
import shutil
import ssl
import threading
import time
from typing import BinaryIO, TypeVar
import urllib.error
import urllib.request
import zipfile

from recount3 import _filesystem
from recount3 import errors

_RetryResult = TypeVar("_RetryResult")
_TRANSFER_ERRORS = (
    urllib.error.URLError,
    TimeoutError,
    ConnectionError,
    http.client.HTTPException,
    ssl.SSLError,
)


def _zip_lock_for_path(zip_path: pathlib.Path) -> _filesystem._WeakRefLock:
    """Return the process-local lock protecting writes to this archive."""
    return _filesystem._path_lock_for_path(zip_path)


def _ssl_insecure_context() -> ssl.SSLContext:
    """Return SSL context with verification disabled (not recommended).

    Warning:
        This disables certificate verification and should only be used
        for testing or with trusted networks.

    Returns:
        SSL context with hostname verification and certificate checking
        disabled.
    """
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    return ctx


def http_open(
    url: str,
    *,
    timeout: float,
    headers: dict[str, str] | None,
    insecure_ssl: bool,
    user_agent: str,
) -> BinaryIO:
    """Open URL with urllib, ensuring all headers are valid strings.

    Args:
        url: Absolute URL to open.
        timeout: Socket timeout in seconds.
        headers: Optional extra headers to send. None values are dropped.
        insecure_ssl: If True, disable TLS certificate verification. This adds
            an unverified ``HTTPSHandler``, which urllib uses only for
            ``https://`` URLs; it has no effect on plain ``http://`` URLs
            (e.g. the default Duffel mirror).
        user_agent: User-Agent header override.

    Returns:
        Binary HTTP response object.

    Raises:
        URLError: For network-level errors.
        HTTPError: For HTTP protocol errors.
        socket.timeout: For connection timeouts.
        ValueError: If URL is empty.
    """
    if not url:
        raise ValueError("Empty URL passed to http_open().")

    merged: dict[str, str] = {"User-Agent": str(user_agent)}
    if headers:
        for k, v in headers.items():
            if v is None:
                continue
            merged[str(k)] = str(v)

    opener = urllib.request.build_opener()
    if insecure_ssl:
        opener.add_handler(
            urllib.request.HTTPSHandler(context=_ssl_insecure_context())
        )

    # Local mirrors use file:// alongside the public HTTP(S) mirrors.
    req = urllib.request.Request(url, headers=merged)  # noqa: S310
    return opener.open(req, timeout=timeout)


def with_retries(
    func: Callable[[], _RetryResult], *, attempts: int, base_sleep: float = 0.5
) -> _RetryResult:
    """Execute function with simple exponential backoff on transient errors.

    Implements retry logic for network operations that may fail transiently.
    Sleeps between attempts follow exponential backoff pattern.

    Args:
        func: Callable to execute with retries.
        attempts: Maximum total calls to func. At least one call is made.
        base_sleep: Base sleep time in seconds for backoff calculation.

    Returns:
        Return value of the successful function execution.

    Raises:
        Exception: The last exception encountered if all attempts fail.
    """
    retry_index = 0
    while True:
        try:
            return func()
        except _TRANSFER_ERRORS:
            if retry_index >= attempts - 1:
                raise
            time.sleep(base_sleep * (2**retry_index))
            retry_index += 1


def _stream_copy(source: BinaryIO, target: BinaryIO, *, chunk_size: int) -> int:
    """Copy bytes in chunks from source to destination filehandle.

    Args:
        source: Source file-like object supporting read().
        target: Destination file-like object supporting write().
        chunk_size: Number of bytes to read/write per chunk.

    Returns:
        Total number of bytes copied.
    """
    total = 0
    while True:
        chunk = source.read(chunk_size)
        if not chunk:
            break
        target.write(chunk)
        total += len(chunk)
    return total


def download_to_file(
    url: str,
    out_path: pathlib.Path,
    *,
    chunk_size: int,
    timeout: float,
    insecure_ssl: bool,
    user_agent: str,
    attempts: int,
) -> None:
    """Download URL atomically into output path.

    Streams content directly to temporary file then atomically replaces
    destination to avoid partial files on failure. Implements retry logic
    for transient network errors.

    Args:
        url: Resource URL to download.
        out_path: Destination file path.
        chunk_size: Bytes to read/write per chunk during streaming.
        timeout: Network timeout in seconds.
        insecure_ssl: If True, disable TLS verification.
        user_agent: HTTP User-Agent header.
        attempts: Maximum total attempts, including the initial request.

    Raises:
        DownloadError: If download fails after all retry attempts.
        OSError: If filesystem operations fail.
    """

    def _do() -> None:
        with contextlib.closing(
            http_open(
                url,
                timeout=timeout,
                headers=None,
                insecure_ssl=insecure_ssl,
                user_agent=user_agent,
            )
        ) as response:
            _filesystem._ensure_dir(out_path.parent)

            temp_path = out_path.parent / (
                f".{out_path.name}.{os.getpid()}_"
                f"{threading.get_ident()}_{time.time_ns()}.downloading"
            )

            try:
                with temp_path.open("wb") as handle:
                    _stream_copy(response, handle, chunk_size=chunk_size)
                _filesystem._atomic_replace(temp_path, out_path)
            finally:
                if temp_path.exists():
                    with contextlib.suppress(OSError):
                        temp_path.unlink()

    try:
        with_retries(_do, attempts=attempts)
    except Exception as exc:
        raise errors.DownloadError(
            f"Failed to download {url!r} -> {str(out_path)!r}"
        ) from exc


def _write_or_replace_in_zip(
    zip_path: pathlib.Path,
    source_path: pathlib.Path,
    arcname: str,
    overwrite: bool,
) -> bool:
    """Write ``source_path`` into ``zip_path`` as ``arcname``.

    If ``zip_path`` already contains a member named ``arcname``:

    * When ``overwrite`` is ``False``, this function returns without changes.
    * When ``overwrite`` is ``True``, the ZIP is rewritten without the old
      member and then the new file is added.

    Rewriting is necessary because ZIP archives can contain multiple members
    with the same name; appending another member does not remove the existing
    one.

    Args:
        zip_path: Path to the destination ZIP archive.
        source_path: Local path to the file to add.
        arcname: Member name to use inside the ZIP.
        overwrite: If ``True``, replace an existing member named ``arcname``.
            If ``False``, this function is a no-op when that member already
            exists.

    Returns:
        True if the member was written, False if it was skipped.

    Raises:
        FileNotFoundError: If ``source_path`` does not exist.
        DownloadError: If ``zip_path`` exists but is not a valid ZIP archive.
        zipfile.BadZipFile: If the ZIP file is malformed.
        OSError: For filesystem errors while writing the ZIP.
    """
    _filesystem._ensure_dir(zip_path.parent)

    with _zip_lock_for_path(zip_path):
        if not zip_path.exists():
            with zipfile.ZipFile(
                zip_path, "w", compression=zipfile.ZIP_DEFLATED
            ) as archive:
                archive.write(source_path, arcname)
            return True

        if not zipfile.is_zipfile(zip_path):
            raise errors.DownloadError(
                f"Destination {zip_path} exists but is not a valid ZIP."
            )

        member_exists = False
        with zipfile.ZipFile(zip_path, "r") as archive:
            try:
                archive.getinfo(arcname)
                member_exists = True
            except KeyError:
                pass

        if member_exists and not overwrite:
            return False

        if member_exists:
            temp_zip_path = zip_path.parent / (
                f".{zip_path.name}.{os.getpid()}_"
                f"{threading.get_ident()}_{time.time_ns()}.tmpzip"
            )
            try:
                with zipfile.ZipFile(zip_path, "r") as source_archive:
                    with zipfile.ZipFile(
                        temp_zip_path, "w", compression=zipfile.ZIP_DEFLATED
                    ) as target_archive:
                        target_archive.comment = source_archive.comment

                        for info in source_archive.infolist():
                            if info.filename == arcname:
                                continue

                            out_info = zipfile.ZipInfo(
                                info.filename, date_time=info.date_time
                            )
                            out_info.compress_type = info.compress_type
                            out_info.comment = info.comment
                            out_info.extra = info.extra
                            out_info.create_system = info.create_system
                            out_info.create_version = info.create_version
                            out_info.extract_version = info.extract_version
                            out_info.flag_bits = info.flag_bits
                            out_info.internal_attr = info.internal_attr
                            out_info.external_attr = info.external_attr

                            with (
                                source_archive.open(info, "r") as source_member,
                                target_archive.open(
                                    out_info, "w"
                                ) as target_member,
                            ):
                                shutil.copyfileobj(source_member, target_member)

                        target_archive.write(source_path, arcname)

                _filesystem._atomic_replace(temp_zip_path, zip_path)

            finally:
                if temp_zip_path.exists():
                    with contextlib.suppress(OSError):
                        temp_zip_path.unlink()
        else:
            with zipfile.ZipFile(
                zip_path, "a", compression=zipfile.ZIP_DEFLATED
            ) as archive:
                archive.write(source_path, arcname)
        return True


def zip_contains_member(zip_path: pathlib.Path, arcname: str) -> bool:
    """Check for an existing member before fetching its payload."""
    with _zip_lock_for_path(zip_path):
        try:
            with zipfile.ZipFile(zip_path) as archive:
                archive.getinfo(arcname)
        except (FileNotFoundError, KeyError):
            return False
        except zipfile.BadZipFile as exc:
            raise errors.DownloadError(
                f"Destination {zip_path} exists but is not a valid ZIP."
            ) from exc
        return True


def download_stream_to_zip(
    url: str,
    zip_path: pathlib.Path,
    arcname: str,
    *,
    chunk_size: int,
    overwrite: bool,
    timeout: float,
    insecure_ssl: bool,
    user_agent: str,
    attempts: int,
) -> bool:
    """Download a URL to a temporary file, then write it into a ZIP archive.

    This uses a two-phase approach:

    1) Download the URL to a temporary file (with retries).
    2) Add that file to ``zip_path`` under ``arcname``.

    The temporary file avoids leaving a partially-written ZIP member if the
    network request fails mid-stream.

    If ``overwrite`` is ``True`` and the ZIP already contains ``arcname``, the
    ZIP is rewritten to avoid duplicate entries.

    Args:
        url: URL to download.
        zip_path: Path to the destination ZIP archive.
        arcname: Member name to use inside the ZIP.
        chunk_size: Number of bytes to read/write per chunk while downloading.
        overwrite: If ``True``, replace an existing member named ``arcname``.
            If ``False``, this function is a no-op when that member already
            exists.
        timeout: Network timeout in seconds.
        insecure_ssl: If ``True``, TLS certificate verification is disabled.
        user_agent: HTTP ``User-Agent`` header to send.
        attempts: Maximum total attempts, including the initial request.

    Returns:
        True if the member was written, False if it was skipped.

    Raises:
        DownloadError: If the download fails after all retry attempts, or if the
            destination exists but is not a valid ZIP file.
        zipfile.BadZipFile: If the ZIP file is malformed.
        OSError: For filesystem errors while writing the temporary file or ZIP.
    """
    _filesystem._ensure_dir(zip_path.parent)

    if not overwrite and zip_contains_member(zip_path, arcname):
        return False

    temp_path = zip_path.parent / (
        f".r3_dl_{os.getpid()}_{threading.get_ident()}_{time.time_ns()}.tmp"
    )
    try:

        def _do() -> None:
            with contextlib.closing(
                http_open(
                    url,
                    timeout=timeout,
                    headers=None,
                    insecure_ssl=insecure_ssl,
                    user_agent=user_agent,
                )
            ) as response:
                with temp_path.open("wb") as handle:
                    _stream_copy(response, handle, chunk_size=chunk_size)

        try:
            with_retries(_do, attempts=attempts)
        except _TRANSFER_ERRORS as exc:
            raise errors.DownloadError(
                f"Failed to download {url!r} into {str(zip_path)!r}"
            ) from exc

        return _write_or_replace_in_zip(zip_path, temp_path, arcname, overwrite)

    finally:
        if temp_path.exists():
            with contextlib.suppress(OSError):
                temp_path.unlink()


def write_cached_file_to_zip(
    cached_file: pathlib.Path,
    zip_path: pathlib.Path,
    arcname: str,
    *,
    overwrite: bool,
) -> bool:
    """Write an existing on-disk file into a ZIP archive.

    If the ZIP does not exist, it is created. If the ZIP already contains a
    member named ``arcname``:

    * When ``overwrite`` is ``False``, this function returns without changes.
    * When ``overwrite`` is ``True``, the ZIP is rewritten without the old
      member and then the new file is added to avoid duplicate entries.

    Args:
        cached_file: Path to a local file that already exists on disk.
        zip_path: Path to the destination ZIP archive.
        arcname: Member name to use inside the ZIP.
        overwrite: If ``True``, replace an existing member named ``arcname``.
            If ``False``, this function is a no-op when that member already
            exists.

    Returns:
        True if the member was written, False if it was skipped.

    Raises:
        FileNotFoundError: If ``cached_file`` does not exist.
        DownloadError: If ``zip_path`` exists but is not a valid ZIP archive.
        zipfile.BadZipFile: If the ZIP file is malformed.
        OSError: For filesystem errors while reading ``cached_file`` or writing
            the ZIP.
    """
    return _write_or_replace_in_zip(zip_path, cached_file, arcname, overwrite)
