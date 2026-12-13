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
"""Coordinate access to local paths and atomically replace destination files.

Cache and download code use process-local locks keyed by resolved paths so
threads targeting the same file or directory share a lock. Path normalization
accounts for case and extended-length prefixes on Windows.

To place a cached file at a requested destination, the helpers create its
parent directories and stage a hard link beside the destination, falling back
to a copy when filesystem or permission limits prevent linking. Atomic
replacement makes the completed file visible at the destination.
"""

from __future__ import annotations

import contextlib
import errno
import os
import pathlib
import shutil
import threading
import time
import types
import weakref

_PATH_LOCKS_GUARD = threading.Lock()
_PATH_LOCKS: weakref.WeakValueDictionary[str, _WeakRefLock] = (
    weakref.WeakValueDictionary()
)


def _reset_path_locks_after_fork() -> None:
    """Give the child fresh path locks."""
    global _PATH_LOCKS_GUARD  # noqa: PLW0603
    _PATH_LOCKS_GUARD = threading.Lock()
    _PATH_LOCKS.clear()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_reset_path_locks_after_fork)


class _WeakRefLock:
    """A threading.Lock wrapper that supports weak references.

    :class:`threading.Lock` objects cannot be stored in a
    :class:`weakref.WeakValueDictionary` because they do not support weak
    references. This class wraps a lock instance, making the wrapper itself
    weakly referenceable while proxying the context-manager protocol
    (``__enter__`` / ``__exit__``) to the inner lock.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()

    def __enter__(self) -> bool:
        return self._lock.__enter__()

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: types.TracebackType | None,
        /,
    ) -> None:
        self._lock.__exit__(exc_type, exc_value, traceback)


def _strip_extended_prefix(text: str) -> str:
    r"""Return a resolved path without a Windows extended-length prefix.

    :meth:`pathlib.Path.resolve` keeps the ``\\?\`` prefix whenever it
    cannot confirm that the plain spelling names the same file, which is
    the case while another thread holds that file open. One destination
    then has two spellings, and callers reaching it by different spellings
    would key separate locks. Paths without the prefix, including every
    POSIX path, are returned unchanged.

    Args:
        text: A resolved filesystem path.

    Returns:
        The path with any extended-length prefix removed.
    """
    prefix = "\\\\?\\"
    unc_prefix = prefix + "UNC\\"
    if text[: len(unc_prefix)].upper() == unc_prefix:
        return "\\\\" + text[len(unc_prefix) :]
    if text.startswith(prefix):
        return text[len(prefix) :]
    return text


def _path_lock_for_path(path: pathlib.Path) -> _WeakRefLock:
    """Return a weakly retained lock for a canonical filesystem destination.

    The key is normalized so that spellings Windows treats as one file share
    a single lock during registry initialization, downloads, and ZIP writes.

    Args:
        path: Target cache payload, registry directory, or archive path.

    Returns:
        A lock shared by all writers to this canonical destination.
    """
    resolved = _strip_extended_prefix(str(path.expanduser().resolve()))
    key = os.path.normcase(resolved)
    with _PATH_LOCKS_GUARD:
        lock = _PATH_LOCKS.get(key)
        if lock is None:
            lock = _WeakRefLock()
            _PATH_LOCKS[key] = lock
        return lock


def _ensure_dir(path: str | pathlib.Path) -> None:
    """Ensure directory exists, creating parents as needed.

    Args:
        path: Directory path to create.

    Raises:
        NotADirectoryError: If path exists as a non-directory.
        OSError: If directory creation fails due to permissions or other system
          error.
    """
    directory = pathlib.Path(path)
    try:
        directory.mkdir(parents=True, exist_ok=True)
    except FileExistsError as exc:
        raise NotADirectoryError(
            f"Exists but is not a directory: {directory}"
        ) from exc


def _hardlink_or_copy(src: pathlib.Path, dst: pathlib.Path) -> None:
    """Materialize file by hardlink, falling back to copy on errors.

    Attempts to create a hardlink for efficiency. Falls back to copy operation
    on cross-device, permission, or too-many-links errors.

    Args:
        src: Source file path.
        dst: Destination file path.

    Raises:
        OSError: On unexpected filesystem errors beyond the handled cases.
        FileNotFoundError: If source file doesn't exist.
    """
    _ensure_dir(dst.parent)
    temp_path = dst.parent / (
        f".{dst.name}.{os.getpid()}_"
        f"{threading.get_ident()}_{time.time_ns()}.tmp"
    )

    try:
        try:
            os.link(src, temp_path)
        except OSError as exc:
            if exc.errno in (
                errno.EXDEV,
                errno.EPERM,
                errno.EACCES,
                errno.EMLINK,
            ):
                shutil.copy2(src, temp_path)
            else:
                raise
        _atomic_replace(temp_path, dst)
    finally:
        if temp_path.exists():
            with contextlib.suppress(OSError):
                temp_path.unlink()


def _atomic_replace(src_tmp: pathlib.Path, final_path: pathlib.Path) -> None:
    """Atomically replace final path with temporary file.

    Uses filesystem atomic replace operation to ensure the destination
    file either exists completely or not at all, preventing partial
    file states.

    Args:
        src_tmp: Temporary file path containing new content.
        final_path: Final destination path for the content.

    Raises:
        OSError: If the replace operation fails.
    """
    _ensure_dir(final_path.parent)
    src_tmp.replace(final_path)
