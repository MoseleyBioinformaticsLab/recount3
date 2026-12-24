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
    """Give the child fresh path locks.

    Registered with :func:`os.register_at_fork` where available. A lock held
    by another parent thread at the time of the fork would otherwise stay
    locked in the child, where no thread can release it.

    Examples:
        Locks created before the reset are no longer shared::

            before = _path_lock_for_path(pathlib.Path("counts.gz"))
            _reset_path_locks_after_fork()
            after = _path_lock_for_path(pathlib.Path("counts.gz"))
            assert after is not before
    """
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

    Examples:
        >>> lock = _WeakRefLock()
        >>> with lock as acquired:
        ...     acquired
        True
        >>> weakref.ref(lock)() is lock
        True
    """

    def __init__(self) -> None:
        """Create an unlocked lock."""
        self._lock = threading.Lock()

    def __enter__(self) -> bool:
        """Acquire the inner lock, blocking until it is available.

        Returns:
            True once the lock is held.
        """
        return self._lock.__enter__()

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: types.TracebackType | None,
        /,
    ) -> None:
        """Release the inner lock without suppressing exceptions.

        Args:
            exc_type: Type of the exception leaving the context, or None.
            exc_value: Exception leaving the context, or None.
            traceback: Traceback of that exception, or None.
        """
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

    Examples:
        >>> print(_strip_extended_prefix(r"\\?\C:\cache\counts.gz"))
        C:\cache\counts.gz
        >>> print(_strip_extended_prefix(r"\\?\UNC\server\share\counts.gz"))
        \\server\share\counts.gz
        >>> _strip_extended_prefix("/cache/counts.gz")
        '/cache/counts.gz'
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
        path: Target cache payload, registry directory, or archive path. It
            does not need to exist.

    Returns:
        A lock shared by all writers to this canonical destination in the
        current process. The registry holds only a weak reference, so callers
        must keep the lock alive while they need it.

    Raises:
        RuntimeError: If ``path`` starts with ``~`` and the home directory
            cannot be determined.

    Examples:
        Different spellings of one destination share a lock:

        >>> lock = _path_lock_for_path(pathlib.Path("cache/a.gz"))
        >>> lock is _path_lock_for_path(pathlib.Path("cache/../cache/a.gz"))
        True
        >>> lock is _path_lock_for_path(pathlib.Path("cache/b.gz"))
        False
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
        NotADirectoryError: If ``path`` exists as a non-directory.
        OSError: If directory creation fails due to permissions or another
            system error.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     target = pathlib.Path(root) / "a" / "b"
        ...     _ensure_dir(target)
        ...     _ensure_dir(target)  # An existing directory is accepted.
        ...     target.is_dir()
        True
    """
    directory = pathlib.Path(path)
    try:
        directory.mkdir(parents=True, exist_ok=True)
    except FileExistsError as exc:
        raise NotADirectoryError(
            f"Exists but is not a directory: {directory}"
        ) from exc


def _is_zip_path(path: pathlib.Path) -> bool:
    """Return whether a download destination names a ZIP archive.

    Args:
        path: Destination path. It does not need to exist.

    Returns:
        True if the path ends in ``.zip``, ignoring case.

    Examples:
        >>> _is_zip_path(pathlib.Path("counts.ZIP"))
        True
        >>> _is_zip_path(pathlib.Path("counts"))
        False
    """
    return path.suffix.lower() == ".zip"


def _has_file(path: pathlib.Path) -> bool:
    """Return whether a destination already holds a file worth preserving.

    Args:
        path: Destination file path.

    Returns:
        True if a regular file exists at the path, False if nothing does.

    Raises:
        IsADirectoryError: If something other than a regular file occupies the
            path.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "homes_index"
        ...     before = _has_file(path)
        ...     path.touch()
        ...     before, _has_file(path)
        (False, True)
    """
    if not path.exists():
        return False
    if not path.is_file():
        raise IsADirectoryError(f"Expected a regular file at {path}")
    return True


def _hardlink_or_copy(src: pathlib.Path, dst: pathlib.Path) -> None:
    """Materialize a file by hardlink, falling back to a copy.

    Stage the link or copy beside the destination, then replace the
    destination atomically. Parent directories are created as needed and an
    existing destination file is overwritten. The copy fallback applies to
    cross-device, permission, and too-many-links errors.

    A linked destination shares its contents with ``src``, so later in-place
    edits to either file affect both.

    Args:
        src: Source file path.
        dst: Destination file path.

    Raises:
        FileNotFoundError: If the source file does not exist.
        NotADirectoryError: If the destination's parent is not a directory.
        OSError: If linking fails for another reason, the fallback copy fails,
            or the destination cannot be replaced.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     src = pathlib.Path(root) / "cached.txt"
        ...     dst = pathlib.Path(root) / "out" / "counts.txt"
        ...     _ = src.write_text("gene counts")
        ...     _hardlink_or_copy(src, dst)
        ...     dst.read_text()
        'gene counts'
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
    """Atomically replace the final path with a temporary file.

    The destination either keeps its previous contents or holds the complete
    new file; readers never observe a partial write. Both paths must be on the
    same filesystem. Parent directories of ``final_path`` are created as
    needed.

    Args:
        src_tmp: Temporary file path containing new content.
        final_path: Final destination path for the content.

    Raises:
        NotADirectoryError: If the parent of ``final_path`` is not a directory.
        OSError: If the replace operation fails, including when ``src_tmp`` is
            missing or on another filesystem.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     staged = pathlib.Path(root) / "counts.tmp"
        ...     final = pathlib.Path(root) / "counts.txt"
        ...     _ = final.write_text("old")
        ...     _ = staged.write_text("new")
        ...     _atomic_replace(staged, final)
        ...     final.read_text(), staged.exists()
        ('new', False)
    """
    _ensure_dir(final_path.parent)
    src_tmp.replace(final_path)
