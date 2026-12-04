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

import errno
import gc
import os
import pathlib
import runpy
import threading
from unittest import mock
import weakref

import pytest

from recount3 import _download
from recount3 import _filesystem

_DATA_DIR = pathlib.Path(__file__).parent / "data"


_MIRROR = _DATA_DIR / "recount3_mirror" / "recount3"


_GTF_GZ = (
    _MIRROR
    / "human"
    / "annotations"
    / "gene_sums"
    / "human.gene_sums.G026.gtf.gz"
)


def test_weakreflock_context_manager_normal() -> None:
    """_WeakRefLock enters and exits without error in normal flow."""
    lock = _filesystem._WeakRefLock()
    entered = []
    with lock:
        entered.append(True)
    assert entered == [True]


def test_weakreflock_context_manager_on_exception() -> None:
    """_WeakRefLock releases its inner lock even when body raises."""
    lock = _filesystem._WeakRefLock()
    with pytest.raises(RuntimeError, match="test error"):
        with lock:
            raise RuntimeError("test error")
    acquired = lock._lock.acquire(blocking=False)
    assert acquired
    lock._lock.release()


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

    lock = _filesystem._path_lock_for_path(target / "file")

    assert _filesystem._path_lock_for_path(pathlib.Path("target/file")) is lock
    assert _filesystem._path_lock_for_path(alias / "file") is lock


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
    assert _filesystem._strip_extended_prefix(prefixed) == plain
    assert _filesystem._strip_extended_prefix(plain) == plain


def test_strip_extended_prefix_leaves_unprefixed_paths_alone() -> None:
    """A path that never carries the prefix, as on POSIX, is unchanged."""
    assert _filesystem._strip_extended_prefix("/var/cache/recount3") == (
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

    first = _filesystem._path_lock_for_path(payload)
    second = _filesystem._path_lock_for_path(payload)

    assert first is second


def test_path_lock_for_path_does_not_accumulate_unused_locks(
    tmp_path: pathlib.Path,
) -> None:
    """The registry holds locks weakly, so idle destinations are collected."""
    lock = _filesystem._path_lock_for_path(tmp_path / "file")
    ref = weakref.ref(lock)

    del lock
    gc.collect()

    assert ref() is None


def test_ensure_dir_creates_nested_directories(tmp_path: pathlib.Path) -> None:
    """_ensure_dir creates a deeply nested directory tree."""
    target = tmp_path / "a" / "b" / "c"
    _filesystem._ensure_dir(target)
    assert target.is_dir()


def test_ensure_dir_idempotent_on_existing_dir(tmp_path: pathlib.Path) -> None:
    """_ensure_dir does not raise when the directory already exists."""
    _filesystem._ensure_dir(tmp_path)
    _filesystem._ensure_dir(tmp_path)  # Second call – must not raise.


def test_ensure_dir_raises_when_file_occupies_path(
    tmp_path: pathlib.Path,
) -> None:
    """_ensure_dir raises NotADirectoryError when a file is at path."""
    file_path = tmp_path / "regular_file"
    file_path.write_bytes(b"content")
    with pytest.raises(NotADirectoryError):
        _filesystem._ensure_dir(file_path)


def test_atomic_replace_replaces_content(tmp_path: pathlib.Path) -> None:
    """_atomic_replace atomically moves src_tmp over final_path."""
    src = tmp_path / "tmp_file"
    dst = tmp_path / "final_file"
    src.write_bytes(b"new content")
    dst.write_bytes(b"old content")
    _filesystem._atomic_replace(src, dst)
    assert dst.read_bytes() == b"new content"
    assert not src.exists()


def test_atomic_replace_creates_parent_directory(
    tmp_path: pathlib.Path,
) -> None:
    """_atomic_replace creates the parent directory if it is absent."""
    src = tmp_path / "src"
    src.write_bytes(b"data")
    dst = tmp_path / "subdir" / "final"
    _filesystem._atomic_replace(src, dst)
    assert dst.read_bytes() == b"data"


def test_hardlink_or_copy_hardlink_success(tmp_path: pathlib.Path) -> None:
    """_hardlink_or_copy creates a hardlink on the same filesystem."""
    dst = tmp_path / "dst.gtf.gz"
    _filesystem._hardlink_or_copy(_GTF_GZ, dst)
    assert dst.exists()
    assert dst.read_bytes() == _GTF_GZ.read_bytes()


def test_hardlink_or_copy_cross_device_fallback(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """EXDEV from os.link triggers shutil.copy2 fallback."""
    monkeypatch.setattr(
        _filesystem.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EXDEV, "cross-device")),
    )
    dst = tmp_path / "dst.gtf.gz"
    _filesystem._hardlink_or_copy(_GTF_GZ, dst)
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
        _filesystem.os,
        "link",
        mock.Mock(side_effect=OSError(err_no, os.strerror(err_no))),
    )
    dst = tmp_path / "dst.gtf.gz"
    _filesystem._hardlink_or_copy(_GTF_GZ, dst)
    assert dst.read_bytes() == _GTF_GZ.read_bytes()


def test_hardlink_or_copy_unexpected_oserror_propagates(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An unhandled OSError from os.link propagates to the caller."""
    monkeypatch.setattr(
        _filesystem.os,
        "link",
        mock.Mock(side_effect=OSError(errno.EIO, "I/O error")),
    )
    with pytest.raises(OSError, match="I/O error"):
        _filesystem._hardlink_or_copy(_GTF_GZ, tmp_path / "dst")


def test_hardlink_or_copy_tmp_cleaned_up_on_replace_failure(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Temp file is removed when _atomic_replace fails."""
    monkeypatch.setattr(
        _filesystem.os,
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
        _filesystem._hardlink_or_copy(_GTF_GZ, tmp_path / "dst.gtf.gz")
    assert list(tmp_path.glob(".*.tmp")) == []


def test_hardlink_or_copy_unlink_oserror_in_finally_swallowed(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OSError during tmp cleanup in finally is silently swallowed."""
    monkeypatch.setattr(
        _filesystem.os,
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
        _filesystem._hardlink_or_copy(_GTF_GZ, tmp_path / "dst")


def test_zip_and_payload_writers_share_destination_lock(
    tmp_path: pathlib.Path,
) -> None:
    path = tmp_path / "archive.zip"
    assert _download._zip_lock_for_path(
        path
    ) is _filesystem._path_lock_for_path(path)


def test_path_lock_fork_hook_replaces_inherited_locks(tmp_path, monkeypatch):
    guard = threading.Lock()
    monkeypatch.setattr(_filesystem, "_PATH_LOCKS_GUARD", guard)
    monkeypatch.setattr(
        _filesystem, "_PATH_LOCKS", weakref.WeakValueDictionary()
    )
    with _filesystem._path_lock_for_path(tmp_path) as acquired:
        assert acquired
        _filesystem._reset_path_locks_after_fork()
        assert not _filesystem._PATH_LOCKS
        assert _filesystem._PATH_LOCKS_GUARD is not guard


def test_filesystem_can_load_without_fork_hooks(monkeypatch):
    monkeypatch.delattr(os, "register_at_fork", raising=False)
    assert not runpy.run_path(_filesystem.__file__)["_PATH_LOCKS"]
