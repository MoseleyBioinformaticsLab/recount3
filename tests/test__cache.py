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
import errno
import hashlib
import multiprocessing
import os
import pathlib
import runpy
import sqlite3
import sys
import threading
import types
from unittest import mock

import pytest

from recount3 import _cache
from recount3 import _filesystem
from recount3 import errors

_SAMPLE_URL = (
    "http://duffel.rail.bio/recount3"
    "/human/data_sources/sra/gene_sums/65/SRP014565"
    "/sra.gene_sums.SRP014565.G026.gz"
)


def test_sha256_returns_64_char_hex_digest() -> None:
    """_sha256 returns a 64-character lowercase hex string."""
    digest = _cache._sha256("hello")
    assert len(digest) == 64
    assert all(c in "0123456789abcdef" for c in digest)


def test_sha256_deterministic() -> None:
    """Same input always produces the same digest."""
    a = _cache._sha256("recount3")
    b = _cache._sha256("recount3")
    assert a == b


def test_sha256_differs_for_different_inputs() -> None:
    """Different inputs yield different digests."""
    assert _cache._sha256("foo") != _cache._sha256("bar")


def test_sha256_empty_string() -> None:
    """_sha256 handles an empty string without error."""
    digest = _cache._sha256("")
    assert len(digest) == 64


def test_cache_key_for_url_format() -> None:
    """Key is '<16-hex>__<basename>' and basename matches the URL."""
    key = _cache._cache_key_for_url(_SAMPLE_URL)
    prefix, basename = key.split("__", 1)
    assert len(prefix) == 16
    assert all(c in "0123456789abcdef" for c in prefix)
    assert basename == "sra.gene_sums.SRP014565.G026.gz"


def test_cache_key_for_url_deterministic() -> None:
    """Same URL always produces the same key."""
    assert _cache._cache_key_for_url(_SAMPLE_URL) == _cache._cache_key_for_url(
        _SAMPLE_URL
    )


def test_cache_key_for_url_different_urls_same_basename() -> None:
    """Two URLs sharing a basename but different paths produce different keys."""
    url_a = "https://host-a.example.com/path/A/file.gz"
    url_b = "https://host-b.example.com/path/B/file.gz"
    key_a = _cache._cache_key_for_url(url_a)
    key_b = _cache._cache_key_for_url(url_b)
    assert key_a != key_b
    assert key_a.endswith("__file.gz")
    assert key_b.endswith("__file.gz")


def test_cache_path_returns_path_under_root(tmp_path: pathlib.Path) -> None:
    """Returned Path lives directly under the given cache root."""
    path = _cache._cache_path(_SAMPLE_URL, tmp_path)
    assert path.parent == tmp_path


def test_cache_path_creates_cache_root(tmp_path: pathlib.Path) -> None:
    """cache_root is created when it does not yet exist."""
    root = tmp_path / "new" / "cache"
    assert not root.exists()
    _cache._cache_path(_SAMPLE_URL, root)
    assert root.is_dir()


def test_cache_path_accepts_string_root(tmp_path: pathlib.Path) -> None:
    """cache_root may be passed as a str."""
    path = _cache._cache_path(_SAMPLE_URL, str(tmp_path))
    assert isinstance(path, pathlib.Path)
    assert path.parent == tmp_path


def _fetch(
    root: pathlib.Path, url: str, *, refresh: bool = False
) -> pathlib.Path:
    return _cache._ensure_biocfilecache(
        url, root, lambda path: path.write_bytes(b"download"), refresh=refresh
    )


_REGISTRY_URL = "https://example.org/a.gz"


def _add_relative_record(
    root: pathlib.Path, url: str, source: pathlib.Path
) -> pathlib.Path:
    """Register ``source`` the way an R session would and return its payload."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    with pybiocfilecache.BiocFileCache(root) as cache:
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

    assert _cache._biocfilecache_path(_REGISTRY_URL, root) == registered


def test_biocfilecache_path_falls_back_to_the_native_destination(
    tmp_path: pathlib.Path,
) -> None:
    """An unregistered URL resolves to the hashed name inside the cache root."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"

    path = _cache._biocfilecache_path(_REGISTRY_URL, root)

    assert path.name == _cache._cache_key_for_url(_REGISTRY_URL)
    assert path.parent == root.resolve()


def test_biocfilecache_path_rejects_duplicate_entries_for_one_url(
    tmp_path: pathlib.Path,
) -> None:
    """Ambiguous R-created duplicate names cannot silently return wrong data."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    resource_cls = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"data")
    with pybiocfilecache.BiocFileCache(root) as cache:
        for name in ("one", "two"):
            cache.add(rname=name, fpath=source, rtype="relative")
        with cache.get_session() as session:
            session.query(resource_cls).update({"rname": _REGISTRY_URL})

    with pytest.raises(
        errors.CacheError, match="Multiple BiocFileCache"
    ) as raised:
        _cache._biocfilecache_path(_REGISTRY_URL, root)
    assert isinstance(raised.value, ValueError)


def test_register_biocfilecache_keeps_web_validators_on_a_cache_hit(
    tmp_path: pathlib.Path,
) -> None:
    """A hit transfers nothing, so R's HTTP validators stay valid."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    resource_cls = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"web")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    with pybiocfilecache.BiocFileCache(root) as cache:
        with cache.get_session() as session:
            row = session.query(resource_cls).first()
            row.rtype = "web"
            row.fpath = _REGISTRY_URL
            row.etag = "remote-etag"

    assert _fetch(root, _REGISTRY_URL) == registered

    with contextlib.closing(sqlite3.connect(root / _cache._BFC_DB_NAME)) as db:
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
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    resource_cls = pytest.importorskip("pybiocfilecache.models").Resource
    root = tmp_path / "cache"
    source = tmp_path / "source"
    source.write_bytes(b"web")
    registered = _add_relative_record(root, _REGISTRY_URL, source)
    with pybiocfilecache.BiocFileCache(root) as cache:
        with cache.get_session() as session:
            row = session.query(resource_cls).first()
            row.rtype = "web"
            row.fpath = _REGISTRY_URL
            row.etag = "remote-etag"

    assert _fetch(root, _REGISTRY_URL, refresh=True) == registered

    with contextlib.closing(sqlite3.connect(root / _cache._BFC_DB_NAME)) as db:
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
        path = _cache._biocfilecache_path(url, root)
        path.write_bytes(url.encode())
        assert _fetch(root, url) == path
        paths.append(path)

    _cache._remove_biocfilecache_files(root, [paths[0], paths[2]])
    last = _cache._biocfilecache_path(urls[3], root)
    last.write_bytes(urls[3].encode())
    assert _fetch(root, urls[3]) == last

    with contextlib.closing(sqlite3.connect(root / _cache._BFC_DB_NAME)) as db:
        rows = db.execute("SELECT rid FROM resource ORDER BY id").fetchall()
    assert rows == [("BFC2",), ("BFC4",)]


def test_biocfilecache_uses_upstream_migrated_registry(
    tmp_path: pathlib.Path,
) -> None:
    """Keep legacy payloads and allocate IDs across the two cache clients."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache", minversion="0.8.1")
    database = tmp_path / _cache._BFC_DB_NAME
    urls = [f"https://example.org/{index}.gz" for index in range(1, 6)]
    access_time = "2000-01-01 00:00:00"
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executescript(_cache._BFC_SCHEMA.replace(" AUTOINCREMENT", ""))
        db.execute("INSERT INTO metadata VALUES ('schema_version', '0.99.4')")
        for index, url in enumerate(urls[:3], start=1):
            payload = tmp_path / f"file{index}.gz"
            payload.write_bytes(url.encode())
            db.execute(
                "INSERT INTO resource (rid, rname, access_time, rpath, rtype, "
                "fpath, last_modified_time, etag, expires) "
                "VALUES (?, ?, ?, ?, 'relative', ?, NULL, NULL, NULL)",
                (f"BFC{index}", url, access_time, payload.name, str(payload)),
            )

    with pybiocfilecache.BiocFileCache(tmp_path) as cache:
        cache.remove(rid="BFC3")
        record = cache.add(rname=urls[3], fpath=tmp_path / "file1.gz")
        assert record["rid"] == "BFC4"
        record = cache.get(rname=urls[0], wait=False, update_access_time=False)
        assert record["rid"] == "BFC1"

    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute(
            "SELECT access_time FROM resource WHERE rid = 'BFC1'"
        ).fetchone() == (access_time,)
    assert _cache._biocfilecache_path(urls[0], tmp_path).read_bytes() == (
        urls[0].encode()
    )
    last = _fetch(tmp_path, urls[4])
    with pybiocfilecache.BiocFileCache(tmp_path) as cache:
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

    assert _cache._biocfilecache_paths(root) == [registered]


def test_biocfilecache_paths_without_a_database_is_empty(
    tmp_path: pathlib.Path,
) -> None:
    """Listing an untouched cache must not create a database to answer."""
    pytest.importorskip("pybiocfilecache")
    root = tmp_path / "cache"
    root.mkdir()

    assert _cache._biocfilecache_paths(root) == []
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

    _cache._remove_biocfilecache_files(root, [registered, native])

    assert not registered.exists()
    assert not native.exists()
    assert kept.exists()
    assert _cache._biocfilecache_paths(root) == [kept]


def test_corrupt_registry_preserves_sqlite_failure(
    tmp_path: pathlib.Path,
) -> None:
    pytest.importorskip("pybiocfilecache")
    (tmp_path / _cache._BFC_DB_NAME).write_bytes(b"unreadable registry")
    transfer = mock.Mock()
    with pytest.raises(
        errors.CacheError, match="BiocFileCache.sqlite"
    ) as raised:
        _cache._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=False
        )
    assert isinstance(raised.value.__cause__, sqlite3.DatabaseError)
    transfer.assert_not_called()


@pytest.mark.parametrize("path", [None, "", "bad\0path"])
def test_invalid_registry_paths_are_not_misses(
    tmp_path: pathlib.Path, path: str | None
) -> None:
    pytest.importorskip("pybiocfilecache")
    with _cache._biocfilecache_registry(tmp_path) as registry:
        with registry._database(write=True) as db, db:
            db.execute(
                "INSERT INTO resource (rname, rpath) VALUES (?, ?)",
                (_REGISTRY_URL, path),
            )
    with pytest.raises(errors.CacheError, match="Invalid BiocFileCache path"):
        _cache._biocfilecache_path(_REGISTRY_URL, tmp_path)
    with pytest.raises(errors.CacheError, match="Invalid BiocFileCache path"):
        _cache._biocfilecache_paths(tmp_path)


def test_biocfilecache_rejects_an_unsupported_schema(
    tmp_path: pathlib.Path,
) -> None:
    """Opening a future schema does not overwrite its metadata."""
    pytest.importorskip("pybiocfilecache")
    _cache._biocfilecache_path(_REGISTRY_URL, tmp_path)
    database = tmp_path / _cache._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("UPDATE metadata SET value = 'future'")
    with pytest.raises(errors.CacheError, match="Database version is not"):
        _cache._biocfilecache_path(_REGISTRY_URL, tmp_path)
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
    with _cache._biocfilecache_registry(root):
        assert _cache._biocfilecache_paths(root) == [payload]
        assert _cache._biocfilecache_path(_REGISTRY_URL, root) == payload
        with contextlib.closing(connect(root / _cache._BFC_DB_NAME)) as db:
            assert db.execute(query).fetchone() is None
        if read_only_db:
            with pytest.raises(errors.CacheError, match="readonly") as raised:
                _fetch(root, _REGISTRY_URL)
            assert isinstance(raised.value.__cause__, sqlite3.OperationalError)
        else:
            assert _fetch(root, _REGISTRY_URL) == payload
    with contextlib.closing(connect(root / _cache._BFC_DB_NAME)) as db:
        assert (db.execute(query).fetchone() is not None) == (not read_only_db)


def test_biocfilecache_recovers_an_unversioned_legacy_registry(
    tmp_path: pathlib.Path,
) -> None:
    """Restore a missing version row without replacing legacy resources."""
    source = tmp_path / "source.gz"
    source.write_bytes(b"cached")
    root = tmp_path / "cache"
    payload = _add_relative_record(root, _REGISTRY_URL, source)
    database = root / _cache._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("DELETE FROM metadata WHERE key = 'schema_version'")

    assert _cache._biocfilecache_path(_REGISTRY_URL, root) == payload
    assert payload.read_bytes() == b"cached"
    with contextlib.closing(sqlite3.connect(database)) as db:
        assert db.execute("SELECT value FROM metadata").fetchone() == (
            _cache._BFC_SCHEMA_VERSION,
        )


def test_cache_utils_can_load_without_fork_hooks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Load cache utilities on platforms that cannot register fork hooks."""
    monkeypatch.delattr(os, "register_at_fork", raising=False)
    utilities = runpy.run_path(_cache.__file__)
    assert utilities["_BFC_ACTIVE"] == {}


def test_cache_fork_hook_retains_only_open_connections(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reset inherited locks and keep an open connection out of child use."""
    pytest.importorskip("pybiocfilecache")
    active_lock = threading.Lock()
    monkeypatch.setattr(_cache, "_BFC_ACTIVE_LOCK", active_lock)
    monkeypatch.setattr(_cache, "_BFC_ACTIVE", {})
    monkeypatch.setattr(_cache, "_BFC_INHERITED_CONNECTIONS", [])

    with (
        _cache._biocfilecache_registry(tmp_path) as registry,
        _cache._biocfilecache_registry(tmp_path / "idle"),
    ):
        assert registry.lookup(_REGISTRY_URL) is None
        connection = registry._connection
        _cache._reset_cache_locks_after_fork()
        assert not _cache._BFC_ACTIVE
        assert _cache._BFC_ACTIVE_LOCK is not active_lock
        assert _cache._BFC_INHERITED_CONNECTIONS == [connection]
        assert connection.execute("SELECT 1").fetchone() == (1,)
    registry.close()


def test_biocfilecache_read_only_unc_uri(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Pass UNC paths to SQLite through a URI with a local authority."""
    pytest.importorskip("pybiocfilecache")
    _cache._biocfilecache_path(_REGISTRY_URL, tmp_path)
    connect = mock.Mock(
        return_value=sqlite3.connect(tmp_path / _cache._BFC_DB_NAME)
    )
    monkeypatch.setattr(sqlite3, "connect", connect)
    monkeypatch.setattr(
        pathlib.Path,
        "as_uri",
        lambda path: "file://server/share/BiocFileCache.sqlite",
    )
    registry = _cache._BiocFileCacheRegistry(tmp_path)
    with contextlib.closing(registry._connect(read_only=True)) as db:
        assert db.execute("SELECT value FROM metadata").fetchone() == (
            _cache._BFC_SCHEMA_VERSION,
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
    monkeypatch.setattr(_cache, "_biocfilecache_file_lock", lock)
    with (
        _cache._biocfilecache_registry(tmp_path) as registry,
        pytest.raises(OSError, match="lock failure"),
        registry._database(write=write),
    ):
        pytest.fail("Opened a registry without acquiring its lock")
    lock.assert_called_once_with(tmp_path / _cache._BFC_LOCK_NAME, write=True)


def test_biocfilecache_propagates_an_unexpected_index_error(
    tmp_path: pathlib.Path,
) -> None:
    """Allow lookup and report an index creation failure on registration."""
    pytest.importorskip("pybiocfilecache")
    path = _cache._biocfilecache_path(_REGISTRY_URL, tmp_path)
    path.touch()
    with _cache._biocfilecache_registry(tmp_path) as registry:
        with registry._database(write=True) as db, db:
            db.execute("CREATE TABLE recount3_resource_rname (name TEXT)")
        assert _cache._biocfilecache_path(_REGISTRY_URL, tmp_path) == path
        with pytest.raises(
            errors.CacheError, match="already a table"
        ) as raised:
            _fetch(tmp_path, _REGISTRY_URL)
        assert isinstance(raised.value.__cause__, sqlite3.OperationalError)


@pytest.mark.parametrize("has_staged_file", [False, True])
def test_biocfilecache_verifies_the_payload_before_hashing(
    tmp_path: pathlib.Path, has_staged_file: bool
) -> None:
    """Retry a vanished cache hit and report a vanished staged download."""
    pytest.importorskip("pybiocfilecache")
    payload = tmp_path / "missing"
    with _cache._biocfilecache_registry(tmp_path) as registry:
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
    version = _cache._payload_version(payload)
    payload.write_bytes(b"newer payload")
    with _cache._biocfilecache_registry(tmp_path) as registry:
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
    prefix = _cache._BFC_STAGING_PREFIX
    (tmp_path / (prefix + "file")).touch()
    directory = tmp_path / (prefix + "directory")
    directory.mkdir()
    (directory / "nested").mkdir()
    staged = directory / "staged"
    staged.touch()
    assert list(_cache._cache_staging_files(tmp_path)) == [staged]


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
    with _cache._biocfilecache_registry(tmp_path) as registry:
        assert registry.lookup(_REGISTRY_URL) is not None

        def fetch_in_child() -> None:
            with _cache._biocfilecache_registry(tmp_path) as child_registry:
                assert child_registry is not registry
                assert _fetch(tmp_path, _REGISTRY_URL) == payload

        child = multiprocessing.get_context("fork").Process(
            target=fetch_in_child
        )
        with registry._db_lock, _filesystem._path_lock_for_path(payload):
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
    path = tmp_path / _cache._BFC_LOCK_NAME
    path.write_bytes(b"existing")
    fds = []

    def lock(fd: int, operation: int, length: int) -> None:
        assert operation == 17 and length == 1
        assert os.lseek(fd, 0, os.SEEK_CUR) == 0
        fds.append(fd)
        if failure is not None and len(fds) == 1:
            raise OSError(failure, "locking error")

    monkeypatch.setattr(_cache, "os", types.SimpleNamespace(name="nt"))
    monkeypatch.setitem(
        sys.modules, "msvcrt", types.SimpleNamespace(locking=lock, LK_LOCK=17)
    )
    if failure == errno.EBADF:
        with (
            pytest.raises(OSError, match="locking error"),
            _cache._biocfilecache_file_lock(path, write=False),
        ):
            pytest.fail("Acquired a lock with an invalid descriptor")
        assert len(fds) == 1
    else:
        with _cache._biocfilecache_file_lock(path, write=False):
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
    database = tmp_path / _cache._BFC_DB_NAME
    urls = [f"https://example.org/{i}" for i in range(3)]
    _cache._biocfilecache_path(urls[0], tmp_path)
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executescript("""
            CREATE TRIGGER reject_fixture BEFORE UPDATE OF rid ON resource
            WHEN NEW.rname = 'https://example.org/1'
            BEGIN SELECT RAISE(ABORT, 'fixture rejected'); END;
            """)

    barrier = threading.Barrier(3, timeout=5)
    monkeypatch.setattr(_cache, "_BFC_BATCH_WAIT", 5)
    if split_batch:
        monkeypatch.setattr(_cache, "_BFC_BATCH_SIZE", 2)
        monkeypatch.setattr(
            _cache._BiocFileCacheRegistry,
            "_batch_ready",
            lambda registry: len(registry._pending) == 3,
        )

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"transferred")
        barrier.wait()

    with futures.ThreadPoolExecutor(3) as pool:
        pending = [
            pool.submit(
                _cache._ensure_biocfilecache,
                url,
                tmp_path,
                transfer,
                refresh=False,
            )
            for url in urls
        ]
        assert pending[0].exception(timeout=10) is None
        with pytest.raises(
            errors.CacheError, match="fixture rejected"
        ) as raised:
            pending[1].result(timeout=10)
        assert isinstance(raised.value.__cause__, sqlite3.IntegrityError)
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
        path = _cache._ensure_biocfilecache(
            url, tmp_path, transfer, refresh=False
        )
        assert path.read_bytes() == b"transferred"
        transfer.assert_not_called()
    assert len(_cache._biocfilecache_paths(tmp_path)) == 3
    assert not _cache._BFC_ACTIVE


def test_biocfilecache_failed_publish_preserves_other_web_refreshes(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A filesystem error rolls back validators only for the blocked path."""
    pytest.importorskip("pybiocfilecache")
    urls = [f"https://example.org/{name}.gz" for name in ("good", "blocked")]
    good, blocked = tmp_path / "good.gz", tmp_path / "blocked.gz"
    good.write_bytes(b"original")
    blocked.mkdir()
    _cache._biocfilecache_path(urls[0], tmp_path)
    database = tmp_path / _cache._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.executemany(
            """INSERT INTO resource (rname, rpath, rtype, etag)
            VALUES (?, ?, 'web', 'original')""",
            zip(urls, [good.name, blocked.name], strict=True),
        )

    barrier = threading.Barrier(2, timeout=5)
    monkeypatch.setattr(_cache, "_BFC_BATCH_WAIT", 5)

    def transfer(path: pathlib.Path) -> None:
        path.write_bytes(b"refreshed")
        barrier.wait()

    with futures.ThreadPoolExecutor(2) as pool:
        ready, failing = [
            pool.submit(
                _cache._ensure_biocfilecache,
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
    _cache._biocfilecache_path(urls[0], tmp_path)
    database = tmp_path / _cache._BFC_DB_NAME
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

    monkeypatch.setattr(_cache, "_BFC_BATCH_WAIT", 5)
    if split_batch:
        monkeypatch.setattr(_cache, "_BFC_BATCH_SIZE", 1)
    monkeypatch.setattr(_cache._BiocFileCacheRegistry, "_batch_ready", ready)
    with futures.ThreadPoolExecutor(2) as pool:
        pending = [
            pool.submit(
                _cache._ensure_biocfilecache,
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
                errors.CacheError, match="batch rolled back"
            ) as raised:
                request.result(timeout=10)
            assert isinstance(raised.value.__cause__, sqlite3.IntegrityError)

    if split_batch:
        assert first.read_bytes() == b"refreshed"
    elif previous == "missing":
        assert not first.exists()
    else:
        assert first.read_bytes() == b"original"
    assert second.read_bytes() == b"original"
    assert not list(tmp_path.glob(_cache._BFC_STAGING_PREFIX + "*"))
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
        _cache._BiocFileCacheRegistry._publish(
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
    commit = _cache._BiocFileCacheRegistry._commit

    def replace_then_commit(registry, batch):
        if competing.exists():
            competing.replace(path)
        commit(registry, batch)

    def transfer(destination: pathlib.Path) -> None:
        assert refresh
        destination.write_bytes(b"refreshed")

    monkeypatch.setattr(
        _cache._BiocFileCacheRegistry, "_commit", replace_then_commit
    )
    assert (
        _cache._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=refresh
        )
        == path
    )
    expected = b"refreshed" if refresh else b"other process"
    assert path.read_bytes() == expected
    with contextlib.closing(
        sqlite3.connect(tmp_path / _cache._BFC_DB_NAME)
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
    commit = _cache._BiocFileCacheRegistry._commit
    links = []

    def link_then_commit(registry, batch):
        link = tmp_path / f"output-{len(links)}"
        os.link(path, link)
        links.append(link)
        commit(registry, batch)

    monkeypatch.setattr(
        _cache._BiocFileCacheRegistry, "_commit", link_then_commit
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
                sqlite3.connect(tmp_path / _cache._BFC_DB_NAME)
            ) as db,
            db,
        ):
            db.execute(
                """INSERT INTO resource (rname, rpath, rtype, fpath)
                VALUES (?, ?, 'web', ?)""",
                (_REGISTRY_URL, other.name, _REGISTRY_URL),
            )

    assert (
        _cache._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=False
        )
        == other
    )
    assert other.read_bytes() == b"from R"
    _cache._remove_biocfilecache_files(tmp_path, [other])
    fallback = tmp_path / _cache._cache_key_for_url(_REGISTRY_URL)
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
    database = root / _cache._BFC_DB_NAME
    with contextlib.closing(sqlite3.connect(database)) as db, db:
        db.execute("UPDATE resource SET rtype = 'web'")

    def transfer(destination: pathlib.Path) -> None:
        destination.write_bytes(b"download")
        with contextlib.closing(sqlite3.connect(database)) as db, db:
            db.execute("UPDATE resource SET rtype = 'local'")

    assert (
        _cache._ensure_biocfilecache(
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
                sqlite3.connect(tmp_path / _cache._BFC_DB_NAME)
            ) as db,
            db,
        ):
            db.executemany(
                "INSERT INTO resource (rname) VALUES (?)",
                [(_REGISTRY_URL,), (_REGISTRY_URL,)],
            )

    with pytest.raises(errors.CacheError, match="Multiple BiocFileCache"):
        _cache._ensure_biocfilecache(
            _REGISTRY_URL, tmp_path, transfer, refresh=False
        )


def test_biocfilecache_reports_a_continuously_changing_entry(
    tmp_path: pathlib.Path,
) -> None:
    """A conflicting registry stays bounded by a small number of attempts."""
    pytest.importorskip("pybiocfilecache")
    with (
        mock.patch.object(
            _cache._BiocFileCacheRegistry, "register", return_value=False
        ) as register,
        pytest.raises(errors.CacheError, match="entry changed during download"),
    ):
        _fetch(tmp_path, _REGISTRY_URL)
    assert register.call_count == 3


def test_cache_path_preserves_existing_filename_with_query(
    tmp_path: pathlib.Path,
) -> None:
    """A cache written before the module split remains addressable."""
    url = "https://example.org/counts.tsv.gz?version=2"
    expected = tmp_path / "3b1c8de9b56bbf3c__counts.tsv.gz"
    expected.write_bytes(b"previous download")
    assert _cache._cache_path(url, tmp_path) == expected
    assert (
        _cache._cache_path(url, tmp_path).read_bytes() == b"previous download"
    )
