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
"""Locate cached resources by URL and maintain the shared BiocFileCache.

The native cache names each file with a hash of the full URL and the original
basename. In a cache shared with R, the SQLite registry maps the exact URL to
its payload path. An existing entry can point to a file with a different name.

For shared-cache downloads, :mod:`recount3.resource` supplies a transfer
function that writes to a staging file. This module coordinates publication of
the completed file with its registry transaction. It also identifies registered
payloads, registry files, and staging files for cache inspection and cleanup
in :mod:`recount3.config`.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
import concurrent.futures
import contextlib
import dataclasses
import datetime
import errno
import hashlib
import os
import pathlib
import shutil
import sqlite3
import tempfile
import threading
import urllib.parse

from recount3 import _filesystem
from recount3 import _optional
from recount3 import errors

_BFC_DB_NAME = "BiocFileCache.sqlite"
_BFC_LOCK_NAME = _BFC_DB_NAME + ".LOCK"
_BFC_STAGING_PREFIX = ".recount3-cache-staging-"
_BFC_SCHEMA_VERSION = "0.99.4"
_BFC_SCHEMA = """
    BEGIN IMMEDIATE;
    CREATE TABLE IF NOT EXISTS metadata (key TEXT UNIQUE NOT NULL, value TEXT);
    CREATE TABLE IF NOT EXISTS resource (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        rid TEXT,
        rname TEXT,
        create_time DATETIME DEFAULT CURRENT_TIMESTAMP,
        access_time DATETIME DEFAULT CURRENT_TIMESTAMP,
        rpath TEXT,
        rtype TEXT,
        fpath TEXT,
        last_modified_time DATETIME DEFAULT NA,
        etag TEXT DEFAULT NA,
        expires DATETIME DEFAULT NA
    );
"""
_BFC_BATCH_SIZE = 16
_BFC_BATCH_WAIT = 0.002

_BFC_ACTIVE_LOCK = threading.Lock()
_BFC_ACTIVE: dict[str, _BiocFileCacheRegistry] = {}
_BFC_INHERITED_CONNECTIONS: list[sqlite3.Connection] = []


def _reset_cache_locks_after_fork() -> None:
    """Give the child fresh locks and keep inherited connections dormant.

    Retain references to inherited SQLite connections for the lifetime of
    the child to avoid closing them after the fork.

    Examples:
        The registry map is empty after the reset::

            _reset_cache_locks_after_fork()
            assert not _BFC_ACTIVE
    """
    global _BFC_ACTIVE_LOCK  # noqa: PLW0603
    _BFC_ACTIVE_LOCK = threading.Lock()
    _BFC_INHERITED_CONNECTIONS.extend(
        registry._connection
        for registry in _BFC_ACTIVE.values()
        if registry._connection is not None
    )
    _BFC_ACTIVE.clear()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_reset_cache_locks_after_fork)


class _CacheMissError(FileNotFoundError):
    """Signal an absent payload, the only failure that may trigger a download.

    Examples:
        >>> try:
        ...     _require_payload(pathlib.Path("missing.gz"))
        ... except _CacheMissError as exc:
        ...     exc.filename
        'missing.gz'
    """


class _DuplicateCacheEntryError(errors.CacheError, ValueError):
    """Report duplicate URLs, catchable by existing ValueError handlers.

    Examples:
        >>> issubclass(_DuplicateCacheEntryError, errors.CacheError)
        True
        >>> issubclass(_DuplicateCacheEntryError, ValueError)
        True
    """


@contextlib.contextmanager
def _biocfilecache_file_lock(
    path: pathlib.Path, *, write: bool
) -> Iterator[None]:
    """Acquire the same byte-range lock as R's BiocFileCache.

    On Unix, R relies on POSIX record locks with SQLite's ``unix-none`` VFS.
    Closing the lock file releases the lock, including on error.
    On Windows, retry when ``LK_LOCK`` exhausts its attempts on a busy lock.

    Args:
        path: Registry lock file. A write lock creates it if absent.
        write: Request an exclusive lock on Unix. Windows always uses an
            exclusive lock on the first byte.

    Yields:
        Control while the lock is held.

    Raises:
        FileNotFoundError: If a read lock is requested and ``path`` is absent.
        OSError: If the lock file cannot be opened or locked. On Windows, a
            busy lock is retried rather than reported.

    Examples:
        >>> with tempfile.TemporaryDirectory() as root:
        ...     lock = pathlib.Path(root) / _BFC_LOCK_NAME
        ...     with _biocfilecache_file_lock(lock, write=True):
        ...         lock.exists()
        True
    """
    with path.open("a+b" if write else "rb") as handle:
        if os.name == "nt":
            import msvcrt

            handle.seek(0)
            while True:
                try:
                    msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
                    break
                except OSError as exc:
                    if exc.errno != errno.EDEADLK:
                        raise
        else:
            import fcntl

            operation = fcntl.LOCK_EX if write else fcntl.LOCK_SH
            fcntl.lockf(handle.fileno(), operation)
        yield


def _require_payload(path: pathlib.Path) -> None:
    """Separate a cache miss from failures opening the registry or lock.

    Args:
        path: Path to a cached payload.

    Raises:
        _CacheMissError: If the payload does not exist.
        OSError: If the payload cannot be accessed for another reason.

    Examples:
        >>> try:
        ...     _require_payload(pathlib.Path("missing.gz"))
        ... except _CacheMissError as exc:
        ...     print(exc.strerror)
        Missing cache payload
    """
    try:
        path.stat()
    except FileNotFoundError as exc:
        raise _CacheMissError(
            errno.ENOENT, "Missing cache payload", str(path)
        ) from exc


def _payload_version(path: pathlib.Path | int) -> tuple[int, ...] | None:
    """Identify a payload without using timestamps changed by reads or links.

    Args:
        path: Payload path, or the descriptor of an open payload.

    Returns:
        The device, inode, size, and modification time in nanoseconds, or None
        if the path does not exist.

    Raises:
        OSError: If the payload cannot be accessed for another reason.

    Examples:
        >>> _payload_version(pathlib.Path("missing.gz")) is None
        True
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "counts.gz"
        ...     _ = path.write_bytes(b"counts")
        ...     before = _payload_version(path)
        ...     _ = path.write_bytes(b"new counts")
        ...     before == _payload_version(path)
        False
    """
    try:
        info = os.fstat(path) if isinstance(path, int) else path.stat()
    except FileNotFoundError:
        return None
    return (
        info.st_dev,
        info.st_ino,
        info.st_size,
        info.st_mtime_ns,
    )


@dataclasses.dataclass(frozen=True, slots=True)
class _BiocFileCacheEntry:
    """One row of the registry's ``resource`` table.

    Attributes:
        id: Primary key of the row.
        rpath: Payload path as stored, absolute or relative to the cache root.
        rtype: Resource type set by the writer. recount3 registers ``"local"``
            payloads; R also uses ``"web"`` for files it can refresh.

    Examples:
        >>> entry = _BiocFileCacheEntry(1, "/cache/counts.gz", "local")
        >>> entry == _BiocFileCacheEntry(1, "/cache/counts.gz", "local")
        True
    """

    id: int
    rpath: str
    rtype: str


@dataclasses.dataclass(frozen=True, slots=True)
class _BiocFileCacheWrite:
    """One pending registration and the state it was based on.

    Attributes:
        url: Exact URL used as the registry key.
        path: Final payload path.
        previous: Entry observed before the transfer or cache hit, or None if
            the URL was not registered.
        checksum: Digest of the payload, or None for an entry of type ``"web"``.
        version: Payload version hashed on a cache hit, used to detect a
            concurrent replacement. None for a staged download or when no
            checksum was needed.
        staged: Temporary file containing a completed download, or None on a
            cache hit.
        result: Future resolved with the outcome after the batch commits.

    Examples:
        ::

            request = _BiocFileCacheWrite(
                url="http://duffel.rail.bio/recount3/human/homes_index",
                path=pathlib.Path("homes_index"),
                previous=None,
                checksum=None,
                version=None,
                staged=None,
            )
            assert not request.result.done()
    """

    url: str
    path: pathlib.Path
    previous: _BiocFileCacheEntry | None
    checksum: str | None
    version: tuple[int, ...] | None
    staged: pathlib.Path | None
    result: concurrent.futures.Future[bool] = dataclasses.field(
        default_factory=concurrent.futures.Future, init=False
    )


@contextlib.contextmanager
def _registry_errors(root: pathlib.Path) -> Iterator[None]:
    """Translate SQLite failures without masking payload or lock errors.

    Args:
        root: Cache directory named in the error message.

    Yields:
        Control while SQLite errors are translated.

    Raises:
        recount3.errors.CacheError: If the body raises :exc:`sqlite3.Error`,
            which is chained as the cause. Other exceptions propagate.

    Examples:
        >>> try:
        ...     with _registry_errors(pathlib.Path("cache")):
        ...         raise sqlite3.OperationalError("database is locked")
        ... except errors.CacheError as exc:
        ...     print(repr(exc.__cause__))
        OperationalError('database is locked')
    """
    try:
        yield
    except sqlite3.Error as exc:
        raise errors.CacheError(
            f"BiocFileCache registry {root / _BFC_DB_NAME}: {exc}"
        ) from exc


class _BiocFileCacheRegistry:
    """Share a connection among active callers for one canonical cache root.

    Obtain an instance from :func:`_biocfilecache_registry`, which counts the
    callers and closes the connection after the last one leaves.

    Attributes:
        root: Resolved cache directory.

    Examples:
        ::

            with _biocfilecache_registry(root) as registry:
                entry = registry.lookup("http://example.com/counts.gz")
                path = registry.payload("http://example.com/counts.gz", entry)
    """

    def __init__(self, root: pathlib.Path) -> None:
        """Prepare the registry state without opening the database.

        Args:
            root: Resolved cache directory.
        """
        self.root = root
        self._connection: sqlite3.Connection | None = None
        self._url_index_checked = False
        self._db_lock = threading.Lock()
        self._condition = threading.Condition()
        self._pending: list[_BiocFileCacheWrite] = []
        self._users = 0

    def _connect(self, *, read_only: bool = False) -> sqlite3.Connection:
        """Open a registry and validate its schema version.

        Writable opens can finish legacy initialization if the tables exist
        but the schema version is missing. Read-only opens use a SQLite URI
        with a local authority, including for Windows UNC paths.

        Args:
            read_only: Open the database in read-only mode.

        Returns:
            A connection to the validated registry.

        Raises:
            recount3.errors.CacheError: Unsupported registry schema version.
            sqlite3.Error: The database cannot be opened, read, or initialized.

        Examples:
            ::

                registry = _BiocFileCacheRegistry(pathlib.Path.cwd())
                with contextlib.closing(registry._connect()) as db:
                    count = db.execute("SELECT COUNT(*) FROM resource")
                    count.fetchone()  # (0,)
        """
        path = self.root / _BFC_DB_NAME
        database: str | pathlib.Path = path
        if read_only:
            uri_path = path.as_uri().removeprefix("file://")
            if not uri_path.startswith("/"):
                uri_path = "//" + uri_path
            database = f"file://{uri_path}?mode=ro"
        with contextlib.ExitStack() as stack:
            db = sqlite3.connect(
                database, uri=read_only, check_same_thread=False
            )
            stack.callback(db.close)
            has_metadata = db.execute(
                "SELECT 1 FROM sqlite_master "
                "WHERE type = 'table' AND name = 'metadata'"
            ).fetchone()
            row = None
            if has_metadata:
                row = db.execute(
                    "SELECT value FROM metadata WHERE key = 'schema_version'"
                ).fetchone()
            if row is None and not read_only:
                with db:
                    db.executescript(_BFC_SCHEMA)
                    db.execute(
                        "INSERT INTO metadata VALUES ('schema_version', ?)",
                        (_BFC_SCHEMA_VERSION,),
                    )
            elif row != (_BFC_SCHEMA_VERSION,):
                raise errors.CacheError(
                    f"Database version is not {_BFC_SCHEMA_VERSION}."
                )
            stack.pop_all()
            return db

    @contextlib.contextmanager
    def _database(self, *, write: bool = False) -> Iterator[sqlite3.Connection]:
        """Hold the registry lock while a caller uses the connection.

        Read-only snapshots can lack R's lock file. When the lock file exists,
        open it for reading if write access is unavailable.

        Args:
            write: Require a writable connection and an exclusive lock.

        Yields:
            The registry connection.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If SQLite fails or the schema version is
                unsupported.
            OSError: If the cache directory or lock file cannot be accessed.
                Without write access, reads fall back to a read-only connection,
                while writes raise.

        Examples:
            ::

                with _biocfilecache_registry(root) as registry:
                    with registry._database() as db:
                        rows = db.execute("SELECT rname FROM resource")
                        urls = [url for (url,) in rows]
        """
        lock = self.root / _BFC_LOCK_NAME
        with (
            self._db_lock,
            _registry_errors(self.root),
            contextlib.ExitStack() as stack,
        ):
            if self._connection is None:
                pybiocfilecache = _optional.import_optional_module(
                    "pybiocfilecache"
                )
                config = pybiocfilecache.CacheConfig(self.root)
                self._hash_algorithm = config.hash_algorithm
                self.root.mkdir(parents=True, exist_ok=True)
            try:
                stack.enter_context(
                    _biocfilecache_file_lock(
                        lock, write=write or self._connection is None
                    )
                )
            except OSError as exc:
                if write or exc.errno not in (
                    errno.EACCES,
                    errno.EPERM,
                    errno.EROFS,
                ):
                    raise
                with contextlib.suppress(FileNotFoundError):
                    stack.enter_context(
                        _biocfilecache_file_lock(lock, write=False)
                    )
                with contextlib.closing(self._connect(read_only=True)) as db:
                    yield db
                return
            if self._connection is None:
                self._connection = self._connect()
            yield self._connection

    def close(self) -> None:
        """Release the connection when the final caller leaves.

        A registry that was never opened is left unchanged.

        Raises:
            recount3.errors.CacheError: If SQLite cannot close the connection.

        Examples:
            >>> _BiocFileCacheRegistry(pathlib.Path("cache")).close()
        """
        if self._connection is not None:
            with _registry_errors(self.root):
                self._connection.close()

    @staticmethod
    def _lookup(db: sqlite3.Connection, url: str) -> _BiocFileCacheEntry | None:
        """Find the one entry registered for a URL on an open connection.

        Args:
            db: Registry connection.
            url: Exact URL used as the registry key.

        Returns:
            The registered entry, or None if the URL is not registered.

        Raises:
            _DuplicateCacheEntryError: If several rows share the URL.
            sqlite3.Error: If the query fails.

        Examples:
            >>> db = sqlite3.connect(":memory:")
            >>> _ = db.executescript(_BFC_SCHEMA)
            >>> url = "http://example.com/a.gz"
            >>> _BiocFileCacheRegistry._lookup(db, url) is None
            True
            >>> _ = db.execute(
            ...     "INSERT INTO resource (rname, rpath) VALUES (?, ?)",
            ...     (url, "/cache/a.gz"),
            ... )
            >>> _BiocFileCacheRegistry._lookup(db, url).rpath
            '/cache/a.gz'
            >>> db.close()
        """
        rows = db.execute(
            "SELECT id, rpath, rtype FROM resource WHERE rname = ? LIMIT 2",
            (url,),
        ).fetchall()
        if len(rows) > 1:
            raise _DuplicateCacheEntryError(
                f"Multiple BiocFileCache entries for URL: {url}"
            )
        return _BiocFileCacheEntry(*rows[0]) if rows else None

    def lookup(self, url: str) -> _BiocFileCacheEntry | None:
        """Return the one registered entry for the exact URL.

        Args:
            url: Exact URL used as the registry key.

        Returns:
            The registered entry, or None if the URL is not registered.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If the registry fails or several rows
                share the URL.
            OSError: If the cache directory or lock file cannot be accessed.

        Examples:
            ::

                with _biocfilecache_registry(root) as registry:
                    if registry.lookup("http://example.com/counts.gz") is None:
                        print("Not registered")
        """
        with self._database() as db:
            return self._lookup(db, url)

    def payload(
        self, url: str, entry: _BiocFileCacheEntry | None
    ) -> pathlib.Path:
        """Use the registered destination, or the native URL-hash filename.

        Args:
            url: Exact URL used as the registry key.
            entry: Entry registered for the URL, or None if there is none.

        Returns:
            The payload path. It is not checked for existence.

        Raises:
            recount3.errors.CacheError: If the registered path is malformed.

        Examples:
            >>> registry = _BiocFileCacheRegistry(pathlib.Path("cache"))
            >>> registry.payload("http://example.com/a.gz", None).name
            '28f2bdbe582dc939__a.gz'
            >>> entry = _BiocFileCacheEntry(1, "renamed.gz", "local")
            >>> registry.payload("http://example.com/a.gz", entry).name
            'renamed.gz'
        """
        if entry is None:
            return self.root / _cache_key_for_url(url)
        return self._registered_path(entry.rpath)

    def _registered_path(self, path: str) -> pathlib.Path:
        """Resolve a stored path, rejecting missing or malformed values first.

        Args:
            path: Path from the registry, absolute or relative to the cache
                root.

        Returns:
            The resolved absolute path.

        Raises:
            recount3.errors.CacheError: If the value is empty, is not a string,
                or contains a NUL character.

        Examples:
            >>> registry = _BiocFileCacheRegistry(pathlib.Path("cache"))
            >>> registry._registered_path("counts.gz").name
            'counts.gz'
            >>> registry._registered_path("")
            Traceback (most recent call last):
                ...
            recount3.errors.CacheError: Invalid BiocFileCache path: ''
        """
        if not isinstance(path, str) or not path or "\0" in path:
            raise errors.CacheError(f"Invalid BiocFileCache path: {path!r}")
        return (self.root / path).resolve()

    def register(
        self,
        url: str,
        path: pathlib.Path,
        previous: _BiocFileCacheEntry | None,
        *,
        staged: pathlib.Path | None = None,
    ) -> bool:
        """Publish the payload and wait for its transaction to commit.

        The first ready writer waits briefly for other callers to join the
        batch. Each caller holds its payload lock through the commit.

        Args:
            url: Exact URL used as the registry key.
            path: Final payload path.
            previous: Entry observed before the transfer or cache hit.
            staged: Temporary file containing a completed download.

        Returns:
            True if the registration committed, or False if a registry
            change requires another attempt.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.DownloadError: If the staged file cannot be moved to
                its destination.
            recount3.errors.CacheError: If the registry fails or several rows
                share the URL.
            OSError: If the payload, cache directory, or lock file cannot be
                accessed, or the staged file is missing.

        Examples:
            Register a payload that is already in place::

                url = "http://example.com/counts.gz"
                with _biocfilecache_registry(root) as registry:
                    entry = registry.lookup(url)
                    path = registry.payload(url, entry)
                    _ = path.write_bytes(b"counts")
                    registered = registry.register(url, path, entry)
        """
        checksum = None
        version = None
        if previous is None or previous.rtype != "web":
            digest = hashlib.new(self._hash_algorithm, usedforsecurity=False)
            try:
                with (staged or path).open("rb") as handle:
                    if staged is None:
                        version = _payload_version(handle.fileno())
                    for chunk in iter(lambda: handle.read(256 * 1024), b""):
                        digest.update(chunk)
            except FileNotFoundError:
                if staged is not None:
                    raise
                return False
            checksum = digest.hexdigest()

        request = _BiocFileCacheWrite(
            url, path, previous, checksum, version, staged
        )
        with self._condition:
            leader = not self._pending
            self._pending.append(request)
            if leader:
                try:
                    self._condition.wait_for(self._batch_ready, _BFC_BATCH_WAIT)
                    for start in range(0, len(self._pending), _BFC_BATCH_SIZE):
                        self._commit(
                            self._pending[start : start + _BFC_BATCH_SIZE]
                        )
                except BaseException as exc:
                    for pending in self._pending:
                        if not pending.result.done():
                            pending.result.set_exception(exc)
                finally:
                    self._pending.clear()
            else:
                self._condition.notify()
        with _registry_errors(self.root):
            return request.result.result()

    def _batch_ready(self) -> bool:
        """Report whether the pending batch has no more callers to wait for.

        Returns:
            True once every active caller has queued a registration or the batch
            is full.

        Examples:
            >>> _BiocFileCacheRegistry(pathlib.Path("cache"))._batch_ready()
            True
        """
        with _BFC_ACTIVE_LOCK:
            return len(self._pending) >= min(self._users, _BFC_BATCH_SIZE)

    def _commit(self, batch: list[_BiocFileCacheWrite]) -> None:
        """Commit a batch and resolve each caller's result.

        Build the URL index during registration and retain the ability to undo
        published files until SQLite commits. A failure confined to one
        registration is stored in that caller's result while the rest of the
        batch continues.

        Args:
            batch: Pending registrations to apply in one transaction.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If SQLite fails for the whole batch.
            OSError: If the lock file cannot be accessed, or a registration
                fails after SQLite has rolled back the transaction.

        Examples:
            :meth:`register` commits its queue this way and then reads the
            outcome of its own request::

                registry._commit([request])
                committed = request.result.result()
        """
        results: list[bool | Exception] = []
        with self._database(write=True) as db, contextlib.ExitStack() as undo:
            with db:
                db.execute("BEGIN IMMEDIATE")
                if not self._url_index_checked:
                    db.execute(
                        "CREATE INDEX IF NOT EXISTS recount3_resource_rname "
                        "ON resource (rname)"
                    )
                for request in batch:
                    db.execute("SAVEPOINT registration")
                    try:
                        outcome = self._apply(db, request)
                        if outcome and request.staged is not None:
                            self._publish(
                                request.url, request.staged, request.path, undo
                            )
                    except (
                        errors.DownloadError,
                        OSError,
                        sqlite3.IntegrityError,
                        errors.CacheError,
                    ) as exc:
                        if not db.in_transaction:
                            raise
                        db.execute("ROLLBACK TO registration")
                        results.append(exc)
                    else:
                        results.append(outcome)
                    db.execute("RELEASE registration")
            self._url_index_checked = True
            undo.pop_all()
        for request, outcome in zip(batch, results, strict=True):
            if isinstance(outcome, Exception):
                request.result.set_exception(outcome)
            else:
                request.result.set_result(outcome)

    def _apply(
        self, db: sqlite3.Connection, request: _BiocFileCacheWrite
    ) -> bool:
        """Apply one registration if it still matches the registry.

        A concurrent writer can register the same payload or switch the URL
        to an R-managed path. Access times use naive local time to match the
        shared registry.

        Args:
            db: Connection inside the current write transaction.
            request: Registration and its pre-transfer registry entry.

        Returns:
            True if the update was applied, or False if the caller needs to
            look up the new path or compute a checksum.

        Raises:
            _DuplicateCacheEntryError: If several rows share the URL.
            recount3.errors.CacheError: If the registered path is malformed.
            sqlite3.Error: If a statement fails.
            OSError: If the payload cannot be accessed.

        Examples:
            ::

                with registry._database(write=True) as db, db:
                    applied = registry._apply(db, request)
        """
        entry = self._lookup(db, request.url)
        if entry != request.previous:
            if (
                request.path.resolve()
                != self.payload(request.url, entry).resolve()
            ):
                return False
            if (entry is None or entry.rtype != "web") and (
                request.checksum is None
            ):
                return False
        if request.version is not None and (
            _payload_version(request.path) != request.version
        ):
            return False
        now = (
            datetime.datetime.now(datetime.timezone.utc)
            .astimezone()
            .replace(tzinfo=None)
            .isoformat(" ")
        )
        if entry is None:
            path = str(
                request.path.resolve()
                if request.staged is None
                else request.path.parent.resolve() / request.path.name
            )
            cursor = db.execute(
                """INSERT INTO resource
                (rname, rpath, rtype, fpath, etag, last_modified_time, expires)
                VALUES (?, ?, 'local', ?, ?, NULL, NULL)""",
                (request.url, path, path, request.checksum),
            )
            db.execute(
                "UPDATE resource SET rid = ? WHERE id = ?",
                (f"BFC{cursor.lastrowid}", cursor.lastrowid),
            )
        elif entry.rtype != "web":
            db.execute(
                "UPDATE resource SET access_time = ?, etag = ? WHERE id = ?",
                (now, request.checksum, entry.id),
            )
        elif request.staged is not None:
            db.execute(
                """UPDATE resource SET access_time = ?, etag = NULL,
                last_modified_time = NULL, expires = NULL WHERE id = ?""",
                (now, entry.id),
            )
        else:
            db.execute(
                "UPDATE resource SET access_time = ? WHERE id = ?",
                (now, entry.id),
            )
        return True

    @staticmethod
    def _publish(
        url: str,
        staged: pathlib.Path,
        path: pathlib.Path,
        undo: contextlib.ExitStack,
    ) -> None:
        """Replace a payload with a way to undo it if SQLite rolls back.

        Args:
            url: Resource URL named in the error message.
            staged: Completed download in a staging directory.
            path: Destination of the payload.
            undo: Stack that receives a callback restoring the previous payload,
                or removing the new one if there was none.

        Raises:
            recount3.errors.DownloadError: If the previous payload cannot be
                backed up or the staged file cannot be moved into place.

        Examples:
            >>> with tempfile.TemporaryDirectory() as root:
            ...     path = pathlib.Path(root) / "counts.gz"
            ...     staged = pathlib.Path(root) / "staged.gz"
            ...     _ = path.write_text("old")
            ...     _ = staged.write_text("new")
            ...     with contextlib.ExitStack() as undo:
            ...         _BiocFileCacheRegistry._publish(
            ...             "http://example.com/counts.gz", staged, path, undo
            ...         )
            ...         published = path.read_text()
            ...     published, path.read_text()  # Leaving undo restores it.
            ('new', 'old')
        """
        backup = None
        try:
            is_symlink = path.is_symlink()
            if is_symlink or _payload_version(path) is not None:
                backup = staged.with_name(staged.name + ".previous")
                if is_symlink:
                    shutil.copy2(path, backup, follow_symlinks=False)
                else:
                    try:
                        os.link(path, backup)
                    except OSError:
                        shutil.copy2(path, backup)
            _filesystem._atomic_replace(staged, path)
        except OSError as exc:
            raise errors.DownloadError(
                f"Failed to publish {url!r} to {str(path)!r}"
            ) from exc
        if backup is None:
            undo.callback(path.unlink, missing_ok=True)
        else:
            undo.callback(_filesystem._atomic_replace, backup, path)

    def keep_download(
        self,
        url: str,
        path: pathlib.Path,
        previous: _BiocFileCacheEntry | None,
        version: tuple[int, ...] | None,
        staged: pathlib.Path,
    ) -> None:
        """Keep a completed download whose checksum can be repaired on a hit.

        Do nothing for an entry of type ``"web"``, for a staged file that was
        already published, or if the entry or payload changed since the download
        started.

        Args:
            url: Exact URL used as the registry key.
            path: Final payload path.
            previous: Entry observed before the transfer.
            version: Payload version observed before the transfer.
            staged: Completed download in a staging directory.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If the registry fails.
            OSError: If the payload or lock file cannot be accessed.

        Examples:
            Keep the transferred bytes after a failed registration::

                try:
                    registry.register(url, path, entry, staged=staged)
                except errors.CacheError:
                    registry.keep_download(url, path, entry, version, staged)
        """
        if (previous is None or previous.rtype != "web") and staged.exists():
            with self._database(write=True) as db:
                if (
                    self._lookup(db, url) == previous
                    and _payload_version(path) == version
                ):
                    _filesystem._atomic_replace(staged, path)

    def paths(self) -> list[pathlib.Path]:
        """List registered paths, including missing payloads.

        Returns:
            Resolved paths of all registered payloads, in table order.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If the registry fails or a stored path
                is malformed.
            OSError: If the cache directory or lock file cannot be accessed.

        Examples:
            ::

                with _biocfilecache_registry(root) as registry:
                    for path in registry.paths():
                        print(path, path.exists())
        """
        with self._database() as db:
            rows = db.execute("SELECT rpath FROM resource").fetchall()
        return [self._registered_path(path) for (path,) in rows]

    def remove(self, paths: list[pathlib.Path]) -> None:
        """Remove registry entries and unlink only cache-owned paths.

        Args:
            paths: Payload paths to remove. Files outside the cache root lose
                their registry entry and stay on disk.

        Raises:
            ImportError: If ``pybiocfilecache`` is unavailable.
            recount3.errors.CacheError: If the registry fails or a stored path
                is malformed.
            OSError: If a file or the lock file cannot be accessed.

        Examples:
            ::

                with _biocfilecache_registry(root) as registry:
                    registry.remove(registry.paths())
        """
        selected = {path.resolve() for path in paths}
        with self._database(write=True) as db, db:
            db.execute("BEGIN IMMEDIATE")
            rows = db.execute("SELECT id, rpath FROM resource").fetchall()
            db.executemany(
                "DELETE FROM resource WHERE id = ?",
                [
                    (id_,)
                    for id_, path in rows
                    if self._registered_path(path) in selected
                ],
            )
            for path in selected:
                if path.is_relative_to(self.root):
                    path.unlink(missing_ok=True)


@contextlib.contextmanager
def _biocfilecache_registry(
    root: pathlib.Path,
) -> Iterator[_BiocFileCacheRegistry]:
    """Keep the registry open until the active operations complete.

    Args:
        root: Cache directory. Different spellings of one directory share a
            registry.

    Yields:
        The registry shared by all active callers for this directory. The
        database opens on first use.

    Raises:
        recount3.errors.CacheError: If the last caller cannot close the
            connection.

    Examples:
        >>> with _biocfilecache_registry(pathlib.Path("cache")) as outer:
        ...     with _biocfilecache_registry(pathlib.Path("./cache")) as inner:
        ...         inner is outer
        True
    """
    root = root.expanduser().resolve()
    key = os.path.normcase(_filesystem._strip_extended_prefix(str(root)))
    with _BFC_ACTIVE_LOCK:
        registry = _BFC_ACTIVE.get(key)
        if registry is None:
            registry = _BiocFileCacheRegistry(root)
            _BFC_ACTIVE[key] = registry
        registry._users += 1
    try:
        yield registry
    finally:
        with _BFC_ACTIVE_LOCK:
            if _BFC_ACTIVE.get(key) is registry:
                registry._users -= 1
                if registry._users == 0:
                    del _BFC_ACTIVE[key]
                    registry.close()


def _biocfilecache_path(
    url: str, root: pathlib.Path, *, require_exists: bool = False
) -> pathlib.Path:
    """Resolve a registered or native path without transferring or hashing.

    Check existence under the registry lock because publication can be
    rolled back until the transaction commits.

    Args:
        url: Exact URL used as the registry key.
        root: Cache directory.
        require_exists: Verify that the resolved payload exists.

    Returns:
        Path to the registered payload or its native destination.

    Raises:
        FileNotFoundError: The payload is required and its path is missing.
        ImportError: ``pybiocfilecache`` is unavailable.
        recount3.errors.CacheError: The registry fails, or its entry for the URL
            is duplicated or malformed.
        OSError: The cache directory or payload cannot be accessed.

    Examples:
        ::

            path = _biocfilecache_path(
                "http://example.com/counts.gz", pathlib.Path("shared")
            )
            path.name  # '3c5b2ba7bd4cbd11__counts.gz' if not registered
    """
    with _biocfilecache_registry(root) as registry:
        with registry._database() as db:
            path = registry.payload(url, registry._lookup(db, url))
            if require_exists:
                _require_payload(path)
            return path


def _ensure_biocfilecache(
    url: str,
    root: pathlib.Path,
    transfer: Callable[[pathlib.Path], None],
    *,
    refresh: bool,
) -> pathlib.Path:
    """Transfer under the payload lock and register the completed file.

    A cache hit skips the transfer but still updates the registry. Try up to
    three times when another process changes the entry during the operation.

    Args:
        url: Exact URL used as the registry key.
        root: Cache directory.
        transfer: Callable that writes the resource to the staging path it is
            given.
        refresh: Transfer even when the payload already exists.

    Returns:
        Path to the registered payload.

    Raises:
        ImportError: If ``pybiocfilecache`` is unavailable.
        recount3.errors.DownloadError: If the transfer or publication fails.
        recount3.errors.CacheError: If the registry fails or its entry keeps
            changing.
        OSError: If the cache directory or payload cannot be accessed.

    Examples:
        ::

            path = _ensure_biocfilecache(
                "http://example.com/counts.gz",
                pathlib.Path("shared"),
                transfer=lambda staged: staged.write_bytes(b"counts"),
                refresh=False,
            )
    """
    with _biocfilecache_registry(root) as registry:
        for _ in range(3):
            entry = registry.lookup(url)
            path = registry.payload(url, entry)
            with _filesystem._path_lock_for_path(path):
                version = _payload_version(path)
                if not refresh and version is not None:
                    if registry.register(url, path, entry):
                        return path
                    continue

                _filesystem._ensure_dir(path.parent)
                with tempfile.TemporaryDirectory(
                    dir=path.parent, prefix=_BFC_STAGING_PREFIX
                ) as staging_dir:
                    staged = pathlib.Path(staging_dir) / path.name
                    transfer(staged)
                    try:
                        if registry.register(url, path, entry, staged=staged):
                            return path
                    except (OSError, errors.CacheError):
                        with contextlib.suppress(OSError, errors.CacheError):
                            registry.keep_download(
                                url, path, entry, version, staged
                            )
                        raise
        raise errors.CacheError(
            f"BiocFileCache entry changed during download: {url}"
        )


def _biocfilecache_paths(root: pathlib.Path) -> list[pathlib.Path]:
    """List registry paths without creating an absent database.

    Args:
        root: Cache directory.

    Returns:
        Resolved paths of all registered payloads, including missing ones.
        Empty if the directory has no registry.

    Raises:
        ImportError: If ``pybiocfilecache`` is unavailable.
        recount3.errors.CacheError: If the registry fails or a stored path is
            malformed.
        OSError: If the cache directory or lock file cannot be accessed.

    Examples:
        >>> _biocfilecache_paths(pathlib.Path("no_such_cache"))
        []
    """
    if _payload_version(root / _BFC_DB_NAME) is None:
        return []
    with _biocfilecache_registry(root) as registry:
        return registry.paths()


def _remove_biocfilecache_files(
    root: pathlib.Path, paths: list[pathlib.Path]
) -> None:
    """Remove selected entries and cache-owned files while the cache is idle.

    Args:
        root: Cache directory.
        paths: Payload paths to remove. Files outside ``root`` lose their
            registry entry and stay on disk.

    Raises:
        ImportError: If ``pybiocfilecache`` is unavailable.
        recount3.errors.CacheError: If the registry fails or a stored path is
            malformed.
        OSError: If a file or the lock file cannot be accessed.

    Examples:
        ::

            root = pathlib.Path("shared")
            _remove_biocfilecache_files(root, _biocfilecache_paths(root))
    """
    with _biocfilecache_registry(root) as registry:
        registry.remove(paths)


def _cache_staging_files(root: pathlib.Path) -> Iterator[pathlib.Path]:
    """Yield files from interrupted downloads for idle-cache removal.

    Args:
        root: Cache directory to search recursively.

    Yields:
        Files and symbolic links directly inside staging directories.

    Raises:
        OSError: If a staging directory cannot be read.

    Examples:
        >>> with tempfile.TemporaryDirectory() as root:
        ...     staging = pathlib.Path(root) / (_BFC_STAGING_PREFIX + "x1")
        ...     staging.mkdir()
        ...     _ = (staging / "counts.gz").write_bytes(b"partial")
        ...     [path.name for path in _cache_staging_files(pathlib.Path(root))]
        ['counts.gz']
    """
    for directory in root.rglob(_BFC_STAGING_PREFIX + "*"):
        if not directory.is_symlink() and directory.is_dir():
            for path in directory.iterdir():
                if path.is_symlink() or path.is_file():
                    yield path


def _cache_internal(path: pathlib.Path, root: pathlib.Path) -> bool:
    """Identify registry and download staging files inside the cache.

    Args:
        path: Path to classify.
        root: Cache directory.

    Returns:
        True for the registry database, its SQLite companion files, its lock
        file, and anything inside a staging directory. False for payloads.

    Examples:
        >>> root = pathlib.Path("cache")
        >>> _cache_internal(root / "BiocFileCache.sqlite", root)
        True
        >>> _cache_internal(root / "counts.gz", root)
        False
    """
    if path.is_relative_to(root) and any(
        part.startswith(_BFC_STAGING_PREFIX)
        for part in path.relative_to(root).parts[:-1]
    ):
        return True
    return path.parent.resolve() == root.resolve() and (
        path.name == _BFC_DB_NAME
        or path.name.startswith(_BFC_DB_NAME + "-")
        or path.name == _BFC_LOCK_NAME
    )


def _sha256(text: str) -> str:
    """Return the hex SHA256 digest of input text.

    Args:
        text: Input string to hash.

    Returns:
        64-character hexadecimal SHA256 digest.

    Examples:
        >>> _sha256("recount3")[:16]
        '84b1c9be2608a493'
    """
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _cache_key_for_url(url: str) -> str:
    """Generate stable cache key derived from full URL.

    Creates a deterministic cache filename using a short SHA256 prefix
    combined with the URL path's basename. This ensures unique but
    recognizable cache entries.

    Args:
        url: Full resource URL to generate the key for.

    Returns:
        Cache key in the format ``{sha256_prefix}__{url_basename}``, with a
        16-character prefix.

    Examples:
        >>> _cache_key_for_url("http://example.com/path/to/file.tsv.gz")
        '404638a68efec2f1__file.tsv.gz'
    """
    parsed = urllib.parse.urlparse(url)
    key = parsed.path.lstrip("/")
    digest = _sha256(url)[:16]  # First 16 chars for reasonable uniqueness
    return f"{digest}__{pathlib.Path(key).name}"


def _cache_path(url: str, cache_root: str | pathlib.Path) -> pathlib.Path:
    """Return the filesystem path for cached URL content.

    The cache directory is created if absent.

    Args:
        url: Resource URL to locate in cache.
        cache_root: Base cache directory path.

    Returns:
        Path inside ``cache_root`` where the URL content is cached. It is
        absolute only if ``cache_root`` is.

    Raises:
        NotADirectoryError: If ``cache_root`` exists but is not a directory.
        OSError: If the directory cannot be created.

    Examples:
        >>> with tempfile.TemporaryDirectory() as root:
        ...     _cache_path("http://example.com/path/to/file.tsv.gz", root).name
        '404638a68efec2f1__file.tsv.gz'
    """
    _filesystem._ensure_dir(cache_root)
    return pathlib.Path(cache_root) / _cache_key_for_url(url)
