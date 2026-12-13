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
"""Resource orchestration: URL resolution, caching, downloading, and loading.

This module defines :class:`R3Resource`, the central class of the recount3
package. Every downloadable file (count matrices, metadata tables, annotation
GTFs, BigWig coverage files, junction counts) is represented as an
``R3Resource``. The class manages the full lifecycle of a resource:

1. Description -> URL: a :class:`~recount3._descriptions.R3ResourceDescription`
   provides the structured parameters (organism, project, genomic unit, …) that
   are used to construct the deterministic recount3 mirror URL.
2. URL -> cache: :meth:`~R3Resource.download` fetches the file over HTTP
   and stores it in a persistent on-disk cache keyed by URL hash.
3. Cache -> materialization: the cached file can be hard-linked or copied
   to a user-supplied directory, or appended to a ZIP archive.
4. Cache -> in-memory object: :meth:`~R3Resource.load` parses the cached
   file into an appropriate Python object (see Notes below).

Typical usage example::

    import recount3 as r3

    desc = r3.R3GeneOrExonCounts(
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP009615",
        annotation_extension="G026",
    )
    res = r3.R3Resource(desc)

    # Cache the file (no local copy):
    res.download(path=None, cache_mode="enable")

    # Or copy into a directory:
    dest = res.download(path="/data/recount3")

    # Parse into a DataFrame (for count resources):
    counts = res.load()

Note:
    Cache transfers use locks keyed by canonical destination. Distinct files
    can transfer concurrently; missing-file requests for the same destination
    share one successful transfer. Every update request transfers once, in
    sequence for that destination. Locks coordinate threads in one process
    only. Archive writes retain separate per-destination protection.

Note:
    :meth:`~R3Resource.load` returns different types depending on the
    resource type:

    * Gene/exon count resources -> :class:`pandas.DataFrame`
      (features x samples).
    * Junction MM resources -> a sparse-backed :class:`pandas.DataFrame`
      (built via :meth:`pandas.DataFrame.sparse.from_spmatrix`).
    * Junction ID/RR resources -> :class:`pandas.DataFrame`.
    * BigWig resources -> :class:`~recount3.BigWigFile`.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
import contextlib
import csv
import dataclasses
import errno
import functools
import gzip
import inspect
import pathlib
import re
from typing import Any, get_args
import urllib.error
import urllib.parse
import zlib

import pandas as pd
from scipy import sparse
import scipy.io

from recount3 import _bigwig
from recount3 import _cache
from recount3 import _descriptions
from recount3 import _download
from recount3 import _filesystem
from recount3 import _metadata
from recount3 import config as r3_config
from recount3 import errors
from recount3 import types as r3_types

_JXN_SIDECAR_RE = re.compile(r"\.(MM|ID|RR)\.gz$", re.IGNORECASE)


def _detect_mmread_kwargs() -> dict[str, Any]:
    """Build the version-appropriate keyword arguments for ``scipy.io.mmread``.

    SciPy 1.18 added an ``spmatrix`` keyword to :func:`scipy.io.mmread` and
    warns whenever it is omitted, because the default flips from ``True``
    (return ``coo_matrix``) to ``False`` (return ``coo_array``) in SciPy 1.20.
    The keyword does not exist on older SciPy releases, and this package
    supports Python 3.10 and 3.11, where the newest installable SciPy predates
    1.18. Passing it unconditionally would therefore raise ``TypeError`` on
    those interpreters, so support is detected once at import time.

    Returns:
        ``{"spmatrix": False}`` when the running SciPy understands the keyword,
        otherwise an empty mapping.
    """
    try:
        params = inspect.signature(scipy.io.mmread).parameters
    except (TypeError, ValueError):  # pragma: no cover (exotic)
        return {}
    return {"spmatrix": False} if "spmatrix" in params else {}


_MMREAD_KWARGS = _detect_mmread_kwargs()


def _derive_junction_sidecar_url(url: str, new_ext: str) -> str:
    """Return a junction sidecar URL by swapping the ``.{MM,ID,RR}.gz`` suffix.

    Junction files come in a triplet sharing a common stem: a MatrixMarket
    matrix (``.MM.gz``), a sample-ID table (``.ID.gz``), and a row-ranges
    table (``.RR.gz``). Given the URL for any one of the three, this function
    produces the URL for another member of the triplet.

    Args:
        url: A non-empty URL whose path ends with ``.MM.gz``, ``.ID.gz``, or
            ``.RR.gz`` (case-insensitive).
        new_ext: The target extension token. Must be one of ``"MM"``, ``"ID"``,
            or ``"RR"`` (case-insensitive).

    Returns:
        The URL with the trailing ``.<ext>.gz`` replaced by
        ``.<new_ext>.gz``.

    Raises:
        ValueError: If ``url`` is empty, if ``new_ext`` is not one of
            ``MM``/``ID``/``RR``, or if ``url`` does not end with a
            recognised junction suffix.
    """
    if not url:
        raise ValueError("url must be non-empty")
    new_ext_u = new_ext.upper()
    if new_ext_u not in {"MM", "ID", "RR"}:
        raise ValueError(f"new_ext must be one of MM/ID/RR, got {new_ext!r}")
    if _JXN_SIDECAR_RE.search(url):
        return _JXN_SIDECAR_RE.sub(f".{new_ext_u}.gz", url)
    raise ValueError(f"Cannot derive junction sidecar URL from {url!r}")


@contextlib.contextmanager
def _parsing(path: pathlib.Path) -> Iterator[None]:
    """Report malformed content with its filename and original parser error."""
    try:
        yield
    except (
        csv.Error,
        EOFError,
        gzip.BadGzipFile,
        pd.errors.EmptyDataError,
        pd.errors.ParserError,
        UnicodeError,
        zlib.error,
    ) as exc:
        raise errors.LoadError(f"Failed to parse {path.name!r}.") from exc


def _read_count_table(
    path: pathlib.Path, *, comment: str | None = None
) -> pd.DataFrame:
    """Read counts or junction IDs with a fallback for delimiter detection."""
    with _parsing(path):
        try:
            return pd.read_csv(
                path, sep="\t", comment=comment, engine="c", low_memory=False
            )
        except pd.errors.ParserError:
            return pd.read_csv(path, sep=None, comment=comment, engine="python")


def _read_junction_table(path: pathlib.Path) -> pd.DataFrame:
    """Read a junction sidecar and report malformed content as a LoadError."""
    with _parsing(path):
        return pd.read_table(path, compression="infer")


def _read_metadata_table(path: pathlib.Path) -> pd.DataFrame:
    """Read a metadata TSV while preserving literal text and inferring types.

    Quotation marks are literal characters, and only ``NA`` is an unconditional
    missing-value marker. Boolean tokens are converted to nullable booleans.
    Numeric columns treat blanks and ``NaN`` as missing; character columns
    preserve those strings along with literal ``NULL`` and ``None`` values.

    Args:
        path: Local tab-separated metadata file. Compression is inferred from
            the filename extension.

    Returns:
        A DataFrame with inferred numeric, boolean, or character columns.

    Raises:
        OSError: If the file cannot be opened or decompressed.
        pandas.errors.EmptyDataError: If no columns can be read.
        pandas.errors.ParserError: If the table structure is malformed.
    """
    frame = pd.read_table(
        path,
        compression="infer",
        quoting=csv.QUOTE_NONE,
        dtype=str,
        keep_default_na=False,
        na_values=["NA"],
    )
    for name in frame.columns:
        column = frame[name]
        present = column.dropna()
        nonempty = present[present != ""]
        if (
            not nonempty.empty
            and nonempty.isin(["TRUE", "FALSE", "T", "F"]).all()
        ):
            frame[name] = column.map(
                {"TRUE": True, "T": True, "FALSE": False, "F": False}
            ).astype("boolean")
            continue
        # Treat blanks as missing in numeric columns, but preserve them in
        # character columns. NaN likewise depends on the inferred column type.
        candidate = column.mask(column.isin(["", "NaN"]))
        with contextlib.suppress(ValueError, TypeError):
            frame[name] = pd.to_numeric(candidate, errors="raise")
    return frame


def _ensure_cached_url(
    *,
    url: str,
    cache_root: pathlib.Path,
    cfg: r3_config.Config,
    chunk_size: int,
    refresh: bool = False,
) -> pathlib.Path:
    """Ensure a given URL is downloaded and cached locally.

    The destination lock covers the existence check, atomic download, and
    optional registry update. Failure releases the lock so a waiter can retry.
    Each forced refresh transfers once; a failed transfer keeps the old file.

    Args:
        url: The full, absolute remote URL of the file to download.
        cache_root: The file system directory path where cached data should
            be persistently stored.
        cfg: The global configuration object, which provides network parameters
            such as connection timeouts, maximum retries, SSL verification
            preferences, and the user agent string.
        chunk_size: The specific number of bytes to read and write per chunk
            during the download process.
        refresh: Download even when the destination already exists.

    Returns:
        The absolute path pointing to the locally cached file.
    """
    transfer = functools.partial(
        _download.download_to_file,
        url,
        chunk_size=chunk_size,
        timeout=cfg.timeout,
        insecure_ssl=cfg.insecure_ssl,
        user_agent=cfg.user_agent,
        attempts=cfg.max_retries,
    )
    if cfg.cache_backend == "pybiocfilecache":
        return _cache._ensure_biocfilecache(
            url, cache_root, transfer, refresh=refresh
        )

    cache_path = _cache._cache_path(url, cache_root)
    with _filesystem._path_lock_for_path(cache_path):
        if refresh or _cache._payload_version(cache_path) is None:
            transfer(cache_path)
    return cache_path


def _read_id_rail_ids(id_path: pathlib.Path) -> list[str]:
    """Read a junction ``.ID`` or ``.ID.gz`` file and return rail IDs in order.

    The file is a tab-separated table with a header row. The function looks for
    a column named ``rail_id`` (case-insensitive); if absent, it falls back to
    the first column. A second parse attempt with ``sep=None`` (Python engine)
    is made if the initial tab-delimited parse fails.

    Args:
        id_path: Path to the junction ID file (``.ID`` or ``.ID.gz``).

    Returns:
        An ordered list of rail ID strings, one per row.

    Raises:
        LoadError: If the file parses to an empty DataFrame or if the resulting
            list of IDs is empty.
    """
    identifiers = _read_count_table(id_path)
    if identifiers.empty:
        raise errors.LoadError(
            f"Junction ID file {id_path.name!r} parsed empty."
        )

    cols_lower = [str(c).strip().lower() for c in identifiers.columns]
    rail_col = None
    if "rail_id" in cols_lower:
        rail_col = identifiers.columns[cols_lower.index("rail_id")]
    else:
        rail_col = identifiers.columns[0]

    rail_ids = [
        str(value)
        for value in _metadata.canonical_identifier_series(
            identifiers[rail_col]
        )
    ]
    if not rail_ids:
        raise errors.LoadError(
            f"Junction ID file {id_path.name!r} has no rail IDs."
        )
    return rail_ids


def _read_mm_matrix(mm_path: pathlib.Path) -> sparse.csr_array:
    """Read a MatrixMarket file into a SciPy CSR sparse array.

    The parsed object is always normalised to a :class:`scipy.sparse.csr_array`
    so that the return type stays identical across the supported SciPy range,
    regardless of whether the installed SciPy hands back a sparse matrix or a
    sparse array from :func:`scipy.io.mmread`.

    Args:
        mm_path: The local file system path pointing to the MatrixMarket
            file (typically ending in .MM or .MM.gz).

    Returns:
        A 2-dimensional sparse array accurately representing the data parsed
        from the file, formatted as a SciPy CSR array.

    Raises:
        OSError: If the file cannot be opened.
        LoadError: If the file is malformed or the matrix is not 2D.
    """
    try:
        if mm_path.suffix.lower() == ".gz":
            with gzip.open(mm_path, "rb") as handle:
                mat = scipy.io.mmread(handle, **_MMREAD_KWARGS)
        else:
            mat = scipy.io.mmread(str(mm_path), **_MMREAD_KWARGS)
    except (EOFError, gzip.BadGzipFile, ValueError, zlib.error) as exc:
        raise errors.LoadError(
            f"Failed to read MatrixMarket from {mm_path.name!r}."
        ) from exc

    if getattr(mat, "ndim", None) != 2:
        raise errors.LoadError(
            f"MatrixMarket {mm_path.name!r} is not 2-dimensional."
        )
    return sparse.csr_array(mat)


def build_url(
    resource_type: str,
    *,
    config: r3_config.Config | None = None,
    **fields: Any,
) -> str:
    """Build the absolute URL for a resource from its description fields.

    Constructs the appropriate
    :class:`~recount3._descriptions.R3ResourceDescription` subclass via the
    type registry and joins its repository-relative path onto the configured
    base URL. The per-resource-type path logic lives in each description's
    ``url_path()``; this function only supplies the base URL and the join,
    mirroring what :meth:`R3Resource.__post_init__` does. Useful when only a
    URL is needed and a full :class:`R3Resource` would be overkill (e.g.
    populating a ``BigWigURL`` metadata column).

    Args:
      resource_type: Registered resource-type key (e.g. ``"bigwig_files"``).
      config: Optional :class:`~recount3.config.Config`; the global default is
        used when omitted.
      **fields: Description fields for the resource type (``organism``,
        ``data_source``, ``project``, ``sample``, ...).

    Returns:
      The full, absolute network URL for the resource.

    Raises:
      KeyError, ValueError: If ``resource_type`` is unknown or the supplied
        fields are invalid for it (propagated from the description factory).
    """
    cfg = config or r3_config.default_config()
    desc = _descriptions.R3ResourceDescription(
        resource_type=resource_type, **fields
    )
    return urllib.parse.urljoin(cfg.base_url, desc.url_path())


@dataclasses.dataclass(slots=True)
class R3Resource:
    """Manage one recount3 file: URL, cache, materialization, loading.

    Attributes:
        description: An instance of `R3ResourceDescription` that specifies the
            metadata and the hierarchical path used to correctly locate and
            define the resource.
        url: The full, absolute network URL pointing to the remote resource. If
            not explicitly provided during initialization, it is derived by
            joining the configured base URL with the description's relative URL.
        filepath: An optional absolute local path where the resource was
            successfully materialized (either copied or linked). Accepts a
            ``str`` or any :class:`os.PathLike` (:data:`~recount3.StrPath`),
            but always reads back as a ``str``: the constructor normalizes an
            :class:`os.PathLike`, matching what :meth:`download` stores, so
            two resources naming the same file compare equal and ``repr``
            renders one spelling.
        config: An optional `Config` instance dictating strict network and cache
            behaviors. If omitted, the global default configuration is
            dynamically applied.

    Note:
        Two resources are equal when they identify the same file: equality
        covers ``description``, ``url``, ``filepath`` and ``config``, and
        deliberately excludes the parsed object held in ``_cached_data``.
        Comparing that object would compare whatever it happens to be, and
        for the ``pandas.DataFrame`` that counts and metadata parse into,
        ``==`` is element-wise, so the truth value the comparison needs is
        ambiguous and raises. Whether a resource has been loaded is not part
        of which file it is, so leaving it out is also the right meaning.
    """

    description: _descriptions.R3ResourceDescription
    url: str | None = None
    filepath: r3_types.StrPath | None = None
    config: r3_config.Config | None = None

    _cached_data: object | None = dataclasses.field(
        default=None, init=False, repr=False, compare=False
    )
    _unpublished_metadata: bool = dataclasses.field(
        default=False, init=False, repr=False, compare=False
    )

    def __post_init__(self) -> None:
        """Initialize derived fields after dataclass instantiation."""
        if self.filepath is not None:
            self.filepath = str(self.filepath)
        cfg = self.config or r3_config.default_config()
        if self.url is None:
            self.url = urllib.parse.urljoin(
                cfg.base_url, self.description.url_path()
            )

    @classmethod
    def from_mapping(
        cls,
        mapping: Mapping[str, Any],
        *,
        config: r3_config.Config | None = None,
    ) -> R3Resource:
        """Rehydrate an :class:`R3Resource` from a serialized mapping.

        Builds the resource's
        :class:`~recount3._descriptions.R3ResourceDescription` from the
        mapping's description fields and returns a configured resource.
        Derived convenience keys this class emits when serialized (``url``,
        ``arcname``) are ignored; the canonical URL is recomputed from the
        description and configuration.

        Args:
          mapping: JSON-like mapping for a single resource (e.g. a JSONL line),
            containing ``resource_type`` and the fields for that type.
          config: Optional :class:`~recount3.config.Config` for URL/cache
            behavior; the global default is used when omitted.

        Returns:
          A configured :class:`R3Resource`.

        Raises:
          KeyError: If ``resource_type`` is missing.
          ValueError: If the fields are invalid for that resource type.
        """
        fields = dict(mapping)
        fields.pop("url", None)
        fields.pop("arcname", None)
        desc = _descriptions.R3ResourceDescription(**fields)
        return cls(description=desc, config=config)

    @property
    def arcname(self) -> str:
        """Deterministic ZIP arcname derived from the URL path."""
        return self.description.url_path().lstrip("/")

    def _cache_root(self) -> pathlib.Path:
        """Resolve the root directory path used for local file caching.

        Returns:
            The absolute directory path where safely downloaded files are
            globally cached, determined entirely by the active configuration.
        """
        cfg = self.config or r3_config.default_config()
        return pathlib.Path(cfg.cache_dir)

    def _cached_path(self, *, require_exists: bool = False) -> pathlib.Path:
        """Compute the local cache file path for this specific resource.

        Args:
            require_exists: Check that the payload is present.

        Returns:
            The fully resolved absolute path indicating exactly where this
            resource's data persistently resides within the local cache
            hierarchy.
        """
        cfg = self.config or r3_config.default_config()
        if cfg.cache_backend == "pybiocfilecache":
            return _cache._biocfilecache_path(
                self.url or "",
                self._cache_root(),
                require_exists=require_exists,
            )
        path = _cache._cache_path(self.url or "", self._cache_root())
        if require_exists:
            _cache._require_payload(path)
        return path

    def _ensure_cached(
        self, *, mode: r3_types.CacheMode, chunk_size: int
    ) -> pathlib.Path:
        """Ensure the resource data is available in the local cache.

        Args:
            mode: The primary caching strategy to employ. Must be 'enable' to
                use pre-existing cached files (downloading only if absent),
                or 'update' to force a fresh network download, overriding
                any previously existing files.
            chunk_size: The fixed size in bytes utilized for reading and
            writing active network streams.

        Returns:
            The absolute path object directing to the successfully locally
            cached file.

        Raises:
            ValueError: If the caching mode is strictly set to 'disable' (as
                local caching operations are fundamentally invalid in this
                mode), or if the universally provided mode string is completely
                unrecognized.
        """
        cfg = self.config or r3_config.default_config()
        if mode == "disable":
            raise ValueError("Cache is not used in 'disable' mode")
        if mode not in get_args(r3_types.CacheMode):
            raise ValueError(f"Unknown cache mode: {mode!r}")
        return _ensure_cached_url(
            url=self.url or "",
            cache_root=self._cache_root(),
            cfg=cfg,
            chunk_size=chunk_size,
            refresh=mode == "update",
        )

    def ensure_cached(self, *, download: bool = True) -> pathlib.Path:
        """Return the local path of this resource, fetching it if absent.

        :meth:`_cached_path` resolves a registered BiocFileCache path or the
        native URL-hash destination without downloading. Opening that path
        directly can raise :exc:`FileNotFoundError` on first use. This method
        closes that gap for callers
        that read the cached file themselves rather than going through
        :meth:`load`.

        Fetching is delegated to :meth:`download`, so the configured retry,
        locking, and atomic-replace behavior applies unchanged.

        Args:
            download: If True, download the resource when it is not already
                cached. If False, never touch the network; an absent file
                raises instead.

        Returns:
            Absolute path to the cached file.

        Raises:
            FileNotFoundError: If the file is absent and `download` is
                False.
            CacheError: The shared cache registry failed or is inconsistent.
            OSError: The cache directory or payload cannot be accessed.
            DownloadError: If the download fails.

        Examples:
            Read a cached file directly, fetching it on first use::

                with gzip.open(res.ensure_cached(), "rb") as handle:
                    header = handle.readline()

            Use only what is already on disk::

                path = res.ensure_cached(download=False)
        """
        try:
            return self._cached_path(require_exists=True)
        except _cache._CacheMissError as exc:
            if not download:
                raise FileNotFoundError(
                    errno.ENOENT,
                    "Resource is not cached and downloading is disabled",
                    exc.filename or self.url or "",
                ) from exc

        self.download(path=None, cache_mode="enable")
        return self._cached_path(require_exists=True)

    def download(
        self,
        path: r3_types.StrPath | None = None,
        *,
        cache_mode: r3_types.CacheMode = "enable",
        overwrite: bool = False,
        chunk_size: int | None = None,
    ) -> str | None:
        """Ensure resource availability and optionally materialize it.

        Transitions the remote resource to the local system. Caches the file,
        writes it to a specific directory, or appends it to a ZIP archive
        depending on the arguments provided.

        Args:
            path: Target destination, as a string or any
                :class:`os.PathLike` object such as :class:`pathlib.Path`. If
                None, performs a cache-only download. If a directory path,
                links or copies the file there. If a '.zip' path, injects the
                file into the archive using `arcname`.
            cache_mode: Caching behavior. 'enable' uses existing cache,
                'disable' streams directly to `path` without caching, 'update'
                forces a cache refresh before materialization.
            overwrite: If True, replace existing files at the destination.
                By default, preserve them even when caching is disabled.
            chunk_size: Positive byte count per read. Defaults to the
                configured chunk size.

        Returns:
            The final file path if materialized to a directory. None if
            performing a cache-only download or appending to a ZIP archive.

        Raises:
            recount3.errors.ConfigurationError: The chunk size is nonpositive.
            recount3.errors.DownloadError: A transfer fails after retries.
            IsADirectoryError: A directory occupies the destination file path
                when overwrite is disabled.
            ValueError: Combinations are invalid (e.g., path=None with
                cache_mode='disable') or path has an unsupported format.

        Examples:
            Cache the file without copying it anywhere::

                res.download(path=None, cache_mode="enable")

            Copy the cached file into a local directory::

                dest = res.download(path="/data/recount3")

            Append the file to a ZIP archive::

                res.download(path="/data/recount3.zip")

            Force a cache refresh before copying::

                dest = res.download(path="/data/recount3", cache_mode="update")
        """
        cfg = self.config or r3_config.default_config()
        if cfg.cache_disabled:
            cache_mode = "disable"
        if chunk_size is not None:
            cfg = dataclasses.replace(cfg, chunk_size=chunk_size)
        chunk_size = cfg.chunk_size

        if cache_mode not in get_args(r3_types.CacheMode):
            raise ValueError(f"Invalid cache_mode: {cache_mode!r}")

        # Case 1: cache-only
        if path is None:
            if cache_mode == "disable":
                raise ValueError(
                    "path=None with cache_mode='disable' is invalid; "
                    "cache-only requires cache enabled."
                )
            self._ensure_cached(mode=cache_mode, chunk_size=chunk_size)
            return None

        destination = pathlib.Path(path)
        is_zip = destination.suffix.lower() == ".zip"
        is_dir = destination.suffix == "" or destination.is_dir()
        if not (is_zip or is_dir):
            raise ValueError(
                f"path must be a directory or a .zip file, got: {path!r}"
            )

        # Case 2: .zip archive materialization
        if is_zip:
            self._download_zip(
                destination, cfg, cache_mode, chunk_size, overwrite
            )
            return None

        # Case 3: directory materialization
        dest_filename = pathlib.Path(self.description.url_path()).name
        dest_path = destination / dest_filename
        cached = (
            None
            if cache_mode == "disable"
            else self._ensure_cached(mode=cache_mode, chunk_size=chunk_size)
        )
        with _filesystem._path_lock_for_path(dest_path):
            if not overwrite and dest_path.exists():
                if not dest_path.is_file():
                    raise IsADirectoryError(
                        f"Expected a regular file at {dest_path}"
                    )
            elif cached is None:
                _download.download_to_file(
                    self.url or "",
                    dest_path,
                    chunk_size=chunk_size,
                    timeout=cfg.timeout,
                    insecure_ssl=cfg.insecure_ssl,
                    user_agent=cfg.user_agent,
                    attempts=cfg.max_retries,
                )
            else:
                _filesystem._hardlink_or_copy(cached, dest_path)
        self.filepath = str(dest_path)
        return str(dest_path)

    def _download_zip(
        self,
        path: pathlib.Path,
        cfg: r3_config.Config,
        cache_mode: r3_types.CacheMode,
        chunk_size: int,
        overwrite: bool,
    ) -> bool:
        """Write an archive member and report the outcome from the ZIP lock."""
        if cfg.cache_disabled or cache_mode == "disable":
            return _download.download_stream_to_zip(
                self.url or "",
                path,
                self.arcname,
                chunk_size=chunk_size,
                overwrite=overwrite,
                timeout=cfg.timeout,
                insecure_ssl=cfg.insecure_ssl,
                user_agent=cfg.user_agent,
                attempts=cfg.max_retries,
            )
        if (
            cache_mode == "enable"
            and not overwrite
            and _download.zip_contains_member(path, self.arcname)
        ):
            return False
        cached = self._ensure_cached(mode=cache_mode, chunk_size=chunk_size)
        return _download.write_cached_file_to_zip(
            cached, path, self.arcname, overwrite=overwrite
        )

    def _is_unpublished_collection_metadata(self, exc: Exception) -> bool:
        """Recognize an absent optional metadata file in a collection.

        Args:
            exc: Retrieval failure, possibly wrapped in ``DownloadError``.

        Returns:
            True for missing study or custom metadata, when the mirror
            reports HTTP 404 or 410 or a local file is absent.
        """
        desc = self.description
        if getattr(desc, "collection", None) is None:
            return False
        if not (
            desc.resource_type == "metadata_files"
            or (
                desc.resource_type == "collection_metadata"
                and getattr(desc, "table_name", None) == "custom"
            )
        ):
            return False
        cause = exc.__cause__ if isinstance(exc, errors.DownloadError) else exc
        if isinstance(cause, urllib.error.HTTPError):
            return cause.code in {404, 410}
        return isinstance(cause, urllib.error.URLError) and isinstance(
            cause.reason, FileNotFoundError
        )

    def load(self, *, force: bool = False) -> object:
        """Parse the resource into an appropriate in-memory Python object.

        Downloads and caches the resource if missing. Uses the resource
        description to determine the parsing strategy (e.g., BigWig, tabular
        counts, junctions).
        Caches the resulting object internally to prevent redundant disk I/O.

        Args:
            force: If True, bypasses the in-memory object cache and re-parses
                data directly from disk.

        Returns:
            The parsed object. Tabular counts and metadata return a
            :class:`pandas.DataFrame`, homes indexes return a list of lines,
            and BigWig files return a :class:`~recount3.BigWigFile`.

        Raises:
            FileNotFoundError: The file is missing from the cache post-download.
            DownloadError: A required file could not be retrieved.
            LoadError: Parsing fails, matrix shapes mismatch, or the resource
                type is currently unsupported.

        Examples:
            Load a gene/exon count matrix as a DataFrame::

                counts = gene_count_res.load()  # -> pd.DataFrame

            Load a BigWig coverage file (close it when done)::

                bw = bigwig_res.load()  # -> BigWigFile
                vals = bw.values("chr1", 0, 1_000_000)
                bw.close()

            Re-parse from disk, bypassing the in-memory cache::

                counts = res.load(force=True)
        """
        if not force and self._cached_data is not None:
            return self._cached_data

        if getattr(self.description, "resource_type", None) == "bigwig_files":
            self.download(path=None, cache_mode="enable")
            cached = self._cached_path(require_exists=True)
            reader = _bigwig.BigWigFile(cached)
            reader._ensure_open()
            self._cached_data = reader
            return reader

        rtype = getattr(self.description, "resource_type", None)
        if rtype == "count_files_gene_or_exon":
            self.download(path=None, cache_mode="enable")
            cached = self._cached_path(require_exists=True)
            counts = _read_count_table(cached, comment="#")
            if counts.empty or counts.shape[1] < 2:
                raise errors.LoadError(
                    f"Parsed an empty or 1-column matrix from {cached.name!r}."
                )
            cols_lower = [str(c).strip().lower() for c in counts.columns]
            try_index = None
            for candidate in ("gene_id", "exon_id", "feature_id"):
                if candidate in cols_lower:
                    try_index = counts.columns[cols_lower.index(candidate)]
                    break
            if try_index is None:
                try_index = counts.columns[0]
            counts = counts.set_index(try_index)
            counts.columns = [str(c) for c in counts.columns]
            counts.index = counts.index.astype(str)
            self._cached_data = counts
            return counts

        if rtype == "count_files_junctions":
            junction_extension = str(
                getattr(self.description, "junction_extension", "MM")
            ).upper()

            cfg = self.config or r3_config.default_config()
            self.download(path=None, cache_mode="enable")
            mm_cached = self._cached_path(require_exists=True)

            if junction_extension == "MM":
                try:
                    id_url = _derive_junction_sidecar_url(self.url or "", "ID")
                except ValueError as exc:
                    raise errors.LoadError(
                        f"Cannot derive junction ID URL from {self.url!r}."
                    ) from exc

                id_cached = _ensure_cached_url(
                    url=id_url,
                    cache_root=self._cache_root(),
                    cfg=cfg,
                    chunk_size=cfg.chunk_size,
                )

                rail_ids = _read_id_rail_ids(id_cached)
                mat = _read_mm_matrix(mm_cached)

                mat_shape = mat.shape
                if mat_shape is None:
                    raise errors.LoadError(
                        f"MatrixMarket {mm_cached.name!r} has undefined shape."
                    )
                if mat_shape[1] != len(rail_ids):
                    raise errors.LoadError(
                        "Junction MM column count does not match ID length: "
                        f"{mat_shape[1]} != {len(rail_ids)} "
                        f"({mm_cached.name!r} vs {id_cached.name!r})."
                    )

                counts = pd.DataFrame.sparse.from_spmatrix(mat)
                counts.columns = [str(x) for x in rail_ids]
                counts.index = [str(i) for i in range(counts.shape[0])]

                self._cached_data = counts
                return counts

            if junction_extension in {"ID", "RR"}:
                obj = _read_junction_table(mm_cached)
                self._cached_data = obj
                return obj

            raise errors.LoadError(
                f"Unsupported junction_extension {junction_extension!r} "
                f"for {mm_cached.name!r}."
            )

        self._unpublished_metadata = False
        try:
            self.download(path=None, cache_mode="enable")
        except (errors.DownloadError, OSError) as exc:
            self._unpublished_metadata = (
                self._is_unpublished_collection_metadata(exc)
            )
            raise
        cached = self._cached_path(require_exists=True)

        name = cached.name.lower()
        if rtype == "collection_metadata" or name.endswith(
            (".tsv", ".tsv.gz", ".md.gz")
        ):
            with _parsing(cached):
                obj = _read_metadata_table(cached)
        elif rtype == "data_sources" and name.endswith("homes_index"):
            with _parsing(cached):
                obj = cached.read_text(encoding="utf-8").splitlines()
        else:
            raise errors.LoadError(
                f"Unsupported load() for resource type {rtype!r} "
                f"with file {cached.name!r}"
            )
        self._cached_data = obj
        return obj

    def is_loaded(self) -> bool:
        """Check if the resource currently holds a parsed in-memory object.

        Returns:
            True if an object is cached in memory, False otherwise.
        """
        return self._cached_data is not None

    def get_loaded(self) -> object | None:
        """Retrieve the parsed in-memory object without triggering disk I/O.

        Returns:
            The loaded object if present, otherwise None.
        """
        return self._cached_data

    def clear_loaded(self) -> None:
        """Evict the in-memory cache and close file handles if open.

        Does not delete or modify the on-disk file cache.
        """
        obj = self._cached_data
        try:
            if isinstance(obj, _bigwig.BigWigFile):
                obj.close()
        finally:
            self._cached_data = None
            self._unpublished_metadata = False

    def __repr__(self) -> str:
        """Return a string representation of the instance."""
        cls = self.__class__.__name__
        return (
            f"{cls}(url={self.url!r}, arcname={self.arcname!r}, "
            f"filepath={self.filepath!r})"
        )
