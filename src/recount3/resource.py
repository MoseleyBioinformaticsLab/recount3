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
2. URL -> cache: :meth:`~R3Resource.download` fetches the file over HTTP(S)
   or from a ``file://`` mirror and stores it in a persistent on-disk cache
   keyed by URL hash.
3. Cache -> materialization: the cached file can be hard-linked or copied
   to a user-supplied directory, or appended to a ZIP archive.
4. Cache -> in-memory object: :meth:`~R3Resource.load` parses the cached
   file into an appropriate Python object (see Notes below).

Typical usage example::

    import recount3 as r3

    desc = r3.R3GeneOrExonCounts(
        resource_type="count_files_gene_or_exon",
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
    * Project, data-source, and collection metadata ->
      :class:`pandas.DataFrame`.
    * Data-source indexes (``homes_index``) -> :class:`list` of lines.
    * BigWig resources -> :class:`~recount3.BigWigFile`.

    Annotation GTF files raise :exc:`~recount3.errors.LoadError`. Use
    :meth:`~R3Resource.ensure_cached` to read them directly.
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

    Examples:
        >>> set(_detect_mmread_kwargs()) <= {"spmatrix"}
        True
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

    Examples:
        >>> _derive_junction_sidecar_url("junctions.SRP009615.ALL.MM.gz", "ID")
        'junctions.SRP009615.ALL.ID.gz'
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
    """Report malformed content with its filename and original parser error.

    Args:
        path: File being parsed. Its name appears in the error message.

    Yields:
        Control while parser errors are translated.

    Raises:
        recount3.errors.LoadError: If the body raises a parser, decoding, or
            decompression error, which is chained as the cause. Other
            exceptions propagate.

    Examples:
        >>> try:
        ...     with _parsing(pathlib.Path("counts.gz")):
        ...         raise EOFError("truncated")
        ... except errors.LoadError as exc:
        ...     print(exc, repr(exc.__cause__))
        Failed to parse 'counts.gz'. EOFError('truncated')
    """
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
    r"""Read counts or junction IDs with a fallback for delimiter detection.

    Args:
        path: Local delimited file. Compression is inferred from the filename
            extension.
        comment: Character that starts a comment, or None.

    Returns:
        The parsed table with a default integer index.

    Raises:
        recount3.errors.LoadError: If neither parser can read the file.
        OSError: If the file cannot be opened.

    Examples:
        >>> import io
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "ids.tsv"
        ...     _ = path.write_text("rail_id\tstudy\n123\tSRP009615\n")
        ...     _read_count_table(path).to_dict("list")
        {'rail_id': [123], 'study': ['SRP009615']}
    """
    with _parsing(path):
        try:
            return pd.read_csv(
                path, sep="\t", comment=comment, engine="c", low_memory=False
            )
        except pd.errors.ParserError:
            return pd.read_csv(path, sep=None, comment=comment, engine="python")


def _read_gene_or_exon_counts(path: pathlib.Path) -> pd.DataFrame:
    r"""Read a count matrix and use its feature identifiers as the index.

    Lines starting with ``#`` are comments. The index is the first column
    named ``gene_id``, ``exon_id``, or ``feature_id``, ignoring case, or the
    first column of the table when none is present.

    Args:
        path: Local count matrix.

    Returns:
        Counts with features in rows and samples in columns, both labeled with
        strings.

    Raises:
        recount3.errors.LoadError: If the file is malformed, has no rows, or
            has fewer than two columns.
        OSError: If the file cannot be opened.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "counts.tsv"
        ...     _ = path.write_text("##date=2020\ngene_id\tS1\nG1\t5\n")
        ...     _read_gene_or_exon_counts(path).loc["G1", "S1"].item()
        5
    """
    counts = _read_count_table(path, comment="#")
    if counts.empty or counts.shape[1] < 2:
        raise errors.LoadError(
            f"Parsed an empty or 1-column matrix from {path.name!r}."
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
    return counts


def _read_junction_table(path: pathlib.Path) -> pd.DataFrame:
    """Read a junction sidecar and report malformed content as a LoadError.

    Args:
        path: Local junction ``ID`` or ``RR`` file. Compression is inferred
            from the filename extension.

    Returns:
        The parsed table with a default integer index.

    Raises:
        recount3.errors.LoadError: If the content is malformed.
        OSError: If the file cannot be opened.

    Examples:
        ::

            res = r3.search_count_files_junctions(
                organism="human",
                data_source="sra",
                project="SRP009615",
                junction_extension="RR",
            )[0]
            ranges = _read_junction_table(res.ensure_cached())
            ranges[["chromosome", "start", "end", "strand"]].head()
    """
    with _parsing(path):
        return pd.read_table(path, compression="infer")


def _read_metadata_table(path: pathlib.Path) -> pd.DataFrame:
    r"""Read a metadata TSV while preserving literal text and inferring types.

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
        UnicodeDecodeError: If the content is not UTF-8.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "sra.tsv"
        ...     _ = path.write_text("rail_id\tpaired\n1\tTRUE\n\tNA\n")
        ...     table = _read_metadata_table(path)
        >>> table["rail_id"].tolist(), str(table["paired"].dtype)
        ([1.0, nan], 'boolean')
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
        Path to the locally cached file.

    Raises:
        recount3.errors.DownloadError: If the transfer fails.
        recount3.errors.CacheError: If the shared registry fails.
        ImportError: If the optional cache backend is selected and unavailable.
        OSError: If the cache directory cannot be created or accessed.

    Examples:
        ::

            cfg = r3_config.default_config()
            path = _ensure_cached_url(
                url=cfg.base_url + "human/homes_index",
                cache_root=cfg.cache_dir,
                cfg=cfg,
                chunk_size=cfg.chunk_size,
            )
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
    r"""Read a junction ``.ID`` or ``.ID.gz`` file and return rail IDs in order.

    The file is a tab-separated table with a header row. The function looks for
    a column named ``rail_id`` (case-insensitive); if absent, it falls back to
    the first column. A second parse attempt with ``sep=None`` (Python engine)
    is made if the initial tab-delimited parse fails.

    Args:
        id_path: Path to the junction ID file (``.ID`` or ``.ID.gz``).

    Returns:
        An ordered list of rail ID strings, one per row.

    Raises:
        recount3.errors.LoadError: If the file is malformed or has no rows.
        OSError: If the file cannot be opened.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "junctions.ID"
        ...     _ = path.write_text("rail_id\n148551\n148552\n")
        ...     _read_id_rail_ids(path)
        ['148551', '148552']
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
    r"""Read a MatrixMarket file into a SciPy CSR sparse array.

    The parsed object is always normalised to a :class:`scipy.sparse.csr_array`
    so that the return type stays identical across the supported SciPy range,
    regardless of whether the installed SciPy hands back a sparse matrix or a
    sparse array from :func:`scipy.io.mmread`.

    Args:
        mm_path: The local file system path pointing to the MatrixMarket
            file (typically ending in .MM or .MM.gz).

    Returns:
        A 2-dimensional CSR array with junctions in rows and samples in
        columns, in file order.

    Raises:
        OSError: If the file cannot be opened.
        LoadError: If the file is malformed or the matrix is not 2D.

    Examples:
        >>> import tempfile
        >>> with tempfile.TemporaryDirectory() as root:
        ...     path = pathlib.Path(root) / "junctions.MM"
        ...     _ = path.write_text(
        ...         "%%MatrixMarket matrix coordinate integer general\n"
        ...         "2 2 1\n"
        ...         "2 1 7\n"
        ...     )
        ...     _read_mm_matrix(path).toarray().tolist()
        [[0, 0], [7, 0]]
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
      KeyError: If ``resource_type`` or a required field is missing or empty.
      ValueError: If ``resource_type`` is unknown or a field value is invalid.
      TypeError: If ``fields`` contains a name that is not a description field.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.

    Examples:
        >>> import recount3 as r3
        >>> from recount3 import resource
        >>> resource.build_url(
        ...     "data_sources",
        ...     organism="human",
        ...     config=r3.default_config(base_url="https://example.org/r3"),
        ... )
        'https://example.org/r3/human/homes_index'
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
        description: An instance of ``R3ResourceDescription`` that identifies
            the resource and determines its path on the mirror.
        url: Absolute URL of the remote resource. If not provided, it is
            derived by joining the configured base URL with the description's
            relative path.
        filepath: Optional local path where the resource was last materialized
            in a directory (copied, linked, or downloaded). Accepts a ``str``
            or any :class:`os.PathLike` (:data:`~recount3.StrPath`), but always
            reads back as a ``str``: the constructor normalizes an
            :class:`os.PathLike`, matching what :meth:`download` stores, so
            two resources naming the same file compare equal and ``repr``
            renders one spelling.
        config: Optional ``Config`` with network and cache settings. If
            omitted, each operation reads :func:`~recount3.default_config`.

    Note:
        Two resources are equal when they identify the same file: equality
        covers ``description``, ``url``, ``filepath`` and ``config``, and
        deliberately excludes the parsed object held in ``_cached_data``.
        Comparing that object would compare whatever it happens to be, and
        for the ``pandas.DataFrame`` that counts and metadata parse into,
        ``==`` is element-wise, so the truth value the comparison needs is
        ambiguous and raises. Whether a resource has been loaded is not part
        of which file it is, so leaving it out is also the right meaning.

    Examples:
        >>> import recount3 as r3
        >>> res = r3.R3Resource(
        ...     r3.R3DataSources("data_sources", organism="human"),
        ...     config=r3.default_config(base_url="https://example.org/r3"),
        ... )
        >>> res.url
        'https://example.org/r3/human/homes_index'

        Download and parse the file::

            res = r3.search_data_sources(organism="human")[0]
            homes = res.load()  # ['data_sources/sra', ...]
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
        """Initialize derived fields after dataclass instantiation.

        Raises:
            recount3.errors.ConfigurationError: If ``config`` is omitted and the
                environment settings are invalid.
        """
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
          KeyError: If ``resource_type`` or a required field is missing or
              empty.
          ValueError: If ``resource_type`` is unknown or a field value is
              invalid.
          TypeError: If the mapping contains a key that is not a description
              field.
          recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

        Examples:
            >>> import json
            >>> import recount3 as r3
            >>> line = '{"resource_type": "data_sources", "organism": "human"}'
            >>> r3.R3Resource.from_mapping(json.loads(line)).arcname
            'human/homes_index'
        """
        fields = dict(mapping)
        fields.pop("url", None)
        fields.pop("arcname", None)
        desc = _descriptions.R3ResourceDescription(**fields)
        return cls(description=desc, config=config)

    @property
    def arcname(self) -> str:
        """Deterministic ZIP arcname derived from the URL path.

        Returns:
            The mirror-relative path, used as the member name in ZIP archives.

        Examples:
            >>> import recount3 as r3
            >>> desc = r3.R3DataSources("data_sources", organism="mouse")
            >>> r3.R3Resource(desc).arcname
            'mouse/homes_index'
        """
        return self.description.url_path().lstrip("/")

    def _cache_root(self) -> pathlib.Path:
        """Resolve the cache directory for this resource.

        Returns:
            The directory from the resource's configuration, or from the default
            configuration when it has none. It is not created.

        Raises:
            recount3.errors.ConfigurationError: If ``config`` is omitted and the
                environment settings are invalid.

        Examples:
            ::

                res._cache_root()  # For example, ~/.cache/recount3/files
        """
        cfg = self.config or r3_config.default_config()
        return pathlib.Path(cfg.cache_dir)

    def _cached_path(self, *, require_exists: bool = False) -> pathlib.Path:
        """Compute the local cache path without downloading the resource.

        The cache directory is created if absent.

        Args:
            require_exists: Check that the payload is present.

        Returns:
            Path of the registered payload in the shared cache, or the native
            path derived from the URL.

        Raises:
            FileNotFoundError: If ``require_exists`` is True and the payload is
                missing.
            recount3.errors.CacheError: If the shared registry fails.
            ImportError: If the optional cache backend is selected and
                unavailable.
            OSError: If the cache directory or payload cannot be accessed.

        Examples:
            ::

                path = res._cached_path()
                path.exists()  # False until the resource is downloaded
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
            mode: ``"enable"`` uses an existing cached file and downloads only
                if it is absent. ``"update"`` always downloads and replaces it.
            chunk_size: Number of bytes to read and write at a time.

        Returns:
            Path to the cached file.

        Raises:
            ValueError: If ``mode`` is ``"disable"``, which has no cached file,
                or is not a known cache mode.
            recount3.errors.DownloadError: If the transfer fails.
            recount3.errors.CacheError: If the shared registry fails.
            ImportError: If the optional cache backend is selected and
                unavailable.
            OSError: If the cache directory cannot be created or accessed.

        Examples:
            ::

                path = res._ensure_cached(mode="enable", chunk_size=1024 * 1024)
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

        Use this to read the cached file yourself rather than through
        :meth:`load`. Computing the path alone does not guarantee that the file
        exists, so opening it could raise :exc:`FileNotFoundError` on first use.

        Fetching is delegated to :meth:`download`, so the configured retry,
        locking, and atomic-replace behavior applies unchanged.

        Args:
            download: If True, download the resource when it is not already
                cached. If False, never touch the network; an absent file
                raises instead.

        Returns:
            Path to the cached file. It is absolute if the configured cache
            directory is.

        Raises:
            FileNotFoundError: If the file is absent and ``download`` is False.
            ValueError: If the file is absent and the configuration disables
                caching.
            ImportError: If the optional cache backend is selected and
                unavailable.
            recount3.errors.CacheError: If the shared cache registry failed or
                is inconsistent.
            recount3.errors.DownloadError: If the download fails.
            OSError: If the cache directory or payload cannot be accessed.

        Examples:
            Read a cached file directly, fetching it on first use::

                import gzip

                with gzip.open(res.ensure_cached(), "rb") as handle:
                    header = handle.readline()

            Use only what is already on disk::

                try:
                    path = res.ensure_cached(download=False)
                except FileNotFoundError:
                    print("Not downloaded yet")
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
        cache_mode: r3_types.CacheMode = r3_config._DEFAULT_CACHE_MODE,
        overwrite: bool = False,
        chunk_size: int | None = None,
    ) -> str | None:
        """Ensure resource availability and optionally materialize it.

        Transitions the remote resource to the local system. Caches the file,
        writes it to a specific directory, or appends it to a ZIP archive
        depending on the arguments provided.

        Args:
            path: Target destination, as a string or any :class:`os.PathLike`
                object such as :class:`pathlib.Path`. If None, performs a
                cache-only download. If an existing directory or a path without
                a suffix, links or copies the file there, creating the directory
                as needed. If a '.zip' path, adds the file to the archive under
                :attr:`arcname`.
            cache_mode: Caching behavior. 'enable' uses existing cache,
                'disable' streams directly to ``path`` without caching, 'update'
                forces a cache refresh before materialization. A configuration
                with ``cache_disabled`` set always uses 'disable'.
            overwrite: If True, replace existing files at the destination.
                By default, preserve them even when caching is disabled.
            chunk_size: Positive byte count per read. Defaults to the
                configured chunk size.

        Returns:
            The destination file path as a string if materialized to a
            directory, including when an existing file was preserved. None if
            performing a cache-only download or adding to a ZIP archive.

        Raises:
            recount3.errors.ConfigurationError: The chunk size is nonpositive.
            recount3.errors.DownloadError: A transfer fails after retries, or an
                existing '.zip' destination is not a valid archive.
            recount3.errors.CacheError: The shared cache registry fails.
            ImportError: The optional cache backend is selected and unavailable.
            IsADirectoryError: A directory occupies the destination file path
                when overwrite is disabled.
            ValueError: Combinations are invalid (e.g., path=None with
                cache_mode='disable'), the cache mode is unknown, or path has an
                unsupported format.
            OSError: The cache or destination cannot be accessed or written.

        Examples:
            Cache the file without copying it anywhere::

                res.download(path=None, cache_mode="enable")

            Copy the cached file into a local directory::

                dest = res.download(path="recount3_files")

            Add the file to a ZIP archive::

                res.download(path="recount3_files.zip")

            Force a cache refresh before copying::

                dest = res.download(
                    path="recount3_files", cache_mode="update", overwrite=True
                )
        """
        cfg = self.config or r3_config.default_config()
        if cfg.cache_disabled:
            cache_mode = "disable"
        if chunk_size is not None:
            cfg = dataclasses.replace(cfg, chunk_size=chunk_size)

        if cache_mode not in get_args(r3_types.CacheMode):
            raise ValueError(f"Invalid cache_mode: {cache_mode!r}")

        if path is None:
            if cache_mode == "disable":
                raise ValueError(
                    "path=None with cache_mode='disable' is invalid; "
                    "cache-only requires cache enabled."
                )
            self._ensure_cached(mode=cache_mode, chunk_size=cfg.chunk_size)
            return None

        output_path, _ = self._materialize(
            path, cfg, cache_mode, overwrite=overwrite
        )
        return output_path

    def _materialize(
        self,
        path: r3_types.StrPath,
        cfg: r3_config.Config,
        cache_mode: r3_types.CacheMode,
        *,
        overwrite: bool,
    ) -> tuple[str | None, bool]:
        """Write the resource to a directory or ZIP archive unless it is there.

        :meth:`download` and the CLI share this method, so both preserve the
        same files. An occupied destination path fails before the transfer. The
        outcome is decided while holding the destination lock. Unless
        ``cache_mode`` is ``"disable"``, a preserved file in a directory still
        populates or refreshes the cache.

        Args:
            path: Destination directory or ``.zip`` path.
            cfg: Effective configuration for this download, including the chunk
                size. Its ``cache_disabled`` setting overrides ``cache_mode``.
            cache_mode: Validated caching behavior.
            overwrite: Whether to replace an existing file or archive member.

        Returns:
            The destination file path, or None for a ZIP archive, and whether
            the file was written rather than preserved.

        Raises:
            ValueError: If ``path`` is neither a directory nor a ``.zip`` path.
            IsADirectoryError: If something other than a regular file occupies
                the destination file path and ``overwrite`` is False.
            recount3.errors.DownloadError: If the transfer fails, or an existing
                ``.zip`` destination is not a valid archive.
            recount3.errors.CacheError: If the shared registry fails.
            ImportError: If the optional cache backend is selected and
                unavailable.
            OSError: If the cache or destination cannot be accessed or written.

        Examples:
            ::

                cfg = r3.default_config()
                output_path, written = res._materialize(
                    "recount3_files", cfg, "enable", overwrite=False
                )
        """
        destination = pathlib.Path(path)
        if _filesystem._is_zip_path(destination):
            written = self._download_zip(
                destination, cfg, cache_mode, cfg.chunk_size, overwrite
            )
            return None, written
        if destination.suffix and not destination.is_dir():
            raise ValueError(
                f"path must be a directory or a .zip file, got: {path!r}"
            )

        dest_path = destination / pathlib.Path(self.description.url_path()).name
        if not overwrite:
            _filesystem._has_file(dest_path)
        cached = (
            None
            if cfg.cache_disabled or cache_mode == "disable"
            else self._ensure_cached(mode=cache_mode, chunk_size=cfg.chunk_size)
        )
        with _filesystem._path_lock_for_path(dest_path):
            written = overwrite or not _filesystem._has_file(dest_path)
            if written:
                if cached is not None:
                    _filesystem._hardlink_or_copy(cached, dest_path)
                else:
                    _download.download_to_file(
                        self.url or "",
                        dest_path,
                        chunk_size=cfg.chunk_size,
                        timeout=cfg.timeout,
                        insecure_ssl=cfg.insecure_ssl,
                        user_agent=cfg.user_agent,
                        attempts=cfg.max_retries,
                    )
        self.filepath = str(dest_path)
        return self.filepath, written

    def _download_zip(
        self,
        path: pathlib.Path,
        cfg: r3_config.Config,
        cache_mode: r3_types.CacheMode,
        chunk_size: int,
        overwrite: bool,
    ) -> bool:
        """Write an archive member and report the outcome from the ZIP lock.

        Args:
            path: Destination ZIP archive.
            cfg: Effective configuration for this download.
            cache_mode: Validated caching behavior.
            chunk_size: Number of bytes to read and write at a time.
            overwrite: Whether to replace an existing member.

        Returns:
            True if the member was written, False if an existing one was kept.

        Raises:
            recount3.errors.DownloadError: If the transfer fails or ``path`` is
                not a valid ZIP archive.
            recount3.errors.CacheError: If the shared registry fails.
            ImportError: If the optional cache backend is selected and
                unavailable.
            zipfile.BadZipFile: If the archive is malformed.
            OSError: If the cache or archive cannot be accessed or written.

        Examples:
            ::

                cfg = r3.default_config()
                written = res._download_zip(
                    pathlib.Path("counts.zip"),
                    cfg,
                    cache_mode="enable",
                    chunk_size=cfg.chunk_size,
                    overwrite=False,
                )
        """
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
            reports HTTP 404 or 410 or a local file is absent. False for other
            failures and for resources outside a collection.

        Examples:
            >>> res = R3Resource(
            ...     _descriptions.R3CollectionMetadata(
            ...         "collection_metadata",
            ...         organism="human",
            ...         collection="ccle",
            ...         table_name="custom",
            ...     )
            ... )
            >>> missing = urllib.error.URLError(FileNotFoundError())
            >>> res._is_unpublished_collection_metadata(missing)
            True
            >>> res._is_unpublished_collection_metadata(TimeoutError())
            False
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
        match cause:
            case urllib.error.HTTPError(code=code):
                return code in {404, 410}
            case urllib.error.URLError(reason=FileNotFoundError()):
                return True
            case _:
                return False

    def _load_junction_matrix(self, mm_cached: pathlib.Path) -> pd.DataFrame:
        """Label the cached junction matrix using its ID sidecar.

        The ID file is downloaded to the cache if absent.

        Args:
            mm_cached: Path to the cached MatrixMarket file.

        Returns:
            A sparse-backed DataFrame with the row positions as string labels
            and the rail IDs as column labels.

        Raises:
            recount3.errors.LoadError: If the ID URL cannot be derived, either
                file is malformed, or the number of IDs does not match the
                matrix.
            recount3.errors.DownloadError: If the ID file cannot be retrieved.
            recount3.errors.CacheError: If the shared registry fails.
            OSError: If a cached file cannot be accessed.

        Examples:
            ::

                res = r3.search_count_files_junctions(
                    organism="human", data_source="sra", project="SRP009615"
                )[0]
                counts = res._load_junction_matrix(res.ensure_cached())
        """
        cfg = self.config or r3_config.default_config()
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
        return counts

    def _load_junction_ranges(self, *, download: bool) -> pd.DataFrame:
        """Return the junction coordinate (RR) table of this resource.

        A loaded table is reused. Otherwise, the file is parsed from the cache.

        Args:
            download: If True, download the file when it is not cached and keep
                the parsed table in memory, as :meth:`load` does. If False,
                never touch the network and leave the resource unloaded.

        Returns:
            The coordinate table as published. Callers must not modify it,
            because the resource may share it.

        Raises:
            FileNotFoundError: If the file is not cached and ``download`` is
                False.
            ValueError: If the file is not cached and the configuration disables
                caching.
            recount3.errors.DownloadError: If the file cannot be retrieved.
            recount3.errors.LoadError: If the file is malformed.
            recount3.errors.CacheError: If the shared registry fails.
            ImportError: If the optional cache backend is selected and
                unavailable.
            OSError: If the cached file cannot be accessed.

        Examples:
            ::

                res = r3.search_count_files_junctions(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    junction_extension="RR",
                )[0]
                ranges = res._load_junction_ranges(download=True)
                ranges[["chromosome", "start", "end", "strand"]].head()
        """
        if isinstance(self._cached_data, pd.DataFrame):
            return self._cached_data
        ranges = _read_junction_table(self.ensure_cached(download=download))
        if download:
            self._cached_data = ranges
        return ranges

    def load(self, *, force: bool = False) -> object:
        """Parse the resource into an appropriate in-memory Python object.

        Downloads and caches the resource if missing. Uses the resource
        description to determine the parsing strategy (e.g., BigWig, tabular
        counts, junctions).
        Caches the resulting object internally to prevent redundant disk I/O.
        Annotation GTF files have no loader here; read them from
        :meth:`ensure_cached`.

        Args:
            force: If True, bypasses the in-memory object cache and re-parses
                data directly from disk.

        Returns:
            The parsed object. Tabular counts and metadata return a
            :class:`pandas.DataFrame`, homes indexes return a list of lines, and
            BigWig files return an open :class:`~recount3.BigWigFile`. Repeated
            calls return the same object, so changes to it persist until
            :meth:`clear_loaded` or a forced reload.

        Raises:
            FileNotFoundError: The file is missing from the cache post-download.
            ValueError: The configuration disables caching, which loading
                requires.
            ImportError: A BigWig resource is loaded without ``pyBigWig``, or
                the optional cache backend is unavailable.
            RuntimeError: ``pyBigWig`` cannot open a BigWig file.
            recount3.errors.CacheError: The shared cache registry fails.
            recount3.errors.DownloadError: A required file could not be
                retrieved.
            recount3.errors.LoadError: Parsing fails, matrix shapes mismatch, or
                the resource type is currently unsupported.
            OSError: The cache directory or payload cannot be accessed.

        Examples:
            Load a gene/exon count matrix as a DataFrame::

                counts = gene_count_res.load()  # -> pd.DataFrame

            Load a BigWig coverage file (close it when done)::

                bigwig_res = r3.search_bigwig_files(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    sample="SRR387777",
                )[0]
                bw = bigwig_res.load()  # -> BigWigFile
                vals = bw.values("chr1", 0, 1_000_000)
                bw.close()

            Re-parse from disk, bypassing the in-memory cache::

                counts = res.load(force=True)
        """
        if not force and self._cached_data is not None:
            return self._cached_data

        self._unpublished_metadata = False
        try:
            self.download(path=None, cache_mode="enable")
        except (errors.DownloadError, OSError) as exc:
            self._unpublished_metadata = (
                self._is_unpublished_collection_metadata(exc)
            )
            raise
        cached = self._cached_path(require_exists=True)

        rtype = getattr(self.description, "resource_type", None)
        name = cached.name.lower()
        obj: object
        match rtype:
            case "bigwig_files":
                reader = _bigwig.BigWigFile(cached)
                reader._ensure_open()
                obj = reader
            case "count_files_gene_or_exon":
                obj = _read_gene_or_exon_counts(cached)
            case "count_files_junctions":
                junction_extension = str(
                    getattr(self.description, "junction_extension", "MM")
                ).upper()
                match junction_extension:
                    case "MM":
                        obj = self._load_junction_matrix(cached)
                    case "ID" | "RR":
                        obj = _read_junction_table(cached)
                    case _:
                        raise errors.LoadError(
                            "Unsupported junction_extension "
                            f"{junction_extension!r} for {cached.name!r}."
                        )
            case _ if rtype == "collection_metadata" or name.endswith(
                (".tsv", ".tsv.gz", ".md.gz")
            ):
                with _parsing(cached):
                    obj = _read_metadata_table(cached)
            case "data_sources" if name.endswith("homes_index"):
                with _parsing(cached):
                    obj = cached.read_text(encoding="utf-8").splitlines()
            case _:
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

        Examples:
            >>> import recount3 as r3
            >>> res = r3.search_data_sources(organism="human")[0]
            >>> res.is_loaded()
            False
        """
        return self._cached_data is not None

    def get_loaded(self) -> object | None:
        """Retrieve the parsed in-memory object without triggering disk I/O.

        Returns:
            The loaded object if present, otherwise None.

        Examples:
            ::

                counts = res.get_loaded()
                if counts is None:
                    counts = res.load()
        """
        return self._cached_data

    def clear_loaded(self) -> None:
        """Evict the in-memory cache and close file handles if open.

        Does not delete or modify the on-disk file cache.

        Examples:
            Release a large matrix after using it::

                total = res.load().sum()
                res.clear_loaded()
                res.is_loaded()  # False
        """
        obj = self._cached_data
        try:
            if isinstance(obj, _bigwig.BigWigFile):
                obj.close()
        finally:
            self._cached_data = None
            self._unpublished_metadata = False

    def __repr__(self) -> str:
        r"""Return a string representation of the instance.

        Returns:
            The class name with the URL, ZIP member name, and local path.

        Examples:
            >>> import recount3 as r3
            >>> desc = r3.R3DataSources("data_sources", organism="human")
            >>> res = r3.R3Resource(desc, url="https://example.org/index")
            >>> print(repr(res).replace(", ", ",\n"))
            R3Resource(url='https://example.org/index',
            arcname='human/homes_index',
            filepath=None)
        """
        cls = self.__class__.__name__
        return (
            f"{cls}(url={self.url!r}, arcname={self.arcname!r}, "
            f"filepath={self.filepath!r})"
        )
