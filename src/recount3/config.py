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
"""Configuration helpers for recount3.

Each call to :func:`default_config` combines explicit keyword arguments,
environment variables, and package defaults in that order. The CLI passes
its flags as explicit arguments. Pass the resulting immutable :class:`Config`
to discovery functions to use the same mirror and cache for metadata
lookups and subsequent downloads.

The module also exposes three cache utility functions:
:func:`recount3_cache`, :func:`recount3_cache_files`, and
:func:`recount3_cache_rm`.

Environment variables (all optional):
  * ``RECOUNT3_URL`` (``--base-url``): mirror base URL. A trailing slash
    is added automatically. See :ref:`recount3-mirrors` for addresses and
    the default mirror.
  * ``RECOUNT3_CACHE_BACKEND`` (``--cache-backend``): ``filesystem`` (default)
    or the optional ``pybiocfilecache`` registry.
  * ``RECOUNT3_CACHE_DIR`` (``--cache-dir``): directory for downloaded files.
    See :ref:`cache-and-configuration` for each backend's default directory
    and platform overrides.
  * ``RECOUNT3_CACHE_DISABLE``: set to ``"1"`` to disable caching.
  * ``RECOUNT3_HTTP_TIMEOUT`` (``--timeout``): HTTP timeout in seconds
    (positive integer, default 60).
  * ``RECOUNT3_MAX_RETRIES`` (``--retries``): maximum download attempts on
    transient errors, including the initial request (nonnegative integer,
    default 3). Both 0 and 1 allow a single attempt.
  * ``RECOUNT3_INSECURE_SSL`` (``--insecure-ssl``): set to ``"1"`` to skip
    certificate verification on HTTPS mirrors when debugging TLS errors.
  * ``RECOUNT3_USER_AGENT`` (``--user-agent``): custom HTTP User-Agent header.
  * ``RECOUNT3_CHUNK_SIZE`` (``--chunk-size``): streaming chunk size in bytes
    (positive integer, default 1048576, or 1 MiB).

Typical usage example::

    import recount3 as r3

    # Read the current cache directory (creates it if absent):
    cache_dir = r3.recount3_cache()

    # Override the cache location for this search and its downloads.
    cfg = r3.default_config(cache_dir="/scratch/recount3_cache")
    custom_cache_dir = r3.recount3_cache(cfg)
    resources = r3.search_data_sources(organism="human", config=cfg)

    # Remove the cached files of one project (dry run first):
    def in_project(path):
        return "SRP009615" in path.name

    to_delete = r3.recount3_cache_rm(predicate=in_project, dry_run=True)
    r3.recount3_cache_rm(predicate=in_project)
"""

from __future__ import annotations

from collections.abc import Callable
import dataclasses
import os
import pathlib
import stat
import sys

from recount3 import _cache
from recount3 import _filesystem
from recount3 import errors
from recount3 import types as r3_types
from recount3 import version

_DEFAULT_BASE_URL = "http://duffel.rail.bio/recount3/"
_DEFAULT_TIMEOUT = 60
_DEFAULT_MAX_RETRIES = 3
_DEFAULT_CHUNK_SIZE: int = 1024 * 1024  # 1 MiB
_DEFAULT_CACHE_BACKEND = "filesystem"
_DEFAULT_CACHE_MODE: r3_types.CacheMode = "enable"
_DEFAULT_DOWNLOAD_THREADS = 8
_CACHE_BACKENDS = (_DEFAULT_CACHE_BACKEND, "pybiocfilecache")


@dataclasses.dataclass(frozen=True, slots=True)
class Config:
    """Immutable configuration bag.

    Use :func:`default_config` to fill unspecified settings from the
    environment and the package defaults.

    Attributes:
      base_url: Base URL for the recount3 mirror (ends with a trailing slash).
          See :ref:`recount3-mirrors` for the available mirrors.
      timeout: Positive network timeout in seconds.
      insecure_ssl: True to disable TLS certificate verification (not
          recommended). Only affects ``https://`` base URLs; a no-op for the
          default ``http://`` Duffel mirror.
      max_retries: Maximum total download attempts, including the initial
          request. A value of 0 still allows the initial request.
      user_agent: Custom HTTP User-Agent.
      cache_dir: Cache directory for downloaded files.
      cache_disabled: If True, disable cache behavior globally.
      chunk_size: Positive chunk size in bytes for streaming copies.
      cache_backend: "filesystem" or opt-in "pybiocfilecache" registry.

    Examples:
        Derive a variant of an existing configuration:

        >>> import dataclasses
        >>> import recount3 as r3
        >>> cfg = r3.default_config(timeout=60)
        >>> dataclasses.replace(cfg, timeout=120).timeout
        120
    """

    base_url: str
    timeout: int
    insecure_ssl: bool
    max_retries: int
    user_agent: str
    cache_dir: pathlib.Path
    cache_disabled: bool
    chunk_size: int = _DEFAULT_CHUNK_SIZE
    cache_backend: str = _DEFAULT_CACHE_BACKEND

    def __post_init__(self) -> None:
        """Validate the effective settings before performing any I/O.

        Raises:
            recount3.errors.ConfigurationError: If ``timeout`` or ``chunk_size``
                is below 1, ``max_retries`` is negative, or the cache backend is
                unknown.

        Examples:
            >>> import recount3 as r3
            >>> r3.default_config(cache_backend="redis")
            Traceback (most recent call last):
                ...
            recount3.errors.ConfigurationError: Unknown cache backend: 'redis'
        """
        for setting, value, minimum in (
            ("timeout (--timeout / RECOUNT3_HTTP_TIMEOUT)", self.timeout, 1),
            (
                "max_retries (--retries / RECOUNT3_MAX_RETRIES)",
                self.max_retries,
                0,
            ),
            (
                "chunk_size (--chunk-size / RECOUNT3_CHUNK_SIZE)",
                self.chunk_size,
                1,
            ),
        ):
            if value < minimum:
                raise errors.ConfigurationError(
                    f"{setting} must be at least {minimum} (got {value})"
                )
        if self.cache_backend not in _CACHE_BACKENDS:
            raise errors.ConfigurationError(
                f"Unknown cache backend: {self.cache_backend!r}"
            )


def _default_cache_dir(backend: str) -> pathlib.Path:
    """Choose the native directory or mirror R's R_user_dir cache rules.

    Args:
        backend: Cache backend name. ``"pybiocfilecache"`` selects the directory
            shared with R; any other value selects the native directory.

    Returns:
        The default cache directory. It is not created.

    Raises:
        RuntimeError: If the home directory is needed and cannot be determined.

    Examples:
        >>> _default_cache_dir("filesystem").parts[-3:]
        ('.cache', 'recount3', 'files')
        >>> _default_cache_dir("pybiocfilecache").parts[-2:]
        ('R', 'recount3')
    """
    if backend != "pybiocfilecache":
        return pathlib.Path.home() / ".cache" / "recount3" / "files"
    root = os.environ.get("R_USER_CACHE_DIR") or os.environ.get(
        "XDG_CACHE_HOME"
    )
    if root:
        base = pathlib.Path(root)
    elif sys.platform == "win32":
        base = pathlib.Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "cache"
    elif sys.platform == "darwin":
        base = pathlib.Path.home() / "Library" / "Caches" / "org.R-project.R"
    else:
        base = pathlib.Path.home() / ".cache"
    return base / "R" / "recount3"


def _env_int(name: str, default: int, override: int | None) -> int:
    """Read an integer setting with its name in conversion errors.

    Args:
        name: Environment variable name.
        default: Value to use when the variable is unset.
        override: Explicit value that takes precedence over the environment, or
            None.

    Returns:
        The explicit, environment, or default value, in that order.

    Raises:
        recount3.errors.ConfigurationError: If the variable is not an integer.

    Examples:
        >>> _env_int("RECOUNT3_EXAMPLE_UNSET", 60, None)
        60
        >>> _env_int("RECOUNT3_EXAMPLE_UNSET", 60, 10)
        10
    """
    if override is not None:
        return override
    value = os.environ.get(name)
    if value is None:
        return default
    try:
        return int(value)
    except ValueError as exc:
        raise errors.ConfigurationError(
            f"{name} must be an integer (got {value!r})"
        ) from exc


def default_config(
    *,
    base_url: str | None = None,
    cache_backend: str | None = None,
    cache_dir: str | pathlib.Path | None = None,
    cache_disabled: bool | None = None,
    timeout: int | None = None,
    max_retries: int | None = None,
    chunk_size: int | None = None,
    user_agent: str | None = None,
    insecure_ssl: bool | None = None,
) -> Config:
    """Build a configuration from explicit settings and the environment.

    Each supplied value overrides its environment variable before parsing
    and validation. Omitted settings fall back to the environment and then
    the package defaults.

    Args:
      base_url: Mirror URL. A trailing slash is added automatically.
      cache_backend: Cache backend used to select the default directory.
      cache_dir: Cache directory. An explicit directory or
        ``RECOUNT3_CACHE_DIR`` takes precedence over the backend default.
      cache_disabled: Whether to disable caching.
      timeout: Positive HTTP timeout in seconds.
      max_retries: Nonnegative attempt limit. Zero allows one attempt.
      chunk_size: Positive number of bytes per streaming read.
      user_agent: HTTP User-Agent header.
      insecure_ssl: Whether to disable HTTPS certificate verification.

    Returns:
      The resolved :class:`Config`.

    Raises:
      recount3.errors.ConfigurationError: A numeric setting is malformed or
        out of range, or the cache backend is unknown.
      RuntimeError: The default cache directory is needed and the home
        directory cannot be determined.

    Examples:
        >>> import recount3 as r3
        >>> cfg = r3.default_config(
        ...     base_url="https://example.org/recount3",
        ...     cache_dir="recount3_cache",
        ...     max_retries=5,
        ... )
        >>> cfg.base_url, cfg.cache_dir.name, cfg.max_retries
        ('https://example.org/recount3/', 'recount3_cache', 5)

        Pass the result to searches so their downloads use the same settings::

            resources = r3.search_data_sources(organism="human", config=cfg)
    """
    if base_url is None:
        base_url = os.environ.get("RECOUNT3_URL", _DEFAULT_BASE_URL)
    if cache_backend is None:
        cache_backend = os.environ.get(
            "RECOUNT3_CACHE_BACKEND", _DEFAULT_CACHE_BACKEND
        )
    if cache_dir is None:
        cache_dir = os.environ.get("RECOUNT3_CACHE_DIR")
    if cache_dir is None:
        cache_dir = _default_cache_dir(cache_backend)
    if cache_disabled is None:
        cache_disabled = os.environ.get("RECOUNT3_CACHE_DISABLE", "0") == "1"
    if user_agent is None:
        user_agent = os.environ.get("RECOUNT3_USER_AGENT") or (
            f"recount3-python/{version.__version__} "
            "(+https://github.com/MoseleyBioinformaticsLab/recount3)"
        )
    if insecure_ssl is None:
        insecure_ssl = os.environ.get("RECOUNT3_INSECURE_SSL", "0") == "1"
    return Config(
        base_url=base_url.rstrip("/") + "/",
        timeout=_env_int("RECOUNT3_HTTP_TIMEOUT", _DEFAULT_TIMEOUT, timeout),
        insecure_ssl=insecure_ssl,
        max_retries=_env_int(
            "RECOUNT3_MAX_RETRIES", _DEFAULT_MAX_RETRIES, max_retries
        ),
        user_agent=user_agent,
        cache_dir=pathlib.Path(cache_dir),
        cache_backend=cache_backend,
        cache_disabled=cache_disabled,
        chunk_size=_env_int(
            "RECOUNT3_CHUNK_SIZE", _DEFAULT_CHUNK_SIZE, chunk_size
        ),
    )


def recount3_cache(config: Config | None = None) -> pathlib.Path:
    """Return the cache directory used for recount3 downloads.

    The directory is created if absent.

    Args:
      config: Optional configuration. If None, :func:`default_config` is
        used.

    Returns:
      The configured cache directory as a :class:`pathlib.Path`. A relative
      ``cache_dir`` is returned as is, without resolving it.

    Raises:
      NotADirectoryError: If the path exists but is not a directory.
      OSError: If the directory cannot be created.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.

    Examples:
        ::

            cache_dir = r3.recount3_cache()

        Use a directory other than the configured default::

            cfg = r3.default_config(cache_dir="scratch_cache")
            cache_dir = r3.recount3_cache(cfg)
    """
    cfg = config or default_config()
    _filesystem._ensure_dir(cfg.cache_dir)
    return cfg.cache_dir


def _is_cache_directory(root: pathlib.Path) -> bool:
    """Distinguish an absent cache from an inaccessible one.

    Args:
        root: Configured cache directory.

    Returns:
        True if ``root`` is a directory, False if it does not exist or is
        another kind of file.

    Raises:
        OSError: If ``root`` cannot be accessed, for example because a parent
            directory denies permission.

    Examples:
        >>> _is_cache_directory(pathlib.Path.cwd())
        True
        >>> _is_cache_directory(pathlib.Path("no_such_cache"))
        False
    """
    try:
        return stat.S_ISDIR(root.stat().st_mode)
    except FileNotFoundError:
        return False


def recount3_cache_files(
    config: Config | None = None,
    *,
    pattern: str | None = None,
) -> list[pathlib.Path]:
    """List cached files managed by recount3.

    Args:
      config: Optional configuration. If None, :func:`default_config` is
        used.
      pattern: Optional glob-style pattern (as accepted by
        :meth:`pathlib.Path.rglob`) to filter files relative to the cache
        root. Cached names combine a hash with the original filename, so start
        a pattern with ``*``, for example ``"*.gtf.gz"`` or ``"*SRP009615*"``.
        If None, all files are returned.

    Returns:
      A sorted list of payload paths, excluding database internals. The
      optional backend includes registered external or missing paths as well
      as native files. An absent cache directory yields an empty list.

    Raises:
      recount3.errors.CacheError: If the shared registry cannot be read.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      ImportError: If the optional backend is selected and unavailable.
      OSError: If the cache directory cannot be accessed.

    Examples:
        List every cached file, then only those of one project::

            for path in r3.recount3_cache_files():
                print(path.name, path.stat().st_size)

            project_files = r3.recount3_cache_files(pattern="*SRP009615*")
    """
    cfg = config or default_config()
    root = cfg.cache_dir

    if not _is_cache_directory(root):
        return []

    glob_pattern = pattern if pattern is not None else "*"
    files = [
        path
        for path in root.rglob(glob_pattern)
        if path.is_file() and not _cache._cache_internal(path, root)
    ]
    if cfg.cache_backend == "pybiocfilecache":
        files.extend(
            path
            for path in _cache._biocfilecache_paths(root)
            if not _cache._cache_internal(path, root)
            and path.match(glob_pattern)
        )
        files = list({path.resolve() for path in files})
    return sorted(files, key=str)


def recount3_cache_rm(
    *,
    config: Config | None = None,
    predicate: Callable[[pathlib.Path], bool] | None = None,
    dry_run: bool = False,
) -> list[pathlib.Path]:
    """Remove cached files that match a predicate.

    This helper is analogous to the R-side ``recount3_cache_rm()``: it
    walks the cache directory and removes any file for which ``predicate``
    returns True, including files left by interrupted downloads. Run removal
    while the cache is idle. Directories are left in place.

    Args:
      config: Optional configuration. If None, :func:`default_config` is
        used.
      predicate: Callable taking a :class:`pathlib.Path` and returning
        True if the file should be removed. If None, all cached files are
        selected.
      dry_run: If True, do not delete any files and only report which
        paths would be removed.

    Returns:
      A sorted list of :class:`pathlib.Path` objects that were removed from
      the cache (or would be removed when ``dry_run`` is True). With the
      optional backend, a registered payload outside the cache directory has
      its registry row dropped while the external file is left in place,
      matching R's ``action="asis"`` semantics.

    Raises:
      recount3.errors.CacheError: If the shared registry fails.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      ImportError: If the optional backend is selected and unavailable.
      OSError: If filesystem operations fail during deletion.
      Exception: Any exception raised by ``predicate``, before files are
        deleted.

    Examples:
        List everything that would be removed, without deleting::

            to_delete = r3.recount3_cache_rm(dry_run=True)

        Remove only files of one project, after previewing them::

            def in_project(path):
                return "SRP009615" in path.name

            print(r3.recount3_cache_rm(predicate=in_project, dry_run=True))
            r3.recount3_cache_rm(predicate=in_project)

        Remove all cached files (empty the cache)::

            r3.recount3_cache_rm()
    """
    cfg = config or default_config()
    root = cfg.cache_dir

    if not _is_cache_directory(root):
        return []

    def _select(path: pathlib.Path) -> bool:
        """Apply the caller's predicate, selecting every path without one.

        Args:
            path: Cached or staged file.

        Returns:
            The predicate's result, or True when ``predicate`` is None.
        """
        if predicate is None:
            return True
        return predicate(path)

    candidates = [path for path in recount3_cache_files(cfg) if _select(path)]
    shared = cfg.cache_backend == "pybiocfilecache"
    staged = [
        path
        for path in _cache._cache_staging_files(
            root.resolve() if shared else root
        )
        if _select(path)
    ]

    if not dry_run:
        if shared:
            _cache._remove_biocfilecache_files(root, candidates)
        else:
            for path in candidates:
                path.unlink()
        for path in staged:
            path.unlink(missing_ok=True)

    return sorted(candidates + staged, key=str)
