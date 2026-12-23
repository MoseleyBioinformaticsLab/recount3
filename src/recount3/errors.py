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
"""Domain-specific exceptions for recount3.

All exceptions inherit from :class:`Recount3Error`, so callers can catch
the base class to handle any recount3-specific failure, or catch a subclass
to handle a specific failure mode:

* :class:`Recount3Error`: base class for all recount3 exceptions.
* :class:`ConfigurationError`: invalid configuration, such as a malformed
  numeric setting or an unknown cache backend.
* :class:`CacheError`: the shared cache registry failed or is inconsistent.
* :class:`DiscoveryError`: sample discovery could not load any metadata.
* :class:`DownloadError`: a network or I/O failure occurred while
  downloading a resource.
* :class:`LoadError`: a resource was downloaded but could not be parsed
  (empty file, unexpected format, shape mismatch, missing columns).
* :class:`CompatibilityError`: resources that are incompatible with each
  other were combined in an operation such as
  :meth:`~recount3.bundle.R3ResourceBundle.stack_count_matrices`.
* :class:`RangesError`: genomic ranges could not be derived for a
  :class:`~summarizedexperiment.RangedSummarizedExperiment`. Subclasses
  distinguish missing sources, retrieval failures, parse failures and
  incomplete coverage.

Configuration and ranges errors also subclass :exc:`ValueError` so existing
handlers for invalid values continue to work.

Example:
    Handle a failed download separately from other package errors::

        import recount3 as r3

        try:
            resource = r3.search_data_sources(organism="human")[0]
            resource.download()
        except r3.DownloadError as exc:
            print(f"Download failed: {exc}")
        except r3.Recount3Error as exc:
            print(f"Unexpected recount3 error: {exc}")
"""

from __future__ import annotations


class Recount3Error(Exception):
    """Base class for recount3-related errors.

    Examples:
        Catch any recount3-specific failure:

        >>> from recount3 import errors
        >>> try:
        ...     raise errors.LoadError("Empty counts file")
        ... except errors.Recount3Error as exc:
        ...     print(type(exc).__name__, exc)
        LoadError Empty counts file
    """


class ConfigurationError(Recount3Error, ValueError):
    """Raised when configuration is invalid or inconsistent.

    Also a :exc:`ValueError`, so handlers for invalid values catch it.

    Examples:
        >>> from recount3 import config, errors
        >>> try:
        ...     config.default_config(chunk_size=0)
        ... except errors.ConfigurationError as exc:
        ...     print("Check the recount3 settings")
        Check the recount3 settings
    """


class CacheError(Recount3Error, RuntimeError):
    """Raised when the shared cache registry fails or is inconsistent.

    Also a :exc:`RuntimeError`. Filesystem errors accessing the cache
    directory or payload remain :exc:`OSError` instances.

    Examples:
        Report the SQLite error behind a registry failure::

            import recount3 as r3

            try:
                r3.recount3_cache_files()
            except r3.CacheError as exc:
                print(f"Shared cache failed: {exc} ({exc.__cause__!r})")
    """


class DiscoveryError(Recount3Error, RuntimeError):
    """Raised when sample discovery cannot load any metadata table.

    Attributes:
        failures: Pairs of resource URL and original exception in discovery
            order. The first exception is also the chained cause.

    Examples:
        List each metadata table that failed:

        >>> from recount3 import errors
        >>> exc = errors.DiscoveryError(
        ...     "No sample metadata loaded",
        ...     failures=(("https://example.org/a.gz", OSError("offline")),),
        ... )
        >>> for url, cause in exc.failures:
        ...     print(url, repr(cause))
        https://example.org/a.gz OSError('offline')
    """

    def __init__(
        self,
        message: str,
        *,
        failures: tuple[tuple[str | None, Exception], ...] = (),
    ) -> None:
        """Keep the original metadata failures alongside the summary.

        Args:
            message: Summary of the failure.
            failures: Pairs of resource URL and original exception in discovery
                order. The URL is None when the resource has none.
        """
        super().__init__(message)
        self.failures = failures


class DownloadError(Recount3Error):
    """Raised when a resource fails to download.

    The original network or filesystem exception is chained as the cause when
    there is one.

    Examples:
        Skip a resource that the mirror does not serve::

            import recount3 as r3

            resource = r3.search_data_sources(organism="human")[0]
            try:
                resource.download(path="downloads")
            except r3.DownloadError as exc:
                print(f"Skipping {resource.url}: {exc}")
    """


class LoadError(Recount3Error):
    """Raised when a resource fails to load or parse.

    Examples:
        Refresh a cached file that cannot be parsed::

            import recount3 as r3

            resource = r3.search_data_sources(organism="human")[0]
            try:
                table = resource.load()
            except r3.LoadError:
                resource.download(cache_mode="update")
                table = resource.load(force=True)
    """


class CompatibilityError(Recount3Error):
    """Raised when resources are incompatible for combined operations.

    Examples:
        Stack gene counts and junction counts separately when a bundle holds
        both::

            import recount3 as r3

            try:
                counts = bundle.stack_count_matrices()
            except r3.CompatibilityError:
                genes = bundle.filter(genomic_unit="gene")
                counts = genes.stack_count_matrices()
    """


class RangesError(Recount3Error, ValueError):
    """Raised when genomic ranges cannot be derived for a count matrix.

    Also a :exc:`ValueError`, because deriving ranges has always reported
    failure that way; catching either base still works.

    Examples:
        Fall back to an experiment without ranges::

            import recount3 as r3

            options = {"genomic_unit": "gene"}
            try:
                experiment = bundle.to_ranged_summarized_experiment(**options)
            except r3.RangesError:
                experiment = bundle.to_summarized_experiment(**options)
    """


class MissingRangesError(RangesError):
    """Raised when no usable source of genomic ranges is selected.

    Include a matching GTF annotation for genes or exons. For junctions,
    enable RR coordinates and supply exactly one matching RR file.

    Examples:
        Explain how to supply an annotation::

            import recount3 as r3

            options = {"genomic_unit": "gene"}
            try:
                rse = bundle.to_ranged_summarized_experiment(**options)
            except r3.MissingRangesError:
                print("Add the matching gene annotation to the bundle")
    """


class RangesRetrievalError(RangesError):
    """Raised when an annotation or junction sidecar cannot be retrieved.

    The underlying download or filesystem exception is chained as the cause.

    Examples:
        Inspect why the annotation could not be fetched::

            import recount3 as r3

            options = {"genomic_unit": "gene"}
            try:
                rse = bundle.to_ranged_summarized_experiment(**options)
            except r3.RangesRetrievalError as exc:
                print(f"{exc} (caused by {exc.__cause__!r})")
    """


class RangesParseError(RangesError):
    """Raised when an annotation or junction sidecar cannot be parsed.

    Examples:
        Report a corrupt annotation file::

            import recount3 as r3

            options = {"genomic_unit": "gene"}
            try:
                rse = bundle.to_ranged_summarized_experiment(**options)
            except r3.RangesParseError as exc:
                print(f"Check the annotation file: {exc}")
    """


class RangesCoverageError(RangesError):
    """Raised when ranges cannot be matched to the counted features.

    Check the annotation extension and feature identifiers. For junctions,
    check the RR columns, row count, and coordinate uniqueness.

    Examples:
        Keep the counts when some features lack ranges::

            import recount3 as r3

            options = {"genomic_unit": "gene"}
            try:
                rse = bundle.to_ranged_summarized_experiment(**options)
            except r3.RangesCoverageError as exc:
                print(f"Annotation does not cover the counts: {exc}")
                se = bundle.to_summarized_experiment(**options)
    """
