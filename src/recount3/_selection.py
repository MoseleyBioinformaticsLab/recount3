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
"""Selection and grouping of the resources in a bundle.

These helpers work on plain sequences of
:class:`~recount3.resource.R3Resource` objects, so every other bundle module
can use them without depending on
:class:`~recount3.bundle.R3ResourceBundle`. They match description fields,
group resources by project and collection, and pick the count and annotation
files that belong to one genomic unit.

Only :func:`_select_gtf_resource_for_unit` and
:func:`_peek_gtf_feature_counts` read files.
"""

from __future__ import annotations

import collections
from collections.abc import Callable, Iterable
import gzip
import io
import logging
from typing import NamedTuple
import zlib

from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from recount3 import types as r3_types


def _normalize_genomic_unit(genomic_unit: str) -> str:
    """Return a normalized genomic unit string and validate it.

    Args:
      genomic_unit: Requested feature level.

    Returns:
      Lowercase genomic unit string.

    Raises:
      ValueError: If the genomic unit is not one of ``"gene"``,
        ``"exon"``, or ``"junction"``.

    Examples:
        >>> _normalize_genomic_unit(" Gene ")
        'gene'
        >>> _normalize_genomic_unit("transcript")  # doctest: +ELLIPSIS
        Traceback (most recent call last):
            ...
        ValueError: Invalid genomic_unit 'transcript'; expected one of ...
    """
    unit = str(genomic_unit).strip().lower()
    valid = {"gene", "exon", "junction"}
    if unit not in valid:
        raise ValueError(
            f"Invalid genomic_unit {genomic_unit!r}; expected one of "
            f"{sorted(valid)!r}."
        )
    return unit


def _filter_resources(
    resources: Iterable[r3_resource.R3Resource],
    *,
    predicate: Callable[[r3_resource.R3Resource], bool] | None = None,
    invert: bool = False,
    **fields: r3_types.FieldSpec | None,
) -> list[r3_resource.R3Resource]:
    """Return the resources whose description matches every field filter.

    Args:
        resources: Resources to match, in the order to keep.
        predicate: Optional callback that receives each resource and returns
            :data:`True` if it should be kept. If it raises an
            :exc:`Exception`, the resource counts as not matching.
        invert: If :data:`True`, keep the resources that do not match.
        **fields: Description attribute names with the value, values, or
            callable to match (see :func:`recount3.search.match_spec`).
            :data:`None` leaves an attribute unfiltered.

    Returns:
        The selected resource objects, not copies.

    Note:
        ``O(R * K)`` for ``R`` resources and ``K`` filters. Each iterable is
        read once.

    Examples:
        >>> import recount3 as r3
        >>> resources = r3.search_annotations(
        ...     organism="human",
        ...     genomic_unit=("gene", "exon"),
        ...     annotation_extension="G026",
        ... )
        >>> [res.description.genomic_unit for res in resources]
        ['gene', 'exon']
        >>> genes = _filter_resources(resources, genomic_unit="gene")
        >>> [res.description.genomic_unit for res in genes]
        ['gene']
    """
    specs = {
        name: spec if callable(spec) else search._normalize_to_tuple(spec)
        for name, spec in fields.items()
        if spec is not None
    }
    selected = []
    for res in resources:
        match = all(
            search.match_spec(
                getattr(res.description, name, None),
                spec,  # type: ignore[arg-type]
            )
            for name, spec in specs.items()
        )
        if predicate is not None:
            try:
                match = bool(predicate(res)) and match
            except Exception:
                match = False
        if match != invert:
            selected.append(res)
    return selected


def _counts_for_unit(
    resources: Iterable[r3_resource.R3Resource],
    genomic_unit: str,
    *,
    annotation_extension: str | None = None,
) -> list[r3_resource.R3Resource]:
    """Return the count matrices of one genomic unit.

    Args:
        resources: Resources to select from.
        genomic_unit: ``"gene"``, ``"exon"``, or ``"junction"``.
        annotation_extension: Annotation code the gene or exon counts must
            have, or :data:`None` for any. Ignored for junctions.

    Returns:
        Gene or exon count tables, or junction ``MM`` matrices without their
        sidecars, in the order given.

    Examples:
        >>> import recount3 as r3
        >>> resources = r3.search_count_files_junctions(
        ...     organism="human",
        ...     data_source="sra",
        ...     project="SRP009615",
        ...     junction_extension=("MM", "RR"),
        ... )
        >>> counts = _counts_for_unit(resources, "junction")
        >>> [res.description.junction_extension for res in counts]
        ['MM']
    """
    if genomic_unit == "junction":
        return _filter_resources(
            resources,
            resource_type="count_files_junctions",
            junction_extension="MM",
        )
    return _filter_resources(
        resources,
        resource_type="count_files_gene_or_exon",
        genomic_unit=genomic_unit,
        annotation_extension=annotation_extension or None,
    )


def _description_value(res: r3_resource.R3Resource, key: str) -> str | None:
    """Read a string-valued resource description field.

    Args:
        res: Resource whose description supplies the field.
        key: Description attribute name.

    Returns:
        The field value if it is a string, otherwise ``None``.

    Examples:
        >>> res = search.search_annotations(
        ...     organism="human",
        ...     genomic_unit="gene",
        ...     annotation_extension="G026",
        ... )[0]
        >>> _description_value(res, "annotation_extension")
        'G026'
        >>> _description_value(res, "project") is None
        True
    """
    value = getattr(res.description, key, None)
    return value if isinstance(value, str) else None


def _project_key(
    res: r3_resource.R3Resource,
) -> tuple[str | None, str | None, str | None]:
    """Identify the organism, source, and project associated with a resource.

    Args:
        res: Resource to identify.

    Returns:
        An ``(organism, data_source, project)`` tuple. Missing or nonstring
        fields are represented by ``None``.

    Examples:
        >>> res = search.search_count_files_gene_or_exon(
        ...     organism="human",
        ...     data_source="sra",
        ...     genomic_unit="gene",
        ...     project="SRP009615",
        ... )[0]
        >>> _project_key(res)
        ('human', 'sra', 'SRP009615')
    """
    return tuple(
        _description_value(res, key)
        for key in ("organism", "data_source", "project")
    )


class _ProjectScope(NamedTuple):
    """Project identity and its mirror-specific collection, when selected.

    Attributes:
        organism: Organism name, or None if the resource has none.
        source: Data source name, or None if the resource has none.
        project: Project identifier, or None for resources shared by projects.
        collection: Collection name, or None outside collections.
        mirror: Base URL of the collection's mirror, or None outside
            collections.

    Examples:
        >>> scope = _ProjectScope("human", "sra", "SRP009615", None, None)
        >>> scope.project
        'SRP009615'
        >>> scope[:3]
        ('human', 'sra', 'SRP009615')
    """

    organism: str | None
    source: str | None
    project: str | None
    collection: str | None
    mirror: str | None


def _project_scope(res: r3_resource.R3Resource) -> _ProjectScope:
    """Identify a project within its optional collection.

    Args:
        res: Resource to identify.

    Returns:
        The project identity. A collection resource also carries the
        collection's name and mirror, so equal names on two mirrors stay apart.

    Raises:
        recount3.errors.ConfigurationError: If a collection resource has no
            configuration and the environment settings are invalid.

    Examples:
        >>> res = search.search_count_files_junctions(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )[0]
        >>> tuple(_project_scope(res))
        ('human', 'sra', 'SRP009615', None, None)
    """
    collection = _description_value(res, "collection")
    mirror = (
        (res.config or r3_config.default_config()).base_url
        if collection is not None
        else None
    )
    return _ProjectScope(*_project_key(res), collection, mirror)


def _group_by_project(
    resources: Iterable[r3_resource.R3Resource],
) -> dict[_ProjectScope, list[r3_resource.R3Resource]]:
    """Group resources by :func:`_project_scope` in a single pass.

    Builders handle a bundle one project at a time. Collecting each project's
    resources with a scan of the whole bundle per project would cost
    ``O(P * R)`` for ``P`` projects and ``R`` resources, which is quadratic
    because every project brings its own resources; one pass costs ``O(R)``.

    Args:
        resources: Resources in bundle order.

    Returns:
        A mapping from project scope to resources, in order of first
        appearance. A collection scope includes its mirror. Each resource
        list keeps bundle order.

    Examples:
        >>> found = search.search_project_all(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> for scope, resources in _group_by_project(found).items():
        ...     print(scope.project, len(resources))
        None 2
        SRP009615 8
    """
    groups: dict[_ProjectScope, list[r3_resource.R3Resource]] = {}
    for res in resources:
        groups.setdefault(_project_scope(res), []).append(res)
    return groups


def _collection_tables(
    resources: Iterable[r3_resource.R3Resource], collection: str
) -> dict[str | None, r3_resource.R3Resource]:
    """Index the tables for a collection and require its membership table.

    Args:
        resources: Resources of one collection scope. Resources of other types
            are ignored.
        collection: Collection name for the error message.

    Returns:
        A mapping from table name, ``"recount_project"`` and optionally
        ``"custom"``, to resource.

    Raises:
        ValueError: If the membership table is absent.

    Examples:
        >>> _collection_tables([], "ccle")  # doctest: +ELLIPSIS
        Traceback (most recent call last):
            ...
        ValueError: Collection 'ccle' requires its membership resource. ...
    """
    tables = {
        _description_value(res, "table_name"): res
        for res in resources
        if res.description.resource_type == "collection_metadata"
    }
    if "recount_project" not in tables:
        raise ValueError(
            f"Collection {collection!r} requires its membership resource. "
            "Rediscover it or include its recount_project table in the bundle."
        )
    return tables


def _count_compat_keys(res: r3_resource.R3Resource) -> tuple[str, str]:
    """Return the (family, feature_key) pair for a count-file resource.

    The returned values are used to check compatibility before stacking
    count matrices across resources. There are two families:

    * ``"gene_or_exon"`` for gene- or exon-level matrices.
    * ``"junctions"`` for junction-level matrices.

    Args:
      res: A resource expected to represent a count matrix.

    Returns:
      A tuple ``(family, feature_key)`` where ``family`` groups resource
      types at a coarse level and ``feature_key`` captures the specific
      feature space (such as genomic unit or junction subtype).

    Raises:
      ValueError: If ``res`` is not a recognized count-file type.

    Examples:
        >>> found = search.search_project_all(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> kinds = ("count_files_gene_or_exon", "count_files_junctions")
        >>> for res in _filter_resources(found, resource_type=kinds):
        ...     print(_count_compat_keys(res))
        ('gene_or_exon', 'gene_or_exon:exon')
        ('gene_or_exon', 'gene_or_exon:gene')
        ('junctions', 'junctions:ALL:MM')
    """
    rtype = getattr(res.description, "resource_type", None)
    match rtype:
        case "count_files_gene_or_exon":
            unit = getattr(res.description, "genomic_unit", None) or ""
            family = "gene_or_exon"
            feature_key = f"{family}:{unit}"
            return family, feature_key
        case "count_files_junctions":
            junction_type = (
                getattr(res.description, "junction_type", None) or ""
            )
            junction_extension = (
                getattr(res.description, "junction_extension", None) or ""
            )
            family = "junctions"
            feature_key = f"{family}:{junction_type}:{junction_extension}"
            return family, feature_key
        case _:
            raise ValueError(
                "Resource is not a recognized count-file type for stacking: "
                f"{rtype!r}"
            )


def _peek_gtf_feature_counts(
    res: r3_resource.R3Resource,
    *,
    max_lines: int = 50000,
    autoload: bool = True,
) -> collections.Counter[str]:
    """Scan the GTF and count feature types without loading it fully.

    Args:
      res: The annotation resource to inspect.
      max_lines: Stop after this many feature rows.
      autoload: If :data:`True`, download the annotation when it is not
        already cached. If :data:`False`, an uncached annotation raises
        :exc:`FileNotFoundError` instead of being fetched.

    Returns:
      A :class:`collections.Counter` mapping GTF feature type to the number
      of rows seen for it within the scanned prefix of the file.

    Raises:
      FileNotFoundError: If the annotation is not cached and ``autoload`` is
        :data:`False`.
      ValueError: If the annotation is not cached and the configuration disables
        caching.
      recount3.errors.DownloadError: If the download fails.
      OSError: If the file cannot be opened or is not valid gzip data.
      EOFError: If the compressed data is truncated.
      zlib.error: If the compressed data is damaged.
      UnicodeDecodeError: If the text is not UTF-8.

    Examples:
        ::

            res = r3.search_annotations(
                organism="human",
                genomic_unit="gene",
                annotation_extension="G026",
            )[0]
            counts = _peek_gtf_feature_counts(res, max_lines=1000)
            counts["gene"]  # 1000
    """
    path = res.ensure_cached(download=autoload)

    opener = gzip.open if str(path).endswith(".gz") else open
    counts: collections.Counter[str] = collections.Counter()
    seen = 0
    with opener(path, "rb") as handle:  # type: ignore[arg-type]
        for line in io.TextIOWrapper(handle, encoding="utf-8"):
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 2:
                counts[parts[2]] += 1
                seen += 1
            if seen >= max_lines:
                break
    return counts


def _select_gtf_resource_for_unit(
    resources: Iterable[r3_resource.R3Resource],
    *,
    genomic_unit: str,
    annotation_extension: str | None,
    autoload: bool = True,
) -> r3_resource.R3Resource | None:
    """Pick the most appropriate annotation resource for gene/exon ranges.

    An unambiguous matching descriptor is selected without file I/O.
    Otherwise candidates are ranked by description and URL and confirmed by
    peeking at the file itself. Confirmation needs the annotation on disk,
    so with ``autoload`` enabled a candidate that is not cached yet is
    downloaded first; with ``autoload`` disabled, uncached candidates are
    skipped and the ranking alone decides. When a collection resource
    shares its URL with other candidates, consider that URL only once.

    Args:
      resources: Resources to search for annotations.
      genomic_unit: Either ``"gene"`` or ``"exon"``.
      annotation_extension: Restrict candidates to this annotation code
        when given.
      autoload: If :data:`True`, download candidate annotations as needed
        to inspect them. If :data:`False`, inspect only what is cached.

    Returns:
      The selected resource, or :data:`None` when there are no matching
      annotation resources at all.

    Raises:
      recount3.errors.CompatibilityError: If several annotations of the
        requested unit match.

    Examples:
        ::

            res = _select_gtf_resource_for_unit(
                bundle.resources,
                genomic_unit="gene",
                annotation_extension="G026",
            )
            res.description.genomic_unit  # "gene"
    """
    feature_kind = "gene" if genomic_unit == "gene" else "exon"

    annotations = _filter_resources(
        resources,
        resource_type="annotations",
        annotation_extension=annotation_extension or None,
    )

    shared_urls = {
        res.url
        for res in annotations
        if res.url and _description_value(res, "collection") is not None
    }
    seen: set[str | None] = set()
    candidates = []
    for res in annotations:
        if res.url in shared_urls:
            if res.url in seen:
                continue
            seen.add(res.url)
        candidates.append(res)
    exact = [
        res
        for res in candidates
        if _description_value(res, "genomic_unit") == genomic_unit
    ]
    if len(exact) == 1:
        return exact[0]
    if len(exact) > 1:
        raise errors.CompatibilityError(
            "Multiple matching annotations; select one annotation resource."
        )
    if not candidates:
        return None

    def score(res: r3_resource.R3Resource) -> int:
        """Rank a candidate by how well its description and URL match the unit.

        Args:
            res: Candidate annotation resource.

        Returns:
            A nonnegative score; a better match scores higher.
        """
        desc = res.description
        path = (desc.url_path() if hasattr(desc, "url_path") else "") or ""
        url = res.url or ""
        text = f"{path} {url}".lower()

        points = 0
        candidate_unit = getattr(desc, "genomic_unit", None)
        if (
            isinstance(candidate_unit, str)
            and candidate_unit.lower() == genomic_unit
        ):
            points += 200

        if genomic_unit == "gene" and ("gene" in text or "genes" in text):
            points += 120
        if genomic_unit == "exon" and ("exon" in text or "exons" in text):
            points += 120

        if ".gtf" in text:
            points += 20
        return points

    candidates = sorted(candidates, key=score, reverse=True)

    for res in candidates:
        try:
            feats = _peek_gtf_feature_counts(
                res, max_lines=50000, autoload=autoload
            )
        except FileNotFoundError:
            logging.debug(
                "Not inspecting annotation %s: it is not cached and "
                "autoload is disabled.",
                res.url,
            )
            continue
        except (
            errors.DownloadError,
            errors.LoadError,
            OSError,
            EOFError,
            UnicodeError,
            zlib.error,
        ) as exc:
            logging.warning(
                "Skipping annotation candidate %s: could not inspect its "
                "GTF features (%r).",
                res.url,
                exc,
            )
            continue

        if feats.get(feature_kind, 0) > 0:
            logging.info(
                "Selected annotation resource for %s: %s (peek features=%s)",
                genomic_unit,
                res.description.url_path(),
                dict(feats.most_common(5)),
            )
            return res

    return candidates[0]
