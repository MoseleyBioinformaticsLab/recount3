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
"""Discovery and search helpers for the recount3 data repository.

This module provides two tiers of functions:

Tier 1: Type-specific search wrappers
  These functions accept field values and return a list of
  :class:`~recount3.resource.R3Resource` objects:

  * :func:`search_annotations`: annotation GTF files
  * :func:`search_count_files_gene_or_exon`: gene/exon count matrices
  * :func:`search_count_files_junctions`: junction count files (MM/ID/RR)
  * :func:`search_metadata_files`: per-project metadata tables
  * :func:`search_bigwig_files`: per-sample BigWig coverage files
  * :func:`search_data_sources`: organism-level homes index
  * :func:`search_data_source_metadata`: data-source metadata listings
  * :func:`search_project_all`: convenience orchestrator that combines the
    project-level searches above, from annotations through BigWig files,
    for a given project

Tier 2: Discovery helpers
  These functions return structured results. Except for the ``annotation_*``
  lookups, they download and parse metadata.
  All are part of the public top-level surface (re-exported from
  :mod:`recount3`):

  * :func:`available_samples`: DataFrame of samples from data sources or a
    collection
  * :func:`available_projects`: DataFrame of projects with sample counts
  * :func:`project_homes`: DataFrame mapping projects to their data-source
    or collection homes
  * :func:`search_collections`: membership tables advertised by a mirror
  * :func:`search_collection`: resources for a collection or a member study
  * :func:`samples_for_project`: sample IDs for a specific project
  * :func:`create_sample_project_lists`: build per-data-source sample/project
    lists (backs the ``ids`` CLI command)
  * :func:`annotation_options`: mapping of annotation names to extension codes
  * :func:`annotation_ext`: resolve a name or code to a canonical extension
    string
  * :func:`annotation_label`: resolve an extension code to its name

StringOrIterable and the Cartesian product pattern
  The Tier 1 functions other than :func:`search_project_all` accept
  :data:`~recount3.types.StringOrIterable` for each search field: either a
  single string or an iterable of strings. When
  iterables are supplied, the function computes the Cartesian product across
  all parameters and returns one resource per unique combination. For example,
  passing ``project=["SRP009615", "SRP001558"]`` and ``genomic_unit=["gene",
  "exon"]`` produces four resources.

Annotation names and extension codes
  Gene/exon count resources are keyed by an annotation extension code
  (e.g. ``"G026"``). Human-readable annotation labels (e.g.
  ``"gencode_v26"``) are resolved to their codes via
  :func:`annotation_ext`. Use :func:`annotation_options` to list all
  available mappings for an organism.

Typical usage example::

    import recount3 as r3

    # Single project, gene-level counts:
    resources = r3.search_count_files_gene_or_exon(
        organism="human",
        data_source="sra",
        genomic_unit="gene",
        project="SRP009615",
    )

    # All resource types for a project in one call:
    all_res = r3.search_project_all(
        organism="human",
        data_source="sra",
        project="SRP009615",
    )
"""

from __future__ import annotations

from collections.abc import Iterable
import dataclasses
import itertools
import pathlib
import posixpath
from typing import cast, Final
import urllib.parse
import urllib.request

import pandas as pd

from recount3 import _descriptions
from recount3 import _metadata
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import types as r3_types

_DEFAULT_GENOMIC_UNITS = ("gene", "exon")
_DEFAULT_JUNCTION_TYPE = "ALL"
_DEFAULT_JUNCTION_EXTENSION = "MM"
_DEFAULT_PROJECT_JUNCTIONS = (_DEFAULT_JUNCTION_EXTENSION,)
_DEFAULT_COLLECTION_JUNCTIONS: tuple[str, ...] = ()
_DEFAULT_ANNOTATIONS = "default"
_DEFAULT_INCLUDE_METADATA = True
_DEFAULT_INCLUDE_BIGWIG = False

# Annotation file codes from https://rna.recount.bio/docs/raw-files.html (§6.2).
_ANNOTATION_NAME_TO_EXT: Final = {
    "human": {
        "gencode_v26": "G026",
        "gencode_v29": "G029",
        "fantom6_cat": "F006",
        "refseq": "R109",
        "ercc": "ERCC",
        "sirv": "SIRV",
    },
    "mouse": {"gencode_v23": "M023"},
}
_DEFAULT_ANNOTATION_EXT: Final = {
    "human": _ANNOTATION_NAME_TO_EXT["human"]["gencode_v26"],
    "mouse": _ANNOTATION_NAME_TO_EXT["mouse"]["gencode_v23"],
}
_ANNOTATION_EXT_TO_NAME: Final = {
    org: {ext: name for name, ext in mapping.items()}
    for org, mapping in _ANNOTATION_NAME_TO_EXT.items()
}


def _normalize_to_tuple(value: r3_types.StringOrIterable) -> tuple[str, ...]:
    """Normalize a string or iterable of strings into a tuple of strings.

    Args:
        value: A single string or any iterable of strings.

    Returns:
        A tuple containing the input string, or a tuple built from the
        iterable's elements.

    Examples:
        >>> _normalize_to_tuple("gene")
        ('gene',)
        >>> _normalize_to_tuple(["gene", "exon"])
        ('gene', 'exon')
    """
    if isinstance(value, str):
        return (value,)
    return tuple(value)


def _build_param_grid(
    resource_type: str, **required_values: r3_types.StringOrIterable
) -> list[dict[str, str]]:
    """Build the Cartesian product of field values for resource construction.

    Each keyword argument may be a single string or an iterable of strings.
    The function produces one dictionary per combination, always including
    ``resource_type`` as a key.

    Args:
        resource_type: The resource-type key used by
            :class:`~recount3._descriptions.R3ResourceDescription` to select
            the concrete description class (e.g. ``"annotations"``).
        **required_values: One or more field-name/value pairs. Each value may
            be a single string or an iterable of strings; all combinations are
            enumerated.

    Returns:
        A list of dictionaries, each representing one fully-specified set of
        resource parameters including ``resource_type``. The last field varies
        fastest. Empty if any iterable is empty.

    Examples:
        >>> grid = _build_param_grid(
        ...     "annotations", organism="human", genomic_unit=["gene", "exon"]
        ... )
        >>> [fields["genomic_unit"] for fields in grid]
        ['gene', 'exon']
    """
    keys = list(required_values.keys())
    vals = [_normalize_to_tuple(required_values[k]) for k in keys]
    grid: list[dict[str, str]] = []
    for combo in itertools.product(*vals):
        params: dict[str, str] = {"resource_type": resource_type}
        params.update(dict(zip(keys, combo, strict=True)))
        grid.append(params)
    return grid


def _make_resources(
    param_dicts: Iterable[dict[str, str]],
    *,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Build :class:`~recount3.R3Resource` objects from parameter dicts.

    Optionally deduplicates the result.

    Args:
        param_dicts: An iterable of parameter dictionaries, each containing at
            minimum a ``resource_type`` key plus the fields required by the
            corresponding description class.
        strict: If ``True`` (default), any exception raised while constructing
            a description or resource propagates immediately. If ``False``,
            invalid combinations are silently skipped. Configuration errors
            propagate in either mode.
        deduplicate: If ``True`` (default), resources whose resolved URL has
            already appeared in the output are discarded. Resources with a
            ``None`` URL are always included regardless of this setting.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects in the order
        they were produced.

    Raises:
        recount3.errors.ConfigurationError: The configuration is invalid.
        KeyError: A required field is missing or empty and ``strict=True``.
        TypeError: A field name is unknown and ``strict=True``.
        ValueError: A field value or resource type is invalid and
            ``strict=True``.

    Examples:
        >>> valid = {"resource_type": "data_sources", "organism": "human"}
        >>> invalid = {"resource_type": "data_sources", "organism": "rat"}
        >>> found = _make_resources([valid, valid, invalid], strict=False)
        >>> [res.arcname for res in found]
        ['human/homes_index']
    """
    out: list[r3_resource.R3Resource] = []
    seen: set[str] = set()
    for params in param_dicts:
        try:
            desc = _descriptions.R3ResourceDescription(**params)
            res = r3_resource.R3Resource(desc, config=config)
        except errors.ConfigurationError:
            raise
        except (KeyError, TypeError, ValueError):
            if strict:
                raise
            continue
        if deduplicate:
            if res.url in seen:
                continue
            # Resources with url=None are never added to `seen`, so multiple
            # such resources all pass through even with deduplicate=True.
            if res.url is not None:
                seen.add(res.url)
        out.append(res)
    return out


def match_spec(value: object | None, spec: r3_types.FieldSpec) -> bool:
    """Return True if ``value`` satisfies the selection ``spec``.

    Args:
        value: The candidate value to test.
        spec: The selection specification. Accepted forms:

            * ``None``: matches everything.
            * A callable: called with ``value``; truthy return means match.
            * A string or iterable of strings: matches if ``value`` is among
              the normalised tuple of strings.

    Returns:
        ``True`` if ``value`` matches ``spec``, ``False`` otherwise.

    Examples:
        >>> from recount3 import search
        >>> search.match_spec("gene", None)
        True
        >>> search.match_spec("gene", ["gene", "exon"])
        True
        >>> search.match_spec("SRP009615", lambda x: x.startswith("ERP"))
        False
    """
    if spec is None:
        return True
    if callable(spec):
        return bool(spec(value))
    return value in _normalize_to_tuple(spec)


def search_annotations(
    *,
    organism: r3_types.StringOrIterable,
    genomic_unit: r3_types.StringOrIterable,
    annotation_extension: r3_types.StringOrIterable,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return :class:`~recount3.R3Resource` objects for annotation GTF files.

    Constructs the Cartesian product of all provided values and returns one
    :class:`~recount3.resource.R3Resource` per unique combination.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        genomic_unit: One or more genomic units (e.g. ``"gene"``, ``"exon"``).
        annotation_extension: One or more annotation extension strings
            (e.g. ``"G026"``).
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, genomic_unit, annotation_extension) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism or genomic unit is not supported and
            ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        >>> import recount3 as r3
        >>> found = r3.search_annotations(
        ...     organism="human",
        ...     genomic_unit=["gene", "exon"],
        ...     annotation_extension="G026",
        ... )
        >>> for res in found:
        ...     print(res.arcname)
        human/annotations/gene_sums/human.gene_sums.G026.gtf.gz
        human/annotations/exon_sums/human.exon_sums.G026.gtf.gz

        Look up the extension by annotation name::

            found = r3.search_annotations(
                organism="mouse",
                genomic_unit="gene",
                annotation_extension=r3.annotation_ext("mouse", "gencode_v23"),
            )
    """
    grid = _build_param_grid(
        "annotations",
        organism=organism,
        genomic_unit=genomic_unit,
        annotation_extension=annotation_extension,
    )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_count_files_gene_or_exon(
    *,
    organism: r3_types.StringOrIterable,
    data_source: r3_types.StringOrIterable,
    genomic_unit: r3_types.StringOrIterable,
    project: r3_types.StringOrIterable,
    annotation_extension: r3_types.StringOrIterable | None = None,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return gene/exon count :class:`~recount3.R3Resource` objects.

    Each resource points to a per-project gene or exon count matrix.
    Constructs the Cartesian product of all provided values and returns one
    :class:`~recount3.resource.R3Resource` per unique combination.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        data_source: One or more data-source identifiers
            (e.g. ``"sra"``, ``"gtex"``).
        genomic_unit: One or more genomic units (``"gene"`` or ``"exon"``).
        project: One or more project identifiers (e.g. ``"SRP009615"``).
        annotation_extension: One or more annotation extension strings.
            If omitted, each organism uses its primary annotation.
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, data_source, genomic_unit, project,
        annotation_extension) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism, data source, or genomic unit is not
            supported and ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        Single project, gene-level counts::

            resources = r3.search_count_files_gene_or_exon(
                organism="human",
                data_source="sra",
                genomic_unit="gene",
                project="SRP009615",
            )

        Multiple projects return one resource per project
        (Cartesian product)::

            resources = r3.search_count_files_gene_or_exon(
                organism="human",
                data_source="sra",
                genomic_unit="gene",
                project=["SRP009615", "SRP001558"],
            )
    """
    annotation_filter = (
        {}
        if annotation_extension is None
        else {"annotation_extension": annotation_extension}
    )
    grid = _build_param_grid(
        "count_files_gene_or_exon",
        organism=organism,
        data_source=data_source,
        genomic_unit=genomic_unit,
        project=project,
        **annotation_filter,
    )
    if annotation_extension is None:
        for fields in grid:
            # Unknown organisms are rejected by the resource descriptor
            # under the caller's strict policy.
            fields["annotation_extension"] = _DEFAULT_ANNOTATION_EXT.get(
                fields["organism"], "default"
            )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_count_files_junctions(
    *,
    organism: r3_types.StringOrIterable,
    data_source: r3_types.StringOrIterable,
    project: r3_types.StringOrIterable,
    junction_type: r3_types.StringOrIterable = _DEFAULT_JUNCTION_TYPE,
    junction_extension: r3_types.StringOrIterable = _DEFAULT_JUNCTION_EXTENSION,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return junction count :class:`~recount3.R3Resource` objects.

    Each resource points to a per-project junction count file.
    Constructs the Cartesian product of all provided values and returns one
    :class:`~recount3.resource.R3Resource` per unique combination. Junction
    files are distributed as a triplet of sidecar files sharing a common stem:
    a MatrixMarket matrix (``.MM.gz``), a sample-ID table (``.ID.gz``), and a
    row-ranges table (``.RR.gz``). The ``junction_extension`` selects which of
    these three files is the primary resource.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        data_source: One or more data-source identifiers
            (e.g. ``"sra"``, ``"gtex"``).
        project: One or more project identifiers (e.g. ``"SRP009615"``).
        junction_type: One or more junction-type tokens. Defaults to
            ``"ALL"``.
        junction_extension: One or more file-extension tokens selecting the
            junction sidecar file to retrieve. Accepted values are ``"MM"``
            (count matrix), ``"ID"`` (sample IDs), and ``"RR"`` (row ranges).
            Defaults to ``"MM"``.
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, data_source, project, junction_type,
        junction_extension) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism or data source is not supported and
            ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        Load a junction count matrix. The matching ID file is fetched to label
        its columns::

            matrix = r3.search_count_files_junctions(
                organism="human",
                data_source="sra",
                project="SRP009615",
            )[0]
            counts = matrix.load()

        Find all three files of the triplet::

            files = r3.search_count_files_junctions(
                organism="human",
                data_source="sra",
                project="SRP009615",
                junction_extension=("MM", "ID", "RR"),
            )
    """
    grid = _build_param_grid(
        "count_files_junctions",
        organism=organism,
        data_source=data_source,
        project=project,
        junction_type=junction_type,
        junction_extension=junction_extension,
    )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_metadata_files(
    *,
    organism: r3_types.StringOrIterable,
    data_source: r3_types.StringOrIterable,
    table_name: r3_types.StringOrIterable,
    project: r3_types.StringOrIterable,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return project metadata :class:`~recount3.R3Resource` objects.

    Each resource points to a per-project metadata table.
    Constructs the Cartesian product of all provided values and returns one
    :class:`~recount3.resource.R3Resource` per unique combination.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        data_source: One or more data-source identifiers
            (e.g. ``"sra"``, ``"gtex"``).
        table_name: One or more metadata table names: ``"recount_project"``,
            ``"recount_qc"``, ``"recount_seq_qc"``, ``"recount_pred"`` (SRA
            only), or the data source itself (e.g. ``"sra"``).
        project: One or more project identifiers (e.g. ``"SRP009615"``).
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, data_source, table_name, project) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism or data source is not supported and
            ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        Load the quality-control table of a project::

            qc = r3.search_metadata_files(
                organism="human",
                data_source="sra",
                table_name="recount_qc",
                project="SRP009615",
            )[0].load()
            mapped = qc["star.all_mapped_reads"]
    """
    grid = _build_param_grid(
        "metadata_files",
        organism=organism,
        data_source=data_source,
        table_name=table_name,
        project=project,
    )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_bigwig_files(
    *,
    organism: r3_types.StringOrIterable,
    data_source: r3_types.StringOrIterable,
    project: r3_types.StringOrIterable,
    sample: r3_types.StringOrIterable,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return BigWig coverage :class:`~recount3.R3Resource` objects.

    Each resource points to a per-sample BigWig coverage file.
    Constructs the Cartesian product of all provided values and returns one
    :class:`~recount3.resource.R3Resource` per unique combination.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        data_source: One or more data-source identifiers
            (e.g. ``"sra"``, ``"gtex"``).
        project: One or more project identifiers (e.g. ``"SRP009615"``).
        sample: One or more sample identifiers from the ``external_id``
            metadata column (e.g. the run accession ``"SRR387777"``). See
            :func:`samples_for_project`.
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, data_source, project, sample) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism or data source is not supported and
            ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        Read coverage for one sample::

            res = r3.search_bigwig_files(
                organism="human",
                data_source="sra",
                project="SRP009615",
                sample="SRR387777",
            )[0]
            reader = res.load()
            mean = reader.stats("chr1", 0, 1_000_000, exact=True)[0]
            reader.close()
    """
    grid = _build_param_grid(
        "bigwig_files",
        organism=organism,
        data_source=data_source,
        project=project,
        sample=sample,
    )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_data_sources(
    *,
    organism: r3_types.StringOrIterable,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return data-source index :class:`~recount3.R3Resource` objects.

    Each resource resolves to the ``homes_index`` file for one organism,
    which lists the data sources and any collections for that organism.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique organism.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism is not supported and ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        ::

            index = r3.search_data_sources(organism="human")[0]
            index.load()  # ['data_sources/sra', 'data_sources/gtex', ...]
    """
    grid = _build_param_grid("data_sources", organism=organism)
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def search_data_source_metadata(
    *,
    organism: r3_types.StringOrIterable,
    data_source: r3_types.StringOrIterable,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return data-source metadata :class:`~recount3.R3Resource` objects.

    Each resource resolves to the ``recount_project`` metadata file for one
    (organism, data_source) pair, which enumerates all projects within that
    data source.

    Args:
        organism: One or more organism names (e.g. ``"human"``, ``"mouse"``).
        data_source: One or more data-source identifiers
            (e.g. ``"sra"``, ``"gtex"``).
        strict: If ``True`` (default), re-raise any exception encountered while
            constructing a resource. If ``False``, silently skip invalid
            combinations.
        deduplicate: If ``True`` (default), discard resources whose resolved
            URL duplicates an earlier entry in the result list.
        config: Mirror and cache settings for discovery and loading.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        unique (organism, data_source) combination.

    Raises:
        KeyError: If a value is empty and ``strict`` is True.
        ValueError: If an organism or data source is not supported and
            ``strict`` is True.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.

    Examples:
        List the projects in a data source::

            table = r3.search_data_source_metadata(
                organism="human", data_source="sra"
            )[0].load()
            projects = table["project"].unique()
    """
    grid = _build_param_grid(
        "data_source_metadata",
        organism=organism,
        data_source=data_source,
    )
    return _make_resources(
        grid, strict=strict, deduplicate=deduplicate, config=config
    )


def _collection_table(
    organism: str,
    collection: str,
    table_name: str,
    config: r3_config.Config | None,
) -> r3_resource.R3Resource:
    """Construct a resource for a collection's membership or custom table.

    Args:
        organism: Canonical organism name.
        collection: Collection name.
        table_name: ``"recount_project"`` for membership or ``"custom"`` for
            curator-supplied metadata.
        config: Mirror and cache settings, or None for the defaults.

    Returns:
        The unloaded table resource.

    Raises:
        KeyError: If a value is empty.
        ValueError: If the organism, collection, or table name is invalid.
        recount3.errors.ConfigurationError: If ``config`` is None and the
            environment settings are invalid.

    Examples:
        >>> _collection_table("human", "ccle", "custom", None).arcname
        'human/collections/ccle/metadata/ccle.custom.gz'
    """
    return r3_resource.R3Resource(
        _descriptions.R3ResourceDescription(
            resource_type="collection_metadata",
            organism=organism,
            collection=collection,
            table_name=table_name,
        ),
        config=config,
    )


def search_collections(
    *,
    organism: str = "human",
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Return collection membership :class:`~recount3.R3Resource` objects.

    Each resource points to the ``recount_project`` table for one
    collection advertised in the organism's ``homes_index``. A local mirror
    without an index uses its collection directories. The Snaptron test
    mirror uses the collection catalog from the upstream R package.

    Args:
        organism: Organism to query (``"human"`` or ``"mouse"``).
        config: Optional :class:`~recount3.config.Config` for the mirror
            and cache.

    Returns:
        A list of :class:`~recount3.resource.R3Resource` objects, one per
        collection in index order. An index containing only data sources
        yields an empty list.

    Raises:
        ValueError: If the organism or a listed collection name is invalid, or
            the configuration disables caching.
        recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.
        recount3.errors.DownloadError: If the mirror's index cannot be
            retrieved.
        recount3.errors.LoadError: If the index is not valid text.

    Examples:
        List the collection names on the configured mirror::

            for res in r3.search_collections(organism="human"):
                print(res.description.collection)
    """
    org = _normalize_organism_name(organism)
    cfg = config or r3_config.default_config()
    base = urllib.parse.urlsplit(cfg.base_url.rstrip("/"))
    if (
        base.netloc == "snaptron.cs.jhu.edu"
        and base.path == "/data/temp/recount3"
    ):
        homes = (
            [
                "collections/ccle",
                "collections/geuvadis_smartseq",
                "collections/gtex_geuvadis",
            ]
            if org == "human"
            else []
        )
    else:
        index_resource = r3_resource.R3Resource(
            _descriptions.R3ResourceDescription(
                resource_type="data_sources", organism=org
            ),
            config=cfg,
        )
        root = (
            pathlib.Path(urllib.request.url2pathname(base.path)) / org
            if base.scheme == "file"
            else None
        )
        if root is not None and not (root / "homes_index").is_file():
            homes = [
                f"collections/{directory.name}"
                for directory in sorted((root / "collections").glob("*"))
                if directory.is_dir()
            ]
        else:
            homes = cast("list[str]", index_resource.load())
    return [
        _collection_table(org, name, "recount_project", cfg)
        for name in dict.fromkeys(
            _posix_basename(home)
            for home in map(str.strip, homes)
            if _posix_dirname(home) == "collections"
        )
    ]


def create_sample_project_lists(
    organism: str = "",
    *,
    config: r3_config.Config | None = None,
) -> tuple[list[str], list[str]]:
    """Return (samples, projects) discovered from metadata tables.

    This is a compatibility wrapper around :func:`available_samples` and
    :func:`available_projects`. It preserves the original ``ids`` CLI
    behavior (simple ID lists) but now benefits from the richer and more
    robust metadata parsing.

    Args:
      organism: Optional organism filter. Accepts "human" or "mouse"
        (case-insensitive). An empty string means "all supported
        organisms".
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A tuple ``(sample_ids, project_ids)``, where each element is a sorted list
      of unique identifier strings.

    Raises:
      ValueError: If the organism is not supported.
      recount3.errors.DiscoveryError: If no metadata table can be loaded for a
        requested organism.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.

    Examples:
        ::

            samples, projects = r3.create_sample_project_lists("human")
            "SRP009615" in projects  # True
    """
    # Collect per-organism sample and project tables.
    if organism:
        org = _normalize_organism_name(organism)
        samples = available_samples(organism=org, strict=False, config=config)
        projects = available_projects(organism=org, strict=False, config=config)
    else:
        sample_frames: list[pd.DataFrame] = []
        project_frames: list[pd.DataFrame] = []
        for org in sorted(_descriptions.VALID_ORGANISMS):
            sample_frames.append(
                available_samples(organism=org, strict=False, config=config)
            )
            project_frames.append(
                available_projects(organism=org, strict=False, config=config)
            )
        samples = (
            pd.concat(sample_frames, ignore_index=True)
            if sample_frames
            else pd.DataFrame()
        )
        projects = (
            pd.concat(project_frames, ignore_index=True)
            if project_frames
            else pd.DataFrame()
        )

    # Extract sample IDs, preferring "external_id" where available.
    sample_ids: list[str] = []
    if not samples.empty:
        for col in (
            "external_id",
            "sample",
            "sample_id",
            "run",
            "run_accession",
        ):
            if col in samples.columns:
                sample_ids = sorted(
                    {str(x) for x in samples[col].dropna().astype(str)}
                )
                break

    # Extract project IDs from the project-level table.
    project_ids: list[str] = []
    if not projects.empty and "project" in projects.columns:
        project_ids = sorted(
            {str(x) for x in projects["project"].dropna().astype(str)}
        )

    return sample_ids, project_ids


def _normalize_organism_name(organism: str) -> str:
    """Return a canonical lowercase organism name.

    Args:
      organism: Organism name, typically "human" or "mouse".

    Returns:
      Canonical lowercase organism name ("human" or "mouse").

    Raises:
      ValueError: If the organism is not supported.

    Examples:
        >>> _normalize_organism_name(" Human ")
        'human'
        >>> try:
        ...     _normalize_organism_name("rat")
        ... except ValueError as exc:
        ...     print(str(exc).split(";")[0])
        Unsupported organism 'rat'
    """
    org = organism.strip().lower()
    if org not in _descriptions.VALID_ORGANISMS:
        expected = sorted(_descriptions.VALID_ORGANISMS)
        msg = (
            f"Unsupported organism {organism!r}; expected one of "
            f"{expected!r}."
        )
        raise ValueError(msg)
    return org


def _strip_metadata_column_prefix(frame: pd.DataFrame) -> pd.DataFrame:
    """Strip recount3-style prefixes from metadata column names.

    Per-data-source metadata tables usually prefix columns with a
    source-specific string such as "sra." or "gtex.". This helper removes
    everything up to the last dot.

    Args:
      frame: Input DataFrame.

    Returns:
      A copy of ``frame`` with cleaned column names.

    Examples:
        >>> table = pd.DataFrame(columns=["sra.project", "external_id"])
        >>> list(_strip_metadata_column_prefix(table).columns)
        ['project', 'external_id']
    """
    out = frame.copy()
    out.columns = [str(c).rsplit(".", 1)[-1] for c in out.columns]
    return out


def _posix_basename(path: str) -> str:
    """Return the basename of a POSIX-style path without trailing slash.

    Args:
      path: POSIX-like path string.

    Returns:
      Basename component of the path. If ``path`` is empty, returns an
      empty string.

    Examples:
        >>> _posix_basename("data_sources/sra/")
        'sra'
    """
    if not path:
        return ""
    return posixpath.basename(path.rstrip("/"))


def _posix_dirname(path: str) -> str:
    """Return the dirname of a POSIX-style path without trailing slash.

    Args:
      path: POSIX-like path string.

    Returns:
      Directory component of the path, or an empty string for top-level
      paths or empty input.

    Examples:
        >>> _posix_dirname("data_sources/sra/")
        'data_sources'
        >>> _posix_dirname("sra")
        ''
    """
    if not path:
        return ""
    return posixpath.dirname(path.rstrip("/"))


def available_samples(
    *,
    organism: str = "human",
    data_sources: r3_types.StringOrIterable | None = None,
    collection: str | None = None,
    strict: bool = True,
    config: r3_config.Config | None = None,
) -> pd.DataFrame:
    """Return a sample overview similar to recount3::available_samples().

    Read source or collection membership tables and normalize their columns.
    If some sources fail to load, return the usable tables. Configuration
    and registry errors propagate immediately.

    Args:
      organism: Organism to query ("human" or "mouse").
      data_sources: Optional subset of data sources to include (for example,
        "sra", "gtex", "tcga"). By default all known data sources are used.
      collection: Read a named collection's membership on the configured
        mirror. Mutually exclusive with ``data_sources``.
      strict: If True, raise a ValueError when no metadata can be found.
        If False, return an empty DataFrame instead.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A DataFrame with at least the following columns when available:

      * ``external_id``: Sample identifier in the original source.
      * ``project``: Project or study identifier.
      * ``organism``: Canonical organism label ("human" or "mouse").
      * ``file_source``: Origin of the raw data (basename only).
      * ``date_processed``: Processing date in YYYY-MM-DD format.
      * ``project_home``: recount3 project home path.
      * ``project_type``: High-level project type (for example,
        "data_sources" or "collections").

      Additional columns present in the raw metadata are preserved.

    Raises:
      ValueError: If inputs are invalid, no metadata resources are found and
        ``strict`` is True, the ``project`` and ``study`` columns disagree, a
        collection membership table is invalid, or the configuration disables
        caching.
      recount3.errors.DiscoveryError: If no table is usable and at least
        one failed to load, even when ``strict=False``. This is also a
        :exc:`RuntimeError`. Inspect ``failures`` for each URL and cause.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.CacheError: If the shared cache registry fails.

    Examples:
        Count the samples of one project::

            samples = r3.available_samples(
                organism="human", data_sources="sra"
            )
            selected = samples[samples["project"] == "SRP009615"]
            print(len(selected))

        Report why discovery failed::

            try:
                samples = r3.available_samples(organism="mouse")
            except r3.DiscoveryError as exc:
                for url, cause in exc.failures:
                    print(url, repr(cause))
    """
    org = _normalize_organism_name(organism)

    if collection is not None:
        if data_sources is not None:
            raise ValueError("Specify either data_sources or collection.")
        resources = [
            _collection_table(org, collection, "recount_project", config)
        ]
    else:
        selected_sources = (
            sorted(_descriptions.VALID_DATA_SOURCES)
            if data_sources is None
            else list(_normalize_to_tuple(data_sources))
        )
        invalid = [
            source
            for source in selected_sources
            if source not in _descriptions.VALID_DATA_SOURCES
        ]
        if invalid:
            msg = (
                "Unsupported data_sources "
                f"{invalid!r}; expected a subset of "
                f"{sorted(_descriptions.VALID_DATA_SOURCES)!r}."
            )
            raise ValueError(msg)

        if not selected_sources:
            if strict:
                raise ValueError("No data_sources specified.")
            return pd.DataFrame()
        resources = search_data_source_metadata(
            organism=org,
            data_source=tuple(selected_sources),
            strict=strict,
            deduplicate=True,
            config=config,
        )

        if not resources:
            if strict:
                msg = (
                    "No data-source metadata resources found for organism "
                    f"{org!r} and data_sources {tuple(selected_sources)!r}."
                )
                raise ValueError(msg)
            return pd.DataFrame()

    frames: list[pd.DataFrame] = []
    load_errors: list[tuple[str | None, Exception]] = []

    for res in resources:
        try:
            obj = res.load()
        except (errors.DownloadError, errors.LoadError, OSError) as exc:
            load_errors.append((res.url, exc))
            continue

        if collection is not None:
            frames.append(_normalize_collection_members(obj, url=res.url))
        elif isinstance(obj, pd.DataFrame):
            frames.append(_strip_metadata_column_prefix(obj))

    if not frames:
        if load_errors:
            first_url, first_exc = load_errors[0]
            origin = "collection" if collection is not None else "data-source"
            msg = (
                f"Failed to load any {origin} metadata table. "
                f"First error: {first_exc!r} (while loading {first_url!r})."
            )
            raise errors.DiscoveryError(
                msg, failures=tuple(load_errors)
            ) from first_exc
        if strict:
            raise ValueError(
                "Metadata resources were located but produced no usable "
                "tables."
            )
        return pd.DataFrame()

    samples = pd.concat(frames, axis=0, ignore_index=True)

    samples.columns = [str(c) for c in samples.columns]

    if "organism" in samples.columns:
        samples["organism"] = (
            samples["organism"]
            .map(str)
            .replace({"Homo sapiens": "human", "Mus musculus": "mouse"})
        )
    else:
        samples["organism"] = org

    if "project" not in samples.columns and "study" in samples.columns:
        samples = samples.rename(columns={"study": "project"})
    elif "project" in samples.columns and "study" in samples.columns:
        if not samples["project"].equals(samples["study"]):
            msg = (
                "Metadata columns 'project' and 'study' are not identical; "
                "this violates recount3 expectations."
            )
            raise ValueError(msg)
        samples = samples.drop(columns=["study"])

    if "file_source" in samples.columns:
        samples["file_source"] = (
            samples["file_source"].map(str).map(_posix_basename)
        )

    if (
        "project_home" not in samples.columns
        and "metadata_source" in samples.columns
    ):
        samples["project_home"] = samples["metadata_source"]
        samples = samples.drop(columns=["metadata_source"])

    if collection is not None:
        samples["project_home"] = f"collections/{collection}"

    if "project_home" in samples.columns:
        samples["project_type"] = (
            samples["project_home"].map(str).map(_posix_dirname)
        )

    for col in ("rail_id",):
        if col in samples.columns:
            samples = samples.drop(columns=[col])

    preferred = [
        "external_id",
        "project",
        "organism",
        "file_source",
        "date_processed",
        "project_home",
        "project_type",
    ]
    present = [c for c in preferred if c in samples.columns]
    remaining = [c for c in samples.columns if c not in present]

    return samples.loc[:, present + remaining]


def available_projects(
    *,
    organism: str = "human",
    data_sources: r3_types.StringOrIterable | None = None,
    collection: str | None = None,
    strict: bool = True,
    config: r3_config.Config | None = None,
) -> pd.DataFrame:
    """Return a project overview like recount3::available_projects().

    This aggregates the sample-level metadata from :func:`available_samples`
    and summarizes it at the project level.

    Args:
      organism: Organism to query ("human" or "mouse").
      data_sources: Optional subset of data sources to include.
      collection: Optional collection name, passed to :func:`available_samples`.
      strict: Passed through to :func:`available_samples`. If False and no
        metadata is found, return an empty table with the columns below.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A DataFrame with one row per project and home, and at least:

      * ``project``: Project or study identifier.
      * ``organism``: Canonical organism label.
      * ``file_source``: Origin of the raw data (basename only).
      * ``project_home``: recount3 project home path.
      * ``project_type``: High-level project type (for example,
        "data_sources" or "collections").
      * ``n_samples``: Number of samples in the project.

      Additional columns keep their first non-missing value in each project.

    Raises:
      ValueError: If inputs are invalid, no metadata resources are found and
        ``strict`` is True, or a metadata table is inconsistent.
      recount3.errors.DiscoveryError: If no metadata table can be loaded.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.CacheError: If the shared cache registry fails.

    Examples:
        Find the largest SRA projects::

            projects = r3.available_projects(
                organism="human", data_sources="sra"
            )
            largest = projects.sort_values("n_samples", ascending=False)
            print(largest[["project", "n_samples"]].head())
    """
    samples = available_samples(
        organism=organism,
        data_sources=data_sources,
        collection=collection,
        strict=strict,
        config=config,
    )

    if samples.empty:
        columns = [
            "project",
            "organism",
            "file_source",
            "project_home",
            "project_type",
            "n_samples",
        ]
        return pd.DataFrame(columns=columns)

    project_rows = samples.copy()

    for col in ("external_id", "date_processed"):
        if col in project_rows.columns:
            project_rows = project_rows.drop(columns=[col])

    if "project_type" in project_rows.columns:
        project_rows = project_rows.drop(columns=["project_type"])

    fields = ["project", "organism", "project_home"]
    if collection is not None:
        fields.append("file_source")
    key_cols = [col for col in fields if col in project_rows.columns]

    if key_cols:
        grouped = project_rows.groupby(
            key_cols, as_index=False, dropna=False, sort=collection is None
        )
        projects = grouped.first().reset_index(drop=True)
        projects["n_samples"] = grouped.size()["size"].astype("Int64")
    else:
        projects = project_rows.drop_duplicates().reset_index(drop=True)
        projects["n_samples"] = pd.Series(dtype="Int64")

    if "project_home" in projects.columns:
        projects["project_type"] = (
            projects["project_home"].map(str).map(_posix_dirname)
        )

    preferred = [
        "project",
        "organism",
        "file_source",
        "project_home",
        "project_type",
        "n_samples",
    ]
    present = [c for c in preferred if c in projects.columns]
    remaining = [c for c in projects.columns if c not in present]

    return projects.loc[:, present + remaining]


def project_homes(
    *,
    organism: str = "human",
    data_sources: r3_types.StringOrIterable | None = None,
    collection: str | None = None,
    strict: bool = True,
    config: r3_config.Config | None = None,
) -> pd.DataFrame:
    """Return a project home summary similar to recount3::project_homes().

    This is a thin layer on top of :func:`available_projects` that
    collapses projects down to unique ``project_home`` paths.

    Args:
      organism: Organism to query ("human" or "mouse").
      data_sources: Optional subset of data sources to include.
      collection: Collection name, passed to :func:`available_projects`.
      strict: Passed through to :func:`available_projects`.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A DataFrame with one row per organism, project home, and file source
      and the following columns:

      * ``project_home``: recount3 project home path.
      * ``project_type``: High-level project type (for example,
        "data_sources" or "collections").
      * ``organism``: Canonical organism label.
      * ``file_source``: Data source label when available.
      * ``n_projects``: Number of projects using this home.

    Raises:
      ValueError: If inputs are invalid, no metadata resources are found and
        ``strict`` is True, or a metadata table is inconsistent.
      recount3.errors.DiscoveryError: If no metadata table can be loaded.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.CacheError: If the shared cache registry fails.

    Examples:
        ::

            homes = r3.project_homes(organism="human")
            print(homes[["project_home", "n_projects"]])
    """
    projects = available_projects(
        organism=organism,
        data_sources=data_sources,
        collection=collection,
        strict=strict,
        config=config,
    )

    if projects.empty or "project_home" not in projects.columns:
        columns = [
            "project_home",
            "project_type",
            "organism",
            "file_source",
            "n_projects",
        ]
        return pd.DataFrame(columns=columns)

    if "project_type" not in projects.columns:
        projects["project_type"] = (
            projects["project_home"].map(str).map(_posix_dirname)
        )

    if "file_source" not in projects.columns:
        projects["file_source"] = pd.NA

    group_cols = ["project_home", "project_type", "organism", "file_source"]
    return (
        projects.groupby(group_cols, dropna=False)["project"]
        .nunique()
        .reset_index(name="n_projects")
    )


def annotation_options(organism: str) -> dict[str, str]:
    """Return annotation options for a given organism.

    Args:
      organism: Organism name ("human" or "mouse"), case-insensitive.

    Returns:
      A new dict mapping canonical annotation names (for example,
      "gencode_v26") to recount3 annotation file extensions (for
      example, "G026").

    Raises:
      ValueError: If the organism is not recognized.

    Examples:
        >>> import recount3 as r3
        >>> r3.annotation_options("mouse")
        {'gencode_v23': 'M023'}
        >>> r3.annotation_options("human")["gencode_v29"]
        'G029'
    """
    org = _normalize_organism_name(organism)
    return dict(_ANNOTATION_NAME_TO_EXT[org])


def _default_annotation_extension(organism: str) -> str:
    """Return the primary file extension for a supported organism.

    Args:
        organism: Organism name ("human" or "mouse"), case-insensitive.

    Returns:
        The annotation file extension used when the caller selects none.

    Raises:
        ValueError: If the organism is not supported.

    Examples:
        >>> _default_annotation_extension("human")
        'G026'
    """
    return _DEFAULT_ANNOTATION_EXT[_normalize_organism_name(organism)]


def _annotation_code(org: str, value: str) -> str | None:
    """Look up a known label or extension for a normalized organism.

    Args:
        org: Canonical organism name.
        value: Annotation name or extension code, case-insensitive.

    Returns:
        The extension code, or None if this release does not know ``value``.

    Examples:
        >>> _annotation_code("human", "GENCODE_v29")
        'G029'
        >>> _annotation_code("human", "g026")
        'G026'
        >>> _annotation_code("human", "Z999") is None
        True
    """
    code = value.upper()
    if code in _ANNOTATION_EXT_TO_NAME[org]:
        return code
    return _ANNOTATION_NAME_TO_EXT[org].get(value.lower())


def annotation_ext(organism: str, annotation: str) -> str:
    """Return the recount3 annotation extension for a given annotation.

    This helper is analogous to the R recount3::annotation_ext() function.
    It accepts either a canonical annotation name (for example,
    "gencode_v26") or a raw extension code (for example, "G026").

    Args:
      organism: Organism name ("human" or "mouse"), case-insensitive.
      annotation: Annotation name or extension code, case-insensitive.

    Returns:
      The recount3 annotation file extension (for example, "G026").

    Raises:
      ValueError: If the organism or annotation is not recognized, or
        ``annotation`` is empty or blank.

    Examples:
        >>> import recount3 as r3
        >>> r3.annotation_ext("human", "gencode_v26")
        'G026'
        >>> r3.annotation_ext("mouse", "M023")
        'M023'
    """
    if not annotation or not annotation.strip():
        raise ValueError("annotation must be a non-empty string.")

    org = _normalize_organism_name(organism)
    code = _annotation_code(org, annotation.strip())
    if code is not None:
        return code

    mapping = _ANNOTATION_NAME_TO_EXT[org]
    raise ValueError(
        f"Unknown annotation {annotation!r} for organism {organism!r}. "
        f"Valid names are: {', '.join(sorted(mapping))}. "
        f"Valid extensions are: {', '.join(mapping.values())}."
    )


def annotation_label(organism: str | None, annotation_extension: str) -> str:
    """Return the annotation name for a recount3 annotation extension.

    This is the inverse of :func:`annotation_ext`, and the two agree:
    ``annotation_ext(org, annotation_label(org, ext)) == ext`` for every
    extension recount3 publishes. It exists so that recorded provenance can
    name an annotation the way users and R do -- ``"gencode_v26"`` rather
    than the file-naming code ``"G026"``.

    Unlike :func:`annotation_ext`, an organism or extension this release
    does not recognize is not an error. The two functions are strict about
    different things on purpose: :func:`annotation_ext` builds a URL, where
    a wrong value silently fetches nothing, while this function only names
    an annotation for a human reader. It runs while provenance is being
    recorded, after the data has already been assembled, so refusing to
    name an unfamiliar build would throw away a finished experiment over a
    label.

    Args:
      organism: Organism name ("human" or "mouse"), case-insensitive, or
        :data:`None` when the organism is unknown.
      annotation_extension: Annotation file extension (for example,
        "G026"), case-insensitive.

    Returns:
      The annotation name (for example, "gencode_v26"). The extension is
      returned unchanged, stripped of surrounding whitespace, when the
      organism is unknown or has no name for it -- a custom mirror may
      publish a build this release has never heard of.

    Raises:
      ValueError: If ``annotation_extension`` is empty or blank. That is a
        caller mistake rather than an unfamiliar annotation.

    Examples:
        >>> import recount3 as r3
        >>> r3.annotation_label("human", "G026")
        'gencode_v26'
        >>> r3.annotation_label("mouse", "M023")
        'gencode_v23'
        >>> r3.annotation_label("human", "Z999")
        'Z999'
        >>> r3.annotation_label(None, "G026")
        'G026'
    """
    if not annotation_extension or not annotation_extension.strip():
        raise ValueError("annotation_extension must be a non-empty string.")

    extension = annotation_extension.strip()
    org = organism.strip().lower() if organism else ""

    return _ANNOTATION_EXT_TO_NAME.get(org, {}).get(
        extension.upper(), extension
    )


def _resolve_annotation_exts(
    organism: str,
    annotations: str | Iterable[str] | None,
    explicit_exts: Iterable[str] | None,
) -> tuple[str, ...]:
    """Resolve which annotation file extensions to include.

    Args:
      organism: "human" or "mouse".
      annotations: "default", "all", or a comma-separated string or
        iterable of labels and extension codes. None means "default".
      explicit_exts: Optional explicit extensions (typically from CLI's
        ``annotation_extension=...``). If provided, these win.

    Returns:
      A tuple of annotation extensions. Unknown values pass through unchanged,
      since a mirror can publish annotations this release does not know.

    Raises:
      ValueError: If the organism is invalid.

    Examples:
        >>> _resolve_annotation_exts("human", "default", None)
        ('G026',)
        >>> _resolve_annotation_exts("human", "gencode_v29, Z999", None)
        ('G029', 'Z999')
        >>> _resolve_annotation_exts("human", "all", ["R109"])
        ('R109',)
    """
    org = _normalize_organism_name(organism)
    if explicit_exts:
        return tuple(str(x).strip() for x in explicit_exts)

    match annotations:
        case None | "default":
            return (_DEFAULT_ANNOTATION_EXT[org],)
        case "all":
            return tuple(_ANNOTATION_NAME_TO_EXT[org].values())
        case str():
            parts = (
                part.strip() for part in annotations.split(",") if part.strip()
            )
        case _:
            parts = (str(x).strip() for x in annotations)

    # Mirrors can publish extension codes outside the built-in catalog.
    return tuple(_annotation_code(org, part) or part for part in parts)


def samples_for_project(
    *,
    organism: str,
    data_source: str,
    project: str,
    config: r3_config.Config | None = None,
) -> list[str]:
    """Return sample identifiers for a given project.

    This helper reads the *data-source-level* metadata table and takes the
    identifiers of the requested project from the first of these columns
    present: "sample", "sample_id", "run", "run_accession", and
    "external_id". Without any of them, it uses the first column whose name
    contains "run" or "sample".

    Args:
      organism: "human" or "mouse".
      data_source: "sra", "gtex", or "tcga".
      project: Study identifier (for example, "SRP009615").
      config: Mirror and cache settings for discovery and loading.

    Returns:
      Sorted list of unique sample identifiers. Empty if the metadata has no
      recognizable sample column.

    Raises:
      KeyError: If ``organism`` or ``data_source`` is empty.
      ValueError: If the organism or data source is not supported, the project
        cannot be validated against the metadata, or the configuration
        disables caching.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.DownloadError: If the metadata cannot be retrieved.
      recount3.errors.LoadError: If the metadata cannot be parsed.
      recount3.errors.CacheError: If the shared cache registry fails.

    Examples:
        ::

            samples = r3.samples_for_project(
                organism="human", data_source="sra", project="SRP009615"
            )
            "SRR387777" in samples  # True
    """
    ds_meta = search_data_source_metadata(
        organism=organism,
        data_source=data_source,
        config=config,
    )
    if not ds_meta:
        raise ValueError(
            "No data-source metadata found; cannot resolve samples."
        )
    metadata = ds_meta[0].load()
    if not isinstance(metadata, pd.DataFrame) or metadata.empty:
        raise ValueError("Empty data-source metadata; cannot resolve samples.")
    metadata = _strip_metadata_column_prefix(metadata)

    proj_keys = ("project", "study", "project_id", "project_accession")
    samp_keys = ("sample", "sample_id", "run", "run_accession", "external_id")

    proj_col = next((k for k in proj_keys if k in metadata.columns), None)
    if proj_col is None:
        raise ValueError("Project column not found in metadata table.")
    mask = metadata[proj_col].astype(str) == str(project)
    samples = metadata.loc[mask]

    if samples.empty:
        raise ValueError(f"Project {project!r} not found in metadata.")

    samp_col = next((k for k in samp_keys if k in samples.columns), None)
    if samp_col is None:
        candidates = [c for c in samples.columns if "run" in c or "sample" in c]
        if not candidates:
            return []
        samp_col = candidates[0]

    return sorted({str(x) for x in samples[samp_col].dropna().astype(str)})


def search_project_all(
    *,
    organism: str,
    data_source: str,
    project: str,
    genomic_units: Iterable[str] = _DEFAULT_GENOMIC_UNITS,
    annotations: str | Iterable[str] = _DEFAULT_ANNOTATIONS,
    junction_type: str = _DEFAULT_JUNCTION_TYPE,
    junction_extension: Iterable[str] = _DEFAULT_PROJECT_JUNCTIONS,
    include_metadata: bool = _DEFAULT_INCLUDE_METADATA,
    include_bigwig: bool = _DEFAULT_INCLUDE_BIGWIG,
    strict: bool = True,
    deduplicate: bool = True,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Enumerate all files for a project (counts, junctions, metadata, bw).

    This function composes the existing search helpers to implement a
    one-shot, project-scoped discovery routine. It adheres to recount3's
    raw file layout documented at:
    https://rna.recount.bio/docs/raw-files.html (Sections 6.2-6.4).

    Args:
      organism: "human" or "mouse".
      data_source: "sra", "gtex", or "tcga".
      project: Study identifier (for example, "SRP009615").
      genomic_units: Which expression levels to include. Defaults to both.
        Values other than "gene" and "exon" are ignored. Pass an empty tuple
        to leave out gene and exon counts and their annotations.
      annotations: "default", "all", comma-separated string, or an iterable
        of annotation names or extensions, such as
        ``("gencode_v26", "G029")``.
      junction_type: Junction type; typically "ALL".
      junction_extension: Iterable of junction artifacts to include:
        "MM" (counts), "RR" (coordinates), "ID" (sample IDs). Defaults to the
        counts. Pass an empty tuple to leave out junctions.
      include_metadata: Whether to include sample metadata tables: five for SRA
        and four for GTEx/TCGA, which do not supply prediction tables.
      include_bigwig: Whether to include per-sample BigWig coverage files.
        Only this option needs the data source's sample index, so only this
        option downloads it and validates that the project appears in it.
      strict: If True, raise on invalid parameters; else skip broken items.
        With False, a project that cannot be resolved in the sample index
        yields no BigWig resources instead of raising.
      deduplicate: If True, drop resources with a repeated URL within each
        resource family.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A list of :class:`~recount3.resource.R3Resource` objects covering the
      requested bundle, sorted by resource type and then by field.

    Raises:
      KeyError: If a required value is empty and ``strict`` is True.
      ValueError: If the organism is not supported, or validation fails and
        ``strict`` is True (for example, a missing project while enumerating
        BigWig samples).
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.DownloadError: If ``include_bigwig`` is True and the
        sample index cannot be retrieved.
      recount3.errors.LoadError: If ``include_bigwig`` is True and the sample
        index cannot be parsed.

    Examples:
        >>> import collections
        >>> import recount3 as r3
        >>> found = r3.search_project_all(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> types = collections.Counter(
        ...     res.description.resource_type for res in found
        ... )
        >>> for name, count in types.items():
        ...     print(name, count)
        annotations 2
        count_files_gene_or_exon 2
        count_files_junctions 1
        metadata_files 5

        Restrict the search to gene counts and their annotation::

            found = r3.search_project_all(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=("gene",),
                annotations="gencode_v29",
                junction_extension=(),
                include_metadata=False,
            )
    """
    samp_ids: list[str] = []
    if include_bigwig:
        try:
            samp_ids = samples_for_project(
                organism=organism,
                data_source=data_source,
                project=project,
                config=config,
            )
        except errors.ConfigurationError:
            raise
        except ValueError:
            if strict:
                raise
            samp_ids = []

    annotation_extensions = _resolve_annotation_exts(
        organism=organism,
        annotations=annotations,
        explicit_exts=None,
    )

    found: list[r3_resource.R3Resource] = []

    requested_units = {
        unit.lower() for unit in _normalize_to_tuple(genomic_units)
    }
    units = tuple(unit for unit in ("gene", "exon") if unit in requested_units)
    if units:
        found += search_count_files_gene_or_exon(
            organism=organism,
            data_source=data_source,
            genomic_unit=units,
            project=project,
            annotation_extension=annotation_extensions,
            strict=strict,
            deduplicate=deduplicate,
            config=config,
        )

        found += search_annotations(
            organism=organism,
            genomic_unit=units,
            annotation_extension=annotation_extensions,
            strict=strict,
            deduplicate=deduplicate,
            config=config,
        )

    if junction_extension:
        found += search_count_files_junctions(
            organism=organism,
            data_source=data_source,
            project=project,
            junction_type=junction_type,
            junction_extension=_normalize_to_tuple(junction_extension),
            strict=strict,
            deduplicate=deduplicate,
            config=config,
        )

    if include_metadata:
        table_names = (
            "recount_project",
            "recount_qc",
            "recount_seq_qc",
            data_source,
        ) + (("recount_pred",) if data_source == "sra" else ())
        found += search_metadata_files(
            organism=organism,
            data_source=data_source,
            table_name=table_names,
            project=project,
            strict=strict,
            deduplicate=deduplicate,
            config=config,
        )

    if include_bigwig and samp_ids:
        found += search_bigwig_files(
            organism=organism,
            data_source=data_source,
            project=project,
            sample=tuple(samp_ids),
            strict=strict,
            deduplicate=deduplicate,
            config=config,
        )

    def _sort_key(res: r3_resource.R3Resource) -> tuple:
        """Order resources by type and then by their distinguishing fields.

        Args:
            res: Resource to order.

        Returns:
            Tuple of description fields. Fields are None in the same positions
            for all resources of one type, so the tuples stay comparable.
        """
        desc = res.description
        return (
            getattr(desc, "resource_type", ""),
            getattr(desc, "genomic_unit", ""),
            getattr(desc, "annotation_extension", ""),
            getattr(desc, "junction_type", ""),
            getattr(desc, "junction_extension", ""),
            getattr(desc, "table_name", ""),
            getattr(desc, "sample", ""),
        )

    return sorted(found, key=_sort_key)


def _collection_members(
    membership: r3_resource.R3Resource, *, autoload: bool = True
) -> pd.DataFrame:
    """Load collection membership with canonical sample and source keys.

    Args:
        membership: The collection's ``recount_project`` table.
        autoload: If False, use only a table that is already loaded.

    Returns:
        A DataFrame with one row per member sample. See
        :func:`_normalize_collection_members`.

    Raises:
        ValueError: If the table is invalid, or is not loaded and ``autoload``
            is False.
        recount3.errors.DownloadError: If the table cannot be retrieved.
        recount3.errors.LoadError: If the table cannot be parsed.

    Examples:
        ::

            membership = r3.search_collections(organism="human")[0]
            members = _collection_members(membership)
            members[["project", "external_id", "file_source"]].head()
    """
    if not autoload and not membership.is_loaded():
        raise ValueError(
            f"Collection membership is not loaded: {membership.url}"
        )
    return _normalize_collection_members(membership.load(), url=membership.url)


def _normalize_collection_members(
    table: object, *, url: str | None
) -> pd.DataFrame:
    """Validate and normalize the membership table for all collection users.

    Args:
        table: Loaded membership table.
        url: Table URL named in error messages.

    Returns:
        A copy with unprefixed column names, text identifiers, a ``study``
        column, and ``file_source`` reduced to the data source name.

    Raises:
        TypeError: If ``table`` is not a DataFrame.
        ValueError: If a required column or identifier is missing, the project
            and study columns differ, or a source home is invalid.

    Examples:
        >>> members = _normalize_collection_members(
        ...     pd.DataFrame(
        ...         {
        ...             "project": ["SRP009615"],
        ...             "rail_id": [201],
        ...             "external_id": ["SRR387777"],
        ...             "file_source": ["data_sources/sra"],
        ...         }
        ...     ),
        ...     url=None,
        ... )
        >>> members.loc[0, ["study", "rail_id", "file_source"]].tolist()
        ['SRP009615', '201', 'sra']
    """
    if not isinstance(table, pd.DataFrame):
        raise TypeError(f"Expected a collection membership table: {url}")
    members = _strip_metadata_column_prefix(table)
    identifiers = ["project", "rail_id", "external_id"]
    required = {*identifiers, "file_source"}
    if missing := required.difference(members.columns):
        raise ValueError(
            "Collection membership is missing columns "
            f"{sorted(missing)!r}: {url}"
        )
    if "study" not in members.columns:
        members["study"] = members["project"]
    for col in (*identifiers, "study"):
        values = _metadata.canonical_identifier_series(members[col]).str.strip()
        if not values.fillna("").ne("").all():
            raise ValueError(f"Missing collection {col}: {url}")
        members[col] = values
    if not members["project"].equals(members["study"]):
        raise ValueError(f"Collection project and study columns differ: {url}")

    homes = members["file_source"].astype("string").str.strip().str.rstrip("/")
    if not homes.isin(
        [
            f"data_sources/{source}"
            for source in _descriptions.VALID_DATA_SOURCES
        ]
    ).all():
        raise ValueError(f"Invalid collection source home: {url}")
    members["file_source"] = homes.str.rsplit("/", n=1).str[-1]
    return members


def search_collection(
    *,
    collection: str,
    organism: str = "human",
    project: str | None = None,
    genomic_units: r3_types.StringOrIterable = _DEFAULT_GENOMIC_UNITS,
    annotations: r3_types.StringOrIterable = _DEFAULT_ANNOTATIONS,
    junction_type: str = _DEFAULT_JUNCTION_TYPE,
    junction_extension: r3_types.StringOrIterable = (
        _DEFAULT_COLLECTION_JUNCTIONS
    ),
    include_metadata: bool = _DEFAULT_INCLUDE_METADATA,
    include_bigwig: bool = _DEFAULT_INCLUDE_BIGWIG,
    config: r3_config.Config | None = None,
) -> list[r3_resource.R3Resource]:
    """Enumerate resources for a collection or one project within it.

    The membership table resolves each project to its original data source
    and supplies the sample IDs used during assembly. The result includes
    the membership table and, when requested, one custom metadata table.

    Args:
      collection: Collection name as listed by :func:`search_collections`.
      organism: ``"human"`` or ``"mouse"``.
      project: Optional study identifier. By default include all projects.
      genomic_units: Expression levels to include (``"gene"``, ``"exon"``).
      annotations: Annotation selection as in :func:`search_project_all`.
      junction_type: Junction type, typically ``"ALL"``.
      junction_extension: Junction artifacts to include (``"MM"``, ``"RR"``,
        ``"ID"``). Defaults to an empty tuple.
      include_metadata: If :data:`True`, include study metadata and the
        collection's custom table. A mirror may not publish the custom table.
      include_bigwig: If :data:`True`, include per-sample BigWig files for
        the selected members.
      config: Optional :class:`~recount3.config.Config` for the mirror and
        cache.

    Returns:
      A list of :class:`~recount3.resource.R3Resource` objects for the
      selected collection and projects.

    Raises:
      KeyError: If ``collection`` is empty.
      ValueError: If the query is invalid, the membership table is invalid,
        the requested project is absent, or the configuration disables
        caching.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.DownloadError: If the membership table cannot be
        retrieved.
      recount3.errors.LoadError: If the membership table cannot be parsed.

    Examples:
        Find the gene counts of one study in the first available collection::

            name = r3.search_collections()[0].description.collection
            found = r3.search_collection(
                collection=name, project="SRP009615", genomic_units="gene"
            )
            for res in found:
                print(res.arcname)
    """
    cfg = config or r3_config.default_config()
    org = _normalize_organism_name(organism)
    membership = _collection_table(org, collection, "recount_project", cfg)
    members = _collection_members(membership)
    if project is not None:
        members = members.loc[members["project"].eq(project)]
    if members.empty:
        raise ValueError(
            f"No projects found in collection {collection!r} for {project!r}."
        )
    units = _normalize_to_tuple(genomic_units)
    extensions = _normalize_to_tuple(junction_extension)
    annotations = (
        _normalize_to_tuple(annotations)
        if not isinstance(annotations, str)
        else annotations
    )
    found = {membership.url: membership}
    for (source, study), samples in members.groupby(
        ["file_source", "project"], sort=False
    ):
        files = search_project_all(
            organism=org,
            data_source=str(source),
            project=str(study),
            genomic_units=units,
            annotations=annotations,
            junction_type=junction_type,
            junction_extension=extensions,
            include_metadata=include_metadata,
            config=cfg,
        )
        if include_bigwig:
            files.extend(
                search_bigwig_files(
                    organism=org,
                    data_source=str(source),
                    project=str(study),
                    sample=tuple(samples["external_id"].unique()),
                    config=cfg,
                )
            )
        for res in files:
            description = dataclasses.replace(
                res.description, collection=collection
            )
            configured = r3_resource.R3Resource(description, config=cfg)
            found.setdefault(configured.url, configured)

    if include_metadata:
        custom = _collection_table(org, collection, "custom", cfg)
        found[custom.url] = custom
    return list(found.values())
