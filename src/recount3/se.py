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
"""High-level builders and utilities for SummarizedExperiment objects.

This module provides helpers for constructing BiocPy
:class:`~summarizedexperiment.SummarizedExperiment` and
:class:`~summarizedexperiment.RangedSummarizedExperiment` objects from
recount3 projects, plus utilities for working with SRA-style sample
attributes. See :mod:`recount3.compute` for normalization and scaling.

The heavy lifting is implemented as methods on
:class:`~recount3.bundle.R3ResourceBundle`:

* :meth:`~recount3.bundle.R3ResourceBundle.to_summarized_experiment`
* :meth:`~recount3.bundle.R3ResourceBundle.to_ranged_summarized_experiment`

The functions in this module are thin wrappers around those methods (for
example, :func:`create_rse`) and convenience utilities that operate on
BiocPy objects directly:

* :func:`expand_sra_attributes`: parse SRA ``key;;value|...`` attribute
  strings into separate columns on a metadata DataFrame or SE/RSE object.
* :func:`to_anndata`: convert an experiment to an ``anndata.AnnData``
  with samples in rows, for Python machine-learning tooling.

Note:
    Experiment assembly requires the ``biocpy`` extra. See
    :ref:`recount3-dependencies` for installation and platform requirements.
"""

from __future__ import annotations

from collections.abc import Sequence
import logging
from typing import Any, TYPE_CHECKING
import warnings

import pandas as pd

from recount3 import _defaults
from recount3 import _export
from recount3 import _metadata
from recount3 import _optional
from recount3 import _selection
from recount3 import bundle as r3_bundle
from recount3 import compute
from recount3 import config as r3_config
from recount3 import search

if TYPE_CHECKING:  # pragma: no cover
    import summarizedexperiment  # type: ignore[import-not-found]


def _resolve_sra_attributes_column(
    columns: pd.Index | Sequence[str],
    requested: str,
) -> str | None:
    """Find the requested SRA column or its alternate namespace spelling.

    Args:
        columns: Available column names.
        requested: Column name in either spelling, such as
            ``"sra.sample_attributes"`` or ``"sra__sample_attributes"``. The
            requested spelling takes precedence when both are present.

    Returns:
        The matching name as it appears in ``columns``, or :data:`None` if
        neither spelling is present.

    Examples:
        >>> _resolve_sra_attributes_column(
        ...     ["external_id", "sra__sample_attributes"],
        ...     "sra.sample_attributes",
        ... )
        'sra__sample_attributes'
        >>> _resolve_sra_attributes_column(
        ...     ["external_id"], "sra.sample_attributes"
        ... ) is None
        True
    """
    cols = set(columns)
    for candidate in _metadata._metadata_column_candidates(requested):
        if candidate in cols:
            return candidate
    return None


def _expand_sra_attributes_frame(
    samples: pd.DataFrame,
    *,
    sra_attributes_column: str = "sra.sample_attributes",
    attribute_column_prefix: str = "sra_attribute.",
) -> pd.DataFrame:
    """Return a copy of column metadata with SRA attributes expanded.

    recount3 stores SRA sample attributes in a single string column such
    as ``'sra.sample_attributes'`` using the encoding::

        "age;;67.78|biomaterial_provider;;LIBD|disease;;Control|..."

    This helper mirrors the behavior of the recount3 R function
    ``expand_sra_attributes()``: each entry is split on ``'|'`` into
    individual attributes, then on ``';;'`` into ``key`` and ``value``
    pairs. New columns named ``{attribute_column_prefix}{key}`` (with
    spaces in ``key`` replaced by ``'_'``) are appended to the metadata.

    Args:
      samples: Column metadata DataFrame.
      sra_attributes_column: Name of the column carrying the raw SRA
        attribute strings. Accepts both ``sra.sample_attributes`` and
        the legacy ``sra__sample_attributes`` spelling. If neither form is
        present, the function returns an unchanged copy of ``samples``.
      attribute_column_prefix: Prefix to prepend to attribute names when
        forming new columns.

    Returns:
      A new DataFrame with the same index as ``samples`` and additional
      columns containing one parsed SRA attribute per column.

    Note:
        ``O(L + S * (M + K))`` for ``S`` samples, ``L`` characters of
        attribute text, ``M`` existing columns and ``K`` distinct attribute
        keys: each string is split once, and the result is an ``S`` by
        ``M + K`` table. That is the size of the input plus the output.

    Examples:
        >>> samples = pd.DataFrame(
        ...     {"sra.sample_attributes": ["age;;67|tissue;;brain", None]}
        ... )
        >>> _expand_sra_attributes_frame(samples).iloc[:, 1:]
          sra_attribute.age sra_attribute.tissue
        0                67                brain
        1               NaN                  NaN
    """
    resolved = _resolve_sra_attributes_column(
        samples.columns, sra_attributes_column
    )
    if resolved is None:
        return samples.copy()

    ser = samples[resolved]
    rows: list[dict[str, Any]] = []

    for value in ser:
        row_map: dict[str, Any] = {}
        if isinstance(value, str) and value:
            parts = value.split("|")
            for entry in parts:
                if not entry or ";;" not in entry:
                    continue
                key, val = entry.split(";;", 1)
                key_clean = key.strip()
                if not key_clean:
                    continue
                key_slug = key_clean.replace(" ", "_")
                col_name = f"{attribute_column_prefix}{key_slug}"
                row_map[col_name] = val.strip()
        rows.append(row_map)

    if not rows:
        return samples.copy()

    attributes = pd.DataFrame(rows, index=samples.index)
    return pd.concat([samples, attributes], axis=1)


def _resolve_annotation_extension(
    *,
    organism: str,
    genomic_unit: str,
    annotation_label: str | None,
    annotation_extension: str | None,
) -> str | None:
    """Resolve an annotation extension for :func:`~recount3.create_rse`.

    For gene and exon assays, this helper maps a human-readable
    annotation name (for example, ``"gencode_v26"``) or an explicit
    extension (for example, ``"G026"``) to the underlying recount3
    extension. When both ``annotation_label`` and
    ``annotation_extension`` are provided, the explicit extension
    wins.

    Args:
      organism: Organism identifier (``"human"`` or ``"mouse"``).
      genomic_unit: Normalized genomic unit (``"gene"``, ``"exon"``, or
        ``"junction"``).
      annotation_label: Optional human-readable annotation label.
      annotation_extension: Optional explicit annotation extension.

    Returns:
      A single annotation extension string for gene/exon assays, or
      :data:`None` when no annotation is required (for example,
      junction-level assays).

    Raises:
      ValueError: If the organism is not supported or ``annotation_label`` is
        unknown. An explicit ``annotation_extension`` is not validated.

    Examples:
        >>> _resolve_annotation_extension(
        ...     organism="human",
        ...     genomic_unit="gene",
        ...     annotation_label="gencode_v29",
        ...     annotation_extension=None,
        ... )
        'G029'

        The organism's default annotation applies when neither is given::

            _resolve_annotation_extension(
                organism="human",
                genomic_unit="exon",
                annotation_label=None,
                annotation_extension=None,
            )  # "G026"
    """
    if genomic_unit not in {"gene", "exon"}:
        return None

    if annotation_extension:
        return str(annotation_extension).strip()

    if annotation_label:
        return search.annotation_ext(
            organism=organism, annotation=annotation_label
        )

    return search._default_annotation_extension(organism)


def build_summarized_experiment(
    bundle: r3_bundle.R3ResourceBundle,
    *,
    genomic_unit: str,
    annotation_extension: str | None = None,
    assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
    join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
    metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
    autoload: bool = True,
) -> summarizedexperiment.SummarizedExperiment:
    """Create a :class:`~summarizedexperiment.SummarizedExperiment`.

    Builds the experiment from a resource bundle.

    This is a convenience wrapper around
    :meth:`recount3.bundle.R3ResourceBundle.to_summarized_experiment`.

    Args:
      bundle: Resource bundle containing counts and metadata.
      genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
      annotation_extension: Optional annotation code for gene/exon
        assays (for example, ``"G026"``). Required when the bundle holds
        counts for several annotations. Ignored for junctions.
      assay_name: Name for the count assay in the SE. The default
        ``"raw_counts"`` becomes ``"counts"`` for junction experiments.
      join_policy: ``"inner"`` intersects features; ``"outer"`` unions them
        and inserts zeros for features absent from an input project.
      metadata_join: ``"inner"`` intersects nonempty
        metadata tables within each project; ``"outer"`` retains every
        count sample. Collection experiments limit both joins to members.
      autoload: If :data:`True`, load resources transparently. If False,
        counts and metadata must already be loaded.

    Returns:
      A :class:`summarizedexperiment.SummarizedExperiment` instance.

    Raises:
      ImportError: If the required BiocPy packages are unavailable.
      ValueError: If counts, identifiers, dimensions, or join policies
        are invalid, no counts match the selection, or the configuration
        disables caching, which loading requires.
      TypeError: If loaded counts or metadata are not DataFrames, or the
        experiment constructor rejects an input type.
      recount3.errors.CompatibilityError: If resources cannot be combined
        unambiguously.
      recount3.errors.RangesError: If the junctions of several projects cannot
        be aligned by their coordinates.
      recount3.errors.LoadError: If counts or metadata fail to parse.
      recount3.errors.DownloadError: If required resource retrieval fails.

    Examples:
        Combine the gene counts of two studies::

            import recount3 as r3

            bundle = r3.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project=["SRP009615", "SRP001558"],
                genomic_units=("gene",),
            )
            experiment = r3.se.build_summarized_experiment(
                bundle, genomic_unit="gene"
            )
            experiment.shape  # (features, samples of both studies)
    """
    unit = _selection._normalize_genomic_unit(genomic_unit)
    return bundle.to_summarized_experiment(
        genomic_unit=unit,
        annotation_extension=annotation_extension,
        assay_name=assay_name,
        join_policy=join_policy,
        metadata_join=metadata_join,
        autoload=autoload,
    )


def build_ranged_summarized_experiment(
    bundle: r3_bundle.R3ResourceBundle,
    *,
    genomic_unit: str,
    annotation_extension: str | None = None,
    prefer_rr_junction_coordinates: bool = True,
    assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
    join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
    metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
    autoload: bool = True,
    allow_fallback_to_se: bool = False,
) -> (
    summarizedexperiment.RangedSummarizedExperiment
    | summarizedexperiment.SummarizedExperiment
):
    """Create a :class:`~summarizedexperiment.RangedSummarizedExperiment`.

    Returns a ranged experiment when genomic ranges can be resolved.
    This is a convenience wrapper around
    :meth:`recount3.bundle.R3ResourceBundle.to_ranged_summarized_experiment`.

    Args:
      bundle: Resources for counts, metadata, and range sources: a matching
        annotation for genes or exons, or an RR sidecar for junctions.
      genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
      annotation_extension: Annotation code for gene/exon, if
        desired. Required when the bundle holds counts for several annotations.
      prefer_rr_junction_coordinates: Whether to use RR junction sidecars.
        Disabling this option prevents junction range construction and raises
        a range error unless SE fallback is enabled. Ignored for genes/exons.
      assay_name: Name for the count assay in the output. The default
        ``"raw_counts"`` becomes ``"counts"`` for junction experiments.
      join_policy: ``"inner"`` intersects features; ``"outer"`` unions them
        and inserts zeros for features absent from an input project.
      metadata_join: ``"inner"`` intersects nonempty
        metadata tables within each project; ``"outer"`` retains every
        count sample. Collection experiments limit both joins to members.
      autoload: If :data:`True`, download and load resources as needed.
        If False, counts and metadata must already be loaded, and range
        files must be cached.
      allow_fallback_to_se: If :data:`True`, return a plain SE when
        ranges are unavailable. That object has no genomic ranges, so
        operations requiring an RSE will not work on it; the flag changes
        the return type on failure and neither retries a failed retrieval
        nor repairs a mismatched annotation.

    Returns:
      A :class:`summarizedexperiment.RangedSummarizedExperiment` object,
      or a plain :class:`summarizedexperiment.SummarizedExperiment` when
      ``allow_fallback_to_se`` is :data:`True` and ranges cannot be
      resolved.

    Raises:
      ImportError: If the required BiocPy packages are unavailable.
      ValueError: If counts, identifiers, dimensions, or join policies
        are invalid, no counts match the selection, or the configuration
        disables caching, which loading requires.
      TypeError: If loaded counts or metadata are not DataFrames, or the
        experiment constructor rejects an input type.
      recount3.errors.CompatibilityError: If resources cannot be combined
        unambiguously.
      recount3.errors.RangesError: If required junction coordinates cannot
        be aligned, or requested ranges fail without an enabled fallback.
      recount3.errors.LoadError: If counts or metadata fail to parse.
      recount3.errors.DownloadError: If required resource retrieval fails.

    Examples:
        Attach gene coordinates from the matching annotation::

            import recount3 as r3

            bundle = r3.R3ResourceBundle.discover(
                organism="human", data_source="sra", project="SRP009615"
            )
            rse = r3.se.build_ranged_summarized_experiment(
                bundle, genomic_unit="gene"
            )
            rse.row_ranges  # One range per gene

        Accept an experiment without ranges when they cannot be resolved. By
        default, :meth:`~recount3.bundle.R3ResourceBundle.discover` leaves out
        the RR coordinates that junctions need::

            experiment = r3.se.build_ranged_summarized_experiment(
                bundle, genomic_unit="junction", allow_fallback_to_se=True
            )
            experiment.metadata["ranges_error"]  # Why there are no ranges
    """
    unit = _selection._normalize_genomic_unit(genomic_unit)
    return bundle.to_ranged_summarized_experiment(
        genomic_unit=unit,
        annotation_extension=annotation_extension,
        prefer_rr_junction_coordinates=prefer_rr_junction_coordinates,
        assay_name=assay_name,
        join_policy=join_policy,
        metadata_join=metadata_join,
        autoload=autoload,
        allow_fallback_to_se=allow_fallback_to_se,
    )


def create_ranged_summarized_experiment(
    *,
    project: str,
    genomic_unit: str = "gene",
    organism: str = "human",
    data_source: str = "sra",
    annotation_label: str | None = None,
    annotation_extension: str | None = None,
    junction_type: str = _defaults._DEFAULT_JUNCTION_TYPE,
    junction_extensions: Sequence[str] | None = None,
    include_metadata: bool = _defaults._DEFAULT_INCLUDE_METADATA,
    include_bigwig: bool = _defaults._DEFAULT_INCLUDE_BIGWIG,
    assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
    join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
    metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
    autoload: bool = True,
    allow_fallback_to_se: bool = False,
    strict: bool = True,
    config: r3_config.Config | None = None,
) -> (
    summarizedexperiment.RangedSummarizedExperiment
    | summarizedexperiment.SummarizedExperiment
):
    """Discover project resources and construct a ranged expression experiment.

    Count matrices and sample metadata are aligned by identity. Gene/exon
    ranges come from the selected GTF annotation; junction ranges use the
    matching RR sidecar. Sparse counts remain sparse in the output.

    Note:
        Discovery reads the project's resource listings. See
        :meth:`~recount3.bundle.R3ResourceBundle.to_ranged_summarized_experiment`
        for the cost of building the experiment. Downloads usually dominate when
        files are uncached.

    Args:
      project: Study or project identifier (for example, ``"SRP009615"``).
      genomic_unit: One of ``{"gene", "exon", "junction"}``.
      organism: Organism identifier (``"human"`` or ``"mouse"``).
      data_source: Data source (``"sra"``, ``"gtex"``, or ``"tcga"``).
      annotation_label: Optional human-readable annotation label for gene/exon
        assays, such as ``"gencode_v26"`` or ``"gencode_v29"``. Ignored
        for junction-level assays. Defaults to the organism's default
        annotation, GENCODE v26 for human and v23 for mouse.
      annotation_extension: Optional explicit annotation extension
        (for example, ``"G026"``). When provided, this takes precedence
        over ``annotation_label``. Ignored for junction-level assays.
      junction_type: Junction type; typically ``"ALL"``.
      junction_extensions: Junction artifact extensions
        to include (for example, ``("MM",)`` or ``("MM", "RR")``). If
        :data:`None`, the default depends on ``genomic_unit``:
        ``("MM", "RR")`` for ``"junction"`` (so genomic ranges can be
        attached to each row), and ``("MM",)`` for ``"gene"`` / ``"exon"``
        (the RR sidecar does not apply to those units).
      include_metadata: Whether to include project metadata tables in
        the bundle (five for SRA, four for GTEx/TCGA; recommended).
      include_bigwig: Whether to discover per-sample BigWig coverage
        resources too. They are not downloaded or added to the experiment,
        whose ``BigWigURL`` column is present either way. Discovering them
        downloads the data source's sample index.
      assay_name: Count assay name. The default ``"raw_counts"`` becomes
        ``"counts"`` for junction experiments.
      join_policy: How features are joined when several count matrices are
        stacked. It has no effect on a single project.
      metadata_join: ``"inner"`` intersects nonempty
        metadata tables within each project; ``"outer"`` retains every
        count sample.
      autoload: If :data:`True`, download and load resources as needed.
        With False this function raises :exc:`ValueError`, because the
        resources it discovers are not loaded yet. To build without
        downloading, load a bundle first and use
        :func:`build_ranged_summarized_experiment`.
      allow_fallback_to_se: If :data:`True`, construct a plain SE when
        genomic ranges cannot be derived for the requested combination.
        That object has no genomic ranges, so operations requiring an RSE
        will not work on it; the flag changes the return type on failure
        and neither retries a failed retrieval nor repairs a mismatched
        annotation.
      strict: If :data:`True`, propagate validation errors from the
        search layer (for example, incompatible combinations). A project that
        does not exist is found only when its files are retrieved, or during
        discovery with ``include_bigwig``.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A :class:`summarizedexperiment.RangedSummarizedExperiment` object,
      or a plain :class:`summarizedexperiment.SummarizedExperiment` when
      ``allow_fallback_to_se`` is :data:`True` and ranges cannot be
      resolved.

    Raises:
      ImportError: If BiocPy packages are not installed.
      ValueError: If inputs are invalid, no counts are found, ``autoload`` is
        False, or the configuration disables caching, which loading requires.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.CompatibilityError: If selected resources cannot be
        combined unambiguously.
      recount3.errors.RangesError: If ranges cannot be resolved and fallback
        is disabled.
      recount3.errors.LoadError: If counts or metadata fail to parse.
      recount3.errors.DownloadError: If retrieval fails during count or
        metadata preparation, for example because the project does not exist.
      TypeError: If the underlying
        :class:`RangedSummarizedExperiment` constructor rejects input types.

    Examples:
        Build an RSE for a human SRA gene-count project (GENCODE 26)::

            import recount3 as r3

            rse = r3.se.create_ranged_summarized_experiment(
                project="SRP009615",
                organism="human",
                annotation_label="gencode_v26",
            )

        Use the raw annotation extension instead of a label::

            rse = r3.se.create_ranged_summarized_experiment(
                project="SRP009615",
                organism="human",
                annotation_extension="G026",
            )

        Build a junction-level RSE::

            rse = r3.se.create_ranged_summarized_experiment(
                project="SRP009615",
                organism="human",
                genomic_unit="junction",
            )
    """
    unit = _selection._normalize_genomic_unit(genomic_unit)
    resolved_extension = _resolve_annotation_extension(
        organism=organism,
        genomic_unit=unit,
        annotation_label=annotation_label,
        annotation_extension=annotation_extension,
    )

    if junction_extensions is None:
        resolved_junction_extensions: tuple[str, ...] = (
            ("MM", "RR")
            if unit == "junction"
            else _defaults._DEFAULT_PROJECT_JUNCTIONS
        )
    else:
        resolved_junction_extensions = tuple(
            str(ext).strip() for ext in junction_extensions
        )

    _optional.ensure_biocpy_support(ranged=not allow_fallback_to_se)
    project_bundle = r3_bundle.R3ResourceBundle.discover(
        organism=organism,
        data_source=data_source,
        project=project,
        genomic_units=(unit,),
        annotations=(
            _defaults._DEFAULT_ANNOTATIONS
            if resolved_extension is None
            else (resolved_extension,)
        ),
        junction_exts=resolved_junction_extensions,
        junction_type=junction_type,
        include_metadata=include_metadata,
        include_bigwig=include_bigwig,
        strict=strict,
        config=config,
        deduplicate=True,
    )

    return project_bundle.to_ranged_summarized_experiment(
        genomic_unit=unit,
        annotation_extension=resolved_extension,
        prefer_rr_junction_coordinates=True,
        assay_name=assay_name,
        join_policy=join_policy,
        metadata_join=metadata_join,
        autoload=autoload,
        allow_fallback_to_se=allow_fallback_to_se,
    )


def create_rse(
    *,
    project: str,
    genomic_unit: str = "gene",
    organism: str = "human",
    data_source: str = "sra",
    annotation_label: str | None = None,
    annotation_extension: str | None = None,
    junction_type: str = _defaults._DEFAULT_JUNCTION_TYPE,
    junction_extensions: Sequence[str] | None = None,
    include_metadata: bool = _defaults._DEFAULT_INCLUDE_METADATA,
    include_bigwig: bool = _defaults._DEFAULT_INCLUDE_BIGWIG,
    assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
    join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
    metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
    autoload: bool = True,
    allow_fallback_to_se: bool = False,
    strict: bool = True,
    config: r3_config.Config | None = None,
) -> (
    summarizedexperiment.RangedSummarizedExperiment
    | summarizedexperiment.SummarizedExperiment
):
    """Build a ranged experiment for a project.

    This is the short name for :func:`create_ranged_summarized_experiment`,
    which describes how the experiment is assembled and what it costs. It is
    also available as ``recount3.create_rse``.

    Args:
      project: Study or project identifier (for example, ``"SRP009615"``).
      genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
      organism: Organism identifier (``"human"`` or ``"mouse"``).
      data_source: Data source (``"sra"``, ``"gtex"``, or ``"tcga"``).
      annotation_label: Optional annotation name for gene/exon assays, such as
        ``"gencode_v29"``. Defaults to the organism's default annotation.
      annotation_extension: Optional annotation code (for example, ``"G026"``).
        It takes precedence over ``annotation_label``.
      junction_type: Junction type; typically ``"ALL"``.
      junction_extensions: Junction file extensions to include. Defaults to
        ``("MM", "RR")`` for junctions and ``("MM",)`` for genes and exons.
      include_metadata: Whether to include the project metadata tables.
      include_bigwig: Whether to discover per-sample BigWig resources too. They
        are not downloaded or added to the experiment.
      assay_name: Count assay name. The default ``"raw_counts"`` becomes
        ``"counts"`` for junction experiments.
      join_policy: ``"inner"`` or ``"outer"`` join of features across count
        matrices. It has no effect on a single project.
      metadata_join: ``"inner"`` intersects nonempty metadata tables;
        ``"outer"`` retains every count sample.
      autoload: Whether to download and load resources as needed. False raises
        :exc:`ValueError`, because newly discovered resources are not loaded.
      allow_fallback_to_se: Whether to return a plain SE, without genomic
        ranges, when the ranges cannot be resolved.
      strict: Whether to propagate validation errors from the search layer.
      config: Mirror and cache settings for discovery and loading.

    Returns:
      A :class:`summarizedexperiment.RangedSummarizedExperiment`, or a plain
      :class:`summarizedexperiment.SummarizedExperiment` when
      ``allow_fallback_to_se`` is :data:`True` and ranges cannot be resolved.

    Raises:
      ImportError: If BiocPy packages are not installed.
      ValueError: If inputs are invalid, no counts are found, ``autoload`` is
        False, or the configuration disables caching.
      TypeError: If the experiment constructor rejects input types.
      recount3.errors.ConfigurationError: If ``config`` is omitted and the
        environment settings are invalid.
      recount3.errors.CompatibilityError: If selected resources cannot be
        combined unambiguously.
      recount3.errors.RangesError: If ranges cannot be resolved and fallback
        is disabled.
      recount3.errors.LoadError: If counts or metadata fail to parse.
      recount3.errors.DownloadError: If retrieval fails during count or
        metadata preparation.

    Examples:
        Build a gene-level experiment with the default annotation::

            import recount3 as r3

            rse = r3.create_rse(project="SRP009615")
            rse.shape  # (features, samples)
            rse.metadata["annotation"]  # "gencode_v26"

        Choose the feature level and annotation::

            rse = r3.create_rse(
                project="SRP009615",
                genomic_unit="exon",
                annotation_label="gencode_v26",
            )

        Use a different cache directory::

            rse = r3.create_rse(
                project="SRP009615",
                config=r3.default_config(cache_dir="recount3_cache"),
            )
    """
    return create_ranged_summarized_experiment(
        project=project,
        genomic_unit=genomic_unit,
        organism=organism,
        data_source=data_source,
        annotation_label=annotation_label,
        annotation_extension=annotation_extension,
        junction_type=junction_type,
        junction_extensions=junction_extensions,
        include_metadata=include_metadata,
        include_bigwig=include_bigwig,
        assay_name=assay_name,
        join_policy=join_policy,
        metadata_join=metadata_join,
        autoload=autoload,
        allow_fallback_to_se=allow_fallback_to_se,
        strict=strict,
        config=config,
    )


def expand_sra_attributes(
    experiment_or_coldata: (
        summarizedexperiment.RangedSummarizedExperiment
        | summarizedexperiment.SummarizedExperiment
        | pd.DataFrame
    ),
    *,
    sra_attributes_column: str = "sra.sample_attributes",
    attribute_column_prefix: str = "sra_attribute.",
) -> (
    summarizedexperiment.RangedSummarizedExperiment
    | summarizedexperiment.SummarizedExperiment
    | pd.DataFrame
):
    """Expand encoded SRA sample attributes into separate columns.

    This function mirrors the recount3 R helper
    ``expand_sra_attributes()``.

    It understands the SRA encoding used by recount3, where a single
    column (typically ``'sra.sample_attributes'``) contains strings of
    the form::

        "age;;67.78|biomaterial_provider;;LIBD|disease;;Control|..."

    Each ``key;;value`` pair becomes a new column named
    ``{attribute_column_prefix}{key}`` (with spaces in ``key`` replaced by
    ``'_'``), and the parsed values are stored per sample. The original column
    is preserved.

    The function supports two calling styles:

    * Passing a :class:`pandas.DataFrame` of column metadata, in which
      case a new DataFrame is returned with extra columns.
    * Passing a BiocPy
      :class:`summarizedexperiment.SummarizedExperiment` or
      :class:`summarizedexperiment.RangedSummarizedExperiment`, in which
      case a new object of the same class is returned with updated
      ``column_data``.

    Args:
      experiment_or_coldata: Column metadata DataFrame or a BiocPy SE/RSE
        object.
      sra_attributes_column: Column holding the raw SRA attribute strings.
        Both ``sra.sample_attributes`` and the legacy ``sra__sample_attributes``
        are accepted. The requested spelling takes precedence.
      attribute_column_prefix: Prefix to prepend to the generated attribute
        column names.

    Returns:
      A new object of the same type as ``experiment_or_coldata`` with
      additional columns corresponding to parsed SRA attributes. If the
      requested column is missing, an unchanged copy of a DataFrame is
      returned; an experiment is returned as is, with a logged warning.

    Raises:
      ImportError: If a :class:`~summarizedexperiment.SummarizedExperiment` /
        :class:`~summarizedexperiment.RangedSummarizedExperiment` is supplied
        but BiocPy packages are not installed.
      AttributeError: If the BiocPy object does not expose
        ``column_data`` or ``set_column_data`` in the expected API.
      TypeError: If ``experiment_or_coldata`` is neither a
        :class:`~pandas.DataFrame` nor a supported BiocPy experiment object.

    Note:
        ``O(L + S * (M + K))`` for ``S`` samples, ``M`` metadata columns,
        ``L`` characters of attribute text and ``K`` distinct attribute
        keys: the size of the input plus the output. For an experiment the
        sample metadata is converted to pandas and back, ``O(S * M)`` each
        way.

    Examples:
        Expand attributes on a metadata DataFrame:

        >>> import pandas as pd
        >>> import recount3 as r3
        >>> samples = pd.DataFrame(
        ...     {"sra.sample_attributes": ["age;;67|cell type;;K562"]},
        ...     index=["SRR1"],
        ... )
        >>> expanded = r3.se.expand_sra_attributes(samples)
        >>> expanded["sra_attribute.cell_type"].tolist()
        ['K562']

        Expand attributes directly on an RSE (returns a new RSE)::

            expanded_rse = r3.se.expand_sra_attributes(rse)

        Inspect the new attribute columns::

            attribute_columns = [
                name
                for name in expanded_rse.column_data.column_names
                if name.startswith("sra_attribute.")
            ]
    """
    # DataFrame mode: no BiocPy dependency.
    if isinstance(experiment_or_coldata, pd.DataFrame):
        return _expand_sra_attributes_frame(
            experiment_or_coldata,
            sra_attributes_column=sra_attributes_column,
            attribute_column_prefix=attribute_column_prefix,
        )

    bf_cls = _optional.get_biocframe_class()
    se_cls = _optional.get_summarizedexperiment_class()

    if not isinstance(experiment_or_coldata, se_cls):
        raise TypeError(
            "expand_sra_attributes() expects a pandas DataFrame or a BiocPy "
            "SummarizedExperiment/RangedSummarizedExperiment; got "
            f"{type(experiment_or_coldata)!r}."
        )

    col_bf = experiment_or_coldata.column_data
    try:
        col_df = col_bf.to_pandas()  # type: ignore[attr-defined]
    except AttributeError as exc:
        raise AttributeError(
            "Expected column_data to implement to_pandas(); got "
            f"{type(col_bf)!r} instead."
        ) from exc

    resolved = _resolve_sra_attributes_column(
        col_df.columns, sra_attributes_column
    )
    if resolved is None:
        logging.warning(
            "expand_sra_attributes: column %r not present in column_data "
            "under either spelling. Returning object unchanged.",
            sra_attributes_column,
        )
        return experiment_or_coldata

    expanded_df = _expand_sra_attributes_frame(
        col_df,
        sra_attributes_column=resolved,
        attribute_column_prefix=attribute_column_prefix,
    )
    expanded_bf = bf_cls.from_pandas(expanded_df)
    return experiment_or_coldata.set_column_data(expanded_bf)


def compute_read_counts(
    rse: summarizedexperiment.RangedSummarizedExperiment,
    round_to_integers: bool = True,
    avg_mapped_read_length_column: str = compute._AVG_MAPPED_READ_LENGTH_COLUMN,
) -> pd.DataFrame:
    """Forward to :func:`recount3.compute.compute_read_counts`.

    .. deprecated:: 1.4.0
       Use :func:`recount3.compute.compute_read_counts`.

    Args:
        rse: Experiment with a ``"raw_counts"`` assay and sample metadata.
        round_to_integers: Whether to round the result to 0 decimals.
        avg_mapped_read_length_column: Metadata column with the average mapped
            read length of each sample.

    Returns:
        A DataFrame of approximate read counts, features by samples.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If ``rse`` is not a ranged experiment, or
            ``round_to_integers`` is not a bool.
        ValueError: If the count assay or metadata column is missing or invalid.

    Examples:
        Call the replacement, which takes the same arguments::

            import recount3 as r3

            read_counts = r3.compute.compute_read_counts(rse)
    """
    warnings.warn(
        "recount3.se.compute_read_counts is deprecated and will be removed "
        "in v2.0.0. Use recount3.compute.compute_read_counts instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compute.compute_read_counts(
        rse,
        round_to_integers,
        avg_mapped_read_length_column,
    )


def compute_tpm(
    rse: summarizedexperiment.RangedSummarizedExperiment,
) -> pd.DataFrame:
    """Forward to :func:`recount3.compute.compute_tpm`.

    .. deprecated:: 1.4.0
       Use :func:`recount3.compute.compute_tpm`.

    Args:
        rse: Experiment with a ``"raw_counts"`` assay, sample metadata and
            feature lengths.

    Returns:
        A DataFrame of TPM values, features by samples.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If ``rse`` is not a ranged experiment.
        ValueError: If the count assay, feature lengths or read-length metadata
            are missing or invalid.

    Examples:
        Call the replacement, which takes the same argument::

            import recount3 as r3

            tpm = r3.compute.compute_tpm(rse)
    """
    warnings.warn(
        "recount3.se.compute_tpm is deprecated and will be removed "
        "in v2.0.0. Use recount3.compute.compute_tpm instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compute.compute_tpm(rse)


def is_paired_end(
    sample_metadata_source: Any,
    avg_mapped_read_length_column: str = compute._AVG_MAPPED_READ_LENGTH_COLUMN,
    avg_read_length_column: str = compute._AVG_READ_LENGTH_COLUMN,
) -> pd.Series:
    """Forward to :func:`recount3.compute.is_paired_end`.

    .. deprecated:: 1.4.0
       Use :func:`recount3.compute.is_paired_end`.

    Args:
        sample_metadata_source: Sample metadata as a DataFrame or an experiment.
        avg_mapped_read_length_column: Metadata column with the average mapped
            length.
        avg_read_length_column: Metadata column with the average read length.

    Returns:
        A nullable boolean Series indexed by ``external_id``.

    Raises:
        TypeError: If ``sample_metadata_source`` is neither form.
        ValueError: If required metadata columns are missing or not numeric.

    Examples:
        Call the replacement, which takes the same arguments::

            import recount3 as r3

            paired_end = r3.compute.is_paired_end(rse)
    """
    warnings.warn(
        "recount3.se.is_paired_end is deprecated and will be removed "
        "in v2.0.0. Use recount3.compute.is_paired_end instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compute.is_paired_end(
        sample_metadata_source,
        avg_mapped_read_length_column,
        avg_read_length_column,
    )


def compute_scale_factors(  # noqa: PLR0917 - Existing positional API.
    sample_metadata_source: Any,
    by: str = "auc",
    target_read_count: float = compute._DEFAULT_TARGET_READ_COUNT,
    target_read_length_bp: float = compute._DEFAULT_TARGET_READ_LENGTH_BP,
    auc_column: str = compute._AUC_COLUMN,
    avg_mapped_read_length_column: str = compute._AVG_MAPPED_READ_LENGTH_COLUMN,
    mapped_reads_column: str = compute._MAPPED_READS_COLUMN,
    paired_end_status: Sequence[bool] | pd.Series | None = None,
) -> pd.Series:
    """Forward to :func:`recount3.compute.compute_scale_factors`.

    .. deprecated:: 1.4.0
       Use :func:`recount3.compute.compute_scale_factors`.

    Args:
        sample_metadata_source: Sample metadata as a DataFrame or an experiment.
        by: Scaling method, ``"auc"`` or ``"mapped_reads"``.
        target_read_count: Number of single-end reads to scale each sample to.
        target_read_length_bp: Target read length for ``by="mapped_reads"``.
        auc_column: Metadata column with the total coverage.
        avg_mapped_read_length_column: Metadata column with the average mapped
            read length.
        mapped_reads_column: Metadata column with the mapped read count.
        paired_end_status: Optional paired-end indicator per sample for
            ``by="mapped_reads"``. Inferred from metadata if omitted.

    Returns:
        A Series of scale factors indexed by ``external_id``.

    Raises:
        TypeError: If a target is not a numeric scalar, or
            ``sample_metadata_source`` is neither form.
        ValueError: If ``by`` is invalid, required metadata columns are missing
            or not numeric, or ``paired_end_status`` has the wrong length.

    Examples:
        Call the replacement, which takes the same arguments::

            import recount3 as r3

            factors = r3.compute.compute_scale_factors(rse, by="auc")
    """
    warnings.warn(
        "recount3.se.compute_scale_factors is deprecated and will be removed "
        "in v2.0.0. Use recount3.compute.compute_scale_factors instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compute.compute_scale_factors(
        sample_metadata_source,
        by,
        target_read_count,
        target_read_length_bp,
        auc_column,
        avg_mapped_read_length_column,
        mapped_reads_column,
        paired_end_status,
    )


def transform_counts(
    rse: summarizedexperiment.RangedSummarizedExperiment,
    by: str = "auc",
    target_read_count: float = compute._DEFAULT_TARGET_READ_COUNT,
    target_read_length_bp: float = compute._DEFAULT_TARGET_READ_LENGTH_BP,
    round_to_integers: bool = True,
    **kwargs: Any,
) -> pd.DataFrame:
    """Forward to :func:`recount3.compute.transform_counts`.

    .. deprecated:: 1.4.0
       Use :func:`recount3.compute.transform_counts`.

    Args:
        rse: Experiment with a ``"raw_counts"`` assay and sample metadata.
        by: Scaling method, ``"auc"`` or ``"mapped_reads"``.
        target_read_count: Number of single-end reads to scale each sample to.
        target_read_length_bp: Target read length for ``by="mapped_reads"``.
        round_to_integers: Whether to round the result to 0 decimals.
        **kwargs: Additional arguments of
            :func:`recount3.compute.compute_scale_factors`, such as
            ``paired_end_status``.

    Returns:
        A DataFrame of scaled counts, features by samples.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If ``rse`` is not a ranged experiment, an argument has the
            wrong type, or ``kwargs`` has an unknown name.
        ValueError: If ``by`` is invalid, or the count assay or metadata columns
            are missing or invalid.

    Examples:
        Call the replacement, which takes the same arguments::

            import recount3 as r3

            scaled = r3.compute.transform_counts(rse, by="auc")
    """
    warnings.warn(
        "recount3.se.transform_counts is deprecated and will be removed "
        "in v2.0.0. Use recount3.compute.transform_counts instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compute.transform_counts(
        rse,
        by,
        target_read_count,
        target_read_length_bp,
        round_to_integers,
        **kwargs,
    )


def to_anndata(experiment: Any, *, sanitize_for_hdf5: bool = False) -> Any:
    """Convert a SummarizedExperiment to AnnData, keeping its provenance.

    AnnData is the container most Python single-cell and machine-learning
    tooling reads, and it is transposed relative to BiocPy: samples are rows
    (``obs``) and features are columns (``var``), with each recount3 assay
    kept as a layer.

    Provenance such as ``project``, ``annotation``, ``resource_urls``, and
    ``metadata_columns`` becomes plain dicts and lists in ``uns``. The genomic
    ranges of a ranged experiment become the ``seqnames``, ``starts``,
    ``ends``, and ``strand`` columns of ``var``.

    Writing the result to HDF5 has a separate requirement, which
    ``sanitize_for_hdf5`` handles: recount3 STAR QC fields are named after
    splice motifs and contain ``/``, which HDF5 reads as a path separator,
    both in the sample column names and in the ``uns`` provenance map keyed
    by them. Renaming them is a real change to what an analysis indexes by,
    so it is opt-in rather than automatic.

    Args:
        experiment: A :class:`~summarizedexperiment.SummarizedExperiment` or
          :class:`~summarizedexperiment.RangedSummarizedExperiment`, for
          example from :func:`create_rse`. The object is not modified.
        sanitize_for_hdf5: If :data:`True`, make the result writable by
          :meth:`anndata.AnnData.write_h5ad`: cast all-missing object columns
          to NaN, and replace ``/`` with ``_`` in ``obs``/``var`` column names
          and in nested ``uns`` keys. Each renamed provenance entry keeps its
          original name in its value, so nothing is lost. This is what
          ``recount3 bundle rse --sanitize-columns`` applies.

    Returns:
        An ``anndata.AnnData`` with samples in rows, features in columns,
        each assay as a layer, and the experiment's provenance in ``uns``.

    Raises:
        ImportError: If the ``anndata`` extra is not installed.
        AttributeError: If ``experiment`` is not a BiocPy experiment.
        ValueError: If ``sanitize_for_hdf5`` is requested and a sanitized
          name would collide with an existing one, which would silently
          merge two distinct fields.

    Note:
        The size of the experiment: its assays (``O(F * S)`` dense, or
        ``O(N)`` for ``N`` stored values of a sparse assay), its row and
        column data, ``O(F * K + S * M)``, and its provenance. Sanitizing
        adds one pass over every column and ``uns`` key.

    Examples:
        Convert an RSE and inspect the orientation::

            import recount3 as r3

            rse = r3.create_rse(
                project="SRP009615",
                organism="human",
                annotation_label="gencode_v26",
            )
            adata = r3.se.to_anndata(rse)
            adata.shape  # (12, 63856): samples x genes
            adata.uns["project"]  # 'SRP009615'

        Convert and write an HDF5 file::

            adata = r3.se.to_anndata(rse, sanitize_for_hdf5=True)
            adata.write_h5ad("rse.h5ad")
    """
    _optional.ensure_anndata_support()
    adata = _export.experiment_to_anndata(experiment)
    if sanitize_for_hdf5:
        _export.normalize_anndata_for_hdf5(adata)
        _export.sanitize_anndata_column_names(adata)
        _export.sanitize_anndata_uns_keys(adata)
    return adata
