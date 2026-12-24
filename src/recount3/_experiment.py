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
"""Assembly of BiocPy experiments from the resources of a bundle.

:func:`_prepare_experiment` combines the counts, sample metadata, and junction
coordinates of every project and records their provenance. It returns plain
tables. The ``_construct_*`` functions turn those tables into
:class:`~summarizedexperiment.SummarizedExperiment` and
:class:`~summarizedexperiment.RangedSummarizedExperiment` objects and are the
only bundle helpers that need the ``biocpy`` extra.
"""

from __future__ import annotations

import collections
from collections.abc import Iterable, Mapping, Sequence
import datetime
import logging
from typing import Any, Literal, TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import sparse

from recount3 import _optional
from recount3 import _ranges
from recount3 import _sample_metadata
from recount3 import _selection
from recount3 import _stacking
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from recount3 import version

if TYPE_CHECKING:  # pragma: no cover
    import biocframe
    import genomicranges  # type: ignore[import-not-found]
    from numpy.typing import NDArray
    import summarizedexperiment  # type: ignore[import-not-found]


def _make_unique_names(
    names: Sequence[str],
    *,
    suffix: str = "__dup",
) -> list[str]:
    """Make feature names unique while preserving their order.

    Args:
        names: Original feature names, including possible duplicates.
        suffix: Text inserted before the occurrence number on duplicates.

    Returns:
        Names with later occurrences suffixed starting at two. Generated names
        avoid collisions with both original and previously generated names.

    Note:
        ``O(F)`` amortized for ``F`` names. Each name's occurrence counter
        only ever increases, so the candidates skipped because a name is
        taken are bounded by ``F`` in all.

    Examples:
        >>> _make_unique_names(["a", "b", "a"])
        ['a', 'b', 'a__dup2']
        >>> _make_unique_names(["a", "a", "a__dup2"])
        ['a', 'a__dup3', 'a__dup2']
    """
    seen: collections.Counter[str] = collections.Counter()
    reserved = set(names)
    out: list[str] = []
    for name in names:
        seen[name] += 1
        if seen[name] == 1:
            out.append(name)
        else:
            candidate = f"{name}{suffix}{seen[name]}"
            while candidate in reserved:
                seen[name] += 1
                candidate = f"{name}{suffix}{seen[name]}"
            out.append(candidate)
            reserved.add(candidate)
    return out


def _to_genomic_ranges(ranges: pd.DataFrame) -> genomicranges.GenomicRanges:
    """Construct a :class:`~genomicranges.GenomicRanges` from a DataFrame.

    Args:
      ranges: DataFrame with at least ``seqnames``, ``starts``,
        ``ends``, and ``strand`` columns using one-based inclusive coordinates.
        The index supplies range names; other columns become range metadata.

    Returns:
      A :class:`genomicranges.GenomicRanges` instance.

    Raises:
      ImportError: If required BiocPy packages cannot be imported.
      KeyError: If a required coordinate column is absent.
      ValueError: If the range constructor rejects the coordinates.

    Note:
        ``O(F * K)`` for ``F`` ranges and ``K`` metadata columns, plus
        ``O(k log k)`` for BiocPy to sort the ``k`` distinct sequence names.

    Examples:
        ::

            ranges = pd.DataFrame(
                {
                    "seqnames": ["chr1"],
                    "starts": [11869],
                    "ends": [14409],
                    "strand": ["+"],
                    "gene_name": ["DDX11L1"],
                },
                index=["G1"],
            )
            row_ranges = _to_genomic_ranges(ranges)
            row_ranges.names  # ["G1"]
            row_ranges.mcols.column_names  # ["gene_name"]
    """
    gr_cls = _optional.get_genomicranges_class()
    coords = ["seqnames", "starts", "ends", "strand"]
    gr = gr_cls.from_pandas(ranges[coords].reset_index(drop=True))
    extras = {
        col: ranges[col].to_numpy() for col in ranges if col not in coords
    }
    if extras:
        bf_cls = _optional.get_biocframe_class()
        gr = gr.set_mcols(bf_cls(extras))
    return gr.set_names([str(x) for x in ranges.index])


def _numeric_assay(
    counts: pd.DataFrame, *, copy: bool = True
) -> NDArray[Any] | sparse.csc_matrix:
    """Convert count data to a validated dense array or CSC sparse matrix.

    Args:
        counts: Feature-by-sample counts. Sparse columns must all use zero
            fill values. Dense numeric strings are converted when necessary.
        copy: Whether to copy assay storage. With ``False``, dense output may
            share storage with the input; sparse conversion may still allocate.

    Returns:
        A two-dimensional numeric array, or a CSC matrix when all input columns
        are sparse. Numeric dtypes are preserved when conversion is unnecessary.

    Raises:
        ValueError: If counts are nonnumeric, missing, nonfinite, negative,
            not two-dimensional, or use a nonzero sparse fill value.

    Note:
        ``O(F * S)`` for ``F`` features and ``S`` samples of dense counts.
        Sparse counts take ``O(N + S)`` for ``N`` stored values: pandas
        gathers each column's stored values into COO form, SciPy converts
        that to CSC by counting entries per column, and only the stored
        values are validated.

    Examples:
        >>> _numeric_assay(pd.DataFrame({"S1": [1, 2], "S2": [0, 3]}))
        array([[1, 0],
               [2, 3]])
        >>> counts = sparse.csc_matrix([[0, 4]])
        >>> matrix = _numeric_assay(pd.DataFrame.sparse.from_spmatrix(counts))
        >>> matrix.format, matrix.nnz
        ('csc', 1)
    """
    if not isinstance(counts, pd.DataFrame) or counts.ndim != 2:
        raise ValueError("Count table must be a 2D DataFrame.")
    is_sparse = len(counts.columns) > 0 and all(
        isinstance(dtype, pd.SparseDtype) for dtype in counts.dtypes
    )
    if is_sparse:
        if any(dtype.fill_value != 0 for dtype in counts.dtypes):
            raise ValueError("Sparse counts must have zero fill values.")
        matrix = sparse.csc_matrix(counts.sparse.to_coo(), copy=copy)
        values = matrix.data
    else:
        if not all(pd.api.types.is_numeric_dtype(d) for d in counts.dtypes):
            try:
                counts = counts.apply(pd.to_numeric, errors="raise")
            except (ValueError, TypeError) as exc:
                raise ValueError(
                    "Count table contains non-numeric values."
                ) from exc
        matrix = counts.to_numpy(copy=copy)
        if matrix.dtype.kind == "O":
            matrix = counts.to_numpy(dtype=float, na_value=np.nan, copy=copy)
        values = matrix
    if not np.isfinite(values).all():
        raise ValueError("Count table contains missing or non-finite counts.")
    if (values < 0).any():
        raise ValueError("Count table contains negative counts.")
    return matrix


def _experiment_frame(
    frame: pd.DataFrame, names: list[str], label: str
) -> biocframe.BiocFrame:
    """Align metadata with an assay dimension and construct a BiocFrame.

    Args:
        frame: Feature or sample metadata. A RangeIndex denotes positional
            alignment; other indices must identify the requested rows uniquely.
        names: Assay identifiers in the required order.
        label: Metadata dimension name used in errors and empty column labels.

    Returns:
        Metadata with the requested row names, unique nonempty column names,
        and copied column arrays independent of the input.

    Raises:
        ValueError: If metadata length or identifiers do not match the assay.
        ImportError: If BiocFrame is unavailable.

    Note:
        ``O(n * K)`` for ``n`` rows and ``K`` columns: the identifiers are
        compared in order, then as sets by hashing, the rows are reordered
        at most once, and each column is copied once.

    Examples:
        ::

            samples = pd.DataFrame({"study": ["B", "A"]}, index=["S2", "S1"])
            frame = _experiment_frame(samples, ["S1", "S2"], "column_data")
            frame.row_names  # ["S1", "S2"]
            frame["study"]  # array(["A", "B"])
    """
    if len(frame) != len(names):
        raise ValueError(
            f"{label} length {len(frame)} != assay dimension {len(names)}."
        )
    frame = frame.copy(deep=False)
    if not isinstance(frame.index, pd.RangeIndex):
        frame.index = frame.index.map(str)
        if list(frame.index) != names:
            if not frame.index.is_unique or set(frame.index) != set(names):
                raise ValueError(
                    f"{label} identifiers do not match assay identifiers."
                )
            frame = frame.reindex(names)
    frame.index = names
    frame = _sample_metadata._ensure_unique_columns(frame, empty_prefix=label)
    bf_cls = _optional.get_biocframe_class()
    return bf_cls(
        {col: frame[col].to_numpy(copy=True) for col in frame.columns},
        row_names=names,
        number_of_rows=len(names),
    )


def _construct_summarized_experiment(
    *,
    counts: pd.DataFrame,
    row_data: pd.DataFrame,
    column_data: pd.DataFrame,
    assay_name: str,
    metadata: Mapping[str, Any] | None = None,
) -> summarizedexperiment.SummarizedExperiment:
    """Construct a validated experiment with independently owned assay storage.

    Args:
        counts: Feature-by-sample counts with feature and sample identifiers
            on the index and columns. Sparse inputs remain sparse.
        row_data: Feature metadata aligned by identifier, or position for a
            RangeIndex.
        column_data: Sample metadata aligned by identifier, or position for a
            RangeIndex.
        assay_name: Name assigned to the count assay.
        metadata: Experiment-level annotations, copied into a new dictionary.

    Returns:
        A SummarizedExperiment with synchronized names, metadata, and a dense
        or CSC sparse count assay.

    Raises:
        ValueError: If counts are invalid or metadata cannot be aligned.
        TypeError: If the experiment constructor rejects an input type.
        ImportError: If the required BiocPy packages are unavailable.

    Note:
        The size of the experiment: ``O(F * S)`` for a dense assay of ``F``
        features and ``S`` samples, or ``O(N + F + S)`` for a sparse assay
        with ``N`` stored values (see :func:`_numeric_assay`), plus
        ``O(F * K + S * M)`` for ``K`` feature and ``M`` sample metadata
        columns (see :func:`_experiment_frame`).

    Examples:
        ::

            counts = pd.DataFrame({"S1": [5, 0]}, index=["G1", "G2"])
            experiment = _construct_summarized_experiment(
                counts=counts,
                row_data=pd.DataFrame({"feature_id": ["G1", "G2"]}),
                column_data=pd.DataFrame({"external_id": ["S1"]}),
                assay_name="raw_counts",
                metadata={"project": "SRP009615"},
            )
            experiment.shape  # (2, 1)
    """
    matrix = _numeric_assay(counts)
    rows, cols = list(counts.index.map(str)), list(counts.columns.map(str))
    se_cls = _optional.get_summarizedexperiment_class()
    return se_cls(
        assays={assay_name: matrix},
        row_data=_experiment_frame(row_data, rows, "row_data"),
        column_data=_experiment_frame(column_data, cols, "column_data"),
        row_names=rows,
        column_names=cols,
        metadata=dict(metadata or {}),
    )


def _construct_ranged_summarized_experiment(
    *,
    counts: pd.DataFrame,
    row_data: pd.DataFrame,
    column_data: pd.DataFrame,
    ranges: pd.DataFrame,
    assay_name: str,
    metadata: Mapping[str, Any] | None = None,
) -> summarizedexperiment.RangedSummarizedExperiment:
    """Construct a validated experiment with genomic ranges and owned counts.

    Args:
        counts: Feature-by-sample counts with named rows and columns.
            Sparse inputs remain sparse.
        row_data: Feature metadata aligned by identifier, or position for a
            RangeIndex.
        column_data: Sample metadata aligned by identifier, or position for a
            RangeIndex.
        ranges: One row per feature with ``seqnames``, ``starts``, ``ends``,
            and ``strand`` columns. Coordinates are one-based and inclusive;
            additional columns become range metadata. A RangeIndex denotes
            positional alignment; other indices must match feature identifiers.
        assay_name: Name assigned to the count assay.
        metadata: Experiment-level annotations, copied into a new dictionary.

    Returns:
        A RangedSummarizedExperiment with aligned feature ranges, metadata,
        names, and a dense or CSC sparse count assay.

    Raises:
        KeyError: If the ranges lack a required coordinate value column.
        ValueError: If counts, coordinates, dimensions, or identifiers are
            invalid or required range columns are absent.
        TypeError: If the experiment constructor rejects an input type.
        ImportError: If the required BiocPy packages are unavailable.

    Note:
        The cost of :func:`_construct_summarized_experiment` plus
        ``O(F * K_r)`` to align, validate and convert ``F`` ranges with
        ``K_r`` columns.

    Examples:
        ::

            experiment = _construct_ranged_summarized_experiment(
                counts=pd.DataFrame({"S1": [5]}, index=["G1"]),
                row_data=pd.DataFrame({"feature_id": ["G1"]}),
                column_data=pd.DataFrame({"external_id": ["S1"]}),
                ranges=pd.DataFrame(
                    {
                        "seqnames": ["chr1"],
                        "starts": [11869],
                        "ends": [14409],
                        "strand": ["+"],
                    },
                    index=["G1"],
                ),
                assay_name="raw_counts",
            )
            experiment.row_ranges.width  # array([2541])
    """
    matrix = _numeric_assay(counts)
    rows, cols = list(counts.index.map(str)), list(counts.columns.map(str))
    required = {"seqnames", "starts", "ends", "strand"}
    if required - set(ranges):
        raise ValueError(
            "Range table is missing required columns: "
            f"{sorted(required - set(ranges))}."
        )
    if len(ranges) != len(rows):
        raise ValueError(
            f"Range table length {len(ranges)} != assay features {len(rows)}."
        )
    ranges = ranges.copy(deep=False)
    if (
        not isinstance(ranges.index, pd.RangeIndex)
        and list(ranges.index.map(str)) != rows
    ):
        if not ranges.index.is_unique or set(ranges.index.map(str)) != set(
            rows
        ):
            raise ValueError(
                "Range identifiers do not match assay identifiers."
            )
        ranges = ranges.reindex(rows)
    ranges.index = rows
    _ranges._validate_coordinates(ranges)
    rse_cls = _optional.get_ranged_summarizedexperiment_class()
    return rse_cls(
        assays={assay_name: matrix},
        row_ranges=_to_genomic_ranges(ranges),
        row_data=_experiment_frame(row_data, rows, "row_data"),
        column_data=_experiment_frame(column_data, cols, "column_data"),
        row_names=rows,
        column_names=cols,
        metadata=dict(metadata or {}),
    )


def _prepare_experiment(
    resources: Sequence[r3_resource.R3Resource],
    *,
    genomic_unit: str,
    annotation_extension: str | None,
    join_policy: str,
    metadata_join: str,
    autoload: bool,
    experiment_type: Literal["se", "rse"] | None = None,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame | None,
    dict[str, Any],
]:
    """Prepare aligned counts, metadata, and provenance for either builder.

    Resources are selected by genomic unit and annotation, then metadata is
    merged within each project before combining count tables. Sample URLs
    use each project's source. Duplicate feature occurrences retain their
    original identifiers in row metadata while receiving unique output
    names.

    Steps

    1. Select the count resources of the unit (and annotation), which
       must agree on organism and on annotation or junction format.
    2. Group the resources by project in one pass
       (:func:`_selection._group_by_project`). Each project's group holds
       its selected counts, its metadata tables and, for junctions, its
       coordinate sidecars.
    3. For each project, in the order projects first appear: stack its
       counts (:func:`_stacking._stack_counts_for`), merge and align its
       sample metadata
       (:func:`_sample_metadata._normalize_sample_metadata`), relabel
       samples by ``external_id`` where that is unambiguous, add BigWig
       URLs (:func:`_sample_metadata._add_bigwig_urls`), and, when
       junctions from several projects are combined, key the junction
       rows by coordinates (:func:`_ranges._junction_ranges`).
    4. Combine the projects' counts
       (:func:`_stacking._merge_count_frames`) and stack their sample
       metadata.
    5. Give repeated feature IDs unique row names, keeping the original
       IDs in ``feature_id``, and record the provenance. It names the
       annotation (``gencode_v26``) and its file code (``G026``)
       separately; both are None for junctions.

    Note:
        Selecting and grouping ``R`` resources takes ``O(R)``. The
        per-project costs are documented on the functions above. See
        :func:`_stacking._merge_count_frames` for the cost of the feature
        join and count alignment across projects.

    Args:
        resources: Resources of the bundle, including the metadata tables and
            sidecars of its projects.
        genomic_unit: ``"gene"``, ``"exon"``, or ``"junction"``.
        annotation_extension: Optional gene/exon annotation code to select.
        join_policy: ``"inner"`` intersects features; ``"outer"`` unions
            features and inserts zeros for structural absence.
        metadata_join: ``"inner"`` intersects nonempty metadata tables
            within each project; ``"outer"`` retains all count samples.
        autoload: Whether to load missing count/metadata resources and
            retrieve coordinate sidecars needed for multi-project junction
            alignment.
        experiment_type: Minimum BiocPy support to check before loading
            resources. Omit when preparing only the underlying tables.

    Returns:
        A tuple containing counts, feature metadata, sample metadata,
        optional aligned multi-project junction ranges, and experiment
        provenance. Gene/exon ranges are resolved separately by the
        ranged builder.

    Raises:
        ImportError: If the requested BiocPy classes are unavailable.
        ValueError: If no counts match, count values or sample mappings are
            invalid, sample names repeat, a join policy is unsupported,
            required resources are not loaded and ``autoload`` is False, or
            the configuration disables caching.
        TypeError: If loaded counts or metadata are not DataFrames.
        recount3.errors.CompatibilityError: If selected organisms,
            annotations, junction formats, or feature identities conflict.
        recount3.errors.RangesError: If multi-project junctions cannot be
            aligned with their coordinate sidecars.
        recount3.errors.LoadError: If counts or metadata cannot be parsed.
        recount3.errors.DownloadError: If required resource retrieval fails.

    Examples:
        ::

            counts, row_data, column_data, ranges, metadata = (
                _prepare_experiment(
                    bundle.resources,
                    genomic_unit="gene",
                    annotation_extension="G026",
                    join_policy="inner",
                    metadata_join="inner",
                    autoload=True,
                )
            )
            metadata["annotation"]  # "gencode_v26"
            ranges is None  # True: gene ranges are resolved later
    """
    unit = _selection._normalize_genomic_unit(genomic_unit)
    if join_policy not in ("inner", "outer"):
        raise ValueError("join_policy must be 'inner' or 'outer'.")
    if metadata_join not in ("inner", "outer"):
        raise ValueError("metadata_join must be 'inner' or 'outer'.")
    selected = _selection._counts_for_unit(
        resources, unit, annotation_extension=annotation_extension
    )
    if not selected:
        raise ValueError(
            "No count-file resources available for requested "
            "annotation/unit."
        )
    feature_key = (
        "junction_type" if unit == "junction" else "annotation_extension"
    )
    signatures = {
        (
            _selection._description_value(res, "organism"),
            _selection._description_value(res, feature_key),
        )
        for res in selected
    }
    if len(signatures) > 1:
        raise errors.CompatibilityError(
            "Ambiguous annotation, organism or junction format; "
            "select compatible counts explicitly."
        )
    signature_organism, signature_feature = next(iter(signatures))
    annotation_extension_used = (
        signature_feature if unit != "junction" else None
    )
    if annotation_extension_used:
        annotation = search.annotation_label(
            signature_organism, annotation_extension_used
        )
    else:
        annotation = annotation_extension_used
    if experiment_type is not None:
        _optional.ensure_biocpy_support(ranged=experiment_type == "rse")
    counts_by_project = _selection._group_by_project(selected)
    resources_by_project = _selection._group_by_project(resources)
    keys = list(counts_by_project)
    count_frames, sample_frames, range_frames = [], [], []
    used_resources = []
    project_homes = []
    collection_tables: dict[
        _selection._ProjectScope, dict[tuple[str, str], pd.DataFrame]
    ] = {}
    for key in keys:
        source, project = key.source, key.project
        collection = key.collection
        selected_counts = counts_by_project[key]
        collection_metadata = None
        if collection is None:
            if source:
                project_homes.append(f"data_sources/{source}")
        else:
            project_homes.append(f"collections/{collection}")
            scope = key._replace(source=None, project=None)
            if scope not in collection_tables:
                tables = _selection._collection_tables(
                    resources_by_project.get(scope, ()), collection
                )
                collection_tables[scope] = (
                    _sample_metadata._collection_metadata_by_project(
                        tables["recount_project"],
                        tables.get("custom"),
                        autoload=autoload,
                    )
                )
                used_resources.extend(tables.values())
            collection_metadata = collection_tables[scope].get(
                (str(source), str(project))
            )
            if collection_metadata is None:
                raise ValueError(
                    f"No members in collection {collection!r} for "
                    f"project {project!r} from {source!r}."
                )
        chosen = {id(res) for res in selected_counts}
        related = [
            res
            for res in resources_by_project[key]
            if getattr(res.description, "resource_type", None)
            in {"metadata_files", "count_files_junctions"}
            and id(res) not in chosen
            and getattr(res.description, "junction_extension", None) != "MM"
        ]
        group = selected_counts + related
        used_resources.extend(group)
        counts = _stacking._stack_counts_for(
            group,
            genomic_unit=unit,
            join_policy=join_policy,
            autoload=autoload,
        )
        column_data = _sample_metadata._normalize_sample_metadata(
            group,
            sample_ids=list(counts.columns),
            autoload=autoload,
            metadata_join=metadata_join,
            collection_metadata=collection_metadata,
        )
        counts = counts.loc[:, column_data.index]
        counts, column_data = (
            _sample_metadata._maybe_relabel_counts_columns_to_external_id(
                counts, column_data
            )
        )
        column_data = _sample_metadata._add_bigwig_urls(group, column_data)
        if unit == "junction" and len(keys) > 1:
            ranges = _ranges._junction_ranges(group, counts, autoload=autoload)
            counts.index = ranges.index
            range_frames.append(ranges)
        count_frames.append(counts)
        sample_frames.append(column_data)
    counts = _stacking._merge_count_frames(count_frames, join_policy)
    if counts.columns.has_duplicates:
        raise ValueError(
            "Duplicate sample identifiers across selected count resources."
        )
    if counts.shape[1] == 0:
        raise ValueError(
            "Sample alignment produced no samples; the selected count "
            "resources and their metadata do not describe any sample "
            "in common."
        )
    column_data = pd.concat(sample_frames, axis=0)
    column_data.attrs["recount3_metadata_provenance"] = {
        key: value
        for frame in sample_frames
        for key, value in frame.attrs.get(
            "recount3_metadata_provenance", {}
        ).items()
    }
    original_ids = list(counts.index)
    if counts.index.has_duplicates:
        logging.warning(
            "Counts contain duplicate feature IDs; making row names "
            "unique and preserving feature_id."
        )
        counts.index = _make_unique_names(original_ids)
    row_data = pd.DataFrame({"feature_id": original_ids}, index=counts.index)

    def collapse(values: Iterable[str | None]) -> str | list[str]:
        """Deduplicate provenance values, simplifying singletons to strings.

        Args:
            values: Ordered provenance values; ``None`` entries are omitted.

        Returns:
            The single distinct value, or a list of distinct values in their
            original order. An empty input produces an empty list.
        """
        values = list(dict.fromkeys(x for x in values if x is not None))
        return values[0] if len(values) == 1 else values

    metadata = {
        "time_created": datetime.datetime.now(
            datetime.timezone.utc
        ).isoformat(),
        "recount3_version": version.__version__,
        "project": collapse(key.project for key in keys),
        "organism": collapse(key.organism for key in keys),
        "project_home": collapse(project_homes),
        "type": unit,
        "annotation": annotation,
        "annotation_extension": annotation_extension_used,
        "resource_urls": list(
            dict.fromkeys(
                res.url for res in used_resources if isinstance(res.url, str)
            )
        ),
        "metadata_columns": column_data.attrs["recount3_metadata_provenance"],
        "metadata_join": metadata_join,
        "join_policy": join_policy,
        "recount3_url": collapse(
            (res.config or r3_config.default_config()).base_url
            for res in selected
            if isinstance(res, r3_resource.R3Resource)
        ),
    }
    if unit == "junction":
        metadata["jxn_format"] = signature_feature
    ranges = pd.concat(range_frames) if range_frames else None
    if ranges is not None:
        ranges = ranges.loc[~ranges.index.duplicated()].reindex(counts.index)
    return counts, row_data, column_data, ranges, metadata
