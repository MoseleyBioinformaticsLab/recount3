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
"""Resource bundles, project discovery, and concatenation helpers.

This module defines :class:`R3ResourceBundle`, a general-purpose
container for groups of :class:`~recount3.resource.R3Resource` objects.

Bundles support lazy loading, filtering by description fields,
project-aware discovery, and high-level helpers for combining recount3
resources into BiocPy objects such as
:class:`~summarizedexperiment.SummarizedExperiment` and
:class:`~summarizedexperiment.RangedSummarizedExperiment`.

When discovery covers exactly one ``(organism, data_source, project)``
triple, the bundle's ``organism``, ``data_source``, and ``project``
attributes are set accordingly. For multi-project bundles these attributes
are ``None`` to avoid misrepresenting the identity.

Filtering with FieldSpec
  :meth:`~R3ResourceBundle.filter` accepts a
  :data:`~recount3.types.FieldSpec` for each description field. The
  following forms are accepted:

  * A string: exact match (e.g. ``genomic_unit="gene"``).
  * An iterable of strings: keep if the field is any of the given values.
  * A callable: called with the field value; truthy return keeps the resource.
  * ``None`` (default): no filtering on that field.

Typical usage example::

  import recount3 as r3

  bundle = r3.R3ResourceBundle.discover(
      organism="human",
      data_source="sra",
      project="SRP009615",
  )

  # Filter to gene-level count resources and stack into a DataFrame:
  counts = bundle.filter(
      resource_type="count_files_gene_or_exon",
      genomic_unit="gene",
  ).stack_count_matrices()

  # Filter with a callable predicate:
  meta_only = bundle.filter(
      resource_type=lambda t: t == "metadata_files"
  )

Note:
    The :meth:`~R3ResourceBundle.to_summarized_experiment` and
    :meth:`~R3ResourceBundle.to_ranged_summarized_experiment` methods
    require the ``biocpy`` extra. See :ref:`recount3-dependencies` for
    installation and platform requirements.
"""

from __future__ import annotations

import collections
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
import concurrent.futures
import dataclasses
import datetime
import functools
import itertools
import logging
from typing import Any, get_args, Literal, TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import sparse

from recount3 import _bigwig
from recount3 import _optional
from recount3 import _ranges
from recount3 import _sample_metadata
from recount3 import _selection
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from recount3 import types as r3_types
from recount3 import version

if TYPE_CHECKING:  # pragma: no cover
    import biocframe
    import genomicranges  # type: ignore[import-not-found]
    from numpy.typing import NDArray
    import summarizedexperiment  # type: ignore[import-not-found]


_DEFAULT_ASSAY_NAME = "raw_counts"
_DEFAULT_JOIN_POLICY = "inner"
_DEFAULT_METADATA_JOIN = "inner"
_DEFAULT_COMPATIBILITY: r3_types.CompatibilityMode = "family"

_LOADER_SPARSE_SUBTYPES = (np.dtype(np.int64), np.dtype(np.float64))


def _default_assay_name(genomic_unit: str, assay_name: str) -> str:
    """Return the appropriate assay name for the given genomic unit.

    Args:
      genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
      assay_name: The caller-provided assay name.

    Returns:
      ``"counts"`` for junctions when the caller supplies ``"raw_counts"``;
      otherwise the caller-provided name is returned unchanged.

    Examples:
        >>> _default_assay_name("gene", "raw_counts")
        'raw_counts'
        >>> _default_assay_name("junction", "raw_counts")
        'counts'
        >>> _default_assay_name("junction", "coverage")
        'coverage'
    """
    if assay_name == _DEFAULT_ASSAY_NAME and genomic_unit == "junction":
        return "counts"
    return assay_name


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


def _validate_count_frame(counts: pd.DataFrame) -> None:
    """Validate count columns without materializing a complete second assay.

    Sparse columns are checked through their stored values, preserving implicit
    zeros. Validation does not modify the input frame.

    Args:
        counts: Feature-by-sample count table with unique column labels.

    Raises:
        ValueError: If a column contains nonnumeric, missing, nonfinite, or
            negative counts, or has a nonzero sparse fill value.

    Note:
        ``O(F * S)`` for ``F`` features and ``S`` dense columns, and ``O(N)``
        for the ``N`` stored values of sparse columns.

    Examples:
        >>> _validate_count_frame(pd.DataFrame({"S1": [1, 2]}))
        >>> _validate_count_frame(pd.DataFrame({"S1": [1, -2]}))
        Traceback (most recent call last):
            ...
        ValueError: Counts must be finite, non-missing and nonnegative.
    """
    for name in counts.columns:
        column = counts[name]
        if isinstance(column.dtype, pd.SparseDtype):
            if column.dtype.fill_value != 0:
                raise ValueError("Sparse counts must have zero fill values.")
            values = column.array.sp_values
        else:
            try:
                numeric = pd.to_numeric(column, errors="raise")
                values = numeric.to_numpy()
                if values.dtype.kind == "O":
                    values = numeric.to_numpy(dtype=float, na_value=np.nan)
            except (ValueError, TypeError) as exc:
                raise ValueError(
                    "Count table contains non-numeric values."
                ) from exc
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(
                "Counts must be finite, non-missing and nonnegative."
            )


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


# ---------------------------------------------------------------------------
# Combining count tables across projects
# ---------------------------------------------------------------------------


def _merge_count_frames(
    frames: Sequence[pd.DataFrame], join_policy: str
) -> pd.DataFrame:
    """Combine count tables by feature identity while preserving sample order.

    Each table holds one project's counts, features by samples. The result
    has one row per feature of the joined feature index and the columns of
    every table side by side, in input order.

    Steps

    1. Reject a ``join_policy`` other than ``"inner"`` or ``"outer"``.
    2. Return a single table as a shallow copy, and place tables whose
       indexes are all equal (same labels in the same order) side by side
       unchanged. Repeated feature IDs are allowed only in these two cases.
    3. Otherwise require unique feature IDs within each table and build the
       joined index with :func:`_join_feature_index`: the IDs every table
       shares for ``"inner"``, or every ID in first-seen order for
       ``"outer"``.
    4. Align each table to the joined index with
       :func:`_reindex_count_frames`, which fills rows a table never had with
       zero, and concatenate the aligned tables column-wise.

    Note:
        With ``P`` tables, ``F`` feature labels in all, ``U`` joined features,
        ``S`` samples and ``N`` stored values in sparse tables, steps 1 to 3
        take ``O(P + F)`` for outer joins of text feature IDs. See
        :func:`_join_feature_index` for other joins. Step 4 takes
        ``O(F + U + N + S)`` for tables in the junction loader's sparse
        layout with text feature IDs, and ``O(F + U * S)`` for dense tables.
        Pandas reindexes other sparse layouts by expanding each column to the
        target length.

    Args:
        frames: Nonempty sequence of validated feature-by-sample count tables.
            Repeated feature IDs are allowed only when all feature indices
            have exactly the same ordering.
        join_policy: ``"inner"`` intersects feature IDs; ``"outer"`` takes
            their union and fills newly introduced feature rows with zeros.

    Returns:
        Counts with columns concatenated in input order. Existing missing
        values are preserved. A single input returns a shallow copy.

    Raises:
        ValueError: If the join policy is unsupported.
        recount3.errors.CompatibilityError: If duplicate feature IDs prevent
            unambiguous alignment across different feature indices.

    Examples:
        >>> first = pd.DataFrame({"S1": [1, 2]}, index=["g1", "g2"])
        >>> second = pd.DataFrame({"S2": [3, 4]}, index=["g2", "g3"])
        >>> _merge_count_frames([first, second], "outer")
            S1  S2
        g1   1   0
        g2   2   3
        g3   0   4
        >>> _merge_count_frames([first, second], "inner")
            S1  S2
        g2   2   3
    """
    if join_policy not in ("inner", "outer"):
        raise ValueError("join_policy must be 'inner' or 'outer'.")
    if len(frames) == 1:
        return frames[0].copy(deep=False)
    if all(frame.index.equals(frames[0].index) for frame in frames[1:]):
        return pd.concat(frames, axis=1)
    index = _join_feature_index([frame.index for frame in frames], join_policy)
    return pd.concat(_reindex_count_frames(frames, index), axis=1)


def _join_feature_index(
    indexes: Sequence[pd.Index], join_policy: str
) -> pd.Index:
    """Return the feature index that the counts of several projects share.

    The result is exactly what joining the indexes pair by pair with
    ``Index.intersection(..., sort=False)`` (``"inner"``) or
    ``Index.union(..., sort=False)`` (``"outer"``) returns, including its
    dtype and name, but the outer join avoids the cost of the pairwise form.

    Join rules

    * ``"inner"``: intersect pair by pair. Each intersection keeps the order
      of its left side, so the result lists the shared IDs in the order of
      the first index.
    * ``"outer"`` with text indexes of one dtype: keep the first occurrence
      of each ID using a dictionary for NumPy-backed strings or chunked
      buffers for Arrow-backed strings. The first index of maximum length
      represents all indexes equal to it for validation and merging. Other
      index types are joined pair by pair to keep pandas' dtype and equality
      rules.

    Note:
        With ``F`` labels in all and ``P`` indexes, the text outer join
        takes ``O(P + F)`` time and ``O(P + U)`` space for ``U`` distinct
        labels. A pairwise union can rehash the growing union for every index,
        ``O(P * U)``, which is quadratic in the number of projects when each
        adds new features. Each pairwise intersection costs its left side,
        which only shrinks, plus the next index. Pandas can sort the matched
        positions, so the inner join takes ``O(F)`` plus up to ``O(k log k)``
        per step for ``k`` matches.

    Args:
        indexes: Feature indexes in project order.
        join_policy: ``"inner"`` or ``"outer"``.

    Returns:
        The joined index. It keeps a name only when every index shares it.

    Raises:
        recount3.errors.CompatibilityError: If an index has repeated labels.

    Examples:
        >>> indexes = [pd.Index(["a", "b", "c"]), pd.Index(["d", "c", "a"])]
        >>> _join_feature_index(indexes, "outer").tolist()
        ['a', 'b', 'c', 'd']
        >>> _join_feature_index(indexes, "inner").tolist()
        ['a', 'c']
    """
    first = indexes[0]
    text_outer_join = join_policy == "outer" and all(
        index.dtype == first.dtype and _is_text_index(index)
        for index in indexes
    )
    contributing_indexes = indexes
    if text_outer_join:
        largest_position, largest_index = max(
            enumerate(indexes), key=lambda entry: len(entry[1])
        )
        contributing_indexes = [
            index
            for position, index in enumerate(indexes)
            if position <= largest_position or not index.equals(largest_index)
        ]
    if any(_has_duplicate_features(index) for index in contributing_indexes):
        raise errors.CompatibilityError(
            "Cannot align duplicate feature IDs across projects."
        )
    if text_outer_join:
        names = {index.name for index in indexes}
        name = first.name if len(names) == 1 else None
        if isinstance(first.dtype, pd.StringDtype) and first.dtype.storage in (
            "pyarrow",
            "pyarrow_numpy",
        ):
            joined = first.append(list(contributing_indexes[1:]))
            return pd.Index(joined.array.unique(), name=name, dtype=first.dtype)
        labels = (
            index.to_numpy(dtype=object, copy=False)
            for index in contributing_indexes
        )
        unique = dict.fromkeys(itertools.chain.from_iterable(labels))
        return pd.Index(list(unique), name=name, dtype=first.dtype)
    joined = first
    for index in indexes[1:]:
        joined = (
            joined.intersection(index, sort=False)
            if join_policy == "inner"
            else joined.union(index, sort=False)
        )
    return joined


def _is_text_index(index: pd.Index) -> bool:
    """Return whether an index contains only nonmissing text labels.

    Args:
        index: Index to inspect.

    Returns:
        :data:`True` for text without missing labels, and for an empty index of
        object dtype.

    Examples:
        >>> _is_text_index(pd.Index(["G1", "G2"]))
        True
        >>> _is_text_index(pd.Index(["G1", None]))
        False
        >>> _is_text_index(pd.Index([1, 2]))
        False
    """
    if isinstance(index.dtype, pd.StringDtype):
        # Index.hasnans caches a mask on each input index.
        return not index.array.isna().any()
    return index.inferred_type in ("string", "empty")


def _has_duplicate_features(index: pd.Index) -> bool:
    """Check text IDs without retaining a lookup table for each project.

    Args:
        index: Feature index of one count table.

    Returns:
        :data:`True` if a label occurs more than once.

    Examples:
        >>> _has_duplicate_features(pd.Index(["G1", "G2", "G1"]))
        True
        >>> _has_duplicate_features(pd.Index([1, 2]))
        False
    """
    if _is_text_index(index):
        return len(index.array.unique()) != len(index)
    return not index.is_unique


def _reindex_count_frames(
    frames: Sequence[pd.DataFrame], index: pd.Index
) -> list[pd.DataFrame]:
    """Return each count table reindexed to ``index``, with zeros for new rows.

    Tables with text feature IDs in the junction loader's sparse layout
    are moved one at a time by :func:`_reindex_sparse_frame`. Pandas handles
    empty joins and other tables, including those whose index already equals
    ``index`` and whose storage can be reused.

    Note:
        Choosing the path costs ``O(F_p + C_p)`` per table, for ``F_p`` labels
        and ``C_p`` columns. The reindexing itself is described by
        :func:`_merge_count_frames`.

    Args:
        frames: Count tables whose indexes have no repeated labels.
        index: Target feature index.

    Returns:
        The reindexed tables, in input order.

    Examples:
        >>> first = pd.DataFrame({"S1": [1, 2]}, index=["G1", "G2"])
        >>> second = pd.DataFrame({"S2": [3]}, index=["G2"])
        >>> _reindex_count_frames([first, second], first.index)[1]
            S2
        G1   0
        G2   3
    """
    target_is_text = not index.empty and _is_text_index(index)
    return [
        (
            _reindex_sparse_frame(frame, index)
            if target_is_text
            and not frame.index.equals(index)
            and _is_loader_sparse_frame(frame)
            and _is_text_index(frame.index)
            else frame.reindex(index, fill_value=0)
        )
        for frame in frames
    ]


@functools.cache
def _loader_sparse_dtype(subtype: np.dtype[Any]) -> pd.SparseDtype:
    """Get the sparse dtype that this pandas version uses for junction counts.

    For float counts, pandas has used 0, NaN, and 0.0 depending on the
    version.

    Args:
        subtype: NumPy dtype of the stored values.

    Returns:
        The dtype of each column that ``DataFrame.sparse.from_spmatrix`` builds.
        Results are cached.

    Examples:
        >>> dtype = _loader_sparse_dtype(np.dtype(np.int64))
        >>> dtype.subtype, dtype.fill_value
        (dtype('int64'), 0)
    """
    empty = sparse.csc_matrix((0, 1), dtype=subtype)
    return pd.DataFrame.sparse.from_spmatrix(empty).dtypes.iloc[0]


def _is_loader_sparse_frame(frame: pd.DataFrame) -> bool:
    """Return whether a table uses the sparse layout of the junction loader.

    That layout is what ``DataFrame.sparse.from_spmatrix`` builds: every
    column has the same sparse dtype, with an int64 or float64 subtype, a
    zero fill value of the type ``from_spmatrix`` uses, and integer-kind
    storage. pandas keeps exactly that dtype when it reindexes such a column
    with ``fill_value=0``, so :func:`_reindex_sparse_frame` can rebuild the
    reindexed table with ``from_spmatrix`` and match it.
    Other subtypes are widened differently by different pandas versions.

    Note:
        ``O(C)`` for ``C`` columns; no stored value is read.

    Args:
        frame: Count table to inspect.

    Returns:
        :data:`True` for a table with at least one column, all in that
        layout.

    Examples:
        >>> matrix = sparse.csc_matrix(np.array([[1], [0]], dtype=np.int64))
        >>> counts = pd.DataFrame.sparse.from_spmatrix(matrix)
        >>> _is_loader_sparse_frame(counts)
        True
        >>> _is_loader_sparse_frame(counts.sparse.to_dense())
        False
    """
    if frame.shape[1] == 0:
        return False
    subtype = getattr(frame.dtypes.iloc[0], "subtype", None)
    if subtype not in _LOADER_SPARSE_SUBTYPES:
        return False
    expected = _loader_sparse_dtype(subtype)
    return expected.fill_value == 0 and all(
        column.dtype == expected
        and type(column.dtype.fill_value) is type(expected.fill_value)
        and column.array.kind == "integer"
        for _, column in frame.items()
    )


def _reindex_sparse_frame(frame: pd.DataFrame, index: pd.Index) -> pd.DataFrame:
    """Align a sparse junction count table to the joined feature index.

    Look up the target row of each source feature. For each sparse column,
    discard entries outside the join and explicit zeros, as pandas
    reindexing does. Collect the surviving entries in target row order.

    Note:
        A single hash table on the target index is shared by all tables.
        For one table, remapping and sorting the stored entries takes
        ``O(F + N + S)`` time for ``F`` source features, ``N`` stored values and
        ``S`` samples. Scratch space holds the feature lookup, the surviving
        entries and temporary arrays for one source column.

    Args:
        frame: A table in the junction loader's sparse layout.
        index: The joined index of text feature IDs.

    Returns:
        The table on the joined index, with zeros for new feature rows.

    Examples:
        >>> matrix = sparse.csc_matrix(np.array([[1], [2]], dtype=np.int64))
        >>> counts = pd.DataFrame.sparse.from_spmatrix(
        ...     matrix, index=["J1", "J2"], columns=["S1"]
        ... )
        >>> aligned = _reindex_sparse_frame(counts, pd.Index(["J2", "J3"]))
        >>> aligned.sparse.to_dense()
            S1
        J2   2
        J3   0
    """
    target_rows = index.get_indexer(frame.index)
    if len(index) <= np.iinfo(np.int32).max:
        target_rows = target_rows.astype(np.int32, copy=False)
    data, rows, indptr = [], [], [0]
    for _, column in frame.items():  # noqa: PERF102 - Yield sparse columns.
        array = column.array
        values = array.sp_values
        positions = target_rows[array.sp_index.indices]
        keep = (positions >= 0) & (values != 0)
        kept_rows = positions[keep]
        order = np.argsort(kept_rows, kind="stable")
        data.append(values[keep][order])
        rows.append(kept_rows[order])
        indptr.append(indptr[-1] + len(kept_rows))
    aligned = sparse.csc_matrix(
        (np.concatenate(data), np.concatenate(rows), indptr),
        shape=(len(index), frame.shape[1]),
    )
    result = pd.DataFrame.sparse.from_spmatrix(
        aligned, index=index, columns=frame.columns
    )
    return result.__finalize__(frame, method="reindex")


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


@dataclasses.dataclass(slots=True)
class R3ResourceBundle:
    """Container for a set of :class:`recount3.resource.R3Resource` objects.

    Bundles act as the primary orchestration primitive in this package.
    They keep track of a collection of resources and provide helpers for
    loading, filtering, project-aware workflows, and high-level
    operations such as stacking matrices or building BiocPy objects.

    A bundle may optionally be associated with a single project identity
    via the ``organism``, ``data_source``, and ``project`` attributes. If
    multiple projects are combined into one bundle, these attributes are
    left as :data:`None`.

    Attributes:
      resources: The list of resources contained in the bundle.
      organism: Optional organism identifier (for example, ``"human"`` or
        ``"mouse"``) when the bundle is project-scoped.
      data_source: Optional data source name (for example, ``"sra"``,
        ``"gtex"``, or ``"tcga"``) when the bundle is project-scoped.
      project: Optional study or project identifier (for example,
        ``"SRP009615"``) when the bundle is project-scoped.

    Examples:
        Discover a project's resources and select some of them. Neither step
        downloads anything:

        >>> import recount3 as r3
        >>> bundle = r3.R3ResourceBundle.discover(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> bundle.project
        'SRP009615'
        >>> counts = bundle.only_counts()
        >>> [res.description.genomic_unit for res in counts.resources]
        ['exon', 'gene', None]

        Collect resources by hand::

            bundle = r3.R3ResourceBundle(
                resources=r3.search_annotations(
                    organism="human",
                    genomic_unit=("gene", "exon"),
                    annotation_extension="G026",
                )
            )
            bundle.download(dest="annotations")
    """

    resources: list[r3_resource.R3Resource] = dataclasses.field(
        default_factory=list
    )
    organism: str | None = None
    data_source: str | None = None
    project: str | None = None
    _range_cache: Any = dataclasses.field(
        default=None, repr=False, compare=False
    )

    # -------------------------------------------------------------------
    # Construction and basic mutators
    # -------------------------------------------------------------------

    @classmethod
    def discover(
        cls,
        *,
        organism: r3_types.StringOrIterable,
        data_source: r3_types.StringOrIterable,
        project: r3_types.StringOrIterable,
        genomic_units: tuple[str, ...] = search._DEFAULT_GENOMIC_UNITS,
        annotations: r3_types.StringOrIterable = search._DEFAULT_ANNOTATIONS,
        junction_exts: tuple[str, ...] = search._DEFAULT_PROJECT_JUNCTIONS,
        junction_type: str = search._DEFAULT_JUNCTION_TYPE,
        include_metadata: bool = search._DEFAULT_INCLUDE_METADATA,
        include_bigwig: bool = search._DEFAULT_INCLUDE_BIGWIG,
        strict: bool = True,
        deduplicate: bool = True,
        config: r3_config.Config | None = None,
    ) -> R3ResourceBundle:
        """Discover resources for one or more projects and return a bundle.

        It can operate on a single ``(organism, data_source, project)``
        triple or on the Cartesian product of multiple values for each
        identifier.

        When discovery spans more than one project, the returned bundle
        will contain resources from all projects and the bundle-level
        ``organism``, ``data_source``, and ``project`` attributes will be
        left as :data:`None` to avoid misrepresenting the identity.

        Args:
          organism: Single organism name or iterable of names.
          data_source: Single data source or iterable of data sources.
          project: Single project identifier or iterable of identifiers.
          genomic_units: Gene expression feature levels to include; for
            example, ``("gene", "exon")``. Pass an empty tuple to leave out gene
            and exon counts and their annotations.
          annotations: Annotation selection; either ``"default"``,
            ``"all"``, a single annotation code, or an iterable of codes
            or labels understood by :func:`recount3.search.annotation_ext`.
            An iterator supplies the same selection to every project.
          junction_exts: Junction file extensions to include; typically
            ``("MM",)`` for junction counts, with ``"RR"`` and/or
            ``"ID"`` added for coordinates or IDs. Junction experiments with
            genomic ranges need ``("MM", "RR")``.
          junction_type: Junction type selector, such as ``"ALL"``.
          include_metadata: Whether to include the project metadata
            tables in the result: five for SRA and four for GTEx/TCGA.
          include_bigwig: Whether to include per-sample BigWig coverage
            resources. Listing the samples downloads the data source's sample
            index; discovery needs no download otherwise.
          strict: If :data:`True`, propagate errors for invalid inputs, and for
            missing projects when ``include_bigwig`` is set. Without BigWigs,
            discovery does not check that a project exists. If :data:`False`,
            attempts that fail validation are skipped.
          deduplicate: If :data:`True`, remove duplicated resources across
            discovered projects.
          config: Mirror and cache settings for discovery and loading.

        Returns:
          A new :class:`R3ResourceBundle` populated with discovered
          resources. When discovery covers exactly one
          ``(organism, data_source, project)`` triple, the resulting
          bundle's ``organism``, ``data_source``, and ``project``
          attributes are set accordingly.

        Raises:
          ValueError: If any of ``organism``, ``data_source``, or
            ``project`` evaluates to an empty collection after
            normalization, the organism is not supported, or validation fails
            and ``strict`` is :data:`True`.
          KeyError: If an identifier is an empty string and ``strict`` is
            :data:`True`.
          recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.
          recount3.errors.DownloadError: If ``include_bigwig`` is :data:`True`
            and the sample index cannot be retrieved.
          recount3.errors.LoadError: If ``include_bigwig`` is :data:`True` and
            the sample index cannot be parsed.

        Examples:
            Discover all default resources for a single project:

            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human",
            ...     data_source="sra",
            ...     project="SRP009615",
            ... )
            >>> len(bundle.resources)
            10

            Discover gene counts, their annotation and sample metadata across
            two projects. The annotation they share is listed once:

            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human",
            ...     data_source="sra",
            ...     project=["SRP009615", "SRP001558"],
            ...     genomic_units=("gene",),
            ...     junction_exts=(),
            ... )
            >>> len(bundle.resources)
            13
            >>> bundle.project is None
            True

            Include BigWig coverage files alongside counts::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
        """
        organism_values = search._normalize_to_tuple(organism)
        data_source_values = search._normalize_to_tuple(data_source)
        project_values = search._normalize_to_tuple(project)

        if not organism_values or not data_source_values or not project_values:
            raise ValueError(
                "Arguments 'organism', 'data_source', and 'project' must "
                "not be empty."
            )

        if annotations is not None and not isinstance(annotations, str):
            annotations = tuple(annotations)

        resources_list: list[r3_resource.R3Resource] = []
        identities: set[tuple[str, str, str]] = set()

        for org in organism_values:
            for src in data_source_values:
                for proj in project_values:
                    discovered = search.search_project_all(
                        organism=org,
                        data_source=src,
                        project=proj,
                        genomic_units=genomic_units,
                        annotations=annotations,
                        junction_extension=junction_exts,
                        junction_type=junction_type,
                        include_metadata=include_metadata,
                        include_bigwig=include_bigwig,
                        strict=strict,
                        deduplicate=deduplicate,
                        config=config,
                    )
                    if discovered:
                        resources_list.extend(discovered)
                        identities.add((org, src, proj))

        if deduplicate:
            unique: dict[tuple[str, str], r3_resource.R3Resource] = {}
            for res in resources_list:
                key = (res.url or "", res.description.url_path())
                if key not in unique:
                    unique[key] = res
            resources_list = list(unique.values())

        if len(identities) == 1:
            org, src, proj = next(iter(identities))
            return cls(
                resources=resources_list,
                organism=org,
                data_source=src,
                project=proj,
            )

        return cls(resources=resources_list)

    @classmethod
    def discover_collection(
        cls,
        *,
        collection: str,
        organism: str = "human",
        project: str | None = None,
        genomic_units: r3_types.StringOrIterable = (
            search._DEFAULT_GENOMIC_UNITS
        ),
        annotations: r3_types.StringOrIterable = search._DEFAULT_ANNOTATIONS,
        junction_exts: r3_types.StringOrIterable = (
            search._DEFAULT_COLLECTION_JUNCTIONS
        ),
        junction_type: str = search._DEFAULT_JUNCTION_TYPE,
        include_metadata: bool = search._DEFAULT_INCLUDE_METADATA,
        include_bigwig: bool = search._DEFAULT_INCLUDE_BIGWIG,
        config: r3_config.Config | None = None,
    ) -> R3ResourceBundle:
        """Discover resources for a collection and return a bundle.

        Discovery reads the membership table to locate the original study
        files and identify the samples used during experiment assembly.
        When only one project is selected, the bundle records its project
        identity as in :meth:`discover`.

        Args:
          collection: Collection name as listed by
            :func:`recount3.search.search_collections`.
          organism: Organism name, ``"human"`` or ``"mouse"``.
          project: Optional study identifier. By default, discover every
            project in the collection.
          genomic_units: Expression levels to include, ``"gene"`` or
            ``"exon"``.
          annotations: Annotation selection as in :meth:`discover`.
          junction_exts: Junction file extensions to include, such as
            ``("MM", "RR", "ID")``. Defaults to an empty tuple.
          junction_type: Junction type selector, such as ``"ALL"``.
          include_metadata: If :data:`True`, include study and custom
            metadata. The membership table is always included.
          include_bigwig: If :data:`True`, include per-sample BigWig
            coverage files for the selected collection members.
          config: Optional :class:`~recount3.config.Config` for the mirror
            and cache.

        Returns:
          A new :class:`R3ResourceBundle` with the discovered resources.

        Raises:
          KeyError: If ``collection`` is empty.
          ValueError: If the query is invalid, the collection membership is
            invalid, the requested project is absent, or the configuration
            disables caching, which reading the membership requires.
          recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.
          recount3.errors.DownloadError: If the membership table cannot be
            retrieved, for example because the collection does not exist.
          recount3.errors.LoadError: If the membership table cannot be parsed.

        Examples:
            Discover gene counts for one collection member study::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover_collection(
                    collection="geuvadis_smartseq",
                    project="ERP110066",
                    genomic_units=("gene",),
                )

            List the collections to choose from::

                for res in r3.search_collections(organism="human"):
                    print(res.description.collection)
        """
        resources = search.search_collection(
            collection=collection,
            organism=organism,
            project=project,
            genomic_units=genomic_units,
            annotations=annotations,
            junction_extension=junction_exts,
            junction_type=junction_type,
            include_metadata=include_metadata,
            include_bigwig=include_bigwig,
            config=config,
        )
        identities = {
            _selection._project_key(res)
            for res in resources
            if _selection._description_value(res, "project") is not None
        }
        if len(identities) == 1:
            organism, source, project = next(iter(identities))
            return cls(
                resources=resources,
                organism=organism,
                data_source=source,
                project=project,
            )
        return cls(resources=resources)

    def add(self, res: r3_resource.R3Resource) -> None:
        """Add a resource to the bundle.

        Args:
          res: The resource to append to :attr:`resources`.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle()
            >>> bundle.add(
            ...     r3.search_annotations(
            ...         organism="human",
            ...         genomic_unit="gene",
            ...         annotation_extension="G026",
            ...     )[0]
            ... )
            >>> len(bundle.resources)
            1
        """
        self.resources.append(res)

    def extend(
        self,
        resources_iter: Iterable[r3_resource.R3Resource],
    ) -> None:
        """Extend the bundle with additional resources.

        Args:
          resources_iter: Iterable of resources to add to the bundle. Resources
            already present are not removed or skipped.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle()
            >>> bundle.extend(
            ...     r3.search_annotations(
            ...         organism="human",
            ...         genomic_unit=("gene", "exon"),
            ...         annotation_extension="G026",
            ...     )
            ... )
            >>> len(bundle.resources)
            2
        """
        self.resources.extend(resources_iter)

    # -------------------------------------------------------------------
    # Loading and iteration
    # -------------------------------------------------------------------

    def load(
        self,
        *,
        strict: bool = True,
        force: bool = False,
    ) -> R3ResourceBundle:
        """Load all resources and cache their data on each instance.

        This method iterates over :attr:`resources` and calls
        :meth:`recount3.resource.R3Resource.load` on each one.
        It skips unpublished optional metadata for collection resources.

        Annotation files have no table form to load and raise
        :exc:`~recount3.errors.LoadError`. Leave them out with :meth:`filter`,
        or pass ``strict=False``. The experiment builders read them on their
        own.

        Args:
          strict: If :data:`True`, stop at the first exception and
            re-raise it. If :data:`False`, skip download, parsing and
            filesystem failures. Configuration and registry errors propagate.
          force: If :data:`True`, force a reload even when data is
            already cached on the resource.

        Returns:
          This :class:`R3ResourceBundle` instance, to enable chaining.

        Raises:
          recount3.errors.DownloadError: If a file cannot be retrieved and
            ``strict`` is :data:`True`.
          recount3.errors.LoadError: If a file cannot be parsed or its type
            cannot be loaded and ``strict`` is :data:`True`.
          OSError: If the cache cannot be accessed and ``strict`` is
              :data:`True`.
          ValueError: If the configuration disables caching, which loading
            requires.
          ImportError: If a BigWig resource is loaded without ``pyBigWig``, or
            the optional cache backend is unavailable.
          RuntimeError: If ``pyBigWig`` cannot open a BigWig file.
          recount3.errors.CacheError: If the shared cache registry fails.

        Examples:
            Load the counts and metadata of a project::

                bundle.filter(resource_type="annotations", invert=True).load()

            The data stay on the resources, which filtered bundles share::

                for res, data in bundle.only_counts().iter_loaded():
                    print(res.arcname, data.shape)
        """
        for res in self.resources:
            try:
                res.load(force=force)
            except (errors.DownloadError, errors.LoadError, OSError) as exc:
                if _selection._description_value(
                    res, "collection"
                ) is not None and res._is_unpublished_collection_metadata(exc):
                    logging.warning(
                        "Skipping unpublished metadata: %s", res.url
                    )
                elif strict:
                    raise
        return self

    def iter_loaded(
        self,
        *,
        resource_type: str | None = None,
        autoload: bool = False,
    ) -> Iterator[tuple[r3_resource.R3Resource, Any]]:
        """Yield ``(resource, data)`` pairs for resources with loaded data.

        When ``autoload`` is :data:`True`, resources that have not yet
        been loaded are passed through
        :meth:`~recount3.resource.R3Resource.load` before
        yielding. Download, parsing and filesystem failures skip that
        resource. Other exceptions propagate.

        Args:
          resource_type: Optional resource-type filter applied to
            ``res.description.resource_type``.
          autoload: If :data:`True`, automatically load resources that
            have not yet been loaded.

        Yields:
          Tuples of ``(resource, loaded_data)`` for each resource that
          matches the optional ``resource_type`` filter and either
          already has cached data or can be loaded successfully.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and an optional package
            that a resource needs is unavailable.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a BigWig file.
          recount3.errors.CacheError: If ``autoload`` is :data:`True` and the
            shared cache registry fails.

        Examples:
            Load and inspect each metadata table::

                for res, frame in bundle.iter_loaded(
                    resource_type="metadata_files", autoload=True
                ):
                    print(res.description.table_name, frame.shape)
        """
        for res in self.resources:
            if resource_type is not None:
                rtype = getattr(res.description, "resource_type", None)
                if rtype != resource_type:
                    continue

            if not res.is_loaded():
                if autoload:
                    try:
                        res.load()
                    except (errors.DownloadError, errors.LoadError, OSError):
                        continue
                else:
                    continue

            obj = res.get_loaded()
            if obj is not None:
                yield res, obj

    def iter_bigwig(
        self,
        *,
        autoload: bool = True,
    ) -> Iterator[tuple[r3_resource.R3Resource, _bigwig.BigWigFile]]:
        """Yield ``(resource, bigwig)`` pairs for BigWig resources.

        Files that cannot be downloaded are skipped, as in :meth:`iter_loaded`.
        Each yielded file stays open until it is closed.

        Args:
          autoload: If :data:`True`, automatically load BigWig resources
            that have not yet been loaded.

        Yields:
          Pairs of :class:`recount3.resource.R3Resource` and
          :class:`recount3.BigWigFile` objects.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and ``pyBigWig`` is not
            installed.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a file.

        Examples:
            Average the coverage of a region in every sample::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
                for res, bigwig in bundle.iter_bigwig():
                    with bigwig:
                        mean = bigwig.stats("chr1", 0, 1_000_000)
                    print(res.description.sample, mean)
        """
        for res, obj in self.iter_loaded(
            resource_type="bigwig_files",
            autoload=autoload,
        ):
            if isinstance(obj, _bigwig.BigWigFile):
                yield res, obj

    def get_loaded(
        self,
        *,
        resource_type: str | None = None,
        autoload: bool = False,
    ) -> list[Any]:
        """Return loaded data objects for resources in the bundle.

        Args:
          resource_type: Optional resource-type filter applied to
            ``res.description.resource_type``.
          autoload: If :data:`True`, automatically load any resources
            that are not yet loaded.

        Returns:
          A list of loaded data objects in bundle order. Resources without
          loaded data, including those that fail to load, are left out.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and an optional package
            that a resource needs is unavailable.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a BigWig file.
          recount3.errors.CacheError: If ``autoload`` is :data:`True` and the
            shared cache registry fails.

        Examples:
            ::

                frames = bundle.get_loaded(
                    resource_type="metadata_files", autoload=True
                )
                [frame.shape for frame in frames]
        """
        return [
            obj
            for _, obj in self.iter_loaded(
                resource_type=resource_type,
                autoload=autoload,
            )
        ]

    # -------------------------------------------------------------------
    # Filtering and predicates
    # -------------------------------------------------------------------

    def filter(
        self,
        *,
        resource_type: r3_types.FieldSpec | None = None,
        organism: r3_types.FieldSpec | None = None,
        data_source: r3_types.FieldSpec | None = None,
        genomic_unit: r3_types.FieldSpec | None = None,
        project: r3_types.FieldSpec | None = None,
        collection: r3_types.FieldSpec | None = None,
        sample: r3_types.FieldSpec | None = None,
        table_name: r3_types.FieldSpec | None = None,
        junction_type: r3_types.FieldSpec | None = None,
        annotation_extension: r3_types.FieldSpec | None = None,
        junction_extension: r3_types.FieldSpec | None = None,
        predicate: Callable[[r3_resource.R3Resource], bool] | None = None,
        invert: bool = False,
    ) -> R3ResourceBundle:
        """Return a new bundle containing resources that match criteria.

        Each keyword argument corresponds to an attribute on
        :class:`recount3._descriptions.R3ResourceDescription`. Values are
        interpreted using :func:`recount3.search.match_spec`, allowing
        simple values, iterables of values, or callables. Each iterable is
        read once and its values are matched against every resource.

        Args:
          resource_type: Resource type filter.
          organism: Organism filter.
          data_source: Data source filter.
          genomic_unit: Genomic unit filter.
          project: Project identifier filter.
          collection: Collection name filter.
          sample: Sample identifier filter.
          table_name: Metadata table name filter.
          junction_type: Junction type filter.
          annotation_extension: Annotation code filter.
          junction_extension: Junction extension filter.
          predicate: Optional callback that receives each resource and
            returns :data:`True` if it should be kept. If it raises an
            :exc:`Exception`, the resource counts as not matching. Exceptions
            from callables passed for the other filters propagate.
          invert: If :data:`True`, invert the final match decision.

        Returns:
          A new :class:`R3ResourceBundle` containing only the resources that
          match all supplied filters and the optional predicate, or only the
          others with ``invert``. It keeps the project identity and shares the
          resource objects, with any data they have loaded.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )

            Keep only gene-level resources, here the counts and their
            annotation:

            >>> len(bundle.filter(genomic_unit="gene").resources)
            2

            Keep gene or exon resources (iterable form):

            >>> len(bundle.filter(genomic_unit=["gene", "exon"]).resources)
            4

            Keep resources whose type contains "count" (callable form):

            >>> counts = bundle.filter(
            ...     resource_type=lambda name: "count" in (name or "")
            ... )
            >>> len(counts.resources)
            3

            Invert a filter to exclude metadata tables:

            >>> no_metadata = bundle.filter(
            ...     resource_type="metadata_files", invert=True
            ... )
            >>> len(no_metadata.resources)
            5
        """
        selected = _selection._filter_resources(
            self.resources,
            predicate=predicate,
            invert=invert,
            resource_type=resource_type,
            organism=organism,
            data_source=data_source,
            genomic_unit=genomic_unit,
            project=project,
            collection=collection,
            sample=sample,
            table_name=table_name,
            junction_type=junction_type,
            annotation_extension=annotation_extension,
            junction_extension=junction_extension,
        )
        return R3ResourceBundle(
            resources=selected,
            organism=self.organism,
            data_source=self.data_source,
            project=self.project,
        )

    def only_counts(self) -> R3ResourceBundle:
        """Return a bundle restricted to gene/exon or junction count files.

        Returns:
          A new :class:`R3ResourceBundle` containing only resources whose
          ``resource_type`` is ``"count_files_gene_or_exon"`` or
          ``"count_files_junctions"``.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> for res in bundle.only_counts().resources:
            ...     print(res.description.resource_type)
            count_files_gene_or_exon
            count_files_gene_or_exon
            count_files_junctions
        """
        return self.filter(
            resource_type=("count_files_gene_or_exon", "count_files_junctions")
        )

    def only_metadata(self) -> R3ResourceBundle:
        """Return a bundle restricted to metadata resources.

        Returns:
          A new :class:`R3ResourceBundle` with study and collection metadata.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> for res in bundle.only_metadata().resources:
            ...     print(res.description.table_name)
            recount_pred
            recount_project
            recount_qc
            recount_seq_qc
            sra
        """
        return self.filter(
            resource_type=("metadata_files", "collection_metadata")
        )

    def exclude_metadata(self) -> R3ResourceBundle:
        """Return a bundle with metadata resources removed.

        Returns:
          A new :class:`R3ResourceBundle` without study or collection metadata.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> len(bundle.resources), len(bundle.exclude_metadata().resources)
            (10, 5)
        """
        return self.filter(
            resource_type=("metadata_files", "collection_metadata"), invert=True
        )

    def where(
        self,
        predicate: Callable[[r3_resource.R3Resource], bool],
    ) -> R3ResourceBundle:
        """Predicate-based helper that forwards to :meth:`filter`.

        Args:
          predicate: Function that receives each resource and returns
            :data:`True` if it should be retained in the result. A resource for
            which it raises an :exc:`Exception` is dropped.

        Returns:
          A new :class:`R3ResourceBundle` with only resources for which
          ``predicate`` returned :data:`True`.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> tables = bundle.where(lambda res: ".MD." in res.arcname)
            >>> len(tables.resources)
            5
        """
        return self.filter(predicate=predicate)

    def counts(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only count-file resources.

        This is a convenience alias for :meth:`only_counts`.

        Returns:
          A new :class:`R3ResourceBundle` with gene/exon and junction count
          files.

        Examples:
            ::

                for res in bundle.counts().resources:
                    print(res.arcname)
        """
        return self.only_counts()

    def metadata(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only metadata resources.

        This is a convenience alias for :meth:`only_metadata`.

        Returns:
          A new :class:`R3ResourceBundle` with study and collection metadata.

        Examples:
            ::

                for res in bundle.metadata().resources:
                    print(res.description.table_name)
        """
        return self.only_metadata()

    def bigwigs(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only BigWig resources.

        Returns:
          A new :class:`R3ResourceBundle` containing only resources whose
          type is ``"bigwig_files"``.

        Examples:
            ::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
                len(bundle.bigwigs().resources)  # 12, one per sample
        """
        return self.filter(resource_type="bigwig_files")

    # -------------------------------------------------------------------
    # Project identity helpers
    # -------------------------------------------------------------------

    def _resolve_project_identity(
        self,
        organism: str | None,
        data_source: str | None,
        project: str | None,
    ) -> tuple[str, str, str]:
        """Resolve project identity from explicit arguments or attributes.

        Args:
          organism: Optional organism override.
          data_source: Optional data source override.
          project: Optional project override.

        Returns:
          A tuple ``(organism, data_source, project)``.

        Raises:
          ValueError: If any component of the identity is missing or if
            overrides conflict with the bundle's stored identity.

        Examples:
            >>> bundle = R3ResourceBundle(organism="human", data_source="sra")
            >>> bundle._resolve_project_identity(None, None, "SRP009615")
            ('human', 'sra', 'SRP009615')
            >>> bundle._resolve_project_identity(
            ...     "mouse", None, "SRP009615"
            ... )  # doctest: +ELLIPSIS
            Traceback (most recent call last):
                ...
            ValueError: Explicit 'organism' does not match the bundle's ...
        """
        resolved_organism = organism or self.organism
        resolved_data_source = data_source or self.data_source
        resolved_project = project or self.project

        if (
            not resolved_organism
            or not resolved_data_source
            or not resolved_project
        ):
            raise ValueError(
                "Project identity is incomplete. Provide explicit values for "
                "'organism', 'data_source', and 'project', or construct the "
                "bundle via 'R3ResourceBundle.discover' so the identity is "
                "recorded."
            )

        if (
            self.organism is not None
            and organism is not None
            and organism != self.organism
        ):
            raise ValueError(
                "Explicit 'organism' does not match the bundle's stored "
                f"organism: {organism!r} != {self.organism!r}."
            )

        if (
            self.data_source is not None
            and data_source is not None
            and data_source != self.data_source
        ):
            raise ValueError(
                "Explicit 'data_source' does not match the bundle's stored "
                f"data_source: {data_source!r} != {self.data_source!r}."
            )

        if (
            self.project is not None
            and project is not None
            and project != self.project
        ):
            raise ValueError(
                "Explicit 'project' does not match the bundle's stored "
                f"project: {project!r} != {self.project!r}."
            )

        return resolved_organism, resolved_data_source, resolved_project

    def samples(
        self,
        *,
        organism: str | None = None,
        data_source: str | None = None,
        project: str | None = None,
    ) -> list[str]:
        """Return the list of sample identifiers associated with a project.

        The default behavior uses the bundle's stored project identity, as
        recorded by :meth:`discover` or :meth:`discover_collection`. Explicit
        arguments can provide the identity for a bundle with multiple projects.
        For a collection-scoped project, look up its curated sample IDs.

        Args:
          organism: Optional organism identifier override.
          data_source: Optional data source override.
          project: Optional project identifier override.

        Returns:
          A sorted list of sample identifiers for the resolved project.

        Raises:
          ValueError: If the project identity is incomplete or conflicts with
            the bundle's, the project or collection membership cannot be
            validated, or the configuration disables caching.
          recount3.errors.ConfigurationError: If no resource of the project
            supplies a configuration and the environment settings are invalid.
          recount3.errors.DownloadError: If the sample index or membership table
            cannot be retrieved.
          recount3.errors.LoadError: If that table cannot be parsed.

        Examples:
            ::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                "SRR387777" in bundle.samples()  # True

            Name the project of a bundle that holds several::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project=["SRP009615", "SRP001558"],
                )
                samples = bundle.samples(
                    organism="human", data_source="sra", project="SRP001558"
                )
        """
        org, src, proj = self._resolve_project_identity(
            organism=organism,
            data_source=data_source,
            project=project,
        )
        by_project = _selection._group_by_project(self.resources)
        scopes = [
            (scope, scope.collection)
            for scope in by_project
            if scope[:3] == (org, src, proj) and scope.collection is not None
        ]
        unscoped = _selection._ProjectScope(org, src, proj, None, None)
        if scopes and unscoped not in by_project:
            sample_ids: set[str] = set()
            for scope, collection in scopes:
                collection_scope = scope._replace(source=None, project=None)
                tables = _selection._collection_tables(
                    by_project.get(collection_scope, ()), collection
                )
                members = search._collection_members(tables["recount_project"])
                matches = members["file_source"].eq(src) & members[
                    "project"
                ].eq(proj)
                sample_ids.update(members.loc[matches, "external_id"])
            return sorted(sample_ids)
        project_resources = by_project.get(unscoped)
        return search.samples_for_project(
            organism=org,
            data_source=src,
            project=proj,
            config=project_resources[0].config if project_resources else None,
        )

    # -------------------------------------------------------------------
    # Matrix stacking and BiocPy integration
    # -------------------------------------------------------------------

    def stack_count_matrices(
        self,
        *,
        join_policy: str = _DEFAULT_JOIN_POLICY,
        axis: int = 1,
        verify_integrity: bool = False,
        autoload: bool = True,
        compat: r3_types.CompatibilityMode = _DEFAULT_COMPATIBILITY,
    ) -> pd.DataFrame:
        """Concatenate count matrices (gene/exon or junction) as DataFrames.

        Every resource that :meth:`only_counts` selects is included. If the
        bundle has junction coordinates (``"RR"``) or sample IDs (``"ID"``),
        filter by ``junction_extension="MM"`` first. The matrices of several
        projects are joined by feature label; unlike the experiment builders,
        this method does not key junction rows by their coordinates.

        Args:
          join_policy: Join policy passed to :func:`pandas.concat`: ``"inner"``
            keeps shared features and ``"outer"`` keeps all of them. Features
            absent from a matrix have missing values, not zeros.
          axis: Concatenation axis passed to :func:`pandas.concat`. The default,
            1, places the samples of each matrix side by side.
          verify_integrity: If :data:`True`, raise when labels are not
            unique along the concatenation axis.
          autoload: If :data:`True`, load every selected count resource and
            stop if any load fails. If :data:`False`, stack only resources
            already loaded in memory.
          compat: Select the :data:`~recount3.types.CompatibilityMode` for
            validating the count resources before stacking.

        Returns:
          A :class:`pandas.DataFrame` containing the concatenated count
          matrices.

        Raises:
          recount3.errors.CompatibilityError: If incompatible count
            resources are mixed in a way that violates ``compat``.
          recount3.errors.DownloadError: If a count file cannot be retrieved.
          recount3.errors.LoadError: If a count file cannot be parsed.
          TypeError: If a loaded object is not a
            :class:`pandas.DataFrame`.
          ValueError: If no applicable resources are present, no loaded count
            matrices are found, ``compat`` or ``join_policy`` is unknown, labels
            repeat with ``verify_integrity``, or the configuration disables
            caching, which loading requires.

        Examples:
            Stack gene counts across all projects in the bundle::

                counts = bundle.filter(
                    resource_type="count_files_gene_or_exon",
                    genomic_unit="gene",
                ).stack_count_matrices()

            Require an identical feature space; fails if gene and exon are
            mixed (the annotation build is not constrained)::

                counts = bundle.filter(
                    resource_type="count_files_gene_or_exon",
                    genomic_unit="gene",
                ).stack_count_matrices(compat="feature")
        """
        wanted = {
            "count_files_gene_or_exon",
            "count_files_junctions",
        }
        count_resources = [
            res
            for res in self.resources
            if getattr(res.description, "resource_type", None) in wanted
        ]
        if not count_resources:
            raise ValueError(
                "No count-file resources available to stack in this bundle."
            )

        families: set[str] = set()
        features: set[str] = set()
        family_counts: dict[str, int] = {}

        for res in count_resources:
            try:
                family, feature_key = _selection._count_compat_keys(res)
            except ValueError:
                continue
            families.add(family)
            features.add(feature_key)
            family_counts[family] = family_counts.get(family, 0) + 1

        if compat not in get_args(r3_types.CompatibilityMode):
            raise ValueError(f"Unknown compat mode: {compat!r}")
        if compat == "family" and len(families) > 1:
            details = ", ".join(
                f"{name}={count}"
                for name, count in sorted(family_counts.items())
            )
            raise errors.CompatibilityError(
                "Incompatible count families selected for stacking. "
                f"Found families: {sorted(families)} ({details}). "
                "Stack gene/exon with gene/exon, and junctions with "
                "junctions. Hint: filter first, for example, "
                "bundle.filter("
                'resource_type="count_files_gene_or_exon") '
                "or bundle.filter("
                'resource_type="count_files_junctions").'
            )
        if compat == "feature" and len(features) > 1:
            examples = ", ".join(sorted(features))
            raise errors.CompatibilityError(
                "Feature-level incompatibility detected. All inputs "
                "must share the same feature key (for example, gene "
                "vs exon; junction subtype). Distinct feature keys "
                f"observed: {examples}. Hint: filter by 'genomic_unit' "
                "for gene/exon or by 'junction_type' / "
                "'junction_extension' for junctions."
            )

        data_frames: list[pd.DataFrame] = []
        for res in count_resources:
            if res.is_loaded():
                obj = res.get_loaded()
            elif autoload:
                obj = res.load()
            else:
                continue
            if not isinstance(obj, pd.DataFrame):
                raise TypeError(
                    f"Loaded object for resource {res.url!r} is not a "
                    "pandas.DataFrame instance."
                )
            data_frames.append(obj)

        if not data_frames:
            raise ValueError(
                "No loaded count matrices found. Try 'autoload=True' or call "
                "'bundle.load()' before stacking."
            )

        return pd.concat(
            data_frames,
            axis=axis,  # type: ignore[arg-type]
            join=join_policy,  # type: ignore[arg-type]
            verify_integrity=verify_integrity,
        )

    def _stack_counts_for(
        self,
        *,
        genomic_unit: str,
        join_policy: str = _DEFAULT_JOIN_POLICY,
        autoload: bool = True,
    ) -> pd.DataFrame:
        """Return a wide counts DataFrame for the requested feature family.

        This is a bundle-scoped helper used by the
        :class:`~summarizedexperiment.SummarizedExperiment` builders. It
        enforces appropriate compatibility within the gene/exon family or
        the junctions family.

        Steps

        1. Select the count matrices of the unit: gene or exon tables, or
           junction ``MM`` matrices, which must agree on organism and on
           annotation or junction format.
        2. Load each matrix if needed and validate it: unique, nonblank
           sample and feature IDs, and finite, nonnegative counts.
        3. Junction matrices from several projects number their rows
           independently, so each is relabeled with the coordinates of its
           own project's ``RR`` sidecar (see
           :func:`_ranges._junction_ranges`). The bundle is grouped by
           project once for that.
        4. Combine the tables with :func:`_merge_count_frames`.

        Note:
            Linear in the bundle and the counts: ``O(R)`` to select and group
            ``R`` resources, ``O(F * S)`` to validate dense tables of ``F``
            features and ``S`` samples (``O(N + F + S)`` for sparse tables
            with ``N`` stored values), plus the merge cost documented on
            :func:`_merge_count_frames`.

        Args:
            genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
            join_policy: ``"inner"`` intersects feature rows; ``"outer"``
                unions them and fills newly introduced rows with zero.
            autoload: If :data:`True`, load resources on demand. If
                :data:`False`, every selected count resource must already be
                loaded.

        Returns:
            A wide matrix of shape ``(features, samples)`` as a
            :class:`pandas.DataFrame`.

        Raises:
            ValueError: If required counts are absent, not loaded or invalid, or
                an argument is unsupported.
            TypeError: If loaded counts are not a DataFrame.
            recount3.errors.DownloadError: If counts cannot be retrieved.
            recount3.errors.LoadError: If counts cannot be parsed.
            recount3.errors.CompatibilityError: If feature spaces are
                incompatible.
            recount3.errors.RangesError: If multi-project junction coordinates
                are missing or ambiguous.

        Examples:
            ::

                counts = bundle._stack_counts_for(genomic_unit="gene")
                counts.shape  # (features, samples)
        """
        if join_policy not in ("inner", "outer"):
            raise ValueError("join_policy must be 'inner' or 'outer'.")
        unit = _selection._normalize_genomic_unit(genomic_unit)
        selected = _selection._counts_for_unit(self.resources, unit)
        if not selected:
            raise ValueError(
                "No count-file resources available for the requested "
                "genomic unit."
            )
        feature_key = (
            "junction_type" if unit == "junction" else "annotation_extension"
        )
        compatibility = {
            (
                _selection._description_value(res, "organism"),
                _selection._description_value(res, feature_key),
            )
            for res in selected
        }
        if len(compatibility) > 1:
            raise errors.CompatibilityError(
                "Selected counts have incompatible organisms, annotations "
                "or junction formats."
            )
        count_frames = []
        keyed_by_coordinates = unit == "junction" and len(selected) > 1
        resources_by_project = (
            _selection._group_by_project(self.resources)
            if keyed_by_coordinates
            else {}
        )
        for res in selected:
            if not res.is_loaded():
                if not autoload:
                    raise ValueError(
                        f"Count resource is not loaded: {res.url}. "
                        "Load it first or use autoload=True."
                    )
                res.load()
            counts = res.get_loaded()
            if not isinstance(counts, pd.DataFrame):
                raise TypeError(f"Loaded counts are not a DataFrame: {res.url}")
            if counts.columns.has_duplicates:
                raise ValueError(f"Duplicate sample identifiers in {res.url}")
            for names in (counts.index, counts.columns):
                if names.isna().any() or any(not str(x).strip() for x in names):
                    raise ValueError(
                        f"Missing feature or sample identifiers in {res.url}"
                    )
            _validate_count_frame(counts)
            counts = counts.copy(deep=False)
            counts.index = counts.index.map(str)
            counts.columns = counts.columns.map(str)
            if keyed_by_coordinates:
                ranges = _ranges._junction_ranges(
                    resources_by_project[_selection._project_scope(res)],
                    counts,
                    autoload=autoload,
                )
                counts.index = ranges.index
            count_frames.append(counts)
        return _merge_count_frames(count_frames, join_policy)

    def _prepare_experiment(
        self,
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
        2. Group the bundle by project in one pass
           (:func:`_selection._group_by_project`). Each project's group holds
           its selected counts, its metadata tables and, for junctions, its
           coordinate sidecars.
        3. For each project, in the order projects first appear: stack its
           counts (:meth:`_stack_counts_for`), merge and align its sample
           metadata (:func:`_sample_metadata._normalize_sample_metadata`),
           relabel samples by ``external_id`` where that is unambiguous, add
           BigWig URLs (:func:`_sample_metadata._add_bigwig_urls`), and, when
           junctions from several projects are combined, key the junction
           rows by coordinates (:func:`_ranges._junction_ranges`).
        4. Combine the projects' counts (:func:`_merge_count_frames`) and
           stack their sample metadata.
        5. Give repeated feature IDs unique row names, keeping the original
           IDs in ``feature_id``, and record the provenance. It names the
           annotation (``gencode_v26``) and its file code (``G026``)
           separately; both are None for junctions.

        Note:
            Selecting and grouping ``R`` resources takes ``O(R)``. The
            per-project costs are documented on the functions above. See
            :func:`_merge_count_frames` for the cost of the feature join and
            count alignment across projects.

        Args:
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
                    bundle._prepare_experiment(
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
            self.resources, unit, annotation_extension=annotation_extension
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
        resources_by_project = _selection._group_by_project(self.resources)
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
            group = R3ResourceBundle(selected_counts + related)
            used_resources.extend(group.resources)
            counts = group._stack_counts_for(
                genomic_unit=unit, join_policy=join_policy, autoload=autoload
            )
            column_data = _sample_metadata._normalize_sample_metadata(
                group.resources,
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
            column_data = _sample_metadata._add_bigwig_urls(
                group.resources, column_data
            )
            if unit == "junction" and len(keys) > 1:
                ranges = _ranges._junction_ranges(
                    group.resources, counts, autoload=autoload
                )
                counts.index = ranges.index
                range_frames.append(ranges)
            count_frames.append(counts)
            sample_frames.append(column_data)
        counts = _merge_count_frames(count_frames, join_policy)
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
        row_data = pd.DataFrame(
            {"feature_id": original_ids}, index=counts.index
        )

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
                    res.url
                    for res in used_resources
                    if isinstance(res.url, str)
                )
            ),
            "metadata_columns": column_data.attrs[
                "recount3_metadata_provenance"
            ],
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
            ranges = ranges.loc[~ranges.index.duplicated()].reindex(
                counts.index
            )
        return counts, row_data, column_data, ranges, metadata

    def to_summarized_experiment(
        self,
        *,
        genomic_unit: str,
        annotation_extension: str | None = None,
        assay_name: str = _DEFAULT_ASSAY_NAME,
        join_policy: str = _DEFAULT_JOIN_POLICY,
        metadata_join: str = _DEFAULT_METADATA_JOIN,
        autoload: bool = True,
    ) -> summarizedexperiment.SummarizedExperiment:
        """Build a BiocPy :class:`SummarizedExperiment` from this bundle.

        This method stacks compatible count matrices, merges available
        sample metadata, and constructs a BiocPy
        :class:`SummarizedExperiment` using the public, validated
        :mod:`summarizedexperiment` constructor.
        Sparse count inputs remain sparse in the assay.

        Note:
            Selecting and grouping ``R`` resources takes ``O(R)``. With
            recount3's bounded number of metadata tables per project, the
            work outside the feature index join is linear in the input and
            output sizes for dense counts and junction-loader sparse counts
            with matching text index dtypes. Building the outer join on text
            feature IDs of one dtype takes ``O(L)`` for ``L`` input labels.
            The default inner join can sort ``k`` matched positions at each
            pairwise intersection to preserve feature order, adding up to
            ``O(k log k)`` per intersection. See :func:`_merge_count_frames`
            for other count layouts.

        Args:
          genomic_unit: Genomic unit to summarize: ``"gene"``,
            ``"exon"``, or ``"junction"``.
          annotation_extension: Optional annotation code for gene or
            exon summarizations (for example, ``"G026"``). When provided
            and ``genomic_unit`` is gene or exon, only count resources
            with matching annotation are used. Required when the bundle holds
            counts for several annotations.
          assay_name: Count assay name. The default ``"raw_counts"`` becomes
            ``"counts"`` for junction experiments.
          join_policy: ``"inner"`` intersects feature rows; ``"outer"``
            unions them and fills only newly introduced rows with zero.
          metadata_join: ``"inner"`` selects the intersection of nonempty
            metadata tables within each project. ``"outer"`` retains all count
            samples. Collection experiments limit both joins to members.
          autoload: If :data:`True`, load resources when needed. If False,
            count and metadata resources must already be loaded.

        Returns:
          A BiocPy :class:`SummarizedExperiment` instance.

        Raises:
          ImportError: If BiocPy packages are not installed.
          ValueError: If counts, sample mappings, dimensions, or join policies
            are invalid, no selected counts are available, required resources
            are not loaded and ``autoload`` is :data:`False`, or the
            configuration disables caching.
          recount3.errors.CompatibilityError: If selected resources or feature
            identities cannot be combined unambiguously.
          recount3.errors.RangesError: If multi-project junction sidecars cannot
            supply valid coordinate identities.
          recount3.errors.LoadError: If counts or metadata fail to parse.
          recount3.errors.DownloadError: If required resource retrieval fails.
          TypeError: If loaded counts or metadata are not DataFrames, or the
            :class:`SummarizedExperiment` constructor rejects input types.

        Examples:
            ::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                experiment = bundle.to_summarized_experiment(
                    genomic_unit="gene"
                )
                experiment.assay("raw_counts").shape  # (features, samples)
                experiment.column_data.column_names  # Metadata fields

            Combine two studies, keeping every feature of either::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project=["SRP009615", "SRP001558"],
                    genomic_units=("gene",),
                )
                experiment = bundle.to_summarized_experiment(
                    genomic_unit="gene", join_policy="outer"
                )
                experiment.metadata["project"]  # ["SRP009615", "SRP001558"]
        """
        counts, row_data, column_data, _, metadata = self._prepare_experiment(
            experiment_type="se",
            genomic_unit=genomic_unit,
            annotation_extension=annotation_extension,
            join_policy=join_policy,
            metadata_join=metadata_join,
            autoload=autoload,
        )
        return _construct_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            assay_name=_default_assay_name(
                _selection._normalize_genomic_unit(genomic_unit), assay_name
            ),
            metadata=metadata,
        )

    def to_ranged_summarized_experiment(
        self,
        *,
        genomic_unit: str,
        annotation_extension: str | None = None,
        prefer_rr_junction_coordinates: bool = True,
        assay_name: str = _DEFAULT_ASSAY_NAME,
        join_policy: str = _DEFAULT_JOIN_POLICY,
        metadata_join: str = _DEFAULT_METADATA_JOIN,
        autoload: bool = True,
        allow_fallback_to_se: bool = False,
    ) -> (
        summarizedexperiment.RangedSummarizedExperiment
        | summarizedexperiment.SummarizedExperiment
    ):
        """Build a BiocPy :class:`RangedSummarizedExperiment` when possible.

        For ``"gene"`` and ``"exon"`` genomic units, row ranges are
        derived from a matching GTF(.gz) annotation resource. For
        ``"junction"``, this method prefers an RR table (junction
        coordinates) when available.

        A range source may be missing, fail to download or parse, or fail
        to match the counts. For gene and exon annotation mismatches,
        check that ``annotation_extension`` matches the counts.
        When ranges cannot be resolved and ``allow_fallback_to_se`` is
        :data:`True`, a plain :class:`SummarizedExperiment` is returned
        instead.

        Note:
            The costs of :meth:`to_summarized_experiment`, plus the ranges:
            for genes and exons ``O(L + G * K)`` to parse an annotation of
            ``G`` rows, ``L`` characters of attributes and ``K`` attribute
            keys, then ``O((G + F) * K)`` to align it to ``F`` features; for
            junctions ``O(F)`` per coordinate sidecar. A repeated build from
            the same bundle and annotation reuses the aligned ranges.
            Parsing the annotation's attributes, one row at a time in Python,
            dominates an exon build because exon annotations are large.

        Args:
          genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
          annotation_extension: Annotation code for gene/exon
            assays, if desired.
          prefer_rr_junction_coordinates: Whether to use RR sidecars for
            junction ranges. Junction ranges require these sidecars;
            disabling this option raises a range error or uses an explicitly
            enabled SE fallback. Ignored for gene/exon experiments.
          assay_name: Count assay name. The default ``"raw_counts"`` becomes
            ``"counts"`` for junction experiments.
          join_policy: ``"inner"`` intersects features across projects;
            ``"outer"`` unions them and inserts zeros only for structurally
            absent features.
          metadata_join: ``"inner"`` intersects nonempty metadata tables
            within each project. ``"outer"`` retains all count
            samples. Collection experiments limit both joins to members.
            This is independent of the feature ``join_policy``.
          autoload: Whether to download and load resources as needed. With
            :data:`False`, counts and metadata must already be loaded and
            range files must be cached locally; no resources are retrieved.
          allow_fallback_to_se: If :data:`True`, return a plain
            :class:`SummarizedExperiment` instead of raising when genomic
            ranges cannot be derived. That object carries no genomic
            ranges, so anything requiring a
            :class:`RangedSummarizedExperiment` -- range queries, overlap
            operations, coordinate-based subsetting -- will not work on
            it. It only changes what is returned on failure: it does not
            retry a failed retrieval and does not repair a mismatched
            annotation. Failures in count or sample preparation, including
            multi-project junction alignment, always propagate.

        Returns:
          A :class:`RangedSummarizedExperiment` instance, or a plain
          :class:`SummarizedExperiment` when ``allow_fallback_to_se`` is
          :data:`True` and ranges are unavailable.

        Raises:
          ImportError: If BiocPy packages are not installed.
          ValueError: If counts, sample mappings, dimensions, or join policies
            are invalid, no selected counts are available, required resources
            are not loaded and ``autoload`` is :data:`False`, or the
            configuration disables caching.
          recount3.errors.CompatibilityError: If selected resources or feature
            identities cannot be combined unambiguously, or several annotations
            match the counts.
          recount3.errors.MissingRangesError: If no usable source of ranges
            is selected and ranges are required.
          recount3.errors.RangesRetrievalError: If the annotation or sidecar
            cannot be retrieved and ranges are required.
          recount3.errors.RangesParseError: If the annotation or sidecar
            is malformed and ranges are required.
          recount3.errors.RangesCoverageError: If the ranges do not match
            the counted features and ranges are required.
          recount3.errors.RangesError: The base class of the four range errors
            above. Multi-project junction alignment can raise them even with
            fallback enabled.
          recount3.errors.LoadError: If counts or metadata fail to parse.
          recount3.errors.DownloadError: If retrieval fails during count or
            metadata preparation.
          TypeError: If loaded counts or metadata are not DataFrames, or the
            :class:`RangedSummarizedExperiment` constructor rejects input types.

        Examples:
            Attach the matching annotation's gene ranges::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                rse = bundle.to_ranged_summarized_experiment(
                    genomic_unit="gene"
                )
                rse.row_ranges.seqnames[:3]
                rse.row_data.column_names  # Includes GTF attributes

            Junction ranges need the RR sidecar, which must be asked for::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    genomic_units=(),
                    junction_exts=("MM", "RR"),
                )
                rse = bundle.to_ranged_summarized_experiment(
                    genomic_unit="junction"
                )
                rse.row_names[0]  # Such as "chr1:14830-14969:-"
        """
        unit = _selection._normalize_genomic_unit(genomic_unit)
        counts, row_data, column_data, ranges, metadata = (
            self._prepare_experiment(
                experiment_type="se" if allow_fallback_to_se else "rse",
                genomic_unit=unit,
                annotation_extension=annotation_extension,
                join_policy=join_policy,
                metadata_join=metadata_join,
                autoload=autoload,
            )
        )
        try:
            if unit in {"gene", "exon"}:
                annotation = metadata["annotation_extension"]
                annotations = self.resources
                if isinstance(metadata["organism"], str):
                    annotations = _selection._filter_resources(
                        annotations, organism=metadata["organism"]
                    )
                selected = _selection._select_gtf_resource_for_unit(
                    annotations,
                    genomic_unit=unit,
                    annotation_extension=annotation,
                    autoload=autoload,
                )
                if selected is None:
                    raise errors.MissingRangesError(
                        "No matching annotation resource is available."
                    )
                with _ranges._range_file_errors("annotation"):
                    path = selected.ensure_cached(download=autoload)
                if selected.url not in metadata["resource_urls"]:
                    metadata["resource_urls"].append(selected.url)
                self._range_cache = _ranges._annotation_ranges(
                    path,
                    genomic_unit=unit,
                    feature_ids=row_data["feature_id"],
                    index=counts.index,
                    cached=self._range_cache,
                )
                ranges = self._range_cache[1]
                if (
                    ranges[["seqnames", "starts", "ends", "strand"]]
                    .isna()
                    .any()
                    .any()
                ):
                    raise errors.RangesCoverageError(
                        "Annotation does not contain ranges for all "
                        "count feature IDs."
                    )
            elif prefer_rr_junction_coordinates:
                if ranges is None:
                    ranges = _ranges._junction_ranges(
                        self.resources, counts, autoload=autoload
                    )
                    original = list(row_data["feature_id"])
                    counts.index = ranges.index
                    row_data = pd.DataFrame(
                        {"feature_id": list(ranges.index), "mm_row": original},
                        index=ranges.index,
                    )
            else:
                raise errors.MissingRangesError(
                    "prefer_rr_junction_coordinates is False; junction "
                    "ranges require RR coordinates."
                )
        except errors.RangesError as exc:
            reason = _ranges._classify_ranges_failure(
                exc,
                source=(
                    _ranges._RR_SOURCE if unit == "junction" else "annotation"
                ),
            )
            if not allow_fallback_to_se:
                raise type(exc)(
                    f"Could not derive genomic ranges: {reason}. "
                    "Pass allow_fallback_to_se=True to receive a plain "
                    "SummarizedExperiment with no genomic ranges; this neither "
                    "retries retrieval nor repairs a mismatched annotation."
                ) from (exc.__cause__ or exc)
            logging.warning(
                "Falling back to a plain SummarizedExperiment with no "
                "genomic ranges: %s (%s)",
                reason,
                exc,
            )
            metadata["ranges_error"] = str(exc)
            return _construct_summarized_experiment(
                counts=counts,
                row_data=row_data,
                column_data=column_data,
                assay_name=_default_assay_name(unit, assay_name),
                metadata=metadata,
            )

        extra = ranges.drop(
            columns=["seqnames", "starts", "ends", "strand", "feature_id"],
            errors="ignore",
        )
        row_data = row_data.join(extra)
        return _construct_ranged_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            ranges=ranges,
            assay_name=_default_assay_name(unit, assay_name),
            metadata=metadata,
        )

    def download(
        self,
        *,
        dest: r3_types.StrPath = ".",
        overwrite: bool = False,
        cache: r3_types.CacheMode = r3_config._DEFAULT_CACHE_MODE,
        max_workers: int = r3_config._DEFAULT_DOWNLOAD_THREADS,
    ) -> None:
        """Download all resources in the bundle to a local destination.

        This method is a convenience wrapper around
        :meth:`recount3.resource.R3Resource.download` for each contained
        resource. Downloading is I/O-bound, so by default the resources are
        fetched concurrently using a pool of worker threads (the same
        mechanism the ``recount3 download`` CLI command uses). For more
        advanced workflows (per-resource event logs, JSONL progress) prefer
        the command-line interface, ``recount3 download``.

        Concurrency is safe because per-resource downloads are coordinated by
        locks keyed by canonical cache destination and per-path locks for
        ``.zip`` archives within one process. Files are materialized
        atomically. These locks do not coordinate processes.
        ``create_rse()`` does not call this method automatically; prefetch
        explicitly to use worker threads before construction.
        See :mod:`recount3.resource` for refresh and failure semantics.
        Unpublished metadata files are skipped when downloading collections.

        Args:
          dest: Destination directory or ``.zip`` path, as a string or any
            :class:`os.PathLike` object such as :class:`pathlib.Path`. When a
            directory is provided, each resource is materialized as a separate
            file under that directory. When a path ending in ``.zip`` is
            provided, resources are written into that archive.
          overwrite: If :data:`True`, replace existing files in directory
            mode. By default, preserve them even when caching is disabled.
          cache: Cache behavior: ``"enable"``, ``"disable"``, or
            ``"update"`` as defined by :data:`recount3.types.CacheMode`.
          max_workers: Maximum number of parallel download threads. Values
            ``<= 1`` download sequentially. The effective worker count is
            also capped at the number of resources in the bundle.

        Raises:
          ValueError: If the cache mode is unknown, or ``dest`` has an
            unsupported format.
          ImportError: If the optional cache backend is selected and
              unavailable.
          recount3.errors.ConfigurationError: If a configured chunk size is
            not positive.
          recount3.errors.DownloadError: If a transfer fails after retries, or
            an existing ``.zip`` destination is not a valid archive.
          recount3.errors.CacheError: If the shared cache registry fails.
          OSError: If the cache or destination cannot be accessed or written.
            With several workers, the first failure is raised after the other
            downloads finish.

        Examples:
            Download a project's counts and metadata into a directory::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                tables = bundle.filter(
                    resource_type="annotations", invert=True
                )
                tables.download(dest="SRP009615")

            Write everything into one archive::

                bundle.download(dest="SRP009615.zip")
        """
        resources = self.resources

        def download_resource(res: r3_resource.R3Resource) -> None:
            """Download one resource, skipping unpublished collection metadata.

            Args:
                res: Resource to download with the enclosing call's options.

            Raises:
                recount3.errors.DownloadError: If a published file cannot be
                    transferred.
                OSError: If the cache or destination cannot be accessed.
            """
            try:
                res.download(path=dest, cache_mode=cache, overwrite=overwrite)
            except (errors.DownloadError, OSError) as exc:
                if not res._is_unpublished_collection_metadata(exc):
                    raise
                logging.warning("Skipping unpublished metadata: %s", res.url)

        if max_workers <= 1 or len(resources) <= 1:
            for res in resources:
                download_resource(res)
            return

        workers = min(max_workers, len(resources))
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(download_resource, res) for res in resources]
            for fut in concurrent.futures.as_completed(futures):
                fut.result()  # re-raise the first download error, if any
