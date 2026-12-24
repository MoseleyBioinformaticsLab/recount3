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
"""Loading, validation, and stacking of count matrices.

:func:`_stack_counts_for` prepares the counts of one genomic unit for an
experiment. It validates every matrix, keys junctions from several projects by
their coordinates, and joins the features with :func:`_merge_count_frames`,
which keeps sparse tables sparse. :func:`_stack_count_matrices` implements the
more general :meth:`recount3.bundle.R3ResourceBundle.stack_count_matrices`,
which concatenates tables with pandas and does not interpret their features.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
import functools
import itertools
from typing import Any, get_args

import numpy as np
import pandas as pd
from scipy import sparse

from recount3 import _ranges
from recount3 import _selection
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import types as r3_types

_LOADER_SPARSE_SUBTYPES = (np.dtype(np.int64), np.dtype(np.float64))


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


def _stack_counts_for(
    resources: Sequence[r3_resource.R3Resource],
    *,
    genomic_unit: str,
    join_policy: str,
    autoload: bool = True,
) -> pd.DataFrame:
    """Return a wide counts DataFrame for the requested feature family.

    The :class:`~summarizedexperiment.SummarizedExperiment` builders use
    this helper. It enforces appropriate compatibility within the gene/exon
    family or the junctions family.

    Steps

    1. Select the count matrices of the unit: gene or exon tables, or
       junction ``MM`` matrices, which must agree on organism and on
       annotation or junction format.
    2. Load each matrix if needed and validate it: unique, nonblank
       sample and feature IDs, and finite, nonnegative counts.
    3. Junction matrices from several projects number their rows
       independently, so each is relabeled with the coordinates of its
       own project's ``RR`` sidecar (see
       :func:`_ranges._junction_ranges`). The resources are grouped by
       project once for that.
    4. Combine the tables with :func:`_merge_count_frames`.

    Note:
        Linear in the resources and the counts: ``O(R)`` to select and group
        ``R`` resources, ``O(F * S)`` to validate dense tables of ``F``
        features and ``S`` samples (``O(N + F + S)`` for sparse tables
        with ``N`` stored values), plus the merge cost documented on
        :func:`_merge_count_frames`.

    Args:
        resources: Resources with the count matrices and, for junctions of
            several projects, their coordinate sidecars.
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

            counts = _stack_counts_for(
                bundle.resources, genomic_unit="gene", join_policy="inner"
            )
            counts.shape  # (features, samples)
    """
    if join_policy not in ("inner", "outer"):
        raise ValueError("join_policy must be 'inner' or 'outer'.")
    unit = _selection._normalize_genomic_unit(genomic_unit)
    selected = _selection._counts_for_unit(resources, unit)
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
        _selection._group_by_project(resources) if keyed_by_coordinates else {}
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


def _stack_count_matrices(
    resources: Iterable[r3_resource.R3Resource],
    *,
    join_policy: str,
    axis: int,
    verify_integrity: bool,
    autoload: bool,
    compat: r3_types.CompatibilityMode,
) -> pd.DataFrame:
    """Concatenate every count matrix in a sequence of resources.

    Args:
        resources: Resources to stack. Those that are not count files are
            ignored.
        join_policy: Join policy passed to :func:`pandas.concat`.
        axis: Concatenation axis passed to :func:`pandas.concat`.
        verify_integrity: Whether to raise when labels repeat along the axis.
        autoload: Whether to load the resources that are not in memory.
            Otherwise they are left out.
        compat: Which count resources may be combined.

    Returns:
        The concatenated count matrices.

    Raises:
        recount3.errors.CompatibilityError: If the resources violate
            ``compat``.
        recount3.errors.DownloadError: If a count file cannot be retrieved.
        recount3.errors.LoadError: If a count file cannot be parsed.
        TypeError: If a loaded object is not a DataFrame.
        ValueError: If there are no count files, none is loaded, an option is
            unknown, labels repeat with ``verify_integrity``, or the
            configuration disables caching.

    Examples:
        ::

            counts = _stack_count_matrices(
                bundle.only_counts().resources,
                join_policy="inner",
                axis=1,
                verify_integrity=False,
                autoload=True,
                compat="feature",
            )
    """
    wanted = {
        "count_files_gene_or_exon",
        "count_files_junctions",
    }
    count_resources = [
        res
        for res in resources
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
            f"{name}={count}" for name, count in sorted(family_counts.items())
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
