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
"""Sample metadata for the count matrices of a bundle.

A project publishes several metadata tables with overlapping identifiers.
These helpers standardize their key columns, prefix the other columns with
their table of origin, merge the tables of each project, and align the result
to the samples of a count matrix. They also add custom collection metadata
and the BigWig URL of each sample.
"""

from __future__ import annotations

from collections.abc import Sequence
import functools
import logging
from typing import Any

import numpy as np
import pandas as pd

from recount3 import _metadata
from recount3 import _selection
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search

_METADATA_MERGE_KEYS = ("rail_id", "external_id", "study")
_METADATA_KEY_SYNONYMS = {
    # Backwards-compatibility with older recount3 metadata.
    "study_acc": "study",
    "run_acc": "external_id",
    "run_accession": "external_id",
    "run": "external_id",
}


def _ensure_unique_columns(
    frame: pd.DataFrame,
    *,
    empty_prefix: str = "col",
) -> pd.DataFrame:
    """Return a copy with unique, non-empty string column names.

    Many recount3 metadata tables share column names (for example,
    ``external_id``) and concatenation can introduce duplicates.
    :class:`~biocframe.BiocFrame` drops duplicated names, which then breaks
    downstream validation. This
    helper ensures that:

    * All column names are strings (``None`` and NaN become empty strings).
    * Empty names are replaced by ``{empty_prefix}``.
    * Duplicates are suffixed as ``name__2``, ``name__3``, and so on.

    Args:
      frame: Input :class:`pandas.DataFrame` whose columns may contain
        duplicates or empty names.
      empty_prefix: Base name used when an empty, ``None``, or NaN column
        name is encountered.

    Returns:
      A copy of ``frame`` with deduplicated, non-empty column names.

    Note:
        ``O(M)`` amortized for ``M`` columns; the column data is not copied.
        A base name's suffix counter only ever increases, so the suffixes
        skipped because a name is taken are bounded by ``M`` in all.

    Examples:
        >>> frame = pd.DataFrame([[1, 2, 3]], columns=["study", "study", ""])
        >>> _ensure_unique_columns(frame).columns.tolist()
        ['study', 'study__2', 'col']
    """
    out = frame.copy(deep=False)
    raw_cols = [("" if pd.isna(c) else str(c)) for c in out.columns]
    counts: dict[str, int] = {}
    reserved = {name or empty_prefix for name in raw_cols}
    new_cols: list[str] = []

    for name in raw_cols:
        base = name or empty_prefix
        n = counts.get(base, 0) + 1
        candidate = base if n == 1 else f"{base}__{n}"
        while n > 1 and candidate in reserved:
            n += 1
            candidate = f"{base}__{n}"
        counts[base] = n
        reserved.add(candidate)
        new_cols.append(candidate)

    out.columns = new_cols
    return out


def _standardize_metadata_frame(frame: pd.DataFrame) -> pd.DataFrame:
    """Standardize metadata column names and key fields.

    This function normalizes column names to lower-case strings, applies a small
    set of known backwards-compatible key renames, and ensures the standard key
    columns exist.

    The merge keys are rendered as text so that tables can be joined on them
    regardless of how each file's columns were typed. That text form is
    produced by :func:`recount3._metadata.canonical_identifier_series` rather
    than by a plain cast, because a numeric identifier parsed as ``int64``
    in one table and ``float64`` in another would otherwise stringify to
    ``"123488"`` and ``"123488.0"`` and fail to join.

    Args:
      frame: Raw metadata table.

    Returns:
      A copy of ``frame`` with standardized columns. A key column that is
      absent, also under its older name, is added with missing values.

    Note:
        ``O(S * M)`` for ``S`` rows and ``M`` columns, the cost of the copy;
        the key columns are canonicalized in ``O(S)`` each.

    Examples:
        >>> frame = pd.DataFrame({"Run_acc": ["SRR1"], "rail_id": [123488.0]})
        >>> frame = _standardize_metadata_frame(frame)
        >>> frame.columns.tolist()
        ['external_id', 'rail_id', 'study']
        >>> frame["rail_id"].tolist()
        ['123488']
    """
    out = frame.copy()
    out.columns = [str(col).strip().lower() for col in out.columns]

    rename = {
        old: new
        for old, new in _METADATA_KEY_SYNONYMS.items()
        if old in out.columns and new not in out.columns
    }
    if rename:
        out = out.rename(columns=rename)

    for key in _METADATA_MERGE_KEYS:
        if key not in out.columns:
            out[key] = pd.NA

    for key in _METADATA_MERGE_KEYS:
        out[key] = _metadata.canonical_identifier_series(out[key])

    return out


def _metadata_origin(res: r3_resource.R3Resource) -> str:
    """Return a stable origin prefix for a metadata resource.

    Args:
      res: A metadata resource.

    Returns:
      The lowercase table name, or the resource type of a resource without
      one, used to namespace the resource's non-key columns.

    Examples:
        >>> res = search.search_metadata_files(
        ...     organism="human",
        ...     data_source="sra",
        ...     table_name="recount_qc",
        ...     project="SRP009615",
        ... )[0]
        >>> _metadata_origin(res)
        'recount_qc'
    """
    desc = res.description
    origin = getattr(desc, "table_name", None) or getattr(
        desc, "resource_type", None
    )
    if not origin:
        origin = "metadata"
    return str(origin).strip().lower()


def _load_optional_metadata(
    res: r3_resource.R3Resource,
    *,
    autoload: bool,
) -> pd.DataFrame | None:
    """Load one metadata table, tolerating one that was never published.

    recount3 does not publish every metadata table for every project, and a
    mirror can be missing one. R treats that as expected rather than fatal:
    ``file_retrieve()`` warns and yields ``NA`` for a URL it cannot reach,
    and ``read_metadata()`` drops the ``NA`` entries before merging, so the
    experiment is still built from the tables that do exist. This helper
    applies the same rule, so one absent table no longer costs the caller
    the whole experiment.

    Parse errors propagate. For collections, only a confirmed missing file
    is skipped, matching the behavior of bundle and CLI downloads.

    Args:
      res: The metadata resource to load.
      autoload: Whether an unloaded resource may be fetched. With
        :data:`False`, an unloaded resource is an error unless an earlier
        load confirmed that the optional file was absent.

    Returns:
      The parsed table, or :data:`None` when the resource could not be
      retrieved and should be dropped.

    Raises:
      ValueError: If the resource is not loaded and ``autoload`` is
        :data:`False`, or the configuration disables caching.
      TypeError: If the loaded object is not a :class:`pandas.DataFrame`.
      recount3.errors.LoadError: If the retrieved file cannot be parsed.
      recount3.errors.DownloadError: If a collection's table cannot be
        retrieved for a reason other than a missing file.
      OSError: If the cache cannot be accessed.

    Examples:
        ::

            res = bundle.only_metadata().resources[0]
            frame = _load_optional_metadata(res, autoload=True)
            if frame is None:
                print("Not published for this project")
    """
    collection_scoped = (
        _selection._description_value(res, "collection") is not None
    )
    if not res.is_loaded():
        if not autoload:
            if collection_scoped and res._unpublished_metadata:
                return None
            raise ValueError(f"Metadata resource is not loaded: {res.url}")
        try:
            res.load()
        except (errors.DownloadError, OSError) as exc:
            optional_failure = (
                res._is_unpublished_collection_metadata(exc)
                if collection_scoped
                else isinstance(exc, errors.DownloadError)
            )
            if not optional_failure:
                raise
            logging.warning(
                "Dropping metadata table that could not be retrieved: %s",
                res.url,
            )
            return None
    frame = res.get_loaded()
    if not isinstance(frame, pd.DataFrame):
        raise TypeError(f"Metadata resource is not a DataFrame: {res.url}")
    return frame


def _namespace_metadata_columns(
    frame: pd.DataFrame,
    *,
    origin: str,
    keys: Sequence[str] = _METADATA_MERGE_KEYS,
) -> tuple[pd.DataFrame, dict[str, tuple[str, str]]]:
    """Prefix non-key columns with their table name and a dot.

    Args:
      frame: Standardized metadata table.
      origin: Prefix string (e.g. ``"recount_qc"``).
      keys: Column names to leave unmodified.

    Returns:
      A tuple ``(namespaced, provenance)`` where ``provenance`` maps new column
      names to ``(origin, original_name)``.

    Examples:
        >>> frame = pd.DataFrame({"external_id": ["SRR1"], "avg_len": [100]})
        >>> frame, provenance = _namespace_metadata_columns(
        ...     frame, origin="recount_seq_qc"
        ... )
        >>> frame.columns.tolist()
        ['external_id', 'recount_seq_qc.avg_len']
        >>> provenance
        {'recount_seq_qc.avg_len': ('recount_seq_qc', 'avg_len')}
    """
    provenance: dict[str, tuple[str, str]] = {}
    rename: dict[str, str] = {}

    for col in frame.columns:
        if col in keys:
            continue
        new_name = f"{origin}{_metadata._NAMESPACE_SEPARATOR}{col}"
        rename[col] = new_name
        provenance[new_name] = (origin, col)

    out = frame.rename(columns=rename)
    out = _ensure_unique_columns(out, empty_prefix="col")
    return out, provenance


def _collection_metadata_by_project(
    membership: r3_resource.R3Resource,
    custom: r3_resource.R3Resource | None,
    *,
    autoload: bool,
) -> dict[tuple[str, str], pd.DataFrame]:
    """Attach custom fields to collection members grouped by project.

    Every member keeps its row. Members that the custom table does not describe
    have missing custom fields.

    Args:
        membership: The collection's ``recount_project`` table.
        custom: The collection's ``custom`` table, or None if the bundle has
            none. An empty or unpublished table adds no fields.
        autoload: Whether to load tables that are not already in memory.

    Returns:
        A mapping from ``(data_source, project)`` to the sample keys and custom
        fields of the project's members, in membership order.

    Raises:
        ValueError: If the membership table is invalid, sample keys repeat in
            either table, custom rows lack a key, or a table is not loaded and
            ``autoload`` is False.
        TypeError: If the loaded custom table is not a DataFrame.
        recount3.errors.DownloadError: If a published table cannot be retrieved.
        recount3.errors.LoadError: If a table cannot be parsed.

    Examples:
        ::

            bundle = r3.R3ResourceBundle.discover_collection(
                collection=r3.search_collections()[0].description.collection,
                genomic_units=("gene",),
            )
            tables = {
                res.description.table_name: res
                for res in bundle.filter(
                    resource_type="collection_metadata"
                ).resources
            }
            members = _collection_metadata_by_project(
                tables["recount_project"], tables.get("custom"), autoload=True
            )
            members["sra", "SRP009615"].shape  # (members, 3 + custom fields)
    """
    members = search._collection_members(membership, autoload=autoload)
    keys = list(_METADATA_MERGE_KEYS)
    metadata = members[keys]
    if metadata.duplicated(keys).any():
        raise ValueError(f"Duplicate collection sample keys: {membership.url}")
    if custom is not None:
        frame = _load_optional_metadata(custom, autoload=autoload)
        if frame is not None and not frame.empty:
            frame = _standardize_metadata_frame(frame)
            for key in keys:
                frame[key] = frame[key].str.strip()
            if frame[keys].fillna("").eq("").any().any():
                raise ValueError(f"Missing custom metadata keys: {custom.url}")
            metadata = metadata.merge(
                frame, on=keys, how="left", sort=False, validate="one_to_one"
            )
    return {
        (str(source), str(project)): metadata.iloc[positions]
        for (source, project), positions in members.groupby(
            ["file_source", "project"], sort=False
        ).indices.items()
    }


def _outer_merge_metadata_frames(
    frames: Sequence[pd.DataFrame],
    *,
    keys: Sequence[str] = _METADATA_MERGE_KEYS,
) -> pd.DataFrame:
    """Outer-merge metadata frames on a fixed set of key columns.

    Args:
        frames: Metadata tables that all contain ``keys``. Other column names
            should be distinct; pandas suffixes shared ones with ``_x`` and
            ``_y``.
        keys: Key columns to join on.

    Returns:
        One table with the rows of every input, where fields that a table did
        not supply are missing. No input gives an empty table of the key
        columns, and a single input is returned as is.

    Raises:
        KeyError: If a table lacks a key column.

    Examples:
        >>> first = pd.DataFrame({"external_id": ["S1", "S2"], "n": ["7", "9"]})
        >>> second = pd.DataFrame({"external_id": ["S2"], "title": ["K562"]})
        >>> _outer_merge_metadata_frames([first, second], keys=["external_id"])
          external_id  n title
        0          S1  7   NaN
        1          S2  9  K562
    """
    if not frames:
        return pd.DataFrame(columns=list(keys))

    def merge_two(left: pd.DataFrame, right: pd.DataFrame) -> pd.DataFrame:
        """Outer-merge two tables on the enclosing function's keys.

        Args:
            left: Tables merged so far.
            right: Next table.

        Returns:
            The merged table.
        """
        return left.merge(right, on=list(keys), how="outer")

    return functools.reduce(merge_two, frames)


def _choose_alignment_key(
    *,
    sample_ids: Sequence[str],
    merged: pd.DataFrame,
) -> str:
    """Choose the metadata column that best matches the assay sample IDs.

    Args:
        sample_ids: Sample identifiers of the count columns, as text.
        merged: Sample metadata with an ``external_id`` or ``rail_id`` column,
            or both.

    Returns:
        The column that matches the most samples. ``"external_id"`` wins ties
        and is also the answer when neither column exists.

    Examples:
        >>> merged = pd.DataFrame({"external_id": ["SRR1"], "rail_id": ["201"]})
        >>> _choose_alignment_key(sample_ids=["201"], merged=merged)
        'rail_id'
        >>> _choose_alignment_key(sample_ids=["SRR1"], merged=merged)
        'external_id'
    """
    candidates = ("external_id", "rail_id")
    sample_set = set(sample_ids)

    best_key = "external_id"
    best_matches = -1
    for key in candidates:
        if key not in merged.columns:
            continue
        matches = merged[key].astype("string").isin(sample_set).sum()
        if matches > best_matches:
            best_matches = int(matches)
            best_key = key
    return best_key


def _collapse_rows_by_key(frame: pd.DataFrame, *, key: str) -> pd.DataFrame:
    """Collapse duplicated keys, keeping the first non-null per column.

    Args:
        frame: Table that may repeat a key.
        key: Column that identifies a row.

    Returns:
        A table with one row per key, in first-seen order, and ``key`` as its
        first column. Rows with a missing key are collapsed together. A frame
        without the column is returned as is.

    Examples:
        >>> frame = pd.DataFrame(
        ...     {"run": ["S1", "S1", "S2"], "tissue": [None, "blood", "liver"]}
        ... )
        >>> _collapse_rows_by_key(frame, key="run")
          run tissue
        0  S1  blood
        1  S2  liver
    """
    if key not in frame.columns:
        return frame

    def first_non_null(values: pd.Series) -> Any:
        """Return the first nonmissing value of one column within a group.

        Args:
            values: The group's values in row order.

        Returns:
            The first nonmissing value, or :data:`pandas.NA` if there is none.
        """
        non_null = values.dropna()
        if non_null.empty:
            return pd.NA
        return non_null.iloc[0]

    return (
        frame.groupby(key, dropna=False, sort=False)
        .aggregate(first_non_null)
        .reset_index()
    )


def _maybe_relabel_counts_columns_to_external_id(
    counts: pd.DataFrame,
    samples: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Relabel count columns and sample metadata with verified external IDs.

    Args:
        counts: Feature-by-sample counts whose columns match the metadata
            row order.
        samples: Sample metadata with an optional ``external_id`` column.

    Returns:
        Count and metadata frames with matching external-ID labels. The inputs
        are returned unchanged if IDs are absent, incomplete, duplicated, or
        already match. Relabeling shares count storage without modifying it.

    Examples:
        >>> counts = pd.DataFrame({"201": [5], "202": [7]}, index=["G1"])
        >>> samples = pd.DataFrame(
        ...     {"external_id": ["SRR1", "SRR2"]}, index=["201", "202"]
        ... )
        >>> counts, samples = _maybe_relabel_counts_columns_to_external_id(
        ...     counts, samples
        ... )
        >>> counts
            SRR1  SRR2
        G1     5     7
        >>> samples.index.tolist()
        ['SRR1', 'SRR2']
    """
    if "external_id" not in samples.columns:
        return counts, samples

    external_ids = list(samples["external_id"].astype("string"))
    if len(external_ids) != len(counts.columns):
        return counts, samples

    missing_external_id = any(
        val is pd.NA or val is None or str(val).strip() == ""
        for val in external_ids
    )
    if missing_external_id:
        return counts, samples

    external_ids_str = [str(x) for x in external_ids]
    if len(set(external_ids_str)) != len(external_ids_str):
        return counts, samples

    current_ids = [str(c) for c in counts.columns]
    if current_ids == external_ids_str:
        return counts, samples

    renamed_counts = counts.copy(deep=False)
    renamed_counts.columns = external_ids_str

    renamed_samples = samples.copy()
    renamed_samples.index = external_ids_str
    renamed_samples["external_id"] = external_ids_str

    return renamed_counts, renamed_samples


def _row_values(frame: pd.DataFrame, label: Any) -> Sequence[Any]:
    """Return one column's values as :meth:`pandas.DataFrame.iterrows` gives.

    Sample-level loops need two or three metadata columns, and reading them
    through ``iterrows()`` builds a full row of every column for every sample.
    This returns the same values for one column at the cost of that column.

    ``iterrows()`` converts each row to the dtype all columns share: float
    for an all-numeric frame, object once any column holds text or another
    extension type. A value can therefore differ in type from the column's
    own, for example an integer sample ID read as ``12.0``.

    Steps

    1. A missing column reads as ``None`` for every row, as ``row.get`` does.
    2. A one-column frame converts its column with that column's own default,
       as ``iterrows()`` does for a single column.
    3. Otherwise the shared dtype depends on the column dtypes. Convert an
       empty slice to find that dtype, then cast the requested column. For
       categoricals in object rows, cast the category values directly so a
       missing category does not promote integer values to floats.

    Note:
        ``O(S + M)`` for ``S`` rows and ``M`` columns: ``O(M)`` to find the
        shared dtype and ``O(S)`` to convert the column. ``iterrows()`` costs
        ``O(S * M)``.

    Args:
        frame: Frame with unique column labels.
        label: Column to read.

    Returns:
        One value per row, or ``None`` per row when the column is absent.

    Examples:
        >>> numeric = pd.DataFrame({"external_id": [11, 12], "auc": [1.5, 2.0]})
        >>> _row_values(numeric, "external_id").tolist()
        [11.0, 12.0]
        >>> _row_values(numeric.assign(study="SRP1"), "external_id").tolist()
        [11, 12]
        >>> _row_values(numeric, "study")
        [None, None]
    """
    if label not in frame.columns:
        return [None] * len(frame)
    column = frame[label]
    dtype = None if frame.shape[1] == 1 else frame.iloc[:0].to_numpy().dtype
    if dtype == np.dtype(object) and isinstance(
        column.dtype, pd.CategoricalDtype
    ):
        return column.array.astype(object)
    return column.to_numpy(dtype=dtype)


def _normalize_sample_metadata(
    resources: Sequence[r3_resource.R3Resource],
    *,
    sample_ids: Sequence[str],
    metadata_join: str,
    autoload: bool = True,
    collection_metadata: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Merge metadata within each project and align it to count samples.

    Tables that are empty, or that recount3 never published for this
    project, are dropped with a warning as long as one usable table
    remains, matching R's ``read_metadata()``. External and rail
    identifiers must define consistent sample mappings.

    Steps

    1. Load each metadata table, standardize its key columns
       (``rail_id``, ``external_id``, ``study``), prefix every other
       column with the table's name, and group the tables by project.
    2. Within each project, check that ``rail_id`` and ``external_id``
       map one to one, then merge the tables on the key columns with
       ``metadata_join``.
    3. Stack the projects and index every row by both of its
       identifiers, so a count sample may be named by either. An
       identifier naming two rows is ambiguous; the first one met,
       row by row and ``external_id`` before ``rail_id``, is reported.
    4. Pick the rows of the requested samples in their order. For a
       collection, sort by the sample keys using numeric ``rail_id``
       values to match R's ``merge()`` order. An inner join requires every
       metadata row to match a count sample, and at least one row to
       remain. Outside collections, an outer join also keeps samples
       without metadata and fills ``external_id`` with the count sample
       ID.

    Note:
        ``O(T * S * M)`` for ``T`` tables per project (at most five in
        recount3), ``S`` samples and ``M`` metadata columns, because each
        merge copies the columns merged so far; for recount3's bounded
        ``T`` that is the ``O(S * M)`` size of the output. The identifier
        index of step 3 reads only the two identifier columns, ``O(S)``,
        where reading whole rows would cost ``O(S * M)``.

    Args:
        resources: Resources whose metadata tables to merge. Other resource
            types are ignored.
        sample_ids: Count sample identifiers in the desired output order.
        metadata_join: ``"inner"`` intersects nonempty tables per project;
            ``"outer"`` retains every count sample with missing metadata
            where no match exists.
        autoload: Whether to load metadata resources that are not already
            in memory.
        collection_metadata: Member keys and custom fields for the
            current project. Both join modes are limited to these keys.

    Returns:
        Metadata indexed by selected count sample IDs, with namespaced
        columns and column provenance in ``attrs``. Without metadata
        resources, only an ``external_id`` column for all requested samples.

    Raises:
        ValueError: If the join policy is invalid, every supplied table was
            empty or unretrievable, identifiers conflict, table columns
            overlap, required samples are absent, unloaded resources
            cannot be autoloaded, or the configuration disables caching.
        TypeError: If a loaded metadata resource is not a DataFrame.
        recount3.errors.LoadError: If a retrieved metadata table cannot be
            parsed.
        recount3.errors.DownloadError: If a collection's table cannot be
            retrieved for a reason other than a missing file.
        OSError: If the cache cannot be accessed.

    Examples:
        Without metadata resources, the result has the sample IDs alone:

        >>> _normalize_sample_metadata(
        ...     [], sample_ids=["SRR1"], metadata_join="inner"
        ... )
             external_id
        SRR1        SRR1

        Otherwise the merged tables follow the order of the count samples::

            samples = _normalize_sample_metadata(
                bundle.resources,
                sample_ids=["SRR387778", "SRR387777"],
                metadata_join="inner",
            )
            samples["recount_qc.star.average_mapped_length"]
    """
    if metadata_join not in ("inner", "outer"):
        raise ValueError("metadata_join must be 'inner' or 'outer'.")
    sample_ids = [str(x) for x in sample_ids]
    groups = {}
    provenance = {}
    project_metadata = _selection._filter_resources(
        resources, resource_type="metadata_files"
    )
    for res in project_metadata:
        frame = _load_optional_metadata(res, autoload=autoload)
        if frame is None:
            continue
        if len(frame) == 0:
            logging.warning("Dropping empty metadata table %s", res.url)
            continue
        frame = _standardize_metadata_frame(frame)
        frame, origin = _namespace_metadata_columns(
            frame, origin=_metadata_origin(res)
        )
        provenance.update(origin)
        if frame.duplicated(list(_METADATA_MERGE_KEYS)).any():
            raise ValueError(f"Duplicate sample metadata keys in {res.url}")
        groups.setdefault(_selection._project_key(res), []).append(frame)
    if collection_metadata is not None:
        collection_metadata, origin = _namespace_metadata_columns(
            collection_metadata, origin="custom"
        )
        provenance.update(origin)
    if not groups and collection_metadata is None:
        result = pd.DataFrame({"external_id": sample_ids}, index=sample_ids)
        if project_metadata:
            raise ValueError(
                "Every metadata table in this bundle was empty or could "
                "not be retrieved, so no sample metadata is available. "
                "Earlier warnings name each table that was dropped."
            )
        return result
    merged_groups = []
    for frames in groups.values():
        identity_frames = (
            frames
            if collection_metadata is None
            else [*frames, collection_metadata]
        )
        identities = pd.concat(
            [f[list(_METADATA_MERGE_KEYS)] for f in identity_frames]
        ).drop_duplicates()
        for key, other in (
            ("rail_id", "external_id"),
            ("external_id", "rail_id"),
        ):
            if (
                identities.dropna(subset=[key, other])  # noqa: PD101
                .groupby(key)[other]
                .nunique()
                > 1
            ).any():
                raise ValueError(
                    f"Conflicting {key}/{other} mappings in metadata."
                )
        merged = frames[0]
        for frame in frames[1:]:
            overlap = set(merged.columns).intersection(frame.columns) - set(
                _METADATA_MERGE_KEYS
            )
            if overlap:
                raise ValueError(
                    f"Repeated metadata table columns: {sorted(overlap)}"
                )
            merged = merged.merge(
                frame,
                on=list(_METADATA_MERGE_KEYS),
                how=metadata_join,
                sort=False,
                validate="one_to_one",
            )
        merged_groups.append(merged)
    if merged_groups:
        merged = pd.concat(merged_groups, ignore_index=True)
        if collection_metadata is not None:
            merged = merged.merge(
                collection_metadata,
                on=list(_METADATA_MERGE_KEYS),
                how="inner" if metadata_join == "inner" else "right",
                sort=False,
                validate="one_to_one",
            )
    else:
        merged = collection_metadata
    if collection_metadata is not None:
        merged = merged.sort_values(
            list(_METADATA_MERGE_KEYS),
            key=lambda values: (
                pd.to_numeric(values) if values.name == "rail_id" else values
            ),
        ).reset_index(drop=True)
    lookup = {}
    for position, *identifiers in zip(
        merged.index,
        _row_values(merged, "external_id"),
        _row_values(merged, "rail_id"),
        strict=True,
    ):
        for value in identifiers:
            if pd.notna(value):
                name = str(value)
                if name in lookup and lookup[name] != position:
                    raise ValueError(
                        f"Ambiguous sample identifier {name!r} in metadata."
                    )
                lookup[name] = position
    keep_unmatched = metadata_join == "outer" and collection_metadata is None
    if not keep_unmatched:
        represented = {lookup[name] for name in sample_ids if name in lookup}
        if len(represented) != len(merged):
            raise ValueError(
                "Metadata contains samples missing from the counts matrix."
            )
        if sample_ids and not represented:
            raise ValueError(
                "No count sample matched the merged sample metadata. "
                "The metadata tables for this project share no "
                f"{'/'.join(_METADATA_MERGE_KEYS)} rows, so the inner "
                "join produced no samples. Check that the tables "
                "describe the same samples, or pass "
                "metadata_join='outer' to keep every count sample and "
                "leave the unmatched metadata missing."
            )
    selected = [name for name in sample_ids if name in lookup or keep_unmatched]
    if collection_metadata is not None:
        selected.sort(key=lookup.__getitem__)
    positions = [lookup.get(name, -1) for name in selected]
    aligned = merged.reindex(positions).copy()
    aligned.index = selected
    missing = aligned["external_id"].isna()
    if missing.any():
        if not keep_unmatched:
            raise ValueError(
                "Matched metadata rows have missing external_id values."
            )
        aligned.loc[missing, "external_id"] = pd.Series(
            selected, index=selected
        )[missing]
    aligned.attrs["recount3_metadata_provenance"] = provenance
    return aligned


def _add_bigwig_urls(
    resources: Sequence[r3_resource.R3Resource],
    samples: pd.DataFrame,
) -> pd.DataFrame:
    """Add a ``BigWigURL`` column to sample metadata.

    For each sample (identified by ``external_id`` in ``samples``), this
    function constructs the recount3 mirror URL for its BigWig coverage file
    by matching each sample's ``study`` to a count resource. A bundle with
    only one project supplies the project identity when ``study`` is absent.
    Study bundles use sample ``file_source`` metadata when available.
    Collection bundles use the source resolved from membership during
    discovery. Each resource's configuration supplies the mirror base URL.

    Steps

    The first two steps run once per bundle. The remaining steps run
    for each sample.

    1. The count resources are the candidates. The first candidate of each
       project is indexed by project ID, and a bundle whose candidates all
       belong to one project designates that project's first candidate as
       the fallback for samples whose study matches none.
    2. The ``study`` and ``external_id`` columns are read as
       :func:`_row_values`, which gives the values ``iterrows()`` gives.
    3. Takes the candidate of its study, else the fallback. A sample with
       no candidate, or with a missing or blank ``external_id``, gets no
       URL.
    4. Uses the first column whose name ends in ``file_source``, located
       the first time a sample needs it, to override the data source with
       the last path component of a text value: ``"s3://bucket/gtex/"``
       becomes ``"gtex"``.
    5. Gets the URL of its BigWig file, from the candidate's configuration
       or the default one, or no URL if organism, source or project is
       missing.

    For example, with count resources for ``SRP001`` and ``SRP002``::

        study   external_id  ->  BigWigURL
        SRP002  SRR2             .../sra/base_sums/02/SRP002/R2/
                                 sra.base_sums.SRP002_SRR2.ALL.bw
        SRP009  SRR9             missing (no resource; two projects)
        SRP001  ""               missing (blank sample ID)

    Raises:
        ValueError: If a sample's organism or data source is not supported.
        recount3.errors.ConfigurationError: If a resource has no
            configuration and the environment settings are invalid.

    Note:
        ``O(R + M + S)`` interpreted steps plus one ``O(S * M)`` block copy
        of ``samples``, for ``R`` resources, ``M`` metadata columns and
        ``S`` samples. Reading rows with ``iterrows()`` and scanning the
        candidates and columns again for every sample would take
        ``O(S * (M + R))`` interpreted steps.

    Args:
        resources: Resources whose count files identify the projects. Other
            resource types are ignored.
        samples: Sample metadata DataFrame with an ``external_id`` column
            and unique column labels.

    Returns:
        A copy of ``samples`` with a ``BigWigURL`` column appended. If
        the necessary resource attributes cannot be inferred, the affected
        samples have a missing value.

    Examples:
        >>> resources = search.search_project_all(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> samples = pd.DataFrame({"external_id": ["SRR387777", ""]})
        >>> urls = _add_bigwig_urls(resources, samples)["BigWigURL"]
        >>> urls[0].rsplit("/", 1)[-1]
        'sra.base_sums.SRP009615_SRR387777.ALL.bw'
        >>> urls.isna().tolist()
        [False, True]
    """
    out = samples.copy()
    count_types = {"count_files_gene_or_exon", "count_files_junctions"}
    candidates = [
        res
        for res in resources
        if getattr(res.description, "resource_type", None) in count_types
    ]
    first_by_project: dict[str | None, r3_resource.R3Resource] = {}
    for res in candidates:
        first_by_project.setdefault(
            _selection._description_value(res, "project"), res
        )
    only_project = (
        candidates[0]
        if len({_selection._project_key(res) for res in candidates}) == 1
        else None
    )
    default_config = functools.cache(r3_config.default_config)
    source_values: Sequence[Any] | None = None
    urls = []
    for position, (study, external) in enumerate(
        zip(
            _row_values(out, "study"),
            _row_values(out, "external_id"),
            strict=True,
        )
    ):
        res = None
        if candidates and pd.notna(study):
            res = first_by_project.get(str(study))
        if res is None:
            res = only_project
        if res is None or pd.isna(external) or not str(external).strip():
            urls.append(None)
            continue
        org, source, project = _selection._project_key(res)
        if _selection._description_value(res, "collection") is None:
            if source_values is None:
                source_fields = [
                    c for c in out.columns if c.lower().endswith("file_source")
                ]
                source_values = (
                    _row_values(out, source_fields[0])
                    if source_fields
                    else [None] * len(out)
                )
            if isinstance(source_values[position], str):
                source = source_values[position].rstrip("/").rsplit("/", 1)[-1]
        if not all((org, source, project)):
            urls.append(None)
            continue
        urls.append(
            r3_resource.build_url(
                "bigwig_files",
                organism=org,
                data_source=source,
                project=project,
                sample=str(external),
                config=res.config or default_config(),
            )
        )
    out["BigWigURL"] = urls
    return out
