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
"""Read counts, expression normalization, and scaling for BiocPy experiments.

The functions in this module operate on BiocPy experiments or sample metadata:

* :func:`compute_read_counts`: convert coverage-sum counts to approximate
  read counts using average mapped read length.
* :func:`compute_cpm`: compute counts per million or log2 counts per million
  for gene, exon, or junction assays.
* :func:`compute_tpm`: compute Transcripts Per Million from an RSE with
  genomic ranges (uses ``bp_length`` when present, otherwise range widths).
* :func:`compute_fpkm`: normalize counts by feature length and library size.
* :func:`compute_fpkm_uq`: normalize counts by feature length and
  upper-quartile-adjusted library sizes.
* :func:`compute_scale_factors`: compute per-sample AUC- or
  mapped-reads-based scale factors.
* :func:`transform_counts`: apply scale factors to a count matrix.
* :func:`is_paired_end`: infer paired-end status from sample metadata.

Typical usage example::

  import recount3 as r3

  rse = r3.create_rse(
      project="SRP009615",
      organism="human",
      annotation_label="gencode_v26",
  )
  sf = r3.compute.compute_scale_factors(rse)  # inspect per-sample factors
  scaled = r3.compute.transform_counts(rse, by="auc")

Note:
    Functions working on BiocPy experiments need the ``biocpy`` extra.
    See :ref:`recount3-dependencies` for installation and platform requirements.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
import functools
import logging
import numbers
import sys
from typing import Any, TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy import sparse

from recount3 import _metadata
from recount3 import _optional

if TYPE_CHECKING:  # pragma: no cover
    from numpy.typing import NDArray
    import summarizedexperiment  # type: ignore[import-not-found]


_AUC_COLUMN = "recount_qc.bc_auc.all_reads_all_bases"
_MAPPED_READS_COLUMN = "recount_qc.star.all_mapped_reads"
_AVG_MAPPED_READ_LENGTH_COLUMN = "recount_qc.star.average_mapped_length"
_AVG_READ_LENGTH_COLUMN = "recount_seq_qc.avg_len"
_DEFAULT_TARGET_READ_COUNT = 4e7
_DEFAULT_TARGET_READ_LENGTH_BP = 100
_REAL_DTYPE_KINDS = "biuf"


def _resolve_counts_assay_name(
    se_like: Any,
    *,
    preferred_assay_name: str = "raw_counts",
    fallback_assay_name: str = "counts",
) -> str:
    """Resolve the assay name that carries the recount3 coverage-sum matrix.

    Prefers ``preferred_assay_name`` when present; otherwise falls back to
    ``fallback_assay_name`` with a warning for backwards compatibility.

    Args:
        se_like: Experiment with an ``assay_names`` attribute.
        preferred_assay_name: Assay to use when present.
        fallback_assay_name: Legacy assay to use otherwise. An empty string
            leaves it out of the error message.

    Returns:
        The name of the assay to read.

    Raises:
        ValueError: If the object has neither assay.

    Examples:
        >>> import types
        >>> experiment = types.SimpleNamespace(
        ...     assay_names=["raw_counts", "tpm"]
        ... )
        >>> _resolve_counts_assay_name(experiment)
        'raw_counts'
    """
    assay_names = getattr(se_like, "assay_names", None)
    if assay_names and preferred_assay_name in assay_names:
        return preferred_assay_name
    if assay_names and fallback_assay_name in assay_names:
        logging.warning(
            "Assay %r not found; falling back to legacy assay %r. "
            "Rebuild the object with assay_name=%r to silence this warning.",
            preferred_assay_name,
            fallback_assay_name,
            preferred_assay_name,
        )
        return fallback_assay_name
    raise ValueError(
        f"Object must contain a {preferred_assay_name!r} assay"
        + (
            f" (or legacy {fallback_assay_name!r})"
            if fallback_assay_name
            else ""
        )
        + "."
    )


def _numeric_assay(
    rse: Any, assay_name: str
) -> NDArray[Any] | sparse.spmatrix | sparse.sparray:
    """Read a 2D assay, retaining sparse storage and real dtypes.

    Args:
        rse: Experiment with a ``get_assay()`` method.
        assay_name: Name of the assay to read.

    Returns:
        The assay as stored if it is a SciPy sparse matrix or a real-valued
        array. Other values are converted to a float array.

    Raises:
        ValueError: If the assay is not two-dimensional, or its values cannot be
            converted to float.

    Examples:
        ::

            counts = _numeric_assay(rse, "raw_counts")
            counts.shape  # (features, samples)
    """
    assay = rse.get_assay(assay_name)
    if sparse.issparse(assay):
        counts = assay
    else:
        counts = np.asarray(assay)
        if counts.dtype.kind not in _REAL_DTYPE_KINDS:
            counts = np.asarray(assay, dtype=float)
    if counts.ndim != 2:
        raise ValueError(
            f"{assay_name!r} assay must be a 2D matrix "
            f"(got shape {counts.shape})."
        )
    return counts


def _assay_frame(
    matrix: NDArray[Any] | sparse.spmatrix | sparse.sparray,
    row_names: Sequence[str] | None,
    column_names: Sequence[str] | None,
    *,
    copy: bool | None = None,
) -> pd.DataFrame:
    """Wrap a dense or sparse assay in a labeled DataFrame.

    Args:
        matrix: Two-dimensional assay values. SciPy sparse inputs are converted
            to pandas sparse columns without densifying the matrix; duplicate
            entries are summed, and ``matrix`` itself is never modified.
        row_names: Feature labels in assay order, or ``None`` for a RangeIndex.
        column_names: Sample labels in assay order, or ``None`` for
            a RangeIndex.
        copy: Whether a dense ``matrix`` is copied. ``None`` uses the pandas
            default (pandas 3 copies; pandas 2 does not). ``False`` wraps the
            array without copying it. Ignored for sparse input.

    Returns:
        A DataFrame preserving assay values and sparse storage where
        applicable. Dense output may share storage with the input array.

    Raises:
        ValueError: If labels do not match the matrix dimensions or the dense
            input is not two-dimensional.

    Note:
        A dense ``F`` by ``S`` assay costs ``O(F * S)`` if copied.
        With ``copy=False``, only supplied labels take time to copy,
        ``O(F + S)`` if both are provided. A sparse assay with ``N`` stored
        values takes ``O(N + F + S)`` when canonical (sorted rows, no
        duplicates), which recount3's loaders guarantee. Otherwise SciPy
        first sorts each column's rows, ``O(N log N)`` at worst, and sums
        duplicates.

    Examples:
        >>> _assay_frame(np.array([[1, 2]]), ["G1"], ["S1", "S2"])
            S1  S2
        G1   1   2
        >>> frame = _assay_frame(sparse.eye_array(2), None, ["S1", "S2"])
        >>> float(frame.sparse.density)
        0.5
    """
    kwargs = {
        "index": list(row_names) if row_names is not None else None,
        "columns": (list(column_names) if column_names is not None else None),
    }
    if sparse.issparse(matrix):
        matrix = sparse.csc_matrix(matrix)
        if not matrix.has_canonical_format:
            matrix = matrix.copy()
            matrix.sum_duplicates()
        return pd.DataFrame.sparse.from_spmatrix(matrix, **kwargs)
    return pd.DataFrame(matrix, copy=copy, **kwargs)


def _sample_metadata_values(rse: Any, column_name: str) -> NDArray[Any]:
    """Return one sample-metadata column's values.

    Resolving the column on ``col_data.to_pandas()`` converts every metadata
    column (recount3 has about two hundred) to read one. When the column data
    exposes BiocFrame's ``column_names`` and ``get_column``, the column is
    resolved with the same rules and read on its own, which gives the same
    values. Other objects, and names that only exist once nested frames are
    flattened, go through ``to_pandas()``.

    Args:
        rse: Experiment whose ``get_column_data()`` holds the column.
        column_name: Column name, resolved as by
            :func:`recount3._metadata._resolve_metadata_column`.

    Returns:
        The column as a one-dimensional array.

    Raises:
        ValueError: If the column cannot be found.

    Note:
        ``O(M + S)`` for ``M`` metadata columns and ``S`` samples when the
        column is read on its own, and ``O(S * M)`` through ``to_pandas()``.

    Examples:
        ::

            ids = _sample_metadata_values(rse, "external_id")
            lengths = _sample_metadata_values(
                rse, "recount_qc.star.average_mapped_length"
            )
    """
    col_data = rse.get_column_data()
    column_names = getattr(col_data, "column_names", None)
    if column_names is not None and hasattr(col_data, "get_column"):
        try:
            resolved = _metadata._resolve_metadata_column_name(
                column_names, column_name
            )
        except ValueError:
            resolved = None
        if resolved is not None:
            values = col_data.get_column(resolved)
            if not hasattr(values, "column_names"):
                return pd.Series(values).to_numpy()
    return _metadata._resolve_metadata_column(
        col_data.to_pandas(), column_name
    ).to_numpy()


def _is_plain_biocframe(col_data: Any) -> bool:
    """Return whether ``col_data`` converts to pandas column by column.

    ``BiocFrame.to_pandas()`` builds a :class:`pandas.DataFrame` from a dict
    of the frame's columns. The fast path uses the same constructor for
    individual columns of an exact :class:`biocframe.BiocFrame` whose
    columns are plain lists or one-dimensional unstructured arrays. The
    full conversion flattens nested frames into ``parent.child`` columns,
    converts ``Factor`` columns to categoricals, and validates all arrays,
    including unused columns.

    Note:
        ``O(M)`` for ``M`` columns; no column is converted.

    Args:
        col_data: Sample metadata of an experiment.

    Returns:
        :data:`True` if every column can be read on its own.

    Examples:
        >>> _is_plain_biocframe(pd.DataFrame({"external_id": ["SRR1"]}))
        False

        A BiocFrame qualifies until it holds a nested frame::

            import biocframe

            samples = biocframe.BiocFrame({"external_id": ["SRR1"]})
            _is_plain_biocframe(samples)  # True
            nested = biocframe.BiocFrame({"sample": samples})
            _is_plain_biocframe(nested)  # False
    """
    bf_cls = getattr(sys.modules.get("biocframe"), "BiocFrame", None)
    if not isinstance(bf_cls, type) or type(col_data) is not bf_cls:
        return False
    for name in col_data.get_column_names():
        column = col_data.get_column(name)
        if type(column) is list:
            continue
        if (
            type(column) is not np.ndarray
            or column.ndim != 1
            or column.dtype.fields is not None
        ):
            return False
    return True


def _sample_metadata_columns(
    sample_metadata_source: Any,
) -> Callable[[str], pd.Series]:
    """Return a function that reads one sample-metadata column by name.

    Each column resolves as :func:`recount3._metadata._resolve_metadata_column`
    resolves it on ``col_data.to_pandas()``, and reads the same values and
    errors. Converting all of ``col_data`` costs every column (recount3 has
    about two hundred), while scale factors and paired-end status need four
    or five, so plain BiocFrames are read one column at a time.

    :func:`_sample_metadata_values` serves the coverage helpers, which need
    only an array of values. The scale-factor functions return Series whose
    index and name come from these columns, so here a column is read on its
    own only when the Series provably equals the one ``to_pandas()`` holds.

    DataFrames are read directly. Experiment metadata that needs a full
    conversion, such as a nested BiocFrame, is converted once. For plain
    BiocFrames the reader resolves a name among the existing columns and
    uses a one-column DataFrame for pandas dtype inference. The sample
    names are used as the index.

    Note:
        ``O(M)`` to set up for ``M`` metadata columns and ``O(M + S)`` per
        column read for ``S`` samples, where ``to_pandas()`` costs
        ``O(S * M)``. A source that is not plain costs ``O(S * M)`` once.

    Args:
        sample_metadata_source: A :class:`pandas.DataFrame`, or an object
            with ``col_data.to_pandas()``.

    Returns:
        A function from a column name to that column as a Series.

    Raises:
        TypeError: If the source is neither form. The returned function raises
            :exc:`ValueError` for a column that cannot be found.

    Examples:
        >>> column = _sample_metadata_columns(
        ...     pd.DataFrame({"External_ID": ["S1"], "recount_qc.x": [2.0]})
        ... )
        >>> column("external_id").tolist(), column("recount_qc.x").tolist()
        (['S1'], [2.0])
    """
    col_data = (
        None
        if isinstance(sample_metadata_source, pd.DataFrame)
        else getattr(sample_metadata_source, "col_data", None)
    )
    if not _is_plain_biocframe(col_data):
        metadata = _metadata._coerce_col_data_to_pandas(sample_metadata_source)
        return functools.partial(_metadata._resolve_metadata_column, metadata)

    row_names = col_data.get_row_names()
    labels = list(col_data.get_column_names())
    index = None if row_names is None else pd.Index(list(row_names))

    def column(name: str) -> pd.Series:
        """Read one column of the enclosing BiocFrame.

        Args:
            name: Column name in either spelling and any case.

        Returns:
            The column as a Series named after the actual label and indexed by
            the sample names.

        Raises:
            ValueError: If the column cannot be found.
        """
        resolved = _metadata._resolve_metadata_column_name(labels, name)
        values = col_data.get_column(resolved)
        return pd.DataFrame({resolved: values}, index=index)[resolved]

    return column


def _coverage_inputs(
    rse: Any,
    avg_mapped_read_length_column: str,
) -> tuple[str, Any, NDArray[np.float64]]:
    """Validate a coverage assay and each sample's average mapped read length.

    Shared by :func:`compute_read_counts` and :func:`compute_tpm`.

    Args:
        rse: Experiment holding a coverage-sum assay and sample metadata.
        avg_mapped_read_length_column: Metadata column with each sample's
            average mapped read length.

    Returns:
        The assay name, assay values, and average mapped read lengths.
        Sparse assays retain their SciPy matrix. Dense arrays keep boolean,
        integer, and floating-point dtypes. Other dense arrays convert to
        float. The lengths form a float array with NaN for missing values.

    Raises:
        ValueError: If the assay or the read-length column is missing, a read
            length is not numeric, the assay is not two-dimensional, or its
            sample count differs from the number of read lengths.

    Note:
        ``O(M + S)`` for ``M`` metadata columns and ``S`` samples (see
        :func:`_sample_metadata_values`). The assay is returned as stored,
        except that a dense assay of a non-numeric dtype is converted to
        float in ``O(F * S)``.

    Examples:
        ::

            name, counts, avg_mapped_len = _coverage_inputs(
                rse, _AVG_MAPPED_READ_LENGTH_COLUMN
            )
            read_counts = counts / avg_mapped_len
    """
    assay_name = _resolve_counts_assay_name(rse)

    try:
        raw_avg_mapped_len = _sample_metadata_values(
            rse, avg_mapped_read_length_column
        )
    except ValueError as exc:
        raise ValueError(
            "Required metadata column not found in col_data: "
            f"{avg_mapped_read_length_column!r}."
        ) from exc

    counts = _numeric_assay(rse, assay_name)

    for value in raw_avg_mapped_len:
        if pd.isna(value):
            continue
        if isinstance(value, (str, bytes)):
            raise ValueError(
                f"Metadata column {avg_mapped_read_length_column!r} "
                f"must be numeric; found {type(value).__name__} "
                f"value {value!r}."
            )
        if not isinstance(value, numbers.Real):
            raise ValueError(
                f"Metadata column {avg_mapped_read_length_column!r} "
                f"must be numeric; found {type(value).__name__}."
            )

    avg_mapped_len = np.asarray(raw_avg_mapped_len, dtype=float)

    if counts.shape[1] != avg_mapped_len.shape[0]:
        raise ValueError(
            f"Mismatch between number of samples in {assay_name!r} "
            f"({counts.shape[1]}) and length of "
            f"{avg_mapped_read_length_column!r} ({avg_mapped_len.shape[0]})."
        )
    return assay_name, counts, avg_mapped_len


def compute_read_counts(
    rse: summarizedexperiment.RangedSummarizedExperiment,
    round_to_integers: bool = True,
    avg_mapped_read_length_column: str = _AVG_MAPPED_READ_LENGTH_COLUMN,
) -> pd.DataFrame:
    """Convert coverage-sum counts into approximate read/fragment counts.

    The "raw_counts" assay used by recount3-style resources represents summed
    per-base coverage over each feature (for example, total coverage across all
    bases in a gene), not the number of reads/fragments overlapping the feature.
    A common approximation for converting coverage-sum values into read/fragment
    counts is to divide by the sample's average mapped read length.

    For each feature i and sample j::

      read_counts[i, j] = raw_counts[i, j] / avg_mapped_len[j]

    This operation is performed column-wise: each sample column in the assay is
    divided by a single scalar derived from that sample's metadata.

    Rounding is optional. When enabled, values are rounded to 0 decimals to
    produce integer-like counts, which is convenient for downstream methods that
    assume counts are integer-valued.

    Args:
      rse: A :class:`~summarizedexperiment.RangedSummarizedExperiment` with a
        "raw_counts" assay (or the legacy "counts" name) and sample metadata in
        ``col_data``.
      round_to_integers: If True, round the resulting values to 0 decimals.
        Halves round to the nearest even number.
      avg_mapped_read_length_column: Name of the metadata column containing
        average mapped read length per sample. The column must be present in
        ``col_data`` and must contain numeric values. Missing lengths give
        missing counts for the sample.

    Returns:
      A :class:`~pandas.DataFrame` of approximate read counts with the same
      shape as the "raw_counts" assay (features x samples). Row and column
      names are preserved when available. Sparse inputs produce a sparse
      DataFrame, including missing-value propagation.

    Raises:
      ImportError: If the ``biocpy`` extra is not installed.
      TypeError: If ``rse`` is not a
        :class:`~summarizedexperiment.RangedSummarizedExperiment`, or if
        ``round_to_integers`` is not a bool.
      ValueError: If the count assay is missing or not two-dimensional, if
        ``avg_mapped_read_length_column`` is missing from ``col_data`` or not
        numeric, or if the assay and metadata dimensions do not align.

    Note:
        ``O(F * S + M)`` for a dense assay of ``F`` features and ``S``
        samples with ``M`` metadata columns. A sparse assay with ``N`` stored
        values takes ``O(N + F + S + M)``: division and rounding touch only
        the stored values, and the result stays sparse.

    Examples:
        ::

            import recount3 as r3

            read_counts = r3.compute.compute_read_counts(rse)

        Keep the fractional values::

            exact = r3.compute.compute_read_counts(rse, round_to_integers=False)
    """
    rse_cls = _optional.get_ranged_summarizedexperiment_class()
    if not isinstance(rse, rse_cls):
        raise TypeError(
            "rse must be a RangedSummarizedExperiment to compute read counts."
        )
    if not isinstance(round_to_integers, bool):
        raise TypeError("round_to_integers must be a bool.")

    _, counts, avg_mapped_len = _coverage_inputs(
        rse, avg_mapped_read_length_column
    )
    raw_counts = (
        counts.astype(float)
        if sparse.issparse(counts)
        else np.asarray(counts, dtype=float)
    )

    read_counts = _assay_frame(
        raw_counts, rse.get_row_names(), rse.get_column_names()
    ).div(avg_mapped_len, axis=1)
    return read_counts.apply(np.rint) if round_to_integers else read_counts


def compute_cpm(
    experiment: summarizedexperiment.SummarizedExperiment,
    *,
    library_sizes: Sequence[float] | NDArray[Any] | pd.Series | None = None,
    log: bool = False,
    prior_count: float = 2.0,
) -> pd.DataFrame:
    """Compute counts per million (CPM) from gene, exon, or junction assays.

    For each feature and sample, multiply the assay value by one million
    and divide by the sample's library size. By default, the library sizes
    are the assay column sums. To preserve the full-assay denominator after
    filtering features, pass the original column sums as ``library_sizes``.
    For coverage assays, dividing an entire column by its average mapped
    read length cancels out of plain CPM when the library size is computed
    from that column.

    With ``log=True``, the prior for each sample is ``prior_count``
    multiplied by its library size and divided by the mean library size.
    Add the scaled prior to each assay value and twice the scaled prior
    to the library size before computing log2 CPM. The prior is measured
    in the assay's units. A zero prior gives NaN for zero values.

    Args:
        experiment: A ``SummarizedExperiment`` or
            ``RangedSummarizedExperiment`` containing finite, nonnegative
            values. Uses ``raw_counts`` when present and ``counts`` otherwise.
        library_sizes: One total per sample in assay column order and in
            the same units as the assay. Defaults to the column sums.
        log: Return log2 CPM when true.
        prior_count: Finite, nonnegative prior count used for log2 CPM.

    Returns:
        A float64 DataFrame with the same shape and labels as the input assay.
        Sparse inputs yield sparse columns whose fill value is the
        corresponding CPM or log2 CPM of zero. Empty assays retain their
        shape and labels.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If the input is not an experiment, ``log`` is not a bool,
            or the log prior is not a real scalar.
        ValueError: If the assay is missing or invalid, the number of library
            sizes differs from the number of columns, a library size is
            nonpositive or nonfinite for a nonempty assay, or the log prior
            is negative or nonfinite.

    Note:
        Dense time is ``O(F * S + F + S)`` for ``F`` features and ``S``
        samples. Canonical sparse time is ``O(N + F + S)`` for ``N`` stored
        values. Sparse inputs stay sparse even when the log transform changes
        the zero fill. Sorting unsorted indices may add ``O(N log N)`` time.

    Examples:
        Compute CPM and log2 CPM from an existing experiment::

            import recount3 as r3

            cpm = r3.compute.compute_cpm(experiment)
            log_cpm = r3.compute.compute_cpm(experiment, log=True)

        Keep the full library sizes after selecting some of the features::

            totals = experiment.get_assay("raw_counts").sum(axis=0)
            cpm = r3.compute.compute_cpm(
                experiment[:100, :], library_sizes=totals
            )
    """
    se_cls = _optional.get_summarizedexperiment_class()
    if not isinstance(experiment, se_cls):
        raise TypeError("CPM requires a SummarizedExperiment.")
    if not isinstance(log, bool):
        raise TypeError("log must be a bool.")
    if log:
        if not isinstance(prior_count, numbers.Real) or isinstance(
            prior_count, bool
        ):
            raise TypeError("prior_count must be a real scalar.")
        if not np.isfinite(float(prior_count)) or prior_count < 0:
            raise ValueError("prior_count must be finite and nonnegative.")

    if "raw_counts" in experiment.assay_names:
        assay_name = "raw_counts"
    elif "counts" in experiment.assay_names:
        assay_name = "counts"
    else:
        raise ValueError("CPM requires a 'raw_counts' or 'counts' assay.")

    counts = _numeric_assay(experiment, assay_name)
    is_sparse = sparse.issparse(counts)
    if is_sparse:
        counts = sparse.csc_matrix(counts, dtype=float, copy=True)
        counts.sum_duplicates()
    values = counts.data if is_sparse else counts
    if values.min(initial=0) < 0 or not np.isfinite(values.max(initial=0)):
        raise ValueError("CPM requires finite, nonnegative assay values.")

    row_names = experiment.get_row_names()
    column_names = experiment.get_column_names()
    with np.errstate(over="ignore"):
        sizes = (
            np.asarray(counts.sum(axis=0, dtype=float)).ravel()
            if library_sizes is None
            else np.asarray(library_sizes, dtype=float)
        )
        if sizes.shape != (counts.shape[1],):
            raise ValueError("CPM requires one library size per sample.")
        if not all(counts.shape):
            return _assay_frame(
                counts.astype(float, copy=False),
                row_names,
                column_names,
                copy=False,
            )
        if not np.isfinite(sizes).all() or (sizes <= 0).any():
            raise ValueError("CPM requires positive, finite library sizes.")
        if log:
            return _log_cpm_frame(
                counts, sizes, float(prior_count), row_names, column_names
            )
        if is_sparse:
            counts.data *= 1_000_000.0
            counts.data /= np.repeat(sizes, np.diff(counts.indptr))
            cpm = counts
        else:
            cpm = np.empty(counts.shape, dtype=float, order="F")
            np.multiply(counts, 1_000_000.0, out=cpm, dtype=float)
            cpm /= sizes
    return _assay_frame(cpm, row_names, column_names, copy=False)


def _log_cpm_frame(
    counts: NDArray[Any] | sparse.csc_matrix,
    sizes: NDArray[np.float64],
    prior_count: float,
    row_names: Sequence[str] | None,
    column_names: Sequence[str] | None,
) -> pd.DataFrame:
    """Return log2 CPM with a prior proportional to each library size.

    Args:
        counts: Nonnegative assay values. Sparse input is in canonical CSC form.
        sizes: Positive library size of each sample.
        prior_count: Prior for a sample of average library size, in the assay's
            units.
        row_names: Feature labels, or None for a RangeIndex.
        column_names: Sample labels, or None for a RangeIndex.

    Returns:
        A float64 DataFrame of log2 CPM. Sparse input gives sparse columns, each
        with the log2 CPM of zero as its fill value.

    Examples:
        >>> counts = np.array([[1.0, 0.0], [3.0, 2.0]])
        >>> _log_cpm_frame(
        ...     counts, counts.sum(axis=0), 2.0, ["G1", "G2"], ["S1", "S2"]
        ... ).round(2)
               S1     S2
        G1  18.58  18.12
        G2  19.21  19.45
    """
    prior = prior_count / sizes.mean()
    log_scale = np.log2(1_000_000.0) - np.log2(1.0 + 2.0 * prior)
    with np.errstate(divide="ignore", invalid="ignore"):
        if sparse.issparse(counts):
            frame = _assay_frame(counts, row_names, column_names)
            columns = {}
            for j, size in enumerate(sizes):
                values = frame.iloc[:, j].array / size
                if prior == 0:
                    values = values / np.sign(values)
                columns[j] = np.log2(values + prior) + log_scale
            cpm = pd.DataFrame(columns, index=frame.index, copy=False)
            cpm.columns = frame.columns
            return cpm

        cpm = np.empty(counts.shape, dtype=float, order="F")
        np.divide(counts, sizes, out=cpm)
        cpm += prior
        np.log2(cpm, out=cpm)
        if prior == 0:
            cpm[np.isneginf(cpm)] = np.nan
        cpm += log_scale
    return _assay_frame(cpm, row_names, column_names, copy=False)


def _feature_lengths(rse: Any) -> NDArray[np.float64]:
    """Return ``bp_length`` from row data when present, else range widths.

    Args:
        rse: Ranged experiment.

    Returns:
        One length in bases per feature. Missing lengths are NaN.

    Note:
        ``O(F)`` for ``F`` features.

    Raises:
        ValueError: If neither is available, or a length is not numeric.

    Examples:
        ::

            lengths = _feature_lengths(rse)
            lengths.shape  # (features,)
    """
    try:
        row_data = rse.get_row_data() if hasattr(rse, "get_row_data") else None
        if row_data is not None and "bp_length" in row_data.column_names:
            return np.asarray(row_data["bp_length"], dtype=float)
        return np.asarray(rse.width, dtype=float)
    except AttributeError as exc:
        raise ValueError(
            "Could not determine feature widths from rowRanges."
        ) from exc


def _store_nan_lines(
    matrix: sparse.csc_matrix,
    sample_of_value: NDArray[np.intp],
    nan_features: NDArray[np.bool_],
    nan_samples: NDArray[np.bool_],
) -> sparse.csc_matrix:
    """Store NaN at every implicit zero of the flagged features and samples.

    The NaN entries are laid out directly in sorted CSC order, skipping
    positions that already hold a stored value, and merged with ``matrix``,
    in time linear in the size of the result.

    1. Lay out the NaN entries sample by sample, in CSC order: a flagged
       sample gets every feature, and every other sample gets the flagged
       features in ascending order.
    2. Find the stored values that fall on a flagged feature or sample.
       Their slots in the layout are already filled, so they are marked:
       a value's slot is its feature in a flagged sample's block, and its
       feature's rank among the flagged features in any other block.
    3. Drop the marked slots and shift each sample's start by the number
       of slots dropped before it.
    4. Add the NaN matrix to ``matrix``. The two store disjoint positions,
       so the sum keeps every stored value and adds the NaN entries.

    Note:
        ``O(N + Z + F + S)`` for ``N`` stored values, ``Z`` NaN entries,
        ``F`` features and ``S`` samples: each step is one vectorized pass,
        and SciPy merges two canonical matrices in linear time.

    Examples:
        Feature 1 has no usable length and sample 1 cannot be normalized,
        so every implicit zero on either becomes NaN, while stored values,
        such as the 2 of feature 2 in sample 1, are kept:

        >>> matrix = sparse.csc_matrix(
        ...     np.array([[5.0, 0.0], [0.0, 0.0], [0.0, 2.0]])
        ... )
        >>> _store_nan_lines(
        ...     matrix,
        ...     sample_of_value=np.array([0, 1]),
        ...     nan_features=np.array([False, True, False]),
        ...     nan_samples=np.array([False, True]),
        ... ).toarray()
        array([[ 5., nan],
               [nan, nan],
               [ 0.,  2.]])

    Args:
        matrix: Canonical CSC matrix. It is not modified.
        sample_of_value: Sample (column) index of each stored value.
        nan_features: Features whose implicit zeros become NaN.
        nan_samples: Samples whose implicit zeros become NaN.

    Returns:
        A canonical CSC matrix with the stored values of ``matrix`` and NaN at
        the implicit zeros of the flagged lines.
    """
    n_features, n_samples = matrix.shape
    flagged_features = np.flatnonzero(nan_features)
    entries_per_sample = np.where(
        nan_samples, n_features, flagged_features.size
    )
    indptr = np.concatenate(([0], np.cumsum(entries_per_sample)))
    indices = np.empty(indptr[-1], dtype=np.int64)
    full = indptr[:-1][nan_samples]
    indices[full[:, np.newaxis] + np.arange(n_features)] = np.arange(n_features)
    partial = indptr[:-1][~nan_samples]
    indices[partial[:, np.newaxis] + np.arange(flagged_features.size)] = (
        flagged_features
    )

    feature_of_value = matrix.indices
    in_lines = nan_features[feature_of_value] | nan_samples[sample_of_value]
    features = feature_of_value[in_lines]
    samples = sample_of_value[in_lines]
    rank = np.zeros(n_features, dtype=np.int64)
    rank[flagged_features] = np.arange(flagged_features.size)
    offsets = np.where(nan_samples[samples], features, rank[features])
    occupied = np.zeros(indptr[-1], dtype=bool)
    occupied[indptr[samples] + offsets] = True
    indptr -= np.concatenate(
        ([0], np.cumsum(np.bincount(samples, minlength=n_samples)))
    )
    nan_lines = sparse.csc_matrix(
        (np.full(indptr[-1], np.nan), indices[~occupied], indptr),
        shape=matrix.shape,
    )
    return nan_lines + matrix


def _dense_tpm(
    counts: NDArray[Any],
    lengths: NDArray[np.float64],
    usable_samples: NDArray[np.bool_],
) -> NDArray[np.float64]:
    """Return TPM values for a dense assay as a new float array.

    The result is column-major, the layout pandas uses for DataFrame columns,
    so each sample is contiguous. The division converts integer counts as it
    writes, so the result is the only matrix-sized allocation. Callers
    silence floating-point warnings; see :func:`compute_tpm`.

    Steps

    1. Divide each count by its feature's length into the output array.
    2. Sum each sample. Only if a sum is NaN, sum again skipping missing
       values, which needs a boolean mask the size of the assay.
    3. Multiply each sample by ``1e6 / sum``, or by NaN where the sample
       cannot be normalized.

    Args:
        counts: Feature-by-sample coverage sums. They are not modified.
        lengths: Length of each feature in bases.
        usable_samples: Samples that can be normalized. The others become NaN.

    Returns:
        A new column-major array of TPM values.

    Note:
        ``O(F * S)`` time for ``F`` features and ``S`` samples, with one
        float64 output array and, only when values are missing, one boolean
        mask of the same shape.

    Examples:
        >>> _dense_tpm(
        ...     np.array([[10, 7], [30, 7]]),
        ...     lengths=np.array([100.0, 200.0]),
        ...     usable_samples=np.array([True, False]),
        ... ).round()
        array([[400000.,     nan],
               [600000.,     nan]])
    """
    tpm = np.empty(counts.shape, order="F")
    np.divide(counts, lengths[:, np.newaxis], out=tpm)
    sample_sums = tpm.sum(axis=0)
    if np.isnan(sample_sums).any():
        observed = np.isnan(tpm)
        np.logical_not(observed, out=observed)
        sample_sums = np.sum(tpm, axis=0, where=observed)
    tpm *= np.where(usable_samples, 1_000_000.0 / sample_sums, np.nan)
    return tpm


def _sparse_tpm(
    counts: sparse.spmatrix | sparse.sparray,
    lengths: NDArray[np.float64],
    usable_samples: NDArray[np.bool_],
) -> sparse.csc_matrix:
    """Return TPM values for a sparse assay as a new CSC matrix.

    Only stored values are scaled. An implicit zero becomes
    ``0 / length * scale``, which is 0 unless the length is missing or zero
    or the scale is not finite; those entries are stored as NaN. Callers
    silence floating-point warnings; see :func:`compute_tpm`.

    Steps

    1. Copy the assay to a float CSC matrix with sorted rows and no
       duplicate entries, and record the sample of each stored value.
    2. Divide each stored value by its feature's length.
    3. Sum each sample's stored values, skipping missing ones, with one
       ``bincount`` over the values' samples.
    4. Multiply each stored value by its sample's ``1e6 / sum``, or by NaN
       where the sample cannot be normalized.
    5. If any feature has a missing or zero length, or any sample cannot be
       normalized, store NaN at those lines' implicit zeros with
       :func:`_store_nan_lines`.

    Args:
        counts: Feature-by-sample coverage sums. They are not modified.
        lengths: Length of each feature in bases.
        usable_samples: Samples that can be normalized. The others become NaN.

    Returns:
        A new canonical CSC matrix of TPM values.

    Note:
        ``O(N + F + S + Z)`` for ``N`` stored values, ``F`` features, ``S``
        samples and ``Z`` stored NaN entries. The assay is never densified.
        An assay whose rows are not sorted within each column is sorted
        first, ``O(N log N)`` at worst.

    Examples:
        >>> _sparse_tpm(
        ...     sparse.csc_matrix(np.array([[10, 0], [30, 20]])),
        ...     lengths=np.array([100.0, 200.0]),
        ...     usable_samples=np.array([True, True]),
        ... ).toarray().round()
        array([[ 400000.,       0.],
               [ 600000., 1000000.]])
    """
    tpm = sparse.csc_matrix(counts, dtype=float, copy=True)
    tpm.sum_duplicates()
    n_samples = tpm.shape[1]
    sample_of_value = np.repeat(np.arange(n_samples), np.diff(tpm.indptr))

    tpm.data /= lengths[tpm.indices]
    sample_sums = np.bincount(
        sample_of_value,
        weights=np.where(np.isnan(tpm.data), 0.0, tpm.data),
        minlength=n_samples,
    )
    scale = np.where(usable_samples, 1_000_000.0 / sample_sums, np.nan)
    tpm.data *= scale[sample_of_value]

    nan_features = np.isnan(lengths) | (lengths == 0)
    nan_samples = ~np.isfinite(scale)
    if nan_features.any() or nan_samples.any():
        tpm = _store_nan_lines(tpm, sample_of_value, nan_features, nan_samples)
    return tpm


def compute_tpm(
    rse: summarizedexperiment.RangedSummarizedExperiment,
) -> pd.DataFrame:
    """Compute Transcripts Per Million (TPM) from raw coverage sums.

    TPM is defined as:
      1. Approximate Read Counts = Coverage AUC / Average Mapped Read Length
      2. RPK = Read Counts / (Feature Length / 1000)
      3. Scale Factor = Sum(RPK) / 1,000,000
      4. TPM = RPK / Scale Factor

    The average mapped read length and the factor of 1000 are constant
    across features within a sample. They cancel in step 4, so TPM
    equals ``1e6 * (coverage / length) / sum(coverage / length)``
    over the sample. A missing, zero, or infinite value in
    ``recount_qc.star.average_mapped_length`` makes the whole sample NaN.

    Sums skip missing values, so a feature with a missing length is NaN
    while the other features in each sample still total one million.
    A zero length also gives NaN. If that feature has coverage, its RPK
    is infinite and the sample's other values become 0. A sample with no
    coverage is NaN.

    Note:
        A dense assay with ``F`` features and ``S`` samples takes ``O(F * S)``
        time, with one output-sized array and a boolean mask of the same
        shape when needed to skip NaNs. A canonical sparse assay takes
        ``O(N + F + S + Z)`` for ``N`` stored input values and ``Z`` implicit
        zeros written as NaNs. ``Z`` can reach ``F * S`` if every sample
        has zero coverage. Sorting unsorted indices can add ``O(N log N)``
        time. Reading the read-length column directly takes ``O(M + S)``
        for ``M`` metadata columns.

    Args:
      rse: A :class:`~summarizedexperiment.RangedSummarizedExperiment`
        object containing raw coverage sums. Uses annotated ``bp_length``
        when available, otherwise the genomic widths in ``row_ranges``.

    Returns:
      A :class:`~pandas.DataFrame` of float64 TPM values in feature-by-sample
      order, preserving row and column names. A sparse count assay gives
      sparse columns with a fill value of 0 that store at most the assay's
      stored values plus the NaN entries. The assay itself is not modified.

    Raises:
      ImportError: If the ``biocpy`` extra is not installed.
      TypeError: If ``rse`` is not a
        :class:`~summarizedexperiment.RangedSummarizedExperiment`
        (needs rowRanges).
      ValueError: If feature lengths cannot be obtained or their number
        differs from the number of features, the count assay or read-length
        metadata column is absent, a read length is not numeric, or the
        dimensions do not align.

    Examples:
        Compute TPM from an RSE built with :func:`~recount3.se.create_rse`::

            import recount3 as r3

            rse = r3.create_rse(
                project="SRP009615",
                organism="human",
                annotation_label="gencode_v26",
            )
            tpm = r3.compute.compute_tpm(rse)
            tpm.sum()  # One million for each sample
    """
    rse_cls = _optional.get_ranged_summarizedexperiment_class()
    if not isinstance(rse, rse_cls):
        raise TypeError(
            "compute_tpm requires a RangedSummarizedExperiment with "
            "defined rowRanges to determine feature lengths."
        )

    assay_name, counts, avg_mapped_len = _coverage_inputs(
        rse, _AVG_MAPPED_READ_LENGTH_COLUMN
    )
    lengths = _feature_lengths(rse)
    if lengths.shape != (counts.shape[0],):
        raise ValueError(
            f"Expected one feature length per row of the {assay_name!r} "
            f"assay ({counts.shape[0]}); got {lengths.size}."
        )
    usable_samples = np.isfinite(avg_mapped_len) & (avg_mapped_len != 0)

    with np.errstate(divide="ignore", invalid="ignore"):
        if sparse.issparse(counts):
            tpm = _sparse_tpm(counts, lengths, usable_samples)
        else:
            tpm = _dense_tpm(counts, lengths, usable_samples)
    return _assay_frame(
        tpm, rse.get_row_names(), rse.get_column_names(), copy=False
    )


def compute_fpkm(
    rse: summarizedexperiment.RangedSummarizedExperiment,
) -> pd.DataFrame:
    """Compute Fragments Per Kilobase per Million (FPKM) from coverage sums.

    For each feature and sample, divide its coverage by the feature length
    in kilobases, then divide by the sample's total coverage in millions.
    The sample-wide average mapped length cancels from the ratio, so the
    calculation uses coverage directly. The denominator uses the sum over
    the supplied features. Compute FPKM before subsetting rows to use the
    complete library represented by the assay.

    A zero library with no coverage, or a library containing missing counts,
    gives NaN for the whole sample. Missing lengths give NaN for that
    feature. A zero length gives NaN at zero coverage and infinity at
    positive coverage.

    Args:
        rse: A gene- or exon-level ``RangedSummarizedExperiment`` with a
            ``raw_counts`` coverage assay (or the legacy ``counts`` name).
            Feature lengths come from ``bp_length`` row metadata when present
            and genomic range widths otherwise. At gene level, ``bp_length``
            represents the union of exonic bases.

    Returns:
        A float64 DataFrame in feature-by-sample order with
        the original labels. A sparse assay produces sparse columns with
        zero fill and explicitly stored undefined entries.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If the input is not a ranged experiment.
        ValueError: If the experiment contains junction counts, the coverage
            assay is missing or invalid, or feature lengths are unavailable
            or do not match the assay.

    Note:
        A dense assay takes ``O(F * S + F + S)`` time for ``F`` features and
        ``S`` samples, with one output-sized array. A canonical sparse assay
        takes ``O(N + F + S + Z)`` for ``N`` stored values and ``Z`` implicit
        zeros written as NaN. Sorting unsorted sparse indices can add
        ``O(N log N)`` time.

    Examples:
        Compute FPKM from an existing gene-level experiment::

            import recount3 as r3

            fpkm = r3.compute.compute_fpkm(rse)

        Select genes afterwards so the full library stays in the denominator::

            expressed = fpkm[(fpkm > 1).any(axis=1)]
    """
    return _compute_fpkm(rse, upper_quartile=False)


def compute_fpkm_uq(
    rse: summarizedexperiment.RangedSummarizedExperiment,
) -> pd.DataFrame:
    """Compute FPKM using upper-quartile-adjusted library sizes.

    For each sample, divide the 75th percentile of coverage by the column
    sum to get a normalization factor. The percentile includes features
    with positive coverage in at least one sample, including their zeros
    in individual samples. For ``n`` included features, linearly interpolate
    at zero-based rank ``0.75 * (n - 1)`` in ascending coverage order.
    Divide the factors by their geometric mean and multiply each column
    sum by its centered factor to get the effective library size. The
    resulting FPKM divides coverage by the effective library size in
    millions and by the feature length in kilobases. A single sample
    uses its original column sum as the library size.

    The sample-wide average mapped length cancels from each factor, so
    the calculation uses coverage directly. Normalize the intended set of
    samples and features together before subsetting either axis.

    Args:
        rse: A gene- or exon-level ``RangedSummarizedExperiment`` with a
            ``raw_counts`` coverage assay (or legacy ``counts``) of finite,
            nonnegative values. Lengths come from ``bp_length`` row metadata
            when present and genomic range widths otherwise.

    Returns:
        A float64 DataFrame with the original feature and
        sample labels, including all-zero features. Missing or zero feature
        lengths behave as in :func:`compute_fpkm`. A sparse assay produces
        sparse columns. An assay with an empty axis returns an empty frame
        with the original shape.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If the input is not a ranged experiment.
        ValueError: If the experiment contains junction counts, coverage or
            feature lengths are unavailable or invalid, or a sample has
            zero total coverage or a zero upper quartile. A positive upper
            quartile is required only when there are multiple samples.

    Note:
        Dense time is ``O(F * S + F + S)`` for ``F`` features and ``S``
        samples. Canonical sparse time is ``O(N + F + S + Z)`` for ``N``
        stored values and ``Z`` implicit zeros written as NaN. Percentiles
        use linear-time selection with at most one column of scratch space.
        Unsorted sparse indices may add ``O(N log N)`` time.

    Examples:
        Compute FPKM-UQ on an existing experiment before selecting
        samples or genes for display::

            import recount3 as r3

            fpkm_uq = r3.compute.compute_fpkm_uq(rse)
            print(fpkm_uq.iloc[:5, :3])
    """
    return _compute_fpkm(rse, upper_quartile=True)


def _upper_quartile(column: NDArray[Any], n_features: int) -> float:
    """Interpolate the upper quartile, counting leading implicit zeros.

    The column is mutable scratch space containing either all active rows
    (dense) or only the positive values in those rows (sparse).

    Args:
        column: Scratch array of nonnegative values. Its order is not
            preserved.
        n_features: Number of values to rank, counting zeros left out of
            ``column``.

    Returns:
        The linearly interpolated 75th percentile.

    Examples:
        Zeros can be stored or implied by the feature count:

        >>> _upper_quartile(np.array([4.0, 0.0, 3.0, 0.0]), 4)
        3.25
        >>> _upper_quartile(np.array([4.0, 3.0]), 4)
        3.25
    """
    zeros = n_features - column.size
    lower, remainder = divmod(3 * (n_features - 1), 4)
    lower -= zeros
    upper = lower + bool(remainder)
    if upper < 0:
        return 0.0
    column.partition((max(lower, 0), upper))
    high = float(column[upper])
    low = float(column[lower]) if lower >= 0 else 0.0
    weight = remainder / 4.0
    return (1.0 - weight) * low + weight * high


def _uq_library_sizes(
    counts: NDArray[Any] | sparse.csc_matrix,
    library_sizes: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Compute upper-quartile-adjusted sizes for a dense or CSC assay.

    Args:
        counts: Coverage sums. Explicit zeros are removed from sparse input in
            place.
        library_sizes: Column sums of ``counts``.

    Returns:
        The effective library size of each sample. The input sizes are returned
        unchanged for a single sample or an empty assay.

    Raises:
        ValueError: If the coverage is negative or nonfinite, a library size is
            nonpositive or nonfinite, or a sample's upper quartile is zero.

    Examples:
        >>> counts = np.array([[1.0, 2.0], [3.0, 4.0]])
        >>> _uq_library_sizes(counts, counts.sum(axis=0)).round(2)
        array([4.14, 5.8 ])
    """
    n_features, n_samples = counts.shape
    if not n_features or not n_samples:
        return library_sizes

    is_sparse = sparse.issparse(counts)
    values = counts.data if is_sparse else counts
    if values.min(initial=0) < 0 or not np.isfinite(values.max(initial=0)):
        raise ValueError(
            "FPKM-UQ requires finite, nonnegative coverage counts."
        )
    if not np.isfinite(library_sizes).all() or (library_sizes <= 0).any():
        raise ValueError("FPKM-UQ requires positive, finite library sizes.")
    if n_samples == 1:
        return library_sizes

    if is_sparse:
        counts.eliminate_zeros()
        active = np.zeros(n_features, dtype=bool)
        active[counts.indices] = True
        columns = (
            counts.data[start:stop].copy()
            for start, stop in zip(
                counts.indptr[:-1], counts.indptr[1:], strict=True
            )
        )
    else:
        active = counts.any(axis=1)
        columns = (counts[active, j] for j in range(n_samples))

    active_count = np.count_nonzero(active)
    quartiles = np.fromiter(
        (_upper_quartile(column, active_count) for column in columns),
        dtype=float,
        count=n_samples,
    )
    if (quartiles <= 0).any():
        raise ValueError(
            "FPKM-UQ requires a positive upper quartile per sample."
        )
    factors = quartiles / library_sizes
    return library_sizes * (factors / np.exp(np.mean(np.log(factors))))


def _compute_fpkm(
    rse: summarizedexperiment.RangedSummarizedExperiment,
    *,
    upper_quartile: bool,
) -> pd.DataFrame:
    """Read, normalize, and label a coverage assay for either FPKM method.

    Args:
        rse: Ranged gene- or exon-level experiment.
        upper_quartile: Whether to adjust library sizes by their upper
            quartiles.

    Returns:
        A float64 DataFrame with the assay's shape and labels. A sparse assay
        gives sparse columns.

    Raises:
        ImportError: If the ``biocpy`` extra is not installed.
        TypeError: If ``rse`` is not a ranged experiment.
        ValueError: If the assay or feature lengths are missing or invalid, the
            experiment contains junction counts, or a sample does not meet the
            upper-quartile requirements.

    Examples:
        ::

            fpkm = _compute_fpkm(rse, upper_quartile=False)
    """
    rse_cls = _optional.get_ranged_summarizedexperiment_class()
    if not isinstance(rse, rse_cls):
        raise TypeError("FPKM requires a RangedSummarizedExperiment.")
    metadata = getattr(rse, "metadata", None)
    if metadata is not None and metadata.get("type") == "junction":
        raise ValueError("FPKM requires a gene or exon coverage assay.")

    assay_name = _resolve_counts_assay_name(rse)
    counts = _numeric_assay(rse, assay_name)
    lengths = _feature_lengths(rse) / 1000.0
    if lengths.shape != (counts.shape[0],):
        raise ValueError(
            f"Expected one feature length per row of the {assay_name!r} "
            f"assay ({counts.shape[0]}); got {lengths.size}."
        )

    is_sparse = sparse.issparse(counts)
    if is_sparse:
        counts = sparse.csc_matrix(counts, dtype=float, copy=True)
        counts.sum_duplicates()
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        library_sizes = np.asarray(counts.sum(axis=0, dtype=float)).ravel()
        if upper_quartile:
            library_sizes = _uq_library_sizes(counts, library_sizes)
        else:
            library_sizes /= 1_000_000.0

        if is_sparse:
            feature_sizes = lengths[counts.indices]
            sample_sizes = np.repeat(library_sizes, np.diff(counts.indptr))
            source = result = counts.data
        else:
            feature_sizes = lengths[:, np.newaxis]
            sample_sizes = library_sizes
            source = counts
            result = np.empty(counts.shape, dtype=float, order="F")

        if upper_quartile:
            np.multiply(source, 1_000_000.0, out=result, dtype=float)
            result /= sample_sizes
            result /= feature_sizes
        else:
            np.divide(source, feature_sizes, out=result)
            result /= sample_sizes

    if is_sparse:
        result = counts
        nan_features = np.isnan(lengths) | (lengths == 0)
        nan_samples = np.isnan(library_sizes) | (library_sizes == 0)
        if counts.shape[0] and (nan_features.any() or nan_samples.any()):
            sample_of_value = np.repeat(
                np.arange(counts.shape[1]), np.diff(counts.indptr)
            )
            result = _store_nan_lines(
                counts, sample_of_value, nan_features, nan_samples
            )
    return _assay_frame(
        result, rse.get_row_names(), rse.get_column_names(), copy=False
    )


def is_paired_end(
    sample_metadata_source: Any,
    avg_mapped_read_length_column: str = _AVG_MAPPED_READ_LENGTH_COLUMN,
    avg_read_length_column: str = _AVG_READ_LENGTH_COLUMN,
) -> pd.Series:
    """Infer paired-end status, matching recount3::is_paired_end().

    For each sample, compute ``round(avg_mapped_len / avg_read_len)`` from
    the average mapped read length and the average read length. A rounded
    ratio of 1 indicates single-end reads and 2 indicates paired-end reads.
    Other numeric results trigger a warning and produce a missing value.

    Args:
        sample_metadata_source: Sample metadata (DataFrame) or a
          ``(Ranged)SummarizedExperiment``-like object with
          ``col_data.to_pandas()``.
        avg_mapped_read_length_column: Metadata column with average mapped
          length.
        avg_read_length_column: Metadata column containing average read length.

    Returns:
        A pandas Series of dtype "boolean" (True/False/pd.NA), indexed by
        ``external_id``. Missing lengths give a missing value.

    Raises:
        TypeError: If ``sample_metadata_source`` is neither form.
        ValueError: If required metadata columns are missing or non-numeric.

    Note:
        ``O(S + M)`` for ``S`` samples and ``M`` metadata columns: the three
        columns used are found among the ``M`` names and read on their own,
        also from a BiocPy experiment whose column data holds plain lists
        and one-dimensional unstructured arrays. Other experiment-like
        objects are converted with ``col_data.to_pandas()``, ``O(S * M)``.

    Examples:
        >>> import pandas as pd
        >>> from recount3 import compute
        >>> metadata = pd.DataFrame(
        ...     {
        ...         "external_id": ["SRR1", "SRR2", "SRR3"],
        ...         "recount_qc.star.average_mapped_length": [99.0, 202.0, 50],
        ...         "recount_seq_qc.avg_len": [100.0, 101.0, 100.0],
        ...     }
        ... )
        >>> compute.is_paired_end(metadata).tolist()
        [False, True, <NA>]
    """
    return _paired_end_status(
        _sample_metadata_columns(sample_metadata_source),
        avg_mapped_read_length_column,
        avg_read_length_column,
    )


def _paired_end_status(
    column: Callable[[str], pd.Series],
    avg_mapped_read_length_column: str,
    avg_read_length_column: str,
) -> pd.Series:
    """Infer paired-end status from sample-metadata columns.

    Steps

    1. Read ``external_id`` as text, and both lengths as numbers.
    2. Round each sample's mapped-to-read length ratio half to even, as R's
       ``round(x, 0)`` does.
    3. A ratio of 1 is single-end, 2 is paired-end; any other ratio is
       unknown and is logged once for all such samples.

    Note:
        ``O(S)`` for ``S`` samples, plus the cost of reading three columns.

    Args:
        column: Reads a metadata column by name; see
            :func:`_sample_metadata_columns`.
        avg_mapped_read_length_column: Column with average mapped length.
        avg_read_length_column: Column with average read length.

    Returns:
        The result documented by :func:`is_paired_end`.

    Raises:
        ValueError: If required metadata columns are missing or non-numeric.

    Examples:
        >>> samples = pd.DataFrame(
        ...     {
        ...         "external_id": ["S1", "S2"],
        ...         "mapped": [98, 199],
        ...         "read": [100, 100],
        ...     }
        ... )
        >>> column = _sample_metadata_columns(samples)
        >>> _paired_end_status(column, "mapped", "read").tolist()
        [False, True]
    """
    external_id = column("external_id").map(str)
    avg_mapped_len = _metadata._coerce_numeric_column(
        column(avg_mapped_read_length_column), avg_mapped_read_length_column
    )
    avg_read_len = _metadata._coerce_numeric_column(
        column(avg_read_length_column), avg_read_length_column
    )

    # R uses round(..., 0). numpy.rint matches "round to nearest, ties to even".
    ratio = np.rint(avg_mapped_len.to_numpy() / avg_read_len.to_numpy())
    ratio = pd.Series(ratio, index=external_id, dtype=float)

    invalid = ratio.notna() & ~ratio.isin([1.0, 2.0])
    if invalid.any():
        logging.warning(
            "Unable to determine if samples are paired-end for %d sample(s). "
            "Setting paired_end=NA for those.",
            int(invalid.sum()),
        )
        ratio.loc[invalid] = np.nan

    paired_end = pd.Series(pd.NA, index=external_id, dtype="boolean")
    paired_end.loc[ratio == 2.0] = True
    paired_end.loc[ratio == 1.0] = False
    return paired_end


def compute_scale_factors(  # noqa: PLR0917 - Existing positional API.
    sample_metadata_source: Any,
    by: str = "auc",
    target_read_count: float = _DEFAULT_TARGET_READ_COUNT,
    target_read_length_bp: float = _DEFAULT_TARGET_READ_LENGTH_BP,
    auc_column: str = _AUC_COLUMN,
    avg_mapped_read_length_column: str = _AVG_MAPPED_READ_LENGTH_COLUMN,
    mapped_reads_column: str = _MAPPED_READS_COLUMN,
    paired_end_status: Sequence[bool] | pd.Series | None = None,
) -> pd.Series:
    """Compute per-sample scaling factors for coverage-sum counts.

    This function produces one scalar scale factor per sample. The intended use
    is to multiply each sample column of a coverage-sum count matrix by the
    corresponding factor to make samples comparable.

    Let C[i, j] be the coverage-sum count for feature i in sample j. If s[j] is
    the scale factor for sample j, scaled counts are computed as:

      scaled[i, j] = C[i, j] * s[j]

    Scale factors are derived from sample metadata. Samples are identified by
    the `external_id` column, and the returned Series is indexed by external_id.

    With ``by="auc"``, scale each sample's total coverage (AUC) to a common
    target while preserving relative feature coverage within the sample::

        scale_factor[j] = target_read_count / auc[j]

    With ``by="mapped_reads"``, use the mapped read count and average mapped
    read length to normalize samples to a common read count and length::

        scale_factor[j] = (
            target_read_count * target_read_length_bp * pair_multiplier[j]
            / (mapped_reads[j] * (avg_mapped_len[j] ** 2))
        )

    The ``pair_multiplier`` is 2 for paired-end samples and 1 for single-end
    samples. If ``paired_end_status`` is omitted, infer it from
    ``round(avg_mapped_len / avg_read_len)``. A rounded ratio other than
    1 or 2 leaves the multiplier and scale factor missing.

    Paired-end status is resolved only for by="mapped_reads". It cancels out
    of the AUC formula, so by="auc" never reads ``recount_seq_qc.avg_len`` and
    keeps working on projects whose ``recount_seq_qc`` table is empty or was
    not published. This mirrors recount3's R implementation, where the
    ``paired_end`` default argument is an ``is_paired_end()`` call that the
    AUC branch never forces.

    Missing values in required metadata propagate to missing scale factors.
    Non-numeric metadata values raise an error.

    Args:
      sample_metadata_source: Sample metadata as a
        :class:`~pandas.DataFrame`, or an object with
        ``col_data.to_pandas()`` that yields sample metadata.
      by: Scaling method: "auc" or "mapped_reads".
      target_read_count: Target library size used to compute scale factors.
        Interpreted as the number of single-end reads to scale each sample to.
      target_read_length_bp: Target read length used only when
        by="mapped_reads".
      auc_column: Metadata column name for the per-sample AUC metric.
      avg_mapped_read_length_column: Metadata column name for average mapped
        read length per sample.
      mapped_reads_column: Metadata column name for mapped read counts per
        sample.
      paired_end_status: Optional paired-end indicator per sample. A Series is
        matched to ``external_id`` by its index labels; any other sequence must
        list the samples in metadata order. If omitted, paired-end status is
        inferred from metadata. Used only when by="mapped_reads"; ignored for
        by="auc", which does not depend on it.

    Returns:
      A pandas Series of scale factors indexed by ``external_id``. The Series
      name is "scale_factor".

    Raises:
      ValueError: If ``by`` is invalid, required metadata columns are missing,
        non-numeric metadata values are present, or a ``paired_end_status``
        sequence has the wrong length. ``auc_column``,
        ``avg_mapped_read_length_column``, ``mapped_reads_column`` and
        ``external_id`` are required for both methods.
        ``recount_seq_qc.avg_len`` is required only to infer paired-end status
        for ``by="mapped_reads"``.
      TypeError: If ``target_read_count`` or ``target_read_length_bp`` are not
        numeric scalars, or ``sample_metadata_source`` is neither form.

    Note:
        ``O(S + M)`` for ``S`` samples and ``M`` metadata columns: the four
        or five columns used are found among the ``M`` names and read on
        their own, and every factor is one vectorized operation per sample.
        A BiocPy experiment whose column data holds plain lists and
        one-dimensional unstructured arrays is read the same way. Other
        experiment-like objects are converted with ``col_data.to_pandas()``,
        ``O(S * M)``.

    Examples:
        >>> import pandas as pd
        >>> from recount3 import compute
        >>> samples = pd.DataFrame(
        ...     {
        ...         "external_id": ["SRR1", "SRR2"],
        ...         "recount_qc.bc_auc.all_reads_all_bases": [4e9, 8e9],
        ...         "recount_qc.star.average_mapped_length": [100.0, 200.0],
        ...         "recount_qc.star.all_mapped_reads": [4e7, 4e7],
        ...     }
        ... )
        >>> compute.compute_scale_factors(samples).tolist()
        [0.01, 0.005]
        >>> compute.compute_scale_factors(
        ...     samples, by="mapped_reads", paired_end_status=[False, True]
        ... ).tolist()
        [0.01, 0.005]

        Inspect the factors of an experiment before applying them::

            factors = compute.compute_scale_factors(rse)
            scaled = compute.transform_counts(rse, by="auc")
    """
    if by not in ("auc", "mapped_reads"):
        raise ValueError(
            f"'by' must be either 'auc' or 'mapped_reads'; got {by!r}."
        )

    if not isinstance(target_read_count, numbers.Real) or isinstance(
        target_read_count, bool
    ):
        raise TypeError("target_read_count must be a numeric scalar.")
    if not isinstance(target_read_length_bp, numbers.Real) or isinstance(
        target_read_length_bp, bool
    ):
        raise TypeError("target_read_length_bp must be a numeric scalar.")

    column = _sample_metadata_columns(sample_metadata_source)

    # Match recount3's stopifnot(): all of these must exist even if by="auc".
    external_id = column("external_id").map(str)

    auc = _metadata._coerce_numeric_column(column(auc_column), auc_column)
    avg_mapped_len = _metadata._coerce_numeric_column(
        column(avg_mapped_read_length_column), avg_mapped_read_length_column
    )
    mapped_reads = _metadata._coerce_numeric_column(
        column(mapped_reads_column), mapped_reads_column
    )

    auc.index = external_id
    avg_mapped_len.index = external_id
    mapped_reads.index = external_id

    if by == "auc":
        scale_factor = float(target_read_count) / auc
    else:
        if paired_end_status is None:
            paired_end = _paired_end_status(
                column, avg_mapped_read_length_column, _AVG_READ_LENGTH_COLUMN
            )
        else:
            paired_end = pd.Series(
                paired_end_status,
                index=external_id,
                dtype="boolean",
            )

        pair_multiplier = pd.Series(np.nan, index=external_id, dtype=float)
        # Compare elementwise; the nullable Series also contains unknowns.
        pair_multiplier.loc[paired_end.eq(other=True)] = 2.0
        pair_multiplier.loc[paired_end.eq(other=False)] = 1.0

        denom = mapped_reads * (avg_mapped_len**2)
        scale_factor = (
            float(target_read_count)
            * float(target_read_length_bp)
            * pair_multiplier
            / denom
        )

    scale_factor.name = "scale_factor"
    return scale_factor


def transform_counts(
    rse: summarizedexperiment.RangedSummarizedExperiment,
    by: str = "auc",
    target_read_count: float = _DEFAULT_TARGET_READ_COUNT,
    target_read_length_bp: float = _DEFAULT_TARGET_READ_LENGTH_BP,
    round_to_integers: bool = True,
    **kwargs: Any,
) -> pd.DataFrame:
    """Scale coverage-sum counts to a common library size.

    recount3 "raw_counts" represent summed per-base coverage over each feature,
    not read/fragment counts. This function converts those coverage-sum values
    into scaled counts that are comparable across samples by multiplying each
    sample column by a sample-specific scale factor.

    Scaling is applied independently per sample (per column). For feature i and
    sample j, the returned matrix contains::

      scaled[i, j] = raw_counts[i, j] * scale_factor[j]

    The scale factors are computed from sample metadata (col_data) using one of
    two methods:

    - With ``by="auc"``, use total coverage::

        scale_factor[j] = target_read_count / auc[j]

    - With ``by="mapped_reads"``, use mapped read counts and average mapped
      read lengths::

        scale_factor[j] = (
            target_read_count * target_read_length_bp * pair_multiplier[j]
            / (mapped_reads[j] * (avg_mapped_len[j] ** 2))
        )

      The ``pair_multiplier`` is 2 for paired-end samples, 1 for single-end
      samples, and missing when paired-end status is unknown.

    The returned values remain in the same feature-by-sample shape as the
    input. If round_to_integers is True, values are rounded to integer-like
    counts.

    Args:
      rse: A :class:`~summarizedexperiment.RangedSummarizedExperiment` with a
        "raw_counts" assay (or the legacy "counts" name) and sample metadata in
        ``col_data``.
      by: Scaling method: "auc" or "mapped_reads".
      target_read_count: Target library size used to compute scale factors.
        Interpreted as the number of single-end reads to scale each sample to.
      target_read_length_bp: Target read length used only when
        by="mapped_reads".
      round_to_integers: If True, round scaled values to 0 decimals. Halves
        round to the nearest even number.
      **kwargs: Additional parameters forwarded to
        :func:`~recount3.compute.compute_scale_factors`. Use this to override
        metadata column names (for example, ``auc_column=...``,
        ``mapped_reads_column=...``, ``avg_mapped_read_length_column=...``) or
        to provide ``paired_end_status=...`` when paired-end status should not
        be inferred.

    Returns:
      A :class:`~pandas.DataFrame` of scaled counts with the same dimensions
      as the count assay. Row and column names are preserved when
      available. Sparse assays produce sparse DataFrames; missing scale
      factors propagate to every value in the corresponding sample column.

    Raises:
      ImportError: If the ``biocpy`` extra is not installed.
      ValueError: If the required assay or metadata columns are missing,
        metadata values are not numeric, ``by`` is invalid, or assay and
        metadata dimensions do not align.
      TypeError: If ``rse`` is not a RangedSummarizedExperiment,
        ``round_to_integers`` is not a bool, numeric parameters are not
        valid scalars, or ``kwargs`` has an unknown name.

    Note:
        ``O(F * S + M)`` for a dense assay of ``F`` features and ``S``
        samples with ``M`` metadata columns, and ``O(N + F + S + M)`` for a
        sparse assay with ``N`` stored values, which stays sparse: scaling
        and rounding touch only stored values. The scale factors cost
        ``O(S + M)`` (see :func:`compute_scale_factors`).

    Examples:
        Scale every sample to 40 million single-end reads by AUC::

            import recount3 as r3

            scaled = r3.compute.transform_counts(rse)

        Use mapped reads and a smaller target, keeping fractional values::

            scaled = r3.compute.transform_counts(
                rse,
                by="mapped_reads",
                target_read_count=1e6,
                round_to_integers=False,
            )
    """
    rse_cls = _optional.get_ranged_summarizedexperiment_class()
    if not isinstance(rse, rse_cls):
        raise TypeError(
            "rse must be a RangedSummarizedExperiment (BiocPy "
            "summarizedexperiment)."
        )

    assay_name = _resolve_counts_assay_name(rse)

    if not isinstance(round_to_integers, bool):
        raise TypeError("round_to_integers must be a bool.")

    counts = rse.get_assay(assay_name)
    counts_array = (
        counts.astype(float)
        if sparse.issparse(counts)
        else np.asarray(counts, dtype=float)
    )

    scale_factor = compute_scale_factors(
        rse,
        by=by,
        target_read_count=target_read_count,
        target_read_length_bp=target_read_length_bp,
        **kwargs,
    )

    if counts_array.ndim != 2:
        raise ValueError(
            f"{assay_name!r} assay must be 2D (got shape {counts_array.shape})."
        )
    if counts_array.shape[1] != len(scale_factor):
        raise ValueError(
            f"Mismatch between number of samples in {assay_name!r} "
            f"({counts_array.shape[1]}) and number of scale factors "
            f"({len(scale_factor)})."
        )

    scaled = _assay_frame(
        counts_array, rse.get_row_names(), rse.get_column_names()
    ).mul(scale_factor.to_numpy(dtype=float), axis=1)
    return scaled.apply(np.rint) if round_to_integers else scaled
