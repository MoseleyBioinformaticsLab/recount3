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
"""Resolve sample metadata fields and normalize identifiers across tables.

Count calculations in :mod:`recount3.compute` accept pandas sample metadata
or experiment column data. New experiments use ``table.column`` names.
Compute and SRA attribute lookups also accept the legacy ``table__column``
spelling. Numeric conversion treats blank strings as missing and reports
nonnumeric values.

For joins and sample matching, :func:`canonical_identifier_series` produces
text keys while preserving missing values. For example, a ``rail_id`` parsed
as the integer ``123`` in one table can match the same identifier parsed as
``123.0`` in a numeric column with missing entries in another.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import pandas as pd

_MAX_EXACT_FLOAT_INTEGER = 2**53
_NAMESPACE_SEPARATOR = "."
_LEGACY_NAMESPACE_SEPARATOR = "__"


def _coerce_col_data_to_pandas(sample_metadata_source: Any) -> pd.DataFrame:
    """Coerce sample metadata into a :class:`~pandas.DataFrame`.

    Args:
        sample_metadata_source: Either a :class:`~pandas.DataFrame` or a BiocPy
            ``(Ranged)SummarizedExperiment``-like object whose ``col_data`` has
            a ``to_pandas()`` method.

    Returns:
        A :class:`~pandas.DataFrame` of sample metadata. A DataFrame input is
        returned as is, without copying.

    Raises:
        TypeError: If ``sample_metadata_source`` is neither of these.

    Examples:
        >>> samples = pd.DataFrame({"external_id": ["SRR1", "SRR2"]})
        >>> _coerce_col_data_to_pandas(samples) is samples
        True

        Read the column data of an experiment::

            samples = _coerce_col_data_to_pandas(rse)
    """
    if isinstance(sample_metadata_source, pd.DataFrame):
        return sample_metadata_source

    if hasattr(sample_metadata_source, "col_data") and hasattr(
        sample_metadata_source.col_data, "to_pandas"
    ):
        return sample_metadata_source.col_data.to_pandas()

    raise TypeError(
        "Expected a pandas.DataFrame or a SummarizedExperiment-like "
        "object with `col_data.to_pandas()`."
    )


def _coerce_numeric_column(series: pd.Series, column_name: str) -> pd.Series:
    """Coerce a Series to numeric, erroring on non-numeric non-missing values.

    Blank and whitespace-only strings count as missing.

    Args:
        series: Input Series.
        column_name: Name used for error messages.

    Returns:
        A ``float64`` Series with the same index, with missing values as NaN.

    Raises:
        ValueError: If non-missing values cannot be coerced to numeric. The
            message lists up to three of them.

    Examples:
        >>> _coerce_numeric_column(pd.Series(["1.5", " ", "2"]), "auc").tolist()
        [1.5, nan, 2.0]
        >>> try:
        ...     _coerce_numeric_column(pd.Series(["1.5", "high"]), "auc")
        ... except ValueError as exc:
        ...     print(str(exc).split(" (")[1])
        examples: ['high']).
    """
    cleaned = series.replace(r"^\s*$", pd.NA, regex=True)

    numeric = pd.to_numeric(cleaned, errors="coerce")

    invalid = cleaned.notna() & numeric.isna()
    if invalid.any():
        examples = cleaned[invalid].head(3).tolist()
        raise ValueError(
            f"Metadata column {column_name!r} contains non-numeric values "
            f"(examples: {examples!r})."
        )
    return numeric.astype(float)


def canonical_identifier_series(values: pd.Series) -> pd.Series:
    """Render identifiers as text in a way that does not depend on dtype.

    recount3 ships each metadata table for a project as its own TSV, and
    each is parsed independently. A numeric identifier such as ``rail_id``
    can therefore land as ``int64`` in one table and as ``float64`` in
    another, because a single blank cell is enough to make pandas widen
    the column. Stringifying those two columns directly yields ``"123488"``
    and ``"123488.0"``, which no longer compare equal, so an inner join on
    the identifier silently collapses to zero rows. R never sees this
    because ``merge()`` compares the parsed numbers rather than their text
    form.

    Numeric columns whose present values are all whole numbers (and, for
    floats, small enough to be represented exactly) are therefore rendered
    through an integer, so the text depends only on the value. Everything
    else -- including non-integral numbers, text and booleans -- is
    stringified unchanged.

    Args:
        values: An identifier column parsed from a recount3 table.

    Returns:
        A ``string``-dtype Series with the same index as ``values``, with
        missing entries preserved as :data:`pandas.NA`.

    Examples:
        Two tables that parsed the same identifier differently still agree
        on the canonical text::

            >>> import pandas as pd
            >>> from recount3 import _metadata
            >>> canonical = _metadata.canonical_identifier_series
            >>> list(canonical(pd.Series([123488])))
            ['123488']
            >>> list(canonical(pd.Series([123488.0, None])))
            ['123488', <NA>]

        Text and fractional numbers keep their own string form::

            >>> list(canonical(pd.Series(["SRR387777", "007"])))
            ['SRR387777', '007']
            >>> list(canonical(pd.Series([1.0, 2.5])))
            ['1.0', '2.5']
    """
    if pd.api.types.is_bool_dtype(values):
        return values.astype("string")
    if not pd.api.types.is_numeric_dtype(values):
        return values.astype("string")

    numeric = pd.to_numeric(values, errors="coerce")
    present = numeric.dropna()
    if not present.empty:
        if not bool((present == present.round()).all()):
            return values.astype("string")
        if pd.api.types.is_float_dtype(numeric) and not bool(
            (present.abs() <= _MAX_EXACT_FLOAT_INTEGER).all()
        ):
            return values.astype("string")

    canonical = pd.Series(pd.NA, index=values.index, dtype="string")
    if not present.empty:
        canonical.loc[present.index] = present.astype("int64").astype("string")
    return canonical


def _metadata_column_candidates(name: str) -> tuple[str, ...]:
    """List the spellings to try for a column, most specific first.

    Try the requested spelling first, then swap only the table separator. The
    field itself can contain dots or double underscores, as in
    ``recount_qc.star.average_mapped_length`` or ``custom.score__2``.

    Args:
        name: Requested column name in either spelling.

    Returns:
        The requested name, followed by its counterpart with the other table
        separator. A name without a table separator is returned alone.

    Examples:
        >>> _metadata_column_candidates("recount_qc.star.mapped_reads")
        ('recount_qc.star.mapped_reads', 'recount_qc__star.mapped_reads')
        >>> _metadata_column_candidates("custom__score__2")
        ('custom__score__2', 'custom.score__2')
        >>> _metadata_column_candidates("external_id")
        ('external_id',)
    """
    prefix, dot, field = name.partition(_NAMESPACE_SEPARATOR)
    if _LEGACY_NAMESPACE_SEPARATOR in prefix:
        return name, name.replace(
            _LEGACY_NAMESPACE_SEPARATOR, _NAMESPACE_SEPARATOR, 1
        )
    if dot:
        return name, f"{prefix}{_LEGACY_NAMESPACE_SEPARATOR}{field}"
    return (name,)


def _resolve_metadata_column(
    metadata: pd.DataFrame,
    column_name: str,
) -> pd.Series:
    """Select a metadata column using the current or legacy spelling.

    Args:
        metadata: Sample metadata.
        column_name: Column name to resolve, in either spelling and any case.

    Returns:
        The resolved column as a pandas Series.

    Raises:
        ValueError: If the column cannot be found.

    Examples:
        >>> samples = pd.DataFrame({"sra__sample_title": ["liver", "brain"]})
        >>> _resolve_metadata_column(samples, "sra.sample_title").tolist()
        ['liver', 'brain']
    """
    return metadata[
        _resolve_metadata_column_name(metadata.columns, column_name)
    ]


def _resolve_metadata_column_name(
    column_names: Iterable[Any],
    column_name: str,
) -> Any:
    """Return the actual label that :func:`_resolve_metadata_column` selects.

    Try the requested separator before its alternative. Matching is
    case-insensitive and the last label with a matching spelling wins.

    Args:
        column_names: Available column labels, in order.
        column_name: Column name to resolve.

    Returns:
        The matching label, exactly as it appears in ``column_names``.

    Raises:
        ValueError: If no label matches.

    Examples:
        >>> labels = ["external_id", "SRA.sample_title"]
        >>> _resolve_metadata_column_name(labels, "sra__sample_title")
        'SRA.sample_title'
        >>> _resolve_metadata_column_name(labels, "sra.platform")
        Traceback (most recent call last):
            ...
        ValueError: Required metadata column 'sra.platform' not found.
    """
    lower_to_actual = {str(c).lower(): c for c in column_names}
    for candidate in _metadata_column_candidates(column_name.lower()):
        if candidate in lower_to_actual:
            return lower_to_actual[candidate]

    raise ValueError(f"Required metadata column {column_name!r} not found.")
