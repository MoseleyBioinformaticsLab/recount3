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

from __future__ import annotations

from unittest import mock

import pandas as pd
import pytest

from recount3 import _metadata


def test_coerce_col_data_to_pandas_passthrough_dataframe() -> None:
    """A pandas DataFrame is returned unchanged."""
    df = pd.DataFrame({"a": [1, 2]})
    result = _metadata._coerce_col_data_to_pandas(df)
    assert result is df


def test_coerce_col_data_to_pandas_se_like_object() -> None:
    """SE-like object with col_data.to_pandas() is coerced correctly."""
    df = pd.DataFrame({"sample": ["s1", "s2"]})
    se_like = mock.MagicMock()
    se_like.col_data.to_pandas.return_value = df
    result = _metadata._coerce_col_data_to_pandas(se_like)
    assert result is df


def test_coerce_col_data_to_pandas_raises_for_unsupported_type() -> None:
    """TypeError is raised for types that cannot be coerced."""
    with pytest.raises(TypeError, match="pandas.DataFrame"):
        _metadata._coerce_col_data_to_pandas([1, 2, 3])


def test_coerce_numeric_column_all_numeric() -> None:
    """A purely numeric Series is returned as float64."""
    s = pd.Series(["1.0", "2.5", "3"])
    result = _metadata._coerce_numeric_column(s, "score")
    assert list(result) == pytest.approx([1.0, 2.5, 3.0])


def test_coerce_numeric_column_empty_strings_become_na() -> None:
    """Whitespace-only values are coerced to NA."""
    s = pd.Series(["1.0", "  ", "", "4.0"])
    result = _metadata._coerce_numeric_column(s, "score")
    assert result.isna().sum() == 2
    assert result.dropna().tolist() == pytest.approx([1.0, 4.0])


def test_coerce_numeric_column_preserves_na_values() -> None:
    """Explicit NA / NaN values propagate through."""
    s = pd.Series([1.0, None, 3.0])
    result = _metadata._coerce_numeric_column(s, "score")
    assert result.isna().sum() == 1


def test_coerce_numeric_column_raises_for_non_numeric_values() -> None:
    """Non-numeric, non-NA values raise ValueError."""
    s = pd.Series(["1.0", "abc", "3.0"])
    with pytest.raises(ValueError, match="non-numeric"):
        _metadata._coerce_numeric_column(s, "score")


def test_canonical_identifier_series_int_and_float_agree() -> None:
    """The same ID renders identically whichever numeric dtype it got."""
    as_int = _metadata.canonical_identifier_series(pd.Series([123488]))
    as_float = _metadata.canonical_identifier_series(pd.Series([123488.0]))
    assert list(as_int) == ["123488"]
    assert list(as_float) == list(as_int)


def test_canonical_identifier_series_preserves_missing() -> None:
    """Missing entries stay missing rather than becoming text."""
    result = _metadata.canonical_identifier_series(
        pd.Series([100.0, None, 101.0])
    )
    assert list(result)[0] == "100"
    assert pd.isna(list(result)[1])
    assert list(result)[2] == "101"
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_keeps_non_integral_numbers() -> None:
    """A value that is not a whole number is not narrowed."""
    result = _metadata.canonical_identifier_series(pd.Series([1.5, 2.0]))
    assert list(result) == ["1.5", "2.0"]


def test_canonical_identifier_series_text_unchanged() -> None:
    result = _metadata.canonical_identifier_series(pd.Series(["SRR1", "SRR2"]))
    assert list(result) == ["SRR1", "SRR2"]


def test_canonical_identifier_series_booleans_unchanged() -> None:
    result = _metadata.canonical_identifier_series(pd.Series([True, False]))
    assert list(result) == ["True", "False"]


def test_canonical_identifier_series_nullable_integer() -> None:
    values = pd.Series([100, None], dtype="Int64")
    result = _metadata.canonical_identifier_series(values)
    assert list(result)[0] == "100"
    assert pd.isna(list(result)[1])


def test_canonical_identifier_series_all_missing() -> None:
    result = _metadata.canonical_identifier_series(
        pd.Series([pd.NA, pd.NA], dtype="object")
    )
    assert result.isna().all()
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_empty() -> None:
    result = _metadata.canonical_identifier_series(
        pd.Series([], dtype="float64")
    )
    assert len(result) == 0
    assert str(result.dtype) == "string"


def test_canonical_identifier_series_inexact_float_left_alone() -> None:
    """Beyond 2**53 a float cannot be trusted as an exact integer."""
    values = pd.Series([float(2**53 + 2)])
    result = _metadata.canonical_identifier_series(values)
    assert list(result) == [str(values.iloc[0])]


def test_resolve_metadata_column_exact_match() -> None:
    """An exact column name match returns the correct Series."""
    df = pd.DataFrame({"recount_qc.star.reads": [100, 200]})
    result = _metadata._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [100, 200]


def test_resolve_metadata_column_case_insensitive_match() -> None:
    """Column lookup is case-insensitive."""
    df = pd.DataFrame({"RECOUNT_QC.Star.Reads": [1, 2]})
    result = _metadata._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [1, 2]


def test_resolve_metadata_column_dot_to_dunder_fallback() -> None:
    """First '.' separator falls back to '__' when exact match fails."""
    df = pd.DataFrame({"recount_qc__star.reads": [10, 20]})
    result = _metadata._resolve_metadata_column(df, "recount_qc.star.reads")
    assert list(result) == [10, 20]


def test_resolve_metadata_column_raises_when_not_found() -> None:
    """ValueError is raised when the column cannot be resolved."""
    df = pd.DataFrame({"other_col": [1]})
    with pytest.raises(ValueError, match="not found"):
        _metadata._resolve_metadata_column(df, "missing.column")


def test_resolve_metadata_column_no_dot_raises_directly() -> None:
    """A column with no '.' and no match raises ValueError immediately."""
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError, match="not found"):
        _metadata._resolve_metadata_column(df, "b")


def test_resolve_metadata_column_not_found_message() -> None:
    """The error names the column and explains the namespace separator."""
    df = pd.DataFrame({"a": [1]})
    with pytest.raises(ValueError) as excinfo:
        _metadata._resolve_metadata_column(df, "Missing.Column")
    assert str(excinfo.value) == (
        "Required metadata column 'Missing.Column' not found. If your "
        "metadata uses '__' as a namespace separator, pass the actual column "
        "name explicitly."
    )


def test_resolve_metadata_column_name_returns_the_actual_label() -> None:
    """The label is returned as stored, not as requested."""
    names = ["external_id", "RECOUNT_QC__Star.Reads"]
    assert (
        _metadata._resolve_metadata_column_name(names, "recount_qc.star.reads")
        == "RECOUNT_QC__Star.Reads"
    )


def test_resolve_metadata_column_name_last_match_wins() -> None:
    """Labels that differ only in case resolve to the last one."""
    names = ["Reads", "READS"]
    assert _metadata._resolve_metadata_column_name(names, "reads") == "READS"


def test_resolve_metadata_column_name_prefers_an_exact_spelling() -> None:
    """The '__' spelling is only tried when the dotted one is absent."""
    names = ["recount_qc__star.reads", "recount_qc.star.reads"]
    assert (
        _metadata._resolve_metadata_column_name(names, "recount_qc.star.reads")
        == "recount_qc.star.reads"
    )


def test_metadata_identifier_exact_float_limit_preserves_index() -> None:
    index = pd.Index(["second", "first", "absent"], name="sample")
    values = pd.Series([float(2**53), -float(2**53), None], index=index)
    expected = pd.Series(
        [str(2**53), str(-(2**53)), pd.NA], index=index, dtype="string"
    )
    pd.testing.assert_series_equal(
        _metadata.canonical_identifier_series(values), expected
    )
