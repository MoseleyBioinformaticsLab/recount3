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
    frame = pd.DataFrame({"a": [1, 2]})
    result = _metadata._coerce_col_data_to_pandas(frame)
    assert result is frame


def test_coerce_col_data_to_pandas_se_like_object() -> None:
    """SE-like object with col_data.to_pandas() is coerced correctly."""
    frame = pd.DataFrame({"sample": ["s1", "s2"]})
    se_like = mock.MagicMock()
    se_like.col_data.to_pandas.return_value = frame
    result = _metadata._coerce_col_data_to_pandas(se_like)
    assert result is frame


def test_coerce_col_data_to_pandas_raises_for_unsupported_type() -> None:
    """TypeError is raised for types that cannot be coerced."""
    with pytest.raises(TypeError, match="pandas.DataFrame"):
        _metadata._coerce_col_data_to_pandas([1, 2, 3])


@pytest.mark.parametrize(
    "values, expected, missing",
    [
        pytest.param(["1.0", "2.5", "3"], [1.0, 2.5, 3.0], 0, id="numeric"),
        pytest.param(
            ["1.0", "  ", "", "4.0"], [1.0, 4.0], 2, id="blank-strings"
        ),
        pytest.param([1.0, None, 3.0], [1.0, 3.0], 1, id="existing-na"),
    ],
)
def test_coerce_numeric_column_preserves_values_and_missingness(
    values, expected, missing
) -> None:
    result = _metadata._coerce_numeric_column(pd.Series(values), "score")
    assert result.isna().sum() == missing
    assert result.dropna().tolist() == pytest.approx(expected)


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


@pytest.mark.parametrize(
    "label",
    [
        pytest.param("recount_qc.star.reads", id="exact"),
        pytest.param("RECOUNT_QC.Star.Reads", id="case-insensitive"),
        pytest.param("recount_qc__star.reads", id="namespace-fallback"),
    ],
)
def test_resolve_metadata_column_returns_series(label: str) -> None:
    metadata = pd.DataFrame({label: [100, 200]})
    result = _metadata._resolve_metadata_column(
        metadata, "recount_qc.star.reads"
    )
    pd.testing.assert_series_equal(result, metadata[label])


@pytest.mark.parametrize(
    "requested",
    [
        pytest.param("missing.column", id="dotted"),
        pytest.param("missing", id="undotted"),
    ],
)
def test_resolve_metadata_column_raises_when_not_found(requested: str) -> None:
    metadata = pd.DataFrame({"other_col": [1]})
    with pytest.raises(ValueError, match="not found"):
        _metadata._resolve_metadata_column(metadata, requested)


@pytest.mark.parametrize(
    ("requested", "stored"),
    [
        ("recount_qc__star.reads", "RECOUNT_QC.Star.Reads"),
        ("custom.score__2", "custom__score__2"),
        ("custom__score__2", "custom.score__2"),
    ],
)
def test_resolution_changes_only_the_table_separator(requested, stored):
    assert (
        _metadata._resolve_metadata_column_name([stored], requested) == stored
    )


def test_resolution_does_not_rewrite_the_field_itself() -> None:
    with pytest.raises(ValueError, match="custom.score__2"):
        _metadata._resolve_metadata_column_name(
            ["custom.score.2"], "custom.score__2"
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


@pytest.mark.parametrize(
    "requested", ["recount_qc.star.reads", "recount_qc__star.reads"]
)
def test_resolve_metadata_column_name_prefers_an_exact_spelling(requested):
    names = ["recount_qc__star.reads", "recount_qc.star.reads"]
    assert (
        _metadata._resolve_metadata_column_name(names, requested) == requested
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
