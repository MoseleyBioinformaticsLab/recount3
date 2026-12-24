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
"""Genomic ranges for the features of a count matrix.

Gene and exon ranges come from GTF annotations, and junction ranges come from
the ``RR`` coordinate sidecar of each junction matrix. These helpers read
both sources, validate their coordinates, and align the ranges to the counted
features. Tables use the column names ``seqnames``, ``starts``, ``ends``, and
``strand`` with one-based inclusive coordinates.

Every failure to derive ranges raises a :class:`~recount3.errors.RangesError`
subclass that says whether the source was missing, unavailable, malformed, or
did not cover the counts.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
import contextlib
import gzip
import io
import logging
import pathlib
import re
from typing import Any
import zlib

import numpy as np
import pandas as pd

from recount3 import _selection
from recount3 import errors
from recount3 import resource as r3_resource

_EXON_ID_ATTR_RE = re.compile(r'\bexon_id\s+"([^"]+)"')
_RECOUNT_EXON_ID_ATTR_RE = re.compile(r'\brecount_exon_id\s+"([^"]+)"')
_GTF_ATTR_PAIR_RE = re.compile(
    r'(?P<key>[^\s;"]+)\s+'
    r'(?:"(?P<quoted>[^"]*)"|(?P<bare>[^;"]*?))'
    r"\s*(?:;|$)"
)
_ENSEMBL_VERSION_SUFFIX_RE = r"\.\d+$"
_RR_SOURCE = "RR coordinate file"


@contextlib.contextmanager
def _range_file_errors(source: str) -> Iterator[None]:
    """Translate file failures only while retrieving or reading ranges.

    Args:
        source: What is being read, for the error message, such as
            ``"annotation"``.

    Yields:
        None. The body of the ``with`` statement reads the file.

    Raises:
        recount3.errors.RangesParseError: If the body finds damaged, empty or
            malformed content.
        recount3.errors.RangesRetrievalError: If the body fails to download or
            open the file. Other exceptions propagate unchanged.

    Examples:
        >>> with _range_file_errors("GTF"):
        ...     raise EOFError("truncated")
        Traceback (most recent call last):
            ...
        recount3.errors.RangesParseError: The GTF could not be parsed: truncated
    """
    try:
        yield
    except (
        errors.LoadError,
        EOFError,
        gzip.BadGzipFile,
        pd.errors.EmptyDataError,
        pd.errors.ParserError,
        UnicodeError,
        zlib.error,
    ) as exc:
        raise errors.RangesParseError(
            f"The {source} could not be parsed: {exc}"
        ) from exc
    except (errors.DownloadError, OSError) as exc:
        raise errors.RangesRetrievalError(
            f"The {source} could not be retrieved: {exc}"
        ) from exc


@contextlib.contextmanager
def _range_value_errors() -> Iterator[None]:
    """Report invalid numeric or coordinate values from GTF and RR files.

    Yields:
        None. The body of the ``with`` statement converts or checks values.

    Raises:
        recount3.errors.RangesParseError: If the body raises :exc:`TypeError`,
            :exc:`ValueError` or :exc:`OverflowError`.

    Examples:
        >>> with _range_value_errors():
        ...     raise ValueError("Invalid genomic strand.")
        Traceback (most recent call last):
            ...
        recount3.errors.RangesParseError: Invalid genomic strand.
    """
    try:
        yield
    except (TypeError, ValueError, OverflowError) as exc:
        raise errors.RangesParseError(str(exc)) from exc


def _classify_ranges_failure(
    exc: errors.RangesError, *, source: str = "annotation"
) -> str:
    """Describe why genomic ranges could not be derived.

    Four outcomes are worth telling apart, because the user action differs
    for each: nothing to derive ranges from was in the bundle; the file
    could not be retrieved (worth retrying, or a mirror problem); it was
    retrieved but could not be parsed (damaged or unexpected content); or
    it parsed cleanly but does not describe every counted feature (a
    mismatch, fixed by selecting the matching ``annotation_extension``).

    Args:
      exc: The exception raised while deriving ranges.
      source: What ranges were to be read from, for the returned phrase --
        ``"annotation"`` for gene and exon units, the RR coordinate file
        for junctions.

    Returns:
      A short human-readable phrase naming the outcome.

    Examples:
        >>> _classify_ranges_failure(errors.RangesCoverageError("G1 missing"))
        'the annotation does not cover every counted feature'
        >>> _classify_ranges_failure(
        ...     errors.RangesRetrievalError("HTTP 503"), source=_RR_SOURCE
        ... )
        'the RR coordinate file could not be retrieved'
    """
    match exc:
        case errors.MissingRangesError():
            return f"no {source} providing genomic ranges was in the bundle"
        case errors.RangesCoverageError():
            return f"the {source} does not cover every counted feature"
        case errors.RangesRetrievalError():
            return f"the {source} could not be retrieved"
        case errors.RangesParseError():
            return f"the {source} could not be parsed"
        case _:
            return f"the {source} could not provide genomic ranges"


def _validate_coordinates(ranges: pd.DataFrame) -> None:
    """Validate one-based inclusive coordinates and normalized strand values.

    Args:
        ranges: Range table containing ``seqnames``, ``starts``, ``ends``, and
            ``strand``. Starts and ends must be finite integers with
            ``1 <= starts <= ends``; strands must be ``+``, ``-``, or ``*``.

    Raises:
        KeyError: If a required coordinate column is absent.
        ValueError: If coordinates or strands are missing or invalid.

    Note:
        ``O(F)`` for ``F`` ranges: a fixed number of vectorized passes.

    Examples:
        >>> ranges = pd.DataFrame(
        ...     {
        ...         "seqnames": ["chr1"],
        ...         "starts": [14409],
        ...         "ends": [11869],
        ...         "strand": ["+"],
        ...     }
        ... )
        >>> _validate_coordinates(ranges)
        Traceback (most recent call last):
            ...
        ValueError: Genomic coordinates must be positive inclusive intervals.
    """
    if ranges[["seqnames", "starts", "ends", "strand"]].isna().any().any():
        raise ValueError(
            "Range table contains missing values in coordinate columns."
        )
    for col in ("starts", "ends"):
        values = pd.to_numeric(ranges[col], errors="raise").to_numpy(
            dtype=float
        )
        if not np.isfinite(values).all() or (values != np.floor(values)).any():
            raise ValueError("Genomic coordinates must be finite integers.")
    if (pd.to_numeric(ranges["starts"]) < 1).any() or (
        pd.to_numeric(ranges["ends"]) < pd.to_numeric(ranges["starts"])
    ).any():
        raise ValueError(
            "Genomic coordinates must be positive inclusive intervals."
        )
    if not ranges["strand"].isin(["+", "-", "*"]).all():
        raise ValueError("Invalid genomic strand.")


def _normalize_range_coordinates(ranges: pd.DataFrame) -> None:
    """Validate file coordinates before converting them to integers.

    Args:
        ranges: Range table as described for :func:`_validate_coordinates`. Its
            ``starts`` and ``ends`` columns are replaced in place by int64
            columns.

    Raises:
        KeyError: If a required coordinate column is absent.
        recount3.errors.RangesParseError: If coordinates or strands are missing
            or invalid.

    Examples:
        >>> ranges = pd.DataFrame(
        ...     {
        ...         "seqnames": ["chr1"],
        ...         "starts": ["11869"],
        ...         "ends": ["14409"],
        ...         "strand": ["+"],
        ...     }
        ... )
        >>> _normalize_range_coordinates(ranges)
        >>> ranges["starts"].tolist()
        [11869]
    """
    with _range_value_errors():
        _validate_coordinates(ranges)
        for col in ("starts", "ends"):
            ranges[col] = pd.to_numeric(ranges[col]).astype("int64")


def _parse_gtf_attributes(attrs: pd.Series) -> pd.DataFrame:
    """Parse a GTF attributes column into a wide (column-per-key) DataFrame.

    Values are read with GTF quoting rules, matching
    ``rtracklayer::import.gff``: a double-quoted value is taken whole, so
    ``gene_name "has;semicolon"`` keeps its semicolon and an empty
    ``gene_name ""`` yields an empty string rather than a missing one.
    Unquoted values such as ``level 2`` run to the delimiting semicolon.

    Reading quoted values as a unit is what keeps the scan aligned with the
    field: stopping at a separator inside quotes would leave the remainder
    of that value to be rescanned, and its trailing words would be parsed
    as further ``key value`` pairs and become spurious columns.

    Repeated keys retain their last value. Missing attribute strings produce
    rows with missing values; the input index is preserved.

    Note:
        ``O(L + G * K)`` for ``G`` rows, ``L`` characters of attributes and
        ``K`` distinct keys: the scan reads each character a bounded number
        of times, and the result has ``G * K`` cells. The scan runs in
        Python one row at a time, so it dominates the cost of building exon
        ranges from a large annotation, though no algorithm can read the
        attributes in less than ``O(L)``.

    Args:
      attrs: Series containing raw GTF attribute strings.

    Returns:
      DataFrame indexed like ``attrs``, with one column per attribute key.

    Examples:
        >>> _parse_gtf_attributes(
        ...     pd.Series(['gene_id "G1"; level 2;', 'gene_name "a;b";'])
        ... )
          gene_id level gene_name
        0      G1     2       NaN
        1     NaN   NaN       a;b
    """
    rows = []
    for value in attrs.fillna(""):
        row = {}
        for match in _GTF_ATTR_PAIR_RE.finditer(str(value)):
            key = match.group("key")
            quoted = match.group("quoted")
            row[key] = quoted if quoted is not None else match.group("bare")
        rows.append(row)
    return pd.DataFrame(rows, index=attrs.index)


def _coerce_gtf_phase_column(phase_column: pd.Series) -> pd.Series:
    """Coerce a GTF frame/phase column to a nullable integer Series.

    GTF "frame" (a.k.a. phase) is typically one of {"0", "1", "2"} or "."
    for features where it is not applicable. This returns a pandas nullable
    integer (Int64) Series where "." and missing values become <NA>. Other
    integers also become <NA>, with a logged warning.

    Args:
      phase_column: A Series containing the 8th GTF column ("frame"/phase).

    Returns:
      A pandas Series of dtype Int64 with values in {0, 1, 2} or <NA>.

    Raises:
      TypeError: If a value is a fractional number, which the integer dtype
        cannot hold.

    Examples:
        >>> _coerce_gtf_phase_column(pd.Series(["0", ".", "2"])).tolist()
        [0, <NA>, 2]
    """
    frame_str = phase_column.astype("string").str.strip()

    # GTF uses "." to indicate missing.
    frame_str = frame_str.replace(
        {".": pd.NA, "": pd.NA}  # pyright: ignore[reportArgumentType]
    )  # pyright: ignore[reportArgumentType]

    phase = pd.to_numeric(frame_str, errors="coerce").astype("Int64")

    # Validate: phase should be 0/1/2 when present.
    invalid = phase.notna() & ~phase.isin([0, 1, 2])
    if invalid.any():
        bad_values = sorted(
            {str(v) for v in frame_str[invalid].dropna().unique()}
        )
        logging.warning(
            "GTF phase/frame column contains unexpected values; "
            "coercing them to <NA>. Values=%s",
            bad_values[:10],
        )
        phase = phase.mask(invalid, pd.NA)

    return phase


def _coerce_gtf_bp_length(
    score: pd.Series,
    *,
    starts: pd.Series,  # noqa: ARG001 - Retains the existing keyword.
    ends: pd.Series,  # noqa: ARG001 - Retains the existing keyword.
) -> pd.Series:
    """Parse covered feature lengths from the GTF score column.

    Args:
        score: GTF score values encoding covered lengths in bases. Dots and
            empty strings denote missing lengths.
        starts: One-based start coordinates, retained for call compatibility;
            these do not participate in the conversion.
        ends: Inclusive end coordinates, retained for call compatibility;
            these do not participate in the conversion.

    Returns:
        Numeric lengths with missing scores preserved. Covered gene lengths
        can differ from genomic spans, so coordinates are not used as a
        fallback.

    Raises:
        ValueError: If a nonmissing score cannot be converted to a number.

    Examples:
        >>> _coerce_gtf_bp_length(
        ...     pd.Series(["1735", "."]),
        ...     starts=pd.Series([11869, 14404]),
        ...     ends=pd.Series([14409, 29570]),
        ... ).tolist()
        [1735.0, nan]
    """
    return pd.to_numeric(score.replace({".": pd.NA, "": pd.NA}), errors="raise")


def _strip_ensembl_version(values: pd.Series) -> pd.Series:
    """Strip trailing Ensembl version suffix (e.g. ENSG... .12 -> ENSG...).

    Args:
      values: Series of identifiers.

    Returns:
      Series of dtype "string" without surrounding whitespace or a trailing
      ``.<digits>``.

    Examples:
        >>> _strip_ensembl_version(
        ...     pd.Series(["ENSG00000223972.5", "ENSG00000223972.5_PAR_Y"])
        ... ).tolist()
        ['ENSG00000223972', 'ENSG00000223972.5_PAR_Y']
    """
    return (
        values.astype("string")
        .str.strip()
        .str.replace(_ENSEMBL_VERSION_SUFFIX_RE, "", regex=True)
    )


def _read_gtf_dataframe(path: pathlib.Path) -> pd.DataFrame:
    """Read a GTF(.gz) annotation resource into a DataFrame.

    The result contains the standard 9 GTF columns, including the
    ``attributes`` field. Values stay text except for ``start`` and ``end``,
    where text that is not a number becomes NaN. Unstranded ``.`` values
    become ``*``. Lines that start with ``#`` are skipped.

    Args:
      path: Local path to a GTF file, compressed if its name ends in ``.gz``.

    Returns:
      A :class:`pandas.DataFrame` with columns::

          seqname, source, feature, start, end, score, strand,
          frame, attributes

    Raises:
      OSError: If the file cannot be opened or is not valid gzip data.
      EOFError: If the compressed data is truncated.
      zlib.error: If the compressed data is damaged.
      UnicodeDecodeError: If the text is not UTF-8.
      pandas.errors.EmptyDataError: If the file has no feature rows.
      pandas.errors.ParserError: If rows have more fields than the first one.
      recount3.errors.RangesParseError: If the table does not have nine columns.

    Examples:
        ::

            res = r3.search_annotations(
                organism="human",
                genomic_unit="gene",
                annotation_extension="G026",
            )[0]
            gtf = _read_gtf_dataframe(res.ensure_cached())
            gtf[["seqname", "feature", "start", "end"]].head()
    """
    cols = [
        "seqname",
        "source",
        "feature",
        "start",
        "end",
        "score",
        "strand",
        "frame",
        "attributes",
    ]
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as handle:  # type: ignore[arg-type]
        rows = b"".join(line for line in handle if not line.startswith(b"#"))
    gtf = pd.read_csv(io.BytesIO(rows), sep="\t", header=None, dtype=str)

    if gtf.shape[1] != len(cols):
        raise errors.RangesParseError(
            f"Expected nine GTF columns in {path.name!r}, found {gtf.shape[1]}."
        )
    gtf.columns = cols
    gtf["strand"] = gtf["strand"].replace(".", "*")

    for col in ("start", "end"):
        gtf[col] = pd.to_numeric(gtf[col], errors="coerce")

    return gtf


def _ranges_from_gtf(
    gtf: pd.DataFrame,
    *,
    feature_kind: str,
) -> pd.DataFrame:
    """Extract feature coordinates and annotation metadata from a GTF table.

    Args:
        gtf: Parsed GTF columns including ``feature``, ``seqname``, ``start``,
            ``end``, ``strand``, ``source``, ``score``, ``frame``, and
            ``attributes``.
        feature_kind: Feature type to retain: ``"gene"`` or ``"exon"``.

    Returns:
        A table with one-based inclusive coordinates, ``feature_id``, source,
        feature type, covered ``bp_length``, nullable phase, and parsed GTF
        attributes. Gene IDs come from ``gene_id``; exon IDs prefer
        ``recount_exon_id`` over ``exon_id``. Missing IDs fall back to
        coordinate strings, which may not match the count IDs. Duplicate IDs
        with identical ranges retain separate annotation rows. No matching
        features produces an empty coordinate/ID table.

    Raises:
        KeyError: If a required GTF column is missing.
        recount3.errors.RangesParseError: If coordinate or attribute values
            are invalid or duplicate IDs describe conflicting ranges.

    Note:
        ``O(G + L + G_k * K)`` for ``G`` GTF rows, ``G_k`` rows of the
        requested kind, ``L`` characters of their attributes and ``K``
        attribute keys. Selecting the rows is one pass; parsing their
        attributes (:func:`_parse_gtf_attributes`) dominates; the duplicate
        check hashes the IDs.

    Examples:
        >>> gtf = pd.DataFrame(
        ...     {
        ...         "seqname": ["chr1"],
        ...         "source": ["HAVANA"],
        ...         "feature": ["gene"],
        ...         "start": [11869],
        ...         "end": [14409],
        ...         "score": ["1735"],
        ...         "strand": ["+"],
        ...         "frame": ["."],
        ...         "attributes": ['gene_id "G1"; gene_name "DDX11L1";'],
        ...     }
        ... )
        >>> ranges = _ranges_from_gtf(gtf, feature_kind="gene")
        >>> ranges[["feature_id", "starts", "ends", "bp_length", "gene_name"]]
          feature_id  starts   ends  bp_length gene_name
        0         G1   11869  14409       1735   DDX11L1
        >>> _ranges_from_gtf(gtf, feature_kind="exon").empty
        True
    """
    features = gtf.loc[gtf["feature"] == feature_kind].copy()
    if features.empty:
        return pd.DataFrame(
            columns=["seqnames", "starts", "ends", "strand", "feature_id"]
        )

    attrs = features["attributes"].astype("string")
    attrs_wide = _parse_gtf_attributes(attrs)

    if feature_kind == "gene" and "gene_id" in attrs_wide.columns:
        feature_ids = attrs_wide["gene_id"].astype("string")
    elif feature_kind != "gene" and "recount_exon_id" in attrs_wide.columns:
        feature_ids = attrs_wide["recount_exon_id"].astype("string")
    elif feature_kind != "gene" and "exon_id" in attrs_wide.columns:
        feature_ids = attrs_wide["exon_id"].astype("string")
    else:
        feature_ids = attrs.str.extract(
            _RECOUNT_EXON_ID_ATTR_RE,
            expand=False,
        )
        missing = feature_ids.isna()
        if missing.any():  # pragma: no branch
            exon_ids = attrs[missing].str.extract(
                _EXON_ID_ATTR_RE,
                expand=False,
            )
            feature_ids = feature_ids.fillna(exon_ids)

    missing = feature_ids.isna()
    if missing.any():
        coords = (
            features.loc[missing, "seqname"].astype(str)
            + "|"
            + features.loc[missing, "start"].astype(str)
            + "|"
            + features.loc[missing, "end"].astype(str)
            + "|"
            + features.loc[missing, "strand"].astype(str)
        )
        feature_ids.loc[missing] = coords.to_numpy()

    with _range_value_errors():
        lengths = _coerce_gtf_bp_length(
            features["score"], starts=features["start"], ends=features["end"]
        )
        phase = _coerce_gtf_phase_column(features["frame"])

    out = pd.DataFrame(
        {
            "seqnames": features["seqname"].astype("string"),
            "starts": features["start"],
            "ends": features["end"],
            "strand": features["strand"].astype("string"),
            "feature_id": feature_ids.astype("string"),
            "source": features["source"].astype("string"),
            "type": features["feature"].astype("string"),
            "bp_length": lengths,
            "phase": phase,
        },
        index=features.index,
    )

    _normalize_range_coordinates(out)

    if not attrs_wide.empty:
        attrs_extra = attrs_wide.drop(columns=out.columns, errors="ignore")
        out = out.join(attrs_extra)

    if "level" in out.columns:
        with _range_value_errors():
            out["level"] = pd.to_numeric(out["level"], errors="coerce").astype(
                "Int64"
            )

    if out["feature_id"].duplicated().any():
        dup_mask = out["feature_id"].duplicated(keep=False)
        dup = out.loc[
            dup_mask,
            ["feature_id", "seqnames", "starts", "ends", "strand"],
        ]
        nunique = dup.groupby("feature_id")[
            ["seqnames", "starts", "ends", "strand"]
        ].nunique()
        conflicting = nunique.max(axis=1) > 1
        if conflicting.any():
            example_ids = list(nunique[conflicting].index[:5])
            raise errors.RangesParseError(
                "GTF contains duplicate feature_id values with conflicting "
                f"genomic ranges (example feature_id values: {example_ids})."
            )

    return out


def _align_ranges_to_features(
    ranges: pd.DataFrame,
    *,
    feature_ids: Sequence[str],
) -> pd.DataFrame:
    """Align annotation ranges to a list of feature IDs.

    Tries exact feature_id matching first. If any features are missing,
    tries a secondary match after stripping Ensembl version suffixes
    ('.<digits>') on both sides.

    Duplicate IDs are matched by occurrence when multiplicities agree. An empty
    feature request produces a valid empty range table. Output order always
    follows the requested features.

    Steps

    1. If the annotation lists exactly the requested IDs in the requested
       order, it is relabeled and returned.
    2. If either side repeats an ID, the k-th occurrence of an ID is matched
       to its k-th occurrence on the other side, after checking that both
       sides repeat it equally often.
    3. Otherwise each ID is looked up by hashing. IDs still missing are
       looked up again with Ensembl version suffixes stripped from both
       sides, provided the stripped annotation IDs do not name conflicting
       coordinates.

    Note:
        ``O((G + F) * K)`` for ``G`` annotation rows with ``K`` columns and
        ``F`` requested features: every step hashes or copies each row a
        bounded number of times.

    Args:
      ranges: DataFrame containing a ``feature_id`` column and coordinate
          columns.
      feature_ids: Feature IDs from the counts matrix (in desired order).

    Returns:
      DataFrame reindexed to ``feature_ids`` order, containing the same columns
      as ``ranges`` except for ``feature_id`` (which is used as the index).
      Unmatched unique IDs retain missing coordinates for the caller to handle.

    Raises:
      recount3.errors.RangesParseError: If coordinate columns are missing.
      recount3.errors.RangesCoverageError: If duplicate or version-stripped
        IDs cannot be matched completely and unambiguously.

    Examples:
        >>> ranges = pd.DataFrame(
        ...     {
        ...         "feature_id": ["G1", "G2"],
        ...         "seqnames": ["chr1", "chr2"],
        ...         "starts": [10, 50],
        ...         "ends": [20, 90],
        ...         "strand": ["+", "-"],
        ...     }
        ... )
        >>> _align_ranges_to_features(ranges, feature_ids=["G2", "G1"])
           seqnames  starts  ends strand
        G2     chr2      50    90      -
        G1     chr1      10    20      +
    """
    required = {"feature_id", "seqnames", "starts", "ends", "strand"}
    missing_cols = required - set(ranges.columns)
    if missing_cols:
        raise errors.RangesParseError(
            f"ranges is missing required columns: {sorted(missing_cols)}"
        )

    feature_index = pd.Index([str(x) for x in feature_ids])

    ids = pd.Index(ranges["feature_id"].astype(str))
    if ids.equals(feature_index):
        exact = ranges.drop(columns="feature_id").copy(deep=False)
        exact.index = feature_index
        return exact
    if ids.has_duplicates or feature_index.has_duplicates:
        available = pd.Series(ids).value_counts()
        requested = pd.Series(feature_index).value_counts()
        for name, count in requested.items():
            if (
                name in available
                and available[name] != count
                and (count > 1 or available[name] > 1)
            ):
                raise errors.RangesCoverageError(
                    f"Ambiguous duplicate feature occurrences for {name!r}."
                )
        source_index = pd.MultiIndex.from_arrays(
            [ids, pd.Series(ids).groupby(pd.Series(ids), sort=False).cumcount()]
        )
        target_index = pd.MultiIndex.from_arrays(
            [
                feature_index,
                pd.Series(feature_index)
                .groupby(pd.Series(feature_index), sort=False)
                .cumcount(),
            ]
        )
        exact = (
            ranges.drop(columns="feature_id")
            .set_axis(source_index)
            .reindex(target_index)
        )
        exact.index = feature_index
        if exact[["seqnames", "starts", "ends", "strand"]].isna().any().any():
            raise errors.RangesCoverageError(
                "Cannot match duplicate feature occurrences to annotation."
            )
        return exact
    exact = ranges.set_index("feature_id").reindex(feature_index)

    coord_cols = ["seqnames", "starts", "ends", "strand"]
    missing_any = exact[coord_cols].isna().any(axis=1)
    if not missing_any.any():
        return exact

    ranges_uv = ranges.copy()
    ranges_uv["_feature_id_unversioned"] = _strip_ensembl_version(
        ranges_uv["feature_id"]
    )

    dup_mask = ranges_uv["_feature_id_unversioned"].duplicated(keep=False)
    if dup_mask.any():
        dup = ranges_uv.loc[dup_mask, ["_feature_id_unversioned", *coord_cols]]
        nunique = dup.groupby("_feature_id_unversioned", sort=False)[
            coord_cols
        ].nunique(dropna=False)
        conflicting = nunique.max(axis=1) > 1
        if conflicting.any():
            bad = list(nunique[conflicting].index[:10])
            raise errors.RangesCoverageError(
                "After stripping Ensembl versions, multiple annotation "
                "rows map to the same ID but with conflicting "
                "coordinates. Example IDs: "
                f"{bad!r}"
            )
        ranges_uv = ranges_uv.drop_duplicates(
            "_feature_id_unversioned", keep="first"
        )

    ranges_uv = ranges_uv.set_index("_feature_id_unversioned")

    feat_uv = _strip_ensembl_version(pd.Series(feature_index, dtype="string"))
    fallback = ranges_uv.reindex(pd.Index(feat_uv.astype(str)))
    fallback.index = feature_index

    filled = exact.combine_first(fallback).reindex(feature_index)

    if filled[coord_cols].isna().any(axis=1).any():
        # Left to caller to decide whether to error
        return filled

    logging.info(
        "Aligned annotation ranges using Ensembl version-stripped fallback for "
        "%d features.",
        int(missing_any.sum()),
    )
    return filled


def _annotation_ranges(
    path: pathlib.Path,
    *,
    genomic_unit: str,
    feature_ids: Sequence[str],
    index: pd.Index,
    cached: tuple[tuple[Any, ...], pd.DataFrame] | None = None,
) -> tuple[tuple[Any, ...], pd.DataFrame]:
    """Read the ranges of counted genes or exons from an annotation file.

    Args:
        path: Local GTF file, compressed if its name ends in ``.gz``.
        genomic_unit: ``"gene"`` or ``"exon"``.
        feature_ids: Counted feature IDs, in the order of the count rows.
        index: Row names of the counts, which label the result.
        cached: The result of an earlier call, to reuse when the file,
            genomic unit, and feature IDs have not changed.

    Returns:
        A key that identifies the inputs, and one row of ranges per counted
        feature. Features the annotation lacks have missing coordinates.

    Raises:
        recount3.errors.RangesRetrievalError: If the file cannot be opened.
        recount3.errors.RangesParseError: If the file is damaged or has
            invalid coordinates or conflicting feature IDs.

    Note:
        A file counts as unchanged while its path, size, and modification
        time stay the same. A reused result costs ``O(F)`` for ``F``
        features instead of parsing the annotation again.

    Examples:
        ::

            cached = _annotation_ranges(
                res.ensure_cached(),
                genomic_unit="gene",
                feature_ids=list(counts.index),
                index=counts.index,
            )
            cached[1][["seqnames", "starts", "ends", "strand"]]
    """
    with _range_file_errors("annotation"):
        stat = path.stat()
    key = (
        str(path),
        stat.st_size,
        stat.st_mtime_ns,
        genomic_unit,
        tuple(feature_ids),
    )
    if cached is not None and cached[0] == key:
        return cached
    with _range_file_errors("annotation"):
        gtf = _read_gtf_dataframe(path)
    features = _ranges_from_gtf(gtf, feature_kind=genomic_unit)
    del gtf
    aligned = _align_ranges_to_features(features, feature_ids=list(feature_ids))
    aligned.index = index
    return key, aligned


def _dedupe_ranges_on_feature_id(ranges: pd.DataFrame) -> pd.DataFrame:
    """Ensure ``feature_id`` is unique, erroring if duplicates disagree.

    Args:
        ranges: Range table with a ``feature_id`` column. The coordinate columns
            ``seqnames``, ``starts``, ``ends`` and ``strand`` are required only
            when an ID repeats.

    Returns:
        The table with the first row of each ID, or ``ranges`` itself if no ID
        repeats. Dropping rows logs a warning.

    Raises:
        ValueError: If a required column is missing, or rows with the same ID
            have different coordinates.

    Examples:
        >>> ranges = pd.DataFrame(
        ...     {
        ...         "feature_id": ["G1", "G1"],
        ...         "seqnames": ["chr1", "chr1"],
        ...         "starts": [10, 10],
        ...         "ends": [20, 20],
        ...         "strand": ["+", "+"],
        ...     }
        ... )
        >>> len(_dedupe_ranges_on_feature_id(ranges))
        1
    """
    if "feature_id" not in ranges.columns:
        raise ValueError("ranges is missing required column 'feature_id'.")

    dup_mask = ranges["feature_id"].duplicated(keep=False)
    if not dup_mask.any():
        return ranges

    key_cols = ["seqnames", "starts", "ends", "strand"]
    have_cols = [c for c in key_cols if c in ranges.columns]
    if len(have_cols) != len(key_cols):
        raise ValueError(
            "ranges is missing one or more required columns: "
            f"{set(key_cols) - set(have_cols)}"
        )

    dup = ranges.loc[dup_mask, ["feature_id", *key_cols]]
    nunique = dup.groupby("feature_id", sort=False)[key_cols].nunique(
        dropna=False
    )
    inconsistent = nunique.max(axis=1) > 1
    if inconsistent.any():
        bad_ids = list(inconsistent[inconsistent].index[:10])
        raise ValueError(
            "Duplicate feature_id values map to different coordinates; "
            f"example feature_ids={bad_ids!r}"
        )

    logging.warning(
        "Annotation ranges contain duplicate feature_id values; keeping the "
        "first occurrence for alignment."
    )
    return ranges.drop_duplicates(subset=["feature_id"], keep="first")


def _junction_ranges(
    resources: Sequence[r3_resource.R3Resource],
    counts: pd.DataFrame,
    *,
    autoload: bool,
) -> pd.DataFrame:
    """Resolve the coordinate sidecar for a single junction count matrix.

    The resource reuses a loaded sidecar and otherwise reads its file.
    Missing and unknown strands are normalized to ``*``.

    Note:
        ``O(R + F * K)`` for ``R`` resources and a sidecar
        of ``F`` junctions with ``K`` columns: one filter of the resources,
        then a constant number of linear passes over the sidecar (parse,
        validate, build the ``chromosome:start-end:strand`` names and
        check them for duplicates by hashing).

    Args:
        resources: Resources with the junction matrix and its sidecar.
        counts: Count table whose row order and length match the matrix's
            coordinate sidecar.
        autoload: Whether to retrieve the sidecar if it is not cached
            locally.

    Returns:
        Range metadata indexed by ``chromosome:start-end:strand``
        identities, with one-based inclusive integer coordinates.

    Raises:
        recount3.errors.CompatibilityError: If the resources do not contain
            exactly one junction matrix.
        recount3.errors.MissingRangesError: If exactly one sidecar matching
            the matrix's project and junction format cannot be identified.
        recount3.errors.RangesCoverageError: If required columns are
            missing, row counts differ, or junction coordinates are
            duplicated.
        recount3.errors.RangesRetrievalError: If retrieval fails.
        recount3.errors.RangesParseError: If the sidecar is corrupt or
            its coordinates are invalid.

    Examples:
        ::

            bundle = r3.R3ResourceBundle.discover(
                organism="human",
                data_source="sra",
                project="SRP009615",
                genomic_units=(),
                junction_exts=("MM", "RR"),
            )
            counts = bundle.only_counts().resources[0].load()
            ranges = _junction_ranges(
                bundle.resources, counts, autoload=True
            )
            ranges.index[0]  # Such as "chr1:14830-14969:-"
    """
    mm_resources = _selection._counts_for_unit(resources, "junction")
    rr_resources = _selection._filter_resources(
        resources,
        resource_type="count_files_junctions",
        junction_extension="RR",
    )
    if len(mm_resources) != 1:
        raise errors.CompatibilityError(
            "Each junction matrix needs its own project and RR sidecar."
        )
    rr_resources = [
        res
        for res in rr_resources
        if _selection._project_scope(res)
        == _selection._project_scope(mm_resources[0])
        and _selection._description_value(res, "junction_type")
        == _selection._description_value(mm_resources[0], "junction_type")
    ]
    if len(rr_resources) != 1:
        raise errors.MissingRangesError(
            "Expected exactly one matching RR junction coordinate resource."
        )
    with _range_file_errors(_RR_SOURCE):
        ranges = rr_resources[0]._load_junction_ranges(download=autoload)
    ranges = ranges.rename(
        columns={
            "chromosome": "seqnames",
            "chrom": "seqnames",
            "chr": "seqnames",
            "start": "starts",
            "end": "ends",
        }
    ).copy()
    if {"seqnames", "starts", "ends"} - set(ranges):
        raise errors.RangesCoverageError("RR file missing required columns.")
    if "strand" not in ranges:
        ranges["strand"] = "*"
    ranges["strand"] = ranges["strand"].replace({"?": "*"}).fillna("*")
    if len(ranges) != len(counts):
        raise errors.RangesCoverageError(
            f"RR row count {len(ranges)} != MM feature count {len(counts)}."
        )
    _normalize_range_coordinates(ranges)
    names = [
        f"{seq}:{start}-{end}:{strand}"
        for seq, start, end, strand in zip(
            ranges["seqnames"],
            ranges["starts"],
            ranges["ends"],
            ranges["strand"],
            strict=False,
        )
    ]
    if pd.Index(names).has_duplicates:
        raise errors.RangesCoverageError(
            "RR contains duplicate junction coordinates."
        )
    ranges.index = names
    return ranges
