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
"""Prepare experiments for AnnData export and pandas tables for Parquet.

AnnData conversion carries experiment provenance into ``uns`` as plain Python
containers. For HDF5 output, helpers normalize all-missing object columns in
``obs`` and ``var`` and identify forward slashes in column names and nested
``uns`` keys. Callers can request in-place renaming, which reports each change
and raises an error if two names would collide.

For Parquet output, pandas selects the engine. Callers can inspect sparse
columns before choosing to densify them, since doing so materializes their
implicit values in memory.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
import contextlib
import types
from typing import Any

import pandas as pd

from recount3 import _optional

_PARQUET_IMPL_ENGINE_NAMES = types.MappingProxyType(
    {
        "PyArrowImpl": "pyarrow",
        "FastParquetImpl": "fastparquet",
    }
)


def _anndata_frames(adata: Any) -> list[tuple[str, Any]]:
    """Return an AnnData object's ``obs`` and ``var`` frames, in that order.

    The AnnData helpers below accept :data:`~typing.Any` because they also run
    against test doubles, so each pair is returned only when the attribute is
    present and frame-shaped.

    Args:
        adata: AnnData object to read ``obs`` and ``var`` from.

    Returns:
        ``(name, frame)`` pairs for whichever of the two frames are present.

    Examples:
        >>> adata = types.SimpleNamespace(obs=pd.DataFrame(), var=None)
        >>> [name for name, _ in _anndata_frames(adata)]
        ['obs']
    """
    frames: list[tuple[str, Any]] = []
    for frame_name in ("obs", "var"):
        frame = getattr(adata, frame_name, None)
        if frame is not None and hasattr(frame, "columns"):
            frames.append((frame_name, frame))
    return frames


def normalize_anndata_for_hdf5(adata: Any) -> list[str]:
    """Cast all-missing object columns so an AnnData object can be written.

    :mod:`h5py` cannot serialize an object-dtype column whose values are all
    :data:`None`: there is no string for ``anndata`` to infer a type from, and
    the write fails with ``TypeError: Can't implicitly convert non-string
    objects to strings``. recount3 produces such columns whenever a GTF
    attribute (for example, ``phase``) or a sample-metadata field is absent for
    every row, so real projects hit this on the default export path.

    Casting those columns to all-NaN ``float64`` preserves "missing for every
    row" and round-trips through :func:`anndata.read_h5ad`. Columns with at
    least one string are already written correctly and are left alone, as are
    columns holding genuinely non-string objects, which still fail loudly.

    Args:
        adata: AnnData object. Its ``obs`` and ``var`` frames are modified
          in place.

    Returns:
        ``"frame.column"`` labels that were cast, in ``obs`` then ``var``
        order, for logging.

    Examples:
        >>> import types
        >>> import pandas as pd
        >>> from recount3 import _export
        >>> var = pd.DataFrame({"phase": pd.Series([None, None], dtype=object)})
        >>> adata = types.SimpleNamespace(obs=pd.DataFrame(), var=var)
        >>> _export.normalize_anndata_for_hdf5(adata)
        ['var.phase']
        >>> str(var["phase"].dtype)
        'float64'
    """
    converted: list[str] = []
    for frame_name, frame in _anndata_frames(adata):
        for column in frame.columns:
            series = frame[column]
            if series.dtype != object or series.empty:
                continue
            if series.isna().all():
                frame[column] = series.astype("float64")
                converted.append(f"{frame_name}.{column}")
    return converted


def hdf5_unsafe_column_names(adata: Any) -> list[str]:
    """Return ``obs``/``var`` column names that HDF5 cannot use as group keys.

    ``anndata`` stores each column of ``obs`` and ``var`` as an HDF5 dataset
    named after the column, and HDF5 treats ``"/"`` as a path separator, so a
    column name containing one fails with ``ValueError: Forward slashes are
    not allowed in keys``. recount3 metadata hits this: the STAR QC fields are
    named after splice-site motifs, for example
    ``recount_qc.star.number_of_splices:_gt/ag``.

    Args:
        adata: AnnData object to inspect.

    Returns:
        ``"frame.column"`` labels containing a forward slash, in ``obs`` then
        ``var`` order.

    Examples:
        >>> import types
        >>> import pandas as pd
        >>> from recount3 import _export
        >>> obs = pd.DataFrame(columns=["external_id", "splices:_gt/ag"])
        >>> adata = types.SimpleNamespace(obs=obs, var=pd.DataFrame())
        >>> _export.hdf5_unsafe_column_names(adata)
        ['obs.splices:_gt/ag']
    """
    unsafe: list[str] = []
    for frame_name, frame in _anndata_frames(adata):
        unsafe.extend(
            f"{frame_name}.{column}"
            for column in frame.columns
            if "/" in str(column)
        )
    return unsafe


def sanitize_anndata_column_names(adata: Any) -> list[tuple[str, str]]:
    """Replace forward slashes in ``obs``/``var`` column names with ``"_"``.

    This renames the columns an analysis indexes by, so callers should apply it
    only on an explicit request and report every rename.

    Args:
        adata: AnnData object. Its ``obs`` and ``var`` frames are renamed
          in place.

    Returns:
        ``(old, new)`` name pairs that were applied, in ``obs`` then ``var``
        order.

    Raises:
        ValueError: If a sanitized name would collide with another column in
          the same frame, which would silently merge two distinct fields. That
          frame is left unchanged, but a collision in ``var`` is found only
          after ``obs`` has been renamed.

    Examples:
        >>> import types
        >>> import pandas as pd
        >>> from recount3 import _export
        >>> obs = pd.DataFrame(columns=["external_id", "splices:_gt/ag"])
        >>> adata = types.SimpleNamespace(obs=obs, var=pd.DataFrame())
        >>> _export.sanitize_anndata_column_names(adata)
        [('splices:_gt/ag', 'splices:_gt_ag')]
        >>> list(adata.obs.columns)
        ['external_id', 'splices:_gt_ag']
    """
    renames: list[tuple[str, str]] = []
    for frame_name, frame in _anndata_frames(adata):
        mapping: dict[Any, str] = {}
        taken = {
            str(column) for column in frame.columns if "/" not in str(column)
        }
        for column in frame.columns:
            name = str(column)
            if "/" not in name:
                continue
            new_name = name.replace("/", "_")
            if new_name in taken:
                raise ValueError(
                    f"Cannot sanitize {frame_name} column {name!r} for HDF5: "
                    f"the sanitized name {new_name!r} is already used by "
                    "another column, and renaming would merge two distinct "
                    "fields. Write a .pkl instead, or rename the column "
                    "before exporting."
                )
            taken.add(new_name)
            mapping[column] = new_name
            renames.append((name, new_name))

        if mapping:
            frame.columns = frame.columns.map(
                lambda column, mapping=mapping: mapping.get(column, column)
            )
    return renames


def _plain_metadata_value(value: Any) -> Any:
    """Return ``value`` rebuilt from containers :mod:`h5py` can write.

    BiocPy metadata can contain named lists and tuples. Rebuild these as
    plain dicts and lists for serialization in ``uns``. Scalars pass through
    untouched.

    Args:
        value: A metadata value of any type.

    Returns:
        An equivalent value built only from dicts, lists, and scalars.

    Examples:
        >>> _plain_metadata_value({"annotation": ("human", "G026"), 1: None})
        {'annotation': ['human', 'G026'], '1': None}
    """
    if hasattr(value, "as_dict"):
        value = value.as_dict()
    match value:
        case Mapping():
            return {str(k): _plain_metadata_value(v) for k, v in value.items()}
        case tuple() | list():
            return [_plain_metadata_value(item) for item in value]
        case _:
            return value


def experiment_metadata_as_dict(experiment: Any) -> dict[str, Any]:
    """Return an experiment's provenance metadata as a plain, writable dict.

    BiocPy stores experiment metadata as a
    :class:`~biocutils.NamedList.NamedList`, and recount3's provenance nests
    tuples inside it (``metadata_columns`` maps each namespaced sample-metadata
    column to its ``(table, column)`` origin). Neither survives a round trip
    through ``anndata``, so both are converted here.

    Args:
        experiment: A ``(Ranged)SummarizedExperiment``-like object exposing
          ``get_metadata()``.

    Returns:
        The metadata as a :class:`dict` of dicts, lists, and scalars. Empty
        when the experiment carries no metadata, which BiocPy represents as
        an unnamed ``NamedList``. It has no keys to map into ``uns``, and
        its ``as_dict()`` raises rather than returning an empty dict.

    Examples:
        ::

            metadata = experiment_metadata_as_dict(rse)
            for key, value in metadata.items():
                print(key, value)
    """
    metadata = experiment.get_metadata()
    if metadata is None:
        return {}
    if hasattr(metadata, "as_dict"):
        if getattr(metadata, "get_names", lambda: None)() is None:
            return {}
        metadata = metadata.as_dict()
    return {
        str(key): _plain_metadata_value(value)
        for key, value in dict(metadata).items()
    }


def experiment_to_anndata(experiment: Any) -> Any:
    """Convert an experiment to AnnData, carrying provenance into ``uns``.

    Convert BiocPy metadata to plain containers before assigning ``uns`` so
    provenance has the same representation across supported AnnData versions.

    The experiment itself is not modified: ``set_metadata`` returns a copy
    that shares the assays, so nothing is duplicated in memory.

    Args:
        experiment: A ``(Ranged)SummarizedExperiment`` to convert.

    Returns:
        An ``anndata.AnnData`` with samples in rows, features in columns, and
        the experiment's provenance in ``uns``.

    Raises:
        ImportError: If ``anndata`` or ``delayedarray`` is unavailable.

    Examples:
        ::

            adata = experiment_to_anndata(rse)
            adata.n_obs, adata.n_vars  # Samples, features
    """
    metadata = experiment_metadata_as_dict(experiment)
    adata = experiment.set_metadata(None).to_anndata()
    adata.uns = metadata
    return adata


def _iter_uns_mappings(
    uns: Any, prefix: str = "uns"
) -> Iterator[tuple[str, Any]]:
    """Yield every nested mapping inside ``uns`` with its dotted path.

    Args:
        uns: Value to walk. Anything other than a mapping or list yields
            nothing.
        prefix: Dotted path of ``uns``, used as the start of each yielded path.

    Yields:
        ``(path, mapping)`` pairs, each mapping before those nested in it. List
        positions appear in the path as ``[index]``.

    Examples:
        >>> uns = {"project": "SRP009615", "sources": [{"id": 1}]}
        >>> [path for path, _ in _iter_uns_mappings(uns)]
        ['uns', 'uns.sources[0]']
    """
    match uns:
        case Mapping():
            yield prefix, uns
            for key, value in uns.items():
                yield from _iter_uns_mappings(value, f"{prefix}.{key}")
        case list():
            for index, value in enumerate(uns):
                yield from _iter_uns_mappings(value, f"{prefix}[{index}]")


def hdf5_unsafe_uns_keys(adata: Any) -> list[str]:
    """Return ``uns`` keys that HDF5 cannot use as group keys.

    ``uns`` becomes a group hierarchy in the HDF5 file, so the same forward
    slash that breaks an ``obs`` column name breaks a key here. recount3 hits
    this through ``uns["metadata_columns"]``, which is keyed by the very
    sample-metadata column names that :func:`hdf5_unsafe_column_names`
    reports.

    Args:
        adata: AnnData object to inspect.

    Returns:
        Dotted ``"uns.<path>.<key>"`` labels containing a forward slash, in
        traversal order.

    Examples:
        >>> import types
        >>> from recount3 import _export
        >>> adata = types.SimpleNamespace(
        ...     uns={"metadata_columns": {"splices:_gt/ag": ["recount_qc"]}}
        ... )
        >>> _export.hdf5_unsafe_uns_keys(adata)
        ['uns.metadata_columns.splices:_gt/ag']
    """
    unsafe: list[str] = []
    for path, mapping in _iter_uns_mappings(getattr(adata, "uns", None)):
        unsafe.extend(f"{path}.{key}" for key in mapping if "/" in str(key))
    return unsafe


def sanitize_anndata_uns_keys(adata: Any) -> list[tuple[str, str]]:
    """Replace forward slashes in nested ``uns`` keys with ``"_"``.

    This is the ``uns`` counterpart of
    :func:`sanitize_anndata_column_names` and belongs to the same explicit
    request: ``uns["metadata_columns"]`` is keyed by the ``obs`` column names,
    so renaming one without the other would leave the provenance map pointing
    at columns that no longer exist. The unsanitized name is not lost;
    each value records its ``(table, column)`` origin verbatim.

    Args:
        adata: AnnData object. Its ``uns`` mappings are rewritten in place.

    Returns:
        ``(old, new)`` key pairs that were applied, in traversal order.

    Raises:
        ValueError: If a sanitized key would collide with another key in the
          same mapping, which would silently merge two distinct entries. Keys
          renamed before the collision was found stay renamed.

    Examples:
        >>> import types
        >>> from recount3 import _export
        >>> adata = types.SimpleNamespace(
        ...     uns={"metadata_columns": {"splices:_gt/ag": ["recount_qc"]}}
        ... )
        >>> _export.sanitize_anndata_uns_keys(adata)
        [('splices:_gt/ag', 'splices:_gt_ag')]
        >>> adata.uns
        {'metadata_columns': {'splices:_gt_ag': ['recount_qc']}}
    """
    renames: list[tuple[str, str]] = []
    for path, mapping in _iter_uns_mappings(getattr(adata, "uns", None)):
        slashed = [key for key in mapping if "/" in str(key)]
        if not slashed:
            continue
        taken = {str(key) for key in mapping if "/" not in str(key)}
        for key in slashed:
            name = str(key)
            new_name = name.replace("/", "_")
            if new_name in taken:
                raise ValueError(
                    f"Cannot sanitize {path} key {name!r} for HDF5: the "
                    f"sanitized key {new_name!r} is already used in the same "
                    "mapping, and renaming would merge two distinct entries. "
                    "Write a .pkl instead, which keeps the keys verbatim."
                )
            taken.add(new_name)
            mapping[new_name] = mapping.pop(key)
            renames.append((name, new_name))
    return renames


def _format_parquet_engine_error(exc: BaseException) -> str:
    """Format an actionable error for an unresolvable pandas Parquet engine.

    Args:
        exc: The :exc:`ImportError` pandas raised while resolving an engine.

    Returns:
        A user-facing error message suitable for raising as an
        :exc:`ImportError`.

    Examples:
        >>> message = _format_parquet_engine_error(ImportError("no pyarrow"))
        >>> print(message.splitlines()[-1])
        Original import error: ImportError('no pyarrow')
    """
    configured = "auto"
    with contextlib.suppress(Exception):
        configured = str(pd.get_option("io.parquet.engine"))

    tried = (
        f"pandas is configured to use the {configured!r} engine "
        "(io.parquet.engine)"
        if configured != "auto"
        else "pandas tried the 'pyarrow' and 'fastparquet' engines"
    )

    engine = "fastparquet" if configured == "fastparquet" else "pyarrow"
    return (
        f"Writing Parquet requires a Parquet engine, but {tried} and none "
        "is usable.\n\n"
        f"Install one with:\n\n  {_optional.install_command(engine)}\n\n"
        "Or write a text format instead, by choosing an output path ending "
        "in .tsv, .tsv.gz, or .csv.\n\n"
        f"Original import error: {exc!r}"
    )


def ensure_parquet_engine() -> str:
    """Verify that pandas can resolve a Parquet engine, and name it.

    This defers engine selection to pandas rather than probing import names
    directly, so it honours the ``io.parquet.engine`` option, pandas' own
    minimum-version rules, and a ``fastparquet``-only installation.

    Returns:
        The resolved engine name (``"pyarrow"`` or ``"fastparquet"``), or
        ``"auto"`` when the engine cannot be identified but pandas accepted it.

    Raises:
        ImportError: If no usable Parquet engine is installed.
        ValueError: If pandas rejects the ``io.parquet.engine`` setting.

    Examples:
        Check for an engine before loading the counts to write::

            from recount3 import _export

            engine = _export.ensure_parquet_engine()  # For example, 'pyarrow'
    """
    try:
        from pandas.io.parquet import get_engine
    except ImportError:
        return "auto"

    try:
        impl = get_engine("auto")
    except ImportError as exc:
        raise ImportError(_format_parquet_engine_error(exc)) from exc

    return _PARQUET_IMPL_ENGINE_NAMES.get(type(impl).__name__, "auto")


def sparse_column_names(frame: pd.DataFrame) -> list[str]:
    """Return the names of columns backed by a pandas sparse dtype.

    Junction MM resources load as sparse-backed DataFrames (see
    :meth:`recount3.resource.R3Resource.load`), and no Parquet engine accepts
    :class:`pandas.SparseDtype` columns.

    Args:
        frame: DataFrame to inspect.

    Returns:
        Column names with a sparse dtype, in column order.

    Examples:
        >>> import pandas as pd
        >>> from recount3 import _export
        >>> counts = pd.DataFrame({"SRR1": [0, 3], "SRR2": [1, 2]})
        >>> _export.sparse_column_names(counts)
        []
        >>> _export.sparse_column_names(counts.astype("Sparse[int64]"))
        ['SRR1', 'SRR2']
    """
    return [
        str(name)
        for name, dtype in frame.dtypes.items()
        if isinstance(dtype, pd.SparseDtype)
    ]


def densify_sparse_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Return ``frame`` with every sparse column converted to its dense dtype.

    Each sparse column becomes a dense column of its
    :attr:`pandas.SparseDtype.subtype`. Densifying a junction matrix
    materializes every implicit zero, so callers should treat this as an
    explicit, opt-in memory cost.

    Args:
        frame: DataFrame that may contain sparse columns.

    Returns:
        The original object when no column is sparse, otherwise a new
        DataFrame with dense columns.

    Examples:
        >>> import pandas as pd
        >>> from recount3 import _export
        >>> counts = pd.DataFrame({"SRR1": [0, 3]}, dtype="Sparse[int64]")
        >>> _export.densify_sparse_columns(counts).dtypes.to_dict()
        {'SRR1': dtype('int64')}
    """
    conversions = {
        name: dtype.subtype
        for name, dtype in frame.dtypes.items()
        if isinstance(dtype, pd.SparseDtype)
    }
    if not conversions:
        return frame
    return frame.astype(conversions)
