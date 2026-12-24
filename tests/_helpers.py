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

"""Shared test data paths, test doubles, and support functions."""

from __future__ import annotations

import logging
import pathlib
import shutil
from typing import Any, TYPE_CHECKING
from unittest import mock

import numpy as np
import pandas as pd

from recount3 import resource as r3_resource

if TYPE_CHECKING:
    import pytest

MIRROR_PATH = (
    pathlib.Path(__file__).resolve().parent
    / "data"
    / "recount3_mirror"
    / "recount3"
)
GENE_GTF_GZ = (
    MIRROR_PATH
    / "human"
    / "annotations"
    / "gene_sums"
    / "human.gene_sums.G026.gtf.gz"
)
BIGWIG_PATH = (
    MIRROR_PATH
    / "human"
    / "data_sources"
    / "sra"
    / "base_sums"
    / "15"
    / "SRP009615"
    / "77"
    / "sra.base_sums.SRP009615_SRR387777.ALL.bw"
)


def seed_resource_cache(
    res: r3_resource.R3Resource, src: pathlib.Path
) -> pathlib.Path:
    """Copy src to the cache location expected for res."""
    dest = res._cached_path()
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)
    return dest


def warning_messages(caplog: pytest.LogCaptureFixture) -> list[str]:
    """Return the messages of every captured record at WARNING or above."""
    return [
        rec.getMessage()
        for rec in caplog.records
        if rec.levelno >= logging.WARNING
    ]


class MockBiocFrame:
    def __init__(self, frame: pd.DataFrame) -> None:
        self._frame = frame

    def to_pandas(self) -> pd.DataFrame:
        return self._frame.copy()

    @classmethod
    def from_pandas(cls, frame: pd.DataFrame) -> MockBiocFrame:
        return cls(frame)


class MockSE:
    def __init__(
        self,
        assays: dict[str, np.ndarray],
        column_data: pd.DataFrame | None = None,
        row_names: list[str] | None = None,
        col_names: list[str] | None = None,
    ) -> None:
        self._assays = assays
        if column_data is None:
            column_data = pd.DataFrame()
        self._bioc_col_data = MockBiocFrame(column_data)
        self.row_names = row_names
        self.col_names = col_names

    @property
    def assay_names(self) -> list[str]:
        return list(self._assays.keys())

    def assay(self, name: str) -> np.ndarray:
        return self._assays[name]

    def get_assay(self, name: str) -> np.ndarray:
        return self._assays[name]

    @property
    def col_data(self) -> MockBiocFrame:
        return self._bioc_col_data

    @property
    def column_data(self) -> MockBiocFrame:
        return self._bioc_col_data

    def get_column_data(self) -> MockBiocFrame:
        return self._bioc_col_data

    def get_row_names(self) -> list[str] | None:
        return self.row_names

    def get_column_names(self) -> list[str] | None:
        return self.col_names

    def set_column_data(self, new_bioc_col_data: MockBiocFrame) -> MockSE:
        obj = MockSE.__new__(MockSE)
        obj._assays = self._assays
        obj._bioc_col_data = new_bioc_col_data
        obj.row_names = self.row_names
        obj.col_names = self.col_names
        return obj


class MockRSE(MockSE):
    def __init__(
        self,
        assays: dict[str, np.ndarray],
        column_data: pd.DataFrame | None = None,
        row_names: list[str] | None = None,
        col_names: list[str] | None = None,
        row_ranges_widths: list[int] | None = None,
    ) -> None:
        super().__init__(assays, column_data, row_names, col_names)
        if row_ranges_widths is not None:
            rr = mock.MagicMock()
            rr.width = row_ranges_widths
            self.row_ranges = rr

    @property
    def width(self) -> list[int]:
        rr = getattr(self, "row_ranges", None)
        if rr is None:
            raise AttributeError("width requires row_ranges to be set")
        return rr.width

    def set_column_data(self, new_bioc_col_data: MockBiocFrame) -> MockRSE:
        obj = MockRSE.__new__(MockRSE)
        obj._assays = self._assays
        obj._bioc_col_data = new_bioc_col_data
        obj.row_names = self.row_names
        obj.col_names = self.col_names
        if hasattr(self, "row_ranges"):
            obj.row_ranges = self.row_ranges
        return obj


def mock_resource(
    resource_type: str = "count_files_gene_or_exon",
    *,
    url: str = "http://example.com/file.gz",
    url_path_val: str = "file.gz",
    loaded_data: Any = None,
    is_loaded_val: bool = False,
    **desc_attrs: Any,
) -> mock.MagicMock:
    """Return a MagicMock shaped like an R3Resource."""
    res = mock.MagicMock(spec=r3_resource.R3Resource)
    res.config = None
    res.url = url
    desc = mock.MagicMock()
    desc.resource_type = resource_type
    desc.url_path.return_value = url_path_val
    for key, val in desc_attrs.items():
        setattr(desc, key, val)
    res.description = desc
    if loaded_data is not None:
        res.is_loaded.return_value = True
        res.get_loaded.return_value = loaded_data
    else:
        res.is_loaded.return_value = is_loaded_val
        res.get_loaded.return_value = None
    return res


def annotation_resource(
    *,
    cached_path: pathlib.Path,
    url_path: str,
    url: str,
    genomic_unit: Any = None,
    annotation_extension: str = "G026",
) -> mock.MagicMock:
    """Return an annotation resource whose cache lookups hit a real file.

    ``_select_gtf_resource_for_unit`` inspects candidates by reading them, so
    ``ensure_cached`` has to yield a path that actually exists; a bare
    ``MagicMock`` return value silently turns into a file descriptor.
    """
    res = mock.MagicMock(spec=r3_resource.R3Resource)
    desc = mock.MagicMock()
    desc.resource_type = "annotations"
    desc.url_path.return_value = url_path
    desc.annotation_extension = annotation_extension
    desc.genomic_unit = genomic_unit
    res.description = desc
    res.url = url
    res.ensure_cached.return_value = cached_path
    res._cached_path.return_value = cached_path
    return res


def gene_counts(
    features: list[str] | None = None, samples: list[str] | None = None
) -> pd.DataFrame:
    """Return a tiny gene-counts DataFrame."""
    rows = features or ["ENSG0001", "ENSG0002"]
    cols = samples or ["SRR001", "SRR002"]
    data = np.arange(len(rows) * len(cols), dtype=float).reshape(
        len(rows), len(cols)
    )
    return pd.DataFrame(data, index=rows, columns=cols)


def metadata_resource(
    frame: pd.DataFrame, *, table_name: str = "recount_qc", **desc: Any
) -> mock.MagicMock:
    """Return a loaded metadata resource wrapping ``frame``."""
    return mock_resource(
        "metadata_files", loaded_data=frame, table_name=table_name, **desc
    )


def assert_identical_frames(
    result: pd.DataFrame, expected: pd.DataFrame
) -> None:
    """Assert equality down to sparse storage, dtypes, names and attrs."""
    pd.testing.assert_frame_equal(result, expected, check_exact=True)
    pd.testing.assert_index_equal(result.index, expected.index, exact=True)
    pd.testing.assert_index_equal(result.columns, expected.columns, exact=True)
    assert result.index.name == expected.index.name
    assert result.columns.name == expected.columns.name
    assert result.attrs == expected.attrs
    assert [str(d) for d in result.dtypes] == [str(d) for d in expected.dtypes]
    for position in range(expected.shape[1]):
        got = result.iloc[:, position].array
        want = expected.iloc[:, position].array
        assert type(got) is type(want)
        if isinstance(want, pd.arrays.SparseArray):
            assert got.kind == want.kind
            assert type(got.fill_value) is type(want.fill_value)
            assert got.sp_values.dtype == want.sp_values.dtype
            np.testing.assert_array_equal(
                got.sp_index.to_int_index().indices,
                want.sp_index.to_int_index().indices,
            )
            np.testing.assert_array_equal(got.sp_values, want.sp_values)


def forbid(owner: Any, name: str) -> Any:
    """Return a patch that fails the test when ``owner.name`` is called."""

    def fail(*args: Any, **kwargs: Any) -> None:
        raise AssertionError(f"{name} must not be called here")

    return mock.patch.object(owner, name, fail)


def junction_resources(
    *,
    project: str,
    samples: list[str],
    rr_frame: pd.DataFrame,
    features: list[str] | None = None,
) -> tuple[mock.MagicMock, mock.MagicMock]:
    """Return a loaded MM/RR junction resource pair for one project."""
    counts = pd.DataFrame(
        np.ones((len(rr_frame), len(samples)), dtype=float),
        index=features or [str(i) for i in range(len(rr_frame))],
        columns=samples,
    )
    shared = {
        "junction_type": "ALL",
        "organism": "human",
        "data_source": "sra",
        "project": project,
    }
    mm_res = mock_resource(
        "count_files_junctions",
        url=f"http://example.com/{project}.MM.gz",
        loaded_data=counts,
        junction_extension="MM",
        **shared,
    )
    rr_res = mock_resource(
        "count_files_junctions",
        url=f"http://example.com/{project}.RR.gz",
        loaded_data=rr_frame,
        junction_extension="RR",
        **shared,
    )
    rr_res._load_junction_ranges.return_value = rr_frame
    return mm_res, rr_res


def rr_frame() -> pd.DataFrame:
    """Return a two-row RR sidecar using R's column spellings."""
    return pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1"],
            "start": [1, 200],
            "end": [100, 300],
            "strand": ["+", "-"],
        }
    )
