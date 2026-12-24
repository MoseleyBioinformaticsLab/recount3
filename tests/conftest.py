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
"""Platform-conditional skip markers for recount3's optional dependencies.

recount3's core is pure Python and runs everywhere, but several of its optional
features are backed by compiled (C / C++) dependencies whose binary-wheel
availability differs by operating system. Continuous integration therefore
installs a different subset of extras on each OS (Linux: full; macOS: no bigwig;
Windows: no bigwig, and no BiocPy on Python 3.10), and the tests that exercise
those features must be skipped wherever their dependency cannot be installed,
otherwise the suite would fail on a platform where the feature is simply not
available. This module centralizes that skipping logic. Each optional stack gets
one marker.
"""

from __future__ import annotations

import gzip
import importlib.util
import os
import pathlib
import shutil
from typing import TYPE_CHECKING

import pytest

from tests import _helpers

if TYPE_CHECKING:
    from recount3 import config as r3_config

_REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
_SRC_DIR = _REPO_ROOT / "src"


def _all_installed(*module_names: str) -> bool:
    """Return True only if every named module is importable on this platform."""
    return all(
        importlib.util.find_spec(name) is not None for name in module_names
    )


def _any_installed(*module_names: str) -> bool:
    """Return True if at least one of the named modules is importable."""
    return any(
        importlib.util.find_spec(name) is not None for name in module_names
    )


HAS_PYBIGWIG = _all_installed("pyBigWig")
HAS_BIOCPY = _all_installed("summarizedexperiment", "genomicranges", "iranges")
# pandas picks whichever engine is present, so either one is enough.
HAS_PARQUET = _any_installed("pyarrow", "fastparquet")
# SummarizedExperiment.to_anndata() imports anndata and delayedarray, and the
# object it converts comes from the BiocPy stack, so all of it must be present.
HAS_ANNDATA = HAS_BIOCPY and _all_installed("anndata", "delayedarray")

_OPTIONAL_DEPENDENCY_MARKERS: dict[str, tuple[bool, str]] = {
    "requires_pybigwig": (
        HAS_PYBIGWIG,
        "pyBigWig is not installed; it has no Windows support and is omitted on "
        "macOS in CI (installed on Linux only).",
    ),
    "requires_biocpy": (
        HAS_BIOCPY,
        "BiocPy ranged stack (summarizedexperiment/genomicranges/iranges) is not "
        "installed; iranges has no Windows wheel for Python 3.10.",
    ),
    "requires_parquet": (
        HAS_PARQUET,
        "No Parquet engine installed; install the 'recount3[parquet]' extra "
        "(pyarrow ships wheels on every supported platform).",
    ),
    "requires_anndata": (
        HAS_ANNDATA,
        "anndata/delayedarray (or the BiocPy stack they convert from) is not "
        "installed; install the 'recount3[anndata]' extra, which is "
        "unavailable on Python 3.15 because h5py publishes no wheels for it, "
        "and on Windows with Python 3.10 because BiocPy is.",
    ),
}


def pytest_configure(config: pytest.Config) -> None:
    """Register the optional-dependency markers so ``--strict-markers`` passes."""
    config.addinivalue_line(
        "markers",
        "requires_pybigwig: test needs the optional pyBigWig dependency "
        "(unavailable on Windows; omitted on macOS in CI).",
    )
    config.addinivalue_line(
        "markers",
        "requires_biocpy: test needs the BiocPy ranged stack "
        "(summarizedexperiment/genomicranges/iranges), unavailable on Windows "
        "with Python 3.10.",
    )
    config.addinivalue_line(
        "markers",
        "requires_parquet: test needs a pandas Parquet engine from the "
        "'recount3[parquet]' extra.",
    )
    config.addinivalue_line(
        "markers",
        "requires_anndata: test needs anndata and delayedarray from the "
        "'recount3[anndata]' extra, plus the BiocPy stack.",
    )


def pytest_sessionstart(session: pytest.Session) -> None:
    """Refuse to verify an installed package while importing the checkout.

    Release verification sets ``RECOUNT3_TEST_INSTALLED=1`` and disables the
    ``pythonpath = ["src"]`` setting, so the suite exercises the published
    artifact. If ``recount3`` still resolves inside the repository, the run
    would only retest the source tree, so it stops before collecting tests.
    """
    del session
    if os.environ.get("RECOUNT3_TEST_INSTALLED") != "1":
        return
    import recount3

    location = pathlib.Path(recount3.__file__).resolve()
    if location.is_relative_to(_REPO_ROOT):
        raise pytest.UsageError(
            f"RECOUNT3_TEST_INSTALLED=1, but recount3 was imported from the "
            f"checkout ({location}). Run pytest with -o pythonpath= and install "
            "the package without -e."
        )


@pytest.fixture
def recount3_subprocess_env() -> dict[str, str]:
    """Environment for a child interpreter that imports the recount3 under test.

    pytest's ``pythonpath`` setting adds ``src`` to ``sys.path`` only in the
    test process, so a child interpreter would otherwise import whichever
    recount3 is installed. When the tests run against the checkout, ``src`` is
    passed on through ``PYTHONPATH``; when they run against an installed
    package, the child already imports that package and nothing is added.
    """
    import recount3

    env = os.environ.copy()
    if pathlib.Path(recount3.__file__).resolve().parent.parent == _SRC_DIR:
        env["PYTHONPATH"] = os.pathsep.join(
            filter(None, [str(_SRC_DIR), env.get("PYTHONPATH")])
        )
    return env


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    """Skip tests whose required optional dependency is absent on this platform."""
    skip_marks = {
        name: pytest.mark.skip(reason=reason)
        for name, (available, reason) in _OPTIONAL_DEPENDENCY_MARKERS.items()
        if not available
    }
    if not skip_marks:
        return
    for item in items:
        for name, skip_mark in skip_marks.items():
            if name in item.keywords:
                item.add_marker(skip_mark)


@pytest.fixture
def mock_biocpy_check(monkeypatch: pytest.MonkeyPatch) -> None:
    """Let tests of discovery and input errors run without BiocPy."""
    from recount3 import _optional

    monkeypatch.setattr(
        _optional, "ensure_biocpy_support", lambda *, ranged: None
    )


@pytest.fixture
def cfg(tmp_path: pathlib.Path) -> r3_config.Config:
    """Config for tests that seed a temporary cache or mock downloads."""
    from recount3 import config as r3_config

    return r3_config.Config(
        base_url="https://example.org/recount3/",
        timeout=30,
        insecure_ssl=False,
        max_retries=1,
        user_agent="test/1.0",
        cache_dir=tmp_path / "cache",
        cache_disabled=False,
        chunk_size=1024,
    )


@pytest.fixture(scope="session")
def mirror_path() -> pathlib.Path:
    """Root of the checked-in recount3 mirror."""
    return _helpers.MIRROR_PATH


@pytest.fixture(scope="session")
def mirror_url(mirror_path: pathlib.Path) -> str:
    """File URL for the checked-in mirror, including on Windows."""
    return mirror_path.as_uri() + "/"


@pytest.fixture
def local_config(tmp_path: pathlib.Path, mirror_url: str) -> r3_config.Config:
    """Return a Config using tmp_path and the local test-data mirror."""
    from recount3 import config as r3_config

    return r3_config.Config(
        base_url=mirror_url,
        timeout=5,
        insecure_ssl=False,
        max_retries=1,
        user_agent="test",
        cache_dir=tmp_path / "cache",
        cache_disabled=False,
    )


@pytest.fixture
def local_mirror_env(tmp_path: pathlib.Path, mirror_url: str) -> dict[str, str]:
    """Point environment-based clients at the mirror and an isolated cache."""
    return {
        "RECOUNT3_URL": mirror_url,
        "RECOUNT3_CACHE_DIR": str(tmp_path / "cache"),
    }


@pytest.fixture
def collection_mirror(
    tmp_path: pathlib.Path,
    monkeypatch: pytest.MonkeyPatch,
    mirror_path: pathlib.Path,
) -> pathlib.Path:
    """Extend the local test mirror with a two-study collection."""
    mirror = tmp_path / "mirror"
    shutil.copytree(mirror_path, mirror)
    index = mirror / "human" / "homes_index"
    with index.open("a", encoding="utf-8") as handle:
        handle.write("collections/curated\n")
    metadata = mirror / "human" / "collections" / "curated" / "metadata"
    metadata.mkdir(parents=True)
    with gzip.open(
        metadata / "curated.recount_project.gz", "wt", encoding="utf-8"
    ) as handle:
        handle.write(
            "rail_id\texternal_id\tstudy\tproject\torganism\tfile_source\t"
            "metadata_source\tdate_processed\n"
            "985131\tSRR527082\tSRP014565\tSRP014565\tHomo sapiens\t"
            "data_sources/sra\tcollections/curated\t2019-10-01\n"
            "148552\tDRR057224\tDRP004088\tDRP004088\tHomo sapiens\t"
            "data_sources/sra\tcollections/curated\t2019-10-01\n"
        )
    with gzip.open(
        metadata / "curated.custom.gz", "wt", encoding="utf-8"
    ) as handle:
        handle.write(
            "rail_id\texternal_id\tstudy\tgroup\n"
            "148552\tDRR057224\tDRP004088\tcase\n"
            "985131\tSRR527082\tSRP014565\tcontrol\n"
        )
    monkeypatch.setenv("RECOUNT3_URL", mirror.as_uri() + "/")
    monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("RECOUNT3_MAX_RETRIES", "1")
    return mirror
