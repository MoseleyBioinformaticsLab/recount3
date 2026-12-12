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
"""Load optional dependencies when a recount3 feature first needs them.

All loaders raise :exc:`ImportError` with installation guidance and preserve
the underlying exception. Experiment builders can check the required classes
before downloading data with :func:`ensure_biocpy_support`.
"""

from __future__ import annotations

import importlib
import types
from typing import Any, TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    import biocframe  # type: ignore[import-not-found]
    import genomicranges  # type: ignore[import-not-found]
    import summarizedexperiment  # type: ignore[import-not-found]


_MODULE_EXTRAS = types.MappingProxyType(
    {
        "anndata": "anndata",
        "biocframe": "biocpy",
        "delayedarray": "anndata",
        "genomicranges": "biocpy",
        "pyarrow": "parquet",
        "pyBigWig": "bigwig",
        "pybiocfilecache": "pybiocfilecache",
        "summarizedexperiment": "biocpy",
    }
)


def install_command(module_name: str) -> str:
    """Return installation guidance for a Python import name."""
    extra = _MODULE_EXTRAS.get(module_name)
    if extra is None:
        return f"pip install {module_name}"

    command = f'pip install "recount3[{extra}]"'
    if module_name == "pyBigWig":
        command += "\n  conda install -c conda-forge -c bioconda pybigwig"
    return command


def _format_import_error(
    module_name: str, exc: Exception, *, class_name: str | None = None
) -> str:
    """Explain a missing package, missing class, or failure during import."""
    if class_name is not None:
        reason = f"Module {module_name!r} does not export {class_name!r}."
    elif isinstance(exc, ModuleNotFoundError) and exc.name == module_name:
        reason = (
            f"Optional dependency {module_name!r} is required for this feature."
        )
    else:
        reason = (
            f"Optional dependency {module_name!r} could not be imported."
            f"\n\nCause: {exc!r}"
        )
    return f"{reason}\n\nInstall it with:\n\n  {install_command(module_name)}\n"


def import_optional_module(module_name: str) -> types.ModuleType:
    """Import an optional dependency using Python's module cache.

    Raises:
        ImportError: If the package is missing or fails during import,
            including native extension failures.
    """
    try:
        return importlib.import_module(module_name)
    except Exception as exc:
        raise ImportError(_format_import_error(module_name, exc)) from exc


def _import_class(module_name: str, class_name: str) -> type[Any]:
    """Load a class and report missing exports with installation guidance."""
    module = import_optional_module(module_name)
    try:
        return getattr(module, class_name)
    except AttributeError as exc:
        raise ImportError(
            _format_import_error(module_name, exc, class_name=class_name)
        ) from exc


def get_biocframe_class() -> type[biocframe.BiocFrame]:
    """Return the BiocPy BiocFrame class."""
    return _import_class("biocframe", "BiocFrame")


def get_genomicranges_class() -> type[genomicranges.GenomicRanges]:
    """Return the BiocPy GenomicRanges class."""
    return _import_class("genomicranges", "GenomicRanges")


def get_summarizedexperiment_class() -> (
    type[summarizedexperiment.SummarizedExperiment]
):
    """Return the BiocPy SummarizedExperiment class."""
    return _import_class("summarizedexperiment", "SummarizedExperiment")


def get_ranged_summarizedexperiment_class() -> (
    type[summarizedexperiment.RangedSummarizedExperiment]
):
    """Return the BiocPy RangedSummarizedExperiment class."""
    return _import_class("summarizedexperiment", "RangedSummarizedExperiment")


def get_pybigwig_module() -> types.ModuleType:
    """Return the optional ``pyBigWig`` module."""
    return import_optional_module("pyBigWig")


def ensure_biocpy_support(*, ranged: bool) -> None:
    """Check the classes required to construct a plain or ranged experiment."""
    get_biocframe_class()
    if ranged:
        get_genomicranges_class()
        get_ranged_summarizedexperiment_class()
    else:
        get_summarizedexperiment_class()


def ensure_anndata_support() -> None:
    """Check both dependencies used by BiocPy's AnnData conversion."""
    for module_name in ("anndata", "delayedarray"):
        import_optional_module(module_name)
