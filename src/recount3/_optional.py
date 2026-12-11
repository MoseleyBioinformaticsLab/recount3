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

:func:`import_optional_module` caches successful imports and raises
:exc:`ImportError` with installation guidance if loading fails. Feature
helpers use it to retrieve BiocPy experiment and genomic range classes,
BiocFrame, and the modules for BigWig access and AnnData conversion.

Callers preparing an AnnData export can use :func:`ensure_anndata_support`
to check for both ``anndata`` and ``delayedarray`` before downloading data or
assembling an experiment.
"""

from __future__ import annotations

import functools
import importlib
import types
from typing import Any, cast, TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    import biocframe  # type: ignore[import-not-found]
    import genomicranges  # type: ignore[import-not-found]
    import summarizedexperiment  # type: ignore[import-not-found]


_OPTIONAL_DEPENDENCY_INSTALL_COMMANDS = types.MappingProxyType(
    {
        "biocframe": 'pip install "recount3[biocpy]"',
        "genomicranges": 'pip install "recount3[biocpy]"',
        "summarizedexperiment": 'pip install "recount3[biocpy]"',
        "pyBigWig": (
            'pip install "recount3[bigwig]"\n'
            "  conda install -c conda-forge -c bioconda pybigwig"
        ),
        "pybiocfilecache": 'pip install "recount3[pybiocfilecache]"',
        "pyarrow": 'pip install "recount3[parquet]"',
        "anndata": 'pip install "recount3[anndata]"',
        "delayedarray": 'pip install "recount3[anndata]"',
    }
)


def _format_optional_dependency_import_error(
    module_name: str,
    exc: BaseException | None = None,
) -> str:
    """Format a standardized ImportError message for an optional dependency.

    Args:
        module_name: Import name used by Python (for example, ``pyBigWig``).
        exc: Underlying exception raised during import, if available.

    Returns:
        A user-facing error message suitable for raising as ImportError.
    """
    command = _OPTIONAL_DEPENDENCY_INSTALL_COMMANDS.get(
        module_name,
        f"pip install {module_name}",
    )

    detail = ""
    if exc is not None:
        detail = f"\n\nOriginal import error: {exc!r}"

    return (
        f"Optional dependency {module_name!r} is required for this feature."
        f"{detail}\n\nInstall it with:\n\n  {command}\n"
    )


def _format_optional_dependency_import_failure(
    module_name: str,
    exc: BaseException,
) -> str:
    """Return an error message for an optional dependency that failed to import.

    Some optional dependencies are native extensions. In those cases, importing
    the module can fail even when it is installed (for example, due to missing
    shared libraries). This helper surfaces the original failure while still
    including installation guidance.

    Args:
        module_name: Import name used by Python.
        exc: The underlying exception raised during import.

    Returns:
        A detailed message suitable for raising as an :exc:`ImportError`.
    """
    return (
        f"Optional dependency {module_name!r} could not be imported.\n"
        f"Import error: {exc!r}\n\n"
        f"{_format_optional_dependency_import_error(module_name)}"
    )


@functools.cache
def import_optional_module(module_name: str) -> types.ModuleType:
    """Import and cache an optional dependency.

    This is the single entry point for optional runtime imports.

    Args:
        module_name: Import name used by Python (for example, "biocframe").

    Returns:
        The imported module.

    Raises:
        ImportError: If the dependency is missing or fails to import.
    """
    try:
        return importlib.import_module(module_name)
    except ModuleNotFoundError as exc:
        raise ImportError(
            _format_optional_dependency_import_error(module_name),
        ) from exc
    except Exception as exc:
        raise ImportError(
            _format_optional_dependency_import_failure(module_name, exc),
        ) from exc


def _get_module_attribute(
    module: types.ModuleType,
    attribute_name: str,
    *,
    module_name: str,
) -> Any:
    """Return an attribute from an imported module with a stable error message.

    Args:
        module: Imported module returned by import_optional_module.
        attribute_name: Attribute to retrieve from the module.
        module_name: Import name used to load the module. This is used only for
          error messaging.

    Returns:
        The attribute value.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    try:
        return getattr(module, attribute_name)
    except AttributeError as exc:
        raise ImportError(
            _format_optional_dependency_import_error(module_name, exc),
        ) from exc


def get_biocframe_class() -> type[biocframe.BiocFrame]:
    """Return the BiocPy "biocframe.BiocFrame" class.

    Returns:
        The "biocframe.BiocFrame" class.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    module = import_optional_module("biocframe")
    return cast(
        "type[biocframe.BiocFrame]",
        _get_module_attribute(
            module,
            "BiocFrame",
            module_name="biocframe",
        ),
    )


def get_genomicranges_class() -> type[genomicranges.GenomicRanges]:
    """Return the BiocPy "genomicranges.GenomicRanges" class.

    Returns:
        The "genomicranges.GenomicRanges" class.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    module = import_optional_module("genomicranges")
    return cast(
        "type[genomicranges.GenomicRanges]",
        _get_module_attribute(
            module,
            "GenomicRanges",
            module_name="genomicranges",
        ),
    )


def get_summarizedexperiment_class() -> (
    type[summarizedexperiment.SummarizedExperiment]
):
    """Return the BiocPy "summarizedexperiment.SummarizedExperiment" class.

    Returns:
        The "summarizedexperiment.SummarizedExperiment" class.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    module = import_optional_module("summarizedexperiment")
    return cast(
        "type[summarizedexperiment.SummarizedExperiment]",
        _get_module_attribute(
            module,
            "SummarizedExperiment",
            module_name="summarizedexperiment",
        ),
    )


def get_ranged_summarizedexperiment_class() -> (
    type[summarizedexperiment.RangedSummarizedExperiment]
):
    """Return the BiocPy RangedSummarizedExperiment class.

    Returns:
        The "summarizedexperiment.RangedSummarizedExperiment" class.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    module = import_optional_module("summarizedexperiment")
    return cast(
        "type[summarizedexperiment.RangedSummarizedExperiment]",
        _get_module_attribute(
            module,
            "RangedSummarizedExperiment",
            module_name="summarizedexperiment",
        ),
    )


def get_pybigwig_module() -> types.ModuleType:
    """Return the optional ``pyBigWig`` module.

    This is a small convenience wrapper around import_optional_module so that
    callers do not need to hard-code the import name.

    Returns:
        The imported ``pyBigWig`` module.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    return import_optional_module("pyBigWig")


def get_anndata_module() -> types.ModuleType:
    """Return the optional ``anndata`` module.

    Returns:
        The imported ``anndata`` module.

    Raises:
        ImportError: If the optional dependency is missing or fails to import.
    """
    return import_optional_module("anndata")


def ensure_anndata_support() -> None:
    """Verify that AnnData conversion is possible before doing expensive work.

    :meth:`summarizedexperiment.SummarizedExperiment.to_anndata` imports both
    ``anndata`` and ``delayedarray``, and ``summarizedexperiment`` declares
    neither as a required dependency. Probing both up front lets callers fail
    before downloading and assembling data that cannot then be written.

    Raises:
        ImportError: If either dependency is missing or fails to import.
    """
    for module_name in ("anndata", "delayedarray"):
        import_optional_module(module_name)
