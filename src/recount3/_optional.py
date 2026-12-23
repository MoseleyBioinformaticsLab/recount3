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
    """Return installation guidance for a Python import name.

    Args:
        module_name: Import name of the package, such as ``"pyBigWig"``.

    Returns:
        A ``pip`` command that installs the matching recount3 extra, or the
        package itself when no extra provides it. For ``pyBigWig``, a second
        line gives the conda alternative.

    Examples:
        >>> install_command("biocframe")
        'pip install "recount3[biocpy]"'
        >>> install_command("polars")
        'pip install polars'
        >>> print(install_command("pyBigWig"))
        pip install "recount3[bigwig]"
          conda install -c conda-forge -c bioconda pybigwig
    """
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
    """Explain a missing package, missing class, or failure during import.

    Args:
        module_name: Import name of the optional package.
        exc: Exception raised by the import or attribute lookup.
        class_name: Name of the class that the module does not export. None
            reports a failure to import the module itself.

    Returns:
        A message with the reason and installation guidance. The original
        exception is included when the package is present but fails to import,
        or when one of its own dependencies is missing.

    Examples:
        >>> exc = ModuleNotFoundError("No module", name="anndata")
        >>> print(_format_import_error("anndata", exc).splitlines()[0])
        Optional dependency 'anndata' is required for this feature.
        >>> exc = OSError("libBigWig.so not found")
        >>> print(_format_import_error("pyBigWig", exc).splitlines()[2])
        Cause: OSError('libBigWig.so not found')
    """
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

    Args:
        module_name: Import name of the package, such as ``"anndata"``.

    Returns:
        The imported module.

    Raises:
        ImportError: If the package is missing or fails during import,
            including native extension failures. The original exception is
            chained as the cause.

    Examples:
        >>> import_optional_module("json").__name__
        'json'
        >>> try:
        ...     import_optional_module("not_a_package")
        ... except ImportError as exc:
        ...     print(str(exc).splitlines()[0])
        Optional dependency 'not_a_package' is required for this feature.
    """
    try:
        return importlib.import_module(module_name)
    except Exception as exc:
        raise ImportError(_format_import_error(module_name, exc)) from exc


def _import_class(module_name: str, class_name: str) -> type[Any]:
    """Load a class and report missing exports with installation guidance.

    Args:
        module_name: Import name of the package that exports the class.
        class_name: Attribute name of the class.

    Returns:
        The class object.

    Raises:
        ImportError: If the package cannot be imported or does not export
            ``class_name``.

    Examples:
        >>> _import_class("collections", "OrderedDict").__name__
        'OrderedDict'
        >>> try:
        ...     _import_class("collections", "BiocFrame")
        ... except ImportError as exc:
        ...     print(str(exc).splitlines()[0])
        Module 'collections' does not export 'BiocFrame'.
    """
    module = import_optional_module(module_name)
    try:
        return getattr(module, class_name)
    except AttributeError as exc:
        raise ImportError(
            _format_import_error(module_name, exc, class_name=class_name)
        ) from exc


def get_biocframe_class() -> type[biocframe.BiocFrame]:
    """Return the BiocPy BiocFrame class.

    Returns:
        The :class:`biocframe.BiocFrame` class.

    Raises:
        ImportError: If ``biocframe`` is unavailable or lacks the class.

    Examples:
        Build a frame from column data::

            bf_cls = get_biocframe_class()
            samples = bf_cls({"external_id": ["SRR1", "SRR2"]})
    """
    return _import_class("biocframe", "BiocFrame")


def get_genomicranges_class() -> type[genomicranges.GenomicRanges]:
    """Return the BiocPy GenomicRanges class.

    Returns:
        The :class:`genomicranges.GenomicRanges` class.

    Raises:
        ImportError: If ``genomicranges`` is unavailable or lacks the class.

    Examples:
        Check whether an object already holds ranges::

            gr_cls = get_genomicranges_class()
            has_ranges = isinstance(ranges, gr_cls)
    """
    return _import_class("genomicranges", "GenomicRanges")


def get_summarizedexperiment_class() -> (
    type[summarizedexperiment.SummarizedExperiment]
):
    """Return the BiocPy SummarizedExperiment class.

    Returns:
        The :class:`summarizedexperiment.SummarizedExperiment` class.

    Raises:
        ImportError: If ``summarizedexperiment`` is unavailable or lacks the
            class.

    Examples:
        Validate an experiment argument::

            se_cls = get_summarizedexperiment_class()
            if not isinstance(experiment, se_cls):
                raise TypeError("Expected a SummarizedExperiment.")
    """
    return _import_class("summarizedexperiment", "SummarizedExperiment")


def get_ranged_summarizedexperiment_class() -> (
    type[summarizedexperiment.RangedSummarizedExperiment]
):
    """Return the BiocPy RangedSummarizedExperiment class.

    Returns:
        The :class:`summarizedexperiment.RangedSummarizedExperiment` class.

    Raises:
        ImportError: If ``summarizedexperiment`` is unavailable or lacks the
            class.

    Examples:
        A ranged experiment is also a plain experiment::

            rse_cls = get_ranged_summarizedexperiment_class()
            assert issubclass(rse_cls, get_summarizedexperiment_class())
    """
    return _import_class("summarizedexperiment", "RangedSummarizedExperiment")


def get_pybigwig_module() -> types.ModuleType:
    """Return the optional ``pyBigWig`` module.

    Returns:
        The imported ``pyBigWig`` module.

    Raises:
        ImportError: If ``pyBigWig`` is missing or its native extension fails
            to load.

    Examples:
        Open a file with the native API::

            pybigwig = get_pybigwig_module()
            handle = pybigwig.open("example.bw")
            handle.close()
    """
    return import_optional_module("pyBigWig")


def ensure_biocpy_support(*, ranged: bool) -> None:
    """Check the classes required to construct a plain or ranged experiment.

    Args:
        ranged: True checks for ``BiocFrame``, ``GenomicRanges``, and
            ``RangedSummarizedExperiment``. False checks for ``BiocFrame`` and
            ``SummarizedExperiment``.

    Raises:
        ImportError: If a required package or class is unavailable.

    Examples:
        Fail before downloading data that could not be assembled::

            ensure_biocpy_support(ranged=True)
    """
    get_biocframe_class()
    if ranged:
        get_genomicranges_class()
        get_ranged_summarizedexperiment_class()
    else:
        get_summarizedexperiment_class()


def ensure_anndata_support() -> None:
    """Check both dependencies used by BiocPy's AnnData conversion.

    Raises:
        ImportError: If ``anndata`` or ``delayedarray`` is unavailable.

    Examples:
        Fail before building an experiment that could not be converted::

            ensure_anndata_support()
    """
    for module_name in ("anndata", "delayedarray"):
        import_optional_module(module_name)
