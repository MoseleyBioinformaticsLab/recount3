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
"""Command-line interface for recount3.

This module is the adapter between command-line arguments and the package's
Python API. It builds the ``argparse`` command tree, resolves configuration,
encodes and reads manifests, coordinates downloads, writes bundle outputs,
and translates expected failures into process exit codes.

The installed ``recount3`` command and ``python -m recount3`` both call
:func:`main`. Importing this module does not parse arguments or perform I/O.
The end-user command reference and shell recipes live in ``docs/cli.rst``.
"""

from __future__ import annotations

import argparse
from collections.abc import Iterable, Iterator, Mapping
import concurrent.futures
import contextlib
import dataclasses
import datetime
import errno
import json
import logging
import os
import pathlib
import pickle
import stat
import sys
import types
from typing import Any, get_args, TextIO

from recount3 import _export
from recount3 import _optional
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from recount3 import types as r3_types
from recount3 import version

_PROJECT_SELECTORS = frozenset({"organism", "data_source", "project"})
_JUNCTION_SELECTORS = frozenset({"junction_type", "junction_extension"})
_PROJECT_OPTIONS = _JUNCTION_SELECTORS | {
    "genomic_unit",
    "annotation",
    "annotation_extension",
    "include_metadata",
    "include_bigwig",
}

_SEARCH_MODE_FILTERS: Mapping[str, frozenset[str]] = types.MappingProxyType(
    {
        "annotations": frozenset(
            {"organism", "genomic_unit", "annotation_extension"}
        ),
        "gene-exon": _PROJECT_SELECTORS
        | {"genomic_unit", "annotation_extension"},
        "junctions": _PROJECT_SELECTORS | _JUNCTION_SELECTORS,
        "metadata": _PROJECT_SELECTORS | {"table_name"},
        "bigwig": _PROJECT_SELECTORS | {"sample"},
        "project": _PROJECT_SELECTORS | _PROJECT_OPTIONS,
        "sources": frozenset({"organism"}),
        "source-meta": frozenset({"organism", "data_source"}),
        "collections": frozenset({"organism"}),
        "collection": frozenset({"organism", "collection", "project"})
        | _PROJECT_OPTIONS,
    }
)

_PYTHON_FILTER_ALIASES: Mapping[str, str] = types.MappingProxyType(
    {
        "annotations": "annotation",
        "data_sources": "data_source",
        "genomic_units": "genomic_unit",
        "junction_exts": "junction_extension",
        "junction_extensions": "junction_extension",
        "junction_types": "junction_type",
        "organisms": "organism",
        "projects": "project",
        "samples": "sample",
        "table_names": "table_name",
    }
)


def _positive_int(value: str) -> int:
    """Parse a CLI size or count that must be at least one.

    Args:
        value: Text of the command-line argument.

    Returns:
        The parsed integer.

    Raises:
        argparse.ArgumentTypeError: If ``value`` is not an integer or is below
            one. ``argparse`` reports it as a usage error.

    Examples:
        >>> _positive_int("8")
        8
        >>> _positive_int("0")
        Traceback (most recent call last):
            ...
        argparse.ArgumentTypeError: must be at least 1
    """
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be a positive integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def _add_experiment_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the shared options for bundle se and bundle rse.

    Args:
        parser: Subcommand parser to extend in place.

    Examples:
        >>> parser = argparse.ArgumentParser()
        >>> _add_experiment_arguments(parser)
        >>> args = parser.parse_args(
        ...     ["--from=m.jsonl", "--genomic-unit=gene", "--out=se.pkl"]
        ... )
        >>> args.manifest, args.genomic_unit, args.join
        ('m.jsonl', 'gene', 'inner')
    """
    parser.add_argument(
        "--from",
        dest="manifest",
        required=True,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest (or '-' for stdin) "
            "produced by 'recount3 search'."
        ),
    )
    parser.add_argument(
        "--genomic-unit",
        choices=("gene", "exon", "junction"),
        required=True,
        help=(
            "Which feature type to assemble. Only "
            "resources matching this unit are included."
        ),
    )
    parser.add_argument(
        "--annotation",
        default=None,
        metavar="KEY",
        help=(
            "Annotation extension to select for gene/exon "
            "counts (e.g., 'G026', 'G029', 'R109'). "
            "Select one when the manifest includes multiple annotations."
        ),
    )
    parser.add_argument(
        "--assay-name",
        default=r3_bundle._DEFAULT_ASSAY_NAME,
        help=(
            "Name for the assay slot in the experiment. Change "
            "this if you plan to merge multiple assays."
        ),
    )
    parser.add_argument(
        "--join",
        choices=("inner", "outer"),
        default=r3_bundle._DEFAULT_JOIN_POLICY,
        help=(
            "Join policy when stacking matrices across "
            "projects. 'inner': only shared features. "
            "'outer': include every feature and use zero where a project "
            "lacks that feature. Missing input counts are invalid."
        ),
    )
    parser.add_argument(
        "--sanitize-columns",
        action="store_true",
        help=(
            "Replace '/' with '_' in obs/var column "
            "names and uns keys before writing .h5ad. HDF5 treats a slash "
            "as a path separator. Ignored for .pkl output."
        ),
    )
    parser.add_argument(
        "--out",
        required=True,
        metavar="FILE",
        help=(
            "Output file path. Use .pkl for a Python "
            "pickle or .h5ad for an AnnData HDF5 file "
            "(requires the 'recount3[anndata]' extra)."
        ),
    )


def _build_parser() -> argparse.ArgumentParser:
    """Return the top-level argument parser for the recount3 CLI.

    The parser is split into subparsers for each top-level job. Global flags
    that map to the run-time :class:`Config` are defined here. :func:`main`
    turns them into a configuration through
    :func:`_build_config_from_env_and_flags` before it runs the subcommand.

    Returns:
      A configured :class:`argparse.ArgumentParser` instance.

    Examples:
        >>> parser = _build_parser()
        >>> args = parser.parse_args(["download", "--from=m.jsonl", "--jobs=2"])
        >>> args.command, args.manifest, args.jobs
        ('download', 'm.jsonl', 2)
    """
    parser = argparse.ArgumentParser(
        prog="recount3",
        allow_abbrev=False,
        description=(
            "Discover, download, and assemble recount3 RNA-seq "
            "resources.\n\n"
            "Typical workflow:\n"
            "  1. recount3 search  — discover resources, "
            "produce a JSONL manifest\n"
            "  2. recount3 download — download resources "
            "from a manifest\n"
            "  3. recount3 bundle  — assemble downloaded "
            "resources into analysis objects\n\n"
            "All flags below are optional and override "
            "environment variables\n"
            "(RECOUNT3_URL, RECOUNT3_CACHE_DIR, "
            "RECOUNT3_HTTP_TIMEOUT, etc.)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--base-url",
        default=None,
        metavar="URL",
        help=(
            "Override the recount3 mirror base URL. "
            "Env: RECOUNT3_URL. "
            f"Default: {r3_config._DEFAULT_BASE_URL}."
        ),
    )
    parser.add_argument(
        "--cache-backend",
        choices=r3_config._CACHE_BACKENDS,
        default=None,
        help="Cache registry. Env: RECOUNT3_CACHE_BACKEND.",
    )
    parser.add_argument(
        "--cache-dir",
        default=None,
        metavar="DIR",
        help=(
            "Local directory for caching downloaded files. "
            "Env: RECOUNT3_CACHE_DIR. "
            "Default: ~/.cache/recount3/files for filesystem; "
            "R's recount3 cache directory for pybiocfilecache."
        ),
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=None,
        metavar="SEC",
        help=(
            "Positive HTTP request timeout in seconds. "
            "Env: RECOUNT3_HTTP_TIMEOUT. "
            f"Default: {r3_config._DEFAULT_TIMEOUT}."
        ),
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Maximum download attempts on transient errors, including "
            "the initial request. Both 0 and 1 allow a single attempt. "
            "Env: RECOUNT3_MAX_RETRIES. "
            f"Default: {r3_config._DEFAULT_MAX_RETRIES}."
        ),
    )
    parser.add_argument(
        "--insecure-ssl",
        action="store_true",
        help=(
            "Disable TLS certificate verification. "
            "Applies only to https base URLs (no-op for the default http "
            "Duffel mirror). NOT recommended outside debugging. "
            "Env: RECOUNT3_INSECURE_SSL=1."
        ),
    )
    parser.add_argument(
        "--user-agent",
        default=None,
        metavar="STRING",
        help="Custom HTTP User-Agent header. Env: RECOUNT3_USER_AGENT.",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        metavar="BYTES",
        help=(
            "Positive streaming chunk size for downloads "
            "and file copies. "
            "Env: RECOUNT3_CHUNK_SIZE. "
            f"Default: {r3_config._DEFAULT_CHUNK_SIZE}."
        ),
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help=(
            "Suppress informational messages; only show "
            "warnings and errors (WARNING level)."
        ),
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help=(
            "Show detailed debug output including HTTP "
            "requests, cache operations, and exception "
            "tracebacks."
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {version.__version__}",
    )

    subparsers = parser.add_subparsers(
        dest="command",
        metavar="<command>",
        required=True,
    )

    ids_parser = subparsers.add_parser(
        "ids",
        help="Emit unique sample and project ID lists.",
        description=(
            "Query the recount3 mirror for every known sample "
            "and project ID. Useful for scripting loops or "
            "verifying that a project exists before running a "
            "full search."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ids_parser.add_argument(
        "--organism",
        default="",
        help=(
            'Restrict to "human" or "mouse". '
            "Omit or leave empty to list IDs for both."
        ),
    )
    ids_parser.add_argument(
        "--samples-out",
        default=None,
        metavar="FILE",
        help=(
            "Write the sample ID list to FILE "
            "(one ID per line). Prints to stdout if omitted."
        ),
    )
    ids_parser.add_argument(
        "--projects-out",
        default=None,
        metavar="FILE",
        help=(
            "Write the project ID list to FILE "
            "(one ID per line). Prints to stdout if omitted."
        ),
    )

    search_parser = subparsers.add_parser(
        "search",
        help="Discover resources and emit a manifest.",
        description=(
            "Discover recount3 resources and emit a "
            "JSONL or TSV manifest.\n\n"
            "Choose a MODE to select the resource family, "
            "then supply the required key=value filters as "
            "positional arguments. The manifest can be piped "
            "directly into 'recount3 download --from=-'."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Required filters per mode:\n"
            "  annotations: organism, genomic_unit,"
            " annotation_extension\n"
            "  gene-exon:   organism, data_source,"
            " genomic_unit, project\n"
            "               (optional: annotation_extension; defaults to "
            "the organism's primary annotation)\n"
            "  junctions:   organism, data_source, project\n"
            "               (optional: junction_type=ALL,"
            " junction_extension=MM)\n"
            "  metadata:    organism, data_source,"
            " table_name, project\n"
            "  bigwig:      organism, data_source,"
            " project, sample\n"
            "  project:     organism, data_source, project\n"
            "               (optional: genomic_unit=gene,exon;"
            " annotation=default|all|name;\n"
            "               annotation_extension=G026,G029"
            " [overrides annotation];\n"
            "               junction_extension=MM,RR,ID;"
            " include_metadata=true|false;\n"
            "               include_bigwig=true|false)\n"
            "  sources:     organism\n"
            "  source-meta: organism, data_source\n"
            "  collections: organism\n"
            "  collection:  organism, collection\n"
            "               (optional: project and project mode options;\n"
            "               junction files are requested explicitly)\n"
            "\nFilter value reference:\n"
            "  organism:             human | mouse\n"
            "  data_source:          sra | gtex | tcga\n"
            "  genomic_unit:         gene | exon | junction\n"
            "  annotation_extension (human): "
            f"{' | '.join(search.annotation_options('human').values())}\n"
            "  annotation_extension (mouse): "
            f"{' | '.join(search.annotation_options('mouse').values())}\n"
            "  table_name:           recount_qc | "
            "recount_project_info | ...\n"
            "\nExamples:\n"
            "  # Discover gene annotations and save as "
            "JSONL:\n"
            "  recount3 search annotations "
            "organism=human genomic_unit=gene \\\n"
            "      annotation_extension=G026 "
            "--format=jsonl > manifest.jsonl\n\n"
            "  # Search gene counts and pipe directly "
            "into download:\n"
            "  recount3 search gene-exon organism=human "
            "data_source=sra \\\n"
            "      genomic_unit=gene project=SRP009615 "
            "--format=jsonl | \\\n"
            "  recount3 download --from=- --dest=./out\n\n"
            "  # Discover all resources for a project:\n"
            "  recount3 search project organism=human "
            "data_source=sra \\\n"
            "      project=SRP009615\n"
        ),
    )
    search_parser.add_argument(
        "mode",
        choices=_SEARCH_MODE_FILTERS,
        metavar="MODE",
        help="Resource family to search. Choices: %(choices)s.",
    )
    search_parser.add_argument(
        "filters",
        nargs="*",
        metavar="key=value",
        help=(
            "One or more key=value filter pairs "
            "(e.g., organism=human data_source=sra "
            "project=SRP009615). Required filters depend "
            "on MODE; see epilog below."
        ),
    )
    search_parser.add_argument(
        "--format",
        choices=("jsonl", "tsv"),
        default="jsonl",
        help=(
            "Output format. 'jsonl' emits one JSON object "
            "per resource (ideal for piping into download). "
            "'tsv' emits a tab-separated table."
        ),
    )
    output_group = search_parser.add_mutually_exclusive_group()
    output_group.add_argument(
        "--output",
        default=None,
        metavar="FILE",
        help=(
            "Write the manifest to FILE instead of stdout. "
            "Mutually exclusive with --outdir."
        ),
    )
    output_group.add_argument(
        "--outdir",
        default=None,
        metavar="DIR",
        help=(
            "Write the manifest to DIR with an "
            "auto-generated timestamped filename "
            "(e.g., gene-exon-20250315-091200.jsonl). "
            "Mutually exclusive with --output."
        ),
    )

    download_parser = subparsers.add_parser(
        "download",
        help="Download resources from a manifest.",
        description=(
            "Download recount3 resources described by a "
            "JSONL manifest (from 'recount3 search') or a "
            "single inline JSON object.\n\n"
            "Progress is reported on stderr. "
            "Each completion also writes one JSON event "
            "to stdout (fields: url, status, dest, "
            "error). Status is 'ok', 'skipped', or 'error'."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  # Download from a saved manifest file:\n"
            "  recount3 download --from=manifest.jsonl "
            "--dest=./data --jobs=8\n\n"
            "  # Pipe search output directly into "
            "download:\n"
            "  recount3 search gene-exon organism=human "
            "data_source=sra \\\n"
            "      genomic_unit=gene project=SRP009615 "
            "--format=jsonl | \\\n"
            "  recount3 download --from=- --dest=./data\n\n"
            "  # Download into a zip archive:\n"
            "  recount3 download --from=manifest.jsonl "
            "--dest=bundle.zip\n\n"
            "Exit codes:\n"
            "  0  All resources downloaded or skipped.\n"
            "  2  Invalid input, setup failure, or all "
            "resources failed.\n"
            "  3  Some resources failed (partial failure).\n"
            "  130  Interrupted."
        ),
    )
    source_group = download_parser.add_mutually_exclusive_group(required=True)
    source_group.add_argument(
        "--from",
        dest="manifest",
        default=None,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest file produced by "
            "'recount3 search'. Use '-' to read from "
            "stdin (enables piping)."
        ),
    )
    source_group.add_argument(
        "--inline",
        default=None,
        metavar="JSON",
        help=(
            "A single resource as an inline JSON object "
            "on the command line. Useful for downloading "
            "one resource without creating a manifest file."
        ),
    )
    download_parser.add_argument(
        "--dest",
        default=".",
        metavar="PATH",
        help=(
            "Destination directory or .zip file path. "
            "If a directory, files are placed flat inside "
            "it. If a .zip path, all resources are bundled "
            "into the archive."
        ),
    )
    download_parser.add_argument(
        "--overwrite",
        action="store_true",
        help=(
            "Overwrite files that already exist at the "
            "destination. Without this flag, existing files "
            "are skipped (status='skipped')."
        ),
    )
    download_parser.add_argument(
        "--jobs",
        type=_positive_int,
        default=8,
        metavar="N",
        help=(
            "Number of parallel download threads. "
            "Increase for high-bandwidth connections or "
            "large manifests."
        ),
    )
    download_parser.add_argument(
        "--cache",
        choices=get_args(r3_types.CacheMode),
        default="enable",
        help=(
            "Cache behavior. 'enable': use local cache, "
            "download only if missing. 'disable': stream "
            "directly to dest, bypass cache entirely. "
            "'update': re-download into cache first, then "
            "copy to dest."
        ),
    )

    bundle_parser = subparsers.add_parser(
        "bundle",
        help="Assemble resources into analysis objects.",
        description=(
            "Assemble multiple recount3 resources into "
            "analysis-ready objects: stacked count "
            "matrices, SummarizedExperiments, or "
            "RangedSummarizedExperiments.\n\n"
            "Each bundle subcommand reads a JSONL manifest "
            "(from 'recount3 search') and produces a single "
            "output file."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    bundle_subparsers = bundle_parser.add_subparsers(
        dest="bundle_cmd",
        metavar="<bundle-cmd>",
        required=True,
    )

    stack_parser = bundle_subparsers.add_parser(
        "stack-counts",
        help="Stack count matrices into a single table.",
        description=(
            "Load gene/exon or junction count matrices "
            "from a manifest and concatenate them into a "
            "single pandas DataFrame. Outputs TSV, "
            "gzip-compressed TSV, or Parquet."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    stack_parser.add_argument(
        "--from",
        dest="manifest",
        required=True,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest (or '-' for stdin) "
            "containing count-file resources."
        ),
    )
    stack_parser.add_argument(
        "--compat",
        choices=get_args(r3_types.CompatibilityMode),
        default=r3_bundle._DEFAULT_COMPATIBILITY,
        help=(
            "'family' groups gene and exon counts together and junctions "
            "separately. 'feature' also requires matching genomic units "
            "or matching junction types and extensions."
        ),
    )
    stack_parser.add_argument(
        "--join",
        choices=("inner", "outer"),
        default=r3_bundle._DEFAULT_JOIN_POLICY,
        help=(
            "How to handle mismatched row/column indices "
            "across matrices. 'inner': keep only shared "
            "features/samples. 'outer': keep all, fill "
            "missing values with NaN."
        ),
    )
    stack_parser.add_argument(
        "--axis",
        type=int,
        choices=(0, 1),
        default=1,
        help=(
            "Concatenation axis. 0: stack rows (add more "
            "features). 1: stack columns (add more samples, "
            "the typical case)."
        ),
    )
    stack_parser.add_argument(
        "--verify-integrity",
        action="store_true",
        help=(
            "Raise an error if the resulting index "
            "contains duplicates. Useful for catching "
            "accidentally overlapping manifests."
        ),
    )
    stack_parser.add_argument(
        "--densify",
        action="store_true",
        help=(
            "Convert sparse columns to dense before "
            "writing Parquet. Junction count matrices "
            "load sparse and no Parquet engine accepts "
            "pandas sparse dtypes, so .parquet output "
            "fails without this flag. Densifying "
            "materializes every implicit zero and can "
            "need far more memory. Ignored for text "
            "formats, which already write dense rows."
        ),
    )
    stack_parser.add_argument(
        "--out",
        required=True,
        metavar="FILE",
        help=(
            "Output file path. Extension determines "
            "format: .csv, .tsv (tab-separated), .tsv.gz "
            "(gzip-compressed TSV), or .parquet "
            "(Apache Parquet; requires a Parquet engine: "
            "pip install 'recount3[parquet]', or any "
            "pyarrow/fastparquet install pandas accepts). "
            "Engine availability is checked before "
            "downloading anything."
        ),
    )

    se_parser = bundle_subparsers.add_parser(
        "se",
        help="Build a SummarizedExperiment.",
        description=(
            "Assemble resources from a manifest into a "
            "BiocPy SummarizedExperiment. Requires the "
            "'recount3[biocpy]' extra. Output as a Python "
            "pickle (.pkl), or as an AnnData HDF5 file "
            "(.h5ad) with the 'recount3[anndata]' extra. "
            "Availability is checked before downloading "
            "anything."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    rse_parser = bundle_subparsers.add_parser(
        "rse",
        help="Build a RangedSummarizedExperiment.",
        description=(
            "Assemble resources from a manifest into a "
            "BiocPy RangedSummarizedExperiment, which adds "
            "genomic coordinates (GenomicRanges) to each "
            "feature row. Requires the 'recount3[biocpy]' "
            "extra. Output as .pkl, or as .h5ad with the "
            "'recount3[anndata]' extra."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    for experiment_parser in (se_parser, rse_parser):
        _add_experiment_arguments(experiment_parser)
    rse_parser.add_argument(
        "--allow-fallback-to-se",
        action="store_true",
        help=(
            "If genomic ranges cannot be derived for the "
            "selected annotation, fall back to emitting a "
            "plain SummarizedExperiment instead of raising "
            "an error."
        ),
    )

    smoke_parser = subparsers.add_parser(
        "smoke-test",
        help="Quick connectivity smoke test.",
        description=(
            "Check connectivity by fetching fresh metadata "
            "from the configured mirror. A successful "
            "fetch refreshes the cache when enabled and "
            "replaces the test files at --dest."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    smoke_parser.add_argument(
        "--dest",
        default="./recount3-smoke",
        metavar="DIR",
        help=(
            "Destination directory for smoke-test "
            "downloads (default: ./recount3-smoke)."
        ),
    )
    smoke_parser.add_argument(
        "--limit",
        type=_positive_int,
        default=1,
        metavar="N",
        help=(
            "Number of resources to discover and attempt "
            "to download. Increase to exercise more of "
            "the mirror."
        ),
    )

    return parser


def _build_config_from_env_and_flags(
    args: argparse.Namespace,
) -> r3_config.Config:
    """Construct a :class:`Config` from environment and CLI flags.

    Flag values override environment; unspecified flags keep defaults from
    :func:`default_config`.

    Args:
      args: Parsed CLI arguments.

    Returns:
      A :class:`Config` instance suitable for network and caching ops.

    Raises:
      recount3.errors.ConfigurationError: If a setting or the cache directory is
        invalid.

    Examples:
        >>> args = _build_parser().parse_args(["--timeout=30", "smoke-test"])
        >>> cfg = _build_config_from_env_and_flags(args)
        >>> cfg.timeout, cfg.cache_dir.is_absolute()
        (30, True)
    """
    cfg = r3_config.default_config(
        base_url=args.base_url or None,
        cache_backend=getattr(args, "cache_backend", None),
        cache_dir=args.cache_dir or None,
        timeout=args.timeout,
        max_retries=args.retries,
        chunk_size=args.chunk_size,
        user_agent=args.user_agent or None,
        insecure_ssl=args.insecure_ssl or None,
    )
    try:
        cache_dir = cfg.cache_dir.expanduser().resolve()
    except Exception as exc:
        raise errors.ConfigurationError(
            f"Invalid cache directory: {cfg.cache_dir!s}"
        ) from exc
    return dataclasses.replace(cfg, cache_dir=cache_dir)


def _init_logging(args: argparse.Namespace) -> None:
    """Configure logging verbosity per user preference.

    The root logger reports INFO and above by default, WARNING and above with
    ``--quiet``, and DEBUG and above with ``--verbose``, which wins if both are
    given. Messages go to stderr.

    Args:
      args: Parsed CLI arguments with ``--quiet`` or ``--verbose`` flags.

    Examples:
        ::

            args = _build_parser().parse_args(["--quiet", "smoke-test"])
            _init_logging(args)
            logging.getLogger().level == logging.WARNING  # True
    """
    level = logging.INFO
    if args.quiet:
        level = logging.WARNING
    if args.verbose:
        level = logging.DEBUG
    logging.basicConfig(
        level=level, format="%(levelname)s:%(name)s:%(message)s"
    )
    logging.getLogger().setLevel(level)


def _parse_filters(tokens: Iterable[str]) -> dict[str, str]:
    """Parse ``key=value`` tokens into a dictionary.

    Args:
      tokens: Iterable of strings, each of the form ``key=value``.

    Returns:
      A mapping of lower-cased keys to their values. Whitespace around keys and
      values is removed, and a repeated key keeps its last value.

    Raises:
      ValueError: If a token is not of the form ``key=value`` or its key is
        empty.

    Examples:
        >>> _parse_filters(["organism=human", "Project=SRP009615"])
        {'organism': 'human', 'project': 'SRP009615'}
    """
    result: dict[str, str] = {}
    for token in tokens:
        if "=" not in token:
            raise ValueError(
                f"Expected 'key=value' filter, got: {token!r} "
                f"(ensure no spaces around '=' or after commas)"
            )
        key, value = token.split("=", 1)
        key = key.strip().lower()
        value = value.strip()
        if not key:
            raise ValueError(f"Empty filter key in token: {token!r}")
        result[key] = value
    return result


def _boolean_filter(
    filters: Mapping[str, str], key: str, *, default: bool
) -> bool:
    """Read a boolean search filter, using the default only when absent.

    Args:
        filters: Parsed ``key=value`` selectors.
        key: Filter name.
        default: Value to use when the filter was not given.

    Returns:
        True for ``1``, ``true``, ``t``, ``yes``, ``y`` or ``on``, and False for
        ``0``, ``false``, ``f``, ``no``, ``n`` or ``off``, in any case.

    Raises:
        ValueError: If the value is none of these, including an empty value.

    Examples:
        >>> filters = {"include_metadata": "No"}
        >>> _boolean_filter(filters, "include_metadata", default=True)
        False
        >>> _boolean_filter(filters, "include_bigwig", default=False)
        False
    """
    value = filters.get(key)
    if value is None:
        return default
    match value.lower():
        case "1" | "true" | "t" | "yes" | "y" | "on":
            return True
        case "0" | "false" | "f" | "no" | "n" | "off":
            return False
        case _:
            raise ValueError(f"Invalid {key}={value!r}. Use true or false.")


def _reject_unknown_filters(mode: str, filters: Mapping[str, str]) -> None:
    """Raise if a filter key is one the given search mode never reads.

    ``key=value`` selectors are free-form, so a misspelling or a Python
    keyword name used at the shell would otherwise be dropped without a word
    and the command would emit its defaults instead. For ``search project``
    that means a full ten-resource manifest in place of the narrowed one the
    user asked for, which is wrong rather than merely unhelpful.

    Args:
      mode: The ``search`` subcommand mode, for example ``"project"``. A mode
        without a list of filters is not checked.
      filters: Parsed ``key=value`` selectors.

    Raises:
      ValueError: If any key is not read by ``mode``. The message names each
        offending key, the CLI spelling when the key is a known Python-API
        alias, and the keys the mode does accept.

    Examples:
        >>> _reject_unknown_filters("sources", {"organism": "human"})
        >>> _reject_unknown_filters(
        ...     "sources", {"organisms": "human"}
        ... )  # doctest: +ELLIPSIS
        Traceback (most recent call last):
            ...
        ValueError: Unknown filter(s) for mode='sources': 'organisms' (the ...
    """
    allowed = _SEARCH_MODE_FILTERS.get(mode)
    if allowed is None:
        return

    unknown = sorted(set(filters) - allowed)
    if not unknown:
        return

    details = []
    for key in unknown:
        alias = _PYTHON_FILTER_ALIASES.get(key)
        if alias is not None and alias in allowed:
            details.append(
                f"{key!r} (the Python API spelling; use {alias!r} here)"
            )
        else:
            details.append(repr(key))

    raise ValueError(
        f"Unknown filter(s) for mode={mode!r}: {', '.join(details)}. "
        f"This mode reads: {', '.join(sorted(allowed))}. "
        "Filters it does not read are ignored, which would emit a manifest "
        "that does not match the request."
    )


def _resource_from_dict(
    mapping: Mapping[str, Any], cfg: r3_config.Config
) -> r3_resource.R3Resource:
    """Create an :class:`R3Resource` from a manifest mapping.

    The mapping may contain convenience keys like ``url`` and ``arcname``.
    These are ignored during rehydration; the canonical URL and archive name
    are derived from the description and the current :class:`Config`.

    Args:
      mapping: JSON-like mapping for a single resource
        (often a line from JSONL).
      cfg: :class:`Config` for URL construction and caching behavior.

    Returns:
      A configured :class:`R3Resource` instance.

    Raises:
      KeyError: If ``resource_type`` or a field that the type requires is
        missing or empty.
      TypeError: If the mapping has an unknown field.
      ValueError: If the resource fields are invalid for that type.

    Examples:
        >>> cfg = r3_config.default_config(
        ...     base_url="https://example.org/recount3/"
        ... )
        >>> res = _resource_from_dict(
        ...     {
        ...         "resource_type": "annotations",
        ...         "organism": "human",
        ...         "genomic_unit": "gene",
        ...         "annotation_extension": "G026",
        ...     },
        ...     cfg,
        ... )
        >>> res.arcname
        'human/annotations/gene_sums/human.gene_sums.G026.gtf.gz'
    """
    return r3_resource.R3Resource.from_mapping(mapping, config=cfg)


@contextlib.contextmanager
def _text_output(
    path: pathlib.Path | None, *, newline: str | None = None
) -> Iterator[TextIO]:
    """Open a UTF-8 output and identify its path on write or close failures.

    Args:
        path: File to create or replace, along with its missing parent
            directories. None selects standard output, which is left open.
        newline: Newline handling as for :func:`open`. Ignored for standard
            output.

    Yields:
        The stream to write to.

    Raises:
        ValueError: If the file cannot be created, written or closed, or the
            body of the ``with`` statement raises another :exc:`OSError` while a
            file is open. Failures on standard output propagate unchanged.

    Examples:
        >>> with _text_output(None) as stream:
        ...     print("SRP009615", file=stream)
        SRP009615

        Write to a file instead::

            with _text_output(pathlib.Path("out/projects.txt")) as stream:
                stream.write("SRP009615")
    """
    if path is None:
        yield sys.stdout
        return
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline=newline) as handle:
            yield handle
    except OSError as exc:
        raise ValueError(f"Cannot write {path}: {exc}") from exc


def _write_jsonl(
    resources: Iterable[r3_resource.R3Resource],
    output_path: pathlib.Path | None,
) -> None:
    """Write one JSON object per line describing each resource.

    Each record includes the description fields and the derived ``url`` and
    ``arcname``. The ``collection`` field is included for collection resources.

    Args:
      resources: Iterable of resources to serialize.
      output_path: Optional file path; when ``None``, writes to stdout.

    Raises:
      ValueError: If the file cannot be written.
      OSError: If standard output cannot be written.

    Examples:
        ::

            found = search.search_data_sources(organism="human")
            _write_jsonl(found, pathlib.Path("manifest.jsonl"))
    """
    with _text_output(output_path) as stream:
        for res in resources:
            desc = res.description
            body = (
                dataclasses.asdict(desc)
                if dataclasses.is_dataclass(desc)
                else {}
            )
            if body.get("collection") is None:
                body.pop("collection", None)
            body["url"] = res.url
            body["arcname"] = res.arcname  # type: ignore[attr-defined]
            stream.write(json.dumps(body, ensure_ascii=False) + "\n")


def _write_tsv(
    resources: Iterable[r3_resource.R3Resource],
    output_path: pathlib.Path | None,
    *,
    include_collection: bool = False,
) -> None:
    """Write a TSV manifest with a stable column ordering.

    Columns:
      resource_type, organism, data_source, genomic_unit, project, sample,
      table_name, junction_type, annotation_extension,
      junction_extension, url, arcname, collection (when requested)

    Missing fields are left blank.

    Args:
      resources: Iterable of resources to serialize.
      output_path: Optional file path; when ``None``, writes to stdout.
      include_collection: Include the collection name column.

    Raises:
      ValueError: If the file cannot be written.
      OSError: If standard output cannot be written.

    Examples:
        ::

            found = search.search_collections(organism="human")
            _write_tsv(
                found, pathlib.Path("collections.tsv"), include_collection=True
            )
    """
    order = [
        "resource_type",
        "organism",
        "data_source",
        "genomic_unit",
        "project",
        "sample",
        "table_name",
        "junction_type",
        "annotation_extension",
        "junction_extension",
        "url",
        "arcname",
    ]
    if include_collection:
        order.append("collection")

    with _text_output(output_path, newline="") as stream:
        stream.write("\t".join(order) + "\n")
        for res in resources:
            desc = res.description
            row = (
                dataclasses.asdict(desc)
                if dataclasses.is_dataclass(desc)
                else {}
            )
            row["url"] = res.url
            row["arcname"] = res.arcname  # type: ignore[attr-defined]
            stream.write(
                "\t".join(str(row.get(key, "") or "") for key in order) + "\n"
            )


def _parse_manifest_record(
    raw: str, source: str, line: int, cfg: r3_config.Config
) -> r3_resource.R3Resource:
    """Decode and validate one record while its source position is known.

    Args:
        raw: JSON text of one record.
        source: Manifest name for error messages.
        line: Line number of the record, counted from one.
        cfg: Mirror and cache settings for the resource.

    Returns:
        The resource that the record describes.

    Raises:
        ValueError: If the text is not a JSON object, a field is neither a
            string nor null, or the fields do not describe a valid resource. The
            message starts with the source and line.

    Examples:
        >>> cfg = r3_config.default_config(
        ...     base_url="https://example.org/recount3/"
        ... )
        >>> res = _parse_manifest_record(
        ...     '{"resource_type": "data_sources", "organism": "human"}',
        ...     "manifest.jsonl",
        ...     1,
        ...     cfg,
        ... )
        >>> res.url
        'https://example.org/recount3/human/homes_index'
        >>> _parse_manifest_record(
        ...     "[]", "manifest.jsonl", 2, cfg
        ... )  # doctest: +ELLIPSIS
        Traceback (most recent call last):
            ...
        ValueError: manifest.jsonl:2: invalid resource: expected a JSON ...
    """
    try:
        obj = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"{source}:{line + exc.lineno - 1}: invalid JSON at column "
            f"{exc.colno}: {exc.msg}. Supply one JSON object per record "
            "(recount3 search --format=jsonl)."
        ) from exc
    except (RecursionError, ValueError) as exc:
        raise ValueError(f"{source}:{line}: invalid JSON: {exc}") from exc
    location = f"{source}:{line}: invalid resource"
    if not isinstance(obj, dict):
        raise ValueError(
            f"{location}: expected a JSON object with a resource_type field"
        )
    for field, value in obj.items():
        if (
            field not in {"url", "arcname"}
            and value is not None
            and not isinstance(value, str)
        ):
            raise ValueError(
                f"{location}: field {field!r} must be a string or null"
            )
    try:
        return _resource_from_dict(obj, cfg)
    except (KeyError, ValueError, TypeError) as exc:
        reason = exc.args[0] if isinstance(exc, KeyError) else exc
        raise ValueError(f"{location}: {reason}") from exc


def _manifest_name(path: str) -> str:
    """Display the input stream consistently in record and bundle errors.

    Args:
        path: Value of ``--from``.

    Returns:
        ``"<stdin>"`` for ``"-"``, otherwise ``path``.

    Examples:
        >>> _manifest_name("-")
        '<stdin>'
        >>> _manifest_name("manifest.jsonl")
        'manifest.jsonl'
    """
    return "<stdin>" if path == "-" else path


def _manifest_lines(stream: Iterable[str | bytes]) -> Iterator[str | bytes]:
    r"""Preserve physical line numbers for LF, CRLF, and legacy CR files.

    Args:
        stream: Lines of a manifest. Bytes are split again, because a binary
            stream ends its lines only at LF. Text passes through unchanged.

    Yields:
        One physical line at a time, without its line ending if it is bytes.

    Examples:
        >>> list(_manifest_lines([b"first\rsecond\r"]))
        [b'first', b'second']
    """
    for raw in stream:
        if isinstance(raw, bytes):
            yield from raw.splitlines()
        else:
            yield raw


def _manifest_entries(
    path_or_dash: str, cfg: r3_config.Config
) -> Iterator[tuple[str, r3_resource.R3Resource]]:
    """Yield locations and resources, counting blank lines in JSONL input.

    Args:
        path_or_dash: Manifest path, or ``"-"`` for standard input.
        cfg: Mirror and cache settings for the resources.

    Yields:
        ``(location, resource)`` pairs in file order, where ``location`` is
        ``"<name>:<line>"``. Blank lines produce nothing.

    Raises:
        ValueError: If the manifest cannot be read, is not UTF-8, or has an
            invalid record.

    Examples:
        ::

            for location, res in _manifest_entries("manifest.jsonl", cfg):
                print(location, res.url)  # manifest.jsonl:1 https://...
    """
    stdin = path_or_dash == "-"
    source = _manifest_name(path_or_dash)
    try:
        with (
            contextlib.nullcontext(getattr(sys.stdin, "buffer", sys.stdin))
            if stdin
            else pathlib.Path(path_or_dash).open("rb")
        ) as stream:
            for line, raw in enumerate(_manifest_lines(stream), 1):
                try:
                    record = (
                        raw.decode("utf-8") if isinstance(raw, bytes) else raw
                    )
                except UnicodeDecodeError as exc:
                    raise ValueError(
                        f"{source}:{line}: invalid UTF-8 at byte "
                        f"{exc.start + 1}. Save the manifest as UTF-8 JSONL."
                    ) from exc
                if record.strip():
                    yield f"{source}:{line}", _parse_manifest_record(
                        record.rstrip("\r\n"), source, line, cfg
                    )
    except OSError as exc:
        raise ValueError(f"Cannot read manifest {source}: {exc}") from exc


def _iter_manifest(
    path_or_dash: str, cfg: r3_config.Config
) -> Iterator[r3_resource.R3Resource]:
    """Yield the validated resources for bundle assembly.

    Args:
        path_or_dash: Manifest path, or ``"-"`` for standard input.
        cfg: Mirror and cache settings for the resources.

    Yields:
        One resource per record, in file order.

    Raises:
        ValueError: If the manifest cannot be read or has an invalid record.

    Examples:
        ::

            resources = list(_iter_manifest("manifest.jsonl", cfg))
    """
    for _, res in _manifest_entries(path_or_dash, cfg):
        yield res


def _cmd_ids(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the ``ids`` subcommand.

    Writes two lists, sample identifiers and then project identifiers, to the
    specified files or stdout.

    Args:
      args: Parsed CLI arguments for the ``ids`` subcommand.
      cfg: Mirror and cache settings for metadata downloads.

    Returns:
      Process exit code: always 0, because failures raise.

    Raises:
      ValueError: If an output file cannot be written, or the configuration
        disables caching.
      recount3.errors.DownloadError: If a sample index cannot be retrieved.
      recount3.errors.LoadError: If a sample index cannot be parsed.

    Examples:
        ::

            args = _build_parser().parse_args(
                ["ids", "--organism=human", "--samples-out=samples.txt"]
            )
            _cmd_ids(args, _build_config_from_env_and_flags(args))  # 0
    """
    sample_ids, project_ids = search.create_sample_project_lists(
        organism=args.organism, config=cfg
    )

    def _emit(items: list[str], path: str | None, label: str) -> None:
        """Write one list to a file or standard output.

        Args:
            items: Identifiers to write, one per line.
            path: Output file, or None or an empty string for standard output.
            label: Name of the list for the log message.

        Raises:
            ValueError: If the file cannot be written.
        """
        if path:
            output_path = pathlib.Path(path)
            with _text_output(output_path) as stream:
                stream.write("\n".join(items))
            logging.info("Wrote %s list to: %s", label, output_path)
        else:
            for item in items:
                sys.stdout.write(item + "\n")

    _emit(sample_ids, args.samples_out, "samples")
    _emit(project_ids, args.projects_out, "projects")
    return 0


def _cmd_search(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Execute the 'search' subcommand.

    Dispatches to one of the supported modes and writes a manifest to
    stdout, to the file given by ``--output``, or to a timestamped file in the
    ``--outdir`` directory.

    See ``recount3 search --help`` for modes and filters.

    Args:
      args: Parsed command-line arguments for the 'search' subcommand.
      cfg: Mirror and cache settings for the search and its results.

    Returns:
      Process exit code: always 0, because failures raise.

    Raises:
      ValueError: If required filters are missing or invalid for a mode, or the
        manifest file cannot be written.
      recount3.errors.DownloadError: If a mode that reads an index or a
        membership table cannot retrieve it.
      recount3.errors.LoadError: If that table cannot be parsed.

    Examples:
        ::

            args = _build_parser().parse_args(
                [
                    "search",
                    "project",
                    "organism=human",
                    "data_source=sra",
                    "project=SRP009615",
                    "--output=manifest.jsonl",
                ]
            )
            _cmd_search(args, _build_config_from_env_and_flags(args))  # 0
    """
    filters = _parse_filters(args.filters)
    mode = args.mode
    _reject_unknown_filters(mode, filters)

    def _require(*keys: str) -> None:
        """Check that the selected mode's required filters were given.

        Args:
            *keys: Filter names that need a nonempty value.

        Raises:
            ValueError: If any is absent or empty. The message lists all of
                them.
        """
        missing = [key for key in keys if not filters.get(key)]
        if missing:
            missing_str = ", ".join(missing)
            raise ValueError(
                f"Missing required filters for mode={mode!r}: {missing_str}"
            )

    found: list[r3_resource.R3Resource]
    match mode:
        case "annotations":
            _require("organism", "genomic_unit", "annotation_extension")
            found = search.search_annotations(
                organism=filters["organism"],
                config=cfg,
                genomic_unit=filters["genomic_unit"],
                annotation_extension=filters["annotation_extension"],
            )

        case "gene-exon":
            _require("organism", "data_source", "genomic_unit", "project")
            found = search.search_count_files_gene_or_exon(
                organism=filters["organism"],
                config=cfg,
                data_source=filters["data_source"],
                genomic_unit=filters["genomic_unit"],
                project=filters["project"],
                annotation_extension=filters.get("annotation_extension"),
            )

        case "junctions":
            _require("organism", "data_source", "project")
            found = search.search_count_files_junctions(
                organism=filters["organism"],
                config=cfg,
                data_source=filters["data_source"],
                project=filters["project"],
                junction_type=filters.get(
                    "junction_type", search._DEFAULT_JUNCTION_TYPE
                ),
                junction_extension=filters.get(
                    "junction_extension", search._DEFAULT_JUNCTION_EXTENSION
                ),
            )

        case "metadata":
            _require("organism", "data_source", "table_name", "project")
            found = search.search_metadata_files(
                organism=filters["organism"],
                config=cfg,
                data_source=filters["data_source"],
                table_name=filters["table_name"],
                project=filters["project"],
            )

        case "bigwig":
            _require("organism", "data_source", "project", "sample")
            found = search.search_bigwig_files(
                organism=filters["organism"],
                config=cfg,
                data_source=filters["data_source"],
                project=filters["project"],
                sample=filters["sample"],
            )

        case "project" | "collection":
            if mode == "project":
                _require("organism", "data_source", "project")
            else:
                _require("organism", "collection")

            def _csv_or_default(
                value: str | None, default: tuple[str, ...]
            ) -> tuple[str, ...]:
                """Split a comma-separated filter value.

                Args:
                    value: Filter value, or None if the filter was not given.
                    default: Values to use when the filter is absent or empty.

                Returns:
                    The nonempty parts without surrounding whitespace.
                """
                if not value:
                    return default
                return tuple(
                    part.strip() for part in value.split(",") if part.strip()
                )

            units = _csv_or_default(
                filters.get("genomic_unit"), search._DEFAULT_GENOMIC_UNITS
            )
            # 'annotation' is a human-readable name or alias ("default",
            # "all", "gencode_v26", or a raw code like "G026").
            # 'annotation_extension' is the raw file-extension code
            # (e.g. "G026").  When both are provided the explicit
            # extension wins, mirroring the library's two-tier API
            # (see search._resolve_annotation_exts).
            annotations = filters.get("annotation", search._DEFAULT_ANNOTATIONS)
            annotation_extensions = _csv_or_default(
                filters.get("annotation_extension"), ()
            )
            junction_extensions = _csv_or_default(
                filters.get("junction_extension"),
                (
                    search._DEFAULT_PROJECT_JUNCTIONS
                    if mode == "project"
                    else search._DEFAULT_COLLECTION_JUNCTIONS
                ),
            )
            junction_type = filters.get(
                "junction_type", search._DEFAULT_JUNCTION_TYPE
            )
            include_metadata = _boolean_filter(
                filters,
                "include_metadata",
                default=search._DEFAULT_INCLUDE_METADATA,
            )
            include_bigwig = _boolean_filter(
                filters,
                "include_bigwig",
                default=search._DEFAULT_INCLUDE_BIGWIG,
            )

            options = {
                "organism": filters["organism"],
                "genomic_units": units,
                "annotations": annotation_extensions or annotations,
                "junction_type": junction_type,
                "junction_extension": junction_extensions,
                "include_metadata": include_metadata,
                "include_bigwig": include_bigwig,
            }
            if mode == "project":
                found = search.search_project_all(
                    data_source=filters["data_source"],
                    config=cfg,
                    project=filters["project"],
                    **options,
                )
            else:
                found = search.search_collection(
                    collection=filters["collection"],
                    project=filters.get("project"),
                    config=cfg,
                    **options,
                )

        case "collections":
            _require("organism")
            found = search.search_collections(
                organism=filters["organism"], config=cfg
            )

        case "sources":
            _require("organism")
            found = search.search_data_sources(
                organism=filters["organism"], config=cfg
            )

        case "source-meta":
            _require("organism", "data_source")
            found = search.search_data_source_metadata(
                organism=filters["organism"],
                config=cfg,
                data_source=filters["data_source"],
            )

        case _:
            raise ValueError(f"Unknown search mode: {mode!r}")

    output_path: pathlib.Path | None
    if args.output:
        output_path = pathlib.Path(args.output)
    elif args.outdir:
        extension = "jsonl" if args.format == "jsonl" else "tsv"
        # Default manifest filenames use the caller's local wall-clock time.
        now = datetime.datetime.now()  # noqa: DTZ005
        filename = f"{args.mode}-{now:%Y%m%d-%H%M%S}.{extension}"
        output_path = pathlib.Path(args.outdir) / filename
    else:
        output_path = None

    if args.format == "jsonl":
        _write_jsonl(found, output_path)
    else:
        _write_tsv(
            found,
            output_path,
            include_collection=mode in {"collections", "collection"},
        )

    if output_path is None:
        logging.info("Emitted %d resources to stdout.", len(found))
    else:
        logging.info("Emitted %d resources to: %s", len(found), output_path)
    return 0


def _download_one(
    res: r3_resource.R3Resource,
    cfg: r3_config.Config,
    dest: pathlib.Path,
    cache_mode: r3_types.CacheMode,
    overwrite: bool,
) -> dict[str, Any]:
    """Download one resource and return a JSON-serializable event.

    Args:
      res: The resource to download.
      cfg: The resolved :class:`Config`.
      dest: Destination directory or .zip file path.
      cache_mode: Cache behavior to use.
      overwrite: Whether to overwrite an existing file in directory mode.

    Returns:
      A dict with ``url``, ``dest`` and status ``ok`` or ``skipped``. ``dest``
      is None for ZIP archives and for unpublished collection metadata.

    Raises:
      IsADirectoryError: If something other than a regular file occupies the
        destination path.
      recount3.errors.DownloadError: If the transfer fails or the archive is not
        a valid ZIP file.
      recount3.errors.CacheError: If the shared cache registry fails.
      ValueError: If the cache mode or destination is not supported.
      OSError: If the cache or destination cannot be accessed. Exceptions reach
        the coordinator with their worker traceback intact.

    Examples:
        ::

            event = _download_one(
                res, cfg, pathlib.Path("out"), "enable", overwrite=False
            )
            event["status"]  # "ok", or "skipped" if the file was there
    """
    is_zip = dest.suffix.lower() == ".zip"
    dest_file = dest / pathlib.Path(res.description.url_path()).name
    skip = not is_zip and not overwrite and dest_file.exists()
    if skip and not dest_file.is_file():
        raise IsADirectoryError(f"Expected a regular file at {dest_file}")
    try:
        if is_zip:
            written = res._download_zip(
                dest, cfg, cache_mode, cfg.chunk_size, overwrite
            )
            return {
                "url": res.url,
                "status": "ok" if written else "skipped",
                "dest": None,
            }
        if skip:
            if cache_mode != "disable" and not cfg.cache_disabled:
                res.download(path=None, cache_mode=cache_mode)
            return {"url": res.url, "status": "skipped", "dest": str(dest_file)}

        output_path = res.download(
            path=dest,
            cache_mode=cache_mode,
            overwrite=overwrite,
            chunk_size=cfg.chunk_size,
        )
    except Exception as exc:
        if res._is_unpublished_collection_metadata(exc):
            logging.warning("Skipping unpublished metadata: %s", res.url)
            return {"url": res.url, "status": "skipped", "dest": None}
        raise
    return {"url": res.url, "status": "ok", "dest": output_path}


def _report_failure(
    context: str, exc: BaseException, args: argparse.Namespace | None
) -> None:
    """Report the operation, retaining backend causes and optional traceback.

    Args:
        context: What failed, such as ``"search project"``.
        exc: The exception to report. The cause of a recount3 error is appended
            to its message.
        args: Parsed CLI arguments, or None if parsing did not finish. With
            ``--verbose``, the log entry includes the traceback.

    Examples:
        ::

            try:
                bundle = _bundle_from_manifest("manifest.jsonl", cfg)
            except ValueError as exc:
                _report_failure("bundle se", exc, args)
    """
    reason = str(exc) or type(exc).__name__
    if isinstance(exc, errors.Recount3Error) and exc.__cause__ is not None:
        reason = f"{reason}: {exc.__cause__}"
    logging.error(
        "%s: %s",
        context,
        reason,
        exc_info=exc if getattr(args, "verbose", False) else None,
    )


def _silence_closed_stdout(exc: OSError) -> bool:
    """Redirect a disconnected pipe so shutdown can flush pending bytes.

    Args:
        exc: Failure from writing to or flushing standard output.

    Returns:
        True if the reader closed the pipe, in which case standard output now
        goes to the null device. False for any other failure, which the caller
        should raise.

    Raises:
        OSError: If standard output has no file descriptor to redirect.

    Examples:
        ::

            try:
                sys.stdout.flush()
            except OSError as exc:
                if not _silence_closed_stdout(exc):
                    raise
    """
    if not isinstance(exc, BrokenPipeError) and not (
        sys.platform == "win32"
        and exc.errno == errno.EINVAL
        and stat.S_ISFIFO(os.fstat(sys.stdout.fileno()).st_mode)
    ):
        return False
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, sys.stdout.fileno())
    finally:
        os.close(devnull)
    return True


def _run_downloads(
    entries: list[tuple[str, r3_resource.R3Resource]],
    cfg: r3_config.Config,
    args: argparse.Namespace,
    *,
    jobs: int,
    cache_mode: r3_types.CacheMode,
    overwrite: bool,
) -> int:
    """Stream completed events and progress, including partial failures.

    One JSON event per resource goes to standard output as each download ends;
    progress and a summary go to the log. A failed download does not stop the
    others. If the reader closes standard output, downloads continue without
    events.

    Args:
        entries: ``(location, resource)`` pairs, where ``location`` names the
            manifest line for error messages.
        cfg: Mirror and cache settings.
        args: Parsed CLI arguments that supply ``dest`` and ``verbose``.
        jobs: Number of worker threads, at least one.
        cache_mode: Cache behavior to use.
        overwrite: Whether to replace existing files in directory mode.

    Returns:
        Process exit code: 0 if nothing failed or there was nothing to download,
        3 if some downloads failed, and 2 if all of them failed or the
        destination cannot be prepared.

    Raises:
        OSError: If standard output fails for a reason other than a closed pipe.

    Examples:
        ::

            entries = list(_manifest_entries("manifest.jsonl", cfg))
            code = _run_downloads(
                entries,
                cfg,
                args,
                jobs=4,
                cache_mode="enable",
                overwrite=False,
            )
    """
    dest = pathlib.Path(args.dest)
    total = len(entries)
    if not total:
        logging.warning("No resources to download.")
        return 0

    try:
        directory = dest.parent if dest.suffix.lower() == ".zip" else dest
        directory.mkdir(parents=True, exist_ok=True)
        if dest.suffix.lower() == ".zip" and dest.is_dir():
            raise IsADirectoryError(
                f"{dest} is a directory. Choose a ZIP file path."
            )
    except OSError as exc:
        _report_failure(f"Cannot prepare --dest {dest}", exc, args)
        return 2

    logging.info("Downloading %d resource(s) to %s", total, dest)
    failures = skipped = 0
    events_open = True
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {
            pool.submit(_download_one, res, cfg, dest, cache_mode, overwrite): (
                location,
                res,
            )
            for location, res in entries
        }
        try:
            for completed, future in enumerate(
                concurrent.futures.as_completed(futures), 1
            ):
                location, res = futures.pop(future)
                try:
                    event = future.result()
                except Exception as exc:
                    failures += 1
                    _report_failure(
                        f"[{completed}/{total}] failed {res.url} ({location})",
                        exc,
                        args,
                    )
                    event = {
                        "url": res.url,
                        "status": "error",
                        "dest": None,
                        "error": repr(exc),
                    }
                else:
                    status = event["status"]
                    skipped += status == "skipped"
                    logging.info(
                        "[%d/%d] %s %s", completed, total, status, res.url
                    )
                if events_open:
                    try:
                        line = json.dumps(event, ensure_ascii=False)
                        sys.stdout.write(line + "\n")
                        sys.stdout.flush()
                    except OSError as exc:
                        if not _silence_closed_stdout(exc):
                            raise
                        events_open = False
        finally:
            for future in futures:
                future.cancel()

    level = logging.INFO if not failures else logging.WARNING
    logging.log(
        level,
        "%d downloaded, %d skipped, %d failed. Destination: %s",
        total - skipped - failures,
        skipped,
        failures,
        dest,
    )
    if failures == total:
        return 2
    return 3 if failures else 0


def _cmd_download(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Validate the entire input before attempting any downloads.

    Args:
        args: Parsed CLI arguments for the ``download`` subcommand.
        cfg: Mirror and cache settings.

    Returns:
        Process exit code from :func:`_run_downloads`.

    Raises:
        ValueError: If the manifest or the inline record is invalid.
        OSError: If standard output fails for a reason other than a closed pipe.

    Examples:
        ::

            args = _build_parser().parse_args(
                ["download", "--from=manifest.jsonl", "--dest=out", "--jobs=4"]
            )
            _cmd_download(args, _build_config_from_env_and_flags(args))
    """
    if args.inline is not None:
        entries = [
            (
                "--inline",
                _parse_manifest_record(args.inline, "--inline", 1, cfg),
            )
        ]
    else:
        entries = list(_manifest_entries(args.manifest, cfg))

    return _run_downloads(
        entries,
        cfg,
        args,
        jobs=args.jobs,
        cache_mode=args.cache,
        overwrite=args.overwrite,
    )


def _bundle_from_manifest(
    path: str, cfg: r3_config.Config
) -> r3_bundle.R3ResourceBundle:
    """Read the entire manifest before loading any bundle resources.

    Args:
        path: Manifest path, or ``"-"`` for standard input.
        cfg: Mirror and cache settings for the resources.

    Returns:
        A bundle of the listed resources. It has no project identity.

    Raises:
        ValueError: If the manifest cannot be read, is empty, or has an invalid
            record.

    Examples:
        ::

            bundle = _bundle_from_manifest("manifest.jsonl", cfg)
            len(bundle.resources)
    """
    resources = list(_iter_manifest(path, cfg))
    if not resources:
        raise ValueError(
            f"{_manifest_name(path)}: empty manifest. "
            "Supply a JSONL manifest from recount3 search."
        )
    bundle = r3_bundle.R3ResourceBundle()
    bundle.extend(resources)
    return bundle


def _cmd_bundle_stack_counts(
    args: argparse.Namespace, cfg: r3_config.Config
) -> int:
    """Assemble compatible count matrices and write the resulting table.

    Args:
        args: Parsed CLI arguments for the ``bundle stack-counts`` subcommand.
        cfg: Mirror and cache settings.

    Returns:
        Process exit code: 0 on success, and 2 if the Parquet engine is missing,
        the counts cannot be stacked, or the table cannot be written.

    Raises:
        ValueError: If the manifest is empty or invalid.

    Examples:
        ::

            args = _build_parser().parse_args(
                [
                    "bundle",
                    "stack-counts",
                    "--from=gene_counts.jsonl",
                    "--out=counts.tsv.gz",
                ]
            )
            _cmd_bundle_stack_counts(
                args, _build_config_from_env_and_flags(args)
            )
    """
    output_path = pathlib.Path(args.out)
    to_parquet = output_path.suffix.lower() == ".parquet"
    if to_parquet:
        try:
            engine = _export.ensure_parquet_engine()
        except ImportError as exc:
            _report_failure(f"Cannot write Parquet to {output_path}", exc, args)
            return 2
        logging.debug("Parquet engine resolved by pandas: %s", engine)

    bundle = _bundle_from_manifest(args.manifest, cfg)
    try:
        counts = bundle.stack_count_matrices(
            join_policy=args.join,
            axis=int(args.axis),
            verify_integrity=bool(args.verify_integrity),
            autoload=True,
            compat=args.compat,
        )
    except Exception as exc:
        _report_failure(
            f"Cannot stack counts from {_manifest_name(args.manifest)}",
            exc,
            args,
        )
        return 2

    try:
        _write_stacked_counts(counts, output_path, densify=args.densify)
    except Exception as exc:
        _report_failure(
            f"Cannot write stacked counts to {output_path}", exc, args
        )
        return 2

    logging.info("Wrote stacked table to: %s", output_path)
    return 0


def _write_stacked_counts(
    counts: Any, output_path: pathlib.Path, *, densify: bool
) -> None:
    """Write a count table in the format that its file name selects.

    Sparse columns are checked before the output file is created.

    Args:
        counts: Count table, a :class:`pandas.DataFrame`.
        output_path: File to write. ``.parquet`` selects Parquet and ``.csv``
            commas; any other name gives tab-separated text. Missing parent
            directories are created.
        densify: Whether to convert sparse columns to dense ones for Parquet.
            Text formats do not need it.

    Raises:
        ValueError: If sparse columns would go to Parquet and ``densify`` is
            False.
        ImportError: If no Parquet engine is installed.
        OSError: If the file cannot be written.

    Examples:
        ::

            import pandas as pd

            counts = pd.DataFrame({"SRR1": [5]}, index=["G1"])
            _write_stacked_counts(
                counts, pathlib.Path("out/counts.csv"), densify=False
            )
    """
    to_parquet = output_path.suffix.lower() == ".parquet"
    if to_parquet:
        sparse_columns = _export.sparse_column_names(counts)
        if sparse_columns:
            if not densify:
                raise ValueError(
                    f"{len(sparse_columns)} of {counts.shape[1]} columns use a "
                    f"pandas sparse dtype ({', '.join(sparse_columns[:3])}). "
                    "Parquet requires dense columns. Re-run with --densify "
                    "if the full matrix fits in memory, or write a text table."
                )
            logging.warning(
                "Densifying %d sparse column(s) for Parquet output; "
                "memory use scales with the full %d x %d matrix.",
                len(sparse_columns),
                counts.shape[0],
                counts.shape[1],
            )
            counts = _export.densify_sparse_columns(counts)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if to_parquet:
        counts.to_parquet(output_path)
    else:
        sep = "," if output_path.suffix.lower() == ".csv" else "\t"
        counts.to_csv(output_path, sep=sep)


def _write_experiment(
    experiment: Any, output_path: pathlib.Path, args: argparse.Namespace
) -> None:
    """Write either kind of experiment using the same format checks.

    Args:
        experiment: SummarizedExperiment or RangedSummarizedExperiment.
        output_path: File to write. ``.h5ad`` selects AnnData; any other name
            gives a pickle. Missing parent directories are created.
        args: Parsed CLI arguments that supply ``sanitize_columns``.

    Raises:
        ValueError: If names contain ``/`` and ``--sanitize-columns`` was not
            given, or sanitized names would collide. Applies to ``.h5ad`` only.
        ImportError: If a package needed for ``.h5ad`` output is missing.
        OSError: If the file cannot be written.

    Examples:
        ::

            args = argparse.Namespace(sanitize_columns=True)
            _write_experiment(rse, pathlib.Path("rse.h5ad"), args)
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.suffix.lower() != ".h5ad":
        with output_path.open("wb") as handle:
            pickle.dump(experiment, handle, protocol=pickle.HIGHEST_PROTOCOL)
        return

    adata = _export.experiment_to_anndata(experiment)
    cast = _export.normalize_anndata_for_hdf5(adata)
    if cast:
        logging.info(
            "Cast %d all-missing column(s) to NaN for HDF5: %s",
            len(cast),
            ", ".join(cast),
        )
    unsafe = _export.hdf5_unsafe_column_names(adata)
    unsafe += _export.hdf5_unsafe_uns_keys(adata)
    if unsafe:
        if not args.sanitize_columns:
            raise ValueError(
                f"{len(unsafe)} name(s) contain a forward slash (for example, "
                f"{', '.join(unsafe[:3])}). HDF5 uses '/' as a path separator. "
                "Re-run with --sanitize-columns to replace each '/' with '_', "
                "or write a .pkl to keep the original names."
            )
        renames = _export.sanitize_anndata_column_names(adata)
        renames += _export.sanitize_anndata_uns_keys(adata)
        logging.warning(
            "Renamed %d name(s) for HDF5: %s",
            len(renames),
            ", ".join(f"{before} -> {after}" for before, after in renames),
        )
    adata.write_h5ad(output_path)


def _bundle_experiment(
    args: argparse.Namespace, cfg: r3_config.Config, *, ranged: bool
) -> int:
    """Validate export dependencies before loading the manifest and assays.

    Args:
        args: Parsed CLI arguments for ``bundle se`` or ``bundle rse``.
        cfg: Mirror and cache settings.
        ranged: Whether to attach genomic ranges.

    Returns:
        Process exit code: 0 on success, and 2 if AnnData support is missing for
        ``.h5ad`` output or the experiment cannot be built or written.

    Raises:
        ValueError: If the manifest is empty or invalid.

    Examples:
        ::

            args = _build_parser().parse_args(
                [
                    "bundle",
                    "rse",
                    "--from=manifest.jsonl",
                    "--genomic-unit=gene",
                    "--out=rse.pkl",
                ]
            )
            cfg = _build_config_from_env_and_flags(args)
            _bundle_experiment(args, cfg, ranged=True)  # 0
    """
    output_path = pathlib.Path(args.out)
    if output_path.suffix.lower() == ".h5ad":
        try:
            _optional.ensure_anndata_support()
        except ImportError as exc:
            _report_failure(f"Cannot write .h5ad to {output_path}", exc, args)
            return 2

    bundle = _bundle_from_manifest(args.manifest, cfg)
    kind = "RSE" if ranged else "SE"
    options = {
        "genomic_unit": args.genomic_unit,
        "annotation_extension": args.annotation,
        "assay_name": args.assay_name,
        "join_policy": args.join,
        "autoload": True,
    }
    try:
        if ranged:
            experiment = bundle.to_ranged_summarized_experiment(
                **options, allow_fallback_to_se=bool(args.allow_fallback_to_se)
            )
        else:
            experiment = bundle.to_summarized_experiment(**options)
    except Exception as exc:
        _report_failure(
            f"Cannot build {kind} from {_manifest_name(args.manifest)}",
            exc,
            args,
        )
        return 2
    try:
        _write_experiment(experiment, output_path, args)
    except Exception as exc:
        _report_failure(f"Cannot write {kind} to {output_path}", exc, args)
        return 2
    logging.info("Wrote %s to: %s", kind, output_path)
    return 0


def _cmd_bundle_se(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the bundle se command.

    Args:
        args: Parsed CLI arguments for the ``bundle se`` subcommand.
        cfg: Mirror and cache settings.

    Returns:
        Process exit code from :func:`_bundle_experiment`.

    Raises:
        ValueError: If the manifest is empty or invalid.

    Examples:
        ::

            args = _build_parser().parse_args(
                [
                    "bundle",
                    "se",
                    "--from=manifest.jsonl",
                    "--genomic-unit=gene",
                    "--out=se.pkl",
                ]
            )
            _cmd_bundle_se(args, _build_config_from_env_and_flags(args))  # 0
    """
    return _bundle_experiment(args, cfg, ranged=False)


def _cmd_bundle_rse(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the bundle rse command.

    Args:
        args: Parsed CLI arguments for the ``bundle rse`` subcommand.
        cfg: Mirror and cache settings.

    Returns:
        Process exit code from :func:`_bundle_experiment`.

    Raises:
        ValueError: If the manifest is empty or invalid.

    Examples:
        ::

            args = _build_parser().parse_args(
                [
                    "bundle",
                    "rse",
                    "--from=manifest.jsonl",
                    "--genomic-unit=gene",
                    "--out=rse.pkl",
                ]
            )
            _cmd_bundle_rse(args, _build_config_from_env_and_flags(args))  # 0
    """
    return _bundle_experiment(args, cfg, ranged=True)


def _cmd_smoke_test(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the ``smoke-test`` subcommand (small connectivity test).

    This downloads up to ``--limit`` of the human SRA metadata files, printing
    JSONL progress events to stdout like the main download
    command. It refreshes the cache and replaces existing files. Intended for CI
    or quick validation.

    Args:
      args: Parsed CLI arguments for the ``smoke-test`` subcommand.
      cfg: :class:`Config` for networking and caching.

    Returns:
      Process exit code: that of :func:`_run_downloads`, or 2 if discovery finds
      no files.

    Raises:
      OSError: If standard output fails for a reason other than a closed pipe.

    Examples:
        ::

            args = _build_parser().parse_args(["smoke-test", "--dest=smoke"])
            _cmd_smoke_test(args, _build_config_from_env_and_flags(args))  # 0
    """
    resources = search.search_data_source_metadata(
        organism="human", data_source="sra", config=cfg
    )
    entries = [("smoke-test", res) for res in resources[: args.limit]]
    if not entries:
        logging.error(
            "Smoke test discovered no human SRA metadata to download."
        )
        return 2
    return _run_downloads(
        entries, cfg, args, jobs=1, cache_mode="update", overwrite=True
    )


def _dispatch(  # noqa: PLR0911 - Each command returns its handler's exit code.
    args: argparse.Namespace, cfg: r3_config.Config
) -> int:
    """Dispatch parsed arguments to the appropriate subcommand handler.

    Args:
      args: Parsed CLI arguments.
      cfg: Resolved :class:`Config`.

    Returns:
      Process exit code of the handler.

    Raises:
      ValueError: If the command is unknown (should not happen with argparse),
        or the handler rejects its input.
      recount3.errors.Recount3Error: If the ``ids`` or ``search`` handler cannot
        retrieve or parse what it needs.
      OSError: If standard output cannot be written.

    Examples:
        ::

            args = _build_parser().parse_args(["smoke-test"])
            code = _dispatch(args, _build_config_from_env_and_flags(args))
    """
    match args.command:
        case "ids":
            return _cmd_ids(args, cfg)
        case "search":
            return _cmd_search(args, cfg)
        case "download":
            return _cmd_download(args, cfg)
        case "bundle":
            match args.bundle_cmd:
                case "stack-counts":
                    return _cmd_bundle_stack_counts(args, cfg)
                case "se":
                    return _cmd_bundle_se(args, cfg)
                case "rse":
                    return _cmd_bundle_rse(args, cfg)
                case _:
                    raise ValueError(
                        f"Unknown bundle subcommand: {args.bundle_cmd!r}"
                    )
        case "smoke-test":
            return _cmd_smoke_test(args, cfg)
        case _:
            raise ValueError(f"Unknown command: {args.command!r}")


def main(argv: list[str] | None = None) -> None:
    """Program entry point for the recount3 CLI.

    This function is deliberately small and import-safe. It sets up logging,
    builds the configuration, dispatches to a subcommand handler, and finally
    calls :func:`sys.exit` with the handler's return code. Failures are logged
    rather than raised.

    Args:
      argv: Optional list of arguments. If not provided, :data:`sys.argv[1:]`
        is used. Accepting an explicit list makes this function easy to test.

    Raises:
      SystemExit: Always. The code is 0 on success, including ``--help``,
        ``--version`` and a closed output pipe; 2 for usage errors and failures;
        3 when only some downloads failed; and 130 after an interrupt.

    Examples:
        >>> import contextlib
        >>> import io
        >>> from recount3 import cli
        >>> with contextlib.redirect_stdout(io.StringIO()) as output:
        ...     try:
        ...         cli.main(["--version"])
        ...     except SystemExit as exc:
        ...         print("exit code", exc.code)
        >>> output.getvalue().splitlines()[-1]
        'exit code 0'

        Search from Python as the shell would::

            cli.main(
                [
                    "search",
                    "project",
                    "organism=human",
                    "data_source=sra",
                    "project=SRP009615",
                    "--output=manifest.jsonl",
                ]
            )
    """
    args = None
    command = "recount3"
    code = 0
    try:
        try:
            args = _build_parser().parse_args(argv)
        except SystemExit:
            sys.stdout.flush()
            raise
        _init_logging(args)
        command = args.command
        if command == "bundle":
            command += f" {args.bundle_cmd}"
        elif command == "search":
            command += f" {args.mode}"
        cfg = _build_config_from_env_and_flags(args)
        code = _dispatch(args, cfg)
        sys.stdout.flush()
    except KeyboardInterrupt:
        logging.error("Interrupted.", exc_info=getattr(args, "verbose", False))
        code = 130
    except BrokenPipeError as exc:
        _silence_closed_stdout(exc)
    except Exception as exc:
        _report_failure(command, exc, args)
        code = 2

    sys.exit(code)


if __name__ == "__main__":
    main()
