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
from typing import Any, TextIO

from recount3 import _export
from recount3 import _optional
from recount3 import bundle as r3_bundle
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource
from recount3 import search
from recount3 import types as r3_types
from recount3 import version


def _positive_int(value: str) -> int:
    """Parse a CLI size or count that must be at least one."""
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be a positive integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def _build_parser() -> argparse.ArgumentParser:
    """Return the top-level argument parser for the recount3 CLI.

    The parser is split into subparsers for each top-level job. Global flags
    that map to the run-time :class:`Config` are defined here and then read by
    each subcommand through :func:`_build_config_from_env_and_flags`.

    Returns:
      A configured :class:`argparse.ArgumentParser` instance.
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
            "Default: http://duffel.rail.bio/recount3/."
        ),
    )
    parser.add_argument(
        "--cache-backend",
        choices=("filesystem", "pybiocfilecache"),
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
            "HTTP request timeout in seconds. "
            "Env: RECOUNT3_HTTP_TIMEOUT. Default: 60."
        ),
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=None,
        metavar="N",
        help=(
            "Maximum retry attempts for transient HTTP "
            "errors (5xx, timeouts). "
            "Env: RECOUNT3_MAX_RETRIES. Default: 3."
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
            "Streaming read/write chunk size for downloads "
            "and file copies. "
            "Env: RECOUNT3_CHUNK_SIZE. Default: 1048576 (1 MiB)."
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

    p_ids = subparsers.add_parser(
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
    p_ids.add_argument(
        "--organism",
        default="",
        help=(
            'Restrict to "human" or "mouse". '
            "Omit or leave empty to list IDs for both."
        ),
    )
    p_ids.add_argument(
        "--samples-out",
        default=None,
        metavar="FILE",
        help=(
            "Write the sample ID list to FILE "
            "(one ID per line). Prints to stdout if omitted."
        ),
    )
    p_ids.add_argument(
        "--projects-out",
        default=None,
        metavar="FILE",
        help=(
            "Write the project ID list to FILE "
            "(one ID per line). Prints to stdout if omitted."
        ),
    )

    p_search = subparsers.add_parser(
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
            "               (optional:"
            " annotation_extension; default G026)\n"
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
            "  annotation_extension: G026 | G029 | F006 | "
            "R109 | ERCC | SIRV\n"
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
    p_search.add_argument(
        "mode",
        choices=(
            "annotations",
            "gene-exon",
            "junctions",
            "metadata",
            "bigwig",
            "project",
            "sources",
            "source-meta",
            "collections",
            "collection",
        ),
        metavar="MODE",
        help=(
            "Resource family to search. Choices: "
            "annotations, gene-exon, junctions, metadata, "
            "bigwig, project, sources, source-meta, collections, collection."
        ),
    )
    p_search.add_argument(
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
    p_search.add_argument(
        "--format",
        choices=("jsonl", "tsv"),
        default="jsonl",
        help=(
            "Output format. 'jsonl' emits one JSON object "
            "per resource (ideal for piping into download). "
            "'tsv' emits a tab-separated table."
        ),
    )
    out_dest = p_search.add_mutually_exclusive_group()
    out_dest.add_argument(
        "--output",
        default=None,
        metavar="FILE",
        help=(
            "Write the manifest to FILE instead of stdout. "
            "Mutually exclusive with --outdir."
        ),
    )
    out_dest.add_argument(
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

    p_dl = subparsers.add_parser(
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
    src = p_dl.add_mutually_exclusive_group(required=True)
    src.add_argument(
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
    src.add_argument(
        "--inline",
        default=None,
        metavar="JSON",
        help=(
            "A single resource as an inline JSON object "
            "on the command line. Useful for downloading "
            "one resource without creating a manifest file."
        ),
    )
    p_dl.add_argument(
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
    p_dl.add_argument(
        "--overwrite",
        action="store_true",
        help=(
            "Overwrite files that already exist at the "
            "destination. Without this flag, existing files "
            "are skipped (status='skipped')."
        ),
    )
    p_dl.add_argument(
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
    p_dl.add_argument(
        "--cache",
        choices=("enable", "disable", "update"),
        default="enable",
        help=(
            "Cache behavior. 'enable': use local cache, "
            "download only if missing. 'disable': stream "
            "directly to dest, bypass cache entirely. "
            "'update': re-download into cache first, then "
            "copy to dest."
        ),
    )

    p_bundle = subparsers.add_parser(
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
    sp_bundle = p_bundle.add_subparsers(
        dest="bundle_cmd",
        metavar="<bundle-cmd>",
        required=True,
    )

    p_stack = sp_bundle.add_parser(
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
    p_stack.add_argument(
        "--from",
        dest="manifest",
        required=True,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest (or '-' for stdin) "
            "containing count-file resources."
        ),
    )
    p_stack.add_argument(
        "--compat",
        choices=("family", "feature"),
        default="family",
        help=(
            "Compatibility mode for stacking. 'family': "
            "require all resources to be the same type "
            "(gene, exon, or junction). 'feature': allow "
            "mixing types that share the same feature index."
        ),
    )
    p_stack.add_argument(
        "--join",
        choices=("inner", "outer"),
        default="inner",
        help=(
            "How to handle mismatched row/column indices "
            "across matrices. 'inner': keep only shared "
            "features/samples. 'outer': keep all, fill "
            "missing values with NaN."
        ),
    )
    p_stack.add_argument(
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
    p_stack.add_argument(
        "--verify-integrity",
        action="store_true",
        help=(
            "Raise an error if the resulting index "
            "contains duplicates. Useful for catching "
            "accidentally overlapping manifests."
        ),
    )
    p_stack.add_argument(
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
    p_stack.add_argument(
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

    p_se = sp_bundle.add_parser(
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
    p_se.add_argument(
        "--from",
        dest="manifest",
        required=True,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest (or '-' for stdin) "
            "produced by 'recount3 search'."
        ),
    )
    p_se.add_argument(
        "--genomic-unit",
        choices=("gene", "exon", "junction"),
        required=True,
        help=(
            "Which feature type to assemble. Only "
            "resources matching this unit are included."
        ),
    )
    p_se.add_argument(
        "--annotation",
        default=None,
        metavar="KEY",
        help=(
            "Annotation extension to select for gene/exon "
            "counts (e.g., 'G026', 'G029', 'R109'). "
            "If omitted, uses the first available."
        ),
    )
    p_se.add_argument(
        "--assay-name",
        default="raw_counts",
        help=(
            "Name for the assay slot in the SE. Change "
            "this if you plan to merge multiple assays."
        ),
    )
    p_se.add_argument(
        "--join",
        choices=("inner", "outer"),
        default="inner",
        help=(
            "Join policy when stacking matrices across "
            "projects. 'inner': only shared features. "
            "'outer': union of all features (NaN fill)."
        ),
    )
    p_se.add_argument(
        "--sanitize-columns",
        action="store_true",
        help=(
            "Replace '/' with '_' in obs/var column "
            "names before writing .h5ad. HDF5 reads a "
            "forward slash as a path separator, and "
            "recount3 STAR QC fields are named after "
            "splice motifs (for example, "
            "'recount_qc__star.number_of_splices:_gt/ag'), "
            "so .h5ad output fails without this flag. "
            "It renames the columns your analysis indexes "
            "by. Ignored for .pkl output, which keeps the "
            "names verbatim."
        ),
    )
    p_se.add_argument(
        "--out",
        required=True,
        metavar="FILE",
        help=(
            "Output file path. Use .pkl for a Python "
            "pickle or .h5ad for an AnnData HDF5 file "
            "(requires the 'recount3[anndata]' extra)."
        ),
    )

    p_rse = sp_bundle.add_parser(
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
    p_rse.add_argument(
        "--from",
        dest="manifest",
        required=True,
        metavar="FILE",
        help=(
            "Path to a JSONL manifest (or '-' for stdin) "
            "produced by 'recount3 search'."
        ),
    )
    p_rse.add_argument(
        "--genomic-unit",
        choices=("gene", "exon", "junction"),
        required=True,
        help=(
            "Which feature type to assemble. Only "
            "resources matching this unit are included."
        ),
    )
    p_rse.add_argument(
        "--annotation",
        default=None,
        metavar="KEY",
        help=(
            "Annotation extension to select for gene/exon "
            "counts (e.g., 'G026', 'G029', 'R109'). "
            "If omitted, uses the first available."
        ),
    )
    p_rse.add_argument(
        "--assay-name",
        default="raw_counts",
        help=(
            "Name for the assay slot in the RSE. Change "
            "this if you plan to merge multiple assays."
        ),
    )
    p_rse.add_argument(
        "--join",
        choices=("inner", "outer"),
        default="inner",
        help=(
            "Join policy when stacking matrices across "
            "projects. 'inner': only shared features. "
            "'outer': union of all features (NaN fill)."
        ),
    )
    p_rse.add_argument(
        "--allow-fallback-to-se",
        action="store_true",
        help=(
            "If genomic ranges cannot be derived for the "
            "selected annotation, fall back to emitting a "
            "plain SummarizedExperiment instead of raising "
            "an error."
        ),
    )
    p_rse.add_argument(
        "--sanitize-columns",
        action="store_true",
        help=(
            "Replace '/' with '_' in obs/var column "
            "names before writing .h5ad. HDF5 reads a "
            "forward slash as a path separator, and "
            "recount3 STAR QC fields are named after "
            "splice motifs (for example, "
            "'recount_qc__star.number_of_splices:_gt/ag'), "
            "so .h5ad output fails without this flag. "
            "It renames the columns your analysis indexes "
            "by. Ignored for .pkl output, which keeps the "
            "names verbatim."
        ),
    )
    p_rse.add_argument(
        "--out",
        required=True,
        metavar="FILE",
        help=(
            "Output file path. Use .pkl for a Python "
            "pickle or .h5ad for an AnnData HDF5 file "
            "(requires the 'recount3[anndata]' extra)."
        ),
    )

    p_smoke = subparsers.add_parser(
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
    p_smoke.add_argument(
        "--dest",
        default="./recount3-smoke",
        metavar="DIR",
        help=(
            "Destination directory for smoke-test "
            "downloads (default: ./recount3-smoke)."
        ),
    )
    p_smoke.add_argument(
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
      ConfigurationError: If a provided path is invalid or incompatible.
    """
    base = r3_config.default_config(
        cache_backend=getattr(args, "cache_backend", None)
    )

    base_url = (args.base_url or base.base_url).rstrip("/") + "/"
    cache_dir = (
        pathlib.Path(args.cache_dir) if args.cache_dir else base.cache_dir
    )
    timeout = args.timeout if args.timeout is not None else base.timeout
    retries = args.retries if args.retries is not None else base.max_retries
    insecure_ssl = bool(args.insecure_ssl) or base.insecure_ssl
    user_agent = args.user_agent or base.user_agent
    chunk_size = (
        args.chunk_size if args.chunk_size is not None else base.chunk_size
    )

    for setting, value, minimum in (
        ("--timeout / RECOUNT3_HTTP_TIMEOUT", timeout, 1),
        ("--chunk-size / RECOUNT3_CHUNK_SIZE", chunk_size, 1),
        ("--retries / RECOUNT3_MAX_RETRIES", retries, 0),
    ):
        if value < minimum:
            raise errors.ConfigurationError(
                f"{setting} must be at least {minimum} (got {value})"
            )

    try:
        cache_dir = cache_dir.expanduser().resolve()
    except Exception as exc:
        raise errors.ConfigurationError(
            f"Invalid cache directory: {cache_dir!s}"
        ) from exc

    return r3_config.Config(
        base_url=base_url,
        timeout=int(timeout),
        insecure_ssl=bool(insecure_ssl),
        max_retries=int(retries),
        user_agent=str(user_agent),
        cache_dir=cache_dir,
        cache_backend=base.cache_backend,
        cache_disabled=os.environ.get("RECOUNT3_CACHE_DISABLE", "0") == "1",
        chunk_size=int(chunk_size),
    )


def _init_logging(args: argparse.Namespace) -> None:
    """Configure logging verbosity per user preference.

    Args:
      args: Parsed CLI arguments with ``--quiet`` or ``--verbose`` flags.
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
      tokens: Iterable of strings, each of the form ``k=v``.

    Returns:
      A mapping of lower-cased keys to their values (unmodified).

    Raises:
      ValueError: If a token is not of the form ``k=v``.
    """
    result: dict[str, str] = {}
    for t in tokens:
        if "=" not in t:
            raise ValueError(
                f"Expected 'key=value' filter, got: {t!r} "
                f"(ensure no spaces around '=' or after commas)"
            )
        k, v = t.split("=", 1)
        k = k.strip().lower()
        v = v.strip()
        if not k:
            raise ValueError(f"Empty filter key in token: {t!r}")
        result[k] = v
    return result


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


def _reject_unknown_filters(mode: str, filters: Mapping[str, str]) -> None:
    """Raise if a filter key is one the given search mode never reads.

    ``key=value`` selectors are free-form, so a misspelling or a Python
    keyword name used at the shell would otherwise be dropped without a word
    and the command would emit its defaults instead. For ``search project``
    that means a full ten-resource manifest in place of the narrowed one the
    user asked for, which is wrong rather than merely unhelpful.

    Args:
      mode: The ``search`` subcommand mode, for example ``"project"``.
      filters: Parsed ``key=value`` selectors.

    Raises:
      ValueError: If any key is not read by ``mode``. The message names each
        offending key, the CLI spelling when the key is a known Python-API
        alias, and the keys the mode does accept.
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
) -> resource.R3Resource:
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
      KeyError: If ``resource_type`` is missing.
      ValueError: If the resource fields are invalid for that type.
    """
    return resource.R3Resource.from_mapping(mapping, config=cfg)


@contextlib.contextmanager
def _text_output(
    path: pathlib.Path | None, *, newline: str | None = None
) -> Iterator[TextIO]:
    """Open a UTF-8 output and identify its path on write or close failures."""
    if path is None:
        yield sys.stdout
        return
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline=newline) as stream:
            yield stream
    except OSError as exc:
        raise ValueError(f"Cannot write {path}: {exc}") from exc


def _write_jsonl(
    resources: Iterable[resource.R3Resource], output_path: pathlib.Path | None
) -> None:
    """Write one JSON object per line describing each resource.

    Each record includes the description fields and the derived ``url`` and
    ``arcname``. The ``collection`` field is included for collection resources.

    Args:
      resources: Iterable of resources to serialize.
      output_path: Optional file path; when ``None``, writes to stdout.
    """
    with _text_output(output_path) as sink:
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
            sink.write(json.dumps(body, ensure_ascii=False) + "\n")


def _write_tsv(
    resources: Iterable[resource.R3Resource],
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

    with _text_output(output_path, newline="") as sink:
        sink.write("\t".join(order) + "\n")
        for res in resources:
            desc = res.description
            row = (
                dataclasses.asdict(desc)
                if dataclasses.is_dataclass(desc)
                else {}
            )
            row["url"] = res.url
            row["arcname"] = res.arcname  # type: ignore[attr-defined]
            sink.write(
                "\t".join(str(row.get(k, "") or "") for k in order) + "\n"
            )


def _parse_manifest_record(
    raw: str, source: str, line: int, cfg: r3_config.Config
) -> resource.R3Resource:
    """Decode and validate one record while its source position is known."""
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
    """Display the input stream consistently in record and bundle errors."""
    return "<stdin>" if path == "-" else path


def _manifest_lines(stream: Iterable[str | bytes]) -> Iterator[str | bytes]:
    """Preserve physical line numbers for LF, CRLF, and legacy CR files."""
    for raw in stream:
        if isinstance(raw, bytes):
            yield from raw.splitlines()
        else:
            yield raw


def _manifest_entries(
    path_or_dash: str, cfg: r3_config.Config
) -> Iterator[tuple[str, resource.R3Resource]]:
    """Yield locations and resources, counting blank lines in JSONL input."""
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
) -> Iterator[resource.R3Resource]:
    """Yield the validated resources for bundle assembly."""
    for _, res in _manifest_entries(path_or_dash, cfg):
        yield res


def _cmd_ids(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the ``ids`` subcommand.

    Writes two lists (samples and projects) to the specified files or stdout.

    Args:
      args: Parsed CLI arguments for the ``ids`` subcommand.
      cfg: Unused. Present for handler uniformity.

    Returns:
      Process exit code (0 for success).
    """
    del cfg  # Unused in this handler.

    samples, projects = search.create_sample_project_lists(
        organism=args.organism
    )

    def _emit(items: list[str], path: str | None, label: str) -> None:
        if path:
            p = pathlib.Path(path)
            with _text_output(p) as fh:
                fh.write("\n".join(items))
            logging.info("Wrote %s list to: %s", label, p)
        else:
            for item in items:
                sys.stdout.write(item + "\n")

    _emit(samples, args.samples_out, "samples")
    _emit(projects, args.projects_out, "projects")
    return 0


def _cmd_search(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Execute the 'search' subcommand.

    Dispatches to one of the supported modes and writes a manifest to
    stdout or to a file when --output is provided.

    Supported modes:
      annotations   : List supported annotation file extensions.
      gene-exon     : Gene/exon count files for a filter set.
      junctions     : Junction artifacts (MM/RR/ID) for a filter set.
      metadata      : Project-level metadata tables.
      bigwig        : Per-sample coverage files.
      project       : Validate a project and enumerate all related files.
      sources       : List available data sources for an organism.
      source-meta   : Data-source-level metadata tables.
      collections   : Collection membership tables on the configured mirror.
      collection    : Files for a collection or one study in it.

    Project mode filters:
      Required: organism, data_source, project
      Optional:
        genomic_unit=gene,exon
        annotation=default|all|gencode_v26,gencode_v29
          Human-readable name or convenience alias that is
          resolved to extension codes internally.  Accepts
          'default' (organism primary), 'all' (every
          available), a comma list of annotation names
          (e.g. gencode_v26), or raw codes (e.g. G026).
        annotation_extension=G026,G029
          Raw annotation file-extension codes.  When set,
          overrides 'annotation' completely.
        junction_type=ALL
        junction_extension=MM,RR,ID
        include_metadata=true|false
        include_bigwig=true|false

    Notes:
      * The values for comma-separated filters (for example, genomic_unit
        and junction_extension) are parsed as CSV.
      * Boolean filters accept 1/0, true/false, t/f, yes/no, y/n, on/off.
      * The emitted manifest can be consumed by 'recount3 download'.

    Args:
      args: Parsed command-line arguments for the 'search' subcommand.
      cfg: Global configuration (I/O settings, concurrency, cache).

    Returns:
      Zero on success; non-zero on error.

    Raises:
      ValueError: If required filters are missing or invalid for a mode.
    """
    filters = _parse_filters(args.filters)
    mode = args.mode
    _reject_unknown_filters(mode, filters)

    def _require(*keys: str) -> None:
        missing = [k for k in keys if not filters.get(k)]
        if missing:
            missing_str = ", ".join(missing)
            raise ValueError(
                f"Missing required filters for mode={mode!r}: {missing_str}"
            )

    found: list[resource.R3Resource]
    match mode:
        case "annotations":
            _require("organism", "genomic_unit", "annotation_extension")
            found = search.search_annotations(
                organism=filters["organism"],
                genomic_unit=filters["genomic_unit"],
                annotation_extension=filters["annotation_extension"],
            )

        case "gene-exon":
            _require("organism", "data_source", "genomic_unit", "project")
            ann_ext = filters.get("annotation_extension", ("G026",))
            found = search.search_count_files_gene_or_exon(
                organism=filters["organism"],
                data_source=filters["data_source"],
                genomic_unit=filters["genomic_unit"],
                project=filters["project"],
                annotation_extension=ann_ext,
            )

        case "junctions":
            _require("organism", "data_source", "project")
            found = search.search_count_files_junctions(
                organism=filters["organism"],
                data_source=filters["data_source"],
                project=filters["project"],
                junction_type=filters.get("junction_type", "ALL"),
                junction_extension=filters.get("junction_extension", "MM"),
            )

        case "metadata":
            _require("organism", "data_source", "table_name", "project")
            found = search.search_metadata_files(
                organism=filters["organism"],
                data_source=filters["data_source"],
                table_name=filters["table_name"],
                project=filters["project"],
            )

        case "bigwig":
            _require("organism", "data_source", "project", "sample")
            found = search.search_bigwig_files(
                organism=filters["organism"],
                data_source=filters["data_source"],
                project=filters["project"],
                sample=filters["sample"],
            )

        case "project" | "collection":
            if mode == "project":
                _require("organism", "data_source", "project")
            else:
                _require("organism", "collection")

            def _as_bool(key: str, *, default: bool) -> bool:
                s = filters.get(key)
                if s is None:
                    return default
                if s.lower() in ("1", "true", "t", "yes", "y", "on"):
                    return True
                if s.lower() in ("0", "false", "f", "no", "n", "off"):
                    return False
                raise ValueError(f"Invalid {key}={s!r}. Use true or false.")

            def _csv_or_default(
                s: str | None, default: tuple[str, ...]
            ) -> tuple[str, ...]:
                if not s:
                    return default
                return tuple(p.strip() for p in s.split(",") if p.strip())

            gu = _csv_or_default(filters.get("genomic_unit"), ("gene", "exon"))
            # 'annotation' is a human-readable name or alias ("default",
            # "all", "gencode_v26", or a raw code like "G026").
            # 'annotation_extension' is the raw file-extension code
            # (e.g. "G026").  When both are provided the explicit
            # extension wins, mirroring the library's two-tier API
            # (see search._resolve_annotation_exts).
            annotations = filters.get("annotation", "default")
            ann_ext = _csv_or_default(filters.get("annotation_extension"), ())
            jext = _csv_or_default(
                filters.get("junction_extension"),
                ("MM",) if mode == "project" else (),
            )
            jtype = filters.get("junction_type", "ALL")
            inc_meta = _as_bool("include_metadata", default=True)
            inc_bw = _as_bool("include_bigwig", default=False)

            options = {
                "organism": filters["organism"],
                "genomic_units": gu,
                "annotations": ann_ext or annotations,
                "junction_type": jtype,
                "junction_extension": jext,
                "include_metadata": inc_meta,
                "include_bigwig": inc_bw,
            }
            if mode == "project":
                found = search.search_project_all(
                    data_source=filters["data_source"],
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
            found = search.search_data_sources(organism=filters["organism"])

        case "source-meta":
            _require("organism", "data_source")
            found = search.search_data_source_metadata(
                organism=filters["organism"],
                data_source=filters["data_source"],
            )

        case _:
            raise ValueError(f"Unknown search mode: {mode!r}")

    configured = [
        (
            res
            if res.config is cfg
            else dataclasses.replace(res, url=None, config=cfg)
        )
        for res in found
    ]

    out_path: pathlib.Path | None
    if args.output:
        out_path = pathlib.Path(args.output)
    elif args.outdir:
        ext = "jsonl" if args.format == "jsonl" else "tsv"
        # Default manifest filenames use the caller's local wall-clock time.
        ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")  # noqa: DTZ005
        fname = f"{args.mode}-{ts}.{ext}"
        out_path = pathlib.Path(args.outdir) / fname
    else:
        out_path = None

    if args.format == "jsonl":
        _write_jsonl(configured, out_path)
    else:
        _write_tsv(
            configured,
            out_path,
            include_collection=mode in {"collections", "collection"},
        )

    if out_path is None:
        logging.info("Emitted %d resources to stdout.", len(configured))
    else:
        logging.info("Emitted %d resources to: %s", len(configured), out_path)
    return 0


def _download_one(
    res: resource.R3Resource,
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
      A dict with ``url``, ``dest`` and status ``ok`` or ``skipped``. Transfer
      exceptions reach the coordinator with their worker traceback intact.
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

        out_path = res.download(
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
    return {"url": res.url, "status": "ok", "dest": out_path}


def _report_failure(
    context: str, exc: BaseException, args: argparse.Namespace | None
) -> None:
    """Report the operation, retaining backend causes and optional traceback."""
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
    """Redirect a disconnected pipe so shutdown can flush pending bytes."""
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
    entries: list[tuple[str, resource.R3Resource]],
    cfg: r3_config.Config,
    args: argparse.Namespace,
    *,
    jobs: int,
    cache_mode: r3_types.CacheMode,
    overwrite: bool,
) -> int:
    """Stream completed events and progress, including partial failures."""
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
    """Validate the entire input before attempting any downloads."""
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
    """Read the entire manifest before loading any bundle resources."""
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
    """Assemble compatible count matrices and write the resulting table."""
    out = pathlib.Path(args.out)
    to_parquet = out.suffix.lower() == ".parquet"
    if to_parquet:
        try:
            engine = _export.ensure_parquet_engine()
        except ImportError as exc:
            _report_failure(f"Cannot write Parquet to {out}", exc, args)
            return 2
        logging.debug("Parquet engine resolved by pandas: %s", engine)

    bundle = _bundle_from_manifest(args.manifest, cfg)
    try:
        df = bundle.stack_count_matrices(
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
        _write_stacked_counts(df, out, densify=args.densify)
    except Exception as exc:
        _report_failure(f"Cannot write stacked counts to {out}", exc, args)
        return 2

    logging.info("Wrote stacked table to: %s", out)
    return 0


def _write_stacked_counts(df: Any, out: pathlib.Path, *, densify: bool) -> None:
    """Check sparse columns before creating the output file."""
    to_parquet = out.suffix.lower() == ".parquet"
    if to_parquet:
        sparse_columns = _export.sparse_column_names(df)
        if sparse_columns:
            if not densify:
                raise ValueError(
                    f"{len(sparse_columns)} of {df.shape[1]} columns use a "
                    f"pandas sparse dtype ({', '.join(sparse_columns[:3])}). "
                    "Parquet requires dense columns. Re-run with --densify "
                    "if the full matrix fits in memory, or write a text table."
                )
            logging.warning(
                "Densifying %d sparse column(s) for Parquet output; "
                "memory use scales with the full %d x %d matrix.",
                len(sparse_columns),
                df.shape[0],
                df.shape[1],
            )
            df = _export.densify_sparse_columns(df)

    out.parent.mkdir(parents=True, exist_ok=True)
    if to_parquet:
        df.to_parquet(out)
    else:
        sep = "," if out.suffix.lower() == ".csv" else "\t"
        df.to_csv(out, sep=sep)


def _write_experiment(
    experiment: Any, out: pathlib.Path, args: argparse.Namespace
) -> None:
    """Write either kind of experiment using the same format checks."""
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.suffix.lower() != ".h5ad":
        with out.open("wb") as fh:
            pickle.dump(experiment, fh, protocol=pickle.HIGHEST_PROTOCOL)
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
    adata.write_h5ad(out)


def _bundle_experiment(
    args: argparse.Namespace, cfg: r3_config.Config, *, ranged: bool
) -> int:
    """Validate export dependencies before loading the manifest and assays."""
    out = pathlib.Path(args.out)
    if out.suffix.lower() == ".h5ad":
        try:
            _optional.ensure_anndata_support()
        except ImportError as exc:
            _report_failure(f"Cannot write .h5ad to {out}", exc, args)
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
        _write_experiment(experiment, out, args)
    except Exception as exc:
        _report_failure(f"Cannot write {kind} to {out}", exc, args)
        return 2
    logging.info("Wrote %s to: %s", kind, out)
    return 0


def _cmd_bundle_se(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the bundle se command."""
    return _bundle_experiment(args, cfg, ranged=False)


def _cmd_bundle_rse(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the bundle rse command."""
    return _bundle_experiment(args, cfg, ranged=True)


def _cmd_smoke_test(args: argparse.Namespace, cfg: r3_config.Config) -> int:
    """Implement the ``smoke-test`` subcommand (small connectivity test).

    This downloads a handful of sources metadata files for 'human' (which are
    tiny), printing JSONL progress events to stdout like the main download
    command. Intended for CI or quick validation.

    Args:
      args: Parsed CLI arguments for the ``smoke-test`` subcommand.
      cfg: :class:`Config` for networking and caching.

    Returns:
      Process exit code.
    """
    resources = search.search_data_source_metadata(
        organism="human", data_source="sra"
    )
    entries = [
        ("smoke-test", dataclasses.replace(res, url=None, config=cfg))
        for res in resources[: args.limit]
    ]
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
      Process exit code.

    Raises:
      ValueError: If the command is unknown (should not happen with argparse).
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
    calls :func:`sys.exit` with the handler's return code.

    Args:
      argv: Optional list of arguments. If not provided, :data:`sys.argv[1:]`
        is used. Accepting an explicit list makes this function easy to test.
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
