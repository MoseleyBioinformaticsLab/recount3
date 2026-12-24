Changelog
=========

1.5.0 (2026-12-24)
------------------

Breaking changes
~~~~~~~~~~~~~~~~

- Newly assembled experiments use ``table.column`` for sample metadata,
  matching R's recount3. Update direct column and ``metadata_columns``
  lookups, for example from ``sra__sample_attributes`` to
  ``sra.sample_attributes`` and from ``custom__group`` to ``custom.group``.
  Existing files keep their names. Compute functions and
  ``expand_sra_attributes()`` accept both spellings.

Added
~~~~~

- Added ``RangesRetrievalError`` and ``RangesParseError`` for annotation
  and junction coordinate files. Existing ``RangesError`` and ``ValueError``
  handlers remain compatible.
- Added ``DiscoveryError`` for ``available_samples()`` when no usable metadata
  table loads. Its ``failures`` attribute retains each URL and exception.
  Existing ``RuntimeError`` handlers remain compatible.
- ``default_config()`` accepts keyword overrides for all configuration
  fields. Searches, project discovery, and ``create_rse()`` accept an optional
  ``config`` argument. These additions are source-compatible.
- Added ``recount3.compute.compute_fpkm`` and ``compute_fpkm_uq`` for dense
  and sparse gene and exon coverage assays.
- Added ``recount3.compute.compute_cpm`` for CPM and log2 CPM on dense and
  sparse gene, exon, and junction assays. This addition is source-compatible.

Changed
~~~~~~~

- ``create_rse()`` and ``create_ranged_summarized_experiment()`` check BiocPy
  before project discovery. Bundle builders validate the join policy and
  count selection, then check the required classes before loading counts.
  With ``allow_fallback_to_se=True``, they check plain experiment support
  first and defer range-specific classes until a ranged object is needed.
  Public signatures are unchanged. Missing dependencies can now raise
  ``ImportError`` before a download starts.
- Shared cache registry failures now raise ``CacheError``. Update handlers
  for SQLite exceptions to catch ``CacheError`` and inspect ``__cause__``.
  Existing ``RuntimeError`` handlers and ``ValueError`` handlers for duplicate
  URLs remain compatible. Filesystem errors still propagate separately.
- CLI manifest errors identify the source, physical line, and invalid JSON
  column or resource field. Download and smoke-test progress goes to stderr,
  with exception tracebacks available under ``--verbose``. Existing ZIP
  members can be skipped offline in the default cache mode. Closing the
  JSONL event pipe allows transfers to finish and preserves the batch exit
  code. Stdout formats and the Python API remain source-compatible.
- Scripts should now treat exit code 2 as a fatal CLI failure, including
  malformed ``download --inline`` JSON (previously 1). Each smoke test
  fetches fresh data and refreshes its destination on success. Failed
  downloads now return 2 for total failure or 3 for partial failure.
  Invalid project and collection boolean selectors and nonpositive worker
  counts or smoke-test limits now report usage errors.
- The shared-cache extra now requires pybiocfilecache 0.8.1 or later in the
  0.8 series. Its registry API supports immediate lookups without updating
  access times, and opening a 0.7.x registry directly with pybiocfilecache
  migrates its resource table to use SQLite's ``AUTOINCREMENT``.
- The ``biocpy`` extra now requires BiocFrame 0.8.2, GenomicRanges 0.8.5,
  and SummarizedExperiment 0.8.2 or newer. BiocFrame keeps sample IDs in
  the pandas index and preserves a metadata column named ``rownames``.
  Read the index if you previously used the generated ``rownames`` column.
  GenomicRanges keeps coordinates aligned with their metadata in pandas,
  and AnnData export preserves sample IDs when the experiment has no
  sample metadata columns.
- AnnData exports of ranged experiments now include the genomic ranges as the
  ``seqnames``, ``starts``, ``ends``, and ``strand`` columns of ``var``.
  SummarizedExperiment adds them and warns that it merged the ranges with the
  row data. It also converts the provenance in ``uns`` to dicts and lists,
  which ``recount3.se.to_anndata()`` previously did itself. The provenance is
  unchanged.
- The ``biocpy`` extra keeps IRanges below 0.8 on Python 3.10. Newer IRanges
  releases have no wheels for Python 3.10, so installing one requires a C++
  compiler.
- The ``biocpy`` extra now installs on Windows with Python 3.11 or newer, and
  the ``anndata`` extra with Python 3.11 through 3.14, because IRanges 0.8
  has Windows wheels. CI tests both extras there.
- The ``anndata`` extra now requires DelayedArray 0.5.2 or newer for
  NumPy 2 array conversion.
- ``import recount3`` now loads each public name and submodule when it is
  first used, so the import itself takes about 25 ms instead of 700 ms on
  Python 3.14. NumPy, pandas, and SciPy load with the first name that needs
  them. ``__all__``, ``dir()``, star imports, type checking, and access to
  public submodules such as ``recount3.errors`` are unchanged. Private
  submodules need an explicit import, for example
  ``from recount3 import _cache``.
- ``recount3 --version``, ``--help``, and usage errors no longer import
  NumPy, pandas, and SciPy. They take about 90 ms instead of 700 ms on
  Python 3.14. Commands, options, and output are unchanged.

Fixed
~~~~~

- Optional dependency errors distinguish a missing package from a missing
  class or a failure during import. The CLI now names missing dependencies
  of installed packages and retains error details for native extensions.
  Each message gives installation guidance once. Existing
  ``ImportError`` handlers still work and the original exception remains
  available through ``__cause__``.
- Parquet errors now suggest ``pip install fastparquet`` when pandas is
  explicitly configured to use that engine. Automatic selection and
  ``pyarrow`` still point to ``recount3[parquet]``. Engine selection and
  existing calls are unchanged.
- ``allow_fallback_to_se=True`` now applies only to failures deriving
  optional genomic ranges. Metadata joins and experiment constructors
  propagate their original errors. Best-effort loading skips download,
  parsing and filesystem failures. Configuration, registry and unexpected
  errors propagate. Call signatures remain source-compatible.
- ``stack_count_matrices()`` now stops if any requested count matrix fails
  to load. Previously it could silently return partial results. The CLI
  ``bundle stack-counts`` command exits with code 2 before writing output
  in this case. Python callers can still stack only the matrices already
  in memory with ``autoload=False``.
- Experiment builders preserve ``DownloadError`` and ``LoadError`` when
  loading counts. Failed transfers to uncached ZIP archives now raise
  ``DownloadError``, and malformed tables raise ``LoadError`` with the
  parser error as the cause. Call signatures are source-compatible.
  Update handlers that relied on a bare ``ValueError`` or backend errors.
- Ranged builds now preserve ``MissingRangesError`` and
  ``RangesCoverageError``. Truncated annotations respect
  ``allow_fallback_to_se``. Existing ``RangesError`` and ``ValueError``
  handlers remain compatible.
- Ranged builds now keep GTF attributes that contain ``#``. Previously, the
  character started a comment anywhere in a line, so the rest of that
  feature's attributes were lost. Only lines that start with ``#`` are
  skipped now. Existing calls are source-compatible.
- Invalid numeric environment settings and unknown cache backends now
  raise ``ConfigurationError``, also a ``ValueError``. Cache lookup failures
  such as permission errors propagate without triggering a download or
  reporting a missing file.
- ``R3Resource.download()`` and ``R3ResourceBundle.download()`` now preserve
  existing files in a destination directory when caching is disabled.
  Pass ``overwrite=True`` to replace them. Existing calls remain
  source-compatible.
- ``R3ResourceBundle.discover()`` now applies annotation iterators to every
  project, and ``R3ResourceBundle.filter()`` applies iterable filters to every
  resource. Previously, the first lookup could exhaust the iterator and
  silently omit later matches. Both fixes are source-compatible.
- ``ids`` and project searches with BigWig files now use the selected mirror
  and cache for metadata lookups. CLI flags take precedence even when the
  corresponding environment variable is malformed.
- Project and collection searches now translate annotation names such as
  ``gencode_v26`` into file codes such as ``G026``. Custom mirror codes
  remain supported.
- ``insecure_ssl=True``, ``--insecure-ssl``, and ``RECOUNT3_INSECURE_SSL=1``
  now skip certificate verification as documented. Previously, downloads from
  an HTTPS mirror with a self-signed certificate still failed. Verification
  stays on by default, and existing calls are source-compatible.
- Python now rejects nonpositive timeouts and chunk sizes and negative
  attempt limits before downloading. A zero chunk size could previously
  replace a valid cached file with an empty one. Valid calls are unchanged.
- Gene/exon searches in Python and the CLI now select the primary annotation
  for each organism when no extension is supplied. Mouse defaults to
  ``M023`` and human to ``G026``. Explicit extensions still take precedence.
- ``recount3.se.to_anndata()`` leaves ranged experiments unchanged. With
  SummarizedExperiment 0.8.2 or newer, it previously added the ``seqnames``,
  ``starts``, ``ends``, and ``strand`` columns to the experiment's own row
  data.

Documentation
~~~~~~~~~~~~~

- The contributing guide explains how to load, check, and test optional
  dependencies. The CLI guide covers the timing of experiment checks and
  how to resolve a missing Parquet engine.
- The API reference and tutorial now document the BigWig reader under its
  public name, ``recount3.BigWigFile``. Existing imports remain unchanged.
- The API reference now documents ``R3ResourceDescription`` and its subclasses
  under their public names, such as ``recount3.R3Annotations``, instead of the
  private ``recount3._descriptions`` module. Links to them from the tutorial
  now work. Existing imports remain unchanged.
- The tutorial has a linked table of contents for every section and
  subsection. The README and contributing guide generate their contents
  lists from headings so the links stay current as headings change. This
  documentation update is source-compatible.
- The README lists each install target's features, tested platforms, and
  direct dependencies in one table. The CLI quickstart shows how to stack
  counts with the core package and includes the annotations needed to
  build a ranged experiment. These updates are source-compatible.
- Every function, method, and class in the package, including private and
  nested ones, documents its arguments, return or yielded values, exceptions,
  and attributes where they apply. Most also have an example, and
  ``pytest --doctest-modules src`` runs those that work offline.
- Corrected docstrings that did not match the code. Among other fixes,
  ``R3ResourceBundle.load()`` now says that annotation files raise
  ``LoadError`` unless ``strict=False``, ``R3ResourceBundle.discover()`` that it
  checks for missing projects only with ``include_bigwig=True``,
  ``stack_count_matrices()`` that an outer join leaves missing values, and
  ``create_rse()`` that ``autoload=False`` raises ``ValueError``.

Internal
~~~~~~~~

- Standardized local names for genomic units, resource descriptions,
  resources, and bundles across the package and tests. CLI parser names
  identify their commands, and variables for search options spell out
  settings such as ``junction_type`` and ``include_metadata``. The CLI formats
  the local timestamp directly in the manifest filename. Public parameters,
  flags, manifest keys, and filename formats are unchanged.
- Distinguished paths from open file handles and CLI streams. ZIP code
  uses ``zip_path`` for the path and ``archive`` for the open file. ZIP
  replacement now names the source and target archives and opens each
  pair of member streams in one ``with`` statement.
- Standardized ``exc`` for caught exceptions and ``raised`` for pytest
  captures. Updated examples, test helpers, and ``CONTRIBUTING.rst`` to
  document the naming conventions.
- Standardized DataFrame names across the package, tests, docstrings, and
  tutorial. Generic tables use ``frame``. Names such as ``counts``, ``samples``,
  and ``projects`` describe specific tables. Discovery and the CLI use
  ``sample_ids`` and ``project_ids`` for identifier lists. Experiment builders
  use ``row_data`` and ``column_data`` for feature and sample metadata.
  ``CONTRIBUTING.rst`` documents when to keep ``_df`` to distinguish pandas
  and BiocFrame representations.
- Renamed ``_expand_sra_attributes_df()`` to ``_expand_sra_attributes_frame()``
  and updated private helper parameters, test doubles, and their callers.
  Count and range validation messages now identify the affected table.
  Public signatures and exception types are unchanged.
- Named local test doubles after the objects and operations they replace.
  Names such as ``bundle_cls`` and ``bundle`` distinguish classes from
  instances. Renamed the bundle helper to ``_mock_bundle()`` and kept
  fixture names unchanged.
- Documented the ``(module, handle)`` pair returned by ``_mock_pybigwig()``.
  The BigWig implementation and tests use ``handle`` for the native object
  and tests use ``reader`` or ``writer`` for the wrapper. Cache tests use
  ``cache`` for upstream ``BiocFileCache`` instances and ``registry`` for the
  internal registry. Added the naming conventions to ``CONTRIBUTING.rst``.
  Public APIs and behavior are unchanged.
- Standardized module imports across the package and tests. Resource
  references now use ``r3_resource`` alongside ``r3_bundle``, ``r3_config``, and
  ``r3_types``. SciPy sparse operations use ``sparse``, and tests qualify mock
  and shared helper calls with ``mock`` and ``_helpers``. Removed redundant
  imports and kept ``se`` distinct from local experiment instances.
  Public exports and resolved annotation types are unchanged.
- Documented the import conventions in ``CONTRIBUTING.rst``, extended
  Ruff's alias and module import checks, and taught Sphinx to resolve
  ``r3_resource`` in API links.
- Standardized read-length and scaling names in ``recount3.compute``, its
  formulas, and its tests. ``avg_mapped_len`` now consistently means average
  mapped read length and ``avg_read_len`` means average read length. The TPM
  documentation now identifies the mapped length used for read counts.
  Calculations, metadata keys, and public signatures are unchanged.
- ``_optional`` now maps import names to extras and shares ``install_command()``
  with ``_export``, keeping the BigWig conda alternative and the plain pip
  fallback in one place. One formatter handles import errors. Python's
  module cache replaces the extra ``functools.cache`` layer.
- The four typed BiocPy accessors share ``_import_class()``. The new
  ``ensure_biocpy_support()`` helper checks the classes needed for each
  experiment type. Removed the unused private ``get_anndata_module()`` wrapper.
  ``ensure_anndata_support()`` still checks ``anndata`` and ``delayedarray``.
  The public API remains source-compatible.
- Standardized local names for optional modules and classes across the
  package and tests. Constructors and type checks use ``bf_cls``, ``gr_cls``,
  ``se_cls``, and ``rse_cls`` to distinguish BiocPy classes from instances.
  ``CONTRIBUTING.rst`` documents the convention. Public names are unchanged.
- Added regression tests for import failures, missing classes, installation
  commands, module caching, validation order, and plain experiment fallback.
  The shared ``mock_biocpy_check`` fixture keeps discovery and input-error
  tests runnable without BiocPy. Cache tests simulate an absent backend
  through ``sys.modules`` without clearing a second import cache.
- Standardized the layout of source modules so contributors can find
  constants and shared state near the imports and fork handlers beside the
  locks they reset. ``CONTRIBUTING.rst`` documents the layout and explains
  the remaining Ruff exceptions. This refactor is source-compatible.
- Discovery, experiment assembly, and CLI help share annotation definitions.
  The CLI and Python API reuse configuration and scaling defaults, and the
  two experiment commands share their options. The CLI guide and tutorial
  link to common configuration and mirror references. CLI help now includes
  mouse annotation codes and explains the stacking compatibility modes.
  Existing Python calls and command lines remain source-compatible.
- Split the private ``recount3._utils`` module into ``_cache``,
  ``_filesystem``, ``_download``, ``_metadata``, ``_optional``, and
  ``_export``. Genomic-unit validation now lives in ``bundle``, count
  assay selection in ``compute``, and junction sidecar URL construction
  in ``resource``. The public API is source-compatible.
- Moved the utility tests alongside their corresponding test suites and
  added regression coverage for cache filenames, shared path locks, ZIP
  download retries, identifier precision, and AnnData metadata export.
- Shared offline mirror fixtures, test data paths, and experiment test
  doubles across the suite. Parameterized equivalent cases with readable
  names and retained 100% line and branch coverage. This refactor is
  source-compatible.
- Centralized read-length metadata column names and scaling defaults in
  ``recount3.compute``. Grouped assay loading with DataFrame construction
  and placed the shared TPM and FPKM helpers together. This refactor is
  source-compatible.
- The GitHub Actions release workflow publishes the distributions built for
  TestPyPI to PyPI using Trusted Publishing. Once the publisher is registered
  on PyPI, signed attestations let users verify which workflow published
  each release file. This change is source-compatible.
- ``_ensure_unique_columns()`` now gives NaN column names the same placeholder
  as ``None``. pandas 3 stores a missing name among text names as NaN, which
  became ``nan``. Metadata names are already text when they reach this helper,
  so assembled experiments are unchanged.
- Removed long comments inside functions, methods, and classes in the package
  and tests. Details that the code does not show moved to docstrings. Behavior
  is unchanged.
- Removed four Ruff exceptions for tests and two in ``CONTRIBUTING.rst`` that
  matched no code. The documentation no longer loads the unused
  ``sphinx.ext.todo`` extension or a missing template path. The published
  pages are unchanged.
- GitHub Actions workflows now run with read-only tokens. Only the job that
  deploys the documentation can write to the repository, and only the PyPI
  upload can request an identity token. The coverage job receives the Codecov
  token instead of every repository secret.
- The default cache mode and number of download threads are defined once in
  ``recount3.config``. The CLI, ``R3Resource``, and ``R3ResourceBundle`` share
  them. Defaults and signatures are unchanged.
- The CLI and Python API now share the code that decides whether to write or
  preserve a file in a directory or ZIP archive. ``recount3 download`` reports
  ``skipped`` when a parallel download has just written the same file, and both
  detect a directory in place of the destination file before transferring. This
  change is source-compatible.
- ``R3Resource`` now reads and caches junction coordinate (RR) tables for
  bundles. Building from cached files with ``autoload=False`` no longer marks
  the RR resource as loaded, so repeated builds read the file again. Results
  and public signatures are unchanged.
- Split the internals of ``recount3.bundle`` into private modules for
  resource selection, sample metadata, genomic ranges, count stacking, and
  experiment assembly. Moved private names are no longer available from
  ``recount3.bundle``. The public ``R3ResourceBundle`` API and its results
  are source-compatible.
- Documented the layers of the package in ``CONTRIBUTING.rst``. New tests
  fail when a module imports from a layer it should not depend on, when
  imports are circular, or when a module cannot be imported first.
- Moved the discovery, annotation, and experiment assembly defaults to the
  private ``recount3._defaults`` module, so the command-line parser can read
  them without loading pandas.
- The source distribution now contains the shared test helpers and the local
  mirror data, so ``python -m pytest`` runs from an unpacked archive. The
  wheel is unchanged.
- CI builds the documentation with warnings as errors and runs the docstring
  examples.
- CI tests the lowest supported version of every required and optional
  dependency on Python 3.10.
- The release workflow stops before any upload if the tag does not match the
  package version, ``CITATION.cff``, and a dated changelog section.
- CI and the release workflow build the wheel and source distribution once
  and run the tests against each installed file. A release uploads those
  files only if the tests pass.
- The release workflow checks that TestPyPI and PyPI serve exactly the files
  that were built and tested. Verification of a TestPyPI release now installs
  dependencies only from PyPI.
- Each release replaces the published documentation, so pages removed from
  the sources no longer stay online.

1.4.0 (2026-11-27)
------------------

Breaking changes
~~~~~~~~~~~~~~~~

- ``BigWigFile`` query methods no longer coerce coordinates or bin counts
  with ``int()``. Numeric strings and floats, including integral floats,
  that previously worked now raise ``TypeError``. Pass integers explicitly;
  NumPy integer scalars remain supported.
- BigWig query coordinates must be in ``0..2**32 - 1``, and ``n_bins`` must
  be in ``1..2**31 - 1``. In particular, ``stats()`` and ``values()`` no
  longer accept ``end=-1`` for the chromosome end, and ``stats()`` no longer
  accepts ``n_bins=0`` for one bin; these previously successful calls now
  raise ``ValueError``. Omit ``end`` in ``stats()`` or ``intervals()`` to use
  the chromosome length, and pass that length explicitly to ``values()``.
  Omit ``n_bins``, use ``None``, or pass ``1`` to request one bin. Other
  negative or out-of-range coordinates and bin counts are also rejected.
- ``BigWigFile`` rejects BigBed input with ``LoadError`` during opening
  and closes the rejected handle. Previously, metadata queries and raw
  BigBed-handle access could succeed. Use ``pyBigWig.open()`` directly for
  BigBed files.

Added
~~~~~

- Discover curated sample collections on mirrors that publish them. List
  collections with ``search_collections()`` and locate their files with
  ``search_collection()`` or ``R3ResourceBundle.discover_collection()``. Pass
  ``collection=`` to ``available_samples()``, ``available_projects()``, or
  ``project_homes()`` for collection-specific summaries. The CLI provides
  ``recount3 search collections`` and ``recount3 search collection``.
- Collection bundles and manifests point to the original study count files.
  Experiment assembly selects member samples and adds published custom
  metadata with a ``custom__`` prefix. Collection support is source-compatible
  with existing project calls and CLI manifests.

Changed
~~~~~~~

- ``compute_read_counts``, ``compute_scale_factors``, ``compute_tpm``,
  ``is_paired_end``, and ``transform_counts`` move to ``recount3.compute``.
  Calls through ``recount3.se`` emit ``DeprecationWarning`` and remain
  supported until their planned removal in v2.0.0.
- ``compute_tpm`` cancels the read-length and kilobase factors when scaling
  each sample to one million. Sparse results use a fill value of 0 and
  store nonzero values and NaN entries explicitly.
- ``compute_tpm`` raises ``ValueError`` with a message giving both counts
  when the number of feature lengths does not match the number of features.
  Previously pandas raised a ``ValueError`` about coercing to a Series.
- ``compute_tpm`` and ``compute_read_counts`` read the read-length column
  directly from BiocPy sample metadata. ``compute_scale_factors``,
  ``is_paired_end``, and ``transform_counts`` read the columns they need
  directly when the column data uses plain lists or one-dimensional
  unstructured arrays. Nested frames, ``Factor`` columns, and structured
  arrays still use pandas conversion for these three functions.

Performance
~~~~~~~~~~~

- The optional ``pybiocfilecache`` backend reuses SQLite connections,
  overlaps checksums with transfers, and batches registry updates while
  coordinating SQLite access with R BiocFileCache. In a local ext4 benchmark
  with eight workers, 128 simulated downloads with 20 ms of latency went
  from 3.43 s to 698 ms, and 12 warm 32 MiB files went from 820 ms to 152 ms.
- Selecting resources for 800 projects with six resources each uses
  one-pass grouping. Time went from 3.48 s to 6.64 ms (a 520-fold speedup).
  Peak RAM went from 0.2 MiB to 0.5 MiB (0.3 MiB higher).
- Building an outer index of text feature IDs was benchmarked for 40
  projects with 25,000 IDs each and 512,500 distinct IDs overall. Time went
  from 3.44 s to 162 ms (a 21-fold speedup). Peak RAM went from 152 MiB to
  66 MiB (56% lower).
- Building an outer index of text feature IDs was benchmarked for 160
  projects sharing all but one of 60,000 IDs. Time went from 1.06 s to
  42.4 ms (a 25-fold speedup). Peak RAM went from 667 MiB to 10 MiB
  (98% lower).
- An outer join of sparse junction counts from 16 projects with 50,000
  junctions and 20 samples each at 1% density produced 425,000 joined
  junctions. Time went from 6.24 s to 524 ms (a 12-fold speedup). Peak RAM
  went from 126 MiB to 116 MiB (8% lower).
- An inner join of sparse junction counts from 16 projects with 50,000
  junctions and 20 samples each at 1% density produced 25,000 joined
  junctions. Time went from 662 ms to 677 ms (roughly unchanged). Peak RAM
  went from 72.3 MiB to 77.7 MiB (7% higher).
- BigWig URL generation was benchmarked for 100 projects and 4,000 samples
  with 200 metadata columns. Time went from 1.46 s to 58.8 ms (a 25-fold
  speedup). Peak RAM went from 42.6 MiB to 11.3 MiB (73% lower).
- Sample metadata alignment was benchmarked for one 200-column table and
  4,000 count samples. Time went from 362 ms to 34.0 ms (an 11-fold
  speedup). Peak RAM went from 45.7 MiB to 21.3 MiB (53% lower).
- The AUC method of ``compute_scale_factors`` was benchmarked for 4,000
  BiocPy samples with 200 metadata columns. Time went from 64.6 ms to
  6.18 ms (a 10-fold speedup). Peak RAM went from 14.6 MiB to 2.5 MiB
  (83% lower).
- Paired-end inference with ``is_paired_end`` was benchmarked for 4,000
  BiocPy samples with 200 metadata columns. Time went from 55.7 ms to
  6.67 ms (an 8.4-fold speedup). Peak RAM went from 14.6 MiB to 2.5 MiB
  (83% lower).
- The AUC method of ``transform_counts`` was benchmarked for 1,000 features
  and 4,000 BiocPy samples with 200 metadata columns. Time went from 138 ms
  to 51.8 ms (a 2.7-fold speedup). Peak RAM went from 94.9 MiB to 93.8 MiB
  (1% lower).
- ``compute_read_counts`` was benchmarked for 16 features and 4,000
  BiocPy samples with 200 metadata columns. Time went from 55.7 ms to
  5.91 ms (a 9.4-fold speedup). Peak RAM went from 14.2 MiB to 3.63 MiB
  (74% lower).
- ``compute_tpm`` was benchmarked on a dense 63,856-gene by 1,000-sample
  int32 assay. Time went from 2.54 s to 581 ms (a 4.4-fold speedup).
  Peak RAM went from 1,463 MiB to 488 MiB (67% lower).
- ``compute_tpm`` was benchmarked on a sparse 20,000-feature by 200-sample
  CSC assay with 2% nonzero entries. Time went from 369 ms to 4.48 ms
  (an 83-fold speedup). Peak RAM went from 169 MiB to 2.56 MiB (98% lower).
- ``compute_tpm`` was benchmarked on a sparse 20,000-feature by 200-sample
  CSC assay with 10% nonzero entries. Time went from 392 ms to 13.4 ms
  (a 29-fold speedup). Peak RAM went from 169 MiB to 11.4 MiB (93% lower).

Fixed
~~~~~

- ``recount3 search`` uses the configured mirror in manifest URLs. The global
  ``--base-url`` flag accepts mirror URLs with or without a trailing slash.
- The shared R/Python cache stages downloads until registration and restores
  replaced files if the registry transaction rolls back. Cache lookup and
  listing also work on read-only snapshots.
- ``compute_read_counts``, ``transform_counts``, and ``compute_tpm`` sum
  duplicate entries in a sparse CSC or CSR assay, as SciPy defines them.
  pandas does not sum them when building a sparse DataFrame, so they were
  assigned to the wrong features and gave wrong values. COO assays were
  not affected.
- ``--sanitize-columns`` and ``to_anndata(sanitize_for_hdf5=True)`` no
  longer emit a ``Pandas4Warning`` on pandas 3.1. They renamed ``obs`` and
  ``var`` columns with ``DataFrame.rename(inplace=True)``, and pandas 3.1
  deprecates the ``inplace`` keyword for removal in pandas 4.
- ``BigWigFile.stats()`` and ``intervals()`` preserve a supplied start or
  end when the other bound is omitted, instead of querying the entire
  chromosome. ``values()`` list output works with pyBigWig builds without
  NumPy support, and ``chroms("")`` queries that name instead of returning
  every chromosome. String paths work, and write mode can create a new file.
- ``BigWigFile.intervals()`` restores unsigned coordinates above ``2**31 - 1``
  when pyBigWig returns them as negative signed integers. Queries against
  large chromosomes now return the stored positive endpoints.
- BigWig read methods reject write-mode handles before opening a file,
  preventing accidental truncation and a native ``values()`` crash before
  a writer has a header. Cached handles retain their actual mode until closed.
- List-valued BigWig reads reject spans above ``2**31 - 1`` bases, which
  overflow pyBigWig's signed loop counter. NumPy reads retain the native
  unsigned coordinate range; all outputs still need proportional memory.
- BigWig string arguments reject embedded NUL and invalid UTF-8 before
  native parsing. This prevents chromosome-query ``SystemError`` failures
  and native open fallbacks that can truncate a file on malformed input.
  String subclasses use their underlying contents consistently for validation
  and read-mode checks, preventing overridden string methods from bypassing
  those guards. Invalid mode types raise ``TypeError`` before opening.
- BigWig documentation and return annotations describe tuple-valued
  intervals, missing values, empty files, and the raw context-manager handle.

Documentation
~~~~~~~~~~~~~

- The README and tutorial use matching installation examples, and the README
  lists the core dependency bounds from ``pyproject.toml``. The contributor
  guide matches the extras used by CI on each platform, and the fixture
  README explains how to use the local test mirror.
- The README links to the recount3 web study explorer from Links and
  Quickstart. The tutorial's study-discovery section explains how to use
  explorer selections with the Python API.
- ``CITATION.cff``, the README citation section, and the project URLs in
  ``pyproject.toml`` cite the peer-reviewed package paper in *BMC Genomics*
  (doi: 10.1186/s12864-026-13499-9) in place of the bioRxiv preprint.
- The README has a DOI badge that links to the *BMC Genomics* paper.
- The API reference documents the time complexity of the experiment builders
  and of the scaling, normalization and sample-metadata functions.

Internal
~~~~~~~~

- The atomic replacement tests mock ``Path.replace`` so they simulate
  replacement failures and verify temporary-file cleanup on Python 3.10.
- Ruff checks 44 more rules in package code. The contributor guide explains
  the 22 remaining global ignores and the targeted exceptions. Some rules
  still have test-only exemptions.
- Package exports are ordered by name length within each ``__all__`` group,
  with case-insensitive alphabetical tie-breaking. Existing imports remain
  source-compatible. Code that iterates ``recount3.__all__`` sees the new order.
- The module entry point drops an unused shebang so Ruff's executable-file
  checks pass on Linux CI.
- Repository text files use LF line endings consistently; binary fixtures
  are unchanged.
- Ruff enforces Google-style import ordering, configured scientific aliases,
  module imports for selected standard-library and scientific modules, and
  the remaining small docstring and test-variable naming conventions.
  Unused imports, redundant annotation quotes, legacy collection imports,
  the unbounded-cache spelling, and a redundant timeout alias are cleaned up.
  Black remains the formatter. Public exports, parameter names and defaults,
  data processing, and exception behavior are unchanged; existing code
  remains source-compatible.
- Ruff replaces Pylint in the ``dev`` extra and runs in CI. All stable rules
  are enabled except individually named rules with existing findings, with
  additional exceptions scoped to tests and Sphinx configuration. The
  contributor guide documents the passing baseline and how to tighten it.
  Black remains the formatter; public APIs and runtime behavior are unchanged
  and existing code remains source-compatible.
- ``compute_tpm`` tests cover input validation, the documented recipe
  against a reference implementation, missing and degenerate values, every
  SciPy sparse format, sparse storage, output layout, peak memory, and real
  BiocPy experiments. Mutation testing with mutmut kills every mutant of
  ``compute_tpm`` and its helpers except those that cannot change behavior.
- Tests pin the experiment builders' count merging, project grouping,
  BigWig URLs and sample alignment, and the scale-factor and paired-end
  helpers, against verbatim copies of the earlier implementations, over
  400 randomized dense and sparse merges and real BiocPy experiments, on
  pandas 2 and 3. Other tests guard against quadratic or column-densifying
  steps.
- The test matrix installs Python 3.15 as a stable release. CPython 3.15.1
  is out, so ``actions/setup-python`` no longer needs ``allow-prereleases``.
- The release workflow's verify jobs test the installed package. The
  ``pythonpath = ["src"]`` pytest setting put the checkout ahead of
  site-packages, so they retested the source tree and could pass with a
  defective artifact. They now run pytest with that setting disabled, and
  the suite stops if ``recount3`` still imports from the repository. Tests
  that start a child interpreter import the same ``recount3`` as the test
  process.
- The release workflow's verify jobs wait until TestPyPI or PyPI lists the
  version just published before installing it. Each runner checks every 30
  seconds and starts no new check after 15 minutes, reporting whether the
  version was not yet listed or the index could not be reached, with pip's
  last output. The package index is served through a CDN that took several
  minutes to list 1.2.0 and 1.3.0 in some regions, longer than the install
  step's retries cover, so both releases needed their failed verify jobs
  re-run by hand.

1.3.0 (2026-10-10)
------------------

Added
~~~~~

- Python 3.15 support, tested in CI on Linux, macOS, and Windows. The
  ``anndata`` extra, and therefore ``all``, cannot be installed on Python 3.15
  yet, because its ``h5py`` dependency publishes no Python 3.15 wheels; every
  other extra installs.

Changed
~~~~~~~

- pandas 3 is supported, and the requirement is ``pandas>=2.2.2,<4.0``, up
  from ``>=2.2,<3.0``. pandas 2 publishes no Python 3.15 wheels. The floor is
  2.2.2, the first pandas release that supports NumPy 2, which the package
  already required. Text conversions that can meet a blank metadata cell
  render it the same way on both major versions, so discovery does not raise
  on a blank ``file_source`` or ``project_home`` under pandas 3, and a blank
  junction rail ID still reads as ``"<NA>"``.

Documentation
~~~~~~~~~~~~~

- The README, the tutorial, and ``CONTRIBUTING.rst`` state that Python 3.10
  through 3.15 is supported, and note that the ``anndata`` extra is not yet
  installable on Python 3.15.
- The release procedure in ``CONTRIBUTING.rst`` lists every file that carries
  the version: ``version.py``, ``tests/test_version.py``, and
  ``CITATION.cff``.
- ``CITATION.cff`` validates against the Citation File Format 1.2.0 schema.
  The recount3 data paper's article number is recorded as ``start``, since
  ``article-number`` is not a CFF key and made tools reject the whole file.
- The package docstring states that ``recount3.se`` is exposed as ``r3.se``
  rather than flattened into the top-level namespace, since its helpers
  operate on BiocPy experiments.

Internal
~~~~~~~~

- ``recount3.se`` is imported with the explicit ``se as se`` re-export form
  and listed in ``__all__``, so type checkers treat ``r3.se`` as public.
- Added tests that ``se`` is a declared export and that a bare
  ``import recount3`` exposes ``r3.se`` in a fresh interpreter.
- Internal imports follow the Google Python Style Guide: modules import
  sibling modules rather than individual names, and alias only ``types``,
  ``config``, and ``bundle`` (as ``r3_types``, ``r3_config``, and
  ``r3_bundle``), where the plain name would clash. ``CONTRIBUTING.rst``
  documents the convention. Tests patch helpers where they are defined.
- CI runs the suite on Python 3.15 on Linux, macOS, and Windows, without the
  ``anndata`` extra on Python 3.15. The coverage job runs on Python 3.14, the
  newest version on which every extra installs.

1.2.0 (2026-09-15)
------------------

Breaking changes
~~~~~~~~~~~~~~~~

- Experiment construction intersects nonempty metadata tables by default,
  matching R. Pass ``metadata_join="outer"`` to retain count samples with
  incomplete metadata, which is the previous behavior.
- Construction raises ``ValueError`` instead of returning an experiment with
  no samples when sample alignment discards every count sample. Callers that
  checked the result for emptiness must catch the error instead.
- Sparse junction inputs produce sparse (SciPy CSC) assays instead of being
  densified, and dense assays keep their own numeric dtype instead of being
  cast to ``float64``.
- Counts that are missing, non-finite, or non-numeric raise instead of
  becoming zeros; duplicate or blank sample identifiers raise instead of
  reaching the assay; and a requested count matrix that cannot be loaded
  raises instead of being left out of the assembled experiment.
- A bundle offering more than one annotation for the requested genomic unit
  raises ``CompatibilityError`` instead of choosing one of them by heuristic.
  Filter the bundle, or name the one to use with ``annotation_extension``.
- ``search_project_all()`` validates the project against the data source's
  sample index only when ``include_bigwig=True``. Callers that relied on
  discovery raising for an unknown project without requesting BigWig files
  must check the project themselves.
- The ``biocpy`` extra requires ``summarizedexperiment>=0.7.1``, up from
  ``>=0.6``.
- ``recount3[all]`` installs only the optional runtime features (``bigwig``,
  ``biocpy``, ``parquet``, ``anndata``, and ``pybiocfilecache``). It
  previously also pulled in the ``dev`` and ``docs`` toolchains, so ``pip
  install "recount3[all]"`` installed pytest, pylint, build, twine, and Sphinx
  alongside the features it advertised. Contributors now install those two
  extras explicitly.

Added
~~~~~

- ``recount3.se.to_anndata(experiment, sanitize_for_hdf5=False)`` converts a
  ``SummarizedExperiment`` to an ``anndata.AnnData``, with samples in rows,
  features in columns, each assay a layer, and provenance in ``uns``. BiocPy's
  own ``experiment.to_anndata()`` cannot be used on a recount3 experiment: it
  forwards metadata straight to ``AnnData(uns=...)``, and BiocPy stores that
  metadata as a ``NamedList``, which AnnData rejects. Every experiment the
  package builds carries provenance, so that method failed for all of them.
  ``sanitize_for_hdf5=True`` additionally makes the object writable by
  ``write_h5ad``.
- ``parquet`` and ``anndata`` extras, both included in ``all``, and pre-flight
  dependency checks for the outputs that need them. ``parquet`` installs
  ``pyarrow``; ``anndata`` installs ``anndata`` and ``delayedarray`` and
  implies ``biocpy``. ``bundle stack-counts`` resolves a Parquet engine, and
  ``bundle se``/``bundle rse`` verify anndata support, before anything is
  downloaded, so a missing dependency fails in a second rather than after the
  matrix has been assembled. (#8)
- An opt-in ``pybiocfilecache`` extra and a second cache backend that shares
  R's BiocFileCache registry, selected with ``cache_backend="pybiocfilecache"``
  in Python, the global ``--cache-backend`` flag, or the
  ``RECOUNT3_CACHE_BACKEND`` environment variable. It defaults to R's recount3
  cache directory, honoring ``R_USER_CACHE_DIR``, ``XDG_CACHE_HOME``, and the
  platform-specific locations, so a file an R session already downloaded is
  reused where it lies instead of being fetched again; an explicit cache
  directory still takes precedence. The default filesystem backend is
  unchanged, requires no extra, and remains the faster of the two.
- ``bundle stack-counts --densify`` materializes implicit zeros so that
  sparse-backed count matrices can be written to Parquet. Junction matrices
  load sparse and no Parquet engine accepts pandas sparse dtypes; without the
  flag, ``.parquet`` output now reports which columns are sparse and names
  the alternatives instead of failing inside the engine. Text formats, which
  already write dense rows, are unaffected.
- ``bundle se --sanitize-columns`` and ``bundle rse --sanitize-columns``
  replace ``/`` with ``_`` in ``obs``/``var`` column names before writing
  ``.h5ad``. HDF5 reads a forward slash as a path separator and recount3's
  STAR QC fields are named after splice motifs (for example,
  ``recount_qc__star.number_of_splices:_gt/ag``), so most projects carrying
  SRA metadata need it. Columns that are entirely missing are cast for HDF5
  automatically. ``.pkl`` output keeps every name verbatim.
- ``metadata_join`` on the SE/RSE builders and their wrappers. The default
  ``"inner"`` intersects the nonempty metadata tables; ``"outer"`` explicitly
  retains count samples with incomplete metadata.
- ``RangesError`` and its subclasses ``MissingRangesError`` and
  ``RangesCoverageError`` in ``recount3.errors``, also exported at the top
  level. They make the reason ranges could not be derived catchable rather
  than only readable: ``MissingRangesError`` means nothing in the bundle can
  supply ranges, ``RangesCoverageError`` that the file does not describe every
  counted feature. All three also subclass ``ValueError``, which is what
  ``to_ranged_summarized_experiment`` has always raised, so existing handlers
  keep working.
- ``R3Resource.ensure_cached(download=...)`` returns a resource's local path,
  fetching it first when absent. ``_cached_path()`` only computes a path and
  never reports a cache miss, so callers that read the cached file themselves
  had no way to prepare it.
- ``annotation_label()``, the inverse of ``annotation_ext()``, exported at the
  top level. It names an annotation the way users and R do
  (``"gencode_v26"``) given the file-naming code (``"G026"``). Unlike
  ``annotation_ext()``, an organism or extension this release does not
  recognize is returned unchanged rather than raising, because the label is
  only ever read by a human.
- Experiment provenance. Built experiments now carry the creation time,
  the ``recount3`` version, project, organism, project home, genomic unit,
  annotation name and extension, the URLs every contributing resource came
  from, the metadata columns and their source tables, both join policies,
  and the mirror base URL.

Changed
~~~~~~~

- Cached downloads are coordinated per canonical destination rather than by a
  single process-wide lock, so ``R3ResourceBundle.download(max_workers=...)``
  and ``recount3 download --jobs`` transfer different files at the same time.
  The previous module-level lock was held for the length of each transfer, so
  worker threads queued behind one another and the configured concurrency
  bought little. Requests for the same missing file still deduplicate, each
  forced refresh (``cache="update"``) takes its destination's lock in turn,
  and writes into one ZIP archive remain serialized. These locks coordinate
  threads within one Python process; separate CLI jobs, Python processes, R
  sessions, and cluster nodes are not coordinated.
- Count transforms return sparse-backed DataFrames for sparse inputs instead
  of densifying them.
- A metadata table that recount3 never published for a project is dropped
  with a warning as long as one usable table remains, and a table that was
  retrieved but cannot be parsed raises, being a damaged file rather than an
  absent one. Every kind of failure was previously skipped in silence. A
  bundle whose metadata tables were all empty or unretrievable now raises
  rather than producing an experiment with no metadata.
- ``compute_scale_factors(by="auc")``, and ``transform_counts`` through it, no
  longer resolves paired-end status, which cancels out of the AUC formula.
  Scaling by AUC therefore works on projects whose ``recount_seq_qc`` table is
  empty or was never published, where inferring paired-end status raised over
  the missing ``recount_seq_qc.avg_len`` column. ``by="mapped_reads"``, which
  does use paired-end status, is unchanged.
- MatrixMarket junction files are parsed into a ``scipy.sparse.csr_array``
  instead of a ``scipy.sparse.csr_matrix``. SciPy 1.18 deprecated the
  implicit sparse-matrix return of ``scipy.io.mmread`` ahead of flipping the
  default in SciPy 1.20; ``recount3`` now requests the new behavior
  explicitly where the installed SciPy supports it and normalizes the result,
  so the parsed type is identical across the whole supported SciPy range. The
  keyword is feature-detected, keeping SciPy releases older than 1.18 (the
  newest installable on Python 3.10 and 3.11) working unchanged.
- When genomic ranges cannot be derived, the reported reason distinguishes a
  failure to retrieve the annotation, an annotation that cannot be parsed,
  and an annotation that does not cover every counted feature. Only the last
  is fixed by choosing a different ``annotation_extension``.
- ``to_ranged_summarized_experiment`` raises ``RangesError`` instead of a bare
  ``ValueError``. ``RangesError`` is a ``ValueError``, so this is
  source-compatible.
- The "falling back" warning is emitted only when a plain
  ``SummarizedExperiment`` is actually returned, instead of whenever range
  derivation failed.
- ``autoload`` now reaches annotation selection, so ``autoload=False``
  inspects only already-cached annotations and never downloads.
- Annotation selection skips the GTF peek when exactly one annotation matches
  the requested genomic unit, and the ranges derived from an annotation are
  kept on the bundle, so building an SE and then an RSE from the same bundle
  parses the GTF once.

Fixed
~~~~~

- ``search`` subcommands reject ``key=value`` selectors the chosen mode does
  not read, instead of ignoring them. ``recount3 search project ...
  genomic_units=gene annotations=G026`` previously emitted the full
  ten-resource default set, because those three plural names belong to the
  Python ``R3ResourceBundle.discover`` API and not to the CLI, so copying
  Python keyword names to the shell produced a manifest that was wrong without
  any warning. The error names each unrecognized selector, the CLI spelling
  when the name is a known Python-API alias, and the selectors the mode does
  read.
- ``bundle se``/``bundle rse`` can write ``.h5ad`` again. The export called
  BiocPy's ``to_anndata()``, which hands experiment metadata to
  ``AnnData(uns=...)`` as a ``NamedList`` and fails with ``Only mutable
  mapping types (e.g. dict) are allowed for `.uns`.`` for every experiment the
  package builds. The export now goes through
  ``recount3.se.to_anndata``. ``--sanitize-columns`` also covers nested
  ``uns`` keys, which are the sample-metadata column names and carry the same
  forward slashes that HDF5 reads as path separators; each renamed provenance
  entry keeps its original name in its value.
- ``R3Resource.download(path=...)`` and
  ``R3ResourceBundle.download(dest=...)`` are annotated to accept any
  ``os.PathLike``, not only ``str``. Both already handled a ``pathlib.Path``
  at runtime, because each normalizes its argument with ``Path()`` before
  doing anything else. The narrow annotation nonetheless meant that feeding a
  destination straight back from ``ensure_cached()``, ``recount3_cache()``, or
  ``recount3_cache_files()``, all of which return ``Path``, was an error under
  mypy and pyright for anyone type-checking against the shipped ``py.typed``
  marker. The new ``recount3.StrPath`` alias names the accepted type. Return
  types are unchanged: ``download()`` still returns ``str | None``.
- ``R3Resource.filepath`` is annotated ``StrPath | None``, matching the
  ``os.PathLike`` the constructor already accepted and normalizes.
- ``R3Resource(filepath=...)`` normalizes an ``os.PathLike`` to ``str``.
  ``download()`` always stored a ``str``, so the attribute previously held
  either type depending on how it was populated: ``repr`` rendered
  ``PosixPath('...')`` for one and ``'...'`` for the other, and two resources
  naming the same file compared unequal.
- GTF strand values of ``.`` are normalized to ``*``, allowing unstranded
  annotations such as SIRV gene sums to build ranged experiments. Existing
  code remains source-compatible.
- Sample metadata whose tables share no samples no longer produces an
  experiment with zero samples. The inner-join check compared the number of
  matched samples with the number of merged rows, which are both zero when
  the join matches nothing, so every sample could be dropped and the caller
  handed a valid-looking object with an empty assay. Such a join now raises
  and names ``metadata_join="outer"`` as the alternative, and construction
  additionally refuses to return an experiment with no samples.
- Metadata tables are joined on identifier values rather than on a
  dtype-dependent rendering of them. A single blank cell widens a numeric
  ``rail_id`` column to ``float64``, so one table's ``"123488"`` met another
  table's ``"123488.0"`` and the two could not be joined; depending on the
  tables involved this surfaced either as a spurious "Conflicting
  external_id/rail_id mappings" error or as a silently emptied join. Junction
  ``.ID`` rail IDs, which become the count matrix's column labels, use the
  same canonical rendering.
- GTF attribute values are parsed with quoting rules. A quoted value ending
  at a ``;`` inside the quotes truncated the value and left its remainder to
  be rescanned as further ``key value`` pairs, so ``note "a, b; c (d)"``
  yielded ``note="a, b"`` plus a fabricated ``c`` column in ``rowData`` and
  ``rowRanges`` metadata. An empty ``key ""`` is now an empty value rather
  than an absent attribute. A repeated key still takes its last value.
- Metadata TSVs are parsed without quote processing, so literal ``NULL``,
  ``None``, quotes, and empty character fields survive as themselves instead
  of becoming missing values. Numeric blanks still become missing values.
- Metadata tables are merged within each project before samples are aligned,
  so a multi-project bundle no longer mixes one project's tables into
  another's samples.
- ``BigWigURL`` is built from each sample's own study and from the mirror its
  resource was configured with. Every sample previously received the URL of
  the first count resource's project, which is wrong for multi-project
  bundles, and the column always pointed at the default mirror even when the
  bundle was built against another one.
- Discovery no longer requests ``recount_pred`` metadata for GTEx and TCGA,
  which do not publish it. ``search_project_all(include_metadata=True)``
  enumerates five metadata tables for SRA and four for GTEx and TCGA.
- RSE annotation selection filters count matrices consistently with SE
  construction. Multi-project junctions align through each project's RR
  coordinates instead of local MM row numbers.
- GTF scores are preserved as ``bp_length``, and repeated exon occurrences
  retain their individual transcript annotations.
- Generated unique feature names cannot collide with a name already present
  in the annotation.
- Genomic ranges are built from the coordinate columns alone, with the
  remaining annotation columns attached positionally as ``mcols`` and the
  feature names set explicitly. The whole indexed frame was previously handed
  to ``GenomicRanges.from_pandas()``, where a non-default pandas index could
  misalign the metadata columns.
- ``create_rse`` no longer logs a spurious ``Failed to peek GTF features ...
  FileNotFoundError`` warning on the first use of an annotation. Annotation
  selection opened the computed cache path without first ensuring the file
  was there, so a cold cache produced a warning that vanished once the normal
  loading path had downloaded the file. Selection now prepares the cache
  through the existing download implementation, which already retries
  transient network errors. (#6)
- Comparing two loaded ``R3Resource`` objects no longer raises. Equality
  covers the fields that identify the file (``description``, ``url``,
  ``filepath``, and ``config``) and excludes the parsed object held on the
  resource, whose ``==`` is element-wise for the ``pandas.DataFrame`` that
  counts and metadata parse into.
- ``R3Resource.download(path=...)`` creates the destination directory when it
  does not exist and the file is already cached. Only the uncached path
  created it, so materializing a cached file into a directory that did not
  exist yet failed with ``FileNotFoundError``.
- Concurrent writes into one ZIP archive are serialized on Windows.
  ``Path.resolve()`` keeps the extended-length ``\\?\`` prefix whenever it
  cannot confirm that the plain spelling names the same file, which is exactly
  what happens while another thread holds that file open. The prefixed and
  plain spellings keyed separate locks, so one destination could be written
  through two locks at once. Lock keys now drop the prefix and normalize case.
  This has affected ``recount3 download --jobs`` into a ``.zip`` destination
  since 1.1.0.

Documentation
~~~~~~~~~~~~~

- Moved the CLI guide out of the ``recount3.cli`` module docstring and into
  ``docs/cli.rst``, so shell examples render with a single continuation
  backslash. Examples are marked as Bash code blocks, with single-line
  alternatives where useful. (#9)
- Added ``CONTRIBUTING.rst``, covering the development environment,
  repository layout, testing, code style, and how to submit changes.
- Added ``CITATION.cff`` and a README citation section, citing both the
  package preprint and the original recount3 data paper.
- Added a table of contents to the README.
- Documented the ``parquet`` and ``anndata`` extras, ``--densify``, and
  ``--sanitize-columns`` in the README, the tutorial, and the CLI reference.
- Documented threaded downloads, cache destination and refresh semantics,
  cross-process limits, and the optional shared R/Python cache, including its
  configuration precedence, maintenance, and measured overhead, in the
  tutorial's cache chapter.
- Documented ``metadata_join``, assay storage and dtypes, the ranges errors
  and the plain-``SummarizedExperiment`` fallback, and experiment provenance
  in the tutorial.
- Every authored example now uses ``import recount3 as r3`` and calls through
  that prefix, in the README, the tutorial, and the API docstrings. The
  tutorial states that builders and discovery helpers are reached directly
  (``r3.create_rse``) while the normalization helpers live on the ``se``
  submodule (``r3.se.compute_tpm``) and are not top-level exports.
- Added real, executed output to the tutorial's examples, covering assay
  types and shapes, normalized values, a sample correlation matrix, sparse
  junction storage figures, and an AnnData round trip, so the documented calls
  can be checked against what they actually return.
- Added a tutorial section on finding projects and samples with
  ``available_projects`` and ``available_samples`` before an accession is
  known, and a section on moving the returned NumPy, pandas, and SciPy
  objects into a downstream analysis.
- Corrected the README's bundle example, which filtered gene counts without
  naming an annotation. A bundle carrying more than one gene annotation now
  raises ``CompatibilityError``, so the example passes
  ``annotation_extension="G026"``.
- Corrected tutorial claims that did not match the implementation: only
  ``compute_scale_factors``, ``is_paired_end``, and ``expand_sra_attributes``
  accept a plain ``SummarizedExperiment``, while ``compute_read_counts``,
  ``transform_counts``, and ``compute_tpm`` require an RSE; discovery
  describes candidate URLs rather than validating existence or reporting
  sizes; ``compat="feature"`` does not pin an annotation build; and
  ``compute_tpm`` prefers ``bp_length`` over genomic span.
- Documented AnnData export: why the conversion is a package function rather
  than a BiocPy method call, what ``--sanitize-columns`` covers, and how to
  reach it from Python with ``r3.se.to_anndata``.
- Added a tutorial note that ``BigWigFile.load()`` returns the wrapper while
  entering it as a context manager yields the live ``pyBigWig`` handle.
- Corrected the description of ``create_sample_project_lists``: it returns a
  ``(samples, projects)`` pair of identifier lists for an organism; it is the
  CLI's ``recount3 ids`` that writes them out.
- Moved the project and sample discovery section ahead of the three API
  layers, where a reader without an accession needs it, and documented the
  remaining ``search_*`` helpers and ``R3Resource.from_mapping``.

Internal
~~~~~~~~

- Deprecation warnings originating in ``recount3`` modules now fail the test
  suite, so upstream deprecations surface before they become breaking
  changes.
- The coverage workflow enforces 100% statement and branch coverage over
  ``src``; new tests cover the optional CLI output paths (sparse Parquet
  densification, SE and RSE HDF5 column sanitization), cache concurrency and
  lifecycle, and the temp-file cleanup guard on the success path.
- Renamed the CI workflows for clarity (``ci.yml``, ``release.yml``,
  ``run-tests.yml``, ``publish-pypi.yml``, ``publish-docs.yml``,
  ``report-coverage.yml``), routed the per-platform install commands through
  the reusable test workflow, and installed the optional cache dependencies on
  every platform so the cache paths are exercised and counted.
- Development now requires ``pytest-cov>=7``. pytest-cov 5 aborts collection
  on Python 3.14 with "ImportError: numpy: cannot load module more than once
  per process", which broke coverage reporting on the ``3.x`` runner rather
  than degrading it.
- Closed dispatch paths in the core modules and in annotation-extension
  resolution use ``match`` statements.
- Tests build the local mirror URL with ``Path.as_uri()``.

1.1.0 (2026-06-12)
------------------

Added
~~~~~

- Multithreaded downloading in the API via
  ``R3ResourceBundle.download(max_workers=...)``, sharing the same thread-pool
  implementation as the CLI ``download`` command.
- ``available_samples``, ``available_projects``, and ``project_homes`` are now
  part of the public top-level ``recount3`` API.

Changed
~~~~~~~

- Increased the default download concurrency from 4 to 8 worker threads for
  the CLI (``--jobs``), matching the new API's 8 (``max_workers``).

Fixed
~~~~~

- ``create_rse(genomic_unit="junction")`` now succeeds by default. The junction
  extension defaults are unit-aware and include the ``RR`` sidecar required to
  attach genomic coordinates, so ``create_rse()`` returns a
  ``RangedSummarizedExperiment`` instead of raising ``ValueError``.
- SRA sample-attribute expansion now resolves both the R-style
  ``sra.sample_attributes`` column name if used and the namespaced
  ``sra__sample_attributes`` produced by the bundle layer.
- ``recount3 download`` now creates the ``--dest`` directory when it does not
  already exist (matching the existing behavior for ``.zip`` destinations).

Documentation
~~~~~~~~~~~~~

- Rewrote and expanded the tutorial to cover all three API layers, metadata
  merging, normalization and scaling, BigWig access, and cache management.
- Restructured and expanded the README, and corrected numerous docstrings,
  examples, and the CLI reference.

Internal
~~~~~~~~

- Routed resource-description construction through the resource layer,
  decoupling the bundle and CLI from the private ``_descriptions`` module.
- Continuous integration tests now also run on Windows and macOS (the
  ``bigwig`` extra is exercised on Linux only, ``biocpy`` on macOS and Linux
  only).

1.0.0 (2026-03-24)
------------------

Initial public release.
