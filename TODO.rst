TODO
====

1.5.0
-----

Internal
~~~~~~~~

- Reorganize the internals of ``recount3.bundle`` to separate resource
  selection, metadata merging, matrix stacking, range alignment, and
  experiment assembly. Preserve the public ``R3ResourceBundle`` API.
- Consolidate junction coordinate (RR) parsing and caching in
  ``R3Resource``. Let bundles read cached sidecars with ``autoload=False``
  without writing to ``_cached_data`` or triggering a download.
- Share download and skip decisions between the CLI and Python API for
  directory and ZIP destinations. Keep progress reporting in the CLI.
- Document which package layers may depend on each other and add tests
  to catch circular imports and unintended dependencies between layers.
- Measure startup costs for ``import recount3`` and ``recount3 --version``.
  Evaluate lazy imports if they improve startup while preserving public
  exports and runtime introspection.
- Standardize local names for genomic units, CLI options, resources, paths,
  file handles, ZIP archives, and exceptions. Preserve public parameter
  names and document the conventions in ``CONTRIBUTING.rst``.
- Distinguish average mapped read length (``avg_mapped_len``) from average
  read length (``avg_read_len``) in ``recount3.compute``. Use consistent names
  for mapped reads, AUC, paired-end status, and the pairing multiplier.
- Align module aliases and import styles across the package and tests,
  including recount3 modules, ``scipy.sparse``, and ``unittest.mock``.
- Standardize names for test doubles and backend instances. Use ``module``
  and ``handle`` for the pair returned by ``_mock_pybigwig()``, ``cache`` for
  upstream ``BiocFileCache`` instances, and ``registry`` for the internal
  registry.
- Use ``frame`` for generic DataFrames and descriptive names such as
  ``counts`` or ``samples`` for specific tables. Reserve ``_df`` for cases where
  it distinguishes representations of the same data, such as ``col_df`` and
  ``col_bf``.

2.0.0
-----

Breaking changes
~~~~~~~~~~~~~~~~

- Remove the five deprecated ``recount3.se`` wrappers for functions moved to
  ``recount3.compute``.

Unscheduled
-----------

Internal
~~~~~~~~

- Verify collection discovery and assembly on the public recount3 mirrors
  when they publish collection files.
