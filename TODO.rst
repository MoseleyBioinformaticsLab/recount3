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
- Evaluate a ``CacheError`` for registry and consistency failures. Keep
  ordinary filesystem errors distinguishable from cache misses.
- Consider ``RangesRetrievalError`` and ``RangesParseError`` subclasses of
  ``RangesError`` so callers can distinguish failed transfers from corrupt
  annotations or junction sidecars without parsing exception messages.
- Review how ``available_samples()`` reports failures across metadata
  sources. Preserve the underlying causes and compatibility with existing
  ``RuntimeError`` handlers when evaluating a discovery exception.
- Narrow exception handlers around loading and experiment assembly.
  Limit fallback to range failures so unrelated constructor or metadata
  errors propagate to the caller.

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
