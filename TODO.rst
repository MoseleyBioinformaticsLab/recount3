TODO
====

1.5.0
-----

Fixed
~~~~~

- Make ``insecure_ssl=True`` and ``--insecure-ssl`` skip certificate
  verification. ``http_open()`` adds its unverified handler after the default
  one, which still handles every request. Test against a local HTTPS server
  with a self-signed certificate.
- Keep GTF attributes that contain ``#``. ``_read_gtf_dataframe()`` treats
  the character as the start of a comment anywhere in a line, so the rest of
  that feature's attributes are lost. Skip only lines that start with ``#``.
- Replace missing column names in ``_ensure_unique_columns()`` when pandas 3
  stores them as NaN. They currently become ``"nan"`` instead of the
  placeholder name.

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
- Define the default cache mode and number of download threads once instead of
  repeating them in the CLI, ``resource.py``, and ``bundle.py``.
- Build the documentation in CI with warnings as errors and run the docstring
  examples.
- Test the lowest supported dependency versions in CI on Python 3.10.
- Include the shared test helpers and data in the source distribution so its
  tests can run.
- Stop a release before any upload if the tag does not match the package
  version, ``CITATION.cff``, and a dated changelog section.
- Test the built wheel and source distribution before uploading them. Check
  that TestPyPI and PyPI serve the same files, and install dependencies only
  from PyPI when verifying a TestPyPI release.
- Replace the published documentation with each release so removed pages do
  not stay online.
- Give workflows read-only tokens unless a job needs to write, and pass only
  the Codecov token to the coverage job.
- Remove the Ruff exceptions that match no code, the unused
  ``sphinx.ext.todo`` extension, and the missing Sphinx template path.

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
