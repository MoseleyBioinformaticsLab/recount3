Contributing to recount3
========================

Contributions of bug reports, feature requests, documentation, and code are
welcome. This document specifies the development environment, the conventions
enforced in this repository, and the procedure for submitting changes.

Discussion and issue tracking take place at
https://github.com/MoseleyBioinformaticsLab/recount3/issues.


.. contents:: Contents
   :local:
   :depth: 1
   :backlinks: none


Reporting bugs
~~~~~~~~~~~~~~

Open an issue that includes:

* The package version (``recount3 --version``), the Python version, and the
  operating system.
* The optional extras installed (``anndata``, ``bigwig``, ``biocpy``, ``parquet``,
  ``pybiocfilecache``), since several code paths depend on them.
* A minimal, self-contained reproducer and the complete traceback or CLI
  output.
* The observed behaviour and the expected behaviour.

Report defects attributable to the upstream recount3 data resource or its
mirrors to the resource maintainers rather than here. Defects in this package's
handling of that data belong in this tracker.


Requesting features
~~~~~~~~~~~~~~~~~~~

Open an issue describing the intended use case, the proposed API or CLI
surface, and the alternatives considered. Features that depend on data not yet
published on the public recount3 mirrors are deferred until that data is
available; see ``TODO.rst``.


Development environment
~~~~~~~~~~~~~~~~~~~~~~~

The package requires Python 3.10 or newer and is tested on Python 3.10 through
3.15. On Linux through Python 3.14, install the package in editable mode with
the development tools and all feature extras.

.. code:: bash

   git clone https://github.com/MoseleyBioinformaticsLab/recount3.git
   cd recount3
   python3 -m venv .venv
   . .venv/bin/activate
   python -m pip install --upgrade pip
   python -m pip install -e ".[dev,all]"

For other setups, use the extras in the corresponding
`CI install command <https://github.com/MoseleyBioinformaticsLab/recount3/blob/main/.github/workflows/ci.yml>`_.
The `dependency table <https://github.com/MoseleyBioinformaticsLab/recount3#dependencies>`_
explains which features each extra enables and its platform requirements.

The test suite skips tests that require unavailable extras.


Repository layout
~~~~~~~~~~~~~~~~~

==========================  ==================================================
Path                        Contents
==========================  ==================================================
``src/recount3/``           Package source. Modules prefixed with ``_`` are
                            internal.
``tests/``                  Test suite; one ``test_<module>.py`` per source
                            module, and ``test_layers.py`` for the imports
                            between them.
``tests/data/``             Local mirror of a small subset of the recount3
                            raw-files tree.
``docs/``                   Sphinx documentation sources.
``.github/workflows/``      Continuous integration and release workflows.
``.github/scripts/``        Scripts that the release workflow runs, tested by
                            ``test_release_scripts.py``.
==========================  ==================================================


Testing
~~~~~~~

Run the suite from the repository root:

.. code:: bash

   python -m pytest              # full suite
   python -m pytest -n auto      # parallel, via pytest-xdist

Configuration resides in ``[tool.pytest.ini_options]`` of ``pyproject.toml``;
no additional flags are required.

Keep tests and their module-specific fixtures and helpers in the matching
``test_<module>.py`` file. Put shared pytest fixtures in
``tests/conftest.py``. Use ``from tests import _helpers`` for shared test
doubles, data paths, and functions such as ``_helpers.seed_resource_cache()``.
Parameterize cases that exercise the same behavior and give them readable
IDs where the values alone are unclear.

Name local test doubles by role. Use ``bundle_cls`` for a patched class,
``bundle`` for its instance, and names such as ``download_to_file`` for
patched functions. Keep ``mock_`` for fixtures and helpers that supply
doubles, such as ``mock_biocpy_check`` and ``_mock_bundle()``.

* Unpack ``module, handle = _mock_pybigwig()``. Use ``_`` for an unused
  handle. Call the ``BigWigFile`` wrapper ``reader`` or ``writer`` and its
  native pyBigWig object ``handle``.
* Use ``cache`` for a ``pybiocfilecache.BiocFileCache`` instance and
  ``registry`` for recount3's ``_BiocFileCacheRegistry``. Qualify the name
  when comparing instances, as in ``registry`` and ``child_registry``.

**The suite must not access the network.** Tests read from the local mirror in
``tests/data/recount3_mirror/recount3/`` by pointing ``RECOUNT3_URL`` at its
``file://`` URL, construct fixtures on disk, or substitute test doubles with
``pytest-mock``.

**Coverage must remain at 100 percent.** CI fails the build otherwise. Verify
locally before submitting:

.. code:: bash

   python -m pytest --cov=src --cov-report=term-missing
   coverage report --fail-under=100

Lines that are genuinely unreachable under test may be excluded with
``# pragma: no cover``; use the exclusion only when the alternative is an
artificial test.

Mark tests that exercise an installed backend with ``requires_pybigwig``,
``requires_biocpy``, ``requires_parquet``, or ``requires_anndata`` as defined
in ``tests/conftest.py``. Tests that need ``pybiocfilecache`` use
``pytest.importorskip``.

Keep missing-dependency tests runnable with the core package. Use
``monkeypatch.setitem(sys.modules, "anndata", None)`` to simulate an absent
module, or substitute a ``types.ModuleType`` to test a missing class. Check
the installation hint and the chained cause. Use the ``mock_biocpy_check``
fixture for discovery or input-error tests that need to get past the
BiocPy check without constructing an experiment.

``DeprecationWarning`` and ``PendingDeprecationWarning`` raised from
``recount3`` modules are configured as errors, so upstream deprecations fail
the suite rather than accumulating silently. Resolve them rather than
suppressing them.


Code style
~~~~~~~~~~

* **Line endings.** Use LF line endings and end text files with a newline.
* **Formatting.** Black at a line length of 80, as configured in
  ``[tool.black]``. Black is not part of the ``dev`` extra; install it
  separately and run ``black src tests``. Black does not reflow docstrings or
  comments; wrap those by hand at the same width.
* **Linting.** Ruff is included in the ``dev`` extra. From the repository
  root, run ``python -m ruff check .``; CI runs the same command. This checks
  package source, tests, the Sphinx configuration, and ``pyproject.toml``.
  Configuration lives in ``[tool.ruff]`` and ``[tool.ruff.lint]``, with a
  Python 3.10 target, an 80-character line length, and Google-style
  docstrings and import ordering. Black remains the formatter; Ruff handles
  linting and import sorting. To sort imports, run
  ``python -m ruff check --select I --fix .`` before Black.
* **Typing.** Every function and method is fully annotated. The package
  ships ``py.typed``, so annotations are part of the public contract.
* **Local names.** Use the same names in the package and tests. Keep
  public parameter names, CLI flags, and serialized keys stable when
  renaming locals.

  * Use ``unit`` for one genomic unit and ``units`` for several. When
    comparing a resource with a request, distinguish ``candidate_unit``
    from the requested ``genomic_unit``.
  * Use ``args`` for the parsed CLI namespace, ``filters`` for search
    selectors, and ``options`` for keyword arguments passed together.
    Spell out option names such as ``include_metadata``, ``include_bigwig``,
    and ``junction_type``. Name parsers by command, as in ``search_parser``.
  * Use ``res`` for one resource, ``resources`` for a collection, ``desc`` for
    a description, and ``bundle`` for a resource bundle. Qualify names
    when several resources are in scope, as in ``mm_res`` and ``rr_res``.
  * Use ``path`` for a generic path and names such as ``cache_path``,
    ``output_path``, or ``output_dir`` when the role matters. Use ``handle``
    for an open file and ``stream`` when the CLI also accepts standard
    input or output.
  * Use ``zip_path`` for the path and ``archive`` for the open ``ZipFile``.
    When copying members, pair ``source_archive`` with ``target_archive``
    and ``source_member`` with ``target_member``.
  * Use ``except ... as exc`` and ``with pytest.raises(...) as raised``.
    Inspect the captured exception through ``raised.value``. When comparing
    two errors, give the reference capture a name such as ``reference_error``.

* **DataFrames.** Use ``frame`` for a generic pandas DataFrame. When the
  contents matter, name the table for what it holds, such as ``counts``,
  ``samples``, ``projects``, or ``ranges``. In experiment assembly, use
  ``row_data`` for feature metadata and ``column_data`` for sample metadata.
  Use ``sample_ids`` and ``project_ids`` for lists of identifiers. Reserve
  ``_df`` for distinguishing representations of the same data in one scope,
  as in ``col_df`` (pandas) and ``col_bf`` (BiocFrame). Follow these
  conventions in tests and examples too.
* **Imports.** Follow the Google Python Style Guide in both the package
  and tests. Import modules and qualify their members. For example, use
  ``from recount3 import search`` and call ``search.available_projects()``.
  Use the same names everywhere, including in annotations.

  * Use ``from recount3 import resource as r3_resource`` and refer to
    ``r3_resource.R3Resource``. Reserve the ``r3_`` prefix for ``r3_bundle``,
    ``r3_config``, ``r3_resource``, and ``r3_types`` to avoid clashes with
    parameter names and standard library modules. Keep other module names
    such as ``compute``, ``errors``, and ``se`` unchanged.
  * Use ``import numpy as np``, ``import pandas as pd``, and
    ``from scipy import sparse``. Spell out ``scipy.io`` and ``datetime``.
  * Use ``from unittest import mock`` for ``mock.patch()`` and
    ``mock.MagicMock()``.

  Direct imports are fine for types from ``typing``, ``typing_extensions``,
  ``collections.abc``, and ``numpy.typing``, for public re-exports in
  ``src/recount3/__init__.py``, and for the local Parquet engine probe
  described under ``PLC0415`` below.

  Ruff sorts imports with ``I001``, checks configured aliases with ``ICN001``,
  and requires module imports for entries in ``banned-from`` with ``ICN003``.
  Register new package aliases in ``_MODULE_ALIASES`` in ``docs/conf.py`` so
  annotations link to the API reference.
* **Docstrings.** Google-style sections (``Args``, ``Returns``, ``Yields``,
  ``Raises``, ``Attributes``, ``Examples``), rendered by
  ``sphinx.ext.napoleon``. Reference other objects with Sphinx roles, for
  example ``:class:`~recount3.resource.R3Resource```. Every module, class, and
  function in the package carries a docstring with each section that applies
  to it, including private and nested functions. Write examples that run
  offline with ``>>>`` prompts and check them with
  ``pytest --doctest-modules src``. Put examples that need the network, an
  optional package, or existing data in a literal block.
* **License header.** Every ``.py`` file in ``src/`` and ``tests/`` begins with
  the Clear BSD license header. Copy it verbatim from an existing file when
  adding a new one.
* **Errors.** Use the typed exceptions in ``recount3.errors`` for domain
  failures. Preserve established built-in exceptions such as ``ImportError``
  for optional dependencies.


Package layers
~~~~~~~~~~~~~~

Every module in ``src/recount3/`` belongs to one layer. A module may import
modules of its own layer and of the layers listed for it, as long as no import
cycle results. The same rules apply to imports inside functions and
``if TYPE_CHECKING:`` blocks.

=============  ========================================  =====================
Layer          Modules                                   May import
=============  ========================================  =====================
Foundation     ``errors``, ``types``, ``version``,       No other layer
               ``_defaults``, ``_descriptions``,
               ``_filesystem``, ``_metadata``,
               ``_optional``
Files          ``_bigwig``, ``_cache``, ``_download``,   Foundation
               ``_export``
Computation    ``compute``                               Foundation
Configuration  ``config``                                Foundation, Files
Resources      ``resource``                              Foundation, Files,
                                                         Configuration
Search         ``search``                                Foundation,
                                                         Configuration,
                                                         Resources
Bundles        ``_selection``, ``_sample_metadata``,     Foundation, Files,
               ``_ranges``, ``_stacking``,               Configuration,
               ``_experiment``, ``bundle``               Resources, Search
Experiments    ``se``                                    Foundation, Files,
                                                         Computation,
                                                         Configuration, Search,
                                                         Bundles
Command line   ``cli``, ``__main__``                     Foundation, Files,
                                                         Configuration,
                                                         Resources, Search,
                                                         Bundles
=============  ========================================  =====================

``compute`` works on finished experiments, so it does not depend on the way
they were found or built. ``__init__.py`` re-exports public names from any
layer, and no other module imports from the package root.

``tests/test_layers.py`` enforces these rules. Add a new module to its layer
there and in this table. If a change needs an import that the table does not
allow, consider moving the shared code to a lower layer before extending the
table.


Source module layout
~~~~~~~~~~~~~~~~~~~~

Use the following order in ``src/recount3/``, omitting parts that do not
apply to the module.

1. **Header and imports.** Follow the license header with the module
   docstring and ``from __future__ import annotations``. Separate standard
   library, third-party, and ``recount3`` imports with blank lines.
2. **Type-only imports.** Place any ``if TYPE_CHECKING:`` block after the
   regular imports. Use it for optional packages referenced in annotations.
   Keep names needed for runtime introspection available at module scope.
   See `Optional dependencies`_ for runtime imports.
3. **Constants and types.** Group related constants, lookup tables, compiled
   patterns, and type variables above the functions and classes. Use
   uppercase names with underscores for constants and a leading underscore
   for private names. Define shared type aliases in ``types.py``.
4. **Mutable state.** Separate module-level locks, registries, and caches
   from constants with a blank line. Keep each lock with the state it
   protects. Place the reset function and its ``os.register_at_fork`` call
   together immediately below that state, as in ``_cache.py`` and
   ``_filesystem.py``.
5. **Functions and classes.** Group definitions by purpose. Put shared
   helpers before the group that uses them and keep specialized helpers
   near their callers. Within a class, declare class variables and fields
   before methods. List public dataclass fields before private state and
   document public fields in declaration order under ``Attributes``.
6. **Entry point.** Put any ``if __name__ == "__main__":`` guard last.
   Both the installed command and ``__main__.py`` delegate to ``cli.main``.

Define shared defaults once. Keep discovery, annotation, and experiment
assembly defaults in ``_defaults.py``, where the command-line parser can read
them without importing pandas. Keep mirror, cache, and download defaults in
``config.py``, scaling defaults in ``compute.py``, and the metadata namespace
separator in ``_metadata.py``. New sample metadata columns use
``table.column``. Use the shared lookup helper for legacy ``table__column``
inputs so separators inside the field name stay intact.
Define derived values after their inputs.
If an assignment calls a local initialization helper, put that helper
immediately above the assignment, as ``resource.py`` does for
``_MMREAD_KWARGS``.

In ``compute.py`` and its tests, use ``avg_mapped_len`` for average mapped
read length (``recount_qc.star.average_mapped_length``) and ``avg_read_len``
for average read length (``recount_seq_qc.avg_len``). Use ``auc`` and
``mapped_reads`` for the per-sample totals. Keep the ``paired_end`` indicator
distinct from the numeric ``pair_multiplier`` used for scaling.

Keep mirror, cache, and download settings in ``config.py``. Apply explicit
overrides in ``default_config()`` before parsing environment values and
validate the result in ``Config``. Pass the caller's configuration through
discovery to each resource, including resources loaded for metadata lookups.

In ``__init__.py``, import the names exposed at the package root in the
``if TYPE_CHECKING:`` block, map each one to its module in
``_NAMES_BY_MODULE``, and list them in ``__all__``. Type checkers use the
imports, and ``__getattr__()`` uses the mapping to load a name when it is
first used, which keeps ``import recount3`` fast. Tests check that the lists
agree. In ``__all__``, group exports by API role with a comment for each
group. Within each group, list names from shortest to longest, breaking ties
alphabetically without regard to case.


Optional dependencies
~~~~~~~~~~~~~~~~~~~~~

Declare package requirements and version bounds in
``[project.optional-dependencies]`` in ``pyproject.toml``. Map the Python
import name to its extra in ``_MODULE_EXTRAS`` in ``_optional.py``. For
example, ``pyBigWig`` maps to ``bigwig``. Use ``_optional.install_command()``
for installation hints so callers share the same instructions.

Load a backend when its feature is requested. Use
``_optional.import_optional_module()`` for a module or a typed accessor such
as ``_optional.get_biocframe_class()`` for a class. Implement class accessors
with ``_import_class()`` in ``_optional.py``. Python caches imported modules in
``sys.modules``. Preserve the original exception with ``raise ... from exc``
and report a missing package only when ``ModuleNotFoundError.name`` matches
the requested import.

Use the lowercase import name for an optional module loaded at runtime,
including in tests that use ``pytest.importorskip()``. For example, use
``pybigwig`` and ``pybiocfilecache``. Use ``module`` for a module double
or when the import name varies.

For a class, append ``_cls`` to the short name used for its instances.
Use these BiocPy names for construction, class methods, and type checks.
Load only the classes the function needs.

.. code:: python

   bf_cls = _optional.get_biocframe_class()
   gr_cls = _optional.get_genomicranges_class()
   se_cls = _optional.get_summarizedexperiment_class()
   rse_cls = _optional.get_ranged_summarizedexperiment_class()

In experiment builders, call ``_optional.ensure_biocpy_support()`` before
project discovery or count loading. Pass ``ranged=True`` only when the
result must have ranges. If plain experiment fallback is allowed, defer
range-specific class lookups until construction. Standalone discovery
and count stacking work without BiocPy.

For AnnData, ``_optional.ensure_anndata_support()`` checks both ``anndata``
and ``delayedarray``. For Parquet, use ``_export.ensure_parquet_engine()``
so pandas applies its engine setting and version checks.


Ruff exceptions
~~~~~~~~~~~~~~~

The Ruff configuration in ``pyproject.toml`` selects all stable rules
applicable under the Google docstring convention. Preview rules remain off
while Ruff develops them. Under ``per-file-ignores``, the package root
is exempt from ``ICN003`` so it can re-export individual names from
submodules. The release scripts are standalone programs, so they may use
``print()`` (``T201``) and need no package (``INP001``). They open only the
index URLs written in the release workflow (``S310``). The test entries
cover fixtures, mocks, assertions, and test-specific formatting. The docs
entries cover Sphinx configuration conventions. The reasons below apply to
package code.

Global ignores
^^^^^^^^^^^^^^

* ``ANN401`` (explicit ``Any``). Optional backends and dynamically loaded
  objects expose several types at the same boundary. For example,
  ``expand_sra_attributes`` accepts a pandas DataFrame or a BiocPy
  experiment, and AnnData metadata can contain heterogeneous values.
  ``Any`` describes those dynamic inputs where a narrower type would
  misstate what the code accepts.
* ``BLE001`` (broad exception handlers). Download boundaries translate
  errors from several backends into ``DownloadError`` with the original
  cause. Optional imports can fail with ``OSError`` or other exceptions
  during initialization. ``_optional`` chains these under ``ImportError``.
  Best-effort bundle operations can skip a failed resource, and
  the CLI reports per-resource failures while processing the rest.
* ``C901`` (cyclomatic complexity). Range alignment and annotation
  selection branch on resource type, annotation coverage, and
  compatibility policies. Their branch counts reflect supported input
  cases that benefit from seeing the decision order in one place.
* ``COM812`` (missing trailing comma). Black controls trailing commas
  and wrapping. It can split an expression across lines even when its
  surrounding call fits with the last argument and closing parenthesis on
  the same line. Requiring an extra comma in those calls can force another
  layout.
* ``EM101`` (string literal in an exception). Fixed validation messages
  stay beside the condition that raises them, such as the check for
  missing RR columns. A separate name adds indirection for a one-use
  message.
* ``EM102`` (f-string in an exception). Values such as a resource URL,
  annotation code, or observed matrix shape are formatted at the point
  of failure. This keeps the condition and the reported context together.
* ``FBT001`` (positional Boolean annotation). Public functions such as
  ``compute_read_counts`` and ``transform_counts`` accept an existing
  positional ``round_to_integers`` argument. Making it keyword-only
  would break positional calls.
* ``FBT002`` (positional Boolean default). The same public rounding
  arguments default to ``True``. They remain optional so callers can
  omit the argument or pass it positionally.
* ``LOG015`` (root logger calls). The CLI configures the root logger and
  includes the logger name in its diagnostic format. The root calls
  preserve the existing ``DEBUG:root:``, ``WARNING:root:``, and
  ``ERROR:root:`` output, including diagnostics emitted by package helpers.
* ``PERF203`` (exception handler in a loop). Retry handling needs to catch
  an exception for each individual attempt, and best-effort resource
  loading needs to continue after an individual resource fails. Their
  costs are dominated by I/O, and the handler belongs with the operation
  it governs.
* ``PLC0415`` (local import). Parquet engine resolution imports
  ``pandas.io.parquet.get_engine`` when Parquet output is requested.
  This keeps the dependency on that pandas implementation detail out of
  package startup. The cache file lock imports ``msvcrt`` or ``fcntl``
  inside the corresponding platform branch. Commands in ``cli.py`` import
  ``search``, ``resource``, ``bundle``, and ``_export`` when they run,
  because these modules load pandas and ``recount3 --version``, ``--help``,
  and usage errors do not need it.
* ``PLR0912`` (branch count). Functions such as ``R3Resource.load`` and
  ``available_samples`` dispatch on file formats, source, and available
  metadata. Keeping dispatch branches together makes the priority and
  fallbacks visible.
* ``PLR0913`` (argument count). Public discovery and experiment-building
  methods expose independent choices such as organism, project, annotation,
  genomic unit, and join policy. Most of the wider signatures use named
  arguments, which keep those controls visible at the call site.
* ``PLR0915`` (statement count). CLI parser setup and experiment assembly
  keep related configuration, validation, and construction steps in
  execution order. A fixed statement threshold would split those sequences
  even when the helper would have no other caller.
* ``PLR2004`` (literal comparisons). Small values can directly express
  data invariants. For example, a count matrix has two dimensions and a
  paired-end read-length ratio of two has a domain-specific meaning
  explained in the surrounding code.
* ``SIM117`` (nested context managers). Separate blocks make the resource
  lifetimes clear when one context depends on another. For example,
  the shared cache acquires the R-compatible lock before accessing the SQLite
  registry, and archive copying opens a member through an open archive.
* ``SLF001`` (private member access). Package modules share internal
  implementation details, such as ``R3Resource._cached_path`` and helpers
  in ``_cache`` and ``_metadata``. Those calls let the bundle and resource
  layers share cache and parsing behavior while keeping those helpers internal.
* ``TC002`` (third-party type-only imports). NumPy is a required
  dependency. Keeping its name available at runtime lets introspection
  resolve BigWig method annotations that refer to it.
* ``TC003`` (standard library type-only imports). Names such as
  ``collections.abc.Mapping`` and ``types.TracebackType`` are available
  when Sphinx or other runtime consumers resolve annotations.
* ``TRY003`` (message in a raise statement). Use the established built-in
  and recount3 exception types with context at the failure site. Many
  different validation failures use the same exception class, and the
  message tells the caller which input or resource failed.
* ``TRY004`` (use of ``ValueError`` for a type check). The count-scaling
  API raises ``ValueError`` for invalid values inside otherwise valid
  metadata containers. That includes non-numeric entries in the
  mapped-read-length column. Callers can handle malformed metadata with a
  single exception type.
* ``TRY400`` (error logging in an exception handler). The CLI reports
  expected user-facing failures such as invalid manifests, missing extras,
  and output errors with a short message. ``logging.exception`` would
  attach a traceback to those messages.

Local exceptions in package code
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The following rules are enabled. Their existing exceptions use a targeted
``noqa`` at the site that needs it.

* ``A002``. ``BigWigFile.stats`` exposes the ``type=`` keyword used by
  pyBigWig and by existing callers.
* ``ARG001``. ``_coerce_gtf_bp_length`` accepts coordinate keywords for
  call compatibility. It derives covered length from the GTF score
  because a feature's genomic span can differ from its covered bases.
* ``DTZ005``. Generated manifest filenames use local wall-clock time.
* ``PD101``. Metadata reconciliation counts distinct partner IDs within
  each sample group. A comparison against one constant value across the
  series would not detect the same conflicts.
* ``PERF102``. In ``_reindex_sparse_frame``, ``DataFrame.items()`` yields
  one sparse column at a time. Accessing ``DataFrame.values`` would
  materialize a dense array.
* ``PLR0911``. The CLI dispatcher returns each handler's exit status
  directly from its command branch.
* ``PLR0917``. ``compute_scale_factors`` retains its public positional
  signature for existing callers.
* ``PLW0603``. The fork handlers in ``_cache.py`` and ``_filesystem.py``
  use ``global`` to replace inherited locks in the child process. A thread
  that held a lock in the parent may no longer exist in the child.
* ``PYI034``. ``R3ResourceDescription.__new__`` is a factory that can
  return any registered concrete description. Its return type describes
  that factory behavior and works on Python 3.10.
* ``RUF022``. ``recount3.__all__`` is grouped by API role, then by name
  length within each group as described above.
* ``S310``. The download helper intentionally opens ``http://`` and
  ``https://`` mirror URLs as well as ``file://`` URLs for local mirrors.
* ``TRY301``. BigWig validation raises inside the handle's cleanup block
  so a wrong-format file closes the native handle before the error
  propagates.

Ruff is constrained to the audited minor release series in both the ``dev``
dependency and ``required-version``. When upgrading that series, review the
`Ruff versioning policy <https://docs.astral.sh/ruff/versioning/>`_ and audit
newly enabled rules before updating the baseline.


Documentation
~~~~~~~~~~~~~

Build the documentation with:

.. code:: bash

   python3 -m pip install -e ".[docs]"
   python3 -m sphinx -W --keep-going docs docs/_build/html

CI also treats Sphinx warnings as errors.

A change to public behaviour requires a corresponding documentation change:

* API additions are documented in their docstrings. A new public module
  additionally requires an ``automodule`` entry in ``docs/api.rst``. A module
  whose name starts with an underscore is private. If ``recount3`` exports a
  class from one, document the class there with ``autoclass`` under its public
  name, such as ``recount3.BigWigFile``, and use that name in references.
* CLI changes are reflected in ``docs/cli.rst``.
* Changes affecting installation, dependencies, or the introductory examples
  are reflected in ``README.rst`` and, where relevant, ``docs/tutorial.rst``.


Changelog
~~~~~~~~~

``CHANGELOG.rst`` follows Keep a Changelog by grouping entries by version and
type of change. In reStructuredText, underline version headings with hyphens
and category headings with tildes. Use dashes for bullets.

Add an entry under ``Unreleased`` in the appropriate category, such as
``Added``, ``Changed``, ``Fixed``, or ``Removed``. This project also uses
categories such as ``Breaking changes`` and ``Internal``. State what changed
and why it matters to a user, and note explicitly whether existing code
remains source-compatible.

List released versions newest first with headings in the form
``<version> (<YYYY-MM-DD>)``. Leave released sections as published.


TODO
~~~~

Follow the `Changelog`_ structure, category conventions, and markup in
``TODO.rst``. Use forward-looking wording wherever the changelog uses past
tense. For example, use ``Add`` where the changelog uses ``Added``. Begin each
TODO entry with an imperative verb.

Use undated target versions such as ``1.5.0`` in the TODO and list the nearest
release first. Keep items without a target release under ``Unscheduled`` at
the end.


Commit messages
~~~~~~~~~~~~~~~

Commits follow the Conventional Commits format:

.. code:: text

   type(scope): imperative summary

   Body explaining the motivation and the consequences of the change.

   Closes #123

Types in use are ``feat``, ``fix``, ``docs``, ``test``, ``refactor``,
``style``, ``build``, and ``chore``. The scope names the affected module or
area, for example ``fix(bundle):``. Keep the summary in the imperative mood and
at or under 72 characters. Reference the issue the commit resolves.


Pull requests
~~~~~~~~~~~~~

1. Branch from ``main``.
2. Confine the branch to one logical change. Submit unrelated changes
   separately.
3. Ensure the full suite passes, coverage remains at 100 percent, the code is
   Black-formatted, ``python -m ruff check .`` passes, and the documentation
   builds.
4. Update ``CHANGELOG.rst``.
5. Open the pull request against ``main``, describing the change, its
   motivation, and any change in public behaviour. Link the relevant issue.

CI runs Ruff in a dedicated job, builds the documentation with warnings as
errors, runs the docstring examples, and runs the suite across the supported
Python versions on Linux, macOS, and Windows. It enforces the coverage
threshold on Python 3.14, the newest version on which every extra installs.
Another job tests the lowest version that ``pyproject.toml`` allows for each
dependency on Python 3.10. Raise the bound there when the code starts to need
a newer release. CI also builds the wheel and the source distribution and
tests both as installed packages. All checks must pass before review concludes.


Releases
~~~~~~~~

Releases are prepared by the maintainers. The package follows semantic
versioning. The procedure is:

1. Set the new version in ``src/recount3/version.py`` (``__version__``),
   ``tests/test_version.py`` (the expected version), and ``CITATION.cff``
   (``version``, with ``date-released`` set to the release date).
2. Retitle the ``Unreleased`` section of ``CHANGELOG.rst`` as
   ``<version> (<YYYY-MM-DD>)``.
3. Run ``python3 .github/scripts/check_release.py v<version>``. It reports any
   disagreement between the tag, ``version.py``, ``CITATION.cff``, and the
   dated changelog section.
4. Publish a GitHub release tagged ``v<version>``.

The release workflow repeats the check in step 3 and stops before any upload
if it fails. It then builds the wheel and source distribution and runs the
suite against each of them. The same files are published to TestPyPI, tested
from there, published to PyPI, and tested again. After each upload,
``check_index_files.py`` compares the SHA-256 hashes on the index with those
of the built files. The tests take only recount3 itself from TestPyPI and all
dependencies from PyPI. Finally, the workflow replaces the documentation on
GitHub Pages, so pages that no longer exist are removed.

If a job fails after an upload, use *Re-run failed jobs*. Re-running all jobs
builds new files, which differ from the ones already uploaded, and the hash
comparison fails.


License
~~~~~~~

The package is distributed under The Clear BSD License with an additional
citation clause; see ``LICENSE``. Submitting a contribution constitutes
agreement that it is licensed under those terms.
