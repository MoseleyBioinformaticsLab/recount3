TODO
====

1.5.0
-----

Change
~~~~~~

- Improve CLI diagnostics with actionable errors, manifest paths and line
  numbers, consistent exit codes, and tracebacks under ``--verbose``. Report
  readable download progress on stderr while preserving stdout formats.
- Convert the README dependency explanations into a table.
- Remove duplication of dependency information across README sections where
  practical, keeping one canonical table and cross-referencing it from the
  other sections.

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
