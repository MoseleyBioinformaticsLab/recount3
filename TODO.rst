TODO
====

1.5.0
-----

Internal
~~~~~~~~

- Review repeated definitions and guidance across the code and documentation.
  Where practical, keep a single source of truth and reuse or link to it at
  each reference, as the README and tutorial do with the dependency table.
- Deduplicate the test suite wherever practical. Share fixtures and helpers
  for repeated setup, test data, and assertions, and parameterize equivalent
  cases while preserving coverage and keeping each case easy to understand.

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
