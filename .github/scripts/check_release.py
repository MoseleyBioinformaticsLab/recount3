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

"""Check that a release tag agrees with the version recorded in the package.

Run it from the repository root before tagging a release::

    python3 .github/scripts/check_release.py v1.5.0

The release workflow runs it before it builds or uploads anything.
"""

from __future__ import annotations

import datetime
import pathlib
import re
import sys


def _find(pattern: str, path: pathlib.Path) -> str | None:
    """Return the first group of the first match in a text file.

    Args:
        pattern: Regular expression in which ``^`` and ``$`` match at lines.
        path: UTF-8 file to search.

    Returns:
        The matched text, or None if nothing matches.
    """
    match = re.search(pattern, path.read_text(encoding="utf-8"), re.MULTILINE)
    return match.group(1) if match else None


def release_problems(tag: str, root: pathlib.Path) -> list[str]:
    """List the reasons a tag must not be released.

    Args:
        tag: Release tag, with or without the leading ``v``.
        root: Repository root.

    Returns:
        One message per problem, or an empty list if the package version,
        ``CITATION.cff``, and a dated changelog section match the tag.
    """
    released = tag.removeprefix("v")
    problems = []
    for name, pattern in (
        ("src/recount3/version.py", r'^__version__\b.*= "([^"]+)"$'),
        ("CITATION.cff", r"^version: (\S+)$"),
    ):
        found = _find(pattern, root / name)
        if found != released:
            problems.append(f"{name} has version {found}, not {released}.")

    date = _find(
        rf"^{re.escape(released)} \((.+)\)\n-+$", root / "CHANGELOG.rst"
    )
    if date is None:
        problems.append(f"CHANGELOG.rst has no dated section for {released}.")
        return problems
    try:
        datetime.date.fromisoformat(date)
    except ValueError:
        problems.append(f"CHANGELOG.rst has an invalid release date: {date}.")
        return problems
    cited = _find(r"^date-released: (\S+)$", root / "CITATION.cff")
    if cited != date:
        problems.append(
            f"CITATION.cff has date-released {cited}, but CHANGELOG.rst "
            f"dates the release {date}."
        )
    return problems


def main() -> int:
    """Check the tag given on the command line.

    Returns:
        0 if the tag can be released, otherwise 1.
    """
    if len(sys.argv) != 2:
        sys.exit("usage: check_release.py TAG")
    tag = sys.argv[1]
    problems = release_problems(tag, pathlib.Path.cwd())
    for problem in problems:
        print(f"::error::{problem}")
    if not problems:
        print(f"{tag} matches the package version, citation, and changelog.")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
