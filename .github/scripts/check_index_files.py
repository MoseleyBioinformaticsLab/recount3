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

"""Check that a package index serves exactly the files that were built.

The release workflow runs it after publishing to TestPyPI and to PyPI. Both
are compared with the same local files, so they also match each other::

    python3 .github/scripts/check_index_files.py \
        https://test.pypi.org/simple/ 1.5.0 dist
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import time
import urllib.error
import urllib.request

_TIMEOUT_SECONDS = 15 * 60
_RETRY_SECONDS = 30


def built_files(directory: pathlib.Path) -> dict[str, str]:
    """Hash the distributions in a directory.

    Args:
        directory: Directory with the built wheel and source distribution.

    Returns:
        The SHA-256 hex digest of each file by name.
    """
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (*directory.glob("*.whl"), *directory.glob("*.tar.gz"))
    }


def served_files(index_url: str, version: str) -> dict[str, str]:
    """Read the files that an index lists for one version of recount3.

    Args:
        index_url: Simple index URL.
        version: Released version.

    Returns:
        The SHA-256 hex digest of each listed file by name. Empty if the index
        does not know the package.

    Raises:
        OSError: If the index cannot be reached or reports another error.
    """
    request = urllib.request.Request(
        f"{index_url.rstrip('/')}/recount3/",
        headers={
            "Accept": "application/vnd.pypi.simple.v1+json",
            "Cache-Control": "no-cache",
        },
    )
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            files = json.load(response)["files"]
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return {}
        raise
    names = (f"recount3-{version}-", f"recount3-{version}.tar.gz")
    return {
        entry["filename"]: entry["hashes"].get("sha256", "")
        for entry in files
        if entry["filename"].startswith(names)
    }


def mismatches(built: dict[str, str], served: dict[str, str]) -> list[str]:
    """Describe every served file that differs from the built ones.

    Args:
        built: Digests by file name from :func:`built_files`.
        served: Digests by file name from :func:`served_files`.

    Returns:
        One message per file that was not built or has other contents.
    """
    return [
        (
            f"{name} was not built by this workflow run."
            if name not in built
            else f"{name} differs from the file built by this workflow run."
        )
        for name, digest in served.items()
        if built.get(name) != digest
    ]


def main() -> int:
    """Compare an index with the built files, waiting for it to list them.

    Returns:
        0 if the index serves exactly the built files, otherwise 1.
    """
    if len(sys.argv) != 4:
        sys.exit("usage: check_index_files.py INDEX_URL VERSION DIRECTORY")
    index_url, version, directory = sys.argv[1:]
    built = built_files(pathlib.Path(directory))
    if not built:
        sys.exit(f"No distributions in {directory}.")
    deadline = time.monotonic() + _TIMEOUT_SECONDS
    while True:
        try:
            served = served_files(index_url, version)
            reason = "not listed yet"
        except OSError as exc:
            served = {}
            reason = f"index could not be read ({exc})"
        problems = mismatches(built, served)
        for problem in problems:
            print(f"::error::{index_url}: {problem}")
        if problems:
            return 1
        missing = sorted(built.keys() - served.keys())
        if not missing:
            print(f"{index_url} serves the built files: {sorted(built)}")
            return 0
        if time.monotonic() + _RETRY_SECONDS > deadline:
            print(f"::error::{index_url}: {reason}: {missing}")
            return 1
        print(f"{reason}: {missing}; checking again.", flush=True)
        time.sleep(_RETRY_SECONDS)


if __name__ == "__main__":
    sys.exit(main())
