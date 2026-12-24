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

"""Tests of the scripts that the release workflow runs."""

from __future__ import annotations

import hashlib
import importlib.util
import io
import json
import pathlib
import types
from typing import Any
import urllib.error

import pytest

_REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
_SCRIPTS_DIR = _REPO_ROOT / ".github" / "scripts"

pytestmark = pytest.mark.skipif(
    not _SCRIPTS_DIR.is_dir(),
    reason="The source distribution does not include the release scripts.",
)


def _load_script(name: str) -> types.ModuleType:
    """Import a workflow script, which is not part of the package."""
    spec = importlib.util.spec_from_file_location(
        name, _SCRIPTS_DIR / f"{name}.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TestCheckRelease:
    @staticmethod
    def _repository(
        root: pathlib.Path,
        *,
        version: str = "1.5.0",
        cited: str = "1.5.0",
        date_released: str = "2027-01-15",
        heading: str = "1.5.0 (2027-01-15)",
    ) -> pathlib.Path:
        """Write the files that record a release and return their root."""
        package = root / "src" / "recount3"
        package.mkdir(parents=True)
        (package / "version.py").write_text(
            f'__version__: str = "{version}"\n', encoding="utf-8"
        )
        (root / "CITATION.cff").write_text(
            f"cff-version: 1.2.0\nversion: {cited}\n"
            f"date-released: {date_released}\n",
            encoding="utf-8",
        )
        (root / "CHANGELOG.rst").write_text(
            f"Changelog\n=========\n\n{heading}\n{'-' * len(heading)}\n",
            encoding="utf-8",
        )
        return root

    @pytest.mark.parametrize("tag", ["v1.5.0", "1.5.0"])
    def test_a_consistent_release_passes(
        self, tag: str, tmp_path: pathlib.Path
    ) -> None:
        script = _load_script("check_release")
        assert script.release_problems(tag, self._repository(tmp_path)) == []

    @pytest.mark.parametrize(
        "files, message",
        [
            pytest.param(
                {"version": "1.4.0"},
                "version.py has version 1.4.0, not 1.5.0",
                id="package",
            ),
            pytest.param(
                {"cited": "1.4.0"},
                "CITATION.cff has version 1.4.0, not 1.5.0",
                id="citation",
            ),
            pytest.param(
                {"heading": "Unreleased"},
                "no dated section for 1.5.0",
                id="unreleased",
            ),
            pytest.param(
                {"heading": "1.5.0"}, "no dated section for 1.5.0", id="undated"
            ),
            pytest.param(
                {"heading": "1.5.0 (2027-13-01)"},
                "invalid release date: 2027-13-01",
                id="invalid-date",
            ),
            pytest.param(
                {"date_released": "2026-11-27"},
                "date-released 2026-11-27, but CHANGELOG.rst dates the "
                "release 2027-01-15",
                id="date",
            ),
        ],
    )
    def test_a_mismatch_is_reported(
        self, files: dict[str, str], message: str, tmp_path: pathlib.Path
    ) -> None:
        script = _load_script("check_release")
        problems = script.release_problems(
            "v1.5.0", self._repository(tmp_path, **files)
        )
        assert len(problems) == 1
        assert message in problems[0]

    def test_a_problem_stops_the_workflow(
        self,
        tmp_path: pathlib.Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        script = _load_script("check_release")
        monkeypatch.chdir(self._repository(tmp_path))
        monkeypatch.setattr("sys.argv", ["check_release.py", "v1.5.0"])
        assert script.main() == 0
        monkeypatch.setattr("sys.argv", ["check_release.py", "v1.6.0"])
        assert script.main() == 1
        assert (
            "::error::CITATION.cff has version 1.5.0" in capsys.readouterr().out
        )

    def test_the_current_version_files_can_be_read(self) -> None:
        """Changing how a file states its version must not break the check."""
        script = _load_script("check_release")
        problems = script.release_problems("v0.0.0", _REPO_ROOT)
        assert "None" not in " ".join(problems)


class TestCheckIndexFiles:
    WHEEL = "recount3-1.5.0-py3-none-any.whl"
    SDIST = "recount3-1.5.0.tar.gz"

    @pytest.fixture
    def script(self, monkeypatch: pytest.MonkeyPatch) -> types.ModuleType:
        """Return the script with a wait that ends without sleeping."""
        script = _load_script("check_index_files")
        monkeypatch.setattr(script.time, "sleep", lambda seconds: None)
        return script

    @pytest.fixture
    def dist(self, tmp_path: pathlib.Path) -> pathlib.Path:
        (tmp_path / self.WHEEL).write_bytes(b"wheel")
        (tmp_path / self.SDIST).write_bytes(b"sdist")
        return tmp_path

    @staticmethod
    def _run(
        script: types.ModuleType,
        monkeypatch: pytest.MonkeyPatch,
        dist: pathlib.Path,
        answers: list[Any],
    ) -> int:
        """Run the script against an index that gives these answers in turn."""
        remaining = iter(answers)

        def served_files(index_url: str, version: str) -> dict[str, str]:
            answer = next(remaining)
            if isinstance(answer, Exception):
                raise answer
            return answer

        monkeypatch.setattr(script, "served_files", served_files)
        monkeypatch.setattr(
            "sys.argv",
            ["check_index_files.py", "https://i.example/", "1.5.0", str(dist)],
        )
        return script.main()

    def test_only_the_released_versions_files_are_read(
        self, script: types.ModuleType, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        names = [
            self.WHEEL,
            self.SDIST,
            "recount3-1.5.0.1-py3-none-any.whl",
            "recount3-1.4.0.tar.gz",
        ]
        page = {
            "files": [
                {"filename": name, "hashes": {"sha256": name[::-1]}}
                for name in names
            ]
        }

        def urlopen(request: Any, timeout: float) -> io.BytesIO:
            assert request.full_url == "https://i.example/simple/recount3/"
            return io.BytesIO(json.dumps(page).encode())

        monkeypatch.setattr(script.urllib.request, "urlopen", urlopen)
        served = script.served_files("https://i.example/simple/", "1.5.0")
        assert served == {name: name[::-1] for name in names[:2]}

    @pytest.mark.parametrize("code", [404, 503])
    def test_an_unknown_package_is_not_listed_yet(
        self,
        code: int,
        script: types.ModuleType,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        def urlopen(request: Any, timeout: float) -> None:
            raise urllib.error.HTTPError(request.full_url, code, "", {}, None)

        monkeypatch.setattr(script.urllib.request, "urlopen", urlopen)
        if code == 404:
            assert script.served_files("https://i.example/", "1.5.0") == {}
        else:
            with pytest.raises(urllib.error.HTTPError):
                script.served_files("https://i.example/", "1.5.0")

    def test_waits_until_every_file_is_listed(
        self,
        script: types.ModuleType,
        dist: pathlib.Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        built = script.built_files(dist)
        assert built[self.WHEEL] == hashlib.sha256(b"wheel").hexdigest()
        partial = {self.WHEEL: built[self.WHEEL]}
        answers = [{}, OSError("timed out"), partial, built]
        assert self._run(script, monkeypatch, dist, answers) == 0

    @pytest.mark.parametrize(
        "name, message",
        [
            pytest.param(SDIST, "differs from the file built", id="changed"),
            pytest.param(
                "recount3-1.5.0-py2-none-any.whl", "was not built", id="extra"
            ),
        ],
    )
    def test_other_contents_fail_at_once(
        self,
        name: str,
        message: str,
        script: types.ModuleType,
        dist: pathlib.Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        served = {**script.built_files(dist), name: "0" * 64}
        assert self._run(script, monkeypatch, dist, [served]) == 1
        assert f"::error::https://i.example/: {name} {message}" in (
            capsys.readouterr().out
        )

    def test_gives_up_when_files_stay_missing(
        self,
        script: types.ModuleType,
        dist: pathlib.Path,
        monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str],
    ) -> None:
        monkeypatch.setattr(script, "_TIMEOUT_SECONDS", 0)
        assert self._run(script, monkeypatch, dist, [{}]) == 1
        assert f"not listed yet: [{self.WHEEL!r}" in capsys.readouterr().out
