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

from __future__ import annotations

import dataclasses
import os
import pathlib

import pytest

from recount3 import _cache
from recount3 import config as r3_config
from recount3 import errors

_BASE_URL = "https://example.org/recount3/"
_REGISTRY_URL = "https://example.org/a.gz"


def _minimal_cfg(tmp_path: pathlib.Path) -> r3_config.Config:
    """Return a minimal :class:`Config` with a temporary cache directory."""
    return r3_config.Config(
        base_url=_BASE_URL,
        timeout=30,
        insecure_ssl=False,
        max_retries=3,
        user_agent="test-agent/1.0",
        cache_dir=tmp_path / "cache",
        cache_disabled=False,
    )


def _registry_cfg(tmp_path: pathlib.Path) -> r3_config.Config:
    """Return a minimal :class:`Config` using the optional registry backend."""
    return r3_config.Config(
        base_url=_BASE_URL,
        timeout=30,
        insecure_ssl=False,
        max_retries=3,
        user_agent="test-agent/1.0",
        cache_dir=tmp_path / "cache",
        cache_disabled=False,
        cache_backend="pybiocfilecache",
    )


def _register_payload(
    cfg: r3_config.Config, url: str, name: str
) -> pathlib.Path:
    """Write a payload into the cache and register it the way recount3 does."""
    pybiocfilecache = pytest.importorskip("pybiocfilecache")
    cfg.cache_dir.mkdir(parents=True, exist_ok=True)
    payload = cfg.cache_dir / name
    payload.write_bytes(b"payload")
    with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
        cache.add(rname=url, fpath=payload, rtype="local", action="asis")
    return payload.resolve()


_DATABASE_NAMES = (
    "BiocFileCache.sqlite",
    "BiocFileCache.sqlite-wal",
    "BiocFileCache.sqlite-shm",
    "BiocFileCache.sqlite.LOCK",
)


class TestConfig:
    """Unit tests for the :class:`Config` frozen dataclass."""

    def test_construction_with_all_fields(self, tmp_path: pathlib.Path) -> None:
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=60,
            insecure_ssl=True,
            max_retries=5,
            user_agent="ua/2.0",
            cache_dir=tmp_path,
            cache_disabled=True,
            chunk_size=512,
        )
        assert cfg.base_url == _BASE_URL
        assert cfg.timeout == 60
        assert cfg.insecure_ssl is True
        assert cfg.max_retries == 5
        assert cfg.user_agent == "ua/2.0"
        assert cfg.cache_dir == tmp_path
        assert cfg.cache_disabled is True
        assert cfg.chunk_size == 512

    @pytest.mark.parametrize(
        ("field", "env", "value"),
        [
            ("timeout", "RECOUNT3_HTTP_TIMEOUT", 0),
            ("max_retries", "RECOUNT3_MAX_RETRIES", -1),
            ("chunk_size", "RECOUNT3_CHUNK_SIZE", 0),
            ("chunk_size", "RECOUNT3_CHUNK_SIZE", -1),
        ],
    )
    def test_numeric_limits(self, cfg, monkeypatch, field, env, value):
        with pytest.raises(errors.ConfigurationError, match=field):
            dataclasses.replace(cfg, **{field: value})
        monkeypatch.setenv(env, str(value))
        with pytest.raises(errors.ConfigurationError, match=env):
            r3_config.default_config()
        assert not cfg.cache_dir.exists()

    def test_explicit_values_override_environment_before_parsing(
        self, monkeypatch, tmp_path
    ):
        for variable in ("HTTP_TIMEOUT", "MAX_RETRIES", "CHUNK_SIZE"):
            monkeypatch.setenv(f"RECOUNT3_{variable}", "bad")
        monkeypatch.setenv("RECOUNT3_INSECURE_SSL", "1")
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(tmp_path / "other"))
        monkeypatch.setenv("RECOUNT3_CACHE_DISABLE", "1")
        cfg = r3_config.default_config(
            base_url="https://example.org/test",
            cache_dir=tmp_path,
            timeout=1,
            max_retries=0,
            cache_disabled=False,
            chunk_size=1,
            insecure_ssl=False,
        )
        assert cfg.base_url == "https://example.org/test/"
        assert cfg.cache_dir == tmp_path
        assert (cfg.timeout, cfg.max_retries, cfg.chunk_size) == (1, 0, 1)
        assert cfg.insecure_ssl is False
        assert cfg.cache_disabled is False

    def test_chunk_size_default(self, tmp_path: pathlib.Path) -> None:
        """chunk_size should default to _DEFAULT_CHUNK_SIZE (1 MiB)."""
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua/1.0",
            cache_dir=tmp_path,
            cache_disabled=False,
        )
        assert cfg.chunk_size == r3_config._DEFAULT_CHUNK_SIZE
        assert r3_config._DEFAULT_CHUNK_SIZE == 1024 * 1024

    def test_frozen_raises_on_mutation(self, tmp_path: pathlib.Path) -> None:
        """Mutating a frozen dataclass field must raise FrozenInstanceError."""
        cfg = _minimal_cfg(tmp_path)
        with pytest.raises(Exception):
            cfg.timeout = 999  # type: ignore[misc]

    def test_equality(self, tmp_path: pathlib.Path) -> None:
        """Two Config objects with the same field values must compare equal."""
        cfg_a = _minimal_cfg(tmp_path)
        cfg_b = _minimal_cfg(tmp_path)
        assert cfg_a == cfg_b

    def test_inequality(self, tmp_path: pathlib.Path) -> None:
        """Two Config objects that differ in any field must compare unequal."""
        cfg_a = _minimal_cfg(tmp_path)
        cfg_b = r3_config.Config(
            base_url=_BASE_URL,
            timeout=999,
            insecure_ssl=False,
            max_retries=3,
            user_agent="test-agent/1.0",
            cache_dir=tmp_path / "cache",
            cache_disabled=False,
        )
        assert cfg_a != cfg_b

    def test_hashable(self, tmp_path: pathlib.Path) -> None:
        """Frozen dataclasses are hashable; Config must be usable as a dict key."""
        cfg = _minimal_cfg(tmp_path)
        mapping = {cfg: "value"}
        assert mapping[cfg] == "value"

    def test_repr_contains_field_values(self, tmp_path: pathlib.Path) -> None:
        """repr() should mention the class name and at least one field value."""
        cfg = _minimal_cfg(tmp_path)
        r = repr(cfg)
        assert "Config" in r
        assert str(cfg.timeout) in r

    def test_cache_backend_defaults_to_filesystem(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Omitting the backend keeps the dependency-free filesystem cache."""
        assert _minimal_cfg(tmp_path).cache_backend == "filesystem"

    def test_unknown_cache_backend_raises_value_error(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An unsupported backend is rejected before any I/O happens."""
        with pytest.raises(ValueError, match="Unknown cache backend"):
            r3_config.Config(
                base_url=_BASE_URL,
                timeout=30,
                insecure_ssl=False,
                max_retries=3,
                user_agent="ua",
                cache_dir=tmp_path / "cache",
                cache_disabled=False,
                cache_backend="invalid",
            )

    def test_slots_no_dict(self, tmp_path: pathlib.Path) -> None:
        """A slotted dataclass must not have __dict__."""
        cfg = _minimal_cfg(tmp_path)
        assert not hasattr(cfg, "__dict__")


class TestDefaultConfig:
    @pytest.mark.parametrize(
        "platform, r_root, xdg_root, suffix",
        [
            ("linux", "", "", ".cache/R/recount3"),
            ("darwin", "", "", "Library/Caches/org.R-project.R/R/recount3"),
            ("win32", "", "", "local/R/cache/R/recount3"),
            ("linux", "r-cache", "xdg-cache", "r-cache/R/recount3"),
            ("darwin", "", "xdg-cache", "xdg-cache/R/recount3"),
            ("win32", "r-cache", "", "r-cache/R/recount3"),
        ],
    )
    def test_shared_cache_matches_r_directory_rules(
        self, monkeypatch, tmp_path, platform, r_root, xdg_root, suffix
    ):
        """Select R's platform default, honoring its environment precedence."""
        monkeypatch.delenv("RECOUNT3_CACHE_DIR", raising=False)
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "pybiocfilecache")
        monkeypatch.setenv(
            "R_USER_CACHE_DIR", str(tmp_path / r_root) if r_root else ""
        )
        monkeypatch.setenv(
            "XDG_CACHE_HOME", str(tmp_path / xdg_root) if xdg_root else ""
        )
        monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
        monkeypatch.setattr("recount3.config.sys.platform", platform)
        monkeypatch.setattr(
            pathlib.Path, "home", classmethod(lambda cls: tmp_path)
        )
        cfg = r3_config.default_config()
        assert cfg.cache_dir == tmp_path / suffix
        assert not cfg.cache_dir.exists()

    @pytest.mark.parametrize("backend", ["filesystem", "pybiocfilecache"])
    def test_explicit_directory_wins_for_either_backend(
        self, monkeypatch, tmp_path, backend
    ):
        """Backend selection never replaces an explicit cache directory."""
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(tmp_path / "explicit"))
        monkeypatch.setenv("R_USER_CACHE_DIR", str(tmp_path / "r-cache"))
        cfg = r3_config.default_config(cache_backend=backend)
        assert cfg.cache_dir == tmp_path / "explicit"
        assert cfg.cache_backend == backend

    def test_backend_argument_overrides_environment(self, monkeypatch):
        """Select the backend before resolving its default directory."""
        monkeypatch.delenv("RECOUNT3_CACHE_DIR", raising=False)
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "invalid")
        monkeypatch.setenv("R_USER_CACHE_DIR", "/shared")
        cfg = r3_config.default_config(cache_backend="pybiocfilecache")
        assert cfg.cache_dir == pathlib.Path("/shared/R/recount3")
        native = r3_config.default_config(cache_backend="filesystem")
        assert native.cache_dir == pathlib.Path.home() / ".cache/recount3/files"

    def test_url_absent_uses_builtin_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """When RECOUNT3_URL is absent, the hard-coded duffel URL is used."""
        monkeypatch.delenv("RECOUNT3_URL", raising=False)
        cfg = r3_config.default_config()
        assert cfg.base_url == "http://duffel.rail.bio/recount3/"

    @pytest.mark.parametrize(
        "suffix",
        [
            pytest.param("", id="no-trailing-slash"),
            pytest.param("/", id="one-trailing-slash"),
            pytest.param("///", id="multiple-trailing-slashes"),
        ],
    )
    def test_url_normalizes_trailing_slashes(
        self, monkeypatch: pytest.MonkeyPatch, suffix: str
    ) -> None:
        monkeypatch.setenv(
            "RECOUNT3_URL", "https://mirror.example.com/r3" + suffix
        )
        assert (
            r3_config.default_config().base_url
            == "https://mirror.example.com/r3/"
        )

    def test_cache_dir_absent_uses_home_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """When RECOUNT3_CACHE_DIR is absent, a ~/.cache/recount3/files path is used."""
        monkeypatch.delenv("RECOUNT3_CACHE_DIR", raising=False)
        cfg = r3_config.default_config()
        expected = (
            pathlib.Path(os.path.expanduser("~"))
            / ".cache"
            / "recount3"
            / "files"
        )
        assert cfg.cache_dir == expected

    def test_cache_dir_present(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
    ) -> None:
        """When RECOUNT3_CACHE_DIR is set, that path is used."""
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(tmp_path / "my_cache"))
        cfg = r3_config.default_config()
        assert cfg.cache_dir == tmp_path / "my_cache"

    def test_timeout_absent_defaults_to_60(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_HTTP_TIMEOUT", raising=False)
        cfg = r3_config.default_config()
        assert cfg.timeout == 60

    def test_timeout_present(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("RECOUNT3_HTTP_TIMEOUT", "120")
        cfg = r3_config.default_config()
        assert cfg.timeout == 120

    def test_timeout_is_int(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """timeout must be an int, not a string."""
        monkeypatch.setenv("RECOUNT3_HTTP_TIMEOUT", "45")
        cfg = r3_config.default_config()
        assert isinstance(cfg.timeout, int)
        assert cfg.timeout == 45

    def test_insecure_ssl_absent_is_false(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_INSECURE_SSL", raising=False)
        cfg = r3_config.default_config()
        assert cfg.insecure_ssl is False

    def test_insecure_ssl_set_to_1_is_true(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("RECOUNT3_INSECURE_SSL", "1")
        cfg = r3_config.default_config()
        assert cfg.insecure_ssl is True

    def test_insecure_ssl_set_to_non_1_is_false(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Any value other than "1" (e.g., "true", "yes", "0") must be False."""
        for value in ("0", "true", "yes", "True", ""):
            monkeypatch.setenv("RECOUNT3_INSECURE_SSL", value)
            cfg = r3_config.default_config()
            assert cfg.insecure_ssl is False, f"Expected False for {value!r}"

    def test_max_retries_absent_defaults_to_3(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_MAX_RETRIES", raising=False)
        cfg = r3_config.default_config()
        assert cfg.max_retries == 3

    def test_max_retries_present(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("RECOUNT3_MAX_RETRIES", "10")
        cfg = r3_config.default_config()
        assert cfg.max_retries == 10

    def test_max_retries_is_int(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("RECOUNT3_MAX_RETRIES", "7")
        cfg = r3_config.default_config()
        assert isinstance(cfg.max_retries, int)

    def test_user_agent_absent_uses_package_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_USER_AGENT", raising=False)
        cfg = r3_config.default_config()
        assert "recount3" in cfg.user_agent.lower()
        assert cfg.user_agent.startswith("recount3-python/")

    def test_user_agent_present_non_empty(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("RECOUNT3_USER_AGENT", "MyApp/3.1")
        cfg = r3_config.default_config()
        assert cfg.user_agent == "MyApp/3.1"

    def test_user_agent_empty_string_falls_back_to_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """An empty-string RECOUNT3_USER_AGENT must fall back to the package default.

        The expression ``os.environ.get("RECOUNT3_USER_AGENT") or <default>``
        treats the empty string as falsy, so the package default is used.
        """
        monkeypatch.setenv("RECOUNT3_USER_AGENT", "")
        cfg = r3_config.default_config()
        assert cfg.user_agent.startswith("recount3-python/")

    def test_cache_disable_absent_is_false(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_CACHE_DISABLE", raising=False)
        cfg = r3_config.default_config()
        assert cfg.cache_disabled is False

    def test_cache_disable_set_to_1_is_true(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("RECOUNT3_CACHE_DISABLE", "1")
        cfg = r3_config.default_config()
        assert cfg.cache_disabled is True

    def test_cache_disable_set_to_non_1_is_false(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        for value in ("0", "true", "yes", ""):
            monkeypatch.setenv("RECOUNT3_CACHE_DISABLE", value)
            cfg = r3_config.default_config()
            assert cfg.cache_disabled is False, f"Expected False for {value!r}"

    def test_chunk_size_absent_uses_constant_default(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_CHUNK_SIZE", raising=False)
        cfg = r3_config.default_config()
        assert cfg.chunk_size == r3_config._DEFAULT_CHUNK_SIZE

    def test_chunk_size_present(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("RECOUNT3_CHUNK_SIZE", "65536")
        cfg = r3_config.default_config()
        assert cfg.chunk_size == 65536

    def test_chunk_size_is_int(self, monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setenv("RECOUNT3_CHUNK_SIZE", "32768")
        cfg = r3_config.default_config()
        assert isinstance(cfg.chunk_size, int)

    def test_all_env_vars_set(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
    ) -> None:
        """Setting every env var should produce a fully customised Config."""
        monkeypatch.setenv("RECOUNT3_URL", "https://custom.example.com/r3")
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(tmp_path / "custom"))
        monkeypatch.setenv("RECOUNT3_HTTP_TIMEOUT", "99")
        monkeypatch.setenv("RECOUNT3_INSECURE_SSL", "1")
        monkeypatch.setenv("RECOUNT3_MAX_RETRIES", "7")
        monkeypatch.setenv("RECOUNT3_USER_AGENT", "CustomBot/9")
        monkeypatch.setenv("RECOUNT3_CACHE_DISABLE", "1")
        monkeypatch.setenv("RECOUNT3_CHUNK_SIZE", "8192")
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "pybiocfilecache")

        cfg = r3_config.default_config()

        assert cfg.base_url == "https://custom.example.com/r3/"
        assert cfg.cache_dir == tmp_path / "custom"
        assert cfg.timeout == 99
        assert cfg.insecure_ssl is True
        assert cfg.max_retries == 7
        assert cfg.user_agent == "CustomBot/9"
        assert cfg.cache_disabled is True
        assert cfg.chunk_size == 8192
        assert cfg.cache_backend == "pybiocfilecache"

    def test_cache_backend_absent_defaults_to_filesystem(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("RECOUNT3_CACHE_BACKEND", raising=False)
        assert r3_config.default_config().cache_backend == "filesystem"

    def test_cache_backend_present(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "pybiocfilecache")
        assert r3_config.default_config().cache_backend == "pybiocfilecache"

    @pytest.mark.parametrize(
        "setting",
        [
            "RECOUNT3_HTTP_TIMEOUT",
            "RECOUNT3_MAX_RETRIES",
            "RECOUNT3_CHUNK_SIZE",
        ],
    )
    def test_invalid_env_integer_is_configuration_error(
        self, setting, monkeypatch
    ):
        monkeypatch.setenv(setting, "invalid")
        with pytest.raises(errors.ConfigurationError, match=setting) as raised:
            r3_config.default_config()
        assert isinstance(raised.value, ValueError)
        assert isinstance(raised.value.__cause__, ValueError)

    def test_cache_backend_unknown_value_raises(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setenv("RECOUNT3_CACHE_BACKEND", "invalid")
        with pytest.raises(
            errors.ConfigurationError, match="Unknown cache backend"
        ):
            r3_config.default_config()

    def test_returns_config_instance(self) -> None:
        cfg = r3_config.default_config()
        assert isinstance(cfg, r3_config.Config)


class TestRecount3Cache:

    def test_with_explicit_config_returns_cache_dir(
        self, tmp_path: pathlib.Path
    ) -> None:
        cfg = _minimal_cfg(tmp_path)
        result = r3_config.recount3_cache(config=cfg)
        assert result == cfg.cache_dir
        assert result.is_dir()

    def test_with_no_config_uses_default(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
    ) -> None:
        """Passing config=None falls back to default_config()."""
        monkeypatch.setenv(
            "RECOUNT3_CACHE_DIR", str(tmp_path / "default_cache")
        )
        result = r3_config.recount3_cache(config=None)
        assert result == tmp_path / "default_cache"
        assert result.is_dir()

    def test_creates_cache_dir_if_missing(self, tmp_path: pathlib.Path) -> None:
        """The cache directory is created if it does not exist."""
        cache = tmp_path / "brand_new_cache"
        assert not cache.exists()
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        r3_config.recount3_cache(config=cfg)
        assert cache.is_dir()

    def test_idempotent_if_cache_dir_exists(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Calling recount3_cache when the dir already exists must not raise."""
        cfg = _minimal_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True, exist_ok=True)
        result = r3_config.recount3_cache(config=cfg)
        assert result.is_dir()


class TestRecount3CacheFiles:
    """Tests for :func:`recount3_cache_files`."""

    def test_nonexistent_cache_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When the cache directory does not exist, an empty list is returned."""
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=tmp_path / "no_such_dir",
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert result == []

    def test_inaccessible_cache_is_not_empty(
        self, tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        cfg = _minimal_cfg(tmp_path)
        stat = pathlib.Path.stat

        def denied(
            path: pathlib.Path, *, follow_symlinks: bool = True
        ) -> os.stat_result:
            if path == cfg.cache_dir:
                raise PermissionError("cache unavailable")
            return stat(path, follow_symlinks=follow_symlinks)

        monkeypatch.setattr(pathlib.Path, "stat", denied)
        with pytest.raises(PermissionError, match="cache unavailable"):
            r3_config.recount3_cache_files(cfg)
        with pytest.raises(PermissionError, match="cache unavailable"):
            r3_config.recount3_cache_rm(config=cfg)

    def test_cache_path_is_file_not_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When cache_dir is a regular file (not a directory), return []."""
        file_path = tmp_path / "i_am_a_file"
        file_path.write_text("data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=file_path,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert result == []

    def test_empty_cache_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An existing but empty cache directory returns an empty list."""
        cache = tmp_path / "cache"
        cache.mkdir()
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert result == []

    def test_returns_files_in_sorted_order(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Files are returned in sorted order regardless of insertion order."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "zzz.gz").write_bytes(b"z")
        (cache / "aaa.gz").write_bytes(b"a")
        (cache / "mmm.gz").write_bytes(b"m")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert result == sorted(result, key=str)
        assert len(result) == 3

    def test_subdirectory_files_are_included(
        self, tmp_path: pathlib.Path
    ) -> None:
        """rglob is used so files in subdirectories are also returned."""
        cache = tmp_path / "cache"
        sub = cache / "sub" / "deep"
        sub.mkdir(parents=True)
        (sub / "nested.txt").write_text("content")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert len(result) == 1
        assert result[0].name == "nested.txt"

    def test_directories_are_not_returned(self, tmp_path: pathlib.Path) -> None:
        """Directories matched by rglob are excluded; only files are returned."""
        cache = tmp_path / "cache"
        sub = cache / "subdir"
        sub.mkdir(parents=True)
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert result == []

    def test_pattern_filters_matching_files(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When pattern is provided, only matching files are returned."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "data.tsv.gz").write_bytes(b"tsv")
        (cache / "data.parquet").write_bytes(b"parquet")
        (cache / "readme.txt").write_bytes(b"readme")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg, pattern="*.gz")
        assert len(result) == 1
        assert result[0].name == "data.tsv.gz"

    def test_pattern_none_returns_all_files(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When pattern=None, all files are returned (glob_pattern defaults to '*')."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "a.txt").write_bytes(b"a")
        (cache / "b.txt").write_bytes(b"b")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg, pattern=None)
        assert len(result) == 2

    def test_pattern_no_match_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """A pattern that matches nothing returns an empty list."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "file.txt").write_bytes(b"data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg, pattern="*.parquet")
        assert result == []

    def test_with_no_config_uses_default_config(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
    ) -> None:
        """config=None must fall back to default_config()."""
        cache = tmp_path / "dc_cache"
        cache.mkdir()
        (cache / "x.txt").write_bytes(b"x")
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(cache))
        result = r3_config.recount3_cache_files(config=None)
        assert len(result) == 1

    def test_returns_list_of_path_objects(self, tmp_path: pathlib.Path) -> None:
        """Returned entries are :class:`pathlib.Path` instances."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "file.bin").write_bytes(b"data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_files(config=cfg)
        assert all(isinstance(path, pathlib.Path) for path in result)

    def test_database_internals_are_not_listed(
        self, tmp_path: pathlib.Path
    ) -> None:
        """SQLite databases, journals, and R's lock file are not payloads."""
        cfg = _minimal_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True)
        for name in _DATABASE_NAMES:
            (cfg.cache_dir / name).touch()

        assert r3_config.recount3_cache_files(cfg) == []

    def test_optional_backend_lists_registered_and_native_payloads(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Registered rows and plain files in the cache are both reported."""
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")
        native = cfg.cache_dir / "native.bin"
        native.write_bytes(b"native")

        assert r3_config.recount3_cache_files(cfg) == sorted(
            [native, registered], key=str
        )

    def test_optional_backend_deduplicates_registered_native_payloads(
        self, tmp_path: pathlib.Path
    ) -> None:
        """A payload that is both on disk and registered is listed once."""
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")

        assert r3_config.recount3_cache_files(cfg) == [registered]

    def test_optional_backend_applies_the_pattern_to_registered_rows(
        self, tmp_path: pathlib.Path
    ) -> None:
        """The glob filters registered paths just as it filters native ones."""
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")

        assert r3_config.recount3_cache_files(cfg, pattern="*.gz") == [
            registered
        ]
        assert r3_config.recount3_cache_files(cfg, pattern="*.absent") == []

    def test_optional_backend_lists_payloads_deleted_outside_the_cache(
        self, tmp_path: pathlib.Path
    ) -> None:
        """A row outlives its payload so the file can be repaired in place."""
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")
        registered.unlink()

        assert r3_config.recount3_cache_files(cfg) == [registered]

    def test_optional_backend_empty_cache_creates_no_database(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Inspecting an empty cache must not create a BiocFileCache database."""
        pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True)

        assert r3_config.recount3_cache_files(cfg) == []
        assert list(cfg.cache_dir.iterdir()) == []


class TestRecount3CacheRm:
    """Tests for :func:`recount3_cache_rm`."""

    def test_nonexistent_cache_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When the cache directory does not exist, return []."""
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=tmp_path / "no_such_dir",
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_rm(config=cfg)
        assert result == []

    def test_cache_path_is_file_not_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When cache_dir is a file (not a directory), return []."""
        file_path = tmp_path / "i_am_a_file"
        file_path.write_text("data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=file_path,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_rm(config=cfg)
        assert result == []

    def test_empty_cache_dir_returns_empty(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An empty cache directory returns [] and raises no errors."""
        cache = tmp_path / "cache"
        cache.mkdir()
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        result = r3_config.recount3_cache_rm(config=cfg)
        assert result == []

    def test_predicate_none_removes_all_files(
        self, tmp_path: pathlib.Path
    ) -> None:
        """With predicate=None every file in the cache is removed."""
        cache = tmp_path / "cache"
        cache.mkdir()
        first_path = cache / "alpha.bin"
        second_path = cache / "beta.bin"
        first_path.write_bytes(b"a")
        second_path.write_bytes(b"b")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(config=cfg, predicate=None)
        assert sorted(path.name for path in removed) == [
            "alpha.bin",
            "beta.bin",
        ]
        assert not first_path.exists()
        assert not second_path.exists()

    def test_predicate_selects_subset(self, tmp_path: pathlib.Path) -> None:
        """Only files for which the predicate returns True are removed."""
        cache = tmp_path / "cache"
        cache.mkdir()
        keep = cache / "keep.txt"
        remove = cache / "remove.gz"
        keep.write_bytes(b"keep")
        remove.write_bytes(b"remove")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(
            config=cfg,
            predicate=lambda path: path.suffix == ".gz",
        )
        assert len(removed) == 1
        assert removed[0].name == "remove.gz"
        assert not remove.exists()
        assert keep.exists()

    def test_predicate_returns_false_for_all_keeps_everything(
        self, tmp_path: pathlib.Path
    ) -> None:
        """When the predicate always returns False, no files are removed."""
        cache = tmp_path / "cache"
        cache.mkdir()
        path = cache / "important.dat"
        path.write_bytes(b"precious")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(
            config=cfg, predicate=lambda path: False
        )
        assert removed == []
        assert path.exists()

    def test_dry_run_does_not_delete_files(
        self, tmp_path: pathlib.Path
    ) -> None:
        """dry_run=True reports candidates but leaves all files on disk."""
        cache = tmp_path / "cache"
        cache.mkdir()
        first_path = cache / "a.gz"
        second_path = cache / "b.gz"
        first_path.write_bytes(b"a")
        second_path.write_bytes(b"b")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        candidates = r3_config.recount3_cache_rm(config=cfg, dry_run=True)
        assert sorted(path.name for path in candidates) == ["a.gz", "b.gz"]
        assert first_path.exists()
        assert second_path.exists()

    def test_dry_run_with_predicate(self, tmp_path: pathlib.Path) -> None:
        """dry_run + predicate reports the subset that would be removed."""
        cache = tmp_path / "cache"
        cache.mkdir()
        keep = cache / "keep.txt"
        would_remove = cache / "gone.gz"
        keep.write_bytes(b"keep")
        would_remove.write_bytes(b"gone")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        candidates = r3_config.recount3_cache_rm(
            config=cfg,
            predicate=lambda path: path.suffix == ".gz",
            dry_run=True,
        )
        assert len(candidates) == 1
        assert candidates[0].name == "gone.gz"
        assert would_remove.exists()

    def test_removes_files_in_subdirectories(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Files nested inside subdirectories are also candidates for removal."""
        cache = tmp_path / "cache"
        sub = cache / "org" / "proj"
        sub.mkdir(parents=True)
        deep_file = sub / "counts.gz"
        deep_file.write_bytes(b"data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(config=cfg)
        assert len(removed) == 1
        assert not deep_file.exists()

    def test_directories_are_not_removed(self, tmp_path: pathlib.Path) -> None:
        """Only files are removed; directories are left in place."""
        cache = tmp_path / "cache"
        subdir = cache / "subdir"
        subdir.mkdir(parents=True)
        path = subdir / "file.gz"
        path.write_bytes(b"data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        r3_config.recount3_cache_rm(config=cfg)
        assert subdir.is_dir()
        assert not path.exists()

    def test_returned_list_is_sorted(self, tmp_path: pathlib.Path) -> None:
        """The returned list is sorted regardless of filesystem order."""
        cache = tmp_path / "cache"
        cache.mkdir()
        for name in ("zzz.bin", "aaa.bin", "mmm.bin"):
            (cache / name).write_bytes(b"x")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(config=cfg)
        assert removed == sorted(removed, key=str)

    def test_with_no_config_uses_default_config(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
    ) -> None:
        """config=None must fall back to default_config()."""
        cache = tmp_path / "dc_rm_cache"
        cache.mkdir()
        path = cache / "tmp.gz"
        path.write_bytes(b"data")
        monkeypatch.setenv("RECOUNT3_CACHE_DIR", str(cache))
        removed = r3_config.recount3_cache_rm(config=None)
        assert len(removed) == 1
        assert not path.exists()

    def test_returns_list_of_path_objects(self, tmp_path: pathlib.Path) -> None:
        """Returned items are :class:`pathlib.Path` instances."""
        cache = tmp_path / "cache"
        cache.mkdir()
        (cache / "file.bin").write_bytes(b"data")
        cfg = r3_config.Config(
            base_url=_BASE_URL,
            timeout=30,
            insecure_ssl=False,
            max_retries=3,
            user_agent="ua",
            cache_dir=cache,
            cache_disabled=False,
        )
        removed = r3_config.recount3_cache_rm(config=cfg)
        assert all(isinstance(path, pathlib.Path) for path in removed)

    def test_database_internals_are_preserved(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Cache cleanup never treats SQLite databases or R lock files as data."""
        cfg = _minimal_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True)
        for name in _DATABASE_NAMES:
            (cfg.cache_dir / name).touch()

        assert r3_config.recount3_cache_rm(config=cfg) == []
        assert sorted(path.name for path in cfg.cache_dir.iterdir()) == sorted(
            _DATABASE_NAMES
        )

    def test_optional_backend_dry_run_keeps_the_registry_intact(
        self, tmp_path: pathlib.Path
    ) -> None:
        """A dry run reports the registered payload without touching it."""
        pybiocfilecache = pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")

        assert r3_config.recount3_cache_rm(config=cfg, dry_run=True) == [
            registered
        ]

        assert registered.exists()
        with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
            assert len(cache) == 1

    def test_optional_backend_removes_payloads_and_registry_rows(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Removal empties the registry but keeps the database itself."""
        pybiocfilecache = pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")

        assert r3_config.recount3_cache_rm(config=cfg) == [registered]

        assert not registered.exists()
        with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
            assert len(cache) == 0
        assert r3_config.recount3_cache_rm(config=cfg) == []
        assert (cfg.cache_dir / "BiocFileCache.sqlite").exists()

    def test_optional_backend_predicate_spares_unselected_rows(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An unregistered file can be removed while registered rows remain."""
        cfg = _registry_cfg(tmp_path)
        registered = _register_payload(cfg, _REGISTRY_URL, "a.gz")
        native = cfg.cache_dir / "unregistered"
        native.write_bytes(b"native")

        assert r3_config.recount3_cache_rm(
            config=cfg, predicate=lambda path: path == native
        ) == [native]

        assert not native.exists()
        assert registered.exists()
        assert r3_config.recount3_cache_files(cfg) == [registered]

    def test_optional_backend_empty_cache_dry_run_creates_no_database(
        self, tmp_path: pathlib.Path
    ) -> None:
        """Inspecting an empty cache must not create a BiocFileCache database."""
        pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True)

        assert r3_config.recount3_cache_rm(config=cfg, dry_run=True) == []
        assert list(cfg.cache_dir.iterdir()) == []

    def test_optional_backend_keeps_external_asis_payloads_on_disk(
        self, tmp_path: pathlib.Path
    ) -> None:
        """R registers external files ``asis`` and never deletes them."""
        pybiocfilecache = pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        cfg.cache_dir.mkdir(parents=True, exist_ok=True)
        external = tmp_path / "outside" / "lab_data.tsv"
        external.parent.mkdir(parents=True)
        external.write_bytes(b"irreplaceable")
        with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
            cache.add(
                rname=_REGISTRY_URL,
                fpath=external,
                rtype="local",
                action="asis",
            )

        assert r3_config.recount3_cache_rm(config=cfg) == [external.resolve()]

        assert external.exists()
        assert external.read_bytes() == b"irreplaceable"
        with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
            assert len(cache) == 0

    def test_optional_backend_removes_owned_payloads_beside_external_rows(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An owned payload is deleted even when an external row is selected."""
        pybiocfilecache = pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        owned = _register_payload(cfg, _REGISTRY_URL, "a.gz")
        external = tmp_path / "outside" / "lab_data.tsv"
        external.parent.mkdir(parents=True)
        external.write_bytes(b"irreplaceable")
        with pybiocfilecache.BiocFileCache(cfg.cache_dir) as cache:
            cache.add(
                rname="http://example.com/other.gz",
                fpath=external,
                rtype="local",
                action="asis",
            )

        removed = r3_config.recount3_cache_rm(config=cfg)

        assert removed == sorted([owned, external.resolve()], key=str)
        assert not owned.exists()
        assert external.exists()

    def test_optional_backend_keeps_external_native_candidates_on_disk(
        self, tmp_path: pathlib.Path
    ) -> None:
        """An unregistered path outside the cache is never unlinked."""
        pytest.importorskip("pybiocfilecache")
        cfg = _registry_cfg(tmp_path)
        _register_payload(cfg, _REGISTRY_URL, "a.gz")
        external = tmp_path / "outside" / "keep.tsv"
        external.parent.mkdir(parents=True)
        external.write_bytes(b"keep")

        _cache._remove_biocfilecache_files(cfg.cache_dir, [external])

        assert external.exists()
