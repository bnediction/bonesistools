#!/usr/bin/env python

import io
import os
import sys
from email.message import Message
from http.client import IncompleteRead
from pathlib import Path
from ssl import SSLCertVerificationError, SSLEOFError
from urllib.error import HTTPError, URLError

import pytest

import bonesistools as bt
from bonesistools.resources import cache


class _Response(io.BytesIO):
    def __init__(self, content, headers=None):
        super().__init__(content)
        self.headers = headers or {}


@pytest.fixture
def isolated_cache(monkeypatch, tmp_path):
    root = tmp_path / "bonesistools"
    monkeypatch.setattr(cache, "_user_cache_path", lambda: root)
    return root


@pytest.fixture
def retry_delays(monkeypatch):
    delays = []
    monkeypatch.setattr(cache.time, "sleep", delays.append)
    return delays


def test_cache_path_uses_current_platform_directory():
    if sys.platform == "win32":
        local_app_data = os.environ.get("LOCALAPPDATA")
        base = (
            Path(local_app_data)
            if local_app_data
            else Path.home() / "AppData" / "Local"
        )
        expected = base / "bonesistools" / "Cache"
    else:
        xdg_cache_home = os.environ.get("XDG_CACHE_HOME")
        if xdg_cache_home:
            expected = Path(xdg_cache_home).expanduser() / "bonesistools"
        elif sys.platform == "darwin":
            expected = Path.home() / "Library" / "Caches" / "bonesistools"
        else:
            expected = Path.home() / ".cache" / "bonesistools"

    assert bt.resources.cache.path() == expected


@pytest.mark.parametrize(
    ("platform", "environment", "home", "expected"),
    [
        (
            "linux",
            {},
            Path("/home/user"),
            Path("/home/user/.cache/bonesistools"),
        ),
        (
            "freebsd14",
            {},
            Path("/home/user"),
            Path("/home/user/.cache/bonesistools"),
        ),
        (
            "linux",
            {"XDG_CACHE_HOME": "/cache"},
            Path("/home/user"),
            Path("/cache/bonesistools"),
        ),
        (
            "darwin",
            {},
            Path("/Users/user"),
            Path("/Users/user/Library/Caches/bonesistools"),
        ),
        (
            "darwin",
            {"XDG_CACHE_HOME": "/cache"},
            Path("/Users/user"),
            Path("/cache/bonesistools"),
        ),
        (
            "win32",
            {"LOCALAPPDATA": "/local-app-data"},
            Path("/Users/user"),
            Path("/local-app-data/bonesistools/Cache"),
        ),
        (
            "win32",
            {},
            Path("/Users/user"),
            Path("/Users/user/AppData/Local/bonesistools/Cache"),
        ),
    ],
)
def test_platform_cache_path_matches_supported_platform_conventions(
    platform,
    environment,
    home,
    expected,
):
    assert (
        cache._platform_cache_path(
            platform=platform,
            environment=environment,
            home=home,
        )
        == expected
    )


def test_cached_response_is_replaced_atomically_on_current_platform(
    monkeypatch,
    tmp_path,
):
    if sys.platform == "win32":
        monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
    else:
        monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))

    responses = iter((b"first", b"second"))

    def urlopen(request):
        content = next(responses)
        return _Response(content, {"Content-Length": str(len(content))})

    monkeypatch.setattr(cache, "urlopen", urlopen)
    url = "https://example.test/interactions"

    cached = cache._cached_download(
        url,
        resource="omnipath",
        category="queries",
        max_age=0,
        suffix=".tsv",
    )
    os.utime(str(cached), (0, 0))
    refreshed = cache._cached_download(
        url,
        resource="omnipath",
        category="queries",
        max_age=0,
        suffix=".tsv",
    )

    assert refreshed == cached
    assert refreshed.read_bytes() == b"second"
    assert list(refreshed.parent.glob("*.tmp")) == []

    bt.resources.cache.clear("omnipath")
    assert not bt.resources.cache.path("omnipath").exists()


def test_cache_path_is_platform_specific_and_does_not_create_it(isolated_cache):
    assert bt.resources.cache.path() == isolated_cache
    assert bt.resources.cache.path("hcop") == isolated_cache / "hcop"
    assert bt.resources.cache.path("ncbi") == isolated_cache / "ncbi"
    assert bt.resources.cache.path("omnipath") == isolated_cache / "omnipath"
    assert not isolated_cache.exists()


def test_cache_public_namespace_is_restricted_to_cache_operations():
    assert dir(bt.resources.cache) == ["clear", "path"]


def test_cache_clear_removes_selected_or_all_resource_caches(isolated_cache):
    hcop = isolated_cache / "hcop"
    ncbi = isolated_cache / "ncbi"
    omnipath = isolated_cache / "omnipath"
    unrelated = isolated_cache / "datasets"
    hcop.mkdir(parents=True)
    ncbi.mkdir()
    omnipath.mkdir(parents=True)
    unrelated.mkdir()

    bt.resources.cache.clear("omnipath")

    assert not omnipath.exists()
    assert hcop.exists()
    assert ncbi.exists()
    assert unrelated.exists()

    omnipath.mkdir()
    bt.resources.cache.clear()

    assert not hcop.exists()
    assert not ncbi.exists()
    assert not omnipath.exists()
    assert unrelated.exists()


def test_cache_rejects_unknown_resources(isolated_cache):
    with pytest.raises(ValueError, match="unknown resource cache"):
        bt.resources.cache.path("unknown")

    with pytest.raises(TypeError, match="unsupported argument type"):
        bt.resources.cache.clear(1)  # type: ignore[arg-type]


def test_immutable_download_is_reused_without_network_access(
    isolated_cache,
    monkeypatch,
):
    calls = []

    def urlopen(request):
        calls.append(request.full_url)
        return _Response(b"source\ttarget\nA\tB\n", {"Content-Length": "18"})

    monkeypatch.setattr(cache, "urlopen", urlopen)
    url = "https://example.test/archive.tsv"

    first = cache._cached_download(
        url,
        resource="omnipath",
        category="archives",
        max_age=None,
    )
    second = cache._cached_download(
        url,
        resource="omnipath",
        category="archives",
        max_age=None,
    )

    assert first == second
    assert first.read_bytes() == b"source\ttarget\nA\tB\n"
    assert calls == [url]


def test_stale_download_is_revalidated_with_http_metadata(
    isolated_cache,
    monkeypatch,
):
    requests = []

    def first_urlopen(request):
        requests.append(request)
        return _Response(
            b"cached response",
            {
                "Content-Length": "15",
                "ETag": '"resource-version"',
                "Last-Modified": "Tue, 21 Jul 2026 10:00:00 GMT",
            },
        )

    monkeypatch.setattr(cache, "urlopen", first_urlopen)
    url = "https://example.test/interactions"
    cached = cache._cached_download(
        url,
        resource="omnipath",
        category="queries",
        max_age=0,
        suffix=".tsv",
    )
    os.utime(str(cached), (0, 0))

    def revalidate(request):
        requests.append(request)
        raise HTTPError(request.full_url, 304, "Not Modified", Message(), None)

    monkeypatch.setattr(cache, "urlopen", revalidate)
    result = cache._cached_download(
        url,
        resource="omnipath",
        category="queries",
        max_age=0,
        suffix=".tsv",
    )

    assert result == cached
    assert result.read_bytes() == b"cached response"
    assert requests[1].get_header("If-none-match") == '"resource-version"'
    assert (
        requests[1].get_header("If-modified-since") == "Tue, 21 Jul 2026 10:00:00 GMT"
    )
    assert result.stat().st_mtime > 0


def test_stale_download_is_available_when_refresh_fails(
    isolated_cache,
    monkeypatch,
    retry_delays,
):
    monkeypatch.setattr(
        cache,
        "urlopen",
        lambda request: _Response(b"cached", {"Content-Length": "6"}),
    )
    url = "https://example.test/interactions"
    cached = cache._cached_download(
        url,
        resource="omnipath",
        category="queries",
        max_age=0,
        suffix=".tsv",
    )
    os.utime(str(cached), (0, 0))

    def unavailable(request):
        raise URLError("offline")

    monkeypatch.setattr(cache, "urlopen", unavailable)

    with pytest.warns(UserWarning, match="using the previous local response"):
        result = cache._cached_download(
            url,
            resource="omnipath",
            category="queries",
            max_age=0,
            suffix=".tsv",
        )

    assert result.read_bytes() == b"cached"
    assert retry_delays == [1, 2]


def test_incomplete_download_never_replaces_the_cache(
    isolated_cache,
    monkeypatch,
    retry_delays,
):
    monkeypatch.setattr(
        cache,
        "urlopen",
        lambda request: _Response(b"short", {"Content-Length": "10"}),
    )

    with pytest.raises(OSError, match="incomplete download"):
        cache._cached_download(
            "https://example.test/archive.tsv",
            resource="omnipath",
            category="archives",
            max_age=None,
        )

    archive_dir = isolated_cache / "omnipath" / "archives"
    assert list(archive_dir.glob("*.tsv")) == []
    assert list(archive_dir.glob("*.tmp")) == []
    assert retry_delays == [1, 2]


@pytest.mark.parametrize(
    "error",
    [
        ConnectionResetError("connection reset by peer"),
        TimeoutError("timeout"),
        URLError("temporarily offline"),
        IncompleteRead(b"partial", 10),
        SSLEOFError("unexpected EOF"),
    ],
)
def test_transient_connection_failure_retries_a_fresh_get(
    isolated_cache, monkeypatch, retry_delays, error
):
    calls = []

    def urlopen(request):
        calls.append(request.full_url)
        if len(calls) == 1:
            raise error
        return _Response(b"complete", {"Content-Length": "8"})

    monkeypatch.setattr(cache, "urlopen", urlopen)
    result = cache._cached_download(
        "https://example.test/archive.tsv",
        resource="omnipath",
        category="archives",
        max_age=None,
    )
    assert result.read_bytes() == b"complete"
    assert len(calls) == 2
    assert retry_delays == [1]


def test_connection_reset_mid_transfer_cleans_partial_data_before_retry(
    isolated_cache, monkeypatch, retry_delays
):
    class ResetResponse(_Response):
        def read(self, size=-1):
            if self.tell():
                raise ConnectionResetError("connection reset by peer")
            return super().read(size)

    responses = iter(
        [
            ResetResponse(b"partial", {"Content-Length": "20"}),
            _Response(b"complete", {"Content-Length": "8", "ETag": '"complete"'}),
        ]
    )
    monkeypatch.setattr(cache, "urlopen", lambda request: next(responses))
    result = cache._cached_download(
        "https://example.test/archive.tsv",
        resource="omnipath",
        category="archives",
        max_age=None,
    )
    assert result.read_bytes() == b"complete"
    assert list(result.parent.glob("*.tmp")) == []
    assert cache._read_metadata(
        result.with_name(result.name + ".json"), "https://example.test/archive.tsv"
    ) == {"etag": '"complete"'}
    assert retry_delays == [1]


def test_truncated_response_is_retried_without_caching_its_prefix(
    isolated_cache, monkeypatch, retry_delays
):
    responses = iter(
        [
            _Response(b"partial", {"Content-Length": "20"}),
            _Response(b"complete", {"Content-Length": "8"}),
        ]
    )
    monkeypatch.setattr(cache, "urlopen", lambda request: next(responses))
    result = cache._cached_download(
        "https://example.test/archive.tsv",
        resource="omnipath",
        category="archives",
        max_age=None,
    )
    assert result.read_bytes() == b"complete"
    assert retry_delays == [1]
    assert list(result.parent.glob("*.tmp")) == []


def test_persistent_reset_stops_after_three_attempts(
    isolated_cache, monkeypatch, retry_delays
):
    calls = []

    def urlopen(request):
        calls.append(request.full_url)
        raise ConnectionResetError("connection reset by peer")

    monkeypatch.setattr(cache, "urlopen", urlopen)
    with pytest.raises(ConnectionResetError):
        cache._cached_download(
            "https://example.test/archive.tsv",
            resource="omnipath",
            category="archives",
            max_age=None,
        )
    assert len(calls) == 3
    assert retry_delays == [1, 2]
    assert list((isolated_cache / "omnipath" / "archives").iterdir()) == []


@pytest.mark.parametrize(
    ("status", "expected_attempts"), [(404, 1), (403, 1), (503, 3), (429, 3)]
)
def test_only_transient_http_errors_are_retried(
    isolated_cache, monkeypatch, retry_delays, status, expected_attempts
):
    calls = []

    def urlopen(request):
        calls.append(request.full_url)
        raise HTTPError(request.full_url, status, "unavailable", Message(), None)

    monkeypatch.setattr(cache, "urlopen", urlopen)
    with pytest.raises(HTTPError):
        cache._cached_download(
            "https://example.test/archive.tsv",
            resource="omnipath",
            category="archives",
            max_age=None,
        )
    assert len(calls) == expected_attempts
    assert retry_delays == ([1, 2] if expected_attempts > 1 else [])


def test_certificate_verification_failures_are_not_retried(
    isolated_cache, monkeypatch, retry_delays
):
    def urlopen(request):
        raise URLError(SSLCertVerificationError("certificate verify failed"))

    monkeypatch.setattr(cache, "urlopen", urlopen)
    with pytest.raises(URLError):
        cache._cached_download(
            "https://example.test/archive.tsv",
            resource="omnipath",
            category="archives",
            max_age=None,
        )
    assert retry_delays == []


def test_filesystem_errors_are_not_retried(isolated_cache, monkeypatch, retry_delays):
    def fail_write(*args):
        raise PermissionError("read-only cache")

    monkeypatch.setattr(cache, "urlopen", lambda request: _Response(b"data"))
    monkeypatch.setattr(cache, "_write_response", fail_write)
    with pytest.raises(PermissionError):
        cache._cached_download(
            "https://example.test/archive.tsv",
            resource="omnipath",
            category="archives",
            max_age=None,
        )
    assert retry_delays == []
