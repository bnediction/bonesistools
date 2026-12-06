#!/usr/bin/env python

from __future__ import annotations

import hashlib
import json
import os
import platform
from pathlib import Path
from typing import Any, Dict, Iterator, Mapping, Optional, Tuple

import numpy as np

from bonesistools._metadata import _installed_version

_PROFILE_ATTRIBUTE = "_bonesistools_golden_numerical_fingerprints"
_PROFILE_SCHEMA = b"bonesistools-golden-numerical-profile-v1"
_NUMERICAL_KINDS = frozenset("biufc")
_COMPLETE_GROUPS = frozenset(
    (
        "omics-workflow",
        "tsne-diagnostics",
        "umap-diagnostics",
    )
)


def record_numerical_fingerprints(
    config: Any,
    group: str,
    values: Mapping[str, Any],
) -> None:
    """Record exact fingerprints without changing golden assertions."""

    profile = _profile(config)
    for name, value in values.items():
        fingerprint = _numerical_fingerprint(value)
        if fingerprint is None:
            continue

        component = f"{group}/{name}"
        previous = profile.get(component)
        if previous is not None and previous != fingerprint:
            raise AssertionError(
                f"golden numerical component changed during one run: {component}"
            )
        profile[component] = fingerprint


def report_numerical_fingerprints(config: Any, terminalreporter: Any) -> None:
    """Report the exact numerical profile collected by the executed tests."""

    profile = _profile(config)
    if not profile:
        return

    fingerprint = _profile_fingerprint(profile)
    groups = {component.partition("/")[0] for component in profile}
    complete = _COMPLETE_GROUPS <= groups
    variable = (
        "GOLDEN_NUMERICAL_FAMILY_SHA256"
        if complete
        else "GOLDEN_PARTIAL_NUMERICAL_PROFILE_SHA256"
    )

    terminalreporter.section("golden numerical fingerprints")
    terminalreporter.write_line(f"{variable}={fingerprint}")
    for component in sorted(profile):
        terminalreporter.write_line(f"{component}: {profile[component]}")

    report_path = os.environ.get("BONESISTOOLS_GOLDEN_FINGERPRINTS")
    if report_path:
        report = {
            "schema": _PROFILE_SCHEMA.decode("ascii"),
            "complete": complete,
            "sha256": fingerprint,
            "components": dict(sorted(profile.items())),
            "golden_mode": config.getoption("--golden-mode"),
            "tests_failed": len(terminalreporter.stats.get("failed", ()))
            + len(terminalreporter.stats.get("error", ())),
            "environment": _runtime_metadata(),
            "source_revision": os.environ.get("GITHUB_SHA"),
            "github_run_id": os.environ.get("GITHUB_RUN_ID"),
            "github_run_attempt": os.environ.get("GITHUB_RUN_ATTEMPT"),
        }
        try:
            output = Path(report_path).expanduser()
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(
                json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
            )
        except OSError as error:
            terminalreporter.write_line(
                f"could not write golden fingerprints to {report_path!r}: {error}"
            )

    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path is None:
        return

    title = (
        "Golden numerical family" if complete else "Partial golden numerical profile"
    )
    lines = [
        f"### {title}",
        "",
        f"- SHA-256: `{fingerprint}`",
        f"- Components: `{len(profile)}`",
        "",
        "<details>",
        "<summary>Component fingerprints</summary>",
        "",
        "| Component | SHA-256 |",
        "| --- | --- |",
    ]
    lines.extend(
        f"| `{component}` | `{profile[component]}` |" for component in sorted(profile)
    )
    lines.extend(("", "</details>", ""))

    try:
        with Path(summary_path).open("a", encoding="utf-8") as summary:
            summary.write("\n".join(lines))
    except OSError as error:
        terminalreporter.write_line(
            f"could not write golden fingerprints to {summary_path!r}: {error}"
        )


def _profile(config: Any) -> Dict[str, str]:

    profile = getattr(config, _PROFILE_ATTRIBUTE, None)
    if profile is None:
        profile = {}
        setattr(config, _PROFILE_ATTRIBUTE, profile)
    return profile


def _runtime_metadata() -> Dict[str, Any]:

    try:
        from llvmlite.binding import get_host_cpu_name

        host_cpu = get_host_cpu_name()
    except (ImportError, RuntimeError):
        host_cpu = "unknown"

    packages = (
        "numpy",
        "scipy",
        "pandas",
        "scikit-learn",
        "scikit-misc",
        "umap-learn",
        "numba",
        "llvmlite",
    )
    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "host_cpu": host_cpu,
        "python": platform.python_version(),
        "packages": {name: _installed_version(name) for name in packages},
        "numerical_settings": {
            name: os.environ.get(name)
            for name in ("NUMBA_CPU_NAME", "NUMBA_CPU_FEATURES", "OPENBLAS_CORETYPE")
        },
    }


def _profile_fingerprint(profile: Mapping[str, str]) -> str:

    digest = hashlib.sha256()
    _update_digest(digest, _PROFILE_SCHEMA)
    for component in sorted(profile):
        _update_digest(digest, component.encode("utf-8"))
        _update_digest(digest, bytes.fromhex(profile[component]))
    return digest.hexdigest()


def _numerical_fingerprint(value: Any) -> Optional[str]:

    arrays = tuple(_iter_numerical_arrays(value))
    if not arrays:
        return None

    digest = hashlib.sha256()
    _update_digest(digest, _PROFILE_SCHEMA)
    for name, array in arrays:
        _update_digest(digest, name.encode("utf-8"))
        _update_digest(digest, array.dtype.str.encode("ascii"))
        shape = ",".join(str(size) for size in array.shape)
        _update_digest(digest, shape.encode("ascii"))
        _update_digest(digest, np.ascontiguousarray(array).tobytes())
    return digest.hexdigest()


def _iter_numerical_arrays(
    value: Any,
    prefix: Tuple[str, ...] = (),
) -> Iterator[Tuple[str, np.ndarray]]:

    if isinstance(value, np.ndarray):
        if value.dtype.kind in _NUMERICAL_KINDS:
            yield "/".join(prefix), value
        return

    if isinstance(value, Mapping):
        for key in sorted(value, key=str):
            yield from _iter_numerical_arrays(
                value[key],
                prefix + (str(key),),
            )


def _update_digest(digest: Any, value: bytes) -> None:

    digest.update(len(value).to_bytes(8, byteorder="big"))
    digest.update(value)
