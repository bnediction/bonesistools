"""Golden fingerprint persistence and numerical family grouping."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from tests.golden import _fingerprints
from tests.golden.group_families import group_families


class _Reporter:
    def __init__(self, *, failed=False):
        self.stats = {"failed": [object()]} if failed else {}
        self.lines = []

    def section(self, title):
        self.lines.append(title)

    def write_line(self, line):
        self.lines.append(line)


def _export(
    tmp_path, monkeypatch, *, cpu="meteorlake", value=1.0, complete=True, failed=False
):
    config = SimpleNamespace(getoption=lambda option: "portable")
    reporter = _Reporter(failed=failed)
    output = tmp_path / (cpu + "-" + str(value) + ".json")
    monkeypatch.setenv("BONESISTOOLS_GOLDEN_FINGERPRINTS", str(output))
    monkeypatch.delenv("GITHUB_STEP_SUMMARY", raising=False)
    monkeypatch.setattr(_fingerprints, "_runtime_metadata", lambda: {"host_cpu": cpu})
    groups = (
        sorted(_fingerprints._COMPLETE_GROUPS) if complete else ["umap-diagnostics"]
    )
    for group in groups:
        _fingerprints.record_numerical_fingerprints(
            config,
            group,
            {"stage": {"embedding": np.array([value]), "names": np.array(["A"])}},
        )
    _fingerprints.report_numerical_fingerprints(config, reporter)
    return output, json.loads(output.read_text(encoding="utf-8")), reporter


@pytest.mark.parametrize("failed", [False, True])
def test_fingerprints_are_saved_even_after_failed_assertions(
    tmp_path, monkeypatch, failed
):
    output, report, reporter = _export(tmp_path, monkeypatch, failed=failed)
    assert output.exists()
    assert report["complete"] is True
    assert report["tests_failed"] == int(failed)
    assert report["environment"]["host_cpu"] == "meteorlake"
    assert report["golden_mode"] == "portable"
    assert len(report["components"]) == 3
    assert _fingerprints._profile_fingerprint(report["components"]) == report["sha256"]
    assert f"GOLDEN_NUMERICAL_FAMILY_SHA256={report['sha256']}" in reporter.lines


def test_partial_profiles_are_not_complete_numerical_families(tmp_path, monkeypatch):
    output, report, reporter = _export(tmp_path, monkeypatch, complete=False)
    assert report["complete"] is False
    assert (
        f"GOLDEN_PARTIAL_NUMERICAL_PROFILE_SHA256={report['sha256']}" in reporter.lines
    )
    grouped = group_families([output])
    assert grouped["families"] == []
    assert len(grouped["partial_profiles"]) == 1


def test_identical_outputs_group_different_cpus_and_preserve_distinct_families(
    tmp_path, monkeypatch
):
    meteor, first, _ = _export(tmp_path, monkeypatch)
    zen3, same, _ = _export(tmp_path, monkeypatch, cpu="znver3")
    zen5, different, _ = _export(tmp_path, monkeypatch, cpu="znver5", value=1.00001)
    assert first["sha256"] == same["sha256"]
    assert first["sha256"] != different["sha256"]
    grouped = group_families([meteor, zen3, zen5])
    families = {family["sha256"]: family["runs"] for family in grouped["families"]}
    assert {run["environment"]["host_cpu"] for run in families[first["sha256"]]} == {
        "meteorlake",
        "znver3",
    }
    assert [
        run["environment"]["host_cpu"] for run in families[different["sha256"]]
    ] == ["znver5"]


def test_changed_component_hashes_cannot_be_grouped_under_an_old_family(
    tmp_path, monkeypatch
):
    output, report, _ = _export(tmp_path, monkeypatch)
    report["sha256"] = "0" * 64
    output.write_text(json.dumps(report), encoding="utf-8")
    with pytest.raises(ValueError, match="inconsistent"):
        group_families([output])


def test_export_failure_does_not_hide_the_original_test_report(tmp_path, monkeypatch):
    blocker = tmp_path / "not-a-directory"
    blocker.write_text("occupied", encoding="utf-8")
    config = SimpleNamespace(getoption=lambda option: "strict")
    reporter = _Reporter(failed=True)
    monkeypatch.setenv("BONESISTOOLS_GOLDEN_FINGERPRINTS", str(blocker / "report.json"))
    monkeypatch.delenv("GITHUB_STEP_SUMMARY", raising=False)
    _fingerprints.record_numerical_fingerprints(
        config, "umap-diagnostics", {"array": np.ones(2)}
    )
    _fingerprints.report_numerical_fingerprints(config, reporter)
    assert any("could not write golden fingerprints" in line for line in reporter.lines)


def test_fingerprints_detect_numerical_changes_within_one_run():
    config = SimpleNamespace()
    _fingerprints.record_numerical_fingerprints(
        config, "stage", {"values": np.array([1.0])}
    )
    with pytest.raises(AssertionError, match="changed during one run"):
        _fingerprints.record_numerical_fingerprints(
            config, "stage", {"values": np.array([2.0])}
        )
