"""Group exported golden reports by exact numerical family."""

import argparse
import json
from pathlib import Path
from typing import Any, Dict, Sequence

from ._fingerprints import _PROFILE_SCHEMA, _profile_fingerprint


def group_families(files: Sequence[Path]) -> Dict[str, Any]:
    families: Dict[str, list] = {}
    partial = []
    for file in files:
        report = json.loads(file.read_text(encoding="utf-8"))
        if report["schema"] != _PROFILE_SCHEMA.decode("ascii"):
            raise ValueError(f"unsupported golden profile schema in {file}")
        if _profile_fingerprint(report["components"]) != report["sha256"]:
            raise ValueError(f"inconsistent golden profile fingerprint in {file}")
        run = {
            "report": str(file),
            "environment": report["environment"],
            "golden_mode": report["golden_mode"],
            "tests_failed": report["tests_failed"],
            "source_revision": report.get("source_revision"),
        }
        if report["complete"]:
            families.setdefault(report["sha256"], []).append(run)
        else:
            partial.append({"sha256": report["sha256"], **run})

    return {
        "families": [
            {"sha256": fingerprint, "runs": families[fingerprint]}
            for fingerprint in sorted(families)
        ],
        "partial_profiles": partial,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "reports", type=Path, nargs="+", help="exported golden JSON reports"
    )
    parser.add_argument(
        "--output", type=Path, help="write grouped families to this JSON file"
    )
    args = parser.parse_args()
    content = json.dumps(group_families(args.reports), indent=2, sort_keys=True) + "\n"
    if args.output is None:
        print(content, end="")
    else:
        args.output.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    main()
