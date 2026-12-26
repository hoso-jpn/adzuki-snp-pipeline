#!/usr/bin/env python3
"""Issue #75: check what Nextflow resolves for the Apptainer/Singularity profiles.

Runs `nextflow config -flat` (no task, no container, no image pull) for
`test,apptainer` and `test,singularity` and requires exactly one container
engine enabled in each, with Docker off. A real offline `-profile test,apptainer`
run needs an Apptainer installation and the SIF cache built by
`bin/apptainer_images.py`; see docs/apptainer.md.
"""

import argparse
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ENGINES = ("apptainer", "singularity", "docker")


def resolved(nextflow: str, profile: str) -> dict[str, str]:
    output = subprocess.run(
        [nextflow, "config", "-flat", "-profile", profile, str(REPO)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    values = {}
    for line in output.splitlines():
        key, separator, value = line.partition(" = ")
        if separator and key.split(".")[0] in ENGINES:
            values[key] = value.strip()
    return values


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--nextflow", default="nextflow")
    args = parser.parse_args()
    failures = []
    for engine in ("apptainer", "singularity"):
        values = resolved(args.nextflow, f"test,{engine}")
        expected = {
            f"{engine}.enabled": "true",
            f"{engine}.autoMounts": "true",
            "docker.enabled": "false",
        }
        for key, value in expected.items():
            if values.get(key) != value:
                failures.append(f"test,{engine}: {key} = {values.get(key)!r}, expected {value}")
        enabled = sorted(
            key for key, value in values.items() if key.endswith(".enabled") and value == "true"
        )
        if enabled != [f"{engine}.enabled"]:
            failures.append(f"test,{engine}: enabled engines {enabled}")
    for failure in failures:
        print(f"error: {failure}", file=sys.stderr)
    if not failures:
        print("ok: test,apptainer and test,singularity each enable one engine with Docker off")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
