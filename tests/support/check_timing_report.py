#!/usr/bin/env python3
"""Verify legacy input timing rows remain visible in the non-terse report."""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import tempfile


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=pathlib.Path)
    parser.add_argument("--fixture", required=True, type=pathlib.Path)
    args = parser.parse_args()

    binary = args.binary.resolve()
    fixture = args.fixture.resolve()
    if not binary.is_file() or not fixture.is_file():
        raise AssertionError("timing-report binary or fixture is missing")

    with tempfile.TemporaryDirectory(prefix="vdc-timing-report-") as directory:
        output = pathlib.Path(directory) / "mesh.off"
        result = subprocess.run(
            [
                str(binary),
                "-timing_stats",
                "-o",
                str(output),
                "2",
                str(fixture),
            ],
            capture_output=True,
            text=True,
            check=False,
            timeout=120,
        )

    if result.returncode != 0:
        raise AssertionError(f"timing-report run exited {result.returncode}")
    if result.stderr:
        raise AssertionError(f"timing-report run wrote stderr: {result.stderr}")
    rows = ("[TIMING] Load NRRD file (", "[TIMING] Grid initialization (")
    for row in rows:
        if result.stdout.count(row) != 1:
            raise AssertionError(f"expected exactly one timing row: {row}")
    if result.stdout.index(rows[0]) > result.stdout.index(rows[1]):
        raise AssertionError("legacy input timing rows are out of order")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, OSError, subprocess.TimeoutExpired) as error:
        print(f"timing report check failed: {error}")
        raise SystemExit(1)
