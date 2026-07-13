#!/usr/bin/env python3
"""Known-answer calibration for the sampled mesh-distance executable."""

from __future__ import annotations

import argparse
import math
import pathlib
import subprocess
import tempfile


TETRA_FACES = ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3))


def write_tetra(path: pathlib.Path, offset: tuple[float, float, float]) -> None:
    points = (
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
    )
    with path.open("w", encoding="utf-8") as stream:
        stream.write("OFF\n4 4 0\n")
        for point in points:
            stream.write("{} {} {}\n".format(*(point[i] + offset[i] for i in range(3))))
        for face in TETRA_FACES:
            stream.write("3 {} {} {}\n".format(*face))


def measure(binary: pathlib.Path, first: pathlib.Path, second: pathlib.Path) -> tuple[float, float, float]:
    result = subprocess.run(
        [str(binary), "-sub", "4", "-terse", str(first), str(second)],
        check=True,
        capture_output=True,
        text=True,
    )
    values = tuple(float(value) for value in result.stdout.strip().split(","))
    if len(values) != 3:
        raise AssertionError(f"unexpected terse output: {result.stdout!r}")
    return values


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=pathlib.Path, required=True)
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="vdc-meshdist-") as directory:
        root = pathlib.Path(directory)
        base = root / "base.off"
        same = root / "same.off"
        shifted = root / "shifted.off"
        write_tetra(base, (0.0, 0.0, 0.0))
        write_tetra(same, (0.0, 0.0, 0.0))
        write_tetra(shifted, (2.0, 0.0, 0.0))

        identical = measure(args.binary, base, same)
        if any(abs(value) > 1e-12 for value in identical):
            raise AssertionError(f"identical meshes did not measure zero: {identical}")

        displaced = measure(args.binary, base, shifted)
        if not all(math.isfinite(value) and value > 0.0 for value in displaced):
            raise AssertionError(f"displaced meshes produced invalid distances: {displaced}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
