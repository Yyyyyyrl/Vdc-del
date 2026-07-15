#!/usr/bin/env python3
"""Smoke-test the optional CGAL comparison mesher on tracked NRRD fixtures."""

from __future__ import annotations

import argparse
import math
import pathlib
import subprocess
import sys
import tempfile
from dataclasses import dataclass


@dataclass(frozen=True)
class Case:
    name: str
    fixture: str
    isovalue: str
    origin: tuple[float, float, float]
    spacing: tuple[float, float, float]
    sizes: tuple[int, int, int]
    allowed_halo_samples: float = 0.0
    require_center_crossing: bool = False
    minimum_components: int = 1
    require_low_corner: bool = False
    require_high_corner: bool = False


CASES = (
    Case(
        name="zero_isovalue",
        fixture="saddle_float.nrrd",
        isovalue="0",
        origin=(0.0, 0.0, 0.0),
        spacing=(1.0, 1.0, 1.0),
        sizes=(6, 6, 6),
        allowed_halo_samples=1.0,
    ),
    Case(
        name="anisotropic_nonzero_origin",
        fixture="nonuniform_origin_float.nrrd",
        isovalue="2",
        origin=(-3.0, 4.0, 10.0),
        spacing=(0.5, 1.25, 2.0),
        sizes=(6, 6, 6),
        require_center_crossing=True,
    ),
    Case(
        name="disconnected_slabs",
        fixture="two_slabs_float.nrrd",
        isovalue="0",
        origin=(0.0, 0.0, 0.0),
        spacing=(1.0, 1.0, 1.0),
        sizes=(3, 2, 2),
        allowed_halo_samples=1.0,
        minimum_components=2,
    ),
    Case(
        name="opposite_corner_components",
        fixture="opposite_corners_float.nrrd",
        isovalue="0",
        origin=(0.0, 0.0, 0.0),
        spacing=(1.0, 1.0, 1.0),
        sizes=(2, 2, 2),
        allowed_halo_samples=1.0,
        minimum_components=2,
        require_low_corner=True,
        require_high_corner=True,
    ),
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def parse_nonnegative_integer(token: str, label: str) -> int:
    try:
        value = int(token)
    except ValueError as error:
        raise AssertionError(f"invalid {label}: {token!r}") from error
    require(value >= 0, f"negative {label}: {value}")
    return value


def off_tokens(path: pathlib.Path) -> list[str]:
    try:
        text = path.read_text(encoding="ascii")
    except UnicodeDecodeError as error:
        raise AssertionError(f"{path} is not an ASCII OFF file") from error

    tokens: list[str] = []
    for line in text.splitlines():
        content = line.partition("#")[0]
        tokens.extend(content.split())
    return tokens


def parse_off(
    path: pathlib.Path,
) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
    tokens = off_tokens(path)
    require(tokens, f"empty OFF file: {path}")
    require(tokens[0] == "OFF", f"missing OFF magic in {path}")
    require(len(tokens) >= 4, f"truncated OFF counts in {path}")

    vertex_count = parse_nonnegative_integer(tokens[1], "OFF vertex count")
    face_count = parse_nonnegative_integer(tokens[2], "OFF face count")
    parse_nonnegative_integer(tokens[3], "OFF edge count")
    require(vertex_count > 0, "CGAL mesher produced no vertices")
    require(face_count > 0, "CGAL mesher produced no faces")

    cursor = 4
    vertices: list[tuple[float, float, float]] = []
    for vertex_index in range(vertex_count):
        require(cursor + 3 <= len(tokens), f"truncated OFF vertex {vertex_index}")
        try:
            vertex = tuple(float(token) for token in tokens[cursor : cursor + 3])
        except ValueError as error:
            raise AssertionError(f"invalid coordinate in OFF vertex {vertex_index}") from error
        require(
            all(math.isfinite(coordinate) for coordinate in vertex),
            f"non-finite coordinate in OFF vertex {vertex_index}: {vertex}",
        )
        vertices.append(vertex)  # type: ignore[arg-type]
        cursor += 3

    faces: list[tuple[int, int, int]] = []
    for face_index in range(face_count):
        require(cursor < len(tokens), f"truncated OFF face {face_index}")
        face_size = parse_nonnegative_integer(tokens[cursor], f"OFF face {face_index} size")
        cursor += 1
        require(face_size == 3, f"OFF face {face_index} is not triangular")
        require(cursor + face_size <= len(tokens), f"truncated OFF face {face_index}")
        try:
            face = tuple(int(token) for token in tokens[cursor : cursor + face_size])
        except ValueError as error:
            raise AssertionError(f"invalid index in OFF face {face_index}") from error
        require(
            all(0 <= index < vertex_count for index in face),
            f"out-of-range index in OFF face {face_index}: {face}",
        )
        require(len(set(face)) == 3, f"repeated index in OFF face {face_index}: {face}")
        faces.append(face)  # type: ignore[arg-type]
        cursor += face_size

    require(cursor == len(tokens), f"unexpected trailing data in OFF file: {path}")
    return vertices, faces


def require_physical_coordinates(
    case: Case, vertices: list[tuple[float, float, float]]
) -> None:
    normalized_bounds: list[tuple[float, float]] = []
    for axis in range(3):
        origin = case.origin[axis]
        spacing = case.spacing[axis]
        maximum_index = float(case.sizes[axis] - 1)
        tolerance = 1.0e-6 * max(1.0, abs(origin), abs(spacing * maximum_index))

        coordinates = [vertex[axis] for vertex in vertices]
        physical_minimum = origin - spacing * case.allowed_halo_samples
        physical_maximum = origin + spacing * (
            maximum_index + case.allowed_halo_samples
        )
        require(
            min(coordinates) >= physical_minimum - tolerance
            and max(coordinates) <= physical_maximum + tolerance,
            f"{case.name}: axis {axis} bounds [{min(coordinates)}, {max(coordinates)}] "
            f"are outside allowed physical bounds [{physical_minimum}, {physical_maximum}]",
        )

        normalized = [(coordinate - origin) / spacing for coordinate in coordinates]
        normalized_bounds.append((min(normalized), max(normalized)))

    if case.require_center_crossing:
        for axis, (minimum, maximum) in enumerate(normalized_bounds):
            require(
                minimum < 2.0 and maximum > 3.0,
                f"{case.name}: normalized axis {axis} bounds [{minimum}, {maximum}] do not "
                "cross the center of the fixture",
            )


def connected_component_count(
    vertex_count: int, faces: list[tuple[int, int, int]]
) -> int:
    adjacency: list[set[int]] = [set() for _ in range(vertex_count)]
    used: set[int] = set()
    for first, second, third in faces:
        used.update((first, second, third))
        adjacency[first].update((second, third))
        adjacency[second].update((first, third))
        adjacency[third].update((first, second))

    components = 0
    remaining = set(used)
    while remaining:
        components += 1
        stack = [remaining.pop()]
        while stack:
            vertex = stack.pop()
            neighbors = adjacency[vertex] & remaining
            remaining.difference_update(neighbors)
            stack.extend(neighbors)
    return components


def require_component_coverage(
    case: Case,
    vertices: list[tuple[float, float, float]],
    faces: list[tuple[int, int, int]],
) -> None:
    components = connected_component_count(len(vertices), faces)
    require(
        components >= case.minimum_components,
        f"{case.name}: expected at least {case.minimum_components} connected components, "
        f"found {components}",
    )

    normalized = [
        tuple(
            (vertex[axis] - case.origin[axis]) / case.spacing[axis]
            for axis in range(3)
        )
        for vertex in vertices
    ]
    if case.name == "disconnected_slabs":
        require(
            any(vertex[0] < 0.75 for vertex in normalized)
            and any(vertex[0] > 1.25 for vertex in normalized),
            f"{case.name}: output does not cover both x-separated slabs",
        )
    if case.require_low_corner:
        require(
            any(all(coordinate < 0.75 for coordinate in vertex) for vertex in normalized),
            f"{case.name}: output omits the low-corner component",
        )
    if case.require_high_corner:
        require(
            any(all(coordinate > 0.25 for coordinate in vertex) for vertex in normalized),
            f"{case.name}: output omits the high-corner component",
        )


def run_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    temporary_root: pathlib.Path,
    case: Case,
    timeout: float,
) -> None:
    fixture = (fixture_dir / case.fixture).resolve()
    require(fixture.is_file(), f"missing fixture: {fixture}")
    output = temporary_root / f"{case.name}.off"
    command = [str(binary), "-o", str(output), case.isovalue, str(fixture)]

    try:
        process = subprocess.run(
            command,
            cwd=temporary_root,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired as error:
        raise AssertionError(f"{case.name}: CGAL mesher timed out after {timeout:g} seconds") from error

    require(
        process.returncode == 0,
        f"{case.name}: CGAL mesher exited {process.returncode}\n"
        f"command: {command!r}\nstdout:\n{process.stdout}\nstderr:\n{process.stderr}",
    )
    require(output.is_file(), f"{case.name}: CGAL mesher did not create {output}")
    vertices, faces = parse_off(output)
    require(vertices and faces, f"{case.name}: CGAL mesher produced an empty surface")
    require_physical_coordinates(case, vertices)
    require_component_coverage(case, vertices, faces)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=pathlib.Path)
    parser.add_argument("--fixture-dir", required=True, type=pathlib.Path)
    parser.add_argument("--timeout", default=300.0, type=float)
    arguments = parser.parse_args()
    if not math.isfinite(arguments.timeout) or arguments.timeout <= 0.0:
        parser.error("--timeout must be a finite positive number")
    return arguments


def main() -> int:
    arguments = parse_arguments()
    binary = arguments.binary.resolve()
    fixture_dir = arguments.fixture_dir.resolve()

    try:
        require(binary.is_file(), f"missing CGAL mesher binary: {binary}")
        require(fixture_dir.is_dir(), f"missing fixture directory: {fixture_dir}")
        with tempfile.TemporaryDirectory(prefix="vdc-cgal-mesher-test-") as temporary:
            temporary_root = pathlib.Path(temporary)
            for case in CASES:
                run_case(binary, fixture_dir, temporary_root, case, arguments.timeout)
    except (AssertionError, OSError) as error:
        print(f"CGAL mesher smoke test failed: {error}", file=sys.stderr)
        return 1

    print(f"CGAL mesher smoke test passed ({len(CASES)} cases)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
