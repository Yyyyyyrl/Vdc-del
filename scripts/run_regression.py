#!/usr/bin/env python3
"""Capture and compare deterministic VDC-del characterization runs.

The driver intentionally uses only the Python standard library so it works in a
fresh checkout. It records process results, normalized output, produced-file
digests, and topology-independent mesh invariants. Local corpus cases can be
supplied through an alternate matrix without changing the driver.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict, deque
from typing import Any


ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_MATRIX = ROOT / "tests" / "characterization" / "matrix.json"
TIMING_RE = re.compile(r"(?i)(elapsed|time|timing)([^\n]*?)(\d+(?:\.\d+)?(?:e[+-]?\d+)?)")


def sha256(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalize(text: str, run_dir: pathlib.Path, fixture_dir: pathlib.Path) -> str:
    value = text.replace(str(run_dir), "<RUN_DIR>").replace(str(fixture_dir), "<FIXTURE_DIR>")
    value = value.replace(str(ROOT), "<SOURCE_DIR>")
    value = TIMING_RE.sub(lambda match: f"{match.group(1)}{match.group(2)}<TIME>", value)
    return value


def token_lines(path: pathlib.Path) -> list[list[str]]:
    lines: list[list[str]] = []
    with path.open("r", encoding="utf-8") as stream:
        for raw in stream:
            line = raw.split("#", 1)[0].strip()
            if line:
                lines.append(line.split())
    return lines


def read_off(path: pathlib.Path) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
    tokens = [token for line in token_lines(path) for token in line]
    if not tokens or tokens[0] != "OFF":
        raise ValueError(f"{path} is not an OFF mesh")
    cursor = 1
    vertex_count, face_count = int(tokens[cursor]), int(tokens[cursor + 1])
    cursor += 3
    vertices = []
    for _ in range(vertex_count):
        vertices.append(tuple(float(tokens[cursor + axis]) for axis in range(3)))
        cursor += 3
    faces: list[tuple[int, int, int]] = []
    for _ in range(face_count):
        size = int(tokens[cursor])
        cursor += 1
        polygon = [int(tokens[cursor + index]) for index in range(size)]
        cursor += size
        faces.extend((polygon[0], polygon[index], polygon[index + 1]) for index in range(1, size - 1))
    return vertices, faces


def read_ply(path: pathlib.Path) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
    with path.open("r", encoding="utf-8") as stream:
        first = stream.readline().strip()
        if first != "ply":
            raise ValueError(f"{path} is not a PLY mesh")
        vertex_count = face_count = 0
        while True:
            line = stream.readline()
            if not line:
                raise ValueError(f"truncated PLY header in {path}")
            fields = line.split()
            if fields[:2] == ["format", "ascii"]:
                pass
            elif fields[:2] == ["element", "vertex"]:
                vertex_count = int(fields[2])
            elif fields[:2] == ["element", "face"]:
                face_count = int(fields[2])
            elif fields and fields[0] == "end_header":
                break
        vertices = [tuple(float(value) for value in stream.readline().split()[:3]) for _ in range(vertex_count)]
        faces: list[tuple[int, int, int]] = []
        for _ in range(face_count):
            fields = [int(value) for value in stream.readline().split()]
            polygon = fields[1:1 + fields[0]]
            faces.extend((polygon[0], polygon[index], polygon[index + 1]) for index in range(1, len(polygon) - 1))
        return vertices, faces


def mesh_invariants(path: pathlib.Path) -> dict[str, Any]:
    vertices, faces = read_ply(path) if path.suffix.lower() == ".ply" else read_off(path)
    if any(not math.isfinite(value) for point in vertices for value in point):
        raise ValueError(f"non-finite vertex in {path}")
    if any(index < 0 or index >= len(vertices) for face in faces for index in face):
        raise ValueError(f"invalid face index in {path}")

    edges: set[tuple[int, int]] = set()
    adjacency: dict[int, set[int]] = defaultdict(set)
    for a, b, c in faces:
        for first, second in ((a, b), (b, c), (c, a)):
            edge = (min(first, second), max(first, second))
            edges.add(edge)
            adjacency[first].add(second)
            adjacency[second].add(first)

    active_vertices = set(index for face in faces for index in face)
    components = 0
    remaining = set(active_vertices)
    while remaining:
        components += 1
        queue = deque([remaining.pop()])
        while queue:
            for neighbor in adjacency[queue.popleft()]:
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    queue.append(neighbor)

    bounds = None
    if vertices:
        bounds = {
            "min": [min(point[axis] for point in vertices) for axis in range(3)],
            "max": [max(point[axis] for point in vertices) for axis in range(3)],
        }
    canonical_vertices = sorted(vertices)
    canonical_triangles = sorted(
        tuple(sorted((vertices[a], vertices[b], vertices[c])))
        for a, b, c in faces
    )
    canonical_payload = json.dumps(
        {"vertices": canonical_vertices, "triangles": canonical_triangles},
        separators=(",", ":"),
        sort_keys=True,
    ).encode("utf-8")
    return {
        "vertices": len(vertices),
        "triangles": len(faces),
        "edges": len(edges),
        "components": components,
        "euler_characteristic": len(active_vertices) - len(edges) + len(faces),
        "bounds": bounds,
        "canonical_sha256": hashlib.sha256(canonical_payload).hexdigest(),
    }


def output_records(directory: pathlib.Path) -> dict[str, Any]:
    records: dict[str, Any] = {}
    for path in sorted(item for item in directory.rglob("*") if item.is_file()):
        relative = path.relative_to(directory).as_posix()
        record: dict[str, Any] = {"sha256": sha256(path), "size": path.stat().st_size}
        if path.suffix.lower() in {".off", ".ply"}:
            try:
                record["mesh"] = mesh_invariants(path)
            except (UnicodeDecodeError, ValueError) as error:
                record["mesh_error"] = str(error).replace(str(directory), "<RUN_DIR>")
        elif path.suffix.lower() == ".json":
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
                record["json_keys"] = sorted(payload) if isinstance(payload, dict) else []
            except (UnicodeDecodeError, json.JSONDecodeError):
                pass
        records[relative] = record
    return records


def run_case(binary: pathlib.Path, fixture_dir: pathlib.Path, case: dict[str, Any], parent: pathlib.Path,
             repetition: int) -> dict[str, Any]:
    directory = parent / f"{case['name']}-{repetition}"
    directory.mkdir(parents=True, exist_ok=True)
    arguments = [argument.replace("{fixture}", str(fixture_dir)) for argument in case["arguments"]]
    command = [str(binary), *arguments]
    environment = os.environ.copy()
    environment["VDC_REGRESSION_RUN"] = "1"
    result = subprocess.run(command, cwd=directory, capture_output=True, text=True, env=environment, timeout=120)
    return {
        "name": case["name"],
        "arguments": case["arguments"],
        "returncode": result.returncode,
        "stdout": normalize(result.stdout, directory, fixture_dir),
        "stderr": normalize(result.stderr, directory, fixture_dir),
        "outputs": output_records(directory),
    }


def comparable(record: dict[str, Any]) -> dict[str, Any]:
    copy = json.loads(json.dumps(record))
    for relative, output in copy["outputs"].items():
        # Delaunay dump facets are an unordered structural artifact. Preserve
        # the canonical mesh signature but ignore emission ordering. All main
        # meshes, JSON, text, and trace files remain byte-exact comparisons.
        if pathlib.PurePosixPath(relative).name.startswith("delv_") and "mesh" in output:
            output.pop("sha256", None)
    return copy


def characterize(binary: pathlib.Path, fixture_dir: pathlib.Path, matrix_path: pathlib.Path,
                 output_dir: pathlib.Path) -> dict[str, Any]:
    matrix = json.loads(matrix_path.read_text(encoding="utf-8"))
    output_dir.mkdir(parents=True, exist_ok=True)
    for case in matrix["cases"]:
        for repetition in (1, 2):
            run_directory = output_dir / f"{case['name']}-{repetition}"
            if run_directory.exists():
                shutil.rmtree(run_directory)
    records = []
    nondeterministic = []
    for case in matrix["cases"]:
        first = run_case(binary, fixture_dir, case, output_dir, 1)
        second = run_case(binary, fixture_dir, case, output_dir, 2)
        if comparable(first) != comparable(second):
            nondeterministic.append(case["name"])
        records.append(first)
    manifest = {
        "schema_version": 1,
        "binary_sha256": sha256(binary),
        "matrix_sha256": sha256(matrix_path),
        "cases": records,
        "nondeterministic_cases": nondeterministic,
    }
    (output_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def compare_manifests(
    baseline: pathlib.Path,
    candidate: pathlib.Path,
    allowed_deviations: set[str] | None = None,
) -> int:
    before = json.loads(baseline.read_text(encoding="utf-8"))
    after = json.loads(candidate.read_text(encoding="utf-8"))
    before_cases = {case["name"]: comparable(case) for case in before["cases"]}
    after_cases = {case["name"]: comparable(case) for case in after["cases"]}
    deviations = []
    for name in sorted(before_cases.keys() | after_cases.keys()):
        if before_cases.get(name) != after_cases.get(name):
            deviations.append(name)
    allowed = allowed_deviations or set()
    registered = [name for name in deviations if name in allowed]
    unregistered = [name for name in deviations if name not in allowed]
    print(json.dumps({
        "deviations": deviations,
        "registered_deviations": registered,
        "unregistered_deviations": unregistered,
    }, indent=2))
    return 1 if unregistered else 0


def ensure_fixtures(fixture_dir: pathlib.Path) -> None:
    expected = fixture_dir / "sphere_float_gzip.nrrd"
    if expected.exists():
        return
    generator = ROOT / "tests" / "support" / "generate_fixtures.py"
    subprocess.run([os.environ.get("PYTHON", "python3"), str(generator), str(fixture_dir)], check=True)


def main() -> int:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)

    characterize_parser = subparsers.add_parser("characterize")
    characterize_parser.add_argument("--binary", required=True, type=pathlib.Path)
    characterize_parser.add_argument("--fixture-dir", required=True, type=pathlib.Path)
    characterize_parser.add_argument("--matrix", default=DEFAULT_MATRIX, type=pathlib.Path)
    characterize_parser.add_argument("--output-dir", required=True, type=pathlib.Path)

    compare_parser = subparsers.add_parser("compare")
    compare_parser.add_argument("--baseline", required=True, type=pathlib.Path)
    compare_parser.add_argument("--candidate", required=True, type=pathlib.Path)
    compare_parser.add_argument(
        "--allow-deviation",
        action="append",
        default=[],
        metavar="CASE",
        help="Permit a pre-registered characterization case deviation",
    )

    args = parser.parse_args()
    if args.command == "compare":
        return compare_manifests(
            args.baseline,
            args.candidate,
            set(args.allow_deviation),
        )

    binary = args.binary.resolve()
    fixture_dir = args.fixture_dir.resolve()
    output_dir = args.output_dir.resolve()
    ensure_fixtures(fixture_dir)
    manifest = characterize(binary, fixture_dir, args.matrix.resolve(), output_dir)
    if manifest["nondeterministic_cases"]:
        print("Non-deterministic cases: " + ", ".join(manifest["nondeterministic_cases"]))
        return 1
    print(f"Captured {len(manifest['cases'])} deterministic cases in {output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
