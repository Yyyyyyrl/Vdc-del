#!/usr/bin/env python3
"""Check Package 8 OFF/PLY parity and registered coordinate corrections."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import subprocess
import sys
import tempfile
from typing import Any


SNAPSHOT_KEYS = (
    "byte_sha256",
    "byte_size",
    "vertex_count",
    "face_count",
    "bounds",
    "vertex_lines_sha256",
    "face_lines_sha256",
    "face_order_sha256",
    "first_faces",
    "last_faces",
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def parse_count(value: str, label: str) -> int:
    try:
        result = int(value)
    except ValueError as error:
        raise AssertionError(f"invalid {label}: {value!r}") from error
    require(result >= 0, f"negative {label}: {result}")
    return result


def parse_vertices(lines: list[str], start: int, count: int) -> list[tuple[float, float, float]]:
    vertices: list[tuple[float, float, float]] = []
    for offset in range(count):
        fields = lines[start + offset].split()
        require(len(fields) == 3, f"vertex {offset} does not have exactly three coordinates")
        try:
            vertex = tuple(float(field) for field in fields)
        except ValueError as error:
            raise AssertionError(f"vertex {offset} contains an invalid coordinate") from error
        require(all(math.isfinite(value) for value in vertex), f"vertex {offset} is non-finite")
        vertices.append(vertex)  # type: ignore[arg-type]
    return vertices


def parse_faces(
    lines: list[str], start: int, count: int, vertex_count: int
) -> list[tuple[int, int, int]]:
    faces: list[tuple[int, int, int]] = []
    for offset in range(count):
        fields = lines[start + offset].split()
        require(len(fields) == 4, f"face {offset} does not have exactly four fields")
        require(parse_count(fields[0], f"face {offset} size") == 3, f"face {offset} is not triangular")
        try:
            face = tuple(int(field) for field in fields[1:])
        except ValueError as error:
            raise AssertionError(f"face {offset} contains an invalid index") from error
        require(
            all(0 <= index < vertex_count for index in face),
            f"face {offset} contains an out-of-range index: {face}",
        )
        require(len(set(face)) == 3, f"face {offset} repeats an index: {face}")
        faces.append(face)  # type: ignore[arg-type]
    return faces


def parse_off(lines: list[str]) -> tuple[int, int, int]:
    require(len(lines) >= 2, "truncated OFF file")
    require(lines[0] == "OFF", "missing OFF magic")
    counts = lines[1].split()
    require(len(counts) == 3, "OFF count line does not have three fields")
    vertex_count = parse_count(counts[0], "OFF vertex count")
    face_count = parse_count(counts[1], "OFF face count")
    parse_count(counts[2], "OFF edge count")
    return 2, vertex_count, face_count


def parse_ply(lines: list[str]) -> tuple[int, int, int]:
    require(lines and lines[0] == "ply", "missing PLY magic")
    try:
        header_end = lines.index("end_header")
    except ValueError as error:
        raise AssertionError("truncated PLY header") from error
    header = lines[: header_end + 1]
    require("format ascii 1.0" in header, "legacy PLY is not ASCII 1.0")
    vertex_elements = [line for line in header if line.startswith("element vertex ")]
    face_elements = [line for line in header if line.startswith("element face ")]
    require(len(vertex_elements) == 1, "PLY must have exactly one vertex element")
    require(len(face_elements) == 1, "PLY must have exactly one face element")
    vertex_count = parse_count(vertex_elements[0].split()[2], "PLY vertex count")
    face_count = parse_count(face_elements[0].split()[2], "PLY face count")
    return header_end + 1, vertex_count, face_count


def mesh_snapshot(payload: bytes, output_format: str) -> dict[str, Any]:
    try:
        physical_lines = payload.decode("ascii").splitlines(keepends=True)
    except UnicodeDecodeError as error:
        raise AssertionError("legacy mesh is not ASCII") from error
    lines = [line.rstrip("\r\n") for line in physical_lines]

    if output_format == "off":
        vertex_start, vertex_count, face_count = parse_off(lines)
    elif output_format == "ply":
        vertex_start, vertex_count, face_count = parse_ply(lines)
    else:
        raise AssertionError(f"unsupported snapshot format: {output_format!r}")

    face_start = vertex_start + vertex_count
    expected_line_count = face_start + face_count
    require(
        len(lines) == expected_line_count,
        f"unexpected trailing or missing records: expected {expected_line_count}, got {len(lines)}",
    )
    vertices = parse_vertices(lines, vertex_start, vertex_count)
    faces = parse_faces(lines, face_start, face_count, vertex_count)
    require(vertices, "pin-down fixture unexpectedly produced an empty mesh")

    vertex_line_bytes = "".join(
        physical_lines[vertex_start : vertex_start + vertex_count]
    ).encode("ascii")
    face_line_bytes = "".join(
        physical_lines[face_start : face_start + face_count]
    ).encode("ascii")
    ordered_faces = "".join(f"{a},{b},{c}\n" for a, b, c in faces).encode("ascii")

    return {
        "byte_sha256": sha256_bytes(payload),
        "byte_size": len(payload),
        "vertex_count": vertex_count,
        "face_count": face_count,
        "bounds": {
            "min": [min(point[axis] for point in vertices) for axis in range(3)],
            "max": [max(point[axis] for point in vertices) for axis in range(3)],
        },
        "vertex_lines_sha256": sha256_bytes(vertex_line_bytes),
        "face_lines_sha256": sha256_bytes(face_line_bytes),
        "face_order_sha256": sha256_bytes(ordered_faces),
        "first_faces": [list(face) for face in faces[:4]],
        "last_faces": [list(face) for face in faces[-4:]],
    }


def expected_snapshot(case: dict[str, Any]) -> dict[str, Any]:
    snapshot = case.get("snapshot")
    require(isinstance(snapshot, dict), f"{case.get('name', '<unnamed>')}: missing snapshot")
    require(
        set(snapshot) == set(SNAPSHOT_KEYS),
        f"{case['name']}: snapshot keys differ from the schema",
    )
    return snapshot


def require_snapshot(case: dict[str, Any], payload: bytes, source: str) -> None:
    actual = mesh_snapshot(payload, case["output_format"])
    expected = expected_snapshot(case)
    require(
        actual == expected,
        f"{case['name']}: {source} content signature differs:\n"
        + json.dumps({"expected": expected, "actual": actual}, indent=2, sort_keys=True),
    )


def run_success_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    golden_dir: pathlib.Path,
    case: dict[str, Any],
    temporary_root: pathlib.Path,
    timeout: float,
) -> None:
    fixture = (fixture_dir / case["fixture"]).resolve()
    golden_path = (golden_dir / case["golden"]).resolve()
    require(fixture.is_file(), f"missing input fixture: {fixture}")
    require(golden_path.is_file(), f"missing tracked golden: {golden_path}")

    golden = golden_path.read_bytes()
    require_snapshot(case, golden, "tracked golden")

    legacy_name = case.get("legacy_golden")
    if legacy_name is not None:
        require(case.get("intended_change") == "IC-001",
                f"{case['name']}: corrected golden lacks the registered change ID")
        legacy_path = (golden_dir / legacy_name).resolve()
        require(legacy_path.is_file(), f"missing legacy comparison golden: {legacy_path}")
        legacy = mesh_snapshot(legacy_path.read_bytes(), case["output_format"])
        corrected = mesh_snapshot(golden, case["output_format"])
        for key in (
            "vertex_count",
            "face_count",
            "face_lines_sha256",
            "face_order_sha256",
            "first_faces",
            "last_faces",
        ):
            require(
                corrected[key] == legacy[key],
                f"{case['name']}: IC-001 changed non-coordinate mesh structure ({key})",
            )

    process_records: list[tuple[bytes, bytes, bytes]] = []
    for repetition in (1, 2):
        run_dir = temporary_root / f"{case['name']}-{repetition}"
        run_dir.mkdir(parents=True)
        output_name = case["output_filename"]
        output_path = run_dir / output_name
        command = [
            str(binary),
            f"-{case['output_format']}",
            "-o",
            output_name,
            str(case["isovalue"]),
            str(fixture),
        ]
        result = subprocess.run(
            command,
            cwd=run_dir,
            capture_output=True,
            timeout=timeout,
            check=False,
        )
        require(result.returncode == 0, f"{case['name']} run {repetition} exited {result.returncode}")
        require(result.stderr == b"", f"{case['name']} run {repetition} wrote stderr")
        require(output_path.is_file(), f"{case['name']} run {repetition} wrote no mesh")
        produced = output_path.read_bytes()
        require(
            produced == golden,
            f"{case['name']} run {repetition} byte mismatch: "
            f"expected {sha256_bytes(golden)}, got {sha256_bytes(produced)}",
        )
        require_snapshot(case, produced, f"run {repetition}")
        process_records.append((produced, result.stdout, result.stderr))

    require(process_records[0] == process_records[1], f"{case['name']} is nondeterministic")
    print(
        f"{case['name']}: {len(golden)} exact bytes, "
        f"{case['snapshot']['vertex_count']} vertices, {case['snapshot']['face_count']} faces"
    )


def normalize_failure_text(text: str, target: pathlib.Path, fixture: pathlib.Path) -> str:
    return text.replace(str(target), "<OUTPUT>").replace(str(fixture), "<FIXTURE>")


def run_output_open_failure(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    contract: dict[str, Any],
    temporary_root: pathlib.Path,
    timeout: float,
) -> None:
    fixture = (fixture_dir / contract["fixture"]).resolve()
    require(fixture.is_file(), f"missing output-open fixture: {fixture}")
    normalized_records: list[tuple[str, str]] = []

    sentinel_payload = contract["sentinel_text"].encode("utf-8")
    require(
        sha256_bytes(sentinel_payload) == contract["sentinel_sha256"],
        "output-open sentinel hash does not match the manifest",
    )

    for repetition in (1, 2):
        run_dir = temporary_root / f"output-open-failure-{repetition}"
        run_dir.mkdir(parents=True)
        sentinel = run_dir / "preserve-me.txt"
        sentinel.write_bytes(sentinel_payload)
        missing_parent = run_dir / "missing-parent"
        target = missing_parent / "mesh.off"
        require(not missing_parent.exists(), "failure parent unexpectedly exists before the run")

        command = [
            str(binary),
            f"-{contract['output_format']}",
            "-o",
            str(target),
            str(contract["isovalue"]),
            str(fixture),
        ]
        result = subprocess.run(
            command,
            cwd=run_dir,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        stdout = normalize_failure_text(result.stdout, target, fixture)
        stderr = normalize_failure_text(result.stderr, target, fixture)

        require(result.returncode == contract["returncode"], "output-open exit status changed")
        require(stderr == contract["normalized_stderr"], "output-open stderr changed")
        require(stdout.endswith(contract["normalized_stdout_suffix"]), "output-open stdout suffix changed")
        require(
            sha256_bytes(stdout.encode("utf-8")) == contract["normalized_stdout_sha256"],
            "output-open normalized stdout changed",
        )
        require(len(stdout) == contract["normalized_stdout_size"], "output-open stdout size changed")
        for forbidden in contract["forbidden_stdout"]:
            require(forbidden not in stdout, f"output-open failure printed forbidden success text: {forbidden}")
        require(target.exists() == contract["target_exists_after"], "output target presence changed")
        require(
            missing_parent.exists() == contract["parent_exists_after"],
            "output parent presence changed",
        )
        require(sentinel.is_file(), "output-open failure removed the sentinel")
        require(sentinel.read_bytes() == sentinel_payload, "output-open failure changed the sentinel")
        normalized_records.append((stdout, stderr))

    require(normalized_records[0] == normalized_records[1], "output-open failure text is nondeterministic")
    print("output_open_failure: exit/text and absent-target/preserved-sentinel behavior pinned")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=pathlib.Path)
    parser.add_argument("--fixture-dir", required=True, type=pathlib.Path)
    parser.add_argument(
        "--manifest",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[1]
        / "fixtures"
        / "mesh_io"
        / "legacy_hashes.json",
    )
    parser.add_argument("--timeout", type=float, default=120.0)
    args = parser.parse_args()

    binary = args.binary.resolve()
    fixture_dir = args.fixture_dir.resolve()
    manifest_path = args.manifest.resolve()
    require(binary.is_file(), f"missing vdc-del binary: {binary}")
    require(fixture_dir.is_dir(), f"missing fixture directory: {fixture_dir}")
    require(manifest_path.is_file(), f"missing mesh-I/O manifest: {manifest_path}")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    require(manifest.get("schema_version") == 1, "unsupported mesh-I/O manifest schema")
    cases = manifest.get("cases")
    require(isinstance(cases, list) and cases, "mesh-I/O manifest has no cases")

    with tempfile.TemporaryDirectory(prefix="vdc-mesh-io-snapshot-") as directory:
        temporary_root = pathlib.Path(directory)
        for case in cases:
            run_success_case(
                binary,
                fixture_dir,
                manifest_path.parent,
                case,
                temporary_root,
                args.timeout,
            )
        run_output_open_failure(
            binary,
            fixture_dir,
            manifest["output_open_failure"],
            temporary_root,
            args.timeout,
        )

    print(f"mesh I/O snapshot passed: {binary}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, OSError, ValueError, json.JSONDecodeError, subprocess.TimeoutExpired) as error:
        print(f"mesh I/O snapshot failed: {error}", file=sys.stderr)
        raise SystemExit(1)
