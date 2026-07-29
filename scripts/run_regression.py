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
import random
import re
import shutil
import subprocess
import sys
from collections import defaultdict, deque
from typing import Any


ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_MATRIX = ROOT / "tests" / "characterization" / "matrix.json"
DEFAULT_INTENDED_CHANGES = ROOT / "tests" / "characterization" / "intended_changes.json"
TIMING_RE = re.compile(r"(?i)(elapsed|time|timing)([^\n]*?)(\d+(?:\.\d+)?(?:e[+-]?\d+)?)")
TRACE_ENVIRONMENT = {
    "VDC_TRACE_SELFI_VERTICES",
    "VDC_TRACE_SELFI_VERTEX",
    "VDC_TRACE_SELFI_DUMP_DIR",
    "VDC_LOG_UNRESOLVED_A",
    "VDC_LOG_SELFI_WITHIN",
    "VDC_TRACE_SELFI_INTERSECTION_DETAILS",
}
SPOT_CHECK_CONFIGURATIONS = {
    "default": (),
    "legacy_sep": (
        "-use_sep_dir",
        "-move_cap_strict",
        "-sep_split",
        "2",
        "-sep_dist",
        "2",
    ),
}


class RegressionError(RuntimeError):
    """Raised for an invalid characterization input or unavailable gate tool."""


def validate_finite_json(value: Any, path: str = "$") -> None:
    """Reject JSON numbers that Python otherwise accepts as NaN or infinity."""
    if isinstance(value, float) and not math.isfinite(value):
        raise RegressionError(f"non-finite numeric value at {path}")
    if isinstance(value, dict):
        for key, item in value.items():
            validate_finite_json(item, f"{path}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            validate_finite_json(item, f"{path}[{index}]")


def strict_json_loads(text: str, context: str) -> Any:
    def reject_constant(token: str) -> Any:
        raise RegressionError(f"non-finite JSON token {token!r} in {context}")

    try:
        value = json.loads(text, parse_constant=reject_constant)
    except json.JSONDecodeError as error:
        raise RegressionError(f"could not parse JSON in {context}: {error}") from error
    validate_finite_json(value)
    return value


def strict_json_dumps(value: Any, **kwargs: Any) -> str:
    validate_finite_json(value)
    return json.dumps(value, allow_nan=False, **kwargs)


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


def read_off(
    path: pathlib.Path,
) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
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
        faces.extend(
            (polygon[0], polygon[index], polygon[index + 1])
            for index in range(1, size - 1)
        )
    return vertices, faces


def read_ply(
    path: pathlib.Path,
) -> tuple[list[tuple[float, float, float]], list[tuple[int, int, int]]]:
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
        vertices = [
            tuple(float(value) for value in stream.readline().split()[:3])
            for _ in range(vertex_count)
        ]
        faces: list[tuple[int, int, int]] = []
        for _ in range(face_count):
            fields = [int(value) for value in stream.readline().split()]
            polygon = fields[1:1 + fields[0]]
            faces.extend(
                (polygon[0], polygon[index], polygon[index + 1])
                for index in range(1, len(polygon) - 1)
            )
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
    canonical_payload = strict_json_dumps(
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


def mesh_bbox_diagonal(path: pathlib.Path) -> float:
    vertices, _ = read_off(path)
    if not vertices:
        return 0.0
    minimum = [min(vertex[axis] for vertex in vertices) for axis in range(3)]
    maximum = [max(vertex[axis] for vertex in vertices) for axis in range(3)]
    return math.sqrt(sum((maximum[axis] - minimum[axis]) ** 2 for axis in range(3)))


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
                if (
                    isinstance(payload, dict)
                    and "schema_version" in payload
                    and "phase_seconds" in payload
                ):
                    # Statistics documents carry wall-clock timings. Hash a
                    # canonical form with the volatile values zeroed so the
                    # determinism double-run and cross-revision comparison see
                    # only stable content (the stdout <TIME> normalization
                    # applied to JSON). Size is dropped for the same reason:
                    # timing digit counts vary run to run.
                    stable = dict(payload)
                    stable["phase_seconds"] = {
                        key: 0.0 for key in payload.get("phase_seconds", {})
                    }
                    stable["total_seconds"] = 0.0
                    canonical = json.dumps(stable, sort_keys=True).encode("utf-8")
                    record["sha256"] = hashlib.sha256(canonical).hexdigest()
                    record.pop("size", None)
            except (UnicodeDecodeError, json.JSONDecodeError):
                pass
        records[relative] = record
    return records


def load_matrix(path: pathlib.Path) -> dict[str, Any]:
    try:
        matrix = strict_json_loads(
            path.read_text(encoding="utf-8"), f"characterization matrix {path}"
        )
    except (OSError, RegressionError) as error:
        raise RegressionError(f"could not read characterization matrix {path}: {error}") from error
    if not isinstance(matrix, dict) or not isinstance(matrix.get("cases"), list):
        raise RegressionError("characterization matrix root needs a cases array")
    if matrix.get("schema_version") != 2:
        raise RegressionError("characterization matrix needs schema_version 2")
    names: set[str] = set()
    for index, case in enumerate(matrix["cases"]):
        if not isinstance(case, dict) or not isinstance(case.get("name"), str):
            raise RegressionError(f"characterization case {index} needs a string name")
        name = case["name"]
        if not name or name in names or pathlib.PurePath(name).name != name:
            raise RegressionError(
                f"characterization case name is empty, duplicated, or unsafe: {name!r}"
            )
        names.add(name)
        arguments = case.get("arguments")
        if not isinstance(arguments, list) or not all(
            isinstance(value, str) for value in arguments
        ):
            raise RegressionError(f"characterization case {name} arguments must be a string array")
        environment = case.get("environment", {})
        if not isinstance(environment, dict) or not all(
            isinstance(key, str) and isinstance(value, str)
            for key, value in environment.items()
        ):
            raise RegressionError(f"characterization case {name} environment must map strings")
        unsupported = set(environment) - TRACE_ENVIRONMENT
        if unsupported:
            raise RegressionError(
                f"characterization case {name} declares unsupported environment toggle(s): "
                + ", ".join(sorted(unsupported))
            )
        expected_observable = case.get("expected_observable")
        if environment and not isinstance(expected_observable, bool):
            raise RegressionError(
                f"characterization case {name} with environment toggles needs "
                "boolean expected_observable"
            )
        if not environment and expected_observable is not None:
            raise RegressionError(
                f"characterization case {name} sets expected_observable without environment toggles"
            )
        observation_target = case.get("observation_target")
        control_environment = case.get("control_environment")
        if environment:
            if not isinstance(observation_target, str) or observation_target not in environment:
                raise RegressionError(
                    f"characterization case {name} observation_target must name one declared toggle"
                )
            if not isinstance(control_environment, dict) or not all(
                isinstance(key, str) and isinstance(value, str)
                for key, value in control_environment.items()
            ):
                raise RegressionError(
                    f"characterization case {name} control_environment must map strings"
                )
            if set(control_environment) != set(environment) - {observation_target} or any(
                control_environment[key] != environment[key] for key in control_environment
            ):
                raise RegressionError(
                    f"characterization case {name} control_environment must preserve every "
                    "companion toggle and remove only observation_target"
                )
        elif observation_target is not None or control_environment is not None:
            raise RegressionError(
                f"characterization case {name} declares an observation control without toggles"
            )
        observation_note = case.get("observation_note")
        if observation_note is not None and not isinstance(observation_note, str):
            raise RegressionError(
                f"characterization case {name} observation_note must be a string"
            )
    return matrix


def expand(value: str, run_dir: pathlib.Path, fixture_dir: pathlib.Path) -> str:
    return value.replace("{fixture}", str(fixture_dir)).replace("{run}", str(run_dir))


def fixture_records(matrix: dict[str, Any], fixture_dir: pathlib.Path) -> dict[str, Any]:
    prefix = "{fixture}/"
    relatives = {
        argument[len(prefix):]
        for case in matrix["cases"]
        for argument in case["arguments"]
        if argument.startswith(prefix)
    }
    records = {}
    for relative in sorted(relatives):
        path = fixture_dir / relative
        records[relative] = (
            {"exists": True, "size": path.stat().st_size, "sha256": sha256(path)}
            if path.is_file()
            else {"exists": False}
        )
    return records


def run_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    case: dict[str, Any],
    parent: pathlib.Path,
    repetition: int,
) -> dict[str, Any]:
    directory = parent / f"{case['name']}-{repetition}"
    directory.mkdir(parents=True, exist_ok=True)
    arguments = [expand(argument, directory, fixture_dir) for argument in case["arguments"]]
    command = [str(binary), *arguments]
    environment = os.environ.copy()
    for name in TRACE_ENVIRONMENT:
        environment.pop(name, None)
    environment["VDC_REGRESSION_RUN"] = "1"
    environment.update(
        {
            name: expand(value, directory, fixture_dir)
            for name, value in case.get("environment", {}).items()
        }
    )
    result = subprocess.run(
        command,
        cwd=directory,
        capture_output=True,
        text=True,
        env=environment,
        timeout=120,
    )
    return {
        "name": case["name"],
        "arguments": case["arguments"],
        "environment": case.get("environment", {}),
        "returncode": result.returncode,
        "stdout": normalize(result.stdout, directory, fixture_dir),
        "stderr": normalize(result.stderr, directory, fixture_dir),
        "outputs": output_records(directory),
    }


def comparable(record: dict[str, Any]) -> dict[str, Any]:
    copy = strict_json_loads(strict_json_dumps(record), "characterization record copy")
    for relative, output in copy["outputs"].items():
        # Delaunay dump facets are an unordered structural artifact. Preserve
        # the canonical mesh signature but ignore emission ordering. All main
        # meshes, JSON, text, and trace files remain byte-exact comparisons.
        if pathlib.PurePosixPath(relative).name.startswith("delv_") and "mesh" in output:
            output.pop("sha256", None)
    return copy


def observable_behavior(record: dict[str, Any]) -> dict[str, Any]:
    normalized = comparable(record)
    return {
        key: normalized[key]
        for key in ("returncode", "stdout", "stderr", "outputs")
    }


def characterize(binary: pathlib.Path, fixture_dir: pathlib.Path, matrix_path: pathlib.Path,
                 output_dir: pathlib.Path) -> dict[str, Any]:
    matrix = load_matrix(matrix_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    for case in matrix["cases"]:
        run_names = [case["name"]]
        if "expected_observable" in case:
            run_names.append(f"{case['name']}-environment-control")
        for run_name in run_names:
            for repetition in (1, 2):
                run_directory = output_dir / f"{run_name}-{repetition}"
                if run_directory.exists():
                    shutil.rmtree(run_directory)
    records = []
    nondeterministic = []
    environment_expectation_failures = []
    for case in matrix["cases"]:
        first = run_case(binary, fixture_dir, case, output_dir, 1)
        second = run_case(binary, fixture_dir, case, output_dir, 2)
        if comparable(first) != comparable(second):
            nondeterministic.append(case["name"])
        if "expected_observable" in case:
            control_case = {
                **case,
                "name": f"{case['name']}-environment-control",
                "environment": case["control_environment"],
            }
            control_case.pop("expected_observable", None)
            control_case.pop("observation_target", None)
            control_case.pop("control_environment", None)
            control_case.pop("observation_note", None)
            control_first = run_case(binary, fixture_dir, control_case, output_dir, 1)
            control_second = run_case(binary, fixture_dir, control_case, output_dir, 2)
            control_deterministic = comparable(control_first) == comparable(control_second)
            if not control_deterministic and case["name"] not in nondeterministic:
                nondeterministic.append(case["name"])
            observed = observable_behavior(first) != observable_behavior(control_first)
            expected = case["expected_observable"]
            first["environment_observation"] = {
                "target": case["observation_target"],
                "control_environment": case["control_environment"],
                "expected_observable": expected,
                "observed": observed,
                "control_deterministic": control_deterministic,
            }
            if observed != expected:
                environment_expectation_failures.append(
                    {
                        "case": case["name"],
                        "expected_observable": expected,
                        "observed": observed,
                    }
                )
        records.append(first)
    manifest = {
        "schema_version": 2,
        "binary_sha256": sha256(binary),
        "matrix_sha256": sha256(matrix_path),
        "fixtures": fixture_records(matrix, fixture_dir),
        "cases": records,
        "nondeterministic_cases": nondeterministic,
        "environment_expectation_failures": environment_expectation_failures,
    }
    (output_dir / "manifest.json").write_text(
        strict_json_dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return manifest


def load_manifest(path: pathlib.Path) -> dict[str, Any]:
    try:
        manifest = strict_json_loads(
            path.read_text(encoding="utf-8"), f"characterization manifest {path}"
        )
    except (OSError, RegressionError) as error:
        raise RegressionError(
            f"could not read characterization manifest {path}: {error}"
        ) from error
    if not isinstance(manifest, dict) or not isinstance(manifest.get("cases"), list):
        raise RegressionError(f"invalid characterization manifest: {path}")
    if manifest.get("schema_version") != 2 or not isinstance(manifest.get("fixtures"), dict):
        raise RegressionError(f"characterization manifest needs schema_version 2: {path}")
    if not manifest["cases"]:
        raise RegressionError(f"characterization manifest contains no cases: {path}")
    names = [case.get("name") for case in manifest["cases"] if isinstance(case, dict)]
    if len(names) != len(manifest["cases"]) or any(
        not isinstance(name, str) or not name for name in names
    ):
        raise RegressionError(f"characterization manifest contains a case without a name: {path}")
    if len(set(names)) != len(names):
        raise RegressionError(f"characterization manifest contains duplicate case names: {path}")
    for case in manifest["cases"]:
        outputs = case.get("outputs")
        if not isinstance(outputs, dict):
            raise RegressionError(
                f"characterization case {case['name']} has invalid outputs: {path}"
            )
        for relative, record in outputs.items():
            if (
                not isinstance(relative, str)
                or not isinstance(record, dict)
                or not isinstance(record.get("sha256"), str)
                or not isinstance(record.get("size"), int)
                or record["size"] < 0
                or ("mesh" in record and not isinstance(record["mesh"], dict))
            ):
                raise RegressionError(
                    f"characterization case {case['name']} has invalid output {relative!r}: {path}"
                )
    return manifest


def load_intended_changes(
    path: pathlib.Path, case_names: set[str], through_package: int
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    try:
        register = strict_json_loads(
            path.read_text(encoding="utf-8"), f"intended-change register {path}"
        )
    except (OSError, RegressionError) as error:
        raise RegressionError(f"could not read intended-change register {path}: {error}") from error
    if not isinstance(register, dict) or register.get("schema_version") != 1:
        raise RegressionError("intended-change register needs schema_version 1")
    entries = register.get("entries")
    if not isinstance(entries, list):
        raise RegressionError("intended-change register needs an entries array")

    active: dict[str, list[dict[str, Any]]] = defaultdict(list)
    identifiers: set[str] = set()
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("id"), str):
            raise RegressionError("each intended-change entry needs a string id")
        identifier = entry["id"]
        if identifier in identifiers:
            raise RegressionError(f"duplicate intended-change id: {identifier}")
        identifiers.add(identifier)
        introduced_in = entry.get("introduced_in")
        cases = entry.get("matrix_cases")
        if not isinstance(introduced_in, int) or introduced_in < 1 or introduced_in > 12:
            raise RegressionError(f"{identifier} needs introduced_in in [1, 12]")
        if not isinstance(cases, list) or not all(isinstance(name, str) for name in cases):
            raise RegressionError(f"{identifier} matrix_cases must be a string array")
        allowed_paths = entry.get("allowed_paths", [])
        if not isinstance(allowed_paths, list) or not all(
            isinstance(pattern, str) and pattern for pattern in allowed_paths
        ):
            raise RegressionError(f"{identifier} allowed_paths must be a string array")
        case_allowed_paths = entry.get("case_allowed_paths")
        if case_allowed_paths is not None:
            if allowed_paths:
                raise RegressionError(
                    f"{identifier} cannot combine allowed_paths with case_allowed_paths"
                )
            if not isinstance(case_allowed_paths, dict) or set(case_allowed_paths) != set(cases):
                raise RegressionError(
                    f"{identifier} case_allowed_paths must have exactly its matrix case keys"
                )
            if not all(
                isinstance(paths, list)
                and paths
                and all(isinstance(item, str) and item for item in paths)
                for paths in case_allowed_paths.values()
            ):
                raise RegressionError(
                    f"{identifier} case_allowed_paths values must be nonempty string arrays"
                )
        elif cases and not allowed_paths:
            raise RegressionError(f"{identifier} needs allowed paths for its matrix cases")
        registered_paths = [
            item
            for paths in (case_allowed_paths or {}).values()
            for item in paths
        ] + allowed_paths
        if any("*" in item or "?" in item for item in registered_paths):
            raise RegressionError(f"{identifier} allowed paths must be exact, without wildcards")
        mesh_distance = entry.get("mesh_distance")
        if mesh_distance is not None and mesh_distance != "record_only":
            if not isinstance(mesh_distance, dict) or set(mesh_distance) != {"max_relative"}:
                raise RegressionError(
                    f"{identifier} mesh_distance must be record_only or a max_relative object"
                )
            limit = mesh_distance["max_relative"]
            if (
                not isinstance(limit, (int, float))
                or isinstance(limit, bool)
                or not math.isfinite(float(limit))
                or limit < 0
            ):
                raise RegressionError(
                    f"{identifier} mesh_distance max_relative must be finite and nonnegative"
                )
        unknown = set(cases) - case_names
        if unknown:
            raise RegressionError(
                f"{identifier} names unknown characterization case(s): "
                + ", ".join(sorted(unknown))
            )
        if introduced_in <= through_package:
            for name in cases:
                active_entry = dict(entry)
                if case_allowed_paths is not None:
                    active_entry["allowed_paths"] = case_allowed_paths[name]
                active[name].append(active_entry)
    return active, register


def difference_paths(before: Any, after: Any, prefix: str = "") -> list[str]:
    if type(before) is not type(after):
        return [prefix]
    if isinstance(before, dict):
        differences = []
        for key in sorted(before.keys() | after.keys()):
            path = f"{prefix}.{key}" if prefix else key
            if key not in before or key not in after:
                differences.append(path)
            else:
                differences.extend(difference_paths(before[key], after[key], path))
        return differences
    if isinstance(before, list):
        if len(before) != len(after):
            return [f"{prefix}.length"]
        differences = []
        for index, (before_item, after_item) in enumerate(zip(before, after)):
            differences.extend(
                difference_paths(before_item, after_item, f"{prefix}[{index}]")
            )
        return differences
    return [] if before == after else [prefix]


def registered_difference(
    paths: list[str], registrations: list[dict[str, Any]]
) -> tuple[bool, list[str]]:
    patterns = [
        pattern
        for entry in registrations
        for pattern in entry.get("allowed_paths", [])
    ]
    disallowed = [
        path
        for path in paths
        if path not in patterns
    ]
    return bool(registrations) and not disallowed, disallowed


def parse_mesh_distance(output: str) -> tuple[float, float, float]:
    try:
        values = tuple(float(value) for value in output.strip().split(","))
    except ValueError as error:
        raise RegressionError(f"could not parse vdc-meshdist output: {output!r}") from error
    if len(values) != 3 or any(not math.isfinite(value) or value < 0.0 for value in values):
        raise RegressionError(f"invalid vdc-meshdist output: {output!r}")
    return values


def mesh_distance_limit(
    registrations: list[dict[str, Any]], default_limit: float
) -> float | None:
    policies = [entry.get("mesh_distance") for entry in registrations]
    policies = [policy for policy in policies if policy is not None]
    if any(policy == "record_only" for policy in policies):
        return None
    limits = [
        float(policy["max_relative"])
        for policy in policies
        if isinstance(policy, dict)
    ]
    return max([default_limit, *limits])


def compare_meshes(
    binary: pathlib.Path,
    baseline_manifest: pathlib.Path,
    candidate_manifest: pathlib.Path,
    before_cases: dict[str, dict[str, Any]],
    after_cases: dict[str, dict[str, Any]],
    registrations: dict[str, list[dict[str, Any]]],
    subdivision: int,
    default_limit: float,
) -> tuple[list[dict[str, Any]], list[str]]:
    if not binary.is_file() or not os.access(binary, os.X_OK):
        raise RegressionError(f"vdc-meshdist is not executable: {binary}")
    results: list[dict[str, Any]] = []
    failures: list[str] = []
    for name in sorted(before_cases.keys() & after_cases.keys()):
        before_outputs = before_cases[name].get("outputs", {})
        after_outputs = after_cases[name].get("outputs", {})
        common = sorted(before_outputs.keys() & after_outputs.keys())
        for relative in common:
            if pathlib.PurePosixPath(relative).suffix.lower() != ".off":
                continue
            before_mesh = before_outputs[relative].get("mesh", {})
            after_mesh = after_outputs[relative].get("mesh", {})
            if before_mesh.get("triangles", 0) <= 0 or after_mesh.get("triangles", 0) <= 0:
                continue
            before_path = baseline_manifest.parent / f"{name}-1" / relative
            after_path = candidate_manifest.parent / f"{name}-1" / relative
            expected_before_sha = before_outputs[relative].get("sha256")
            expected_after_sha = after_outputs[relative].get("sha256")
            actual_before_sha = sha256(before_path) if before_path.is_file() else None
            actual_after_sha = sha256(after_path) if after_path.is_file() else None
            if (
                actual_before_sha != expected_before_sha
                or actual_after_sha != expected_after_sha
            ):
                results.append(
                    {
                        "case": name,
                        "output": relative,
                        "status": "failed",
                        "error": "retained OFF bytes do not match their manifests",
                        "baseline_expected_sha256": expected_before_sha,
                        "baseline_actual_sha256": actual_before_sha,
                        "candidate_expected_sha256": expected_after_sha,
                        "candidate_actual_sha256": actual_after_sha,
                    }
                )
                failures.append(f"{name}:{relative}: retained OFF bytes changed after capture")
                continue
            bbox_diagonal = mesh_bbox_diagonal(before_path)
            command = [
                str(binary),
                "-sub",
                str(subdivision),
                "-terse",
                str(before_path),
                str(after_path),
            ]
            completed = subprocess.run(command, capture_output=True, text=True, timeout=120)
            record: dict[str, Any] = {
                "case": name,
                "output": relative,
                "command": command,
                "returncode": completed.returncode,
            }
            if completed.returncode != 0:
                record.update({"status": "failed", "stderr": completed.stderr})
                failures.append(f"{name}:{relative}: vdc-meshdist failed")
                results.append(record)
                continue
            hausdorff, mean_ab, mean_ba = parse_mesh_distance(completed.stdout)
            relative_limit = mesh_distance_limit(registrations.get(name, []), default_limit)
            absolute_limit = (
                None if relative_limit is None else relative_limit * bbox_diagonal
            )
            status = "recorded" if absolute_limit is None else "passed"
            if absolute_limit is not None and hausdorff > absolute_limit:
                status = "failed"
                failures.append(
                    f"{name}:{relative}: sampled Hausdorff {hausdorff:.17g} exceeds "
                    f"{absolute_limit:.17g} ({relative_limit:.17g} x bbox diagonal)"
                )
            record.update(
                {
                    "status": status,
                    "sampled_hausdorff": hausdorff,
                    "mean_baseline_to_candidate": mean_ab,
                    "mean_candidate_to_baseline": mean_ba,
                    "bbox_diagonal": bbox_diagonal,
                    "maximum_relative": relative_limit,
                    "maximum_allowed": absolute_limit,
                }
            )
            results.append(record)
    return results, failures


def compare_manifests(
    baseline: pathlib.Path,
    candidate: pathlib.Path,
    intended_changes: pathlib.Path,
    through_package: int,
    meshdist: pathlib.Path | None = None,
    mesh_subdivision: int = 4,
    max_mesh_distance: float = 1e-12,
    output: pathlib.Path | None = None,
    require_mesh_distance: bool = False,
) -> int:
    if require_mesh_distance and meshdist is None:
        raise RegressionError("--require-mesh-distance requires --meshdist")
    before = load_manifest(baseline)
    after = load_manifest(candidate)
    raw_before_cases = {case["name"]: case for case in before["cases"]}
    raw_after_cases = {case["name"]: case for case in after["cases"]}
    before_cases = {name: comparable(case) for name, case in raw_before_cases.items()}
    after_cases = {name: comparable(case) for name, case in raw_after_cases.items()}
    case_names = set(before_cases) | set(after_cases)
    registrations, register = load_intended_changes(
        intended_changes, case_names, through_package
    )
    deviations = []
    deviation_paths: dict[str, list[str]] = {}
    for name in sorted(before_cases.keys() | after_cases.keys()):
        if before_cases.get(name) != after_cases.get(name):
            deviations.append(name)
            deviation_paths[name] = difference_paths(
                before_cases.get(name), after_cases.get(name)
            )
    registration_results = {
        name: registered_difference(deviation_paths[name], registrations.get(name, []))
        for name in deviations
    }
    registered = [name for name in deviations if registration_results[name][0]]
    unregistered = [name for name in deviations if not registration_results[name][0]]
    manifest_failures = []
    if before.get("matrix_sha256") != after.get("matrix_sha256"):
        manifest_failures.append("baseline and candidate use different characterization matrices")
    if before.get("fixtures") != after.get("fixtures"):
        manifest_failures.append("baseline and candidate use different fixture bytes")
    if before.get("nondeterministic_cases"):
        manifest_failures.append("baseline manifest contains nondeterministic cases")
    if after.get("nondeterministic_cases"):
        manifest_failures.append("candidate manifest contains nondeterministic cases")
    if before.get("environment_expectation_failures"):
        manifest_failures.append(
            "baseline manifest contains environment-observability expectation failures"
        )
    if after.get("environment_expectation_failures"):
        manifest_failures.append(
            "candidate manifest contains environment-observability expectation failures"
        )

    distance_records: list[dict[str, Any]] = []
    distance_failures: list[str] = []
    if meshdist is not None:
        distance_records, distance_failures = compare_meshes(
            meshdist.resolve(),
            baseline.resolve(),
            candidate.resolve(),
            raw_before_cases,
            raw_after_cases,
            registrations,
            mesh_subdivision,
            max_mesh_distance,
        )
        if require_mesh_distance and not distance_records:
            distance_failures.append("no comparable nonempty OFF meshes were available")

    report = {
        "schema_version": 1,
        "baseline": str(baseline.resolve()),
        "candidate": str(candidate.resolve()),
        "intended_changes": {
            "path": str(intended_changes.resolve()),
            "sha256": sha256(intended_changes),
            "baseline_revision": register.get("baseline_revision"),
            "through_package": through_package,
        },
        "deviations": deviations,
        "registered_deviations": [
            {
                "case": name,
                "change_ids": [entry["id"] for entry in registrations[name]],
                "paths": deviation_paths[name],
            }
            for name in registered
        ],
        "unregistered_deviations": [
            {
                "case": name,
                "paths": deviation_paths[name],
                "disallowed_paths": registration_results[name][1],
                "candidate_change_ids": [
                    entry["id"] for entry in registrations.get(name, [])
                ],
            }
            for name in unregistered
        ],
        "manifest_failures": manifest_failures,
        "mesh_distance": {
            "enabled": meshdist is not None,
            "required": require_mesh_distance,
            "maximum_relative_default": max_mesh_distance,
            "records": distance_records,
            "failures": distance_failures,
        },
    }
    rendered = strict_json_dumps(report, indent=2, sort_keys=True) + "\n"
    print(rendered, end="")
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(rendered, encoding="utf-8")
    return 1 if unregistered or manifest_failures or distance_failures else 0


def command_record(
    command: list[str], cwd: pathlib.Path, timeout: float, environment: dict[str, str] | None = None
) -> dict[str, Any]:
    try:
        completed = subprocess.run(
            command,
            cwd=cwd,
            capture_output=True,
            text=True,
            env=environment,
            timeout=timeout,
        )
        return {
            "command": command,
            "cwd": str(cwd),
            "returncode": completed.returncode,
            "timed_out": False,
            "stdout": completed.stdout,
            "stderr": completed.stderr,
        }
    except subprocess.TimeoutExpired as error:
        stdout = (
            error.stdout.decode(errors="replace")
            if isinstance(error.stdout, bytes)
            else error.stdout
        )
        stderr = (
            error.stderr.decode(errors="replace")
            if isinstance(error.stderr, bytes)
            else error.stderr
        )
        return {
            "command": command,
            "cwd": str(cwd),
            "returncode": None,
            "timed_out": True,
            "stdout": stdout or "",
            "stderr": stderr or "",
        }


def ensure_executable(path: pathlib.Path, label: str) -> pathlib.Path:
    resolved = path.expanduser().resolve()
    if not resolved.is_file() or not os.access(resolved, os.X_OK):
        raise RegressionError(f"{label} is not executable: {resolved}")
    return resolved


def spot_check_isovalue(seed: int, index: int, maximum: int) -> str:
    generator = random.Random((seed << 16) ^ index)
    return f"{generator.randrange(5, maximum - 5)}.5"


def run_random_spot_check(args: argparse.Namespace) -> int:
    baseline_binary = ensure_executable(args.baseline_binary, "baseline vdc-del")
    candidate_binary = ensure_executable(args.candidate_binary, "candidate vdc-del")
    ijkgenscalar = ensure_executable(args.ijkgenscalar, "ijkgenscalar")
    meshdist = ensure_executable(args.meshdist, "vdc-meshdist")
    if args.max_value <= 10:
        raise RegressionError("--max-value must be greater than 10")

    output_dir = args.output_dir.expanduser().resolve()
    fields_dir = output_dir / "fields"
    meshes_dir = output_dir / "meshes"
    fields_dir.mkdir(parents=True, exist_ok=True)
    meshes_dir.mkdir(parents=True, exist_ok=True)
    configuration_names = args.configuration or list(SPOT_CHECK_CONFIGURATIONS)
    cases: list[dict[str, Any]] = []
    generation: list[dict[str, Any]] = []
    failures: list[str] = []

    for field_index in range(args.fields):
        seed = args.seed + field_index * 1000
        field = fields_dir / f"field_{field_index}_seed_{seed}.nrrd"
        field.unlink(missing_ok=True)
        generation_command = [
            str(ijkgenscalar),
            "-field",
            "randomP",
            "-dim",
            "3",
            "-asize",
            str(args.dimension),
            "-maxexp",
            "2",
            "-base",
            str(args.max_value),
            "-seed",
            str(seed),
            str(field),
        ]
        generated = command_record(generation_command, output_dir, args.timeout)
        generated.update({"field_index": field_index, "seed": seed, "output": str(field)})
        generation.append(generated)
        if generated["returncode"] != 0 or not field.is_file():
            failures.append(f"field {field_index} generation failed")
            continue
        generated["field_sha256"] = sha256(field)

        for isovalue_index in range(args.isovalues):
            isovalue = spot_check_isovalue(seed, isovalue_index, args.max_value)
            for configuration_name in configuration_names:
                configuration = SPOT_CHECK_CONFIGURATIONS[configuration_name]
                case_name = (
                    f"field_{field_index}_seed_{seed}__iso_{isovalue}__{configuration_name}"
                )
                case: dict[str, Any] = {
                    "name": case_name,
                    "field": str(field),
                    "field_sha256": generated["field_sha256"],
                    "seed": seed,
                    "isovalue": isovalue,
                    "configuration": {
                        "name": configuration_name,
                        "arguments": list(configuration),
                    },
                    "runs": {},
                    "failures": [],
                }
                successful_meshes: dict[str, pathlib.Path] = {}
                for role, binary in (
                    ("baseline", baseline_binary),
                    ("candidate", candidate_binary),
                ):
                    executions = []
                    mesh_hashes = []
                    first_mesh: pathlib.Path | None = None
                    for repetition in (1, 2):
                        mesh = meshes_dir / f"{case_name}__{role}_{repetition}.off"
                        mesh.unlink(missing_ok=True)
                        command = [
                            str(binary),
                            "-off",
                            "-o",
                            str(mesh),
                            *configuration,
                            isovalue,
                            str(field),
                        ]
                        environment = os.environ.copy()
                        for name in TRACE_ENVIRONMENT:
                            environment.pop(name, None)
                        environment["VDC_REGRESSION_RUN"] = "1"
                        field_sha256_before = sha256(field) if field.is_file() else None
                        execution = command_record(command, output_dir, args.timeout, environment)
                        field_sha256_after = sha256(field) if field.is_file() else None
                        execution["output"] = str(mesh)
                        execution["field_sha256_before"] = field_sha256_before
                        execution["field_sha256_after"] = field_sha256_after
                        executions.append(execution)
                        if field_sha256_before != case["field_sha256"]:
                            case["failures"].append(
                                f"{role} repetition {repetition} did not receive the generated "
                                "field bytes"
                            )
                        if field_sha256_after != case["field_sha256"]:
                            case["failures"].append(
                                f"{role} repetition {repetition} mutated the generated field"
                            )
                        if execution["returncode"] == 0 and mesh.is_file():
                            mesh_hashes.append(sha256(mesh))
                            if first_mesh is None:
                                first_mesh = mesh
                        else:
                            case["failures"].append(f"{role} repetition {repetition} failed")
                    deterministic = len(mesh_hashes) == 2 and len(set(mesh_hashes)) == 1
                    if not deterministic:
                        case["failures"].append(f"{role} output is not deterministic")
                    elif first_mesh is not None:
                        successful_meshes[role] = first_mesh
                    case["runs"][role] = {
                        "binary_sha256": sha256(binary),
                        "executions": executions,
                        "mesh_sha256_per_repetition": mesh_hashes,
                        "deterministic": deterministic,
                    }

                if set(successful_meshes) == {"baseline", "candidate"}:
                    mesh_integrity_ok = True
                    for role, mesh in successful_meshes.items():
                        expected_mesh_sha = case["runs"][role][
                            "mesh_sha256_per_repetition"
                        ][0]
                        actual_mesh_sha = sha256(mesh) if mesh.is_file() else None
                        if actual_mesh_sha != expected_mesh_sha:
                            mesh_integrity_ok = False
                            case["failures"].append(
                                f"{role} retained OFF bytes changed before distance measurement"
                            )
                    if not mesh_integrity_ok:
                        case["mesh_distance"] = {
                            "error": "retained OFF bytes failed integrity verification"
                        }
                    else:
                        bbox_diagonal = mesh_bbox_diagonal(successful_meshes["baseline"])
                        absolute_limit = args.max_mesh_distance * bbox_diagonal
                        distance_command = [
                            str(meshdist),
                            "-sub",
                            str(args.mesh_subdivision),
                            "-terse",
                            str(successful_meshes["baseline"]),
                            str(successful_meshes["candidate"]),
                        ]
                        distance = command_record(distance_command, output_dir, args.timeout)
                        case["mesh_distance"] = distance
                        if distance["returncode"] != 0:
                            case["failures"].append("vdc-meshdist failed")
                        else:
                            try:
                                values = parse_mesh_distance(distance["stdout"])
                            except RegressionError as error:
                                case["failures"].append(str(error))
                            else:
                                distance["sampled_hausdorff"] = values[0]
                                distance["mean_baseline_to_candidate"] = values[1]
                                distance["mean_candidate_to_baseline"] = values[2]
                                distance["bbox_diagonal"] = bbox_diagonal
                                distance["maximum_relative"] = args.max_mesh_distance
                                distance["maximum_allowed"] = absolute_limit
                                if values[0] > absolute_limit:
                                    case["failures"].append(
                                        f"sampled Hausdorff {values[0]:.17g} exceeds "
                                        f"{absolute_limit:.17g} "
                                        f"({args.max_mesh_distance:.17g} x bbox diagonal)"
                                    )
                if case["failures"]:
                    failures.extend(f"{case_name}: {message}" for message in case["failures"])
                case["status"] = "failed" if case["failures"] else "passed"
                cases.append(case)

    report = {
        "schema_version": 1,
        "report_type": "vdc_random_spot_check",
        "settings": {
            "baseline_binary": str(baseline_binary),
            "candidate_binary": str(candidate_binary),
            "ijkgenscalar": str(ijkgenscalar),
            "meshdist": str(meshdist),
            "fields": args.fields,
            "isovalues": args.isovalues,
            "dimension": args.dimension,
            "max_value": args.max_value,
            "seed": args.seed,
            "configurations": configuration_names,
            "mesh_subdivision": args.mesh_subdivision,
            "max_mesh_distance_relative": args.max_mesh_distance,
        },
        "generation": generation,
        "cases": cases,
        "failures": failures,
        "summary": {
            "cases": len(cases),
            "passed": sum(case["status"] == "passed" for case in cases),
            "failed": sum(case["status"] == "failed" for case in cases),
            "generation_failures": sum(item["returncode"] != 0 for item in generation),
        },
    }
    report_path = output_dir / "report.json"
    report_path.write_text(
        strict_json_dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        strict_json_dumps(
            {"output": str(report_path), "summary": report["summary"]}, indent=2
        )
    )
    return 1 if failures else 0


def ensure_fixtures(fixture_dir: pathlib.Path) -> None:
    expected = (
        "sphere_float_gzip.nrrd",
        "plane_uchar.nrrd",
        "sphere_ushort.nrrd",
        "saddle_float.nrrd",
        "nonuniform_origin_float.nrrd",
        "all_positive_float.nrrd",
        "axis_plane_float_ascii.nrrd",
        "tilted_plane_float_ascii.nrrd",
        "boundary_crossing_float_ascii.nrrd",
        "multicycle_checkerboard_float_ascii.nrrd",
        "minimal_tie_float_ascii.nrrd",
        "all_negative_float_ascii.nrrd",
        "anisotropic_float_ascii.nrrd",
        "thin_slab_float_ascii.nrrd",
    )
    if all((fixture_dir / name).exists() for name in expected):
        return
    generator = ROOT / "tests" / "support" / "generate_fixtures.py"
    subprocess.run(
        [os.environ.get("PYTHON", "python3"), str(generator), str(fixture_dir)], check=True
    )


def main(argv: list[str] | None = None) -> int:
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
        "--intended-changes",
        default=DEFAULT_INTENDED_CHANGES,
        type=pathlib.Path,
        help="machine-readable intended-change register",
    )
    compare_parser.add_argument("--through-package", type=int, choices=range(1, 13), default=12)
    compare_parser.add_argument("--meshdist", type=pathlib.Path)
    compare_parser.add_argument("--mesh-subdivision", type=int, choices=range(1, 33), default=4)
    compare_parser.add_argument(
        "--max-mesh-distance",
        type=float,
        default=1e-12,
        help="maximum sampled distance as a fraction of the baseline bounding-box diagonal",
    )
    compare_parser.add_argument("--require-mesh-distance", action="store_true")
    compare_parser.add_argument("--output", type=pathlib.Path)

    spot_parser = subparsers.add_parser(
        "spot-check",
        help="generate fresh IJK random fields and compare frozen/candidate extractors",
    )
    spot_parser.add_argument("--baseline-binary", required=True, type=pathlib.Path)
    spot_parser.add_argument("--candidate-binary", required=True, type=pathlib.Path)
    spot_parser.add_argument("--ijkgenscalar", required=True, type=pathlib.Path)
    spot_parser.add_argument("--meshdist", required=True, type=pathlib.Path)
    spot_parser.add_argument("--output-dir", required=True, type=pathlib.Path)
    spot_parser.add_argument("--fields", type=int, default=3)
    spot_parser.add_argument("--isovalues", type=int, default=2)
    spot_parser.add_argument("--dimension", type=int, default=10)
    spot_parser.add_argument("--max-value", type=int, default=100)
    spot_parser.add_argument("--seed", type=int, default=23)
    spot_parser.add_argument(
        "--configuration",
        action="append",
        choices=tuple(SPOT_CHECK_CONFIGURATIONS),
        default=[],
    )
    spot_parser.add_argument("--mesh-subdivision", type=int, default=4)
    spot_parser.add_argument(
        "--max-mesh-distance",
        type=float,
        default=1e-12,
        help="maximum sampled distance as a fraction of the baseline bounding-box diagonal",
    )
    spot_parser.add_argument("--timeout", type=float, default=600.0)

    args = parser.parse_args(argv)
    try:
        if args.command == "compare":
            if not math.isfinite(args.max_mesh_distance) or args.max_mesh_distance < 0.0:
                raise RegressionError("--max-mesh-distance must be finite and nonnegative")
            return compare_manifests(
                baseline=args.baseline.resolve(),
                candidate=args.candidate.resolve(),
                intended_changes=args.intended_changes.resolve(),
                through_package=args.through_package,
                meshdist=args.meshdist,
                mesh_subdivision=args.mesh_subdivision,
                max_mesh_distance=args.max_mesh_distance,
                output=args.output.resolve() if args.output else None,
                require_mesh_distance=args.require_mesh_distance,
            )

        if args.command == "spot-check":
            if (
                args.fields <= 0
                or args.isovalues <= 0
                or args.dimension <= 0
                or args.mesh_subdivision <= 0
                or not math.isfinite(args.max_mesh_distance)
                or args.max_mesh_distance < 0.0
                or not math.isfinite(args.timeout)
                or args.timeout <= 0.0
            ):
                raise RegressionError(
                    "spot-check counts and timeout must be positive; distance must be nonnegative"
                )
            return run_random_spot_check(args)

        binary = args.binary.resolve()
        fixture_dir = args.fixture_dir.resolve()
        output_dir = args.output_dir.resolve()
        ensure_fixtures(fixture_dir)
        manifest = characterize(binary, fixture_dir, args.matrix.resolve(), output_dir)
        if manifest["nondeterministic_cases"]:
            print("Non-deterministic cases: " + ", ".join(manifest["nondeterministic_cases"]))
            return 1
        if manifest["environment_expectation_failures"]:
            names = [item["case"] for item in manifest["environment_expectation_failures"]]
            print("Environment-observability expectation failures: " + ", ".join(names))
            return 1
        print(f"Captured {len(manifest['cases'])} deterministic cases in {output_dir}")
        return 0
    except (RegressionError, OSError, subprocess.SubprocessError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
