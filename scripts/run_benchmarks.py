#!/usr/bin/env python3
"""Run reproducible local VDC benchmarks and compare their reports.

The runner intentionally depends only on the Python standard library.  Every
external process is invoked with an argument array; command strings and a
shell are never used.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import dataclasses
import datetime as dt
import decimal
import hashlib
import json
import math
import os
import pathlib
import platform
import random as random_module
import re
import statistics
import subprocess
import sys
import time
from typing import Any, Iterable, Sequence


ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_ARTIFACTS_DIR = ROOT / "artifacts" / "benchmarks"
ANGLE_THRESHOLDS = (5, 10, 15, 20, 30)

DATASET_CASES = (
    ("fuel", "70.5"),
    ("aneurysm", "30.5"),
    ("engine", "100.5"),
    ("bonsai", "50.5"),
    ("silicium", "120.5"),
    ("neghip", "100.5"),
    ("lobster", "20.5"),
    ("marschnerlobb", "100.5"),
    ("skull", "45.5"),
)

DATASET_CONFIGURATIONS = (
    ("default", ("-use_sep_dir",)),
    ("sep2_dist2", ("-use_sep_dir", "-sep_split", "2", "-sep_dist", "2")),
    ("sep2_dist3", ("-use_sep_dir", "-sep_split", "2", "-sep_dist", "3")),
    ("sep3_dist4", ("-use_sep_dir", "-sep_split", "3", "-sep_dist", "4")),
)

EXHAUSTIVE_RANGES = tuple(
    (name, "10", "200")
    for name in (
        "lobster",
        "BluntFin",
        "silicium",
        "aneurysm",
        "fuel",
        "bonsai",
        "engine",
        "neghip",
        "frog",
        "marschnerlobb",
    )
)

EXHAUSTIVE_CONFIGURATIONS = (
    (
        "sep2_dist2",
        ("-sep_split", "2", "-sep_dist", "2", "-use_sep_dir", "-move_cap_strict"),
    ),
)

RANDOM_CONFIGURATIONS = (
    (
        "sep2_dist2",
        ("-use_sep_dir", "-move_cap_strict", "-sep_split", "2", "-sep_dist", "2"),
    ),
    (
        "sep1_dist2",
        ("-use_sep_dir", "-move_cap_strict", "-sep_split", "1", "-sep_dist", "2"),
    ),
)

CSV_COLUMNS = (
    "case_id",
    "mode",
    "dataset",
    "input",
    "input_sha256",
    "isovalue",
    "configuration",
    "configuration_arguments",
    "field_seed",
    "status",
    "failure_count",
    "repetitions",
    "wall_time_median_s",
    "reported_time_median_s",
    "phase_medians_s",
    "vertices",
    "triangles",
    "non_manifold_edges",
    "non_manifold_vertices",
    "orientation_ok",
    "self_intersections",
    "min_angle",
    "max_angle",
    "angle_le_5",
    "angle_le_10",
    "angle_le_15",
    "angle_le_20",
    "angle_le_30",
    "mesh_sha256",
    "deterministic",
)

TOTAL_TIMING_RE = re.compile(r"^\[TIMING\]\s+Total\s+\(([0-9.eE+-]+)\s+s\)\s*$", re.MULTILINE)
PHASE_TIMING_RE = re.compile(
    r"^\[TIMING\]\s+(.+?)\s+\(([0-9.eE+-]+)\s+s\)\s*$",
    re.MULTILINE,
)
FALLBACK_TIMING_RE = re.compile(r"Total Processing Time:\s*([0-9.eE+-]+)\s+seconds")


class BenchmarkError(RuntimeError):
    """Raised for invalid benchmark configuration or prerequisites."""


def validate_finite_json(value: Any, path: str = "$") -> None:
    """Reject JSON numbers that Python otherwise accepts as NaN or infinity."""
    if isinstance(value, float) and not math.isfinite(value):
        raise BenchmarkError(f"non-finite numeric value at {path}")
    if isinstance(value, dict):
        for key, item in value.items():
            validate_finite_json(item, f"{path}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            validate_finite_json(item, f"{path}[{index}]")


def strict_json_loads(text: str, context: str) -> Any:
    def reject_constant(token: str) -> Any:
        raise BenchmarkError(f"non-finite JSON token {token!r} in {context}")

    try:
        value = json.loads(text, parse_constant=reject_constant)
    except json.JSONDecodeError as error:
        raise BenchmarkError(f"could not parse JSON in {context}: {error}") from error
    validate_finite_json(value)
    return value


def strict_json_dumps(value: Any, **kwargs: Any) -> str:
    validate_finite_json(value)
    return json.dumps(value, allow_nan=False, **kwargs)


@dataclasses.dataclass(frozen=True)
class Configuration:
    name: str
    arguments: tuple[str, ...]


@dataclasses.dataclass(frozen=True)
class BenchmarkCase:
    case_id: str
    mode: str
    dataset: str
    input_path: pathlib.Path
    isovalue: str
    configuration: Configuration
    field_seed: int | None = None


@dataclasses.dataclass(frozen=True)
class RuntimeSettings:
    binary: pathlib.Path
    ijkmeshinfo: pathlib.Path | None
    output_dir: pathlib.Path
    repetitions: int
    timeout: float
    jobs: int
    keep_meshes: bool
    quality_policy: str
    input_fingerprints: dict[str, dict[str, Any]]


def utc_timestamp() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def sha256(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def input_fingerprint(path: pathlib.Path) -> dict[str, Any]:
    """Hash an NRRD and, for a simple detached NHDR, its referenced payload."""
    resolved = path.resolve()
    files = [
        {
            "role": "input",
            "path": str(resolved),
            "size": resolved.stat().st_size,
            "sha256": sha256(resolved),
        }
    ]
    if resolved.suffix.lower() == ".nhdr":
        header = resolved.read_text(encoding="utf-8", errors="replace")
        match = re.search(r"^data file:\s*(.+?)\s*$", header, re.IGNORECASE | re.MULTILINE)
        if match:
            reference = match.group(1).strip().strip('"')
            # LIST and printf-style detached sequences need a complete NRRD
            # parser. Record the header itself for those uncommon forms.
            if reference and not reference.upper().startswith("LIST") and "%" not in reference:
                payload = (resolved.parent / reference).resolve()
                if payload.is_file():
                    files.append(
                        {
                            "role": "detached_data",
                            "path": str(payload),
                            "size": payload.stat().st_size,
                            "sha256": sha256(payload),
                        }
                    )
    identity = [
        {"role": item["role"], "size": item["size"], "sha256": item["sha256"]}
        for item in files
    ]
    combined = hashlib.sha256(
        strict_json_dumps(identity, separators=(",", ":"), sort_keys=True).encode("utf-8")
    ).hexdigest()
    return {"combined_sha256": combined, "files": files}


def short_output(value: str, limit: int = 16_384) -> str:
    return value if len(value) <= limit else value[:limit] + "\n<OUTPUT TRUNCATED>\n"


def run_command(
    command: Sequence[str],
    *,
    cwd: pathlib.Path,
    timeout: float,
) -> dict[str, Any]:
    """Run one command without a shell and return a JSON-safe record."""
    arguments = [str(argument) for argument in command]
    started = time.perf_counter()
    try:
        completed = subprocess.run(
            arguments,
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        return {
            "command": arguments,
            "cwd": str(cwd),
            "returncode": completed.returncode,
            "timed_out": False,
            "wall_time_s": time.perf_counter() - started,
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
            "command": arguments,
            "cwd": str(cwd),
            "returncode": None,
            "timed_out": True,
            "wall_time_s": time.perf_counter() - started,
            "stdout": stdout or "",
            "stderr": stderr or "",
        }
    except OSError as error:
        return {
            "command": arguments,
            "cwd": str(cwd),
            "returncode": None,
            "timed_out": False,
            "wall_time_s": time.perf_counter() - started,
            "stdout": "",
            "stderr": str(error),
            "launch_error": type(error).__name__,
        }


def probe_command(command: Sequence[str], cwd: pathlib.Path) -> dict[str, Any]:
    result = run_command(command, cwd=cwd, timeout=10)
    result["stdout"] = short_output(result["stdout"])
    result["stderr"] = short_output(result["stderr"])
    return result


def executable_metadata(
    path: pathlib.Path,
    *,
    version_arguments: Sequence[str] = (),
) -> dict[str, Any]:
    resolved = path.resolve()
    metadata: dict[str, Any] = {
        "path": str(resolved),
        "exists": resolved.is_file(),
    }
    if resolved.is_file():
        metadata.update(
            {
                "sha256": sha256(resolved),
                "size": resolved.stat().st_size,
            }
        )
        if version_arguments:
            probe = probe_command([str(resolved), *version_arguments], ROOT)
            metadata["version_probe"] = probe
            version_match = re.search(
                r"\bversion(?:\s*:|\s+)([^\n]+)",
                probe["stdout"] + probe["stderr"],
                re.IGNORECASE,
            )
            metadata["reported_version"] = (
                version_match.group(1).strip()
                if probe["returncode"] == 0 and version_match
                else None
            )
            if metadata["reported_version"] is None:
                metadata["version_note"] = (
                    "the executable exposes no working version option; SHA-256 is the identity"
                )
    return metadata


def git_metadata() -> dict[str, Any]:
    revision = probe_command(["git", "rev-parse", "HEAD"], ROOT)
    branch = probe_command(["git", "branch", "--show-current"], ROOT)
    status = probe_command(["git", "status", "--porcelain", "--untracked-files=no"], ROOT)
    return {
        "revision": revision["stdout"].strip() if revision["returncode"] == 0 else None,
        "branch": branch["stdout"].strip() if branch["returncode"] == 0 else None,
        "tracked_worktree_dirty": (
            bool(status["stdout"].strip()) if status["returncode"] == 0 else None
        ),
        "queries": [revision, branch, status],
    }


def provenance(
    invocation: Sequence[str],
    binary: pathlib.Path | None = None,
    ijkmeshinfo: pathlib.Path | None = None,
    ijkgenscalar: pathlib.Path | None = None,
) -> dict[str, Any]:
    tools: dict[str, Any] = {
        "python": {
            "path": sys.executable,
            "version": platform.python_version(),
        },
        "git": probe_command(["git", "--version"], ROOT),
        "cmake": probe_command(["cmake", "--version"], ROOT),
    }
    if binary is not None:
        tools["vdc-del"] = executable_metadata(binary, version_arguments=("--help",))
    if ijkmeshinfo is not None:
        tools["ijkmeshinfo"] = executable_metadata(ijkmeshinfo, version_arguments=("-version",))
    if ijkgenscalar is not None:
        tools["ijkgenscalar"] = executable_metadata(ijkgenscalar, version_arguments=("-version",))
    return {
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "invocation": [str(argument) for argument in invocation],
        "git": git_metadata(),
        "host": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "processor": platform.processor(),
            "logical_cpus": os.cpu_count(),
        },
        "tools": tools,
    }


def ensure_executable(path: pathlib.Path, label: str) -> pathlib.Path:
    resolved = path.expanduser().resolve()
    if not resolved.is_file():
        raise BenchmarkError(f"{label} not found: {resolved}")
    if not os.access(resolved, os.X_OK):
        raise BenchmarkError(f"{label} is not executable: {resolved}")
    return resolved


def parse_total_timing(output: str) -> float | None:
    match = TOTAL_TIMING_RE.search(output)
    if match:
        value = float(match.group(1))
        return value if math.isfinite(value) and value >= 0 else None
    match = FALLBACK_TIMING_RE.search(output)
    if not match:
        return None
    value = float(match.group(1))
    return value if math.isfinite(value) and value >= 0 else None


def parse_phase_timings(output: str) -> list[dict[str, Any]]:
    timings = []
    for match in PHASE_TIMING_RE.finditer(output):
        seconds = float(match.group(2))
        if math.isfinite(seconds) and seconds >= 0:
            timings.append(
                {
                    "name": re.sub(r"^[^A-Za-z0-9]+", "", match.group(1)).strip(),
                    "seconds": seconds,
                }
            )
    return timings


def parse_count(
    output: str, patterns: Iterable[str], zero_pattern: str | None = None
) -> int | None:
    if zero_pattern and re.search(zero_pattern, output, re.IGNORECASE):
        return 0
    for pattern in patterns:
        match = re.search(pattern, output, re.IGNORECASE)
        if match:
            return int(match.group(1))
    return None


def parse_float(output: str, pattern: str) -> float | None:
    match = re.search(pattern, output, re.IGNORECASE)
    if not match:
        return None
    value = float(match.group(1))
    return value if math.isfinite(value) else None


def quality_checks(
    ijkmeshinfo: pathlib.Path,
    mesh_path: pathlib.Path,
    timeout: float,
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    checks: dict[str, Any] = {}
    failures: list[dict[str, str]] = []

    def invoke(
        name: str,
        arguments: Sequence[str],
        accepted_returncodes: tuple[int, ...] = (0,),
    ) -> dict[str, Any]:
        result = run_command(
            [str(ijkmeshinfo), *arguments, str(mesh_path)],
            cwd=mesh_path.parent,
            timeout=timeout,
        )
        checks[name] = result
        if result["returncode"] not in accepted_returncodes:
            failures.append(
                {
                    "type": "ijk_command",
                    "message": f"ijkmeshinfo {name} failed with return code {result['returncode']}",
                }
            )
        return result

    manifold = invoke("oriented_manifold", ["-oriented_manifold"])
    manifold_output = manifold["stdout"] + manifold["stderr"]
    non_manifold_edges = parse_count(
        manifold_output,
        (r"(?:num(?:ber)?\s+)?non-manifold edges\s*:\s*(\d+)",),
        r"no non-manifold edges",
    )
    non_manifold_vertices = parse_count(
        manifold_output,
        (r"(?:num(?:ber)?\s+)?non-manifold vert(?:ices|exes|s)?\s*:\s*(\d+)",),
        r"no non-manifold vert(?:ices|exes|s)?",
    )
    if re.search(r"all .*orientations match", manifold_output, re.IGNORECASE):
        orientation_ok: bool | None = True
    elif re.search(r"orientation mismatch", manifold_output, re.IGNORECASE):
        orientation_ok = False
    else:
        orientation_ok = None

    # ijkmeshinfo uses status 1 to report a mesh with self-intersections. The
    # parsed count, rather than that semantic status, is the quality result.
    self_intersection = invoke("self_intersection", ["-selfI"], (0, 1))
    self_intersection_output = self_intersection["stdout"] + self_intersection["stderr"]
    self_intersections = parse_count(
        self_intersection_output,
        (r"(?:num(?:ber)?\s+)?pairs of intersecting triangles\s*:\s*(\d+)",),
        r"(?:surface has )?no self intersections",
    )

    deep = invoke("report_deep", ["-report_deep"])
    deep_output = deep["stdout"] + deep["stderr"]
    vertices = parse_count(deep_output, (r"number of mesh vertices\s*:\s*(\d+)",))
    triangles = parse_count(deep_output, (r"number of mesh triangles\s*:\s*(\d+)",))
    min_angle = parse_float(deep_output, r"min polygon angle\s*:\s*([0-9.eE+-]+)")
    max_angle = parse_float(deep_output, r"max polygon angle\s*:\s*([0-9.eE+-]+)")

    angle_counts: dict[str, int | None] = {}
    for threshold in ANGLE_THRESHOLDS:
        angle = invoke(f"angle_le_{threshold}", ["-angle_le", str(threshold)])
        angle_output = angle["stdout"] + angle["stderr"]
        angle_counts[str(threshold)] = parse_count(
            angle_output,
            (rf"number of polygons with angles <=\s*{threshold}\s*:\s*(\d+)",),
        )

    metrics: dict[str, Any] = {
        "vertices": vertices,
        "triangles": triangles,
        "non_manifold_edges": non_manifold_edges,
        "non_manifold_vertices": non_manifold_vertices,
        "orientation_ok": orientation_ok,
        "self_intersections": self_intersections,
        "min_angle": min_angle,
        "max_angle": max_angle,
        "angle_le": angle_counts,
    }
    required = {
        "vertices": vertices,
        "triangles": triangles,
        "non_manifold_edges": non_manifold_edges,
        "non_manifold_vertices": non_manifold_vertices,
        "orientation_ok": orientation_ok,
        "self_intersections": self_intersections,
        "min_angle": min_angle,
        "max_angle": max_angle,
        **{f"angle_le_{key}": value for key, value in angle_counts.items()},
    }
    for name, value in required.items():
        if value is None:
            failures.append({"type": "ijk_parse", "message": f"could not parse {name}"})
    return {"metrics": metrics, "commands": checks}, failures


def median(values: Iterable[float | None]) -> float | None:
    filtered = [
        value
        for value in values
        if value is not None and math.isfinite(value) and value >= 0
    ]
    return statistics.median(filtered) if filtered else None


def phase_medians(executions: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    """Aggregate repeated phase names by their occurrence within each run."""
    samples: dict[tuple[str, int], list[float]] = {}
    order: list[tuple[str, int]] = []
    for execution in executions:
        occurrences: dict[str, int] = {}
        for phase in execution["phase_timings"]:
            name = phase["name"]
            occurrence = occurrences.get(name, 0) + 1
            occurrences[name] = occurrence
            key = (name, occurrence)
            if key not in samples:
                samples[key] = []
                order.append(key)
            samples[key].append(phase["seconds"])
    return [
        {
            "name": name,
            "occurrence": occurrence,
            "median_s": statistics.median(samples[(name, occurrence)]),
            "samples_s": samples[(name, occurrence)],
        }
        for name, occurrence in order
    ]


def safe_component(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._")
    return cleaned[:48] or "case"


def make_case_id(
    mode: str,
    dataset: str,
    configuration: str,
    isovalue: str,
    field_seed: int | None = None,
) -> str:
    identity = [mode, dataset, configuration, isovalue, field_seed]
    suffix = hashlib.sha256(
        strict_json_dumps(identity, separators=(",", ":")).encode()
    ).hexdigest()[:10]
    return (
        f"{safe_component(dataset)}__{safe_component(configuration)}"
        f"__iso_{safe_component(isovalue)}__{suffix}"
    )


def run_benchmark_case(case: BenchmarkCase, settings: RuntimeSettings) -> dict[str, Any]:
    mesh_dir = settings.output_dir / "meshes"
    mesh_dir.mkdir(parents=True, exist_ok=True)
    executions: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    mesh_hashes: list[str] = []
    mesh_paths: list[pathlib.Path] = []

    for repetition in range(1, settings.repetitions + 1):
        mesh_path = mesh_dir / f"{case.case_id}-run{repetition}.off"
        mesh_path.unlink(missing_ok=True)
        command = [
            str(settings.binary),
            "-timing_stats",
            "-off",
            "-o",
            str(mesh_path),
            *case.configuration.arguments,
            case.isovalue,
            str(case.input_path),
        ]
        execution = run_command(command, cwd=settings.output_dir, timeout=settings.timeout)
        combined_output = execution["stdout"] + execution["stderr"]
        execution["reported_total_s"] = parse_total_timing(combined_output)
        execution["phase_timings"] = parse_phase_timings(combined_output)
        execution["repetition"] = repetition
        executions.append(execution)
        if execution["returncode"] != 0:
            failures.append(
                {
                    "type": "vdc_command",
                    "message": (
                        f"repetition {repetition} failed with return code "
                        f"{execution['returncode']}"
                    ),
                }
            )
            continue
        if execution["reported_total_s"] is None:
            failures.append(
                {
                    "type": "timing_parse",
                    "message": f"repetition {repetition} did not report a finite total timing",
                }
            )
        if not mesh_path.is_file():
            failures.append(
                {
                    "type": "missing_mesh",
                    "message": f"repetition {repetition} did not produce {mesh_path}",
                }
            )
            continue
        mesh_paths.append(mesh_path)
        mesh_hashes.append(sha256(mesh_path))

    deterministic = len(mesh_hashes) == settings.repetitions and len(set(mesh_hashes)) == 1
    if mesh_hashes and not deterministic:
        failures.append(
            {
                "type": "nondeterministic_mesh",
                "message": "repeated runs did not produce byte-identical meshes",
            }
        )

    quality: dict[str, Any] | None = None
    if settings.ijkmeshinfo is not None and mesh_paths:
        quality, check_failures = quality_checks(
            settings.ijkmeshinfo, mesh_paths[-1], settings.timeout
        )
        failures.extend(check_failures)
        metrics = quality["metrics"]
        if settings.quality_policy == "require-clean":
            quality_defects = []
            if metrics["non_manifold_edges"] != 0:
                quality_defects.append(f"non-manifold edges={metrics['non_manifold_edges']}")
            if metrics["non_manifold_vertices"] != 0:
                quality_defects.append(f"non-manifold vertices={metrics['non_manifold_vertices']}")
            if metrics["orientation_ok"] is not True:
                quality_defects.append("orientation mismatch")
            if metrics["self_intersections"] != 0:
                quality_defects.append(f"self-intersections={metrics['self_intersections']}")
            if quality_defects:
                failures.append({"type": "mesh_quality", "message": "; ".join(quality_defects)})

    retained_meshes = [str(path.relative_to(settings.output_dir)) for path in mesh_paths]
    if not settings.keep_meshes:
        for path in mesh_paths:
            path.unlink(missing_ok=True)
        retained_meshes = []

    return {
        "case_id": case.case_id,
        "mode": case.mode,
        "dataset": case.dataset,
        "input": str(case.input_path),
        "input_fingerprint": settings.input_fingerprints[str(case.input_path)],
        "isovalue": case.isovalue,
        "configuration": {
            "name": case.configuration.name,
            "arguments": list(case.configuration.arguments),
        },
        "field_seed": case.field_seed,
        "status": "failed" if failures else "passed",
        "failures": failures,
        "executions": executions,
        "timing": {
            "wall_time_median_s": median(execution["wall_time_s"] for execution in executions),
            "reported_total_median_s": median(
                execution["reported_total_s"] for execution in executions
            ),
            "phase_medians_s": phase_medians(executions),
        },
        "mesh": {
            "sha256": mesh_hashes[0] if deterministic and mesh_hashes else None,
            "sha256_per_repetition": mesh_hashes,
            "deterministic": deterministic,
            "retained_files": retained_meshes,
        },
        "quality": quality,
    }


def configurations_from_json(
    payload: dict[str, Any],
    defaults: Sequence[tuple[str, Sequence[str]]],
) -> list[Configuration]:
    entries = payload.get("configurations")
    if entries is None:
        entries = [{"name": name, "arguments": list(arguments)} for name, arguments in defaults]
    configurations = []
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("name"), str):
            raise BenchmarkError("each matrix configuration needs a string name")
        arguments = entry.get("arguments", [])
        if not isinstance(arguments, list) or not all(
            isinstance(value, str) for value in arguments
        ):
            raise BenchmarkError(f"configuration {entry['name']} arguments must be a string array")
        configurations.append(Configuration(entry["name"], tuple(arguments)))
    if not configurations:
        raise BenchmarkError("benchmark matrix contains no configurations")
    return configurations


def load_matrix(path: pathlib.Path | None) -> dict[str, Any]:
    if path is None:
        return {}
    resolved = path.expanduser().resolve()
    try:
        payload = strict_json_loads(
            resolved.read_text(encoding="utf-8"), f"benchmark matrix {resolved}"
        )
    except (OSError, BenchmarkError) as error:
        raise BenchmarkError(f"could not read benchmark matrix {resolved}: {error}") from error
    if not isinstance(payload, dict):
        raise BenchmarkError("benchmark matrix root must be a JSON object")
    return payload


def filter_configurations(
    configurations: Sequence[Configuration], names: Sequence[str]
) -> list[Configuration]:
    if not names:
        return list(configurations)
    requested = set(names)
    selected = [
        configuration for configuration in configurations if configuration.name in requested
    ]
    missing = requested - {configuration.name for configuration in selected}
    if missing:
        raise BenchmarkError("unknown configuration(s): " + ", ".join(sorted(missing)))
    return selected


def resolve_dataset(
    data_dir: pathlib.Path, name: str, relative_path: str | None = None
) -> pathlib.Path:
    if relative_path:
        candidate = pathlib.Path(relative_path).expanduser()
        if not candidate.is_absolute():
            candidate = data_dir / candidate
        candidates = (candidate,)
    else:
        candidates = (data_dir / f"{name}.nhdr", data_dir / f"{name}.nrrd")
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    raise BenchmarkError(
        f"dataset {name!r} not found; checked " + ", ".join(str(path) for path in candidates)
    )


def parse_dataset_case(value: str) -> tuple[str, str]:
    try:
        name, isovalue = value.rsplit(":", 1)
        parsed = decimal.Decimal(isovalue)
        if not parsed.is_finite():
            raise ValueError
    except (ValueError, decimal.InvalidOperation) as error:
        raise argparse.ArgumentTypeError("dataset case must be NAME:ISOVALUE") from error
    if not name:
        raise argparse.ArgumentTypeError("dataset name cannot be empty")
    return name, isovalue


def parse_dataset_range(value: str) -> tuple[str, str, str]:
    try:
        name, start, end = value.rsplit(":", 2)
        first = decimal.Decimal(start)
        last = decimal.Decimal(end)
        if not first.is_finite() or not last.is_finite() or first > last:
            raise ValueError
    except (ValueError, decimal.InvalidOperation) as error:
        raise argparse.ArgumentTypeError(
            "dataset range must be NAME:START:END with START <= END"
        ) from error
    if not name:
        raise argparse.ArgumentTypeError("dataset name cannot be empty")
    return name, start, end


def decimal_values(start: str, end: str, step: str, maximum: int = 0) -> list[str]:
    try:
        first = decimal.Decimal(start)
        last = decimal.Decimal(end)
        increment = decimal.Decimal(step)
    except decimal.InvalidOperation as error:
        raise BenchmarkError("isovalue range and step must be finite decimal numbers") from error
    if not first.is_finite() or not last.is_finite() or not increment.is_finite():
        raise BenchmarkError("isovalue range and step must be finite decimal numbers")
    if increment <= 0:
        raise BenchmarkError("isovalue step must be positive")
    if first > last:
        raise BenchmarkError(f"invalid isovalue range: {start} > {end}")
    values: list[str] = []
    current = first
    while current <= last and (maximum <= 0 or len(values) < maximum):
        values.append(format(current, "f"))
        current += increment
    return values


def unique_preserving_order(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(values))


def require_unique_cases(cases: Sequence[BenchmarkCase]) -> None:
    seen: set[str] = set()
    duplicates: set[str] = set()
    for case in cases:
        if case.case_id in seen:
            duplicates.add(case.case_id)
        seen.add(case.case_id)
    if duplicates:
        raise BenchmarkError(
            "benchmark matrix contains duplicate cases: " + ", ".join(sorted(duplicates))
        )


def dataset_cases(args: argparse.Namespace, matrix: dict[str, Any]) -> list[BenchmarkCase]:
    data_dir = args.data_dir.expanduser().resolve()
    configurations = configurations_from_json(matrix, DATASET_CONFIGURATIONS)
    configurations = filter_configurations(configurations, args.configuration)
    if args.case:
        entries = [{"name": name, "isovalue": isovalue} for name, isovalue in args.case]
    else:
        entries = matrix.get("datasets")
        if entries is None:
            entries = [{"name": name, "isovalue": isovalue} for name, isovalue in DATASET_CASES]
    selected_names = set(args.dataset)
    cases = []
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("name"), str):
            raise BenchmarkError("each dataset entry needs a string name")
        name = entry["name"]
        if selected_names and name not in selected_names:
            continue
        isovalue = str(entry.get("isovalue", ""))
        try:
            parsed_isovalue = decimal.Decimal(isovalue)
            if not parsed_isovalue.is_finite():
                raise decimal.InvalidOperation
        except decimal.InvalidOperation as error:
            raise BenchmarkError(f"dataset {name} has invalid isovalue {isovalue!r}") from error
        input_path = resolve_dataset(data_dir, name, entry.get("path"))
        for configuration in configurations:
            case_id = make_case_id("datasets", name, configuration.name, isovalue)
            cases.append(
                BenchmarkCase(case_id, "datasets", name, input_path, isovalue, configuration)
            )
    if selected_names - {case.dataset for case in cases}:
        missing = selected_names - {case.dataset for case in cases}
        raise BenchmarkError("unknown or unavailable dataset(s): " + ", ".join(sorted(missing)))
    if not cases:
        raise BenchmarkError("no dataset benchmark cases selected")
    return cases


def exhaustive_cases(args: argparse.Namespace, matrix: dict[str, Any]) -> list[BenchmarkCase]:
    data_dir = args.data_dir.expanduser().resolve()
    configurations = configurations_from_json(matrix, EXHAUSTIVE_CONFIGURATIONS)
    configurations = filter_configurations(configurations, args.configuration)
    if args.range:
        entries = [
            {"name": name, "start": start, "end": end} for name, start, end in args.range
        ]
    else:
        entries = matrix.get("ranges")
        if entries is None:
            entries = [
                {"name": name, "start": start, "end": end}
                for name, start, end in EXHAUSTIVE_RANGES
            ]
    selected_names = set(args.dataset)
    cases = []
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get("name"), str):
            raise BenchmarkError("each exhaustive range needs a string name")
        name = entry["name"]
        if selected_names and name not in selected_names:
            continue
        input_path = resolve_dataset(data_dir, name, entry.get("path"))
        start = str(entry.get("start", ""))
        end = str(entry.get("end", ""))
        if args.quick:
            try:
                first = decimal.Decimal(start)
                last = decimal.Decimal(end)
            except decimal.InvalidOperation as error:
                raise BenchmarkError(f"dataset {name} has an invalid isovalue range") from error
            if not first.is_finite() or not last.is_finite() or first > last:
                raise BenchmarkError(f"dataset {name} has an invalid isovalue range")
            isovalues = unique_preserving_order(
                [format(first, "f"), format((first + last) / 2, "f"), format(last, "f")]
            )
        else:
            isovalues = decimal_values(start, end, args.step, args.max_values)
        for configuration in configurations:
            for isovalue in isovalues:
                case_id = make_case_id("exhaustive", name, configuration.name, isovalue)
                cases.append(
                    BenchmarkCase(
                        case_id,
                        "exhaustive",
                        name,
                        input_path,
                        isovalue,
                        configuration,
                    )
                )
    if selected_names - {case.dataset for case in cases}:
        missing = selected_names - {case.dataset for case in cases}
        raise BenchmarkError("unknown or unavailable dataset(s): " + ", ".join(sorted(missing)))
    if not cases:
        raise BenchmarkError("no exhaustive benchmark cases selected")
    return cases


def random_isovalue(seed: int, index: int, maximum: int) -> str:
    if maximum <= 10:
        raise BenchmarkError("--max-value must be greater than 10")
    generator = random_module.Random((seed << 16) ^ index)
    return f"{generator.randrange(5, maximum - 5)}.5"


def random_cases(
    args: argparse.Namespace,
    matrix: dict[str, Any],
    output_dir: pathlib.Path,
    ijkgenscalar: pathlib.Path,
) -> tuple[list[BenchmarkCase], list[dict[str, Any]], list[dict[str, str]]]:
    configurations = configurations_from_json(matrix, RANDOM_CONFIGURATIONS)
    configurations = filter_configurations(configurations, args.configuration)
    fields_dir = output_dir / "random_fields"
    fields_dir.mkdir(parents=True, exist_ok=True)
    generation: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    cases = []
    for field_index in range(args.fields):
        seed = args.seed + field_index * 1000
        path = fields_dir / f"field_{field_index}_seed_{seed}.nrrd"
        command = [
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
            str(path),
        ]
        result = run_command(command, cwd=output_dir, timeout=args.timeout)
        result["field_index"] = field_index
        result["seed"] = seed
        result["output"] = str(path)
        generation.append(result)
        if result["returncode"] != 0 or not path.is_file():
            failures.append(
                {
                    "type": "field_generation",
                    "message": f"failed to generate random field {field_index} with seed {seed}",
                }
            )
            continue
        for isovalue_index in range(args.isovalues):
            isovalue = random_isovalue(seed, isovalue_index, args.max_value)
            dataset = f"random_{field_index}"
            for configuration in configurations:
                case_id = make_case_id(
                    "random", dataset, configuration.name, isovalue, field_seed=seed
                )
                cases.append(
                    BenchmarkCase(
                        case_id,
                        "random",
                        dataset,
                        path.resolve(),
                        isovalue,
                        configuration,
                        seed,
                    )
                )
    return cases, generation, failures


def record_to_csv(record: dict[str, Any]) -> dict[str, Any]:
    metrics = record["quality"]["metrics"] if record.get("quality") else {}
    angle_counts = metrics.get("angle_le", {})
    return {
        "case_id": record["case_id"],
        "mode": record["mode"],
        "dataset": record["dataset"],
        "input": record["input"],
        "input_sha256": record["input_fingerprint"]["combined_sha256"],
        "isovalue": record["isovalue"],
        "configuration": record["configuration"]["name"],
        "configuration_arguments": strict_json_dumps(
            record["configuration"]["arguments"], separators=(",", ":")
        ),
        "field_seed": record["field_seed"],
        "status": record["status"],
        "failure_count": len(record["failures"]),
        "repetitions": len(record["executions"]),
        "wall_time_median_s": record["timing"]["wall_time_median_s"],
        "reported_time_median_s": record["timing"]["reported_total_median_s"],
        "phase_medians_s": strict_json_dumps(
            record["timing"]["phase_medians_s"], separators=(",", ":")
        ),
        "vertices": metrics.get("vertices"),
        "triangles": metrics.get("triangles"),
        "non_manifold_edges": metrics.get("non_manifold_edges"),
        "non_manifold_vertices": metrics.get("non_manifold_vertices"),
        "orientation_ok": metrics.get("orientation_ok"),
        "self_intersections": metrics.get("self_intersections"),
        "min_angle": metrics.get("min_angle"),
        "max_angle": metrics.get("max_angle"),
        **{
            f"angle_le_{threshold}": angle_counts.get(str(threshold))
            for threshold in ANGLE_THRESHOLDS
        },
        "mesh_sha256": record["mesh"]["sha256"],
        "deterministic": record["mesh"]["deterministic"],
    }


def atomic_write_text(path: pathlib.Path, text: str) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def write_csv(path: pathlib.Path, rows: Sequence[dict[str, Any]], columns: Sequence[str]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def write_benchmark_report(output_dir: pathlib.Path, report: dict[str, Any]) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    atomic_write_text(
        output_dir / "report.json",
        strict_json_dumps(report, indent=2, sort_keys=True) + "\n",
    )
    write_csv(
        output_dir / "results.csv",
        [record_to_csv(record) for record in report["records"]],
        CSV_COLUMNS,
    )


def execute_cases(
    cases: Sequence[BenchmarkCase], settings: RuntimeSettings
) -> list[dict[str, Any]]:
    require_unique_cases(cases)
    if settings.jobs == 1:
        return [run_benchmark_case(case, settings) for case in cases]
    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=settings.jobs) as executor:
        futures = {executor.submit(run_benchmark_case, case, settings): case for case in cases}
        for future in concurrent.futures.as_completed(futures):
            records.append(future.result())
    return sorted(records, key=lambda record: record["case_id"])


def resolve_runtime(args: argparse.Namespace, output_dir: pathlib.Path) -> RuntimeSettings:
    binary_path = args.binary if args.binary else args.build_dir / "vdc-del"
    binary = ensure_executable(binary_path, "vdc-del")
    if args.skip_ijk:
        ijkmeshinfo = None
    else:
        ijk_path = args.ijkmeshinfo if args.ijkmeshinfo else args.ijk_dir / "ijkmeshinfo"
        ijkmeshinfo = ensure_executable(ijk_path, "ijkmeshinfo")
    return RuntimeSettings(
        binary=binary,
        ijkmeshinfo=ijkmeshinfo,
        output_dir=output_dir,
        repetitions=args.repetitions,
        timeout=args.timeout,
        jobs=args.jobs,
        keep_meshes=args.keep_meshes,
        quality_policy=args.quality_policy,
        input_fingerprints={},
    )


def output_directory(args: argparse.Namespace, mode: str) -> pathlib.Path:
    if args.output_dir:
        path = args.output_dir.expanduser().resolve()
    else:
        path = (DEFAULT_ARTIFACTS_DIR / f"{mode}-{utc_timestamp()}").resolve()
    path.mkdir(parents=True, exist_ok=True)
    return path


def benchmark_summary(
    records: Sequence[dict[str, Any]], top_level_failures: Sequence[Any]
) -> dict[str, Any]:
    failed_records = sum(record["status"] == "failed" for record in records)
    return {
        "cases": len(records),
        "passed": len(records) - failed_records,
        "failed": failed_records,
        "top_level_failures": len(top_level_failures),
    }


def run_benchmark_mode(args: argparse.Namespace, invocation: Sequence[str]) -> int:
    output_dir = output_directory(args, args.command)
    matrix = load_matrix(args.matrix)
    settings = resolve_runtime(args, output_dir)
    generation: list[dict[str, Any]] = []
    top_level_failures: list[dict[str, str]] = []
    ijkgenscalar: pathlib.Path | None = None

    if args.command == "datasets":
        cases = dataset_cases(args, matrix)
    elif args.command == "exhaustive":
        cases = exhaustive_cases(args, matrix)
    else:
        generator_path = args.ijkgenscalar if args.ijkgenscalar else args.ijk_dir / "ijkgenscalar"
        ijkgenscalar = ensure_executable(generator_path, "ijkgenscalar")
        cases, generation, top_level_failures = random_cases(
            args, matrix, output_dir, ijkgenscalar
        )

    fingerprints = {
        str(case.input_path): input_fingerprint(case.input_path)
        for case in {case.input_path: case for case in cases}.values()
    }
    settings = dataclasses.replace(settings, input_fingerprints=fingerprints)

    records = execute_cases(cases, settings)
    if args.command == "random" and not args.keep_fields:
        for item in generation:
            pathlib.Path(item["output"]).unlink(missing_ok=True)

    report = {
        "schema_version": 1,
        "report_type": "vdc_benchmark",
        "mode": args.command,
        "provenance": provenance(
            invocation,
            binary=settings.binary,
            ijkmeshinfo=settings.ijkmeshinfo,
            ijkgenscalar=ijkgenscalar,
        ),
        "settings": {
            "binary": str(settings.binary),
            "build_dir": str(args.build_dir.expanduser().resolve()),
            "data_dir": str(args.data_dir.expanduser().resolve()),
            "ijk_dir": str(args.ijk_dir.expanduser().resolve()),
            "ijkmeshinfo": str(settings.ijkmeshinfo) if settings.ijkmeshinfo else None,
            "matrix": str(args.matrix.expanduser().resolve()) if args.matrix else None,
            "output_dir": str(output_dir),
            "jobs": settings.jobs,
            "timing_mode": "serial-latency" if settings.jobs == 1 else "parallel-throughput",
            "repetitions": settings.repetitions,
            "timeout_s": settings.timeout,
            "keep_meshes": settings.keep_meshes,
            "quality_policy": settings.quality_policy,
        },
        "generation_commands": generation,
        "top_level_failures": top_level_failures,
        "records": records,
        "summary": benchmark_summary(records, top_level_failures),
    }
    write_benchmark_report(output_dir, report)
    print(
        strict_json_dumps(
            {"output_dir": str(output_dir), "summary": report["summary"]}, indent=2
        )
    )
    return 1 if report["summary"]["failed"] or top_level_failures else 0


def report_path(value: pathlib.Path) -> pathlib.Path:
    path = value.expanduser().resolve()
    return path / "report.json" if path.is_dir() else path


def load_benchmark_report(path: pathlib.Path) -> dict[str, Any]:
    resolved = report_path(path)
    try:
        report = strict_json_loads(
            resolved.read_text(encoding="utf-8"), f"benchmark report {resolved}"
        )
    except (OSError, BenchmarkError) as error:
        raise BenchmarkError(f"could not read benchmark report {resolved}: {error}") from error
    if not isinstance(report, dict):
        raise BenchmarkError(f"benchmark report root is not an object: {resolved}")
    if report.get("report_type") != "vdc_benchmark" or not isinstance(report.get("records"), list):
        raise BenchmarkError(f"not a VDC benchmark report: {resolved}")
    if report.get("top_level_failures"):
        raise BenchmarkError(f"benchmark report contains top-level failures: {resolved}")
    if not report["records"]:
        raise BenchmarkError(f"benchmark report contains no records: {resolved}")
    case_ids = [record.get("case_id") for record in report["records"] if isinstance(record, dict)]
    if len(case_ids) != len(report["records"]) or any(
        not isinstance(case_id, str) or not case_id for case_id in case_ids
    ):
        raise BenchmarkError(f"benchmark report contains a record without a case_id: {resolved}")
    if len(set(case_ids)) != len(case_ids):
        raise BenchmarkError(f"benchmark report contains duplicate case IDs: {resolved}")
    for field in ("settings", "provenance"):
        if field in report and not isinstance(report[field], dict):
            raise BenchmarkError(f"benchmark report {field} is not an object: {resolved}")
    host = report.get("provenance", {}).get("host")
    if host is not None and not isinstance(host, dict):
        raise BenchmarkError(f"benchmark report provenance.host is not an object: {resolved}")
    for record in report["records"]:
        for field in ("configuration", "input_fingerprint", "timing", "mesh"):
            if not isinstance(record.get(field), dict):
                raise BenchmarkError(
                    f"benchmark record {record['case_id']} has invalid {field}: {resolved}"
                )
        if record.get("quality") is not None and not isinstance(record["quality"], dict):
            raise BenchmarkError(
                f"benchmark record {record['case_id']} has invalid quality: {resolved}"
            )
    return report


COMPARE_COLUMNS = (
    "case_id",
    "status",
    "reasons",
    "baseline_seconds",
    "candidate_seconds",
    "ratio",
    "regression_percent",
    "mesh_equal",
    "phase_failure_count",
    "phase_comparisons",
    "mesh_distance_status",
    "sampled_hausdorff",
    "mesh_distance_limit",
)


def finite_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def workload_descriptor(record: dict[str, Any]) -> dict[str, Any]:
    configuration = record.get("configuration", {})
    fingerprint = record.get("input_fingerprint", {})
    return {
        "mode": record.get("mode"),
        "dataset": record.get("dataset"),
        "isovalue": record.get("isovalue"),
        "configuration_name": configuration.get("name"),
        "configuration_arguments": configuration.get("arguments"),
        "field_seed": record.get("field_seed"),
        "input_sha256": fingerprint.get("combined_sha256"),
    }


def measurement_descriptor(report: dict[str, Any]) -> dict[str, Any]:
    settings = report.get("settings", {})
    host = report.get("provenance", {}).get("host") or {}
    return {
        "mode": report.get("mode"),
        "jobs": settings.get("jobs"),
        "timing_mode": settings.get("timing_mode"),
        "repetitions": settings.get("repetitions"),
        "platform": host.get("platform"),
        "machine": host.get("machine"),
        "processor": host.get("processor"),
        "logical_cpus": host.get("logical_cpus"),
    }


def descriptor_differences(before: dict[str, Any], after: dict[str, Any]) -> list[str]:
    return [key for key in before if before.get(key) != after.get(key)]


def quality_metrics(record: dict[str, Any]) -> Any:
    quality = record.get("quality")
    return quality.get("metrics") if isinstance(quality, dict) else None


def phase_median_map(record: dict[str, Any]) -> dict[tuple[str, int], float]:
    phases = record.get("timing", {}).get("phase_medians_s", [])
    if not isinstance(phases, list):
        return {}
    result: dict[tuple[str, int], float] = {}
    for phase in phases:
        if not isinstance(phase, dict):
            continue
        name = phase.get("name")
        occurrence = phase.get("occurrence")
        value = phase.get("median_s")
        if (
            isinstance(name, str)
            and isinstance(occurrence, int)
            and occurrence > 0
            and finite_number(value)
            and value >= 0
        ):
            result[(name, occurrence)] = float(value)
    return result


def compare_phase_medians(
    before: dict[str, Any], after: dict[str, Any], maximum_ratio: float
) -> tuple[list[dict[str, Any]], list[str]]:
    baseline = phase_median_map(before)
    candidate = phase_median_map(after)
    rows: list[dict[str, Any]] = []
    failures: list[str] = []
    if not baseline and not candidate:
        return rows, failures
    for key in sorted(baseline.keys() | candidate.keys()):
        name, occurrence = key
        before_seconds = baseline.get(key)
        after_seconds = candidate.get(key)
        ratio = regression = None
        status = "passed"
        reason = ""
        label = f"{name}#{occurrence}"
        if before_seconds is None:
            status = "not_comparable"
            reason = "phase is absent from baseline; total timing still enforces the run"
        elif after_seconds is None:
            if before_seconds > 0.0:
                status = "failed"
                reason = "positive baseline phase is absent from candidate"
            else:
                status = "not_comparable"
                reason = "zero baseline phase is absent from candidate"
        elif before_seconds <= 0.0:
            status = "not_comparable"
            reason = "zero baseline timing cannot define a relative phase bound"
        else:
            ratio = after_seconds / before_seconds
            regression = (ratio - 1.0) * 100.0
            if ratio > maximum_ratio:
                status = "failed"
                reason = f"phase runtime regression {regression:.3f}% exceeds bound"
        if status == "failed":
            failures.append(f"{label}: {reason}")
        rows.append(
            {
                "name": name,
                "occurrence": occurrence,
                "status": status,
                "reason": reason,
                "baseline_seconds": before_seconds,
                "candidate_seconds": after_seconds,
                "ratio": ratio,
                "regression_percent": regression,
            }
        )
    return rows, failures


def retained_off_mesh(record: dict[str, Any], report: pathlib.Path) -> pathlib.Path | None:
    retained = record.get("mesh", {}).get("retained_files", [])
    if not isinstance(retained, list):
        return None
    for relative in retained:
        if isinstance(relative, str) and pathlib.PurePath(relative).suffix.lower() == ".off":
            path = report.parent / relative
            if path.is_file():
                return path
    return None


def off_bbox_diagonal(path: pathlib.Path) -> float:
    tokens = [
        token
        for raw in path.read_text(encoding="utf-8").splitlines()
        for token in raw.split("#", 1)[0].split()
    ]
    if len(tokens) < 4 or tokens[0] != "OFF":
        raise BenchmarkError(f"retained mesh is not an ASCII OFF file: {path}")
    try:
        vertex_count = int(tokens[1])
        coordinates = [float(value) for value in tokens[4:4 + 3 * vertex_count]]
    except ValueError as error:
        raise BenchmarkError(f"could not parse retained OFF vertices: {path}") from error
    if len(coordinates) != 3 * vertex_count or any(
        not math.isfinite(value) for value in coordinates
    ):
        raise BenchmarkError(f"retained OFF vertices are incomplete or non-finite: {path}")
    if vertex_count == 0:
        return 0.0
    minimum = [min(coordinates[axis::3]) for axis in range(3)]
    maximum = [max(coordinates[axis::3]) for axis in range(3)]
    return math.sqrt(sum((maximum[axis] - minimum[axis]) ** 2 for axis in range(3)))


def measure_mesh_distance(
    binary: pathlib.Path, baseline_mesh: pathlib.Path, candidate_mesh: pathlib.Path,
    subdivision: int, timeout: float,
) -> dict[str, Any]:
    result = run_command(
        [
            str(binary),
            "-sub",
            str(subdivision),
            "-terse",
            str(baseline_mesh),
            str(candidate_mesh),
        ],
        cwd=baseline_mesh.parent,
        timeout=timeout,
    )
    record: dict[str, Any] = {"execution": result}
    if result["returncode"] != 0:
        record["error"] = "vdc-meshdist failed"
        return record
    try:
        values = [float(value) for value in result["stdout"].strip().split(",")]
    except ValueError:
        values = []
    if len(values) != 3 or any(not math.isfinite(value) or value < 0.0 for value in values):
        record["error"] = "could not parse three finite nonnegative distance values"
        return record
    record.update(
        {
            "sampled_hausdorff": values[0],
            "mean_baseline_to_candidate": values[1],
            "mean_candidate_to_baseline": values[2],
        }
    )
    return record


def compare_reports(args: argparse.Namespace, invocation: Sequence[str]) -> int:
    if args.require_mesh_distance and args.meshdist is None:
        raise BenchmarkError("--require-mesh-distance requires --meshdist")
    baseline_path = report_path(args.baseline)
    candidate_path = report_path(args.candidate)
    baseline = load_benchmark_report(baseline_path)
    candidate = load_benchmark_report(candidate_path)
    baseline_measurement = measurement_descriptor(baseline)
    candidate_measurement = measurement_descriptor(candidate)
    measurement_differences = descriptor_differences(
        baseline_measurement, candidate_measurement
    )
    source_report_failures = []
    if measurement_differences:
        source_report_failures.append(
            "measurement settings/provenance changed: "
            + ", ".join(measurement_differences)
        )
    output_dir = output_directory(args, "compare")
    if output_dir in {baseline_path.parent, candidate_path.parent}:
        raise BenchmarkError(
            "comparison output directory must differ from baseline and candidate report directories"
        )
    baseline_records = {record["case_id"]: record for record in baseline["records"]}
    candidate_records = {record["case_id"]: record for record in candidate["records"]}
    rows = []
    maximum_ratio = 1.0 + args.max_regression_percent / 100.0
    phase_percent = (
        args.max_phase_regression_percent
        if args.max_phase_regression_percent is not None
        else args.max_regression_percent
    )
    maximum_phase_ratio = 1.0 + phase_percent / 100.0
    meshdist = ensure_executable(args.meshdist, "vdc-meshdist") if args.meshdist else None
    for case_id in sorted(baseline_records.keys() | candidate_records.keys()):
        before = baseline_records.get(case_id)
        after = candidate_records.get(case_id)
        reasons = []
        baseline_seconds = candidate_seconds = ratio = regression = None
        mesh_equal: bool | None = None
        phase_comparisons: list[dict[str, Any]] = []
        phase_failures: list[str] = []
        mesh_distance: dict[str, Any] | None = None
        mesh_distance_status = "disabled" if meshdist is None else "unavailable"
        sampled_hausdorff = None
        if before is None:
            reasons.append("case is absent from baseline")
        elif after is None:
            reasons.append("case is absent from candidate")
        else:
            before_workload = workload_descriptor(before)
            after_workload = workload_descriptor(after)
            if not before_workload["input_sha256"] or not after_workload["input_sha256"]:
                reasons.append("input fingerprint is unavailable")
            if before_workload != after_workload:
                reasons.append("workload descriptor changed")
            before_quality = quality_metrics(before)
            after_quality = quality_metrics(after)
            if before_quality != after_quality:
                reasons.append("IJK quality metrics changed")
            if before.get("status") != "passed":
                reasons.append("baseline case did not pass")
            if after.get("status") != "passed":
                reasons.append("candidate case did not pass")
            baseline_seconds = before.get("timing", {}).get(args.metric)
            candidate_seconds = after.get("timing", {}).get(args.metric)
            if not finite_number(baseline_seconds) or baseline_seconds <= 0:
                reasons.append(f"baseline has no positive {args.metric}")
            elif not finite_number(candidate_seconds) or candidate_seconds < 0:
                reasons.append(f"candidate has no nonnegative {args.metric}")
            else:
                ratio = candidate_seconds / baseline_seconds
                regression = (ratio - 1.0) * 100.0
                if ratio > maximum_ratio:
                    reasons.append(
                        f"runtime regression {regression:.3f}% exceeds "
                        f"{args.max_regression_percent:.3f}%"
                    )
            if not args.ignore_phase_regressions:
                phase_comparisons, phase_failures = compare_phase_medians(
                    before, after, maximum_phase_ratio
                )
                reasons.extend(phase_failures)
            before_hash = before.get("mesh", {}).get("sha256")
            after_hash = after.get("mesh", {}).get("sha256")
            mesh_equal = bool(before_hash) and before_hash == after_hash
            if not args.ignore_mesh_changes and not mesh_equal:
                reasons.append("mesh SHA-256 changed")
            if meshdist is not None:
                baseline_mesh = retained_off_mesh(before, baseline_path)
                candidate_mesh = retained_off_mesh(after, candidate_path)
                if baseline_mesh is not None and candidate_mesh is not None:
                    expected_baseline_sha = before.get("mesh", {}).get("sha256")
                    expected_candidate_sha = after.get("mesh", {}).get("sha256")
                    actual_baseline_sha = sha256(baseline_mesh)
                    actual_candidate_sha = sha256(candidate_mesh)
                    if (
                        actual_baseline_sha != expected_baseline_sha
                        or actual_candidate_sha != expected_candidate_sha
                    ):
                        mesh_distance = {
                            "error": "retained OFF bytes do not match their source reports",
                            "baseline_expected_sha256": expected_baseline_sha,
                            "baseline_actual_sha256": actual_baseline_sha,
                            "candidate_expected_sha256": expected_candidate_sha,
                            "candidate_actual_sha256": actual_candidate_sha,
                        }
                        mesh_distance_status = "failed"
                        reasons.append(str(mesh_distance["error"]))
                    else:
                        bbox_diagonal = off_bbox_diagonal(baseline_mesh)
                        absolute_limit = args.max_mesh_distance * bbox_diagonal
                        mesh_distance = measure_mesh_distance(
                            meshdist,
                            baseline_mesh,
                            candidate_mesh,
                            args.mesh_subdivision,
                            args.mesh_distance_timeout,
                        )
                        mesh_distance["bbox_diagonal"] = bbox_diagonal
                        mesh_distance["maximum_relative"] = args.max_mesh_distance
                        mesh_distance["maximum_allowed"] = absolute_limit
                        if mesh_distance.get("error"):
                            mesh_distance_status = "failed"
                            reasons.append(str(mesh_distance["error"]))
                        else:
                            sampled_hausdorff = mesh_distance["sampled_hausdorff"]
                            mesh_distance_status = "passed"
                            if sampled_hausdorff > absolute_limit:
                                mesh_distance_status = "failed"
                                reasons.append(
                                    f"sampled Hausdorff {sampled_hausdorff:.17g} exceeds "
                                    f"{absolute_limit:.17g} "
                                    f"({args.max_mesh_distance:.17g} x bbox diagonal)"
                                )
                elif args.require_mesh_distance:
                    mesh_distance_status = "failed"
                    reasons.append("retained OFF meshes are unavailable for vdc-meshdist")
        rows.append(
            {
                "case_id": case_id,
                "status": "failed" if reasons else "passed",
                "reasons": "; ".join(reasons),
                "baseline_seconds": baseline_seconds,
                "candidate_seconds": candidate_seconds,
                "ratio": ratio,
                "regression_percent": regression,
                "mesh_equal": mesh_equal,
                "phase_failure_count": len(phase_failures),
                "phase_comparisons": phase_comparisons,
                "mesh_distance_status": mesh_distance_status,
                "sampled_hausdorff": sampled_hausdorff,
                "mesh_distance_limit": (
                    mesh_distance.get("maximum_allowed")
                    if mesh_distance is not None
                    else None
                ),
                "mesh_distance": mesh_distance,
            }
        )

    failures = sum(row["status"] == "failed" for row in rows)
    report = {
        "schema_version": 1,
        "report_type": "vdc_benchmark_comparison",
        "provenance": provenance(invocation),
        "baseline": {"path": str(baseline_path), "sha256": sha256(baseline_path)},
        "candidate": {"path": str(candidate_path), "sha256": sha256(candidate_path)},
        "source_report_failures": source_report_failures,
        "source_measurements": {
            "baseline": baseline_measurement,
            "candidate": candidate_measurement,
        },
        "settings": {
            "metric": args.metric,
            "max_regression_percent": args.max_regression_percent,
            "max_phase_regression_percent": phase_percent,
            "ignore_phase_regressions": args.ignore_phase_regressions,
            "ignore_mesh_changes": args.ignore_mesh_changes,
            "meshdist": str(meshdist) if meshdist else None,
            "mesh_subdivision": args.mesh_subdivision,
            "max_mesh_distance_relative": args.max_mesh_distance,
            "require_mesh_distance": args.require_mesh_distance,
            "output_dir": str(output_dir),
        },
        "comparisons": rows,
        "summary": {
            "cases": len(rows),
            "passed": len(rows) - failures,
            "failed": failures,
            "source_report_failures": len(source_report_failures),
        },
    }
    atomic_write_text(
        output_dir / "report.json",
        strict_json_dumps(report, indent=2, sort_keys=True) + "\n",
    )
    csv_rows = [
        {
            **row,
            "phase_comparisons": strict_json_dumps(
                row["phase_comparisons"], separators=(",", ":"), sort_keys=True
            ),
        }
        for row in rows
    ]
    write_csv(output_dir / "results.csv", csv_rows, COMPARE_COLUMNS)
    print(
        strict_json_dumps(
            {"output_dir": str(output_dir), "summary": report["summary"]}, indent=2
        )
    )
    return 1 if failures or source_report_failures else 0


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be greater than zero")
    return parsed


def positive_float(value: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        raise argparse.ArgumentTypeError("value must be greater than zero")
    return parsed


def nonnegative_float(value: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed) or parsed < 0:
        raise argparse.ArgumentTypeError("value must be nonnegative")
    return parsed


def add_common_benchmark_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--binary", type=pathlib.Path, help="vdc-del executable (overrides --build-dir)"
    )
    parser.add_argument("--build-dir", type=pathlib.Path, default=ROOT / "build-release")
    parser.add_argument("--data-dir", type=pathlib.Path, default=ROOT / "data" / "volvis")
    parser.add_argument("--ijk-dir", type=pathlib.Path, default=ROOT / "tool")
    parser.add_argument("--ijkmeshinfo", type=pathlib.Path, help="ijkmeshinfo executable")
    parser.add_argument("--matrix", type=pathlib.Path, help="JSON dataset/configuration matrix")
    parser.add_argument(
        "--output-dir", type=pathlib.Path, help="report directory under artifacts/ by default"
    )
    parser.add_argument(
        "--jobs",
        type=positive_int,
        default=1,
        help="parallel cases; use 1 (default) for comparable latency measurements",
    )
    parser.add_argument("--repetitions", type=positive_int, default=3)
    parser.add_argument("--timeout", type=positive_float, default=600.0)
    parser.add_argument("--configuration", action="append", default=[], metavar="NAME")
    parser.add_argument("--keep-meshes", action="store_true")
    parser.add_argument("--skip-ijk", action="store_true", help="skip optional IJK quality metrics")
    parser.add_argument(
        "--quality-policy",
        choices=("record", "require-clean"),
        default="record",
        help=(
            "record quality metrics or require a clean oriented manifold without "
            "self-intersections"
        ),
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run reproducible VDC benchmarks using only the Python standard library."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    datasets = subparsers.add_parser("datasets", help="benchmark the curated local dataset corpus")
    add_common_benchmark_arguments(datasets)
    datasets.add_argument("--dataset", action="append", default=[], metavar="NAME")
    datasets.add_argument(
        "--case",
        action="append",
        default=[],
        type=parse_dataset_case,
        metavar="NAME:ISOVALUE",
        help="replace the built-in dataset list (repeatable)",
    )

    exhaustive = subparsers.add_parser("exhaustive", help="sweep isovalues over local datasets")
    add_common_benchmark_arguments(exhaustive)
    exhaustive.add_argument("--dataset", action="append", default=[], metavar="NAME")
    exhaustive.add_argument(
        "--range",
        action="append",
        default=[],
        type=parse_dataset_range,
        metavar="NAME:START:END",
        help="replace the built-in ranges (repeatable)",
    )
    exhaustive.add_argument("--step", default="0.1")
    exhaustive.add_argument("--max-values", type=int, default=0)
    exhaustive.add_argument(
        "--quick", action="store_true", help="run start, midpoint, and end only"
    )

    random_parser = subparsers.add_parser("random", help="generate deterministic random fields")
    add_common_benchmark_arguments(random_parser)
    random_parser.add_argument("--ijkgenscalar", type=pathlib.Path, help="ijkgenscalar executable")
    random_parser.add_argument("--fields", type=positive_int, default=5)
    random_parser.add_argument("--isovalues", type=positive_int, default=3)
    random_parser.add_argument("--dimension", type=positive_int, default=10)
    random_parser.add_argument("--max-value", type=positive_int, default=100)
    random_parser.add_argument("--seed", type=int, default=23)
    random_parser.add_argument("--keep-fields", action="store_true")

    compare = subparsers.add_parser("compare", help="compare two benchmark JSON reports")
    compare.add_argument("--baseline", type=pathlib.Path, required=True)
    compare.add_argument("--candidate", type=pathlib.Path, required=True)
    compare.add_argument("--output-dir", type=pathlib.Path)
    compare.add_argument(
        "--metric",
        choices=("reported_total_median_s", "wall_time_median_s"),
        default="reported_total_median_s",
    )
    compare.add_argument("--max-regression-percent", type=nonnegative_float, default=10.0)
    compare.add_argument(
        "--max-phase-regression-percent",
        type=nonnegative_float,
        help="per-phase bound (defaults to --max-regression-percent)",
    )
    compare.add_argument(
        "--ignore-phase-regressions",
        action="store_true",
        help="do not enforce captured per-phase medians",
    )
    compare.add_argument("--ignore-mesh-changes", action="store_true")
    compare.add_argument(
        "--meshdist",
        type=pathlib.Path,
        help="vdc-meshdist executable used when both reports retain OFF meshes",
    )
    compare.add_argument("--mesh-subdivision", type=positive_int, default=4)
    compare.add_argument(
        "--max-mesh-distance",
        type=nonnegative_float,
        default=1e-12,
        help=(
            "maximum sampled distance as a fraction of the baseline bounding-box diagonal"
        ),
    )
    compare.add_argument("--mesh-distance-timeout", type=positive_float, default=600.0)
    compare.add_argument(
        "--require-mesh-distance",
        action="store_true",
        help="fail a case when retained OFF meshes are unavailable",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    arguments = list(argv) if argv is not None else sys.argv[1:]
    parser = build_parser()
    args = parser.parse_args(arguments)
    invocation = [str(pathlib.Path(__file__).resolve()), *arguments]
    try:
        if args.command == "compare":
            return compare_reports(args, invocation)
        if args.command == "exhaustive" and args.max_values < 0:
            raise BenchmarkError("--max-values must be nonnegative")
        return run_benchmark_mode(args, invocation)
    except BenchmarkError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
