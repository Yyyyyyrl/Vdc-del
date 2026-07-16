#!/usr/bin/env python3
"""Pin down every observable isovertex-positioning pass in vdc-del."""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import os
import pathlib
import re
import struct
import subprocess
import tempfile
from typing import Any, NamedTuple


F32_BITS = re.compile(r"0x[0-9a-f]{8}\Z")
F64_BITS = re.compile(r"0x[0-9a-f]{16}\Z")
STAGE2_NAME = re.compile(r"stage2-pass-([1-9][0-9]*)-(multicycle|foldover)\Z")
PHASE_POSITION_NAMES = {
    "site",
    "after_original_sep_dir",
    "after_simplified_sep_dir",
    "after_crossover_policy_uncapped",
    "after_move_cap_pre_gate",
    "after_orientation_gate_final",
}


class Case(NamedTuple):
    fixture: str
    isovalue: str
    options: tuple[str, ...]
    expected_options: dict[str, Any]
    expect_stage2: bool = True


BASE_OPTIONS = {
    "position_multi_isov_on_delv": False,
    "foldover": True,
    "use_sep_dir": True,
    "move_cap": True,
    "move_cap_strict": True,
    "sep_split": 0,
    "supersample_r": 1,
    "site_sep_dist_f64": "0x0000000000000000",
}


def with_options(**updates: Any) -> dict[str, Any]:
    value = dict(BASE_OPTIONS)
    value.update(updates)
    return value


CASES = {
    "strict_foldover_sep": Case(
        "randomint_seed23_ascii.nrrd",
        "5",
        ("-foldover", "-use_sep_dir", "-move_cap_strict"),
        with_options(),
    ),
    "relax_foldover_sep": Case(
        "randomint_seed23_ascii.nrrd",
        "5",
        ("-foldover", "-use_sep_dir", "-move_cap_relax"),
        with_options(move_cap_strict=False),
    ),
    "no_cap_foldover_sep": Case(
        "randomint_seed23_ascii.nrrd",
        "5",
        ("-foldover", "-use_sep_dir", "-no_move_cap"),
        with_options(move_cap=False),
    ),
    "strict_no_foldover": Case(
        "randomint_seed23_ascii.nrrd",
        "5",
        ("-use_sep_dir", "-move_cap_strict"),
        with_options(foldover=False),
    ),
    "strict_foldover_reflection": Case(
        "randomint_seed23_ascii.nrrd",
        "5",
        ("-foldover", "-move_cap_strict"),
        with_options(use_sep_dir=False),
    ),
    "frog_resolution": Case(
        "isovertex_resolution/frog111_resolution_ascii.nrrd",
        "111",
        ("-sep_split", "2", "-sep_dist", "2", "-foldover", "-use_sep_dir", "-move_cap_strict"),
        with_options(sep_split=2),
    ),
    "frog_foldover_enabled": Case(
        "isovertex_resolution/frog111_foldover_ascii.nrrd",
        "111",
        ("-sep_split", "2", "-sep_dist", "2", "-foldover", "-use_sep_dir", "-move_cap_strict"),
        with_options(sep_split=2),
    ),
    "frog_foldover_disabled": Case(
        "isovertex_resolution/frog111_foldover_ascii.nrrd",
        "111",
        ("-sep_split", "2", "-sep_dist", "2", "-use_sep_dir", "-move_cap_strict"),
        with_options(foldover=False, sep_split=2),
    ),
    "aneurysm_move_cap_relax": Case(
        "isovertex_resolution/aneurysm111_move_cap_ascii.nrrd",
        "111",
        ("-sep_split", "2", "-sep_dist", "2", "-use_sep_dir", "-move_cap_relax"),
        with_options(foldover=False, move_cap_strict=False, sep_split=2),
    ),
    "saddle_default_strict": Case(
        "saddle_float.nrrd",
        "0",
        (),
        with_options(foldover=False, use_sep_dir=False),
    ),
    "saddle_explicit_strict": Case(
        "saddle_float.nrrd",
        "0",
        ("-move_cap_strict",),
        with_options(foldover=False, use_sep_dir=False),
    ),
    "saddle_forced_site": Case(
        "saddle_float.nrrd",
        "0",
        ("-position_multi_isov_on_delv",),
        with_options(position_multi_isov_on_delv=True, foldover=False, use_sep_dir=False),
        False,
    ),
}


TOP_LEVEL_FIELDS = {
    "schema",
    "stage",
    "options",
    "pass",
    "statistics",
    "vertices",
    "positioning_plans",
}
STATISTIC_FIELDS = {
    "single_cycle",
    "multi_cycle",
    "self_intersection_detected",
    "self_intersection_resolved",
    "self_intersection_unresolved",
    "had_unresolved",
    "strat_geometric_separation",
}


class RunResult(NamedTuple):
    snapshots: dict[str, bytes]
    payloads: dict[str, dict[str, Any]]
    mesh: bytes


class TraceRun(NamedTuple):
    files: dict[str, bytes]
    mesh: bytes
    summary: dict[str, Any]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def require_integer(value: Any, context: str, minimum: int = 0) -> int:
    require(type(value) is int, f"{context} must be an integer")
    require(value >= minimum, f"{context} must be at least {minimum}, got {value}")
    return value


def require_bool(value: Any, context: str) -> bool:
    require(type(value) is bool, f"{context} must be a boolean")
    return value


def require_bits(value: Any, pattern: re.Pattern[str], context: str) -> str:
    require(isinstance(value, str) and pattern.fullmatch(value) is not None,
            f"{context} is not a canonical IEEE bit string: {value!r}")
    return value


def decode_f64(value: str) -> float:
    return struct.unpack(">d", int(value[2:], 16).to_bytes(8, "big"))[0]


def require_vec_bits(value: Any, pattern: re.Pattern[str], context: str) -> list[str]:
    require(isinstance(value, list) and len(value) == 3, f"{context} must be a 3-vector")
    return [require_bits(component, pattern, f"{context}[{index}]")
            for index, component in enumerate(value)]


def validate_pass(value: Any, stage: str, context: str) -> None:
    if stage in {"positioning", "final"}:
        require(value is None, f"{context}.pass must be null")
        return
    stage_match = STAGE2_NAME.fullmatch(stage)
    require(stage_match is not None, f"{context} has an invalid Stage-2 name")
    require(isinstance(value, dict), f"{context}.pass must be an object")
    require(set(value) == {"index", "any_changed", "multicycle", "boundary_foldover"},
            f"{context}.pass has unexpected fields")
    require_integer(value["index"], f"{context}.pass.index", 1)
    require_bool(value["any_changed"], f"{context}.pass.any_changed")
    for phase in ("multicycle", "boundary_foldover"):
        counters = value[phase]
        require(isinstance(counters, dict) and set(counters) == {"detected", "resolved", "unresolved"},
                f"{context}.pass.{phase} has unexpected fields")
        detected = require_integer(counters["detected"], f"{context}.pass.{phase}.detected")
        resolved = require_integer(counters["resolved"], f"{context}.pass.{phase}.resolved")
        unresolved = require_integer(counters["unresolved"], f"{context}.pass.{phase}.unresolved")
        require(resolved + unresolved <= detected,
                f"{context}.pass.{phase} resolves more cases than it detects")
    if stage_match.group(2) == "multicycle":
        require(all(value["boundary_foldover"][key] == 0
                    for key in ("detected", "resolved", "unresolved")),
                f"{context}.pass boundary counters must be zero before the foldover phase")


def validate_vertices(value: Any, context: str) -> tuple[dict[int, int], int]:
    require(isinstance(value, list) and value, f"{context}.vertices must be a non-empty list")
    owner_cycle_counts: dict[int, int] = {}
    total_cycles = 0
    prior_owner = -1
    for index, vertex in enumerate(value):
        item = f"{context}.vertices[{index}]"
        require(isinstance(vertex, dict) and set(vertex) == {"vertex", "center_f64", "cycles"},
                f"{item} has unexpected fields")
        owner = require_integer(vertex["vertex"], f"{item}.vertex")
        require(owner > prior_owner, f"{context}.vertices are not strictly sorted by owner")
        prior_owner = owner
        center = require_vec_bits(vertex["center_f64"], F64_BITS, f"{item}.center_f64")
        require(all(math.isfinite(decode_f64(component)) for component in center),
                f"{item}.center_f64 contains a non-finite coordinate")
        cycles = vertex["cycles"]
        require(isinstance(cycles, list) and cycles, f"{item}.cycles must be non-empty")
        owner_cycle_counts[owner] = len(cycles)
        total_cycles += len(cycles)
        for cycle_index, cycle in enumerate(cycles):
            cycle_context = f"{item}.cycles[{cycle_index}]"
            require(isinstance(cycle, dict) and set(cycle) == {"cycle", "facet_count", "position_f64"},
                    f"{cycle_context} has unexpected fields")
            require(cycle["cycle"] == cycle_index, f"{cycle_context}.cycle is not dense")
            require_integer(cycle["facet_count"], f"{cycle_context}.facet_count", 1)
            position = require_vec_bits(cycle["position_f64"], F64_BITS,
                                        f"{cycle_context}.position_f64")
            require(all(math.isfinite(decode_f64(component)) for component in position),
                    f"{cycle_context}.position_f64 contains a non-finite coordinate")
    return owner_cycle_counts, total_cycles


def validate_phase_position(value: Any, context: str) -> None:
    require(isinstance(value, dict) and set(value) == {"applicable", "position_f64"},
            f"{context} has unexpected fields")
    applicable = require_bool(value["applicable"], f"{context}.applicable")
    position = require_vec_bits(value["position_f64"], F64_BITS,
                                f"{context}.position_f64")
    require(all(math.isfinite(decode_f64(component)) for component in position),
            f"{context}.position_f64 contains a non-finite coordinate")
    if not applicable:
        require(position == ["0x0000000000000000"] * 3,
                f"{context}.position_f64 must be canonical zero when inapplicable")


def validate_plan(plan: Any, context: str) -> tuple[int, int]:
    expected = {
        "vertex", "cycle", "cycle_count", "facet_count", "crossover",
        "separation_direction", "move_cap", "placement", "orientation_gate_moved_to_site",
        "phase_positions",
    }
    require(isinstance(plan, dict) and set(plan) == expected, f"{context} has unexpected fields")
    owner = require_integer(plan["vertex"], f"{context}.vertex")
    cycle = require_integer(plan["cycle"], f"{context}.cycle")
    require_integer(plan["cycle_count"], f"{context}.cycle_count", 2)
    require_integer(plan["facet_count"], f"{context}.facet_count", 1)
    require(plan["placement"] in {
        "forced-site", "site-fallback", "separation-direction", "crossover-direction", "crossover-site"
    }, f"{context}.placement is invalid")
    require_bool(plan["orientation_gate_moved_to_site"], f"{context}.orientation_gate_moved_to_site")

    crossover = plan["crossover"]
    require(isinstance(crossover, dict) and set(crossover) == {
        "candidates_ge4", "found", "multiplicity", "vertex_low", "vertex_high",
        "incident_on_owner", "other_vertex", "direction_f64",
    }, f"{context}.crossover has unexpected fields")
    require_integer(crossover["candidates_ge4"], f"{context}.crossover.candidates_ge4")
    require_bool(crossover["found"], f"{context}.crossover.found")
    require_integer(crossover["multiplicity"], f"{context}.crossover.multiplicity")
    for key in ("vertex_low", "vertex_high", "other_vertex"):
        require(type(crossover[key]) is int and crossover[key] >= -1,
                f"{context}.crossover.{key} must be an integer >= -1")
    require_bool(crossover["incident_on_owner"], f"{context}.crossover.incident_on_owner")
    require_vec_bits(crossover["direction_f64"], F64_BITS, f"{context}.crossover.direction_f64")

    separation = plan["separation_direction"]
    require(isinstance(separation, dict) and set(separation) == {
        "skipped_for_crossover", "attempted", "found_original", "original_f32",
        "simplify_attempted", "simplified_facet_count", "found_simplified",
        "simplified_f32", "found_final", "final_f32",
    }, f"{context}.separation_direction has unexpected fields")
    for key in ("skipped_for_crossover", "attempted", "found_original", "simplify_attempted",
                "found_simplified", "found_final"):
        require_bool(separation[key], f"{context}.separation_direction.{key}")
    require_integer(separation["simplified_facet_count"],
                    f"{context}.separation_direction.simplified_facet_count")
    for key in ("original_f32", "simplified_f32", "final_f32"):
        require_vec_bits(separation[key], F32_BITS, f"{context}.separation_direction.{key}")

    cap = plan["move_cap"]
    require(isinstance(cap, dict) and set(cap) == {
        "enabled", "strict", "bound_finite", "clamped_radius", "directional",
        "sphere_radius_f64", "maxdist_f64", "cap_radius_f64", "acute_dihedral_constraints",
        "strict_preserve_hits", "strict_preserve_rejects", "direction_keep", "direction_skip",
    }, f"{context}.move_cap has unexpected fields")
    for key in ("enabled", "strict", "bound_finite", "clamped_radius", "directional"):
        require_bool(cap[key], f"{context}.move_cap.{key}")
    for key in ("sphere_radius_f64", "maxdist_f64", "cap_radius_f64"):
        require_bits(cap[key], F64_BITS, f"{context}.move_cap.{key}")
    for key in ("acute_dihedral_constraints", "strict_preserve_hits", "strict_preserve_rejects",
                "direction_keep", "direction_skip"):
        require_integer(cap[key], f"{context}.move_cap.{key}")

    phases = plan["phase_positions"]
    require(isinstance(phases, dict) and set(phases) == PHASE_POSITION_NAMES,
            f"{context}.phase_positions has unexpected fields")
    for name in PHASE_POSITION_NAMES:
        validate_phase_position(phases[name], f"{context}.phase_positions.{name}")
    require(phases["site"]["applicable"],
            f"{context}.phase_positions.site must be applicable")
    require(phases["after_orientation_gate_final"]["applicable"],
            f"{context}.phase_positions final must be applicable")
    require(phases["after_original_sep_dir"]["applicable"] == separation["found_original"],
            f"{context}.phase_positions original applicability disagrees with its decision")
    require(phases["after_simplified_sep_dir"]["applicable"] == separation["found_simplified"],
            f"{context}.phase_positions simplified applicability disagrees with its decision")

    if plan["placement"] == "forced-site":
        for name in (
            "after_original_sep_dir",
            "after_simplified_sep_dir",
            "after_crossover_policy_uncapped",
            "after_move_cap_pre_gate",
        ):
            require(not phases[name]["applicable"],
                    f"{context}.phase_positions.{name} must be inapplicable in forced-site mode")
    else:
        require(phases["after_crossover_policy_uncapped"]["applicable"],
                f"{context}.phase_positions uncapped policy must be applicable")
        require(phases["after_move_cap_pre_gate"]["applicable"],
                f"{context}.phase_positions pre-gate position must be applicable")

    site = phases["site"]["position_f64"]
    uncapped = phases["after_crossover_policy_uncapped"]["position_f64"]
    pre_gate = phases["after_move_cap_pre_gate"]["position_f64"]
    final = phases["after_orientation_gate_final"]["position_f64"]
    if plan["placement"] in {"forced-site", "site-fallback", "crossover-site"}:
        require(final == site,
                f"{context}.phase_positions site placement must end at the site")
    if plan["placement"] in {"site-fallback", "crossover-site"}:
        require(uncapped == site and pre_gate == site,
                f"{context}.phase_positions site policy must remain at the site")
    if plan["placement"] != "forced-site" and (not cap["enabled"] or not cap["clamped_radius"]):
        require(pre_gate == uncapped,
                f"{context}.phase_positions uncapped and pre-gate positions unexpectedly differ")
    if plan["orientation_gate_moved_to_site"]:
        require(final == site,
                f"{context}.phase_positions orientation gate did not move to the site")
    else:
        require(plan["placement"] == "forced-site" or final == pre_gate,
                f"{context}.phase_positions final position differs without a gate move")
    return owner, cycle


def validate_snapshot(raw: bytes, expected_stage: str, expected_options: dict[str, Any], context: str) -> dict[str, Any]:
    try:
        payload = json.loads(raw)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise AssertionError(f"{context} is not valid JSON: {error}") from error
    require(isinstance(payload, dict) and set(payload) == TOP_LEVEL_FIELDS,
            f"{context} has unexpected top-level fields")
    require(payload["schema"] == "vdc-isovertex-snapshot-v2", f"{context} has wrong schema")
    require(payload["stage"] == expected_stage, f"{context} has stage {payload['stage']!r}")
    require(payload["options"] == expected_options, f"{context} has unexpected options")
    validate_pass(payload["pass"], expected_stage, context)

    stats = payload["statistics"]
    require(isinstance(stats, dict) and set(stats) == STATISTIC_FIELDS,
            f"{context}.statistics has unexpected fields")
    for key in STATISTIC_FIELDS - {"had_unresolved"}:
        require_integer(stats[key], f"{context}.statistics.{key}")
    require_bool(stats["had_unresolved"], f"{context}.statistics.had_unresolved")

    owner_cycles, total_cycles = validate_vertices(payload["vertices"], context)
    plans = payload["positioning_plans"]
    require(isinstance(plans, list), f"{context}.positioning_plans must be a list")
    plan_keys = [validate_plan(plan, f"{context}.positioning_plans[{index}]")
                 for index, plan in enumerate(plans)]
    require(plan_keys == sorted(plan_keys) and len(plan_keys) == len(set(plan_keys)),
            f"{context}.positioning_plans must have unique sorted keys")
    expected_plan_keys = [
        (owner, cycle)
        for owner, cycle_count in owner_cycles.items()
        if cycle_count > 1
        for cycle in range(cycle_count)
    ]
    require(plan_keys == expected_plan_keys,
            f"{context}.positioning_plans do not cover every multi-cycle owner/cycle")
    for plan in plans:
        require(plan["cycle_count"] == owner_cycles[plan["vertex"]],
                f"{context}: positioning plan cycle count disagrees with vertex")
        require(plan["cycle"] < plan["cycle_count"],
                f"{context}: positioning plan cycle is out of range")
        vertex = next(item for item in payload["vertices"]
                      if item["vertex"] == plan["vertex"])
        phases = plan["phase_positions"]
        require(phases["site"]["position_f64"] == vertex["center_f64"],
                f"{context}: positioning plan site differs from its owner center")
        if expected_stage == "positioning":
            cycle = vertex["cycles"][plan["cycle"]]
            require(phases["after_orientation_gate_final"]["position_f64"]
                    == cycle["position_f64"],
                    f"{context}: positioning plan final phase differs from its cycle position")

    payload["_summary"] = {
        "owners": len(owner_cycles),
        "cycles": total_cycles,
        "plans": len(plans),
    }
    return payload


def run_once(binary: pathlib.Path, fixture_dir: pathlib.Path, case_name: str, case: Case,
             root: pathlib.Path, repetition: int) -> RunResult:
    run_dir = root / f"{case_name}-{repetition}"
    snapshot_dir = run_dir / "snapshots"
    run_dir.mkdir()
    snapshot_dir.mkdir()
    mesh_path = run_dir / "mesh.off"
    fixture = fixture_dir / case.fixture
    require(fixture.is_file(), f"missing fixture for {case_name}: {fixture}")
    command = [
        str(binary), "-terse", *case.options, "-off", "-o", str(mesh_path),
        case.isovalue, str(fixture)
    ]
    environment = os.environ.copy()
    environment.pop("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET", None)
    environment["VDC_ISOVERTEX_SNAPSHOT_DIR"] = str(snapshot_dir)
    result = subprocess.run(
        command,
        cwd=run_dir,
        capture_output=True,
        text=True,
        env=environment,
        timeout=180,
    )
    require(result.returncode == 0,
            f"{case_name} repetition {repetition} failed ({result.returncode})\n"
            f"command: {' '.join(command)}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}")
    require(mesh_path.is_file(), f"{case_name} repetition {repetition} did not write a mesh")
    require(not (run_dir / "simple_multi_failures_trace").exists(),
            f"{case_name} repetition {repetition} wrote trace output without -multi_isov_trace")

    paths = sorted(snapshot_dir.glob("*.json"))
    names = [path.stem for path in paths]
    require("final" in names and "positioning" in names,
            f"{case_name} repetition {repetition} lacks positioning/final snapshots: {names}")

    stage2_names: dict[int, dict[str, str]] = {}
    for name in names:
        if name in {"positioning", "final"}:
            continue
        match = STAGE2_NAME.fullmatch(name)
        require(match is not None,
                f"{case_name} repetition {repetition} has an invalid snapshot name: {name}")
        pass_index = int(match.group(1))
        phase = match.group(2)
        require(phase not in stage2_names.setdefault(pass_index, {}),
                f"{case_name} repetition {repetition} duplicates pass {pass_index} {phase}")
        stage2_names[pass_index][phase] = name

    pass_indices = sorted(stage2_names)
    require(pass_indices == list(range(1, len(pass_indices) + 1)),
            f"{case_name} repetition {repetition} has non-contiguous Stage-2 passes")
    for pass_index, phases in stage2_names.items():
        require(set(phases) == {"multicycle", "foldover"},
                f"{case_name} repetition {repetition} pass {pass_index} lacks a phase: {phases}")
    require(bool(pass_indices) == case.expect_stage2,
            f"{case_name} repetition {repetition} Stage-2 presence mismatch: {stage2_names}")
    expected_names = {
        "positioning",
        "final",
        *(name for phases in stage2_names.values() for name in phases.values()),
    }
    require(set(names) == expected_names,
            f"{case_name} repetition {repetition} has unexpected snapshot files: {names}")

    snapshots = {path.stem: path.read_bytes() for path in paths}
    payloads = {
        stage: validate_snapshot(raw, stage, case.expected_options,
                                 f"{case_name} repetition {repetition} {stage}")
        for stage, raw in snapshots.items()
    }
    for pass_index in pass_indices:
        multicycle = payloads[stage2_names[pass_index]["multicycle"]]
        foldover = payloads[stage2_names[pass_index]["foldover"]]
        require(multicycle["pass"]["index"] == pass_index
                and foldover["pass"]["index"] == pass_index,
                f"{case_name} repetition {repetition} pass {pass_index} index mismatch")
        require(multicycle["pass"]["multicycle"] == foldover["pass"]["multicycle"],
                f"{case_name} repetition {repetition} pass {pass_index} multicycle counters differ")
        require(not multicycle["pass"]["any_changed"] or foldover["pass"]["any_changed"],
                f"{case_name} repetition {repetition} pass {pass_index} lost a change")
        require(multicycle["positioning_plans"] == foldover["positioning_plans"],
                f"{case_name} repetition {repetition} pass {pass_index} changed positioning plans")

        before_stats = multicycle["statistics"]
        after_stats = foldover["statistics"]
        boundary = foldover["pass"]["boundary_foldover"]
        for field, counter in (
            ("self_intersection_detected", "detected"),
            ("self_intersection_resolved", "resolved"),
            ("self_intersection_unresolved", "unresolved"),
        ):
            require(after_stats[field] == before_stats[field] + boundary[counter],
                    f"{case_name} repetition {repetition} pass {pass_index} has inconsistent {field}")
        require(after_stats["had_unresolved"]
                == (before_stats["had_unresolved"] or boundary["unresolved"] > 0),
                f"{case_name} repetition {repetition} pass {pass_index} has inconsistent unresolved state")

    if pass_indices:
        last_pass = payloads[stage2_names[pass_indices[-1]]["foldover"]]
        require(payloads["final"]["vertices"] == last_pass["vertices"],
                f"{case_name} repetition {repetition}: final positions differ from the last pass")
        require(payloads["final"]["statistics"] == last_pass["statistics"],
                f"{case_name} repetition {repetition}: final stats differ from the last pass")
    else:
        require(payloads["final"]["vertices"] == payloads["positioning"]["vertices"],
                f"{case_name} repetition {repetition}: early final positions differ from positioning")
        require(payloads["final"]["statistics"] == payloads["positioning"]["statistics"],
                f"{case_name} repetition {repetition}: early final stats differ from positioning")
    return RunResult(snapshots, payloads, mesh_path.read_bytes())


def parse_unresolved_summary(raw: bytes, context: str) -> dict[str, Any]:
    try:
        lines = raw.decode("utf-8").splitlines()
    except UnicodeDecodeError as error:
        raise AssertionError(f"{context} is not UTF-8: {error}") from error
    require(len(lines) == 2, f"{context} must contain exactly two lines")
    count_fields = lines[0].split()
    vertex_fields = lines[1].split()
    require(len(count_fields) == 2 and count_fields[0] == "count",
            f"{context} has an invalid count line")
    require(vertex_fields and vertex_fields[0] == "vertex_indices",
            f"{context} has an invalid vertex line")
    try:
        count = int(count_fields[1])
        vertices = [int(value) for value in vertex_fields[1:]]
    except ValueError as error:
        raise AssertionError(f"{context} contains a non-integer field") from error
    require(count == len(vertices), f"{context} count does not match its vertex list")
    require(vertices == sorted(set(vertices)), f"{context} vertices must be unique and sorted")
    return {"count": count, "vertices": vertices}


def trace_witness_inventory(files: dict[str, bytes]) -> dict[str, list[str]]:
    within: list[str] = []
    between: list[str] = []
    without: list[str] = []
    for relative, raw in sorted(files.items()):
        if not relative.endswith(".txt") or "/selfi_v" not in f"/{relative}":
            continue
        try:
            lines = raw.decode("utf-8").splitlines()
        except UnicodeDecodeError as error:
            raise AssertionError(f"trace summary {relative} is not UTF-8: {error}") from error
        has_within = any(line.startswith("within_witness ") for line in lines)
        has_between = any(line.startswith("between_witness ") for line in lines)
        if has_within:
            within.append(relative)
        if has_between:
            between.append(relative)
        if not has_within and not has_between:
            without.append(relative)
    return {
        "within_witness": within,
        "between_witness": between,
        "no_witness_detail": without,
    }


def run_trace_once(binary: pathlib.Path, fixture_dir: pathlib.Path,
                   root: pathlib.Path, repetition: int) -> TraceRun:
    run_dir = root / f"multi-isov-trace-{repetition}"
    run_dir.mkdir()
    mesh_path = run_dir / "mesh.off"
    fixture = fixture_dir / "randomint_seed23_ascii.nrrd"
    command = [
        str(binary),
        "-terse",
        "-multi_isov_trace",
        "-foldover",
        "-use_sep_dir",
        "-move_cap_strict",
        "-off",
        "-o",
        str(mesh_path),
        "5",
        str(fixture),
    ]
    environment = os.environ.copy()
    environment["VDC_REGRESSION_RUN"] = "1"
    environment.pop("VDC_ISOVERTEX_SNAPSHOT_DIR", None)
    environment.pop("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET", None)
    result = subprocess.run(
        command,
        cwd=run_dir,
        capture_output=True,
        text=True,
        env=environment,
        timeout=180,
    )
    require(result.returncode == 0,
            f"multi-isov trace repetition {repetition} failed ({result.returncode})\n"
            f"command: {' '.join(command)}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}")
    require(mesh_path.is_file(), f"multi-isov trace repetition {repetition} did not write a mesh")

    base = run_dir / "simple_multi_failures_trace"
    dataset_root = base / fixture.stem
    require(dataset_root.is_dir(),
            f"multi-isov trace repetition {repetition} did not create {dataset_root.relative_to(run_dir)}")
    configurations = sorted(path for path in dataset_root.iterdir() if path.is_dir())
    require(len(configurations) == 1,
            f"multi-isov trace repetition {repetition} created {len(configurations)} configurations")
    trace_root = configurations[0]
    files = {
        path.relative_to(trace_root).as_posix(): path.read_bytes()
        for path in sorted(item for item in trace_root.rglob("*") if item.is_file())
    }
    require(files, f"multi-isov trace repetition {repetition} wrote no trace files")

    local_name = "local/local_unresolved_vertices.txt"
    final_name = "final/final_unresolved_vertices.txt"
    require(local_name in files, f"multi-isov trace repetition {repetition} lacks {local_name}")
    require(final_name in files, f"multi-isov trace repetition {repetition} lacks {final_name}")
    local = parse_unresolved_summary(files[local_name], local_name)
    final = parse_unresolved_summary(files[final_name], final_name)
    frozen_unresolved = {"count": 1, "vertices": [164]}
    require(local == frozen_unresolved,
            f"multi-isov trace repetition {repetition} changed the frozen local unresolved set")
    require(final == frozen_unresolved,
            f"multi-isov trace repetition {repetition} changed the frozen final unresolved set")

    witnesses = trace_witness_inventory(files)
    summary = {
        "trace_root": trace_root.relative_to(base).as_posix(),
        "mesh_sha256": digest(mesh_path.read_bytes()),
        "local_unresolved": local,
        "final_unresolved": final,
        "witness_detail": witnesses,
        "files": {relative: digest(raw) for relative, raw in sorted(files.items())},
    }
    return TraceRun(files, mesh_path.read_bytes(), summary)


def decision_summary(payload: dict[str, Any]) -> dict[str, Any]:
    counters: collections.Counter[str] = collections.Counter()
    for plan in payload["positioning_plans"]:
        crossover = plan["crossover"]
        separation = plan["separation_direction"]
        cap = plan["move_cap"]
        counters[f"placement:{plan['placement']}"] += 1
        counters["crossover_found"] += int(crossover["found"])
        counters["sep_dir_attempted"] += int(separation["attempted"])
        counters["sep_dir_found_original"] += int(separation["found_original"])
        counters["simplify_attempted"] += int(separation["simplify_attempted"])
        counters["sep_dir_found_simplified"] += int(separation["found_simplified"])
        counters["move_cap_bound_finite"] += int(cap["bound_finite"])
        counters["move_cap_clamped_radius"] += int(cap["clamped_radius"])
        counters["orientation_gate_moved_to_site"] += int(plan["orientation_gate_moved_to_site"])
    return dict(sorted(counters.items()))


def golden_summary(run: RunResult) -> dict[str, Any]:
    final = run.payloads["final"]
    positioning = run.payloads["positioning"]
    return {
        "mesh_sha256": digest(run.mesh),
        "snapshots": {stage: digest(raw) for stage, raw in sorted(run.snapshots.items())},
        "owners": final["_summary"]["owners"],
        "cycles": final["_summary"]["cycles"],
        "positioning_plans": final["_summary"]["plans"],
        "final_statistics": final["statistics"],
        "decision_counts": decision_summary(positioning),
    }


def validate_failed_snapshot_destination(binary: pathlib.Path, fixture_dir: pathlib.Path,
                                         reference_mesh: bytes, root: pathlib.Path) -> None:
    run_dir = root / "snapshot-destination-failure"
    run_dir.mkdir()
    invalid_destination = run_dir / "not-a-directory"
    invalid_destination.write_text("occupied\n", encoding="utf-8")
    mesh_path = run_dir / "mesh.off"
    case = CASES["strict_foldover_sep"]
    fixture = fixture_dir / case.fixture
    command = [
        str(binary), "-terse", *case.options, "-off", "-o", str(mesh_path),
        case.isovalue, str(fixture)
    ]
    environment = os.environ.copy()
    environment["VDC_ISOVERTEX_SNAPSHOT_DIR"] = str(invalid_destination)
    result = subprocess.run(command, cwd=run_dir, capture_output=True, text=True,
                            env=environment, timeout=180)
    require(result.returncode == 0,
            f"invalid snapshot destination changed extraction outcome\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}")
    require(mesh_path.read_bytes() == reference_mesh,
            "invalid snapshot destination changed deterministic mesh bytes")
    require(invalid_destination.is_file(), "snapshot recorder altered the invalid destination")


def validate_unset_snapshot_environment(binary: pathlib.Path, fixture_dir: pathlib.Path,
                                        reference_mesh: bytes, root: pathlib.Path) -> None:
    run_dir = root / "snapshot-environment-unset"
    run_dir.mkdir()
    mesh_path = run_dir / "mesh.off"
    unexpected_snapshot_dir = run_dir / "snapshots"
    case = CASES["strict_foldover_sep"]
    fixture = fixture_dir / case.fixture
    command = [
        str(binary), "-terse", *case.options, "-off", "-o", str(mesh_path),
        case.isovalue, str(fixture)
    ]
    environment = os.environ.copy()
    environment.pop("VDC_ISOVERTEX_SNAPSHOT_DIR", None)
    result = subprocess.run(command, cwd=run_dir, capture_output=True, text=True,
                            env=environment, timeout=180)
    require(result.returncode == 0,
            f"unset snapshot environment changed extraction outcome\n"
            f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}")
    require(mesh_path.read_bytes() == reference_mesh,
            "unset snapshot environment changed deterministic mesh bytes")
    require(not unexpected_snapshot_dir.exists(),
            "unset snapshot environment created a snapshot directory")
    require(not list(run_dir.rglob("*.json")),
            "unset snapshot environment wrote a snapshot JSON file")


def stage2_counter(run: RunResult, phase: str, counter: str) -> int:
    return sum(
        payload["pass"][phase][counter]
        for stage, payload in run.payloads.items()
        if stage.endswith("-foldover")
    )


def moved_cycle_count(run: RunResult) -> int:
    positioning = run.payloads["positioning"]["vertices"]
    final = run.payloads["final"]["vertices"]
    require(len(positioning) == len(final), "positioning/final owner counts differ")
    moved = 0
    for before_owner, after_owner in zip(positioning, final):
        require(before_owner["vertex"] == after_owner["vertex"],
                "positioning/final owner ordering differs")
        require(len(before_owner["cycles"]) == len(after_owner["cycles"]),
                "positioning/final cycle counts differ")
        moved += sum(
            before["position_f64"] != after["position_f64"]
            for before, after in zip(before_owner["cycles"], after_owner["cycles"])
        )
    return moved


def validate_required_coverage(runs: dict[str, RunResult]) -> None:
    resolution = runs["frog_resolution"]
    resolution_decisions = decision_summary(resolution.payloads["positioning"])
    require(resolution_decisions["crossover_found"] > 0,
            "frog resolution fixture did not exercise crossover detection")
    require(resolution_decisions["simplify_attempted"] > 0,
            "frog resolution fixture did not exercise cycle simplification")
    require(resolution_decisions["sep_dir_found_simplified"] > 0,
            "frog resolution fixture did not recover a simplified separation direction")
    require(
        stage2_counter(resolution, "multicycle", "detected")
        + stage2_counter(resolution, "boundary_foldover", "detected") > 0,
        "frog resolution fixture did not exercise Stage 2",
    )
    require(moved_cycle_count(resolution) > 0,
            "frog resolution Stage 2 did not move any isovertex")

    foldover_enabled = runs["frog_foldover_enabled"]
    foldover_disabled = runs["frog_foldover_disabled"]
    require(stage2_counter(foldover_enabled, "boundary_foldover", "detected") > 0,
            "frog foldover fixture did not detect a boundary foldover")
    require(stage2_counter(foldover_enabled, "boundary_foldover", "resolved") > 0,
            "frog foldover fixture did not resolve a boundary foldover")
    require(moved_cycle_count(foldover_enabled) > 0,
            "enabled frog foldover case did not move a boundary isovertex")
    require(stage2_counter(foldover_disabled, "boundary_foldover", "detected") == 0,
            "disabled frog foldover case unexpectedly ran the boundary phase")
    require(moved_cycle_count(foldover_disabled) == 0,
            "disabled frog foldover case unexpectedly moved an isovertex")

    aneurysm_decisions = decision_summary(
        runs["aneurysm_move_cap_relax"].payloads["positioning"])
    require(aneurysm_decisions["move_cap_bound_finite"] > 0,
            "aneurysm fixture did not compute a finite move-cap bound")
    require(aneurysm_decisions["move_cap_clamped_radius"] > 0,
            "aneurysm fixture did not clamp a move-cap radius")

    saddle_default = runs["saddle_default_strict"]
    saddle_explicit = runs["saddle_explicit_strict"]
    require(saddle_default.snapshots == saddle_explicit.snapshots,
            "default move-cap mode differs from explicit strict mode on saddle")
    require(saddle_default.mesh == saddle_explicit.mesh,
            "default move-cap mesh differs from explicit strict mode on saddle")

    forced = runs["saddle_forced_site"]
    require(set(forced.snapshots) == {"positioning", "final"},
            "forced-site mode should skip all Stage-2 snapshots")
    require(all(
        plan["placement"] == "forced-site"
        for plan in forced.payloads["positioning"]["positioning_plans"]
    ), "forced-site mode has a non-forced positioning plan")
    require(all(
        cycle["position_f64"] == vertex["center_f64"]
        for vertex in forced.payloads["positioning"]["vertices"]
        if len(vertex["cycles"]) > 1
        for cycle in vertex["cycles"]
    ), "forced-site mode left a multi-cycle isovertex away from its Delaunay site")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=pathlib.Path, required=True)
    parser.add_argument("--fixture-dir", type=pathlib.Path, required=True)
    parser.add_argument("--golden", type=pathlib.Path, required=True)
    parser.add_argument("--print-current", action="store_true")
    args = parser.parse_args()

    binary = args.binary.resolve()
    fixture_dir = args.fixture_dir.resolve()
    require(binary.is_file(), f"missing vdc-del binary: {binary}")
    require(fixture_dir.is_dir(), f"missing fixture directory: {fixture_dir}")

    with tempfile.TemporaryDirectory(prefix="vdc-isovertex-snapshot-") as temp:
        root = pathlib.Path(temp)
        current: dict[str, Any] = {}
        runs: dict[str, RunResult] = {}
        for case_name, case in CASES.items():
            first = run_once(binary, fixture_dir, case_name, case, root, 1)
            second = run_once(binary, fixture_dir, case_name, case, root, 2)
            require(first.snapshots == second.snapshots,
                    f"{case_name} snapshots differ across identical runs")
            require(first.mesh == second.mesh,
                    f"{case_name} mesh differs across identical runs")
            current[case_name] = golden_summary(first)
            runs[case_name] = first

        validate_required_coverage(runs)
        validate_failed_snapshot_destination(
            binary, fixture_dir, runs["strict_foldover_sep"].mesh, root)
        validate_unset_snapshot_environment(
            binary, fixture_dir, runs["strict_foldover_sep"].mesh, root)

        trace_first = run_trace_once(binary, fixture_dir, root, 1)
        trace_second = run_trace_once(binary, fixture_dir, root, 2)
        require(trace_first.files == trace_second.files,
                "multi-isov trace tree differs across identical runs")
        require(trace_first.mesh == trace_second.mesh,
                "multi-isov trace mesh differs across identical runs")
        require(trace_first.mesh == runs["strict_foldover_sep"].mesh,
                "-multi_isov_trace changed strict/foldover/use-sep-dir mesh bytes")
        trace_current = trace_first.summary

    if args.print_current:
        print(json.dumps({
            "isovertex_passes": current,
            "multi_isov_trace": trace_current,
        }, indent=2, sort_keys=True))
        return 0

    try:
        expected = json.loads(args.golden.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise AssertionError(f"cannot read golden file {args.golden}: {error}") from error
    require(current == expected,
            "isovertex snapshots differ from the frozen pre-refactor baseline\n"
            f"expected:\n{json.dumps(expected, indent=2, sort_keys=True)}\n"
            f"actual:\n{json.dumps(current, indent=2, sort_keys=True)}")
    trace_golden = args.golden.with_name("multi_isov_trace_hashes.json")
    try:
        expected_trace = json.loads(trace_golden.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise AssertionError(f"cannot read trace golden file {trace_golden}: {error}") from error
    require(trace_current == expected_trace,
            "multi-isov trace tree differs from the frozen pre-refactor baseline\n"
            f"expected:\n{json.dumps(expected_trace, indent=2, sort_keys=True)}\n"
            f"actual:\n{json.dumps(trace_current, indent=2, sort_keys=True)}")
    print(
        f"Validated {len(CASES)} isovertex cases and one multi-isov trace case "
        "twice against frozen bit-exact snapshots."
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AssertionError as error:
        print(f"error: {error}", file=os.sys.stderr)
        raise SystemExit(1) from error
