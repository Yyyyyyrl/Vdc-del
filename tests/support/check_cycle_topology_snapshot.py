#!/usr/bin/env python3
"""Validate deterministic legacy cycle-topology snapshots from vdc-del."""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tempfile
from typing import Any, NamedTuple


EXPECTED_STAGES = ("initial", "final")


class CaseRun(NamedTuple):
    snapshots: dict[str, tuple[bytes, dict[str, Any]]]
    mesh: bytes


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def require_integer(value: Any, description: str, minimum: int = 0) -> int:
    require(type(value) is int, f"{description} must be an integer")
    require(value >= minimum, f"{description} must be at least {minimum}, got {value}")
    return value


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_snapshot(path: pathlib.Path, expected_stage: str) -> tuple[bytes, dict[str, Any]]:
    raw = path.read_bytes()
    try:
        payload = json.loads(raw)
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise AssertionError(f"invalid JSON in {path}: {error}") from error

    require(isinstance(payload, dict), f"{path} must contain a JSON object")
    require(
        set(payload) == {"stage", "vertices", "assignments"},
        f"{path} has unexpected top-level fields: {sorted(payload)}",
    )
    require(payload["stage"] == expected_stage, f"{path} has stage {payload['stage']!r}")
    require(isinstance(payload["vertices"], list), f"{path}: vertices must be a list")
    require(isinstance(payload["assignments"], list), f"{path}: assignments must be a list")

    owner_cycles: dict[int, list[list[list[int]]]] = {}
    cycle_memberships: collections.Counter[tuple[int, int, int, int]] = collections.Counter()
    cycle_count = 0
    for vertex_index, vertex_entry in enumerate(payload["vertices"]):
        context = f"{path}: vertices[{vertex_index}]"
        require(isinstance(vertex_entry, dict), f"{context} must be an object")
        require(set(vertex_entry) == {"vertex", "cycles"}, f"{context} has unexpected fields")
        owner = require_integer(vertex_entry["vertex"], f"{context}.vertex")
        require(owner not in owner_cycles, f"{context}: duplicate owner {owner}")
        cycles = vertex_entry["cycles"]
        require(isinstance(cycles, list), f"{context}.cycles must be a list")
        require(cycles, f"{context}: active owner {owner} has no cycles")
        owner_cycles[owner] = cycles
        cycle_count += len(cycles)

        owner_facets: set[tuple[int, int]] = set()
        for cycle_id, cycle in enumerate(cycles):
            cycle_context = f"{context}.cycles[{cycle_id}]"
            require(isinstance(cycle, list), f"{cycle_context} must be a list")
            require(cycle, f"{cycle_context} must not be empty")
            cycle_facets: set[tuple[int, int]] = set()
            for facet_index, facet in enumerate(cycle):
                facet_context = f"{cycle_context}[{facet_index}]"
                require(
                    isinstance(facet, list) and len(facet) == 2,
                    f"{facet_context} must be a [cell, facet] pair",
                )
                cell = require_integer(facet[0], f"{facet_context}.cell")
                local_facet = require_integer(facet[1], f"{facet_context}.facet")
                require(local_facet < 4, f"{facet_context}.facet must be in [0, 3]")
                facet_key = (cell, local_facet)
                require(facet_key not in cycle_facets, f"{cycle_context} repeats facet {facet_key}")
                require(
                    facet_key not in owner_facets,
                    f"{context}: facet {facet_key} appears in multiple cycles",
                )
                cycle_facets.add(facet_key)
                owner_facets.add(facet_key)
                cycle_memberships[(cell, local_facet, owner, cycle_id)] += 1

    assignment_memberships: collections.Counter[tuple[int, int, int, int]] = collections.Counter()
    assignment_keys: set[tuple[int, int, int]] = set()
    slots_by_facet: dict[tuple[int, int], set[int]] = collections.defaultdict(set)
    for assignment_index, assignment in enumerate(payload["assignments"]):
        context = f"{path}: assignments[{assignment_index}]"
        require(isinstance(assignment, dict), f"{context} must be an object")
        require(
            set(assignment) == {"cell", "facet", "slot", "vertex", "cycle"},
            f"{context} has unexpected fields",
        )
        cell = require_integer(assignment["cell"], f"{context}.cell")
        local_facet = require_integer(assignment["facet"], f"{context}.facet")
        slot = require_integer(assignment["slot"], f"{context}.slot")
        owner = require_integer(assignment["vertex"], f"{context}.vertex")
        cycle_id = require_integer(assignment["cycle"], f"{context}.cycle")
        require(local_facet < 4, f"{context}.facet must be in [0, 3]")
        require(slot < 3, f"{context}.slot must be in [0, 2]")

        assignment_key = (cell, local_facet, slot)
        require(assignment_key not in assignment_keys, f"{context}: duplicate key {assignment_key}")
        assignment_keys.add(assignment_key)
        slots_by_facet[(cell, local_facet)].add(slot)

        require(owner in owner_cycles, f"{context}: assignment references missing owner {owner}")
        require(
            cycle_id < len(owner_cycles[owner]),
            f"{context}: assignment references missing cycle {cycle_id} on owner {owner}",
        )
        require(
            [cell, local_facet] in owner_cycles[owner][cycle_id],
            f"{context}: assigned facet is absent from owner {owner} cycle {cycle_id}",
        )
        assignment_memberships[(cell, local_facet, owner, cycle_id)] += 1

    for facet_key, slots in slots_by_facet.items():
        require(slots == {0, 1, 2}, f"{path}: facet {facet_key} does not have all three slots")
    require(
        cycle_memberships == assignment_memberships,
        f"{path}: cycle membership and facet assignments are not one-to-one",
    )

    summary = {
        "sha256": digest(raw),
        "owners": len(owner_cycles),
        "cycles": cycle_count,
        "assignments": len(payload["assignments"]),
        "multi_cycle_owners": sorted(
            owner for owner, cycles in owner_cycles.items() if len(cycles) > 1
        ),
    }
    return raw, summary


def run_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    case_name: str,
    options: list[str],
    isovalue: str,
    fixture_name: str,
    root: pathlib.Path,
    repetition: int,
) -> CaseRun:
    run_dir = root / f"{case_name}-{repetition}"
    snapshot_dir = run_dir / "snapshots"
    run_dir.mkdir()
    snapshot_dir.mkdir()
    output_path = run_dir / "mesh.off"
    command = [
        str(binary),
        "-terse",
        *options,
        "-off",
        "-o",
        str(output_path),
        isovalue,
        str(fixture_dir / fixture_name),
    ]
    environment = os.environ.copy()
    environment.pop("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET", None)
    environment["VDC_CYCLE_SNAPSHOT_DIR"] = str(snapshot_dir)
    result = subprocess.run(
        command,
        cwd=run_dir,
        capture_output=True,
        text=True,
        env=environment,
        timeout=180,
    )
    require(
        result.returncode == 0,
        f"{case_name} run {repetition} failed with {result.returncode}\n"
        f"command: {' '.join(command)}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}",
    )
    require(output_path.is_file(), f"{case_name} run {repetition} did not write its mesh")
    require(
        {path.name for path in snapshot_dir.iterdir()} == {"initial.json", "final.json"},
        f"{case_name} run {repetition} did not write exactly the two expected snapshots",
    )
    return CaseRun(
        snapshots={
            stage: parse_snapshot(snapshot_dir / f"{stage}.json", stage)
            for stage in EXPECTED_STAGES
        },
        mesh=output_path.read_bytes(),
    )


def run_no_topology_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    root: pathlib.Path,
    repetition: int,
) -> tuple[int, str, str]:
    run_dir = root / f"all_positive-{repetition}"
    snapshot_dir = run_dir / "snapshots"
    run_dir.mkdir()
    snapshot_dir.mkdir()
    output_path = run_dir / "mesh.off"
    command = [
        str(binary),
        "-terse",
        "-off",
        "-o",
        str(output_path),
        "0",
        str(fixture_dir / "all_positive_float.nrrd"),
    ]
    environment = os.environ.copy()
    environment.pop("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET", None)
    environment["VDC_CYCLE_SNAPSHOT_DIR"] = str(snapshot_dir)
    result = subprocess.run(
        command,
        cwd=run_dir,
        capture_output=True,
        text=True,
        env=environment,
        timeout=180,
    )
    require(result.returncode != 0, "all-positive fixture unexpectedly reached cycle construction")
    require(not output_path.exists(), "all-positive fixture wrote a partial mesh")
    require(
        not any(snapshot_dir.iterdir()),
        "all-positive fixture wrote a partial topology snapshot",
    )
    return result.returncode, result.stdout, result.stderr


def run_zero_budget_repair_case(
    binary: pathlib.Path,
    fixture_dir: pathlib.Path,
    root: pathlib.Path,
    repetition: int,
) -> tuple[bytes, bytes, bytes, bytes]:
    run_dir = root / f"zero_budget_repair-{repetition}"
    snapshot_dir = run_dir / "snapshots"
    run_dir.mkdir()
    snapshot_dir.mkdir()
    output_path = run_dir / "mesh.off"
    command = [
        str(binary),
        "-terse",
        "-pair_decider",
        "-off",
        "-o",
        str(output_path),
        "0",
        str(fixture_dir / "saddle_float.nrrd"),
    ]
    environment = os.environ.copy()
    environment["VDC_CYCLE_SNAPSHOT_DIR"] = str(snapshot_dir)
    environment["VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET"] = "1"
    result = subprocess.run(
        command,
        cwd=run_dir,
        capture_output=True,
        text=True,
        env=environment,
        timeout=180,
    )
    require(
        result.returncode == 0,
        "zero-budget repair must preserve the legacy CLI success policy",
    )
    require(output_path.is_file(), "zero-budget repair did not preserve legacy mesh output")
    require(
        {path.name for path in snapshot_dir.iterdir()}
        == {"initial.json", "final.json", "repair.json"},
        "zero-budget repair did not write the expected test snapshots",
    )
    parse_snapshot(snapshot_dir / "initial.json", "initial")
    parse_snapshot(snapshot_dir / "final.json", "final")
    repair_path = snapshot_dir / "repair.json"
    repair_raw = repair_path.read_bytes()
    repair = json.loads(repair_raw)
    require(
        set(repair)
        == {
            "converged",
            "flips",
            "problematic_edges",
            "iterations",
            "rounds",
            "unresolved_vertices",
        },
        "zero-budget repair snapshot has unexpected fields",
    )
    require(repair["converged"] is False, "zero-budget repair was reported converged")
    require(
        require_integer(repair["flips"], "flips") == 0,
        "zero-budget repair unexpectedly flipped an edge",
    )
    require(
        require_integer(repair["iterations"], "iterations") == 0,
        "zero-budget repair ran an inner iteration",
    )
    require(
        require_integer(repair["rounds"], "rounds") == 0,
        "zero-budget repair ran an outer round",
    )
    require(
        require_integer(repair["problematic_edges"], "problematic_edges") > 0,
        "zero-budget repair did not report its remaining conflict",
    )
    unresolved = repair["unresolved_vertices"]
    require(isinstance(unresolved, list) and unresolved, "zero-budget repair has no owners")
    require(
        all(type(vertex) is int and vertex >= 0 for vertex in unresolved),
        "zero-budget unresolved owners must be nonnegative integers",
    )
    require(unresolved == sorted(set(unresolved)), "zero-budget owners are not stable and unique")
    return (
        repair_raw,
        (snapshot_dir / "initial.json").read_bytes(),
        (snapshot_dir / "final.json").read_bytes(),
        output_path.read_bytes(),
    )


def load_golden(path: pathlib.Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    require(payload.get("schema_version") == 1, f"unsupported golden schema in {path}")
    require(
        payload.get("fixtures") == ["saddle_float.nrrd", "sphere_float_gzip.nrrd"],
        f"unexpected golden fixtures in {path}",
    )
    cases = payload.get("cases")
    require(isinstance(cases, dict), f"{path}: cases must be an object")
    require(
        set(cases)
        == {
            "initial",
            "default_final",
            "pair_decider_final",
            "single_isov_initial",
            "single_isov_final",
            "refined_initial",
            "refined_final",
        },
        f"{path}: unexpected golden cases",
    )
    return cases


def check_golden(actual: dict[str, Any], expected: dict[str, Any], label: str) -> None:
    require(
        actual == expected,
        f"{label} differs from the frozen legacy snapshot:\n"
        f"expected {expected}\nactual   {actual}",
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", required=True, type=pathlib.Path)
    parser.add_argument("--fixture-dir", required=True, type=pathlib.Path)
    parser.add_argument("--golden", required=True, type=pathlib.Path)
    args = parser.parse_args()

    binary = args.binary.resolve()
    fixture_dir = args.fixture_dir.resolve()
    golden = load_golden(args.golden.resolve())
    require(binary.is_file(), f"missing vdc-del binary: {binary}")

    cases = (
        ("saddle_initial", ["-no_modcyc"], "0", "saddle_float.nrrd"),
        ("saddle_default", [], "0", "saddle_float.nrrd"),
        ("saddle_pair_decider", ["-pair_decider"], "0", "saddle_float.nrrd"),
        ("sphere_single_isov", ["-single_isov"], "2", "sphere_float_gzip.nrrd"),
        (
            "sphere_refined",
            ["-refine_small_angles", "-min_angle", "15", "-max_angle", "150"],
            "2",
            "sphere_float_gzip.nrrd",
        ),
    )

    with tempfile.TemporaryDirectory(prefix="vdc-cycle-topology-") as temporary_directory:
        root = pathlib.Path(temporary_directory)
        results: dict[str, CaseRun] = {}
        for case_name, options, isovalue, fixture_name in cases:
            first = run_case(
                binary, fixture_dir, case_name, options, isovalue, fixture_name, root, 1
            )
            second = run_case(
                binary, fixture_dir, case_name, options, isovalue, fixture_name, root, 2
            )
            for stage in EXPECTED_STAGES:
                require(
                    first.snapshots[stage][0] == second.snapshots[stage][0],
                    f"{case_name} {stage} snapshot is nondeterministic",
                )
            require(first.mesh == second.mesh, f"{case_name} mesh is nondeterministic")
            results[case_name] = first

        all_positive_first = run_no_topology_case(binary, fixture_dir, root, 1)
        all_positive_second = run_no_topology_case(binary, fixture_dir, root, 2)
        require(
            all_positive_first == all_positive_second,
            "all-positive no-topology result is nondeterministic",
        )
        zero_budget_first = run_zero_budget_repair_case(binary, fixture_dir, root, 1)
        zero_budget_second = run_zero_budget_repair_case(binary, fixture_dir, root, 2)
        require(
            zero_budget_first == zero_budget_second,
            "zero-budget repair result is nondeterministic",
        )

        initial = results["saddle_initial"].snapshots
        default = results["saddle_default"].snapshots
        pair_decider = results["saddle_pair_decider"].snapshots
        check_golden(initial["initial"][1], golden["initial"], "saddle initial")
        check_golden(
            initial["final"][1], golden["default_final"], "saddle no-modify final"
        )
        check_golden(default["initial"][1], golden["initial"], "saddle default initial")
        check_golden(default["final"][1], golden["default_final"], "saddle default final")
        check_golden(pair_decider["initial"][1], golden["initial"], "pair-decider initial")
        check_golden(
            pair_decider["final"][1], golden["pair_decider_final"], "saddle pair-decider final"
        )

        check_golden(
            results["sphere_single_isov"].snapshots["initial"][1],
            golden["single_isov_initial"],
            "single-isov initial",
        )
        check_golden(
            results["sphere_single_isov"].snapshots["final"][1],
            golden["single_isov_final"],
            "single-isov final",
        )
        check_golden(
            results["sphere_refined"].snapshots["initial"][1],
            golden["refined_initial"],
            "refined initial",
        )
        check_golden(
            results["sphere_refined"].snapshots["final"][1],
            golden["refined_final"],
            "refined final",
        )

        for case_name, run in results.items():
            snapshots = run.snapshots
            print(
                f"{case_name}: initial={snapshots['initial'][1]} "
                f"final={snapshots['final'][1]}"
            )
        print("all_positive: deterministic early exit with no partial topology or mesh")
        print("zero_budget_repair: deterministic non-convergence with legacy CLI output")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, OSError, subprocess.SubprocessError) as error:
        print(f"cycle topology snapshot check failed: {error}", file=sys.stderr)
        raise SystemExit(1)
