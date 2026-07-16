#!/usr/bin/env python3
"""Focused tests for the machine-enforced characterization driver."""

from __future__ import annotations

import contextlib
import io
import json
import os
import pathlib
import re
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock


ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import run_regression as regression  # noqa: E402


FAKE_VDC = r'''#!/usr/bin/env python3
import os
import pathlib
import sys

output = pathlib.Path(sys.argv[sys.argv.index("-o") + 1])
output.write_text("OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n", encoding="utf-8")
print("within=" + os.environ.get("VDC_LOG_SELFI_WITHIN", ""))
print("unresolved=" + os.environ.get("VDC_LOG_UNRESOLVED_A", ""))
print("dump=" + os.environ.get("VDC_TRACE_SELFI_DUMP_DIR", ""))
'''


FAKE_MESHDIST = r'''#!/usr/bin/env python3
print("0,0,0")
'''


FAKE_MESHDIST_OFFSET = r'''#!/usr/bin/env python3
print("0.02,0.01,0.01")
'''


FAKE_IJKGENSCALAR = r'''#!/usr/bin/env python3
import pathlib
import sys

pathlib.Path(sys.argv[-1]).write_text("fake deterministic field\n", encoding="utf-8")
'''


FAKE_MUTATING_VDC = r'''#!/usr/bin/env python3
import pathlib
import sys

field = pathlib.Path(sys.argv[-1])
field.write_text(field.read_text(encoding="utf-8") + "mutated\n", encoding="utf-8")
output = pathlib.Path(sys.argv[sys.argv.index("-o") + 1])
output.write_text("OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n", encoding="utf-8")
'''


def executable(path: pathlib.Path, contents: str) -> pathlib.Path:
    path.write_text(contents, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


def manifest(case_name: str, stdout: str, matrix_hash: str = "matrix") -> dict[str, object]:
    return {
        "schema_version": 2,
        "binary_sha256": "binary",
        "matrix_sha256": matrix_hash,
        "fixtures": {},
        "nondeterministic_cases": [],
        "cases": [
            {
                "name": case_name,
                "arguments": [],
                "environment": {},
                "returncode": 0,
                "stdout": stdout,
                "stderr": "",
                "outputs": {},
            }
        ],
    }


class RegressionRunnerTests(unittest.TestCase):
    def test_strict_json_emission_rejects_nonfinite_numbers(self) -> None:
        for value in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=value), self.assertRaises(regression.RegressionError):
                regression.strict_json_dumps({"nested": [{"value": value}]})

    def test_timeout_partial_output_is_json_serializable_text(self) -> None:
        timeout = subprocess.TimeoutExpired(
            ["fake"], 1.0, output=b"partial stdout\n", stderr=b"partial stderr\n"
        )
        with mock.patch("subprocess.run", side_effect=timeout):
            record = regression.command_record(["fake"], ROOT, 1.0)
        self.assertEqual(record["stdout"], "partial stdout\n")
        self.assertEqual(record["stderr"], "partial stderr\n")
        regression.strict_json_dumps(record)

    def test_matrix_covers_all_six_preserved_self_intersection_toggles(self) -> None:
        matrix = regression.load_matrix(regression.DEFAULT_MATRIX)
        environment_cases = [case for case in matrix["cases"] if case.get("environment")]
        covered = {name for case in environment_cases for name in case["environment"]}
        self.assertEqual(covered, regression.TRACE_ENVIRONMENT)
        self.assertTrue(any(case["name"] == "supersample_3" for case in matrix["cases"]))
        self.assertTrue(matrix["fixture_tiers"]["local_data"])
        self.assertTrue(all(isinstance(case.get("expected_observable"), bool)
                            for case in environment_cases))
        self.assertEqual(
            {case["observation_target"] for case in environment_cases},
            regression.TRACE_ENVIRONMENT,
        )

        cases = {case["name"]: case for case in environment_cases}
        common_arguments = [
            "-debug",
            "-foldover",
            "-use_sep_dir",
            "-move_cap_strict",
            "-o",
            "mesh.off",
            "5",
            "{fixture}/randomint_seed23_ascii.nrrd",
        ]
        self.assertTrue(all(case["arguments"] == common_arguments for case in environment_cases))
        self.assertEqual(cases["selfi_trace_vertex_env"]["environment"], {
            "VDC_TRACE_SELFI_VERTEX": "111",
            "VDC_TRACE_SELFI_DUMP_DIR": "{run}/selfi",
        })
        self.assertEqual(cases["selfi_trace_vertices_env"]["environment"], {
            "VDC_TRACE_SELFI_VERTICES": "111,163",
            "VDC_TRACE_SELFI_DUMP_DIR": "{run}/selfi",
        })
        details = cases["selfi_intersection_details_env"]
        self.assertEqual(details["environment"]["VDC_TRACE_SELFI_VERTEX"], "111")
        self.assertIn("VDC_TRACE_SELFI_DUMP_DIR", details["environment"])
        self.assertEqual(details["control_environment"], {
            "VDC_TRACE_SELFI_VERTEX": "111",
            "VDC_TRACE_SELFI_DUMP_DIR": "{run}/selfi",
        })
        self.assertFalse(details["expected_observable"])
        self.assertIn("conditionally inert", details["observation_note"])
        within = cases["selfi_log_within_env"]
        self.assertFalse(within["expected_observable"])
        self.assertIn("Legacy inert", within["observation_note"])
        observable = {
            name
            for case in environment_cases
            if case["expected_observable"]
            for name in case["environment"]
        }
        self.assertEqual(
            observable,
            regression.TRACE_ENVIRONMENT
            - {"VDC_LOG_SELFI_WITHIN", "VDC_TRACE_SELFI_INTERSECTION_DETAILS"},
        )

    def test_matrix_mentions_every_registered_option_and_compatibility_alias(self) -> None:
        matrix = regression.load_matrix(regression.DEFAULT_MATRIX)
        arguments = {
            argument for case in matrix["cases"] for argument in case["arguments"]
        }
        command_line_source = (ROOT / "src" / "cli" / "command_line.cpp").read_text(
            encoding="utf-8"
        )
        canonical = set(
            re.findall(r'make_spec\(\s*"(-[^" ]+)"', command_line_source)
        )
        self.assertEqual(canonical - arguments, set())
        self.assertEqual({"-move_cap", "-h", "--help"} - arguments, set())

    def test_machine_register_ids_match_the_documented_table(self) -> None:
        register = json.loads(regression.DEFAULT_INTENDED_CHANGES.read_text(encoding="utf-8"))
        machine_ids = {entry["id"] for entry in register["entries"]}
        documentation = (ROOT / "docs" / "intended_changes.md").read_text(encoding="utf-8")
        documented_ids = set(re.findall(r"^\| (IC-\d+) \|", documentation, re.MULTILINE))
        self.assertEqual(machine_ids, documented_ids)

    def test_fixture_bootstrap_requires_every_generator_output(self) -> None:
        expected = {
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
        }
        with tempfile.TemporaryDirectory() as temporary:
            fixture_dir = pathlib.Path(temporary)
            with mock.patch.dict(os.environ, {"PYTHON": sys.executable}):
                regression.ensure_fixtures(fixture_dir)
            self.assertTrue(all((fixture_dir / name).is_file() for name in expected))

    def test_case_environment_is_isolated_expanded_and_deterministic(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-del", FAKE_VDC)
            fixture_dir = root / "fixtures"
            fixture_dir.mkdir()
            case = {
                "name": "environment",
                "arguments": ["-o", "mesh.off", "0", "{fixture}/input.nrrd"],
                "environment": {
                    "VDC_LOG_SELFI_WITHIN": "1",
                    "VDC_TRACE_SELFI_DUMP_DIR": "{run}/selfi",
                },
            }
            with mock.patch.dict(os.environ, {"VDC_LOG_UNRESOLVED_A": "inherited"}):
                first = regression.run_case(binary, fixture_dir, case, root, 1)
                second = regression.run_case(binary, fixture_dir, case, root, 2)
            self.assertEqual(regression.comparable(first), regression.comparable(second))
            self.assertIn("within=1", first["stdout"])
            self.assertIn("unresolved=\n", first["stdout"])
            self.assertIn("dump=<RUN_DIR>/selfi", first["stdout"])

    def test_characterize_enforces_environment_observability_expectations(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-del", FAKE_VDC)
            fixture_dir = root / "fixtures"
            fixture_dir.mkdir()
            matrix = root / "matrix.json"
            payload = {
                "schema_version": 2,
                "cases": [
                    {
                        "name": "observable",
                        "arguments": ["-o", "mesh.off", "0", "{fixture}/input.nrrd"],
                        "environment": {"VDC_LOG_SELFI_WITHIN": "1"},
                        "observation_target": "VDC_LOG_SELFI_WITHIN",
                        "control_environment": {},
                        "expected_observable": True,
                    },
                    {
                        "name": "inert",
                        "arguments": ["-o", "mesh.off", "0", "{fixture}/input.nrrd"],
                        "environment": {"VDC_TRACE_SELFI_VERTEX": "111"},
                        "observation_target": "VDC_TRACE_SELFI_VERTEX",
                        "control_environment": {},
                        "expected_observable": False,
                    },
                ],
            }
            matrix.write_text(json.dumps(payload), encoding="utf-8")
            manifest_payload = regression.characterize(
                binary, fixture_dir, matrix, root / "capture"
            )
            self.assertEqual(manifest_payload["environment_expectation_failures"], [])
            observations = {
                case["name"]: case["environment_observation"]
                for case in manifest_payload["cases"]
            }
            self.assertTrue(observations["observable"]["observed"])
            self.assertFalse(observations["inert"]["observed"])

            payload["cases"][0]["expected_observable"] = False
            matrix.write_text(json.dumps(payload), encoding="utf-8")
            failed = regression.characterize(binary, fixture_dir, matrix, root / "failed")
            self.assertEqual(
                failed["environment_expectation_failures"],
                [{"case": "observable", "expected_observable": False, "observed": True}],
            )

    def test_compare_allows_only_cases_named_by_machine_register(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            register = root / "changes.json"
            baseline.write_text(json.dumps(manifest("case", "before")), encoding="utf-8")
            candidate.write_text(json.dumps(manifest("case", "after")), encoding="utf-8")
            register.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "baseline_revision": "baseline",
                        "entries": [
                            {
                                "id": "IC-TEST",
                                "introduced_in": 2,
                                "matrix_cases": ["case"],
                                "allowed_paths": ["stdout"],
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            with contextlib.redirect_stdout(io.StringIO()):
                before_package = regression.compare_manifests(
                    baseline, candidate, register, through_package=1
                )
                after_package = regression.compare_manifests(
                    baseline, candidate, register, through_package=2
                )
                disallowed_payload = manifest("case", "after")
                disallowed_payload["cases"][0]["returncode"] = 1
                candidate.write_text(json.dumps(disallowed_payload), encoding="utf-8")
                disallowed_field = regression.compare_manifests(
                    baseline, candidate, register, through_package=2
                )
            self.assertEqual(before_package, 1)
            self.assertEqual(after_package, 0)
            self.assertEqual(disallowed_field, 1)

    def test_exact_output_registration_does_not_allow_nested_mesh_changes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            register = root / "changes.json"
            before = manifest("case", "same")
            before["cases"][0]["outputs"] = {
                "mesh.off": {
                    "sha256": "mesh",
                    "size": 1,
                    "mesh": {"vertices": 3, "triangles": 1},
                }
            }
            after = json.loads(json.dumps(before))
            after["cases"][0]["outputs"]["mesh.off"]["mesh"]["triangles"] = 2
            baseline.write_text(json.dumps(before), encoding="utf-8")
            candidate.write_text(json.dumps(after), encoding="utf-8")
            register.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "entries": [
                            {
                                "id": "IC-TEST",
                                "introduced_in": 1,
                                "matrix_cases": ["case"],
                                "allowed_paths": ["outputs.mesh.off"],
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            report = root / "comparison.json"
            with contextlib.redirect_stdout(io.StringIO()):
                result = regression.compare_manifests(
                    baseline, candidate, register, through_package=1, output=report
                )
            self.assertEqual(result, 1)
            comparison = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(comparison["registered_deviations"], [])
            self.assertEqual(
                comparison["unregistered_deviations"][0]["disallowed_paths"],
                ["outputs.mesh.off.mesh.triangles"],
            )

    def test_compare_rejects_nonfinite_values_anywhere_in_a_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            register = root / "changes.json"
            baseline.write_text(json.dumps(manifest("case", "same")), encoding="utf-8")
            register.write_text(
                json.dumps({"schema_version": 1, "entries": []}), encoding="utf-8"
            )
            for value in (float("nan"), float("inf"), float("-inf")):
                with self.subTest(value=value):
                    changed = manifest("case", "same")
                    changed["unused_nested_report_data"] = {"values": [value]}
                    candidate.write_text(json.dumps(changed), encoding="utf-8")
                    with (
                        contextlib.redirect_stdout(io.StringIO()),
                        contextlib.redirect_stderr(io.StringIO()),
                    ):
                        result = regression.main(
                            [
                                "compare",
                                "--baseline",
                                str(baseline),
                                "--candidate",
                                str(candidate),
                                "--intended-changes",
                                str(register),
                            ]
                        )
                    self.assertEqual(result, 2)

    def test_manifest_loader_rejects_empty_duplicate_and_malformed_cases(self) -> None:
        malformed_output = manifest("case", "same")["cases"][0]
        malformed_output["outputs"] = {
            "mesh.off": {"sha256": "mesh", "size": 1, "mesh": []}
        }
        invalid_cases = {
            "empty": [],
            "duplicate": manifest("case", "same")["cases"] * 2,
            "malformed": [{"stdout": "missing name"}],
            "malformed-output": [malformed_output],
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            for name, cases in invalid_cases.items():
                with self.subTest(name=name):
                    path = root / f"{name}.json"
                    payload = manifest("placeholder", "same")
                    payload["cases"] = cases
                    path.write_text(json.dumps(payload), encoding="utf-8")
                    with self.assertRaises(regression.RegressionError):
                        regression.load_manifest(path)

    def test_intended_change_rejects_invalid_mesh_distance_policy(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            path = root / "changes.json"
            policies = (
                True,
                {"max_relative": True},
                {"max": 1e-9},
                {"max_relative": float("inf")},
            )
            for policy in policies:
                with self.subTest(policy=policy):
                    path.write_text(
                        json.dumps(
                            {
                                "schema_version": 1,
                                "entries": [
                                    {
                                        "id": "IC-TEST",
                                        "introduced_in": 1,
                                        "matrix_cases": ["case"],
                                        "allowed_paths": ["stdout"],
                                        "mesh_distance": policy,
                                    }
                                ],
                            }
                        ),
                        encoding="utf-8",
                    )
                    with self.assertRaises(regression.RegressionError):
                        regression.load_intended_changes(path, {"case"}, 1)

    def test_compare_records_calibrated_mesh_distance(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline_dir = root / "baseline"
            candidate_dir = root / "candidate"
            for directory in (baseline_dir, candidate_dir):
                run = directory / "mesh-case-1"
                run.mkdir(parents=True)
                mesh = run / "mesh.off"
                mesh.write_text(
                    "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n",
                    encoding="utf-8",
                )
                payload = manifest("mesh-case", "same")
                payload["cases"][0]["outputs"] = {
                    "mesh.off": {
                        "sha256": regression.sha256(mesh),
                        "size": mesh.stat().st_size,
                        "mesh": regression.mesh_invariants(mesh),
                    }
                }
                (directory / "manifest.json").write_text(
                    json.dumps(payload), encoding="utf-8"
                )
            register = root / "changes.json"
            register.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "entries": [],
                    }
                ),
                encoding="utf-8",
            )
            meshdist = executable(root / "vdc-meshdist", FAKE_MESHDIST)
            report = root / "comparison.json"
            with contextlib.redirect_stdout(io.StringIO()):
                result = regression.compare_manifests(
                    baseline_dir / "manifest.json",
                    candidate_dir / "manifest.json",
                    register,
                    through_package=12,
                    meshdist=meshdist,
                    output=report,
                )
            self.assertEqual(result, 0)
            comparison = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(len(comparison["mesh_distance"]["records"]), 1)
            self.assertEqual(
                comparison["mesh_distance"]["records"][0]["sampled_hausdorff"], 0.0
            )

    def test_compare_uses_bbox_relative_distance_and_rehashes_retained_meshes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline_dir = root / "baseline"
            candidate_dir = root / "candidate"
            for directory in (baseline_dir, candidate_dir):
                run = directory / "case-1"
                run.mkdir(parents=True)
                mesh = run / "mesh.off"
                mesh.write_text(
                    "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n",
                    encoding="utf-8",
                )
                payload = manifest("case", "same")
                payload["cases"][0]["outputs"] = {
                    "mesh.off": {
                        "sha256": regression.sha256(mesh),
                        "size": mesh.stat().st_size,
                        "mesh": regression.mesh_invariants(mesh),
                    }
                }
                (directory / "manifest.json").write_text(
                    json.dumps(payload), encoding="utf-8"
                )
            register = root / "changes.json"
            register.write_text(
                json.dumps({"schema_version": 1, "entries": []}), encoding="utf-8"
            )
            meshdist = executable(root / "vdc-meshdist", FAKE_MESHDIST_OFFSET)
            report = root / "comparison.json"
            with contextlib.redirect_stdout(io.StringIO()):
                result = regression.compare_manifests(
                    baseline_dir / "manifest.json",
                    candidate_dir / "manifest.json",
                    register,
                    through_package=12,
                    meshdist=meshdist,
                    max_mesh_distance=0.01,
                    output=report,
                    require_mesh_distance=True,
                )
            self.assertEqual(result, 1)
            distance = json.loads(report.read_text(encoding="utf-8"))["mesh_distance"][
                "records"
            ][0]
            self.assertAlmostEqual(distance["bbox_diagonal"], 2 ** 0.5)
            self.assertAlmostEqual(distance["maximum_allowed"], 0.01 * 2 ** 0.5)
            self.assertEqual(distance["status"], "failed")

            (baseline_dir / "case-1" / "mesh.off").write_text(
                "OFF\n0 0 0\n", encoding="utf-8"
            )
            with contextlib.redirect_stdout(io.StringIO()):
                stale_result = regression.compare_manifests(
                    baseline_dir / "manifest.json",
                    candidate_dir / "manifest.json",
                    register,
                    through_package=12,
                    meshdist=meshdist,
                    output=report,
                    require_mesh_distance=True,
                )
            self.assertEqual(stale_result, 1)
            stale = json.loads(report.read_text(encoding="utf-8"))["mesh_distance"][
                "records"
            ][0]
            self.assertIn("do not match", stale["error"])

    def test_require_mesh_distance_requires_a_meshdist_tool(self) -> None:
        with self.assertRaises(regression.RegressionError):
            regression.compare_manifests(
                pathlib.Path("baseline.json"),
                pathlib.Path("candidate.json"),
                pathlib.Path("changes.json"),
                through_package=12,
                require_mesh_distance=True,
            )

    def test_random_spot_check_uses_one_fresh_field_for_both_binaries(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = executable(root / "baseline-vdc", FAKE_VDC)
            candidate = executable(root / "candidate-vdc", FAKE_VDC)
            ijkgenscalar = executable(root / "ijkgenscalar", FAKE_IJKGENSCALAR)
            meshdist = executable(root / "vdc-meshdist", FAKE_MESHDIST)
            output = root / "spot"
            with contextlib.redirect_stdout(io.StringIO()):
                result = regression.main(
                    [
                        "spot-check",
                        "--baseline-binary",
                        str(baseline),
                        "--candidate-binary",
                        str(candidate),
                        "--ijkgenscalar",
                        str(ijkgenscalar),
                        "--meshdist",
                        str(meshdist),
                        "--output-dir",
                        str(output),
                        "--fields",
                        "1",
                        "--isovalues",
                        "1",
                        "--configuration",
                        "default",
                    ]
                )
            self.assertEqual(result, 0)
            report = json.loads((output / "report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["summary"], {
                "cases": 1,
                "passed": 1,
                "failed": 0,
                "generation_failures": 0,
            })
            case = report["cases"][0]
            self.assertTrue(case["runs"]["baseline"]["deterministic"])
            self.assertTrue(case["runs"]["candidate"]["deterministic"])
            self.assertEqual(case["mesh_distance"]["sampled_hausdorff"], 0.0)

    def test_random_spot_check_fails_if_an_extractor_mutates_the_field(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = executable(root / "baseline-vdc", FAKE_MUTATING_VDC)
            candidate = executable(root / "candidate-vdc", FAKE_VDC)
            ijkgenscalar = executable(root / "ijkgenscalar", FAKE_IJKGENSCALAR)
            meshdist = executable(root / "vdc-meshdist", FAKE_MESHDIST)
            output = root / "spot"
            with contextlib.redirect_stdout(io.StringIO()):
                result = regression.main(
                    [
                        "spot-check",
                        "--baseline-binary",
                        str(baseline),
                        "--candidate-binary",
                        str(candidate),
                        "--ijkgenscalar",
                        str(ijkgenscalar),
                        "--meshdist",
                        str(meshdist),
                        "--output-dir",
                        str(output),
                        "--fields",
                        "1",
                        "--isovalues",
                        "1",
                        "--configuration",
                        "default",
                    ]
                )
            self.assertEqual(result, 1)
            report = json.loads((output / "report.json").read_text(encoding="utf-8"))
            case = report["cases"][0]
            self.assertEqual(case["status"], "failed")
            self.assertTrue(any("mutated the generated field" in item
                                for item in case["failures"]))
            execution = case["runs"]["baseline"]["executions"][0]
            self.assertEqual(execution["field_sha256_before"], case["field_sha256"])
            self.assertNotEqual(execution["field_sha256_after"], case["field_sha256"])


if __name__ == "__main__":
    unittest.main()
