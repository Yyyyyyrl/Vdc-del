#!/usr/bin/env python3
"""Focused tests for the standard-library benchmark runner."""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import pathlib
import stat
import sys
import tempfile
import unittest


ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import run_benchmarks as benchmark  # noqa: E402


FAKE_VDC = r'''#!/usr/bin/env python3
import pathlib
import sys

if "--help" in sys.argv:
    print("fake-vdc 1.0")
    raise SystemExit(0)

arguments = sys.argv[1:]
isovalue = arguments[-2]
if isovalue == "13":
    print("intentional failure", file=sys.stderr)
    raise SystemExit(3)
output = pathlib.Path(arguments[arguments.index("-o") + 1])
output.write_text("OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n", encoding="utf-8")
print("[TIMING] Total (0.125 s)")
print("[TIMING]  ├─ LoadGrid (0.025 s)")
print("Total Processing Time: 0.130 seconds")
'''


FAKE_IJK = r'''#!/usr/bin/env python3
import sys

arguments = sys.argv[1:]
if "-version" in arguments:
    print("Version: fake-ijk 1.0")
elif "-oriented_manifold" in arguments:
    print("No non-manifold edges.")
    print("No non-manifold vertices.")
    print("All polytope orientations match.")
elif "-selfI" in arguments:
    print("Surface has no self intersections.")
elif "-report_deep" in arguments:
    print("Number of mesh vertices: 3")
    print("Number of mesh triangles: 1")
    print("Min polygon angle: 45")
    print("Max polygon angle: 90")
elif "-angle_le" in arguments:
    threshold = arguments[arguments.index("-angle_le") + 1]
    print(f"Number of polygons with angles <= {threshold}: 0")
else:
    raise SystemExit(2)
'''


FAKE_MESHDIST = r'''#!/usr/bin/env python3
import sys

if "-terse" not in sys.argv:
    raise SystemExit(2)
print("0.025,0.01,0.02")
'''


def executable(path: pathlib.Path, contents: str) -> pathlib.Path:
    path.write_text(contents, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


class BenchmarkRunnerTests(unittest.TestCase):
    def test_strict_json_emission_rejects_nonfinite_numbers(self) -> None:
        for value in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=value), self.assertRaises(benchmark.BenchmarkError):
                benchmark.strict_json_dumps({"nested": [{"value": value}]})

    def test_decimal_values_do_not_accumulate_binary_rounding(self) -> None:
        self.assertEqual(
            benchmark.decimal_values("0.1", "0.5", "0.1"),
            ["0.1", "0.2", "0.3", "0.4", "0.5"],
        )
        self.assertEqual(benchmark.decimal_values("1", "9", "1", maximum=3), ["1", "2", "3"])
        for value in ("nan", "inf", "-inf"):
            with self.assertRaises(argparse.ArgumentTypeError):
                benchmark.nonnegative_float(value)

    def test_detached_nhdr_fingerprint_includes_raw_payload(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            header = root / "sample.nhdr"
            payload = root / "sample.raw"
            header.write_text("NRRD0001\ndata file: ./sample.raw\n", encoding="utf-8")
            payload.write_bytes(b"first")
            before = benchmark.input_fingerprint(header)
            payload.write_bytes(b"second")
            after = benchmark.input_fingerprint(header)
            self.assertNotEqual(before["combined_sha256"], after["combined_sha256"])
            self.assertEqual(len(after["files"]), 2)

    def test_exhaustive_quick_range_deduplicates_equal_endpoints(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            data = pathlib.Path(temporary)
            (data / "sample.nrrd").write_text("fake", encoding="utf-8")
            args = benchmark.build_parser().parse_args(
                [
                    "exhaustive",
                    "--data-dir",
                    str(data),
                    "--range",
                    "sample:2:2",
                    "--quick",
                ]
            )
            cases = benchmark.exhaustive_cases(
                args, {"configurations": [{"name": "plain", "arguments": []}]}
            )
            self.assertEqual(len(cases), 1)
            self.assertEqual(cases[0].isovalue, "2")

    def test_timing_parser_prefers_structured_total(self) -> None:
        output = (
            "[TIMING] Total (0.125 s)\n"
            "[TIMING]  ├─ LoadGrid (0.025 s)\n"
            "[TIMING] Collect Delaunay points (0.015 s)\n"
            "Total Processing Time: 0.130 seconds\n"
        )
        self.assertEqual(benchmark.parse_total_timing(output), 0.125)
        self.assertEqual(
            benchmark.parse_phase_timings(output),
            [
                {"name": "Total", "seconds": 0.125},
                {"name": "LoadGrid", "seconds": 0.025},
                {"name": "Collect Delaunay points", "seconds": 0.015},
            ],
        )
        executions = [
            {
                "phase_timings": [
                    {"name": "Total", "seconds": 0.1},
                    {"name": "Pass", "seconds": 0.02},
                ]
            },
            {
                "phase_timings": [
                    {"name": "Total", "seconds": 0.2},
                    {"name": "Pass", "seconds": 0.04},
                ]
            },
        ]
        medians = benchmark.phase_medians(executions)
        self.assertEqual([item["name"] for item in medians], ["Total", "Pass"])
        self.assertAlmostEqual(medians[0]["median_s"], 0.15)
        self.assertAlmostEqual(medians[1]["median_s"], 0.03)

    def test_datasets_end_to_end_emits_json_csv_and_argument_arrays(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-del", FAKE_VDC)
            ijk = executable(root / "ijkmeshinfo", FAKE_IJK)
            data = root / "data"
            data.mkdir()
            (data / "sample.nrrd").write_text("fake", encoding="utf-8")
            matrix = root / "matrix.json"
            matrix.write_text(
                json.dumps({"configurations": [{"name": "plain", "arguments": []}]}),
                encoding="utf-8",
            )
            output = root / "artifacts" / "run"

            result = benchmark.main(
                [
                    "datasets",
                    "--binary",
                    str(binary),
                    "--data-dir",
                    str(data),
                    "--ijkmeshinfo",
                    str(ijk),
                    "--matrix",
                    str(matrix),
                    "--case",
                    "sample:0.5",
                    "--output-dir",
                    str(output),
                    "--jobs",
                    "1",
                    "--repetitions",
                    "2",
                    "--quality-policy",
                    "require-clean",
                ]
            )

            self.assertEqual(result, 0)
            report = json.loads((output / "report.json").read_text(encoding="utf-8"))
            self.assertTrue((output / "results.csv").is_file())
            self.assertEqual(
                report["summary"],
                {"cases": 1, "passed": 1, "failed": 0, "top_level_failures": 0},
            )
            record = report["records"][0]
            self.assertEqual(record["timing"]["reported_total_median_s"], 0.125)
            self.assertTrue(record["mesh"]["deterministic"])
            self.assertTrue(record["input_fingerprint"]["combined_sha256"])
            self.assertEqual(record["quality"]["metrics"]["vertices"], 3)
            self.assertEqual(record["quality"]["metrics"]["self_intersections"], 0)
            for execution in record["executions"]:
                self.assertIsInstance(execution["command"], list)
                self.assertEqual(execution["command"][0], str(binary.resolve()))

    def test_self_intersection_status_one_is_a_parsed_quality_result(self) -> None:
        self_intersecting_ijk = FAKE_IJK.replace(
            'print("Surface has no self intersections.")',
            'print("Number of pairs of intersecting triangles: 2")\n    raise SystemExit(1)',
        )
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-del", FAKE_VDC)
            ijk = executable(root / "ijkmeshinfo", self_intersecting_ijk)
            data = root / "data"
            data.mkdir()
            (data / "sample.nrrd").write_text("fake", encoding="utf-8")

            for policy, expected_status in (("record", "passed"), ("require-clean", "failed")):
                output = root / policy
                result = benchmark.main(
                    [
                        "datasets",
                        "--binary",
                        str(binary),
                        "--data-dir",
                        str(data),
                        "--ijkmeshinfo",
                        str(ijk),
                        "--case",
                        "sample:0.5",
                        "--configuration",
                        "default",
                        "--output-dir",
                        str(output),
                        "--jobs",
                        "1",
                        "--repetitions",
                        "1",
                        "--quality-policy",
                        policy,
                    ]
                )
                report = json.loads((output / "report.json").read_text(encoding="utf-8"))
                record = report["records"][0]
                self.assertEqual(result, 0 if policy == "record" else 1)
                self.assertEqual(record["status"], expected_status)
                self.assertEqual(record["quality"]["metrics"]["self_intersections"], 2)
                self.assertEqual(
                    record["quality"]["commands"]["self_intersection"]["returncode"], 1
                )
                self.assertNotIn("ijk_command", {failure["type"] for failure in record["failures"]})
                if policy == "require-clean":
                    self.assertEqual(record["failures"][0]["type"], "mesh_quality")
                    self.assertIn("self-intersections=2", record["failures"][0]["message"])

    def test_execution_failure_returns_nonzero_and_is_recorded(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-del", FAKE_VDC)
            data = root / "data"
            data.mkdir()
            (data / "sample.nrrd").write_text("fake", encoding="utf-8")
            output = root / "artifacts" / "failure"

            result = benchmark.main(
                [
                    "datasets",
                    "--binary",
                    str(binary),
                    "--data-dir",
                    str(data),
                    "--case",
                    "sample:13",
                    "--configuration",
                    "default",
                    "--skip-ijk",
                    "--output-dir",
                    str(output),
                    "--jobs",
                    "1",
                    "--repetitions",
                    "1",
                ]
            )

            self.assertEqual(result, 1)
            report = json.loads((output / "report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["summary"]["failed"], 1)
            self.assertEqual(report["records"][0]["failures"][0]["type"], "vdc_command")

    def test_compare_enforces_runtime_and_mesh_thresholds(self) -> None:
        def report(
            seconds: float,
            mesh_hash: str,
            *,
            arguments: list[str] | None = None,
            input_hash: str = "input-hash",
        ) -> dict[str, object]:
            return {
                "report_type": "vdc_benchmark",
                "records": [
                    {
                        "case_id": "case",
                        "mode": "datasets",
                        "dataset": "sample",
                        "isovalue": "1",
                        "configuration": {"name": "default", "arguments": arguments or []},
                        "field_seed": None,
                        "input_fingerprint": {"combined_sha256": input_hash},
                        "status": "passed",
                        "timing": {
                            "reported_total_median_s": seconds,
                            "wall_time_median_s": seconds,
                        },
                        "mesh": {"sha256": mesh_hash},
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            baseline.write_text(json.dumps(report(1.0, "same")), encoding="utf-8")
            candidate.write_text(json.dumps(report(1.11, "different")), encoding="utf-8")
            output = root / "artifacts" / "compare"

            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline),
                    "--candidate",
                    str(candidate),
                    "--output-dir",
                    str(output),
                    "--max-regression-percent",
                    "10",
                ]
            )

            self.assertEqual(result, 1)
            comparison = json.loads((output / "report.json").read_text(encoding="utf-8"))
            reasons = comparison["comparisons"][0]["reasons"]
            self.assertIn("runtime regression", reasons)
            self.assertIn("mesh SHA-256 changed", reasons)
            self.assertTrue((output / "results.csv").is_file())

    def test_compare_rejects_changed_workload(self) -> None:
        def report(arguments: list[str], seconds: float) -> dict[str, object]:
            return {
                "report_type": "vdc_benchmark",
                "records": [
                    {
                        "case_id": "same-id",
                        "mode": "datasets",
                        "dataset": "sample",
                        "isovalue": "1",
                        "configuration": {"name": "same-name", "arguments": arguments},
                        "field_seed": None,
                        "input_fingerprint": {"combined_sha256": "same-input"},
                        "status": "passed",
                        "timing": {
                            "reported_total_median_s": seconds,
                            "wall_time_median_s": seconds,
                        },
                        "mesh": {"sha256": "same-mesh"},
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            baseline.write_text(json.dumps(report(["-use_sep_dir"], 1.0)), encoding="utf-8")
            candidate.write_text(json.dumps(report(["-foldover"], 1.0)), encoding="utf-8")
            output = root / "compare"
            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline),
                    "--candidate",
                    str(candidate),
                    "--output-dir",
                    str(output),
                ]
            )
            self.assertEqual(result, 1)
            reasons = json.loads((output / "report.json").read_text(encoding="utf-8"))[
                "comparisons"
            ][0]["reasons"]
            self.assertIn("workload descriptor changed", reasons)

    def test_compare_rejects_nonfinite_values_anywhere_in_a_report(self) -> None:
        record = {
            "case_id": "case",
            "mode": "datasets",
            "dataset": "sample",
            "isovalue": "1",
            "configuration": {"name": "default", "arguments": []},
            "field_seed": None,
            "input_fingerprint": {"combined_sha256": "input"},
            "status": "passed",
            "timing": {"reported_total_median_s": 1.0, "wall_time_median_s": 1.0},
            "mesh": {"sha256": "mesh"},
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            baseline.write_text(
                json.dumps({"report_type": "vdc_benchmark", "records": [record]}),
                encoding="utf-8",
            )
            for index, value in enumerate((float("nan"), float("inf"), float("-inf"))):
                with self.subTest(value=value):
                    changed = json.loads(json.dumps(record))
                    changed["executions"] = [{"unused_nested_numeric": value}]
                    candidate.write_text(
                        json.dumps({"report_type": "vdc_benchmark", "records": [changed]}),
                        encoding="utf-8",
                    )
                    output = root / f"compare-{index}"
                    with contextlib.redirect_stderr(io.StringIO()):
                        result = benchmark.main(
                            [
                                "compare",
                                "--baseline",
                                str(baseline),
                                "--candidate",
                                str(candidate),
                                "--output-dir",
                                str(output),
                            ]
                        )
                    self.assertEqual(result, 2)
                    self.assertFalse((output / "report.json").exists())

    def test_compare_rejects_failed_empty_and_duplicate_source_reports(self) -> None:
        record = {
            "case_id": "case",
            "mode": "datasets",
            "dataset": "sample",
            "isovalue": "1",
            "configuration": {"name": "default", "arguments": []},
            "field_seed": None,
            "input_fingerprint": {"combined_sha256": "input"},
            "status": "passed",
            "timing": {"reported_total_median_s": 1.0, "wall_time_median_s": 1.0},
            "mesh": {"sha256": "mesh"},
        }
        invalid_reports = {
            "non-object": [],
            "top-level-failure": {
                "report_type": "vdc_benchmark",
                "top_level_failures": [{"type": "generation"}],
                "records": [record],
            },
            "empty": {"report_type": "vdc_benchmark", "records": []},
            "duplicate": {"report_type": "vdc_benchmark", "records": [record, record]},
            "malformed-record": {
                "report_type": "vdc_benchmark",
                "records": [{**record, "timing": "not-an-object"}],
            },
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            valid = root / "valid.json"
            valid.write_text(
                json.dumps({"report_type": "vdc_benchmark", "records": [record]}),
                encoding="utf-8",
            )
            for name, invalid_report in invalid_reports.items():
                with self.subTest(name=name):
                    invalid = root / f"{name}.json"
                    invalid.write_text(json.dumps(invalid_report), encoding="utf-8")
                    with contextlib.redirect_stderr(io.StringIO()):
                        result = benchmark.main(
                            [
                                "compare",
                                "--baseline",
                                str(valid),
                                "--candidate",
                                str(invalid),
                                "--output-dir",
                                str(root / f"output-{name}"),
                            ]
                        )
                    self.assertEqual(result, 2)

    def test_compare_never_overwrites_an_input_report_directory(self) -> None:
        record = {
            "case_id": "case",
            "mode": "datasets",
            "dataset": "sample",
            "isovalue": "1",
            "configuration": {"name": "default", "arguments": []},
            "field_seed": None,
            "input_fingerprint": {"combined_sha256": "input"},
            "status": "passed",
            "timing": {"reported_total_median_s": 1.0, "wall_time_median_s": 1.0},
            "mesh": {"sha256": "mesh"},
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline_dir = root / "baseline"
            candidate_dir = root / "candidate"
            baseline_dir.mkdir()
            candidate_dir.mkdir()
            contents = json.dumps({"report_type": "vdc_benchmark", "records": [record]})
            (baseline_dir / "report.json").write_text(contents, encoding="utf-8")
            (candidate_dir / "report.json").write_text(contents, encoding="utf-8")

            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline_dir),
                    "--candidate",
                    str(candidate_dir),
                    "--output-dir",
                    str(baseline_dir),
                ]
            )
            self.assertEqual(result, 2)
            self.assertEqual((baseline_dir / "report.json").read_text(encoding="utf-8"), contents)

    def test_compare_enforces_each_captured_phase(self) -> None:
        def report(phase_seconds: float) -> dict[str, object]:
            return {
                "report_type": "vdc_benchmark",
                "records": [
                    {
                        "case_id": "case",
                        "mode": "datasets",
                        "dataset": "sample",
                        "isovalue": "1",
                        "configuration": {"name": "default", "arguments": []},
                        "field_seed": None,
                        "input_fingerprint": {"combined_sha256": "input"},
                        "status": "passed",
                        "timing": {
                            "reported_total_median_s": 2.0,
                            "wall_time_median_s": 2.0,
                            "phase_medians_s": [
                                {
                                    "name": "Cycle resolution",
                                    "occurrence": 1,
                                    "median_s": phase_seconds,
                                }
                            ],
                        },
                        "mesh": {"sha256": "mesh"},
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            baseline.write_text(json.dumps(report(1.0)), encoding="utf-8")
            candidate.write_text(json.dumps(report(1.11)), encoding="utf-8")
            output = root / "compare"

            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline),
                    "--candidate",
                    str(candidate),
                    "--output-dir",
                    str(output),
                    "--max-regression-percent",
                    "10",
                ]
            )

            self.assertEqual(result, 1)
            row = json.loads((output / "report.json").read_text(encoding="utf-8"))[
                "comparisons"
            ][0]
            self.assertEqual(row["phase_failure_count"], 1)
            self.assertIn("Cycle resolution#1", row["reasons"])
            with (output / "results.csv").open(newline="", encoding="utf-8") as stream:
                csv_row = next(csv.DictReader(stream))
            self.assertEqual(json.loads(csv_row["phase_comparisons"])[0]["status"], "failed")

    def test_compare_fails_when_a_positive_baseline_phase_is_absent(self) -> None:
        def report(include_phase: bool) -> dict[str, object]:
            timing: dict[str, object] = {
                "reported_total_median_s": 2.0,
                "wall_time_median_s": 2.0,
            }
            if include_phase:
                timing["phase_medians_s"] = [
                    {"name": "Cycle resolution", "occurrence": 1, "median_s": 1.0}
                ]
            return {
                "report_type": "vdc_benchmark",
                "records": [
                    {
                        "case_id": "case",
                        "mode": "datasets",
                        "dataset": "sample",
                        "isovalue": "1",
                        "configuration": {"name": "default", "arguments": []},
                        "field_seed": None,
                        "input_fingerprint": {"combined_sha256": "input"},
                        "status": "passed",
                        "timing": timing,
                        "mesh": {"sha256": "mesh"},
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            output = root / "compare"
            baseline.write_text(json.dumps(report(True)), encoding="utf-8")
            candidate.write_text(json.dumps(report(False)), encoding="utf-8")

            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline),
                    "--candidate",
                    str(candidate),
                    "--output-dir",
                    str(output),
                ]
            )

            self.assertEqual(result, 1)
            row = json.loads((output / "report.json").read_text(encoding="utf-8"))[
                "comparisons"
            ][0]
            self.assertEqual(row["phase_failure_count"], 1)
            self.assertIn("positive baseline phase is absent", row["reasons"])

    def test_compare_enforces_measurement_context_and_ijk_metrics(self) -> None:
        def report(repetitions: int, triangles: int) -> dict[str, object]:
            return {
                "report_type": "vdc_benchmark",
                "mode": "datasets",
                "settings": {
                    "jobs": 1,
                    "timing_mode": "serial-latency",
                    "repetitions": repetitions,
                },
                "provenance": {
                    "host": {
                        "platform": "test-os",
                        "machine": "test-machine",
                        "processor": "test-cpu",
                        "logical_cpus": 4,
                    }
                },
                "records": [
                    {
                        "case_id": "case",
                        "mode": "datasets",
                        "dataset": "sample",
                        "isovalue": "1",
                        "configuration": {"name": "default", "arguments": []},
                        "field_seed": None,
                        "input_fingerprint": {"combined_sha256": "input"},
                        "status": "passed",
                        "timing": {
                            "reported_total_median_s": 1.0,
                            "wall_time_median_s": 1.0,
                        },
                        "quality": {"metrics": {"vertices": 3, "triangles": triangles}},
                        "mesh": {"sha256": "mesh"},
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            baseline = root / "baseline.json"
            candidate = root / "candidate.json"
            output = root / "compare"
            baseline.write_text(json.dumps(report(3, 1)), encoding="utf-8")
            candidate.write_text(json.dumps(report(2, 2)), encoding="utf-8")
            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline),
                    "--candidate",
                    str(candidate),
                    "--output-dir",
                    str(output),
                ]
            )
            self.assertEqual(result, 1)
            comparison = json.loads((output / "report.json").read_text(encoding="utf-8"))
            self.assertIn("repetitions", comparison["source_report_failures"][0])
            self.assertIn("IJK quality metrics changed", comparison["comparisons"][0]["reasons"])

    def test_require_mesh_distance_requires_a_meshdist_tool(self) -> None:
        record = {
            "case_id": "case",
            "mode": "datasets",
            "dataset": "sample",
            "isovalue": "1",
            "configuration": {"name": "default", "arguments": []},
            "field_seed": None,
            "input_fingerprint": {"combined_sha256": "input"},
            "status": "passed",
            "timing": {"reported_total_median_s": 1.0, "wall_time_median_s": 1.0},
            "mesh": {"sha256": "mesh"},
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            report = root / "report.json"
            output = root / "compare"
            report.write_text(
                json.dumps({"report_type": "vdc_benchmark", "records": [record]}),
                encoding="utf-8",
            )
            with contextlib.redirect_stderr(io.StringIO()):
                result = benchmark.main(
                    [
                        "compare",
                        "--baseline",
                        str(report),
                        "--candidate",
                        str(report),
                        "--output-dir",
                        str(output),
                        "--require-mesh-distance",
                    ]
                )
            self.assertEqual(result, 2)
            self.assertFalse((output / "report.json").exists())

    def test_compare_records_and_enforces_mesh_distance_when_meshes_are_retained(self) -> None:
        def report(mesh_sha256: str) -> dict[str, object]:
            return {
                "report_type": "vdc_benchmark",
                "records": [
                    {
                        "case_id": "case",
                        "mode": "random",
                        "dataset": "random_0",
                        "isovalue": "20.5",
                        "configuration": {"name": "default", "arguments": []},
                        "field_seed": 23,
                        "input_fingerprint": {"combined_sha256": "input"},
                        "status": "passed",
                        "timing": {
                            "reported_total_median_s": 1.0,
                            "wall_time_median_s": 1.0,
                        },
                        "mesh": {
                            "sha256": mesh_sha256,
                            "retained_files": ["meshes/case-run1.off"],
                        },
                    }
                ],
            }

        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            binary = executable(root / "vdc-meshdist", FAKE_MESHDIST)
            baseline_dir = root / "baseline"
            candidate_dir = root / "candidate"
            for directory in (baseline_dir, candidate_dir):
                (directory / "meshes").mkdir(parents=True)
                mesh = directory / "meshes" / "case-run1.off"
                mesh.write_text(
                    "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n",
                    encoding="utf-8",
                )
                (directory / "report.json").write_text(
                    json.dumps(report(benchmark.sha256(mesh))), encoding="utf-8"
                )
            output = root / "compare"

            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(baseline_dir),
                    "--candidate",
                    str(candidate_dir),
                    "--output-dir",
                    str(output),
                    "--meshdist",
                    str(binary),
                    "--max-mesh-distance",
                    "0.01",
                ]
            )

            self.assertEqual(result, 1)
            row = json.loads((output / "report.json").read_text(encoding="utf-8"))[
                "comparisons"
            ][0]
            self.assertEqual(row["mesh_distance_status"], "failed")
            self.assertEqual(row["sampled_hausdorff"], 0.025)
            self.assertIn("sampled Hausdorff", row["reasons"])
            self.assertAlmostEqual(row["mesh_distance"]["bbox_diagonal"], 2 ** 0.5)

    def test_compare_rehashes_retained_meshes_before_distance_measurement(self) -> None:
        record = {
            "case_id": "case",
            "mode": "datasets",
            "dataset": "sample",
            "isovalue": "1",
            "configuration": {"name": "default", "arguments": []},
            "field_seed": None,
            "input_fingerprint": {"combined_sha256": "input"},
            "status": "passed",
            "timing": {"reported_total_median_s": 1.0, "wall_time_median_s": 1.0},
            "mesh": {"sha256": "stale", "retained_files": ["meshes/case.off"]},
        }
        with tempfile.TemporaryDirectory() as temporary:
            root = pathlib.Path(temporary)
            meshdist = executable(root / "vdc-meshdist", FAKE_MESHDIST)
            for name in ("baseline", "candidate"):
                directory = root / name
                (directory / "meshes").mkdir(parents=True)
                (directory / "meshes" / "case.off").write_text(
                    "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n",
                    encoding="utf-8",
                )
                (directory / "report.json").write_text(
                    json.dumps({"report_type": "vdc_benchmark", "records": [record]}),
                    encoding="utf-8",
                )
            output = root / "compare"
            result = benchmark.main(
                [
                    "compare",
                    "--baseline",
                    str(root / "baseline"),
                    "--candidate",
                    str(root / "candidate"),
                    "--output-dir",
                    str(output),
                    "--meshdist",
                    str(meshdist),
                    "--require-mesh-distance",
                ]
            )
            self.assertEqual(result, 1)
            row = json.loads((output / "report.json").read_text(encoding="utf-8"))[
                "comparisons"
            ][0]
            self.assertEqual(row["mesh_distance_status"], "failed")
            self.assertIn("do not match", row["reasons"])


if __name__ == "__main__":
    unittest.main()
