#!/usr/bin/env python3
"""Focused tests for the standard-library benchmark runner."""

from __future__ import annotations

import argparse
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


def executable(path: pathlib.Path, contents: str) -> pathlib.Path:
    path.write_text(contents, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


class BenchmarkRunnerTests(unittest.TestCase):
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

    def test_compare_rejects_changed_workload_and_nonfinite_timing(self) -> None:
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
            candidate.write_text(json.dumps(report(["-foldover"], float("nan"))), encoding="utf-8")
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
            self.assertIn("candidate has no nonnegative", reasons)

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


if __name__ == "__main__":
    unittest.main()
