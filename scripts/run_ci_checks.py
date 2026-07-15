#!/usr/bin/env python3
"""Run the repository's deferred-CI matrix on the local machine.

The project does not yet have a hosted CI provider.  This driver keeps the
intended configure/build/test/install jobs executable and reviewable in the
meantime.  It deliberately uses subprocess argument arrays and never invokes a
shell.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from typing import Sequence


ROOT = pathlib.Path(__file__).resolve().parents[1]
DEFAULT_BUILD_ROOT = ROOT / "artifacts" / "ci-local"


@dataclass(frozen=True)
class Profile:
    name: str
    build_type: str
    extractor: bool = True
    cgal_mesher: bool = False
    sanitizers: bool = False
    install_smoke: bool = False


PROFILES = {
    "ci-debug": Profile("ci-debug", "Debug"),
    "ci-release": Profile("ci-release", "Release", install_smoke=True),
    "ci-core": Profile("ci-core", "Release", extractor=False, install_smoke=True),
    "ci-asan": Profile("ci-asan", "Debug", sanitizers=True),
    "ci-cgal": Profile(
        "ci-cgal", "Release", extractor=False, cgal_mesher=True, install_smoke=True
    ),
}


class StepFailure(RuntimeError):
    """A matrix subprocess returned a nonzero status."""


class Recorder:
    def __init__(self, output_path: pathlib.Path) -> None:
        self.output_path = output_path
        self.steps: list[dict[str, object]] = []
        self.started_at = time.time()

    def run(
        self,
        name: str,
        command: Sequence[str],
        *,
        cwd: pathlib.Path = ROOT,
        environment: dict[str, str] | None = None,
    ) -> None:
        printable = shlex.join(str(argument) for argument in command)
        print(f"[{name}] {printable}", flush=True)
        started = time.monotonic()
        result = subprocess.run(
            [str(argument) for argument in command],
            cwd=cwd,
            env=environment,
            check=False,
        )
        elapsed = time.monotonic() - started
        self.steps.append(
            {
                "name": name,
                "command": [str(argument) for argument in command],
                "cwd": str(cwd),
                "returncode": result.returncode,
                "elapsed_seconds": elapsed,
            }
        )
        if result.returncode != 0:
            raise StepFailure(f"{name} failed with exit status {result.returncode}")

    def write(self, status: str, error: str | None = None) -> None:
        self.output_path.parent.mkdir(parents=True, exist_ok=True)
        payload: dict[str, object] = {
            "schema_version": 1,
            "status": status,
            "source_dir": str(ROOT),
            "started_at_unix": self.started_at,
            "elapsed_seconds": time.time() - self.started_at,
            "steps": self.steps,
        }
        if error is not None:
            payload["error"] = error
        self.output_path.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )


def executable(path: pathlib.Path, name: str) -> pathlib.Path:
    suffix = ".exe" if os.name == "nt" else ""
    candidate = path / "bin" / f"{name}{suffix}"
    if not candidate.is_file():
        raise StepFailure(f"installed executable is missing: {candidate}")
    return candidate


def reset_install_directory(build_dir: pathlib.Path, install_dir: pathlib.Path) -> None:
    """Remove only the profile-owned staging prefix before an install smoke."""
    resolved_build = build_dir.resolve()
    resolved_install = install_dir.resolve()
    if resolved_install.parent != resolved_build or resolved_install.name != "install":
        raise StepFailure(f"refusing to reset unexpected install directory: {resolved_install}")
    if resolved_install.exists():
        shutil.rmtree(resolved_install)


def configure_command(
    profile: Profile,
    build_dir: pathlib.Path,
    install_dir: pathlib.Path,
    arguments: argparse.Namespace,
) -> list[str]:
    command = [
        arguments.cmake,
        "-S",
        str(ROOT),
        "-B",
        str(build_dir),
        "-G",
        arguments.generator,
        f"-DCMAKE_BUILD_TYPE={profile.build_type}",
        f"-DCMAKE_INSTALL_PREFIX={install_dir}",
        "-DBUILD_TESTING=ON",
        "-DVDC_ENABLE_WARNINGS=ON",
        "-DVDC_ENABLE_WARNINGS_AS_ERRORS=ON",
        f"-DVDC_BUILD_EXTRACTOR={'ON' if profile.extractor else 'OFF'}",
        f"-DVDC_BUILD_CGAL_MESHER={'ON' if profile.cgal_mesher else 'OFF'}",
        f"-DVDC_ENABLE_SANITIZERS={'ON' if profile.sanitizers else 'OFF'}",
    ]
    if arguments.teem_root:
        command.append(f"-DTEEM_ROOT={arguments.teem_root}")
    if profile.build_type == "Debug":
        command.append("-DCGAL_DO_NOT_WARN_ABOUT_CMAKE_BUILD_TYPE=TRUE")
    if arguments.catch2_source:
        command.append(f"-DFETCHCONTENT_SOURCE_DIR_CATCH2={arguments.catch2_source}")
    if arguments.cxx_compiler:
        command.append(f"-DCMAKE_CXX_COMPILER={arguments.cxx_compiler}")
    return command


def run_install_smoke(
    profile: Profile,
    install_dir: pathlib.Path,
    build_dir: pathlib.Path,
    recorder: Recorder,
) -> None:
    meshdist = executable(install_dir, "vdc-meshdist")
    recorder.run(f"{profile.name}:meshdist-help", [str(meshdist), "-help"])
    if profile.cgal_mesher:
        cgal_mesher = executable(install_dir, "vdc-cgal-mesher")
        recorder.run(f"{profile.name}:cgal-mesher-help", [str(cgal_mesher), "--help"])
    if not profile.extractor:
        return

    extractor = executable(install_dir, "vdc-del")
    smoke_dir = build_dir / "install-smoke"
    smoke_dir.mkdir(parents=True, exist_ok=True)
    mesh = smoke_dir / "sphere.off"
    if mesh.exists():
        mesh.unlink()
    fixture = ROOT / "tests" / "fixtures" / "sphere_float_gzip.nrrd"
    recorder.run(
        f"{profile.name}:extract-install-smoke",
        [str(extractor), "-off", "-o", str(mesh), "2", str(fixture)],
        cwd=smoke_dir,
    )
    recorder.run(
        f"{profile.name}:meshdist-install-smoke",
        [str(meshdist), "-terse", str(mesh), str(mesh)],
        cwd=smoke_dir,
    )


def run_profile(profile: Profile, arguments: argparse.Namespace, recorder: Recorder) -> None:
    build_dir = arguments.build_root / profile.name
    install_dir = build_dir / "install"
    build_dir.mkdir(parents=True, exist_ok=True)

    recorder.run(
        f"{profile.name}:configure",
        configure_command(profile, build_dir, install_dir, arguments),
    )
    recorder.run(
        f"{profile.name}:build",
        [arguments.cmake, "--build", str(build_dir), "--parallel", str(arguments.jobs)],
    )

    test_command = [
        arguments.ctest,
        "--test-dir",
        str(build_dir),
        "--output-on-failure",
        "--parallel",
        "1" if profile.sanitizers else str(arguments.jobs),
    ]
    if profile.sanitizers:
        test_command.extend(["--label-regex", "unit|integration"])
    recorder.run(f"{profile.name}:test", test_command)

    if profile.install_smoke:
        reset_install_directory(build_dir, install_dir)
        recorder.run(
            f"{profile.name}:install",
            [arguments.cmake, "--install", str(build_dir)],
        )
        run_install_smoke(profile, install_dir, build_dir, recorder)


def parser() -> argparse.ArgumentParser:
    value = argparse.ArgumentParser(description=__doc__)
    value.add_argument(
        "--profile",
        action="append",
        choices=tuple(PROFILES),
        help="matrix profile to run; repeat as needed (default: all)",
    )
    value.add_argument("--build-root", type=pathlib.Path, default=DEFAULT_BUILD_ROOT)
    value.add_argument("--teem-root", type=pathlib.Path, default=os.environ.get("TEEM_ROOT"))
    value.add_argument(
        "--catch2-source",
        type=pathlib.Path,
        default=os.environ.get("FETCHCONTENT_SOURCE_DIR_CATCH2"),
        help="existing Catch2 source tree for an offline run",
    )
    value.add_argument("--generator", default="Unix Makefiles")
    value.add_argument("--jobs", type=int, default=max(1, os.cpu_count() or 1))
    value.add_argument("--cmake", default=shutil.which("cmake") or "cmake")
    value.add_argument("--ctest", default=shutil.which("ctest") or "ctest")
    value.add_argument("--cxx-compiler")
    return value


def main(argv: Sequence[str] | None = None) -> int:
    arguments = parser().parse_args(argv)
    if arguments.jobs < 1:
        parser().error("--jobs must be at least 1")
    arguments.build_root = arguments.build_root.expanduser().resolve()
    if arguments.teem_root:
        arguments.teem_root = arguments.teem_root.expanduser().resolve()
    if arguments.catch2_source:
        arguments.catch2_source = arguments.catch2_source.expanduser().resolve()

    profiles = arguments.profile or list(PROFILES)
    recorder = Recorder(arguments.build_root / "manifest.json")
    try:
        for name in profiles:
            run_profile(PROFILES[name], arguments, recorder)
    except (OSError, StepFailure) as error:
        recorder.write("failed", str(error))
        print(f"error: {error}", file=sys.stderr)
        return 1

    recorder.write("passed")
    print(f"CI-equivalent checks passed; manifest: {recorder.output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
