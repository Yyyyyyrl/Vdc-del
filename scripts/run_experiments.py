#!/usr/bin/env python3
"""Reproducible paper-experiment driver (Package 13, E4/E5).

Subcommands regenerate the `analysis/` CSV families from scratch with recorded
provenance, replacing the ad hoc manual workflows that produced the original
orphaned result files:

  quality-sweep      dataset x isovalue x configuration quality/quantity table
  pair-sweep         baseline vs -pair_decider (pair_decider_sweep schema)
  dihedral-ablation  dihedral-flip modes (sliver_flip_ablation schema)
  hausdorff-synthetic  analytic sphere/torus level sets via vdc-meshdist -implicit
  trilinear-ref      supersampled Marching Cubes trilinear-interpolant reference
                     (realdata_hausdorff schema)

Rules: argument-array subprocess calls only, nonzero exit on any failure,
results + provenance.json under the chosen output directory (default
artifacts/experiments/<UTC stamp>/). Counters and timings come from
`vdc-del -stats_json`; mesh quality comes from ijkmeshinfo via the parser
shared with scripts/run_benchmarks.py.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import math
import pathlib
import shutil
import struct
import subprocess
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(SCRIPT_DIR))

import run_benchmarks as rb  # noqa: E402  (shared ijkmeshinfo parsing)


class ExperimentError(RuntimeError):
    pass


# ---------------------------------------------------------------------------
# Provenance and process helpers
# ---------------------------------------------------------------------------

def run_checked(command: list[str], *, cwd: pathlib.Path | None = None,
                timeout: float = 900.0) -> subprocess.CompletedProcess:
    result = subprocess.run(
        command, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    if result.returncode != 0:
        raise ExperimentError(
            f"command failed ({result.returncode}): {' '.join(command)}\n"
            f"stdout: {result.stdout[-2000:]}\nstderr: {result.stderr[-2000:]}")
    return result


def git_revision() -> dict[str, str]:
    try:
        head = run_checked(["git", "-C", str(ROOT), "rev-parse", "HEAD"]).stdout.strip()
        dirty = subprocess.run(
            ["git", "-C", str(ROOT), "status", "--porcelain"],
            capture_output=True, text=True).stdout.strip()
        return {"revision": head, "dirty": "yes" if dirty else "no"}
    except (ExperimentError, OSError):
        return {"revision": "unknown", "dirty": "unknown"}


def write_provenance(output_dir: pathlib.Path, arguments: list[str],
                     tools: dict[str, str], extra: dict | None = None) -> None:
    payload = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "command": arguments,
        "git": git_revision(),
        "tools": tools,
    }
    if extra:
        payload.update(extra)
    (output_dir / "provenance.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def default_output_dir(kind: str) -> pathlib.Path:
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return ROOT / "artifacts" / "experiments" / f"{stamp}-{kind}"


def write_rows(path: pathlib.Path, header: list[str], rows: list[list]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# vdc-del / vdc-meshdist invocation
# ---------------------------------------------------------------------------

def run_vdc(binary: pathlib.Path, dataset: pathlib.Path, isovalue: str,
            mesh_path: pathlib.Path, extra_flags: list[str],
            timeout: float = 900.0) -> dict:
    stats_path = mesh_path.with_suffix(".stats.json")
    command = [str(binary), "-terse", "-stats_json", str(stats_path),
               "-o", str(mesh_path), *extra_flags, isovalue, str(dataset)]
    run_checked(command, timeout=timeout)
    return json.loads(stats_path.read_text(encoding="utf-8"))


def meshdist_terse(meshdist: pathlib.Path, arguments: list[str],
                   timeout: float = 900.0) -> tuple[float, float, float]:
    result = run_checked([str(meshdist), "-terse", *arguments], timeout=timeout)
    values = tuple(float(v) for v in result.stdout.strip().split(","))
    if len(values) != 3:
        raise ExperimentError(f"unexpected meshdist output: {result.stdout!r}")
    return values


def quality_summary(ijkmeshinfo: pathlib.Path, mesh_path: pathlib.Path) -> dict:
    checks, failures = rb.quality_checks(ijkmeshinfo, mesh_path, timeout=600.0)
    # ijkmeshinfo signals detected quality issues through its exit status;
    # those are results to record, not tool failures. Only unparsable output
    # is fatal here (the sweep tables must never contain silent blanks).
    parse_failures = [f for f in failures if f.get("type") == "ijk_parse"]
    if parse_failures:
        raise ExperimentError(f"ijkmeshinfo parse failures for {mesh_path}: {parse_failures}")
    metrics = checks["metrics"]
    manifold_text = ("Passed all manifold and boundary tests.;"
                     if metrics["non_manifold_edges"] == 0
                     and metrics["non_manifold_vertices"] == 0
                     else (f"non-manifold edges={metrics['non_manifold_edges']};"
                           f"vertices={metrics['non_manifold_vertices']}"))
    selfi_text = ("Surface has no self intersections."
                  if metrics["self_intersections"] == 0
                  else str(metrics["self_intersections"]))
    return {**metrics, "manifold_text": manifold_text, "selfi_text": selfi_text}


# ---------------------------------------------------------------------------
# NRRD helpers (stdlib only)
# ---------------------------------------------------------------------------

def write_nrrd_float(path: pathlib.Path, sizes: tuple[int, int, int], values) -> None:
    header = ("NRRD0004\n"
              "type: float\n"
              "dimension: 3\n"
              f"sizes: {sizes[0]} {sizes[1]} {sizes[2]}\n"
              "spacings: 1 1 1\n"
              "endian: little\n"
              "encoding: raw\n\n")
    with path.open("wb") as stream:
        stream.write(header.encode("ascii"))
        pack = struct.Struct("<f").pack
        for z in range(sizes[2]):
            for y in range(sizes[1]):
                for x in range(sizes[0]):
                    stream.write(pack(values(x, y, z)))


def read_nrrd_sizes(path: pathlib.Path) -> list[int]:
    with path.open("rb") as stream:
        header = b""
        while True:
            chunk = stream.readline()
            if not chunk or chunk in (b"\n", b"\r\n"):
                break
            header += chunk
    for line in header.decode("ascii", errors="replace").splitlines():
        if line.lower().startswith("sizes:"):
            return [int(token) for token in line.split(":", 1)[1].split()]
    raise ExperimentError(f"could not find sizes in NRRD header of {path}")


def rescale_off(source: pathlib.Path, target: pathlib.Path,
                scale: tuple[float, float, float],
                offset: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> None:
    # Token-stream OFF parser: tolerates comment lines and free layout
    # (ijkmcube writes '#' comments after the header). p' = p * scale + offset.
    tokens: list[str] = []
    for raw in source.read_text(encoding="utf-8", errors="replace").splitlines():
        tokens.extend(raw.split("#", 1)[0].split())
    if not tokens or tokens[0] != "OFF":
        raise ExperimentError(f"{source} is not an OFF file")
    vertex_count, face_count, edge_count = (int(t) for t in tokens[1:4])
    position = 4
    output = ["OFF", f"{vertex_count} {face_count} {edge_count}"]
    for _ in range(vertex_count):
        coords = [float(tokens[position + axis]) * scale[axis] + offset[axis]
                  for axis in range(3)]
        position += 3
        output.append(" ".join(f"{value:.9g}" for value in coords))
    for _ in range(face_count):
        arity = int(tokens[position])
        output.append(" ".join(tokens[position:position + 1 + arity]))
        position += 1 + arity
    target.write_text("\n".join(output) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Subcommands
# ---------------------------------------------------------------------------

QUALITY_HEADER = ["dataset", "isovalue", "mode", "verts", "tris", "minA",
                  "maxA", "manifold", "selfI", "secs"]
HAUSDORFF_HEADER = ["dataset", "method", "variant", "hausdorff",
                    "mean_to_ref", "mean_from_ref"]


def sweep_common(args, configurations: list[tuple[str, list[str]]],
                 kind: str) -> int:
    output_dir = args.output_dir or default_output_dir(kind)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for case in args.case:
        name, _, isovalue = case.partition(":")
        if not isovalue:
            raise ExperimentError(f"--case expects NAME:ISOVALUE, got {case!r}")
        dataset = args.data_dir / f"{name}.nhdr"
        if not dataset.exists():
            dataset = args.data_dir / f"{name}.nrrd"
        if not dataset.exists():
            raise ExperimentError(f"dataset not found for case {name!r}")
        for label, flags in configurations:
            mesh_path = output_dir / f"{name}_{label}.off"
            stats = run_vdc(args.binary, dataset, isovalue, mesh_path, flags)
            quality = quality_summary(args.ijkmeshinfo, mesh_path)
            rows.append([
                name, isovalue, label,
                stats["stats"]["mesh_vertices"], stats["stats"]["mesh_triangles"],
                quality["min_angle"], quality["max_angle"],
                quality["manifold_text"], quality["selfi_text"],
                int(round(stats["total_seconds"])),
            ])
            if not args.keep_meshes:
                mesh_path.unlink(missing_ok=True)
                mesh_path.with_suffix(".stats.json").unlink(missing_ok=True)
    write_rows(output_dir / "results.csv", QUALITY_HEADER, rows)
    write_provenance(output_dir, sys.argv, {
        "binary": str(args.binary), "ijkmeshinfo": str(args.ijkmeshinfo)},
        {"configurations": {label: flags for label, flags in configurations}})
    print(f"wrote {len(rows)} rows to {output_dir / 'results.csv'}")
    return 0


def cmd_quality_sweep(args) -> int:
    configurations = []
    for item in args.config or ["default:"]:
        label, _, flags = item.partition(":")
        configurations.append((label or "default", flags.split()))
    return sweep_common(args, configurations, "quality-sweep")


def cmd_pair_sweep(args) -> int:
    base = args.base_flags.split() if args.base_flags else []
    return sweep_common(
        args,
        [("baseline", base), ("decider", [*base, "-pair_decider"])],
        "pair-sweep")


def cmd_dihedral_ablation(args) -> int:
    base = args.base_flags.split() if args.base_flags else []
    configurations = [("flip", base), ("noflip", [*base, "-no_dihedral_flip"])]
    for threshold in args.threshold:
        configurations.append(
            (f"t{threshold}", [*base, "-dihedral_angle_threshold", str(threshold)]))
    return sweep_common(args, configurations, "dihedral-ablation")


def cmd_hausdorff_synthetic(args) -> int:
    output_dir = args.output_dir or default_output_dir("hausdorff-synthetic")
    output_dir.mkdir(parents=True, exist_ok=True)
    size = args.size
    center = (size - 1) / 2.0
    shapes = []
    if args.shape in ("sphere", "both"):
        radius = size * 0.3125
        shapes.append((
            "sphere",
            lambda x, y, z, c=center, r=radius: math.sqrt(
                (x - c) ** 2 + (y - c) ** 2 + (z - c) ** 2) - r,
            ["sphere", str(center), str(center), str(center), str(radius)]))
    if args.shape in ("torus", "both"):
        major = size * 0.25
        minor = size * 0.125
        def torus_sdf(x, y, z, c=center, R=major, r=minor):
            ring = math.sqrt((x - c) ** 2 + (y - c) ** 2) - R
            return math.sqrt(ring * ring + (z - c) ** 2) - r
        shapes.append((
            "torus", torus_sdf,
            ["torus", str(center), str(center), str(center),
             str(major), str(minor)]))

    rows = []
    for name, sdf, implicit in shapes:
        volume = output_dir / f"{name}_{size}.nrrd"
        write_nrrd_float(volume, (size, size, size), sdf)
        mesh_path = output_dir / f"{name}_{size}.off"
        stats = run_vdc(args.binary, volume, "0", mesh_path, args.vdc_flags.split())
        h, mean_to, mean_from = meshdist_terse(
            args.meshdist,
            ["-implicit", *implicit, "-sub", str(args.sub),
             "-impl_samples", str(args.impl_samples), str(mesh_path)])
        rows.append([f"{name}_{size}", args.method, "implicit", h, mean_to, mean_from])
        if args.max_hausdorff is not None and h > args.max_hausdorff:
            write_rows(output_dir / "results.csv", HAUSDORFF_HEADER, rows)
            raise ExperimentError(
                f"{name}: Hausdorff {h} exceeds --max-hausdorff {args.max_hausdorff}")
        print(f"{name}: verts={stats['stats']['mesh_vertices']} "
              f"H={h:.6g} mean_to={mean_to:.6g} mean_from={mean_from:.6g}")
    write_rows(output_dir / "results.csv", HAUSDORFF_HEADER, rows)
    write_provenance(output_dir, sys.argv, {
        "binary": str(args.binary), "meshdist": str(args.meshdist)},
        {"size": size})
    return 0


def cmd_trilinear_ref(args) -> int:
    output_dir = args.output_dir or default_output_dir("trilinear-ref")
    output_dir.mkdir(parents=True, exist_ok=True)
    dataset = args.dataset
    sizes = read_nrrd_sizes(dataset)
    if len(sizes) != 3:
        raise ExperimentError(f"expected a 3-D volume, got sizes {sizes}")

    mesh_path = output_dir / "candidate.off"
    run_vdc(args.binary, dataset, args.isovalue, mesh_path, args.vdc_flags.split())

    factor = args.factor
    upsampled = output_dir / "upsampled.nrrd"
    run_checked([str(args.unu), "resample",
                 "-s", f"x{factor}", f"x{factor}", f"x{factor}",
                 "-k", "tent", "-i", str(dataset), "-o", str(upsampled)])
    up_sizes = read_nrrd_sizes(upsampled)

    reference_raw = output_dir / "reference_raw.off"
    run_checked([str(args.ijkmcube), "-off", "-o", str(reference_raw),
                 args.isovalue, str(upsampled)])

    # The reference mesh lives in upsampled index coordinates; the candidate
    # is in original index coordinates (unit-spacing volumes). Two mapping
    # conventions are plausible depending on the resampler's node handling;
    # calibrate empirically with a coarse pass and keep the better one.
    # ijkmcube honors NRRD spacing, so when the resampler wrote scaled
    # spacings the reference is already at original-grid scale; unu's default
    # cell-centered resampling additionally shifts samples by (f-1)/(2f)
    # per axis, so signed half-cell offsets are calibration candidates too.
    shift = (factor - 1) / (2.0 * factor)
    identity = (1.0, 1.0, 1.0)
    zero = (0.0, 0.0, 0.0)
    conventions = {
        "identity": (identity, zero),
        "identity_cell_neg": (identity, (-shift, -shift, -shift)),
        "identity_cell_pos": (identity, (shift, shift, shift)),
        "node": (tuple((sizes[a] - 1) / (up_sizes[a] - 1) for a in range(3)), zero),
        "ratio": (tuple(sizes[a] / up_sizes[a] for a in range(3)), zero),
    }
    best = None
    for label, (scale, offset) in conventions.items():
        scaled = output_dir / f"reference_{label}.off"
        rescale_off(reference_raw, scaled, scale, offset)
        candidate_metrics = meshdist_terse(
            args.meshdist, ["-sub", "1", str(mesh_path), str(scaled)])
        # Calibrate on the mean (robust to a single outlier feature), not max.
        merit = candidate_metrics[1] + candidate_metrics[2]
        if best is None or merit < best[1]:
            best = (label, merit, scaled)
    label, _, scaled = best
    h, mean_to, mean_from = meshdist_terse(
        args.meshdist, ["-sub", str(args.sub), str(mesh_path), str(scaled)])

    dataset_name = dataset.stem.replace(".nhdr", "")
    rows = [[dataset_name, args.method, f"x{factor}-mc", h, mean_to, mean_from]]
    write_rows(output_dir / "results.csv", HAUSDORFF_HEADER, rows)
    write_provenance(output_dir, sys.argv, {
        "binary": str(args.binary), "meshdist": str(args.meshdist),
        "unu": str(args.unu), "ijkmcube": str(args.ijkmcube)},
        {"sizes": sizes, "upsampled_sizes": up_sizes,
         "scale_convention": label,
         "scale": list(conventions[label][0]),
         "offset": list(conventions[label][1])})
    print(f"{dataset_name}: H={h:.6g} mean_to={mean_to:.6g} "
          f"mean_from={mean_from:.6g} (scale convention: {label})")
    if not args.keep_intermediate:
        upsampled.unlink(missing_ok=True)
        reference_raw.unlink(missing_ok=True)
    if args.max_hausdorff is not None and h > args.max_hausdorff:
        raise ExperimentError(
            f"Hausdorff {h} exceeds --max-hausdorff {args.max_hausdorff}")
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_common(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--binary", type=pathlib.Path,
                        default=ROOT / "build-release" / "vdc-del")
    parser.add_argument("--output-dir", type=pathlib.Path)


def add_sweep_arguments(parser: argparse.ArgumentParser) -> None:
    add_common(parser)
    parser.add_argument("--data-dir", type=pathlib.Path,
                        default=ROOT / "data" / "volvis")
    parser.add_argument("--ijkmeshinfo", type=pathlib.Path,
                        default=ROOT / "tool" / "ijkmeshinfo")
    parser.add_argument("--case", action="append", required=True,
                        metavar="NAME:ISOVALUE")
    parser.add_argument("--base-flags", default="", help="flags shared by all modes")
    parser.add_argument("--keep-meshes", action="store_true")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    quality = subparsers.add_parser("quality-sweep")
    add_sweep_arguments(quality)
    quality.add_argument("--config", action="append", metavar="LABEL:FLAGS")
    quality.set_defaults(func=cmd_quality_sweep)

    pair = subparsers.add_parser("pair-sweep")
    add_sweep_arguments(pair)
    pair.set_defaults(func=cmd_pair_sweep)

    dihedral = subparsers.add_parser("dihedral-ablation")
    add_sweep_arguments(dihedral)
    dihedral.add_argument("--threshold", action="append", type=float,
                          default=[], metavar="DEGREES")
    dihedral.set_defaults(func=cmd_dihedral_ablation)

    synthetic = subparsers.add_parser("hausdorff-synthetic")
    add_common(synthetic)
    synthetic.add_argument("--meshdist", type=pathlib.Path,
                           default=ROOT / "build-release" / "vdc-meshdist")
    synthetic.add_argument("--shape", choices=("sphere", "torus", "both"),
                           default="both")
    synthetic.add_argument("--size", type=int, default=64)
    synthetic.add_argument("--sub", type=int, default=3)
    synthetic.add_argument("--impl-samples", dest="impl_samples", type=int,
                           default=128)
    synthetic.add_argument("--vdc-flags", default="")
    synthetic.add_argument("--method", default="vdc")
    synthetic.add_argument("--max-hausdorff", type=float)
    synthetic.set_defaults(func=cmd_hausdorff_synthetic)

    trilinear = subparsers.add_parser("trilinear-ref")
    add_common(trilinear)
    trilinear.add_argument("--dataset", type=pathlib.Path, required=True)
    trilinear.add_argument("--isovalue", required=True)
    trilinear.add_argument("--factor", type=int, default=3)
    trilinear.add_argument("--meshdist", type=pathlib.Path,
                           default=ROOT / "build-release" / "vdc-meshdist")
    trilinear.add_argument("--unu", type=pathlib.Path,
                           default=pathlib.Path(shutil.which("unu") or "unu"))
    trilinear.add_argument("--ijkmcube", type=pathlib.Path,
                           default=ROOT / "tool" / "ijkmcube")
    trilinear.add_argument("--sub", type=int, default=3)
    trilinear.add_argument("--vdc-flags", default="")
    trilinear.add_argument("--method", default="vdc")
    trilinear.add_argument("--keep-intermediate", action="store_true")
    trilinear.add_argument("--max-hausdorff", type=float)
    trilinear.set_defaults(func=cmd_trilinear_ref)

    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except ExperimentError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
