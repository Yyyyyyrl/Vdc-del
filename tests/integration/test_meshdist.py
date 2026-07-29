#!/usr/bin/env python3
"""Known-answer calibration for the sampled mesh-distance executable."""

from __future__ import annotations

import argparse
import math
import pathlib
import subprocess
import tempfile


TETRA_FACES = ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3))


def write_tetra(path: pathlib.Path, offset: tuple[float, float, float]) -> None:
    points = (
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
    )
    with path.open("w", encoding="utf-8") as stream:
        stream.write("OFF\n4 4 0\n")
        for point in points:
            stream.write("{} {} {}\n".format(*(point[i] + offset[i] for i in range(3))))
        for face in TETRA_FACES:
            stream.write("3 {} {} {}\n".format(*face))


def measure(binary: pathlib.Path, first: pathlib.Path, second: pathlib.Path) -> tuple[float, float, float]:
    result = subprocess.run(
        [str(binary), "-sub", "4", "-terse", str(first), str(second)],
        check=True,
        capture_output=True,
        text=True,
    )
    values = tuple(float(value) for value in result.stdout.strip().split(","))
    if len(values) != 3:
        raise AssertionError(f"unexpected terse output: {result.stdout!r}")
    return values


def measure_implicit(
    binary: pathlib.Path, mesh: pathlib.Path, *implicit: str, sub: int = 4
) -> tuple[float, float, float]:
    result = subprocess.run(
        [str(binary), "-implicit", *implicit, "-sub", str(sub), "-terse", str(mesh)],
        check=True,
        capture_output=True,
        text=True,
    )
    values = tuple(float(value) for value in result.stdout.strip().split(","))
    if len(values) != 3:
        raise AssertionError(f"unexpected terse output: {result.stdout!r}")
    return values


def write_off(path: pathlib.Path, points, faces) -> None:
    with path.open("w", encoding="utf-8") as stream:
        stream.write(f"OFF\n{len(points)} {len(faces)} 0\n")
        for point in points:
            stream.write("{} {} {}\n".format(*point))
        for face in faces:
            stream.write("3 {} {} {}\n".format(*face))


def octasphere(radius: float, subdivisions: int):
    """Octahedron subdivided with vertices projected exactly onto the sphere."""
    points = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    faces = [
        (0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4),
        (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5),
    ]
    for _ in range(subdivisions):
        cache: dict[tuple[int, int], int] = {}

        def midpoint(a: int, b: int) -> int:
            key = (min(a, b), max(a, b))
            if key not in cache:
                ax, ay, az = points[a]
                bx, by, bz = points[b]
                mx, my, mz = ax + bx, ay + by, az + bz
                norm = math.sqrt(mx * mx + my * my + mz * mz)
                points.append((mx / norm, my / norm, mz / norm))
                cache[key] = len(points) - 1
            return cache[key]

        next_faces = []
        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            next_faces += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        faces = next_faces
    scaled = [(x * radius, y * radius, z * radius) for x, y, z in points]
    return scaled, faces


def check_implicit(binary: pathlib.Path, root: pathlib.Path) -> None:
    # Plane: a unit triangle lifted to z = 0.25 against the z = 0 plane.
    plane_mesh = root / "plane_tri.off"
    write_off(plane_mesh, [(0, 0, 0.25), (1, 0, 0.25), (0, 1, 0.25)], [(0, 1, 2)])
    h, mean_as, mean_sa = measure_implicit(binary, plane_mesh, "plane", "0", "0", "1", "0")
    if abs(mean_as - 0.25) > 1e-12:
        raise AssertionError(f"plane mean A->S should be exactly 0.25: {mean_as}")
    # Reverse direction: the projected-bbox corner (1,1,0) is nearest to the
    # hypotenuse midpoint (0.5,0.5,0.25) -> sqrt(0.5^2+0.5^2+0.25^2) = 0.75.
    if abs(h - 0.75) > 1e-9:
        raise AssertionError(f"plane symmetric Hausdorff should be 0.75: {h}")

    # Sphere: subdivided octahedron with vertices exactly on the sphere.
    radius = 2.0
    points, faces = octasphere(radius, 3)
    sphere_mesh = root / "octasphere.off"
    write_off(sphere_mesh, points, faces)

    # Exact check: with -sub 1 the barycentric lattice degenerates to the
    # triangle vertices, which lie exactly on the sphere.
    _, mean_vertices, _ = measure_implicit(
        binary, sphere_mesh, "sphere", "0", "0", "0", str(radius), sub=1)
    if mean_vertices > 1e-12:
        raise AssertionError(f"on-sphere vertices should measure zero: {mean_vertices}")

    # Bound check: for an inscribed mesh, both directed distances are bounded
    # by radius minus the smallest center-to-face-plane distance.
    def plane_distance(a, b, c) -> float:
        ux, uy, uz = (b[i] - a[i] for i in range(3))
        vx, vy, vz = (c[i] - a[i] for i in range(3))
        nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        norm = math.sqrt(nx * nx + ny * ny + nz * nz)
        return abs(nx * a[0] + ny * a[1] + nz * a[2]) / norm

    min_plane = min(plane_distance(points[a], points[b], points[c]) for a, b, c in faces)
    bound = radius - min_plane
    h, mean_as, mean_sa = measure_implicit(
        binary, sphere_mesh, "sphere", "0", "0", "0", str(radius))
    if not h <= bound * 1.2 + 1e-9:
        raise AssertionError(f"octasphere Hausdorff {h} exceeds inscribed bound {bound}")
    if not (0.0 < mean_as <= h and 0.0 <= mean_sa <= h):
        raise AssertionError(f"octasphere means inconsistent: {mean_as}, {mean_sa}, h={h}")

    # Torus: a small patch of outer-equator points, all exactly on the surface.
    major, minor = 3.0, 1.0
    ring = major + minor
    angles = [0.00, 0.05, 0.10]
    equator_points = [(ring * math.cos(a), ring * math.sin(a), 0.0) for a in angles]
    torus_mesh = root / "torus_patch.off"
    write_off(torus_mesh, equator_points, [(0, 1, 2)])
    # Vertex-exact: equator points lie exactly on the torus surface.
    _, torus_vertex_mean, _ = measure_implicit(
        binary, torus_mesh, "torus", "0", "0", "0", str(major), str(minor), sub=1)
    if torus_vertex_mean > 1e-12:
        raise AssertionError(f"on-torus vertices should measure zero: {torus_vertex_mean}")
    # Interior samples of the chord stay within the arc sagitta
    # ring*(1 - cos(span/2)) with ring = R + r and span = 0.10 rad.
    sagitta = ring * (1.0 - math.cos(0.05))
    h, mean_as, mean_sa = measure_implicit(
        binary, torus_mesh, "torus", "0", "0", "0", str(major), str(minor))
    if mean_as > sagitta:
        raise AssertionError(f"torus patch mean A->S {mean_as} exceeds sagitta {sagitta}")

    # Parameter validation: bad kind and non-positive radius must fail.
    for bad in (["frisbee", "0", "0", "0", "1"], ["sphere", "0", "0", "0", "-1"]):
        result = subprocess.run(
            [str(binary), "-implicit", *bad, str(plane_mesh)],
            capture_output=True,
            text=True,
        )
        if result.returncode == 0:
            raise AssertionError(f"invalid implicit spec was accepted: {bad}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=pathlib.Path, required=True)
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="vdc-meshdist-") as directory:
        root = pathlib.Path(directory)
        base = root / "base.off"
        same = root / "same.off"
        shifted = root / "shifted.off"
        write_tetra(base, (0.0, 0.0, 0.0))
        write_tetra(same, (0.0, 0.0, 0.0))
        write_tetra(shifted, (2.0, 0.0, 0.0))

        identical = measure(args.binary, base, same)
        if any(abs(value) > 1e-12 for value in identical):
            raise AssertionError(f"identical meshes did not measure zero: {identical}")

        displaced = measure(args.binary, base, shifted)
        if not all(math.isfinite(value) and value > 0.0 for value in displaced):
            raise AssertionError(f"displaced meshes produced invalid distances: {displaced}")

        check_implicit(args.binary, root)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
