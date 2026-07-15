# Experimental CGAL Mesh_3 Mesher

`vdc-cgal-mesher` is an opt-in comparison tool. It reads the same supported
NRRD scalar grids as `vdc-del`, creates an isosurface with CGAL Mesh_3, and
writes a validated ASCII OFF surface through the shared VDC I/O layer. It is
not part of the default build.

## Build

The tool supports CGAL 6.1 through 6.x and has been validated locally with
CGAL 6.2 and Teem 1.11. Configure it explicitly:

```sh
cmake -S . -B build-cgal-mesher \
  -DVDC_BUILD_CGAL_MESHER=ON \
  -DTEEM_ROOT=/path/to/teem \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build-cgal-mesher --target vdc-cgal-mesher -j
```

Enabling the tool requires Teem because it deliberately reuses
`vdc::read_nrrd`. With both `VDC_BUILD_EXTRACTOR` and
`VDC_BUILD_CGAL_MESHER` disabled, the normal no-Teem build remains available.

## Usage

```text
vdc-cgal-mesher [OPTIONS] <isovalue> <input.nrrd>
```

Options:

- `-o <path>`: output OFF path; default `cgal_output.off`.
- `--facet-angle <degrees>`: minimum angle in `(0, 30]`; default `20`.
- `--facet-size <value>`: maximum surface Delaunay-ball radius; default `0.6`.
- `--facet-distance <value>`: maximum surface approximation error; default `0.6`.
- `-h`, `-help`, `--help`: print help.

The original prototype spellings `-facet_angle`, `-facet_size`,
`-facet_distance`, and `-surface_only` remain accepted. Surface-only generation
is always enabled; the tool does not generate or write a tetrahedral volume.
Zero and negative isovalues are accepted when they lie strictly inside the
input scalar range.

The shared NRRD reader currently accepts 3D `float`, `uchar`, and `ushort`
inputs with axis-aligned positive spacing. Origin and nonuniform spacing are
preserved in the output's physical coordinates.

## Method and scope

The implementation uses the public
`CGAL::Labeled_mesh_domain_3::create_implicit_mesh_domain` API rather than
constructing CGAL's private `_image` representation. Scalar values are
trilinearly interpolated. A virtual one-sample outside halo closes surfaces at
the volume boundary, and every unique bipolar grid/halo edge supplies a
deterministic initial point. The conservative edge initialization preserves
components that share a trilinear cell without being connected. Mesh
generation uses the sequential triangulation and
`CGAL::parameters::surface_only()`.
Consequently, a surface that reaches the sampled-volume boundary can close
within the one-sample halo; its output remains in the same physical coordinate
system but can extend by less than one spacing beyond a boundary sample.

This remains an experimental comparison implementation. Its topology and
sampling convention are not intended to reproduce VDC output.

## Licensing

The repository source is MIT-licensed, but CGAL's Mesh_3 package is available
under GPL-3.0-or-later or a commercial CGAL license. Building or distributing
`vdc-cgal-mesher` may therefore add obligations beyond the repository's MIT
license. Consult the CGAL license applicable to your installation.
