# VDC-del

VDC-del extracts triangle isosurfaces from three-dimensional scalar grids using
Delaunay-based dual contouring. It combines Delaunay/Voronoi geometry with an explicit
per-site cycle topology so that separate surface components in one Voronoi region can receive
separate output vertices.

The repository provides two command-line programs:

- `vdc-del`, the Teem-backed NRRD/NHDR isosurface extractor;
- `vdc-meshdist`, a Teem-independent sampled symmetric mesh-distance utility for OFF files.

An experimental `vdc-cgal-mesher` comparison tool is available only when configured with
`VDC_BUILD_CGAL_MESHER=ON`; it is not part of the default build.

The source tree also exposes a source-level C++ API under `include/vdc/`. The current install rule
installs the executables, not a packaged C++ SDK. API callers can optionally provide analytic
index-space normals through `HermiteNormalSource` and select Hermite-QEF site placement; the standard
NRRD command-line path continues to use centroid placement because scalar NRRDs do not supply that
normal source.

## Requirements

- CMake 3.20 or newer;
- a C++17 compiler;
- CGAL with the Core component;
- Eigen3 for the Hermite QEF numerical kernel;
- Teem when building `vdc-del`;
- Python 3 when building or running the test suite.

Catch2 3.8.1 is fetched by CMake when tests are enabled. A cached or locally supplied Catch2 source
can be used in offline builds.

HGen is an optional external LGPL-3.0-or-later experiment dependency. It is not fetched, vendored,
or used by default targets. See [the focused adapter README](tools/hgen_experiment/README.md) for the
opt-in build and distribution boundary.

## Build and test

Configure Teem with `TEEM_ROOT` when it is not discoverable through normal CMake prefixes:

```sh
git clone https://github.com/Yyyyyyrl/Vdc-del.git
cd Vdc-del
cmake --preset release -DTEEM_ROOT=/path/to/teem
cmake --build --preset release --parallel
ctest --preset release
```

Install both executables to a staging prefix:

```sh
cmake --install build-release --prefix "$PWD/install"
```

To build and test `vdc-meshdist` without Teem:

```sh
cmake -S . -B build-no-teem \
  -DCMAKE_BUILD_TYPE=Release \
  -DVDC_BUILD_EXTRACTOR=OFF \
  -DBUILD_TESTING=ON
cmake --build build-no-teem --parallel
ctest --test-dir build-no-teem --output-on-failure
```

See [Development](docs/development.md) for presets and contributor checks and
[Testing](docs/testing.md) for the complete local verification matrix.

The CI-equivalent local driver runs strict Debug, Release, no-Teem core, sanitizer, and optional
CGAL-mesher profiles:

```sh
python3 scripts/run_ci_checks.py --teem-root /path/to/teem
```

To build the experimental CGAL Mesh_3 comparison tool with a supported CGAL 6.1 or 6.x release:

```sh
cmake --preset ci-cgal -DTEEM_ROOT=/path/to/teem
cmake --build --preset ci-cgal --parallel
ctest --preset ci-cgal
```

See [its focused README](tools/cgal_mesher/README.md) for usage and licensing notes.

## Use

Options precede the two positional arguments:

```text
vdc-del [OPTIONS] <isovalue> <input.nhdr|input.nrrd>
```

For example, the tracked sphere fixture can be extracted as OFF:

```sh
./build-release/vdc-del -off -o sphere.off 2 tests/fixtures/sphere_float_gzip.nrrd
```

The parser's option registry is the authoritative option reference. Ask the executable to render
it rather than relying on a copied option list:

```sh
./build-release/vdc-del --help
```

The parser accepts `-h`, `--help`, and `-help`; accepts `--` as the option terminator; and preserves
the legacy `-move_cap` alias. Strict move-cap gating and multiple isovertices are the extraction
defaults. If `-off` or `-ply` disagrees with the output filename extension, the selected format is
written and a warning is reported.

`vdc-meshdist` compares two OFF meshes:

```sh
./build-release/vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] a.off b.off
```

Run `vdc-meshdist -help` for its compact option reference.

## Documentation

- [Architecture](docs/architecture.md) describes target ownership, boundaries, and the pipeline.
- [Algorithm](docs/algorithm/overview.md) is the authoritative algorithm description.
- [Testing](docs/testing.md) documents CTest, regression, benchmark, and local CI-equivalent runs.
- [Development](docs/development.md) covers formatting, warnings, and change workflow.
- [Design decisions](docs/decisions/README.md) record the invariants that implementations must
  preserve.
- [Intended behavior changes](docs/intended_changes.md) records approved deviations from the
  frozen pre-refactor behavior.

Historical paper drafts and design notes remain useful provenance, but the documents above describe
the implemented system.

## Contributing and citation

Read [CONTRIBUTING.md](CONTRIBUTING.md) before proposing a change. In particular, geometry and CLI
changes need characterization evidence and any intentional behavior difference must be registered
before implementation.

Citation metadata is provided in [CITATION.cff](CITATION.cff). The preferred paper citation is still
a draft and must be updated when *Voronoi Dual Contouring* is published.

VDC-del is distributed under the [MIT License](LICENSE).
