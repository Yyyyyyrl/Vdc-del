# Architecture

This document describes the implemented ownership boundaries. The public headers under
`include/vdc/` contain dependency-neutral value types and source-level APIs; CGAL and Teem stay
behind implementation boundaries. The current CMake install exports executables only, so these
headers are not yet a versioned binary SDK.

## Target graph

```text
vdc_core
├── vdc_cli
├── vdc_geometry ── CGAL::CGAL + Eigen3::Eigen
│   ├── vdc_pipeline
│   └── vdc-meshdist
├── vdc_pipeline ── vdc_geometry
└── vdc_io ── Teem::Teem

vdc-del ── vdc_cli + vdc_pipeline + vdc_io

vdc_cgal_mesher ── vdc_core + CGAL::CGAL       (optional)
vdc-cgal-mesher ── vdc_cgal_mesher + vdc_io    (optional)

vdc_hgen_adapter ── vdc_pipeline + external HGen headers    (optional)
vdc-hgen-experiment ── vdc_hgen_adapter + vdc_io            (optional)
```

`vdc_core` owns public values, diagnostics, scalar-grid storage, and run-owned metrics.
`vdc_geometry` owns reusable CGAL-backed predicates and the Eigen-backed Hermite QEF numerical
kernel. `vdc_pipeline` owns extraction algorithms and depends on CGAL through `vdc_geometry` and its
private Delaunay implementation. `vdc_io` is the only target that links Teem. `vdc_cli` converts the
generated command-line registry into
`ExtractionOptions`. The two applications contain presentation, filesystem, and process-exit
policy. The optional experimental mesher has a dependency-neutral internal contract and keeps its
CGAL Mesh_3 implementation behind the `vdc_cgal_mesher` target.

The optional HGen adapter is enabled only with `VDC_BUILD_HGEN_EXPERIMENTS=ON` and an external
`HGEN_ROOT`. It generates scalar grids in memory and implements `HermiteNormalSource` without
exposing HGen types to the pipeline. Its driver and tests are not installed or built by default.

Setting `VDC_BUILD_EXTRACTOR=OFF`, `VDC_BUILD_CGAL_MESHER=OFF`, and
`VDC_BUILD_HGEN_EXPERIMENTS=OFF` omits Teem discovery, `vdc_io`, and `vdc-del`; `vdc_cli`,
`vdc-meshdist`, and Teem-independent tests remain buildable. Enabling either experimental tool
creates `vdc_io` for the shared NRRD reader and OFF writer without necessarily building `vdc-del`.

## Source ownership

| Path | Responsibility |
|---|---|
| `include/vdc/` | Public value types, options, `Result`, diagnostics, mesh/grid APIs |
| `src/app/` | CLI application boundary and process presentation |
| `src/cli/` | One option registry, parsing, validation, and help generation |
| `src/core/` | Diagnostics, metrics, and internal compatibility utilities |
| `src/grid/` | `ScalarGrid` implementation |
| `src/processing/vdc_grid.*` | Internal interpolation, supersampling, active-cube, and boundary operations |
| `src/delaunay/` | Strong IDs, deterministic site canonicalization, and Delaunay metadata |
| `src/geometry/` | Production triangle-intersection predicate and Hermite QEF numerical kernel |
| `src/cycles/` | Explicit cycle topology, positioning, resolution, and validation |
| `src/processing/` | Extraction orchestration and adapters around the stabilized algorithm kernels |
| `src/mesh/` | Complete mesh construction and the single index-to-physical transform |
| `src/io/` | Validated atomic OFF/PLY writers and Teem-backed NRRD reader |
| `src/vdc_debug.*` | Run-scoped trace and compatibility dump support under `vdc::debug` |
| `src/tools/` | Standalone `vdc-meshdist` application |
| `tools/cgal_mesher/` | Opt-in CGAL Mesh_3 comparison library, application, and focused documentation |
| `tools/hgen_experiment/` | Opt-in external-HGen adapter and paired centroid/Hermite driver |
| `tests/` | Unit, integration, fixtures, and characterization support |
| `scripts/` | Regression and benchmark automation |

Some stabilized kernels retain `vdc_*` filenames while their responsibilities are extracted. File
names are not API boundaries; target ownership and the public/internal include boundary are. This
table is the reference layout and file placement is not a gate; see
[ADR 0005](decisions/0005-source-layout.md).

## Public boundary

The reusable extraction entry point is:

```cpp
vdc::Result<vdc::ExtractionResult> vdc::extract_isosurface(
    const vdc::ScalarGrid& grid,
    const vdc::ExtractionOptions& options,
    vdc::DiagnosticSink* diagnostics = nullptr);
```

Callers with analytic Hermite normals use the additive input form:

```cpp
vdc::ExtractionInput input{grid, &normal_source};
auto result = vdc::extract_isosurface(input, options, diagnostics);
```

`HermiteNormalSource` receives an index-space edge-intersection point and returns a normal in the
same coordinate system. The original overload supplies no normal source and retains centroid
placement by default.

`ExtractionResult` returns a dependency-neutral `Mesh`, `PipelineStats`, and diagnostics. Public
mesh indices are 64-bit. `ScalarGrid` owns one contiguous `float` buffer plus a shape and diagonal
origin/spacing transform. Public APIs expose neither CGAL nor Teem types.

The NRRD reader and mesh writers are separate source-level APIs. The CLI reads a grid, invokes the
pipeline, and writes the result; the extraction function itself does not choose paths, formats, or
console text. Compatibility-only trace and progress controls are kept in a private extraction
context used by the application and tests.

## Extraction data flow

1. `read_nrrd` validates a three-dimensional `float`, `uchar`, or `ushort` volume and constructs one
   `ScalarGrid`.
2. The pipeline validates options, narrows the isovalue once to preserve historical `float`
   classification, optionally supersamples, and clamps a crossing boundary shell.
3. Active cubes are found. Legacy separation or physical-distance maximal separation selects sites.
   The normal centroid sample remains the default; an explicit Hermite mode may instead query
   normals at cube-edge crossings and place both the site and its sample with a bounded QEF solve.
4. Exact duplicate candidates are canonicalized before CGAL constructs the Delaunay triangulation;
   dummy boundary sites bound relevant Voronoi regions.
5. Optional facet-angle refinement inserts deterministic candidates subject to budgets.
6. Finite Delaunay cells are classified at their circumcenters. Sign-changing facets are marked
   exactly once from the positive side.
7. Incident marked facets are paired and assembled into an explicit per-vertex `CycleTopology`.
   The optional repair pass updates that topology without storing assignments in CGAL handles.
8. One position is computed for each cycle. Multi-cycle resolution applies the selected deterministic
   separation, foldover, and move-cap policies and reports unresolved geometric cases.
9. Mesh generation requires a position and assignment for every marked-facet corner and emits one
   triangle per marked facet. Missing or inconsistent state is an error, never partial output.
10. The completed index-space mesh is transformed to physical coordinates exactly once. The writer
    validates it again and atomically replaces the destination.

The detailed algorithm and its invariants are in [algorithm/overview.md](algorithm/overview.md).

## State, diagnostics, and failures

All mutable metrics, diagnostic collectors, debug sinks, and trace configuration belong to one run.
Lower layers return `Result<T>` or diagnostics; they do not call `exit()` and do not own console
presentation. The application renders errors and maps success/failure to process status.

Diagnostics are ordered, structured records with severity, stable code, message, and context.
Warnings such as missing NRRD spacing or a coordinate-collapsed triangle do not silently change into
fatal errors. Structural invalidity—bad input, conflicting sites, invalid topology, incomplete mesh,
or failed output—returns an error. See [ADR 0004](decisions/0004-failure-policy.md).

## Architecture invariants

- The scalar field has one owner; adapters reference it rather than copying it.
- Algorithm geometry is in index space until one final physical transform.
- The cell-sign tie convention is `scalar >= isovalue` means positive.
- Exact site identity is canonicalized before triangulation and never recovered through a lossy point
  map.
- Cycle IDs are dense and owner-local; every marked facet corner has exactly one explicit assignment.
- Every marked facet emits exactly one triangle or extraction fails.
- Production validation and debug reporting consume the same topology and mesh state.
- Teem is isolated to NRRD implementation; public values are CGAL/Teem-free.
- Lower layers have no mutable global debug state, process exits, or console-output policy.
