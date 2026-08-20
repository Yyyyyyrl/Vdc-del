# Algorithm overview

This directory is the authoritative description of the implemented VDC-del algorithm. Historical
root notes and the local paper draft record the design's evolution; where they differ from this
document, the implementation and the decisions linked below take precedence.

## Problem and dual construction

Given a regular three-dimensional scalar grid and isovalue \(\sigma\), VDC-del constructs a triangle
mesh approximating the level set \(f^{-1}(\sigma)\). A selected sample in each active grid region
becomes a Delaunay site. Finite Delaunay tetrahedron circumcenters are vertices of the dual Voronoi
diagram. A Delaunay facet whose two incident circumcenters have opposite scalar classifications is
dual to a bipolar Voronoi edge and contributes one output triangle.

The algorithm uses a dual-contouring connectivity idea: an active Delaunay site may own more than one
output isovertex when multiple disconnected surface components pass through its Voronoi region.
Explicit cycles of incident marked facets identify those components.

## Scalar and sign conventions

Input samples are stored as `float`. The public option carries a `double` isovalue, but extraction
requires it to be finite and representable as `float`, then narrows it once at the pipeline boundary.
All downstream classification uses that value.

A sample or Delaunay-cell circumcenter is **positive** when its scalar is greater than or equal to the
isovalue; ties are positive. A bipolar edge has one value below the isovalue and the other greater
than or equal to it. A marked Delaunay facet is stored once, on its positive incident cell, which
provides the output orientation convention.

Internal algorithm coordinates are unit-spaced grid-index coordinates. NRRD origin and positive
axis-aligned spacing are applied to the completed mesh exactly once. See
[ADR 0001](../decisions/0001-coordinate-spaces.md).

## Pipeline

### 1. Prepare the grid

The reader accepts three-dimensional `float`, `uchar`, and `ushort` NRRD/NHDR scalar data. Missing
spacing becomes unit spacing with a diagnostic. Rotated, sheared, permuted, reflected, nonfinite, or
otherwise non-diagonal transforms are rejected because `GridTransform` deliberately represents only
an origin plus positive per-axis spacing.

Optional supersampling interpolates a denser internal grid. If the original boundary straddles the
isovalue, a private copy is made when necessary and the boundary shell is clamped to the minimum
scalar value, preserving the established closed-surface behavior.

### 2. Select Delaunay sites

An active cube contains a bipolar grid edge. The default site is the centroid of its edge/isovalue
crossings; grid-center placement is available as an explicit mode. Reusable API callers may instead
supply index-space Hermite normals at those crossings. The Hermite mode minimizes the tangent-plane
QEF with a mass-point-shifted SVD, allows the solution within a one-cell-expanded cube, and stores the
same point as both the Delaunay site and isosurface sample. A cube with more than one checkerboard
facet explicitly falls back to its centroid. The implementation offers two mutually exclusive
reduction schemes:

- legacy refined-subcube separation, retained for compatibility;
- greedy maximal separation of crossing samples in physical-distance units, with boundary candidates
  first, optional virtual subdivision, and repeatable physical-coordinate region overrides. The last
  matching region controls the distance.

Multi-isovertex extraction also adds deterministic dummy sites outside relevant boundary facets to
bound the dual structure. Site candidates are canonicalized by exact point equality before CGAL sees
them. The full collision policy is [ADR 0003](../decisions/0003-duplicate-sites.md).

### 3. Build and optionally refine the Delaunay triangulation

Canonical sites receive stable strong vertex IDs. CGAL builds the three-dimensional Delaunay
triangulation and cells receive stable IDs. Optional refinement inspects surface-facet angles and
inserts circumcenter-derived candidates until the configured iteration or per-iteration insertion
budget is exhausted. A refinement candidate coincident with a real site is a no-op; one coincident
with a dummy site upgrades the dummy metadata.

### 4. Classify cells and mark facets

For every finite tetrahedron, the algorithm computes its circumcenter, trilinearly interpolates the
grid there, and records the sign. The optional small-dihedral pass may flip qualifying interior cell
signs according to its configured threshold. It skips cells with infinite or dummy vertices.

Each finite facet separating a positive cell from a negative cell is marked once on the positive
cell. The three incident Delaunay vertices become active. These marked facets are the complete set
that mesh generation must cover.

### 5. Construct and repair cycle topology

Around each Delaunay edge, incident facets have a circular order. Marked facets in this ring are
paired to express surface adjacency. The default initial rule separates negative sectors. The
pairing-decider mode samples the scalar at the dual polygon centroid to choose an ambiguous pairing;
the repair pass must remain enabled in that mode.

For each active Delaunay vertex, deterministic walks through the facet pairings produce zero or more
owner-local cycles. A cycle records ordered facet membership and whether the walk is closed, open, or
branched. `CycleTopology` separately maps every `(facet, vertex slot)` to exactly one
`(owner, cycle)` assignment. The repair pass operates on this explicit representation and reports its
convergence; it does not make CGAL metadata the source of truth.

Open and branched states are represented because established single-isovertex behavior can produce
them. Structural assignment validity is always required, while strict closed-only validation is an
available stronger policy. See [ADR 0002](../decisions/0002-cycle-topology.md).

### 6. Position and resolve cycle isovertices

Each cycle receives one position based on its dual Voronoi-edge/isovalue crossings. A single cycle
uses its normal centroid-style position. For multiple cycles at one site, the positioning stage
builds a deterministic plan and the resolution stage attempts to separate the local surface fans.

Depending on options, the resolution sequence uses reflection candidates or a separation direction
derived from facet normals, optional within-cycle foldover stabilization, and a deterministic move
cap. Strict tetrahedron-preservation gating is the default. Pairwise and stabilization passes have
explicit run-local budgets. A debug observer may record each pass, but production and trace paths use
the same computations.

Failure to find a better geometric placement is currently a structured warning and statistic, with
the compatibility position retained. Invalid inputs, missing positions, or inconsistent topology are
fatal. This distinction is recorded in [ADR 0004](../decisions/0004-failure-policy.md).

### 7. Generate and transform the mesh

Mesh vertices are emitted in deterministic owner/cycle order. Every marked facet looks up one cycle
assignment for each of its three Delaunay vertices, then uses the corresponding three mesh indices.
Facet parity and the positive-cell convention determine triangle orientation.

Generation fails if an owner, cycle, assignment, position, or index is missing or inconsistent, if a
triangle repeats an index, or if aggregate counts disagree. Distinct indices with identical
coordinates are retained for compatibility but produce a quality diagnostic. The invariant is:

```text
mesh triangle count == marked facet count
facet assignment count == 3 * marked facet count
```

After complete index-space validation, origin and spacing transform every vertex once. OFF/PLY output
is validated and written through a temporary sibling file followed by atomic replacement; a failed
write does not leave a partial destination.

## Determinism and observability

Candidate source order, exact canonicalization, dense IDs, input facet order, ranked pairing links,
and stable cycle ordering are deliberately observable. Changes to these choices can reorder vertices
or triangles even when geometry is equivalent, so code-motion packages require byte-identical mesh
regressions.

`PipelineStats` records phase timing and structural counts without global state. Diagnostic and debug
sinks are supplied per run. Compatibility dumps, traces, and `-out_delv` views are observers of the
same authoritative state rather than alternate algorithm implementations.

## Further detail

- [Site selection and Delaunay state](site-selection-and-delaunay.md)
- [Cycles, positioning, and mesh construction](cycles-and-mesh.md)
- [Architecture](../architecture.md)
- [Design decision index](../decisions/README.md)
- [Behavior-change register](../intended_changes.md)
