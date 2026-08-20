# Site selection and Delaunay state

This document expands the site-selection and identity rules summarized in
[the algorithm overview](overview.md).

## Candidate sources

The standard path finds active cubes from bipolar grid edges and computes a surface sample for each
cube. Site placement uses that sample by default and can explicitly use the cube center. Legacy
separation filters the active-cube list in a refined index grid. Maximal separation instead enumerates
surface/grid-edge samples and greedily accepts a maximal set subject to physical-distance thresholds.

An opt-in reusable-API path accepts a dependency-neutral `HermiteNormalSource`. For each eligible
active cube it visits the established twelve grid edges in fixed order, queries one index-space normal
at every bipolar-edge intersection, and solves the mass-point-shifted QEF from those point/normal
pairs. The solution is projected only when it leaves the cube expanded by one cell in every axis. It
becomes both the surface site and its `isosurface_sample`, so single-cycle positioning retains the QEF
result. Cubes with more than one checkerboard-sign facet use their precomputed centroid without
querying the normal source. Invalid or missing normals fail explicitly.

The initial Hermite mode rejects maximal separation, supersampling, and refinement because those
paths do not yet preserve the required cube ownership or normal-query coordinate contract. Legacy
cube separation remains supported.

The opt-in adapter under `tools/hgen_experiment/` constructs HGen sphere, cube, or two-cube fields,
uses HGen's x-fast scalar-grid generation directly in memory, and forwards arbitrary crossing-point
normal queries through this API. The paired driver runs the same field once with centroid placement
and once with Hermite placement; HGen is an external read-only dependency and is absent from default
VDC-del binaries.

Maximal-separation ordering is part of determinism:

1. boundary candidates are considered first;
2. remaining candidates follow deterministic generation order;
3. a candidate is accepted only when it meets the applicable distance from all selected sites;
4. region overrides are tested in command-line order and the last matching physical box wins.

The two separation modes cannot be combined. Regional thresholds require maximal separation.

Dummy candidates are construction aids outside flagged grid-boundary facets. They do not carry an
isosurface sample and never become output vertices merely because they are dummy sites.

## Canonicalization before CGAL

Candidate identity is established before insertion. A sorted exact-point map groups candidates whose
three coordinates compare exactly equal. No epsilon or rounded string key is used. The first unique
point determines canonical order and therefore its dense `VertexId`.

For equal points:

| Existing candidate | Incoming candidate | Outcome |
|---|---|---|
| compatible real | compatible real | merge, preserving the first canonical entry |
| real | conflicting real | fail with `DuplicateSiteConflict` |
| real | dummy | preserve the real candidate |
| dummy | real | replace metadata with the real candidate while preserving canonical order |
| dummy | dummy | merge |

“Real” means surface or refined. Compatible real candidates have the same kind and exactly equal
optional isosurface-sample coordinates. This prevents metadata from depending on whichever duplicate
CGAL happens to retain.

During later refinement, a candidate that hits an existing real site preserves the existing site. A
candidate that hits a dummy upgrades it to refined metadata. The policy is centralized in
`src/delaunay/delaunay_state.*` and recorded by
[ADR 0003](../decisions/0003-duplicate-sites.md).

## Strong identity and metadata

Canonical sites receive dense strong `VertexId` values. Finite cells receive strong `CellId` values.
Vertex metadata records site kind and an optional dependency-neutral surface sample. Cell metadata
records the circumcenter, scalar, sign, and four marked-facet flags. Cycle IDs are a separate strong
type and cannot be accidentally interchanged with vertex or cell IDs.

CGAL handles remain useful navigation objects inside the pipeline, but they are not serialized public
identity. Debug and mesh code resolve through explicit IDs and topology assignments.

## Refinement

Facet-centric refinement is opt-in. Minimum-angle and maximum-angle triggers can be enabled
independently; explicit angle options enable refinement. Each pass gathers qualifying candidates,
canonicalizes collisions through the refinement merge rule, and stops at either convergence, the
maximum number of passes, or the maximum insertions for one pass. Budget values are options rather
than hidden constants and are reported in run statistics/progress.

Refinement changes triangulation state, so cell IDs and derived facet keys are rebuilt in one
deterministic phase before topology construction.
