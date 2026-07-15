# Cycles, positioning, and mesh construction

## Why cycles exist

One Delaunay site corresponds to one dual Voronoi region, but the isosurface can pass through that
region in multiple disconnected components. Mapping every incident marked facet to one output vertex
would join those components. VDC-del therefore identifies local facet components and emits one
isovertex per component.

## Pairing marked facets

For a Delaunay edge `(u, v)`, incident Delaunay facets form a circular ring. The marked facets in
that ring must be paired to express which surface triangles meet across the eventual output edge.
Two marked facets are unambiguous. Four or more require a pairing rule.

The default rule chooses consecutive pairings that separate negative cell sectors. The optional
pairing decider evaluates the trilinear scalar at the centroid of the dual Voronoi polygon and seeds
the alternate separate-positive pairing when indicated. The modify-cycles repair pass then repairs
remaining non-manifold configurations; for that reason the command line rejects pairing-decider plus
disabled repair.

Each pairing becomes an ordered facet link for both endpoint owners. Link rank and input order make
ambiguous walks deterministic.

## Explicit topology

For each active owner, topology construction walks the lowest-rank successor starting from incident
facets in input order. It assigns dense owner-local `CycleId` values and records ordered facet
membership. A walk is:

- `Closed` when it returns to its seed without branching;
- `Open` when it terminates or enters an already assigned component;
- `Branched` when input or output degree is greater than one along the walk.

The topology also owns a separate mapping from every marked-facet vertex slot to a
`CycleAssignment{owner, cycle}`. Validation proves IDs are valid and dense, facets do not repeat for
an owner, assignments reference containing cycles, and cycle facets and assignments are one-to-one.
Strict validation can additionally require every cycle to be closed. The normal extraction path
accepts structurally valid open/branched topology to preserve established single-isovertex cases.

## Repair and recomputation

Cycle repair changes edge pairings and recomputes the same explicit topology; it does not maintain a
second implicit representation. Repair budgets and outcomes are explicit. Exhausting a repair budget
without convergence is observed in diagnostics/statistics under the current compatibility policy,
while malformed topology returns an error.

## Positions and local resolution

A cycle's preferred position is computed from isovalue crossings on its dual Voronoi edges. One
cycle can use the direct centroid projection. Multiple cycles at one owner create interacting local
fans, so resolution proceeds from an immutable positioning plan and records a position for every
`CycleAssignment`.

The resolver can test reflection candidates or derive a separating direction from the incident facet
normals. Optional foldover handling stabilizes within-cycle fans. Move-cap bounds displacement; its
strict default requires the configured tetrahedron-preservation/orientation conditions. Pairwise and
stabilization attempts are bounded and deterministic.

Debug traces receive phase snapshots through an observer. They do not run a parallel resolver, which
keeps debug and production predicates identical.

## Triangle emission

Mesh generation first validates active owner IDs, cycles, positions, and assignment cardinality.
Vertices are emitted in deterministic owner/cycle order. For each marked facet, its three
facet-vertex keys must resolve to three valid, distinct mesh indices whose cycles contain that facet.
The marked facet then emits one oriented triangle.

The aggregate checks require three assignments per marked facet and exactly one triangle per marked
facet. Any missing or contradictory state returns `IncompleteMesh`; no partial mesh is returned.
Coordinate-equal corners with distinct indices remain representable but generate a collapsed-triangle
warning.

Only after successful construction is the diagonal `GridTransform` applied to all vertices. Writers
revalidate finite coordinates and indices before atomic output.
