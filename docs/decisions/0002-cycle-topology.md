# ADR 0002: Explicit cycle topology

- Status: Accepted
- Date: 2026-07-15

## Context

Surface connectivity around a Delaunay site was historically spread across mutable CGAL metadata and
recomputed by multiple paths. Raw indices could confuse cell, vertex, and cycle identity, and missing
assignments could reach triangle generation. Established single-isovertex cases also contain valid
one- or two-facet components that are not strictly closed rings.

## Decision

- Use strong `VertexId`, `CellId`, and `CycleId` types.
- `CycleId` is dense and local to its owner; `(owner, cycle)` is the complete cycle identity.
- `CycleTopology::cycles_by_vertex` owns deterministic ordered facet membership.
- `CycleTopology::facet_assignments` maps each `(facet, owner vertex slot)` to exactly one
  `(owner, cycle)`.
- Topology walks seed in incident-facet input order and follow the lowest-ranked successor, with input
  order breaking equal-rank ties.
- Every cycle records `Closed`, `Open`, or `Branched`. General validation accepts all three when
  structure and assignment coverage are valid. `require_closed_topology` is the opt-in stronger
  precondition.
- Initial construction, repair, positioning, validation, mesh generation, and debug observers consume
  the same explicit topology. CGAL handle metadata is not the authoritative assignment store.
- Mesh generation requires exactly three assignments per marked facet and exactly one triangle per
  marked facet, otherwise it returns `IncompleteMesh`.

## Consequences

Ownership and completeness can be validated independently of CGAL navigation. Debug and production
paths cannot silently disagree about cycle membership. Owner-local IDs preserve established vertex
ordering. Open/branched states remain observable for compatibility rather than being mislabeled as
closed; callers that can prove a closed-manifold precondition may request strict validation.

Changing seed order, link ranking, or cycle numbering is behaviorally observable and requires
characterization review even when the resulting topology is isomorphic.
