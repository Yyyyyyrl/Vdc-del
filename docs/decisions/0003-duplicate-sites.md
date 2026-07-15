# ADR 0003: Duplicate Delaunay-site policy

- Status: Accepted
- Date: 2026-07-15

## Context

CGAL may merge coincident insertion points. Recovering metadata afterward through a point-to-index map
made identity depend on insertion and overwrite order, while approximate point keys could merge
distinct sites. Surface, dummy, and refinement candidates need deterministic collision semantics.

## Decision

Canonicalize all initial candidates before triangulation using exact CGAL point ordering/equality.
No epsilon, decimal serialization, or nearest-neighbor identity is used.

- The first occurrence of a unique point fixes canonical order and dense ID.
- Compatible equal real candidates merge. Compatibility requires equal site kind and exactly equal
  optional isosurface-sample metadata.
- Conflicting equal real candidates fail with `DuplicateSiteConflict` and both source orders.
- A real/dummy collision keeps real metadata. If the real candidate arrives second, it replaces the
  dummy metadata without moving the canonical entry.
- Equal dummy candidates merge; dummy candidates may not carry an isosurface sample.
- A refinement candidate coincident with an existing real site is a no-op. One coincident with a
  dummy upgrades that site to refined metadata.
- Merge and collision counts are run-owned statistics.

## Consequences

Delaunay identity no longer depends on a lossy reverse point map or CGAL's duplicate-retention detail.
Exact equality avoids collapsing nearby sites, at the cost of treating numerically near-equal
candidates as distinct. Conflicting upstream metadata becomes a localized explicit failure instead
of silently selecting a winner.

Any future tolerance-based deduplication is an algorithm change, not an implementation detail, and
needs a new ADR plus registered geometry tolerances.
