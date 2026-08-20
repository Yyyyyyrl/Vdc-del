# ADR 0006: Optional index-space Hermite QEF site placement

- Status: Accepted
- Date: 2026-08-17

## Context

The default active-cube sample is the centroid of its grid-edge/isovalue intersections. That sample
is robust and deterministic, but it does not use the surface normals required to preserve sharp
features. The research plan requires an optional Hermite-data path that forms tangent planes from
edge intersections and normals, minimizes their quadratic error, and compares the resulting mesh
against the centroid baseline.

`ScalarGrid` deliberately owns only scalar samples. Analytic experimental fields such as HGen can
evaluate normals at arbitrary points, while ordinary NRRD volumes do not necessarily provide such a
source. The extraction API therefore needs a dependency-neutral normal-source boundary rather than
embedding HGen, CGAL, Teem, or a finite-difference policy in the grid type.

CGAL 6.2 contains `cell_position_QEM` under an `Isosurfacing_3/internal` header. That implementation
requires a CGAL domain adapter, is not a stable public interface, and belongs to a separately licensed
package. VDC-del needs a small auditable solver with no CGAL type in its interface.

## Decision

- Centroid placement remains the default and must preserve byte-identical characterization output.
- Hermite placement is opt-in. A future dependency-neutral normal source receives an index-space
  edge-intersection point and returns a normal expressed in the same coordinate system.
- The QEF solver lives in `src/geometry/`, accepts dependency-neutral points and normals, and uses
  Eigen only in its implementation. It does not include or copy CGAL's internal isosurfacing code.
- Every input normal is finite, nonzero, and normalized before it contributes to the QEF. Invalid
  samples fail explicitly; they do not silently select the centroid.
- For normalized normals \(n_i\) and intersection points \(p_i\), the solver accumulates

  \[
  Q = \sum_i n_i n_i^T, \qquad b = \sum_i n_i(n_i^T p_i).
  \]

  With mass point \(m = \frac{1}{k}\sum_i p_i\), it computes

  \[
  x = m + Q^+(b-Qm)
  \]

  using a Jacobi SVD and an absolute singular-value threshold of \(10^{-3}\). The mass-point shift
  retains a local solution for rank-deficient planes instead of pulling unconstrained components to
  the coordinate origin.
- The solver is unconstrained unless its caller supplies an axis-aligned admissible bound. When a
  bound is supplied, the unconstrained solution is projected componentwise into that bound and the
  result reports that adjustment. Site placement will use a cube expanded by one grid-cell width,
  allowing a sharp point outside its source cube without allowing an unbounded displacement.
- A cube with zero or one ambiguous grid facet may use Hermite QEF. More than one ambiguous facet
  selects the established centroid because one QEF point cannot represent multiple local features;
  that fallback is explicit and counted.
- A solved Hermite point becomes both the Delaunay site and its `isosurface_sample`. Cycle topology,
  facet assignments, multi-cycle resolution, and mesh construction remain unchanged.
- Initial integration rejects combinations whose coordinate or ownership semantics are not yet
  defined: maximal separation, supersampling, and refinement. Supporting one requires a separate
  decision and tests; no combination silently changes its meaning.

## Consequences

The numerical kernel can be tested independently with planes, lines, corners, invalid normals, rank
deficiency, and bounds. HGen remains an optional external experiment adapter and is not copied into
the MIT-licensed source tree. Public APIs remain free of CGAL and Teem types.

Hermite mode adds one small SVD per eligible active cube and an Eigen build dependency for the
geometry target. Existing centroid runs execute neither the solver nor a normal callback. The opt-in
HGen adapter builds only from an external `HGEN_ROOT`, keeps HGen types behind a private implementation,
and is not installed. Its external template warnings are suppressed only on the adapter target;
VDC-del targets retain the normal warnings-as-errors policy. Default meshes remain byte-identical,
and focused tests prove that Hermite positions survive Delaunay metadata into single-cycle
positioning.
