# ADR 0001: Coordinate spaces and scalar classification

- Status: Accepted
- Date: 2026-07-15

## Context

The historical algorithm mixed unit grid coordinates, NRRD spacing, and output coordinates. Applying
spacing at more than one stage changes geometric predicates and can transform output twice; ignoring
origin produces misplaced meshes. The public `GridTransform` can represent only an origin and
positive per-axis spacing, not a general affine transform.

Classification also needs one convention at coordinate-sensitive boundaries. Equality with the
isovalue occurs in generated and real data and must not choose different signs in different modules.

## Decision

- `ScalarGrid` stores one contiguous `float` scalar buffer, `GridShape`, and `GridTransform`.
- Extraction geometry, interpolation locations, Delaunay sites, cycle positions, and mesh construction
  use unit-spaced grid-index coordinates.
- The reader preserves a finite origin and positive axis-aligned spacing. Missing spacing becomes 1.0
  with a warning. Rotated, sheared, permuted, reflected, partially missing, or nonfinite directions
  are rejected because they cannot be represented faithfully.
- Legacy spacing precision is retained by narrowing read spacing through `float`; widening that
  precision requires a registered behavior change.
- Physical coordinates are `origin + index * spacing` per axis and are applied to the complete mesh
  exactly once, immediately before returning the extraction result.
- Physical-coordinate CLI regions and Delaunay-output bounds are converted only at their declared
  boundary; their units must be stated in the option registry.
- The public isovalue is narrowed once to finite `float` range for historical classification.
  `scalar >= isovalue` is positive; equality is always positive.

## Consequences

Zero-origin/unit-spacing outputs retain historical bytes. Supported nonzero origin and nonuniform
spacing produce correctly located output without perturbing internal predicates. General NRRD affine
directions fail explicitly rather than being approximated. Any future affine-grid support requires a
new transform type and review of every physical-distance option.

Tests pin index/physical round trips, nonzero origin, nonuniform spacing, transform rejection,
single-application output, and exact-isovalue ties.
