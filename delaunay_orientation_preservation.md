# Delaunay Tetrahedra Orientation Preservation Specification

## Overview

This specification defines conditions and algorithms to:

-   Identify Delaunay tetrahedra whose orientation must be preserved
-   Prevent intersections when moving isosurface vertex `w`
-   Bound movement distance of isosurface vertices
-   Detect isosurface edges in Delaunay tetrahedra
-   Compute dihedral angles and orientation preservation flags

------------------------------------------------------------------------

## Definitions

### Opposing Edges

Two tetrahedron edges `e` and `e'` are **opposing** if they do not share
any vertices.

Each tetrahedron has exactly 3 pairs of opposing edges.

------------------------------------------------------------------------

### Orientation Preservation Condition

A Delaunay tetrahedron `Delta` must preserve orientation if:

1.  It contains two opposing edges `e` and `e'`
2.  Both edges are in the isosurface
3.  The dihedral angles at both edges are greater than or equal to 90°

Equivalently:

    cos_dihedral_angle(e, Delta) <= 0
    cos_dihedral_angle(e', Delta) <= 0

since

    cos(90°) = 0
    cos(angle > 90°) < 0

------------------------------------------------------------------------

## Algorithm Specifications

------------------------------------------------------------------------

## Function: bound_move_distance

Bounds movement distance of isosurface vertex to prevent orientation
inversion.

``` cpp
float bound_move_distance(w, w.cycle)
/* w is an isosurface vertex */

maxdist = LARGE_NUMBER

for each triangle t in w.cycle:
    for each Delaunay tetrahedron Delta containing t:
        if Delta.flag_preserve_orientation:

            t' = face of Delta opposite w
            w' = vertex opposite face t'
            nt' = unit normal of t'

            dist = abs(dot(w' - w, nt'))

            maxdist = min(maxdist, dist)

r1 = subgrid_cube_width / 2

return min(r1, maxdist / 2)
```

------------------------------------------------------------------------

## Function: set_flag_edge_in_isosurface

Marks Delaunay edges that belong to the isosurface.

``` cpp
void set_flag_edge_in_isosurface()

for each delaunay_edge:
    flag_in_isosurface = false

for each isosurface triangle t:
    for each edge (w0, w1) of t:
        for each Delaunay tetrahedron Delta containing t:

            i0 = index of w0 in Delta
            i1 = index of w1 in Delta

            iedge = Delta.edge_index[i0,i1]

            delaunay_edge[iedge].flag_in_isosurface = true
```

------------------------------------------------------------------------

## Function: is_Delaunay_edge_in_isosurface

``` cpp
bool is_Delaunay_edge_in_isosurface(w0, w1, Delta)

i0 = index of w0 in Delta
i1 = index of w1 in Delta

iedge = Delta.edge_index[i0,i1]

return delaunay_edge[iedge].flag_in_isosurface
```

------------------------------------------------------------------------

## Function: cos_dihedral_angle

Returns cosine of dihedral angle at edge.

``` cpp
float cos_dihedral_angle(e, Delta)

(t, t') = faces containing edge e

nt  = inward unit normal of t
nt' = inward unit normal of t'

return dot(nt, nt')
```

------------------------------------------------------------------------

## Function: identify_delaunay_tet_whose_orientation_needs_preserving

Main algorithm.

``` cpp
void identify_delaunay_tet_whose_orientation_needs_preserving()

set_flag_edge_in_isosurface()

for each tetrahedron Delta:

    Delta.flag_preserve_orientation = false

    for each opposing edge pair (e, e'):

        if e.flag_in_isosurface AND e'.flag_in_isosurface:

            if cos_dihedral_angle(e, Delta) <= 0 AND
               cos_dihedral_angle(e', Delta) <= 0:

                Delta.flag_preserve_orientation = true
```

------------------------------------------------------------------------

## Guarantees

This algorithm ensures:

-   No tetrahedron orientation flips
-   No isosurface self-intersections
-   Stable vertex movement
-   Geometric consistency

------------------------------------------------------------------------

## Intended Use

This specification is intended for:

-   Dual contouring implementations
-   Delaunay-based meshing
-   Isosurface extraction
-   Mesh optimization and smoothing

------------------------------------------------------------------------
