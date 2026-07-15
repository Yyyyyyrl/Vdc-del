//! @file vdc_site_select.h
//! @brief Maximal-separation site selection for Delaunay vertices.
//! @details Selects Delaunay sites directly on the isosurface: computes
//! isosurface/grid-edge intersection points (optionally on a virtually
//! subdivided grid) and greedily keeps a maximal set of points such that
//! no two selected points are closer than a Euclidean separation distance.
//! Points on grid-boundary facets are selected first so the isosurface
//! fits cleanly against the grid boundary.

#ifndef VDC_PROCESSING_VDC_SITE_SELECT_H
#define VDC_PROCESSING_VDC_SITE_SELECT_H

#include "core/vdc_type.h"
#include "processing/vdc_grid.h"

#include <cstddef>
#include <vector>

namespace vdc {

//! @brief Counters describing one site-selection run.
struct SiteSelectionStats {
    std::size_t bipolar_edges = 0;     //!< Bipolar (sub)edges examined.
    std::size_t accepted = 0;          //!< Total accepted sites.
    std::size_t boundary_accepted = 0; //!< Sites accepted during the boundary-facet pass.
};

//! @brief Axis-aligned box (physical coordinates) with its own separation distance.
/*!
 * Inside the box the separation distance overrides the global one; the last
 * matching region wins. The acceptance threshold between two candidate points
 * is the smaller of their local separation values, so fine regions blend into
 * coarse ones at region boundaries (multi-resolution generation).
 */
struct SepRegion {
    double min_coord[3];
    double max_coord[3];
    double sep_dist;
};

//! @brief Select Delaunay sites as a maximal sep_dist-separated set of isosurface points.
/*!
 * Two passes over the active cubes, matching the revised selection algorithm:
 *  1. Boundary pass: for each active cube touching the grid boundary, compute
 *     isosurface intersections on the bipolar (sub)edges of its boundary facets.
 *  2. Interior pass: for each active cube, compute intersections on the bipolar
 *     (sub)edges owned by the cube (the three outgoing edges of each subdivision
 *     vertex not on a max face), so every grid (sub)edge is examined once.
 * A candidate is accepted iff every previously accepted point lies at distance
 * >= sep_dist. Proximity queries use a sparse bucket grid keyed by grid cell,
 * allocated on demand.
 *
 * @param grid Scalar grid (unit internal spacing; sep_dist is in physical
 *             units, which equal grid units on unit-spacing volumes)
 * @param activeCubes Active cubes from find_active_cubes (scan order preserved)
 * @param isovalue Target isovalue
 * @param sep_dist Minimum Euclidean distance between selected sites (> 0)
 * @param subdiv Number of virtual splits per cube axis (0 = grid edges only)
 * @param regions Optional boxes with local separation overrides (multi-resolution)
 * @param stats Optional output counters
 * @return Selected sites (boundary-pass points first)
 */
std::vector<Point> select_sites_max_sep(const vdc::ScalarGrid &grid,
                                        const std::vector<Cube> &activeCubes, float isovalue,
                                        double sep_dist, int subdiv,
                                        const std::vector<SepRegion> &regions = {},
                                        SiteSelectionStats *stats = nullptr);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_SITE_SELECT_H
