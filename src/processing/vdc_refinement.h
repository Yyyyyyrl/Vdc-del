//! @file vdc_refinement.h
//! @brief Facet-centric Delaunay refinement to improve small angles near the isosurface.

#ifndef VDC_PROCESSING_VDC_REFINEMENT_H
#define VDC_PROCESSING_VDC_REFINEMENT_H

#include "processing/vdc_grid.h"
#include "vdc/refinement_options.h"

namespace vdc {

//! @brief Statistics reported by the refinement pass.
struct RefinementStats {
    int iterations_run = 0;               //!< Number of refinement iterations executed.
    std::size_t candidate_facets = 0;     //!< Facets matching angle criteria.
    std::size_t bipolar_facets = 0;       //!< Those whose dual Voronoi edge is bipolar.
    std::size_t inserted_points = 0;      //!< Points actually inserted into the Delaunay.
    std::size_t merged_points = 0;        //!< Exact candidates merged before or during insertion.
    std::size_t duplicate_candidates = 0; //!< Repeated candidates within one refinement pass.
    std::size_t dummy_collisions = 0;     //!< Dummy sites upgraded to refined sites.
};

//! @brief Refine poorly shaped Delaunay facets before extraction.
/*!
 * Performs a Delaunay refinement pass before isosurface extraction:
 * scans finite Delaunay facets, checks their corner angles using per-site
 * isosurface sample points as a proxy for the eventual isosurface triangles,
 * and for facets whose dual Voronoi edge is bipolar with respect to the target
 * isovalue inserts new Delaunay sites at the circumsphere centers (cell
 * circumcenters) of the two tetrahedra incident to that facet.
 *
 * Refinement triggers when the minimum corner angle drops below the configured
 * threshold or the maximum corner angle exceeds the user-provided limit.
 *
 * @param dt Delaunay triangulation to refine (modified in place).
 * @param grid Scalar grid used for value interpolation.
 * @param active_cubes Active cubes detected for the current isovalue.
 * @param isovalue Scalar classification threshold (float semantics).
 * @param options Refinement thresholds and iteration budgets.
 * @return Collected refinement statistics.
 */
vdc::Result<RefinementStats> refine_delaunay(Delaunay &dt, const vdc::ScalarGrid &grid,
                                             const std::vector<Cube> &active_cubes, float isovalue,
                                             const vdc::RefinementOptions &options);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_REFINEMENT_H
