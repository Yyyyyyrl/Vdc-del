//! @file vdc_func.h
//! @brief Delaunay triangulation construction functions for vdc-del.
//!
//! This is a simplified version that only includes functions needed for
//! the Delaunay-based isosurface extraction algorithm.

#ifndef VDC_PROCESSING_VDC_FUNC_H
#define VDC_PROCESSING_VDC_FUNC_H

#include "core/vdc_type.h"
#include "delaunay/delaunay_state.h"
#include "processing/vdc_grid.h"
#include "vdc/pipeline_stats.h"
#include "vdc/site_selection_options.h"

namespace vdc {

//! @brief Constructs a Delaunay triangulation from active cube centers and boundary dummy points.
/*!
 * This function builds the Delaunay triangulation that forms the basis for
 * the dual Voronoi diagram. It adds:
 * - Active cube centers as regular vertices
 * - Dummy boundary points from grid facets
 *
 * @param dt The Delaunay triangulation to populate.
 * @param grid The scalar field grid.
 * @param grid_facets Grid facets for generating boundary dummy points.
 * @param site_options Site-selection options controlling dummy-site insertion.
 * @param supersample_factor Supersampling factor used for dummy-site spacing.
 * @param activeCubeCenters Centers of active cubes to be inserted as Delaunay vertices.
 */
vdc::Result<vdc::delaunay::SiteCanonicalizationStats>
construct_delaunay_triangulation(Delaunay &dt, const vdc::ScalarGrid &grid,
                                 const std::vector<std::vector<GridFacets>> &grid_facets,
                                 const vdc::SiteSelectionOptions &site_options,
                                 int supersample_factor, const std::vector<Point> &surface_sites,
                                 const std::vector<Point> &surface_samples,
                                 const vdc::delaunay::DelaunayBuildOptions &build_options = {},
                                 vdc::PipelineMetrics *metrics = nullptr);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_FUNC_H
