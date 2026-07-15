#ifndef VDC_TOOLS_CGAL_MESHER_H
#define VDC_TOOLS_CGAL_MESHER_H

#include "vdc/mesh.h"
#include "vdc/result.h"
#include "vdc/scalar_grid.h"

namespace vdc::experimental {

//! Quality controls for the optional CGAL Mesh_3 comparison tool.
struct CgalMeshingOptions {
    double isovalue = 0.0;
    double facet_angle_degrees = 20.0;
    double facet_size = 0.6;
    double facet_distance = 0.6;
};

//! Generate only the triangulated boundary of the selected scalar sublevel set.
//!
//! This experimental interface deliberately contains no CGAL types. The
//! virtual one-sample halo closes surfaces that meet the input-grid boundary,
//! and bipolar-edge initial points preserve disconnected trilinear components.
//! Returned vertices remain in the NRRD physical coordinate system.
[[nodiscard]] Result<Mesh> generate_cgal_surface_mesh(const ScalarGrid &grid,
                                                      const CgalMeshingOptions &options);

} // namespace vdc::experimental

#endif // VDC_TOOLS_CGAL_MESHER_H
