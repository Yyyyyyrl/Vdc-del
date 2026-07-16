//! @file cycle_positioning.h
//! @brief Cycle-isovertex positioning and orchestration.

#ifndef VDC_CYCLES_CYCLE_POSITIONING_H
#define VDC_CYCLES_CYCLE_POSITIONING_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_observer.h"
#include "cycles/cycle_resolution_types.h"
#include "cycles/cycle_types.h"
#include "vdc/result.h"
#include "vdc/scalar_grid.h"

#include <utility>
#include <vector>

namespace vdc {

//! Compute the centroid of a cycle's Voronoi-edge/isovalue intersections.
[[nodiscard]] Point compute_centroid_of_voronoi_edge_and_isosurface(
    const Delaunay &dt, const vdc::ScalarGrid &grid, float isovalue, Vertex_handle vertex,
    const std::vector<vdc::cycles::FacetKey> &cycle_facets,
    const std::vector<Cell_handle> &cell_by_index);

//! Return the legacy effective-cell projection radius for a multi-cycle site.
[[nodiscard]] double compute_sphere_radius(Vertex_handle vertex, const Delaunay &dt,
                                           const vdc::ScalarGrid &grid, int sep_split,
                                           int supersample_r);

namespace cycles {

enum class CycleInputValidation {
    Validate,
    AlreadyValidated,
};

//! Compute and validate one position for every cycle in the explicit topology.
[[nodiscard]] vdc::Result<CycleResolutionResult>
compute_cycle_positions(Delaunay &dt, const vdc::ScalarGrid &grid, const CycleTopology &topology,
                        float isovalue, const CycleIsovertexOptions &options,
                        CycleResolutionObserver *observer = nullptr,
                        CycleInputValidation input_validation = CycleInputValidation::Validate);

} // namespace cycles
} // namespace vdc

#endif // VDC_CYCLES_CYCLE_POSITIONING_H
