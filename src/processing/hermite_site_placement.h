#ifndef VDC_PROCESSING_HERMITE_SITE_PLACEMENT_H
#define VDC_PROCESSING_HERMITE_SITE_PLACEMENT_H

#include "processing/vdc_grid.h"
#include "vdc/hermite_data.h"
#include "vdc/result.h"

#include <cstddef>
#include <vector>

namespace vdc {

struct HermiteSitePlacementStats {
    std::size_t qef_attempted = 0;
    std::size_t qef_solved = 0;
    std::size_t ambiguous_fallbacks = 0;
    std::size_t outside_cube = 0;
    std::size_t clamped = 0;
};

struct HermiteSitePlacement {
    std::vector<Point> points;
    HermiteSitePlacementStats stats;
};

//! Count checkerboard-sign facets of one grid cube.
[[nodiscard]] std::size_t count_ambiguous_cube_facets(const ScalarGrid &grid, int i, int j, int k,
                                                      float isovalue);

//! Compute one Hermite-QEF point or explicit centroid fallback per active cube.
[[nodiscard]] Result<HermiteSitePlacement>
compute_hermite_site_placement(const ScalarGrid &grid, const std::vector<Cube> &active_cubes,
                               float isovalue, const HermiteNormalSource &normal_source);

} // namespace vdc

#endif // VDC_PROCESSING_HERMITE_SITE_PLACEMENT_H
