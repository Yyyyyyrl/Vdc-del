#ifndef VDC_REFINEMENT_OPTIONS_H
#define VDC_REFINEMENT_OPTIONS_H

#include <cstddef>

namespace vdc {

struct RefinementOptions {
    bool enabled = false;
    bool minimum_angle_enabled = false;
    bool maximum_angle_enabled = false;
    double minimum_surface_angle_degrees = 20.0;
    double maximum_surface_angle_degrees = -1.0;
    int insertion_resolution = 3;
    std::size_t maximum_iterations = 10;
    std::size_t maximum_insertions_per_iteration = 500;
};

} // namespace vdc

#endif // VDC_REFINEMENT_OPTIONS_H
