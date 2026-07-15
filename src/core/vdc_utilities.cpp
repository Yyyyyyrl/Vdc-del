//! @file vdc_utilities.cpp
//! @brief Implementation of utility functions for Voronoi and Delaunay computations.

#include "core/vdc_utilities.h"

namespace vdc {

bool is_bipolar(float first, float second, float isovalue) {
    return ((first < isovalue) && (second >= isovalue)) ||
           ((first >= isovalue) && (second < isovalue));
}

} // namespace vdc
