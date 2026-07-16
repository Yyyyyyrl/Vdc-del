//! @file vdc_sep_isov.h
//! @brief Isosurface vertex separation algorithms
//! @details Provides different methods to separate active cubes to ensure
//! non-adjacent isosurface vertices for improved triangulation quality.

#ifndef VDC_PROCESSING_VDC_SEP_ISOV_H
#define VDC_PROCESSING_VDC_SEP_ISOV_H

#include "core/vdc_type.h"
#include "processing/vdc_grid.h"
#include <vector>

namespace vdc {

//! @brief Unified separation of active cubes parameterized by distance and splits.
/*!
 * Applies greedy selection in a refined grid of factor (K+1) with clearance
 * measured in subcubes. Cube centers are snapped to refined subgrid centers;
 * when (K+1) is a power of two, these offsets are binary-friendly.
 *
 * @param activeCubes Input vector of active cubes (modified by sorting)
 * @param grid Scalar grid metadata
 * @param isovalue Target isovalue
 * @param sep_dist Separation distance D in subcubes (D<=1 disables filtering)
 * @param sep_split Number of splits K per axis (refine factor = K+1)
 * @return Separated subset of cubes
 */
std::vector<Cube> separate_active_cubes(std::vector<Cube> &activeCubes, const vdc::ScalarGrid &grid,
                                        float isovalue, int sep_dist, int sep_split);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_SEP_ISOV_H
