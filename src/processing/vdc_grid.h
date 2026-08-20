//! @file vdc_grid.h
//! @brief Header file for the grid structure and methods related
#ifndef VDC_PROCESSING_VDC_GRID_H
#define VDC_PROCESSING_VDC_GRID_H

#include "core/vdc_type.h"
#include "vdc/pipeline_stats.h"
#include "vdc/scalar_grid.h"

#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace vdc {

inline constexpr int DIM3 = 3;

//! @brief Represents a cube in 3D space.
struct Cube {
    Point repVertex;  //!< Representative vertex (world coordinates).
    Point cubeCenter; //!< Cube center used for Delaunay (provides robustness).

    Point accurateIsoCrossing; //!< Accurate iso-crossing point (centroid of edge intersections).
    int indices[DIM3];         //!< Grid indices of the cube: {i, j, k}.
    int isov_subgrid_index;    //!< Subgrid index for refined separation grid.

    Cube()
        : repVertex(0, 0, 0), cubeCenter(0, 0, 0), accurateIsoCrossing(0, 0, 0), indices{0, 0, 0},
          isov_subgrid_index(0) {}

    Cube(Point v, Point center, int ix, int iy, int iz)
        : repVertex(v), cubeCenter(center), accurateIsoCrossing(center), indices{ix, iy, iz},
          isov_subgrid_index(0) {}
};

inline int grid_sample_count(const vdc::ScalarGrid &grid, std::size_t axis) {
    const std::size_t count = grid.shape().sample_counts[axis];
    if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::overflow_error("Grid sample count exceeds the legacy pipeline int range");
    }
    return static_cast<int>(count);
}

inline float grid_index_spacing(const vdc::ScalarGrid &, std::size_t) { return 1.0F; }
inline float grid_index_min(const vdc::ScalarGrid &, std::size_t) { return 0.0F; }

inline float grid_index_max(const vdc::ScalarGrid &grid, std::size_t axis) {
    return static_cast<float>(grid.shape().sample_counts[axis] - 1);
}

inline float grid_physical_spacing(const vdc::ScalarGrid &grid, std::size_t axis) {
    return static_cast<float>(grid.transform().spacing[axis]);
}

//! @brief A structure representing a 2D "facet" of a 3D grid, orthogonal to one axis.
/*!
 * For example, if `orth_dir = 0` (the x-axis), then this facet stores data
 * along the y- and z-axes. The `axis_dir[0]` corresponds to the first axis,
 * and `axis_dir[1]` corresponds to the second axis.
 */
struct GridFacets {
    //! @brief Orthogonal direction: 0=x, 1=y, 2=z.
    int orth_dir;

    //! @brief Side of the grid facet: 0=lower (min), 1=upper (max).
    int side;

    //! @brief The two axes defining this facet (e.g., y and z if orth_dir = 0).
    int axis_dir[2];

    //! @brief Size of the facet along the two axes.
    /*!
     * - `axis_size[0]`: Size along `axis_dir[0]`.
     * - `axis_size[1]`: Size along `axis_dir[1]`.
     */
    int axis_size[2];

    //! @brief Minimum global indices for the bounding box in each dimension.
    int minIndex[DIM3];

    //! @brief Maximum global indices for the bounding box in each dimension.
    int maxIndex[DIM3];

    //! @brief Local size of the facet in each dimension.
    int localSize[DIM3];

    //! @brief Boolean flags for each `(coord0, coord1)` in the facet.
    /*!
     * The flags are stored in a linearized format for efficient memory usage.
     */
    std::vector<std::uint8_t> cube_flag;

    //! @brief Constructor to initialize a grid facet.
    /*!
     * @param d Orthogonal direction (0=x, 1=y, 2=z).
     * @param s Side of the grid (0=lower, 1=upper).
     * @param minIdx Global minimum indices for the bounding box.
     * @param maxIdx Global maximum indices for the bounding box.
     */
    GridFacets(int d, int s, const int minIdx[DIM3], const int maxIdx[DIM3]);

    //! @brief Set the flag for a particular `(coord0, coord1)` in this facet.
    /*!
     * @param coord0 Coordinate along the first axis (`axis_dir[0]`).
     * @param coord1 Coordinate along the second axis (`axis_dir[1]`).
     * @param flag Boolean value to set (true or false).
     */
    void SetFlag(int coord0, int coord1, bool flag);

    //! @brief Get the flag for a particular `(coord0, coord1)` in this facet.
    /*!
     * @param coord0 Coordinate along the first axis (`axis_dir[0]`).
     * @param coord1 Coordinate along the second axis (`axis_dir[1]`).
     * @return The boolean flag at `(coord0, coord1)`.
     */
    bool CubeFlag(int coord0, int coord1) const;

  private:
    //! @brief Convert a 2D coordinate `(coord0, coord1)` to a linear index.
    /*!
     * @param coord0 Coordinate along the first axis (`axis_dir[0]`).
     * @param coord1 Coordinate along the second axis (`axis_dir[1]`).
     * @return The linearized index for accessing `cube_flag`.
     */
    int index(int coord0, int coord1) const;
};

//! @brief Adjusts a point that lies outside the bounds of the scalar grid.
/*!
 * @param p The input point to adjust.
 * @param grid The scalar grid defining the bounds.
 * @param v1 The start point of the segment.
 * @param v2 The end point of the segment.
 * @return A point adjusted to lie within the bounds of the grid.
 */
Point adjust_outside_bound_points(const Point &p, const vdc::ScalarGrid &grid, const Point &v1,
                                  const Point &v2);

/*Preprocessing*/

//! @brief Clamp every boundary sample to the global scalar minimum.
void zero_boundary_shell(vdc::ScalarGrid &grid);

//! @brief Return true when boundary samples strictly straddle the isovalue.
bool boundary_crosses_isovalue(const vdc::ScalarGrid &grid, float isovalue);

//! @brief Supersamples a scalar grid by a factor of `n`.
/*!
 * @param grid The input grid to supersample.
 * @param n The supersampling factor.
 * @return A supersampled scalar grid.
 */
vdc::ScalarGrid supersample_grid(const vdc::ScalarGrid &grid, int n,
                                 vdc::PipelineMetrics *metrics = nullptr);

//! @brief Checks if a cube is active based on its scalar values.
/*!
 * @param grid The grid containing the scalar values.
 * @param x The x-coordinate of the cube.
 * @param y The y-coordinate of the cube.
 * @param z The z-coordinate of the cube.
 * @param isovalue The isovalue for activity determination.
 * @return `true` if the cube is active; `false` otherwise.
 */
bool is_cube_active(const vdc::ScalarGrid &grid, int x, int y, int z, float isovalue);

//! Historical centroid rounding used at the two legacy call sites.
//!
//! Both policies share the same edge-crossing implementation. Keeping the
//! final arithmetic explicit preserves byte-for-byte site placement while the
//! callers are consolidated.
enum class IsoCrossingAverage {
    MultiplyByReciprocal,
    DivideByCount,
};

struct CubeIsoCrossings {
    std::array<Point, 12> points{};
    std::size_t count = 0;
};

//! Compute cube-edge/isovalue intersections in the established edge order.
CubeIsoCrossings compute_cube_iso_crossings(const vdc::ScalarGrid &grid, int i, int j, int k,
                                            float isovalue);

//! Compute the centroid of cube-edge isovalue crossings.
Point compute_iso_crossing_point(
    const vdc::ScalarGrid &grid, int i, int j, int k, float isovalue,
    IsoCrossingAverage average = IsoCrossingAverage::MultiplyByReciprocal);

//! @brief Finds all active cubes in the grid based on an isovalue.
/*!
 * @param grid The input grid.
 * @param isovalue The isovalue for activity determination.
 * @param cubes A vector to store the active cubes.
 */
void find_active_cubes(const vdc::ScalarGrid &grid, float isovalue, std::vector<Cube> &cubes);

//! @brief Checks if a point is inside the bounds of the grid.
/*!
 * @param p The point to check.
 * @param grid The scalar grid defining the bounds.
 * @return `true` if the point is inside the grid; `false` otherwise.
 */
bool is_point_inside_grid(const Point &p, const vdc::ScalarGrid &grid);

//! @brief Interpolates a point on a line segment based on scalar values.
/*!
 * @param p1 The first point of the segment.
 * @param p2 The second point of the segment.
 * @param val1 The scalar value at `p1`.
 * @param val2 The scalar value at `p2`.
 * @param isovalue The target scalar value for interpolation.
 * @param grid The grid containing the scalar data.
 * @return The interpolated point.
 */
Point interpolate(const Point &p1, const Point &p2, float val1, float val2, float isovalue,
                  const vdc::ScalarGrid &grid);

//! @brief Performs trilinear interpolation at a given point in a scalar grid.
/*!
 * @param p The point for interpolation.
 * @param grid The scalar grid containing the data.
 * @return The interpolated scalar value.
 */
float trilinear_interpolate(const Point &p, const vdc::ScalarGrid &grid);

//! @brief Creates grid facets for a given set of active cubes.
/*!
 * @param activeCubes A vector of active cubes.
 * @return A 3D vector of `GridFacets`, grouped by direction and side.
 */
std::vector<std::vector<GridFacets>> create_grid_facets(const std::vector<Cube> &activeCubes);

//! @brief Extracts iso-crossing points for a list of cubes.
/*!
 * @param cubes Input cubes with precomputed iso-crossing points
 * @return Points where the isovalue is crossed within each cube
 */
std::vector<Point> get_cube_centers(const std::vector<Cube> &cubes);

//! @brief Extracts accurate iso-crossing points for a list of cubes.
/*!
 * @param cubes Input cubes with precomputed accurate iso-crossing points
 * @return Accurate iso-crossing points (centroid of edge intersections)
 */
std::vector<Point> get_cube_accurate_iso_crossing_points(const std::vector<Cube> &cubes);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_GRID_H
