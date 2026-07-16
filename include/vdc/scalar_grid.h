#ifndef VDC_SCALAR_GRID_H
#define VDC_SCALAR_GRID_H

#include "vdc/mesh.h"
#include "vdc/result.h"

#include <array>
#include <cstddef>
#include <vector>

namespace vdc {

struct GridShape {
    std::array<std::size_t, 3> sample_counts;
};

struct GridTransform {
    std::array<double, 3> origin;
    std::array<double, 3> spacing;
};

class ScalarGrid {
public:
    ScalarGrid(GridShape shape, GridTransform transform, std::vector<float> values);

    [[nodiscard]] const GridShape& shape() const noexcept;
    [[nodiscard]] const GridTransform& transform() const noexcept;

    [[nodiscard]] std::size_t sample_count() const noexcept;
    [[nodiscard]] std::size_t cell_count(std::size_t axis) const;

    [[nodiscard]] Result<float> value(
        std::size_t x,
        std::size_t y,
        std::size_t z) const;

    [[nodiscard]] float value_unchecked(std::size_t x, std::size_t y,
                                        std::size_t z) const noexcept {
        return values_[linear_index(x, y, z)];
    }

    Result<void> set_value(
        std::size_t x,
        std::size_t y,
        std::size_t z,
        float value);

    [[nodiscard]] Point3d index_to_physical(Point3d point) const;
    [[nodiscard]] Point3d physical_to_index(Point3d point) const;

private:
  [[nodiscard]] std::size_t linear_index(std::size_t x, std::size_t y,
                                         std::size_t z) const noexcept {
      return z * shape_.sample_counts[0] * shape_.sample_counts[1] + y * shape_.sample_counts[0] +
             x;
  }

    GridShape shape_;
    GridTransform transform_;
    std::vector<float> values_;
};

} // namespace vdc

#endif // VDC_SCALAR_GRID_H
