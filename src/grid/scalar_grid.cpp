#include "vdc/scalar_grid.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace vdc {
namespace {

std::size_t checked_sample_count(const GridShape& shape)
{
    std::size_t total = 1;
    for (std::size_t axis = 0; axis < shape.sample_counts.size(); ++axis) {
        const std::size_t count = shape.sample_counts[axis];
        if (count == 0) {
            throw std::invalid_argument(
                "ScalarGrid sample count must be positive on axis " + std::to_string(axis));
        }
        if (total > std::numeric_limits<std::size_t>::max() / count) {
            throw std::overflow_error("ScalarGrid sample-count product overflows size_t");
        }
        total *= count;
    }
    return total;
}

void validate_transform(const GridTransform& transform)
{
    for (std::size_t axis = 0; axis < transform.origin.size(); ++axis) {
        if (!std::isfinite(transform.origin[axis])) {
            throw std::invalid_argument(
                "ScalarGrid origin must be finite on axis " + std::to_string(axis));
        }
        if (!std::isfinite(transform.spacing[axis]) || transform.spacing[axis] <= 0.0) {
            throw std::invalid_argument(
                "ScalarGrid spacing must be finite and positive on axis " +
                std::to_string(axis));
        }
    }
}

Error bounds_error(
    const char* operation,
    std::size_t x,
    std::size_t y,
    std::size_t z,
    const GridShape& shape)
{
    return Error{
        ErrorCode::InvalidGrid,
        std::string("ScalarGrid ") + operation + " index is out of bounds",
        {
            "index=(" + std::to_string(x) + "," + std::to_string(y) + "," +
                std::to_string(z) + ")",
            "sample_counts=(" + std::to_string(shape.sample_counts[0]) + "," +
                std::to_string(shape.sample_counts[1]) + "," +
                std::to_string(shape.sample_counts[2]) + ")",
        }};
}

} // namespace

ScalarGrid::ScalarGrid(GridShape shape, GridTransform transform, std::vector<float> values)
    : shape_(shape), transform_(transform), values_(std::move(values))
{
    const std::size_t expected_count = checked_sample_count(shape_);
    validate_transform(transform_);
    if (values_.size() != expected_count) {
        throw std::invalid_argument(
            "ScalarGrid value count does not match the grid shape: expected " +
            std::to_string(expected_count) + ", got " + std::to_string(values_.size()));
    }
}

const GridShape& ScalarGrid::shape() const noexcept { return shape_; }

const GridTransform& ScalarGrid::transform() const noexcept { return transform_; }

std::size_t ScalarGrid::sample_count() const noexcept { return values_.size(); }

std::size_t ScalarGrid::cell_count(std::size_t axis) const
{
    if (axis >= shape_.sample_counts.size()) {
        throw std::out_of_range("ScalarGrid axis is out of bounds");
    }
    return shape_.sample_counts[axis] - 1;
}

Result<float> ScalarGrid::value(std::size_t x, std::size_t y, std::size_t z) const
{
    if (x >= shape_.sample_counts[0] || y >= shape_.sample_counts[1] ||
        z >= shape_.sample_counts[2]) {
        return bounds_error("read", x, y, z, shape_);
    }
    return values_[linear_index(x, y, z)];
}

float ScalarGrid::value_unchecked(std::size_t x, std::size_t y, std::size_t z) const noexcept
{
    return values_[linear_index(x, y, z)];
}

Result<void> ScalarGrid::set_value(
    std::size_t x,
    std::size_t y,
    std::size_t z,
    float value)
{
    if (x >= shape_.sample_counts[0] || y >= shape_.sample_counts[1] ||
        z >= shape_.sample_counts[2]) {
        return bounds_error("write", x, y, z, shape_);
    }
    values_[linear_index(x, y, z)] = value;
    return Result<void>{};
}

Point3d ScalarGrid::index_to_physical(Point3d point) const
{
    return Point3d{
        transform_.origin[0] + point.x * transform_.spacing[0],
        transform_.origin[1] + point.y * transform_.spacing[1],
        transform_.origin[2] + point.z * transform_.spacing[2],
    };
}

Point3d ScalarGrid::physical_to_index(Point3d point) const
{
    return Point3d{
        (point.x - transform_.origin[0]) / transform_.spacing[0],
        (point.y - transform_.origin[1]) / transform_.spacing[1],
        (point.z - transform_.origin[2]) / transform_.spacing[2],
    };
}

std::size_t ScalarGrid::linear_index(
    std::size_t x,
    std::size_t y,
    std::size_t z) const noexcept
{
    return z * shape_.sample_counts[0] * shape_.sample_counts[1] +
           y * shape_.sample_counts[0] + x;
}

} // namespace vdc
