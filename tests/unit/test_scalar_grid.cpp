#include "vdc/scalar_grid.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <stdexcept>
#include <vector>

namespace {

vdc::GridTransform unit_transform()
{
    return vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
}

} // namespace

TEST_CASE("ScalarGrid uses x-fast contiguous indexing", "[unit][scalar-grid]")
{
    const vdc::GridShape shape{{2, 2, 2}};
    vdc::ScalarGrid grid(shape, unit_transform(), {0.0F, 1.0F, 2.0F, 3.0F,
                                                   4.0F, 5.0F, 6.0F, 7.0F});

    REQUIRE(grid.sample_count() == 8);
    REQUIRE(grid.value_unchecked(0, 0, 0) == 0.0F);
    REQUIRE(grid.value_unchecked(1, 0, 0) == 1.0F);
    REQUIRE(grid.value_unchecked(0, 1, 0) == 2.0F);
    REQUIRE(grid.value_unchecked(0, 0, 1) == 4.0F);
    REQUIRE(grid.value_unchecked(1, 1, 1) == 7.0F);
}

TEST_CASE("ScalarGrid checked access reports invalid coordinates", "[unit][scalar-grid]")
{
    vdc::ScalarGrid grid({{2, 3, 4}}, unit_transform(), std::vector<float>(24, 0.0F));

    const vdc::Result<float> valid = grid.value(1, 2, 3);
    REQUIRE(valid.has_value());
    REQUIRE(valid.value() == 0.0F);

    const vdc::Result<float> invalid = grid.value(2, 2, 3);
    REQUIRE_FALSE(invalid.has_value());
    REQUIRE(invalid.error().code == vdc::ErrorCode::InvalidGrid);
    REQUIRE(invalid.error().context.size() == 2);

    const vdc::Result<void> set_valid = grid.set_value(1, 2, 3, 9.5F);
    REQUIRE(set_valid.has_value());
    REQUIRE(grid.value_unchecked(1, 2, 3) == 9.5F);

    const vdc::Result<void> set_invalid = grid.set_value(2, 2, 3, 4.0F);
    REQUIRE_FALSE(set_invalid.has_value());
    REQUIRE(set_invalid.error().code == vdc::ErrorCode::InvalidGrid);
    REQUIRE(grid.value_unchecked(1, 2, 3) == 9.5F);
}

TEST_CASE("ScalarGrid reports sample and cell dimensions", "[unit][scalar-grid]")
{
    const vdc::GridShape shape{{3, 4, 5}};
    const vdc::ScalarGrid grid(shape, unit_transform(), std::vector<float>(60, 0.0F));

    REQUIRE(grid.shape().sample_counts == shape.sample_counts);
    REQUIRE(grid.cell_count(0) == 2);
    REQUIRE(grid.cell_count(1) == 3);
    REQUIRE(grid.cell_count(2) == 4);
    REQUIRE_THROWS_AS(grid.cell_count(3), std::out_of_range);
}

TEST_CASE("ScalarGrid validates dimensions and storage size", "[unit][scalar-grid]")
{
    REQUIRE_THROWS_AS(
        vdc::ScalarGrid({{0, 2, 2}}, unit_transform(), std::vector<float>{}),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        vdc::ScalarGrid({{2, 2, 2}}, unit_transform(), std::vector<float>(7, 0.0F)),
        std::invalid_argument);

    const std::size_t maximum = std::numeric_limits<std::size_t>::max();
    REQUIRE_THROWS_AS(
        vdc::ScalarGrid({{maximum, 2, 1}}, unit_transform(), std::vector<float>{}),
        std::overflow_error);
}

TEST_CASE("ScalarGrid rejects invalid transforms", "[unit][scalar-grid]")
{
    const vdc::GridShape shape{{1, 1, 1}};
    const std::vector<float> value{0.0F};

    REQUIRE_THROWS_AS(
        vdc::ScalarGrid(shape, {{0.0, 0.0, 0.0}, {1.0, 0.0, 1.0}}, value),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        vdc::ScalarGrid(
            shape,
            {{0.0, 0.0, 0.0}, {1.0, -1.0, 1.0}},
            value),
        std::invalid_argument);
    REQUIRE_THROWS_AS(
        vdc::ScalarGrid(
            shape,
            {{std::numeric_limits<double>::infinity(), 0.0, 0.0}, {1.0, 1.0, 1.0}},
            value),
        std::invalid_argument);
}

TEST_CASE("ScalarGrid converts between index and physical coordinates", "[unit][scalar-grid]")
{
    const vdc::GridTransform transform{{10.0, -4.0, 2.5}, {0.5, 2.0, 4.0}};
    const vdc::ScalarGrid grid({{2, 2, 2}}, transform, std::vector<float>(8, 0.0F));

    const vdc::Point3d physical = grid.index_to_physical({3.0, 1.5, -0.5});
    REQUIRE(physical.x == Catch::Approx(11.5));
    REQUIRE(physical.y == Catch::Approx(-1.0));
    REQUIRE(physical.z == Catch::Approx(0.5));

    const vdc::Point3d index = grid.physical_to_index(physical);
    REQUIRE(index.x == Catch::Approx(3.0));
    REQUIRE(index.y == Catch::Approx(1.5));
    REQUIRE(index.z == Catch::Approx(-0.5));
    REQUIRE(grid.transform().origin == transform.origin);
    REQUIRE(grid.transform().spacing == transform.spacing);
}
