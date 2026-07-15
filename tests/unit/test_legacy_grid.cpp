#include "processing/vdc_grid.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <vector>

namespace {

vdc::ScalarGrid make_grid(std::size_t nx, std::size_t ny, std::size_t nz,
                          vdc::GridTransform transform = {{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}}) {
    return vdc::ScalarGrid(vdc::GridShape{{nx, ny, nz}}, transform,
                           std::vector<float>(nx * ny * nz, 0.0F));
}

void set(vdc::ScalarGrid &grid, std::size_t x, std::size_t y, std::size_t z, float value) {
    REQUIRE(grid.set_value(x, y, z, value));
}

} // namespace

TEST_CASE("grid algorithms use x-fast single-buffer access", "[unit][grid]") {
    vdc::ScalarGrid grid = make_grid(2, 3, 4, {{-1.0, 4.0, 10.0}, {0.5, 2.0, 3.0}});
    REQUIRE(grid.sample_count() == 24);

    set(grid, 1, 2, 3, 17.0F);
    REQUIRE(grid.value_unchecked(1, 2, 3) == 17.0F);
    REQUIRE_FALSE(grid.value(2, 0, 0));
    REQUIRE_FALSE(grid.set_value(2, 0, 0, 99.0F));
}

TEST_CASE("grid keeps index-space and physical metadata separate", "[unit][grid]") {
    vdc::ScalarGrid grid = make_grid(3, 4, 5, {{7.0, 8.0, 9.0}, {0.5, 2.0, 3.0}});

    REQUIRE(grid_index_spacing(grid, 0) == 1.0F);
    REQUIRE(grid_index_min(grid, 1) == 0.0F);
    REQUIRE(grid_index_max(grid, 0) == 2.0F);
    REQUIRE(grid_index_max(grid, 1) == 3.0F);
    REQUIRE(grid_index_max(grid, 2) == 4.0F);
    REQUIRE(vdc::grid_physical_spacing(grid, 0) == 0.5F);
    REQUIRE(vdc::grid_physical_spacing(grid, 1) == 2.0F);
    REQUIRE(vdc::grid_physical_spacing(grid, 2) == 3.0F);
}

TEST_CASE("grid interpolation arithmetic remains pinned", "[unit][grid]") {
    vdc::ScalarGrid grid = make_grid(2, 2, 2);
    for (std::size_t z = 0; z < 2; ++z) {
        for (std::size_t y = 0; y < 2; ++y) {
            for (std::size_t x = 0; x < 2; ++x) {
                set(grid, x, y, z, static_cast<float>(x + 2 * y + 4 * z));
            }
        }
    }

    const vdc::Point first(1.0, 2.0, 3.0);
    const vdc::Point second(9.0, 8.0, 7.0);
    REQUIRE(interpolate(first, second, 1.0F, 1.0F + 0.5e-6F, 1.0F, grid) == first);
    REQUIRE(vdc::trilinear_interpolate(vdc::Point(0.5, 0.5, 0.5), grid) == Catch::Approx(3.5));
    REQUIRE(vdc::trilinear_interpolate(vdc::Point(-3.0, 0.5, 0.5), grid) == Catch::Approx(3.0));

    vdc::ScalarGrid supersampled = vdc::supersample_grid(grid, 2);
    REQUIRE(vdc::grid_sample_count(supersampled, 0) == 3);
    REQUIRE(vdc::grid_sample_count(supersampled, 1) == 3);
    REQUIRE(vdc::grid_sample_count(supersampled, 2) == 3);
    REQUIRE(vdc::grid_physical_spacing(supersampled, 0) == 0.5F);
    REQUIRE(grid_index_spacing(supersampled, 0) == 1.0F);
    REQUIRE(supersampled.value_unchecked(1, 1, 1) == Catch::Approx(3.5));
}

TEST_CASE("grid boundary and tie conventions remain pinned", "[unit][grid]") {
    vdc::ScalarGrid crossing = make_grid(3, 3, 3);
    for (std::size_t z = 0; z < 3; ++z) {
        for (std::size_t y = 0; y < 3; ++y) {
            for (std::size_t x = 0; x < 3; ++x) {
                set(crossing, x, y, z, 2.0F);
            }
        }
    }
    set(crossing, 0, 0, 0, 0.0F);
    REQUIRE(vdc::boundary_crosses_isovalue(crossing, 1.0F));
    REQUIRE_FALSE(vdc::boundary_crosses_isovalue(crossing, 0.0F));
    REQUIRE_FALSE(vdc::boundary_crosses_isovalue(crossing, 2.0F));

    set(crossing, 1, 1, 1, -3.0F);
    vdc::zero_boundary_shell(crossing);
    REQUIRE(crossing.value_unchecked(0, 2, 2) == -3.0F);
    REQUIRE(crossing.value_unchecked(1, 1, 1) == -3.0F);

    vdc::ScalarGrid tie = make_grid(2, 2, 2);
    set(tie, 0, 0, 0, -1.0F);
    REQUIRE(vdc::is_cube_active(tie, 0, 0, 0, 0.0F));
    set(tie, 0, 0, 0, 0.0F);
    REQUIRE_FALSE(vdc::is_cube_active(tie, 0, 0, 0, 0.0F));
}

TEST_CASE("grid facet flags use byte storage with boolean behavior", "[unit][grid]") {
    const int minimum[3] = {0, 0, 0};
    const int maximum[3] = {2, 3, 4};
    vdc::GridFacets facets(0, 1, minimum, maximum);
    REQUIRE_FALSE(facets.CubeFlag(1, 2));
    facets.SetFlag(1, 2, true);
    REQUIRE(facets.CubeFlag(1, 2));
}
