#include "processing/vdc_del_isosurface.h"
#include "processing/vdc_func.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <map>
#include <vector>

TEST_CASE("frozen point-recovery behavior was last-index-wins") {
    const std::vector<vdc::Point> legacy_candidates = {
        vdc::Point(0.0, 0.0, 0.0),
        vdc::Point(0.0, 0.0, 0.0),
    };
    std::map<vdc::Point, std::size_t> legacy_point_to_index;
    for (std::size_t index = 0; index < legacy_candidates.size(); ++index) {
        legacy_point_to_index[legacy_candidates[index]] = index;
    }

    const std::size_t recovered_index = legacy_point_to_index.at(legacy_candidates.front());
    constexpr std::size_t first_dummy_index = 1;
    CHECK(recovered_index == 1);
    CHECK(recovered_index >= first_dummy_index);
}

TEST_CASE("Delaunay builder carries canonical metadata without lossy point recovery") {
    vdc::ScalarGrid grid(vdc::GridShape{{2, 2, 2}},
                         vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                         std::vector<float>(8, 0.0f));
    vdc::SiteSelectionOptions parameters;
    parameters.multiple_isovertices = false;

    const std::vector<vdc::Point> sites = {
        vdc::Point(0.0, 0.0, 0.0), vdc::Point(1.0, 0.0, 0.0), vdc::Point(0.0, 1.0, 0.0),
        vdc::Point(0.0, 0.0, 1.0), vdc::Point(0.0, 0.0, 0.0),
    };
    const std::vector<vdc::Point> samples = sites;
    const std::vector<std::vector<vdc::GridFacets>> facets(3);

    vdc::Delaunay triangulation;
    const auto result = vdc::construct_delaunay_triangulation(triangulation, grid, facets,
                                                              parameters, 1, sites, samples);
    REQUIRE(result);
    CHECK(result.value().input_sites == 5);
    CHECK(result.value().canonical_sites == 4);
    CHECK(result.value().merged_sites == 1);
    REQUIRE(triangulation.number_of_vertices() == 4);

    std::vector<int> ids;
    for (auto vertex = triangulation.finite_vertices_begin();
         vertex != triangulation.finite_vertices_end(); ++vertex) {
        ids.push_back(vertex->info().metadata.id.legacy_value());
        CHECK(vertex->info().metadata.kind == vdc::delaunay::SiteKind::Surface);
        CHECK(vertex->info().metadata.isosurface_sample.has_value());
    }
    std::sort(ids.begin(), ids.end());
    CHECK(ids == std::vector<int>{0, 1, 2, 3});
}

TEST_CASE("Delaunay builder rejects conflicting real duplicates") {
    vdc::ScalarGrid grid(vdc::GridShape{{2, 2, 2}},
                         vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                         std::vector<float>(8, 0.0f));
    vdc::SiteSelectionOptions parameters;
    parameters.multiple_isovertices = false;
    const std::vector<vdc::Point> sites = {vdc::Point(0.0, 0.0, 0.0), vdc::Point(0.0, 0.0, 0.0)};
    const std::vector<vdc::Point> samples = {vdc::Point(0.0, 0.0, 0.0), vdc::Point(1.0, 0.0, 0.0)};

    vdc::Delaunay triangulation;
    const auto result = vdc::construct_delaunay_triangulation(
        triangulation, grid, std::vector<std::vector<vdc::GridFacets>>(3), parameters, 1, sites,
        samples);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::DuplicateSiteConflict);
}

TEST_CASE("Delaunay builder validates the named dummy offset option") {
    vdc::ScalarGrid grid(vdc::GridShape{{2, 2, 2}},
                         vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                         std::vector<float>(8, 0.0f));
    vdc::SiteSelectionOptions parameters;
    parameters.multiple_isovertices = false;
    vdc::delaunay::DelaunayBuildOptions build_options;
    build_options.dummy_offset_grid_steps = 0.0;

    vdc::Delaunay triangulation;
    const auto result = vdc::construct_delaunay_triangulation(
        triangulation, grid, std::vector<std::vector<vdc::GridFacets>>(3), parameters, 1,
        {vdc::Point(0.0, 0.0, 0.0)}, {vdc::Point(0.0, 0.0, 0.0)}, build_options);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::InvalidArgument);
}

TEST_CASE("Delaunay cell classification keeps ties positive") {
    vdc::ScalarGrid grid(vdc::GridShape{{2, 2, 2}},
                         vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                         std::vector<float>(8, 1.0f));
    vdc::SiteSelectionOptions parameters;
    parameters.multiple_isovertices = false;
    const std::vector<vdc::Point> sites = {
        vdc::Point(0.0, 0.0, 0.0),
        vdc::Point(1.0, 0.0, 0.0),
        vdc::Point(0.0, 1.0, 0.0),
        vdc::Point(0.0, 0.0, 1.0),
    };

    vdc::Delaunay triangulation;
    REQUIRE(vdc::construct_delaunay_triangulation(triangulation, grid,
                                                  std::vector<std::vector<vdc::GridFacets>>(3),
                                                  parameters, 1, sites, sites));
    vdc::compute_cell_circumcenters_and_scalars(triangulation, grid, 1.0f);
    for (auto cell = triangulation.finite_cells_begin(); cell != triangulation.finite_cells_end();
         ++cell) {
        CHECK(cell->info().is_positive());
        CHECK(cell->info().metadata.circumcenter_scalar == 1.0);
    }
}
