#include "processing/hermite_site_placement.h"
#include "vdc/extraction.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace {

vdc::ScalarGrid make_grid(std::size_t size, std::vector<float> values) {
    return vdc::ScalarGrid(vdc::GridShape{{size, size, size}},
                           vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}}, std::move(values));
}

vdc::ScalarGrid make_corner_grid() {
    std::vector<float> values(8, 1.0F);
    values[0] = 0.0F;
    return make_grid(2, std::move(values));
}

void check_point(const vdc::Point &actual, double x, double y, double z, double margin = 1e-12) {
    CHECK(actual.x() == Catch::Approx(x).margin(margin));
    CHECK(actual.y() == Catch::Approx(y).margin(margin));
    CHECK(actual.z() == Catch::Approx(z).margin(margin));
}

class AxisCornerNormals final : public vdc::HermiteNormalSource {
  public:
    [[nodiscard]] vdc::Result<vdc::HermiteNormal> normal_at(vdc::Point3d point) const override {
        ++query_count;
        if (point.x > 0.25) {
            return vdc::HermiteNormal{1.0, 0.0, 0.0};
        }
        if (point.y > 0.25) {
            return vdc::HermiteNormal{0.0, 1.0, 0.0};
        }
        return vdc::HermiteNormal{0.0, 0.0, 1.0};
    }

    mutable std::size_t query_count = 0;
};

class FailingNormals final : public vdc::HermiteNormalSource {
  public:
    [[nodiscard]] vdc::Result<vdc::HermiteNormal> normal_at(vdc::Point3d) const override {
        return vdc::Error{vdc::ErrorCode::InvalidHermiteData, "normal source failure", {}};
    }
};

class ExtrapolatingNormals final : public vdc::HermiteNormalSource {
  public:
    [[nodiscard]] vdc::Result<vdc::HermiteNormal> normal_at(vdc::Point3d point) const override {
        if (point.x > 0.25) {
            return vdc::HermiteNormal{1.0, 0.0, 0.0};
        }
        if (point.y > 0.25) {
            return vdc::HermiteNormal{1.0, 0.1, 0.0};
        }
        return vdc::HermiteNormal{0.0, 0.0, 1.0};
    }
};

class SphereNormals final : public vdc::HermiteNormalSource {
  public:
    explicit SphereNormals(double center) : center_(center) {}

    [[nodiscard]] vdc::Result<vdc::HermiteNormal> normal_at(vdc::Point3d point) const override {
        const double x = point.x - center_;
        const double y = point.y - center_;
        const double z = point.z - center_;
        const double length = std::sqrt(x * x + y * y + z * z);
        if (length == 0.0) {
            return vdc::Error{
                vdc::ErrorCode::InvalidHermiteData, "sphere normal is undefined at the center", {}};
        }
        return vdc::HermiteNormal{x / length, y / length, z / length};
    }

  private:
    double center_;
};

vdc::ScalarGrid make_sphere_grid(std::size_t size) {
    const double center = static_cast<double>(size - 1U) / 2.0;
    std::vector<float> values;
    values.reserve(size * size * size);
    for (std::size_t z = 0; z < size; ++z) {
        for (std::size_t y = 0; y < size; ++y) {
            for (std::size_t x = 0; x < size; ++x) {
                const double dx = static_cast<double>(x) - center;
                const double dy = static_cast<double>(y) - center;
                const double dz = static_cast<double>(z) - center;
                values.push_back(static_cast<float>(std::sqrt(dx * dx + dy * dy + dz * dz)));
            }
        }
    }
    return make_grid(size, std::move(values));
}

bool meshes_have_different_vertices(const vdc::Mesh &first, const vdc::Mesh &second) {
    if (first.vertices.size() != second.vertices.size()) {
        return true;
    }
    for (std::size_t index = 0; index < first.vertices.size(); ++index) {
        const vdc::Point3d &a = first.vertices[index];
        const vdc::Point3d &b = second.vertices[index];
        if (std::abs(a.x - b.x) > 1e-9 || std::abs(a.y - b.y) > 1e-9 ||
            std::abs(a.z - b.z) > 1e-9) {
            return true;
        }
    }
    return false;
}

bool contains_point(const std::vector<vdc::Point> &points, const vdc::Point3d &target,
                    double tolerance = 1e-9) {
    for (const vdc::Point &point : points) {
        if (std::abs(point.x() - target.x) <= tolerance &&
            std::abs(point.y() - target.y) <= tolerance &&
            std::abs(point.z() - target.z) <= tolerance) {
            return true;
        }
    }
    return false;
}

} // namespace

TEST_CASE("cube crossings preserve centroid order and feed a sharp-corner QEF",
          "[unit][hermite-placement]") {
    const vdc::ScalarGrid grid = make_corner_grid();
    const vdc::CubeIsoCrossings crossings = vdc::compute_cube_iso_crossings(grid, 0, 0, 0, 0.5F);
    REQUIRE(crossings.count == 3U);
    check_point(crossings.points[0], 0.5, 0.0, 0.0);
    check_point(crossings.points[1], 0.0, 0.5, 0.0);
    check_point(crossings.points[2], 0.0, 0.0, 0.5);

    std::vector<vdc::Cube> cubes;
    vdc::find_active_cubes(grid, 0.5F, cubes);
    REQUIRE(cubes.size() == 1U);
    check_point(cubes[0].accurateIsoCrossing, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0);

    AxisCornerNormals normals;
    const auto placement = vdc::compute_hermite_site_placement(grid, cubes, 0.5F, normals);
    REQUIRE(placement);
    REQUIRE(placement.value().points.size() == 1U);
    check_point(placement.value().points[0], 0.5, 0.5, 0.5);
    CHECK(normals.query_count == 3U);
    CHECK(placement.value().stats.qef_attempted == 1U);
    CHECK(placement.value().stats.qef_solved == 1U);
    CHECK(placement.value().stats.ambiguous_fallbacks == 0U);
    CHECK(placement.value().stats.outside_cube == 0U);
    CHECK(placement.value().stats.clamped == 0U);
}

TEST_CASE("ambiguous facet counting distinguishes eligible and fallback cubes",
          "[unit][hermite-placement]") {
    SECTION("one negative corner has no ambiguous facets") {
        const vdc::ScalarGrid grid = make_corner_grid();
        CHECK(vdc::count_ambiguous_cube_facets(grid, 0, 0, 0, 0.5F) == 0U);
    }

    SECTION("one checkerboard face remains QEF eligible") {
        std::vector<float> values = {-1.0F, 1.0F, 1.0F, -1.0F, 1.0F, 1.0F, 1.0F, 1.0F};
        const vdc::ScalarGrid grid = make_grid(2, std::move(values));
        CHECK(vdc::count_ambiguous_cube_facets(grid, 0, 0, 0, 0.0F) == 1U);
    }

    SECTION("three-dimensional checkerboard falls back without querying normals") {
        std::vector<float> values(8, 0.0F);
        for (std::size_t z = 0; z < 2U; ++z) {
            for (std::size_t y = 0; y < 2U; ++y) {
                for (std::size_t x = 0; x < 2U; ++x) {
                    const std::size_t index = z * 4U + y * 2U + x;
                    values[index] = ((x + y + z) % 2U == 0U) ? -1.0F : 1.0F;
                }
            }
        }
        const vdc::ScalarGrid grid = make_grid(2, std::move(values));
        CHECK(vdc::count_ambiguous_cube_facets(grid, 0, 0, 0, 0.0F) == 6U);

        std::vector<vdc::Cube> cubes;
        vdc::find_active_cubes(grid, 0.0F, cubes);
        REQUIRE(cubes.size() == 1U);
        AxisCornerNormals normals;
        const auto placement = vdc::compute_hermite_site_placement(grid, cubes, 0.0F, normals);
        REQUIRE(placement);
        REQUIRE(placement.value().points.size() == 1U);
        CHECK(placement.value().points[0] == cubes[0].accurateIsoCrossing);
        CHECK(normals.query_count == 0U);
        CHECK(placement.value().stats.qef_attempted == 0U);
        CHECK(placement.value().stats.qef_solved == 0U);
        CHECK(placement.value().stats.ambiguous_fallbacks == 1U);
    }
}

TEST_CASE("normal-source failures retain crossing and cube context", "[unit][hermite-placement]") {
    const vdc::ScalarGrid grid = make_corner_grid();
    std::vector<vdc::Cube> cubes;
    vdc::find_active_cubes(grid, 0.5F, cubes);
    FailingNormals normals;

    const auto placement = vdc::compute_hermite_site_placement(grid, cubes, 0.5F, normals);

    REQUIRE_FALSE(placement);
    CHECK(placement.error().code == vdc::ErrorCode::InvalidHermiteData);
    REQUIRE(placement.error().context.size() == 2U);
    CHECK(placement.error().context[0] == "cube=(0,0,0)");
    CHECK(placement.error().context[1] == "crossing=0");
}

TEST_CASE("Hermite placement records extrapolation and expanded-cube clamping",
          "[unit][hermite-placement]") {
    const vdc::ScalarGrid grid = make_corner_grid();
    std::vector<vdc::Cube> cubes;
    vdc::find_active_cubes(grid, 0.5F, cubes);
    ExtrapolatingNormals normals;

    const auto placement = vdc::compute_hermite_site_placement(grid, cubes, 0.5F, normals);

    REQUIRE(placement);
    REQUIRE(placement.value().points.size() == 1U);
    check_point(placement.value().points[0], 0.5, -1.0, 0.5, 1e-10);
    CHECK(placement.value().stats.qef_attempted == 1U);
    CHECK(placement.value().stats.qef_solved == 1U);
    CHECK(placement.value().stats.outside_cube == 1U);
    CHECK(placement.value().stats.clamped == 1U);
}

TEST_CASE("Hermite extraction rejects missing and unsupported inputs before meshing",
          "[unit][hermite-placement]") {
    const vdc::ScalarGrid grid = make_corner_grid();
    AxisCornerNormals normals;
    vdc::ExtractionOptions options;
    options.isovalue = 0.5;
    options.site_selection.placement = vdc::SitePlacement::HermiteQef;

    SECTION("normal source is required") {
        const auto extraction = vdc::extract_isosurface(grid, options);
        REQUIRE_FALSE(extraction);
        CHECK(extraction.error().code == vdc::ErrorCode::InvalidArgument);
        CHECK(extraction.error().message.find("requires a Hermite normal source") !=
              std::string::npos);
    }

    SECTION("unknown placement enum is rejected") {
        options.site_selection.placement = static_cast<vdc::SitePlacement>(99);
        const auto extraction =
            vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, options);
        REQUIRE_FALSE(extraction);
        CHECK(extraction.error().message.find("placement mode is invalid") != std::string::npos);
    }

    SECTION("supersampling is rejected") {
        options.supersample_factor = 2;
        const auto extraction =
            vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, options);
        REQUIRE_FALSE(extraction);
        CHECK(extraction.error().message.find("supersampling") != std::string::npos);
    }

    SECTION("maximal separation is rejected") {
        options.site_selection.maximal_separation_enabled = true;
        const auto extraction =
            vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, options);
        REQUIRE_FALSE(extraction);
        CHECK(extraction.error().message.find("maximal separation") != std::string::npos);
    }

    SECTION("refinement is rejected") {
        options.refinement.enabled = true;
        const auto extraction =
            vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, options);
        REQUIRE_FALSE(extraction);
        CHECK(extraction.error().message.find("refinement") != std::string::npos);
    }
}

TEST_CASE("Hermite extraction reaches the final mesh and reports placement statistics",
          "[unit][hermite-placement]") {
    constexpr std::size_t kSize = 7U;
    constexpr double kCenter = 3.0;
    const vdc::ScalarGrid grid = make_sphere_grid(kSize);
    SphereNormals normals(kCenter);

    vdc::ExtractionOptions centroid_options;
    centroid_options.isovalue = 2.0;
    const auto centroid = vdc::extract_isosurface(grid, centroid_options);

    vdc::ExtractionOptions hermite_options = centroid_options;
    hermite_options.site_selection.placement = vdc::SitePlacement::HermiteQef;
    const auto hermite =
        vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, hermite_options);

    REQUIRE(centroid);
    REQUIRE(hermite);
    CHECK(centroid.value().stats.hermite_qef_attempted == 0U);
    CHECK(centroid.value().stats.hermite_qef_solved == 0U);
    CHECK(hermite.value().stats.hermite_qef_attempted > 0U);
    CHECK(hermite.value().stats.hermite_qef_solved == hermite.value().stats.hermite_qef_attempted);
    CHECK(hermite.value().stats.hermite_ambiguous_fallbacks == 0U);
    CHECK(hermite.value().stats.mesh_vertices > 0U);
    CHECK(hermite.value().stats.mesh_triangles > 0U);
    CHECK(hermite.value().stats.mesh_triangles == hermite.value().stats.marked_facets);
    CHECK(meshes_have_different_vertices(centroid.value().mesh, hermite.value().mesh));

    std::vector<vdc::Cube> active_cubes;
    vdc::find_active_cubes(grid, static_cast<float>(hermite_options.isovalue), active_cubes);
    const auto expected_sites = vdc::compute_hermite_site_placement(
        grid, active_cubes, static_cast<float>(hermite_options.isovalue), normals);
    REQUIRE(expected_sites);
    REQUIRE(hermite.value().mesh.vertices.size() == expected_sites.value().points.size());
    for (const vdc::Point3d &vertex : hermite.value().mesh.vertices) {
        CHECK(contains_point(expected_sites.value().points, vertex));
    }
}

TEST_CASE("Hermite extraction remains compatible with legacy cube separation",
          "[unit][hermite-placement]") {
    constexpr std::size_t kSize = 7U;
    const vdc::ScalarGrid grid = make_sphere_grid(kSize);
    SphereNormals normals(3.0);
    vdc::ExtractionOptions options;
    options.isovalue = 2.0;
    options.site_selection.placement = vdc::SitePlacement::HermiteQef;
    options.site_selection.legacy_separation_enabled = true;
    options.site_selection.legacy_separation_distance = 2;
    options.site_selection.legacy_separation_splits = 2;

    const auto extraction = vdc::extract_isosurface(vdc::ExtractionInput{grid, &normals}, options);

    REQUIRE(extraction);
    CHECK(extraction.value().stats.hermite_qef_attempted > 0U);
    CHECK(extraction.value().stats.hermite_qef_solved ==
          extraction.value().stats.hermite_qef_attempted);
    CHECK(extraction.value().stats.mesh_triangles == extraction.value().stats.marked_facets);
}
