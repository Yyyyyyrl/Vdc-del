#include "hgen_field_source.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <utility>

namespace {

std::unique_ptr<vdc::hgen::FieldSource> make_source(vdc::hgen::ComponentKind kind,
                                                    vdc::Point3d center = {4.0, 4.0, 4.0}) {
    vdc::hgen::FieldDefinition definition;
    definition.components.push_back({kind, center, std::nullopt, std::nullopt});
    auto source = vdc::hgen::FieldSource::create(definition);
    REQUIRE(source);
    return std::move(source).value();
}

} // namespace

TEST_CASE("HGen sphere adapter generates matching scalars normals and grid samples",
          "[experimental][hgen]") {
    std::unique_ptr<vdc::hgen::FieldSource> source = make_source(vdc::hgen::ComponentKind::Sphere);

    const auto scalar = source->scalar_at({7.0, 4.0, 4.0});
    const auto normal = source->normal_at({7.0, 4.0, 4.0});
    const auto grid = source->make_scalar_grid({9U, 9U, 9U});

    REQUIRE(scalar);
    REQUIRE(normal);
    REQUIRE(grid);
    CHECK(scalar.value() == Catch::Approx(3.0));
    CHECK(normal.value().x == Catch::Approx(1.0));
    CHECK(normal.value().y == Catch::Approx(0.0));
    CHECK(normal.value().z == Catch::Approx(0.0));
    CHECK(grid.value().value_unchecked(7U, 4U, 4U) == Catch::Approx(3.0F));
    CHECK(grid.value().sample_count() == 729U);
}

TEST_CASE("HGen cube adapter preserves Linf scalar and selected face normal",
          "[experimental][hgen]") {
    std::unique_ptr<vdc::hgen::FieldSource> source = make_source(vdc::hgen::ComponentKind::Cube);

    const auto scalar = source->scalar_at({7.0, 5.0, 4.0});
    const auto normal = source->normal_at({7.0, 5.0, 4.0});

    REQUIRE(scalar);
    REQUIRE(normal);
    CHECK(scalar.value() == Catch::Approx(3.0));
    CHECK(normal.value().x == Catch::Approx(1.0));
    CHECK(normal.value().y == Catch::Approx(0.0));
    CHECK(normal.value().z == Catch::Approx(0.0));
}

TEST_CASE("HGen composite adapter uses pointwise minimum and stable tie order",
          "[experimental][hgen]") {
    vdc::hgen::FieldDefinition definition;
    definition.components.push_back(
        {vdc::hgen::ComponentKind::Cube, {3.0, 4.0, 4.0}, std::nullopt, std::nullopt});
    definition.components.push_back(
        {vdc::hgen::ComponentKind::Cube, {5.0, 4.0, 4.0}, std::nullopt, std::nullopt});
    auto source = vdc::hgen::FieldSource::create(definition);
    REQUIRE(source);

    const auto scalar = source.value()->scalar_at({4.0, 4.0, 4.0});
    const auto normal = source.value()->normal_at({4.0, 4.0, 4.0});

    REQUIRE(scalar);
    REQUIRE(normal);
    CHECK(scalar.value() == Catch::Approx(1.0));
    CHECK(normal.value().x == Catch::Approx(1.0));
    CHECK(normal.value().y == Catch::Approx(0.0));
    CHECK(normal.value().z == Catch::Approx(0.0));
}

TEST_CASE("HGen adapter forwards oriented cube directions", "[experimental][hgen]") {
    const auto check_direction = [](vdc::Point3d direction) {
        const double magnitude = std::sqrt(direction.x * direction.x + direction.y * direction.y +
                                           direction.z * direction.z);
        const vdc::Point3d unit{direction.x / magnitude, direction.y / magnitude,
                                direction.z / magnitude};
        vdc::hgen::FieldDefinition definition;
        definition.components.push_back(
            {vdc::hgen::ComponentKind::Cube, {4.0, 4.0, 4.0}, direction, std::nullopt});
        auto source = vdc::hgen::FieldSource::create(definition);
        REQUIRE(source);
        const vdc::Point3d query{4.0 + 3.0 * unit.x, 4.0 + 3.0 * unit.y, 4.0 + 3.0 * unit.z};
        const auto scalar = source.value()->scalar_at(query);
        const auto normal = source.value()->normal_at(query);
        REQUIRE(scalar);
        REQUIRE(normal);
        CHECK(scalar.value() == Catch::Approx(3.0).margin(1e-12));
        CHECK(normal.value().x == Catch::Approx(unit.x).margin(1e-12));
        CHECK(normal.value().y == Catch::Approx(unit.y).margin(1e-12));
        CHECK(normal.value().z == Catch::Approx(unit.z).margin(1e-12));
    };

    SECTION("direction 1 1 1") { check_direction({1.0, 1.0, 1.0}); }
    SECTION("direction 1 2 4") { check_direction({1.0, 2.0, 4.0}); }
}

TEST_CASE("HGen adapter rejects invalid definitions grids and queries", "[experimental][hgen]") {
    SECTION("empty definition") {
        const auto source = vdc::hgen::FieldSource::create({});
        REQUIRE_FALSE(source);
        CHECK(source.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("non-finite center") {
        vdc::hgen::FieldDefinition definition;
        definition.components.push_back({vdc::hgen::ComponentKind::Sphere,
                                         {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0},
                                         std::nullopt,
                                         std::nullopt});
        const auto source = vdc::hgen::FieldSource::create(definition);
        REQUIRE_FALSE(source);
        CHECK(source.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("zero direction") {
        vdc::hgen::FieldDefinition definition;
        definition.components.push_back({vdc::hgen::ComponentKind::Cube,
                                         {4.0, 4.0, 4.0},
                                         vdc::Point3d{0.0, 0.0, 0.0},
                                         std::nullopt});
        const auto source = vdc::hgen::FieldSource::create(definition);
        REQUIRE_FALSE(source);
        CHECK(source.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("invalid grid size and query") {
        std::unique_ptr<vdc::hgen::FieldSource> source =
            make_source(vdc::hgen::ComponentKind::Sphere);
        const auto grid = source->make_scalar_grid({1U, 9U, 9U});
        const auto scalar = source->scalar_at({std::numeric_limits<double>::infinity(), 0.0, 0.0});
        REQUIRE_FALSE(grid);
        REQUIRE_FALSE(scalar);
        CHECK(grid.error().code == vdc::ErrorCode::InvalidGrid);
        CHECK(scalar.error().code == vdc::ErrorCode::InvalidHermiteData);
    }
}
