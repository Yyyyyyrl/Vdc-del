#include "geometry/hermite_qef.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {

using vdc::Point3d;
using vdc::geometry::HermiteSample;

void check_point(const Point3d &actual, const Point3d &expected, double margin = 1e-12) {
    CHECK(actual.x == Catch::Approx(expected.x).margin(margin));
    CHECK(actual.y == Catch::Approx(expected.y).margin(margin));
    CHECK(actual.z == Catch::Approx(expected.z).margin(margin));
}

} // namespace

TEST_CASE("Hermite QEF recovers a full-rank corner", "[unit][hermite-qef]") {
    const std::vector<HermiteSample> samples = {
        {{2.0, 5.0, 7.0}, {1.0, 0.0, 0.0}},
        {{6.0, -3.0, 9.0}, {0.0, 1.0, 0.0}},
        {{4.0, 8.0, 4.0}, {0.0, 0.0, 1.0}},
    };

    const auto result = vdc::geometry::solve_hermite_qef(samples);

    REQUIRE(result);
    check_point(result.value().point, {2.0, -3.0, 4.0});
    CHECK(result.value().rank == 3);
    CHECK(result.value().squared_residual == Catch::Approx(0.0).margin(1e-24));
    CHECK_FALSE(result.value().outside_bounds);
    CHECK_FALSE(result.value().clamped);
}

TEST_CASE("Hermite QEF preserves mass-point null-space coordinates", "[unit][hermite-qef]") {
    SECTION("one plane preserves two unconstrained coordinates") {
        const std::vector<HermiteSample> samples = {
            {{2.0, 4.0, 5.0}, {1.0, 0.0, 0.0}},
            {{2.0, 6.0, 7.0}, {-3.0, 0.0, 0.0}},
        };

        const auto result = vdc::geometry::solve_hermite_qef(samples);

        REQUIRE(result);
        check_point(result.value().mass_point, {2.0, 5.0, 6.0});
        check_point(result.value().point, {2.0, 5.0, 6.0});
        CHECK(result.value().rank == 1);
    }

    SECTION("two planes preserve the edge coordinate") {
        const std::vector<HermiteSample> samples = {
            {{1.0, 5.0, 7.0}, {1.0, 0.0, 0.0}},
            {{6.0, 2.0, 9.0}, {0.0, 2.0, 0.0}},
        };

        const auto result = vdc::geometry::solve_hermite_qef(samples);

        REQUIRE(result);
        check_point(result.value().point, {1.0, 2.0, 8.0});
        CHECK(result.value().rank == 2);
    }
}

TEST_CASE("Hermite QEF normal normalization removes scale and sign dependence",
          "[unit][hermite-qef]") {
    const std::vector<HermiteSample> normalized = {
        {{2.0, 5.0, 7.0}, {1.0, 0.0, 0.0}},
        {{6.0, -3.0, 9.0}, {0.0, 1.0, 0.0}},
        {{4.0, 8.0, 4.0}, {0.0, 0.0, 1.0}},
    };
    const std::vector<HermiteSample> rescaled = {
        {{2.0, 5.0, 7.0}, {-7.0, 0.0, 0.0}},
        {{6.0, -3.0, 9.0}, {0.0, 0.25, 0.0}},
        {{4.0, 8.0, 4.0}, {0.0, 0.0, -13.0}},
    };

    const auto first = vdc::geometry::solve_hermite_qef(normalized);
    const auto second = vdc::geometry::solve_hermite_qef(rescaled);

    REQUIRE(first);
    REQUIRE(second);
    check_point(first.value().point, second.value().point);
    CHECK(first.value().rank == second.value().rank);
}

TEST_CASE("Hermite QEF is deterministic under equivalent sample order", "[unit][hermite-qef]") {
    std::vector<HermiteSample> samples = {
        {{2.0, 5.0, 7.0}, {1.0, 0.0, 0.0}},
        {{6.0, -3.0, 9.0}, {0.0, 1.0, 0.0}},
        {{4.0, 8.0, 4.0}, {0.0, 0.0, 1.0}},
    };
    const auto forward = vdc::geometry::solve_hermite_qef(samples);
    std::reverse(samples.begin(), samples.end());
    const auto reverse = vdc::geometry::solve_hermite_qef(samples);

    REQUIRE(forward);
    REQUIRE(reverse);
    check_point(forward.value().point, reverse.value().point);
    CHECK(forward.value().squared_residual ==
          Catch::Approx(reverse.value().squared_residual).margin(1e-24));
}

TEST_CASE("Hermite QEF applies an absolute singular-value threshold", "[unit][hermite-qef]") {
    const std::vector<HermiteSample> samples = {
        {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}},
        {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
        {{0.0, 0.0, 1.0}, {1.0, 0.0, 0.01}},
    };
    vdc::geometry::HermiteQefOptions lower_threshold;
    lower_threshold.singular_value_threshold = 1e-6;

    const auto truncated = vdc::geometry::solve_hermite_qef(samples);
    const auto retained = vdc::geometry::solve_hermite_qef(samples, lower_threshold);

    REQUIRE(truncated);
    REQUIRE(retained);
    CHECK(truncated.value().rank == 2);
    CHECK(retained.value().rank == 3);
}

TEST_CASE("Hermite QEF reports and clamps a bounded solution", "[unit][hermite-qef]") {
    const std::vector<HermiteSample> samples = {
        {{3.0, 4.0, 5.0}, {1.0, 0.0, 0.0}},
        {{6.0, -2.0, 9.0}, {0.0, 1.0, 0.0}},
        {{4.0, 8.0, 5.0}, {0.0, 0.0, 1.0}},
    };
    vdc::geometry::HermiteQefOptions options;
    options.bounds = vdc::geometry::QefBounds{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};

    const auto result = vdc::geometry::solve_hermite_qef(samples, options);

    REQUIRE(result);
    check_point(result.value().point, {1.0, 0.0, 1.0});
    CHECK(result.value().rank == 3);
    CHECK(result.value().outside_bounds);
    CHECK(result.value().clamped);
    CHECK(result.value().squared_residual == Catch::Approx(24.0));
}

TEST_CASE("Hermite QEF rejects invalid samples and options", "[unit][hermite-qef]") {
    SECTION("empty samples") {
        const auto result = vdc::geometry::solve_hermite_qef({});
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("zero and near-zero normals") {
        const auto zero = vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}});
        const auto near_zero =
            vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {1e-13, 0.0, 0.0}}});
        REQUIRE_FALSE(zero);
        REQUIRE_FALSE(near_zero);
        CHECK(zero.error().code == vdc::ErrorCode::InvalidHermiteData);
        CHECK(near_zero.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("non-finite point and normal") {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const auto point = vdc::geometry::solve_hermite_qef({{{nan, 0.0, 0.0}, {1.0, 0.0, 0.0}}});
        const auto normal = vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {0.0, nan, 0.0}}});
        REQUIRE_FALSE(point);
        REQUIRE_FALSE(normal);
        CHECK(point.error().code == vdc::ErrorCode::InvalidHermiteData);
        CHECK(normal.error().code == vdc::ErrorCode::InvalidHermiteData);
    }

    SECTION("invalid threshold") {
        vdc::geometry::HermiteQefOptions options;
        options.singular_value_threshold = -1.0;
        const auto negative =
            vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}}, options);
        options.singular_value_threshold = std::numeric_limits<double>::infinity();
        const auto infinite =
            vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}}, options);
        REQUIRE_FALSE(negative);
        REQUIRE_FALSE(infinite);
        CHECK(negative.error().code == vdc::ErrorCode::InvalidArgument);
        CHECK(infinite.error().code == vdc::ErrorCode::InvalidArgument);
    }

    SECTION("invalid bounds") {
        vdc::geometry::HermiteQefOptions options;
        options.bounds = vdc::geometry::QefBounds{{2.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
        const auto result =
            vdc::geometry::solve_hermite_qef({{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}}, options);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::InvalidArgument);
    }
}
