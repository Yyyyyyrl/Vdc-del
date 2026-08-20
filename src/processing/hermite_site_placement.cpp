#include "processing/hermite_site_placement.h"

#include "geometry/hermite_qef.h"

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vdc {
namespace {

constexpr int kCubeVertices[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                     {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};

constexpr int kCubeFacets[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 5, 4},
                                   {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};

[[nodiscard]] std::string cube_context(const Cube &cube) {
    return "cube=(" + std::to_string(cube.indices[0]) + "," + std::to_string(cube.indices[1]) +
           "," + std::to_string(cube.indices[2]) + ")";
}

[[nodiscard]] bool outside_source_cube(const Point3d &point, const Cube &cube) {
    const double minimum_x = static_cast<double>(cube.indices[0]);
    const double minimum_y = static_cast<double>(cube.indices[1]);
    const double minimum_z = static_cast<double>(cube.indices[2]);
    return point.x < minimum_x || point.x > minimum_x + 1.0 || point.y < minimum_y ||
           point.y > minimum_y + 1.0 || point.z < minimum_z || point.z > minimum_z + 1.0;
}

[[nodiscard]] geometry::QefBounds expanded_cube_bounds(const Cube &cube) {
    return geometry::QefBounds{
        {static_cast<double>(cube.indices[0]) - 1.0, static_cast<double>(cube.indices[1]) - 1.0,
         static_cast<double>(cube.indices[2]) - 1.0},
        {static_cast<double>(cube.indices[0]) + 2.0, static_cast<double>(cube.indices[1]) + 2.0,
         static_cast<double>(cube.indices[2]) + 2.0}};
}

[[nodiscard]] Error with_crossing_context(Error error, const Cube &cube,
                                          std::size_t crossing_index) {
    error.context.push_back(cube_context(cube));
    error.context.push_back("crossing=" + std::to_string(crossing_index));
    return error;
}

} // namespace

std::size_t count_ambiguous_cube_facets(const ScalarGrid &grid, int i, int j, int k,
                                        float isovalue) {
    if (i < 0 || j < 0 || k < 0 || i + 1 >= grid_sample_count(grid, 0) ||
        j + 1 >= grid_sample_count(grid, 1) || k + 1 >= grid_sample_count(grid, 2)) {
        throw std::out_of_range("Ambiguous-facet cube index is outside the grid cell range");
    }

    std::array<bool, 8> positive{};
    for (std::size_t vertex = 0; vertex < positive.size(); ++vertex) {
        positive[vertex] = grid.value_unchecked(
                               static_cast<std::size_t>(i + kCubeVertices[vertex][0]),
                               static_cast<std::size_t>(j + kCubeVertices[vertex][1]),
                               static_cast<std::size_t>(k + kCubeVertices[vertex][2])) >= isovalue;
    }

    std::size_t ambiguous = 0;
    for (const auto &facet : kCubeFacets) {
        const bool first = positive[static_cast<std::size_t>(facet[0])];
        const bool second = positive[static_cast<std::size_t>(facet[1])];
        const bool third = positive[static_cast<std::size_t>(facet[2])];
        const bool fourth = positive[static_cast<std::size_t>(facet[3])];
        if (first == third && second == fourth && first != second) {
            ++ambiguous;
        }
    }
    return ambiguous;
}

Result<HermiteSitePlacement>
compute_hermite_site_placement(const ScalarGrid &grid, const std::vector<Cube> &active_cubes,
                               float isovalue, const HermiteNormalSource &normal_source) {
    HermiteSitePlacement result;
    result.points.reserve(active_cubes.size());

    for (const Cube &cube : active_cubes) {
        const std::size_t ambiguous_facets = count_ambiguous_cube_facets(
            grid, cube.indices[0], cube.indices[1], cube.indices[2], isovalue);
        if (ambiguous_facets > 1U) {
            result.points.push_back(cube.accurateIsoCrossing);
            ++result.stats.ambiguous_fallbacks;
            continue;
        }

        ++result.stats.qef_attempted;
        const CubeIsoCrossings crossings = compute_cube_iso_crossings(
            grid, cube.indices[0], cube.indices[1], cube.indices[2], isovalue);
        if (crossings.count == 0U) {
            return Error{ErrorCode::InvalidHermiteData,
                         "An active cube has no edge/isovalue intersections for Hermite QEF.",
                         {cube_context(cube)}};
        }

        std::vector<geometry::HermiteSample> samples;
        samples.reserve(crossings.count);
        for (std::size_t index = 0; index < crossings.count; ++index) {
            const Point &crossing = crossings.points[index];
            const Point3d point{crossing.x(), crossing.y(), crossing.z()};
            auto normal = normal_source.normal_at(point);
            if (!normal) {
                return with_crossing_context(std::move(normal).error(), cube, index);
            }
            const HermiteNormal &value = normal.value();
            samples.push_back(geometry::HermiteSample{point, {value.x, value.y, value.z}});
        }

        geometry::HermiteQefOptions qef_options;
        qef_options.bounds = expanded_cube_bounds(cube);
        auto qef = geometry::solve_hermite_qef(samples, qef_options);
        if (!qef) {
            Error error = std::move(qef).error();
            error.context.push_back(cube_context(cube));
            return error;
        }

        const geometry::HermiteQefSolution &solution = qef.value();
        result.points.emplace_back(solution.point.x, solution.point.y, solution.point.z);
        ++result.stats.qef_solved;
        if (outside_source_cube(solution.point, cube)) {
            ++result.stats.outside_cube;
        }
        if (solution.clamped) {
            ++result.stats.clamped;
        }
    }

    return result;
}

} // namespace vdc
