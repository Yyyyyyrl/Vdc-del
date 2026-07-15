#include "cgal_mesher.h"

#include "vdc/error.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/facets_in_complex_3_to_triangle_mesh.h>
#include <CGAL/make_mesh_3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <map>
#include <new>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace vdc::experimental {
namespace {

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using MeshDomain = CGAL::Labeled_mesh_domain_3<Kernel>;
using Triangulation =
    CGAL::Mesh_triangulation_3<MeshDomain, CGAL::Default, CGAL::Sequential_tag>::type;
using MeshComplex = CGAL::Mesh_complex_3_in_triangulation_3<Triangulation>;
using MeshCriteria = CGAL::Mesh_criteria_3<Triangulation>;
using SurfaceMesh = CGAL::Surface_mesh<Kernel::Point_3>;

[[nodiscard]] Error invalid_argument_error(std::string message) {
    return Error{ErrorCode::InvalidArgument, std::move(message), {}};
}

[[nodiscard]] Error invalid_grid_error(std::string message) {
    return Error{ErrorCode::InvalidGrid, std::move(message), {}};
}

[[nodiscard]] Error allocation_error(std::string message) {
    return Error{ErrorCode::AllocationOverflow, std::move(message), {}};
}

[[nodiscard]] Error meshing_error(std::string message, std::vector<std::string> context = {}) {
    return Error{ErrorCode::MeshingFailed, std::move(message), std::move(context)};
}

class PaddedScalarField {
  public:
    PaddedScalarField(const ScalarGrid &grid, double isovalue, double outside_scalar)
        : grid_(&grid), counts_(grid.shape().sample_counts), isovalue_(isovalue),
          outside_scalar_(outside_scalar) {}

    [[nodiscard]] double isovalue() const noexcept { return isovalue_; }

    [[nodiscard]] double scalar_at_node(std::ptrdiff_t x, std::ptrdiff_t y,
                                        std::ptrdiff_t z) const noexcept {
        if (x < 0 || y < 0 || z < 0 || x >= static_cast<std::ptrdiff_t>(counts_[0]) ||
            y >= static_cast<std::ptrdiff_t>(counts_[1]) ||
            z >= static_cast<std::ptrdiff_t>(counts_[2])) {
            return outside_scalar_;
        }
        return static_cast<double>(grid_->value_unchecked(
            static_cast<std::size_t>(x), static_cast<std::size_t>(y), static_cast<std::size_t>(z)));
    }

    [[nodiscard]] Point3d index_to_physical(Point3d point) const {
        return grid_->index_to_physical(point);
    }

    [[nodiscard]] double operator()(const Kernel::Point_3 &point) const {
        const Point3d index = grid_->physical_to_index(
            {CGAL::to_double(point.x()), CGAL::to_double(point.y()), CGAL::to_double(point.z())});
        return interpolate(index) - isovalue_;
    }

  private:
    [[nodiscard]] double interpolate(Point3d index) const noexcept {
        std::array<double, 3> coordinates{index.x, index.y, index.z};
        std::array<std::ptrdiff_t, 3> lower{};
        std::array<double, 3> fractions{};

        for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
            const double maximum = static_cast<double>(counts_[axis]);
            if (!std::isfinite(coordinates[axis]) || coordinates[axis] < -1.0 ||
                coordinates[axis] > maximum) {
                return outside_scalar_;
            }
            coordinates[axis] = std::clamp(coordinates[axis], -1.0, maximum);
            lower[axis] = static_cast<std::ptrdiff_t>(std::floor(coordinates[axis]));
            const std::ptrdiff_t maximum_lower = static_cast<std::ptrdiff_t>(counts_[axis]) - 1;
            lower[axis] = std::clamp(lower[axis], std::ptrdiff_t{-1}, maximum_lower);
            fractions[axis] = coordinates[axis] - static_cast<double>(lower[axis]);
        }

        double value = 0.0;
        for (std::ptrdiff_t dz = 0; dz < 2; ++dz) {
            for (std::ptrdiff_t dy = 0; dy < 2; ++dy) {
                for (std::ptrdiff_t dx = 0; dx < 2; ++dx) {
                    const double weight_x = dx == 0 ? 1.0 - fractions[0] : fractions[0];
                    const double weight_y = dy == 0 ? 1.0 - fractions[1] : fractions[1];
                    const double weight_z = dz == 0 ? 1.0 - fractions[2] : fractions[2];
                    value += weight_x * weight_y * weight_z *
                             scalar_at_node(lower[0] + dx, lower[1] + dy, lower[2] + dz);
                }
            }
        }
        return value;
    }

    const ScalarGrid *grid_;
    std::array<std::size_t, 3> counts_;
    double isovalue_;
    double outside_scalar_;
};

[[nodiscard]] Result<void> validate_options(const CgalMeshingOptions &options) {
    if (!std::isfinite(options.isovalue)) {
        return invalid_argument_error("CGAL mesher isovalue must be finite");
    }
    if (!std::isfinite(options.facet_angle_degrees) || options.facet_angle_degrees <= 0.0 ||
        options.facet_angle_degrees > 30.0) {
        return invalid_argument_error(
            "CGAL facet angle must be finite and in the interval (0, 30]");
    }
    if (!std::isfinite(options.facet_size) || options.facet_size <= 0.0) {
        return invalid_argument_error("CGAL facet size must be finite and positive");
    }
    if (!std::isfinite(options.facet_distance) || options.facet_distance <= 0.0) {
        return invalid_argument_error("CGAL facet distance must be finite and positive");
    }
    return Result<void>{};
}

[[nodiscard]] Result<std::pair<double, double>> scalar_range(const ScalarGrid &grid) {
    const auto &counts = grid.shape().sample_counts;
    for (std::size_t axis = 0; axis < counts.size(); ++axis) {
        if (counts[axis] < 2) {
            return invalid_grid_error(
                "CGAL meshing requires at least two samples on every grid axis");
        }
        if (counts[axis] > static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max())) {
            return allocation_error("CGAL mesher grid dimensions exceed signed index capacity");
        }
    }

    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (std::size_t z = 0; z < counts[2]; ++z) {
        for (std::size_t y = 0; y < counts[1]; ++y) {
            for (std::size_t x = 0; x < counts[0]; ++x) {
                const double value = static_cast<double>(grid.value_unchecked(x, y, z));
                if (!std::isfinite(value)) {
                    return invalid_grid_error("CGAL mesher input grid contains a non-finite value");
                }
                minimum = std::min(minimum, value);
                maximum = std::max(maximum, value);
            }
        }
    }
    return std::pair<double, double>{minimum, maximum};
}

[[nodiscard]] Result<std::vector<Point3d>> bipolar_edge_seed_points(
    const ScalarGrid &grid, const PaddedScalarField &field) {
    const auto &samples = grid.shape().sample_counts;
    std::vector<Point3d> seeds;

    // A trilinear cell can contain more than one disconnected surface patch,
    // and face-adjacent bipolar cells need not carry the same patch. Supplying
    // every unique bipolar halo edge is therefore the conservative way to
    // initialize all components without relying on CGAL's random ray seeding.
    for (std::size_t axis = 0; axis < samples.size(); ++axis) {
        std::array<std::size_t, 3> extents{};
        for (std::size_t dimension = 0; dimension < samples.size(); ++dimension) {
            extents[dimension] = samples[dimension] + (dimension == axis ? 1U : 2U);
        }

        for (std::size_t z = 0; z < extents[2]; ++z) {
            for (std::size_t y = 0; y < extents[1]; ++y) {
                for (std::size_t x = 0; x < extents[0]; ++x) {
                    std::array<std::ptrdiff_t, 3> first{
                        static_cast<std::ptrdiff_t>(x) - 1,
                        static_cast<std::ptrdiff_t>(y) - 1,
                        static_cast<std::ptrdiff_t>(z) - 1,
                    };
                    std::array<std::ptrdiff_t, 3> second = first;
                    ++second[axis];
                    const double first_value =
                        field.scalar_at_node(first[0], first[1], first[2]);
                    const double second_value =
                        field.scalar_at_node(second[0], second[1], second[2]);
                    if ((first_value < field.isovalue()) ==
                        (second_value < field.isovalue())) {
                        continue;
                    }

                    const double fraction = std::clamp(
                        (field.isovalue() - first_value) / (second_value - first_value),
                        0.0, 1.0);
                    Point3d index{static_cast<double>(first[0]),
                                  static_cast<double>(first[1]),
                                  static_cast<double>(first[2])};
                    if (axis == 0U) {
                        index.x += fraction;
                    } else if (axis == 1U) {
                        index.y += fraction;
                    } else {
                        index.z += fraction;
                    }
                    seeds.push_back(field.index_to_physical(index));
                }
            }
        }
    }

    if (seeds.empty()) {
        return meshing_error("The scalar grid contains no bipolar edges at the requested isovalue");
    }
    return seeds;
}

[[nodiscard]] Result<Mesh> convert_surface_mesh(const MeshComplex &complex) {
    SurfaceMesh surface;
    CGAL::facets_in_complex_3_to_triangle_mesh(complex, surface);
    if (surface.number_of_vertices() == 0 || surface.number_of_faces() == 0) {
        return meshing_error("CGAL Mesh_3 generated an empty boundary surface");
    }

    Mesh mesh;
    mesh.vertices.reserve(surface.number_of_vertices());
    mesh.triangles.reserve(surface.number_of_faces());
    std::map<SurfaceMesh::Vertex_index, MeshIndex> vertex_indices;

    for (const SurfaceMesh::Vertex_index vertex : surface.vertices()) {
        const Kernel::Point_3 &point = surface.point(vertex);
        const Point3d converted{
            CGAL::to_double(point.x()),
            CGAL::to_double(point.y()),
            CGAL::to_double(point.z()),
        };
        if (!std::isfinite(converted.x) || !std::isfinite(converted.y) ||
            !std::isfinite(converted.z)) {
            return meshing_error("CGAL Mesh_3 generated a non-finite surface vertex");
        }
        const MeshIndex index = static_cast<MeshIndex>(mesh.vertices.size());
        vertex_indices.emplace(vertex, index);
        mesh.vertices.push_back(converted);
    }

    for (const SurfaceMesh::Face_index face : surface.faces()) {
        std::array<MeshIndex, 3> triangle{};
        std::size_t corner = 0;
        SurfaceMesh::Halfedge_index halfedge = surface.halfedge(face);
        const SurfaceMesh::Halfedge_index first = halfedge;
        do {
            if (corner >= triangle.size()) {
                return meshing_error("CGAL Mesh_3 generated a non-triangular surface face");
            }
            const SurfaceMesh::Vertex_index vertex = surface.target(halfedge);
            const auto found = vertex_indices.find(vertex);
            if (found == vertex_indices.end()) {
                return meshing_error("CGAL surface conversion lost a face vertex");
            }
            triangle[corner++] = found->second;
            halfedge = surface.next(halfedge);
        } while (halfedge != first);
        if (corner != triangle.size()) {
            return meshing_error("CGAL Mesh_3 generated a non-triangular surface face");
        }
        mesh.triangles.push_back(triangle);
    }
    return mesh;
}

[[nodiscard]] Result<Mesh> generate_impl(const ScalarGrid &grid,
                                         const CgalMeshingOptions &options) {
    Result<void> option_validation = validate_options(options);
    if (!option_validation) {
        return option_validation.error();
    }

    Result<std::pair<double, double>> range_result = scalar_range(grid);
    if (!range_result) {
        return range_result.error();
    }
    const double minimum = range_result.value().first;
    const double maximum = range_result.value().second;
    if (!(options.isovalue > minimum && options.isovalue < maximum)) {
        return invalid_argument_error(
            "CGAL mesher isovalue must lie strictly inside the input scalar range");
    }

    const double outside_margin = std::max({1.0, std::abs(maximum), std::abs(options.isovalue)});
    const double outside_scalar = maximum + outside_margin;
    const PaddedScalarField field(grid, options.isovalue, outside_scalar);

    Result<std::vector<Point3d>> seed_result = bipolar_edge_seed_points(grid, field);
    if (!seed_result) {
        return seed_result.error();
    }

    const auto &sample_counts = grid.shape().sample_counts;
    const Point3d minimum_point = grid.index_to_physical({-1.0, -1.0, -1.0});
    const Point3d maximum_point = grid.index_to_physical({static_cast<double>(sample_counts[0]),
                                                          static_cast<double>(sample_counts[1]),
                                                          static_cast<double>(sample_counts[2])});
    const Kernel::Iso_cuboid_3 bounds(
        Kernel::Point_3(minimum_point.x, minimum_point.y, minimum_point.z),
        Kernel::Point_3(maximum_point.x, maximum_point.y, maximum_point.z));
    MeshDomain domain = MeshDomain::create_implicit_mesh_domain(field, bounds);

    using InitialPoint = std::tuple<Triangulation::Point, int, MeshDomain::Index>;
    std::vector<InitialPoint> initial_points;
    initial_points.reserve(seed_result.value().size());
    const MeshDomain::Index surface_index =
        domain.index_from_surface_patch_index(MeshDomain::Surface_patch_index{0, 1});
    for (const Point3d &point : seed_result.value()) {
        initial_points.emplace_back(
            Triangulation::Point(Kernel::Point_3(point.x, point.y, point.z)), 2, surface_index);
    }

    MeshCriteria criteria(CGAL::parameters::facet_angle(options.facet_angle_degrees)
                              .facet_size(options.facet_size)
                              .facet_distance(options.facet_distance));
    MeshComplex complex = CGAL::make_mesh_3<MeshComplex>(
        domain, criteria, CGAL::parameters::surface_only().initial_points(initial_points));
    return convert_surface_mesh(complex);
}

} // namespace

Result<Mesh> generate_cgal_surface_mesh(const ScalarGrid &grid, const CgalMeshingOptions &options) {
    try {
        return generate_impl(grid, options);
    } catch (const std::bad_alloc &) {
        return allocation_error("CGAL Mesh_3 exhausted memory while generating the surface");
    } catch (const std::exception &exception) {
        return meshing_error("CGAL Mesh_3 surface generation failed",
                             {"detail=" + std::string(exception.what())});
    } catch (...) {
        return meshing_error("CGAL Mesh_3 surface generation failed with an unknown exception");
    }
}

} // namespace vdc::experimental
