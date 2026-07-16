//! @file mesh_generation.cpp
//! @brief Validated construction and physical conversion of surface meshes.

#include "mesh/mesh_generation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vdc::mesh {
namespace {

struct OwnerMeshRange {
    MeshIndex first = 0;
    std::size_t cycle_count = 0;
    const std::vector<cycles::Cycle> *cycles = nullptr;
};

using OwnerMeshRangeMap =
    std::unordered_map<cycles::VertexId, OwnerMeshRange, cycles::StrongIdHash<cycles::VertexId>>;

[[nodiscard]] Error incomplete_mesh_error(std::string message,
                                          std::vector<std::string> context = {}) {
    return Error{ErrorCode::IncompleteMesh, std::move(message), std::move(context)};
}

[[nodiscard]] std::string facet_context(cycles::FacetKey facet) {
    return "cell=" + std::to_string(facet.cell.value) +
           ",facet=" + std::to_string(static_cast<unsigned int>(facet.facet_index));
}

[[nodiscard]] std::string assignment_context(cycles::CycleAssignment assignment) {
    return "owner=" + std::to_string(assignment.owner.value) +
           ",cycle=" + std::to_string(assignment.cycle.value);
}

[[nodiscard]] bool finite(Point3d point) noexcept {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
}

[[nodiscard]] bool same_position(const Point3d &first, const Point3d &second) noexcept {
    return first.x == second.x && first.y == second.y && first.z == second.z;
}

[[nodiscard]] bool has_distinct_indices(const std::array<MeshIndex, 3> &triangle) noexcept {
    return triangle[0] != triangle[1] && triangle[1] != triangle[2] && triangle[0] != triangle[2];
}

[[nodiscard]] bool valid_mesh_index(MeshIndex index, std::size_t count) noexcept {
    if constexpr (sizeof(MeshIndex) > sizeof(std::size_t)) {
        if (index > static_cast<MeshIndex>(std::numeric_limits<std::size_t>::max())) {
            return false;
        }
    }
    return static_cast<std::size_t>(index) < count;
}

[[nodiscard]] std::array<int, 3> facet_local_vertices(int facet_index) noexcept {
    std::array<int, 3> locals{};
    std::size_t output = 0;
    for (int local = 0; local < 4; ++local) {
        if (local != facet_index) {
            locals[output++] = local;
        }
    }
    return locals;
}

[[nodiscard]] std::uint8_t facet_vertex_slot(int facet_index, int local_vertex) noexcept {
    const int anchor = (facet_index + 1) % 4;
    return static_cast<std::uint8_t>((local_vertex - anchor + 4) % 4);
}

void report_collapsed_triangle(DiagnosticSink *diagnostics, cycles::FacetKey facet,
                               const std::array<cycles::CycleAssignment, 3> &assignments,
                               std::size_t triangle_index) {
    if (diagnostics == nullptr) {
        return;
    }

    Diagnostic diagnostic;
    diagnostic.severity = DiagnosticSeverity::Warning;
    diagnostic.code = "mesh.coordinate_collapsed_triangle";
    diagnostic.message = "Triangle has distinct mesh indices but duplicate vertex coordinates";
    diagnostic.context = {
        "cell=" + std::to_string(facet.cell.value),
        "facet=" + std::to_string(static_cast<unsigned int>(facet.facet_index)),
        "triangle=" + std::to_string(triangle_index),
        "vertices=" + std::to_string(assignments[0].owner.value) + "," +
            std::to_string(assignments[1].owner.value) + "," +
            std::to_string(assignments[2].owner.value),
        "cycles=" + std::to_string(assignments[0].cycle.value) + "," +
            std::to_string(assignments[1].cycle.value) + "," +
            std::to_string(assignments[2].cycle.value),
    };
    diagnostics->report(diagnostic);
}

} // namespace

Result<Mesh> build_surface_mesh(const Delaunay &triangulation,
                                const cycles::CycleTopology &topology,
                                const cycles::CyclePositions &positions,
                                DiagnosticSink *diagnostics,
                                std::vector<cycles::CycleAssignment> *vertex_sources,
                                MeshInputValidation validation) {
    try {
        const bool validate_inputs = validation == MeshInputValidation::Validate;
        Mesh mesh;
        mesh.vertices.reserve(positions.size());
        if (vertex_sources != nullptr) {
            vertex_sources->clear();
            vertex_sources->reserve(positions.size());
        }

        // Production Delaunay IDs are dense. Keep an overflow map so this
        // public boundary still diagnoses externally assembled sparse IDs
        // without paying an owner-hash lookup for every triangle corner.
        std::vector<OwnerMeshRange> dense_mesh_ranges(triangulation.number_of_vertices());
        OwnerMeshRangeMap sparse_mesh_ranges;
        std::size_t emitted_owner_count = 0;
        std::size_t expected_assignment_count = 0;
        std::size_t ordered_position_index = 0;

        // Preserve the legacy vertex order: CGAL finite-vertex iteration followed
        // by the dense owner-local cycle order.
        for (auto vertex = triangulation.finite_vertices_begin();
             vertex != triangulation.finite_vertices_end(); ++vertex) {
            if (!vertex->info().active || vertex->info().is_dummy()) {
                continue;
            }

            const cycles::VertexId owner = vertex->info().metadata.id;
            if (!owner.valid()) {
                return incomplete_mesh_error("An active Delaunay vertex has an invalid owner ID");
            }
            const std::vector<cycles::Cycle> *owner_cycles = topology.cycles(owner);
            if (owner_cycles == nullptr || owner_cycles->empty()) {
                return incomplete_mesh_error("An active Delaunay vertex has no cycle topology",
                                             {"owner=" + std::to_string(owner.value)});
            }
            if constexpr (sizeof(std::size_t) > sizeof(MeshIndex)) {
                if (mesh.vertices.size() >
                    static_cast<std::size_t>(std::numeric_limits<MeshIndex>::max())) {
                    return incomplete_mesh_error(
                        "Mesh vertex count exceeds the index representation");
                }
            }
            const OwnerMeshRange owner_range{static_cast<MeshIndex>(mesh.vertices.size()),
                                             owner_cycles->size(), owner_cycles};
            bool inserted = false;
            if (owner.value < dense_mesh_ranges.size()) {
                OwnerMeshRange &range = dense_mesh_ranges[owner.value];
                inserted = range.cycles == nullptr;
                if (inserted) {
                    range = owner_range;
                }
            } else {
                inserted = sparse_mesh_ranges.emplace(owner, owner_range).second;
            }
            if (!inserted) {
                return incomplete_mesh_error(
                    "Active Delaunay vertices do not have unique owner IDs",
                    {"owner=" + std::to_string(owner.value)});
            }
            ++emitted_owner_count;

            for (std::size_t cycle_index = 0; cycle_index < owner_cycles->size(); ++cycle_index) {
                const cycles::Cycle &cycle = (*owner_cycles)[cycle_index];
                if (validate_inputs) {
                    if (cycle.owner != owner || !cycle.id.valid() ||
                        cycle.id.value != cycle_index || cycle.facets.empty()) {
                        return incomplete_mesh_error("Cycle topology is not dense and owner-local",
                                                     {"owner=" + std::to_string(owner.value),
                                                      "cycle=" + std::to_string(cycle_index)});
                    }
                    for (const cycles::FacetKey facet : cycle.facets) {
                        if (!facet.cell.valid() || facet.facet_index >= 4U) {
                            return incomplete_mesh_error(
                                "Cycle topology contains an invalid facet",
                                {assignment_context(cycles::CycleAssignment{owner, cycle.id})});
                        }
                        if (expected_assignment_count == std::numeric_limits<std::size_t>::max()) {
                            return incomplete_mesh_error("Cycle assignment count overflows size_t");
                        }
                        ++expected_assignment_count;
                    }
                }

                const cycles::CycleAssignment assignment{owner, cycle.id};
                const Point3d *position = nullptr;
                if (!validate_inputs && ordered_position_index < positions.entries().size()) {
                    const cycles::CyclePosition &ordered =
                        positions.entries()[ordered_position_index];
                    if (ordered.assignment == assignment) {
                        position = &ordered.position;
                    }
                } else if (validate_inputs) {
                    position = positions.find(assignment);
                }
                if (position == nullptr) {
                    return incomplete_mesh_error("A cycle has no isovertex position",
                                                 {assignment_context(assignment)});
                }
                ++ordered_position_index;
                if (!finite(*position)) {
                    return incomplete_mesh_error("A cycle position contains a nonfinite coordinate",
                                                 {assignment_context(assignment)});
                }
                if constexpr (sizeof(std::size_t) > sizeof(MeshIndex)) {
                    if (mesh.vertices.size() >
                        static_cast<std::size_t>(std::numeric_limits<MeshIndex>::max())) {
                        return incomplete_mesh_error(
                            "Mesh vertex count exceeds the index representation");
                    }
                }

                mesh.vertices.push_back(*position);
                if (vertex_sources != nullptr) {
                    vertex_sources->push_back(assignment);
                }
            }
        }

        // Every emitted owner's cycles and positions were validated while
        // preserving Delaunay iteration order above. Exact map cardinalities
        // now prove that neither topology nor positions contain an unvisited
        // owner/cycle without repeating the full topology traversal.
        if (topology.cycles_by_vertex.size() != emitted_owner_count) {
            return incomplete_mesh_error(
                "Cycle topology contains an owner that was not emitted",
                {"topology_owners=" + std::to_string(topology.cycles_by_vertex.size()),
                 "emitted_owners=" + std::to_string(emitted_owner_count)});
        }
        if (positions.size() != mesh.vertices.size()) {
            return incomplete_mesh_error(
                "Cycle positions and emitted mesh vertices have different counts",
                {"positions=" + std::to_string(positions.size()),
                 "emitted_vertices=" + std::to_string(mesh.vertices.size())});
        }
        if (mesh.vertices.size() > std::numeric_limits<std::size_t>::max() / 2U) {
            return incomplete_mesh_error("Mesh triangle reservation would overflow size_t");
        }
        mesh.triangles.reserve(mesh.vertices.size() * 2U);
        std::size_t marked_facet_count = 0;

        // Preserve the legacy facet order and its even/odd CGAL winding rule.
        for (auto cell = triangulation.finite_cells_begin();
             cell != triangulation.finite_cells_end(); ++cell) {
            for (int facet_index = 0; facet_index < 4; ++facet_index) {
                if (!cell->info()
                         .metadata.isosurface_facets[static_cast<std::size_t>(facet_index)]) {
                    continue;
                }
                ++marked_facet_count;

                const Cell_handle neighbor = cell->neighbor(facet_index);
                if (validate_inputs &&
                    (cell->info().metadata.sign != delaunay::CellSign::Positive ||
                     triangulation.is_infinite(neighbor) ||
                     neighbor->info().metadata.sign != delaunay::CellSign::Negative)) {
                    return incomplete_mesh_error(
                        "A marked facet is not oriented from a positive cell to a negative cell",
                        {"cell=" + std::to_string(cell->info().metadata.id.value),
                         "facet=" + std::to_string(facet_index)});
                }

                const cycles::FacetKey facet{cell->info().metadata.id,
                                             static_cast<std::uint8_t>(facet_index)};
                if (!facet.cell.valid()) {
                    return incomplete_mesh_error("A marked isosurface facet has an invalid cell ID",
                                                 {"facet=" + std::to_string(facet_index)});
                }
                std::array<MeshIndex, 3> triangle{};
                std::array<cycles::CycleAssignment, 3> assignments{};
                const std::array<int, 3> locals = facet_local_vertices(facet_index);
                for (std::size_t corner = 0; corner < locals.size(); ++corner) {
                    const int local_vertex = locals[corner];
                    const Vertex_handle owner_handle = cell->vertex(local_vertex);
                    const cycles::VertexId owner = owner_handle->info().metadata.id;
                    const cycles::FacetVertexKey key{facet,
                                                     facet_vertex_slot(facet_index, local_vertex)};

                    const OwnerMeshRange *owner_range = nullptr;
                    if (owner.value < dense_mesh_ranges.size()) {
                        const OwnerMeshRange &dense_range = dense_mesh_ranges[owner.value];
                        if (dense_range.cycles != nullptr) {
                            owner_range = &dense_range;
                        }
                    } else {
                        const auto sparse_range = sparse_mesh_ranges.find(owner);
                        if (sparse_range != sparse_mesh_ranges.end()) {
                            owner_range = &sparse_range->second;
                        }
                    }

                    // In validated topology a sole owner-local cycle necessarily
                    // owns every marked facet incident on that owner. This common
                    // path avoids a facet-assignment hash lookup while preserving
                    // explicit assignment checks at the public validation boundary.
                    cycles::CycleAssignment sole_cycle_assignment;
                    const cycles::CycleAssignment *assignment = nullptr;
                    if (!validate_inputs && owner_range != nullptr &&
                        owner_range->cycle_count == 1U) {
                        sole_cycle_assignment = {owner, cycles::CycleId{0}};
                        assignment = &sole_cycle_assignment;
                    } else {
                        assignment = topology.assignment(key);
                    }
                    if (assignment == nullptr) {
                        return incomplete_mesh_error(
                            "A marked facet vertex has no cycle assignment",
                            {facet_context(facet),
                             "slot=" + std::to_string(static_cast<unsigned int>(key.vertex_slot)),
                             "owner=" + std::to_string(owner.value)});
                    }
                    if (!owner.valid() || assignment->owner != owner) {
                        return incomplete_mesh_error(
                            "A marked facet assignment references the wrong owner",
                            {facet_context(facet),
                             "slot=" + std::to_string(static_cast<unsigned int>(key.vertex_slot)),
                             "expected_owner=" + std::to_string(owner.value),
                             assignment_context(*assignment)});
                    }

                    // CycleTopology owns facet-membership validation. Owner
                    // cycles were already proved dense while emitting their
                    // contiguous mesh ranges, so the local cycle ID gives the
                    // mesh index without another assignment hash table.
                    if (owner_range == nullptr || !assignment->cycle.valid() ||
                        assignment->cycle.value >= owner_range->cycle_count ||
                        owner_range->cycles == nullptr) {
                        return incomplete_mesh_error(
                            "A marked facet assignment references a missing cycle",
                            {facet_context(facet), assignment_context(*assignment)});
                    }
                    if (validate_inputs) {
                        const cycles::Cycle &assigned_cycle =
                            (*owner_range->cycles)[assignment->cycle.value];
                        if (std::find(assigned_cycle.facets.begin(), assigned_cycle.facets.end(),
                                      facet) == assigned_cycle.facets.end()) {
                            return incomplete_mesh_error(
                                "A marked facet assignment references a cycle that does not "
                                "contain the facet",
                                {facet_context(facet), assignment_context(*assignment)});
                        }
                    }
                    const MeshIndex mesh_index = owner_range->first + assignment->cycle.value;
                    if (!valid_mesh_index(mesh_index, mesh.vertices.size())) {
                        return incomplete_mesh_error(
                            "A marked facet assignment produced an invalid mesh index",
                            {facet_context(facet), assignment_context(*assignment)});
                    }
                    triangle[corner] = mesh_index;
                    assignments[corner] = *assignment;
                }

                if (!has_distinct_indices(triangle)) {
                    return incomplete_mesh_error(
                        "A marked facet maps to a triangle with duplicate indices",
                        {facet_context(facet), "indices=" + std::to_string(triangle[0]) + "," +
                                                   std::to_string(triangle[1]) + "," +
                                                   std::to_string(triangle[2])});
                }

                if ((facet_index % 2) != 0) {
                    std::swap(triangle[1], triangle[2]);
                    std::swap(assignments[1], assignments[2]);
                }
                mesh.triangles.push_back(triangle);

                const Point3d &first = mesh.vertices[static_cast<std::size_t>(triangle[0])];
                const Point3d &second = mesh.vertices[static_cast<std::size_t>(triangle[1])];
                const Point3d &third = mesh.vertices[static_cast<std::size_t>(triangle[2])];
                if (same_position(first, second) || same_position(second, third) ||
                    same_position(first, third)) {
                    report_collapsed_triangle(diagnostics, facet, assignments,
                                              mesh.triangles.size() - 1U);
                }
            }
        }

        // Every vertex and triangle is validated at the point it is emitted;
        // only the aggregate facet-coverage invariant remains here.
        if (mesh.triangles.size() != marked_facet_count) {
            return incomplete_mesh_error(
                "Emitted triangle count does not match the marked-facet count",
                {"marked_facets=" + std::to_string(marked_facet_count),
                 "triangles=" + std::to_string(mesh.triangles.size())});
        }
        if (validate_inputs && topology.facet_assignments.size() != expected_assignment_count) {
            return incomplete_mesh_error(
                "Cycle facets and facet assignments have different counts",
                {"cycle_facets=" + std::to_string(expected_assignment_count),
                 "facet_assignments=" + std::to_string(topology.facet_assignments.size())});
        }
        if (marked_facet_count > std::numeric_limits<std::size_t>::max() / 3U ||
            topology.facet_assignments.size() != marked_facet_count * 3U) {
            return incomplete_mesh_error(
                "Marked facets and facet assignments are not one-to-one",
                {"marked_facets=" + std::to_string(marked_facet_count),
                 "facet_assignments=" + std::to_string(topology.facet_assignments.size())});
        }
        return mesh;
    } catch (const std::exception &exception) {
        return incomplete_mesh_error("Mesh construction failed",
                                     {std::string("exception=") + exception.what()});
    } catch (...) {
        return incomplete_mesh_error("Mesh construction failed with an unknown exception");
    }
}

Result<Mesh> convert_mesh_to_physical_coordinates(Mesh mesh, const GridTransform &transform,
                                                  MeshInputValidation validation) {
    try {
        for (std::size_t axis = 0; axis < transform.origin.size(); ++axis) {
            if (!std::isfinite(transform.origin[axis])) {
                return Error{ErrorCode::InvalidGrid,
                             "Mesh coordinate transform has a nonfinite origin",
                             {"axis=" + std::to_string(axis)}};
            }
            if (!std::isfinite(transform.spacing[axis]) || transform.spacing[axis] <= 0.0) {
                return Error{ErrorCode::InvalidGrid,
                             "Mesh coordinate transform has invalid spacing",
                             {"axis=" + std::to_string(axis)}};
            }
        }

        if (validation == MeshInputValidation::Validate) {
            for (std::size_t triangle = 0; triangle < mesh.triangles.size(); ++triangle) {
                const auto &indices = mesh.triangles[triangle];
                if (!has_distinct_indices(indices)) {
                    return incomplete_mesh_error(
                        "Mesh triangle references a duplicate vertex index",
                        {"triangle=" + std::to_string(triangle)});
                }
                for (std::size_t corner = 0; corner < indices.size(); ++corner) {
                    if (!valid_mesh_index(indices[corner], mesh.vertices.size())) {
                        return incomplete_mesh_error(
                            "Mesh triangle index is out of bounds",
                            {"triangle=" + std::to_string(triangle),
                             "corner=" + std::to_string(corner),
                             "index=" + std::to_string(indices[corner]),
                             "vertices=" + std::to_string(mesh.vertices.size())});
                    }
                }
            }
        }

        for (std::size_t index = 0; index < mesh.vertices.size(); ++index) {
            Point3d &point = mesh.vertices[index];
            point = Point3d{
                transform.origin[0] + point.x * transform.spacing[0],
                transform.origin[1] + point.y * transform.spacing[1],
                transform.origin[2] + point.z * transform.spacing[2],
            };
            if (!finite(point)) {
                return incomplete_mesh_error(
                    "Physical coordinate conversion produced a nonfinite vertex",
                    {"mesh_vertex=" + std::to_string(index)});
            }
        }

        // Triangle connectivity is unchanged and each transformed coordinate
        // was checked inline, so a second full validation pass is redundant.
        return mesh;
    } catch (const std::exception &exception) {
        return incomplete_mesh_error("Physical mesh conversion failed",
                                     {std::string("exception=") + exception.what()});
    } catch (...) {
        return incomplete_mesh_error("Physical mesh conversion failed with an unknown exception");
    }
}

} // namespace vdc::mesh
