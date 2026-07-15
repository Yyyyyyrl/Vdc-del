#include "mesh/mesh_generation.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using vdc::MeshIndex;
using vdc::Point3d;
using vdc::cycles::CellId;
using vdc::cycles::Cycle;
using vdc::cycles::CycleAssignment;
using vdc::cycles::CycleAssignmentHash;
using vdc::cycles::CycleClosure;
using vdc::cycles::CycleId;
using vdc::cycles::CyclePositions;
using vdc::cycles::CycleTopology;
using vdc::cycles::FacetKey;
using vdc::cycles::FacetVertexKey;
using vdc::cycles::VertexId;

struct CapturingDiagnosticSink final : vdc::DiagnosticSink {
    std::vector<vdc::Diagnostic> diagnostics;

    void report(const vdc::Diagnostic &diagnostic) override { diagnostics.push_back(diagnostic); }
};

struct TetraMeshFixture {
    vdc::Delaunay triangulation;
    vdc::Cell_handle cell;
    std::array<vdc::Vertex_handle, 4> local_vertices{};
    CycleTopology topology;
    CyclePositions positions;
    std::vector<int> marked_facets;

    TetraMeshFixture() {
        const std::array<vdc::Point, 5> points{vdc::Point(0.0, 0.0, 0.0), vdc::Point(1.0, 0.0, 0.0),
                                               vdc::Point(0.0, 1.0, 0.0), vdc::Point(0.0, 0.0, 1.0),
                                               vdc::Point(0.2, 0.2, 0.2)};
        for (const vdc::Point &point : points) {
            triangulation.insert(point);
        }

        REQUIRE(triangulation.number_of_finite_cells() == 4);
        std::size_t cell_id = 1000;
        for (auto candidate = triangulation.finite_cells_begin();
             candidate != triangulation.finite_cells_end(); ++candidate) {
            candidate->info().metadata.id = CellId{cell_id++};
            candidate->info().metadata.sign = vdc::delaunay::CellSign::Negative;
            if (!triangulation.is_infinite(candidate->neighbor(0)) &&
                !triangulation.is_infinite(candidate->neighbor(1))) {
                cell = candidate;
            }
        }
        REQUIRE(cell != vdc::Cell_handle{});
        cell->info().metadata.id = CellId{17};
        cell->info().metadata.sign = vdc::delaunay::CellSign::Positive;

        for (auto vertex = triangulation.finite_vertices_begin();
             vertex != triangulation.finite_vertices_end(); ++vertex) {
            vertex->info().active = false;
        }
        for (int local = 0; local < 4; ++local) {
            vdc::Vertex_handle vertex = cell->vertex(local);
            local_vertices[static_cast<std::size_t>(local)] = vertex;
            vertex->info().metadata =
                vdc::delaunay::VertexMetadata{VertexId{static_cast<std::size_t>(100 + local)},
                                              vdc::delaunay::SiteKind::Surface, std::nullopt};
            vertex->info().active = false;
        }
    }

    [[nodiscard]] FacetKey facet(int facet_index) const {
        return FacetKey{CellId{17}, static_cast<std::uint8_t>(facet_index)};
    }

    [[nodiscard]] std::array<int, 3> facet_locals(int facet_index) const {
        std::array<int, 3> locals{};
        std::size_t output = 0;
        for (int local = 0; local < 4; ++local) {
            if (local != facet_index) {
                locals[output++] = local;
            }
        }
        return locals;
    }

    [[nodiscard]] FacetVertexKey facet_vertex(int facet_index, int local_vertex) const {
        const int anchor = (facet_index + 1) % 4;
        const int slot = (local_vertex - anchor + 4) % 4;
        return FacetVertexKey{facet(facet_index), static_cast<std::uint8_t>(slot)};
    }

    [[nodiscard]] CycleAssignment assignment(int facet_index, int local_vertex) const {
        return topology.facet_assignments.at(facet_vertex(facet_index, local_vertex));
    }

    void configure(std::vector<int> facets) {
        topology = CycleTopology{};
        positions = CyclePositions{};
        marked_facets = std::move(facets);
        std::sort(marked_facets.begin(), marked_facets.end());

        for (std::size_t facet_index = 0;
             facet_index < cell->info().metadata.isosurface_facets.size(); ++facet_index) {
            cell->info().metadata.isosurface_facets[facet_index] = false;
        }
        for (vdc::Vertex_handle vertex : local_vertices) {
            vertex->info().active = false;
        }

        for (int marked_facet : marked_facets) {
            cell->info().metadata.isosurface_facets[static_cast<std::size_t>(marked_facet)] = true;
            for (int local_vertex : facet_locals(marked_facet)) {
                vdc::Vertex_handle vertex = local_vertices[static_cast<std::size_t>(local_vertex)];
                vertex->info().active = true;
                const VertexId owner = vertex->info().metadata.id;
                auto &cycles = topology.cycles_by_vertex[owner];
                const CycleId cycle_id{cycles.size()};
                cycles.push_back(
                    Cycle{cycle_id, owner, {facet(marked_facet)}, CycleClosure::Closed});
                const CycleAssignment cycle_assignment{owner, cycle_id};
                topology.facet_assignments.emplace(facet_vertex(marked_facet, local_vertex),
                                                   cycle_assignment);

                const double seed = static_cast<double>(owner.value * 10U + cycle_id.value);
                positions.by_cycle.emplace(cycle_assignment,
                                           Point3d{seed + 0.125, seed + 0.25, seed + 0.5});
            }
        }
    }

    [[nodiscard]] std::vector<CycleAssignment> emitted_assignments() const {
        std::vector<CycleAssignment> assignments;
        for (auto vertex = triangulation.finite_vertices_begin();
             vertex != triangulation.finite_vertices_end(); ++vertex) {
            if (!vertex->info().active) {
                continue;
            }
            const auto *cycles = topology.cycles(vertex->info().metadata.id);
            REQUIRE(cycles != nullptr);
            for (const Cycle &cycle : *cycles) {
                assignments.push_back(CycleAssignment{cycle.owner, cycle.id});
            }
        }
        return assignments;
    }
};

[[nodiscard]] bool has_context(const vdc::Diagnostic &diagnostic, const char *value) {
    return std::find(diagnostic.context.begin(), diagnostic.context.end(), value) !=
           diagnostic.context.end();
}

} // namespace

TEST_CASE("surface mesh preserves legacy vertex facet and orientation order") {
    TetraMeshFixture fixture;
    fixture.configure({0, 1});

    std::vector<CycleAssignment> vertex_sources;
    const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                      fixture.positions, nullptr, &vertex_sources);
    REQUIRE(result);
    const vdc::Mesh &mesh = result.value();

    const std::vector<CycleAssignment> emitted = fixture.emitted_assignments();
    CHECK(vertex_sources == emitted);
    REQUIRE(mesh.vertices.size() == emitted.size());
    std::unordered_map<CycleAssignment, MeshIndex, CycleAssignmentHash> expected_indices;
    for (std::size_t index = 0; index < emitted.size(); ++index) {
        expected_indices.emplace(emitted[index], static_cast<MeshIndex>(index));
        const Point3d *expected = fixture.positions.find(emitted[index]);
        REQUIRE(expected != nullptr);
        CHECK(mesh.vertices[index].x == expected->x);
        CHECK(mesh.vertices[index].y == expected->y);
        CHECK(mesh.vertices[index].z == expected->z);
    }

    REQUIRE(mesh.triangles.size() == fixture.marked_facets.size());
    for (std::size_t triangle_index = 0; triangle_index < fixture.marked_facets.size();
         ++triangle_index) {
        const int facet_index = fixture.marked_facets[triangle_index];
        std::array<MeshIndex, 3> expected_triangle{};
        const std::array<int, 3> locals = fixture.facet_locals(facet_index);
        for (std::size_t corner = 0; corner < locals.size(); ++corner) {
            expected_triangle[corner] =
                expected_indices.at(fixture.assignment(facet_index, locals[corner]));
        }
        if ((facet_index % 2) != 0) {
            std::swap(expected_triangle[1], expected_triangle[2]);
        }
        CHECK(mesh.triangles[triangle_index] == expected_triangle);
    }
}

TEST_CASE("marked facets must retain positive-to-negative orientation") {
    SECTION("marked cell is not positive") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        fixture.cell->info().metadata.sign = vdc::delaunay::CellSign::Negative;

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("neighbor is not negative") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        REQUIRE_FALSE(fixture.triangulation.is_infinite(fixture.cell->neighbor(0)));
        fixture.cell->neighbor(0)->info().metadata.sign = vdc::delaunay::CellSign::Positive;

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }
}

TEST_CASE("surface mesh rejects incomplete owner cycle and position mappings") {
    SECTION("missing facet assignment") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(0)[0];
        fixture.topology.facet_assignments.erase(fixture.facet_vertex(0, local));

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("assignment references missing cycle") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(0)[0];
        fixture.topology.facet_assignments.at(fixture.facet_vertex(0, local)).cycle = CycleId{99};

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("active owner is absent") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(0)[0];
        fixture.topology.cycles_by_vertex.erase(
            fixture.local_vertices[static_cast<std::size_t>(local)]->info().metadata.id);

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("cycle position is absent") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(0)[0];
        fixture.positions.by_cycle.erase(fixture.assignment(0, local));

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("extra position is rejected") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        fixture.positions.by_cycle.emplace(CycleAssignment{VertexId{999}, CycleId{0}},
                                           Point3d{1.0, 2.0, 3.0});

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("extra facet assignment is rejected") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(1)[0];
        fixture.topology.facet_assignments.emplace(
            fixture.facet_vertex(1, local), fixture.assignment(0, fixture.facet_locals(0)[0]));

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("isolated extra cycle and position are rejected") {
        TetraMeshFixture fixture;
        fixture.configure({0});
        const int local = fixture.facet_locals(0)[0];
        const VertexId owner =
            fixture.local_vertices[static_cast<std::size_t>(local)]->info().metadata.id;
        auto &cycles = fixture.topology.cycles_by_vertex.at(owner);
        const CycleId extra_id{cycles.size()};
        cycles.push_back(Cycle{extra_id, owner, {fixture.facet(1)}, CycleClosure::Closed});
        fixture.positions.by_cycle.emplace(CycleAssignment{owner, extra_id},
                                           Point3d{1.0, 2.0, 3.0});

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("assignment to an existing non-containing cycle is rejected") {
        TetraMeshFixture fixture;
        fixture.configure({0, 1});
        const int shared_local = 2;
        const CycleAssignment second_cycle = fixture.assignment(1, shared_local);
        REQUIRE(second_cycle.cycle == CycleId{1});
        fixture.topology.facet_assignments.at(fixture.facet_vertex(0, shared_local)) = second_cycle;

        const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                          fixture.positions);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }
}

TEST_CASE("active dummy vertices are omitted from mesh ownership") {
    TetraMeshFixture fixture;
    fixture.configure({0});
    vdc::Vertex_handle opposite = fixture.local_vertices[0];
    REQUIRE_FALSE(opposite->info().active);
    opposite->info().active = true;
    opposite->info().metadata.kind = vdc::delaunay::SiteKind::Dummy;

    const auto result =
        vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology, fixture.positions);
    REQUIRE(result);
    CHECK(result.value().triangles.size() == 1);
}

TEST_CASE("surface mesh rejects repeated triangle indices") {
    TetraMeshFixture fixture;
    fixture.configure({0});
    const std::array<int, 3> locals = fixture.facet_locals(0);
    const CycleAssignment first = fixture.assignment(0, locals[0]);
    const CycleAssignment aliased_original = fixture.assignment(0, locals[1]);

    vdc::Vertex_handle aliased = fixture.local_vertices[static_cast<std::size_t>(locals[1])];
    aliased->info().metadata.id = first.owner;
    aliased->info().active = false;
    fixture.topology.cycles_by_vertex.erase(aliased_original.owner);
    fixture.positions.by_cycle.erase(aliased_original);
    fixture.topology.facet_assignments.at(fixture.facet_vertex(0, locals[1])) = first;

    const auto result =
        vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology, fixture.positions);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    CHECK(result.error().message.find("duplicate indices") != std::string::npos);
}

TEST_CASE("coordinate-collapsed triangles are diagnosed but retained") {
    TetraMeshFixture fixture;
    fixture.configure({0});
    const std::array<int, 3> locals = fixture.facet_locals(0);
    const CycleAssignment first = fixture.assignment(0, locals[0]);
    const CycleAssignment second = fixture.assignment(0, locals[1]);
    REQUIRE(fixture.positions.find(first) != nullptr);
    REQUIRE(fixture.positions.find(second) != nullptr);
    *fixture.positions.find(second) = *fixture.positions.find(first);

    CapturingDiagnosticSink sink;
    const auto result = vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology,
                                                      fixture.positions, &sink);

    REQUIRE(result);
    REQUIRE(result.value().triangles.size() == 1);
    REQUIRE(sink.diagnostics.size() == 1);
    CHECK(sink.diagnostics[0].severity == vdc::DiagnosticSeverity::Warning);
    CHECK(sink.diagnostics[0].code == "mesh.coordinate_collapsed_triangle");
    CHECK(has_context(sink.diagnostics[0], "cell=17"));
    CHECK(has_context(sink.diagnostics[0], "facet=0"));
}

TEST_CASE("surface mesh rejects nonfinite positions") {
    TetraMeshFixture fixture;
    fixture.configure({0});
    const int local = fixture.facet_locals(0)[0];
    Point3d *position = fixture.positions.find(fixture.assignment(0, local));
    REQUIRE(position != nullptr);
    position->x = std::numeric_limits<double>::quiet_NaN();

    const auto result =
        vdc::mesh::build_surface_mesh(fixture.triangulation, fixture.topology, fixture.positions);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
}

TEST_CASE("physical conversion applies nonzero origin and nonuniform spacing once") {
    const vdc::Mesh index_mesh{{{1.0, 2.0, 3.0}, {-4.0, 0.5, 0.0}, {0.0, 0.0, 0.0}}, {{{0, 1, 2}}}};
    const vdc::GridTransform transform{{10.0, -4.0, 2.5}, {0.5, 2.0, 4.0}};

    const auto result = vdc::mesh::convert_mesh_to_physical_coordinates(index_mesh, transform);
    REQUIRE(result);
    const vdc::Mesh &physical = result.value();
    REQUIRE(physical.vertices.size() == 3);
    CHECK(physical.vertices[0].x == 10.5);
    CHECK(physical.vertices[0].y == 0.0);
    CHECK(physical.vertices[0].z == 14.5);
    CHECK(physical.vertices[1].x == 8.0);
    CHECK(physical.vertices[1].y == -3.0);
    CHECK(physical.vertices[1].z == 2.5);
    CHECK(physical.vertices[2].x == 10.0);
    CHECK(physical.vertices[2].y == -4.0);
    CHECK(physical.vertices[2].z == 2.5);
    CHECK(physical.triangles == index_mesh.triangles);

    // Conversion is value-based; the index-space input is not modified or
    // inadvertently transformed a second time.
    CHECK(index_mesh.vertices[0].x == 1.0);
    CHECK(index_mesh.vertices[0].y == 2.0);
    CHECK(index_mesh.vertices[0].z == 3.0);
}

TEST_CASE("physical conversion rejects invalid or nonfinite coordinates") {
    const vdc::Mesh valid_mesh{{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 9.0}}, {{{0, 1, 2}}}};

    SECTION("invalid transform") {
        vdc::GridTransform transform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
        transform.spacing[1] = 0.0;
        const auto result = vdc::mesh::convert_mesh_to_physical_coordinates(valid_mesh, transform);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::InvalidGrid);
    }

    SECTION("nonfinite input vertex") {
        vdc::Mesh mesh = valid_mesh;
        mesh.vertices[1].z = std::numeric_limits<double>::infinity();
        const auto result = vdc::mesh::convert_mesh_to_physical_coordinates(
            std::move(mesh), vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}});
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }

    SECTION("conversion overflow") {
        vdc::Mesh mesh = valid_mesh;
        mesh.vertices[0].x = std::numeric_limits<double>::max();
        const auto result = vdc::mesh::convert_mesh_to_physical_coordinates(
            std::move(mesh), vdc::GridTransform{{0.0, 0.0, 0.0}, {2.0, 1.0, 1.0}});
        REQUIRE_FALSE(result);
        CHECK(result.error().code == vdc::ErrorCode::IncompleteMesh);
    }
}
