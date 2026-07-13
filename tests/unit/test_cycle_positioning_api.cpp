#include "cycles/cycle_positioning.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <tuple>
#include <vector>

namespace {

using vdc::cycles::CellId;
using vdc::cycles::Cycle;
using vdc::cycles::CycleAssignment;
using vdc::cycles::CycleClosure;
using vdc::cycles::CycleId;
using vdc::cycles::CycleIsovertexOptions;
using vdc::cycles::CycleTopology;
using vdc::cycles::FacetKey;
using vdc::cycles::FacetVertexKey;
using vdc::cycles::ResolutionStatus;
using vdc::cycles::ResolutionStrategy;
using vdc::cycles::VertexId;

struct TetraFixture {
    Delaunay triangulation;
    Vertex_handle owner;
    Cell_handle cell;
    std::array<int, 2> owner_facets{};
    std::array<std::uint8_t, 2> owner_slots{};
    vdc::ScalarGrid grid{
        vdc::GridShape{{2, 2, 2}},
        vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
        std::vector<float>(8, 0.0F)};

    TetraFixture()
    {
        const std::array<Point, 4> points{
            Point(0.0, 0.0, 0.0),
            Point(1.0, 0.0, 0.0),
            Point(0.0, 1.0, 0.0),
            Point(0.0, 0.0, 1.0)};
        for (const Point& point : points) {
            triangulation.insert(point);
        }

        std::vector<Vertex_handle> vertices;
        for (auto vertex = triangulation.finite_vertices_begin();
             vertex != triangulation.finite_vertices_end(); ++vertex) {
            vertices.push_back(vertex);
        }
        std::sort(vertices.begin(), vertices.end(), [](Vertex_handle first, Vertex_handle second) {
            return std::tuple{
                       first->point().x(), first->point().y(), first->point().z()} <
                   std::tuple{
                       second->point().x(), second->point().y(), second->point().z()};
        });
        for (std::size_t index = 0; index < vertices.size(); ++index) {
            vertices[index]->info().metadata = vdc::delaunay::VertexMetadata{
                VertexId{index},
                vdc::delaunay::SiteKind::Surface,
                vdc::Point3d{
                    vertices[index]->point().x(),
                    vertices[index]->point().y(),
                    vertices[index]->point().z()}};
            if (vertices[index]->point() == points[0]) {
                owner = vertices[index];
            }
        }
        REQUIRE(owner != Vertex_handle());
        owner->info().active = true;

        REQUIRE(triangulation.number_of_finite_cells() == 1);
        cell = triangulation.finite_cells_begin();
        cell->info().metadata.id = CellId{0};

        int owner_local = -1;
        for (int local = 0; local < 4; ++local) {
            if (cell->vertex(local) == owner) {
                owner_local = local;
                break;
            }
        }
        REQUIRE(owner_local >= 0);
        owner_facets = {
            (owner_local + 1) % 4,
            (owner_local + 2) % 4};
        for (std::size_t index = 0; index < owner_facets.size(); ++index) {
            const int facet = owner_facets[index];
            cell->info().metadata.isosurface_facets[static_cast<std::size_t>(facet)] = true;
            for (int slot = 0; slot < 3; ++slot) {
                if (cell->vertex((facet + 1 + slot) % 4) == owner) {
                    owner_slots[index] = static_cast<std::uint8_t>(slot);
                    break;
                }
            }
        }
    }

    [[nodiscard]] FacetKey facet(const std::size_t index) const
    {
        return FacetKey{
            CellId{0}, static_cast<std::uint8_t>(owner_facets[index])};
    }

    [[nodiscard]] FacetVertexKey facet_vertex(const std::size_t index) const
    {
        return FacetVertexKey{facet(index), owner_slots[index]};
    }

    [[nodiscard]] CycleTopology one_cycle_topology(const bool two_facets) const
    {
        CycleTopology topology;
        Cycle cycle{
            CycleId{0},
            owner->info().metadata.id,
            {facet(0)},
            CycleClosure::Closed};
        if (two_facets) {
            cycle.facets.push_back(facet(1));
        }
        topology.cycles_by_vertex.emplace(
            owner->info().metadata.id, std::vector<Cycle>{cycle});
        topology.facet_assignments.emplace(
            facet_vertex(0),
            CycleAssignment{owner->info().metadata.id, CycleId{0}});
        if (two_facets) {
            topology.facet_assignments.emplace(
                facet_vertex(1),
                CycleAssignment{owner->info().metadata.id, CycleId{0}});
        }
        return topology;
    }

    [[nodiscard]] CycleTopology two_cycle_topology() const
    {
        CycleTopology topology;
        topology.cycles_by_vertex.emplace(
            owner->info().metadata.id,
            std::vector<Cycle>{
                Cycle{CycleId{0}, owner->info().metadata.id, {facet(0)},
                      CycleClosure::Closed},
                Cycle{CycleId{1}, owner->info().metadata.id, {facet(1)},
                      CycleClosure::Closed}});
        topology.facet_assignments.emplace(
            facet_vertex(0),
            CycleAssignment{owner->info().metadata.id, CycleId{0}});
        topology.facet_assignments.emplace(
            facet_vertex(1),
            CycleAssignment{owner->info().metadata.id, CycleId{1}});
        return topology;
    }
};

} // namespace

TEST_CASE("missing cycle assignment fails before legacy positions are mutated")
{
    TetraFixture fixture;
    CycleTopology topology = fixture.one_cycle_topology(false);
    topology.facet_assignments.clear();
    fixture.owner->info().facet_cycles = {
        {{0, fixture.owner_facets[0]}}};
    const Point sentinel(9.0, 8.0, 7.0);
    fixture.owner->info().cycle_isovertices = {sentinel};

    const auto result = vdc::cycles::compute_cycle_positions(
        fixture.triangulation, fixture.grid, topology, 0.0F,
        CycleIsovertexOptions{});

    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::CycleResolutionFailed);
    REQUIRE(fixture.owner->info().cycle_isovertices.size() == 1);
    CHECK(fixture.owner->info().cycle_isovertices[0] == sentinel);
}

TEST_CASE("reordered legacy cycle fails before legacy positions are mutated")
{
    TetraFixture fixture;
    const CycleTopology topology = fixture.one_cycle_topology(true);
    fixture.owner->info().facet_cycles = {{
        {0, fixture.owner_facets[1]},
        {0, fixture.owner_facets[0]}}};
    const Point sentinel(6.0, 5.0, 4.0);
    fixture.owner->info().cycle_isovertices = {sentinel};

    const auto result = vdc::cycles::compute_cycle_positions(
        fixture.triangulation, fixture.grid, topology, 0.0F,
        CycleIsovertexOptions{});

    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::CycleResolutionFailed);
    REQUIRE(fixture.owner->info().cycle_isovertices.size() == 1);
    CHECK(fixture.owner->info().cycle_isovertices[0] == sentinel);
}

TEST_CASE("forced-site unresolved outcome reports no geometric strategy")
{
    TetraFixture fixture;
    const CycleTopology topology = fixture.two_cycle_topology();
    fixture.owner->info().facet_cycles = {
        {{0, fixture.owner_facets[0]}},
        {{0, fixture.owner_facets[1]}}};
    CycleIsovertexOptions options;
    options.position_multi_isov_on_delv = true;

    const auto result = vdc::cycles::compute_cycle_positions(
        fixture.triangulation, fixture.grid, topology, 0.0F, options);

    REQUIRE(result);
    CHECK(result.value().status == ResolutionStatus::UNRESOLVED);
    CHECK(result.value().strategy == ResolutionStrategy::NONE);
    REQUIRE(result.value().diagnostics.size() == 1);
    CHECK(result.value().diagnostics[0].code ==
          "cycle.self_intersection_unresolved");
    CHECK(result.value().statistics.self_intersection_detected == 1);
    CHECK(result.value().statistics.self_intersection_unresolved == 1);
    CHECK(result.value().statistics.had_unresolved);
}
