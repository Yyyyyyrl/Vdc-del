#include "cycles/cycle_positioning.h"
#include "vdc_debug.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using vdc::cycles::CellId;
using vdc::cycles::Cycle;
using vdc::cycles::CycleAssignment;
using vdc::cycles::CycleClosure;
using vdc::cycles::CycleId;
using vdc::cycles::CycleIsovertexOptions;
using vdc::cycles::CycleResolutionObserver;
using vdc::cycles::CycleTopology;
using vdc::cycles::FacetKey;
using vdc::cycles::FacetVertexKey;
using vdc::cycles::ResolutionStatus;
using vdc::cycles::ResolutionStrategy;
using vdc::cycles::VertexId;

class RecordingObserver final : public CycleResolutionObserver {
  public:
    [[nodiscard]] bool traces_vertex(int) const noexcept override { return true; }
    [[nodiscard]] bool traces_intersection_details() const noexcept override { return true; }
    [[nodiscard]] bool logs_unresolved_vertices() const noexcept override { return true; }
    [[nodiscard]] bool logs_within_cycle_vertices() const noexcept override { return true; }

    void record_positioning_plan(const vdc::cycles::PositioningPlan &) noexcept override {
        ++positioning_plans;
    }
    void record_move_cap_trace(const vdc::cycles::MoveCapTrace &) noexcept override {
        ++move_cap_traces;
    }
    void record_selfi_cycle_metadata(const vdc::Delaunay &, const CycleTopology &,
                                     vdc::Vertex_handle,
                                     const std::vector<vdc::Cell_handle> &) noexcept override {
        ++cycle_metadata_records;
    }
    void write_stage(const vdc::Delaunay &, const CycleTopology &, vdc::cycles::Stage,
                     const vdc::cycles::IsovertexComputationStats &,
                     const vdc::cycles::PassSummary & = {}) const noexcept override {
        ++stage_records;
    }

    int positioning_plans = 0;
    int move_cap_traces = 0;
    int cycle_metadata_records = 0;
    mutable int stage_records = 0;
};

struct TetraFixture {
    vdc::Delaunay triangulation;
    vdc::Vertex_handle owner;
    vdc::Cell_handle cell;
    std::array<int, 2> owner_facets{};
    std::array<std::uint8_t, 2> owner_slots{};
    vdc::ScalarGrid grid{vdc::GridShape{{2, 2, 2}},
                         vdc::GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                         std::vector<float>(8, 0.0F)};

    TetraFixture() {
        const std::array<vdc::Point, 4> points{vdc::Point(0.0, 0.0, 0.0), vdc::Point(1.0, 0.0, 0.0),
                                               vdc::Point(0.0, 1.0, 0.0),
                                               vdc::Point(0.0, 0.0, 1.0)};
        for (const vdc::Point &point : points) {
            triangulation.insert(point);
        }

        std::vector<vdc::Vertex_handle> vertices;
        for (auto vertex = triangulation.finite_vertices_begin();
             vertex != triangulation.finite_vertices_end(); ++vertex) {
            vertices.push_back(vertex);
        }
        std::sort(
            vertices.begin(), vertices.end(),
            [](vdc::Vertex_handle first, vdc::Vertex_handle second) {
                return std::tuple{first->point().x(), first->point().y(), first->point().z()} <
                       std::tuple{second->point().x(), second->point().y(), second->point().z()};
            });
        for (std::size_t index = 0; index < vertices.size(); ++index) {
            vertices[index]->info().metadata = vdc::delaunay::VertexMetadata{
                VertexId{index}, vdc::delaunay::SiteKind::Surface,
                vdc::Point3d{vertices[index]->point().x(), vertices[index]->point().y(),
                             vertices[index]->point().z()}};
            if (vertices[index]->point() == points[0]) {
                owner = vertices[index];
            }
        }
        REQUIRE(owner != vdc::Vertex_handle());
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
        owner_facets = {(owner_local + 1) % 4, (owner_local + 2) % 4};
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

    [[nodiscard]] FacetKey facet(const std::size_t index) const {
        return FacetKey{CellId{0}, static_cast<std::uint8_t>(owner_facets[index])};
    }

    [[nodiscard]] FacetVertexKey facet_vertex(const std::size_t index) const {
        return FacetVertexKey{facet(index), owner_slots[index]};
    }

    [[nodiscard]] CycleTopology one_cycle_topology(const bool two_facets) const {
        CycleTopology topology;
        Cycle cycle{CycleId{0}, owner->info().metadata.id, {facet(0)}, CycleClosure::Closed};
        if (two_facets) {
            cycle.facets.push_back(facet(1));
        }
        topology.cycles_by_vertex.emplace(owner->info().metadata.id, std::vector<Cycle>{cycle});
        topology.facet_assignments.emplace(facet_vertex(0),
                                           CycleAssignment{owner->info().metadata.id, CycleId{0}});
        if (two_facets) {
            topology.facet_assignments.emplace(
                facet_vertex(1), CycleAssignment{owner->info().metadata.id, CycleId{0}});
        }
        return topology;
    }

    [[nodiscard]] CycleTopology two_cycle_topology() const {
        CycleTopology topology;
        topology.cycles_by_vertex.emplace(
            owner->info().metadata.id,
            std::vector<Cycle>{
                Cycle{CycleId{0}, owner->info().metadata.id, {facet(0)}, CycleClosure::Closed},
                Cycle{CycleId{1}, owner->info().metadata.id, {facet(1)}, CycleClosure::Closed}});
        topology.facet_assignments.emplace(facet_vertex(0),
                                           CycleAssignment{owner->info().metadata.id, CycleId{0}});
        topology.facet_assignments.emplace(facet_vertex(1),
                                           CycleAssignment{owner->info().metadata.id, CycleId{1}});
        return topology;
    }
};

} // namespace

TEST_CASE("missing cycle assignment fails before positions are mutated") {
    TetraFixture fixture;
    CycleTopology topology = fixture.one_cycle_topology(false);
    topology.facet_assignments.clear();
    const vdc::Point sentinel(9.0, 8.0, 7.0);
    fixture.owner->info().cycle_isovertices = {sentinel};

    const auto result = vdc::cycles::compute_cycle_positions(
        fixture.triangulation, fixture.grid, topology, 0.0F, CycleIsovertexOptions{});

    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::CycleResolutionFailed);
    REQUIRE(fixture.owner->info().cycle_isovertices.size() == 1);
    CHECK(fixture.owner->info().cycle_isovertices[0] == sentinel);
}

TEST_CASE("invalid explicit cycle facet fails before positions are mutated") {
    TetraFixture fixture;
    CycleTopology topology = fixture.one_cycle_topology(true);
    topology.cycles_by_vertex.at(fixture.owner->info().metadata.id)[0].facets[0].facet_index =
        vdc::cycles::kInvalidFacetIndex;
    const vdc::Point sentinel(6.0, 5.0, 4.0);
    fixture.owner->info().cycle_isovertices = {sentinel};

    const auto result = vdc::cycles::compute_cycle_positions(
        fixture.triangulation, fixture.grid, topology, 0.0F, CycleIsovertexOptions{});

    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::CycleResolutionFailed);
    REQUIRE(fixture.owner->info().cycle_isovertices.size() == 1);
    CHECK(fixture.owner->info().cycle_isovertices[0] == sentinel);
}

TEST_CASE("forced-site unresolved outcome reports no geometric strategy") {
    TetraFixture fixture;
    const CycleTopology topology = fixture.two_cycle_topology();
    CycleIsovertexOptions options;
    options.position_multi_isov_on_delv = true;

    const auto result = vdc::cycles::compute_cycle_positions(fixture.triangulation, fixture.grid,
                                                             topology, 0.0F, options);

    REQUIRE(result);
    CHECK(result.value().status == ResolutionStatus::UNRESOLVED);
    CHECK(result.value().strategy == ResolutionStrategy::NONE);
    REQUIRE(result.value().diagnostics.size() == 1);
    CHECK(result.value().diagnostics[0].code == "cycle.self_intersection_unresolved");
    CHECK(result.value().statistics.self_intersection_detected == 1);
    CHECK(result.value().statistics.self_intersection_unresolved == 1);
    CHECK(result.value().statistics.had_unresolved);
}

TEST_CASE("trace observer cannot change cycle positioning decisions") {
    TetraFixture without_observer;
    TetraFixture with_observer;
    const CycleTopology baseline_topology = without_observer.two_cycle_topology();
    const CycleTopology observed_topology = with_observer.two_cycle_topology();
    CycleIsovertexOptions options;
    options.move_cap_strict = false;

    const auto baseline = vdc::cycles::compute_cycle_positions(
        without_observer.triangulation, without_observer.grid, baseline_topology, 0.0F, options);
    RecordingObserver observer;
    const auto observed =
        vdc::cycles::compute_cycle_positions(with_observer.triangulation, with_observer.grid,
                                             observed_topology, 0.0F, options, &observer);

    REQUIRE(baseline);
    REQUIRE(observed);
    CHECK(observed.value().status == baseline.value().status);
    CHECK(observed.value().strategy == baseline.value().strategy);
    CHECK(with_observer.owner->info().cycle_isovertices ==
          without_observer.owner->info().cycle_isovertices);
    CHECK(observed.value().statistics.self_intersection_detected ==
          baseline.value().statistics.self_intersection_detected);
    CHECK(observed.value().statistics.self_intersection_resolved ==
          baseline.value().statistics.self_intersection_resolved);
    CHECK(observed.value().statistics.self_intersection_unresolved ==
          baseline.value().statistics.self_intersection_unresolved);
    CHECK(observer.positioning_plans > 0);
    CHECK(observer.move_cap_traces > 0);
    CHECK(observer.cycle_metadata_records > 0);
    CHECK(observer.stage_records > 0);
}

TEST_CASE("cycle trace recorder serializes structured observations from explicit config") {
    vdc::debug::CycleTraceConfig config;
    config.traced_vertices.insert(17);
    const std::filesystem::path output_dir =
        std::filesystem::temp_directory_path() /
        ("vdc-cycle-trace-observer-" + std::to_string(reinterpret_cast<std::uintptr_t>(&config)));
    std::error_code error;
    std::filesystem::remove_all(output_dir, error);
    config.selfi_dump_dir = output_dir;

    vdc::debug::CycleTraceRecorder recorder(std::move(config));
    vdc::cycles::SimplifyCycleTrace trace;
    trace.vertex_index = 17;
    trace.cycle_index = 2;
    trace.center = vdc::Point(1.0, 2.0, 3.0);
    trace.initial_facet_count = 3;
    trace.final_facet_count = 2;
    trace.total_iterations = 1;
    trace.simplified = true;
    recorder.record_simplify_cycle_trace(trace);

    std::ifstream input(output_dir / "sim_cyc_v17_c2.txt");
    REQUIRE(input);
    std::ostringstream contents;
    contents << input.rdbuf();
    CHECK(contents.str() == "vertex_index 17\n"
                            "cycle_index 2\n"
                            "center 1 2 3\n"
                            "initial_facet_count 3\n\n"
                            "final_facet_count 2\n"
                            "total_iterations 1\n"
                            "simplified yes\n");

    input.close();
    std::filesystem::remove_all(output_dir, error);
}

TEST_CASE("cycle trace recorder forwards downstream observation interest") {
    RecordingObserver downstream;
    vdc::debug::CycleTraceRecorder recorder(vdc::debug::CycleTraceConfig{}, &downstream);

    CHECK(recorder.traces_vertex(29));
    CHECK(recorder.traces_intersection_details());
    CHECK(recorder.logs_unresolved_vertices());
    CHECK(recorder.logs_within_cycle_vertices());

    vdc::cycles::MoveCapTrace trace;
    trace.vertex_index = 29;
    recorder.record_move_cap_trace(trace);
    CHECK(downstream.move_cap_traces == 1);
}
