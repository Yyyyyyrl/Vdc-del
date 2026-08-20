#include "vdc/diagnostics.h"
#include "vdc/pipeline_stats.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

vdc::ScopedPhaseTimer::TimePoint seconds_after_epoch(double seconds)
{
    using Clock = vdc::ScopedPhaseTimer::Clock;
    return vdc::ScopedPhaseTimer::TimePoint{} +
           std::chrono::duration_cast<Clock::duration>(
               std::chrono::duration<double>(seconds));
}

} // namespace

TEST_CASE("diagnostics retain order and render deterministically")
{
    vdc::DiagnosticCollector collector;
    collector.report({
        vdc::DiagnosticSeverity::Warning,
        "mesh.collapsed",
        "triangle coordinates collapse",
        {"cell=17", "facet=0"},
    });
    collector.report({
        vdc::DiagnosticSeverity::Info,
        "grid.default_spacing",
        "using unit spacing",
        {},
    });

    REQUIRE_FALSE(collector.empty());
    REQUIRE(collector.size() == 2);

    std::ostringstream output;
    vdc::render_diagnostics(output, collector.diagnostics());
    CHECK(
        output.str() ==
        "Warning [mesh.collapsed]: triangle coordinates collapse\n"
        "  cell=17\n"
        "  facet=0\n"
        "Info [grid.default_spacing]: using unit spacing\n");

    std::vector<vdc::Diagnostic> diagnostics = collector.take();
    CHECK(collector.empty());
    REQUIRE(diagnostics.size() == 2);
    CHECK(diagnostics.front().code == "mesh.collapsed");
}

TEST_CASE("phase timers accumulate once and survive moves")
{
    vdc::PipelineStats stats;
    vdc::ScopedPhaseTimer timer(
        stats,
        vdc::PipelinePhase::Delaunay,
        seconds_after_epoch(10.0));
    vdc::ScopedPhaseTimer moved(std::move(timer));

    CHECK_FALSE(timer.running());
    CHECK(moved.running());
    CHECK(moved.stop_at(seconds_after_epoch(11.25)) == Catch::Approx(1.25));
    CHECK_FALSE(moved.running());
    CHECK(moved.stop_at(seconds_after_epoch(20.0)) == 0.0);

    vdc::ScopedPhaseTimer second(
        stats,
        vdc::PipelinePhase::Delaunay,
        seconds_after_epoch(20.0));
    second.stop_at(seconds_after_epoch(20.75));

    CHECK(
        vdc::phase_elapsed_seconds(stats, vdc::PipelinePhase::Delaunay) ==
        Catch::Approx(2.0));
    CHECK(
        vdc::phase_elapsed_seconds(stats, vdc::PipelinePhase::Output) ==
        0.0);
}

TEST_CASE("named timers preserve arbitrary legacy labels and hierarchy")
{
    vdc::PipelineMetrics metrics;
    metrics.record_timer("Total", 10.0);
    metrics.record_timer("LoadGrid", 1.25, "Total");
    metrics.record_timer("Supersample", 0.5, "Total");

    // The old adapter attached timers with unresolved parents to the root.
    metrics.record_timer(
        "Load NRRD file", 0.125, "1. Load Data and Grid Formation");
    metrics.record_timer(
        "Grid initialization", 0.25, "1. Load Data and Grid Formation");

    metrics.record_timer("3. Delaunay Triangulation Construction", 2.0);
    metrics.record_timer(
        "Collect Delaunay points",
        0.25,
        "3. Delaunay Triangulation Construction");
    metrics.record_timer(
        "Insert vertices",
        0.75,
        "3. Delaunay Triangulation Construction");
    metrics.record_timer(
        "Assign cell indices",
        0.125,
        "3. Delaunay Triangulation Construction");

    std::ostringstream output;
    vdc::render_legacy_timing_report(output, metrics);
    CHECK(
        output.str() ==
        "\n====Execution Timing Stats====\n"
        "[TIMING] Total (10.000 s)\n"
        "[TIMING]  ├─ LoadGrid (1.250 s)\n"
        "[TIMING]  └─ Supersample (0.500 s)\n"
        "[TIMING] Load NRRD file (0.125 s)\n"
        "[TIMING] Grid initialization (0.250 s)\n"
        "[TIMING] 3. Delaunay Triangulation Construction (2.000 s)\n"
        "[TIMING]  ├─ Collect Delaunay points (0.250 s)\n"
        "[TIMING]  ├─ Insert vertices (0.750 s)\n"
        "[TIMING]  └─ Assign cell indices (0.125 s)\n"
        "==============================\n"
        "Total Processing Time: 12.375 seconds\n"
        "==============================\n");
}

TEST_CASE("legacy Total Processing report keeps its established projection")
{
    vdc::PipelineMetrics metrics;
    metrics.record_timer("Total Processing", 5.0);
    metrics.record_timer("Input", 1.25, "Total Processing");
    metrics.record_timer("Output", 0.5, "Total Processing");

    std::ostringstream output;
    metrics.render_legacy_timing_report(output);
    CHECK(
        output.str() ==
        "\n====Execution Timing Stats====\n"
        "[TIMING] Input (1.250 s)\n"
        "[TIMING] Output (0.500 s)\n"
        "==============================\n"
        "Total Processing Time: 5.000 seconds\n"
        "==============================\n");
}

TEST_CASE("phase and named measurements share one elapsed interval")
{
    vdc::PipelineStats stats;
    vdc::PipelineMetrics metrics(stats);

    auto timer = metrics.measure_phase(
        vdc::PipelinePhase::Output, "Output", "Total");
    CHECK(timer.running());
    CHECK(timer.stop() >= 0.0);

    CHECK(stats.elapsed_seconds.count(vdc::PipelinePhase::Output) == 1);
    std::ostringstream output;
    metrics.render_legacy_timing_report(output);
    CHECK(output.str().find("[TIMING] Output (") != std::string::npos);
}

TEST_CASE("known timer durations reject invalid values")
{
    vdc::PipelineMetrics metrics;
    CHECK_THROWS_AS(metrics.record_timer("negative", -1.0), std::invalid_argument);
    CHECK_THROWS_AS(
        metrics.record_timer(
            "infinite", std::numeric_limits<double>::infinity()),
        std::invalid_argument);
}

TEST_CASE("pipeline summary rendering is stable")
{
    vdc::PipelineStats stats;
    stats.active_cubes = 12;
    stats.input_sites = 14;
    stats.merged_sites = 2;
    stats.delaunay_vertices = 18;
    stats.delaunay_cells = 32;
    stats.marked_facets = 21;
    stats.cycles = 19;
    stats.multi_cycle_vertices = 3;
    stats.unresolved_geometry_cases = 1;
    stats.mesh_vertices = 19;
    stats.mesh_triangles = 42;

    std::ostringstream output;
    vdc::render_legacy_summary_report(output, stats);
    CHECK(
        output.str() ==
        "\n[SUMMARY] Run statistics (Delaunay-based)\n"
        "  Active cubes: 12\n"
        "  Input sites: 14 (merged sites: 2)\n"
        "  Delaunay finite vertices: 18, finite cells: 32\n"
        "  Isosurface facets: 21\n"
        "  Total facet cycles: 19 (multi-cycle vertices: 3)\n"
        "  Unresolved geometry cases: 1\n"
        "  Iso-surface vertices: 19, triangles: 42\n");
}

TEST_CASE("pipeline stats JSON rendering is deterministic and escaped")
{
    vdc::PipelineStats stats;
    stats.active_cubes = 12;
    stats.input_sites = 14;
    stats.merged_sites = 2;
    stats.delaunay_vertices = 18;
    stats.delaunay_cells = 32;
    stats.marked_facets = 21;
    stats.cycles = 19;
    stats.multi_cycle_vertices = 3;
    stats.unresolved_geometry_cases = 1;
    stats.mesh_vertices = 19;
    stats.mesh_triangles = 42;
    stats.elapsed_seconds[vdc::PipelinePhase::Input] = 0.5;
    stats.elapsed_seconds[vdc::PipelinePhase::Delaunay] = 1.25;

    vdc::StatsJsonContext context;
    context.tool = "vdc-del";
    context.input_path = "data/quoted\"name.nhdr";
    context.output_path = "out.off";
    context.isovalue = 70.5;

    std::ostringstream output;
    vdc::render_pipeline_stats_json(output, stats, context);
    CHECK(
        output.str() ==
        "{\n"
        "  \"schema_version\": 1,\n"
        "  \"tool\": \"vdc-del\",\n"
        "  \"input\": \"data/quoted\\\"name.nhdr\",\n"
        "  \"output\": \"out.off\",\n"
        "  \"isovalue\": 70.5,\n"
        "  \"stats\": {\n"
        "    \"active_cubes\": 12,\n"
        "    \"input_sites\": 14,\n"
        "    \"merged_sites\": 2,\n"
        "    \"delaunay_vertices\": 18,\n"
        "    \"delaunay_cells\": 32,\n"
        "    \"marked_facets\": 21,\n"
        "    \"cycles\": 19,\n"
        "    \"multi_cycle_vertices\": 3,\n"
        "    \"unresolved_geometry_cases\": 1,\n"
        "    \"mesh_vertices\": 19,\n"
        "    \"mesh_triangles\": 42\n"
        "  },\n"
        "  \"phase_seconds\": {\n"
        "    \"Input\": 0.5,\n"
        "    \"Delaunay\": 1.25\n"
        "  },\n"
        "  \"total_seconds\": 1.75\n"
        "}\n");

    std::ostringstream second;
    vdc::render_pipeline_stats_json(second, stats, context);
    CHECK(output.str() == second.str());
}

TEST_CASE("Hermite statistics render only for an active Hermite run")
{
    vdc::PipelineStats stats;
    vdc::StatsJsonContext context;
    std::ostringstream default_json;
    vdc::render_pipeline_stats_json(default_json, stats, context);
    CHECK(default_json.str().find("hermite_qef_attempted") == std::string::npos);

    stats.hermite_qef_attempted = 12;
    stats.hermite_qef_solved = 10;
    stats.hermite_ambiguous_fallbacks = 2;
    stats.hermite_outside_cube = 3;
    stats.hermite_clamped = 1;

    std::ostringstream summary;
    vdc::render_legacy_summary_report(summary, stats);
    CHECK(summary.str().find("Hermite QEF: 10/12 solved") != std::string::npos);
    CHECK(summary.str().find("ambiguous fallbacks: 2") != std::string::npos);
    CHECK(summary.str().find("outside cube: 3") != std::string::npos);
    CHECK(summary.str().find("clamped: 1") != std::string::npos);

    std::ostringstream hermite_json;
    vdc::render_pipeline_stats_json(hermite_json, stats, context);
    CHECK(hermite_json.str().find("\"hermite_qef_attempted\": 12") != std::string::npos);
    CHECK(hermite_json.str().find("\"hermite_qef_solved\": 10") != std::string::npos);
    CHECK(hermite_json.str().find("\"hermite_ambiguous_fallbacks\": 2") != std::string::npos);
    CHECK(hermite_json.str().find("\"hermite_outside_cube\": 3") != std::string::npos);
    CHECK(hermite_json.str().find("\"hermite_clamped\": 1") != std::string::npos);
}
