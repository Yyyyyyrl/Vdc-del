//! @file vdc_del_main.cpp
//! @brief Command-line application boundary for VDC isosurface extraction.

#include "cli/command_line.h"
#include "processing/extraction_internal.h"
#include "vdc/diagnostics.h"
#include "vdc/mesh_io.h"
#include "vdc/nrrd_reader.h"
#include "vdc/pipeline_stats.h"

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>

namespace vdc {
namespace {

constexpr std::string_view kDebugRawStderrCode = "debug.raw.stderr";
constexpr std::string_view kProgressRawStdoutCode = "progress.raw.stdout";
constexpr std::string_view kOutputRawStdoutCode = "output.raw.stdout";
constexpr std::string_view kOutputRawStderrCode = "output.raw.stderr";

void print_header() {
    std::cout << "========================================\n";
    std::cout << " vdc-del: Delaunay-based Dual Contouring\n";
    std::cout << "========================================\n\n";
}

void print_grid_metadata(const vdc::ScalarGrid &grid) {
    const auto &shape = grid.shape().sample_counts;
    const auto &spacing = grid.transform().spacing;
    const float spacing_x = static_cast<float>(spacing[0]);
    const float spacing_y = static_cast<float>(spacing[1]);
    const float spacing_z = static_cast<float>(spacing[2]);
    const float maximum_x = static_cast<float>(shape[0] - 1U);
    const float maximum_y = static_cast<float>(shape[1] - 1U);
    const float maximum_z = static_cast<float>(shape[2] - 1U);

    std::cout << "Grid dimensions: " << shape[0] << 'x' << shape[1] << 'x' << shape[2] << "\n";
    std::cout << "Physical spacing: dx=" << spacing_x << ", dy=" << spacing_y
              << ", dz=" << spacing_z << "\n";
    std::cout << "Internal spacing (grid units): dx=1, dy=1, dz=1\n";
    std::cout << "Bounds (grid units): [0, " << maximum_x << "] x [0, " << maximum_y << "] x [0, "
              << maximum_z << "]\n";
    // Preserve the established progress text. The mesh itself uses the NRRD
    // origin at the extraction-to-output coordinate boundary.
    std::cout << "Bounds (physical): [0, " << maximum_x * spacing_x << "] x [0, "
              << maximum_y * spacing_y << "] x [0, " << maximum_z * spacing_z << "]\n";
}

class ApplicationDiagnosticSink final : public vdc::DiagnosticSink {
  public:
    void report(const vdc::Diagnostic &diagnostic) override {
        const std::string_view code(diagnostic.code);
        // The reusable API returns unresolved-cycle diagnostics to callers,
        // but the established CLI did not print them on successful runs.
        if (code == "cycle.self_intersection_unresolved") {
            return;
        }
        if (code == kProgressRawStdoutCode || code == kOutputRawStdoutCode) {
            std::cout << diagnostic.message << '\n';
            return;
        }
        if (code == kDebugRawStderrCode || code == kOutputRawStderrCode) {
            std::cerr << diagnostic.message << '\n';
            return;
        }
        vdc::render_diagnostic(std::cerr, diagnostic);
    }
};

class ApplicationProgressSink final : public vdc::detail::ExtractionProgressSink {
  public:
    explicit ApplicationProgressSink(const vdc::cli::CliConfig &config) : config_(config) {}

    void report(const vdc::detail::ExtractionProgressEvent &event) override {
        using vdc::detail::ExtractionProgressKind;

        switch (event.kind) {
        case ExtractionProgressKind::SupersamplingStarted:
            std::cout << "\nSupersampling by factor " << event.first << "...\n";
            break;
        case ExtractionProgressKind::SupersamplingCompleted:
            std::cout << "  New grid dimensions: " << event.dimensions[0] << " x "
                      << event.dimensions[1] << " x " << event.dimensions[2] << "\n";
            break;
        case ExtractionProgressKind::BoundaryClamped:
            std::cout << "[INFO] Clamped boundary voxels to minimum scalar value.\n";
            break;
        case ExtractionProgressKind::ActiveCubesStarted:
            std::cout << "\nFinding active cubes...\n";
            break;
        case ExtractionProgressKind::ActiveCubesCompleted:
            std::cout << "  Found " << event.first << " active cubes\n";
            break;
        case ExtractionProgressKind::SeparationStarted:
            std::cout << "\nSeparating active cubes (sep_dist=" << event.first
                      << ", sep_split=" << event.second << ")...\n";
            break;
        case ExtractionProgressKind::SeparationCompleted:
            std::cout << "  Remaining cubes after separation: " << event.first << "\n";
            break;
        case ExtractionProgressKind::DelaunayStarted:
            std::cout << "\nConstructing Delaunay triangulation...\n";
            break;
        case ExtractionProgressKind::SiteSelectionCompleted:
            std::cout << "\nMax-sep site selection (sep="
                      << config_.extraction.site_selection.maximal_separation_distance
                      << ", subdiv=" << config_.extraction.site_selection.subdivision << "):\n";
            std::cout << "  Bipolar edges examined: " << event.first << "\n";
            std::cout << "  Selected sites: " << event.second << " (boundary pass: " << event.third
                      << ")\n";
            break;
        case ExtractionProgressKind::RefinementCompleted:
            std::cout << "  Refinement iterations: " << event.first
                      << ", candidates: " << event.second << ", bipolar facets: " << event.third
                      << ", inserted sites: " << event.fourth << "\n";
            break;
        case ExtractionProgressKind::DelaunayCompleted:
            std::cout << "  Delaunay vertices: " << event.first << "\n";
            std::cout << "  Delaunay cells: " << event.second << "\n";
            break;
        case ExtractionProgressKind::CellClassificationStarted:
            std::cout << "\nComputing cell circumcenters and scalars...\n";
            break;
        case ExtractionProgressKind::DihedralFlipStarted:
            std::cout << "Flipping small-dihedral cells...\n";
            break;
        case ExtractionProgressKind::DihedralFlipCompleted:
            std::cout << "  Flipped " << event.first << " cells.\n";
            break;
        case ExtractionProgressKind::FacetMarkingStarted:
            std::cout << "Marking isosurface facets...\n";
            break;
        case ExtractionProgressKind::FacetMarkingCompleted:
            break;
        case ExtractionProgressKind::VertexMarkingStarted:
            std::cout << "Marking active vertices...\n";
            break;
        case ExtractionProgressKind::VertexMarkingCompleted:
            break;
        case ExtractionProgressKind::CycleTopologyStarted:
            std::cout << "\nComputing facet cycles...\n";
            break;
        case ExtractionProgressKind::PairingCompleted:
            std::cout << "Pairing decider: " << event.first << " ambiguous edges, " << event.second
                      << " decided SEP_POS, " << event.third << " skipped\n";
            break;
        case ExtractionProgressKind::CycleRepairCompleted:
            if (config_.extraction.cycles.pairing_decider_enabled) {
                std::cout << "Pairing decider seeds: " << event.first << " kept, " << event.second
                          << " reverted (open fans)\n";
            }
            break;
        case ExtractionProgressKind::CyclePositioningStarted:
            std::cout << "Computing isovertex positions...\n";
            break;
        case ExtractionProgressKind::TriangleGenerationStarted:
            std::cout << "\nGenerating isosurface triangles...\n";
            break;
        case ExtractionProgressKind::TriangleGenerationCompleted:
            std::cout << "  Generated " << event.first << " vertices\n";
            std::cout << "  Generated " << event.second << " triangles\n";
            break;
        }
    }

  private:
    const vdc::cli::CliConfig &config_;
};

void render_error(const vdc::Error &error) {
    std::cerr << "Error: " << error.message << '\n';
    for (const std::string &context : error.context) {
        std::cerr << "  " << context << '\n';
    }
}

void render_nrrd_error(const vdc::Error &error) {
    const auto teem_detail =
        std::find_if(error.context.begin(), error.context.end(),
                     [](const std::string &value) { return value.rfind("teem_error=", 0) == 0; });

    if (error.code == vdc::ErrorCode::UnsupportedNrrdType) {
        std::cerr << "Unsupported NRRD data type.\n";
    } else if (teem_detail != error.context.end()) {
        std::cerr << "Error reading NRRD file: "
                  << teem_detail->substr(std::string("teem_error=").size()) << "\n\n";
    } else {
        std::cerr << "Error reading NRRD file: " << error.message << '\n';
        for (const std::string &context : error.context) {
            std::cerr << "  " << context << '\n';
        }
    }
}

vdc::detail::ExtractionCompatibilityOptions
make_compatibility_options(const vdc::cli::CliConfig &config, const char *executable_path) {
    vdc::detail::ExtractionCompatibilityOptions compatibility;
    compatibility.executable_path =
        executable_path == nullptr ? std::string{} : std::string(executable_path);
    compatibility.input_path = config.input_path;
    compatibility.output_path = config.output_path;
    compatibility.output_format = vdc::cli::format_name(config.output_format);
    compatibility.verbose = !config.terse;
    compatibility.debug = config.debug;
    compatibility.supersampling_was_requested = config.supersampling_was_requested;
    compatibility.multi_isovertex_trace = config.multi_isovertex_trace;
    compatibility.write_delaunay = config.write_delaunay;
    compatibility.write_delaunay_with_bounds = config.write_delaunay_with_bounds;
    compatibility.delaunay_bounds_minimum = config.delaunay_bounds.minimum;
    compatibility.delaunay_bounds_maximum = config.delaunay_bounds.maximum;
    compatibility.dump_site_selection_json = config.dump_site_selection_json;
    compatibility.dump_facet_example_json = config.dump_facet_example_json;
    compatibility.dump_multicycle_json = config.dump_multicycle_json;
    compatibility.dump_multicycle_vertex = config.dump_multicycle_vertex;
    compatibility.dump_isovertex_map = config.dump_isovertex_map;
    return compatibility;
}

int run_application(int argc, const char *const argv[]) {
    auto parsed = vdc::cli::parse_command_line(argc, argv);
    if (!parsed) {
        if (parsed.error().message.rfind("Unknown option:", 0) == 0) {
            std::cerr << parsed.error().message << '\n';
        } else {
            std::cerr << "Error: " << parsed.error().message << '\n';
        }
        std::cout << vdc::cli::usage_text();
        return 1;
    }

    if (parsed.value().action == vdc::cli::CommandLineAction::ShowHelp) {
        std::cout << vdc::cli::help_text();
        return 0;
    }

    vdc::cli::CommandLineResult command_line = std::move(parsed).value();
    ApplicationDiagnosticSink diagnostic_sink;
    for (const vdc::Diagnostic &diagnostic : command_line.diagnostics) {
        diagnostic_sink.report(diagnostic);
    }
    vdc::cli::CliConfig config = std::move(command_line.config);

    vdc::PipelineMetrics metrics;
    metrics.start_timer("Total");

    if (!config.terse) {
        print_header();
        std::cout << "Input file: " << config.input_path << '\n';
        std::cout << "Isovalue: " << config.extraction.isovalue << '\n';
        std::cout << "Output format: " << vdc::cli::format_name(config.output_format) << "\n\n";
        std::cout << "Loading grid data...\n";
    }

    auto load_grid_timer = metrics.measure_phase(vdc::PipelinePhase::Input, "LoadGrid", "Total");
    metrics.start_timer("Load NRRD file", "1. Load Data and Grid Formation");
    auto loaded_grid = vdc::read_nrrd(config.input_path, &diagnostic_sink);
    if (!loaded_grid) {
        render_nrrd_error(loaded_grid.error());
        return 1;
    }
    metrics.stop_timer("Load NRRD file", "1. Load Data and Grid Formation");
    metrics.start_timer("Grid initialization", "1. Load Data and Grid Formation");
    vdc::ScalarGrid grid = std::move(loaded_grid).value();
    metrics.stop_timer("Grid initialization", "1. Load Data and Grid Formation");

    if (!config.terse) {
        print_grid_metadata(grid);
        const auto &dimensions = grid.shape().sample_counts;
        std::cout << "  Grid dimensions: " << dimensions[0] << " x " << dimensions[1] << " x "
                  << dimensions[2] << "\n";
        std::cout << "  Grid spacing: 1 x 1 x 1\n";
    }
    load_grid_timer.stop();

    ApplicationProgressSink progress_sink(config);
    vdc::detail::ExtractionContext context;
    context.diagnostics = &diagnostic_sink;
    context.debug_sink = config.debug ? &diagnostic_sink : nullptr;
    context.progress_diagnostic_sink = &diagnostic_sink;
    context.progress = config.terse ? nullptr : &progress_sink;
    context.metrics = &metrics;
    context.compatibility = make_compatibility_options(config, argc > 0 ? argv[0] : nullptr);

    auto extraction = vdc::detail::extract_isosurface_internal(grid, config.extraction, context);
    if (!extraction) {
        render_error(extraction.error());
        return 1;
    }

    vdc::ExtractionResult extraction_result = std::move(extraction).value();
    const std::size_t vertex_count = extraction_result.mesh.vertices.size();
    const std::size_t triangle_count = extraction_result.mesh.triangles.size();

    if (!config.terse) {
        std::cout << "\nWriting output to " << config.output_path << "...\n";
    }

    auto output_timer = metrics.measure_phase(vdc::PipelinePhase::Output, "Output", "Total");
    const vdc::Result<void> write_result =
        config.output_format == vdc::cli::MeshFormat::Ply
            ? vdc::write_ply(config.output_path, extraction_result.mesh)
            : vdc::write_off(config.output_path, extraction_result.mesh);
    output_timer.stop();
    metrics.stop_timer("Total");

    if (!write_result) {
        // Preserve the established application-level error. The Result keeps
        // the detailed open/write/flush/rename context for library callers.
        std::cerr << "Error: Could not open file " << config.output_path << " for writing.\n";
        return 1;
    }

    if (!config.stats_json_path.empty()) {
        // Counters come from the extraction result; the phase map comes from
        // the run-owned metrics, which additionally cover Input and Output.
        vdc::PipelineStats stats_document = extraction_result.stats;
        stats_document.elapsed_seconds = metrics.stats().elapsed_seconds;
        vdc::StatsJsonContext stats_context;
        stats_context.tool = "vdc-del";
        stats_context.input_path = config.input_path;
        stats_context.output_path = config.output_path;
        stats_context.isovalue = config.extraction.isovalue;
        std::ofstream stats_stream(config.stats_json_path);
        if (stats_stream) {
            vdc::render_pipeline_stats_json(stats_stream, stats_document, stats_context);
        }
        if (!stats_stream || !stats_stream.flush()) {
            std::cerr << "Error: Could not write statistics JSON to " << config.stats_json_path
                      << '\n';
            return 1;
        }
    }

    if (config.terse) {
        std::cout << vertex_count << " isosurface vertices. " << triangle_count
                  << " isosurface triangles.\n";
        std::cout << "Wrote output to file: " << config.output_path << '\n';
        return 0;
    }

    std::cout << "Wrote output to file: " << config.output_path << '\n';
    if (config.timing_statistics) {
        std::cout << '\n';
        metrics.render_legacy_timing_report(std::cout);
    }
    std::cout << "\nDone!\n";
    return 0;
}

} // namespace
} // namespace vdc

int main(int argc, char *argv[]) { return vdc::run_application(argc, argv); }
