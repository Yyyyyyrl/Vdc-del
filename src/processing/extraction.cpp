#include "processing/extraction_internal.h"

#include "delaunay/delaunay_state.h"
#include "mesh/mesh_generation.h"
#include "processing/hermite_site_placement.h"
#include "processing/vdc_del_isosurface.h"
#include "processing/vdc_func.h"
#include "processing/vdc_grid.h"
#include "processing/vdc_refinement.h"
#include "processing/vdc_sep_isov.h"
#include "processing/vdc_site_select.h"
#include "vdc/extraction.h"
#include "vdc_debug.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <new>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace vdc {
namespace {

class RunDiagnosticSink final : public vdc::DiagnosticSink {
  public:
    explicit RunDiagnosticSink(vdc::DiagnosticSink *downstream) noexcept
        : downstream_(downstream) {}

    void report(const vdc::Diagnostic &diagnostic) override {
        diagnostics_.push_back(diagnostic);
        if (downstream_ != nullptr) {
            downstream_->report(diagnostic);
        }
    }

    [[nodiscard]] std::vector<vdc::Diagnostic> take() { return std::move(diagnostics_); }

  private:
    vdc::DiagnosticSink *downstream_ = nullptr;
    std::vector<vdc::Diagnostic> diagnostics_;
};

[[nodiscard]] vdc::Error invalid_option(std::string message,
                                        std::vector<std::string> context = {}) {
    return vdc::Error{vdc::ErrorCode::InvalidArgument, std::move(message), std::move(context)};
}

[[nodiscard]] vdc::Result<void> validate_options(const vdc::ExtractionOptions &options) {
    if (!std::isfinite(options.isovalue) ||
        options.isovalue > static_cast<double>(std::numeric_limits<float>::max()) ||
        options.isovalue < -static_cast<double>(std::numeric_limits<float>::max())) {
        return invalid_option("Extraction isovalue must be finite and representable as a float.");
    }
    if (options.supersample_factor < 1) {
        return invalid_option("Supersampling factor must be at least one.");
    }

    const vdc::SiteSelectionOptions &selection = options.site_selection;
    switch (selection.placement) {
    case vdc::SitePlacement::IsoCrossingCentroid:
    case vdc::SitePlacement::GridCubeCenter:
    case vdc::SitePlacement::HermiteQef:
        break;
    default:
        return invalid_option("Site placement mode is invalid.");
    }
    if (selection.legacy_separation_distance <= 0) {
        return invalid_option("Legacy separation distance must be positive.");
    }
    if (selection.legacy_separation_splits < 0) {
        return invalid_option("Legacy separation split count cannot be negative.");
    }
    if (selection.subdivision < 0) {
        return invalid_option("Site-selection subdivision cannot be negative.");
    }
    if (selection.maximal_separation_enabled && selection.legacy_separation_enabled) {
        return invalid_option("Maximal separation and legacy separation cannot both be enabled.");
    }
    if (!selection.maximal_separation_enabled && !selection.regions.empty()) {
        return invalid_option(
            "Maximal-separation regions require maximal separation to be enabled.");
    }
    if (selection.maximal_separation_enabled &&
        (!std::isfinite(selection.maximal_separation_distance) ||
         selection.maximal_separation_distance <= 0.0)) {
        return invalid_option("Maximal separation distance must be finite and positive.");
    }
    for (std::size_t region_index = 0; region_index < selection.regions.size(); ++region_index) {
        const vdc::SeparationRegion &region = selection.regions[region_index];
        for (std::size_t axis = 0; axis < 3U; ++axis) {
            if (!std::isfinite(region.minimum[axis]) || !std::isfinite(region.maximum[axis]) ||
                region.minimum[axis] > region.maximum[axis]) {
                return invalid_option(
                    "Maximal-separation region bounds must be finite and ordered.",
                    {"region=" + std::to_string(region_index), "axis=" + std::to_string(axis)});
            }
        }
        if (!std::isfinite(region.distance) || region.distance <= 0.0) {
            return invalid_option("Maximal-separation region distance must be finite and positive.",
                                  {"region=" + std::to_string(region_index)});
        }
    }

    const vdc::RefinementOptions &refinement = options.refinement;
    if (refinement.insertion_resolution < 1) {
        return invalid_option("Refinement insertion resolution must be positive.");
    }
    if (refinement.minimum_angle_enabled &&
        (!std::isfinite(refinement.minimum_surface_angle_degrees) ||
         refinement.minimum_surface_angle_degrees <= 0.0 ||
         refinement.minimum_surface_angle_degrees >= 180.0)) {
        return invalid_option(
            "Minimum refinement angle must be finite and between zero and 180 degrees.");
    }
    if (refinement.maximum_angle_enabled &&
        (!std::isfinite(refinement.maximum_surface_angle_degrees) ||
         refinement.maximum_surface_angle_degrees <= 0.0 ||
         refinement.maximum_surface_angle_degrees >= 180.0)) {
        return invalid_option(
            "Maximum refinement angle must be finite and between zero and 180 degrees.");
    }

    if (!std::isfinite(options.dihedral.angle_threshold_degrees) ||
        options.dihedral.angle_threshold_degrees < 0.0 ||
        options.dihedral.angle_threshold_degrees > 180.0) {
        return invalid_option(
            "Dihedral angle threshold must be finite and between zero and 180 degrees.");
    }
    if (options.cycles.pairing_decider_enabled && !options.cycles.repair_enabled) {
        return invalid_option("The pairing decider requires cycle repair to be enabled.");
    }
    return vdc::Result<void>{};
}

[[nodiscard]] vdc::Result<void>
validate_hermite_input(const vdc::ExtractionOptions &options,
                       const vdc::HermiteNormalSource *normal_source) {
    if (options.site_selection.placement != vdc::SitePlacement::HermiteQef) {
        return {};
    }
    if (normal_source == nullptr) {
        return invalid_option("Hermite-QEF site placement requires a Hermite normal source.");
    }
    if (options.supersample_factor != 1) {
        return invalid_option("Hermite-QEF site placement does not yet support supersampling.");
    }
    if (options.site_selection.maximal_separation_enabled) {
        return invalid_option(
            "Hermite-QEF site placement does not yet support maximal separation.");
    }
    if (options.refinement.enabled) {
        return invalid_option("Hermite-QEF site placement does not yet support refinement.");
    }
    return {};
}

void report_progress(vdc::detail::ExtractionContext &context,
                     vdc::detail::ExtractionProgressEvent event) {
    if (context.progress != nullptr) {
        context.progress->report(event);
    }
}

[[nodiscard]] std::array<std::size_t, 3> grid_dimensions(const vdc::ScalarGrid &grid) noexcept {
    return grid.shape().sample_counts;
}

[[nodiscard]] std::size_t count_marked_facets(const Delaunay &triangulation) {
    std::size_t count = 0;
    for (auto cell = triangulation.finite_cells_begin(); cell != triangulation.finite_cells_end();
         ++cell) {
        for (std::size_t facet = 0; facet < 4U; ++facet) {
            if (cell->info().metadata.isosurface_facets[facet]) {
                ++count;
            }
        }
    }
    return count;
}

[[nodiscard]] std::size_t count_active_vertices(const Delaunay &triangulation) {
    std::size_t count = 0;
    for (auto vertex = triangulation.finite_vertices_begin();
         vertex != triangulation.finite_vertices_end(); ++vertex) {
        if (vertex->info().active) {
            ++count;
        }
    }
    return count;
}

void count_cycles(const vdc::cycles::CycleTopology &topology, std::size_t &cycle_count,
                  std::size_t &multi_cycle_vertex_count) {
    cycle_count = 0;
    multi_cycle_vertex_count = 0;
    for (const auto &entry : topology.cycles_by_vertex) {
        cycle_count += entry.second.size();
        if (entry.second.size() > 1U) {
            ++multi_cycle_vertex_count;
        }
    }
}

[[nodiscard]] std::string legacy_number(float value) {
    std::ostringstream output;
    output << value;
    return output.str();
}

[[nodiscard]] vdc::debug::DumpOptions
make_dump_options(const vdc::ExtractionOptions &options,
                  const vdc::detail::ExtractionCompatibilityOptions &compatibility,
                  float isovalue) {
    vdc::debug::DumpOptions dump;
    dump.input_path = compatibility.input_path;
    dump.isovalue = isovalue;
    dump.supersampling_requested = compatibility.supersampling_was_requested;
    dump.supersample_factor = options.supersample_factor;
    dump.legacy_separation_enabled = options.site_selection.legacy_separation_enabled;
    dump.legacy_separation_distance = options.site_selection.legacy_separation_distance;
    dump.legacy_separation_splits = options.site_selection.legacy_separation_splits;
    dump.multiple_isovertices = options.site_selection.multiple_isovertices;
    dump.site_placement = options.site_selection.placement;
    dump.cycle_repair_enabled = options.cycles.repair_enabled;
    dump.multicycle_vertex_index = compatibility.dump_multicycle_vertex;
    return dump;
}

[[nodiscard]] std::string
compatibility_delaunay_filename(const vdc::detail::ExtractionCompatibilityOptions &compatibility) {
    const std::filesystem::path mesh_path(compatibility.output_path);
    std::string stem = mesh_path.stem().string();
    if (stem.empty()) {
        stem = "mesh";
    }
    return compatibility.write_delaunay_with_bounds ? "delv_" + stem + "_crop.off"
                                                    : "delv_" + stem + ".off";
}

} // namespace

Result<ExtractionResult> extract_isosurface(const ScalarGrid &grid,
                                            const ExtractionOptions &options,
                                            DiagnosticSink *diagnostics) {
    return extract_isosurface(ExtractionInput{grid, nullptr}, options, diagnostics);
}

Result<ExtractionResult> extract_isosurface(const ExtractionInput &input,
                                            const ExtractionOptions &options,
                                            DiagnosticSink *diagnostics) {
    try {
        PipelineMetrics metrics;
        detail::ExtractionContext context;
        context.diagnostics = diagnostics;
        context.metrics = &metrics;
        context.hermite_normals = input.hermite_normals;
        return detail::extract_isosurface_internal(input.grid, options, context);
    } catch (const std::bad_alloc &) {
        return Error{ErrorCode::AllocationOverflow,
                     "Unable to allocate memory for isosurface extraction.",
                     {}};
    } catch (const std::exception &exception) {
        return Error{
            ErrorCode::InvalidArgument, "Isosurface extraction failed.", {exception.what()}};
    } catch (...) {
        return Error{
            ErrorCode::InvalidArgument, "Isosurface extraction failed with an unknown error.", {}};
    }
}

namespace detail {

Result<ExtractionResult> extract_isosurface_internal(const ScalarGrid &grid,
                                                     const ExtractionOptions &options,
                                                     ExtractionContext &context) {
    auto validation = validate_options(options);
    if (!validation) {
        return validation.error();
    }
    validation = validate_hermite_input(options, context.hermite_normals);
    if (!validation) {
        return validation.error();
    }

    // Preserve the historical classification semantics at one explicit
    // boundary. Every downstream comparison receives this same float value.
    const float isovalue = static_cast<float>(options.isovalue);
    const vdc::debug::DumpOptions dump_options =
        make_dump_options(options, context.compatibility, isovalue);

    std::optional<PipelineMetrics> fallback_metrics;
    PipelineMetrics *run_metrics = context.metrics;
    if (run_metrics == nullptr) {
        fallback_metrics.emplace();
        run_metrics = &*fallback_metrics;
    }
    PipelineMetrics &metrics = *run_metrics;
    PipelineStats &stats = metrics.stats();
    stats.active_cubes = 0;
    stats.input_sites = 0;
    stats.merged_sites = 0;
    stats.hermite_qef_attempted = 0;
    stats.hermite_qef_solved = 0;
    stats.hermite_ambiguous_fallbacks = 0;
    stats.hermite_outside_cube = 0;
    stats.hermite_clamped = 0;
    stats.delaunay_vertices = 0;
    stats.delaunay_cells = 0;
    stats.marked_facets = 0;
    stats.cycles = 0;
    stats.multi_cycle_vertices = 0;
    stats.unresolved_geometry_cases = 0;
    stats.mesh_vertices = 0;
    stats.mesh_triangles = 0;

    RunDiagnosticSink diagnostics(context.diagnostics);

    std::optional<ScalarGrid> owned_grid;
    const ScalarGrid *algorithm_grid = &grid;
    if (options.supersample_factor > 1) {
        report_progress(
            context, ExtractionProgressEvent{ExtractionProgressKind::SupersamplingStarted,
                                             {},
                                             static_cast<std::size_t>(options.supersample_factor)});
        {
            auto timer = metrics.measure_phase(PipelinePhase::Input, "Supersample", "Total");
            owned_grid.emplace(supersample_grid(grid, options.supersample_factor));
        }
        algorithm_grid = &*owned_grid;
        report_progress(context,
                        ExtractionProgressEvent{ExtractionProgressKind::SupersamplingCompleted,
                                                grid_dimensions(*algorithm_grid)});
    }

    if (boundary_crosses_isovalue(*algorithm_grid, isovalue)) {
        if (!owned_grid) {
            owned_grid.emplace(grid);
            algorithm_grid = &*owned_grid;
        }
        zero_boundary_shell(*owned_grid);
        report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::BoundaryClamped});
    }

    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::ActiveCubesStarted});
    std::vector<Cube> active_cubes;
    {
        auto timer = metrics.measure_phase(PipelinePhase::ActiveCubes, "FindActiveCubes", "Total");
        find_active_cubes(*algorithm_grid, isovalue, active_cubes);
    }
    stats.active_cubes = active_cubes.size();
    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::ActiveCubesCompleted,
                                                     {},
                                                     active_cubes.size()});
    if (active_cubes.empty()) {
        return Error{ErrorCode::InvalidArgument,
                     "No active cubes found at isovalue " + legacy_number(isovalue),
                     {}};
    }

    const SiteSelectionOptions &selection = options.site_selection;
    std::vector<Cube> active_cubes_before_separation;
    if (!context.compatibility.dump_site_selection_json.empty()) {
        active_cubes_before_separation = active_cubes;
    }
    if (selection.legacy_separation_enabled) {
        report_progress(context, ExtractionProgressEvent{
                                     ExtractionProgressKind::SeparationStarted,
                                     {},
                                     static_cast<std::size_t>(selection.legacy_separation_distance),
                                     static_cast<std::size_t>(selection.legacy_separation_splits)});
        {
            auto timer = metrics.measure_phase(PipelinePhase::Separation, "Separation", "Total");
            std::vector<Cube> separated = separate_active_cubes(
                active_cubes, *algorithm_grid, isovalue, selection.legacy_separation_distance,
                selection.legacy_separation_splits);
            active_cubes.swap(separated);
        }
        stats.active_cubes = active_cubes.size();
        report_progress(context,
                        ExtractionProgressEvent{
                            ExtractionProgressKind::SeparationCompleted, {}, active_cubes.size()});
        if (active_cubes.empty()) {
            return Error{ErrorCode::InvalidArgument, "Separation removed all active cubes.", {}};
        }
    }

    if (!context.compatibility.dump_site_selection_json.empty()) {
        vdc::debug::dump_site_selection_json(
            context.compatibility.dump_site_selection_json, *algorithm_grid, isovalue,
            selection.legacy_separation_distance, selection.legacy_separation_splits,
            active_cubes_before_separation, active_cubes, context.progress_diagnostic_sink);
    }

    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::DelaunayStarted});

    delaunay::DelaunayState<Delaunay> delaunay_state;
    SiteSelectionStats site_selection_stats;
    std::vector<Point> delaunay_sites;
    std::vector<Point> delaunay_samples;
    {
        auto legacy_delaunay_timer = metrics.measure_named("Delaunay", "Total");
        const std::vector<std::vector<GridFacets>> grid_facets = create_grid_facets(active_cubes);

        if (selection.maximal_separation_enabled) {
            std::vector<SepRegion> regions;
            regions.reserve(selection.regions.size());
            for (const SeparationRegion &region : selection.regions) {
                regions.push_back(
                    SepRegion{{region.minimum[0], region.minimum[1], region.minimum[2]},
                              {region.maximum[0], region.maximum[1], region.maximum[2]},
                              region.distance});
            }
            {
                auto timer =
                    metrics.measure_phase(PipelinePhase::SiteSelection, "SiteSelection", "Total");
                delaunay_sites = select_sites_max_sep(
                    *algorithm_grid, active_cubes, isovalue, selection.maximal_separation_distance,
                    selection.subdivision, regions, &site_selection_stats);
            }
            report_progress(context,
                            ExtractionProgressEvent{ExtractionProgressKind::SiteSelectionCompleted,
                                                    {},
                                                    site_selection_stats.bipolar_edges,
                                                    site_selection_stats.accepted,
                                                    site_selection_stats.boundary_accepted});
            if (delaunay_sites.empty()) {
                return Error{
                    ErrorCode::InvalidArgument, "Max-sep site selection produced no sites.", {}};
            }
            delaunay_samples = delaunay_sites;
        } else {
            auto timer = metrics.measure_phase(PipelinePhase::SiteSelection);
            if (selection.placement == SitePlacement::IsoCrossingCentroid) {
                delaunay_sites = get_cube_accurate_iso_crossing_points(active_cubes);
                delaunay_samples = delaunay_sites;
            } else if (selection.placement == SitePlacement::GridCubeCenter) {
                delaunay_sites = get_cube_centers(active_cubes);
                delaunay_samples = get_cube_accurate_iso_crossing_points(active_cubes);
            } else {
                auto hermite = compute_hermite_site_placement(*algorithm_grid, active_cubes,
                                                              isovalue, *context.hermite_normals);
                if (!hermite) {
                    return hermite.error();
                }
                HermiteSitePlacement placement = std::move(hermite).value();
                delaunay_sites = std::move(placement.points);
                delaunay_samples = delaunay_sites;
                stats.hermite_qef_attempted = placement.stats.qef_attempted;
                stats.hermite_qef_solved = placement.stats.qef_solved;
                stats.hermite_ambiguous_fallbacks = placement.stats.ambiguous_fallbacks;
                stats.hermite_outside_cube = placement.stats.outside_cube;
                stats.hermite_clamped = placement.stats.clamped;
            }
        }

        auto delaunay_build = [&] {
            auto timer = metrics.measure_phase(PipelinePhase::Delaunay);
            return construct_delaunay_triangulation(
                delaunay_state.triangulation, *algorithm_grid, grid_facets, selection,
                options.supersample_factor, delaunay_sites, delaunay_samples, {}, &metrics);
        }();
        if (!delaunay_build) {
            return delaunay_build.error();
        }
        delaunay_state.site_stats = delaunay_build.value();
        stats.input_sites = delaunay_state.site_stats.input_sites;
        stats.merged_sites = delaunay_state.site_stats.merged_sites;
    }

    Delaunay &triangulation = delaunay_state.triangulation;
    if (options.refinement.enabled) {
        auto refinement = [&] {
            auto timer = metrics.measure_phase(PipelinePhase::Refinement, "Refinement", "Total");
            return refine_delaunay(triangulation, *algorithm_grid, active_cubes, isovalue,
                                   options.refinement);
        }();
        if (!refinement) {
            return refinement.error();
        }
        const RefinementStats &refinement_stats = refinement.value();
        delaunay_state.refinement_site_stats = {refinement_stats.merged_points,
                                                refinement_stats.dummy_collisions};
        stats.merged_sites += refinement_stats.merged_points;
        report_progress(context, ExtractionProgressEvent{
                                     ExtractionProgressKind::RefinementCompleted,
                                     {},
                                     static_cast<std::size_t>(refinement_stats.iterations_run),
                                     refinement_stats.candidate_facets,
                                     refinement_stats.bipolar_facets,
                                     refinement_stats.inserted_points});
    }

    stats.delaunay_vertices = triangulation.number_of_vertices();
    stats.delaunay_cells = triangulation.number_of_finite_cells();
    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::DelaunayCompleted,
                                                     {},
                                                     stats.delaunay_vertices,
                                                     stats.delaunay_cells});

    if (context.compatibility.write_delaunay) {
        const std::array<double, 3> &spacing = algorithm_grid->transform().spacing;
        vdc::debug::write_delv_off(triangulation,
                                   compatibility_delaunay_filename(context.compatibility),
                                   context.compatibility.write_delaunay_with_bounds,
                                   context.compatibility.write_delaunay_with_bounds
                                       ? context.compatibility.delaunay_bounds_minimum.data()
                                       : nullptr,
                                   context.compatibility.write_delaunay_with_bounds
                                       ? context.compatibility.delaunay_bounds_maximum.data()
                                       : nullptr,
                                   spacing, context.progress_diagnostic_sink);
    }

    report_progress(context,
                    ExtractionProgressEvent{ExtractionProgressKind::CellClassificationStarted});
    {
        auto timer =
            metrics.measure_phase(PipelinePhase::CellClassification, "CellProcessing", "Total");
        compute_cell_circumcenters_and_scalars(triangulation, *algorithm_grid, isovalue,
                                               context.debug_sink);
    }

    if (options.dihedral.flip_small_dihedral_cells) {
        report_progress(context,
                        ExtractionProgressEvent{ExtractionProgressKind::DihedralFlipStarted});
        int flipped_cells = 0;
        {
            auto phase_timer = metrics.measure_phase(PipelinePhase::CellClassification);
            auto legacy_timer = metrics.measure_named("CellProcessing", "SmallDihedralFlip");
            constexpr double kPi = 3.14159265358979323846;
            const double cosine_threshold =
                std::cos(options.dihedral.angle_threshold_degrees * kPi / 180.0);
            flipped_cells = flip_cell_signs_for_small_isofacet_dihedral(
                triangulation, cosine_threshold, context.debug_sink);
        }
        report_progress(
            context, ExtractionProgressEvent{ExtractionProgressKind::DihedralFlipCompleted,
                                             {},
                                             static_cast<std::size_t>(std::max(0, flipped_cells))});
    }

    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::FacetMarkingStarted});
    {
        auto phase_timer = metrics.measure_phase(PipelinePhase::CellClassification);
        auto legacy_timer = metrics.measure_named("MarkFacets", "Total");
        mark_isosurface_facets(triangulation, context.debug_sink);
    }
    stats.marked_facets = count_marked_facets(triangulation);
    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::FacetMarkingCompleted,
                                                     {},
                                                     stats.marked_facets});

    if (!context.compatibility.dump_facet_example_json.empty()) {
        vdc::debug::dump_isosurface_facet_example_json(
            context.compatibility.dump_facet_example_json, dump_options, triangulation,
            context.progress_diagnostic_sink);
    }

    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::VertexMarkingStarted});
    {
        auto phase_timer = metrics.measure_phase(PipelinePhase::CellClassification);
        auto legacy_timer = metrics.measure_named("MarkVertices", "Total");
        mark_active_vertices(triangulation, context.debug_sink);
    }
    const std::size_t active_vertex_count = count_active_vertices(triangulation);
    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::VertexMarkingCompleted,
                                                     {},
                                                     active_vertex_count});

    report_progress(context, ExtractionProgressEvent{ExtractionProgressKind::CycleTopologyStarted});
    EdgeMatchingStateMap pairing_states;
    PairingDeciderStats pairing_stats;
    vdc::cycles::CycleTopology cycle_topology;
    {
        auto legacy_timer = metrics.measure_named("CycleDetection", "Total");
        {
            auto phase_timer = metrics.measure_phase(PipelinePhase::CycleTopology);
            if (options.cycles.pairing_decider_enabled) {
                pairing_states = compute_centroid_pairing_states(triangulation, *algorithm_grid,
                                                                 isovalue, &pairing_stats);
                report_progress(context,
                                ExtractionProgressEvent{ExtractionProgressKind::PairingCompleted,
                                                        {},
                                                        pairing_stats.ambiguous_edges,
                                                        pairing_stats.sep_pos_decisions,
                                                        pairing_stats.skipped});
            }

            auto cycle_detection = compute_facet_cycles(triangulation);
            if (!cycle_detection) {
                return cycle_detection.error();
            }
            cycle_topology = std::move(cycle_detection).value();
        }

        vdc::debug::dump_cycle_topology_snapshot(triangulation, cycle_topology, "initial");

        if (options.cycles.repair_enabled) {
            CycleRepairOptions repair_options;
            repair_options.maximum_seed_passes = options.cycles.maximum_repair_seed_passes;
            repair_options.maximum_rounds = options.cycles.maximum_repair_rounds;
            repair_options.maximum_vertex_recomputations =
                options.cycles.maximum_vertex_recomputations;
            if (vdc::debug::zero_cycle_repair_budget_requested()) {
                repair_options.maximum_seed_passes = 0;
                repair_options.maximum_rounds = 0;
                repair_options.maximum_vertex_recomputations = 0;
            }

            auto modification = [&] {
                auto phase_timer = metrics.measure_phase(PipelinePhase::CycleRepair);
                return modify_cycles_pass(
                    triangulation, cycle_topology,
                    options.cycles.pairing_decider_enabled ? &pairing_states : nullptr,
                    repair_options, context.debug_sink,
                    context.compatibility.verbose ? context.progress_diagnostic_sink : nullptr);
            }();
            if (!modification) {
                return modification.error();
            }
            const ModifyCyclesResult &modification_result = modification.value();
            vdc::debug::dump_cycle_repair_result(modification_result);
            stats.unresolved_geometry_cases += modification_result.unresolved_vertices.size();
            report_progress(
                context,
                ExtractionProgressEvent{
                    ExtractionProgressKind::CycleRepairCompleted,
                    {},
                    static_cast<std::size_t>(std::max(0, modification_result.seeds_kept)),
                    static_cast<std::size_t>(std::max(0, modification_result.seeds_reverted)),
                    static_cast<std::size_t>(std::max(0, modification_result.total_flips)),
                    modification_result.unresolved_vertices.size()});
        }

        vdc::debug::dump_cycle_topology_snapshot(triangulation, cycle_topology, "final");
    }

    count_cycles(cycle_topology, stats.cycles, stats.multi_cycle_vertices);

    report_progress(context,
                    ExtractionProgressEvent{ExtractionProgressKind::CyclePositioningStarted});
    std::string multi_isovertex_trace_directory;
    if (context.compatibility.multi_isovertex_trace) {
        const char *executable = context.compatibility.executable_path.empty()
                                     ? "vdc-del"
                                     : context.compatibility.executable_path.c_str();
        multi_isovertex_trace_directory = vdc::debug::prepare_multi_isov_trace_dir(
            executable, dump_options, context.progress_diagnostic_sink);
    }
    CycleIsovertexOptions isovertex_options;
    isovertex_options.position_multi_isov_on_delv =
        options.cycles.position_multiple_isovertices_on_site;
    isovertex_options.multi_isov_trace = context.compatibility.multi_isovertex_trace;
    isovertex_options.multi_isov_trace_dir = multi_isovertex_trace_directory;
    isovertex_options.foldover = options.cycles.foldover_resolution_enabled;
    isovertex_options.use_sep_dir = options.cycles.separation_direction_enabled;
    isovertex_options.move_cap = options.cycles.move_cap_enabled;
    isovertex_options.move_cap_strict = options.cycles.strict_move_cap;
    isovertex_options.sep_split = selection.legacy_separation_splits;
    isovertex_options.supersample_r = options.supersample_factor;
    if (selection.maximal_separation_enabled) {
        isovertex_options.site_sep_dist = selection.maximal_separation_distance;
        for (const SeparationRegion &region : selection.regions) {
            isovertex_options.site_sep_dist =
                std::min(isovertex_options.site_sep_dist, region.distance);
        }
    }
    isovertex_options.maximum_pairwise_passes = options.cycles.maximum_pairwise_resolution_passes;
    isovertex_options.maximum_stabilization_passes = options.cycles.maximum_stabilization_passes;
    isovertex_options.debug_sink = context.debug_sink;
    isovertex_options.progress_sink = context.progress_diagnostic_sink;

    auto cycle_positions = [&] {
        auto timer =
            metrics.measure_phase(PipelinePhase::CyclePositioning, "IsovertexComputation", "Total");
        return compute_cycle_isovertices(triangulation, *algorithm_grid, cycle_topology, isovalue,
                                         isovertex_options);
    }();
    if (!cycle_positions) {
        return cycle_positions.error();
    }
    cycles::CycleResolutionResult resolution = std::move(cycle_positions).value();
    stats.unresolved_geometry_cases +=
        static_cast<std::size_t>(std::max(0, resolution.statistics.self_intersection_unresolved));
    for (const Diagnostic &diagnostic : resolution.diagnostics) {
        diagnostics.report(diagnostic);
    }

    if (!context.compatibility.dump_multicycle_json.empty()) {
        vdc::debug::dump_multicycle_vertex_example_json(context.compatibility.dump_multicycle_json,
                                                        dump_options, triangulation, cycle_topology,
                                                        context.progress_diagnostic_sink);
    }

    report_progress(context,
                    ExtractionProgressEvent{ExtractionProgressKind::TriangleGenerationStarted});
    Mesh physical_mesh;
    {
        auto timer =
            metrics.measure_phase(PipelinePhase::TriangleGeneration, "TriangleGeneration", "Total");
        const bool needs_debug_mesh_metadata = context.compatibility.debug ||
                                               !context.compatibility.dump_isovertex_map.empty() ||
                                               (context.compatibility.multi_isovertex_trace &&
                                                !multi_isovertex_trace_directory.empty());
        std::vector<cycles::CycleAssignment> vertex_sources;
        auto index_mesh = mesh::build_surface_mesh(
            triangulation, cycle_topology, resolution.positions, &diagnostics,
            needs_debug_mesh_metadata ? &vertex_sources : nullptr,
            mesh::MeshInputValidation::AlreadyValidated);
        if (!index_mesh) {
            return index_mesh.error();
        }

        if (needs_debug_mesh_metadata) {
            vdc::debug::emit_debug(context.debug_sink, [](std::ostream &message) {
                message << "[DEL-TRI] Generating isosurface triangles...";
            });
            vdc::debug::emit_debug(context.debug_sink, [&](std::ostream &message) {
                message << "[DEL-TRI] Collected " << index_mesh.value().vertices.size()
                        << " isovertices";
            });
            vdc::debug::emit_debug(context.debug_sink, [&](std::ostream &message) {
                message << "[DEL-TRI] Generated " << index_mesh.value().triangles.size()
                        << " triangles";
            });
            const auto &vertex_scale = algorithm_grid->transform().spacing;
            if (!context.compatibility.dump_isovertex_map.empty()) {
                vdc::debug::dump_isovertex_map_txt(context.compatibility.dump_isovertex_map,
                                                   index_mesh.value(), vertex_sources, vertex_scale,
                                                   context.progress_diagnostic_sink);
            }
            if (context.compatibility.multi_isovertex_trace &&
                !multi_isovertex_trace_directory.empty()) {
                vdc::debug::dump_duplicate_isovertex_positions(multi_isovertex_trace_directory,
                                                               index_mesh.value(), vertex_sources,
                                                               vertex_scale);
            }
        }
        auto converted_mesh = mesh::convert_mesh_to_physical_coordinates(
            std::move(index_mesh).value(), algorithm_grid->transform(),
            mesh::MeshInputValidation::AlreadyValidated);
        if (!converted_mesh) {
            return converted_mesh.error();
        }
        physical_mesh = std::move(converted_mesh).value();
    }

    stats.mesh_vertices = physical_mesh.vertices.size();
    stats.mesh_triangles = physical_mesh.triangles.size();
    report_progress(context,
                    ExtractionProgressEvent{ExtractionProgressKind::TriangleGenerationCompleted,
                                            {},
                                            stats.mesh_vertices,
                                            stats.mesh_triangles});

    ExtractionResult result;
    result.mesh = std::move(physical_mesh);
    result.stats = stats;
    result.diagnostics = diagnostics.take();
    return result;
}

} // namespace detail
} // namespace vdc
