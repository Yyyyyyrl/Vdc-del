//! @file vdc_del_main.cpp
//! @brief Main entry point for the Delaunay-based VDC isosurface extraction.
//!
//! This program implements the Delaunay-based algorithm for isosurface extraction
//! as described in vdc-DelaunayBased.txt. It works directly in the Delaunay domain
//! rather than constructing a full Voronoi diagram.

#include "core/vdc_commandline.h"
#include "core/vdc_timing.h"
#include "core/vdc_debug.h"
#include "processing/vdc_grid.h"
#include "processing/vdc_func.h"
#include "processing/vdc_del_isosurface.h"
#include "processing/vdc_refinement.h"
#include "processing/vdc_sep_isov.h"
#include "processing/vdc_site_select.h"
#include "mesh/mesh_generation.h"
#include "vdc/mesh_io.h"
#include "vdc/nrrd_reader.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

//! @brief Print program header
void print_header() {
    std::cout << "========================================\n";
    std::cout << " vdc-del: Delaunay-based Dual Contouring\n";
    std::cout << "========================================\n\n";
}

namespace {

class DiagnosticCollector final : public vdc::DiagnosticSink {
public:
    void report(const vdc::Diagnostic& diagnostic) override
    {
        diagnostics.push_back(diagnostic);
    }

    std::vector<vdc::Diagnostic> diagnostics;
};

void render_diagnostics(const std::vector<vdc::Diagnostic>& diagnostics)
{
    for (const vdc::Diagnostic& diagnostic : diagnostics) {
        const char* label = "Info";
        if (diagnostic.severity == vdc::DiagnosticSeverity::Warning) {
            label = "Warning";
        } else if (diagnostic.severity == vdc::DiagnosticSeverity::Error) {
            label = "Error";
        }
        std::cerr << label << " [" << diagnostic.code << "]: "
                  << diagnostic.message << "\n";
        for (const std::string& context : diagnostic.context) {
            std::cerr << "  " << context << "\n";
        }
    }
}

void print_legacy_grid_metadata(const vdc::ScalarGrid& grid)
{
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);
    const float physical_max_x =
        static_cast<float>(nx - 1) * grid_physical_spacing(grid, 0);
    const float physical_max_y =
        static_cast<float>(ny - 1) * grid_physical_spacing(grid, 1);
    const float physical_max_z =
        static_cast<float>(nz - 1) * grid_physical_spacing(grid, 2);

    std::cout << "Grid dimensions: " << nx << "x" << ny << "x" << nz << "\n";
    std::cout << "Physical spacing: dx=" << grid_physical_spacing(grid, 0)
              << ", dy=" << grid_physical_spacing(grid, 1)
              << ", dz=" << grid_physical_spacing(grid, 2) << "\n";
    std::cout << "Internal spacing (grid units): dx=1, dy=1, dz=1\n";
    std::cout << "Bounds (grid units): [0, " << grid_index_max(grid, 0)
              << "] x [0, " << grid_index_max(grid, 1) << "] x [0, "
              << grid_index_max(grid, 2) << "]\n";
    // Preserve the legacy progress text. The physical mesh itself now applies
    // the supported NRRD origin once at the final conversion boundary.
    std::cout << "Bounds (physical): [0, " << physical_max_x << "] x [0, "
              << physical_max_y << "] x [0, " << physical_max_z << "]\n";
}

struct CycleAssignmentSnapshot {
    int cell = -1;
    int facet = -1;
    int slot = -1;
    int vertex = -1;
    int cycle = -1;
};

bool cycle_topology_snapshot_requested() noexcept
{
    const char* directory = std::getenv("VDC_CYCLE_SNAPSHOT_DIR");
    return directory != nullptr && *directory != '\0';
}

void dump_cycle_topology_snapshot_if_requested(
    const Delaunay& triangulation,
    const vdc::cycles::CycleTopology& topology,
    const std::string& stage)
{
    const char* directory_value = std::getenv("VDC_CYCLE_SNAPSHOT_DIR");
    if (directory_value == nullptr || *directory_value == '\0') {
        return;
    }

    const std::filesystem::path directory(directory_value);
    std::error_code directory_error;
    std::filesystem::create_directories(directory, directory_error);
    if (directory_error) {
        return;
    }
    std::ofstream output(directory / (stage + ".json"));
    if (!output) {
        return;
    }

    std::vector<Vertex_handle> vertices;
    for (auto vertex = triangulation.finite_vertices_begin();
         vertex != triangulation.finite_vertices_end(); ++vertex) {
        if (vertex->info().active && !vertex->info().is_dummy()) {
            vertices.push_back(vertex);
        }
    }
    std::sort(vertices.begin(), vertices.end(), [](Vertex_handle first, Vertex_handle second) {
        return first->info().metadata.id.value < second->info().metadata.id.value;
    });

    std::vector<CycleAssignmentSnapshot> assignments;
    for (auto cell = triangulation.finite_cells_begin();
         cell != triangulation.finite_cells_end(); ++cell) {
        for (int facet = 0; facet < 4; ++facet) {
            if (!cell->info().metadata.isosurface_facets[facet]) {
                continue;
            }
            for (int slot = 0; slot < 3; ++slot) {
                const int local_vertex = (facet + 1 + slot) % 4;
                const vdc::cycles::FacetVertexKey key{
                    vdc::cycles::FacetKey{
                        cell->info().metadata.id,
                        static_cast<std::uint8_t>(facet)},
                    static_cast<std::uint8_t>(slot)};
                const vdc::cycles::CycleAssignment* assignment = topology.assignment(key);
                assignments.push_back(CycleAssignmentSnapshot{
                    cell->info().metadata.id.legacy_value(),
                    facet,
                    slot,
                    cell->vertex(local_vertex)->info().metadata.id.legacy_value(),
                    assignment == nullptr ? -1 : assignment->cycle.legacy_value()});
            }
        }
    }
    std::sort(assignments.begin(), assignments.end(),
              [](const auto& first, const auto& second) {
                  return std::tie(first.cell, first.facet, first.slot) <
                         std::tie(second.cell, second.facet, second.slot);
              });

    output << "{\n  \"stage\": \"" << stage << "\",\n  \"vertices\": [\n";
    for (std::size_t vertex_index = 0; vertex_index < vertices.size(); ++vertex_index) {
        const Vertex_handle vertex = vertices[vertex_index];
        output << "    {\"vertex\": " << vertex->info().metadata.id.legacy_value()
               << ", \"cycles\": [";
        const auto* cycles = topology.cycles(vertex->info().metadata.id);
        const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();
        for (std::size_t cycle_index = 0; cycle_index < cycle_count; ++cycle_index) {
            if (cycle_index != 0) output << ", ";
            output << "[";
            for (std::size_t facet_index = 0;
                 facet_index < (*cycles)[cycle_index].facets.size(); ++facet_index) {
                if (facet_index != 0) output << ", ";
                const auto facet = (*cycles)[cycle_index].facets[facet_index];
                output << "[" << facet.cell.legacy_value() << ", "
                       << static_cast<int>(facet.facet_index) << "]";
            }
            output << "]";
        }
        output << "]}" << (vertex_index + 1 == vertices.size() ? "\n" : ",\n");
    }
    output << "  ],\n  \"assignments\": [\n";
    for (std::size_t index = 0; index < assignments.size(); ++index) {
        const auto& assignment = assignments[index];
        output << "    {\"cell\": " << assignment.cell
               << ", \"facet\": " << assignment.facet
               << ", \"slot\": " << assignment.slot
               << ", \"vertex\": " << assignment.vertex
               << ", \"cycle\": " << assignment.cycle << "}"
               << (index + 1 == assignments.size() ? "\n" : ",\n");
    }
    output << "  ]\n}\n";
}

bool zero_cycle_repair_budget_requested()
{
    const char* snapshot_directory = std::getenv("VDC_CYCLE_SNAPSHOT_DIR");
    const char* test_value = std::getenv("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET");
    return snapshot_directory != nullptr && *snapshot_directory != '\0' &&
           test_value != nullptr && std::string(test_value) == "1";
}

void dump_cycle_repair_result_for_test(const ModifyCyclesResult& result)
{
    if (!zero_cycle_repair_budget_requested()) {
        return;
    }
    const std::filesystem::path directory(std::getenv("VDC_CYCLE_SNAPSHOT_DIR"));
    std::ofstream output(directory / "repair.json");
    if (!output) {
        return;
    }
    output << "{\n"
           << "  \"converged\": " << (result.converged ? "true" : "false") << ",\n"
           << "  \"flips\": " << result.total_flips << ",\n"
           << "  \"problematic_edges\": " << result.problematic_edges << ",\n"
           << "  \"iterations\": " << result.iterations << ",\n"
           << "  \"rounds\": " << result.rounds << ",\n"
           << "  \"unresolved_vertices\": [";
    for (std::size_t index = 0; index < result.unresolved_vertices.size(); ++index) {
        if (index != 0U) {
            output << ", ";
        }
        output << result.unresolved_vertices[index].value;
    }
    output << "]\n}\n";
}

} // namespace

int main(int argc, char* argv[]) {
    // ========================================================================
    // Step 1: Parse command-line arguments
    // ========================================================================
    VdcParam param;
    parse_arguments(argc, argv, param);

    indicator = !param.terse;

    TimingStats::getInstance().startTimer("Total", "");

    if (!param.terse) {
        print_header();
        std::cout << "Input file: " << param.file_path << "\n";
        std::cout << "Isovalue: " << param.isovalue << "\n";
        std::cout << "Output format: " << param.output_format << "\n\n";
    }

    // ========================================================================
    // Step 2: Load grid data
    // ========================================================================
    TimingStats::getInstance().startTimer("LoadGrid", "Total");
    if (!param.terse) {
        std::cout << "Loading grid data...\n";
    }

    DiagnosticCollector input_diagnostics;
    TimingStats::getInstance().startTimer(
        "Load NRRD file", "1. Load Data and Grid Formation");
    auto loaded_grid = vdc::read_nrrd(param.file_path, &input_diagnostics);
    if (!loaded_grid) {
        const vdc::Error& error = loaded_grid.error();
        const auto teem_detail = std::find_if(
            error.context.begin(),
            error.context.end(),
            [](const std::string& value) {
                return value.rfind("teem_error=", 0) == 0;
            });
        if (error.code == vdc::ErrorCode::UnsupportedNrrdType) {
            std::cerr << "Unsupported NRRD data type.\n";
        } else if (teem_detail != error.context.end()) {
            std::cerr << "Error reading NRRD file: "
                      << teem_detail->substr(
                             std::string("teem_error=").size())
                      << "\n\n";
        } else {
            std::cerr << "Error reading NRRD file: " << error.message << "\n";
            for (const std::string& context : error.context) {
                std::cerr << "  " << context << "\n";
            }
        }
        return 1;
    }
    TimingStats::getInstance().stopTimer(
        "Load NRRD file", "1. Load Data and Grid Formation");
    TimingStats::getInstance().startTimer(
        "Grid initialization", "1. Load Data and Grid Formation");
    vdc::ScalarGrid grid = std::move(loaded_grid).value();
    TimingStats::getInstance().stopTimer(
        "Grid initialization", "1. Load Data and Grid Formation");
    render_diagnostics(input_diagnostics.diagnostics);

    if (!param.terse) {
        print_legacy_grid_metadata(grid);
        std::cout << "  Grid dimensions: "
                  << grid_sample_count(grid, 0) << " x "
                  << grid_sample_count(grid, 1) << " x "
                  << grid_sample_count(grid, 2) << "\n";
        std::cout << "  Grid spacing: 1 x 1 x 1\n";
    }

    TimingStats::getInstance().stopTimer("LoadGrid", "Total");

    // ========================================================================
    // Step 3: Optional supersampling
    // ========================================================================
    if (param.supersample && param.supersample_r > 1) {
        TimingStats::getInstance().startTimer("Supersample", "Total");
        if (!param.terse) {
            std::cout << "\nSupersampling by factor " << param.supersample_r << "...\n";
        }

        grid = supersample_grid(grid, param.supersample_r);

        if (!param.terse) {
            std::cout << "  New grid dimensions: "
                      << grid_sample_count(grid, 0) << " x "
                      << grid_sample_count(grid, 1) << " x "
                      << grid_sample_count(grid, 2) << "\n";
        }

        TimingStats::getInstance().stopTimer("Supersample", "Total");
    }

    if (boundary_crosses_isovalue(grid, param.isovalue)) {
        zero_boundary_shell(grid);
        if (!param.terse) {
            std::cout << "[INFO] Clamped boundary voxels to minimum scalar value.\n";
        }
    }

    // ========================================================================
    // Step 4: Find active cubes
    // ========================================================================
    TimingStats::getInstance().startTimer("FindActiveCubes", "Total");
    if (!param.terse) {
        std::cout << "\nFinding active cubes...\n";
    }

    std::vector<Cube> activeCubes;
    find_active_cubes(grid, param.isovalue, activeCubes);
    std::vector<Cube> activeCubes_pre_sep;
    if (!param.dump_site_selection_json.empty()) {
        activeCubes_pre_sep = activeCubes;
    }

    if (!param.terse) {
        std::cout << "  Found " << activeCubes.size() << " active cubes\n";
    }

    TimingStats::getInstance().stopTimer("FindActiveCubes", "Total");

    if (activeCubes.empty()) {
        std::cerr << "Error: No active cubes found at isovalue " << param.isovalue << "\n";
        return 1;
    }

    // ========================================================================
    // Step 4b: Optional separation (if -sep_dist/-sep_split specified)
    // ========================================================================
    if (param.sep) {
        TimingStats::getInstance().startTimer("Separation", "Total");
        if (!param.terse) {
            std::cout << "\nSeparating active cubes (sep_dist=" << param.sep_dist
                      << ", sep_split=" << param.sep_split << ")...\n";
        }

        std::vector<Cube> separated = separate_active_cubes(
            activeCubes, grid, param.isovalue, param.sep_dist, param.sep_split);
        activeCubes.swap(separated);

        if (!param.terse) {
            std::cout << "  Remaining cubes after separation: " << activeCubes.size() << "\n";
        }
        TimingStats::getInstance().stopTimer("Separation", "Total");

        if (activeCubes.empty()) {
            std::cerr << "Error: Separation removed all active cubes.\n";
            return 1;
        }
    }
    if (!param.dump_site_selection_json.empty()) {
        const std::vector<Cube>& pre = activeCubes_pre_sep.empty() ? activeCubes : activeCubes_pre_sep;
        vdc_debug::dump_site_selection_json(
            param.dump_site_selection_json,
            grid,
            param.isovalue,
            param.sep_dist,
            param.sep_split,
            pre,
            activeCubes);
    }

    // ========================================================================
    // Step 5: Construct Delaunay triangulation
    // ========================================================================
    TimingStats::getInstance().startTimer("Delaunay", "Total");
    if (!param.terse) {
        std::cout << "\nConstructing Delaunay triangulation...\n";
    }

    // Create grid facets for dummy points at boundaries
    std::vector<std::vector<GridFacets>> grid_facets = create_grid_facets(activeCubes);

    // Get cube centers for Delaunay vertices
    std::vector<Point> delaunaySites;
    std::vector<Point> delaunaySamples;

    // Use accurate iso-crossing points when explicitly requested or when
    // separation uses a refined subgrid (keeps site selection consistent).
    SiteSelectionStats site_stats;
    if (param.max_sep_mode) {
        std::vector<SepRegion> sep_regions;
        sep_regions.reserve(param.max_sep_regions.size());
        for (const auto &r : param.max_sep_regions) {
            sep_regions.push_back(SepRegion{{r[0], r[1], r[2]}, {r[3], r[4], r[5]}, r[6]});
        }
        TimingStats::getInstance().startTimer("SiteSelection", "Total");
        delaunaySites = select_sites_max_sep(
            grid, activeCubes, param.isovalue,
            param.max_sep_dist, param.site_subdiv, sep_regions, &site_stats);
        TimingStats::getInstance().stopTimer("SiteSelection", "Total");
        if (!param.terse) {
            std::cout << "\nMax-sep site selection (sep=" << param.max_sep_dist
                      << ", subdiv=" << param.site_subdiv << "):\n";
            std::cout << "  Bipolar edges examined: " << site_stats.bipolar_edges << "\n";
            std::cout << "  Selected sites: " << site_stats.accepted
                      << " (boundary pass: " << site_stats.boundary_accepted << ")\n";
        }
        if (delaunaySites.empty()) {
            std::cerr << "Error: Max-sep site selection produced no sites.\n";
            return 1;
        }
        delaunaySamples = delaunaySites;
    } else if (param.position_delv_on_isov) {
        delaunaySites = get_cube_accurate_iso_crossing_points(activeCubes);
        delaunaySamples = delaunaySites;
    } else {
        delaunaySites = get_cube_centers(activeCubes);
        delaunaySamples = get_cube_accurate_iso_crossing_points(activeCubes);
    }

    // Construct Delaunay triangulation
    vdc::delaunay::DelaunayState<Delaunay> delaunay_state;
    Delaunay& dt = delaunay_state.triangulation;
    auto delaunay_build = construct_delaunay_triangulation(
        dt, grid, grid_facets, param, delaunaySites, delaunaySamples);
    if (!delaunay_build) {
        std::cerr << "Error: " << delaunay_build.error().message << "\n";
        for (const std::string& context : delaunay_build.error().context) {
            std::cerr << "  " << context << "\n";
        }
        return 1;
    }
    delaunay_state.site_stats = delaunay_build.value();

    TimingStats::getInstance().stopTimer("Delaunay", "Total");

    if (param.refine_small_angles) {
        TimingStats::getInstance().startTimer("Refinement", "Total");
        auto refinement = refine_delaunay(dt, grid, activeCubes, param);
        TimingStats::getInstance().stopTimer("Refinement", "Total");
        if (!refinement) {
            std::cerr << "Error: " << refinement.error().message << "\n";
            for (const std::string& context : refinement.error().context) {
                std::cerr << "  " << context << "\n";
            }
            return 1;
        }
        const RefinementStats& refine_stats = refinement.value();
        delaunay_state.refinement_site_stats = {
            refine_stats.merged_points,
            refine_stats.dummy_collisions};

        if (!param.terse) {
            std::cout << "  Refinement iterations: " << refine_stats.iterations_run
                      << ", candidates: " << refine_stats.candidate_facets
                      << ", bipolar facets: " << refine_stats.bipolar_facets
                      << ", inserted sites: " << refine_stats.inserted_points
                      << "\n";
        }
    }

    if (!param.terse) {
        std::cout << "  Delaunay vertices: " << dt.number_of_vertices() << "\n";
        std::cout << "  Delaunay cells: " << dt.number_of_finite_cells() << "\n";
    }

    // Optional: Output Delaunay triangulation to OFF file
    if (param.out_delv) {
        // Derive filename from mesh output: delv_<basename>.off or delv_<basename>_crop.off
        std::string delv_filename;
        {
            std::filesystem::path mesh_path(param.output_filename);
            std::string stem = mesh_path.stem().string();
            if (stem.empty()) stem = "mesh";
            if (param.out_delv_has_bbox) {
                delv_filename = "delv_" + stem + "_crop.off";
            } else {
                delv_filename = "delv_" + stem + ".off";
            }
        }
        vdc_debug::write_delv_off(
            dt,
            delv_filename,
            param.out_delv_has_bbox,
            param.out_delv_bbox_min,
            param.out_delv_bbox_max,
            {grid_physical_spacing(grid, 0),
             grid_physical_spacing(grid, 1),
             grid_physical_spacing(grid, 2)});
    }

    // ========================================================================
    // Step 6: Compute cell circumcenters and scalar values
    // ========================================================================
    TimingStats::getInstance().startTimer("CellProcessing", "Total");
    if (!param.terse) {
        std::cout << "\nComputing cell circumcenters and scalars...\n";
    }

    compute_cell_circumcenters_and_scalars(dt, grid, param.isovalue);

    TimingStats::getInstance().stopTimer("CellProcessing", "Total");

    //Flip cell signs to remove very small dihedral angles between isosurface facets.
    if (param.flip_small_dihedral_cells) {
        TimingStats::getInstance().startTimer("CellProcessing", "SmallDihedralFlip");
        if (!param.terse) {
            std::cout << "Flipping small-dihedral cells...\n";
        }
        // Convert angle threshold from degrees to cosine (done once here for efficiency)
        const double cos_threshold = std::cos(param.dihedral_angle_threshold_deg * M_PI / 180.0);
        const int flipped = flip_cell_signs_for_small_isofacet_dihedral(
            dt, cos_threshold);
        if (!param.terse) {
            std::cout << "  Flipped " << flipped << " cells.\n";
        }
        TimingStats::getInstance().stopTimer("CellProcessing", "SmallDihedralFlip");
    }

    // ========================================================================
    // Step 7: Mark isosurface facets
    // ========================================================================
    TimingStats::getInstance().startTimer("MarkFacets", "Total");
    if (!param.terse) {
        std::cout << "Marking isosurface facets...\n";
    }

    mark_isosurface_facets(dt);

    TimingStats::getInstance().stopTimer("MarkFacets", "Total");

    if (!param.dump_facet_example_json.empty()) {
        vdc_debug::dump_isosurface_facet_example_json(param.dump_facet_example_json, param, dt);
    }

    // ========================================================================
    // Step 8: Mark active vertices
    // ========================================================================
    TimingStats::getInstance().startTimer("MarkVertices", "Total");
    if (!param.terse) {
        std::cout << "Marking active vertices...\n";
    }

    mark_active_vertices(dt);

    TimingStats::getInstance().stopTimer("MarkVertices", "Total");

    // ========================================================================
    // Step 9: Compute facet cycles around active vertices
    // ========================================================================
    TimingStats::getInstance().startTimer("CycleDetection", "Total");
    if (!param.terse) {
        std::cout << "\nComputing facet cycles...\n";
    }

    // Optional scalar-based pairing for ambiguous edges (asymptotic-decider
    // analogue on the dual Voronoi polygons). Applied through the modify-cycles
    // recompute machinery, which handles per-edge methods; the conflict-driven
    // flips on top remain the manifold safety net.
    EdgeMatchingStateMap decider_states;
    PairingDeciderStats decider_stats;
    if (param.pair_decider) {
        decider_states = compute_centroid_pairing_states(dt, grid, param.isovalue, &decider_stats);
        if (!param.terse) {
            std::cout << "Pairing decider: " << decider_stats.ambiguous_edges
                      << " ambiguous edges, " << decider_stats.sep_pos_decisions
                      << " decided SEP_POS, " << decider_stats.skipped << " skipped\n";
        }
        if (!param.mod_cyc) {
            std::cerr << "Warning: -pair_decider requires the modify-cycles pass; "
                         "-no_modcyc makes it a no-op.\n";
        }
    }

    auto cycle_detection = compute_facet_cycles(dt);
    if (!cycle_detection) {
        std::cerr << "Error: " << cycle_detection.error().message << "\n";
        for (const std::string& context : cycle_detection.error().context) {
            std::cerr << "  " << context << "\n";
        }
        return 1;
    }
    vdc::cycles::CycleTopology cycle_topology =
        std::move(cycle_detection).value();
    if (cycle_topology_snapshot_requested()) {
        const auto topology_parity =
            verify_legacy_cycle_topology_parity(dt, cycle_topology);
        if (!topology_parity) {
            std::cerr << "Error: " << topology_parity.error().message << "\n";
            for (const std::string& context : topology_parity.error().context) {
                std::cerr << "  " << context << "\n";
            }
            return 1;
        }
    }
    dump_cycle_topology_snapshot_if_requested(dt, cycle_topology, "initial");

    // Optional mod_cyc pass to fix non-manifolds from problematic matchings
    if (param.mod_cyc) {
        CycleRepairOptions repair_options;
        if (zero_cycle_repair_budget_requested()) {
            repair_options.maximum_seed_passes = 0;
            repair_options.maximum_rounds = 0;
            repair_options.maximum_vertex_recomputations = 0;
        }
        auto modification = modify_cycles_pass(
            dt,
            cycle_topology,
            param.pair_decider ? &decider_states : nullptr,
            repair_options);
        if (!modification) {
            std::cerr << "Error: " << modification.error().message << "\n";
            for (const std::string& context : modification.error().context) {
                std::cerr << "  " << context << "\n";
            }
            return 1;
        }
        const ModifyCyclesResult& modcyc_result = modification.value();
        dump_cycle_repair_result_for_test(modcyc_result);
        if (param.pair_decider && !param.terse) {
            std::cout << "Pairing decider seeds: " << modcyc_result.seeds_kept
                      << " kept, " << modcyc_result.seeds_reverted
                      << " reverted (open fans)\n";
        }
    }
    if (cycle_topology_snapshot_requested()) {
        const auto topology_parity =
            verify_legacy_cycle_topology_parity(dt, cycle_topology);
        if (!topology_parity) {
            std::cerr << "Error: " << topology_parity.error().message << "\n";
            for (const std::string& context : topology_parity.error().context) {
                std::cerr << "  " << context << "\n";
            }
            return 1;
        }
    }
    dump_cycle_topology_snapshot_if_requested(dt, cycle_topology, "final");

    TimingStats::getInstance().stopTimer("CycleDetection", "Total");

    // ========================================================================
    // Step 10: Compute cycle isovertices
    // ========================================================================
    TimingStats::getInstance().startTimer("IsovertexComputation", "Total");
    if (!param.terse) {
        std::cout << "Computing isovertex positions...\n";
    }

    std::string multi_isov_trace_dir;
    if (param.multi_isov_trace) {
        multi_isov_trace_dir = vdc_debug::prepare_multi_isov_trace_dir(argv[0], param);
    }

    const CycleIsovertexOptions isovertex_options{
        param.position_multi_isov_on_delv,
        param.multi_isov_trace,
        param.foldover,
        param.use_sep_dir,
        param.move_cap,
        param.move_cap_strict,
        multi_isov_trace_dir,
        param.sep_split,
        param.supersample_r,
        // With multi-resolution regions the move-cap must respect the finest
        // separation anywhere, so use the minimum.
        param.max_sep_mode
            ? [&] {
                  double s = param.max_sep_dist;
                  for (const auto &r : param.max_sep_regions) s = std::min(s, r[6]);
                  return s;
              }()
            : 0.0,
    };

    auto cycle_positions = compute_cycle_isovertices(
        dt, grid, cycle_topology, param.isovalue, isovertex_options);
    if (!cycle_positions) {
        std::cerr << "Error: " << cycle_positions.error().message << "\n";
        for (const std::string& context : cycle_positions.error().context) {
            std::cerr << "  " << context << "\n";
        }
        return 1;
    }

    TimingStats::getInstance().stopTimer("IsovertexComputation", "Total");

    if (!param.dump_multicycle_json.empty()) {
        vdc_debug::dump_multicycle_vertex_example_json(param.dump_multicycle_json, param, dt);
    }

    // ========================================================================
    // Step 11: Generate triangles
    // ========================================================================
    TimingStats::getInstance().startTimer("TriangleGeneration", "Total");
    if (!param.terse) {
        std::cout << "\nGenerating isosurface triangles...\n";
    }

    DiagnosticCollector mesh_diagnostics;
    auto index_mesh_result = vdc::mesh::build_surface_mesh(
        dt,
        cycle_topology,
        cycle_positions.value().positions,
        &mesh_diagnostics);
    if (!index_mesh_result) {
        std::cerr << "Error: " << index_mesh_result.error().message << "\n";
        for (const std::string& context : index_mesh_result.error().context) {
            std::cerr << "  " << context << "\n";
        }
        return 1;
    }
    vdc::Mesh index_mesh = std::move(index_mesh_result).value();

    // The legacy debug writers still need owner/cycle metadata. Keep their
    // compatibility view off the normal output path until Package 9 moves the
    // research dumps onto neutral trace events.
    const bool needs_legacy_debug_mesh =
        debug || !param.dump_isovertex_map.empty() ||
        (param.multi_isov_trace && !multi_isov_trace_dir.empty());
    if (needs_legacy_debug_mesh) {
        DelaunayIsosurface debug_surface;
        generate_isosurface_triangles(dt, cycle_topology, debug_surface);
        debug_surface.vertex_scale = {
            grid_physical_spacing(grid, 0),
            grid_physical_spacing(grid, 1),
            grid_physical_spacing(grid, 2)};
        if (!param.dump_isovertex_map.empty()) {
            vdc_debug::dump_isovertex_map_txt(
                param.dump_isovertex_map, debug_surface);
        }
        if (param.multi_isov_trace && !multi_isov_trace_dir.empty()) {
            vdc_debug::dump_duplicate_isovertex_positions(
                multi_isov_trace_dir, debug_surface);
        }
    }
    render_diagnostics(mesh_diagnostics.diagnostics);

    auto physical_mesh_result = vdc::mesh::convert_mesh_to_physical_coordinates(
        std::move(index_mesh), grid.transform());
    if (!physical_mesh_result) {
        std::cerr << "Error: " << physical_mesh_result.error().message << "\n";
        for (const std::string& context : physical_mesh_result.error().context) {
            std::cerr << "  " << context << "\n";
        }
        return 1;
    }
    vdc::Mesh surface_mesh = std::move(physical_mesh_result).value();

    const size_t num_vertices = surface_mesh.vertices.size();
    const size_t num_triangles = surface_mesh.triangles.size();

    if (!param.terse) {
        std::cout << "  Generated " << num_vertices << " vertices\n";
        std::cout << "  Generated " << num_triangles << " triangles\n";
    }

    TimingStats::getInstance().stopTimer("TriangleGeneration", "Total");

    // ========================================================================
    // Step 12: Output mesh
    // ========================================================================
    TimingStats::getInstance().startTimer("Output", "Total");

    // Determine output filename
    std::string output_filename = param.output_filename;
    if (output_filename.empty()) {
        // Generate default filename from input
        size_t last_slash = param.file_path.find_last_of("/\\");
        size_t last_dot = param.file_path.find_last_of(".");
        std::string basename = param.file_path.substr(
            last_slash == std::string::npos ? 0 : last_slash + 1,
            last_dot == std::string::npos ? std::string::npos : last_dot - (last_slash == std::string::npos ? 0 : last_slash + 1)
        );
        output_filename = basename + "_del." + param.output_format;
    }

    if (!param.terse) {
        std::cout << "\nWriting output to " << output_filename << "...\n";
    }

    const vdc::Result<void> write_result =
        param.output_format == "ply"
            ? vdc::write_ply(output_filename, surface_mesh)
            : vdc::write_off(output_filename, surface_mesh);

    TimingStats::getInstance().stopTimer("Output", "Total");

    // ========================================================================
    // Print timing statistics if requested
    // ========================================================================
    TimingStats::getInstance().stopTimer("Total", "");

    if (!write_result) {
        // Keep the established CLI text while the structured error retains
        // the precise open/write/flush/rename failure context.
        std::cerr << "Error: Could not open file " << output_filename
                  << " for writing.\n";
        return 1;
    }

    if (param.terse) {
        std::cout << num_vertices << " isosurface vertices. "
                  << num_triangles << " isosurface triangles.\n";
        std::cout << "Wrote output to file: " << output_filename << "\n";
        return 0;
    }

    std::cout << "Wrote output to file: " << output_filename << "\n";

    if (param.timing_stats) {
        std::cout << "\n";
        TimingStats::getInstance().printReport();
    }

    std::cout << "\nDone!\n";
    return 0;
}
