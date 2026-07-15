//! @file cycle_positioning.cpp
//! @brief Cycle-isovertex positioning and orchestration.

#include "cycles/cycle_positioning.h"

#include "cycles/cycle_resolution.h"
#include "cycles/cycle_validation.h"
#include "delaunay/cell_index.h"
#include "vdc_debug.h"

#include <CGAL/exceptions.h>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

using vdc::cycles::apply_dihedral_orientation_gate_to_cycle_position;
using vdc::cycles::build_isosurface_edge_membership_set;
using vdc::cycles::compute_cycle_maxdist_to_opposite_face_planes;
using vdc::cycles::compute_cycle_separating_direction;
using vdc::cycles::CycleFoldoverEdgeInfo;
using vdc::cycles::CycleIsovertexOptions;
using vdc::cycles::CycleMoveCapBound;
using vdc::cycles::CycleResolutionObserver;
using vdc::cycles::detect_cycle_crossover_edge_direction;
using vdc::cycles::IsosurfaceEdgeSet;
using vdc::cycles::IsovertexComputationStats;
using vdc::cycles::PhasePosition;
using vdc::cycles::Placement;
using vdc::cycles::PositioningPlan;
using vdc::cycles::resolve_multicycle_self_intersections;
using vdc::cycles::simplify_cycle_facets;
using vdc::cycles::squared_distance;
using vdc::cycles::Stage;
using vdc::cycles::StrictTetPreservationContext;

namespace vdc {
namespace {

Cell_handle lookup_cell(const std::vector<Cell_handle> &cells, int idx) {
    if (idx < 0 || static_cast<size_t>(idx) >= cells.size()) {
        return Cell_handle();
    }
    return cells[static_cast<size_t>(idx)];
}

float legacy_grid_physical_spacing(const vdc::ScalarGrid &grid, std::size_t axis) noexcept {
    return static_cast<float>(grid.transform().spacing[axis]);
}

vdc::Error cycle_resolution_error(std::string message, std::vector<std::string> context = {}) {
    return vdc::Error{vdc::ErrorCode::CycleResolutionFailed, std::move(message),
                      std::move(context)};
}

[[nodiscard]] std::vector<Vertex_handle> sorted_active_owners(const Delaunay &dt) {
    std::vector<Vertex_handle> owners;
    for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end(); ++vertex) {
        if (vertex->info().active && !vertex->info().is_dummy()) {
            owners.push_back(vertex);
        }
    }
    std::sort(owners.begin(), owners.end(), [](Vertex_handle first, Vertex_handle second) {
        return first->info().metadata.id.value < second->info().metadata.id.value;
    });
    return owners;
}

[[nodiscard]] bool valid_cycle_closure(const vdc::cycles::CycleClosure closure) noexcept {
    switch (closure) {
    case vdc::cycles::CycleClosure::Closed:
    case vdc::cycles::CycleClosure::Open:
    case vdc::cycles::CycleClosure::Branched:
        return true;
    }
    return false;
}

[[nodiscard]] vdc::Result<void>
validate_positioning_inputs(const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
                            const vdc::cycles::CycleTopology &topology) {
    using vdc::cycles::FacetKey;
    using vdc::cycles::FacetVertexKey;
    using vdc::cycles::StrongIdHash;
    using vdc::cycles::VertexId;

    const std::vector<Vertex_handle> owners = sorted_active_owners(dt);
    if (owners.size() != topology.cycles_by_vertex.size()) {
        return cycle_resolution_error(
            "Explicit cycle topology and active owners have different owner counts",
            {"active_owners=" + std::to_string(owners.size()),
             "topology_owners=" + std::to_string(topology.cycles_by_vertex.size())});
    }

    std::unordered_set<VertexId, StrongIdHash<VertexId>> owner_ids;
    owner_ids.reserve(owners.size());
    std::vector<FacetKey> owner_facets;
    std::size_t expected_assignment_count = 0;
    for (Vertex_handle owner : owners) {
        const VertexId owner_id = owner->info().metadata.id;
        if (!owner_id.valid() || !owner_ids.insert(owner_id).second) {
            return cycle_resolution_error("Active cycle owners do not have unique valid vertex IDs",
                                          {"owner=" + std::to_string(owner_id.value)});
        }

        const auto *cycles = topology.cycles(owner_id);
        if (cycles == nullptr || cycles->empty()) {
            return cycle_resolution_error(
                "An active owner is missing cycles in the explicit topology",
                {"owner=" + std::to_string(owner_id.value)});
        }
        const auto &legacy_cycles = owner->info().facet_cycles;
        if (legacy_cycles.size() != cycles->size()) {
            return cycle_resolution_error(
                "Legacy and explicit topology have different cycle counts",
                {"owner=" + std::to_string(owner_id.value),
                 "topology_cycles=" + std::to_string(cycles->size()),
                 "legacy_cycles=" + std::to_string(legacy_cycles.size())});
        }

        std::size_t owner_facet_count = 0;
        for (const vdc::cycles::Cycle &cycle : *cycles) {
            owner_facet_count += cycle.facets.size();
        }
        owner_facets.clear();
        if (owner_facets.capacity() < owner_facet_count) {
            owner_facets.reserve(owner_facet_count);
        }

        for (std::size_t cycle_index = 0; cycle_index < cycles->size(); ++cycle_index) {
            const vdc::cycles::Cycle &cycle = (*cycles)[cycle_index];
            if (cycle.owner != owner_id || !cycle.id.valid() || cycle.id.value != cycle_index ||
                cycle.facets.empty() || !valid_cycle_closure(cycle.closure)) {
                return cycle_resolution_error(
                    "Explicit cycles must be nonempty, dense, and owner-local",
                    {"owner=" + std::to_string(owner_id.value),
                     "cycle=" + std::to_string(cycle_index)});
            }

            const auto &legacy_cycle = legacy_cycles[cycle_index];
            if (legacy_cycle.size() != cycle.facets.size()) {
                return cycle_resolution_error(
                    "Legacy and explicit cycles have different facet counts",
                    {"owner=" + std::to_string(owner_id.value),
                     "cycle=" + std::to_string(cycle_index),
                     "topology_facets=" + std::to_string(cycle.facets.size()),
                     "legacy_facets=" + std::to_string(legacy_cycle.size())});
            }

            for (std::size_t facet_offset = 0; facet_offset < cycle.facets.size(); ++facet_offset) {
                const FacetKey facet = cycle.facets[facet_offset];
                const auto &[legacy_cell, legacy_facet] = legacy_cycle[facet_offset];
                if (!facet.cell.valid() || facet.facet_index >= 4U ||
                    legacy_cell != facet.cell.legacy_value() ||
                    legacy_facet != static_cast<int>(facet.facet_index)) {
                    return cycle_resolution_error(
                        "Legacy cycle order does not exactly match explicit topology",
                        {"owner=" + std::to_string(owner_id.value),
                         "cycle=" + std::to_string(cycle_index),
                         "facet_offset=" + std::to_string(facet_offset),
                         "facet_cell=" + std::to_string(facet.cell.value),
                         "facet=" + std::to_string(facet.facet_index)});
                }
                if (std::find(owner_facets.begin(), owner_facets.end(), facet) !=
                    owner_facets.end()) {
                    return cycle_resolution_error("A facet repeats in an owner's explicit cycles",
                                                  {"owner=" + std::to_string(owner_id.value),
                                                   "cycle=" + std::to_string(cycle_index),
                                                   "facet_cell=" + std::to_string(facet.cell.value),
                                                   "facet=" + std::to_string(facet.facet_index)});
                }
                owner_facets.push_back(facet);

                Cell_handle cell = lookup_cell(cell_by_index, facet.cell.legacy_value());
                if (cell == Cell_handle() ||
                    !cell->info().metadata.isosurface_facets[facet.facet_index]) {
                    return cycle_resolution_error(
                        "Explicit topology references a missing or unmarked facet",
                        {"owner=" + std::to_string(owner_id.value),
                         "cycle=" + std::to_string(cycle_index),
                         "facet_cell=" + std::to_string(facet.cell.value),
                         "facet=" + std::to_string(facet.facet_index)});
                }

                int owner_slot = -1;
                for (int slot = 0; slot < 3; ++slot) {
                    const int local = (static_cast<int>(facet.facet_index) + 1 + slot) % 4;
                    if (cell->vertex(local) == owner) {
                        owner_slot = slot;
                        break;
                    }
                }
                if (owner_slot < 0) {
                    return cycle_resolution_error(
                        "An explicit cycle facet does not contain its owner",
                        {"owner=" + std::to_string(owner_id.value),
                         "cycle=" + std::to_string(cycle_index),
                         "facet_cell=" + std::to_string(facet.cell.value),
                         "facet=" + std::to_string(facet.facet_index)});
                }

                const FacetVertexKey key{facet, static_cast<std::uint8_t>(owner_slot)};
                const auto *assignment = topology.assignment(key);
                if (assignment == nullptr || assignment->owner != owner_id ||
                    assignment->cycle != cycle.id) {
                    return cycle_resolution_error(
                        "A facet assignment does not match its explicit owner/cycle",
                        {"owner=" + std::to_string(owner_id.value),
                         "cycle=" + std::to_string(cycle_index),
                         "facet_cell=" + std::to_string(facet.cell.value),
                         "facet=" + std::to_string(facet.facet_index),
                         "facet_vertex_slot=" + std::to_string(owner_slot)});
                }
                ++expected_assignment_count;
            }
        }
    }

    if (expected_assignment_count != topology.facet_assignments.size()) {
        return cycle_resolution_error(
            "Explicit topology contains missing or extra facet assignments",
            {"expected_assignments=" + std::to_string(expected_assignment_count),
             "actual_assignments=" + std::to_string(topology.facet_assignments.size())});
    }
    return {};
}

[[nodiscard]] vdc::Result<vdc::cycles::CyclePositions>
collect_and_validate_cycle_positions(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                     const char *stage) {
    using vdc::cycles::CycleAssignment;
    using vdc::cycles::CycleId;
    using vdc::cycles::CyclePositions;
    std::size_t expected_position_count = 0;
    for (const auto &[owner, cycles] : topology.cycles_by_vertex) {
        (void)owner;
        expected_position_count += cycles.size();
    }

    CyclePositions positions;
    positions.by_cycle.reserve(expected_position_count);
    for (auto owner = dt.finite_vertices_begin(); owner != dt.finite_vertices_end(); ++owner) {
        if (!owner->info().active || owner->info().is_dummy()) {
            continue;
        }
        const auto owner_id = owner->info().metadata.id;
        const auto *cycles = topology.cycles(owner_id);
        const auto &legacy_positions = owner->info().cycle_isovertices;
        if (cycles == nullptr || legacy_positions.size() != cycles->size()) {
            return cycle_resolution_error(
                "Legacy position count does not match explicit topology",
                {std::string("stage=") + stage, "owner=" + std::to_string(owner_id.value),
                 "topology_cycles=" + std::to_string(cycles == nullptr ? 0U : cycles->size()),
                 "legacy_positions=" + std::to_string(legacy_positions.size())});
        }

        for (std::size_t index = 0; index < cycles->size(); ++index) {
            const Point &legacy = legacy_positions[index];
            const vdc::Point3d position{legacy.x(), legacy.y(), legacy.z()};
            if (!std::isfinite(position.x) || !std::isfinite(position.y) ||
                !std::isfinite(position.z)) {
                return cycle_resolution_error("Cycle positioning produced a nonfinite position",
                                              {std::string("stage=") + stage,
                                               "owner=" + std::to_string(owner_id.value),
                                               "cycle=" + std::to_string(index)});
            }

            const CycleAssignment assignment{owner_id, CycleId(index)};
            if (!positions.by_cycle.emplace(assignment, position).second) {
                return cycle_resolution_error(
                    "Cycle positioning produced a duplicate owner/cycle position",
                    {std::string("stage=") + stage, "owner=" + std::to_string(owner_id.value),
                     "cycle=" + std::to_string(index)});
            }
        }
    }

    if (positions.by_cycle.size() != expected_position_count) {
        return cycle_resolution_error("Cycle positioning produced missing or extra cycle positions",
                                      {std::string("stage=") + stage,
                                       "expected=" + std::to_string(expected_position_count),
                                       "actual=" + std::to_string(positions.by_cycle.size())});
    }

    return positions;
}

[[nodiscard]] vdc::cycles::CycleResolutionResult make_resolution_result(
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
    const std::vector<Vertex_handle> &multi_cycle_vertices, vdc::cycles::CyclePositions positions,
    const IsovertexComputationStats &statistics, const std::size_t stabilization_passes,
    const bool geometric_resolution_attempted) {
    using vdc::cycles::ResolutionStatus;
    using vdc::cycles::ResolutionStrategy;

    vdc::cycles::CycleResolutionResult result;
    result.positions = std::move(positions);
    result.statistics = statistics;

    // Multi-cycle owners are the always-on resolution surface, including the
    // forced-site mode where coincident positions are intentional and Stage 2
    // is skipped. A recorded unresolved attempt may also come from a targeted
    // single-cycle boundary fan, so broaden the final scan in that case only.
    std::vector<Vertex_handle> validation_owners;
    if (statistics.had_unresolved) {
        validation_owners = sorted_active_owners(dt);
    } else {
        validation_owners.reserve(multi_cycle_vertices.size());
        for (Vertex_handle owner : multi_cycle_vertices) {
            if (owner != Vertex_handle() && owner->info().active && !owner->info().is_dummy()) {
                validation_owners.push_back(owner);
            }
        }
        std::sort(validation_owners.begin(), validation_owners.end(),
                  [](Vertex_handle first, Vertex_handle second) {
                      return first->info().metadata.id.value < second->info().metadata.id.value;
                  });
        validation_owners.erase(std::unique(validation_owners.begin(), validation_owners.end(),
                                            [](Vertex_handle first, Vertex_handle second) {
                                                return first->info().metadata.id ==
                                                       second->info().metadata.id;
                                            }),
                                validation_owners.end());
    }

    for (Vertex_handle owner : validation_owners) {
        const auto &legacy_positions = owner->info().cycle_isovertices;
        if (!vdc::cycles::check_self_intersection(owner, legacy_positions, dt, cell_by_index,
                                                  false)) {
            continue;
        }

        const int remaining_pairs =
            vdc::cycles::count_self_intersection_pairs(owner, legacy_positions, dt, cell_by_index);
        std::vector<std::string> context{"vertex=" +
                                             std::to_string(owner->info().metadata.id.value),
                                         "cycle_count=" + std::to_string(legacy_positions.size()),
                                         "passes=" + std::to_string(stabilization_passes),
                                         "remaining_pairs=" + std::to_string(remaining_pairs)};
        if (const auto witness = vdc::cycles::find_self_intersection_witness(
                owner, legacy_positions, dt, cell_by_index)) {
            context.push_back("witness=cycle(" + std::to_string(witness->cycle0) + "," +
                              std::to_string(witness->cycle1) + ") tri(" +
                              std::to_string(witness->tri0) + "," + std::to_string(witness->tri1) +
                              ")");
        }
        result.diagnostics.push_back(
            vdc::Diagnostic{vdc::DiagnosticSeverity::Warning, "cycle.self_intersection_unresolved",
                            "Cycle positions retain a self-intersection", std::move(context)});
    }

    if (!result.diagnostics.empty()) {
        result.status = ResolutionStatus::UNRESOLVED;
        const int final_unresolved = static_cast<int>(std::min(
            result.diagnostics.size(), static_cast<std::size_t>(std::numeric_limits<int>::max())));
        result.statistics.self_intersection_detected =
            std::max(result.statistics.self_intersection_detected, final_unresolved);
        result.statistics.self_intersection_unresolved =
            std::max(result.statistics.self_intersection_unresolved, final_unresolved);
        result.statistics.had_unresolved = true;
    } else if (statistics.self_intersection_resolved > 0) {
        result.status = ResolutionStatus::RESOLVED;
    } else {
        result.status = ResolutionStatus::NOT_NEEDED;
    }
    result.strategy = (geometric_resolution_attempted &&
                       (statistics.self_intersection_resolved > 0 || !result.diagnostics.empty()))
                          ? ResolutionStrategy::GEOMETRIC_SEPARATION
                          : ResolutionStrategy::NONE;
    return result;
}

} // namespace

// ============================================================================
// Cycle-isovertex computation
// ============================================================================

Point compute_centroid_of_voronoi_edge_and_isosurface(
    const Delaunay &dt, const vdc::ScalarGrid &, float isovalue, Vertex_handle,
    const std::vector<std::pair<int, int>> &cycle_facets,
    const std::vector<Cell_handle> &cell_by_index) {

    double cx = 0, cy = 0, cz = 0;
    int numI = 0;

    for (const auto &[cell_idx, facet_idx] : cycle_facets) {
        if (facet_idx < 0 || facet_idx >= 4) {
            throw std::runtime_error("Invalid facet index in cycle facets.");
        }

        Cell_handle cellA = lookup_cell(cell_by_index, cell_idx);
        if (cellA == Cell_handle()) {
            throw std::runtime_error("Cycle facet references invalid cell index.");
        }
        Cell_handle cellB = cellA->neighbor(facet_idx);

        if (dt.is_infinite(cellB)) {
            throw std::runtime_error("Cycle facet references an infinite neighbor cell.");
        }

        // Get circumcenters (dual Voronoi vertices)
        Point wA = cellA->info().circumcenter_point();
        Point wB = cellB->info().circumcenter_point();

        // Get scalar values at circumcenters
        const float sA = static_cast<float>(cellA->info().metadata.circumcenter_scalar);
        const float sB = static_cast<float>(cellB->info().metadata.circumcenter_scalar);

        // Linear interpolation to find an isovalue crossing point on the Voronoi edge.
        //
        // NOTE: In the standard pipeline, facets are marked only from the positive-cell
        // side and (sA - sB) is strictly positive and the isovalue is bracketed.
        // Some experimental pipelines may flip cell signs (without changing sA/sB),
        // in which case the scalar ordering can be reversed or the isovalue may not be
        // bracketed by sA and sB. Handle these cases deterministically by:
        // - using the symmetric interpolation formula,
        // - clamping t to [0,1] so the point lies on the segment between circumcenters.
        const float denom = sB - sA;
        float t = 0.5f;
        if (std::fabs(denom) > 1e-20f) {
            t = (isovalue - sA) / denom;
            if (t < 0.0f)
                t = 0.0f;
            if (t > 1.0f)
                t = 1.0f;
        }

        // Interpolate position
        double px = wA.x() + t * (wB.x() - wA.x());
        double py = wA.y() + t * (wB.y() - wA.y());
        double pz = wA.z() + t * (wB.z() - wA.z());

        cx += px;
        cy += py;
        cz += pz;
        numI++;
    }

    if (numI == 0) {
        // According to vdc-DelaunayBased.txt this should never happen.
        throw std::runtime_error("Compute_centroid_of_Voronoi_edge_and_isosurface(): numI == 0.");
    }

    return Point(cx / numI, cy / numI, cz / numI);
}

// ============================================================================
// Positioning helpers
// ============================================================================
double compute_sphere_radius(Vertex_handle, const Delaunay &, const vdc::ScalarGrid &,
                             int sep_split, int supersample_r) {
    // Sphere radius for multi-cycle isovertex projection: inscribed sphere
    // of the effective grid cell that the Delaunay vertex is located in.
    //
    // The effective cell side length accounts for:
    // - sep_split: Number of cube splits per axis (K splits -> factor K+1)
    //   e.g., -sep_split 2 divides each axis by 3
    // - supersample_r: Supersample factor
    //   e.g., -supersample 2 divides each axis by 2
    //
    // Formula: effective_side_length = grid_spacing / (subgrid_scale * supersample_scale)
    // Inscribed sphere radius = 0.5 * effective_side_length

    const double grid_spacing = 1.0;

    // Subgrid scale from sep_split: K splits means divide by (K+1)
    const double subgrid_scale = static_cast<double>(std::max(1, sep_split + 1));

    // Supersample scale: factor R means divide by R
    const double supersample_scale = static_cast<double>(std::max(1, supersample_r));

    const double effective_side_length = grid_spacing / (subgrid_scale * supersample_scale);

    // Inscribed sphere radius is half the side length of the effective cube
    return 0.5 * effective_side_length;
}

static void set_phase_position(PhasePosition &phase, const Point &position) {
    phase.applicable = true;
    phase.x = position.x();
    phase.y = position.y();
    phase.z = position.z();
}

// ============================================================================
// Sub-routine: Initialize isovertices per cycle
// ============================================================================

static std::vector<Vertex_handle> initialize_cycle_isovertices(
    Delaunay &dt, const vdc::ScalarGrid &grid, float isovalue,
    const std::vector<Cell_handle> &cell_by_index, IsovertexComputationStats &stats,
    bool position_multi_isov_on_delv, bool move_cap, bool move_cap_strict, int sep_split,
    int supersample_r, double site_sep_dist, const StrictTetPreservationContext &strict_context,
    CycleResolutionObserver *observer, vdc::DiagnosticSink *debug_sink) {
    std::vector<Vertex_handle> multi_cycle_vertices;

    // Iterate over all finite vertices in the Delaunay triangulation.
    // For each active vertex with assigned cycles, compute initial isovertex positions.
    for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
        // Skip inactive vertices and boundary dummy vertices.
        if (!vit->info().active)
            continue;
        if (vit->info().is_dummy())
            continue;

        auto &cycles = vit->info().facet_cycles;
        auto &isovertices = vit->info().cycle_isovertices;

        // Skip vertices with no cycles (shouldn't happen for active vertices).
        if (cycles.empty())
            continue;

        isovertices.resize(cycles.size());

        Point cube_center = vit->point();

        if (cycles.size() == 1) {
            // ----------------------------------------------------------------
            // Single cycle vertex: position isovertex at the isosurface sample
            // ----------------------------------------------------------------
            // Prefer the precomputed isosurface sample point when available.
            // Refinement-inserted vertices may not have a cube-derived sample.
            if (vit->info().metadata.isosurface_sample) {
                isovertices[0] = vit->info().isosurface_sample_point();
            } else {
                // Fallback: compute centroid of Voronoi-edge/isovalue intersections for this cycle.
                isovertices[0] = compute_centroid_of_voronoi_edge_and_isosurface(
                    dt, grid, isovalue, vit, cycles[0], cell_by_index);
            }
            stats.single_cycle_count++;
        } else {
            // ----------------------------------------------------------------
            // Multi-cycle vertex: min-sphere separation direction + sphere projection
            // ----------------------------------------------------------------
            // For vertices where the isosurface passes through multiple times
            // (creating multiple cycles), we compute a separate isovertex per cycle.
            // Each isovertex is positioned by:
            //   1. Computing cycle separating direction using min-sphere of facet normals
            //   2. Projecting from the Delaunay site along that direction onto a sphere
            // This matches the directional model used by -use_sep_dir.
            if (position_multi_isov_on_delv) {
                for (size_t c = 0; c < cycles.size(); ++c) {
                    isovertices[c] = cube_center;
                    if (observer != nullptr) {
                        PositioningPlan record{};
                        record.vertex = vit->info().metadata.id.legacy_value();
                        record.cycle = static_cast<int>(c);
                        record.cycle_count = static_cast<int>(cycles.size());
                        record.facet_count = static_cast<int>(cycles[c].size());
                        record.simplified_facet_count = record.facet_count;
                        record.placement = Placement::FORCED_SITE;
                        set_phase_position(record.site, cube_center);
                        set_phase_position(record.after_orientation_gate_final, cube_center);
                        observer->record_positioning_plan(record);
                    }
                }
            } else {
                // site_sep_dist is in physical units; the projection radius lives in
                // internal coordinates, so divide by the largest physical step to stay
                // within half the (internal) inter-site distance under anisotropy.
                const double sphere_radius =
                    (site_sep_dist > 0.0)
                        ? 0.5 * site_sep_dist /
                              std::max({1.0F, legacy_grid_physical_spacing(grid, 0),
                                        legacy_grid_physical_spacing(grid, 1),
                                        legacy_grid_physical_spacing(grid, 2)})
                        : compute_sphere_radius(vit, dt, grid, sep_split, supersample_r);
                const bool trace_cap =
                    vdc::debug::trace_selfi_enabled(vit->info().metadata.id.legacy_value());
                if (trace_cap) {
                    // For traced multi-cycle vertices, always dump cycle metadata even when
                    // this vertex has no local Stage-2 self-intersection.
                    vdc::debug::maybe_dump_selfi_cycle_metadata(dt, vit, cell_by_index);
                }
                struct InitialCycleDirPlan {
                    bool has_foldover_edge = false;
                    CycleFoldoverEdgeInfo foldover;
                    int foldover_candidates_ge4 = 0;
                    bool skip_sep_dir_for_foldover = false;
                    bool sep_dir_attempted = false;
                    bool sep_dir_found_original = false;
                    float sep_dir_original[3] = {0.0f, 0.0f, 0.0f};
                    bool simplify_attempted = false;
                    int simplified_facet_count = 0;
                    bool sep_dir_found_simplified = false;
                    float sep_dir_simplified[3] = {0.0f, 0.0f, 0.0f};
                    bool has_sep_dir = false;
                    float sep_dir[3] = {0.0f, 0.0f, 0.0f};
                    double maxdist = std::numeric_limits<double>::infinity();
                    int acute_dihedral_constraints = 0;
                    int strict_preserve_hits = 0;
                    int strict_preserve_rejects = 0;
                    int direction_keep = 0;
                    int direction_skip = 0;
                    bool directional_cap_applied = false;
                    double cap_radius = 0.0;
                    Point projected = Point(0.0, 0.0, 0.0);
                    Placement placement = Placement::SITE_FALLBACK;
                    bool orientation_gate_moved_to_site = false;
                };

                std::vector<InitialCycleDirPlan> plans(cycles.size());
                auto project_from_center_vec = [&cube_center](const Vector3 &dir,
                                                              double r) -> Point {
                    return Point(cube_center.x() + r * dir.x(), cube_center.y() + r * dir.y(),
                                 cube_center.z() + r * dir.z());
                };

                for (size_t c = 0; c < cycles.size(); ++c) {
                    InitialCycleDirPlan &plan = plans[c];
                    plan.projected = cube_center;
                    plan.simplified_facet_count = static_cast<int>(cycles[c].size());

                    int fold_candidates = 0;
                    plan.foldover = detect_cycle_crossover_edge_direction(
                        vit, cycles[c], cell_by_index, dt, &fold_candidates);
                    plan.foldover_candidates_ge4 = fold_candidates;
                    plan.has_foldover_edge = plan.foldover.found;

                    // Requested logic (2-cycle case): if this cycle has a 4-facet shared edge,
                    // skip sep-dir computation for that cycle and handle placement after both
                    // cycles are classified.
                    plan.skip_sep_dir_for_foldover = (cycles.size() == 2 && plan.has_foldover_edge);
                    if (!plan.skip_sep_dir_for_foldover) {
                        plan.sep_dir_attempted = true;
                        plan.has_sep_dir = compute_cycle_separating_direction(
                            vit, cycles[c], cell_by_index, dt, static_cast<int>(c), plan.sep_dir,
                            "", debug_sink);
                        plan.sep_dir_found_original = plan.has_sep_dir;
                        std::copy(std::begin(plan.sep_dir), std::end(plan.sep_dir),
                                  std::begin(plan.sep_dir_original));
                    }
                }

                // Only run simplify pass when more than one cycle fails sep-dir, and only
                // on those failed cycles.
                std::vector<size_t> sep_dir_failed_cycles;
                sep_dir_failed_cycles.reserve(cycles.size());
                for (size_t c = 0; c < cycles.size(); ++c) {
                    const InitialCycleDirPlan &plan = plans[c];
                    if (plan.sep_dir_attempted && !plan.has_sep_dir) {
                        sep_dir_failed_cycles.push_back(c);
                    }
                }
                if (sep_dir_failed_cycles.size() > 1) {
                    for (size_t c : sep_dir_failed_cycles) {
                        InitialCycleDirPlan &plan = plans[c];
                        plan.simplify_attempted = true;
                        const auto simplified = simplify_cycle_facets(
                            vit, cycles[c], cell_by_index, dt, static_cast<int>(c), debug_sink);
                        plan.simplified_facet_count = static_cast<int>(simplified.size());
                        if (simplified.size() < cycles[c].size()) {
                            plan.has_sep_dir = compute_cycle_separating_direction(
                                vit, simplified, cell_by_index, dt, static_cast<int>(c),
                                plan.sep_dir, "_final", debug_sink);
                            plan.sep_dir_found_simplified = plan.has_sep_dir;
                            std::copy(std::begin(plan.sep_dir), std::end(plan.sep_dir),
                                      std::begin(plan.sep_dir_simplified));
                        }
                    }
                }

                for (size_t c = 0; c < cycles.size(); ++c) {
                    InitialCycleDirPlan &plan = plans[c];
                    if (move_cap) {
                        const bool run_relax_cap = !move_cap_strict;
                        const bool run_strict_directional_cap = move_cap_strict && plan.has_sep_dir;
                        if (run_relax_cap || run_strict_directional_cap) {
                            const Vector3 move_dir(static_cast<double>(plan.sep_dir[0]),
                                                   static_cast<double>(plan.sep_dir[1]),
                                                   static_cast<double>(plan.sep_dir[2]));
                            const Vector3 *move_dir_ptr =
                                (run_strict_directional_cap ? &move_dir : nullptr);
                            const CycleMoveCapBound cap =
                                compute_cycle_maxdist_to_opposite_face_planes(
                                    dt, cell_by_index, vit, static_cast<int>(c), strict_context,
                                    move_dir_ptr, debug_sink);
                            plan.maxdist = cap.maxdist;
                            plan.acute_dihedral_constraints = cap.acute_dihedral_constraints;
                            plan.strict_preserve_hits = cap.strict_preserve_hits;
                            plan.strict_preserve_rejects = cap.strict_preserve_rejects;
                            plan.direction_keep = cap.direction_keep;
                            plan.direction_skip = cap.direction_skip;
                            plan.directional_cap_applied = run_strict_directional_cap;
                        }
                    }
                    plan.cap_radius = (move_cap && std::isfinite(plan.maxdist)
                                           ? std::min(sphere_radius, 0.5 * plan.maxdist)
                                           : sphere_radius);

                    if (trace_cap) {
                        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                            message
                                << "[DEL-MOVE-CAP] v=" << vit->info().metadata.id.legacy_value()
                                << " cycle=" << c << " r1=" << sphere_radius
                                << " maxdist=" << plan.maxdist << " cap_r=" << plan.cap_radius
                                << " acute_dihedral=" << plan.acute_dihedral_constraints
                                << " strict_keep=" << plan.strict_preserve_hits
                                << " strict_skip=" << plan.strict_preserve_rejects
                                << " direction_keep=" << plan.direction_keep
                                << " direction_skip=" << plan.direction_skip
                                << " foldover_candidates_ge4=" << plan.foldover_candidates_ge4
                                << " foldover_edge=" << (plan.has_foldover_edge ? "yes" : "no")
                                << " has_sep_dir=" << (plan.has_sep_dir ? "yes" : "no")
                                << " directional_cap="
                                << (plan.directional_cap_applied ? "yes" : "no")
                                << (plan.skip_sep_dir_for_foldover ? " (skipped_by_foldover)" : "")
                                << (move_cap ? (move_cap_strict ? " (strict)" : " (relax)")
                                             : " (disabled)");
                        });
                    }
                }

                if (cycles.size() == 2) {
                    const bool f0 = plans[0].has_foldover_edge;
                    const bool f1 = plans[1].has_foldover_edge;
                    const int fold_count = static_cast<int>(f0) + static_cast<int>(f1);

                    if (fold_count == 2) {
                        // Both cycles have foldover edges: move each cycle along its own foldover
                        // edge.
                        plans[0].projected = project_from_center_vec(plans[0].foldover.unit_dir,
                                                                     plans[0].cap_radius);
                        plans[1].projected = project_from_center_vec(plans[1].foldover.unit_dir,
                                                                     plans[1].cap_radius);
                        plans[0].placement = Placement::CROSSOVER_DIRECTION;
                        plans[1].placement = Placement::CROSSOVER_DIRECTION;
                    } else if (fold_count == 1) {
                        // Exactly one foldover cycle: keep it on DelV center, move the other by
                        // sep-dir.
                        const std::size_t fold_index = f0 ? 0U : 1U;
                        const std::size_t other_index = 1U - fold_index;
                        plans[fold_index].projected = cube_center;
                        plans[fold_index].placement = Placement::CROSSOVER_SITE;
                        if (plans[other_index].has_sep_dir) {
                            plans[other_index].projected =
                                Point(cube_center.x() +
                                          plans[other_index].cap_radius *
                                              static_cast<double>(plans[other_index].sep_dir[0]),
                                      cube_center.y() +
                                          plans[other_index].cap_radius *
                                              static_cast<double>(plans[other_index].sep_dir[1]),
                                      cube_center.z() +
                                          plans[other_index].cap_radius *
                                              static_cast<double>(plans[other_index].sep_dir[2]));
                            plans[other_index].placement = Placement::SEPARATION_DIRECTION;
                        }
                    } else {
                        // No foldover edges detected: standard sep-dir placement.
                        for (int c = 0; c < 2; ++c) {
                            if (!plans[static_cast<size_t>(c)].has_sep_dir) {
                                continue;
                            }
                            plans[static_cast<size_t>(c)].projected = Point(
                                cube_center.x() + plans[static_cast<size_t>(c)].cap_radius *
                                                      static_cast<double>(
                                                          plans[static_cast<size_t>(c)].sep_dir[0]),
                                cube_center.y() + plans[static_cast<size_t>(c)].cap_radius *
                                                      static_cast<double>(
                                                          plans[static_cast<size_t>(c)].sep_dir[1]),
                                cube_center.z() +
                                    plans[static_cast<size_t>(c)].cap_radius *
                                        static_cast<double>(
                                            plans[static_cast<size_t>(c)].sep_dir[2]));
                            plans[static_cast<size_t>(c)].placement =
                                Placement::SEPARATION_DIRECTION;
                        }
                    }

                    if (trace_cap) {
                        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                            message << "[DEL-MOVE-CAP] v=" << vit->info().metadata.id.legacy_value()
                                    << " two-cycle placement: fold_count=" << fold_count
                                    << " f0=" << (f0 ? "1" : "0") << " f1=" << (f1 ? "1" : "0");
                        });
                    }
                } else {
                    // Existing behavior for >=3 cycles.
                    for (size_t c = 0; c < cycles.size(); ++c) {
                        if (!plans[c].has_sep_dir) {
                            continue;
                        }
                        plans[c].projected =
                            Point(cube_center.x() + plans[c].cap_radius *
                                                        static_cast<double>(plans[c].sep_dir[0]),
                                  cube_center.y() + plans[c].cap_radius *
                                                        static_cast<double>(plans[c].sep_dir[1]),
                                  cube_center.z() + plans[c].cap_radius *
                                                        static_cast<double>(plans[c].sep_dir[2]));
                        plans[c].placement = Placement::SEPARATION_DIRECTION;
                    }
                }

                for (size_t c = 0; c < cycles.size(); ++c) {
                    if (!plans[c].has_sep_dir &&
                        squared_distance(plans[c].projected, cube_center) <= 1e-24 && trace_cap) {
                        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                            message << "[DEL-MOVE-CAP] v=" << vit->info().metadata.id.legacy_value()
                                    << " cycle=" << c
                                    << " no separating direction; fallback to DelV center";
                        });
                    }
                    PhasePosition pre_orientation_gate{};
                    if (observer != nullptr) {
                        set_phase_position(pre_orientation_gate, plans[c].projected);
                    }
                    plans[c].orientation_gate_moved_to_site =
                        apply_dihedral_orientation_gate_to_cycle_position(
                            dt, cell_by_index, vit, static_cast<int>(c), plans[c].projected,
                            strict_context);
                    isovertices[c] = plans[c].projected;

                    if (observer != nullptr) {
                        const InitialCycleDirPlan &plan = plans[c];
                        PositioningPlan record{};
                        record.vertex = vit->info().metadata.id.legacy_value();
                        record.cycle = static_cast<int>(c);
                        record.cycle_count = static_cast<int>(cycles.size());
                        record.facet_count = static_cast<int>(cycles[c].size());
                        record.crossover_candidates_ge4 = plan.foldover_candidates_ge4;
                        record.crossover_found = plan.has_foldover_edge;
                        record.crossover_multiplicity = plan.foldover.count;
                        record.crossover_vertex_low = plan.foldover.v_low;
                        record.crossover_vertex_high = plan.foldover.v_high;
                        record.crossover_incident_on_owner = plan.foldover.incident_on_v0;
                        record.crossover_other_vertex = plan.foldover.other_vidx;
                        record.crossover_direction = {plan.foldover.unit_dir.x(),
                                                      plan.foldover.unit_dir.y(),
                                                      plan.foldover.unit_dir.z()};
                        record.sep_dir_skipped_for_crossover = plan.skip_sep_dir_for_foldover;
                        record.sep_dir_attempted = plan.sep_dir_attempted;
                        record.sep_dir_found_original = plan.sep_dir_found_original;
                        record.sep_dir_original = {plan.sep_dir_original[0],
                                                   plan.sep_dir_original[1],
                                                   plan.sep_dir_original[2]};
                        record.simplify_attempted = plan.simplify_attempted;
                        record.simplified_facet_count = plan.simplified_facet_count;
                        record.sep_dir_found_simplified = plan.sep_dir_found_simplified;
                        record.sep_dir_simplified = {plan.sep_dir_simplified[0],
                                                     plan.sep_dir_simplified[1],
                                                     plan.sep_dir_simplified[2]};
                        record.sep_dir_found_final = plan.has_sep_dir;
                        record.sep_dir_final = {plan.sep_dir[0], plan.sep_dir[1], plan.sep_dir[2]};
                        record.move_cap_enabled = move_cap;
                        record.move_cap_strict = move_cap_strict;
                        record.move_cap_bound_finite = std::isfinite(plan.maxdist);
                        record.move_cap_clamped_radius = plan.cap_radius < sphere_radius;
                        record.directional_cap_applied = plan.directional_cap_applied;
                        record.sphere_radius = sphere_radius;
                        record.move_cap_maxdist = plan.maxdist;
                        record.cap_radius = plan.cap_radius;
                        record.acute_dihedral_constraints = plan.acute_dihedral_constraints;
                        record.strict_preserve_hits = plan.strict_preserve_hits;
                        record.strict_preserve_rejects = plan.strict_preserve_rejects;
                        record.direction_keep = plan.direction_keep;
                        record.direction_skip = plan.direction_skip;
                        record.placement = plan.placement;
                        record.orientation_gate_moved_to_site = plan.orientation_gate_moved_to_site;

                        set_phase_position(record.site, cube_center);
                        if (plan.sep_dir_found_original) {
                            set_phase_position(
                                record.after_original_sep_dir,
                                Point(
                                    cube_center.x() + sphere_radius * static_cast<double>(
                                                                          plan.sep_dir_original[0]),
                                    cube_center.y() + sphere_radius * static_cast<double>(
                                                                          plan.sep_dir_original[1]),
                                    cube_center.z() +
                                        sphere_radius *
                                            static_cast<double>(plan.sep_dir_original[2])));
                        }
                        if (plan.sep_dir_found_simplified) {
                            set_phase_position(
                                record.after_simplified_sep_dir,
                                Point(cube_center.x() +
                                          sphere_radius *
                                              static_cast<double>(plan.sep_dir_simplified[0]),
                                      cube_center.y() +
                                          sphere_radius *
                                              static_cast<double>(plan.sep_dir_simplified[1]),
                                      cube_center.z() +
                                          sphere_radius *
                                              static_cast<double>(plan.sep_dir_simplified[2])));
                        }

                        Point uncapped = cube_center;
                        if (plan.placement == Placement::CROSSOVER_DIRECTION) {
                            uncapped =
                                project_from_center_vec(plan.foldover.unit_dir, sphere_radius);
                        } else if (plan.placement == Placement::SEPARATION_DIRECTION) {
                            uncapped =
                                Point(cube_center.x() +
                                          sphere_radius * static_cast<double>(plan.sep_dir[0]),
                                      cube_center.y() +
                                          sphere_radius * static_cast<double>(plan.sep_dir[1]),
                                      cube_center.z() +
                                          sphere_radius * static_cast<double>(plan.sep_dir[2]));
                        }
                        set_phase_position(record.after_crossover_policy_uncapped, uncapped);
                        record.after_move_cap_pre_gate = pre_orientation_gate;
                        set_phase_position(record.after_orientation_gate_final, plan.projected);
                        observer->record_positioning_plan(record);
                    }
                }
            }
            multi_cycle_vertices.push_back(vit);
            stats.multi_cycle_count++;
        }
    }

    return multi_cycle_vertices;
}

// ============================================================================
// Sub-routine: Report isovertex computation statistics
// ============================================================================

static void report_isovertex_statistics(const IsovertexComputationStats &stats,
                                        vdc::DiagnosticSink *debug_sink) {
    vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
        message << "[DEL-ISOV] Computed isovertices for " << stats.single_cycle_count
                << " single-cycle and " << stats.multi_cycle_count << " multi-cycle vertices";
    });

    if (stats.self_intersection_detected > 0) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI] Self-intersection stats: "
                    << "detected=" << stats.self_intersection_detected
                    << ", resolved=" << stats.self_intersection_resolved
                    << ", unresolved=" << stats.self_intersection_unresolved;
        });

        const int64_t resolved_total = stats.strat_geometric_separation;
        if (resolved_total > 0) {
            auto pct = [&](int64_t count) -> int {
                return static_cast<int>((count * 100 + resolved_total / 2) / resolved_total);
            };

            vdc::debug::emit_debug(debug_sink, [](std::ostream &message) {
                message << "[DEL-SELFI] Resolution strategy breakdown:";
            });
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI]   geometric_separation: "
                        << stats.strat_geometric_separation << " ("
                        << pct(stats.strat_geometric_separation) << "%)";
            });
        }
    }
}

// ============================================================================
// Main orchestrator: compute_cycle_positions
// ============================================================================

/**
 * @brief Compute isovertex positions for all cycles around active Delaunay vertices.
 *
 * This is the main entry point for cycle-isovertex positioning.
 * The computation proceeds in two stages:
 *
 *   Stage 1 (initialize_cycle_isovertices):
 *     Compute initial positions for all active vertices.
 *     - Single-cycle vertices: use the isosurface sample point
 *     - Multi-cycle vertices: compute min-sphere separation directions and project to sphere
 *
 *   Stage 2 (resolve_multicycle_self_intersections):
 *     Iteratively resolve local self-intersections on multi-cycle vertices, and (when enabled)
 *     also resolve a targeted set of within-cycle foldovers on boundary single-cycle vertices.
 *     - Between-cycle conflicts: deterministic hyperplane separation tests.
 *     - Within-cycle fan foldovers (`-foldover`): deterministic direction-based fan correction.
 *
 * @param dt The Delaunay triangulation with cycles computed.
 * @param grid The scalar field grid.
 * @param isovalue The isovalue threshold.
 */
} // namespace vdc

vdc::Result<vdc::cycles::CycleResolutionResult> vdc::cycles::compute_cycle_positions(
    Delaunay &dt, const vdc::ScalarGrid &grid, const CycleTopology &topology, float isovalue,
    const CycleIsovertexOptions &options, CycleResolutionObserver *observer) {
    try {
        vdc::debug::emit_debug(options.debug_sink, [](std::ostream &message) {
            message << "[DEL-ISOV] Computing isovertex positions for cycles...";
        });

        // Build a direct lookup table for efficient cell access by index.
        const std::vector<Cell_handle> cell_by_index = vdc::delaunay::build_cell_index(dt);

        const vdc::Result<void> input_validation =
            validate_positioning_inputs(dt, cell_by_index, topology);
        if (!input_validation) {
            return input_validation.error();
        }

        IsosurfaceEdgeSet strict_isosurface_edges;
        StrictTetPreservationContext strict_context;
        strict_context.strict_mode = options.move_cap_strict;
        if (strict_context.strict_mode) {
            strict_isosurface_edges = build_isosurface_edge_membership_set(dt);
            strict_context.isosurface_edges = &strict_isosurface_edges;
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-MOVE-CAP] strict-preserve-edge-set size="
                        << strict_isosurface_edges.size();
            });
        }

        // Initialize statistics tracking.
        IsovertexComputationStats stats;

        // A single global "projection radius" is used throughout:
        // - Stage 1 uses it to project multi-cycle separation directions onto an inscribed sphere.
        // - Stage 2 uses it (when -foldover is enabled) as a deterministic step size
        //   for within-cycle fan foldover correction.
        //
        // This depends only on grid spacing + sep_split + supersample.
        // In -max_sep mode the natural scale is the site separation distance instead
        // (physical units; divided by the largest physical step to stay conservative
        // in internal coordinates under anisotropy).
        const double sphere_radius =
            (options.site_sep_dist > 0.0)
                ? 0.5 * options.site_sep_dist /
                      std::max({1.0F, legacy_grid_physical_spacing(grid, 0),
                                legacy_grid_physical_spacing(grid, 1),
                                legacy_grid_physical_spacing(grid, 2)})
                : 0.5 * (1.0 / (static_cast<double>(std::max(1, options.sep_split + 1)) *
                                static_cast<double>(std::max(1, options.supersample_r))));

        // ========================================================================
        // Stage 1: Compute initial isovertex positions for all active vertices.
        // ========================================================================
        std::vector<Vertex_handle> multi_cycle_vertices = initialize_cycle_isovertices(
            dt, grid, isovalue, cell_by_index, stats, options.position_multi_isov_on_delv,
            options.move_cap, options.move_cap_strict, options.sep_split, options.supersample_r,
            options.site_sep_dist, strict_context, observer, options.debug_sink);

        if (observer != nullptr) {
            observer->write_stage(dt, Stage::POSITIONING, stats);
        }

        vdc::Result<CyclePositions> positioned =
            collect_and_validate_cycle_positions(dt, topology, "positioning");
        if (!positioned) {
            return positioned.error();
        }

        if (options.position_multi_isov_on_delv) {
            vdc::debug::emit_debug(options.debug_sink, [](std::ostream &message) {
                message << "[DEL-ISOV] Skipping multi-cycle repositioning "
                           "(-position_multi_isov_on_delv).";
            });
            report_isovertex_statistics(stats, options.debug_sink);
            if (observer != nullptr) {
                observer->write_stage(dt, Stage::FINAL, stats);
            }
            return make_resolution_result(dt, cell_by_index, multi_cycle_vertices,
                                          std::move(positioned).value(), stats, 0, false);
        }

        // ========================================================================
        // Stage 2: Resolve self-intersections
        // ========================================================================
        const std::size_t stabilization_passes =
            resolve_multicycle_self_intersections(dt, cell_by_index, multi_cycle_vertices, stats,
                                                  options, sphere_radius, strict_context, observer);

        vdc::Result<CyclePositions> resolved =
            collect_and_validate_cycle_positions(dt, topology, "resolution");
        if (!resolved) {
            return resolved.error();
        }

        // ========================================================================
        // Report final statistics.
        // ========================================================================
        report_isovertex_statistics(stats, options.debug_sink);
        if (observer != nullptr) {
            observer->write_stage(dt, Stage::FINAL, stats);
        }
        return make_resolution_result(dt, cell_by_index, multi_cycle_vertices,
                                      std::move(resolved).value(), stats, stabilization_passes,
                                      stabilization_passes > 0U);
    } catch (const CGAL::Failure_exception &exception) {
        return cycle_resolution_error("CGAL failed while computing cycle positions",
                                      {std::string("exception=") + exception.what()});
    } catch (const std::exception &exception) {
        return cycle_resolution_error("Cycle position computation failed",
                                      {std::string("exception=") + exception.what()});
    } catch (...) {
        return cycle_resolution_error(
            "Cycle position computation failed with an unknown exception");
    }
}
