//! @file cycle_resolution.h
//! @brief Geometric positioning constraints and self-intersection resolution for facet cycles.

#ifndef VDC_CYCLES_CYCLE_RESOLUTION_H
#define VDC_CYCLES_CYCLE_RESOLUTION_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_observer.h"
#include "cycles/cycle_resolution_types.h"
#include "cycles/cycle_types.h"
#include "vdc/diagnostics.h"
#include "vdc/scalar_grid.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vdc::cycles {

struct ResolutionEdgeKey {
    int v0 = -1;
    int v1 = -1;

    static ResolutionEdgeKey FromVertexIndices(int a, int b) {
        if (a < b) {
            return ResolutionEdgeKey{a, b};
        }
        return ResolutionEdgeKey{b, a};
    }

    bool operator==(const ResolutionEdgeKey& other) const {
        return v0 == other.v0 && v1 == other.v1;
    }
};

struct ResolutionEdgeKeyHash {
    std::size_t operator()(const ResolutionEdgeKey& key) const noexcept {
        return (static_cast<std::size_t>(static_cast<std::uint32_t>(key.v0)) << 32) ^
               static_cast<std::size_t>(static_cast<std::uint32_t>(key.v1));
    }
};

using IsosurfaceEdgeSet =
    std::unordered_set<ResolutionEdgeKey, ResolutionEdgeKeyHash>;

//! Context shared by strict move-cap and orientation-preservation gates.
struct StrictTetPreservationContext {
    bool strict_mode = false;
    const IsosurfaceEdgeSet* isosurface_edges = nullptr;
};

//! Aggregate bound and trace counters produced by the move-cap scan.
struct CycleMoveCapBound {
    double maxdist = std::numeric_limits<double>::infinity();
    int acute_dihedral_constraints = 0;
    int strict_preserve_hits = 0;
    int strict_preserve_rejects = 0;
    int direction_keep = 0;
    int direction_skip = 0;
};

//! Shared-edge crossover selected for a cycle, including its deterministic direction.
struct CycleFoldoverEdgeInfo {
    bool found = false;
    int count = 0;
    int v_low = -1;
    int v_high = -1;
    bool incident_on_v0 = false;
    int other_vidx = -1;
    Vector3 unit_dir = Vector3(0.0, 0.0, 0.0);
};

[[nodiscard]] double squared_distance(const Point& a, const Point& b);

[[nodiscard]] IsosurfaceEdgeSet build_isosurface_edge_membership_set(
    const Delaunay& dt);

[[nodiscard]] CycleMoveCapBound compute_cycle_maxdist_to_opposite_face_planes(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle vertex, int cycle_index,
    const StrictTetPreservationContext &strict_context, const Vector3 *move_direction,
    vdc::DiagnosticSink *debug_sink = nullptr, CycleResolutionObserver *observer = nullptr);

[[nodiscard]] bool apply_dihedral_orientation_gate_to_cycle_position(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle vertex, int cycle_index,
    Point &position, const StrictTetPreservationContext &strict_context);

[[nodiscard]] CycleFoldoverEdgeInfo
detect_cycle_crossover_edge_direction(Vertex_handle vertex,
                                      const std::vector<FacetKey> &cycle_facets,
                                      const std::vector<Cell_handle> &cell_by_index,
                                      const Delaunay &dt, int *candidate_edges_ge4_out);

[[nodiscard]] std::vector<FacetKey> simplify_cycle_facets(
    const CycleTopology &topology, Vertex_handle vertex, const std::vector<FacetKey> &cycle_facets,
    const std::vector<Cell_handle> &cell_by_index, const Delaunay &dt, int cycle_index,
    vdc::DiagnosticSink *debug_sink = nullptr, CycleResolutionObserver *observer = nullptr);

[[nodiscard]] bool compute_cycle_separating_direction(
    const CycleTopology &topology, Vertex_handle vertex, const std::vector<FacetKey> &cycle_facets,
    const std::vector<Cell_handle> &cell_by_index, const Delaunay &dt, int cycle_index,
    float separation_direction[3], const std::string &trace_suffix = "",
    vdc::DiagnosticSink *debug_sink = nullptr, CycleResolutionObserver *observer = nullptr);

//! Debug-facing relaxed-context entry point for replaying candidate resolution.
[[nodiscard]] ResolutionResult try_resolve_multicycle_by_cycle_separation_tests(
    const CycleTopology &topology, Vertex_handle vertex, std::vector<Point> &cycle_isovertices,
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
    std::vector<Point> *geometric_attempt_positions_out, bool use_sep_dir,
    vdc::DiagnosticSink *debug_sink = nullptr, CycleResolutionObserver *observer = nullptr);

//! Run the active Stage 2 stabilization passes in deterministic legacy order.
//! Returns the number of passes that were executed.
[[nodiscard]] std::size_t resolve_multicycle_self_intersections(
    Delaunay &dt, const CycleTopology &topology, const std::vector<Cell_handle> &cell_by_index,
    const std::vector<Vertex_handle> &multi_cycle_vertices, IsovertexComputationStats &stats,
    const CycleIsovertexOptions &options, double foldover_sphere_radius,
    const StrictTetPreservationContext &strict_context, CycleResolutionObserver *observer);

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_RESOLUTION_H
