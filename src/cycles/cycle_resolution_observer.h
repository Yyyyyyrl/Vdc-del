//! @file cycle_resolution_observer.h
//! @brief Neutral observation records for cycle positioning and resolution.

#ifndef VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H
#define VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_types.h"
#include "cycles/cycle_types.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

namespace vdc::cycles {

enum class Placement : std::uint8_t {
    SITE_FALLBACK,
    SEPARATION_DIRECTION,
    CROSSOVER_DIRECTION,
    CROSSOVER_SITE,
    FORCED_SITE
};

enum class Stage : std::uint8_t {
    POSITIONING,
    STAGE2_MULTICYCLE,
    STAGE2_FOLDOVER,
    FINAL
};

//! Allocation-free exact position at a logical positioning phase.
struct PhasePosition {
    bool applicable;
    double x;
    double y;
    double z;
};

struct PositioningPlan {
    int vertex = -1;
    int cycle = -1;
    int cycle_count = 0;
    int facet_count = 0;

    int crossover_candidates_ge4 = 0;
    bool crossover_found = false;
    int crossover_multiplicity = 0;
    int crossover_vertex_low = -1;
    int crossover_vertex_high = -1;
    bool crossover_incident_on_owner = false;
    int crossover_other_vertex = -1;
    std::array<double, 3> crossover_direction = {0.0, 0.0, 0.0};

    bool sep_dir_skipped_for_crossover = false;
    bool sep_dir_attempted = false;
    bool sep_dir_found_original = false;
    std::array<float, 3> sep_dir_original = {0.0F, 0.0F, 0.0F};
    bool simplify_attempted = false;
    int simplified_facet_count = 0;
    bool sep_dir_found_simplified = false;
    std::array<float, 3> sep_dir_simplified = {0.0F, 0.0F, 0.0F};
    bool sep_dir_found_final = false;
    std::array<float, 3> sep_dir_final = {0.0F, 0.0F, 0.0F};

    bool move_cap_enabled = false;
    bool move_cap_strict = false;
    bool move_cap_bound_finite = false;
    bool move_cap_clamped_radius = false;
    bool directional_cap_applied = false;
    double sphere_radius = 0.0;
    double move_cap_maxdist = 0.0;
    double cap_radius = 0.0;
    int acute_dihedral_constraints = 0;
    int strict_preserve_hits = 0;
    int strict_preserve_rejects = 0;
    int direction_keep = 0;
    int direction_skip = 0;

    Placement placement = Placement::SITE_FALLBACK;
    bool orientation_gate_moved_to_site = false;

    PhasePosition site = {};
    PhasePosition after_original_sep_dir = {};
    PhasePosition after_simplified_sep_dir = {};
    PhasePosition after_crossover_policy_uncapped = {};
    PhasePosition after_move_cap_pre_gate = {};
    PhasePosition after_orientation_gate_final = {};
};

struct PassSummary {
    bool present = false;
    int pass = 0;
    bool any_changed = false;
    int multicycle_detected = 0;
    int multicycle_resolved = 0;
    int multicycle_unresolved = 0;
    int boundary_foldover_detected = 0;
    int boundary_foldover_resolved = 0;
    int boundary_foldover_unresolved = 0;
};

//! One behavior-neutral row from the production move-cap constraint scan.
struct MoveCapTraceCandidate {
    int source_cell_index = -1;
    int source_facet_index = -1;
    int incident_slot = -1;
    int delta_cell_index = -1;
    int t_facet_idx = -1;
    int tprime_facet_idx = -1;
    int v_local = -1;
    bool acute_dihedral = false;
    double dot_nt_ntp = std::numeric_limits<double>::quiet_NaN();
    bool strict_mode = false;
    int flag_preserve_orientation = -1;
    double dot_dir_ntp_away = std::numeric_limits<double>::quiet_NaN();
    int direction_pass = -1;
    bool accepted_for_bound = false;
    std::string reason = "uninitialized";
    double dist = std::numeric_limits<double>::quiet_NaN();
    bool has_tet_geometry = false;
    std::array<int, 4> tet_vertex_indices = {-1, -1, -1, -1};
    std::array<Point, 4> tet_points = {Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0),
                                       Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0)};
};

struct MoveCapTrace {
    int vertex_index = -1;
    int cycle_index = -1;
    bool strict_enabled = false;
    bool directional_gate_enabled = false;
    bool has_move_direction = false;
    Vector3 move_direction = Vector3(0.0, 0.0, 0.0);
    double direction_gate_epsilon = 0.0;
    double max_distance = std::numeric_limits<double>::infinity();
    int acute_dihedral_constraints = 0;
    int strict_preserve_hits = 0;
    int strict_preserve_rejects = 0;
    int direction_keep = 0;
    int direction_skip = 0;
    std::vector<MoveCapTraceCandidate> candidates;
};

struct SimplifyFacetTrace {
    int index = -1;
    int cell_index = -1;
    int facet_index = -1;
    int mirror_cell_index = -1;
    std::array<Point, 3> points = {Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0),
                                   Point(0.0, 0.0, 0.0)};
    Vector3 normal = Vector3(0.0, 0.0, 0.0);
    int selected_role = 0; // 0: none, 1: F, 2: F'.
};

struct SimplifySharedTetTrace {
    bool present = false;
    int cell_index = -1;
    std::array<bool, 4> finite_vertices = {false, false, false, false};
    std::array<Point, 4> points = {Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0),
                                   Point(0.0, 0.0, 0.0)};
};

struct SimplifyIterationTrace {
    int iteration = 0;
    std::vector<SimplifyFacetTrace> facets;
    SimplifySharedTetTrace shared_tet;
};

struct SimplifyReplacementTrace {
    FacetKey first;
    FacetKey second;
    int shared_tet_cell_index = -1;
    FacetKey replacement;
};

struct SimplifyCycleTrace {
    int vertex_index = -1;
    int cycle_index = -1;
    Point center = Point(0.0, 0.0, 0.0);
    std::size_t initial_facet_count = 0;
    std::vector<SimplifyIterationTrace> iterations;
    std::vector<SimplifyReplacementTrace> replacements;
    std::size_t final_facet_count = 0;
    int total_iterations = 0;
    bool simplified = false;
};

struct FacetNormalTraceEntry {
    int cell_index = -1;
    int facet_index = -1;
    int cell_sign = 0;
    int neighbor_cell_index = -1;
    int neighbor_facet_index = -1;
    int neighbor_sign = 0;
    int normal_points_to_cell_index = -1;
    int normal_points_to_sign = 0;
    int normal_points_away_cell_index = -1;
    int normal_points_away_sign = 0;
    bool normal_flip_applied = false;
    std::array<int, 3> facet_vertex_indices = {-1, -1, -1};
    std::array<Point, 3> facet_points = {Point(0.0, 0.0, 0.0), Point(0.0, 0.0, 0.0),
                                         Point(0.0, 0.0, 0.0)};
    int opposite_vertex_index = -1;
    Point opposite_point = Point(0.0, 0.0, 0.0);
    Vector3 normal = Vector3(0.0, 0.0, 0.0);
    double dot_to_opposite = 0.0;
    double dot_to_circumcenter = 0.0;
};

struct SepDirTrace {
    int vertex_index = -1;
    Point center = Point(0.0, 0.0, 0.0);
    int cycle_index = -1;
    int num_cycles = 0;
    std::size_t cycle_facets_size = 0;
    std::size_t normals_used = 0;
    int circumcenter_across_count = 0;
    int normals_point_to_pos_count = 0;
    int normals_point_to_neg_count = 0;
    bool flip_normals_for_cycle = false;
    std::vector<std::vector<char>> is_separated;
    std::vector<int> separation_fail_targets;
    Vector3 min_sphere_center = Vector3(0.0, 0.0, 0.0);
    double center_length = 0.0;
    int foldover_edge_candidates_ge4 = 0;
    bool crossover_found = false;
    int crossover_v_low = -1;
    int crossover_v_high = -1;
    int crossover_count = 0;
    bool crossover_incident_on_v0 = false;
    int crossover_other_vidx = -1;
    Vector3 crossover_direction = Vector3(0.0, 0.0, 0.0);
    std::vector<Point> normals_as_points;
    std::vector<FacetNormalTraceEntry> entries;
    std::string suffix;
};

static_assert(std::is_trivially_copyable_v<PhasePosition>);
static_assert(std::is_standard_layout_v<PhasePosition>);
static_assert(std::is_trivially_copyable_v<PositioningPlan>);
static_assert(std::is_standard_layout_v<PositioningPlan>);
static_assert(std::is_trivially_copyable_v<PassSummary>);
static_assert(std::is_standard_layout_v<PassSummary>);

//! Optional, behavior-neutral observation surface for the legacy cycle algorithm.
class CycleResolutionObserver {
public:
    virtual ~CycleResolutionObserver() = default;

    //! Trace queries may only gate observation work; algorithm decisions must not depend on them.
    [[nodiscard]] virtual bool traces_vertex(int) const noexcept { return false; }
    [[nodiscard]] virtual bool traces_intersection_details() const noexcept { return false; }
    [[nodiscard]] virtual bool logs_unresolved_vertices() const noexcept { return false; }
    [[nodiscard]] virtual bool logs_within_cycle_vertices() const noexcept { return false; }

    virtual void record_positioning_plan(const PositioningPlan &) noexcept {}

    virtual void record_move_cap_trace(const MoveCapTrace &) noexcept {}
    virtual void record_simplify_cycle_trace(const SimplifyCycleTrace &) noexcept {}
    virtual void record_sep_dir_trace(const SepDirTrace &) noexcept {}

    virtual void record_selfi_cycle_metadata(const Delaunay &, const CycleTopology &, Vertex_handle,
                                             const std::vector<Cell_handle> &) noexcept {}

    virtual void record_selfi_stage(const Delaunay &, const CycleTopology &, Vertex_handle,
                                    const std::vector<Point> &, const std::vector<Cell_handle> &,
                                    const char *) noexcept {}

    virtual void record_local_unresolved_trace(Vertex_handle, const std::vector<Point> &,
                                               const std::vector<Point> &, const Delaunay &,
                                               const CycleTopology &,
                                               const std::vector<Cell_handle> &) noexcept {}

    virtual void finalize_multi_isov_trace(const std::vector<Vertex_handle> &, const Delaunay &,
                                           const CycleTopology &,
                                           const std::vector<Cell_handle> &) noexcept {}

    virtual void write_stage(const Delaunay &, const CycleTopology &, Stage,
                             const IsovertexComputationStats &,
                             const PassSummary & = {}) const noexcept {}
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H
