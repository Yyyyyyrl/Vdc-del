//! @file cycle_resolution_observer.h
//! @brief Neutral observation records for cycle positioning and resolution.

#ifndef VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H
#define VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_types.h"

#include <array>
#include <cstdint>
#include <type_traits>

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

    virtual void record_positioning_plan(const PositioningPlan& plan) noexcept = 0;

    virtual void write_stage(
        const Delaunay& dt,
        Stage stage,
        const IsovertexComputationStats& statistics,
        const PassSummary& pass = {}) const noexcept = 0;
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_RESOLUTION_OBSERVER_H
