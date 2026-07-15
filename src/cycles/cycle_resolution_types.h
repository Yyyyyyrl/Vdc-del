#ifndef VDC_CYCLES_CYCLE_RESOLUTION_TYPES_H
#define VDC_CYCLES_CYCLE_RESOLUTION_TYPES_H

#include "cycles/cycle_positions.h"
#include "vdc/diagnostics.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace vdc::cycles {

//! Outcome status of a self-intersection resolution attempt.
enum class ResolutionStatus {
    NOT_NEEDED = 0,
    RESOLVED = 1,
    UNRESOLVED = 2,
};

//! Strategy used by a self-intersection resolution attempt.
enum class ResolutionStrategy {
    NONE = 0,
    GEOMETRIC_SEPARATION = 1,
};

//! Legacy per-attempt result retained while the resolution pipeline is split.
struct ResolutionResult {
    ResolutionStatus status = ResolutionStatus::NOT_NEEDED;
    ResolutionStrategy strategy = ResolutionStrategy::NONE;
};

//! Statistics collected during isovertex computation.
struct IsovertexComputationStats {
    int single_cycle_count = 0;
    int multi_cycle_count = 0;
    int self_intersection_detected = 0;
    int self_intersection_resolved = 0;
    int self_intersection_unresolved = 0;
    bool had_unresolved = false;

    int64_t strat_geometric_separation = 0;
};

//! Options controlling multi-cycle isovertex positioning and resolution.
struct CycleIsovertexOptions {
    bool position_multi_isov_on_delv = false;
    bool multi_isov_trace = false;
    bool foldover = false;
    bool use_sep_dir = false;
    bool move_cap = true;
    bool move_cap_strict = true;
    std::string multi_isov_trace_dir;
    int sep_split = 0;
    int supersample_r = 1;
    double site_sep_dist = 0.0;
    std::size_t maximum_pairwise_passes = 6;
    std::size_t maximum_stabilization_passes = 3;
    DiagnosticSink* debug_sink = nullptr;
    DiagnosticSink* progress_sink = nullptr;
};

//! Structured aggregate returned by the cycle-resolution pipeline.
struct CycleResolutionResult {
    ResolutionStatus status = ResolutionStatus::NOT_NEEDED;
    ResolutionStrategy strategy = ResolutionStrategy::NONE;
    CyclePositions positions;
    IsovertexComputationStats statistics;
    std::vector<Diagnostic> diagnostics;
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_RESOLUTION_TYPES_H
