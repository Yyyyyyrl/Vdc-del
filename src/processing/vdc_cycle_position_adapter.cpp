//! @file vdc_cycle_position_adapter.cpp
//! @brief Legacy facade for cycle positioning and opt-in characterization output.

#include "processing/vdc_del_cycles.h"

#include "cycles/cycle_positioning.h"
#include "processing/vdc_isovertex_snapshot.h"
#include "vdc_debug.h"

namespace vdc {
namespace {

vdc::isovertex_snapshot::Options snapshot_options(const CycleIsovertexOptions &options) {
    vdc::isovertex_snapshot::Options snapshot;
    snapshot.position_multi_isov_on_delv = options.position_multi_isov_on_delv;
    snapshot.foldover = options.foldover;
    snapshot.use_sep_dir = options.use_sep_dir;
    snapshot.move_cap = options.move_cap;
    snapshot.move_cap_strict = options.move_cap_strict;
    snapshot.sep_split = options.sep_split;
    snapshot.supersample_r = options.supersample_r;
    snapshot.site_sep_dist = options.site_sep_dist;
    return snapshot;
}

} // namespace

vdc::Result<vdc::cycles::CycleResolutionResult>
compute_cycle_isovertices(Delaunay &dt, const vdc::ScalarGrid &grid,
                          const vdc::cycles::CycleTopology &topology, float isovalue,
                          const CycleIsovertexOptions &options) {
    vdc::isovertex_snapshot::Recorder recorder(snapshot_options(options));
    vdc::debug::CycleTraceRecorder trace_recorder(
        vdc::debug::cycle_trace_config_from_environment(options),
        recorder.enabled() ? &recorder : nullptr);
    vdc::cycles::CycleResolutionObserver *observer =
        trace_recorder.enabled() ? &trace_recorder : nullptr;

    return vdc::cycles::compute_cycle_positions(
        dt, grid, topology, isovalue, options, observer,
        vdc::cycles::CycleInputValidation::AlreadyValidated);
}

} // namespace vdc
