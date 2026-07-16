//! @file vdc_isovertex_snapshot.h
//! @brief Opt-in characterization snapshots for cycle isovertex positioning.

#ifndef VDC_ISOVERTEX_SNAPSHOT_H
#define VDC_ISOVERTEX_SNAPSHOT_H

#include "cycles/cycle_resolution_observer.h"

#include <filesystem>
#include <vector>

namespace vdc::isovertex_snapshot {

struct Options {
    bool position_multi_isov_on_delv = false;
    bool foldover = false;
    bool use_sep_dir = false;
    bool move_cap = true;
    bool move_cap_strict = false;
    int sep_split = 0;
    int supersample_r = 1;
    double site_sep_dist = 0.0;
};

//! Best-effort recorder enabled only when VDC_ISOVERTEX_SNAPSHOT_DIR is non-empty.
class Recorder final : public vdc::cycles::CycleResolutionObserver {
public:
    explicit Recorder(const Options& options) noexcept;

    bool enabled() const noexcept { return enabled_; }

    void record_positioning_plan(
        const vdc::cycles::PositioningPlan& plan) noexcept override;

    void write_stage(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                     vdc::cycles::Stage stage,
                     const vdc::cycles::IsovertexComputationStats &statistics,
                     const vdc::cycles::PassSummary &pass = {}) const noexcept override;

  private:
    bool enabled_ = false;
    std::filesystem::path output_dir_;
    Options options_;
    std::vector<vdc::cycles::PositioningPlan> plans_;
};

} // namespace vdc::isovertex_snapshot

#endif // VDC_ISOVERTEX_SNAPSHOT_H
