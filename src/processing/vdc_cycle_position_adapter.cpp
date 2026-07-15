//! @file vdc_cycle_position_adapter.cpp
//! @brief Legacy facade for cycle positioning and opt-in characterization output.

#include "processing/vdc_del_cycles.h"

#include "cycles/cycle_positioning.h"
#include "processing/vdc_isovertex_snapshot.h"

#include <exception>
#include <string>
#include <utility>
#include <vector>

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
    vdc::cycles::CycleResolutionObserver *observer = recorder.enabled() ? &recorder : nullptr;

    auto resolution =
        vdc::cycles::compute_cycle_positions(dt, grid, topology, isovalue, options, observer);
    if (!resolution) {
        return resolution.error();
    }

    try {
        const vdc::cycles::CyclePositions &positions = resolution.value().positions;
        for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end();
             ++vertex) {
            if (!vertex->info().active || vertex->info().is_dummy()) {
                continue;
            }
            const auto *cycles = topology.cycles(vertex->info().metadata.id);
            if (cycles == nullptr) {
                return vdc::Error{
                    vdc::ErrorCode::CycleResolutionFailed,
                    "Cannot project cycle positions for an owner missing from the topology",
                    {"owner=" + std::to_string(vertex->info().metadata.id.value)}};
            }

            auto &projected = vertex->info().cycle_isovertices;
            projected.resize(cycles->size());
            for (std::size_t index = 0; index < cycles->size(); ++index) {
                const vdc::cycles::Cycle &cycle = (*cycles)[index];
                const vdc::Point3d *position =
                    positions.find(vdc::cycles::CycleAssignment{cycle.owner, cycle.id});
                if (position == nullptr) {
                    return vdc::Error{vdc::ErrorCode::CycleResolutionFailed,
                                      "Cannot project a missing authoritative cycle position",
                                      {"owner=" + std::to_string(cycle.owner.value),
                                       "cycle=" + std::to_string(cycle.id.value)}};
                }
                projected[index] = Point(position->x, position->y, position->z);
            }
        }
    } catch (const std::exception &exception) {
        return vdc::Error{
            vdc::ErrorCode::CycleResolutionFailed,
            "Failed to project authoritative cycle positions into the legacy mesh view",
            {std::string("exception=") + exception.what()}};
    }

    return resolution;
}

} // namespace vdc
