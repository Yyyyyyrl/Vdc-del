#ifndef VDC_CYCLE_OPTIONS_H
#define VDC_CYCLE_OPTIONS_H

#include <cstddef>

namespace vdc {

struct CycleOptions {
    bool repair_enabled = true;
    bool pairing_decider_enabled = false;
    bool position_multiple_isovertices_on_site = false;
    bool foldover_resolution_enabled = false;
    bool separation_direction_enabled = false;
    bool move_cap_enabled = true;
    bool strict_move_cap = true;

    std::size_t maximum_repair_seed_passes = 50;
    std::size_t maximum_repair_rounds = 10;
    std::size_t maximum_vertex_recomputations = 10;
    std::size_t maximum_pairwise_resolution_passes = 6;
    std::size_t maximum_stabilization_passes = 3;
};

} // namespace vdc

#endif // VDC_CYCLE_OPTIONS_H
