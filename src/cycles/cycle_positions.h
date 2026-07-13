#ifndef VDC_CYCLES_CYCLE_POSITIONS_H
#define VDC_CYCLES_CYCLE_POSITIONS_H

#include "cycles/cycle_types.h"
#include "vdc/mesh.h"

#include <unordered_map>

namespace vdc::cycles {

struct CyclePositions {
    using Map = std::unordered_map<CycleAssignment, Point3d, CycleAssignmentHash>;

    Map by_cycle;

    [[nodiscard]] Point3d* find(CycleAssignment assignment) noexcept
    {
        const auto position = by_cycle.find(assignment);
        return position == by_cycle.end() ? nullptr : &position->second;
    }

    [[nodiscard]] const Point3d* find(CycleAssignment assignment) const noexcept
    {
        const auto position = by_cycle.find(assignment);
        return position == by_cycle.end() ? nullptr : &position->second;
    }
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_POSITIONS_H
