#ifndef VDC_CYCLES_CYCLE_TOPOLOGY_H
#define VDC_CYCLES_CYCLE_TOPOLOGY_H

#include "cycles/cycle_types.h"
#include "vdc/result.h"

#include <vector>

namespace vdc::cycles {

struct VertexCycleInput {
    VertexId owner;
    // One key for every marked facet incident on owner. vertex_slot is the
    // owner's cyclic slot within that facet, not its raw cell-local index.
    std::vector<FacetVertexKey> facets;
    std::vector<OrderedFacetLink> ordered_links;
};

[[nodiscard]] Result<std::vector<Cycle>> build_cycles_for_vertex(
    const VertexCycleInput& input);

[[nodiscard]] Result<CycleTopology> build_cycle_topology(
    const std::vector<VertexCycleInput>& inputs);

[[nodiscard]] Result<void> validate_cycle_topology(const CycleTopology& topology);

[[nodiscard]] Result<void> require_closed_topology(const CycleTopology& topology);

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_TOPOLOGY_H
