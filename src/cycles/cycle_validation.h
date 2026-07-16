//! @file cycle_validation.h
//! @brief Shared self-intersection validation for cycle isovertex candidates.

#ifndef VDC_CYCLES_CYCLE_VALIDATION_H
#define VDC_CYCLES_CYCLE_VALIDATION_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_observer.h"
#include "cycles/cycle_types.h"
#include "vdc/diagnostics.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace vdc::cycles {

//! The triangles emitted by one authoritative facet cycle at a candidate position.
[[nodiscard]] std::vector<K::Triangle_3>
collect_cycle_triangles(const Delaunay &dt, const CycleTopology &topology, Vertex_handle vertex,
                        int cycle_index, const Point &cycle_isovertex,
                        const std::vector<Cell_handle> &cell_by_index);

//! Count the non-trivial triangle intersections incident on a vertex.
[[nodiscard]] int count_self_intersection_pairs(Vertex_handle vertex,
                                                const std::vector<Point> &cycle_isovertices,
                                                const Delaunay &dt, const CycleTopology &topology,
                                                const std::vector<Cell_handle> &cell_by_index,
                                                int max_count = std::numeric_limits<int>::max());

//! Return whether the candidate cycle positions produce a self-intersection.
[[nodiscard]] bool check_self_intersection(Vertex_handle vertex,
                                           const std::vector<Point> &cycle_isovertices,
                                           const Delaunay &dt, const CycleTopology &topology,
                                           const std::vector<Cell_handle> &cell_by_index,
                                           bool enable_debug_trace = true,
                                           vdc::DiagnosticSink *debug_sink = nullptr,
                                           CycleResolutionObserver *observer = nullptr);

struct SelfIntersectionWitness {
    int cycle0 = -1;
    int cycle1 = -1;
    std::size_t tri0 = 0;
    std::size_t tri1 = 0;
};

//! Return the first intersecting triangle pair in legacy traversal order.
[[nodiscard]] std::optional<SelfIntersectionWitness>
find_self_intersection_witness(Vertex_handle vertex, const std::vector<Point> &cycle_isovertices,
                               const Delaunay &dt, const CycleTopology &topology,
                               const std::vector<Cell_handle> &cell_by_index);

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_VALIDATION_H
