//! @file cycle_validation.cpp
//! @brief Shared self-intersection predicates for cycle positioning.

#include "cycles/cycle_validation.h"

#include "geometry/triangle_intersection.h"
#include "vdc_debug.h"

#include <CGAL/Triangle_3.h>

namespace vdc::cycles {
namespace {

using Triangle_3 = K::Triangle_3;
using TriIntersectionTrace = vdc::geometry::TriangleIntersectionTrace;
using vdc::geometry::triangles_have_nontrivial_intersection;

[[nodiscard]] Cell_handle lookup_cell(const std::vector<Cell_handle> &cells, const int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= cells.size()) {
        return Cell_handle();
    }
    return cells[static_cast<std::size_t>(index)];
}

[[nodiscard]] int find_cycle_containing_facet(const CycleTopology &topology, Vertex_handle vertex,
                                              const int cell_index, const int facet_index) {
    if (cell_index < 0 || facet_index < 0 || facet_index >= 4) {
        return -1;
    }
    const auto *owner_cycles = topology.cycles(vertex->info().metadata.id);
    if (owner_cycles != nullptr && owner_cycles->size() == 1U &&
        owner_cycles->front().owner == vertex->info().metadata.id &&
        owner_cycles->front().id == CycleId{0U}) {
        // collect_cycle_triangles() only asks about marked facets that contain this vertex.
        return 0;
    }
    const Cycle *cycle = topology.containing_cycle(
        vertex->info().metadata.id, FacetKey{CellId{static_cast<std::size_t>(cell_index)},
                                             static_cast<std::uint8_t>(facet_index)});
    return cycle == nullptr ? -1 : cycle->id.legacy_value();
}

//! Append one cycle's triangles to @p triangles, preserving facet order.
//!
//! Shared by the owning-vector entry point and by the scratch arena so that both
//! produce the same triangles in the same order.
void append_cycle_triangles(std::vector<Triangle_3> &triangles, const Delaunay &dt,
                            const CycleTopology &topology, Vertex_handle vertex,
                            const int cycle_index, const Point &cycle_isovertex,
                            const std::vector<Cell_handle> &cell_by_index) {
    (void)dt;
    const auto *cycles = topology.cycles(vertex->info().metadata.id);

    if (cycles == nullptr || cycle_index < 0 || cycle_index >= static_cast<int>(cycles->size())) {
        return;
    }

    const auto &cycle_facets = (*cycles)[static_cast<std::size_t>(cycle_index)].facets;
    triangles.reserve(triangles.size() + cycle_facets.size());

    for (const FacetKey facet : cycle_facets) {
        const int cell_index = facet.cell.legacy_value();
        const int facet_index = static_cast<int>(facet.facet_index);
        Cell_handle cell = lookup_cell(cell_by_index, cell_index);
        if (cell == Cell_handle()) {
            continue;
        }

        Vertex_handle other_vertices[2] = {Vertex_handle(), Vertex_handle()};
        int other_count = 0;
        for (int offset = 0; offset < 3; ++offset) {
            const int cell_vertex_index = (facet_index + 1 + offset) % 4;
            Vertex_handle candidate = cell->vertex(cell_vertex_index);
            if (candidate == vertex) {
                continue;
            }
            if (other_count < 2) {
                other_vertices[other_count] = candidate;
            }
            ++other_count;
        }

        if (other_count != 2) {
            continue;
        }

        const Point p1 = cycle_isovertex;
        Point p2;
        Point p3;
        bool found_p2 = false;
        bool found_p3 = false;

        Vertex_handle vertex1 = other_vertices[0];
        Vertex_handle vertex2 = other_vertices[1];

        const int cycle1 = find_cycle_containing_facet(topology, vertex1, cell_index, facet_index);
        if (cycle1 >= 0 && cycle1 < static_cast<int>(vertex1->info().cycle_isovertices.size())) {
            p2 = vertex1->info().cycle_isovertices[static_cast<std::size_t>(cycle1)];
            found_p2 = true;
        }

        const int cycle2 = find_cycle_containing_facet(topology, vertex2, cell_index, facet_index);
        if (cycle2 >= 0 && cycle2 < static_cast<int>(vertex2->info().cycle_isovertices.size())) {
            p3 = vertex2->info().cycle_isovertices[static_cast<std::size_t>(cycle2)];
            found_p3 = true;
        }

        if (found_p2 && found_p3) {
            triangles.emplace_back(p1, p2, p3);
        }
    }
}

//! Refill @p scratch with every cycle's triangles for one owner.
//!
//! Buffers keep their capacity between owners; @c cycle_begin delimits the cycles.
void collect_owner_triangles(SelfIntersectionScratch &scratch, const Delaunay &dt,
                             const CycleTopology &topology, Vertex_handle vertex,
                             const std::vector<Point> &cycle_isovertices,
                             const std::size_t num_cycles,
                             const std::vector<Cell_handle> &cell_by_index) {
    scratch.triangles.clear();
    scratch.cycle_begin.clear();
    scratch.cycle_begin.reserve(num_cycles + 1U);
    scratch.cycle_begin.push_back(0U);
    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        append_cycle_triangles(scratch.triangles, dt, topology, vertex, static_cast<int>(cycle),
                               cycle_isovertices[cycle], cell_by_index);
        scratch.cycle_begin.push_back(scratch.triangles.size());
    }
}

} // namespace

std::vector<Triangle_3> collect_cycle_triangles(const Delaunay &dt, const CycleTopology &topology,
                                                Vertex_handle vertex, const int cycle_index,
                                                const Point &cycle_isovertex,
                                                const std::vector<Cell_handle> &cell_by_index) {
    std::vector<Triangle_3> triangles;
    append_cycle_triangles(triangles, dt, topology, vertex, cycle_index, cycle_isovertex,
                           cell_by_index);
    return triangles;
}

int count_self_intersection_pairs(Vertex_handle vertex, const std::vector<Point> &cycle_isovertices,
                                  const Delaunay &dt, const CycleTopology &topology,
                                  const std::vector<Cell_handle> &cell_by_index,
                                  const int max_count) {
    if (max_count <= 0) {
        return 0;
    }

    const auto *cycles = topology.cycles(vertex->info().metadata.id);
    const std::size_t num_cycles = cycles == nullptr ? 0U : cycles->size();
    if (num_cycles < 1) {
        return 0;
    }

    int count = 0;

    constexpr double coincidence_tolerance_squared = 1e-16;
    for (std::size_t first = 0; first < num_cycles && first < cycle_isovertices.size(); ++first) {
        for (std::size_t second = first + 1;
             second < num_cycles && second < cycle_isovertices.size(); ++second) {
            const double dx = cycle_isovertices[first].x() - cycle_isovertices[second].x();
            const double dy = cycle_isovertices[first].y() - cycle_isovertices[second].y();
            const double dz = cycle_isovertices[first].z() - cycle_isovertices[second].z();
            if (dx * dx + dy * dy + dz * dz < coincidence_tolerance_squared) {
                ++count;
                if (count >= max_count) {
                    return count;
                }
            }
        }
    }

    std::vector<std::vector<Triangle_3>> cycle_triangles(num_cycles);
    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        if (cycle >= cycle_isovertices.size()) {
            break;
        }
        cycle_triangles[cycle] = collect_cycle_triangles(
            dt, topology, vertex, static_cast<int>(cycle), cycle_isovertices[cycle], cell_by_index);
    }

    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        const auto &triangles = cycle_triangles[cycle];
        for (std::size_t first = 0; first < triangles.size(); ++first) {
            for (std::size_t second = first + 1; second < triangles.size(); ++second) {
                if (triangles_have_nontrivial_intersection(triangles[first], triangles[second])) {
                    ++count;
                    if (count >= max_count) {
                        return count;
                    }
                }
            }
        }
    }

    for (std::size_t first_cycle = 0; first_cycle < num_cycles; ++first_cycle) {
        for (std::size_t second_cycle = first_cycle + 1; second_cycle < num_cycles;
             ++second_cycle) {
            for (const auto &first_triangle : cycle_triangles[first_cycle]) {
                for (const auto &second_triangle : cycle_triangles[second_cycle]) {
                    if (triangles_have_nontrivial_intersection(first_triangle, second_triangle)) {
                        ++count;
                        if (count >= max_count) {
                            return count;
                        }
                    }
                }
            }
        }
    }

    return count;
}

bool check_self_intersection(Vertex_handle vertex, const std::vector<Point> &cycle_isovertices,
                             const Delaunay &dt, const CycleTopology &topology,
                             const std::vector<Cell_handle> &cell_by_index,
                             const bool enable_debug_trace, vdc::DiagnosticSink *debug_sink,
                             CycleResolutionObserver *observer, SelfIntersectionScratch *scratch) {
    const int vertex_index = vertex->info().metadata.id.legacy_value();
    const bool trace_details = enable_debug_trace && observer != nullptr &&
                               observer->traces_vertex(vertex_index) &&
                               observer->traces_intersection_details();
    const bool log_within =
        enable_debug_trace && observer != nullptr && observer->logs_within_cycle_vertices();

    const auto *cycles = topology.cycles(vertex->info().metadata.id);
    const std::size_t num_cycles = cycles == nullptr ? 0U : cycles->size();

    if (num_cycles < 1) {
        return false;
    }

    constexpr double coincidence_tolerance_squared = 1e-16;
    if (num_cycles > 1) {
        for (std::size_t first = 0; first < num_cycles && first < cycle_isovertices.size();
             ++first) {
            for (std::size_t second = first + 1;
                 second < num_cycles && second < cycle_isovertices.size(); ++second) {
                const double dx = cycle_isovertices[first].x() - cycle_isovertices[second].x();
                const double dy = cycle_isovertices[first].y() - cycle_isovertices[second].y();
                const double dz = cycle_isovertices[first].z() - cycle_isovertices[second].z();
                if (dx * dx + dy * dy + dz * dz < coincidence_tolerance_squared) {
                    if (trace_details) {
                        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                            message << "[DEL-SELFI-INT] Vertex " << vertex_index
                                    << " coincident cycle isovertices: (" << first << "," << second
                                    << ") at " << cycle_isovertices[first];
                        });
                    }
                    return true;
                }
            }
        }
    }

    if (num_cycles == 1 && (*cycles)[0].facets.size() < 4) {
        return false;
    }

    SelfIntersectionScratch owned_scratch;
    SelfIntersectionScratch &arena = scratch != nullptr ? *scratch : owned_scratch;
    collect_owner_triangles(arena, dt, topology, vertex, cycle_isovertices, num_cycles,
                            cell_by_index);
    const std::vector<Triangle_3> &triangles = arena.triangles;

    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        const std::size_t cycle_end = arena.cycle_begin[cycle + 1U];
        for (std::size_t first = arena.cycle_begin[cycle]; first < cycle_end; ++first) {
            for (std::size_t second = first + 1; second < cycle_end; ++second) {
                TriIntersectionTrace trace;
                TriIntersectionTrace *trace_out = (trace_details || log_within) ? &trace : nullptr;
                if (triangles_have_nontrivial_intersection(triangles[first], triangles[second],
                                                           trace_out)) {
                    return true;
                }
            }
        }
    }

    if (num_cycles < 2U) {
        return false;
    }

    // Only pairs drawn from different cycles can reach the disjoint-triangle branch
    // of the predicate: within one cycle every triangle carries the owner's cycle
    // isovertex as its apex, so such a pair always shares a vertex and its bounding
    // boxes always overlap. Prefiltering is therefore worth its cost here and not
    // above. Disjoint bounding boxes imply no shared vertex and no intersection, so
    // skipping those pairs cannot change the result.
    arena.bounding_boxes.clear();
    arena.bounding_boxes.reserve(triangles.size());
    for (const Triangle_3 &triangle : triangles) {
        arena.bounding_boxes.push_back(triangle.bbox());
    }

    for (std::size_t first_cycle = 0; first_cycle < num_cycles; ++first_cycle) {
        const std::size_t first_end = arena.cycle_begin[first_cycle + 1U];
        for (std::size_t second_cycle = first_cycle + 1; second_cycle < num_cycles;
             ++second_cycle) {
            const std::size_t second_end = arena.cycle_begin[second_cycle + 1U];
            for (std::size_t first = arena.cycle_begin[first_cycle]; first < first_end; ++first) {
                for (std::size_t second = arena.cycle_begin[second_cycle]; second < second_end;
                     ++second) {
                    if (!CGAL::do_overlap(arena.bounding_boxes[first],
                                          arena.bounding_boxes[second])) {
                        continue;
                    }
                    if (triangles_have_nontrivial_intersection(triangles[first],
                                                               triangles[second])) {
                        return true;
                    }
                }
            }
        }
    }

    return false;
}

std::optional<SelfIntersectionWitness>
find_self_intersection_witness(Vertex_handle vertex, const std::vector<Point> &cycle_isovertices,
                               const Delaunay &dt, const CycleTopology &topology,
                               const std::vector<Cell_handle> &cell_by_index) {
    const auto *cycles = topology.cycles(vertex->info().metadata.id);
    const std::size_t num_cycles = cycles == nullptr ? 0U : cycles->size();
    if (num_cycles < 1) {
        return std::nullopt;
    }

    std::vector<std::vector<Triangle_3>> cycle_triangles(num_cycles);
    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        cycle_triangles[cycle] = collect_cycle_triangles(
            dt, topology, vertex, static_cast<int>(cycle), cycle_isovertices[cycle], cell_by_index);
    }

    for (std::size_t cycle = 0; cycle < num_cycles; ++cycle) {
        const auto &triangles = cycle_triangles[cycle];
        for (std::size_t first = 0; first < triangles.size(); ++first) {
            for (std::size_t second = first + 1; second < triangles.size(); ++second) {
                if (triangles_have_nontrivial_intersection(triangles[first], triangles[second])) {
                    return SelfIntersectionWitness{static_cast<int>(cycle), static_cast<int>(cycle),
                                                   first, second};
                }
            }
        }
    }

    for (std::size_t first_cycle = 0; first_cycle < num_cycles; ++first_cycle) {
        for (std::size_t second_cycle = first_cycle + 1; second_cycle < num_cycles;
             ++second_cycle) {
            for (std::size_t first_triangle = 0;
                 first_triangle < cycle_triangles[first_cycle].size(); ++first_triangle) {
                for (std::size_t second_triangle = 0;
                     second_triangle < cycle_triangles[second_cycle].size(); ++second_triangle) {
                    if (triangles_have_nontrivial_intersection(
                            cycle_triangles[first_cycle][first_triangle],
                            cycle_triangles[second_cycle][second_triangle])) {
                        return SelfIntersectionWitness{static_cast<int>(first_cycle),
                                                       static_cast<int>(second_cycle),
                                                       first_triangle, second_triangle};
                    }
                }
            }
        }
    }

    return std::nullopt;
}

} // namespace vdc::cycles
