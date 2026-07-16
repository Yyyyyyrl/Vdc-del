//! @file cycle_resolution.cpp
//! @brief Geometric constraints and self-intersection resolution for facet cycles.

#include "cycles/cycle_resolution.h"

#include "cycles/cycle_validation.h"
#include "geometry/triangle_intersection.h"
#include "vdc_debug.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <CGAL/Min_sphere_of_points_d_traits_3.h>
#include <CGAL/Min_sphere_of_spheres_d.h>

namespace vdc::cycles {
namespace {

Cell_handle lookup_cell(const std::vector<Cell_handle> &cells, int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= cells.size()) {
        return Cell_handle();
    }
    return cells[static_cast<std::size_t>(index)];
}

int find_vertex_index_in_cell(const Cell_handle &cell, const Vertex_handle &vertex) {
    for (int i = 0; i < 4; ++i) {
        if (cell->vertex(i) == vertex) {
            return i;
        }
    }
    return -1;
}

} // namespace

// ============================================================================
// Self-intersection resolution helpers
// ============================================================================

static double vec_dot(const Vector3 &a, const Vector3 &b) {
    return a.x() * b.x() + a.y() * b.y() + a.z() * b.z();
}

static Vector3 vec_cross(const Vector3 &a, const Vector3 &b) {
    return Vector3(a.y() * b.z() - a.z() * b.y(), a.z() * b.x() - a.x() * b.z(),
                   a.x() * b.y() - a.y() * b.x());
}

static double vec_norm(const Vector3 &v0) { return std::sqrt(v0.squared_length()); }

static Vector3 vec_normalize_or(const Vector3 &v0, const Vector3 &fallback) {
    const double len = vec_norm(v0);
    if (len < 1e-12) {
        return fallback;
    }
    return v0 / len;
}

double squared_distance(const Point &a, const Point &b) {
    const double dx = a.x() - b.x();
    const double dy = a.y() - b.y();
    const double dz = a.z() - b.z();
    return dx * dx + dy * dy + dz * dz;
}

// ============================================================================
//  Move-Cap: Bound multi-cycle isovertex movement by opposite facet planes
// ============================================================================

// - For a Delaunay vertex v and a specific incident cycle C, consider each cycle facet t=(v,*,*)
//   (t is an isosurface facet).
// - For each incident tetrahedron Δ that contains t (both adjacent cells),
//   let t' be the face of Δ opposite v (i.e., the face NOT containing v).
// - If the dihedral angle between t and t' is acute (< 90°), then the distance from v to
//   the plane of t' is an upper bound on how far the cycle's isovertex can move away from v
//   without crossing that plane.
// - We take maxdist = min over all such (acute) constraints, and cap the projection radius by
//   cap_r = min(r_inscribed, 0.5 * maxdist).
static int find_facet_index_in_neighbor_across(const Cell_handle &cell,
                                               const Cell_handle &neighbor) {
    if (cell == Cell_handle() || neighbor == Cell_handle()) {
        return -1;
    }
    for (int i = 0; i < 4; ++i) {
        if (neighbor->neighbor(i) == cell) {
            return i;
        }
    }
    return -1;
}

static bool compute_unit_normal_toward_cell(const Delaunay &dt, const Cell_handle &cell,
                                            int facet_idx, Vector3 *out_unit_normal) {
    if (out_unit_normal == nullptr) {
        return false;
    }
    if (cell == Cell_handle() || dt.is_infinite(cell)) {
        return false;
    }
    if (facet_idx < 0 || facet_idx >= 4) {
        return false;
    }

    // Facet facet_idx is opposite vertex facet_idx; use CGAL's cyclic ordering.
    const Point p0 = cell->vertex((facet_idx + 1) % 4)->point();
    const Point p1 = cell->vertex((facet_idx + 2) % 4)->point();
    const Point p2 = cell->vertex((facet_idx + 3) % 4)->point();

    Vector3 n = vec_cross(Vector3(p0, p1), Vector3(p0, p2));
    const double len = vec_norm(n);
    if (len < 1e-12) {
        return false;
    }
    n = n / len;

    // Orient toward the tetrahedron interior using the vertex opposite this facet.
    // (This matches the robust orientation used in compute_cycle_separating_direction().)
    const Vertex_handle opposite_vh = cell->vertex(facet_idx);
    if (opposite_vh == Vertex_handle() || dt.is_infinite(opposite_vh)) {
        return false;
    }
    const Vector3 to_opposite(p0, opposite_vh->point());
    if (vec_dot(n, to_opposite) < 0.0) {
        n = -n;
    }

    *out_unit_normal = n;
    return true;
}

static bool strict_tet_preservation_enabled(const StrictTetPreservationContext &context) {
    return context.strict_mode && context.isosurface_edges != nullptr;
}

static void fill_move_cap_trace_tet_geometry(const Delaunay &dt, const Cell_handle &cell,
                                             const int facet_index, Vertex_handle owner,
                                             MoveCapTraceCandidate *out) {
    if (out == nullptr) {
        return;
    }
    out->has_tet_geometry = false;
    if (cell == Cell_handle() || dt.is_infinite(cell) || facet_index < 0 || facet_index >= 4 ||
        owner == Vertex_handle() || dt.is_infinite(owner) || owner->info().is_dummy()) {
        return;
    }
    const int owner_local = find_vertex_index_in_cell(cell, owner);
    if (owner_local < 0 || owner_local >= 4 || owner_local == facet_index) {
        return;
    }

    Vertex_handle first = Vertex_handle();
    Vertex_handle second = Vertex_handle();
    int other_count = 0;
    for (int index = 0; index < 4; ++index) {
        if (index == facet_index || index == owner_local) {
            continue;
        }
        if (other_count == 0) {
            first = cell->vertex(index);
        } else if (other_count == 1) {
            second = cell->vertex(index);
        }
        ++other_count;
    }
    Vertex_handle opposite = cell->vertex(facet_index);
    auto valid = [&](Vertex_handle vertex) {
        return vertex != Vertex_handle() && !dt.is_infinite(vertex) && !vertex->info().is_dummy();
    };
    if (other_count != 2 || !valid(owner) || !valid(first) || !valid(second) || !valid(opposite)) {
        return;
    }

    out->has_tet_geometry = true;
    out->tet_vertex_indices = {
        owner->info().metadata.id.legacy_value(), first->info().metadata.id.legacy_value(),
        second->info().metadata.id.legacy_value(), opposite->info().metadata.id.legacy_value()};
    out->tet_points = {owner->point(), first->point(), second->point(), opposite->point()};
}

IsosurfaceEdgeSet build_isosurface_edge_membership_set(const Delaunay &dt) {
    IsosurfaceEdgeSet edges;
    edges.reserve(std::max<std::size_t>(64U, dt.number_of_finite_cells() * 3U));

    auto add_edge = [&](Vertex_handle a, Vertex_handle b) {
        if (a == Vertex_handle() || b == Vertex_handle()) {
            return;
        }
        if (dt.is_infinite(a) || dt.is_infinite(b)) {
            return;
        }
        if (!a->info().active || !b->info().active) {
            return;
        }
        if (a->info().is_dummy() || b->info().is_dummy()) {
            return;
        }
        edges.insert(ResolutionEdgeKey::FromVertexIndices(a->info().metadata.id.legacy_value(),
                                                          b->info().metadata.id.legacy_value()));
    };

    for (auto ch = dt.finite_cells_begin(); ch != dt.finite_cells_end(); ++ch) {
        for (int facet_idx = 0; facet_idx < 4; ++facet_idx) {
            if (!ch->info().metadata.isosurface_facets[static_cast<std::size_t>(facet_idx)]) {
                continue;
            }
            Vertex_handle f0 = ch->vertex((facet_idx + 1) % 4);
            Vertex_handle f1 = ch->vertex((facet_idx + 2) % 4);
            Vertex_handle f2 = ch->vertex((facet_idx + 3) % 4);
            add_edge(f0, f1);
            add_edge(f1, f2);
            add_edge(f2, f0);
        }
    }

    return edges;
}

static bool is_isosurface_edge_member(const Delaunay &dt, const IsosurfaceEdgeSet &isosurface_edges,
                                      const Vertex_handle &a, const Vertex_handle &b) {
    if (a == Vertex_handle() || b == Vertex_handle()) {
        return false;
    }
    if (dt.is_infinite(a) || dt.is_infinite(b)) {
        return false;
    }
    if (a->info().is_dummy() || b->info().is_dummy()) {
        return false;
    }
    return isosurface_edges.find(ResolutionEdgeKey::FromVertexIndices(
               a->info().metadata.id.legacy_value(), b->info().metadata.id.legacy_value())) !=
           isosurface_edges.end();
}

static bool
strict_preserve_tet_orientation_for_cycle_facet(const Delaunay &dt, const Cell_handle &Delta,
                                                int t_facet_idx, Vertex_handle w0,
                                                const IsosurfaceEdgeSet &isosurface_edges) {
    if (Delta == Cell_handle() || dt.is_infinite(Delta)) {
        return false;
    }
    if (t_facet_idx < 0 || t_facet_idx >= 4) {
        return false;
    }
    if (w0 == Vertex_handle() || dt.is_infinite(w0) || w0->info().is_dummy()) {
        return false;
    }

    const int w0_local = find_vertex_index_in_cell(Delta, w0);
    if (w0_local < 0 || w0_local >= 4 || w0_local == t_facet_idx) {
        return false;
    }

    auto edge_dihedral_is_ge_90 = [&](int edge_a_local, int edge_b_local) -> bool {
        int opposite_locals[2] = {-1, -1};
        int opposite_count = 0;
        for (int i = 0; i < 4; ++i) {
            if (i == edge_a_local || i == edge_b_local) {
                continue;
            }
            if (opposite_count < 2) {
                opposite_locals[opposite_count++] = i;
            }
        }
        if (opposite_count != 2) {
            return false;
        }

        Vector3 n0, n1;
        if (!compute_unit_normal_toward_cell(dt, Delta, opposite_locals[0], &n0)) {
            return false;
        }
        if (!compute_unit_normal_toward_cell(dt, Delta, opposite_locals[1], &n1)) {
            return false;
        }

        // Internal dihedral >= 90deg iff dot(inward_normals) >= 0.
        // Use a tiny tolerance for near-right-angle numerical jitter.
        constexpr double kDihedralEps = 1e-12;
        return vec_dot(n0, n1) >= -kDihedralEps;
    };

    struct OpposingEdgePair {
        int e0_a;
        int e0_b;
        int e1_a;
        int e1_b;
    };
    constexpr OpposingEdgePair kOpposingPairs[3] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};

    for (const OpposingEdgePair &pair : kOpposingPairs) {
        Vertex_handle e0_a = Delta->vertex(pair.e0_a);
        Vertex_handle e0_b = Delta->vertex(pair.e0_b);
        Vertex_handle e1_a = Delta->vertex(pair.e1_a);
        Vertex_handle e1_b = Delta->vertex(pair.e1_b);
        if (e0_a == Vertex_handle() || e0_b == Vertex_handle() || e1_a == Vertex_handle() ||
            e1_b == Vertex_handle()) {
            continue;
        }
        if (dt.is_infinite(e0_a) || dt.is_infinite(e0_b) || dt.is_infinite(e1_a) ||
            dt.is_infinite(e1_b)) {
            continue;
        }
        if (e0_a->info().is_dummy() || e0_b->info().is_dummy() || e1_a->info().is_dummy() ||
            e1_b->info().is_dummy()) {
            continue;
        }

        if (!is_isosurface_edge_member(dt, isosurface_edges, e0_a, e0_b)) {
            continue;
        }
        if (!is_isosurface_edge_member(dt, isosurface_edges, e1_a, e1_b)) {
            continue;
        }
        if (!edge_dihedral_is_ge_90(pair.e0_a, pair.e0_b)) {
            continue;
        }
        if (!edge_dihedral_is_ge_90(pair.e1_a, pair.e1_b)) {
            continue;
        }
        return true;
    }

    return false;
}

CycleMoveCapBound compute_cycle_maxdist_to_opposite_face_planes(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle v, int cycle_idx,
    const StrictTetPreservationContext &strict_context, const Vector3 *move_dir,
    vdc::DiagnosticSink *debug_sink, CycleResolutionObserver *observer) {
    (void)debug_sink;
    CycleMoveCapBound out;
    if (v == Vertex_handle() || !v->info().active || v->info().is_dummy()) {
        return out;
    }

    const auto *cycles = topology.cycles(v->info().metadata.id);
    if (cycles == nullptr || cycle_idx < 0 || cycle_idx >= static_cast<int>(cycles->size())) {
        return out;
    }
    const auto &cycle_facets = (*cycles)[static_cast<size_t>(cycle_idx)].facets;
    if (cycle_facets.empty()) {
        return out;
    }

    const Point w = v->point(); // Delaunay site position (movement center)
    const bool strict_enabled = strict_tet_preservation_enabled(strict_context);
    constexpr double kDirectionGateEps = 1e-12;
    const bool directional_gate_enabled = strict_enabled && move_dir != nullptr;
    const Vector3 dir = (move_dir != nullptr ? *move_dir : Vector3(0.0, 0.0, 0.0));
    const int vertex_index = v->info().metadata.id.legacy_value();
    const bool dump_trace = observer != nullptr && observer->traces_vertex(vertex_index);
    std::vector<MoveCapTraceCandidate> trace_candidates;
    if (dump_trace) {
        trace_candidates.reserve(cycle_facets.size() * 2 + 4);
    }

    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx_pos = static_cast<int>(facet.facet_index);
        Cell_handle cell_pos = lookup_cell(cell_by_index, cell_idx);
        if (cell_pos == Cell_handle() || dt.is_infinite(cell_pos)) {
            if (dump_trace) {
                MoveCapTraceCandidate row;
                row.source_cell_index = cell_idx;
                row.source_facet_index = facet_idx_pos;
                row.strict_mode = strict_enabled;
                row.reason = "source_cell_missing";
                trace_candidates.push_back(std::move(row));
            }
            continue;
        }
        if (facet_idx_pos < 0 || facet_idx_pos >= 4) {
            if (dump_trace) {
                MoveCapTraceCandidate row;
                row.source_cell_index = cell_idx;
                row.source_facet_index = facet_idx_pos;
                row.strict_mode = strict_enabled;
                row.reason = "source_facet_invalid";
                trace_candidates.push_back(std::move(row));
            }
            continue;
        }

        // The facet t is shared by two cells (positive + negative). Evaluate both tetrahedra Δ.
        struct IncidentCell {
            Cell_handle ch;
            int facet_idx = -1; // facet index of t within this cell
        };
        IncidentCell incident[2];
        incident[0] = {cell_pos, facet_idx_pos};
        incident[1] = {cell_pos->neighbor(facet_idx_pos), -1};
        if (incident[1].ch != Cell_handle() && !dt.is_infinite(incident[1].ch)) {
            incident[1].facet_idx = find_facet_index_in_neighbor_across(cell_pos, incident[1].ch);
            if (incident[1].facet_idx < 0) {
                incident[1].ch = Cell_handle();
            }
        } else {
            incident[1].ch = Cell_handle();
        }

        for (int incident_slot = 0; incident_slot < 2; ++incident_slot) {
            const IncidentCell &ic = incident[incident_slot];
            const Cell_handle Delta = ic.ch;
            const int t_facet_idx = ic.facet_idx;
            MoveCapTraceCandidate row;
            row.source_cell_index = cell_idx;
            row.source_facet_index = facet_idx_pos;
            row.incident_slot = incident_slot;
            row.strict_mode = strict_enabled;

            if (Delta == Cell_handle()) {
                if (dump_trace) {
                    row.reason = "missing_incident_cell";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }
            row.delta_cell_index = Delta->info().metadata.id.legacy_value();
            if (t_facet_idx < 0 || t_facet_idx >= 4) {
                if (dump_trace) {
                    row.reason = "invalid_t_facet";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }
            row.t_facet_idx = t_facet_idx;

            const int v_local = find_vertex_index_in_cell(Delta, v);
            row.v_local = v_local;
            if (v_local < 0 || v_local >= 4) {
                if (dump_trace) {
                    row.reason = "vertex_not_in_tet";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }
            if (v_local == t_facet_idx) {
                // v must be a vertex of facet t.
                if (dump_trace) {
                    row.reason = "vertex_opposite_cycle_facet";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }

            // t' is the face of Δ opposite v.
            const int tprime_facet_idx = v_local;
            row.tprime_facet_idx = tprime_facet_idx;
            fill_move_cap_trace_tet_geometry(dt, Delta, t_facet_idx, v, &row);

            Vector3 nt, ntp;
            if (!compute_unit_normal_toward_cell(dt, Delta, t_facet_idx, &nt)) {
                if (dump_trace) {
                    row.reason = "invalid_t_normal";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }
            if (!compute_unit_normal_toward_cell(dt, Delta, tprime_facet_idx, &ntp)) {
                if (dump_trace) {
                    row.reason = "invalid_tprime_normal";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }

            // Acute dihedral (< 90°) between the two faces, using consistent (cell-toward) normals.
            const double dot_nt_ntp = vec_dot(nt, ntp);
            row.dot_nt_ntp = dot_nt_ntp;
            row.acute_dihedral = (dot_nt_ntp < 0.0);
            if (!row.acute_dihedral) {
                if (dump_trace) {
                    row.reason = "non_acute_dihedral";
                    trace_candidates.push_back(std::move(row));
                }
                continue;
            }
            ++out.acute_dihedral_constraints;

            if (strict_enabled) {
                const bool preserve = strict_preserve_tet_orientation_for_cycle_facet(
                    dt, Delta, t_facet_idx, v, *strict_context.isosurface_edges);
                row.flag_preserve_orientation = preserve ? 1 : 0;
                if (preserve) {
                    ++out.strict_preserve_hits;
                } else {
                    ++out.strict_preserve_rejects;
                    if (dump_trace) {
                        row.reason = "strict_reject";
                        trace_candidates.push_back(std::move(row));
                    }
                    continue;
                }
            }

            const Vector3 ntp_away = -ntp;
            if (directional_gate_enabled) {
                const double dot_dir_ntp_away = vec_dot(dir, ntp_away);
                row.dot_dir_ntp_away = dot_dir_ntp_away;
                row.direction_pass = (dot_dir_ntp_away > kDirectionGateEps) ? 1 : 0;
                if (row.direction_pass == 0) {
                    ++out.direction_skip;
                    if (dump_trace) {
                        row.reason = "direction_gate_reject";
                        trace_candidates.push_back(std::move(row));
                    }
                    continue;
                }
                ++out.direction_keep;
            }

            // w' is the vertex of t' not shared by t: it is exactly the vertex opposite t in Δ.
            const Point wprime = Delta->vertex(t_facet_idx)->point();
            const double dist = std::abs(vec_dot(Vector3(w, wprime), ntp_away));
            row.dist = dist;
            row.accepted_for_bound = true;
            row.reason = "accepted";
            if (dump_trace) {
                trace_candidates.push_back(std::move(row));
            }
            if (dist < out.maxdist) {
                out.maxdist = dist;
            }
        }
    }

    if (dump_trace) {
        MoveCapTrace trace_record;
        trace_record.vertex_index = vertex_index;
        trace_record.cycle_index = cycle_idx;
        trace_record.strict_enabled = strict_enabled;
        trace_record.directional_gate_enabled = directional_gate_enabled;
        trace_record.has_move_direction = directional_gate_enabled;
        trace_record.move_direction = dir;
        trace_record.direction_gate_epsilon = kDirectionGateEps;
        trace_record.max_distance = out.maxdist;
        trace_record.acute_dihedral_constraints = out.acute_dihedral_constraints;
        trace_record.strict_preserve_hits = out.strict_preserve_hits;
        trace_record.strict_preserve_rejects = out.strict_preserve_rejects;
        trace_record.direction_keep = out.direction_keep;
        trace_record.direction_skip = out.direction_skip;
        trace_record.candidates = std::move(trace_candidates);
        observer->record_move_cap_trace(trace_record);
    }

    return out;
}

// ---------------------------------------------------------------------------
// Dihedral-based move gate:
// For multi-cycle vertices, treat the Delaunay site as the baseline position.
// If moving a cycle isovertex would reverse tetra orientation across an acute
// (< 90 deg) dihedral between two incident isosurface facets, reject the move
// and keep that cycle isovertex at the Delaunay site.
// ---------------------------------------------------------------------------
static bool cycle_move_reverses_acute_dihedral_tet_orientation(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle v, int cycle_idx,
    const Point &moved_position, const StrictTetPreservationContext &strict_context) {
    if (v == Vertex_handle() || !v->info().active || v->info().is_dummy()) {
        return false;
    }
    const auto *cycles = topology.cycles(v->info().metadata.id);
    if (cycles == nullptr || cycles->size() < 2) {
        return false;
    }

    if (cycle_idx < 0 || cycle_idx >= static_cast<int>(cycles->size())) {
        return false;
    }

    const Point center = v->point();
    if (squared_distance(moved_position, center) <= 1e-24) {
        return false;
    }
    const bool strict_enabled = strict_tet_preservation_enabled(strict_context);

    const auto &cycle_facets = (*cycles)[static_cast<size_t>(cycle_idx)].facets;
    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx_pos = static_cast<int>(facet.facet_index);
        Cell_handle cell_pos = lookup_cell(cell_by_index, cell_idx);
        if (cell_pos == Cell_handle() || dt.is_infinite(cell_pos)) {
            continue;
        }
        if (facet_idx_pos < 0 || facet_idx_pos >= 4) {
            continue;
        }

        struct IncidentCell {
            Cell_handle ch;
            int facet_idx = -1; // facet index of cycle facet in this cell
        };
        IncidentCell incident[2];
        incident[0] = {cell_pos, facet_idx_pos};
        incident[1] = {cell_pos->neighbor(facet_idx_pos), -1};
        if (incident[1].ch != Cell_handle() && !dt.is_infinite(incident[1].ch)) {
            incident[1].facet_idx = find_facet_index_in_neighbor_across(cell_pos, incident[1].ch);
            if (incident[1].facet_idx < 0) {
                incident[1].ch = Cell_handle();
            }
        } else {
            incident[1].ch = Cell_handle();
        }

        for (const IncidentCell &ic : incident) {
            const Cell_handle Delta = ic.ch;
            const int t_facet_idx = ic.facet_idx;
            if (Delta == Cell_handle() || t_facet_idx < 0 || t_facet_idx >= 4) {
                continue;
            }

            const int v_local = find_vertex_index_in_cell(Delta, v);
            if (v_local < 0 || v_local >= 4 || v_local == t_facet_idx) {
                continue;
            }

            // t' = face opposite moved vertex v in Delta.
            const int tprime_facet_idx = v_local;

            if (strict_enabled) {
                if (!strict_preserve_tet_orientation_for_cycle_facet(
                        dt, Delta, t_facet_idx, v, *strict_context.isosurface_edges)) {
                    continue;
                }
            } else {
                // Legacy relax-mode behavior: only gate on t' faces that cross the isovalue.
                bool tprime_is_isosurface = false;
                const Cell_handle tprime_neigh = Delta->neighbor(tprime_facet_idx);
                if (tprime_neigh != Cell_handle() && !dt.is_infinite(tprime_neigh)) {
                    tprime_is_isosurface =
                        (Delta->info().is_positive() != tprime_neigh->info().is_positive());
                }
                if (!tprime_is_isosurface) {
                    continue;
                }
            }

            Vector3 nt, ntp;
            if (!compute_unit_normal_toward_cell(dt, Delta, t_facet_idx, &nt)) {
                continue;
            }
            if (!compute_unit_normal_toward_cell(dt, Delta, tprime_facet_idx, &ntp)) {
                continue;
            }

            // Acute dihedral (< 90 deg) <=> angle between inward normals > 90 deg.
            if (vec_dot(nt, ntp) >= 0.0) {
                continue;
            }

            const Point a = Delta->vertex((tprime_facet_idx + 1) % 4)->point();
            const Point b = Delta->vertex((tprime_facet_idx + 2) % 4)->point();
            const Point c = Delta->vertex((tprime_facet_idx + 3) % 4)->point();

            const CGAL::Orientation base_orient = CGAL::orientation(center, a, b, c);
            if (base_orient == CGAL::COPLANAR) {
                continue;
            }
            const CGAL::Orientation moved_orient = CGAL::orientation(moved_position, a, b, c);
            if (moved_orient != base_orient) {
                return true;
            }
        }
    }

    return false;
}

bool apply_dihedral_orientation_gate_to_cycle_position(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle v, int cycle_idx, Point &position,
    const StrictTetPreservationContext &strict_context) {
    if (!cycle_move_reverses_acute_dihedral_tet_orientation(dt, topology, cell_by_index, v,
                                                            cycle_idx, position, strict_context)) {
        return false;
    }
    position = v->point();
    return true;
}

static int apply_dihedral_orientation_gate_to_positions(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index, Vertex_handle v, std::vector<Point> &positions,
    const StrictTetPreservationContext &strict_context, vdc::DiagnosticSink *debug_sink,
    CycleResolutionObserver *observer) {
    if (v == Vertex_handle()) {
        return 0;
    }
    int clamped = 0;
    const auto *cycles = topology.cycles(v->info().metadata.id);
    if (cycles == nullptr) {
        return 0;
    }
    const int n = std::min(static_cast<int>(positions.size()), static_cast<int>(cycles->size()));
    for (int c = 0; c < n; ++c) {
        if (apply_dihedral_orientation_gate_to_cycle_position(dt, topology, cell_by_index, v, c,
                                                              positions[static_cast<size_t>(c)],
                                                              strict_context)) {
            ++clamped;
        }
    }
    if (clamped > 0 && observer != nullptr &&
        observer->traces_vertex(v->info().metadata.id.legacy_value())) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-MOVE-GATE] v=" << v->info().metadata.id.legacy_value() << " clamped "
                    << clamped << " cycle move(s) to Delaunay site.";
        });
    }
    return clamped;
}

// ============================================================================
//  Orientation/Half-space cycle separation
// ============================================================================

struct CycleBoundaryInfo {
    std::vector<Vertex_handle> boundary_verts; // Distinct vertices (excluding v0) on cycle boundary
};

static CycleBoundaryInfo gather_cycle_boundary_info(const Delaunay &dt,
                                                    const std::vector<Cell_handle> &cell_by_index,
                                                    Vertex_handle v0,
                                                    const std::vector<FacetKey> &cycle_facets) {
    CycleBoundaryInfo out;

    std::unordered_set<int> boundary_indices;
    boundary_indices.reserve(cycle_facets.size() * 2);

    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
        if (cell == Cell_handle()) {
            continue;
        }
        if (dt.is_infinite(cell)) {
            continue;
        }
        if (facet_idx < 0 || facet_idx >= 4) {
            continue;
        }

        // Boundary vertices are the facet vertices other than v0.
        for (int j = 0; j < 4; ++j) {
            if (j == facet_idx) {
                continue;
            }
            Vertex_handle vh = cell->vertex(j);
            if (vh == v0) {
                continue;
            }
            if (dt.is_infinite(vh) || vh->info().is_dummy()) {
                continue;
            }
            const int idx = vh->info().metadata.id.legacy_value();
            if (boundary_indices.insert(idx).second) {
                out.boundary_verts.push_back(vh);
            }
        }
    }

    return out;
}

// ============================================================================
//  Cycle Separating Direction via Min-Sphere of Normals
// ============================================================================

//! @brief Type definitions for CGAL Min_sphere on 3D points
using MinSphereTraits = CGAL::Min_sphere_of_points_d_traits_3<K, double>;
using MinSphere = CGAL::Min_sphere_of_spheres_d<MinSphereTraits>;

// Collect all finite cells incident on v0 (by index) for fast membership tests.
static std::unordered_set<int> collect_incident_finite_cell_indices_for_vertex(const Delaunay &dt,
                                                                               Vertex_handle v0) {
    std::unordered_set<int> out;
    if (v0 == Vertex_handle()) {
        return out;
    }

    std::vector<Cell_handle> incident_cells;
    dt.incident_cells(v0, std::back_inserter(incident_cells));
    out.reserve(incident_cells.size());
    for (Cell_handle ch : incident_cells) {
        if (ch == Cell_handle() || dt.is_infinite(ch)) {
            continue;
        }
        out.insert(ch->info().metadata.id.legacy_value());
    }
    return out;
}

// Pseudocode source: SeparateMultiIsov.docx (user provided).
// Returns true iff the cells on the cycle side (positive cycle cells) do NOT reach cellA
// when traversal is constrained to finite cells incident on v0 and with all cycle facets
// (both sides) treated as barriers.
static bool are_cycle_cells_separated_from_cellA(
    Vertex_handle v0, const std::vector<FacetKey> &cycle_facets, Cell_handle cellA,
    const std::unordered_set<int> &incident_cell_indices,
    const std::vector<Cell_handle> &cell_by_index, const Delaunay &dt) {
    if (v0 == Vertex_handle() || cellA == Cell_handle() || dt.is_infinite(cellA)) {
        return true;
    }
    if (cycle_facets.empty()) {
        return true;
    }

    const int cellA_idx = cellA->info().metadata.id.legacy_value();
    if (!incident_cell_indices.count(cellA_idx)) {
        return true;
    }

    std::unordered_set<int> visited;
    visited.reserve(incident_cell_indices.size());
    std::vector<Cell_handle> stackB;
    stackB.reserve(cycle_facets.size());

    // Initialize barrier + seed stack from cycle facets:
    // - push positive-side cycle cells;
    // - mark both positive and mirror (negative) cells as visited.
    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle cell_pos = lookup_cell(cell_by_index, cell_idx);
        if (cell_pos == Cell_handle() || dt.is_infinite(cell_pos)) {
            continue;
        }
        if (facet_idx < 0 || facet_idx >= 4) {
            continue;
        }
        if (!incident_cell_indices.count(cell_pos->info().metadata.id.legacy_value())) {
            continue;
        }

        if (visited.insert(cell_pos->info().metadata.id.legacy_value()).second) {
            stackB.push_back(cell_pos);
        }

        Cell_handle cell_neg = cell_pos->neighbor(facet_idx);
        if (cell_neg != Cell_handle() && !dt.is_infinite(cell_neg) &&
            incident_cell_indices.count(cell_neg->info().metadata.id.legacy_value())) {
            visited.insert(cell_neg->info().metadata.id.legacy_value());
        }
    }

    // DFS/BFS over the side seeded by cycle positive cells.
    while (!stackB.empty()) {
        Cell_handle cellB = stackB.back();
        stackB.pop_back();
        if (cellB == Cell_handle() || dt.is_infinite(cellB)) {
            continue;
        }

        if (cellB->info().metadata.id.legacy_value() == cellA_idx) {
            return false;
        }

        // Traverse to adjacent cells that are also incident on v0.
        for (int k = 0; k < 4; ++k) {
            Cell_handle cellC = cellB->neighbor(k);
            if (cellC == Cell_handle() || dt.is_infinite(cellC)) {
                continue;
            }
            const int idxC = cellC->info().metadata.id.legacy_value();
            if (!incident_cell_indices.count(idxC)) {
                continue;
            }
            if (visited.insert(idxC).second) {
                stackB.push_back(cellC);
            }
        }
    }

    return true;
}

// Build the non-symmetric separation matrix:
// is_separated[i][j] == 1 iff cycle i separates its cycle-side cells from a reference
// cell chosen from cycle j. (i==j is left as 0 by definition/use.)
static std::vector<std::vector<char>>
determine_cycle_separation_matrix(Vertex_handle v0, const std::vector<Cycle> &cycles,
                                  const std::vector<Cell_handle> &cell_by_index,
                                  const Delaunay &dt) {
    const int num_cycles = static_cast<int>(cycles.size());
    std::vector<std::vector<char>> is_separated(
        static_cast<size_t>(num_cycles), std::vector<char>(static_cast<size_t>(num_cycles), 0));
    if (num_cycles <= 1 || v0 == Vertex_handle()) {
        return is_separated;
    }

    const std::unordered_set<int> incident_cell_indices =
        collect_incident_finite_cell_indices_for_vertex(dt, v0);
    if (incident_cell_indices.empty()) {
        return is_separated;
    }

    std::vector<Cell_handle> reference_cell_by_cycle(static_cast<size_t>(num_cycles),
                                                     Cell_handle());
    for (int j = 0; j < num_cycles; ++j) {
        for (const FacetKey facet : cycles[static_cast<size_t>(j)].facets) {
            const int cell_idx = facet.cell.legacy_value();
            Cell_handle cj = lookup_cell(cell_by_index, cell_idx);
            if (cj == Cell_handle() || dt.is_infinite(cj)) {
                continue;
            }
            if (!incident_cell_indices.count(cj->info().metadata.id.legacy_value())) {
                continue;
            }
            reference_cell_by_cycle[static_cast<size_t>(j)] = cj;
            break;
        }
    }

    for (int i = 0; i < num_cycles; ++i) {
        for (int j = 0; j < num_cycles; ++j) {
            if (i == j) {
                continue;
            }
            Cell_handle cellA = reference_cell_by_cycle[static_cast<size_t>(j)];
            if (cellA == Cell_handle()) {
                // No valid reference cell for cycle j -> do not force flipping on this basis.
                is_separated[static_cast<size_t>(i)][static_cast<size_t>(j)] = 1;
                continue;
            }
            const bool sep = are_cycle_cells_separated_from_cellA(
                v0, cycles[static_cast<size_t>(i)].facets, cellA, incident_cell_indices,
                cell_by_index, dt);
            is_separated[static_cast<size_t>(i)][static_cast<size_t>(j)] = sep ? 1 : 0;
        }
    }

    return is_separated;
}

// Detect a within-cycle crossover edge pattern:
// one (or more) cycle edges shared by >=4 cycle facets.
// When possible, return a direction along an edge incident on v0.
CycleFoldoverEdgeInfo
detect_cycle_crossover_edge_direction(Vertex_handle v0, const std::vector<FacetKey> &cycle_facets,
                                      const std::vector<Cell_handle> &cell_by_index,
                                      const Delaunay &dt, int *out_candidates_ge4 = nullptr) {
    CycleFoldoverEdgeInfo out;
    if (out_candidates_ge4) {
        *out_candidates_ge4 = 0;
    }
    if (v0 == Vertex_handle() || cycle_facets.empty()) {
        return out;
    }

    struct CycleEdgeMultiplicityEntry {
        int count = 0;
        Point p_low;
        Point p_high;
        bool has_endpoints = false;
    };

    std::unordered_map<ResolutionEdgeKey, CycleEdgeMultiplicityEntry, ResolutionEdgeKeyHash>
        edge_multiplicity;
    edge_multiplicity.reserve(cycle_facets.size() * 3);

    auto count_cycle_edge = [&](const Vertex_handle &va, const Vertex_handle &vb) {
        if (va == Vertex_handle() || vb == Vertex_handle()) {
            return;
        }
        if (dt.is_infinite(va) || dt.is_infinite(vb)) {
            return;
        }

        const int ia = va->info().metadata.id.legacy_value();
        const int ib = vb->info().metadata.id.legacy_value();
        const ResolutionEdgeKey key = ResolutionEdgeKey::FromVertexIndices(ia, ib);
        auto &rec = edge_multiplicity[key];
        ++rec.count;
        if (!rec.has_endpoints) {
            if (key.v0 == ia) {
                rec.p_low = va->point();
                rec.p_high = vb->point();
            } else {
                rec.p_low = vb->point();
                rec.p_high = va->point();
            }
            rec.has_endpoints = true;
        }
    };

    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
        if (cell == Cell_handle() || dt.is_infinite(cell)) {
            continue;
        }
        if (facet_idx < 0 || facet_idx >= 4) {
            continue;
        }

        std::array<Vertex_handle, 3> facet_vhs;
        bool ok = true;
        for (int k = 0; k < 3; ++k) {
            const int cell_vertex_idx = (facet_idx + 1 + k) % 4;
            Vertex_handle vh = cell->vertex(cell_vertex_idx);
            if (vh == Vertex_handle() || dt.is_infinite(vh)) {
                ok = false;
                break;
            }
            facet_vhs[static_cast<size_t>(k)] = vh;
        }
        if (!ok) {
            continue;
        }

        count_cycle_edge(facet_vhs[0], facet_vhs[1]);
        count_cycle_edge(facet_vhs[1], facet_vhs[2]);
        count_cycle_edge(facet_vhs[2], facet_vhs[0]);
    }

    const int v0_index = v0->info().metadata.id.legacy_value();
    int candidates_ge4 = 0;
    for (const auto &kv : edge_multiplicity) {
        const ResolutionEdgeKey &edge_key = kv.first;
        const CycleEdgeMultiplicityEntry &rec = kv.second;
        if (rec.count < 4 || !rec.has_endpoints) {
            continue;
        }

        ++candidates_ge4;

        const bool incident_on_v0 = (edge_key.v0 == v0_index || edge_key.v1 == v0_index);
        int other_vidx = -1;
        Vector3 dir_candidate(0.0, 0.0, 0.0);
        if (incident_on_v0) {
            if (edge_key.v0 == v0_index) {
                other_vidx = edge_key.v1;
                dir_candidate = Vector3(v0->point(), rec.p_high);
            } else {
                other_vidx = edge_key.v0;
                dir_candidate = Vector3(v0->point(), rec.p_low);
            }
        } else {
            // Non-incident case is rare; orient edge direction consistently away from v0.
            dir_candidate = Vector3(rec.p_low, rec.p_high);
            const Point midpoint(0.5 * (rec.p_low.x() + rec.p_high.x()),
                                 0.5 * (rec.p_low.y() + rec.p_high.y()),
                                 0.5 * (rec.p_low.z() + rec.p_high.z()));
            if (vec_dot(dir_candidate, Vector3(v0->point(), midpoint)) < 0.0) {
                dir_candidate = -dir_candidate;
            }
        }

        const double dlen = vec_norm(dir_candidate);
        if (dlen < 1e-12) {
            continue;
        }

        bool better = false;
        if (!out.found) {
            better = true;
        } else if (incident_on_v0 != out.incident_on_v0) {
            // Prefer an edge that actually includes v0.
            better = incident_on_v0;
        } else if (rec.count != out.count) {
            // Prefer stronger multiplicity evidence.
            better = (rec.count > out.count);
        } else if (incident_on_v0) {
            // Deterministic tie-break.
            better = (other_vidx < out.other_vidx);
        } else {
            // Deterministic tie-break for non-incident edges.
            better =
                (edge_key.v0 < out.v_low) || (edge_key.v0 == out.v_low && edge_key.v1 < out.v_high);
        }

        if (!better) {
            continue;
        }

        out.found = true;
        out.count = rec.count;
        out.v_low = edge_key.v0;
        out.v_high = edge_key.v1;
        out.incident_on_v0 = incident_on_v0;
        out.other_vidx = other_vidx;
        out.unit_dir = dir_candidate / dlen;
    }

    if (out_candidates_ge4) {
        *out_candidates_ge4 = candidates_ge4;
    }
    return out;
}

// Helper: extract the 3 vertex points of a Delaunay facet (opposite to facet_idx vertex).
// Returns false if any vertex is invalid/infinite.
static bool get_facet_triangle_points(const Delaunay &dt, Cell_handle cell, int facet_idx,
                                      Point out_pts[3]) {
    for (int k = 0; k < 3; ++k) {
        const int vi = (facet_idx + 1 + k) % 4;
        Vertex_handle vh = cell->vertex(vi);
        if (vh == Vertex_handle() || dt.is_infinite(vh))
            return false;
        out_pts[k] = vh->point();
    }
    return true;
}

// Helper: compute outward unit normal of a facet, oriented toward the positive cell.
static Vector3 compute_facet_outward_normal(const Delaunay &dt, Cell_handle cell, int facet_idx,
                                            const Point pts[3]) {
    const Vector3 e1(pts[0], pts[1]);
    const Vector3 e2(pts[0], pts[2]);
    Vector3 n = vec_cross(e1, e2);
    const double len = vec_norm(n);
    if (len < 1e-20)
        return Vector3(0, 0, 0);
    n = n / len;
    // Orient toward the cell side (positive cell by convention).
    Vertex_handle opp = cell->vertex(facet_idx);
    if (opp != Vertex_handle() && !dt.is_infinite(opp)) {
        if (vec_dot(n, Vector3(pts[0], opp->point())) < 0) {
            n = -n;
        }
    }
    return n;
}

std::vector<FacetKey> simplify_cycle_facets(const CycleTopology &topology, Vertex_handle v0,
                                            const std::vector<FacetKey> &cycle_facets,
                                            const std::vector<Cell_handle> &cell_by_index,
                                            const Delaunay &dt, int cycle_index,
                                            vdc::DiagnosticSink *debug_sink,
                                            CycleResolutionObserver *observer) {
    if (v0 == Vertex_handle()) {
        return cycle_facets;
    }
    const auto *all_cycles = topology.cycles(v0->info().metadata.id);
    if (all_cycles == nullptr) {
        return cycle_facets;
    }

    // Build a set of FacetKeys belonging to OTHER cycles of v0 for quick lookup.
    std::set<FacetKey> other_cycle_facets;
    for (int c = 0; c < static_cast<int>(all_cycles->size()); ++c) {
        if (c == cycle_index)
            continue;
        for (const FacetKey fk : (*all_cycles)[static_cast<size_t>(c)].facets) {
            other_cycle_facets.insert(fk);
        }
    }

    const int vertex_index = v0->info().metadata.id.legacy_value();
    const bool trace = observer != nullptr && observer->traces_vertex(vertex_index);
    const bool dump_file = trace;
    SimplifyCycleTrace trace_record;
    if (dump_file) {
        trace_record.vertex_index = vertex_index;
        trace_record.cycle_index = cycle_index;
        trace_record.center = v0->point();
        trace_record.initial_facet_count = cycle_facets.size();
    }

    // Lambda: dump the current state of the cycle (all facets with geometry + normals).
    auto dump_iteration_state = [&](int iteration, const std::vector<FacetKey> &facets, int sel_i,
                                    int sel_j, Cell_handle shared_tet,
                                    const std::vector<Cell_handle> &mc_cells,
                                    const std::vector<int> &) {
        if (!dump_file)
            return;
        SimplifyIterationTrace trace_iteration;
        trace_iteration.iteration = iteration;
        trace_iteration.facets.reserve(facets.size());

        // Dump all facets in this iteration.
        for (int i = 0; i < static_cast<int>(facets.size()); ++i) {
            const FacetKey facet = facets[static_cast<size_t>(i)];
            const int cell_idx = facet.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet.facet_index);
            Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
            bool valid =
                (cell != Cell_handle() && !dt.is_infinite(cell) && facet_idx >= 0 && facet_idx < 4);
            Point pts[3] = {Point(0, 0, 0), Point(0, 0, 0), Point(0, 0, 0)};
            Vector3 normal(0, 0, 0);
            if (valid) {
                valid = get_facet_triangle_points(dt, cell, facet_idx, pts);
                if (valid) {
                    normal = compute_facet_outward_normal(dt, cell, facet_idx, pts);
                }
            }

            // Mirror cell info (tet on non-cycle side).
            int mc_idx_val = -1;
            if (i < static_cast<int>(mc_cells.size()) &&
                mc_cells[static_cast<size_t>(i)] != Cell_handle()) {
                mc_idx_val = mc_cells[static_cast<size_t>(i)]->info().metadata.id.legacy_value();
            }

            SimplifyFacetTrace facet_trace;
            facet_trace.index = i;
            facet_trace.cell_index = cell_idx;
            facet_trace.facet_index = facet_idx;
            facet_trace.mirror_cell_index = mc_idx_val;
            facet_trace.points = {pts[0], pts[1], pts[2]};
            facet_trace.normal = normal;
            facet_trace.selected_role = i == sel_i ? 1 : (i == sel_j ? 2 : 0);
            trace_iteration.facets.push_back(std::move(facet_trace));
        }

        // Dump the shared tet geometry if a replacement is happening.
        if (shared_tet != Cell_handle() && !dt.is_infinite(shared_tet)) {
            trace_iteration.shared_tet.present = true;
            trace_iteration.shared_tet.cell_index = shared_tet->info().metadata.id.legacy_value();
            for (int k = 0; k < 4; ++k) {
                Vertex_handle vh = shared_tet->vertex(k);
                if (vh != Vertex_handle() && !dt.is_infinite(vh)) {
                    trace_iteration.shared_tet.finite_vertices[static_cast<std::size_t>(k)] = true;
                    trace_iteration.shared_tet.points[static_cast<std::size_t>(k)] = vh->point();
                }
            }
        }
        trace_record.iterations.push_back(std::move(trace_iteration));
    };

    auto compute_cycle_facet_normal = [&](int cell_idx, int facet_idx,
                                          Vector3 *out_normal) -> bool {
        Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
        if (cell == Cell_handle() || dt.is_infinite(cell))
            return false;
        if (facet_idx < 0 || facet_idx >= 4)
            return false;
        Point pts[3];
        if (!get_facet_triangle_points(dt, cell, facet_idx, pts))
            return false;
        const Vector3 normal = compute_facet_outward_normal(dt, cell, facet_idx, pts);
        if (vec_norm(normal) < 1e-20)
            return false;
        *out_normal = normal;
        return true;
    };

    std::vector<FacetKey> result = cycle_facets;
    bool changed = true;
    int iteration = 0;

    while (changed) {
        changed = false;
        const int n = static_cast<int>(result.size());
        if (n < 2)
            break;

        // For each facet, compute its mirror cell (the tet on the non-cycle side).
        // Group facets by mirror cell index.
        std::unordered_map<int, std::vector<int>> mirror_cell_to_facet_indices;
        std::vector<Cell_handle> mirror_cells(static_cast<size_t>(n), Cell_handle());
        std::vector<int> mirror_facet_indices(static_cast<size_t>(n), -1);

        for (int i = 0; i < n; ++i) {
            const FacetKey facet = result[static_cast<size_t>(i)];
            const int cell_idx = facet.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet.facet_index);
            Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
            if (cell == Cell_handle() || dt.is_infinite(cell))
                continue;
            if (facet_idx < 0 || facet_idx >= 4)
                continue;

            const Facet mirror = dt.mirror_facet(Facet(cell, facet_idx));
            Cell_handle mirror_cell = mirror.first;
            if (mirror_cell == Cell_handle() || dt.is_infinite(mirror_cell))
                continue;

            mirror_cells[static_cast<size_t>(i)] = mirror_cell;
            mirror_facet_indices[static_cast<size_t>(i)] = mirror.second;
            const int mc_idx = mirror_cell->info().metadata.id.legacy_value();
            mirror_cell_to_facet_indices[mc_idx].push_back(i);
        }

        // Find a valid pair: co-tet, not in other cycle.
        // Choose the replacement facet orientation that best matches the normals
        // of the two facets being merged, while falling back to the old
        // positive-cell preference when the comparison is ambiguous.
        int replace_i = -1, replace_j = -1;
        Cell_handle shared_tet;
        int new_cell_idx = -1, new_facet_idx = -1;

        for (const auto &[mc_idx, indices] : mirror_cell_to_facet_indices) {
            if (indices.size() < 2)
                continue;
            for (size_t a = 0; a < indices.size() && replace_i < 0; ++a) {
                for (size_t b = a + 1; b < indices.size() && replace_i < 0; ++b) {
                    const int ii = indices[a];
                    const int jj = indices[b];
                    const auto &fi = result[static_cast<size_t>(ii)];
                    const auto &fj = result[static_cast<size_t>(jj)];
                    if (other_cycle_facets.count(fi) || other_cycle_facets.count(fj))
                        continue;

                    // Validate: find the third v0-incident facet and check it's an iso-facet.
                    Cell_handle cand_tet = mirror_cells[static_cast<size_t>(ii)];
                    int cand_mirror_fi = mirror_facet_indices[static_cast<size_t>(ii)];
                    int cand_mirror_fj = mirror_facet_indices[static_cast<size_t>(jj)];

                    const int v0_local = find_vertex_index_in_cell(cand_tet, v0);
                    if (v0_local < 0)
                        continue;

                    int repl_fi = -1;
                    for (int k = 0; k < 4; ++k) {
                        if (k == v0_local)
                            continue;
                        if (k == cand_mirror_fi)
                            continue;
                        if (k == cand_mirror_fj)
                            continue;
                        repl_fi = k;
                        break;
                    }
                    if (repl_fi < 0)
                        continue;

                    struct ReplacementOption {
                        int cell_idx = -1;
                        int facet_idx = -1;
                        Vector3 normal = Vector3(0, 0, 0);
                    };

                    std::array<ReplacementOption, 2> options;
                    int option_count = 0;
                    auto append_option = [&](Cell_handle option_cell, int option_fi) {
                        if (option_cell == Cell_handle() || dt.is_infinite(option_cell))
                            return;
                        if (option_fi < 0 || option_fi >= 4)
                            return;
                        const int option_cell_idx = option_cell->info().metadata.id.legacy_value();
                        for (int opt = 0; opt < option_count; ++opt) {
                            if (options[static_cast<size_t>(opt)].cell_idx == option_cell_idx &&
                                options[static_cast<size_t>(opt)].facet_idx == option_fi) {
                                return;
                            }
                        }
                        Vector3 option_normal;
                        if (!compute_cycle_facet_normal(option_cell_idx, option_fi, &option_normal))
                            return;
                        options[static_cast<size_t>(option_count)].cell_idx = option_cell_idx;
                        options[static_cast<size_t>(option_count)].facet_idx = option_fi;
                        options[static_cast<size_t>(option_count)].normal = option_normal;
                        ++option_count;
                    };

                    const Facet replacement_facet(cand_tet, repl_fi);
                    const Facet replacement_mirror = dt.mirror_facet(replacement_facet);
                    if (cand_tet->info().is_positive()) {
                        append_option(cand_tet, repl_fi);
                        append_option(replacement_mirror.first, replacement_mirror.second);
                    } else {
                        append_option(replacement_mirror.first, replacement_mirror.second);
                        append_option(cand_tet, repl_fi);
                    }
                    if (option_count == 0)
                        continue;

                    Vector3 reference_normal(0, 0, 0);
                    bool has_reference_normal = false;
                    Vector3 merged_normal;
                    if (compute_cycle_facet_normal(fi.cell.legacy_value(),
                                                   static_cast<int>(fi.facet_index),
                                                   &merged_normal)) {
                        reference_normal = reference_normal + merged_normal;
                        has_reference_normal = true;
                    }
                    if (compute_cycle_facet_normal(fj.cell.legacy_value(),
                                                   static_cast<int>(fj.facet_index),
                                                   &merged_normal)) {
                        reference_normal = reference_normal + merged_normal;
                        has_reference_normal = true;
                    }

                    int best_option = 0;
                    if (has_reference_normal && vec_norm(reference_normal) >= 1e-12 &&
                        option_count > 1) {
                        double best_score = vec_dot(options[0].normal, reference_normal);
                        for (int opt = 1; opt < option_count; ++opt) {
                            const double score =
                                vec_dot(options[static_cast<size_t>(opt)].normal, reference_normal);
                            if (score > best_score) {
                                best_score = score;
                                best_option = opt;
                            }
                        }
                    }

                    const int cand_new_cell_idx =
                        options[static_cast<size_t>(best_option)].cell_idx;
                    const int cand_new_facet_idx =
                        options[static_cast<size_t>(best_option)].facet_idx;

                    // All validation passed — accept this pair.
                    replace_i = ii;
                    replace_j = jj;
                    shared_tet = cand_tet;
                    new_cell_idx = cand_new_cell_idx;
                    new_facet_idx = cand_new_facet_idx;
                }
            }
            if (replace_i >= 0)
                break;
        }

        // Dump iteration state BEFORE the replacement (so we see the pair being combined).
        if (dump_file) {
            dump_iteration_state(iteration, result, replace_i, replace_j, shared_tet, mirror_cells,
                                 mirror_facet_indices);
        }

        if (replace_i < 0)
            break;

        if (trace) {
            const auto &fi = result[static_cast<size_t>(replace_i)];
            const auto &fj = result[static_cast<size_t>(replace_j)];
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SIMPLIFY-CYCLE] v=" << v0->info().metadata.id.legacy_value()
                        << " cycle=" << cycle_index << " replacing facets ("
                        << fi.cell.legacy_value() << "," << static_cast<int>(fi.facet_index)
                        << ") and (" << fj.cell.legacy_value() << ","
                        << static_cast<int>(fj.facet_index) << ")"
                        << " via shared tet (cell " << shared_tet->info().metadata.id.legacy_value()
                        << ")"
                        << " with (" << new_cell_idx << "," << new_facet_idx << ") facet_count "
                        << result.size() << " -> " << (result.size() - 1);
            });
        }

        if (dump_file) {
            const auto &fi = result[static_cast<size_t>(replace_i)];
            const auto &fj = result[static_cast<size_t>(replace_j)];
            SimplifyReplacementTrace replacement;
            replacement.first = fi;
            replacement.second = fj;
            replacement.shared_tet_cell_index = shared_tet->info().metadata.id.legacy_value();
            replacement.replacement = FacetKey{CellId{static_cast<std::size_t>(new_cell_idx)},
                                               static_cast<std::uint8_t>(new_facet_idx)};
            trace_record.replacements.push_back(replacement);
        }

        // Perform the replacement.
        int hi = std::max(replace_i, replace_j);
        int lo = std::min(replace_i, replace_j);
        result.erase(result.begin() + hi);
        result.erase(result.begin() + lo);
        result.push_back(FacetKey{CellId{static_cast<std::size_t>(new_cell_idx)},
                                  static_cast<std::uint8_t>(new_facet_idx)});
        changed = true;
        ++iteration;
    }

    // Always dump the final state with incident tet info.
    if (dump_file) {
        // Recompute mirror cells for the final state.
        const int fn = static_cast<int>(result.size());
        std::vector<Cell_handle> final_mirror_cells(static_cast<size_t>(fn), Cell_handle());
        std::vector<int> final_mirror_fi(static_cast<size_t>(fn), -1);
        for (int i = 0; i < fn; ++i) {
            const FacetKey facet = result[static_cast<size_t>(i)];
            const int cell_idx = facet.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet.facet_index);
            Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
            if (cell == Cell_handle() || dt.is_infinite(cell))
                continue;
            if (facet_idx < 0 || facet_idx >= 4)
                continue;
            const Facet mirror = dt.mirror_facet(Facet(cell, facet_idx));
            if (mirror.first != Cell_handle() && !dt.is_infinite(mirror.first)) {
                final_mirror_cells[static_cast<size_t>(i)] = mirror.first;
                final_mirror_fi[static_cast<size_t>(i)] = mirror.second;
            }
        }
        dump_iteration_state(iteration, result, -1, -1, Cell_handle(), final_mirror_cells,
                             final_mirror_fi);
        trace_record.final_facet_count = result.size();
        trace_record.total_iterations = iteration;
        trace_record.simplified = result.size() < cycle_facets.size();
        observer->record_simplify_cycle_trace(trace_record);
    }

    if (trace && result.size() < cycle_facets.size()) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SIMPLIFY-CYCLE] v=" << v0->info().metadata.id.legacy_value()
                    << " cycle=" << cycle_index << " simplified " << cycle_facets.size() << " -> "
                    << result.size() << " facets";
        });
    }

    return result;
}

//! @brief Compute a direction that separates new cycle facets from old cycle facets.
//!
//! For each facet in the cycle, computes the unit outward normal (pointing toward the
//! positive cell, i.e., where circumcenter_scalar >= isovalue). Then uses CGAL's
//! Min_sphere_of_spheres_d to find the smallest enclosing sphere of these normals
//! (treated as points). The center of this sphere gives the separation direction.
//! Before min-sphere, normals may be globally flipped for this cycle if the non-symmetric
//! cycle-separation matrix indicates this cycle is not separated from any other cycle.
//!
//! @param v0 The vertex around which the cycle is centered.
//! @param cycle_facets The facets in the cycle as (cell_index, facet_index) pairs.
//! @param cell_by_index Lookup table for Cell_handle by index.
//! @param dt The Delaunay triangulation.
//! @param[out] separation_direction The computed separation direction (unit vector).
//! @return true if a valid separation direction was found, false otherwise.
bool compute_cycle_separating_direction(
    const CycleTopology &topology, Vertex_handle v0, const std::vector<FacetKey> &cycle_facets,
    const std::vector<Cell_handle> &cell_by_index, const Delaunay &dt, int cycle_index,
    float separation_direction[3], const std::string &trace_suffix, vdc::DiagnosticSink *debug_sink,
    CycleResolutionObserver *observer) {
    if (v0 == Vertex_handle()) {
        return false;
    }
    if (cycle_facets.empty()) {
        return false;
    }

    const int vertex_index = v0->info().metadata.id.legacy_value();
    const bool trace = observer != nullptr && observer->traces_vertex(vertex_index);
    const bool dump_normals = trace;
    const auto *all_cycles = topology.cycles(v0->info().metadata.id);
    const int num_cycles = all_cycles == nullptr ? 0 : static_cast<int>(all_cycles->size());

    // Non-symmetric cycle separation matrix (user-requested behavior):
    // For this cycle row i, if any j != i is not separated, flip all facet normals
    // before min-sphere so the resulting direction moves cycle i away from others.
    std::vector<std::vector<char>> is_separated;
    std::vector<int> separation_fail_targets;
    bool flip_normals_for_cycle = false;
    if (cycle_index >= 0 && cycle_index < num_cycles && num_cycles >= 2) {
        is_separated = determine_cycle_separation_matrix(v0, *all_cycles, cell_by_index, dt);
        for (int j = 0; j < num_cycles; ++j) {
            if (j == cycle_index) {
                continue;
            }
            if (!is_separated.empty() &&
                !is_separated[static_cast<size_t>(cycle_index)][static_cast<size_t>(j)]) {
                flip_normals_for_cycle = true;
                separation_fail_targets.push_back(j);
            }
        }
    }

    // Collect unit facet normals for each facet in the cycle.
    // Each facet is stored with its positive cell (where scalar >= isovalue).
    // Orient each normal to point toward the positive cell side of the facet plane.
    std::vector<Point> normals_as_points;
    normals_as_points.reserve(cycle_facets.size());
    int foldover_edge_candidates_ge4 = 0;
    const CycleFoldoverEdgeInfo crossover_edge_dir = detect_cycle_crossover_edge_direction(
        v0, cycle_facets, cell_by_index, dt, &foldover_edge_candidates_ge4);

    std::vector<FacetNormalTraceEntry> dump_entries;
    if (dump_normals) {
        dump_entries.reserve(cycle_facets.size());
    }

    int circumcenter_across_count = 0;
    int normals_point_to_pos_count = 0;
    int normals_point_to_neg_count = 0;

    for (const FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle cell = lookup_cell(cell_by_index, cell_idx);
        if (cell == Cell_handle()) {
            continue;
        }
        if (dt.is_infinite(cell)) {
            continue;
        }
        if (facet_idx < 0 || facet_idx >= 4) {
            continue;
        }

        // Get the three vertices of the facet (opposite to facet_idx vertex).
        std::array<Vertex_handle, 3> facet_vhs;
        std::array<Point, 3> facet_verts;
        bool ok = true;
        for (int k = 0; k < 3; ++k) {
            const int cell_vertex_idx = (facet_idx + 1 + k) % 4;
            Vertex_handle vh = cell->vertex(cell_vertex_idx);
            if (vh == Vertex_handle() || dt.is_infinite(vh)) {
                ok = false;
                break;
            }
            facet_vhs[static_cast<size_t>(k)] = vh;
            facet_verts[static_cast<size_t>(k)] = vh->point();
        }
        if (!ok) {
            continue;
        }

        // Compute the facet normal using cross product
        const Vector3 edge1(facet_verts[0], facet_verts[1]);
        const Vector3 edge2(facet_verts[0], facet_verts[2]);
        Vector3 normal = vec_cross(edge1, edge2);

        const double normal_len = vec_norm(normal);
        if (normal_len < 1e-12) {
            continue; // Degenerate facet
        }
        normal = normal / normal_len; // Normalize

        // Orient the normal so it points toward `cell` (by FacetKey convention this
        // is the positive cell). Use a point guaranteed to be on the cell side of
        // the facet plane: the vertex opposite this facet within the cell.
        // (Using the cell circumcenter is incorrect for obtuse/sliver cells where
        // the circumcenter may lie outside and across the facet plane.)
        Vertex_handle opposite_vh = cell->vertex(facet_idx);
        if (opposite_vh == Vertex_handle() || dt.is_infinite(opposite_vh)) {
            continue;
        }
        const Vector3 to_opposite(facet_verts[0], opposite_vh->point());
        double dot_to_opposite = vec_dot(normal, to_opposite);
        if (dot_to_opposite < 0) {
            normal = -normal;
            dot_to_opposite = -dot_to_opposite;
        }

        const Vector3 to_circumcenter(facet_verts[0], cell->info().circumcenter_point());
        const double dot_to_circumcenter = vec_dot(normal, to_circumcenter);

        if (trace) {
            // Diagnostics: count how often the circumcenter lies across the facet plane
            // from the (guaranteed) cell side. This was a root cause of misoriented
            // normals in the earlier circumcenter-based implementation.
            if (dot_to_circumcenter < -1e-12) {
                ++circumcenter_across_count;
            }
        }

        const int cell_sign = cell->info().is_positive() ? +1 : -1;
        int neighbor_cell_index = -1;
        int neighbor_facet_index = -1;
        int neighbor_sign = 0;
        const Facet mirror = dt.mirror_facet(Facet(cell, facet_idx));
        Cell_handle neighbor_cell = mirror.first;
        neighbor_facet_index = mirror.second;
        if (neighbor_cell != Cell_handle() && !dt.is_infinite(neighbor_cell)) {
            neighbor_cell_index = neighbor_cell->info().metadata.id.legacy_value();
            neighbor_sign = neighbor_cell->info().is_positive() ? +1 : -1;
        }

        bool normal_flip_applied = false;
        if (flip_normals_for_cycle) {
            normal = -normal;
            dot_to_opposite = -dot_to_opposite;
            normal_flip_applied = true;
        }

        int normal_points_to_cell_index = cell_idx;
        int normal_points_to_sign = cell_sign;
        int normal_points_away_cell_index = neighbor_cell_index;
        int normal_points_away_sign = neighbor_sign;
        if (normal_flip_applied) {
            normal_points_to_cell_index = neighbor_cell_index;
            normal_points_to_sign = neighbor_sign;
            normal_points_away_cell_index = cell_idx;
            normal_points_away_sign = cell_sign;
        }

        if (normal_points_to_sign > 0) {
            ++normals_point_to_pos_count;
        } else if (normal_points_to_sign < 0) {
            ++normals_point_to_neg_count;
        }

        // Store the unit normal as a point (vector from origin)
        normals_as_points.emplace_back(normal.x(), normal.y(), normal.z());

        if (dump_normals) {
            FacetNormalTraceEntry e;
            e.cell_index = cell_idx;
            e.facet_index = facet_idx;
            e.cell_sign = cell_sign;
            e.neighbor_cell_index = neighbor_cell_index;
            e.neighbor_facet_index = neighbor_facet_index;
            e.neighbor_sign = neighbor_sign;
            e.normal_points_to_cell_index = normal_points_to_cell_index;
            e.normal_points_to_sign = normal_points_to_sign;
            e.normal_points_away_cell_index = normal_points_away_cell_index;
            e.normal_points_away_sign = normal_points_away_sign;
            e.normal_flip_applied = normal_flip_applied;
            for (int k = 0; k < 3; ++k) {
                e.facet_points[static_cast<std::size_t>(k)] = facet_verts[static_cast<size_t>(k)];
                e.facet_vertex_indices[static_cast<std::size_t>(k)] =
                    facet_vhs[static_cast<size_t>(k)]->info().metadata.id.legacy_value();
            }
            e.opposite_vertex_index = opposite_vh->info().metadata.id.legacy_value();
            e.opposite_point = opposite_vh->point();
            e.normal = normal;
            e.dot_to_opposite = dot_to_opposite;
            e.dot_to_circumcenter = dot_to_circumcenter;
            dump_entries.push_back(e);
        }
    }

    if (normals_as_points.empty()) {
        return false;
    }

    // Use CGAL Min_sphere to compute the smallest enclosing sphere of the normals.
    // The center of this sphere gives the "average" direction.
    MinSphere min_sphere(normals_as_points.begin(), normals_as_points.end());

    if (min_sphere.is_empty()) {
        return false;
    }

    // Extract center coordinates
    auto center_it = min_sphere.center_cartesian_begin();
    const double cx = *center_it++;
    const double cy = *center_it++;
    const double cz = *center_it;

    const double center_len = std::sqrt(cx * cx + cy * cy + cz * cz);
    constexpr double eps = 1e-6;

    if (dump_normals) {
        SepDirTrace trace_record;
        trace_record.vertex_index = vertex_index;
        trace_record.center = v0->point();
        trace_record.cycle_index = cycle_index;
        trace_record.num_cycles = num_cycles;
        trace_record.cycle_facets_size = cycle_facets.size();
        trace_record.normals_used = normals_as_points.size();
        trace_record.circumcenter_across_count = circumcenter_across_count;
        trace_record.normals_point_to_pos_count = normals_point_to_pos_count;
        trace_record.normals_point_to_neg_count = normals_point_to_neg_count;
        trace_record.flip_normals_for_cycle = flip_normals_for_cycle;
        trace_record.is_separated = is_separated;
        trace_record.separation_fail_targets = separation_fail_targets;
        trace_record.min_sphere_center = Vector3(cx, cy, cz);
        trace_record.center_length = center_len;
        trace_record.foldover_edge_candidates_ge4 = foldover_edge_candidates_ge4;
        trace_record.crossover_found = crossover_edge_dir.found;
        trace_record.crossover_v_low = crossover_edge_dir.v_low;
        trace_record.crossover_v_high = crossover_edge_dir.v_high;
        trace_record.crossover_count = crossover_edge_dir.count;
        trace_record.crossover_incident_on_v0 = crossover_edge_dir.incident_on_v0;
        trace_record.crossover_other_vidx = crossover_edge_dir.other_vidx;
        trace_record.crossover_direction = crossover_edge_dir.unit_dir;
        trace_record.normals_as_points = normals_as_points;
        trace_record.entries = std::move(dump_entries);
        trace_record.suffix = trace_suffix;
        observer->record_sep_dir_trace(trace_record);
    }

    // If center is very close to origin, normals span all directions - no separation
    if (center_len < eps) {
        if (trace) {
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SEP-DIR] v=" << v0->info().metadata.id.legacy_value()
                        << " facets=" << cycle_facets.size() << " used=" << normals_as_points.size()
                        << " circumcenter_across=" << circumcenter_across_count << "/"
                        << normals_as_points.size()
                        << " flip_normals=" << (flip_normals_for_cycle ? "YES" : "NO")
                        << " center_len=" << center_len << " -> NO_DIRECTION";
            });
        }
        return false;
    }

    // Normalize and output
    separation_direction[0] = static_cast<float>(cx / center_len);
    separation_direction[1] = static_cast<float>(cy / center_len);
    separation_direction[2] = static_cast<float>(cz / center_len);

    if (trace) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SEP-DIR] v=" << v0->info().metadata.id.legacy_value()
                    << " facets=" << cycle_facets.size() << " used=" << normals_as_points.size()
                    << " circumcenter_across=" << circumcenter_across_count << "/"
                    << normals_as_points.size()
                    << " flip_normals=" << (flip_normals_for_cycle ? "YES" : "NO")
                    << " center_len=" << center_len << " dir=(" << separation_direction[0] << ","
                    << separation_direction[1] << "," << separation_direction[2] << ")";
        });
    }

    return true;
}

static bool is_cycle_in_positive_half_space(const Point &p, const Vector3 &normal,
                                            const std::vector<Vertex_handle> &cycle_vertices) {
    constexpr double eps = 1e-12;
    for (Vertex_handle vh : cycle_vertices) {
        const Vector3 u(p, vh->point());
        if (vec_dot(u, normal) <= eps) {
            return false;
        }
    }
    return true;
}

static bool is_cycle_in_negative_half_space(const Point &p, const Vector3 &normal,
                                            const std::vector<Vertex_handle> &cycle_vertices) {
    return is_cycle_in_positive_half_space(p, -normal, cycle_vertices);
}

static bool bisecting_plane_separates_cycle_boundaries(const CycleBoundaryInfo &cycleA,
                                                       const CycleBoundaryInfo &cycleB,
                                                       const Point &vposA, const Point &vposB) {
    const Vector3 normal_raw(vposB, vposA);
    const double len = vec_norm(normal_raw);
    if (len < 1e-12) {
        return false;
    }

    const Vector3 normalA = normal_raw / len;
    const Point posC(0.5 * (vposA.x() + vposB.x()), 0.5 * (vposA.y() + vposB.y()),
                     0.5 * (vposA.z() + vposB.z()));

    if (!is_cycle_in_positive_half_space(posC, normalA, cycleA.boundary_verts)) {
        return false;
    }
    if (!is_cycle_in_negative_half_space(posC, normalA, cycleB.boundary_verts)) {
        return false;
    }

    return true;
}

static Point reflect_through_center(const Point &center, const Point &p) {
    return Point(2.0 * center.x() - p.x(), 2.0 * center.y() - p.y(), 2.0 * center.z() - p.z());
}

static bool try_separate_cycle_pair_positions_A(Vertex_handle v0, const CycleBoundaryInfo &cycleA,
                                                const CycleBoundaryInfo &cycleB, int cycleA_index,
                                                int cycleB_index, const Point &vposA,
                                                const Point &vposB, Point &new_vposA,
                                                Point &new_vposB, vdc::DiagnosticSink *debug_sink,
                                                CycleResolutionObserver *observer) {
    new_vposA = vposA;
    new_vposB = vposB;

    const bool trace =
        observer != nullptr && observer->traces_vertex(v0->info().metadata.id.legacy_value());

    // First check: do current positions already satisfy bisecting plane separation?
    if (bisecting_plane_separates_cycle_boundaries(cycleA, cycleB, vposA, vposB)) {
        if (trace) {
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-A] v=" << v0->info().metadata.id.legacy_value() << " pair("
                        << cycleA_index << "," << cycleB_index << ") bisect-plane: PASS";
            });
        }
        return true;
    }

    if (trace) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-A] v=" << v0->info().metadata.id.legacy_value() << " pair("
                    << cycleA_index << "," << cycleB_index << ") bisect-plane: FAIL";
        });

        const Vector3 normal_raw(vposB, vposA);
        const double len = vec_norm(normal_raw);
        if (len < 1e-12) {
            vdc::debug::emit_debug(debug_sink, [](std::ostream &message) {
                message << "[DEL-SELFI-A]   reason: |vposA-vposB| ~ 0 "
                           "(degenerate normal)";
            });
        } else {
            const Vector3 normalA = normal_raw / len;
            const Point posC(0.5 * (vposA.x() + vposB.x()), 0.5 * (vposA.y() + vposB.y()),
                             0.5 * (vposA.z() + vposB.z()));

            constexpr double eps = 1e-12;
            double min_dot_A = std::numeric_limits<double>::infinity();
            int min_dot_A_vidx = -1;
            int bad_A = 0;
            for (Vertex_handle vh : cycleA.boundary_verts) {
                const Vector3 u(posC, vh->point());
                const double d = vec_dot(u, normalA);
                if (d <= eps) {
                    ++bad_A;
                }
                if (d < min_dot_A) {
                    min_dot_A = d;
                    min_dot_A_vidx = vh->info().metadata.id.legacy_value();
                }
            }

            double max_dot_B = -std::numeric_limits<double>::infinity();
            int max_dot_B_vidx = -1;
            int bad_B = 0;
            for (Vertex_handle vh : cycleB.boundary_verts) {
                const Vector3 u(posC, vh->point());
                const double d = vec_dot(u, normalA);
                if (d >= -eps) { // should be strictly negative
                    ++bad_B;
                }
                if (d > max_dot_B) {
                    max_dot_B = d;
                    max_dot_B_vidx = vh->info().metadata.id.legacy_value();
                }
            }

            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-A]   cycleA boundary halfspace: bad=" << bad_A << "/"
                        << cycleA.boundary_verts.size() << ", min_dot=" << min_dot_A
                        << " at delv=" << min_dot_A_vidx;
            });
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-A]   cycleB boundary halfspace: bad=" << bad_B << "/"
                        << cycleB.boundary_verts.size() << ", max_dot=" << max_dot_B
                        << " at delv=" << max_dot_B_vidx;
            });
        }
    }

    const Point center = v0->point();

    // Try simple reflection through center (PositionMultiIsov.txt:
    // find_vertex_positions_separating_cycles)
    const Point vposB2 = reflect_through_center(center, vposA);
    const Point vposA2 = reflect_through_center(center, vposB);
    const bool sepB = bisecting_plane_separates_cycle_boundaries(cycleA, cycleB, vposA, vposB2);
    const bool sepA = bisecting_plane_separates_cycle_boundaries(cycleA, cycleB, vposA2, vposB);

    if (trace) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-A]   reflect-B: bisect-plane-after=" << (sepB ? "PASS" : "FAIL");
        });
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-A]   reflect-A: bisect-plane-after=" << (sepA ? "PASS" : "FAIL");
        });
    }

    // Prefer a reflection that makes the bisect-plane separation test pass, but do not
    // enforce it as a necessary condition (the in-code self-intersection check is the
    // ground truth acceptance test).
    if (sepB || !sepA) {
        new_vposB = vposB2;
    } else {
        new_vposA = vposA2;
    }

    return true;
}

// ============================================================================
// Multi-cycle resolution
// ============================================================================

static ResolutionResult try_resolve_multicycle_by_cycle_separation_tests(
    const CycleTopology &topology, Vertex_handle v, std::vector<Point> &cycle_isovertices,
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
    std::vector<Point> *geometric_attempt_positions_out, bool use_sep_dir,
    const StrictTetPreservationContext &strict_context, const std::size_t maximum_pairwise_passes,
    vdc::DiagnosticSink *debug_sink, CycleResolutionObserver *observer) {
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const int num_cycles = cycles == nullptr ? 0 : static_cast<int>(cycles->size());
    if (num_cycles < 2 || static_cast<int>(cycle_isovertices.size()) < 2) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    std::vector<Point> baseline_positions = cycle_isovertices;
    if (apply_dihedral_orientation_gate_to_positions(dt, topology, cell_by_index, v,
                                                     baseline_positions, strict_context, debug_sink,
                                                     observer) > 0) {
        cycle_isovertices = baseline_positions;
    }

    std::vector<CycleBoundaryInfo> cycle_data;
    cycle_data.reserve(static_cast<size_t>(num_cycles));
    for (int c = 0; c < num_cycles; ++c) {
        cycle_data.push_back(gather_cycle_boundary_info(
            dt, cell_by_index, v, (*cycles)[static_cast<std::size_t>(c)].facets));
    }

    // PositionMultiIsov(A) is intentionally restrictive (diametric reflections only).
    // For 2-cycle vertices, try both reflection directions and pick the one that actually
    // resolves (or strictly reduces) the local self-intersection count (tie-break by minimal
    // movement).
    if (num_cycles == 2) {
        const bool trace =
            observer != nullptr && observer->traces_vertex(v->info().metadata.id.legacy_value());
        const Point center = v->point();

        struct CandidateA2 {
            std::vector<Point> positions;
            const char *label = nullptr;
            double move2 = 0.0;
            int intersections = std::numeric_limits<int>::max();
        };

        std::vector<CandidateA2> candidates;
        if (use_sep_dir) {
            // One directional candidate per cycle.
            candidates.reserve(2);
        } else {
            // Legacy reflection mode for 2-cycle vertices.
            candidates.reserve(6);
        }

        const Point vpos0 = baseline_positions[0];
        const Point vpos1 = baseline_positions[1];

        auto consider_positions = [&](const char *label, std::vector<Point> positions) {
            CandidateA2 cand;
            cand.positions = std::move(positions);
            (void)apply_dihedral_orientation_gate_to_positions(dt, topology, cell_by_index, v,
                                                               cand.positions, strict_context,
                                                               debug_sink, observer);
            cand.label = label;
            cand.move2 = 0.0;
            for (size_t i = 0; i < cand.positions.size() && i < baseline_positions.size(); ++i) {
                cand.move2 += squared_distance(cand.positions[i], baseline_positions[i]);
            }
            candidates.push_back(std::move(cand));
        };

        auto add_reflection_candidates = [&]() {
            // reflect-B: move cycle1 to the diametric position of cycle0
            {
                std::vector<Point> cand = baseline_positions;
                cand[1] = reflect_through_center(center, vpos0);
                consider_positions("reflect_B", std::move(cand));
            }
            // reflect-A: move cycle0 to the diametric position of cycle1
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, vpos1);
                consider_positions("reflect_A", std::move(cand));
            }

            // Also try self reflections (still diametric through the Delaunay site).
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, vpos0);
                consider_positions("reflect_self0", std::move(cand));
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[1] = reflect_through_center(center, vpos1);
                consider_positions("reflect_self1", std::move(cand));
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, vpos0);
                cand[1] = reflect_through_center(center, vpos1);
                consider_positions("reflect_self_both", std::move(cand));
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, vpos1);
                cand[1] = reflect_through_center(center, vpos0);
                consider_positions("reflect_cross_both", std::move(cand));
            }
        };

        auto add_sep_dir_candidates = [&]() {
            struct SepCycleState {
                bool has_foldover_edge = false;
                CycleFoldoverEdgeInfo foldover;
                bool has_sep_dir = false;
                float sep_dir[3] = {0, 0, 0};
            };

            std::array<SepCycleState, 2> st;
            int fold_candidates0 = 0;
            int fold_candidates1 = 0;
            st[0].foldover = detect_cycle_crossover_edge_direction(
                v, (*cycles)[0].facets, cell_by_index, dt, &fold_candidates0);
            st[1].foldover = detect_cycle_crossover_edge_direction(
                v, (*cycles)[1].facets, cell_by_index, dt, &fold_candidates1);
            st[0].has_foldover_edge = st[0].foldover.found;
            st[1].has_foldover_edge = st[1].foldover.found;

            if (!st[0].has_foldover_edge) {
                st[0].has_sep_dir = compute_cycle_separating_direction(
                    topology, v, (*cycles)[0].facets, cell_by_index, dt, 0, st[0].sep_dir, "",
                    debug_sink, observer);
            }
            if (!st[1].has_foldover_edge) {
                st[1].has_sep_dir = compute_cycle_separating_direction(
                    topology, v, (*cycles)[1].facets, cell_by_index, dt, 1, st[1].sep_dir, "",
                    debug_sink, observer);
            }

            // Keep the same per-cycle radius convention as existing sep-dir candidates.
            const double r0 = std::sqrt(squared_distance(center, vpos0));
            const double r1 = std::sqrt(squared_distance(center, vpos1));

            auto move_in_dir = [&center](const float dir[3], double r) -> Point {
                return Point(center.x() + r * dir[0], center.y() + r * dir[1],
                             center.z() + r * dir[2]);
            };
            auto move_in_vec = [&center](const Vector3 &dir, double r) -> Point {
                return Point(center.x() + r * dir.x(), center.y() + r * dir.y(),
                             center.z() + r * dir.z());
            };

            const int fold_count = static_cast<int>(st[0].has_foldover_edge) +
                                   static_cast<int>(st[1].has_foldover_edge);

            if (trace) {
                vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                    message << "[DEL-SELFI-A2] v=" << v->info().metadata.id.legacy_value()
                            << " sep_dir_precheck: c0 foldover="
                            << (st[0].has_foldover_edge ? "yes" : "no")
                            << " candidates_ge4=" << fold_candidates0
                            << " has_sep_dir=" << (st[0].has_sep_dir ? "yes" : "no")
                            << " | c1 foldover=" << (st[1].has_foldover_edge ? "yes" : "no")
                            << " candidates_ge4=" << fold_candidates1
                            << " has_sep_dir=" << (st[1].has_sep_dir ? "yes" : "no")
                            << " | fold_count=" << fold_count;
                });
            }

            if (fold_count == 2) {
                // Both cycles have foldover edges: move both along their own shared-edge
                // directions.
                std::vector<Point> cand = baseline_positions;
                cand[0] = move_in_vec(st[0].foldover.unit_dir, r0);
                cand[1] = move_in_vec(st[1].foldover.unit_dir, r1);
                consider_positions("foldover_both_edges", std::move(cand));
                return;
            }

            if (fold_count == 1) {
                // Exactly one foldover cycle: keep it at DelV center, move the other by sep-dir.
                const std::size_t fold_index = st[0].has_foldover_edge ? 0U : 1U;
                const std::size_t other_index = 1U - fold_index;
                if (st[other_index].has_sep_dir) {
                    std::vector<Point> cand = baseline_positions;
                    cand[fold_index] = center;
                    const double r = (other_index == 0U) ? r0 : r1;
                    cand[other_index] = move_in_dir(st[other_index].sep_dir, r);
                    consider_positions("foldover_one_keep_center_sep_other", std::move(cand));
                }
                return;
            }

            // No crossover edges detected: standard sep-dir candidates.
            if (st[0].has_sep_dir) {
                std::vector<Point> cand = baseline_positions;
                cand[0] = move_in_dir(st[0].sep_dir, r0);
                consider_positions("sep_dir0", std::move(cand));
            }
            if (st[1].has_sep_dir) {
                std::vector<Point> cand = baseline_positions;
                cand[1] = move_in_dir(st[1].sep_dir, r1);
                consider_positions("sep_dir1", std::move(cand));
            }
        };

        // ====================================================================
        // Candidate generation
        // ====================================================================
        if (use_sep_dir) {
            add_sep_dir_candidates();
        } else {
            add_reflection_candidates();
        }

        const int baseline_intersections = vdc::cycles::count_self_intersection_pairs(
            v, baseline_positions, dt, topology, cell_by_index);
        if (trace) {
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-A2] v=" << v->info().metadata.id.legacy_value()
                        << " baseline intersections=" << baseline_intersections;
            });
        }

        CandidateA2 *best_resolved = nullptr;
        CandidateA2 *best_improved = nullptr;
        CandidateA2 *best_any = nullptr;

        auto evaluate_candidate = [&](CandidateA2 &cand) {
            const bool bisect_ok = bisecting_plane_separates_cycle_boundaries(
                cycle_data[0], cycle_data[1], cand.positions[0], cand.positions[1]);
            cand.intersections = vdc::cycles::count_self_intersection_pairs(
                v, cand.positions, dt, topology, cell_by_index);
            const bool resolved = (cand.intersections == 0);
            const bool improved = (!resolved) && (baseline_intersections > 0) &&
                                  (cand.intersections < baseline_intersections);
            if (trace) {
                vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                    message << "[DEL-SELFI-A2] v=" << v->info().metadata.id.legacy_value() << " "
                            << cand.label
                            << ": bisect-plane-after=" << (bisect_ok ? "PASS" : "FAIL")
                            << " intersections=" << cand.intersections << "/"
                            << baseline_intersections << " "
                            << (resolved ? "RESOLVED" : (improved ? "IMPROVED" : "NO_IMPROVEMENT"))
                            << " move2=" << cand.move2;
                });
            }
            if (!best_any || cand.intersections < best_any->intersections ||
                (cand.intersections == best_any->intersections && cand.move2 < best_any->move2)) {
                best_any = &cand;
            }
            if (resolved) {
                if (!best_resolved || cand.move2 < best_resolved->move2) {
                    best_resolved = &cand;
                }
                return;
            }
            if (improved) {
                if (!best_improved || cand.intersections < best_improved->intersections ||
                    (cand.intersections == best_improved->intersections &&
                     cand.move2 < best_improved->move2)) {
                    best_improved = &cand;
                }
            }
        };

        for (auto &cand : candidates) {
            evaluate_candidate(cand);
        }

        if (best_resolved) {
            cycle_isovertices = best_resolved->positions;
            if (geometric_attempt_positions_out) {
                *geometric_attempt_positions_out = best_resolved->positions;
            }
            return {ResolutionStatus::RESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
        }

        if (best_improved) {
            cycle_isovertices = best_improved->positions;
            if (geometric_attempt_positions_out) {
                *geometric_attempt_positions_out = best_improved->positions;
            }
            return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
        }

        if (geometric_attempt_positions_out) {
            if (best_any) {
                *geometric_attempt_positions_out = best_any->positions;
            } else {
                *geometric_attempt_positions_out = baseline_positions;
            }
        }

        cycle_isovertices = baseline_positions;
        return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
    }

    bool any_changed = false;
    const double change_eps2 = 1e-6;
    for (std::size_t pass = 0; pass < maximum_pairwise_passes; ++pass) {
        bool pass_changed = false;

        for (int a = 0; a < num_cycles; ++a) {
            for (int b = a + 1; b < num_cycles; ++b) {
                Point newA = cycle_isovertices[static_cast<size_t>(a)];
                Point newB = cycle_isovertices[static_cast<size_t>(b)];

                if (!try_separate_cycle_pair_positions_A(v, cycle_data[static_cast<size_t>(a)],
                                                         cycle_data[static_cast<size_t>(b)], a, b,
                                                         cycle_isovertices[static_cast<size_t>(a)],
                                                         cycle_isovertices[static_cast<size_t>(b)],
                                                         newA, newB, debug_sink, observer)) {
                    continue;
                }

                (void)apply_dihedral_orientation_gate_to_cycle_position(dt, topology, cell_by_index,
                                                                        v, a, newA, strict_context);
                (void)apply_dihedral_orientation_gate_to_cycle_position(dt, topology, cell_by_index,
                                                                        v, b, newB, strict_context);

                if (squared_distance(newA, cycle_isovertices[static_cast<size_t>(a)]) >
                    change_eps2) {
                    cycle_isovertices[static_cast<size_t>(a)] = newA;
                    pass_changed = true;
                }
                if (squared_distance(newB, cycle_isovertices[static_cast<size_t>(b)]) >
                    change_eps2) {
                    cycle_isovertices[static_cast<size_t>(b)] = newB;
                    pass_changed = true;
                }
            }
        }

        if (pass_changed) {
            any_changed = true;
        } else {
            break;
        }
    }

    // Validation: accept if this resolves all local self-intersections.
    if (!vdc::cycles::check_self_intersection(v, cycle_isovertices, dt, topology, cell_by_index,
                                              true, debug_sink, observer)) {
        if (geometric_attempt_positions_out) {
            *geometric_attempt_positions_out = cycle_isovertices;
        }
        if (!any_changed) {
            return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
        }
        return {ResolutionStatus::RESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
    }

    // If pairwise reflections don't fully resolve, also try per-cycle reflection candidates
    // (still diametric through the Delaunay site) and keep a candidate that resolves or strictly
    // reduces the number of local self-intersection pairs.
    const bool trace =
        observer != nullptr && observer->traces_vertex(v->info().metadata.id.legacy_value());
    const Point center = v->point();

    struct CandidateAN {
        std::vector<Point> positions;
        std::string label;
        double move2 = 0.0;
        int intersections = std::numeric_limits<int>::max();
    };

    const int baseline_intersections = vdc::cycles::count_self_intersection_pairs(
        v, baseline_positions, dt, topology, cell_by_index);
    if (trace) {
        vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-A] v=" << v->info().metadata.id.legacy_value()
                    << " baseline intersections=" << baseline_intersections;
        });
    }

    auto compute_move2 = [&](const std::vector<Point> &pos) -> double {
        double move2 = 0.0;
        const size_t n = std::min(pos.size(), baseline_positions.size());
        for (size_t i = 0; i < n; ++i) {
            move2 += squared_distance(pos[i], baseline_positions[i]);
        }
        return move2;
    };

    const size_t n_cycles = static_cast<size_t>(num_cycles);
    const size_t cross_count = (num_cycles > 1) ? (n_cycles * (n_cycles - 1)) : 0;

    std::vector<CandidateAN> candidates;
    candidates.reserve(1 + 3 * n_cycles + cross_count);

    // Candidate 0: the current pairwise-pass result.
    {
        CandidateAN cand;
        cand.positions = cycle_isovertices;
        cand.label = "pairwise_attempt";
        cand.move2 = compute_move2(cand.positions);
        candidates.push_back(std::move(cand));
    }

    // Candidates: move one cycle to the Delaunay site or halfway toward it.
    for (int c = 0; c < num_cycles; ++c) {
        {
            CandidateAN cand;
            cand.positions = baseline_positions;
            cand.positions[static_cast<size_t>(c)] = center;
            std::ostringstream label;
            label << "center_cycle" << c;
            cand.label = label.str();
            cand.move2 = compute_move2(cand.positions);
            candidates.push_back(std::move(cand));
        }
        {
            CandidateAN cand;
            cand.positions = baseline_positions;
            const Point p0 = baseline_positions[static_cast<size_t>(c)];
            cand.positions[static_cast<size_t>(c)] =
                Point(0.5 * (center.x() + p0.x()), 0.5 * (center.y() + p0.y()),
                      0.5 * (center.z() + p0.z()));
            std::ostringstream label;
            label << "shrink_half_cycle" << c;
            cand.label = label.str();
            cand.move2 = compute_move2(cand.positions);
            candidates.push_back(std::move(cand));
        }
    }

    // Candidates: self-reflect each cycle individually from the baseline.
    for (int c = 0; c < num_cycles; ++c) {
        CandidateAN cand;
        cand.positions = baseline_positions;
        cand.positions[static_cast<size_t>(c)] =
            reflect_through_center(center, baseline_positions[static_cast<size_t>(c)]);
        std::ostringstream label;
        label << "reflect_cycle" << c;
        cand.label = label.str();
        cand.move2 = compute_move2(cand.positions);
        candidates.push_back(std::move(cand));
    }

    // Candidates: move one cycle to the diametric position of another cycle (baseline).
    for (int a = 0; a < num_cycles; ++a) {
        for (int b = 0; b < num_cycles; ++b) {
            if (a == b)
                continue;

            CandidateAN cand;
            cand.positions = baseline_positions;
            cand.positions[static_cast<size_t>(a)] =
                reflect_through_center(center, baseline_positions[static_cast<size_t>(b)]);
            std::ostringstream label;
            label << "reflect_cycle" << a << "_from" << b;
            cand.label = label.str();
            cand.move2 = compute_move2(cand.positions);
            candidates.push_back(std::move(cand));
        }
    }

    CandidateAN *best_resolved = nullptr;
    CandidateAN *best_improved = nullptr;
    CandidateAN *best_any = nullptr;
    for (auto &cand : candidates) {
        (void)apply_dihedral_orientation_gate_to_positions(
            dt, topology, cell_by_index, v, cand.positions, strict_context, debug_sink, observer);
        cand.move2 = compute_move2(cand.positions);
        cand.intersections = vdc::cycles::count_self_intersection_pairs(v, cand.positions, dt,
                                                                        topology, cell_by_index);
        const bool resolved = (cand.intersections == 0);
        const bool improved = (!resolved) && (baseline_intersections > 0) &&
                              (cand.intersections < baseline_intersections);
        if (trace) {
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-A] v=" << v->info().metadata.id.legacy_value() << " "
                        << cand.label << ": intersections=" << cand.intersections << "/"
                        << baseline_intersections << " "
                        << (resolved ? "RESOLVED" : (improved ? "IMPROVED" : "NO_IMPROVEMENT"))
                        << " move2=" << cand.move2;
            });
        }
        if (!best_any || cand.intersections < best_any->intersections ||
            (cand.intersections == best_any->intersections && cand.move2 < best_any->move2)) {
            best_any = &cand;
        }
        if (resolved) {
            if (!best_resolved || cand.move2 < best_resolved->move2) {
                best_resolved = &cand;
            }
            continue;
        }
        if (improved) {
            if (!best_improved || cand.intersections < best_improved->intersections ||
                (cand.intersections == best_improved->intersections &&
                 cand.move2 < best_improved->move2)) {
                best_improved = &cand;
            }
        }
    }

    if (best_resolved) {
        cycle_isovertices = best_resolved->positions;
        if (geometric_attempt_positions_out) {
            *geometric_attempt_positions_out = best_resolved->positions;
        }
        return {ResolutionStatus::RESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
    }

    if (best_improved) {
        cycle_isovertices = best_improved->positions;
        if (geometric_attempt_positions_out) {
            *geometric_attempt_positions_out = best_improved->positions;
        }
        return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
    }

    if (geometric_attempt_positions_out) {
        if (best_any) {
            *geometric_attempt_positions_out = best_any->positions;
        } else {
            *geometric_attempt_positions_out = cycle_isovertices;
        }
    }

    cycle_isovertices = baseline_positions;
    return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};

    if (geometric_attempt_positions_out) {
        *geometric_attempt_positions_out = cycle_isovertices;
    }

    cycle_isovertices = baseline_positions;
    return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
}

ResolutionResult try_resolve_multicycle_by_cycle_separation_tests(
    const CycleTopology &topology, Vertex_handle v, std::vector<Point> &cycle_isovertices,
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
    std::vector<Point> *geometric_attempt_positions_out, bool use_sep_dir,
    vdc::DiagnosticSink *debug_sink, CycleResolutionObserver *observer) {
    StrictTetPreservationContext relaxed_context;
    return try_resolve_multicycle_by_cycle_separation_tests(
        topology, v, cycle_isovertices, dt, cell_by_index, geometric_attempt_positions_out,
        use_sep_dir, relaxed_context, 6, debug_sink, observer);
}

static bool multicycle_is_definitely_separated_by_bisecting_planes(
    const CycleTopology &topology, Vertex_handle v, const std::vector<Point> &cycle_isovertices,
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index) {
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const int num_cycles = cycles == nullptr ? 0 : static_cast<int>(cycles->size());
    if (num_cycles < 2 || static_cast<int>(cycle_isovertices.size()) < 2) {
        return true;
    }

    // Within-cycle self-intersections are only possible if a cycle fan has >= 4 triangles.
    for (int c = 0; c < num_cycles; ++c) {
        if ((*cycles)[static_cast<size_t>(c)].facets.size() >= 4) {
            return false;
        }
    }

    std::vector<CycleBoundaryInfo> cycle_data;
    cycle_data.reserve(static_cast<size_t>(num_cycles));
    for (int c = 0; c < num_cycles; ++c) {
        cycle_data.push_back(gather_cycle_boundary_info(
            dt, cell_by_index, v, (*cycles)[static_cast<std::size_t>(c)].facets));
    }

    for (int a = 0; a < num_cycles; ++a) {
        for (int b = a + 1; b < num_cycles; ++b) {
            if (!bisecting_plane_separates_cycle_boundaries(
                    cycle_data[static_cast<size_t>(a)], cycle_data[static_cast<size_t>(b)],
                    cycle_isovertices[static_cast<size_t>(a)],
                    cycle_isovertices[static_cast<size_t>(b)])) {
                return false;
            }
        }
    }

    return true;
}

static ResolutionResult try_resolve_cycle_fan_foldover_at_vertex_cycle(
    const CycleTopology &topology, Vertex_handle v, int cycle_idx,
    std::vector<Point> &cycle_isovertices, const Delaunay &dt,
    const std::vector<Cell_handle> &cell_by_index, double foldover_sphere_radius,
    const StrictTetPreservationContext &strict_context, vdc::DiagnosticSink *debug_sink,
    CycleResolutionObserver *observer);

static ResolutionResult resolve_multicycle_self_intersection_at_vertex(
    const CycleTopology &topology, Vertex_handle v, std::vector<Point> &cycle_isovertices,
    const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
    const CycleIsovertexOptions &options, double foldover_sphere_radius,
    const StrictTetPreservationContext &strict_context, CycleResolutionObserver *observer) {
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const int num_cycles = cycles == nullptr ? 0 : static_cast<int>(cycles->size());
    if (num_cycles < 2) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }
    const bool trace =
        observer != nullptr && observer->traces_vertex(v->info().metadata.id.legacy_value());

    // Cheap sufficient-condition filter: if all cycles are separated by bisecting planes and
    // each cycle fan is too small to self-intersect internally, skip expensive triangle tests.
    if (multicycle_is_definitely_separated_by_bisecting_planes(topology, v, cycle_isovertices, dt,
                                                               cell_by_index)) {
        if (trace) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE] Vertex " << v->info().metadata.id.legacy_value()
                        << ": skipped (bisect-plane sufficient condition).";
            });
        }
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    if (!vdc::cycles::check_self_intersection(v, cycle_isovertices, dt, topology, cell_by_index,
                                              true, options.debug_sink, observer)) {
        if (trace) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE] Vertex " << v->info().metadata.id.legacy_value()
                        << ": no self-intersection detected.";
            });
        }
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    const std::vector<Point> baseline_positions = cycle_isovertices;
    const auto witness = vdc::cycles::find_self_intersection_witness(v, baseline_positions, dt,
                                                                     topology, cell_by_index);
    if (trace) {
        vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-TRACE] Vertex " << v->info().metadata.id.legacy_value()
                    << ": detected self-intersection (cycles=" << num_cycles << ").";
        });
        for (int c = 0; c < num_cycles; ++c) {
            const Point &p = baseline_positions[static_cast<size_t>(c)];
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE]   baseline[" << c << "]=(" << p.x() << ", " << p.y()
                        << ", " << p.z() << ")";
            });
        }
        if (witness) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE]   witness: cycle(" << witness->cycle0 << ","
                        << witness->cycle1 << ") tri(" << witness->tri0 << "," << witness->tri1
                        << ")";
            });
        }
    }
    if (observer != nullptr) {
        observer->record_selfi_cycle_metadata(dt, topology, v, cell_by_index);
        observer->record_selfi_stage(dt, topology, v, baseline_positions, cell_by_index,
                                     "baseline");
    }

    // If the first detected witness is within a single cycle, treat this as a fan foldover
    // and attempt a deterministic, direction-based correction *before* running the between-cycle
    // separation logic. This targets cases where the multi-cycle separation candidates are
    // irrelevant (the self-intersection is entirely within one cycle's triangle fan).
    //
    // Note: The foldover resolver may still return UNRESOLVED if the vertex also has between-cycle
    // intersections (or if the deterministic move cannot eliminate the within-cycle foldover).
    // In that case we continue into the standard separation resolver using the updated positions.
    if (options.foldover && witness && witness->cycle0 == witness->cycle1) {
        const int fold_cycle = witness->cycle0;
        if (trace) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE] Vertex " << v->info().metadata.id.legacy_value()
                        << ": within-cycle witness in cycle " << fold_cycle
                        << " -> attempting deterministic fan foldover resolution.";
            });
        }

        const ResolutionResult foldover_result = try_resolve_cycle_fan_foldover_at_vertex_cycle(
            topology, v, fold_cycle, cycle_isovertices, dt, cell_by_index, foldover_sphere_radius,
            strict_context, options.debug_sink, observer);
        if (foldover_result.status == ResolutionStatus::RESOLVED) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI] Vertex " << v->info().metadata.id.legacy_value()
                        << " resolved by deterministic fan foldover (cycles=" << num_cycles << ").";
            });
            if (observer != nullptr) {
                observer->record_selfi_stage(dt, topology, v, cycle_isovertices, cell_by_index,
                                             "fan");
            }
            return foldover_result;
        }
        if (foldover_result.status == ResolutionStatus::UNRESOLVED) {
            if (observer != nullptr) {
                observer->record_selfi_stage(dt, topology, v, cycle_isovertices, cell_by_index,
                                             "fan");
            }
        }
    }

    std::vector<Point> geometric_attempt_positions;
    const ResolutionResult separation_result = try_resolve_multicycle_by_cycle_separation_tests(
        topology, v, cycle_isovertices, dt, cell_by_index, &geometric_attempt_positions,
        options.use_sep_dir, strict_context, options.maximum_pairwise_passes, options.debug_sink,
        observer);
    if (separation_result.status == ResolutionStatus::RESOLVED) {
        vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI] Vertex " << v->info().metadata.id.legacy_value()
                    << " resolved by geometric separation (cycles=" << num_cycles << ").";
        });
        if (trace) {
            for (int c = 0; c < num_cycles; ++c) {
                const Point &p = cycle_isovertices[static_cast<size_t>(c)];
                vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                    message << "[DEL-SELFI-TRACE]   geometric[" << c << "]=(" << p.x() << ", "
                            << p.y() << ", " << p.z() << ")";
                });
            }
            if (const auto w = vdc::cycles::find_self_intersection_witness(
                    v, cycle_isovertices, dt, topology, cell_by_index)) {
                vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                    message << "[DEL-SELFI-TRACE]   geometric witness: cycle(" << w->cycle0 << ","
                            << w->cycle1 << ") tri(" << w->tri0 << "," << w->tri1 << ")";
                });
            }
        }
        if (observer != nullptr) {
            observer->record_selfi_stage(dt, topology, v, cycle_isovertices, cell_by_index, "A");
        }
        return separation_result;
    }
    if (trace) {
        vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI-TRACE] Vertex " << v->info().metadata.id.legacy_value()
                    << ": geometric separation failed.";
        });
        if (const auto w = vdc::cycles::find_self_intersection_witness(v, cycle_isovertices, dt,
                                                                       topology, cell_by_index)) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE]   geometric witness: cycle(" << w->cycle0 << ","
                        << w->cycle1 << ") tri(" << w->tri0 << "," << w->tri1 << ")";
            });
        }
    }
    if (observer != nullptr) {
        observer->record_selfi_stage(dt, topology, v, cycle_isovertices, cell_by_index, "A");
    }

    if (trace || (observer != nullptr && observer->logs_unresolved_vertices())) {
        vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
            message << "[DEL-SELFI] Vertex " << v->info().metadata.id.legacy_value()
                    << " unresolved by A-separation (cycles=" << num_cycles << ").";
        });
    }

    // -multi_isov_trace: dump the first time this vertex fails locally
    // (per-run, not per-pass) into <trace_dir>/local/.
    if (separation_result.status == ResolutionStatus::UNRESOLVED && observer != nullptr) {
        observer->record_local_unresolved_trace(v, baseline_positions, geometric_attempt_positions,
                                                dt, topology, cell_by_index);
    }

    return separation_result;
}

// ============================================================================
// Helper: Update statistics based on resolution result
// ============================================================================

/**
 * @brief Updates statistics counters based on a self-intersection resolution result.
 *
 * This helper consolidates the repetitive switch logic for updating stats
 * after each resolution attempt.
 *
 * @param result The resolution result from resolution attempts.
 * @param stats [in/out] Statistics to update.
 * @param any_changed [out] Set to true if resolution changed isovertices.
 * @param pass_detected [out] Incremented if self-intersection was detected.
 * @param pass_resolved [out] Incremented if successfully resolved.
 * @param pass_unresolved [out] Incremented if resolution failed.
 */
static void update_resolution_stats(const ResolutionResult &result,
                                    IsovertexComputationStats &stats, bool &any_changed,
                                    int &pass_detected, int &pass_resolved, int &pass_unresolved) {
    const ResolutionStatus status = result.status;

    if (status != ResolutionStatus::NOT_NEEDED) {
        pass_detected++;
    }

    switch (status) {
    case ResolutionStatus::NOT_NEEDED:
        break;
    case ResolutionStatus::RESOLVED:
        any_changed = true;
        pass_resolved++;
        if (result.strategy == ResolutionStrategy::GEOMETRIC_SEPARATION) {
            stats.strat_geometric_separation++;
        }
        break;
    case ResolutionStatus::UNRESOLVED:
        stats.had_unresolved = true;
        pass_unresolved++;
        stats.self_intersection_unresolved++;
        break;
    }
}

// ============================================================================
// Sub-routine: Resolve self-intersections on multi-cycle vertices
// ============================================================================

/**
 * @brief Collect boundary vertices around multi-cycle cycles.
 *
 * Motivation:
 * - Stage 2 primarily targets multi-cycle vertices. However, we have observed global mesh
 *   self-intersections that originate from *single-cycle* triangle fans adjacent to a
 *   multi-cycle vertex (a small multi-cycle cycle can "poke into" a neighboring fan
 *   without triggering a local multi-cycle self-intersection at the multi-cycle vertex).
 * - Scanning all single-cycle vertices for foldovers is expensive. Instead, we collect a
 *   targeted set of boundary vertices adjacent to multi-cycle cycles and only
 *   attempt foldover correction there when `options.foldover` is enabled.
 *
 * This keeps overhead low while covering the aneurysm foldover pattern:
 * the problematic single-cycle fan is consistently adjacent to a small multi-cycle cycle.
 */
static std::vector<Vertex_handle> collect_foldover_boundary_vertices_around_multicycles(
    const Delaunay &dt, const CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index,
    const std::vector<Vertex_handle> &multi_cycle_vertices) {
    std::vector<Vertex_handle> out;
    out.reserve(1024);

    std::unordered_set<int> seen;
    seen.reserve(2048);

    for (Vertex_handle mh : multi_cycle_vertices) {
        if (mh == Vertex_handle()) {
            continue;
        }
        if (!mh->info().active || mh->info().is_dummy()) {
            continue;
        }
        const auto *mcycles = topology.cycles(mh->info().metadata.id);
        if (mcycles == nullptr || mcycles->size() < 2) {
            continue;
        }

        for (int mc = 0; mc < static_cast<int>(mcycles->size()); ++mc) {
            const auto &facets = (*mcycles)[static_cast<size_t>(mc)].facets;
            if (facets.empty()) {
                continue;
            }

            const CycleBoundaryInfo boundary =
                gather_cycle_boundary_info(dt, cell_by_index, mh, facets);
            for (Vertex_handle bh : boundary.boundary_verts) {
                if (bh == Vertex_handle()) {
                    continue;
                }
                if (!bh->info().active || bh->info().is_dummy()) {
                    continue;
                }
                const int idx = bh->info().metadata.id.legacy_value();
                if (seen.insert(idx).second) {
                    out.push_back(bh);
                }
            }
        }
    }

    return out;
}

std::size_t resolve_multicycle_self_intersections(
    Delaunay &dt, const CycleTopology &topology, const std::vector<Cell_handle> &cell_by_index,
    const std::vector<Vertex_handle> &multi_cycle_vertices, IsovertexComputationStats &stats,
    const CycleIsovertexOptions &options, double foldover_sphere_radius,
    const StrictTetPreservationContext &strict_context, CycleResolutionObserver *observer) {
    // Targeted set of boundary vertices where we also allow foldover resolution
    // (these are often single-cycle culprits for global selfI).
    const std::vector<Vertex_handle> foldover_boundary_vertices =
        options.foldover ? collect_foldover_boundary_vertices_around_multicycles(
                               dt, topology, cell_by_index, multi_cycle_vertices)
                         : std::vector<Vertex_handle>();

    // Run multiple stabilization passes to handle cascading conflicts.
    // Changing one multi-cycle vertex may introduce a new conflict at another.
    std::size_t executed_passes = 0;

    for (std::size_t pass = 0; pass < options.maximum_stabilization_passes; ++pass) {
        ++executed_passes;
        bool any_changed = false;
        int multicycle_detected = 0;
        int multicycle_resolved = 0;
        int multicycle_unresolved = 0;
        int boundary_foldover_detected = 0;
        int boundary_foldover_resolved = 0;
        int boundary_foldover_unresolved = 0;

        // Process each multi-cycle vertex for self-intersection.
        for (Vertex_handle vh : multi_cycle_vertices) {
            if (!vh->info().active)
                continue;
            if (vh->info().is_dummy())
                continue;
            const auto *cycles = topology.cycles(vh->info().metadata.id);
            if (cycles == nullptr || cycles->size() < 2)
                continue;

            auto &isovertices = vh->info().cycle_isovertices;
            const std::vector<Point> isovertices_before = isovertices;

            const ResolutionResult result = resolve_multicycle_self_intersection_at_vertex(
                topology, vh, isovertices, dt, cell_by_index, options, foldover_sphere_radius,
                strict_context, observer);

            update_resolution_stats(result, stats, any_changed, multicycle_detected,
                                    multicycle_resolved, multicycle_unresolved);

            // Even if we couldn't fully resolve, keep stabilization passes going when
            // the vertex moved (partial improvement in A-only mode).
            {
                bool moved = false;
                if (isovertices_before.size() != isovertices.size()) {
                    moved = true;
                } else {
                    constexpr double eps2 = 1e-18;
                    for (size_t i = 0; i < isovertices.size(); ++i) {
                        if (squared_distance(isovertices_before[i], isovertices[i]) > eps2) {
                            moved = true;
                            break;
                        }
                    }
                }
                if (moved) {
                    any_changed = true;
                }
            }
        }

        const bool multicycle_changed = any_changed;
        if (observer != nullptr) {
            PassSummary summary;
            summary.present = true;
            summary.pass = static_cast<int>(pass + 1);
            summary.any_changed = multicycle_changed;
            summary.multicycle_detected = multicycle_detected;
            summary.multicycle_resolved = multicycle_resolved;
            summary.multicycle_unresolved = multicycle_unresolved;

            IsovertexComputationStats stage_statistics = stats;
            stage_statistics.self_intersection_detected += multicycle_detected;
            stage_statistics.self_intersection_resolved += multicycle_resolved;
            observer->write_stage(dt, topology, Stage::STAGE2_MULTICYCLE, stage_statistics,
                                  summary);
        }

        // --------------------------------------------------------------------
        // Foldover resolution on a targeted set of boundary vertices.
        // --------------------------------------------------------------------
        //
        // This extends Stage 2 beyond multi-cycle vertices *only when enabled*.
        // We focus on boundary vertices adjacent to multi-cycle cycles (any size).
        // This targets global self-intersections caused by single-cycle fan foldovers
        // near a multi-cycle site without scanning all single-cycle vertices.
        if (options.foldover && !foldover_boundary_vertices.empty()) {
            for (Vertex_handle vh : foldover_boundary_vertices) {
                if (vh == Vertex_handle()) {
                    continue;
                }
                if (!vh->info().active || vh->info().is_dummy()) {
                    continue;
                }

                // Only process single-cycle vertices here. Multi-cycle vertices are already handled
                // by the main Stage 2 loop above (including within-cycle witnesses).
                const auto *cycles = topology.cycles(vh->info().metadata.id);
                if (cycles == nullptr || cycles->size() != 1) {
                    continue;
                }
                if ((*cycles)[0].facets.size() < 4) {
                    continue;
                }

                auto &isovertices = vh->info().cycle_isovertices;
                if (isovertices.empty()) {
                    continue;
                }
                const std::vector<Point> isovertices_before = isovertices;

                const ResolutionResult result = try_resolve_cycle_fan_foldover_at_vertex_cycle(
                    topology, vh, /*cycle_idx=*/0, isovertices, dt, cell_by_index,
                    foldover_sphere_radius, strict_context, options.debug_sink, observer);

                update_resolution_stats(result, stats, any_changed, boundary_foldover_detected,
                                        boundary_foldover_resolved, boundary_foldover_unresolved);

                // Keep stabilization passes going if we moved any isovertex, even if the local
                // self-intersection was not fully resolved (UNRESOLVED). This mirrors the
                // multi-cycle loop.
                {
                    bool moved = false;
                    if (isovertices_before.size() != isovertices.size()) {
                        moved = true;
                    } else {
                        constexpr double eps2 = 1e-18;
                        for (size_t i = 0; i < isovertices.size(); ++i) {
                            if (squared_distance(isovertices_before[i], isovertices[i]) > eps2) {
                                moved = true;
                                break;
                            }
                        }
                    }
                    if (moved) {
                        any_changed = true;
                    }
                }
            }
        }

        const int pass_detected = multicycle_detected + boundary_foldover_detected;
        const int pass_resolved = multicycle_resolved + boundary_foldover_resolved;
        const int pass_unresolved = multicycle_unresolved + boundary_foldover_unresolved;

        // Accumulate pass statistics into overall stats.
        stats.self_intersection_detected += pass_detected;
        stats.self_intersection_resolved += pass_resolved;

        if (pass_detected > 0) {
            vdc::debug::emit_debug(options.debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI] Stage2 pass " << (pass + 1) << "/"
                        << options.maximum_stabilization_passes << ": detected=" << pass_detected
                        << ", resolved=" << pass_resolved << ", unresolved=" << pass_unresolved;
            });
        }

        if (observer != nullptr) {
            PassSummary summary;
            summary.present = true;
            summary.pass = static_cast<int>(pass + 1);
            summary.any_changed = any_changed;
            summary.multicycle_detected = multicycle_detected;
            summary.multicycle_resolved = multicycle_resolved;
            summary.multicycle_unresolved = multicycle_unresolved;
            summary.boundary_foldover_detected = boundary_foldover_detected;
            summary.boundary_foldover_resolved = boundary_foldover_resolved;
            summary.boundary_foldover_unresolved = boundary_foldover_unresolved;
            observer->write_stage(dt, topology, Stage::STAGE2_FOLDOVER, stats, summary);
        }

        // Early exit if no changes were made this pass.
        if (!any_changed) {
            break;
        }
    }
    if (observer != nullptr) {
        observer->finalize_multi_isov_trace(multi_cycle_vertices, dt, topology, cell_by_index);
    }

    return executed_passes;
}

// ============================================================================
// Sub-routine: Resolve within-cycle foldovers on suspect cycle fans
// ============================================================================

static bool cycle_fan_has_within_cycle_intersection(const Delaunay &dt,
                                                    const CycleTopology &topology, Vertex_handle v,
                                                    int cycle_idx, const Point &cycle_isovertex,
                                                    const std::vector<Cell_handle> &cell_by_index) {
    const auto tris = vdc::cycles::collect_cycle_triangles(dt, topology, v, cycle_idx,
                                                           cycle_isovertex, cell_by_index);
    if (tris.size() < 4) {
        return false;
    }
    for (size_t i = 0; i < tris.size(); ++i) {
        for (size_t j = i + 1; j < tris.size(); ++j) {
            if (vdc::geometry::triangles_have_nontrivial_intersection(tris[i], tris[j])) {
                return true;
            }
        }
    }
    return false;
}

static ResolutionResult try_resolve_cycle_fan_foldover_at_vertex_cycle(
    const CycleTopology &topology, Vertex_handle v, int cycle_idx,
    std::vector<Point> &cycle_isovertices, const Delaunay &dt,
    const std::vector<Cell_handle> &cell_by_index, double foldover_sphere_radius,
    const StrictTetPreservationContext &strict_context, vdc::DiagnosticSink *debug_sink,
    CycleResolutionObserver *observer) {
    const auto *cycles = topology.cycles(v->info().metadata.id);
    if (cycles == nullptr || cycle_idx < 0 || cycle_idx >= static_cast<int>(cycles->size())) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }
    if (cycle_idx >= static_cast<int>(cycle_isovertices.size())) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }
    if ((*cycles)[static_cast<size_t>(cycle_idx)].facets.size() < 4) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    const Point baseline_p = cycle_isovertices[static_cast<size_t>(cycle_idx)];

    // Collect the local fan once (used for both detection and candidate construction).
    const auto tris =
        vdc::cycles::collect_cycle_triangles(dt, topology, v, cycle_idx, baseline_p, cell_by_index);
    if (tris.size() < 4) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    bool has_within = false;
    for (size_t i = 0; i < tris.size() && !has_within; ++i) {
        for (size_t j = i + 1; j < tris.size(); ++j) {
            if (vdc::geometry::triangles_have_nontrivial_intersection(tris[i], tris[j])) {
                has_within = true;
                break;
            }
        }
    }

    if (!has_within) {
        return {ResolutionStatus::NOT_NEEDED, ResolutionStrategy::NONE};
    }

    // ------------------------------------------------------------------------
    // Deterministic foldover resolution (no candidate-set search)
    // ------------------------------------------------------------------------
    //
    // The failures we want to target here are "within-cycle triangle fan foldovers":
    // triangles incident to this cycle isovertex overlap in a non-trivial way
    // (often detected as a shared-vertex + opposite-edge penetration).
    //
    // The previous implementation tried a small menu of fixed candidate positions.
    // While deterministic, it was still a *search* over hand-picked candidates.
    //
    // This implementation is closer in spirit to `-use_sep_dir`:
    //  - compute a direction directly from local geometry,
    //  - take a single step along that direction (optionally trying the opposite sign),
    //  - and use `check_self_intersection()` as the acceptance test.
    //
    // This is intentionally conservative:
    //  - we only apply it when there is already a detected within-cycle intersection,
    //  - we only move one cycle isovertex at a time,
    //  - and we revert to baseline if the move does not eliminate the local self-intersection.
    const bool trace =
        observer != nullptr && observer->traces_vertex(v->info().metadata.id.legacy_value());
    const Point center = v->point();
    const std::vector<Point> baseline_positions = cycle_isovertices;

    // Direction derived from the fan.
    //
    // We keep this intentionally minimal:
    //   - primary: normalized sum of fan triangle normals,
    //   - fallback (only if the sum cancels / is degenerate): direction to the fan boundary
    //   centroid.
    //
    Vector3 sum_n(0, 0, 0);
    double sx = 0.0, sy = 0.0, sz = 0.0;
    int boundary_cnt = 0;
    double min_boundary_r2 = std::numeric_limits<double>::max();
    for (const auto &tri : tris) {
        const Vector3 n =
            vec_cross(Vector3(tri.vertex(0), tri.vertex(1)), Vector3(tri.vertex(0), tri.vertex(2)));
        if (n.squared_length() >= 1e-24) {
            sum_n = sum_n + n;
        }

        // In collect_cycle_triangles(), vertex(0) is the cycle isovertex, and vertices 1/2
        // are the boundary vertices (isovertices of neighboring Delaunay vertices).
        for (int k = 1; k < 3; ++k) {
            const Point q = tri.vertex(k);
            sx += q.x();
            sy += q.y();
            sz += q.z();
            ++boundary_cnt;
            min_boundary_r2 = std::min(min_boundary_r2, squared_distance(center, q));
        }
    }

    const double sum_n_len = vec_norm(sum_n);
    Vector3 dir(0, 0, 0);
    const char *dir_label = "fan_normal";
    if (sum_n_len > 1e-12) {
        dir = sum_n / sum_n_len;
    } else if (boundary_cnt > 0) {
        const Point centroid(sx / boundary_cnt, sy / boundary_cnt, sz / boundary_cnt);
        dir = vec_normalize_or(Vector3(center, centroid), Vector3(1, 0, 0));
        dir_label = "boundary_centroid_fallback";
    } else {
        // Extremely degenerate fan: fall back to a fixed axis to avoid "no direction".
        dir = Vector3(1, 0, 0);
        dir_label = "fixed_axis_fallback";
    }

    // Determine the local scale for step size.
    //
    // We intentionally keep the step schedule tiny (2 radii, 2 signs):
    // - Most aneurysm foldovers resolve with a small fraction of the boundary scale.
    // - A single global radius (foldover_sphere_radius) is too large in some cases and can fail
    //   the within-fan acceptance test.
    //
    // Local boundary scale: r_min = min ||q-center|| over all fan boundary vertices q.
    // If it is unavailable (degenerate), fall back to foldover_sphere_radius.
    double r_min = 0.0;
    if (min_boundary_r2 < std::numeric_limits<double>::max() && min_boundary_r2 > 1e-24) {
        r_min = std::sqrt(min_boundary_r2);
    } else if (foldover_sphere_radius > 1e-12) {
        r_min = foldover_sphere_radius;
    }
    if (r_min <= 1e-12) {
        cycle_isovertices = baseline_positions;
        return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
    }

    // Two deterministic radii (smallest-first).
    // This is the minimal schedule that still covers our aneurysm regression cases.
    const double r_small = 0.20 * r_min;
    const double r_large = 0.50 * r_min;

    // Choose a deterministic sign preference that is stable under tiny perturbations:
    // try to keep directions consistent with the current isovertex radial direction (if any).
    const Vector3 baseline_dir = Vector3(center, baseline_p);
    if (baseline_dir.squared_length() > 1e-24 && vec_dot(dir, baseline_dir) < 0.0) {
        dir = -dir;
    }

    auto try_candidate = [&](double sign, double r) -> std::optional<ResolutionResult> {
        Point cand(center.x() + sign * r * dir.x(), center.y() + sign * r * dir.y(),
                   center.z() + sign * r * dir.z());
        (void)apply_dihedral_orientation_gate_to_cycle_position(dt, topology, cell_by_index, v,
                                                                cycle_idx, cand, strict_context);
        const bool within_ok = !cycle_fan_has_within_cycle_intersection(dt, topology, v, cycle_idx,
                                                                        cand, cell_by_index);
        if (trace) {
            vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
                message << "[DEL-SELFI-FAN] v=" << v->info().metadata.id.legacy_value()
                        << " cycle=" << cycle_idx << " " << dir_label
                        << " sign=" << (sign > 0.0 ? "+" : "-") << " r=" << r
                        << ": within_ok=" << (within_ok ? "YES" : "NO") << " dir=(" << dir.x()
                        << "," << dir.y() << "," << dir.z() << ") baseline=(" << baseline_p.x()
                        << "," << baseline_p.y() << "," << baseline_p.z() << ")"
                        << " cand=(" << cand.x() << "," << cand.y() << "," << cand.z() << ")";
            });
        }
        if (!within_ok) {
            return std::nullopt;
        }

        cycle_isovertices = baseline_positions;
        cycle_isovertices[static_cast<size_t>(cycle_idx)] = cand;
        const bool all_ok = !vdc::cycles::check_self_intersection(
            v, cycle_isovertices, dt, topology, cell_by_index, true, debug_sink, observer);
        return ResolutionResult{all_ok ? ResolutionStatus::RESOLVED : ResolutionStatus::UNRESOLVED,
                                ResolutionStrategy::GEOMETRIC_SEPARATION};
    };

    // Minimal deterministic candidate list (4 tries):
    //   (1) +r_small, (2) -r_small, (3) +r_large, (4) -r_large
    for (double r : {r_small, r_large}) {
        if (r <= 1e-12) {
            continue;
        }
        if (auto res = try_candidate(+1.0, r)) {
            return *res;
        }
        if (auto res = try_candidate(-1.0, r)) {
            return *res;
        }
    }

    // No resolution: revert to baseline.
    cycle_isovertices = baseline_positions;
    return {ResolutionStatus::UNRESOLVED, ResolutionStrategy::GEOMETRIC_SEPARATION};
}

} // namespace vdc::cycles
