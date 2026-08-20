#include "vdc_debug.h"

#include "cycles/cycle_resolution.h"
#include "cycles/cycle_types.h"
#include "cycles/cycle_validation.h"
#include "geometry/triangle_intersection.h"
#include "processing/vdc_del_cycles.h"
#include "processing/vdc_del_isosurface.h"
#include "processing/vdc_func.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace vdc {

namespace {

std::string format_float_for_path(float v) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(6) << static_cast<double>(v);
    std::string s = ss.str();
    while (!s.empty() && s.back() == '0') {
        s.pop_back();
    }
    if (!s.empty() && s.back() == '.') {
        s.pop_back();
    }
    if (s.empty()) {
        s = "0";
    }
    return s;
}

std::string trace_config_tag(const vdc::debug::DumpOptions &options) {
    std::vector<std::string> parts;

    if (options.supersampling_requested) {
        parts.push_back("sup" + std::to_string(options.supersample_factor));
    }

    if (options.legacy_separation_enabled) {
        std::ostringstream ss;
        ss << "sep" << options.legacy_separation_splits << "_dist"
           << options.legacy_separation_distance;
        parts.push_back(ss.str());
    }

    if (!options.multiple_isovertices) {
        parts.push_back("single_isov");
    }
    if (options.site_placement == SitePlacement::IsoCrossingCentroid) {
        parts.push_back("delv_on_isov");
    } else if (options.site_placement == SitePlacement::HermiteQef) {
        parts.push_back("delv_on_hermite");
    }
    if (!options.cycle_repair_enabled) {
        parts.push_back("no_modcyc");
    }

    if (parts.empty()) {
        return "default";
    }

    std::ostringstream out;
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i > 0) {
            out << "_";
        }
        out << parts[i];
    }
    return out.str();
}

void json_write_string(std::ostream &out, const std::string &s) {
    out << '"';
    for (const char ch : s) {
        switch (ch) {
        case '\\':
            out << "\\\\";
            break;
        case '"':
            out << "\\\"";
            break;
        case '\n':
            out << "\\n";
            break;
        case '\r':
            out << "\\r";
            break;
        case '\t':
            out << "\\t";
            break;
        default:
            out << ch;
            break;
        }
    }
    out << '"';
}

void json_write_point(std::ostream &out, const Point &p) {
    out << "[" << p.x() << "," << p.y() << "," << p.z() << "]";
}

void json_write_int3(std::ostream &out, const int v[3]) {
    out << "[" << v[0] << "," << v[1] << "," << v[2] << "]";
}

void ensure_parent_dir_exists(const std::filesystem::path &path) {
    const std::filesystem::path parent = path.parent_path();
    if (parent.empty()) {
        return;
    }
    std::error_code ec;
    std::filesystem::create_directories(parent, ec);
}

bool cell_vertices_include_dummy(const Delaunay &dt, const Cell_handle &cell) {
    if (cell == Cell_handle() || dt.is_infinite(cell)) {
        return true;
    }
    for (int i = 0; i < 4; ++i) {
        Vertex_handle vh = cell->vertex(i);
        if (dt.is_infinite(vh) || vh->info().is_dummy()) {
            return true;
        }
    }
    return false;
}

template <typename CellPtrLike>
bool cell_ptr_like_vertices_include_dummy(const Delaunay &dt, const CellPtrLike &cell) {
    for (int i = 0; i < 4; ++i) {
        Vertex_handle vh = cell->vertex(i);
        if (dt.is_infinite(vh) || vh->info().is_dummy()) {
            return true;
        }
    }
    return false;
}

std::vector<Cell_handle> build_cell_index_vector_local(const Delaunay &dt) {
    std::vector<Cell_handle> cells(static_cast<size_t>(dt.number_of_finite_cells()));
    for (auto cit = dt.finite_cells_begin(); cit != dt.finite_cells_end(); ++cit) {
        const int idx = cit->info().metadata.id.legacy_value();
        if (idx >= 0 && static_cast<size_t>(idx) < cells.size()) {
            cells[static_cast<size_t>(idx)] = cit;
        }
    }
    return cells;
}

Cell_handle lookup_cell_local(const std::vector<Cell_handle> &cells, int idx) {
    if (idx < 0 || static_cast<size_t>(idx) >= cells.size()) {
        return Cell_handle();
    }
    return cells[static_cast<size_t>(idx)];
}

int cycle_index_for_facet(const vdc::cycles::CycleTopology &topology, Vertex_handle vertex,
                          const int cell_index, const int facet_index) {
    if (vertex == Vertex_handle() || cell_index < 0 || facet_index < 0 || facet_index >= 4) {
        return -1;
    }
    const vdc::cycles::Cycle *cycle = topology.containing_cycle(
        vertex->info().metadata.id,
        vdc::cycles::FacetKey{vdc::cycles::CellId{static_cast<std::size_t>(cell_index)},
                              static_cast<std::uint8_t>(facet_index)});
    return cycle == nullptr ? -1 : cycle->id.legacy_value();
}

Vertex_handle find_vertex_by_index(const Delaunay &dt, int idx) {
    for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
        if (vit->info().metadata.id.legacy_value() == idx) {
            return vit;
        }
    }
    return Vertex_handle();
}

} // namespace

namespace debug {

void emit_raw(vdc::DiagnosticSink *sink, const vdc::DiagnosticSeverity severity, const char *code,
              std::string message) {
    if (sink == nullptr) {
        return;
    }
    sink->report(vdc::Diagnostic{
        severity, code != nullptr ? code : "debug.raw.stderr", std::move(message), {}});
}

void dump_site_selection_json(const std::filesystem::path &path, const vdc::ScalarGrid &grid,
                              float isovalue, int sep_dist, int sep_split,
                              const std::vector<Cube> &pre_sep, const std::vector<Cube> &post_sep,
                              vdc::DiagnosticSink *output_sink) {
    ensure_parent_dir_exists(path);
    std::ofstream out(path);
    if (!out) {
        emit_output_stderr(
            output_sink, vdc::DiagnosticSeverity::Warning,
            [&](std::ostream &message) { message << "Warning: failed to write JSON: " << path; });
        return;
    }

    out << std::setprecision(17);
    out << "{\n";
    out << "  \"isovalue\": " << static_cast<double>(isovalue) << ",\n";
    out << "  \"grid_num_cells\": [" << grid_sample_count(grid, 0) << ","
        << grid_sample_count(grid, 1) << "," << grid_sample_count(grid, 2) << "],\n";
    out << "  \"grid_spacing\": [1,1,1],\n";
    out << "  \"sep_dist\": " << sep_dist << ",\n";
    out << "  \"sep_split\": " << sep_split << ",\n";

    auto write_cubes = [&](const char *key, const std::vector<Cube> &cubes) {
        out << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < cubes.size(); ++i) {
            const Cube &c = cubes[i];
            out << "    {\n";
            out << "      \"indices\": ";
            json_write_int3(out, c.indices);
            out << ",\n";
            out << "      \"rep_vertex\": ";
            json_write_point(out, c.repVertex);
            out << ",\n";
            out << "      \"cube_center\": ";
            json_write_point(out, c.cubeCenter);
            out << ",\n";
            out << "      \"iso_crossing\": ";
            json_write_point(out, c.accurateIsoCrossing);
            out << "\n";
            out << "    }" << (i + 1 < cubes.size() ? "," : "") << "\n";
        }
        out << "  ]";
    };

    write_cubes("active_cubes_pre_sep", pre_sep);
    out << ",\n";
    write_cubes("active_cubes_post_sep", post_sep);
    out << "\n";
    out << "}\n";
}

void dump_isosurface_facet_example_json(const std::filesystem::path &path,
                                        const DumpOptions &options, const Delaunay &dt,
                                        vdc::DiagnosticSink *output_sink) {
    ensure_parent_dir_exists(path);
    std::ofstream out(path);
    if (!out) {
        emit_output_stderr(
            output_sink, vdc::DiagnosticSeverity::Warning,
            [&](std::ostream &message) { message << "Warning: failed to write JSON: " << path; });
        return;
    }

    // Pick the first isosurface facet whose two incident tetrahedra do not use dummy vertices.
    auto pos_cell_it = dt.finite_cells_end();
    Cell_handle neg_cell;
    int pos_facet_idx = -1;
    int neg_facet_idx = -1;

    for (auto cit = dt.finite_cells_begin(); cit != dt.finite_cells_end(); ++cit) {
        for (int i = 0; i < 4; ++i) {
            if (!cit->info().metadata.isosurface_facets[static_cast<std::size_t>(i)]) {
                continue;
            }
            Cell_handle neighbor = cit->neighbor(i);
            if (dt.is_infinite(neighbor)) {
                continue;
            }
            if (cell_ptr_like_vertices_include_dummy(dt, cit) ||
                cell_vertices_include_dummy(dt, neighbor)) {
                continue;
            }

            // Find the matching facet index in neighbor such that neighbor->neighbor(j) == cit.
            int j_found = -1;
            for (int j = 0; j < 4; ++j) {
                Cell_handle nbr_nbr = neighbor->neighbor(j);
                if (dt.is_infinite(nbr_nbr)) {
                    continue;
                }
                if (nbr_nbr->info().metadata.id.legacy_value() ==
                    cit->info().metadata.id.legacy_value()) {
                    j_found = j;
                    break;
                }
            }
            if (j_found < 0) {
                continue;
            }

            pos_cell_it = cit;
            neg_cell = neighbor;
            pos_facet_idx = i;
            neg_facet_idx = j_found;
            break;
        }
        if (pos_cell_it != dt.finite_cells_end()) {
            break;
        }
    }

    out << std::setprecision(17);
    out << "{\n";
    out << "  \"dataset\": ";
    json_write_string(out, options.input_path);
    out << ",\n";
    out << "  \"isovalue\": " << static_cast<double>(options.isovalue) << ",\n";

    if (pos_cell_it == dt.finite_cells_end() || neg_cell == Cell_handle() || pos_facet_idx < 0 ||
        neg_facet_idx < 0) {
        out << "  \"error\": \"No suitable interior isosurface facet found (dummy-free).\"\n";
        out << "}\n";
        return;
    }

    auto write_tet_vertices_pos = [&]() {
        out << "    [\n";
        for (int vi = 0; vi < 4; ++vi) {
            Vertex_handle vh = pos_cell_it->vertex(vi);
            out << "      {\"index\": " << vh->info().metadata.id.legacy_value() << ", \"pos\": ";
            json_write_point(out, vh->point());
            out << "}" << (vi < 3 ? "," : "") << "\n";
        }
        out << "    ]\n";
    };
    auto write_tet_vertices_neg = [&]() {
        out << "    [\n";
        for (int vi = 0; vi < 4; ++vi) {
            Vertex_handle vh = neg_cell->vertex(vi);
            out << "      {\"index\": " << vh->info().metadata.id.legacy_value() << ", \"pos\": ";
            json_write_point(out, vh->point());
            out << "}" << (vi < 3 ? "," : "") << "\n";
        }
        out << "    ]\n";
    };

    // Shared facet vertices (3 points) from the positive cell side.
    Point facet_pts[3];
    int facet_pt_idx = 0;
    for (int vi = 0; vi < 4; ++vi) {
        if (vi == pos_facet_idx) {
            continue;
        }
        facet_pts[facet_pt_idx++] = pos_cell_it->vertex(vi)->point();
    }

    const Point cA = pos_cell_it->info().circumcenter_point();
    const Point cB = neg_cell->info().circumcenter_point();
    const double sA = static_cast<double>(pos_cell_it->info().metadata.circumcenter_scalar);
    const double sB = static_cast<double>(neg_cell->info().metadata.circumcenter_scalar);
    const double sigma = static_cast<double>(options.isovalue);

    // Interpolate along Voronoi edge to isovalue.
    Point q = cA;
    double wA = 0.5;
    double wB = 0.5;
    if (sA != sB) {
        wA = (sigma - sB) / (sA - sB);
        wB = (sA - sigma) / (sA - sB);
        q = Point(wA * cA.x() + wB * cB.x(), wA * cA.y() + wB * cB.y(), wA * cA.z() + wB * cB.z());
    }

    out << "  \"facet\": {\n";
    out << "    \"positive_cell_index\": " << pos_cell_it->info().metadata.id.legacy_value()
        << ",\n";
    out << "    \"positive_facet_index\": " << pos_facet_idx << ",\n";
    out << "    \"negative_cell_index\": " << neg_cell->info().metadata.id.legacy_value() << ",\n";
    out << "    \"negative_facet_index\": " << neg_facet_idx << ",\n";
    out << "    \"positive_tet_vertices\":\n";
    write_tet_vertices_pos();
    out << "    ,\"negative_tet_vertices\":\n";
    write_tet_vertices_neg();
    out << "    ,\"shared_facet_vertices\": [";
    for (int i = 0; i < 3; ++i) {
        json_write_point(out, facet_pts[i]);
        if (i < 2)
            out << ",";
    }
    out << "]\n";
    out << "  },\n";

    out << "  \"circumcenters\": {\n";
    out << "    \"positive\": {\"pos\": ";
    json_write_point(out, cA);
    out << ", \"scalar\": " << sA << "},\n";
    out << "    \"negative\": {\"pos\": ";
    json_write_point(out, cB);
    out << ", \"scalar\": " << sB << "}\n";
    out << "  },\n";

    out << "  \"voronoi_edge\": {\n";
    out << "    \"a\": ";
    json_write_point(out, cA);
    out << ",\n";
    out << "    \"b\": ";
    json_write_point(out, cB);
    out << ",\n";
    out << "    \"q\": ";
    json_write_point(out, q);
    out << ",\n";
    out << "    \"weights\": {\"wA\": " << wA << ", \"wB\": " << wB << "}\n";
    out << "  }\n";
    out << "}\n";
}

void dump_multicycle_vertex_example_json(const std::filesystem::path &path,
                                         const DumpOptions &options, const Delaunay &dt,
                                         const vdc::cycles::CycleTopology &topology,
                                         vdc::DiagnosticSink *output_sink) {
    ensure_parent_dir_exists(path);
    std::ofstream out(path);
    if (!out) {
        emit_output_stderr(
            output_sink, vdc::DiagnosticSeverity::Warning,
            [&](std::ostream &message) { message << "Warning: failed to write JSON: " << path; });
        return;
    }

    const std::vector<Cell_handle> cell_by_index = build_cell_index_vector_local(dt);

    Vertex_handle v;
    if (options.multicycle_vertex_index >= 0) {
        v = find_vertex_by_index(dt, options.multicycle_vertex_index);
    }
    if (v == Vertex_handle()) {
        // Pick a small, clean example: prefer exactly 2 cycles and fewer facets.
        int best_total_facets = std::numeric_limits<int>::max();
        for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
            if (!vit->info().active)
                continue;
            if (vit->info().is_dummy())
                continue;
            const auto *cycles = topology.cycles(vit->info().metadata.id);
            if (cycles == nullptr || cycles->size() != 2)
                continue;

            const int total =
                static_cast<int>((*cycles)[0].facets.size() + (*cycles)[1].facets.size());
            if (total < best_total_facets && total >= 6) {
                best_total_facets = total;
                v = vit;
            }
        }

        if (v == Vertex_handle()) {
            for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
                if (!vit->info().active)
                    continue;
                if (vit->info().is_dummy())
                    continue;
                const auto *cycles = topology.cycles(vit->info().metadata.id);
                if (cycles != nullptr && cycles->size() >= 2) {
                    v = vit;
                    break;
                }
            }
        }
    }

    out << std::setprecision(17);
    out << "{\n";
    out << "  \"dataset\": ";
    json_write_string(out, options.input_path);
    out << ",\n";
    out << "  \"isovalue\": " << static_cast<double>(options.isovalue) << ",\n";

    if (v == Vertex_handle()) {
        out << "  \"error\": \"No multi-cycle vertex found.\"\n";
        out << "}\n";
        return;
    }

    const int vidx = v->info().metadata.id.legacy_value();
    const auto *cycles = topology.cycles(v->info().metadata.id);
    if (cycles == nullptr) {
        out << "  \"error\": \"Selected vertex has no cycle topology.\"\n";
        out << "}\n";
        return;
    }

    out << "  \"vertex_index\": " << vidx << ",\n";
    out << "  \"vertex_pos\": ";
    json_write_point(out, v->point());
    out << ",\n";
    out << "  \"num_cycles\": " << cycles->size() << ",\n";
    out << "  \"has_isov_sample\": " << (v->info().metadata.isosurface_sample ? "true" : "false")
        << ",\n";
    out << "  \"isov_sample\": ";
    json_write_point(out, v->info().metadata.isosurface_sample ? v->info().isosurface_sample_point()
                                                               : Point(0.0, 0.0, 0.0));
    out << ",\n";

    // Delaunay neighborhood quality metrics (helps diagnose slivers / far circumcenters).
    struct WorstCell {
        int cell_index = -1;
        double min_dihedral_deg = std::numeric_limits<double>::infinity();
        double circumradius = 0.0;
        struct Vtx {
            int index = -1;
            Point pos;
        };
        Vtx vtx[4];
    };

    auto vec_dot = [](const Vector3 &a, const Vector3 &b) -> double {
        return a.x() * b.x() + a.y() * b.y() + a.z() * b.z();
    };
    auto vec_cross = [](const Vector3 &a, const Vector3 &b) -> Vector3 {
        return Vector3(a.y() * b.z() - a.z() * b.y(), a.z() * b.x() - a.x() * b.z(),
                       a.x() * b.y() - a.y() * b.x());
    };
    auto vec_norm = [](const Vector3 &v0) -> double { return std::sqrt(v0.squared_length()); };
    auto clamp_unit = [](double x) -> double {
        if (x < -1.0)
            return -1.0;
        if (x > 1.0)
            return 1.0;
        return x;
    };
    auto angle_between = [&](const Vector3 &a, const Vector3 &b) -> double {
        const double na = vec_norm(a);
        const double nb = vec_norm(b);
        if (na < 1e-18 || nb < 1e-18) {
            return 0.0;
        }
        const double c = clamp_unit(vec_dot(a, b) / (na * nb));
        return std::acos(c);
    };
    auto outward_normal = [&](const Point &pi, const Point &pj, const Point &pk,
                              const Point &pl) -> Vector3 {
        Vector3 n = vec_cross(Vector3(pi, pj), Vector3(pi, pk));
        // Ensure the normal points away from the opposite vertex (pl).
        if (vec_dot(n, Vector3(pi, pl)) > 0.0) {
            n = -n;
        }
        return n;
    };
    auto internal_dihedral_rad = [&](const Point &pi, const Point &pj, const Point &pk,
                                     const Point &pl) -> double {
        // Dihedral angle along edge (pi,pj) between faces (pi,pj,pk) and (pi,pj,pl).
        const Vector3 n1 = outward_normal(pi, pj, pk, pl);
        const Vector3 n2 = outward_normal(pi, pj, pl, pk);
        const double ang = angle_between(n1, n2); // angle between outward face normals
        constexpr double kPi = 3.141592653589793238462643383279502884;
        return kPi - ang;
    };
    auto min_cell_dihedral_deg = [&](const Point &p0, const Point &p1, const Point &p2,
                                     const Point &p3) -> double {
        constexpr double kRadToDeg = 57.295779513082320876798154814105170332;
        double m = std::numeric_limits<double>::infinity();
        m = std::min(m, internal_dihedral_rad(p0, p1, p2, p3));
        m = std::min(m, internal_dihedral_rad(p0, p2, p1, p3));
        m = std::min(m, internal_dihedral_rad(p0, p3, p1, p2));
        m = std::min(m, internal_dihedral_rad(p1, p2, p0, p3));
        m = std::min(m, internal_dihedral_rad(p1, p3, p0, p2));
        m = std::min(m, internal_dihedral_rad(p2, p3, p0, p1));
        return m * kRadToDeg;
    };

    // Compute min incident edge length (excluding dummy/infinite neighbors).
    double min_edge_length = std::numeric_limits<double>::infinity();
    {
        std::vector<Cell_handle> incident_cells;
        incident_cells.reserve(256);
        dt.incident_cells(v, std::back_inserter(incident_cells));

        const Point p = v->point();
        for (Cell_handle ch : incident_cells) {
            if (ch == Cell_handle() || dt.is_infinite(ch)) {
                continue;
            }
            for (int i = 0; i < 4; ++i) {
                Vertex_handle vh = ch->vertex(i);
                if (vh == v) {
                    continue;
                }
                if (dt.is_infinite(vh) || vh->info().is_dummy()) {
                    continue;
                }
                const Point q = vh->point();
                const double dx = p.x() - q.x();
                const double dy = p.y() - q.y();
                const double dz = p.z() - q.z();
                const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                min_edge_length = std::min(min_edge_length, dist);
            }
        }
    }

    // Compute per-cell quality stats (finite, non-dummy).
    int incident_cells_total = 0;
    int incident_cells_valid = 0;
    double min_dihedral_deg = std::numeric_limits<double>::infinity();
    double max_dihedral_deg = 0.0;
    double min_circumradius = std::numeric_limits<double>::infinity();
    double max_circumradius = 0.0;
    WorstCell worst;

    {
        std::vector<Cell_handle> incident_cells;
        incident_cells.reserve(256);
        dt.incident_cells(v, std::back_inserter(incident_cells));
        incident_cells_total = static_cast<int>(incident_cells.size());

        for (Cell_handle ch : incident_cells) {
            if (ch == Cell_handle() || dt.is_infinite(ch)) {
                continue;
            }
            if (cell_vertices_include_dummy(dt, ch)) {
                continue;
            }

            ++incident_cells_valid;

            Point p[4];
            int vid[4] = {-1, -1, -1, -1};
            for (int i = 0; i < 4; ++i) {
                Vertex_handle vh = ch->vertex(i);
                p[i] = vh->point();
                vid[i] = vh->info().metadata.id.legacy_value();
            }

            const double d01 = min_cell_dihedral_deg(p[0], p[1], p[2], p[3]); // includes all edges
            // min_cell_dihedral_deg returns the min over the 6 internal dihedrals;
            // track global min and (conservatively) the max of these minima.
            min_dihedral_deg = std::min(min_dihedral_deg, d01);
            max_dihedral_deg = std::max(max_dihedral_deg, d01);

            const Point cc = ch->info().circumcenter_point();
            const double dx = cc.x() - p[0].x();
            const double dy = cc.y() - p[0].y();
            const double dz = cc.z() - p[0].z();
            const double cr = std::sqrt(dx * dx + dy * dy + dz * dz);
            min_circumradius = std::min(min_circumradius, cr);
            max_circumradius = std::max(max_circumradius, cr);

            if (d01 < worst.min_dihedral_deg) {
                worst.cell_index = ch->info().metadata.id.legacy_value();
                worst.min_dihedral_deg = d01;
                worst.circumradius = cr;
                for (int i = 0; i < 4; ++i) {
                    worst.vtx[i].index = vid[i];
                    worst.vtx[i].pos = p[i];
                }
            }
        }
    }

    if (!std::isfinite(min_edge_length)) {
        // Fallback: should be rare (isolated vertex); use a conservative scale.
        min_edge_length = 1.0;
    }
    const double sphere_radius_base = 0.1 * min_edge_length;
    const double sphere_radius_scale = 1.0;
    const double sphere_radius = sphere_radius_base;
    out << "  \"delaunay_neighborhood\": {\n";
    out << "    \"incident_cells_total\": " << incident_cells_total << ",\n";
    out << "    \"incident_cells_valid\": " << incident_cells_valid << ",\n";
    out << "    \"min_incident_edge_length\": " << min_edge_length << ",\n";
    out << "    \"sphere_radius_from_min_edge\": " << sphere_radius_base << ",\n";
    out << "    \"sphere_radius_sliver_scale\": " << sphere_radius_scale << ",\n";
    out << "    \"sphere_radius_sliver_scaled\": " << sphere_radius << ",\n";
    out << "    \"min_cell_min_dihedral_deg\": "
        << (std::isfinite(min_dihedral_deg) ? min_dihedral_deg : -1.0) << ",\n";
    out << "    \"max_cell_min_dihedral_deg\": " << max_dihedral_deg << ",\n";
    out << "    \"min_cell_circumradius\": "
        << (std::isfinite(min_circumradius) ? min_circumradius : -1.0) << ",\n";
    out << "    \"max_cell_circumradius\": " << max_circumradius << ",\n";
    out << "    \"max_circumradius_over_min_edge\": "
        << (min_edge_length > 1e-18 ? (max_circumradius / min_edge_length) : -1.0) << ",\n";
    out << "    \"worst_cell_by_min_dihedral\": ";
    if (worst.cell_index < 0 || !std::isfinite(worst.min_dihedral_deg)) {
        out << "null\n";
    } else {
        out << "{\n";
        out << "      \"cell_index\": " << worst.cell_index << ",\n";
        out << "      \"min_dihedral_deg\": " << worst.min_dihedral_deg << ",\n";
        out << "      \"circumradius\": " << worst.circumradius << ",\n";
        out << "      \"vertices\": [\n";
        for (int i = 0; i < 4; ++i) {
            out << "        {\"index\": " << worst.vtx[i].index << ", \"pos\": ";
            json_write_point(out, worst.vtx[i].pos);
            out << "}" << (i + 1 < 4 ? "," : "") << "\n";
        }
        out << "      ]\n";
        out << "    }\n";
    }
    out << "  },\n";

    // Voronoi cell vertices are (a subset of) circumcenters of Delaunay cells incident to v.
    {
        std::vector<Cell_handle> incident_cells;
        incident_cells.reserve(256);
        dt.incident_cells(v, std::back_inserter(incident_cells));

        std::vector<Point> circumcenters;
        circumcenters.reserve(incident_cells.size());
        for (Cell_handle ch : incident_cells) {
            if (ch == Cell_handle() || dt.is_infinite(ch)) {
                continue;
            }
            circumcenters.push_back(ch->info().circumcenter_point());
        }

        // Deduplicate exact duplicates (rare but possible in degenerate cases).
        std::sort(circumcenters.begin(), circumcenters.end(), [](const Point &a, const Point &b) {
            if (a.x() != b.x())
                return a.x() < b.x();
            if (a.y() != b.y())
                return a.y() < b.y();
            return a.z() < b.z();
        });
        circumcenters.erase(std::unique(circumcenters.begin(), circumcenters.end(),
                                        [](const Point &a, const Point &b) {
                                            return a.x() == b.x() && a.y() == b.y() &&
                                                   a.z() == b.z();
                                        }),
                            circumcenters.end());

        out << "  \"voronoi_cell_vertices\": [\n";
        for (size_t i = 0; i < circumcenters.size(); ++i) {
            out << "    ";
            json_write_point(out, circumcenters[i]);
            out << (i + 1 < circumcenters.size() ? "," : "") << "\n";
        }
        out << "  ],\n";
    }

    out << "  \"cycles\": [\n";
    for (size_t c = 0; c < cycles->size(); ++c) {
        const auto &facets = (*cycles)[c].facets;
        const Point isov_p =
            (c < v->info().cycle_isovertices.size()) ? v->info().cycle_isovertices[c] : v->point();

        // Collect Voronoi-edge/isovalue intersections q_f for this cycle.
        std::vector<Point> q_points;
        q_points.reserve(facets.size());
        struct EdgeSample {
            Point a;
            double sa;
            Point b;
            double sb;
            Point q;
        };
        std::vector<EdgeSample> edges;
        edges.reserve(facets.size());

        for (const auto &facet_key : facets) {
            const int cell_idx = facet_key.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet_key.facet_index);
            Cell_handle cell = lookup_cell_local(cell_by_index, cell_idx);
            if (cell == Cell_handle() || dt.is_infinite(cell)) {
                continue;
            }
            if (facet_idx < 0 || facet_idx >= 4) {
                continue;
            }

            Cell_handle nbr = cell->neighbor(facet_idx);
            if (nbr == Cell_handle() || dt.is_infinite(nbr)) {
                continue;
            }

            const Point a = cell->info().circumcenter_point();
            const Point b = nbr->info().circumcenter_point();
            const double sa = static_cast<double>(cell->info().metadata.circumcenter_scalar);
            const double sb = static_cast<double>(nbr->info().metadata.circumcenter_scalar);
            const double sigma = static_cast<double>(options.isovalue);
            if (sa == sb) {
                continue;
            }

            const double wA = (sigma - sb) / (sa - sb);
            const double wB = (sa - sigma) / (sa - sb);
            const Point q(wA * a.x() + wB * b.x(), wA * a.y() + wB * b.y(),
                          wA * a.z() + wB * b.z());

            q_points.push_back(q);
            edges.push_back(EdgeSample{a, sa, b, sb, q});
        }

        Point centroid = v->point();
        if (!q_points.empty()) {
            double cx = 0.0, cy = 0.0, cz = 0.0;
            for (const Point &q : q_points) {
                cx += q.x();
                cy += q.y();
                cz += q.z();
            }
            const double inv = 1.0 / static_cast<double>(q_points.size());
            centroid = Point(cx * inv, cy * inv, cz * inv);
        }

        // Collect cycle triangle fan geometry (same connectivity as output mesh).
        struct Tri {
            Point p0;
            Point p1;
            Point p2;
        };
        std::vector<Tri> tris;
        tris.reserve(facets.size());

        for (const auto &facet_key : facets) {
            const int cell_idx = facet_key.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet_key.facet_index);
            Cell_handle cell = lookup_cell_local(cell_by_index, cell_idx);
            if (cell == Cell_handle() || dt.is_infinite(cell)) {
                continue;
            }
            if (facet_idx < 0 || facet_idx >= 4) {
                continue;
            }

            // Find the two other vertices on this facet besides v.
            Vertex_handle others[2] = {Vertex_handle(), Vertex_handle()};
            int other_count = 0;
            for (int t = 0; t < 3; ++t) {
                const int cv = (facet_idx + 1 + t) % 4;
                Vertex_handle vh = cell->vertex(cv);
                if (vh == v) {
                    continue;
                }
                if (other_count < 2) {
                    others[other_count] = vh;
                }
                ++other_count;
            }
            if (other_count != 2 || others[0] == Vertex_handle() || others[1] == Vertex_handle()) {
                continue;
            }

            const int c1 = cycle_index_for_facet(topology, others[0], cell_idx, facet_idx);
            const int c2 = cycle_index_for_facet(topology, others[1], cell_idx, facet_idx);
            if (c1 < 0 || c2 < 0) {
                continue;
            }
            if (c1 >= static_cast<int>(others[0]->info().cycle_isovertices.size()) ||
                c2 >= static_cast<int>(others[1]->info().cycle_isovertices.size())) {
                continue;
            }

            const Point p1 = others[0]->info().cycle_isovertices[static_cast<size_t>(c1)];
            const Point p2 = others[1]->info().cycle_isovertices[static_cast<size_t>(c2)];
            tris.push_back(Tri{isov_p, p1, p2});
        }

        out << "    {\n";
        out << "      \"cycle_index\": " << c << ",\n";
        out << "      \"facet_count\": " << facets.size() << ",\n";
        out << "      \"iso_vertex\": ";
        json_write_point(out, isov_p);
        out << ",\n";
        out << "      \"centroid\": ";
        json_write_point(out, centroid);
        out << ",\n";

        // Facet keys (cell_index, facet_index)
        out << "      \"facets\": [";
        for (size_t fi = 0; fi < facets.size(); ++fi) {
            out << "[" << facets[fi].cell.legacy_value() << ","
                << static_cast<int>(facets[fi].facet_index) << "]";
            if (fi + 1 < facets.size())
                out << ",";
        }
        out << "],\n";

        out << "      \"voronoi_edges\": [\n";
        for (size_t ei = 0; ei < edges.size(); ++ei) {
            const auto &e = edges[ei];
            out << "        {\"a\": ";
            json_write_point(out, e.a);
            out << ", \"sa\": " << e.sa << ", \"b\": ";
            json_write_point(out, e.b);
            out << ", \"sb\": " << e.sb << ", \"q\": ";
            json_write_point(out, e.q);
            out << "}" << (ei + 1 < edges.size() ? "," : "") << "\n";
        }
        out << "      ],\n";

        out << "      \"triangles\": [\n";
        for (size_t ti = 0; ti < tris.size(); ++ti) {
            const auto &t = tris[ti];
            out << "        [";
            json_write_point(out, t.p0);
            out << ",";
            json_write_point(out, t.p1);
            out << ",";
            json_write_point(out, t.p2);
            out << "]" << (ti + 1 < tris.size() ? "," : "") << "\n";
        }
        out << "      ]\n";

        out << "    }" << (c + 1 < cycles->size() ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
}

void write_delv_off(const Delaunay &dt, const std::string &filename, bool has_bbox,
                    const double *bbox_min, const double *bbox_max,
                    const std::array<double, 3> &vertex_scale, vdc::DiagnosticSink *output_sink) {
    auto scaled_coords = [&](const Point &p) -> std::array<double, 3> {
        return {p.x() * vertex_scale[0], p.y() * vertex_scale[1], p.z() * vertex_scale[2]};
    };

    auto in_bbox = [&](const Point &p) -> bool {
        if (!has_bbox || !bbox_min || !bbox_max)
            return true;
        const auto scaled = scaled_coords(p);
        return scaled[0] >= bbox_min[0] && scaled[0] <= bbox_max[0] && scaled[1] >= bbox_min[1] &&
               scaled[1] <= bbox_max[1] && scaled[2] >= bbox_min[2] && scaled[2] <= bbox_max[2];
    };

    std::unordered_map<Vertex_handle, int> vertex_index;
    std::vector<Point> vertices;
    int idx = 0;
    for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
        if (in_bbox(vit->point())) {
            vertex_index[vit] = idx++;
            vertices.push_back(vit->point());
        }
    }

    std::vector<std::array<int, 3>> facets;
    for (auto fit = dt.finite_facets_begin(); fit != dt.finite_facets_end(); ++fit) {
        Cell_handle c = fit->first;
        int i = fit->second;

        std::array<int, 3> tri;
        int ti = 0;
        bool all_in_bbox = true;
        for (int j = 0; j < 4; ++j) {
            if (j == i)
                continue;
            Vertex_handle vh = c->vertex(j);
            if (dt.is_infinite(vh))
                goto skip_facet;
            auto it = vertex_index.find(vh);
            if (it == vertex_index.end()) {
                all_in_bbox = false;
                break;
            }
            tri[static_cast<std::size_t>(ti++)] = it->second;
        }
        if (!all_in_bbox)
            goto skip_facet;
        if (i % 2 == 0) {
            std::swap(tri[0], tri[1]);
        }
        facets.push_back(tri);
    skip_facet:;
    }

    std::ofstream out(filename);
    if (!out) {
        emit_output_stderr(output_sink, vdc::DiagnosticSeverity::Error, [&](std::ostream &message) {
            message << "Error: Failed to open " << filename << " for writing.";
        });
        return;
    }

    out << "OFF\n";
    out << vertices.size() << " " << facets.size() << " 0\n";
    out << std::setprecision(17);
    for (const auto &p : vertices) {
        const auto scaled = scaled_coords(p);
        out << scaled[0] << " " << scaled[1] << " " << scaled[2] << "\n";
    }
    for (const auto &f : facets) {
        out << "3 " << f[0] << " " << f[1] << " " << f[2] << "\n";
    }

    emit_output_stdout(output_sink, [&](std::ostream &message) {
        message << "Wrote Delaunay triangulation to: " << filename << " (" << vertices.size()
                << " vertices, " << facets.size() << " facets)";
        if (has_bbox) {
            message << " [cropped to bbox]";
        }
    });
}

void dump_duplicate_isovertex_positions(
    const std::filesystem::path &trace_root, const vdc::Mesh &mesh,
    const std::vector<vdc::cycles::CycleAssignment> &vertex_sources,
    const std::array<double, 3> &vertex_scale) {
    if (trace_root.empty()) {
        return;
    }

    struct Key {
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;

        bool operator==(const Key &other) const noexcept {
            return x == other.x && y == other.y && z == other.z;
        }
    };

    struct KeyHash {
        size_t operator()(const Key &k) const noexcept {
            const size_t h1 = std::hash<double>{}(k.x);
            const size_t h2 = std::hash<double>{}(k.y);
            const size_t h3 = std::hash<double>{}(k.z);
            size_t h = h1;
            h ^= (h2 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
            h ^= (h3 + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
            return h;
        }
    };

    std::unordered_map<Key, std::vector<int>, KeyHash> groups;
    groups.reserve(mesh.vertices.size());

    constexpr double QUANT = 1e8;

    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        const vdc::Point3d &p = mesh.vertices[i];
        const Key k{
            std::round(p.x * vertex_scale[0] * QUANT) / QUANT,
            std::round(p.y * vertex_scale[1] * QUANT) / QUANT,
            std::round(p.z * vertex_scale[2] * QUANT) / QUANT,
        };
        groups[k].push_back(static_cast<int>(i));
    }

    std::vector<std::pair<Key, std::vector<int>>> dups;
    dups.reserve(32);
    for (auto &kv : groups) {
        if (kv.second.size() > 1) {
            dups.emplace_back(kv.first, std::move(kv.second));
        }
    }

    std::sort(dups.begin(), dups.end(),
              [](const auto &a, const auto &b) { return a.second.size() > b.second.size(); });

    std::error_code ec;
    std::filesystem::create_directories(trace_root, ec);

    std::ofstream out(trace_root / "global_duplicate_isovertex_positions.txt");
    if (!out) {
        return;
    }

    out << std::setprecision(17);
    out << "count_groups " << dups.size() << "\n";

    if (dups.empty()) {
        return;
    }

    for (const auto &g : dups) {
        out << "pos " << g.first.x << " " << g.first.y << " " << g.first.z << " count "
            << g.second.size() << "\n";
        for (const int isov_idx : g.second) {
            const bool has_source =
                isov_idx >= 0 && static_cast<size_t>(isov_idx) < vertex_sources.size();
            const int delv =
                has_source ? vertex_sources[static_cast<size_t>(isov_idx)].owner.legacy_value()
                           : -1;
            const int cyc = has_source
                                ? vertex_sources[static_cast<size_t>(isov_idx)].cycle.legacy_value()
                                : -1;
            out << "  isov " << isov_idx << " delv " << delv << " cycle " << cyc << "\n";
        }
    }
}

void dump_isovertex_map_txt(const std::filesystem::path &path, const vdc::Mesh &mesh,
                            const std::vector<vdc::cycles::CycleAssignment> &vertex_sources,
                            const std::array<double, 3> &vertex_scale,
                            vdc::DiagnosticSink *output_sink) {
    if (path.empty()) {
        return;
    }

    ensure_parent_dir_exists(path);
    std::ofstream out(path);
    if (!out) {
        emit_output_stderr(output_sink, vdc::DiagnosticSeverity::Warning,
                           [&](std::ostream &message) {
                               message << "Warning: failed to write isovertex map: " << path;
                           });
        return;
    }

    out << std::setprecision(17);
    out << "# isovertex_index delv_index cycle_index x y z\n";
    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        const vdc::Point3d &p = mesh.vertices[i];
        const int delv = (i < vertex_sources.size()) ? vertex_sources[i].owner.legacy_value() : -1;
        const int cyc = (i < vertex_sources.size()) ? vertex_sources[i].cycle.legacy_value() : -1;

        out << i << " " << delv << " " << cyc << " " << (p.x * vertex_scale[0]) << " "
            << (p.y * vertex_scale[1]) << " " << (p.z * vertex_scale[2]) << "\n";
    }
}

std::string prepare_multi_isov_trace_dir(const char *argv0, const DumpOptions &options,
                                         vdc::DiagnosticSink *output_sink) {
    std::filesystem::path repo_root;
    if (std::getenv("VDC_REGRESSION_RUN") != nullptr) {
        repo_root = std::filesystem::current_path();
    } else {
        std::error_code ec;
        std::filesystem::path exe_path = std::filesystem::weakly_canonical(argv0, ec);
        if (ec || exe_path.empty()) {
            ec.clear();
            exe_path = std::filesystem::absolute(argv0, ec);
        }

        if (!exe_path.empty()) {
            repo_root = exe_path.parent_path().parent_path();
            if (!std::filesystem::exists(repo_root / "CMakeLists.txt")) {
                repo_root.clear();
            }
        }
        if (repo_root.empty()) {
            repo_root = std::filesystem::current_path();
        }
    }

    const std::filesystem::path base = repo_root / "simple_multi_failures_trace";
    const std::filesystem::path input_path(options.input_path);
    const std::string dataset =
        input_path.stem().string().empty() ? "dataset" : input_path.stem().string();
    const std::string iso = format_float_for_path(options.isovalue);
    const std::string cfg = trace_config_tag(options);
    const std::filesystem::path dir = base / dataset / ("iso" + iso + "_" + cfg);

    {
        std::error_code rm_ec;
        std::filesystem::remove_all(dir / "local", rm_ec);
        rm_ec.clear();
        std::filesystem::remove_all(dir / "final", rm_ec);
    }

    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    if (ec) {
        emit_output_stderr(
            output_sink, vdc::DiagnosticSeverity::Warning, [&](std::ostream &message) {
                message << "[DEL-SELFI-TRACE] Warning: failed to create directory: " << dir << " ("
                        << ec.message() << ")";
            });
        return "";
    }

    emit_output_stderr(output_sink, vdc::DiagnosticSeverity::Info, [&](std::ostream &message) {
        message << "[DEL-SELFI-TRACE] Dumping multi-isov trace under: " << dir.string()
                << " (subdirs: local/, final/)";
    });
    return dir.string();
}

bool cycle_topology_snapshot_requested() noexcept {
    const char *directory = std::getenv("VDC_CYCLE_SNAPSHOT_DIR");
    return directory != nullptr && *directory != '\0';
}

bool zero_cycle_repair_budget_requested() {
    const char *test_value = std::getenv("VDC_TEST_CYCLE_REPAIR_ZERO_BUDGET");
    return cycle_topology_snapshot_requested() && test_value != nullptr &&
           std::string(test_value) == "1";
}

void dump_cycle_topology_snapshot(const Delaunay &triangulation,
                                  const vdc::cycles::CycleTopology &topology,
                                  const std::string &stage) {
    const char *directory_value = std::getenv("VDC_CYCLE_SNAPSHOT_DIR");
    if (directory_value == nullptr || *directory_value == '\0') {
        return;
    }

    const std::filesystem::path directory(directory_value);
    std::error_code directory_error;
    std::filesystem::create_directories(directory, directory_error);
    if (directory_error) {
        return;
    }
    std::ofstream output(directory / (stage + ".json"));
    if (!output) {
        return;
    }

    std::vector<Vertex_handle> vertices;
    for (auto vertex = triangulation.finite_vertices_begin();
         vertex != triangulation.finite_vertices_end(); ++vertex) {
        if (vertex->info().active && !vertex->info().is_dummy()) {
            vertices.push_back(vertex);
        }
    }
    std::sort(vertices.begin(), vertices.end(), [](Vertex_handle first, Vertex_handle second) {
        return first->info().metadata.id.value < second->info().metadata.id.value;
    });

    struct AssignmentSnapshot {
        int cell = -1;
        int facet = -1;
        int slot = -1;
        int vertex = -1;
        int cycle = -1;
    };
    std::vector<AssignmentSnapshot> assignments;
    for (auto cell = triangulation.finite_cells_begin(); cell != triangulation.finite_cells_end();
         ++cell) {
        for (int facet = 0; facet < 4; ++facet) {
            if (!cell->info().metadata.isosurface_facets[static_cast<std::size_t>(facet)]) {
                continue;
            }
            for (int slot = 0; slot < 3; ++slot) {
                const int local_vertex = (facet + 1 + slot) % 4;
                const vdc::cycles::FacetVertexKey key{
                    vdc::cycles::FacetKey{cell->info().metadata.id,
                                          static_cast<std::uint8_t>(facet)},
                    static_cast<std::uint8_t>(slot)};
                const vdc::cycles::CycleAssignment *assignment = topology.assignment(key);
                assignments.push_back(AssignmentSnapshot{
                    cell->info().metadata.id.legacy_value(), facet, slot,
                    cell->vertex(local_vertex)->info().metadata.id.legacy_value(),
                    assignment == nullptr ? -1 : assignment->cycle.legacy_value()});
            }
        }
    }
    std::sort(assignments.begin(), assignments.end(), [](const auto &first, const auto &second) {
        return std::tie(first.cell, first.facet, first.slot) <
               std::tie(second.cell, second.facet, second.slot);
    });

    output << "{\n  \"stage\": \"" << stage << "\",\n  \"vertices\": [\n";
    for (std::size_t vertex_index = 0; vertex_index < vertices.size(); ++vertex_index) {
        const Vertex_handle vertex = vertices[vertex_index];
        output << "    {\"vertex\": " << vertex->info().metadata.id.legacy_value()
               << ", \"cycles\": [";
        const auto *cycles = topology.cycles(vertex->info().metadata.id);
        const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();
        for (std::size_t cycle_index = 0; cycle_index < cycle_count; ++cycle_index) {
            if (cycle_index != 0U) {
                output << ", ";
            }
            output << "[";
            for (std::size_t facet_index = 0; facet_index < (*cycles)[cycle_index].facets.size();
                 ++facet_index) {
                if (facet_index != 0U) {
                    output << ", ";
                }
                const auto facet = (*cycles)[cycle_index].facets[facet_index];
                output << "[" << facet.cell.legacy_value() << ", "
                       << static_cast<int>(facet.facet_index) << "]";
            }
            output << "]";
        }
        output << "]}" << (vertex_index + 1U == vertices.size() ? "\n" : ",\n");
    }
    output << "  ],\n  \"assignments\": [\n";
    for (std::size_t index = 0; index < assignments.size(); ++index) {
        const AssignmentSnapshot &assignment = assignments[index];
        output << "    {\"cell\": " << assignment.cell << ", \"facet\": " << assignment.facet
               << ", \"slot\": " << assignment.slot << ", \"vertex\": " << assignment.vertex
               << ", \"cycle\": " << assignment.cycle << "}"
               << (index + 1U == assignments.size() ? "\n" : ",\n");
    }
    output << "  ]\n}\n";
}

void dump_cycle_repair_result(const ModifyCyclesResult &result) {
    if (!zero_cycle_repair_budget_requested()) {
        return;
    }
    const std::filesystem::path directory(std::getenv("VDC_CYCLE_SNAPSHOT_DIR"));
    std::ofstream output(directory / "repair.json");
    if (!output) {
        return;
    }
    output << "{\n"
           << "  \"converged\": " << (result.converged ? "true" : "false") << ",\n"
           << "  \"flips\": " << result.total_flips << ",\n"
           << "  \"problematic_edges\": " << result.problematic_edges << ",\n"
           << "  \"iterations\": " << result.iterations << ",\n"
           << "  \"rounds\": " << result.rounds << ",\n"
           << "  \"unresolved_vertices\": [";
    for (std::size_t index = 0; index < result.unresolved_vertices.size(); ++index) {
        if (index != 0U) {
            output << ", ";
        }
        output << result.unresolved_vertices[index].value;
    }
    output << "]\n}\n";
}

} // namespace debug

// -----------------------------------------------------------------------------
// Self-intersection tracing and dump utilities
// -----------------------------------------------------------------------------

namespace {

using Triangle_3 = K::Triangle_3;

std::unordered_set<int> trace_selfi_vertices_internal() {
    std::unordered_set<int> traced;

    auto insert_int = [&](const std::string &token) {
        try {
            size_t pos = 0;
            const int v = std::stoi(token, &pos);
            if (pos == token.size()) {
                traced.insert(v);
            }
        } catch (...) {
            // Ignore malformed tokens.
        }
    };

    if (const char *env = std::getenv("VDC_TRACE_SELFI_VERTICES")) {
        std::stringstream ss(env);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) {
                insert_int(tok);
            }
        }
        return traced;
    }

    if (const char *env = std::getenv("VDC_TRACE_SELFI_VERTEX")) {
        insert_int(env);
    }

    return traced;
}

std::filesystem::path selfi_dump_path_for_vertex(const std::filesystem::path &base,
                                                 const int vertex_index, const char *stage,
                                                 const char *suffix) {
    std::ostringstream name;
    name << "selfi_v" << vertex_index << "_" << stage << suffix;
    return base / name.str();
}

struct TrianglePoints {
    Point p0;
    Point p1;
    Point p2;
};

std::vector<TrianglePoints> collect_cycle_triangles_points(
    const Delaunay &, Vertex_handle v, int cycle_idx, const vdc::cycles::CycleTopology &topology,
    const Point &cycle_isovertex, const std::vector<Cell_handle> &cell_by_index) {
    std::vector<TrianglePoints> triangles;
    const auto *cycles = topology.cycles(v->info().metadata.id);

    if (cycles == nullptr || cycle_idx < 0 || cycle_idx >= static_cast<int>(cycles->size())) {
        return triangles;
    }

    const auto &cycle_facets = (*cycles)[static_cast<size_t>(cycle_idx)].facets;
    triangles.reserve(cycle_facets.size());

    for (const vdc::cycles::FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle ch = lookup_cell_local(cell_by_index, cell_idx);
        if (ch == Cell_handle()) {
            continue;
        }

        Vertex_handle other_verts[2] = {Vertex_handle(), Vertex_handle()};
        int other_count = 0;
        for (int t = 0; t < 3; ++t) {
            const int cell_vertex_idx = (facet_idx + 1 + t) % 4;
            Vertex_handle vh = ch->vertex(cell_vertex_idx);
            if (vh == v) {
                continue;
            }
            if (other_count < 2) {
                other_verts[other_count] = vh;
            }
            ++other_count;
        }

        if (other_count != 2) {
            continue;
        }

        Vertex_handle v1 = other_verts[0];
        Vertex_handle v2 = other_verts[1];

        const int c1 = cycle_index_for_facet(topology, v1, cell_idx, facet_idx);
        const int c2 = cycle_index_for_facet(topology, v2, cell_idx, facet_idx);

        if (c1 < 0 || c2 < 0) {
            continue;
        }
        if (c1 >= static_cast<int>(v1->info().cycle_isovertices.size()) ||
            c2 >= static_cast<int>(v2->info().cycle_isovertices.size())) {
            continue;
        }

        triangles.push_back(TrianglePoints{
            cycle_isovertex,
            v1->info().cycle_isovertices[static_cast<size_t>(c1)],
            v2->info().cycle_isovertices[static_cast<size_t>(c2)],
        });
    }

    return triangles;
}

bool write_vtk_selfi_local_triangles(
    const std::filesystem::path &path,
    const std::vector<std::vector<TrianglePoints>> &cycle_triangles) {
    size_t num_polys = 0;
    for (const auto &tris : cycle_triangles) {
        num_polys += tris.size();
    }
    const size_t num_points = num_polys * 3;

    std::ofstream out(path);
    if (!out) {
        return false;
    }

    out << "# vtk DataFile Version 3.0\n";
    out << "vdc-del self-intersection local fan\n";
    out << "ASCII\n";
    out << "DATASET POLYDATA\n";
    out << "POINTS " << num_points << " float\n";

    for (const auto &tris : cycle_triangles) {
        for (const auto &tri : tris) {
            const Point pts[3] = {tri.p0, tri.p1, tri.p2};
            for (int k = 0; k < 3; ++k) {
                const Point p = pts[k];
                out << static_cast<float>(p.x()) << " " << static_cast<float>(p.y()) << " "
                    << static_cast<float>(p.z()) << "\n";
            }
        }
    }

    out << "POLYGONS " << num_polys << " " << (num_polys * 4) << "\n";
    size_t poly_idx = 0;
    for (const auto &tris : cycle_triangles) {
        for (size_t t = 0; t < tris.size(); ++t) {
            const size_t base = poly_idx * 3;
            out << "3 " << base << " " << (base + 1) << " " << (base + 2) << "\n";
            ++poly_idx;
        }
    }

    out << "CELL_DATA " << num_polys << "\n";
    out << "SCALARS cycle int 1\n";
    out << "LOOKUP_TABLE default\n";
    for (size_t c = 0; c < cycle_triangles.size(); ++c) {
        for (size_t t = 0; t < cycle_triangles[c].size(); ++t) {
            out << static_cast<int>(c) << "\n";
        }
    }

    return true;
}

bool write_vtk_selfi_points(const std::filesystem::path &path, Vertex_handle v,
                            const std::vector<Point> &cycle_isovertices) {
    const int num_cycles = static_cast<int>(cycle_isovertices.size());
    const int num_points = num_cycles + 1; // includes center

    std::ofstream out(path);
    if (!out) {
        return false;
    }

    out << "# vtk DataFile Version 3.0\n";
    out << "vdc-del self-intersection points\n";
    out << "ASCII\n";
    out << "DATASET POLYDATA\n";
    out << "POINTS " << num_points << " float\n";

    const Point center = v->point();
    out << static_cast<float>(center.x()) << " " << static_cast<float>(center.y()) << " "
        << static_cast<float>(center.z()) << "\n";

    for (int c = 0; c < num_cycles; ++c) {
        const Point p = cycle_isovertices[static_cast<size_t>(c)];
        out << static_cast<float>(p.x()) << " " << static_cast<float>(p.y()) << " "
            << static_cast<float>(p.z()) << "\n";
    }

    out << "VERTICES " << num_points << " " << (num_points * 2) << "\n";
    for (int i = 0; i < num_points; ++i) {
        out << "1 " << i << "\n";
    }

    out << "POINT_DATA " << num_points << "\n";
    out << "SCALARS cycle int 1\n";
    out << "LOOKUP_TABLE default\n";
    out << "-1\n"; // center
    for (int c = 0; c < num_cycles; ++c) {
        out << c << "\n";
    }

    return true;
}

// Intersection helpers for simple_multi_failures summaries (debug-only).

using TriIntersectionKind = vdc::geometry::TriangleIntersectionKind;
using TriIntersectionTrace = vdc::geometry::TriangleIntersectionTrace;

struct IsovertexKey {
    int delv = -1;
    int cycle = -1;

    bool operator==(const IsovertexKey &o) const noexcept {
        return delv == o.delv && cycle == o.cycle;
    }
};

struct IsovertexKeyHash {
    size_t operator()(const IsovertexKey &k) const noexcept {
        const uint64_t a = static_cast<uint64_t>(static_cast<uint32_t>(k.delv));
        const uint64_t b = static_cast<uint64_t>(static_cast<uint32_t>(k.cycle));
        const uint64_t x = (a << 32) ^ b;
        return static_cast<size_t>(x ^ (x >> 33));
    }
};

struct KeyedTriangle {
    std::array<IsovertexKey, 3> key;
    std::array<Point, 3> p;
};

std::vector<KeyedTriangle> collect_cycle_triangles_keyed(
    const Delaunay &, Vertex_handle v, int cycle_idx, const vdc::cycles::CycleTopology &topology,
    const Point &cycle_isovertex, const std::vector<Cell_handle> &cell_by_index) {
    std::vector<KeyedTriangle> triangles;
    const auto *cycles = topology.cycles(v->info().metadata.id);

    if (cycles == nullptr || cycle_idx < 0 || cycle_idx >= static_cast<int>(cycles->size())) {
        return triangles;
    }

    const int v_idx = v->info().metadata.id.legacy_value();
    const auto &cycle_facets = (*cycles)[static_cast<size_t>(cycle_idx)].facets;
    triangles.reserve(cycle_facets.size());

    for (const vdc::cycles::FacetKey facet : cycle_facets) {
        const int cell_idx = facet.cell.legacy_value();
        const int facet_idx = static_cast<int>(facet.facet_index);
        Cell_handle ch = lookup_cell_local(cell_by_index, cell_idx);
        if (ch == Cell_handle()) {
            continue;
        }

        Vertex_handle other_verts[2] = {Vertex_handle(), Vertex_handle()};
        int other_count = 0;
        for (int t = 0; t < 3; ++t) {
            const int cell_vertex_idx = (facet_idx + 1 + t) % 4;
            Vertex_handle vh = ch->vertex(cell_vertex_idx);
            if (vh == v) {
                continue;
            }
            if (other_count < 2) {
                other_verts[other_count] = vh;
            }
            ++other_count;
        }

        if (other_count != 2) {
            continue;
        }

        Vertex_handle v1 = other_verts[0];
        Vertex_handle v2 = other_verts[1];

        const int c1 = cycle_index_for_facet(topology, v1, cell_idx, facet_idx);
        const int c2 = cycle_index_for_facet(topology, v2, cell_idx, facet_idx);

        if (c1 < 0 || c2 < 0) {
            continue;
        }
        if (c1 >= static_cast<int>(v1->info().cycle_isovertices.size()) ||
            c2 >= static_cast<int>(v2->info().cycle_isovertices.size())) {
            continue;
        }

        const int v1_idx = v1->info().metadata.id.legacy_value();
        const int v2_idx = v2->info().metadata.id.legacy_value();
        const Point p2 = v1->info().cycle_isovertices[static_cast<size_t>(c1)];
        const Point p3 = v2->info().cycle_isovertices[static_cast<size_t>(c2)];

        KeyedTriangle tri;
        tri.key = {
            IsovertexKey{v_idx, cycle_idx},
            IsovertexKey{v1_idx, c1},
            IsovertexKey{v2_idx, c2},
        };
        tri.p = {cycle_isovertex, p2, p3};
        triangles.push_back(std::move(tri));
    }

    return triangles;
}

std::vector<std::vector<KeyedTriangle>> collect_selfi_cycle_triangles_keyed(
    const Delaunay &dt, Vertex_handle v, const vdc::cycles::CycleTopology &topology,
    const std::vector<Point> &cycle_isovertices, const std::vector<Cell_handle> &cell_by_index) {
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();
    std::vector<std::vector<KeyedTriangle>> cycle_triangles(cycle_count);
    for (size_t c = 0; c < cycle_count; ++c) {
        if (c >= cycle_isovertices.size()) {
            break;
        }
        cycle_triangles[c] = collect_cycle_triangles_keyed(dt, v, static_cast<int>(c), topology,
                                                           cycle_isovertices[c], cell_by_index);
    }
    return cycle_triangles;
}

bool write_off_keyed_triangles(const std::filesystem::path &path,
                               const std::vector<KeyedTriangle> &triangles) {
    std::ofstream out(path);
    if (!out) {
        return false;
    }

    std::vector<Point> vertices;
    vertices.reserve(triangles.size() * 3);

    std::unordered_map<IsovertexKey, size_t, IsovertexKeyHash> vtx_index;
    vtx_index.reserve(triangles.size() * 3);

    std::vector<std::array<size_t, 3>> faces;
    faces.reserve(triangles.size());

    for (const auto &tri : triangles) {
        std::array<size_t, 3> f{};
        for (int k = 0; k < 3; ++k) {
            const IsovertexKey key = tri.key[static_cast<size_t>(k)];
            const auto it = vtx_index.find(key);
            if (it != vtx_index.end()) {
                f[static_cast<size_t>(k)] = it->second;
                continue;
            }

            const size_t idx = vertices.size();
            vertices.push_back(tri.p[static_cast<size_t>(k)]);
            vtx_index.emplace(key, idx);
            f[static_cast<size_t>(k)] = idx;
        }
        faces.push_back(f);
    }

    out << "OFF\n";
    out << vertices.size() << " " << faces.size() << " 0\n";
    out << std::setprecision(17);

    for (const Point p : vertices) {
        out << p.x() << " " << p.y() << " " << p.z() << "\n";
    }

    for (const auto &f : faces) {
        out << "3 " << f[0] << " " << f[1] << " " << f[2] << "\n";
    }

    return true;
}

bool cycle_triangles_have_within_cycle_intersection(
    const std::vector<std::vector<Triangle_3>> &cycle_triangles) {
    for (const auto &tris : cycle_triangles) {
        for (size_t i = 0; i < tris.size(); ++i) {
            for (size_t j = i + 1; j < tris.size(); ++j) {
                if (vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
                        tris[i], tris[j])) {
                    return true;
                }
            }
        }
    }
    return false;
}

std::optional<std::pair<int, int>>
first_between_cycle_intersection_pair(const std::vector<std::vector<Triangle_3>> &cycle_triangles) {
    for (size_t i = 0; i < cycle_triangles.size(); ++i) {
        for (size_t j = i + 1; j < cycle_triangles.size(); ++j) {
            for (const auto &t1 : cycle_triangles[i]) {
                for (const auto &t2 : cycle_triangles[j]) {
                    if (vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(t1,
                                                                                              t2)) {
                        return std::pair<int, int>(static_cast<int>(i), static_cast<int>(j));
                    }
                }
            }
        }
    }
    return std::nullopt;
}

struct SelfIntersectionWitnessTrace {
    int cycle0 = -1;
    int cycle1 = -1;
    size_t tri0 = 0;
    size_t tri1 = 0;
    TriIntersectionTrace trace;
};

std::optional<SelfIntersectionWitnessTrace>
first_within_cycle_intersection_trace(const std::vector<std::vector<Triangle_3>> &cycle_triangles) {
    for (size_t c = 0; c < cycle_triangles.size(); ++c) {
        const auto &tris = cycle_triangles[c];
        for (size_t i = 0; i < tris.size(); ++i) {
            for (size_t j = i + 1; j < tris.size(); ++j) {
                TriIntersectionTrace trace;
                if (vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
                        tris[i], tris[j], &trace)) {
                    return SelfIntersectionWitnessTrace{static_cast<int>(c), static_cast<int>(c), i,
                                                        j, trace};
                }
            }
        }
    }
    return std::nullopt;
}

std::optional<SelfIntersectionWitnessTrace> first_between_cycle_intersection_trace(
    const std::vector<std::vector<Triangle_3>> &cycle_triangles) {
    for (size_t c0 = 0; c0 < cycle_triangles.size(); ++c0) {
        for (size_t c1 = c0 + 1; c1 < cycle_triangles.size(); ++c1) {
            for (size_t i = 0; i < cycle_triangles[c0].size(); ++i) {
                for (size_t j = 0; j < cycle_triangles[c1].size(); ++j) {
                    TriIntersectionTrace trace;
                    if (vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
                            cycle_triangles[c0][i], cycle_triangles[c1][j], &trace)) {
                        return SelfIntersectionWitnessTrace{static_cast<int>(c0),
                                                            static_cast<int>(c1), i, j, trace};
                    }
                }
            }
        }
    }
    return std::nullopt;
}

bool write_simple_multi_failure_summary_txt(
    const std::filesystem::path &path, Vertex_handle v, const std::vector<Point> &cycle_isovertices,
    const vdc::cycles::CycleTopology &topology,
    const std::vector<std::vector<Triangle_3>> &cycle_triangles) {
    std::ofstream out(path);
    if (!out) {
        return false;
    }

    const int vertex_index = v->info().metadata.id.legacy_value();
    const Point center = v->point();
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();

    out << std::setprecision(17);
    out << "vertex_index " << vertex_index << "\n";
    out << "center " << center.x() << " " << center.y() << " " << center.z() << "\n";
    out << "num_cycles " << cycle_count << "\n";

    for (size_t c = 0; c < cycle_count; ++c) {
        const size_t facet_count = (*cycles)[c].facets.size();
        const Point p = (c < cycle_isovertices.size()) ? cycle_isovertices[c] : center;
        out << "cycle " << c << " facet_count " << facet_count << " isov " << p.x() << " " << p.y()
            << " " << p.z() << "\n";
    }

    auto kind_name = [](TriIntersectionKind k) -> const char * {
        switch (k) {
        case TriIntersectionKind::None:
            return "NONE";
        case TriIntersectionKind::DisjointTriangleTriangle:
            return "DISJOINT_TRIANGLE_TRIANGLE";
        case TriIntersectionKind::SharedVertexT1OppositeSegment:
            return "SHARED_VERTEX_T1_OPPOSITE_SEGMENT";
        case TriIntersectionKind::SharedVertexT2OppositeSegment:
            return "SHARED_VERTEX_T2_OPPOSITE_SEGMENT";
        case TriIntersectionKind::SharedVertexInteriorSegmentT1_0:
            return "SHARED_VERTEX_INTERIOR_SEGMENT_T1_0";
        case TriIntersectionKind::SharedVertexInteriorSegmentT1_1:
            return "SHARED_VERTEX_INTERIOR_SEGMENT_T1_1";
        case TriIntersectionKind::SharedVertexInteriorSegmentT2_0:
            return "SHARED_VERTEX_INTERIOR_SEGMENT_T2_0";
        case TriIntersectionKind::SharedVertexInteriorSegmentT2_1:
            return "SHARED_VERTEX_INTERIOR_SEGMENT_T2_1";
        default:
            return "UNKNOWN";
        }
    };

    auto dump_tri = [&](const char *label, const Triangle_3 &t) {
        out << label << " " << t.vertex(0).x() << " " << t.vertex(0).y() << " " << t.vertex(0).z()
            << "  " << t.vertex(1).x() << " " << t.vertex(1).y() << " " << t.vertex(1).z() << "  "
            << t.vertex(2).x() << " " << t.vertex(2).y() << " " << t.vertex(2).z() << "\n";
    };

    const bool within = cycle_triangles_have_within_cycle_intersection(cycle_triangles);
    const auto between_pair = first_between_cycle_intersection_pair(cycle_triangles);

    std::vector<std::pair<int, int>> coincident_cycles;
    {
        const size_t n = std::min(cycle_count, cycle_isovertices.size());
        for (size_t a = 0; a < n; ++a) {
            for (size_t b = a + 1; b < n; ++b) {
                if (cycle_isovertices[a] == cycle_isovertices[b]) {
                    coincident_cycles.emplace_back(static_cast<int>(a), static_cast<int>(b));
                }
            }
        }
    }

    const bool any = within || between_pair.has_value() || !coincident_cycles.empty();

    out << "self_intersection_any " << (any ? 1 : 0) << "\n";
    if (!coincident_cycles.empty()) {
        out << "self_intersection_coincident_isovertices\n";
        for (const auto &p : coincident_cycles) {
            out << "coincident_cycles " << p.first << "-" << p.second << "\n";
        }
    }

    const auto within_witness = first_within_cycle_intersection_trace(cycle_triangles);
    if (within) {
        out << "self_intersection_within_cycles\n";
    }
    if (within_witness) {
        out << "within_witness cycle " << within_witness->cycle0 << " tri(" << within_witness->tri0
            << "," << within_witness->tri1 << ")"
            << " kind=" << kind_name(within_witness->trace.kind)
            << " shared_count=" << within_witness->trace.shared_count << " shared_point=("
            << within_witness->trace.shared_point.x() << ","
            << within_witness->trace.shared_point.y() << ","
            << within_witness->trace.shared_point.z() << ")\n";
        const Triangle_3 &t0 =
            cycle_triangles[static_cast<size_t>(within_witness->cycle0)][within_witness->tri0];
        const Triangle_3 &t1 =
            cycle_triangles[static_cast<size_t>(within_witness->cycle1)][within_witness->tri1];
        dump_tri("within_tri0", t0);
        dump_tri("within_tri1", t1);
    }

    const auto between_witness = first_between_cycle_intersection_trace(cycle_triangles);
    if (between_pair) {
        out << "self_intersection_between_cycles " << between_pair->first << "-"
            << between_pair->second << "\n";
    }
    if (between_witness) {
        out << "between_witness cycle(" << between_witness->cycle0 << "," << between_witness->cycle1
            << ")"
            << " tri(" << between_witness->tri0 << "," << between_witness->tri1 << ")"
            << " kind=" << kind_name(between_witness->trace.kind)
            << " shared_count=" << between_witness->trace.shared_count << " shared_point=("
            << between_witness->trace.shared_point.x() << ","
            << between_witness->trace.shared_point.y() << ","
            << between_witness->trace.shared_point.z() << ")\n";
        const Triangle_3 &t0 =
            cycle_triangles[static_cast<size_t>(between_witness->cycle0)][between_witness->tri0];
        const Triangle_3 &t1 =
            cycle_triangles[static_cast<size_t>(between_witness->cycle1)][between_witness->tri1];
        dump_tri("between_tri0", t0);
        dump_tri("between_tri1", t1);
    }

    return true;
}

Point reflect_through_center(const Point &center, const Point &p) {
    return Point(2.0 * center.x() - p.x(), 2.0 * center.y() - p.y(), 2.0 * center.z() - p.z());
}

} // namespace

namespace debug {

CycleTraceConfig
cycle_trace_config_from_environment(const vdc::cycles::CycleIsovertexOptions &options) noexcept {
    CycleTraceConfig config;
    try {
        config.traced_vertices = trace_selfi_vertices_internal();
        if (const char *value = std::getenv("VDC_TRACE_SELFI_DUMP_DIR")) {
            config.selfi_dump_dir = value;
        }
        auto enabled = [](const char *name) {
            const char *value = std::getenv(name);
            return value != nullptr && value[0] != '\0' && std::strcmp(value, "0") != 0;
        };
        config.log_unresolved_vertices = enabled("VDC_LOG_UNRESOLVED_A");
        config.log_within_cycle_vertices = enabled("VDC_LOG_SELFI_WITHIN");
        config.intersection_details = enabled("VDC_TRACE_SELFI_INTERSECTION_DETAILS");
        config.multi_isov_trace = options.multi_isov_trace;
        config.multi_isov_trace_dir = options.multi_isov_trace_dir;
        config.use_sep_dir = options.use_sep_dir;
        config.debug_sink = options.debug_sink;
        config.progress_sink = options.progress_sink;
    } catch (...) {
        config = CycleTraceConfig{};
        config.multi_isov_trace = options.multi_isov_trace;
        config.multi_isov_trace_dir = options.multi_isov_trace_dir;
        config.use_sep_dir = options.use_sep_dir;
        config.debug_sink = options.debug_sink;
        config.progress_sink = options.progress_sink;
    }
    return config;
}

CycleTraceRecorder::CycleTraceRecorder(CycleTraceConfig config,
                                       vdc::cycles::CycleResolutionObserver *downstream) noexcept
    : config_(std::move(config)), downstream_(downstream) {}

bool CycleTraceRecorder::enabled() const noexcept {
    return downstream_ != nullptr || !config_.traced_vertices.empty() ||
           config_.log_unresolved_vertices || config_.log_within_cycle_vertices ||
           config_.intersection_details ||
           (config_.multi_isov_trace && !config_.multi_isov_trace_dir.empty());
}

bool CycleTraceRecorder::traces_vertex(const int vertex_index) const noexcept {
    return config_.traced_vertices.find(vertex_index) != config_.traced_vertices.end() ||
           (downstream_ != nullptr && downstream_->traces_vertex(vertex_index));
}

bool CycleTraceRecorder::writes_local_trace_files_for(const int vertex_index) const noexcept {
    return config_.traced_vertices.find(vertex_index) != config_.traced_vertices.end() &&
           !config_.selfi_dump_dir.empty();
}

bool CycleTraceRecorder::traces_intersection_details() const noexcept {
    return config_.intersection_details ||
           (downstream_ != nullptr && downstream_->traces_intersection_details());
}

bool CycleTraceRecorder::logs_unresolved_vertices() const noexcept {
    return config_.log_unresolved_vertices ||
           (downstream_ != nullptr && downstream_->logs_unresolved_vertices());
}

bool CycleTraceRecorder::logs_within_cycle_vertices() const noexcept {
    return config_.log_within_cycle_vertices ||
           (downstream_ != nullptr && downstream_->logs_within_cycle_vertices());
}

void CycleTraceRecorder::record_positioning_plan(
    const vdc::cycles::PositioningPlan &plan) noexcept {
    if (downstream_ != nullptr) {
        downstream_->record_positioning_plan(plan);
    }
}

void CycleTraceRecorder::write_stage(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                     const vdc::cycles::Stage stage,
                                     const vdc::cycles::IsovertexComputationStats &statistics,
                                     const vdc::cycles::PassSummary &pass) const noexcept {
    if (downstream_ != nullptr) {
        downstream_->write_stage(dt, topology, stage, statistics, pass);
    }
}

void maybe_dump_selfi_stage(const std::filesystem::path &trace_dir, const Delaunay &dt,
                            const vdc::cycles::CycleTopology &topology, Vertex_handle v,
                            const std::vector<Point> &cycle_isovertices,
                            const std::vector<Cell_handle> &cell_by_index, const char *stage) {
    const int idx = v->info().metadata.id.legacy_value();
    if (trace_dir.empty()) {
        return;
    }

    std::error_code ec;
    std::filesystem::create_directories(trace_dir, ec);
    if (ec) {
        return;
    }

    const auto *cycles = topology.cycles(v->info().metadata.id);
    const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();
    std::vector<std::vector<TrianglePoints>> cycle_triangles(cycle_count);
    for (size_t c = 0; c < cycle_count; ++c) {
        if (c >= cycle_isovertices.size()) {
            break;
        }
        cycle_triangles[c] = collect_cycle_triangles_points(dt, v, static_cast<int>(c), topology,
                                                            cycle_isovertices[c], cell_by_index);
    }

    (void)write_vtk_selfi_local_triangles(selfi_dump_path_for_vertex(trace_dir, idx, stage, ".vtk"),
                                          cycle_triangles);
    (void)write_vtk_selfi_points(selfi_dump_path_for_vertex(trace_dir, idx, stage, "_points.vtk"),
                                 v, cycle_isovertices);
}

void maybe_dump_selfi_cycle_metadata(const std::filesystem::path &trace_dir, const Delaunay &dt,
                                     const vdc::cycles::CycleTopology &topology, Vertex_handle v,
                                     const std::vector<Cell_handle> &cell_by_index) {
    const int idx = v->info().metadata.id.legacy_value();
    if (trace_dir.empty()) {
        return;
    }

    std::error_code ec;
    std::filesystem::create_directories(trace_dir, ec);
    if (ec) {
        return;
    }

    const std::filesystem::path path = selfi_dump_path_for_vertex(trace_dir, idx, "cycles", ".txt");
    std::ofstream out(path);
    if (!out) {
        return;
    }

    const Point center = v->point();
    out << "vertex_index: " << idx << "\n";
    out << "center: " << center.x() << " " << center.y() << " " << center.z() << "\n";
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const std::size_t cycle_count = cycles == nullptr ? 0U : cycles->size();
    out << "num_cycles: " << cycle_count << "\n";

    for (size_t c = 0; c < cycle_count; ++c) {
        const auto &cycle = (*cycles)[c].facets;

        std::unordered_set<int> boundary_indices;
        std::vector<int> boundary_delv;
        boundary_indices.reserve(cycle.size() * 2);
        boundary_delv.reserve(cycle.size() * 2);

        for (const vdc::cycles::FacetKey facet : cycle) {
            const int cell_idx = facet.cell.legacy_value();
            const int facet_idx = static_cast<int>(facet.facet_index);
            Cell_handle cell = lookup_cell_local(cell_by_index, cell_idx);
            if (cell == Cell_handle()) {
                continue;
            }
            if (dt.is_infinite(cell)) {
                continue;
            }
            if (facet_idx < 0 || facet_idx >= 4) {
                continue;
            }

            for (int j = 0; j < 4; ++j) {
                if (j == facet_idx) {
                    continue;
                }
                Vertex_handle vh = cell->vertex(j);
                if (vh == v) {
                    continue;
                }
                if (dt.is_infinite(vh) || vh->info().is_dummy()) {
                    continue;
                }
                const int delv_idx = vh->info().metadata.id.legacy_value();
                if (boundary_indices.insert(delv_idx).second) {
                    boundary_delv.push_back(delv_idx);
                }
            }
        }

        out << "\ncycle " << c << ":\n";
        out << "  num_facets: " << cycle.size() << "\n";
        out << "  boundary_delv_count: " << boundary_delv.size() << "\n";
        out << "  boundary_delv_indices:";
        for (int delv_idx : boundary_delv) {
            out << " " << delv_idx;
        }
        out << "\n";
        out << "  facets (cell_index,facet_index):\n";
        for (const vdc::cycles::FacetKey facet : cycle) {
            out << "    " << facet.cell.legacy_value() << " " << static_cast<int>(facet.facet_index)
                << "\n";
        }
    }
}

void dump_simple_multi_failure_stage(const std::filesystem::path &out_dir, Vertex_handle v,
                                     const std::vector<Point> &cycle_isovertices,
                                     const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                     const std::vector<Cell_handle> &cell_by_index,
                                     const char *stage) {
    const int vertex_index = v->info().metadata.id.legacy_value();
    const auto *cycles = topology.cycles(v->info().metadata.id);
    const size_t num_cycles = cycles == nullptr ? 0U : cycles->size();

    std::error_code ec;
    std::filesystem::create_directories(out_dir, ec);
    if (ec) {
        return;
    }

    std::ostringstream base;
    base << "selfi_v" << vertex_index << "_c" << num_cycles << "_" << stage;
    const std::string prefix = base.str();

    const auto cycle_tris_keyed =
        collect_selfi_cycle_triangles_keyed(dt, v, topology, cycle_isovertices, cell_by_index);
    std::vector<std::vector<Triangle_3>> cycle_triangles(cycle_tris_keyed.size());
    for (size_t c = 0; c < cycle_tris_keyed.size(); ++c) {
        cycle_triangles[c].reserve(cycle_tris_keyed[c].size());
        for (const auto &tri : cycle_tris_keyed[c]) {
            cycle_triangles[c].push_back(Triangle_3(tri.p[0], tri.p[1], tri.p[2]));
        }
    }

    (void)write_simple_multi_failure_summary_txt(out_dir / (prefix + ".txt"), v, cycle_isovertices,
                                                 topology, cycle_triangles);

    std::vector<KeyedTriangle> all_tris;
    size_t total = 0;
    for (const auto &tris : cycle_tris_keyed) {
        total += tris.size();
    }
    all_tris.reserve(total);
    for (const auto &tris : cycle_tris_keyed) {
        all_tris.insert(all_tris.end(), tris.begin(), tris.end());
    }

    (void)write_off_keyed_triangles(out_dir / (prefix + "_all.off"), all_tris);

    for (size_t c = 0; c < cycle_tris_keyed.size(); ++c) {
        std::ostringstream name;
        name << prefix << "_cycle" << c << ".off";
        (void)write_off_keyed_triangles(out_dir / name.str(), cycle_tris_keyed[c]);
    }
}

void dump_multi_isov_trace_case(const std::filesystem::path &out_dir, Vertex_handle v,
                                const std::vector<Point> &baseline_positions, const Delaunay &dt,
                                const vdc::cycles::CycleTopology &topology,
                                const std::vector<Cell_handle> &cell_by_index, bool use_sep_dir,
                                vdc::DiagnosticSink *debug_sink,
                                vdc::cycles::CycleResolutionObserver *observer) {
    dump_simple_multi_failure_stage(out_dir, v, baseline_positions, dt, topology, cell_by_index,
                                    "baseline");

    const int num_cycles = static_cast<int>(baseline_positions.size());
    if (num_cycles < 2) {
        return;
    }

    if (!use_sep_dir) {
        const Point center = v->point();
        if (num_cycles == 2) {
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, baseline_positions[1]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_A");
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[1] = reflect_through_center(center, baseline_positions[0]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_B");
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, baseline_positions[0]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_self0");
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[1] = reflect_through_center(center, baseline_positions[1]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_self1");
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, baseline_positions[0]);
                cand[1] = reflect_through_center(center, baseline_positions[1]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_self_both");
            }
            {
                std::vector<Point> cand = baseline_positions;
                cand[0] = reflect_through_center(center, baseline_positions[1]);
                cand[1] = reflect_through_center(center, baseline_positions[0]);
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                "reflect_cross_both");
            }
        } else {
            for (int c = 0; c < num_cycles; ++c) {
                std::vector<Point> cand = baseline_positions;
                cand[static_cast<size_t>(c)] =
                    reflect_through_center(center, baseline_positions[static_cast<size_t>(c)]);
                std::ostringstream stage;
                stage << "reflect_cycle" << c;
                dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                stage.str().c_str());
            }

            for (int a = 0; a < num_cycles; ++a) {
                for (int b = 0; b < num_cycles; ++b) {
                    if (a == b)
                        continue;
                    std::vector<Point> cand = baseline_positions;
                    cand[static_cast<size_t>(a)] =
                        reflect_through_center(center, baseline_positions[static_cast<size_t>(b)]);
                    std::ostringstream stage;
                    stage << "reflect_cycle" << a << "_from" << b;
                    dump_simple_multi_failure_stage(out_dir, v, cand, dt, topology, cell_by_index,
                                                    stage.str().c_str());
                }
            }
        }
    }

    {
        std::vector<Point> attempt = baseline_positions;
        std::vector<Point> attempt_out;
        (void)vdc::cycles::try_resolve_multicycle_by_cycle_separation_tests(
            topology, v, attempt, dt, cell_by_index, &attempt_out, use_sep_dir, debug_sink,
            observer);
        if (!attempt_out.empty()) {
            const char *stage = use_sep_dir ? "sep_dir_attempt" : "pairwise_attempt";
            dump_simple_multi_failure_stage(out_dir, v, attempt_out, dt, topology, cell_by_index,
                                            stage);
        }
    }
}

void dump_local_multi_isov_trace_case(const std::string &trace_root, Vertex_handle v,
                                      const std::vector<Point> &baseline_positions,
                                      const std::vector<Point> &geometric_attempt_positions,
                                      const Delaunay &dt,
                                      const vdc::cycles::CycleTopology &topology,
                                      const std::vector<Cell_handle> &cell_by_index,
                                      const bool use_sep_dir, vdc::DiagnosticSink *debug_sink,
                                      vdc::cycles::CycleResolutionObserver *observer) {
    const std::filesystem::path output_dir = std::filesystem::path(trace_root) / "local";
    dump_multi_isov_trace_case(output_dir, v, baseline_positions, dt, topology, cell_by_index,
                               use_sep_dir, debug_sink, observer);
    if (!geometric_attempt_positions.empty()) {
        dump_simple_multi_failure_stage(output_dir, v, geometric_attempt_positions, dt, topology,
                                        cell_by_index, "geometric_attempt");
    }
}

void finalize_multi_isov_trace_impl(const CycleTraceConfig &config,
                                    const std::unordered_set<int> &local_unresolved_dumped_vertices,
                                    const std::vector<Vertex_handle> &multi_cycle_vertices,
                                    const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                    const std::vector<Cell_handle> &cell_by_index,
                                    vdc::cycles::CycleResolutionObserver *observer) {
    if (!config.multi_isov_trace || config.multi_isov_trace_dir.empty()) {
        return;
    }

    const std::filesystem::path trace_root(config.multi_isov_trace_dir);
    const std::filesystem::path local_dir = trace_root / "local";
    const std::filesystem::path final_dir = trace_root / "final";

    {
        std::error_code ec;
        std::filesystem::create_directories(local_dir, ec);
        ec.clear();
        std::filesystem::create_directories(final_dir, ec);
    }

    {
        std::vector<int> local_unresolved;
        local_unresolved.reserve(local_unresolved_dumped_vertices.size());
        for (int idx : local_unresolved_dumped_vertices) {
            local_unresolved.push_back(idx);
        }
        std::sort(local_unresolved.begin(), local_unresolved.end());

        std::ofstream out(local_dir / "local_unresolved_vertices.txt");
        if (out) {
            out << "count " << local_unresolved.size() << "\n";
            out << "vertex_indices";
            for (int idx : local_unresolved) {
                out << " " << idx;
            }
            out << "\n";
        }
        emit_output_stderr(config.progress_sink, vdc::DiagnosticSeverity::Info,
                           [&](std::ostream &message) {
                               message << "[DEL-SELFI-TRACE] Local unresolved vertices dumped: "
                                       << local_unresolved.size();
                           });
    }

    std::vector<int> final_unresolved;
    final_unresolved.reserve(32);

    for (Vertex_handle vh : multi_cycle_vertices) {
        if (!vh->info().active)
            continue;
        if (vh->info().is_dummy())
            continue;
        const auto *cycles = topology.cycles(vh->info().metadata.id);
        if (cycles == nullptr || cycles->size() < 2)
            continue;

        const auto &isovertices = vh->info().cycle_isovertices;
        if (!vdc::cycles::check_self_intersection(vh, isovertices, dt, topology, cell_by_index,
                                                  true, config.debug_sink, observer)) {
            continue;
        }

        final_unresolved.push_back(vh->info().metadata.id.legacy_value());
        dump_multi_isov_trace_case(final_dir, vh, isovertices, dt, topology, cell_by_index,
                                   config.use_sep_dir, config.debug_sink, observer);
    }

    {
        std::ofstream out(final_dir / "final_unresolved_vertices.txt");
        if (out) {
            out << "count " << final_unresolved.size() << "\n";
            out << "vertex_indices";
            for (int idx : final_unresolved) {
                out << " " << idx;
            }
            out << "\n";
        }
    }
    emit_output_stderr(
        config.progress_sink, vdc::DiagnosticSeverity::Info, [&](std::ostream &message) {
            message << "[DEL-SELFI-TRACE] Final unresolved vertices: " << final_unresolved.size();
        });
}

// -------------------------------------------------------------------------
// Move-cap trace functions
// -------------------------------------------------------------------------

void write_simplify_cycle_trace(const std::filesystem::path &trace_dir,
                                const vdc::cycles::SimplifyCycleTrace &trace) {
    if (trace_dir.empty()) {
        return;
    }
    std::error_code error;
    std::filesystem::create_directories(trace_dir, error);
    if (error) {
        return;
    }
    const std::filesystem::path path =
        trace_dir / ("sim_cyc_v" + std::to_string(trace.vertex_index) + "_c" +
                     std::to_string(trace.cycle_index) + ".txt");
    std::ofstream out(path);
    if (!out) {
        return;
    }

    out << std::setprecision(17);
    out << "vertex_index " << trace.vertex_index << "\n";
    out << "cycle_index " << trace.cycle_index << "\n";
    out << "center " << trace.center.x() << " " << trace.center.y() << " " << trace.center.z()
        << "\n";
    out << "initial_facet_count " << trace.initial_facet_count << "\n\n";

    for (std::size_t iteration_index = 0; iteration_index < trace.iterations.size();
         ++iteration_index) {
        const auto &iteration = trace.iterations[iteration_index];
        out << "iteration " << iteration.iteration << "\n";
        out << "facet_count " << iteration.facets.size() << "\n";
        for (const auto &facet : iteration.facets) {
            const char *role = "";
            if (facet.selected_role == 1) {
                role = " SELECTED_F";
            } else if (facet.selected_role == 2) {
                role = " SELECTED_F'";
            }
            out << "facet idx=" << facet.index << " cell=" << facet.cell_index
                << " fi=" << facet.facet_index << " mirror_cell=" << facet.mirror_cell_index
                << " p0=(" << facet.points[0].x() << "," << facet.points[0].y() << ","
                << facet.points[0].z() << ")"
                << " p1=(" << facet.points[1].x() << "," << facet.points[1].y() << ","
                << facet.points[1].z() << ")"
                << " p2=(" << facet.points[2].x() << "," << facet.points[2].y() << ","
                << facet.points[2].z() << ")"
                << " n=(" << facet.normal.x() << "," << facet.normal.y() << "," << facet.normal.z()
                << ")" << role << "\n";
        }
        if (iteration.shared_tet.present) {
            out << "shared_tet cell=" << iteration.shared_tet.cell_index;
            for (int vertex = 0; vertex < 4; ++vertex) {
                if (iteration.shared_tet.finite_vertices[static_cast<std::size_t>(vertex)]) {
                    const Point &point =
                        iteration.shared_tet.points[static_cast<std::size_t>(vertex)];
                    out << " v" << vertex << "=(" << point.x() << "," << point.y() << ","
                        << point.z() << ")";
                } else {
                    out << " v" << vertex << "=(inf)";
                }
            }
            out << "\n";
        }
        out << "\n";
        if (iteration_index < trace.replacements.size()) {
            const auto &replacement = trace.replacements[iteration_index];
            out << "replace f=(" << replacement.first.cell.legacy_value() << ","
                << static_cast<int>(replacement.first.facet_index) << ")"
                << " f'=(" << replacement.second.cell.legacy_value() << ","
                << static_cast<int>(replacement.second.facet_index) << ")"
                << " shared_tet=" << replacement.shared_tet_cell_index << " f''=("
                << replacement.replacement.cell.legacy_value() << ","
                << static_cast<int>(replacement.replacement.facet_index) << ")\n\n";
        }
    }
    out << "final_facet_count " << trace.final_facet_count << "\n";
    out << "total_iterations " << trace.total_iterations << "\n";
    out << "simplified " << (trace.simplified ? "yes" : "no") << "\n";
}

struct MoveCapTraceWriteResult {
    bool wrote = false;
    std::filesystem::path path;
    int preserve_true = 0;
    int candidates = 0;
};

MoveCapTraceWriteResult write_move_cap_trace_file(const vdc::cycles::MoveCapTrace &trace,
                                                  const std::filesystem::path &trace_dir) {
    MoveCapTraceWriteResult result;
    result.candidates = static_cast<int>(trace.candidates.size());
    for (const auto &row : trace.candidates) {
        if (row.flag_preserve_orientation == 1) {
            ++result.preserve_true;
        }
    }

    if (trace.vertex_index < 0 || trace_dir.empty()) {
        return result;
    }

    std::error_code ec;
    std::filesystem::path out_dir(trace_dir);
    std::filesystem::create_directories(out_dir, ec);
    if (ec) {
        return result;
    }

    result.path = out_dir / ("move_cap_v" + std::to_string(trace.vertex_index) + "_c" +
                             std::to_string(trace.cycle_index) + ".txt");
    std::ofstream out(result.path);
    if (!out) {
        result.path.clear();
        return result;
    }

    out << std::setprecision(17);
    out << "vertex_index " << trace.vertex_index << "\n";
    out << "cycle_index " << trace.cycle_index << "\n";
    out << "strict_mode " << (trace.strict_enabled ? 1 : 0) << "\n";
    out << "directional_gate_enabled " << (trace.directional_gate_enabled ? 1 : 0) << "\n";
    out << "direction_gate_eps " << trace.direction_gate_epsilon << "\n";
    if (trace.has_move_direction) {
        out << "dir " << trace.move_direction.x() << " " << trace.move_direction.y() << " "
            << trace.move_direction.z() << "\n";
    } else {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        out << "dir " << nan << " " << nan << " " << nan << "\n";
    }
    out << "candidate_count " << trace.candidates.size() << "\n";
    out << "acute_dihedral_constraints " << trace.acute_dihedral_constraints << "\n";
    out << "strict_keep " << trace.strict_preserve_hits << "\n";
    out << "strict_skip " << trace.strict_preserve_rejects << "\n";
    out << "direction_keep " << trace.direction_keep << "\n";
    out << "direction_skip " << trace.direction_skip << "\n";
    out << "maxdist " << trace.max_distance << "\n";
    out << "records:\n";

    auto write_point = [&out](const Point &p) {
        out << "(" << p.x() << "," << p.y() << "," << p.z() << ")";
    };

    for (size_t i = 0; i < trace.candidates.size(); ++i) {
        const vdc::cycles::MoveCapTraceCandidate &row = trace.candidates[i];
        out << "candidate idx=" << i << " src_cell=" << row.source_cell_index
            << " src_fi=" << row.source_facet_index << " incident_slot=" << row.incident_slot
            << " delta_cell=" << row.delta_cell_index << " t_fi=" << row.t_facet_idx
            << " tprime_fi=" << row.tprime_facet_idx << " v_local=" << row.v_local
            << " acute=" << (row.acute_dihedral ? 1 : 0) << " dot_nt_ntp=" << row.dot_nt_ntp
            << " strict_mode=" << (row.strict_mode ? 1 : 0)
            << " flag_preserve_orientation=" << row.flag_preserve_orientation
            << " dot_dir_ntp_away=" << row.dot_dir_ntp_away
            << " direction_pass=" << row.direction_pass
            << " accepted_for_bound=" << (row.accepted_for_bound ? 1 : 0)
            << " reason=" << row.reason << " dist=" << row.dist
            << " has_tet=" << (row.has_tet_geometry ? 1 : 0)
            << " w0_vid=" << row.tet_vertex_indices[0] << " w1_vid=" << row.tet_vertex_indices[1]
            << " w2_vid=" << row.tet_vertex_indices[2] << " w3_vid=" << row.tet_vertex_indices[3]
            << " w0=";
        write_point(row.tet_points[0]);
        out << " w1=";
        write_point(row.tet_points[1]);
        out << " w2=";
        write_point(row.tet_points[2]);
        out << " w3=";
        write_point(row.tet_points[3]);
        out << "\n";
    }

    result.wrote = true;
    return result;
}

// -------------------------------------------------------------------------
// Separating-direction normal trace
// -------------------------------------------------------------------------

void dump_sep_dir_normals_trace(const std::filesystem::path &trace_dir,
                                const vdc::cycles::SepDirTrace &ctx) {
    if (trace_dir.empty()) {
        return;
    }

    auto sign_label = [](int s) -> const char * {
        if (s > 0)
            return "POS";
        if (s < 0)
            return "NEG";
        return "INF";
    };
    std::error_code ec;
    std::filesystem::path out_dir(trace_dir);
    std::filesystem::create_directories(out_dir, ec);

    const std::filesystem::path path =
        out_dir / ("sep_dir_v" + std::to_string(ctx.vertex_index) + "_c" +
                   std::to_string(ctx.cycle_index) + ctx.suffix + ".txt");

    std::ofstream out(path);
    if (!out) {
        return;
    }

    out << std::setprecision(17);
    const Point center = ctx.center;
    out << "vertex_index " << ctx.vertex_index << "\n";
    out << "cycle_index " << ctx.cycle_index << "\n";
    out << "center " << center.x() << " " << center.y() << " " << center.z() << "\n";
    out << "cycle_facets_total " << ctx.cycle_facets_size << "\n";
    out << "normals_used " << ctx.normals_used << "\n";
    out << "circumcenter_across_count " << ctx.circumcenter_across_count << "\n";
    out << "normals_point_to_pos_count " << ctx.normals_point_to_pos_count << "\n";
    out << "normals_point_to_neg_count " << ctx.normals_point_to_neg_count << "\n";
    out << "flip_normals_due_to_separation_matrix " << (ctx.flip_normals_for_cycle ? 1 : 0) << "\n";
    out << "num_cycles " << ctx.num_cycles << "\n";
    if (ctx.cycle_index >= 0 && ctx.cycle_index < ctx.num_cycles && !ctx.is_separated.empty()) {
        out << "is_separated_row";
        for (int j = 0; j < ctx.num_cycles; ++j) {
            out << " "
                << static_cast<int>(ctx.is_separated[static_cast<size_t>(ctx.cycle_index)]
                                                    [static_cast<size_t>(j)]);
        }
        out << "\n";
        out << "flip_fail_targets";
        if (ctx.separation_fail_targets.empty()) {
            out << " none";
        } else {
            for (int j : ctx.separation_fail_targets) {
                out << " " << j;
            }
        }
        out << "\n";

        out << "is_separated_matrix:\n";
        for (int i = 0; i < ctx.num_cycles; ++i) {
            out << "  row" << i << ":";
            for (int j = 0; j < ctx.num_cycles; ++j) {
                out << " "
                    << static_cast<int>(
                           ctx.is_separated[static_cast<size_t>(i)][static_cast<size_t>(j)]);
            }
            out << "\n";
        }
    }
    out << "min_sphere_center " << ctx.min_sphere_center.x() << " " << ctx.min_sphere_center.y()
        << " " << ctx.min_sphere_center.z() << "\n";
    out << "min_sphere_center_len " << ctx.center_length << "\n";
    out << "eps_no_direction " << 1e-6 << "\n\n";
    out << "foldover_edge_candidates_ge4 " << ctx.foldover_edge_candidates_ge4 << "\n";
    out << "foldover_edge_selected";
    if (ctx.crossover_found) {
        out << " " << ctx.crossover_v_low << " " << ctx.crossover_v_high
            << " count=" << ctx.crossover_count
            << " incident_on_v0=" << (ctx.crossover_incident_on_v0 ? 1 : 0)
            << " other_vidx=" << ctx.crossover_other_vidx << " dir=(" << ctx.crossover_direction.x()
            << "," << ctx.crossover_direction.y() << "," << ctx.crossover_direction.z() << ")";
    } else {
        out << " none";
    }
    out << "\n";
    out << "foldover_fallback_used 0\n\n";

    // Aggregate statistics about the normal distribution.
    if (!ctx.normals_as_points.empty()) {
        double sx = 0.0, sy = 0.0, sz = 0.0;
        for (const auto &n : ctx.normals_as_points) {
            sx += n.x();
            sy += n.y();
            sz += n.z();
        }
        const double sum_len = std::sqrt(sx * sx + sy * sy + sz * sz);
        out << "sum_normals " << sx << " " << sy << " " << sz << "\n";
        out << "sum_normals_len " << sum_len << "\n";

        double min_pair_dot = 1.0;
        double max_pair_dot = -1.0;
        for (size_t i = 0; i < ctx.normals_as_points.size(); ++i) {
            for (size_t j = i + 1; j < ctx.normals_as_points.size(); ++j) {
                const auto &ni = ctx.normals_as_points[i];
                const auto &nj = ctx.normals_as_points[j];
                const double d = ni.x() * nj.x() + ni.y() * nj.y() + ni.z() * nj.z();
                min_pair_dot = std::min(min_pair_dot, d);
                max_pair_dot = std::max(max_pair_dot, d);
            }
        }
        out << "min_pair_dot " << min_pair_dot << "\n";
        out << "max_pair_dot " << max_pair_dot << "\n\n";
    }

    out << "facet_normals:\n";
    for (const auto &e : ctx.entries) {
        out << "facet cell=" << e.cell_index << " fi=" << e.facet_index
            << " cell_sign=" << sign_label(e.cell_sign) << " vids=(" << e.facet_vertex_indices[0]
            << "," << e.facet_vertex_indices[1] << "," << e.facet_vertex_indices[2] << ")"
            << " p0=(" << e.facet_points[0].x() << "," << e.facet_points[0].y() << ","
            << e.facet_points[0].z() << ")"
            << " p1=(" << e.facet_points[1].x() << "," << e.facet_points[1].y() << ","
            << e.facet_points[1].z() << ")"
            << " p2=(" << e.facet_points[2].x() << "," << e.facet_points[2].y() << ","
            << e.facet_points[2].z() << ")"
            << " opp=" << e.opposite_vertex_index << " opp_p=(" << e.opposite_point.x() << ","
            << e.opposite_point.y() << "," << e.opposite_point.z() << ")"
            << " n=(" << e.normal.x() << "," << e.normal.y() << "," << e.normal.z() << ")"
            << " dot_to_opp=" << e.dot_to_opposite << " dot_to_circ=" << e.dot_to_circumcenter
            << " normal_flip_applied=" << (e.normal_flip_applied ? 1 : 0)
            << " normal_points_to_cell="
            << (e.normal_points_to_cell_index >= 0 ? std::to_string(e.normal_points_to_cell_index)
                                                   : std::string("INF"))
            << " normal_points_to_sign=" << sign_label(e.normal_points_to_sign)
            << " normal_points_away_tet="
            << (e.normal_points_away_cell_index >= 0
                    ? std::to_string(e.normal_points_away_cell_index)
                    : std::string("INF"))
            << " normal_points_away_sign=" << sign_label(e.normal_points_away_sign) << " nbr_cell="
            << (e.neighbor_cell_index >= 0 ? std::to_string(e.neighbor_cell_index)
                                           : std::string("INF"))
            << " nbr_fi=" << e.neighbor_facet_index << " nbr_sign=" << sign_label(e.neighbor_sign)
            << "\n";
    }
}

void CycleTraceRecorder::record_move_cap_trace(const vdc::cycles::MoveCapTrace &trace) noexcept {
    try {
        if (writes_local_trace_files_for(trace.vertex_index)) {
            const MoveCapTraceWriteResult result =
                write_move_cap_trace_file(trace, config_.selfi_dump_dir);
            if (result.wrote) {
                emit_debug(config_.debug_sink, [&](std::ostream &message) {
                    message << "[DEL-MOVE-CAP-TRACE] v=" << trace.vertex_index
                            << " cycle=" << trace.cycle_index << " file=" << result.path.string()
                            << " candidates=" << result.candidates
                            << " preserve_true=" << result.preserve_true
                            << " direction_keep=" << trace.direction_keep
                            << " direction_skip=" << trace.direction_skip;
                });
            }
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_move_cap_trace(trace);
    }
}

void CycleTraceRecorder::record_simplify_cycle_trace(
    const vdc::cycles::SimplifyCycleTrace &trace) noexcept {
    try {
        if (writes_local_trace_files_for(trace.vertex_index)) {
            write_simplify_cycle_trace(config_.selfi_dump_dir, trace);
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_simplify_cycle_trace(trace);
    }
}

void CycleTraceRecorder::record_sep_dir_trace(const vdc::cycles::SepDirTrace &trace) noexcept {
    try {
        if (writes_local_trace_files_for(trace.vertex_index)) {
            dump_sep_dir_normals_trace(config_.selfi_dump_dir, trace);
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_sep_dir_trace(trace);
    }
}

void CycleTraceRecorder::record_selfi_cycle_metadata(
    const Delaunay &dt, const vdc::cycles::CycleTopology &topology, Vertex_handle vertex,
    const std::vector<Cell_handle> &cell_by_index) noexcept {
    try {
        if (vertex != Vertex_handle() &&
            writes_local_trace_files_for(vertex->info().metadata.id.legacy_value())) {
            maybe_dump_selfi_cycle_metadata(config_.selfi_dump_dir, dt, topology, vertex,
                                            cell_by_index);
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_selfi_cycle_metadata(dt, topology, vertex, cell_by_index);
    }
}

void CycleTraceRecorder::record_selfi_stage(const Delaunay &dt,
                                            const vdc::cycles::CycleTopology &topology,
                                            Vertex_handle vertex,
                                            const std::vector<Point> &cycle_isovertices,
                                            const std::vector<Cell_handle> &cell_by_index,
                                            const char *stage) noexcept {
    try {
        if (vertex != Vertex_handle() &&
            writes_local_trace_files_for(vertex->info().metadata.id.legacy_value())) {
            maybe_dump_selfi_stage(config_.selfi_dump_dir, dt, topology, vertex, cycle_isovertices,
                                   cell_by_index, stage);
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_selfi_stage(dt, topology, vertex, cycle_isovertices, cell_by_index,
                                        stage);
    }
}

void CycleTraceRecorder::record_local_unresolved_trace(
    Vertex_handle vertex, const std::vector<Point> &baseline_positions,
    const std::vector<Point> &geometric_attempt_positions, const Delaunay &dt,
    const vdc::cycles::CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index) noexcept {
    try {
        if (config_.multi_isov_trace && !config_.multi_isov_trace_dir.empty() &&
            vertex != Vertex_handle()) {
            const int vertex_index = vertex->info().metadata.id.legacy_value();
            if (local_unresolved_dumped_vertices_.insert(vertex_index).second) {
                dump_local_multi_isov_trace_case(config_.multi_isov_trace_dir, vertex,
                                                 baseline_positions, geometric_attempt_positions,
                                                 dt, topology, cell_by_index, config_.use_sep_dir,
                                                 config_.debug_sink, this);
            }
        }
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->record_local_unresolved_trace(
            vertex, baseline_positions, geometric_attempt_positions, dt, topology, cell_by_index);
    }
}

void CycleTraceRecorder::finalize_multi_isov_trace(
    const std::vector<Vertex_handle> &multi_cycle_vertices, const Delaunay &dt,
    const vdc::cycles::CycleTopology &topology,
    const std::vector<Cell_handle> &cell_by_index) noexcept {
    try {
        finalize_multi_isov_trace_impl(config_, local_unresolved_dumped_vertices_,
                                       multi_cycle_vertices, dt, topology, cell_by_index, this);
    } catch (...) {
    }
    if (downstream_ != nullptr) {
        downstream_->finalize_multi_isov_trace(multi_cycle_vertices, dt, topology, cell_by_index);
    }
}

} // namespace debug

} // namespace vdc
