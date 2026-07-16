//! @file vdc_isovertex_snapshot.cpp

#include "vdc_isovertex_snapshot.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>

namespace vdc::isovertex_snapshot {
namespace {

std::string f64_bits(double value) {
    static_assert(sizeof(double) == sizeof(std::uint64_t));
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    std::ostringstream out;
    out << "0x" << std::hex << std::setfill('0') << std::setw(16) << bits;
    return out.str();
}

std::string f32_bits(float value) {
    static_assert(sizeof(float) == sizeof(std::uint32_t));
    std::uint32_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    std::ostringstream out;
    out << "0x" << std::hex << std::setfill('0') << std::setw(8) << bits;
    return out.str();
}

const char* json_bool(bool value) {
    return value ? "true" : "false";
}

std::string stage_name(
    vdc::cycles::Stage stage,
    const vdc::cycles::PassSummary& pass) {
    switch (stage) {
        case vdc::cycles::Stage::POSITIONING:
            return "positioning";
        case vdc::cycles::Stage::STAGE2_MULTICYCLE:
            if (pass.present && pass.pass > 0) {
                return "stage2-pass-" + std::to_string(pass.pass) + "-multicycle";
            }
            return {};
        case vdc::cycles::Stage::STAGE2_FOLDOVER:
            if (pass.present && pass.pass > 0) {
                return "stage2-pass-" + std::to_string(pass.pass) + "-foldover";
            }
            return {};
        case vdc::cycles::Stage::FINAL:
            return "final";
    }
    return {};
}

const char* placement_name(vdc::cycles::Placement placement) noexcept {
    switch (placement) {
        case vdc::cycles::Placement::SITE_FALLBACK:
            return "site-fallback";
        case vdc::cycles::Placement::SEPARATION_DIRECTION:
            return "separation-direction";
        case vdc::cycles::Placement::CROSSOVER_DIRECTION:
            return "crossover-direction";
        case vdc::cycles::Placement::CROSSOVER_SITE:
            return "crossover-site";
        case vdc::cycles::Placement::FORCED_SITE:
            return "forced-site";
    }
    return "unknown";
}

struct VertexSnapshot {
    int vertex = -1;
    Point center;
    std::vector<Point> positions;
    std::vector<std::size_t> facet_counts;
};

std::vector<VertexSnapshot> collect_vertices(const Delaunay &dt,
                                             const vdc::cycles::CycleTopology &topology) {
    std::vector<VertexSnapshot> vertices;
    vertices.reserve(static_cast<std::size_t>(dt.number_of_vertices()));
    for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
        if (!vit->info().active || vit->info().is_dummy()) {
            continue;
        }
        const auto *cycles = topology.cycles(vit->info().metadata.id);
        const auto& positions = vit->info().cycle_isovertices;
        if (cycles == nullptr || cycles->empty() || positions.size() != cycles->size()) {
            continue;
        }
        VertexSnapshot vertex;
        vertex.vertex = vit->info().metadata.id.legacy_value();
        vertex.center = vit->point();
        vertex.positions = positions;
        vertex.facet_counts.reserve(cycles->size());
        for (const auto &cycle : *cycles) {
            vertex.facet_counts.push_back(cycle.facets.size());
        }
        vertices.push_back(std::move(vertex));
    }
    std::sort(vertices.begin(), vertices.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.vertex < rhs.vertex;
    });
    return vertices;
}

void write_vec3_f64(std::ostream& out, const std::array<double, 3>& value) {
    out << "[\"" << f64_bits(value[0]) << "\",\"" << f64_bits(value[1])
        << "\",\"" << f64_bits(value[2]) << "\"]";
}

void write_vec3_f32(std::ostream& out, const std::array<float, 3>& value) {
    out << "[\"" << f32_bits(value[0]) << "\",\"" << f32_bits(value[1])
        << "\",\"" << f32_bits(value[2]) << "\"]";
}

void write_point(std::ostream& out, const Point& point) {
    out << "[\"" << f64_bits(point.x()) << "\",\"" << f64_bits(point.y())
        << "\",\"" << f64_bits(point.z()) << "\"]";
}

void write_phase_position(
    std::ostream& out,
    const vdc::cycles::PhasePosition& phase) {
    out << "{\"applicable\":" << json_bool(phase.applicable) << ",\"position_f64\":[\""
        << f64_bits(phase.x) << "\",\"" << f64_bits(phase.y) << "\",\""
        << f64_bits(phase.z) << "\"]}";
}

} // namespace

Recorder::Recorder(const Options& options) noexcept : options_(options) {
    try {
        const char* configured = std::getenv("VDC_ISOVERTEX_SNAPSHOT_DIR");
        if (configured == nullptr || configured[0] == '\0') {
            return;
        }
        output_dir_ = std::filesystem::path(configured);
        std::error_code error;
        std::filesystem::create_directories(output_dir_, error);
        enabled_ = !error && std::filesystem::is_directory(output_dir_, error) && !error;
    } catch (...) {
        enabled_ = false;
        output_dir_.clear();
    }
}

void Recorder::record_positioning_plan(
    const vdc::cycles::PositioningPlan& plan) noexcept {
    if (!enabled_) {
        return;
    }
    try {
        plans_.push_back(plan);
    } catch (...) {
        // Characterization output must never alter extraction behavior.
    }
}

void Recorder::write_stage(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                           vdc::cycles::Stage stage,
                           const vdc::cycles::IsovertexComputationStats &statistics,
                           const vdc::cycles::PassSummary &pass) const noexcept {
    if (!enabled_) {
        return;
    }

    try {
        const std::string name = stage_name(stage, pass);
        if (name.empty()) {
            return;
        }
        const std::vector<VertexSnapshot> vertices = collect_vertices(dt, topology);
        std::vector<vdc::cycles::PositioningPlan> plans = plans_;
        std::sort(plans.begin(), plans.end(), [](const auto& lhs, const auto& rhs) {
            if (lhs.vertex != rhs.vertex) {
                return lhs.vertex < rhs.vertex;
            }
            return lhs.cycle < rhs.cycle;
        });
        std::ostringstream out;
        out << "{\n";
        out << "  \"schema\":\"vdc-isovertex-snapshot-v2\",\n";
        out << "  \"stage\":\"" << name << "\",\n";
        out << "  \"options\":{";
        out << "\"position_multi_isov_on_delv\":" << json_bool(options_.position_multi_isov_on_delv) << ',';
        out << "\"foldover\":" << json_bool(options_.foldover) << ',';
        out << "\"use_sep_dir\":" << json_bool(options_.use_sep_dir) << ',';
        out << "\"move_cap\":" << json_bool(options_.move_cap) << ',';
        out << "\"move_cap_strict\":" << json_bool(options_.move_cap_strict) << ',';
        out << "\"sep_split\":" << options_.sep_split << ',';
        out << "\"supersample_r\":" << options_.supersample_r << ',';
        out << "\"site_sep_dist_f64\":\"" << f64_bits(options_.site_sep_dist) << "\"},\n";

        out << "  \"pass\":";
        if (!pass.present) {
            out << "null,\n";
        } else {
            out << '{';
            out << "\"index\":" << pass.pass << ',';
            out << "\"any_changed\":" << json_bool(pass.any_changed) << ',';
            out << "\"multicycle\":{";
            out << "\"detected\":" << pass.multicycle_detected << ',';
            out << "\"resolved\":" << pass.multicycle_resolved << ',';
            out << "\"unresolved\":" << pass.multicycle_unresolved << "},";
            out << "\"boundary_foldover\":{";
            out << "\"detected\":" << pass.boundary_foldover_detected << ',';
            out << "\"resolved\":" << pass.boundary_foldover_resolved << ',';
            out << "\"unresolved\":" << pass.boundary_foldover_unresolved << "}},\n";
        }

        out << "  \"statistics\":{";
        out << "\"single_cycle\":" << statistics.single_cycle_count << ',';
        out << "\"multi_cycle\":" << statistics.multi_cycle_count << ',';
        out << "\"self_intersection_detected\":" << statistics.self_intersection_detected << ',';
        out << "\"self_intersection_resolved\":" << statistics.self_intersection_resolved << ',';
        out << "\"self_intersection_unresolved\":" << statistics.self_intersection_unresolved << ',';
        out << "\"had_unresolved\":" << json_bool(statistics.had_unresolved) << ',';
        out << "\"strat_geometric_separation\":" << statistics.strat_geometric_separation << "},\n";

        out << "  \"vertices\":[";
        for (std::size_t vi = 0; vi < vertices.size(); ++vi) {
            if (vi != 0) {
                out << ',';
            }
            const VertexSnapshot& vertex = vertices[vi];
            out << "{\"vertex\":" << vertex.vertex << ",\"center_f64\":";
            write_point(out, vertex.center);
            out << ",\"cycles\":[";
            for (std::size_t ci = 0; ci < vertex.positions.size(); ++ci) {
                if (ci != 0) {
                    out << ',';
                }
                out << "{\"cycle\":" << ci << ",\"facet_count\":" << vertex.facet_counts[ci]
                    << ",\"position_f64\":";
                write_point(out, vertex.positions[ci]);
                out << '}';
            }
            out << "]}";
        }
        out << "],\n";

        out << "  \"positioning_plans\":[";
        for (std::size_t i = 0; i < plans.size(); ++i) {
            if (i != 0) {
                out << ',';
            }
            const vdc::cycles::PositioningPlan& plan = plans[i];
            out << "{\"vertex\":" << plan.vertex << ",\"cycle\":" << plan.cycle;
            out << ",\"cycle_count\":" << plan.cycle_count << ",\"facet_count\":" << plan.facet_count;
            out << ",\"crossover\":{";
            out << "\"candidates_ge4\":" << plan.crossover_candidates_ge4 << ',';
            out << "\"found\":" << json_bool(plan.crossover_found) << ',';
            out << "\"multiplicity\":" << plan.crossover_multiplicity << ',';
            out << "\"vertex_low\":" << plan.crossover_vertex_low << ',';
            out << "\"vertex_high\":" << plan.crossover_vertex_high << ',';
            out << "\"incident_on_owner\":" << json_bool(plan.crossover_incident_on_owner) << ',';
            out << "\"other_vertex\":" << plan.crossover_other_vertex << ",\"direction_f64\":";
            write_vec3_f64(out, plan.crossover_direction);
            out << "},\"separation_direction\":{";
            out << "\"skipped_for_crossover\":" << json_bool(plan.sep_dir_skipped_for_crossover) << ',';
            out << "\"attempted\":" << json_bool(plan.sep_dir_attempted) << ',';
            out << "\"found_original\":" << json_bool(plan.sep_dir_found_original) << ",\"original_f32\":";
            write_vec3_f32(out, plan.sep_dir_original);
            out << ",\"simplify_attempted\":" << json_bool(plan.simplify_attempted) << ',';
            out << "\"simplified_facet_count\":" << plan.simplified_facet_count << ',';
            out << "\"found_simplified\":" << json_bool(plan.sep_dir_found_simplified) << ",\"simplified_f32\":";
            write_vec3_f32(out, plan.sep_dir_simplified);
            out << ",\"found_final\":" << json_bool(plan.sep_dir_found_final) << ",\"final_f32\":";
            write_vec3_f32(out, plan.sep_dir_final);
            out << "},\"move_cap\":{";
            out << "\"enabled\":" << json_bool(plan.move_cap_enabled) << ',';
            out << "\"strict\":" << json_bool(plan.move_cap_strict) << ',';
            out << "\"bound_finite\":" << json_bool(plan.move_cap_bound_finite) << ',';
            out << "\"clamped_radius\":" << json_bool(plan.move_cap_clamped_radius) << ',';
            out << "\"directional\":" << json_bool(plan.directional_cap_applied) << ',';
            out << "\"sphere_radius_f64\":\"" << f64_bits(plan.sphere_radius) << "\",";
            out << "\"maxdist_f64\":\"" << f64_bits(plan.move_cap_maxdist) << "\",";
            out << "\"cap_radius_f64\":\"" << f64_bits(plan.cap_radius) << "\",";
            out << "\"acute_dihedral_constraints\":" << plan.acute_dihedral_constraints << ',';
            out << "\"strict_preserve_hits\":" << plan.strict_preserve_hits << ',';
            out << "\"strict_preserve_rejects\":" << plan.strict_preserve_rejects << ',';
            out << "\"direction_keep\":" << plan.direction_keep << ',';
            out << "\"direction_skip\":" << plan.direction_skip << "},";
            out << "\"placement\":\"" << placement_name(plan.placement) << "\",";
            out << "\"orientation_gate_moved_to_site\":" << json_bool(plan.orientation_gate_moved_to_site) << ',';
            out << "\"phase_positions\":{";
            out << "\"site\":";
            write_phase_position(out, plan.site);
            out << ",\"after_original_sep_dir\":";
            write_phase_position(out, plan.after_original_sep_dir);
            out << ",\"after_simplified_sep_dir\":";
            write_phase_position(out, plan.after_simplified_sep_dir);
            out << ",\"after_crossover_policy_uncapped\":";
            write_phase_position(out, plan.after_crossover_policy_uncapped);
            out << ",\"after_move_cap_pre_gate\":";
            write_phase_position(out, plan.after_move_cap_pre_gate);
            out << ",\"after_orientation_gate_final\":";
            write_phase_position(out, plan.after_orientation_gate_final);
            out << "}}";
        }
        out << "]\n}\n";

        std::ofstream file(output_dir_ / (name + ".json"), std::ios::binary | std::ios::trunc);
        if (file) {
            const std::string payload = out.str();
            file.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        }
    } catch (...) {
        // Characterization output must never alter extraction behavior.
    }
}

} // namespace vdc::isovertex_snapshot
