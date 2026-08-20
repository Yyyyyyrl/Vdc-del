//! @file vdc_debug.h
//! @brief Debugging utilities, logging, and dump helpers.

#ifndef VDC_DEBUG_INTERNAL_H
#define VDC_DEBUG_INTERNAL_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_observer.h"
#include "cycles/cycle_types.h"
#include "processing/vdc_grid.h"
#include "vdc/diagnostics.h"
#include "vdc/mesh.h"
#include "vdc/site_selection_options.h"

#include <array>
#include <filesystem>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vdc::cycles {
struct CycleIsovertexOptions;
struct CycleTopology;
} // namespace vdc::cycles

namespace vdc {

struct ModifyCyclesResult;

namespace debug {

struct DumpOptions {
    std::string input_path;
    float isovalue = 0.0F;
    bool supersampling_requested = false;
    int supersample_factor = 1;
    bool legacy_separation_enabled = false;
    int legacy_separation_distance = 1;
    int legacy_separation_splits = 0;
    bool multiple_isovertices = true;
    SitePlacement site_placement = SitePlacement::IsoCrossingCentroid;
    bool cycle_repair_enabled = true;
    int multicycle_vertex_index = -1;
};

inline constexpr const char *kDebugRawStderrCode = "debug.raw.stderr";
inline constexpr const char *kProgressRawStdoutCode = "progress.raw.stdout";
inline constexpr const char *kOutputRawStdoutCode = "output.raw.stdout";
inline constexpr const char *kOutputRawStderrCode = "output.raw.stderr";

//! Emit one already-formatted legacy line through a run-owned diagnostic sink.
void emit_raw(vdc::DiagnosticSink *sink, vdc::DiagnosticSeverity severity, const char *code,
              std::string message);

template <typename Writer>
void emit_formatted(vdc::DiagnosticSink *sink, vdc::DiagnosticSeverity severity, const char *code,
                    Writer &&writer) {
    if (sink == nullptr) {
        return;
    }
    std::ostringstream message;
    std::forward<Writer>(writer)(message);
    emit_raw(sink, severity, code, message.str());
}

template <typename Writer> void emit_debug(vdc::DiagnosticSink *sink, Writer &&writer) {
    emit_formatted(sink, vdc::DiagnosticSeverity::Info, kDebugRawStderrCode,
                   std::forward<Writer>(writer));
}

template <typename Writer> void emit_progress(vdc::DiagnosticSink *sink, Writer &&writer) {
    emit_formatted(sink, vdc::DiagnosticSeverity::Info, kProgressRawStdoutCode,
                   std::forward<Writer>(writer));
}

template <typename Writer> void emit_output_stdout(vdc::DiagnosticSink *sink, Writer &&writer) {
    emit_formatted(sink, vdc::DiagnosticSeverity::Info, kOutputRawStdoutCode,
                   std::forward<Writer>(writer));
}

template <typename Writer>
void emit_output_stderr(vdc::DiagnosticSink *sink, vdc::DiagnosticSeverity severity,
                        Writer &&writer) {
    emit_formatted(sink, severity, kOutputRawStderrCode, std::forward<Writer>(writer));
}

void dump_site_selection_json(const std::filesystem::path &path, const vdc::ScalarGrid &grid,
                              float isovalue, int sep_dist, int sep_split,
                              const std::vector<Cube> &pre_sep, const std::vector<Cube> &post_sep,
                              vdc::DiagnosticSink *output_sink = nullptr);

void dump_isosurface_facet_example_json(const std::filesystem::path &path,
                                        const DumpOptions &options, const Delaunay &dt,
                                        vdc::DiagnosticSink *output_sink = nullptr);

void dump_multicycle_vertex_example_json(const std::filesystem::path &path,
                                         const DumpOptions &options, const Delaunay &dt,
                                         const vdc::cycles::CycleTopology &topology,
                                         vdc::DiagnosticSink *output_sink = nullptr);

void write_delv_off(const Delaunay &dt, const std::string &filename, bool has_bbox = false,
                    const double *bbox_min = nullptr, const double *bbox_max = nullptr,
                    const std::array<double, 3> &vertex_scale = std::array<double, 3>{1.0, 1.0,
                                                                                      1.0},
                    vdc::DiagnosticSink *output_sink = nullptr);

void dump_duplicate_isovertex_positions(
    const std::filesystem::path &trace_root, const vdc::Mesh &mesh,
    const std::vector<vdc::cycles::CycleAssignment> &vertex_sources,
    const std::array<double, 3> &vertex_scale);

void dump_isovertex_map_txt(const std::filesystem::path &path, const vdc::Mesh &mesh,
                            const std::vector<vdc::cycles::CycleAssignment> &vertex_sources,
                            const std::array<double, 3> &vertex_scale,
                            vdc::DiagnosticSink *output_sink = nullptr);

std::string prepare_multi_isov_trace_dir(const char *argv0, const DumpOptions &options,
                                         vdc::DiagnosticSink *output_sink = nullptr);

bool cycle_topology_snapshot_requested() noexcept;
bool zero_cycle_repair_budget_requested();

void dump_cycle_topology_snapshot(const Delaunay &triangulation,
                                  const vdc::cycles::CycleTopology &topology,
                                  const std::string &stage);

void dump_cycle_repair_result(const ModifyCyclesResult &result);

//! Run-owned trace configuration captured once at the extraction boundary.
struct CycleTraceConfig {
    std::unordered_set<int> traced_vertices;
    std::filesystem::path selfi_dump_dir;
    bool log_unresolved_vertices = false;
    bool log_within_cycle_vertices = false;
    bool intersection_details = false;
    bool multi_isov_trace = false;
    std::string multi_isov_trace_dir;
    bool use_sep_dir = false;
    vdc::DiagnosticSink *debug_sink = nullptr;
    vdc::DiagnosticSink *progress_sink = nullptr;
};

[[nodiscard]] CycleTraceConfig
cycle_trace_config_from_environment(const vdc::cycles::CycleIsovertexOptions &options) noexcept;

//! Behavior-neutral trace sink. It may serialize observations but cannot affect decisions.
class CycleTraceRecorder final : public vdc::cycles::CycleResolutionObserver {
  public:
    explicit CycleTraceRecorder(
        CycleTraceConfig config,
        vdc::cycles::CycleResolutionObserver *downstream = nullptr) noexcept;

    [[nodiscard]] bool enabled() const noexcept;
    [[nodiscard]] bool traces_vertex(int vertex_index) const noexcept override;
    [[nodiscard]] bool traces_intersection_details() const noexcept override;
    [[nodiscard]] bool logs_unresolved_vertices() const noexcept override;
    [[nodiscard]] bool logs_within_cycle_vertices() const noexcept override;

    void record_positioning_plan(const vdc::cycles::PositioningPlan &plan) noexcept override;
    void record_move_cap_trace(const vdc::cycles::MoveCapTrace &trace) noexcept override;
    void
    record_simplify_cycle_trace(const vdc::cycles::SimplifyCycleTrace &trace) noexcept override;
    void record_sep_dir_trace(const vdc::cycles::SepDirTrace &trace) noexcept override;
    void
    record_selfi_cycle_metadata(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                Vertex_handle vertex,
                                const std::vector<Cell_handle> &cell_by_index) noexcept override;
    void record_selfi_stage(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                            Vertex_handle vertex, const std::vector<Point> &cycle_isovertices,
                            const std::vector<Cell_handle> &cell_by_index,
                            const char *stage) noexcept override;
    void
    record_local_unresolved_trace(Vertex_handle vertex,
                                  const std::vector<Point> &baseline_positions,
                                  const std::vector<Point> &geometric_attempt_positions,
                                  const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                  const std::vector<Cell_handle> &cell_by_index) noexcept override;
    void finalize_multi_isov_trace(const std::vector<Vertex_handle> &multi_cycle_vertices,
                                   const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                   const std::vector<Cell_handle> &cell_by_index) noexcept override;
    void write_stage(const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                     vdc::cycles::Stage stage,
                     const vdc::cycles::IsovertexComputationStats &statistics,
                     const vdc::cycles::PassSummary &pass = {}) const noexcept override;

  private:
    [[nodiscard]] bool writes_local_trace_files_for(int vertex_index) const noexcept;

    CycleTraceConfig config_;
    vdc::cycles::CycleResolutionObserver *downstream_ = nullptr;
    std::unordered_set<int> local_unresolved_dumped_vertices_;
};

void maybe_dump_selfi_stage(const std::filesystem::path &trace_dir, const Delaunay &dt,
                            const vdc::cycles::CycleTopology &topology, Vertex_handle v,
                            const std::vector<Point> &cycle_isovertices,
                            const std::vector<Cell_handle> &cell_by_index, const char *stage);

void maybe_dump_selfi_cycle_metadata(const std::filesystem::path &trace_dir, const Delaunay &dt,
                                     const vdc::cycles::CycleTopology &topology, Vertex_handle v,
                                     const std::vector<Cell_handle> &cell_by_index);

// simple_multi_failures-style dumps for multi-cycle failures.
void dump_simple_multi_failure_stage(const std::filesystem::path &out_dir, Vertex_handle v,
                                     const std::vector<Point> &cycle_isovertices,
                                     const Delaunay &dt, const vdc::cycles::CycleTopology &topology,
                                     const std::vector<Cell_handle> &cell_by_index,
                                     const char *stage);

void dump_multi_isov_trace_case(const std::filesystem::path &out_dir, Vertex_handle v,
                                const std::vector<Point> &baseline_positions, const Delaunay &dt,
                                const vdc::cycles::CycleTopology &topology,
                                const std::vector<Cell_handle> &cell_by_index, bool use_sep_dir,
                                vdc::DiagnosticSink *debug_sink = nullptr,
                                vdc::cycles::CycleResolutionObserver *observer = nullptr);

//! Persist the local unresolved trace bundle below `<trace_root>/local`.
void dump_local_multi_isov_trace_case(const std::string &trace_root, Vertex_handle v,
                                      const std::vector<Point> &baseline_positions,
                                      const std::vector<Point> &geometric_attempt_positions,
                                      const Delaunay &dt,
                                      const vdc::cycles::CycleTopology &topology,
                                      const std::vector<Cell_handle> &cell_by_index,
                                      bool use_sep_dir, vdc::DiagnosticSink *debug_sink = nullptr,
                                      vdc::cycles::CycleResolutionObserver *observer = nullptr);

} // namespace debug

} // namespace vdc

#endif // VDC_DEBUG_INTERNAL_H
