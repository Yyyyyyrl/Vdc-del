#ifndef VDC_PIPELINE_STATS_H
#define VDC_PIPELINE_STATS_H

#include <chrono>
#include <cstddef>
#include <iosfwd>
#include <map>
#include <memory>
#include <string>

namespace vdc {

enum class PipelinePhase {
    Input,
    ActiveCubes,
    Separation,
    SiteSelection,
    Delaunay,
    Refinement,
    CellClassification,
    CycleTopology,
    CycleRepair,
    CyclePositioning,
    CycleValidation,
    TriangleGeneration,
    Output,
};

struct PipelineStats {
    std::size_t active_cubes = 0;
    std::size_t input_sites = 0;
    std::size_t merged_sites = 0;
    std::size_t hermite_qef_attempted = 0;
    std::size_t hermite_qef_solved = 0;
    std::size_t hermite_ambiguous_fallbacks = 0;
    std::size_t hermite_outside_cube = 0;
    std::size_t hermite_clamped = 0;
    std::size_t delaunay_vertices = 0;
    std::size_t delaunay_cells = 0;
    std::size_t marked_facets = 0;
    std::size_t cycles = 0;
    std::size_t multi_cycle_vertices = 0;
    std::size_t unresolved_geometry_cases = 0;
    std::size_t mesh_vertices = 0;
    std::size_t mesh_triangles = 0;
    std::map<PipelinePhase, double> elapsed_seconds;
};

[[nodiscard]] const char* pipeline_phase_name(PipelinePhase phase) noexcept;
[[nodiscard]] double phase_elapsed_seconds(
    const PipelineStats& stats,
    PipelinePhase phase) noexcept;

class PipelineMetrics;

// Move-only scope timer that accumulates into one phase total. The constructor
// creates the map entry up front, so stopping and destruction are noexcept.
class ScopedPhaseTimer {
public:
    using Clock = std::chrono::steady_clock;
    using TimePoint = Clock::time_point;

    ScopedPhaseTimer(PipelineStats& stats, PipelinePhase phase);
    ScopedPhaseTimer(
        PipelineStats& stats,
        PipelinePhase phase,
        TimePoint start_time);
    ~ScopedPhaseTimer();

    ScopedPhaseTimer(const ScopedPhaseTimer&) = delete;
    ScopedPhaseTimer& operator=(const ScopedPhaseTimer&) = delete;
    ScopedPhaseTimer(ScopedPhaseTimer&& other) noexcept;
    ScopedPhaseTimer& operator=(ScopedPhaseTimer&& other) noexcept;

    [[nodiscard]] bool running() const noexcept;
    double stop() noexcept;
    double stop_at(TimePoint end_time) noexcept;

private:
    friend class PipelineMetrics;

    ScopedPhaseTimer(
        double* phase_elapsed,
        double* named_elapsed,
        TimePoint start_time) noexcept;

    double* phase_elapsed_ = nullptr;
    double* named_elapsed_ = nullptr;
    TimePoint start_time_{};
};

// RAII counterpart for compatibility-only named timers. A named timer must not
// outlive the PipelineMetrics object that created it.
class ScopedNamedTimer {
public:
    using Clock = ScopedPhaseTimer::Clock;
    using TimePoint = ScopedPhaseTimer::TimePoint;

    ~ScopedNamedTimer();

    ScopedNamedTimer(const ScopedNamedTimer&) = delete;
    ScopedNamedTimer& operator=(const ScopedNamedTimer&) = delete;
    ScopedNamedTimer(ScopedNamedTimer&& other) noexcept;
    ScopedNamedTimer& operator=(ScopedNamedTimer&& other) noexcept;

    [[nodiscard]] bool running() const noexcept;
    double stop() noexcept;
    double stop_at(TimePoint end_time) noexcept;

private:
    friend class PipelineMetrics;

    explicit ScopedNamedTimer(
        double* named_elapsed,
        TimePoint start_time) noexcept;

    double* named_elapsed_ = nullptr;
    TimePoint start_time_{};
};

// All state belongs to one extraction/application run. In addition to the
// stable phase totals, the object owns an insertion-ordered timer tree used to
// preserve legacy CLI timing labels and hierarchy during migration.
class PipelineMetrics {
public:
    PipelineMetrics();
    explicit PipelineMetrics(PipelineStats& stats);
    ~PipelineMetrics();

    PipelineMetrics(const PipelineMetrics&) = delete;
    PipelineMetrics& operator=(const PipelineMetrics&) = delete;
    PipelineMetrics(PipelineMetrics&& other) noexcept;
    PipelineMetrics& operator=(PipelineMetrics&& other) noexcept;

    [[nodiscard]] PipelineStats& stats() noexcept;
    [[nodiscard]] const PipelineStats& stats() const noexcept;

    [[nodiscard]] ScopedPhaseTimer measure_phase(PipelinePhase phase);
    [[nodiscard]] ScopedPhaseTimer measure_phase(
        PipelinePhase phase,
        const std::string& timer_name,
        const std::string& parent_name = {});
    [[nodiscard]] ScopedNamedTimer measure_named(
        const std::string& timer_name,
        const std::string& parent_name = {});

    // These two methods intentionally mirror the old start/stop adapter. A
    // missing parent attaches a timer to the root, and stop_timer falls back to
    // the first matching name, preserving established behavior.
    void start_timer(
        const std::string& timer_name,
        const std::string& parent_name = {});
    void stop_timer(
        const std::string& timer_name,
        const std::string& parent_name = {}) noexcept;

    // Adds a known duration without consulting a clock. This is useful when
    // adapting already-collected timings and makes report tests deterministic.
    void record_timer(
        const std::string& timer_name,
        double elapsed_seconds,
        const std::string& parent_name = {});

    void clear_timings();
    void render_legacy_timing_report(std::ostream& output) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

void render_legacy_timing_report(
    std::ostream& output,
    const PipelineMetrics& metrics);

// Keeps the established summary header, indentation, and paired counter rows
// while sourcing all values from the public run-owned statistics structure.
void render_legacy_summary_report(
    std::ostream& output,
    const PipelineStats& stats);

// Run provenance attached to the machine-readable statistics document.
struct StatsJsonContext {
    std::string tool;
    std::string input_path;
    std::string output_path;
    double isovalue = 0.0;
};

// Serializes counters, per-phase seconds, and provenance as a single JSON
// document (schema_version 1). Phase keys use pipeline_phase_name();
// total_seconds is the sum of the recorded phase durations. The output is
// deterministic for identical inputs so tests can compare it verbatim.
void render_pipeline_stats_json(
    std::ostream& output,
    const PipelineStats& stats,
    const StatsJsonContext& context);

} // namespace vdc

#endif // VDC_PIPELINE_STATS_H
