#include "vdc/pipeline_stats.h"

#include <cmath>
#include <cstdio>
#include <iomanip>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace vdc {
namespace {

double* phase_elapsed_entry(PipelineStats& stats, PipelinePhase phase)
{
    const auto entry = stats.elapsed_seconds.try_emplace(phase, 0.0);
    return &entry.first->second;
}

double nonnegative_elapsed_seconds(
    ScopedPhaseTimer::TimePoint start_time,
    ScopedPhaseTimer::TimePoint end_time) noexcept
{
    const double elapsed =
        std::chrono::duration<double>(end_time - start_time).count();
    return elapsed < 0.0 ? 0.0 : elapsed;
}

std::string format_seconds(double seconds)
{
    std::ostringstream output;
    output.imbue(std::locale::classic());
    output << std::fixed << std::setprecision(3) << seconds;
    return output.str();
}

bool has_hermite_stats(const PipelineStats& stats)
{
    return stats.hermite_qef_attempted != 0U || stats.hermite_qef_solved != 0U ||
           stats.hermite_ambiguous_fallbacks != 0U || stats.hermite_outside_cube != 0U ||
           stats.hermite_clamped != 0U;
}

} // namespace

const char* pipeline_phase_name(PipelinePhase phase) noexcept
{
    switch (phase) {
    case PipelinePhase::Input:
        return "Input";
    case PipelinePhase::ActiveCubes:
        return "Active cubes";
    case PipelinePhase::Separation:
        return "Separation";
    case PipelinePhase::SiteSelection:
        return "Site selection";
    case PipelinePhase::Delaunay:
        return "Delaunay";
    case PipelinePhase::Refinement:
        return "Refinement";
    case PipelinePhase::CellClassification:
        return "Cell classification";
    case PipelinePhase::CycleTopology:
        return "Cycle topology";
    case PipelinePhase::CycleRepair:
        return "Cycle repair";
    case PipelinePhase::CyclePositioning:
        return "Cycle positioning";
    case PipelinePhase::CycleValidation:
        return "Cycle validation";
    case PipelinePhase::TriangleGeneration:
        return "Triangle generation";
    case PipelinePhase::Output:
        return "Output";
    }
    return "Unknown";
}

double phase_elapsed_seconds(
    const PipelineStats& stats,
    PipelinePhase phase) noexcept
{
    const auto entry = stats.elapsed_seconds.find(phase);
    return entry == stats.elapsed_seconds.end() ? 0.0 : entry->second;
}

ScopedPhaseTimer::ScopedPhaseTimer(PipelineStats& stats, PipelinePhase phase)
    : ScopedPhaseTimer(
          stats,
          phase,
          Clock::now())
{
}

ScopedPhaseTimer::ScopedPhaseTimer(
    PipelineStats& stats,
    PipelinePhase phase,
    TimePoint start_time)
    : ScopedPhaseTimer(
          phase_elapsed_entry(stats, phase),
          nullptr,
          start_time)
{
}

ScopedPhaseTimer::ScopedPhaseTimer(
    double* phase_elapsed,
    double* named_elapsed,
    TimePoint start_time) noexcept
    : phase_elapsed_(phase_elapsed),
      named_elapsed_(named_elapsed),
      start_time_(start_time)
{
}

ScopedPhaseTimer::~ScopedPhaseTimer()
{
    stop();
}

ScopedPhaseTimer::ScopedPhaseTimer(ScopedPhaseTimer&& other) noexcept
    : phase_elapsed_(std::exchange(other.phase_elapsed_, nullptr)),
      named_elapsed_(std::exchange(other.named_elapsed_, nullptr)),
      start_time_(other.start_time_)
{
}

ScopedPhaseTimer& ScopedPhaseTimer::operator=(ScopedPhaseTimer&& other) noexcept
{
    if (this != &other) {
        stop();
        phase_elapsed_ = std::exchange(other.phase_elapsed_, nullptr);
        named_elapsed_ = std::exchange(other.named_elapsed_, nullptr);
        start_time_ = other.start_time_;
    }
    return *this;
}

bool ScopedPhaseTimer::running() const noexcept
{
    return phase_elapsed_ != nullptr || named_elapsed_ != nullptr;
}

double ScopedPhaseTimer::stop() noexcept
{
    return stop_at(Clock::now());
}

double ScopedPhaseTimer::stop_at(TimePoint end_time) noexcept
{
    if (!running()) {
        return 0.0;
    }

    const double elapsed = nonnegative_elapsed_seconds(start_time_, end_time);
    if (phase_elapsed_ != nullptr) {
        *phase_elapsed_ += elapsed;
    }
    if (named_elapsed_ != nullptr) {
        *named_elapsed_ += elapsed;
    }
    phase_elapsed_ = nullptr;
    named_elapsed_ = nullptr;
    return elapsed;
}

ScopedNamedTimer::ScopedNamedTimer(
    double* named_elapsed,
    TimePoint start_time) noexcept
    : named_elapsed_(named_elapsed), start_time_(start_time)
{
}

ScopedNamedTimer::~ScopedNamedTimer()
{
    stop();
}

ScopedNamedTimer::ScopedNamedTimer(ScopedNamedTimer&& other) noexcept
    : named_elapsed_(std::exchange(other.named_elapsed_, nullptr)),
      start_time_(other.start_time_)
{
}

ScopedNamedTimer& ScopedNamedTimer::operator=(ScopedNamedTimer&& other) noexcept
{
    if (this != &other) {
        stop();
        named_elapsed_ = std::exchange(other.named_elapsed_, nullptr);
        start_time_ = other.start_time_;
    }
    return *this;
}

bool ScopedNamedTimer::running() const noexcept
{
    return named_elapsed_ != nullptr;
}

double ScopedNamedTimer::stop() noexcept
{
    return stop_at(Clock::now());
}

double ScopedNamedTimer::stop_at(TimePoint end_time) noexcept
{
    if (!running()) {
        return 0.0;
    }

    const double elapsed = nonnegative_elapsed_seconds(start_time_, end_time);
    *named_elapsed_ += elapsed;
    named_elapsed_ = nullptr;
    return elapsed;
}

struct PipelineMetrics::Impl {
    struct TimerNode {
        explicit TimerNode(std::string timer_name, TimerNode* parent_node)
            : name(std::move(timer_name)), parent(parent_node)
        {
        }

        [[nodiscard]] double elapsed_at(
            ScopedPhaseTimer::TimePoint now) const noexcept
        {
            if (!running) {
                return elapsed_seconds;
            }
            return elapsed_seconds +
                   nonnegative_elapsed_seconds(start_time, now);
        }

        std::string name;
        TimerNode* parent = nullptr;
        double elapsed_seconds = 0.0;
        bool running = false;
        ScopedPhaseTimer::TimePoint start_time{};
        std::vector<std::unique_ptr<TimerNode>> children;
    };

    Impl() : root("ROOT", nullptr), stats(&owned_stats) {}
    explicit Impl(PipelineStats& external_stats)
        : root("ROOT", nullptr), stats(&external_stats)
    {
    }

    [[nodiscard]] TimerNode* find_timer(
        TimerNode& node,
        const std::string& timer_name) noexcept
    {
        if (node.name == timer_name) {
            return &node;
        }
        for (const auto& child : node.children) {
            if (TimerNode* result = find_timer(*child, timer_name)) {
                return result;
            }
        }
        return nullptr;
    }

    [[nodiscard]] const TimerNode* find_timer(
        const TimerNode& node,
        const std::string& timer_name) const noexcept
    {
        if (node.name == timer_name) {
            return &node;
        }
        for (const auto& child : node.children) {
            if (const TimerNode* result = find_timer(*child, timer_name)) {
                return result;
            }
        }
        return nullptr;
    }

    [[nodiscard]] TimerNode* resolve_parent(
        const std::string& parent_name) noexcept
    {
        if (parent_name.empty()) {
            return &root;
        }
        TimerNode* parent = find_timer(root, parent_name);
        return parent == nullptr ? &root : parent;
    }

    [[nodiscard]] TimerNode* direct_child(
        TimerNode& parent,
        const std::string& timer_name) noexcept
    {
        for (const auto& child : parent.children) {
            if (child->name == timer_name) {
                return child.get();
            }
        }
        return nullptr;
    }

    [[nodiscard]] TimerNode& ensure_timer(
        const std::string& timer_name,
        const std::string& parent_name)
    {
        TimerNode* parent = resolve_parent(parent_name);
        if (TimerNode* existing = direct_child(*parent, timer_name)) {
            return *existing;
        }
        auto timer = std::make_unique<TimerNode>(timer_name, parent);
        TimerNode* result = timer.get();
        parent->children.push_back(std::move(timer));
        return *result;
    }

    void render_node(
        std::ostream& output,
        const TimerNode& node,
        int indent,
        bool is_last_child,
        ScopedPhaseTimer::TimePoint now) const
    {
        output << "[TIMING] ";
        if (indent > 0) {
            for (int level = 0; level < indent; ++level) {
                output << ' ';
            }
            output << (is_last_child ? "└─ " : "├─ ");
        }
        output << node.name << " (" << format_seconds(node.elapsed_at(now))
               << " s)\n";

        for (std::size_t index = 0; index < node.children.size(); ++index) {
            render_node(
                output,
                *node.children[index],
                indent + 1,
                index + 1 == node.children.size(),
                now);
        }
    }

    PipelineStats owned_stats;
    TimerNode root;
    PipelineStats* stats = nullptr;
};

PipelineMetrics::PipelineMetrics() : impl_(std::make_unique<Impl>()) {}

PipelineMetrics::PipelineMetrics(PipelineStats& stats)
    : impl_(std::make_unique<Impl>(stats))
{
}

PipelineMetrics::~PipelineMetrics() = default;

PipelineMetrics::PipelineMetrics(PipelineMetrics&& other) noexcept = default;

PipelineMetrics& PipelineMetrics::operator=(PipelineMetrics&& other) noexcept =
    default;

PipelineStats& PipelineMetrics::stats() noexcept
{
    return *impl_->stats;
}

const PipelineStats& PipelineMetrics::stats() const noexcept
{
    return *impl_->stats;
}

ScopedPhaseTimer PipelineMetrics::measure_phase(PipelinePhase phase)
{
    return ScopedPhaseTimer(
        phase_elapsed_entry(stats(), phase),
        nullptr,
        ScopedPhaseTimer::Clock::now());
}

ScopedPhaseTimer PipelineMetrics::measure_phase(
    PipelinePhase phase,
    const std::string& timer_name,
    const std::string& parent_name)
{
    Impl::TimerNode& named_timer =
        impl_->ensure_timer(timer_name, parent_name);
    return ScopedPhaseTimer(
        phase_elapsed_entry(stats(), phase),
        &named_timer.elapsed_seconds,
        ScopedPhaseTimer::Clock::now());
}

ScopedNamedTimer PipelineMetrics::measure_named(
    const std::string& timer_name,
    const std::string& parent_name)
{
    Impl::TimerNode& timer = impl_->ensure_timer(timer_name, parent_name);
    return ScopedNamedTimer(
        &timer.elapsed_seconds,
        ScopedNamedTimer::Clock::now());
}

void PipelineMetrics::start_timer(
    const std::string& timer_name,
    const std::string& parent_name)
{
    Impl::TimerNode& timer = impl_->ensure_timer(timer_name, parent_name);
    if (!timer.running) {
        timer.start_time = ScopedPhaseTimer::Clock::now();
        timer.running = true;
    }
}

void PipelineMetrics::stop_timer(
    const std::string& timer_name,
    const std::string& parent_name) noexcept
{
    Impl::TimerNode* parent = impl_->resolve_parent(parent_name);
    Impl::TimerNode* timer = impl_->direct_child(*parent, timer_name);
    if (timer == nullptr) {
        timer = impl_->find_timer(impl_->root, timer_name);
    }
    if (timer != nullptr && timer->running) {
        timer->elapsed_seconds += nonnegative_elapsed_seconds(
            timer->start_time,
            ScopedPhaseTimer::Clock::now());
        timer->running = false;
    }
}

void PipelineMetrics::record_timer(
    const std::string& timer_name,
    double elapsed_seconds,
    const std::string& parent_name)
{
    if (!std::isfinite(elapsed_seconds) || elapsed_seconds < 0.0) {
        throw std::invalid_argument(
            "timer duration must be finite and nonnegative");
    }
    Impl::TimerNode& timer = impl_->ensure_timer(timer_name, parent_name);
    timer.elapsed_seconds += elapsed_seconds;
}

void PipelineMetrics::clear_timings()
{
    stats().elapsed_seconds.clear();
    impl_->root.children.clear();
}

void PipelineMetrics::render_legacy_timing_report(std::ostream& output) const
{
    output << "\n====Execution Timing Stats====\n";
    const ScopedPhaseTimer::TimePoint now = ScopedPhaseTimer::Clock::now();

    const Impl::TimerNode* total_processing = nullptr;
    for (const auto& child : impl_->root.children) {
        if (child->name == "Total Processing") {
            total_processing = child.get();
            break;
        }
    }

    if (total_processing != nullptr) {
        for (std::size_t index = 0;
             index < total_processing->children.size();
             ++index) {
            impl_->render_node(
                output,
                *total_processing->children[index],
                0,
                index + 1 == total_processing->children.size(),
                now);
        }
        output << "==============================\n";
        output << "Total Processing Time: "
               << format_seconds(total_processing->elapsed_at(now))
               << " seconds\n";
        output << "==============================\n";
        return;
    }

    double total = 0.0;
    for (std::size_t index = 0; index < impl_->root.children.size(); ++index) {
        const Impl::TimerNode& child = *impl_->root.children[index];
        impl_->render_node(
            output,
            child,
            0,
            index + 1 == impl_->root.children.size(),
            now);
        total += child.elapsed_at(now);
    }
    output << "==============================\n";
    output << "Total Processing Time: " << format_seconds(total)
           << " seconds\n";
    output << "==============================\n";
}

void render_legacy_timing_report(
    std::ostream& output,
    const PipelineMetrics& metrics)
{
    metrics.render_legacy_timing_report(output);
}

void render_legacy_summary_report(
    std::ostream& output,
    const PipelineStats& stats)
{
    output << "\n[SUMMARY] Run statistics (Delaunay-based)\n";
    output << "  Active cubes: " << stats.active_cubes << '\n';
    output << "  Input sites: " << stats.input_sites
           << " (merged sites: " << stats.merged_sites << ")\n";
    if (has_hermite_stats(stats)) {
        output << "  Hermite QEF: " << stats.hermite_qef_solved << "/"
               << stats.hermite_qef_attempted
               << " solved (ambiguous fallbacks: " << stats.hermite_ambiguous_fallbacks
               << ", outside cube: " << stats.hermite_outside_cube
               << ", clamped: " << stats.hermite_clamped << ")\n";
    }
    output << "  Delaunay finite vertices: " << stats.delaunay_vertices
           << ", finite cells: " << stats.delaunay_cells << '\n';
    output << "  Isosurface facets: " << stats.marked_facets << '\n';
    output << "  Total facet cycles: " << stats.cycles
           << " (multi-cycle vertices: " << stats.multi_cycle_vertices
           << ")\n";
    output << "  Unresolved geometry cases: "
           << stats.unresolved_geometry_cases << '\n';
    output << "  Iso-surface vertices: " << stats.mesh_vertices
           << ", triangles: " << stats.mesh_triangles << '\n';
}

namespace {

// Minimal JSON string escaping: quotes, backslashes, and control characters.
std::string json_escape(const std::string& value)
{
    std::string escaped;
    escaped.reserve(value.size());
    for (const char ch : value) {
        switch (ch) {
        case '"':
            escaped += "\\\"";
            break;
        case '\\':
            escaped += "\\\\";
            break;
        case '\n':
            escaped += "\\n";
            break;
        case '\r':
            escaped += "\\r";
            break;
        case '\t':
            escaped += "\\t";
            break;
        default:
            if (static_cast<unsigned char>(ch) < 0x20U) {
                char buffer[8];
                std::snprintf(buffer, sizeof(buffer), "\\u%04x",
                              static_cast<unsigned>(static_cast<unsigned char>(ch)));
                escaped += buffer;
            } else {
                escaped += ch;
            }
            break;
        }
    }
    return escaped;
}

// Shortest deterministic round-trip double formatting.
std::string json_double(const double value)
{
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%.17g", value);
    return buffer;
}

} // namespace

void render_pipeline_stats_json(
    std::ostream& output,
    const PipelineStats& stats,
    const StatsJsonContext& context)
{
    output << "{\n";
    output << "  \"schema_version\": 1,\n";
    output << "  \"tool\": \"" << json_escape(context.tool) << "\",\n";
    output << "  \"input\": \"" << json_escape(context.input_path) << "\",\n";
    output << "  \"output\": \"" << json_escape(context.output_path) << "\",\n";
    output << "  \"isovalue\": " << json_double(context.isovalue) << ",\n";
    output << "  \"stats\": {\n";
    output << "    \"active_cubes\": " << stats.active_cubes << ",\n";
    output << "    \"input_sites\": " << stats.input_sites << ",\n";
    output << "    \"merged_sites\": " << stats.merged_sites << ",\n";
    if (has_hermite_stats(stats)) {
        output << "    \"hermite_qef_attempted\": " << stats.hermite_qef_attempted << ",\n";
        output << "    \"hermite_qef_solved\": " << stats.hermite_qef_solved << ",\n";
        output << "    \"hermite_ambiguous_fallbacks\": "
               << stats.hermite_ambiguous_fallbacks << ",\n";
        output << "    \"hermite_outside_cube\": " << stats.hermite_outside_cube << ",\n";
        output << "    \"hermite_clamped\": " << stats.hermite_clamped << ",\n";
    }
    output << "    \"delaunay_vertices\": " << stats.delaunay_vertices << ",\n";
    output << "    \"delaunay_cells\": " << stats.delaunay_cells << ",\n";
    output << "    \"marked_facets\": " << stats.marked_facets << ",\n";
    output << "    \"cycles\": " << stats.cycles << ",\n";
    output << "    \"multi_cycle_vertices\": " << stats.multi_cycle_vertices << ",\n";
    output << "    \"unresolved_geometry_cases\": " << stats.unresolved_geometry_cases << ",\n";
    output << "    \"mesh_vertices\": " << stats.mesh_vertices << ",\n";
    output << "    \"mesh_triangles\": " << stats.mesh_triangles << "\n";
    output << "  },\n";
    output << "  \"phase_seconds\": {";
    double total = 0.0;
    bool first_phase = true;
    for (const auto& [phase, seconds] : stats.elapsed_seconds) {
        if (!first_phase) {
            output << ',';
        }
        first_phase = false;
        output << "\n    \"" << pipeline_phase_name(phase) << "\": " << json_double(seconds);
        total += seconds;
    }
    if (!first_phase) {
        output << "\n  ";
    }
    output << "},\n";
    output << "  \"total_seconds\": " << json_double(total) << "\n";
    output << "}\n";
}

} // namespace vdc
