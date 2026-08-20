#ifndef VDC_PROCESSING_EXTRACTION_INTERNAL_H
#define VDC_PROCESSING_EXTRACTION_INTERNAL_H

#include "vdc/diagnostics.h"
#include "vdc/extraction.h"
#include "vdc/pipeline_stats.h"

#include <array>
#include <cstddef>
#include <string>

namespace vdc::detail {

// Presentation-neutral progress notifications emitted synchronously by the
// extraction orchestrator. The command-line application renders these using
// the established text while library callers normally leave the sink null.
enum class ExtractionProgressKind {
    SupersamplingStarted,
    SupersamplingCompleted,
    BoundaryClamped,
    ActiveCubesStarted,
    ActiveCubesCompleted,
    SeparationStarted,
    SeparationCompleted,
    DelaunayStarted,
    SiteSelectionCompleted,
    RefinementCompleted,
    DelaunayCompleted,
    CellClassificationStarted,
    DihedralFlipStarted,
    DihedralFlipCompleted,
    FacetMarkingStarted,
    FacetMarkingCompleted,
    VertexMarkingStarted,
    VertexMarkingCompleted,
    CycleTopologyStarted,
    PairingCompleted,
    CycleRepairCompleted,
    CyclePositioningStarted,
    TriangleGenerationStarted,
    TriangleGenerationCompleted,
};

struct ExtractionProgressEvent {
    ExtractionProgressKind kind = ExtractionProgressKind::ActiveCubesStarted;
    std::array<std::size_t, 3> dimensions{};
    std::size_t first = 0;
    std::size_t second = 0;
    std::size_t third = 0;
    std::size_t fourth = 0;
};

class ExtractionProgressSink {
public:
    virtual ~ExtractionProgressSink() = default;
    virtual void report(const ExtractionProgressEvent& event) = 0;
};

// CLI-only compatibility controls. Paths, formatting, and trace naming stay
// outside the reusable ExtractionOptions contract. The legacy writers are
// invoked only when this explicit per-run context requests them.
struct ExtractionCompatibilityOptions {
    std::string executable_path;
    std::string input_path;
    std::string output_path;
    std::string output_format = "off";

    bool verbose = false;
    bool debug = false;
    bool supersampling_was_requested = false;
    bool multi_isovertex_trace = false;

    bool write_delaunay = false;
    bool write_delaunay_with_bounds = false;
    std::array<double, 3> delaunay_bounds_minimum{};
    std::array<double, 3> delaunay_bounds_maximum{};

    std::string dump_site_selection_json;
    std::string dump_facet_example_json;
    std::string dump_multicycle_json;
    int dump_multicycle_vertex = -1;
    std::string dump_isovertex_map;
};

struct ExtractionContext {
    DiagnosticSink* diagnostics = nullptr;
    DiagnosticSink* debug_sink = nullptr;
    DiagnosticSink* progress_diagnostic_sink = nullptr;
    ExtractionProgressSink* progress = nullptr;
    PipelineMetrics* metrics = nullptr;
    const HermiteNormalSource* hermite_normals = nullptr;
    ExtractionCompatibilityOptions compatibility;
};

[[nodiscard]] Result<ExtractionResult> extract_isosurface_internal(
    const ScalarGrid& grid,
    const ExtractionOptions& options,
    ExtractionContext& context);

} // namespace vdc::detail

#endif // VDC_PROCESSING_EXTRACTION_INTERNAL_H
