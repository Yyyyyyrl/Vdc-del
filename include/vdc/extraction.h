#ifndef VDC_EXTRACTION_H
#define VDC_EXTRACTION_H

#include "vdc/diagnostics.h"
#include "vdc/extraction_options.h"
#include "vdc/extraction_result.h"
#include "vdc/hermite_data.h"
#include "vdc/result.h"
#include "vdc/scalar_grid.h"

namespace vdc {

struct ExtractionInput {
    const ScalarGrid& grid;
    const HermiteNormalSource* hermite_normals = nullptr;
};

[[nodiscard]] Result<ExtractionResult> extract_isosurface(
    const ScalarGrid& grid,
    const ExtractionOptions& options,
    DiagnosticSink* diagnostics = nullptr);

[[nodiscard]] Result<ExtractionResult> extract_isosurface(
    const ExtractionInput& input,
    const ExtractionOptions& options,
    DiagnosticSink* diagnostics = nullptr);

} // namespace vdc

#endif // VDC_EXTRACTION_H
