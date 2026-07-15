#ifndef VDC_EXTRACTION_RESULT_H
#define VDC_EXTRACTION_RESULT_H

#include "vdc/diagnostics.h"
#include "vdc/mesh.h"
#include "vdc/pipeline_stats.h"

#include <vector>

namespace vdc {

struct ExtractionResult {
    Mesh mesh;
    PipelineStats stats;
    std::vector<Diagnostic> diagnostics;
};

} // namespace vdc

#endif // VDC_EXTRACTION_RESULT_H
