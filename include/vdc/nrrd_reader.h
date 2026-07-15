#ifndef VDC_NRRD_READER_H
#define VDC_NRRD_READER_H

#include "vdc/diagnostics.h"
#include "vdc/result.h"
#include "vdc/scalar_grid.h"

#include <filesystem>

namespace vdc {

[[nodiscard]] Result<ScalarGrid> read_nrrd(
    const std::filesystem::path& path,
    DiagnosticSink* diagnostics = nullptr);

} // namespace vdc

#endif // VDC_NRRD_READER_H
