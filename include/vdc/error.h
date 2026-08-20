#ifndef VDC_ERROR_H
#define VDC_ERROR_H

#include <string>
#include <vector>

namespace vdc {

enum class ErrorCode {
    InvalidArgument,
    InputOpenFailed,
    InvalidNrrd,
    UnsupportedNrrdType,
    InvalidGrid,
    InvalidHermiteData,
    AllocationOverflow,
    DuplicateSiteConflict,
    DelaunayConstructionFailed,
    InvalidCycleTopology,
    CycleRepairDidNotConverge,
    CycleResolutionFailed,
    IncompleteMesh,
    OutputWriteFailed,
    MeshingFailed
};

struct Error {
    ErrorCode code;
    std::string message;
    std::vector<std::string> context;
};

} // namespace vdc

#endif // VDC_ERROR_H
