#ifndef VDC_MESH_IO_H
#define VDC_MESH_IO_H

#include "vdc/mesh.h"
#include "vdc/result.h"

#include <filesystem>

namespace vdc {

//! Write a validated mesh in legacy-compatible ASCII OFF format.
[[nodiscard]] Result<void> write_off(
    const std::filesystem::path& path,
    const Mesh& mesh);

//! Write a validated mesh in legacy-compatible ASCII PLY format.
[[nodiscard]] Result<void> write_ply(
    const std::filesystem::path& path,
    const Mesh& mesh);

} // namespace vdc

#endif // VDC_MESH_IO_H
