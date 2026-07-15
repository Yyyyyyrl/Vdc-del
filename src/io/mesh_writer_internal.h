#ifndef VDC_IO_MESH_WRITER_INTERNAL_H
#define VDC_IO_MESH_WRITER_INTERNAL_H

#include "vdc/mesh.h"
#include "vdc/result.h"

#include <filesystem>
#include <iosfwd>

namespace vdc::io::detail {

using MeshStreamWriter = void (*)(std::ostream&, const Mesh&);

void write_mesh_records(std::ostream& output, const Mesh& mesh);

[[nodiscard]] Result<void> write_mesh_atomically(
    const std::filesystem::path& path,
    const Mesh& mesh,
    MeshStreamWriter write_stream);

} // namespace vdc::io::detail

#endif // VDC_IO_MESH_WRITER_INTERNAL_H
