#include "vdc/mesh_io.h"

#include "io/mesh_writer_internal.h"

#include <ostream>

namespace vdc {
namespace {

void write_off_stream(std::ostream& output, const Mesh& mesh)
{
    output << "OFF\n";
    output << mesh.vertices.size() << ' ' << mesh.triangles.size() << " 0\n";

    io::detail::write_mesh_records(output, mesh);
}

} // namespace

Result<void> write_off(const std::filesystem::path& path, const Mesh& mesh)
{
    return io::detail::write_mesh_atomically(path, mesh, write_off_stream);
}

} // namespace vdc
