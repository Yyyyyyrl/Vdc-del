#ifndef VDC_MESH_H
#define VDC_MESH_H

#include <array>
#include <cstdint>
#include <vector>

namespace vdc {

struct Point3d {
    double x;
    double y;
    double z;
};

using MeshIndex = std::uint64_t;

struct Mesh {
    std::vector<Point3d> vertices;
    std::vector<std::array<MeshIndex, 3>> triangles;
};

} // namespace vdc

#endif // VDC_MESH_H
