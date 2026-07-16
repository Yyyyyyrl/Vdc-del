//! @file mesh_generation.h
//! @brief Validated construction and physical conversion of surface meshes.

#ifndef VDC_MESH_MESH_GENERATION_H
#define VDC_MESH_MESH_GENERATION_H

#include "core/vdc_type.h"
#include "cycles/cycle_positions.h"
#include "vdc/diagnostics.h"
#include "vdc/result.h"
#include "vdc/scalar_grid.h"

namespace vdc::mesh {

//! Select whether a mesh boundary must validate externally supplied state.
enum class MeshInputValidation {
    Validate,
    AlreadyValidated,
};

//! Build one triangle for every marked isosurface facet.
//!
//! Vertex and triangle order intentionally match the legacy generator:
//! finite-Delaunay-vertex order followed by owner-local cycle order, then
//! finite-cell order followed by facet index.
[[nodiscard]] Result<Mesh>
build_surface_mesh(const Delaunay &triangulation, const cycles::CycleTopology &topology,
                   const cycles::CyclePositions &positions, DiagnosticSink *diagnostics = nullptr,
                   std::vector<cycles::CycleAssignment> *vertex_sources = nullptr,
                   MeshInputValidation validation = MeshInputValidation::Validate);

//! Convert an index-space mesh to physical coordinates exactly once.
[[nodiscard]] Result<Mesh> convert_mesh_to_physical_coordinates(
    Mesh mesh, const GridTransform &transform,
    MeshInputValidation validation = MeshInputValidation::Validate);

} // namespace vdc::mesh

#endif // VDC_MESH_MESH_GENERATION_H
