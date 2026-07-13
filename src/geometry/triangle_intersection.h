#ifndef VDC_GEOMETRY_TRIANGLE_INTERSECTION_H
#define VDC_GEOMETRY_TRIANGLE_INTERSECTION_H

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

namespace vdc::geometry {

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point3 = Kernel::Point_3;
using Triangle3 = Kernel::Triangle_3;

enum class TriangleIntersectionKind {
    None = 0,
    DisjointTriangleTriangle,
    SharedVertexT1OppositeSegment,
    SharedVertexT2OppositeSegment,
    SharedVertexInteriorSegmentT1_0,
    SharedVertexInteriorSegmentT1_1,
    SharedVertexInteriorSegmentT2_0,
    SharedVertexInteriorSegmentT2_1,
};

struct TriangleIntersectionTrace {
    int shared_count = 0;
    Point3 shared_point = Point3(0.0, 0.0, 0.0);
    TriangleIntersectionKind kind = TriangleIntersectionKind::None;
};

// Evaluates the shared-vertex orientation core for triangles described as
// (a, b, shared) and (c, d, shared). The caller owns degeneracy and sharing policy.
[[nodiscard]] bool shared_vertex_triangles_have_nontrivial_intersection(
    const Point3& shared,
    const Point3& a,
    const Point3& b,
    const Point3& c,
    const Point3& d);

[[nodiscard]] bool triangles_have_nontrivial_intersection(
    const Triangle3& first,
    const Triangle3& second,
    TriangleIntersectionTrace* trace = nullptr);

// Preserves the legacy trace-classification policy used by diagnostic summaries.
// For triangles sharing exactly one vertex, this uses a 1e-6 interior-segment
// nudge and records the first matching segment. Production decisions must use
// triangles_have_nontrivial_intersection instead.
[[nodiscard]] bool triangles_have_nontrivial_intersection_for_diagnostics(
    const Triangle3& first,
    const Triangle3& second,
    TriangleIntersectionTrace* trace = nullptr);

} // namespace vdc::geometry

#endif // VDC_GEOMETRY_TRIANGLE_INTERSECTION_H
