#include "geometry/triangle_intersection.h"

#include <CGAL/intersections.h>

#include <array>

namespace vdc::geometry {
namespace {

bool not_same_nonzero_orientation(CGAL::Orientation first, CGAL::Orientation second)
{
    return first != second || first == CGAL::COPLANAR;
}

bool diagnostic_interior_segment_intersects(
    const Point3& shared,
    const Point3& other,
    const Triangle3& triangle)
{
    constexpr double kNudge = 1e-6;
    const Kernel::Vector_3 direction = other - shared;
    if (direction.squared_length() < 1e-24) {
        return false;
    }
    const Point3 nudged = shared + kNudge * direction;
    return nudged != other &&
           CGAL::do_intersect(Kernel::Segment_3(nudged, other), triangle);
}

} // namespace

bool shared_vertex_triangles_have_nontrivial_intersection(
    const Point3& shared,
    const Point3& a,
    const Point3& b,
    const Point3& c,
    const Point3& d)
{
    const CGAL::Orientation orient_c = CGAL::orientation(shared, a, b, c);
    const CGAL::Orientation orient_d = CGAL::orientation(shared, a, b, d);
    const CGAL::Orientation orient_a = CGAL::orientation(shared, c, d, a);
    const CGAL::Orientation orient_b = CGAL::orientation(shared, c, d, b);

    const bool all_coplanar = orient_c == CGAL::COPLANAR &&
                              orient_d == CGAL::COPLANAR &&
                              orient_a == CGAL::COPLANAR &&
                              orient_b == CGAL::COPLANAR;
    if (all_coplanar) {
        const Kernel::Segment_3 first_opposite(a, b);
        const Kernel::Segment_3 second_opposite(c, d);
        const Triangle3 first_triangle(a, b, shared);
        const Triangle3 second_triangle(c, d, shared);
        return CGAL::do_intersect(first_opposite, second_triangle) ||
               CGAL::do_intersect(second_opposite, first_triangle);
    }

    return not_same_nonzero_orientation(orient_c, orient_d) &&
           not_same_nonzero_orientation(orient_a, orient_b) &&
           not_same_nonzero_orientation(orient_a, orient_c) &&
           not_same_nonzero_orientation(orient_b, orient_d);
}

bool triangles_have_nontrivial_intersection(
    const Triangle3& first,
    const Triangle3& second,
    TriangleIntersectionTrace* trace_out)
{
    TriangleIntersectionTrace trace;
    // vertex() hands back a const reference, so the shared-vertex search runs on
    // pointers: materializing the six points costs 144 bytes of copying for every
    // candidate pair, and this search precedes every other test.
    const std::array<const Point3*, 3> first_vertices = {
        &first.vertex(0), &first.vertex(1), &first.vertex(2)};
    const std::array<const Point3*, 3> second_vertices = {
        &second.vertex(0), &second.vertex(1), &second.vertex(2)};

    const Point3* shared_point = first_vertices[0];
    for (const Point3* first_point : first_vertices) {
        for (const Point3* second_point : second_vertices) {
            if (*first_point == *second_point) {
                if (trace.shared_count == 0) {
                    shared_point = first_point;
                }
                ++trace.shared_count;
                break;
            }
        }
        if (trace.shared_count >= 2) {
            break;
        }
    }
    trace.shared_point = *shared_point;

    if (trace.shared_count == 0) {
        const bool intersects = CGAL::do_intersect(first, second);
        if (intersects) {
            trace.kind = TriangleIntersectionKind::DisjointTriangleTriangle;
        }
        if (trace_out != nullptr) {
            *trace_out = trace;
        }
        return intersects;
    }

    // Adjacent triangles are expected to meet along their shared simplex.
    if (trace.shared_count >= 2) {
        if (trace_out != nullptr) {
            *trace_out = trace;
        }
        return false;
    }

    std::array<Point3, 2> first_other;
    std::array<Point3, 2> second_other;
    int first_count = 0;
    int second_count = 0;
    for (const Point3* point : first_vertices) {
        if (*point != *shared_point && first_count < 2) {
            first_other[static_cast<std::size_t>(first_count++)] = *point;
        }
    }
    for (const Point3* point : second_vertices) {
        if (*point != *shared_point && second_count < 2) {
            second_other[static_cast<std::size_t>(second_count++)] = *point;
        }
    }
    if (first_count != 2 || second_count != 2) {
        if (trace_out != nullptr) {
            *trace_out = trace;
        }
        return false;
    }

    const Point3& a = first_other[0];
    const Point3& b = first_other[1];
    const Point3& c = second_other[0];
    const Point3& d = second_other[1];

    const bool intersects = shared_vertex_triangles_have_nontrivial_intersection(
        *shared_point, a, b, c, d);
    if (intersects) {
        trace.kind = TriangleIntersectionKind::SharedVertexT1OppositeSegment;
    }
    if (trace_out != nullptr) {
        *trace_out = trace;
    }
    return intersects;
}

bool triangles_have_nontrivial_intersection_for_diagnostics(
    const Triangle3& first_triangle,
    const Triangle3& second_triangle,
    TriangleIntersectionTrace* trace_out)
{
    TriangleIntersectionTrace trace;
    const bool intersects = triangles_have_nontrivial_intersection(
        first_triangle, second_triangle, &trace);
    if (trace.shared_count != 1) {
        if (trace_out != nullptr) {
            *trace_out = trace;
        }
        return intersects;
    }

    const std::array<Point3, 3> first = {
        first_triangle.vertex(0), first_triangle.vertex(1), first_triangle.vertex(2)};
    const std::array<Point3, 3> second = {
        second_triangle.vertex(0), second_triangle.vertex(1), second_triangle.vertex(2)};
    std::array<Point3, 2> first_other;
    std::array<Point3, 2> second_other;
    int first_count = 0;
    int second_count = 0;
    for (const Point3& point : first) {
        if (point != trace.shared_point && first_count < 2) {
            first_other[static_cast<std::size_t>(first_count++)] = point;
        }
    }
    for (const Point3& point : second) {
        if (point != trace.shared_point && second_count < 2) {
            second_other[static_cast<std::size_t>(second_count++)] = point;
        }
    }

    bool diagnostic_intersects = false;
    if (first_count == 2 && second_count == 2) {
        if (diagnostic_interior_segment_intersects(
                trace.shared_point, first_other[0], second_triangle)) {
            trace.kind = TriangleIntersectionKind::SharedVertexInteriorSegmentT1_0;
            diagnostic_intersects = true;
        } else if (diagnostic_interior_segment_intersects(
                       trace.shared_point, first_other[1], second_triangle)) {
            trace.kind = TriangleIntersectionKind::SharedVertexInteriorSegmentT1_1;
            diagnostic_intersects = true;
        } else if (diagnostic_interior_segment_intersects(
                       trace.shared_point, second_other[0], first_triangle)) {
            trace.kind = TriangleIntersectionKind::SharedVertexInteriorSegmentT2_0;
            diagnostic_intersects = true;
        } else if (diagnostic_interior_segment_intersects(
                       trace.shared_point, second_other[1], first_triangle)) {
            trace.kind = TriangleIntersectionKind::SharedVertexInteriorSegmentT2_1;
            diagnostic_intersects = true;
        }
    }
    if (trace_out != nullptr) {
        *trace_out = trace;
    }
    return diagnostic_intersects;
}

} // namespace vdc::geometry
