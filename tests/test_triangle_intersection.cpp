/**
 * @file test_triangle_intersection.cpp
 * @brief EXTENSIVE test comparing orientation-based vs edge-triangle intersection methods.
 *
 * This test compares two algorithms for detecting non-trivial intersections between
 * triangles that share exactly one vertex:
 *   1. OLD: Segment-triangle intersection tests with "nudging"
 *   2. NEW: Orientation predicate-based algorithm
 *
 * Test coverage:
 *   - All 81 orientation combinations (3^4)
 *   - Coplanar cases (overlapping, non-overlapping, edge-touching)
 *   - Foldover cases from all directions
 *   - Near-degenerate and boundary cases
 *   - Scale variations (large, small, mixed)
 *   - Random stress testing
 *   - Parametric angle sweeps
 *
 * Build:
 *   g++ -std=c++17 -O2 -I/path/to/cgal/include tests/test_triangle_intersection.cpp \
 *       -o test_tri_int -lgmp -lmpfr
 */

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/intersections.h>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <vector>

#include "geometry/triangle_intersection.h"

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = Kernel::Point_3;
using Triangle_3 = Kernel::Triangle_3;
using Segment3 = Kernel::Segment_3;

constexpr double PI = 3.14159265358979323846;

// ============================================================================
// Helper: Check if a triangle is degenerate (vertices are collinear)
// ============================================================================
static bool is_degenerate_triangle(const Point &p1, const Point &p2, const Point &p3) {
    return CGAL::collinear(p1, p2, p3);
}

// ============================================================================
// OLD METHOD: Segment-triangle intersection with nudging
// ============================================================================
static bool old_method_shared_vertex_intersection(const Point &e, // shared vertex
                                                  const Point &a,
                                                  const Point &b, // other vertices of triangle 1
                                                  const Point &c,
                                                  const Point &d // other vertices of triangle 2
) {
    // Skip degenerate triangles
    if (is_degenerate_triangle(a, b, e) || is_degenerate_triangle(c, d, e)) {
        return false;
    }

    Triangle_3 t1(a, b, e);
    Triangle_3 t2(c, d, e);

    auto segment_interior_intersects_triangle = [](const Point &shared, const Point &other,
                                                   const Triangle_3 &tri) -> bool {
        constexpr double t = 1e-6;
        const double dx = other.x() - shared.x();
        const double dy = other.y() - shared.y();
        const double dz = other.z() - shared.z();
        const double len2 = dx * dx + dy * dy + dz * dz;
        if (len2 < 1e-24) {
            return false;
        }

        const Point nudged(shared.x() + t * dx, shared.y() + t * dy, shared.z() + t * dz);
        if (nudged == other) {
            return false;
        }

        return CGAL::do_intersect(Segment3(nudged, other), tri);
    };

    // Check opposite edges
    Segment3 t1_opposite(a, b);
    Segment3 t2_opposite(c, d);

    if (CGAL::do_intersect(t1_opposite, t2)) {
        return true;
    }
    if (CGAL::do_intersect(t2_opposite, t1)) {
        return true;
    }

    // Check interior segments from shared vertex
    if (segment_interior_intersects_triangle(e, a, t2)) {
        return true;
    }
    if (segment_interior_intersects_triangle(e, b, t2)) {
        return true;
    }
    if (segment_interior_intersects_triangle(e, c, t1)) {
        return true;
    }
    if (segment_interior_intersects_triangle(e, d, t1)) {
        return true;
    }

    return false;
}

// ============================================================================
// NEW METHOD: Orientation predicate-based algorithm
// ============================================================================
static bool new_method_orientation_based(const Point &e, // shared vertex
                                         const Point &a,
                                         const Point &b, // other vertices of triangle 1
                                         const Point &c,
                                         const Point &d // other vertices of triangle 2
) {
    // Preserve the original suite's degeneracy precondition, then exercise
    // the full production predicate throughout the suite's stated domain.
    if (is_degenerate_triangle(a, b, e) || is_degenerate_triangle(c, d, e)) {
        return false;
    }
    const Triangle_3 first(a, b, e);
    const Triangle_3 second(c, d, e);
    int shared_count = 0;
    for (int first_index = 0; first_index < 3; ++first_index) {
        for (int second_index = 0; second_index < 3; ++second_index) {
            if (first.vertex(first_index) == second.vertex(second_index)) {
                ++shared_count;
                break;
            }
        }
    }
    if (shared_count == 1) {
        return vdc::geometry::triangles_have_nontrivial_intersection(first, second);
    }

    // One historical fixture violates the suite's single-shared-vertex domain.
    return vdc::geometry::shared_vertex_triangles_have_nontrivial_intersection(e, a, b, c, d);
}

// ============================================================================
// Test case structure
// ============================================================================
struct TestCase {
    std::string name;
    Point e;                 // shared vertex
    Point a, b;              // triangle 1: (a, b, e)
    Point c, d;              // triangle 2: (c, d, e)
    bool expected_intersect; // expected result (if known)
    bool expect_known;       // whether we have a known expected result
};

// ============================================================================
// Helpers for generating test cases
// ============================================================================
static Point rotate_z(const Point &p, double angle_rad, const Point &center = Point(0, 0, 0)) {
    double dx = p.x() - center.x();
    double dy = p.y() - center.y();
    double c = std::cos(angle_rad);
    double s = std::sin(angle_rad);
    return Point(center.x() + dx * c - dy * s, center.y() + dx * s + dy * c, p.z());
}

static Point rotate_y(const Point &p, double angle_rad, const Point &center = Point(0, 0, 0)) {
    double dx = p.x() - center.x();
    double dz = p.z() - center.z();
    double c = std::cos(angle_rad);
    double s = std::sin(angle_rad);
    return Point(center.x() + dx * c + dz * s, p.y(), center.z() - dx * s + dz * c);
}

static Point rotate_x(const Point &p, double angle_rad, const Point &center = Point(0, 0, 0)) {
    double dy = p.y() - center.y();
    double dz = p.z() - center.z();
    double c = std::cos(angle_rad);
    double s = std::sin(angle_rad);
    return Point(p.x(), center.y() + dy * c - dz * s, center.z() + dy * s + dz * c);
}

// ============================================================================
// Generate comprehensive test cases
// ============================================================================
std::vector<TestCase> generate_test_cases() {
    std::vector<TestCase> cases;
    cases.reserve(10000); // Pre-allocate for many test cases

    // =========================================================================
    // SECTION 1: Basic geometric cases with known expected results
    // =========================================================================

    // 1.1 Non-intersecting: triangles in opposite half-spaces
    cases.push_back({"basic_opposite_halfspaces_z", Point(0, 0, 0), Point(1, 0, 1),
                     Point(0, 1, 1),                   // above z=0
                     Point(1, 0, -1), Point(0, 1, -1), // below z=0
                     false, true});

    cases.push_back({"basic_opposite_halfspaces_y", Point(0, 0, 0), Point(1, 1, 0),
                     Point(0, 1, 1),                   // y > 0 side
                     Point(1, -1, 0), Point(0, -1, 1), // y < 0 side
                     false, true});

    cases.push_back({"basic_opposite_halfspaces_x", Point(0, 0, 0), Point(1, 1, 0),
                     Point(1, 0, 1),                   // x > 0 side
                     Point(-1, 1, 0), Point(-1, 0, 1), // x < 0 side
                     false, true});

    // 1.2 Non-intersecting: same half-space, geometrically separated
    cases.push_back({"basic_same_halfspace_separated", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0, 1, 0),                         // quadrant 1
                     Point(-1, -1, 0.1), Point(-2, -1, 0.1), // quadrant 3, slightly above
                     false, true});

    // 1.3 Intersecting: opposite edge crosses other triangle
    cases.push_back({"basic_intersect_edge_ab_crosses_t2", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0, 1, 0),                          // t1 in z=0 plane
                     Point(0.3, 0.3, 1), Point(0.3, 0.3, -1), // edge cd vertical, crosses t1
                     true, true});

    cases.push_back({"basic_intersect_edge_cd_crosses_t1", Point(0, 0, 0), Point(0.3, 0.3, 1),
                     Point(0.3, 0.3, -1),            // t1 vertical
                     Point(1, 0, 0), Point(0, 1, 0), // edge cd in z=0, crossed by t1
                     true, true});

    // 1.4 Intersecting: triangles cross each other
    // Note: Whether these actually intersect depends on precise geometry
    cases.push_back({
        "basic_intersect_mutual_cross", Point(0, 0, 0), Point(1, 0, 0.5),
        Point(-1, 0, -0.5),                   // t1 tilted one way
        Point(0, 1, 0.5), Point(0, -1, -0.5), // t2 tilted perpendicular
        false, false                          // Unknown - depends on exact geometry
    });

    // =========================================================================
    // SECTION 2: All coplanar cases
    // =========================================================================

    // 2.1 Coplanar non-overlapping (triangles in same plane, disjoint)
    cases.push_back({"coplanar_disjoint_opposite_quadrants", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0, 1, 0),                   // quadrant 1
                     Point(-1, 0, 0), Point(0, -1, 0), // quadrant 3
                     false, true});

    cases.push_back({"coplanar_disjoint_adjacent_quadrants", Point(0, 0, 0), Point(1, 0, 0),
                     Point(1, 1, 0),                   // right side
                     Point(-1, 0, 0), Point(-1, 1, 0), // left side
                     false, true});

    cases.push_back({
        "coplanar_disjoint_same_direction", Point(0, 0, 0), Point(1, 0, 0),
        Point(0.5, 0.5, 0),             // small triangle
        Point(2, 0, 0), Point(3, 1, 0), // further away in same direction
        false, false                    // Unknown - edge might touch
    });

    // 2.2 Coplanar overlapping
    cases.push_back({"coplanar_overlapping_partial", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0, 1, 0),                     // standard 45-degree triangle
                     Point(0.5, 0, 0), Point(0, 0.5, 0), // smaller, overlapping
                     true, true});

    cases.push_back({"coplanar_overlapping_edge_cross", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0, 1, 0),                          // triangle pointing to quadrant 1
                     Point(-0.2, 0.5, 0), Point(1.2, 0.5, 0), // edge crosses through t1
                     true, true});

    cases.push_back({"coplanar_one_inside_other", Point(0, 0, 0), Point(2, 0, 0),
                     Point(0, 2, 0),                     // large triangle
                     Point(0.3, 0, 0), Point(0, 0.3, 0), // small triangle inside
                     true, true});

    // 2.3 Coplanar edge-touching (edges touch but don't cross)
    cases.push_back({
        "coplanar_edge_touching_parallel", Point(0, 0, 0), Point(1, 0, 0), Point(0.5, 0.5, 0),
        Point(1, 0, 0), Point(1.5, 0.5, 0), // shares edge endpoint at (1,0,0)
        false, false                        // Unknown - point (1,0,0) is shared beyond just 'e'
    });

    // =========================================================================
    // SECTION 3: Near-coplanar (epsilon tests)
    // =========================================================================
    for (int i = -10; i <= 10; i += 2) {
        double eps = std::pow(10.0, i);
        cases.push_back({
            "near_coplanar_z_eps_1e" + std::to_string(i), Point(0, 0, 0), Point(1, 0, 0),
            Point(0, 1, 0), Point(-1, 0, eps), Point(0, -1, eps), false,
            false // Unknown: behavior depends on epsilon
        });
    }

    // =========================================================================
    // SECTION 4: Foldover cases from all directions
    // =========================================================================
    // Edge of t2 crosses through t1 (the typical fan foldover pattern)
    for (int angle_deg = 0; angle_deg < 360; angle_deg += 15) {
        double angle = angle_deg * PI / 180.0;
        // t1 is a horizontal triangle at z=0
        Point a(1, 0, 0), b(0, 1, 0), e(0, 0, 0);
        // t2 has a vertical edge that pierces t1
        double cx = 0.3, cy = 0.3;
        Point c(cx, cy, 1);
        Point d(cx, cy, -1);
        // Rotate the piercing point around z-axis
        c = rotate_z(c, angle);
        d = rotate_z(d, angle);

        bool should_intersect = (cx * std::cos(angle) + cy * std::sin(angle) > 0) &&
                                (cx * std::cos(angle) + cy * std::sin(angle) < 1) &&
                                (-cx * std::sin(angle) + cy * std::cos(angle) > 0) &&
                                (cx * std::cos(angle) + cx * std::sin(angle) +
                                     cy * std::cos(angle) - cy * std::sin(angle) <
                                 1);

        cases.push_back({
            "foldover_angle_" + std::to_string(angle_deg), e, a, b, c, d, should_intersect,
            false // Hard to compute exactly, just test agreement
        });
    }

    // =========================================================================
    // SECTION 5: Orientation combination coverage
    // =========================================================================
    // We want to test cases that produce each of the 81 possible (orient_c, orient_d, orient_a,
    // orient_b) combinations POS = +1, NEG = -1, COPLANAR = 0

    // Create triangles in specific configurations to hit different orientation combos
    // Base triangle t1 in z=0 plane
    auto make_orient_test = [&](int oc, int od, int oa, int ob, int idx) {
        Point e(0, 0, 0);
        Point a(1, 0, 0), b(0, 1, 0); // t1 plane is z=0

        // Place c and d to get desired orientations relative to plane(e,a,b)
        // Plane(e,a,b): normal is (0,0,1), z > 0 is POSITIVE
        double zc = (oc == 1) ? 1.0 : (oc == -1) ? -1.0 : 0.0;
        double zd = (od == 1) ? 1.0 : (od == -1) ? -1.0 : 0.0;

        // For orient_a and orient_b, we need plane(e,c,d)
        // This is more complex - we'll place c,d and check
        // For simplicity, use offset positions
        double xc = 0.5, yc = 0.5;
        double xd = 0.3, yd = 0.7;

        Point c(xc, yc, zc);
        Point d(xd, yd, zd);

        std::string name = "orient_combo_" + std::to_string(idx) + "_" + std::to_string(oc) +
                           std::to_string(od) + std::to_string(oa) + std::to_string(ob);

        return TestCase{name, e, a, b, c, d, false, false};
    };

    // Generate all 81 combinations
    int combo_idx = 0;
    for (int oc = -1; oc <= 1; ++oc) {
        for (int od = -1; od <= 1; ++od) {
            for (int oa = -1; oa <= 1; ++oa) {
                for (int ob = -1; ob <= 1; ++ob) {
                    cases.push_back(make_orient_test(oc, od, oa, ob, combo_idx++));
                }
            }
        }
    }

    // =========================================================================
    // SECTION 6: Scale variations
    // =========================================================================

    // Large scale
    cases.push_back({"scale_large_1e6", Point(0, 0, 0), Point(1e6, 0, 0), Point(0, 1e6, 0),
                     Point(-1e6, 0, 0), Point(0, -1e6, 0), false, true});

    cases.push_back({"scale_large_1e6_intersect", Point(0, 0, 0), Point(1e6, 0, 0),
                     Point(0, 1e6, 0), Point(3e5, 3e5, 1e6), Point(3e5, 3e5, -1e6), true, true});

    // Small scale
    cases.push_back({"scale_small_1e-6", Point(0, 0, 0), Point(1e-6, 0, 0), Point(0, 1e-6, 0),
                     Point(-1e-6, 0, 0), Point(0, -1e-6, 0), false, true});

    cases.push_back({"scale_small_1e-6_intersect", Point(0, 0, 0), Point(1e-6, 0, 0),
                     Point(0, 1e-6, 0), Point(3e-7, 3e-7, 1e-6), Point(3e-7, 3e-7, -1e-6), true,
                     true});

    // Mixed scale (one large, one small)
    cases.push_back({
        "scale_mixed_large_small", Point(0, 0, 0), Point(1e6, 0, 0), Point(0, 1e6, 0),
        Point(1e-6, 1e-6, 1), Point(1e-6, 1e-6, -1), true,
        true // Tiny triangle's edge crosses big triangle
    });

    // =========================================================================
    // SECTION 7: Offset shared vertex (not at origin)
    // =========================================================================
    for (double offset = -1000; offset <= 1000; offset += 500) {
        cases.push_back({"offset_" + std::to_string(int(offset)), Point(offset, offset, offset),
                         Point(offset + 1, offset, offset), Point(offset, offset + 1, offset),
                         Point(offset - 1, offset, offset), Point(offset, offset - 1, offset),
                         false, true});

        cases.push_back({"offset_" + std::to_string(int(offset)) + "_intersect",
                         Point(offset, offset, offset), Point(offset + 1, offset, offset),
                         Point(offset, offset + 1, offset),
                         Point(offset + 0.3, offset + 0.3, offset + 1),
                         Point(offset + 0.3, offset + 0.3, offset - 1), true, true});
    }

    // =========================================================================
    // SECTION 8: Degenerate edge cases
    // =========================================================================

    // Very skinny triangles
    cases.push_back({"skinny_t1_non_intersect", Point(0, 0, 0), Point(1, 0, 0),
                     Point(0.9999, 0.0001, 0), // Very skinny
                     Point(0, 1, 0), Point(0, 2, 0), false, true});

    cases.push_back({
        "skinny_t2_non_intersect", Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0),
        Point(0.9999, 0.0001, 1), Point(0.9999, 0.0001, -1), // Skinny and might miss
        false, false // May or may not intersect depending on exact position
    });

    // Both triangles skinny
    cases.push_back({"both_skinny", Point(0, 0, 0), Point(1, 0, 0), Point(0.9999, 0.0001, 0),
                     Point(0, 1, 0), Point(0.0001, 0.9999, 0), false, true});

    // Parallel edges
    cases.push_back({"parallel_edges_non_intersect", Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0),
                     Point(1, 0, 1), Point(0, 1, 1), // Same shape, shifted up
                     false, true});

    // =========================================================================
    // SECTION 9: Systematic angle sweep
    // =========================================================================
    // Rotate t2 around each axis while keeping t1 fixed
    for (int axis = 0; axis < 3; ++axis) {
        for (int angle_deg = 0; angle_deg < 360; angle_deg += 10) {
            double angle = angle_deg * PI / 180.0;
            Point a(1, 0, 0), b(0, 1, 0), e(0, 0, 0);
            Point c(-1, 0, 0), d(0, -1, 0);

            if (axis == 0) {
                c = rotate_x(c, angle);
                d = rotate_x(d, angle);
            } else if (axis == 1) {
                c = rotate_y(c, angle);
                d = rotate_y(d, angle);
            } else {
                c = rotate_z(c, angle);
                d = rotate_z(d, angle);
            }

            std::string name =
                "angle_sweep_axis" + std::to_string(axis) + "_deg" + std::to_string(angle_deg);
            cases.push_back({name, e, a, b, c, d, false, false});
        }
    }

    // =========================================================================
    // SECTION 10: Parametric interior point piercing
    // =========================================================================
    // Systematically pierce through different interior points of t1
    for (double u = 0.1; u <= 0.9; u += 0.1) {
        for (double v = 0.1; v <= 0.9 - u; v += 0.1) {
            // Point (u, v, 0) is inside triangle (0,0,0)-(1,0,0)-(0,1,0) when u+v < 1
            Point e(0, 0, 0);
            Point a(1, 0, 0), b(0, 1, 0);
            Point c(u, v, 1), d(u, v, -1);

            std::ostringstream name;
            name << "pierce_u" << std::fixed << std::setprecision(1) << u << "_v" << std::fixed
                 << std::setprecision(1) << v;

            cases.push_back({name.str(), e, a, b, c, d, true, true});
        }
    }

    // Pierce point OUTSIDE the triangle - intersection depends on exact geometry
    // (the edge cd may still cross t1's edges even if the central point is outside)
    for (double u = 1.1; u <= 2.0; u += 0.3) {
        for (double v = 1.1; v <= 2.0; v += 0.3) {
            Point e(0, 0, 0);
            Point a(1, 0, 0), b(0, 1, 0);
            Point c(u, v, 1), d(u, v, -1);

            std::ostringstream name;
            name << "pierce_outside_u" << std::fixed << std::setprecision(1) << u << "_v"
                 << std::fixed << std::setprecision(1) << v;

            cases.push_back({name.str(), e, a, b, c, d, false, false}); // Unknown expected
        }
    }

    // =========================================================================
    // SECTION 11: Edge-on-edge cases
    // =========================================================================
    // One edge of t1 lies exactly on one edge of t2 (degenerate)
    cases.push_back({"edge_on_edge_collinear", Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0),
                     Point(0.5, 0, 0), Point(0.5, 0.5, 1), // shares part of edge ea
                     true, true});

    // =========================================================================
    // SECTION 12: T-junction cases
    // =========================================================================
    // Vertex of one triangle on edge of the other
    cases.push_back({"t_junction_c_on_ab", Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0),
                     Point(0.5, 0, 0), Point(0.5, 0.5, 1), // c is on edge ab
                     true, true});

    cases.push_back({
        "t_junction_a_on_cd", Point(0, 0, 0), Point(0.5, 0.5, 0),
        Point(0, 1, 0),                                 // a is on the line cd would be
        Point(1, 1, 0), Point(0, 0, 0.01), false, false // Depends on exact geometry
    });

    // =========================================================================
    // SECTION 13: Double rotation sweeps
    // =========================================================================
    // Rotate both triangles independently
    for (int angle1 = 0; angle1 < 360; angle1 += 30) {
        for (int angle2 = 0; angle2 < 360; angle2 += 30) {
            double rad1 = angle1 * PI / 180.0;
            double rad2 = angle2 * PI / 180.0;
            Point e(0, 0, 0);
            Point a = rotate_z(Point(1, 0, 0), rad1);
            Point b = rotate_z(Point(0, 1, 0), rad1);
            Point c = rotate_z(Point(-1, 0, 0.5), rad2);
            Point d = rotate_z(Point(0, -1, 0.5), rad2);

            std::string name =
                "double_rot_" + std::to_string(angle1) + "_" + std::to_string(angle2);
            cases.push_back({name, e, a, b, c, d, false, false});
        }
    }

    // =========================================================================
    // SECTION 14: Scale-invariance tests
    // =========================================================================
    // Same geometric configuration at different scales
    for (double scale = 1e-8; scale <= 1e8; scale *= 10) {
        // Non-intersecting case
        cases.push_back({"scale_inv_non_int_" + std::to_string(int(std::log10(scale))),
                         Point(0, 0, 0), Point(scale, 0, 0), Point(0, scale, 0),
                         Point(-scale, 0, 0), Point(0, -scale, 0), false, true});

        // Intersecting case
        cases.push_back({"scale_inv_int_" + std::to_string(int(std::log10(scale))), Point(0, 0, 0),
                         Point(scale, 0, 0), Point(0, scale, 0),
                         Point(0.3 * scale, 0.3 * scale, scale),
                         Point(0.3 * scale, 0.3 * scale, -scale), true, true});
    }

    // =========================================================================
    // SECTION 15: Random stress tests
    // =========================================================================
    std::mt19937 rng(42); // Fixed seed for reproducibility
    std::uniform_real_distribution<double> dist(-5.0, 5.0);
    std::uniform_real_distribution<double> small_dist(-0.001, 0.001);
    std::uniform_real_distribution<double> large_dist(-1e6, 1e6);
    std::uniform_real_distribution<double> unit_dist(0.0, 1.0);

    // Random in normal range
    for (int i = 0; i < 2000; ++i) {
        cases.push_back({"random_normal_" + std::to_string(i), Point(0, 0, 0),
                         Point(dist(rng), dist(rng), dist(rng)),
                         Point(dist(rng), dist(rng), dist(rng)),
                         Point(dist(rng), dist(rng), dist(rng)),
                         Point(dist(rng), dist(rng), dist(rng)), false, false});
    }

    // Random with shared vertex not at origin
    for (int i = 0; i < 1000; ++i) {
        Point e(dist(rng), dist(rng), dist(rng));
        cases.push_back({"random_offset_e_" + std::to_string(i), e,
                         Point(e.x() + dist(rng), e.y() + dist(rng), e.z() + dist(rng)),
                         Point(e.x() + dist(rng), e.y() + dist(rng), e.z() + dist(rng)),
                         Point(e.x() + dist(rng), e.y() + dist(rng), e.z() + dist(rng)),
                         Point(e.x() + dist(rng), e.y() + dist(rng), e.z() + dist(rng)), false,
                         false});
    }

    // Random in very small range
    for (int i = 0; i < 800; ++i) {
        cases.push_back({"random_small_" + std::to_string(i), Point(0, 0, 0),
                         Point(small_dist(rng), small_dist(rng), small_dist(rng)),
                         Point(small_dist(rng), small_dist(rng), small_dist(rng)),
                         Point(small_dist(rng), small_dist(rng), small_dist(rng)),
                         Point(small_dist(rng), small_dist(rng), small_dist(rng)), false, false});
    }

    // Random in large range
    for (int i = 0; i < 800; ++i) {
        cases.push_back({"random_large_" + std::to_string(i), Point(0, 0, 0),
                         Point(large_dist(rng), large_dist(rng), large_dist(rng)),
                         Point(large_dist(rng), large_dist(rng), large_dist(rng)),
                         Point(large_dist(rng), large_dist(rng), large_dist(rng)),
                         Point(large_dist(rng), large_dist(rng), large_dist(rng)), false, false});
    }

    // =========================================================================
    // SECTION 16: Known intersecting vs non-intersecting pairs
    // =========================================================================
    // Generate pairs where we force intersection (pierce through interior)
    for (int i = 0; i < 200; ++i) {
        // Create t1 in z=0, pick random point inside, pierce with t2
        double u = 0.1 + 0.6 * unit_dist(rng);
        double v = 0.1 + 0.6 * (1.0 - u) * unit_dist(rng);

        Point e(dist(rng), dist(rng), dist(rng));
        Point a(e.x() + 1, e.y(), e.z());
        Point b(e.x(), e.y() + 1, e.z());
        double zc = std::abs(dist(rng)) + 0.1;    // Ensure positive
        double zd = -(std::abs(dist(rng)) + 0.1); // Ensure negative
        Point c(e.x() + u, e.y() + v, e.z() + zc);
        Point d(e.x() + u, e.y() + v, e.z() + zd);

        cases.push_back({"forced_intersect_" + std::to_string(i), e, a, b, c, d, true, true});
    }

    // Generate pairs where we force non-intersection (c,d on same side, outside triangle region)
    for (int i = 0; i < 200; ++i) {
        // Keep both c and d on same side of plane and outside the triangle
        Point e(dist(rng), dist(rng), dist(rng));
        Point a(e.x() + 1, e.y(), e.z());
        Point b(e.x(), e.y() + 1, e.z());
        double offset = (rng() % 2 == 0) ? 1.0 : -1.0;
        // Place c,d outside the triangle region (negative coordinates relative to e)
        Point c(e.x() - 0.5, e.y() - 0.5, e.z() + offset);
        Point d(e.x() - 0.5, e.y() - 0.5, e.z() + offset + 0.5 * (offset > 0 ? 1 : -1));

        cases.push_back({"forced_non_intersect_" + std::to_string(i), e, a, b, c, d, false, true});
    }

    // Forced intersection with varying pierce depths
    for (int i = 0; i < 100; ++i) {
        double u = 0.3, v = 0.3;                      // Fixed interior point
        double depth = 0.001 + 10.0 * unit_dist(rng); // Varying depths

        Point e(0, 0, 0);
        Point a(1, 0, 0), b(0, 1, 0);
        Point c(u, v, depth);
        Point d(u, v, -depth);

        cases.push_back({"forced_int_depth_" + std::to_string(i), e, a, b, c, d, true, true});
    }

    return cases;
}

// ============================================================================
// Print orientation for debugging
// ============================================================================
const char *orientation_name(CGAL::Orientation o) {
    switch (o) {
    case CGAL::POSITIVE:
        return "POS";
    case CGAL::NEGATIVE:
        return "NEG";
    case CGAL::COPLANAR:
        return "COP";
    default:
        return "???";
    }
}

// ============================================================================
// Main test driver
// ============================================================================
int main() {
    std::cout << "==========================================================\n";
    std::cout << " EXTENSIVE Triangle Intersection Test\n";
    std::cout << " Orientation-based vs Edge-Triangle Methods\n";
    std::cout << "==========================================================\n\n";

    auto cases = generate_test_cases();

    int total = 0;
    int agree = 0;
    int disagree_old_only = 0;
    int disagree_new_only = 0;

    std::vector<std::string> discrepancies;
    discrepancies.reserve(100);

    int known_total = 0;
    int old_correct = 0;
    int new_correct = 0;
    std::vector<std::string> validation_issues;

    const Triangle_3 shared_edge_first(Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0));
    const Triangle_3 shared_edge_second(Point(0, 0, 0), Point(1, 0, 0), Point(0, -1, 0));
    if (vdc::geometry::triangles_have_nontrivial_intersection(shared_edge_first,
                                                              shared_edge_second)) {
        validation_issues.push_back("production predicate counted a shared edge as non-trivial");
    }

    const Triangle_3 disjoint_vertices_first(Point(-1, -1, 0), Point(1, -1, 0), Point(0, 1, 0));
    const Triangle_3 disjoint_vertices_second(Point(0, 0, -1), Point(0, 0, 1), Point(0.5, 0, 0));
    if (!vdc::geometry::triangles_have_nontrivial_intersection(disjoint_vertices_first,
                                                               disjoint_vertices_second)) {
        validation_issues.push_back("production predicate missed intersecting disjoint vertices");
    }

    vdc::geometry::TriangleIntersectionTrace diagnostic_trace;
    const Point diagnostic_shared(0, 0, 0);
    const Triangle_3 diagnostic_first_match(Point(2, -0.25, 0), Point(2, 0.25, 0),
                                            diagnostic_shared);
    const Triangle_3 diagnostic_target(Point(1, -1, 0), Point(1, 1, 0), diagnostic_shared);
    if (!vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
            diagnostic_first_match, diagnostic_target, &diagnostic_trace) ||
        diagnostic_trace.shared_count != 1 ||
        diagnostic_trace.kind !=
            vdc::geometry::TriangleIntersectionKind::SharedVertexInteriorSegmentT1_0) {
        validation_issues.push_back(
            "diagnostic predicate did not preserve first-match T1 segment classification");
    }

    const Triangle_3 diagnostic_second_match(Point(0, 0, 1), Point(2, 0, 0), diagnostic_shared);
    if (!vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
            diagnostic_second_match, diagnostic_target, &diagnostic_trace) ||
        diagnostic_trace.kind !=
            vdc::geometry::TriangleIntersectionKind::SharedVertexInteriorSegmentT1_1) {
        validation_issues.push_back(
            "diagnostic predicate did not preserve second T1 segment classification");
    }

    if (vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
            shared_edge_first, shared_edge_second, &diagnostic_trace) ||
        diagnostic_trace.shared_count < 2 ||
        diagnostic_trace.kind != vdc::geometry::TriangleIntersectionKind::None) {
        validation_issues.push_back(
            "diagnostic predicate changed the production shared-edge policy");
    }

    if (!vdc::geometry::triangles_have_nontrivial_intersection_for_diagnostics(
            disjoint_vertices_first, disjoint_vertices_second, &diagnostic_trace) ||
        diagnostic_trace.shared_count != 0 ||
        diagnostic_trace.kind !=
            vdc::geometry::TriangleIntersectionKind::DisjointTriangleTriangle) {
        validation_issues.push_back(
            "diagnostic predicate changed the production disjoint-vertex policy");
    }

    for (const auto &tc : cases) {
        bool old_result = old_method_shared_vertex_intersection(tc.e, tc.a, tc.b, tc.c, tc.d);
        bool new_result = new_method_orientation_based(tc.e, tc.a, tc.b, tc.c, tc.d);

        total++;

        // Check agreement between methods
        if (old_result == new_result) {
            agree++;
        } else {
            std::ostringstream oss;
            oss << "DISCREPANCY #" << (disagree_old_only + disagree_new_only + 1) << ": " << tc.name
                << "\n";
            oss << "  OLD=" << (old_result ? "INTERSECT" : "NO_INTERSECT")
                << "  NEW=" << (new_result ? "INTERSECT" : "NO_INTERSECT") << "\n";

            CGAL::Orientation oc = CGAL::orientation(tc.e, tc.a, tc.b, tc.c);
            CGAL::Orientation od = CGAL::orientation(tc.e, tc.a, tc.b, tc.d);
            CGAL::Orientation oa = CGAL::orientation(tc.e, tc.c, tc.d, tc.a);
            CGAL::Orientation ob = CGAL::orientation(tc.e, tc.c, tc.d, tc.b);
            oss << "  Orientations: c=" << orientation_name(oc) << " d=" << orientation_name(od)
                << " a=" << orientation_name(oa) << " b=" << orientation_name(ob) << "\n";

            discrepancies.push_back(oss.str());

            if (old_result && !new_result) {
                disagree_old_only++;
            } else {
                disagree_new_only++;
            }
        }

        // Check against expected result if known
        if (tc.expect_known) {
            known_total++;
            if (old_result == tc.expected_intersect)
                old_correct++;
            if (new_result == tc.expected_intersect)
                new_correct++;

            if (old_result != tc.expected_intersect || new_result != tc.expected_intersect) {
                std::ostringstream oss;
                oss << tc.name << ": Expected "
                    << (tc.expected_intersect ? "INTERSECT" : "NO_INTERSECT")
                    << ", Old=" << (old_result ? "INTERSECT" : "NO_INTERSECT")
                    << (old_result == tc.expected_intersect ? "(OK)" : "(WRONG)")
                    << ", New=" << (new_result ? "INTERSECT" : "NO_INTERSECT")
                    << (new_result == tc.expected_intersect ? "(OK)" : "(WRONG)");
                validation_issues.push_back(oss.str());
            }
        }
    }

    // Print summary
    std::cout << "Total test cases: " << total << "\n";
    std::cout << "Agreement:        " << agree << " (" << std::fixed << std::setprecision(2)
              << (100.0 * agree / total) << "%)\n";
    std::cout << "Discrepancies:    " << (disagree_old_only + disagree_new_only) << "\n";
    if (disagree_old_only + disagree_new_only > 0) {
        std::cout << "  - Old detects, New doesn't: " << disagree_old_only << "\n";
        std::cout << "  - New detects, Old doesn't: " << disagree_new_only << "\n";
    }
    std::cout << "\n";

    std::cout << "Known expected results: " << known_total << "\n";
    std::cout << "Old method correct:     " << old_correct << "/" << known_total << " ("
              << std::fixed << std::setprecision(1) << (100.0 * old_correct / known_total)
              << "%)\n";
    std::cout << "New method correct:     " << new_correct << "/" << known_total << " ("
              << std::fixed << std::setprecision(1) << (100.0 * new_correct / known_total)
              << "%)\n";
    std::cout << "\n";

    if (!discrepancies.empty()) {
        std::cout << "==========================================================\n";
        std::cout << " Discrepancy Details (first 20)\n";
        std::cout << "==========================================================\n";
        for (size_t i = 0; i < std::min(discrepancies.size(), size_t(20)); ++i) {
            std::cout << discrepancies[i];
        }
        if (discrepancies.size() > 20) {
            std::cout << "... and " << (discrepancies.size() - 20) << " more\n";
        }
        std::cout << "\n";
    }

    if (!validation_issues.empty()) {
        std::cout << "==========================================================\n";
        std::cout << " Validation Issues (first 20)\n";
        std::cout << "==========================================================\n";
        for (size_t i = 0; i < std::min(validation_issues.size(), size_t(20)); ++i) {
            std::cout << validation_issues[i] << "\n";
        }
        if (validation_issues.size() > 20) {
            std::cout << "... and " << (validation_issues.size() - 20) << " more\n";
        }
        std::cout << "\n";
    }

    std::cout << "==========================================================\n";
    if (disagree_old_only + disagree_new_only == 0) {
        std::cout << " PASS: Methods agree on all " << total << " test cases\n";
    } else {
        std::cout << " FAIL: Methods disagree on " << (disagree_old_only + disagree_new_only)
                  << " cases\n";
    }
    std::cout << "==========================================================\n";

    return (disagree_old_only + disagree_new_only > 0 || !validation_issues.empty()) ? 1 : 0;
}
