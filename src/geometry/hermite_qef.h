#ifndef VDC_GEOMETRY_HERMITE_QEF_H
#define VDC_GEOMETRY_HERMITE_QEF_H

#include "vdc/mesh.h"
#include "vdc/result.h"

#include <optional>
#include <vector>

namespace vdc::geometry {

struct HermiteSample {
    Point3d point;
    Point3d normal;
};

struct QefBounds {
    Point3d minimum;
    Point3d maximum;
};

struct HermiteQefOptions {
    double singular_value_threshold = 1e-3;
    std::optional<QefBounds> bounds;
};

struct HermiteQefSolution {
    Point3d point;
    Point3d mass_point;
    double squared_residual = 0.0;
    int rank = 0;
    bool outside_bounds = false;
    bool clamped = false;
};

//! Solve a mass-point-shifted QEF from Hermite point/normal samples.
//!
//! Input normals are normalized before accumulation. When bounds are present,
//! the unconstrained solution is projected componentwise into the box.
[[nodiscard]] Result<HermiteQefSolution>
solve_hermite_qef(const std::vector<HermiteSample> &samples, const HermiteQefOptions &options = {});

} // namespace vdc::geometry

#endif // VDC_GEOMETRY_HERMITE_QEF_H
