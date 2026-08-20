#include "geometry/hermite_qef.h"

#include <Eigen/Core>
#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

namespace vdc::geometry {
namespace {

constexpr double kMinimumNormalLength = 1e-12;

[[nodiscard]] bool is_finite(const Point3d &point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
}

[[nodiscard]] Eigen::Vector3d to_eigen(const Point3d &point) { return {point.x, point.y, point.z}; }

[[nodiscard]] Point3d from_eigen(const Eigen::Vector3d &point) {
    return {point.x(), point.y(), point.z()};
}

[[nodiscard]] Error invalid_sample(std::size_t index, const std::string &message) {
    return Error{ErrorCode::InvalidHermiteData, message, {"sample_index=" + std::to_string(index)}};
}

[[nodiscard]] Result<void> validate_options(const HermiteQefOptions &options) {
    if (!std::isfinite(options.singular_value_threshold) ||
        options.singular_value_threshold < 0.0) {
        return Error{ErrorCode::InvalidArgument,
                     "Hermite QEF singular-value threshold must be finite and nonnegative.",
                     {}};
    }
    if (!options.bounds) {
        return {};
    }

    const QefBounds &bounds = *options.bounds;
    if (!is_finite(bounds.minimum) || !is_finite(bounds.maximum)) {
        return Error{
            ErrorCode::InvalidArgument, "Hermite QEF bounds must contain finite coordinates.", {}};
    }
    if (bounds.minimum.x > bounds.maximum.x || bounds.minimum.y > bounds.maximum.y ||
        bounds.minimum.z > bounds.maximum.z) {
        return Error{ErrorCode::InvalidArgument,
                     "Hermite QEF bounds must have minimum coordinates no greater than maximum "
                     "coordinates.",
                     {}};
    }
    return {};
}

[[nodiscard]] bool outside(const Eigen::Vector3d &point, const QefBounds &bounds) {
    return point.x() < bounds.minimum.x || point.x() > bounds.maximum.x ||
           point.y() < bounds.minimum.y || point.y() > bounds.maximum.y ||
           point.z() < bounds.minimum.z || point.z() > bounds.maximum.z;
}

void clamp_to_bounds(Eigen::Vector3d &point, const QefBounds &bounds) {
    point.x() = std::clamp(point.x(), bounds.minimum.x, bounds.maximum.x);
    point.y() = std::clamp(point.y(), bounds.minimum.y, bounds.maximum.y);
    point.z() = std::clamp(point.z(), bounds.minimum.z, bounds.maximum.z);
}

} // namespace

Result<HermiteQefSolution> solve_hermite_qef(const std::vector<HermiteSample> &samples,
                                             const HermiteQefOptions &options) {
    const Result<void> option_validation = validate_options(options);
    if (!option_validation) {
        return option_validation.error();
    }
    if (samples.empty()) {
        return Error{ErrorCode::InvalidHermiteData,
                     "Hermite QEF requires at least one point/normal sample.",
                     {}};
    }

    Eigen::Matrix3d quadric = Eigen::Matrix3d::Zero();
    Eigen::Vector3d right_hand_side = Eigen::Vector3d::Zero();
    Eigen::Vector3d mass_point = Eigen::Vector3d::Zero();

    for (std::size_t index = 0; index < samples.size(); ++index) {
        const HermiteSample &sample = samples[index];
        if (!is_finite(sample.point)) {
            return invalid_sample(index, "Hermite QEF sample point must be finite.");
        }
        if (!is_finite(sample.normal)) {
            return invalid_sample(index, "Hermite QEF sample normal must be finite.");
        }

        const Eigen::Vector3d point = to_eigen(sample.point);
        Eigen::Vector3d normal = to_eigen(sample.normal);
        const double normal_length = normal.norm();
        if (!std::isfinite(normal_length) || normal_length <= kMinimumNormalLength) {
            return invalid_sample(index, "Hermite QEF sample normal must be nonzero.");
        }
        normal /= normal_length;

        const double count = static_cast<double>(index + 1U);
        mass_point += (point - mass_point) / count;
        quadric.noalias() += normal * normal.transpose();
        right_hand_side.noalias() += normal * normal.dot(point);
    }

    if (!mass_point.allFinite() || !quadric.allFinite() || !right_hand_side.allFinite()) {
        return Error{ErrorCode::InvalidHermiteData,
                     "Hermite QEF accumulation produced a non-finite value.",
                     {}};
    }

    const Eigen::JacobiSVD<Eigen::Matrix3d> decomposition(quadric, Eigen::ComputeFullU |
                                                                       Eigen::ComputeFullV);
    const Eigen::Vector3d singular_values = decomposition.singularValues();
    Eigen::Vector3d projected =
        decomposition.matrixU().transpose() * (right_hand_side - quadric * mass_point);

    int rank = 0;
    for (Eigen::Index index = 0; index < singular_values.size(); ++index) {
        if (singular_values[index] > options.singular_value_threshold) {
            projected[index] /= singular_values[index];
            ++rank;
        } else {
            projected[index] = 0.0;
        }
    }

    Eigen::Vector3d solution = mass_point + decomposition.matrixV() * projected;
    if (!solution.allFinite()) {
        return Error{
            ErrorCode::InvalidHermiteData, "Hermite QEF solve produced a non-finite point.", {}};
    }

    bool outside_bounds = false;
    if (options.bounds) {
        outside_bounds = outside(solution, *options.bounds);
        if (outside_bounds) {
            clamp_to_bounds(solution, *options.bounds);
        }
    }

    double squared_residual = 0.0;
    for (const HermiteSample &sample : samples) {
        Eigen::Vector3d normal = to_eigen(sample.normal);
        normal.normalize();
        const double distance = normal.dot(solution - to_eigen(sample.point));
        squared_residual += distance * distance;
    }
    if (!std::isfinite(squared_residual)) {
        return Error{ErrorCode::InvalidHermiteData, "Hermite QEF residual is non-finite.", {}};
    }

    return HermiteQefSolution{from_eigen(solution), from_eigen(mass_point), squared_residual, rank,
                              outside_bounds,       outside_bounds};
}

} // namespace vdc::geometry
