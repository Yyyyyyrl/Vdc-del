#include "hgen_field_source.h"

#include <hgen_hermite.tpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <new>
#include <string>
#include <utility>
#include <vector>

namespace vdc::hgen {
namespace {

using Generator = HERMITE::GEN_HERMITE_3D_T<double, double, double>;

[[nodiscard]] Error hgen_error(std::string operation, const HERMITE::ERROR &error) {
    std::vector<std::string> context;
    context.reserve(static_cast<std::size_t>(std::max(0, error.NumMessages())));
    for (int index = 0; index < error.NumMessages(); ++index) {
        context.push_back(error.Message(index));
    }
    return Error{ErrorCode::InvalidHermiteData, std::move(operation), std::move(context)};
}

[[nodiscard]] Error invalid_definition(std::string message) {
    return Error{ErrorCode::InvalidHermiteData, std::move(message), {}};
}

[[nodiscard]] bool finite(Point3d point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
}

[[nodiscard]] bool nonzero(Point3d vector) {
    return vector.x != 0.0 || vector.y != 0.0 || vector.z != 0.0;
}

[[nodiscard]] Result<std::size_t>
checked_sample_count(const std::array<std::size_t, 3> &sample_counts) {
    std::size_t total = 1U;
    for (std::size_t axis = 0; axis < sample_counts.size(); ++axis) {
        const std::size_t count = sample_counts[axis];
        if (count < 2U) {
            return Error{ErrorCode::InvalidGrid,
                         "HGen experiment grids require at least two samples per axis.",
                         {"axis=" + std::to_string(axis), "samples=" + std::to_string(count)}};
        }
        if (total > std::numeric_limits<std::size_t>::max() / count) {
            return Error{ErrorCode::AllocationOverflow,
                         "HGen experiment grid sample count overflows size_t.",
                         {}};
        }
        total *= count;
    }
    return total;
}

} // namespace

struct FieldSource::Impl {
    Generator generator;
    FieldDefinition definition;
};

std::string_view component_kind_name(ComponentKind kind) noexcept {
    switch (kind) {
    case ComponentKind::Sphere:
        return "sphere";
    case ComponentKind::Cube:
        return "cube";
    }
    return "unknown";
}

Result<std::unique_ptr<FieldSource>> FieldSource::create(const FieldDefinition &definition) {
    if (definition.components.empty()) {
        return invalid_definition("An HGen field requires at least one component.");
    }

    auto impl = std::make_unique<Impl>();
    impl->definition = definition;
    try {
        for (std::size_t index = 0; index < definition.components.size(); ++index) {
            const Component &component = definition.components[index];
            if (!finite(component.center)) {
                return Error{ErrorCode::InvalidHermiteData,
                             "HGen component centers must be finite.",
                             {"component=" + std::to_string(index)}};
            }
            if (component.direction &&
                (!finite(*component.direction) || !nonzero(*component.direction))) {
                return Error{ErrorCode::InvalidHermiteData,
                             "HGen component directions must be finite and nonzero.",
                             {"component=" + std::to_string(index)}};
            }
            if (component.side_direction &&
                (!finite(*component.side_direction) || !nonzero(*component.side_direction))) {
                return Error{ErrorCode::InvalidHermiteData,
                             "HGen component side directions must be finite and nonzero.",
                             {"component=" + std::to_string(index)}};
            }

            HERMITE::ISOSURFACE_TYPE hgen_kind;
            switch (component.kind) {
            case ComponentKind::Sphere:
                hgen_kind = HERMITE::SPHERE;
                break;
            case ComponentKind::Cube:
                hgen_kind = HERMITE::CUBE;
                break;
            default:
                return Error{ErrorCode::InvalidHermiteData,
                             "HGen component kind is invalid.",
                             {"component=" + std::to_string(index)}};
            }

            const int field_index = impl->generator.AddComponentField(hgen_kind);
            const double center[3] = {component.center.x, component.center.y, component.center.z};
            impl->generator.ComponentField(field_index).SetCenter(center);
            if (component.direction) {
                const double direction[3] = {component.direction->x, component.direction->y,
                                             component.direction->z};
                impl->generator.ComponentField(field_index).SetDirection(direction);
            }
            if (component.side_direction) {
                const double side_direction[3] = {component.side_direction->x,
                                                  component.side_direction->y,
                                                  component.side_direction->z};
                impl->generator.ComponentField(field_index).SetSideDirection(side_direction);
            }
        }
    } catch (const HERMITE::ERROR &error) {
        return hgen_error("HGen failed while constructing a composite field.", error);
    } catch (const std::exception &error) {
        return Error{ErrorCode::InvalidHermiteData,
                     "HGen field construction raised a standard exception.",
                     {error.what()}};
    } catch (...) {
        return invalid_definition("HGen field construction raised an unknown exception.");
    }

    return std::unique_ptr<FieldSource>(new FieldSource(std::move(impl)));
}

FieldSource::FieldSource(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}

FieldSource::~FieldSource() = default;

Result<double> FieldSource::scalar_at(Point3d index_point) const {
    if (!finite(index_point)) {
        return invalid_definition("HGen scalar queries require finite coordinates.");
    }
    try {
        const double coordinate[3] = {index_point.x, index_point.y, index_point.z};
        const double scalar = impl_->generator.Scalar(coordinate);
        if (!std::isfinite(scalar)) {
            return invalid_definition("HGen returned a non-finite scalar.");
        }
        return scalar;
    } catch (const HERMITE::ERROR &error) {
        return hgen_error("HGen scalar evaluation failed.", error);
    } catch (const std::exception &error) {
        return Error{ErrorCode::InvalidHermiteData,
                     "HGen scalar evaluation raised a standard exception.",
                     {error.what()}};
    } catch (...) {
        return invalid_definition("HGen scalar evaluation raised an unknown exception.");
    }
}

Result<HermiteNormal> FieldSource::normal_at(Point3d index_point) const {
    if (!finite(index_point)) {
        return invalid_definition("HGen normal queries require finite coordinates.");
    }
    try {
        const double coordinate[3] = {index_point.x, index_point.y, index_point.z};
        double normal[3] = {0.0, 0.0, 0.0};
        double gradient_magnitude = 0.0;
        impl_->generator.Normal(coordinate, normal, gradient_magnitude);
        const HermiteNormal result{normal[0], normal[1], normal[2]};
        if (!std::isfinite(result.x) || !std::isfinite(result.y) || !std::isfinite(result.z) ||
            !std::isfinite(gradient_magnitude)) {
            return invalid_definition("HGen returned a non-finite normal or gradient magnitude.");
        }
        return result;
    } catch (const HERMITE::ERROR &error) {
        return hgen_error("HGen normal evaluation failed.", error);
    } catch (const std::exception &error) {
        return Error{ErrorCode::InvalidHermiteData,
                     "HGen normal evaluation raised a standard exception.",
                     {error.what()}};
    } catch (...) {
        return invalid_definition("HGen normal evaluation raised an unknown exception.");
    }
}

Result<ScalarGrid>
FieldSource::make_scalar_grid(const std::array<std::size_t, 3> &sample_counts) const {
    auto total = checked_sample_count(sample_counts);
    if (!total) {
        return total.error();
    }

    try {
        const double spacing[3] = {1.0, 1.0, 1.0};
        std::vector<double> generated;
        impl_->generator.SetScalarGrid(sample_counts.data(), spacing, generated);
        if (generated.size() != total.value()) {
            return Error{ErrorCode::InvalidGrid,
                         "HGen returned an unexpected scalar-grid size.",
                         {"expected=" + std::to_string(total.value()),
                          "actual=" + std::to_string(generated.size())}};
        }

        std::vector<float> values;
        values.reserve(generated.size());
        const double maximum = static_cast<double>(std::numeric_limits<float>::max());
        for (std::size_t index = 0; index < generated.size(); ++index) {
            const double scalar = generated[index];
            if (!std::isfinite(scalar) || scalar > maximum || scalar < -maximum) {
                return Error{ErrorCode::InvalidHermiteData,
                             "HGen generated a scalar that is not representable as float.",
                             {"sample=" + std::to_string(index)}};
            }
            values.push_back(static_cast<float>(scalar));
        }

        return ScalarGrid(GridShape{sample_counts}, GridTransform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}},
                          std::move(values));
    } catch (const HERMITE::ERROR &error) {
        return hgen_error("HGen scalar-grid generation failed.", error);
    } catch (const std::bad_alloc &) {
        return Error{ErrorCode::AllocationOverflow, "Unable to allocate the HGen scalar grid.", {}};
    } catch (const std::exception &error) {
        return Error{ErrorCode::InvalidGrid,
                     "HGen scalar-grid generation raised a standard exception.",
                     {error.what()}};
    } catch (...) {
        return Error{
            ErrorCode::InvalidGrid, "HGen scalar-grid generation raised an unknown exception.", {}};
    }
}

const FieldDefinition &FieldSource::definition() const noexcept { return impl_->definition; }

} // namespace vdc::hgen
