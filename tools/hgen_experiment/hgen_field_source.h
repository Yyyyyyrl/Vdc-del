#ifndef VDC_TOOLS_HGEN_EXPERIMENT_HGEN_FIELD_SOURCE_H
#define VDC_TOOLS_HGEN_EXPERIMENT_HGEN_FIELD_SOURCE_H

#include "vdc/hermite_data.h"
#include "vdc/scalar_grid.h"

#include <array>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

namespace vdc::hgen {

enum class ComponentKind {
    Sphere,
    Cube,
};

struct Component {
    ComponentKind kind = ComponentKind::Sphere;
    Point3d center{0.0, 0.0, 0.0};
    std::optional<Point3d> direction;
    std::optional<Point3d> side_direction;
};

struct FieldDefinition {
    std::vector<Component> components;
};

[[nodiscard]] std::string_view component_kind_name(ComponentKind kind) noexcept;

//! Read-only adapter around one external HGen composite field.
class FieldSource final : public HermiteNormalSource {
  public:
    [[nodiscard]] static Result<std::unique_ptr<FieldSource>>
    create(const FieldDefinition &definition);

    ~FieldSource() override;

    FieldSource(const FieldSource &) = delete;
    FieldSource &operator=(const FieldSource &) = delete;

    [[nodiscard]] Result<double> scalar_at(Point3d index_point) const;
    [[nodiscard]] Result<HermiteNormal> normal_at(Point3d index_point) const override;
    [[nodiscard]] Result<ScalarGrid>
    make_scalar_grid(const std::array<std::size_t, 3> &sample_counts) const;

    [[nodiscard]] const FieldDefinition &definition() const noexcept;

  private:
    struct Impl;

    explicit FieldSource(std::unique_ptr<Impl> impl);

    std::unique_ptr<Impl> impl_;
};

} // namespace vdc::hgen

#endif // VDC_TOOLS_HGEN_EXPERIMENT_HGEN_FIELD_SOURCE_H
