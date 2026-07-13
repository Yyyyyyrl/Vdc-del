#ifndef VDC_DELAUNAY_DELAUNAY_STATE_H
#define VDC_DELAUNAY_DELAUNAY_STATE_H

#include "geometry/triangle_intersection.h"
#include "vdc/mesh.h"
#include "vdc/result.h"

#include <array>
#include <cstddef>
#include <climits>
#include <limits>
#include <optional>
#include <vector>

namespace vdc::delaunay {

template <typename Tag>
struct StrongId {
    static constexpr std::size_t kInvalid = std::numeric_limits<std::size_t>::max();

    std::size_t value = kInvalid;

    StrongId() = default;
    explicit StrongId(std::size_t id) : value(id) {}

    [[nodiscard]] int legacy_value() const noexcept
    {
        return valid() && value <= static_cast<std::size_t>(INT_MAX)
                   ? static_cast<int>(value)
                   : -1;
    }


    [[nodiscard]] bool valid() const noexcept { return value != kInvalid; }
    friend bool operator==(StrongId first, StrongId second) { return first.value == second.value; }
    friend bool operator!=(StrongId first, StrongId second) { return !(first == second); }
    friend bool operator<(StrongId first, StrongId second) { return first.value < second.value; }
};

using VertexId = StrongId<struct VertexIdTag>;
using CellId = StrongId<struct CellIdTag>;

enum class SiteKind {
    Surface,
    Dummy,
    Refined,
};

struct VertexMetadata {
    VertexId id;
    SiteKind kind = SiteKind::Surface;
    std::optional<Point3d> isosurface_sample;
};

enum class CellSign {
    Negative,
    Positive,
};

struct CellMetadata {
    CellId id;
    Point3d circumcenter = {0.0, 0.0, 0.0};
    double circumcenter_scalar = 0.0;
    CellSign sign = CellSign::Negative;
    std::array<bool, 4> isosurface_facets = {false, false, false, false};
};

struct SiteCandidate {
    geometry::Point3 point;
    SiteKind kind = SiteKind::Surface;
    std::optional<Point3d> isosurface_sample;
    std::size_t source_order = 0;
};

struct CanonicalSite {
    VertexMetadata metadata;
    geometry::Point3 point;
};

struct SiteCanonicalizationStats {
    std::size_t input_sites = 0;
    std::size_t canonical_sites = 0;
    std::size_t merged_sites = 0;
    std::size_t dummy_real_collisions = 0;
};

struct SiteCanonicalization {
    std::vector<CanonicalSite> sites;
    SiteCanonicalizationStats stats;
};

inline constexpr double kDefaultDummyOffsetGridSteps = 4.0;

struct DelaunayBuildOptions {
    double dummy_offset_grid_steps = kDefaultDummyOffsetGridSteps;
};

struct RefinementSiteStats {
    std::size_t merged_sites = 0;
    std::size_t dummy_collisions = 0;
};

enum class RefinementMergeOutcome {
    ExistingRealPreserved,
    DummyUpgraded,
};

[[nodiscard]] RefinementMergeOutcome merge_refinement_metadata(
    VertexMetadata& existing);

template <typename Triangulation>
struct DelaunayState {
    Triangulation triangulation;
    SiteCanonicalizationStats site_stats;
    RefinementSiteStats refinement_site_stats;
};

[[nodiscard]] Result<SiteCanonicalization> canonicalize_sites(
    const std::vector<SiteCandidate>& candidates);

} // namespace vdc::delaunay

#endif // VDC_DELAUNAY_DELAUNAY_STATE_H
