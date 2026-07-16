#include "delaunay/delaunay_state.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <vector>

namespace {

using vdc::Point3d;
using vdc::delaunay::SiteCandidate;
using vdc::delaunay::SiteKind;

SiteCandidate candidate(
    double x,
    SiteKind kind,
    std::optional<Point3d> sample = std::nullopt,
    std::size_t source = 0)
{
    return SiteCandidate{{x, 0.0, 0.0}, kind, sample, source};
}

} // namespace

TEST_CASE("site canonicalization assigns stable source strong IDs") {
    const std::vector<SiteCandidate> input = {
        candidate(2.0, SiteKind::Surface, Point3d{2.0, 1.0, 0.0}, 0),
        candidate(1.0, SiteKind::Surface, Point3d{1.0, 1.0, 0.0}, 1),
        candidate(2.0, SiteKind::Surface, Point3d{2.0, 1.0, 0.0}, 2),
    };
    const auto result = vdc::delaunay::canonicalize_sites(input);
    REQUIRE(result);
    REQUIRE(result.value().sites.size() == 2);
    CHECK(result.value().sites[0].metadata.id.value == 2);
    CHECK(result.value().sites[1].metadata.id.value == 1);
    CHECK(result.value().sites[0].point == input[0].point);
    CHECK(result.value().stats.merged_sites == 1);
}

TEST_CASE("real sites win exact dummy collisions in either order")
{
    const Point3d sample{4.0, 5.0, 6.0};
    for (const auto& input : std::vector<std::vector<SiteCandidate>>{
             {candidate(1.0, SiteKind::Dummy, std::nullopt, 0),
              candidate(1.0, SiteKind::Surface, sample, 1)},
             {candidate(1.0, SiteKind::Surface, sample, 0),
              candidate(1.0, SiteKind::Dummy, std::nullopt, 1)}}) {
        const auto result = vdc::delaunay::canonicalize_sites(input);
        REQUIRE(result);
        REQUIRE(result.value().sites.size() == 1);
        CHECK(result.value().sites[0].metadata.kind == SiteKind::Surface);
        CHECK(result.value().sites[0].metadata.isosurface_sample.has_value());
        CHECK(result.value().stats.dummy_real_collisions == 1);
    }
}

TEST_CASE("conflicting exact real sites are rejected")
{
    const auto differing_samples = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Surface, Point3d{1.0, 0.0, 0.0}, 0),
        candidate(1.0, SiteKind::Surface, Point3d{2.0, 0.0, 0.0}, 1),
    });
    REQUIRE_FALSE(differing_samples);
    CHECK(differing_samples.error().code == vdc::ErrorCode::DuplicateSiteConflict);

    const auto surface_refined = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Surface, Point3d{1.0, 0.0, 0.0}, 0),
        candidate(1.0, SiteKind::Refined, std::nullopt, 1),
    });
    REQUIRE_FALSE(surface_refined);
}

TEST_CASE("dummy sites reject real-site-only sample metadata")
{
    const auto result = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Dummy, Point3d{1.0, 0.0, 0.0}, 8),
    });
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::InvalidArgument);
}

TEST_CASE("canonicalization uses exact rather than epsilon point equality")
{
    const double adjacent = std::nextafter(1.0, 2.0);
    const auto result = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Dummy, std::nullopt, 0),
        candidate(adjacent, SiteKind::Dummy, std::nullopt, 1),
    });
    REQUIRE(result);
    CHECK(result.value().sites.size() == 2);
}

TEST_CASE("canonicalization rejects invalid source identity") {
    const auto duplicate_source = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Dummy, std::nullopt, 0),
        candidate(2.0, SiteKind::Dummy, std::nullopt, 0),
    });
    REQUIRE_FALSE(duplicate_source);
    CHECK(duplicate_source.error().code == vdc::ErrorCode::InvalidArgument);

    const auto out_of_range_source = vdc::delaunay::canonicalize_sites({
        candidate(1.0, SiteKind::Dummy, std::nullopt, 1),
    });
    REQUIRE_FALSE(out_of_range_source);
    CHECK(out_of_range_source.error().code == vdc::ErrorCode::InvalidArgument);
}

TEST_CASE("refinement collisions preserve real sites and upgrade dummy sites")
{
    vdc::delaunay::VertexMetadata surface{
        vdc::delaunay::VertexId{3},
        SiteKind::Surface,
        Point3d{1.0, 2.0, 3.0}};
    CHECK(vdc::delaunay::merge_refinement_metadata(surface) ==
          vdc::delaunay::RefinementMergeOutcome::ExistingRealPreserved);
    CHECK(surface.kind == SiteKind::Surface);
    CHECK(surface.isosurface_sample.has_value());

    vdc::delaunay::VertexMetadata dummy{
        vdc::delaunay::VertexId{4}, SiteKind::Dummy, std::nullopt};
    CHECK(vdc::delaunay::merge_refinement_metadata(dummy) ==
          vdc::delaunay::RefinementMergeOutcome::DummyUpgraded);
    CHECK(dummy.kind == SiteKind::Refined);
    CHECK_FALSE(dummy.isosurface_sample.has_value());
}
