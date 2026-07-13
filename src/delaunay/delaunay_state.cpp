#include "delaunay/delaunay_state.h"

#include <map>
#include <climits>
#include <sstream>
#include <utility>

namespace vdc::delaunay {
namespace {

bool same_sample(const std::optional<Point3d>& first, const std::optional<Point3d>& second)
{
    if (first.has_value() != second.has_value()) {
        return false;
    }
    return !first || (first->x == second->x && first->y == second->y && first->z == second->z);
}

bool is_real(SiteKind kind)
{
    return kind != SiteKind::Dummy;
}

Error duplicate_conflict(
    const SiteCandidate& existing, const SiteCandidate& incoming)
{
    std::ostringstream point;
    point << "point=(" << incoming.point.x() << "," << incoming.point.y() << ","
          << incoming.point.z() << ")";
    return Error{
        ErrorCode::DuplicateSiteConflict,
        "Conflicting real Delaunay sites occupy the same exact point",
        {point.str(),
         "first_source=" + std::to_string(existing.source_order),
         "second_source=" + std::to_string(incoming.source_order)}};
}

} // namespace

Result<SiteCanonicalization> canonicalize_sites(
    const std::vector<SiteCandidate>& candidates)
{
    SiteCanonicalization result;
    result.stats.input_sites = candidates.size();
    if (candidates.size() > static_cast<std::size_t>(INT_MAX)) {
        return Error{
            ErrorCode::AllocationOverflow,
            "Delaunay site count exceeds the legacy indexing range",
            {"sites=" + std::to_string(candidates.size())}};
    }

    std::map<geometry::Point3, std::size_t> point_to_site;
    std::vector<SiteCandidate> canonical_candidates;
    canonical_candidates.reserve(candidates.size());

    for (const SiteCandidate& candidate : candidates) {
        if (candidate.kind == SiteKind::Dummy && candidate.isosurface_sample) {
            return Error{
                ErrorCode::InvalidArgument,
                "Dummy Delaunay sites cannot carry isosurface sample metadata",
                {"source=" + std::to_string(candidate.source_order)}};
        }
        const auto [iterator, inserted] =
            point_to_site.emplace(candidate.point, canonical_candidates.size());
        if (inserted) {
            canonical_candidates.push_back(candidate);
            continue;
        }

        ++result.stats.merged_sites;
        SiteCandidate& existing = canonical_candidates[iterator->second];
        const bool existing_real = is_real(existing.kind);
        const bool incoming_real = is_real(candidate.kind);
        if (existing_real && incoming_real) {
            if (existing.kind != candidate.kind ||
                !same_sample(existing.isosurface_sample, candidate.isosurface_sample)) {
                return duplicate_conflict(existing, candidate);
            }
            continue;
        }
        if (existing_real != incoming_real) {
            ++result.stats.dummy_real_collisions;
            if (incoming_real) {
                const std::size_t first_source = existing.source_order;
                existing = candidate;
                existing.source_order = first_source;
            }
        }
    }

    result.sites.reserve(canonical_candidates.size());
    for (std::size_t index = 0; index < canonical_candidates.size(); ++index) {
        const SiteCandidate& candidate = canonical_candidates[index];
        result.sites.push_back(CanonicalSite{
            VertexMetadata{VertexId{index}, candidate.kind, candidate.isosurface_sample},
            candidate.point});
    }
    result.stats.canonical_sites = result.sites.size();
    return result;
}

RefinementMergeOutcome merge_refinement_metadata(VertexMetadata& existing)
{
    if (existing.kind != SiteKind::Dummy) {
        return RefinementMergeOutcome::ExistingRealPreserved;
    }
    existing.kind = SiteKind::Refined;
    existing.isosurface_sample.reset();
    return RefinementMergeOutcome::DummyUpgraded;
}

} // namespace vdc::delaunay
