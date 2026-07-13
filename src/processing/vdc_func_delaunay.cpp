#include "processing/vdc_func.h"
#include "core/vdc_timing.h"
#include "delaunay/delaunay_state.h"

#include <cmath>
#include <exception>

//! @brief Adds dummy points from a facet for Voronoi diagram bounding.
std::vector<Point> add_dummy_from_facet(const GridFacets &facet,
                                        const vdc::ScalarGrid &data_grid,
                                        double supersample_multiplier,
                                        double dummy_offset_grid_steps)
{
    std::vector<Point> points;

    // 2D slice dimension
    int dim0 = facet.axis_size[0];
    int dim1 = facet.axis_size[1];

    // For convenience
    int d = facet.orth_dir;
    int d1 = facet.axis_dir[0];
    int d2 = facet.axis_dir[1];

    // and localSize[] = (maxIndex[i] - minIndex[i] + 1)
    // The grid spacing in each dimension
    double dx[3] = {1.0, 1.0, 1.0};

    // Loop over the 2D slice
    for (int coord1 = 0; coord1 < dim1; coord1++)
    {
        for (int coord0 = 0; coord0 < dim0; coord0++)
        {
            if (!facet.CubeFlag(coord0, coord1))
                continue;

            // localX[d1] = coord0, localX[d2] = coord1
            int localX[3] = {0, 0, 0};
            localX[d1] = coord0;
            localX[d2] = coord1;

            // side=0 => localX[d] = 0, side=1 => localX[d] = localSize[d]-1
            localX[d] = (facet.side == 0) ? 0 : (facet.localSize[d] - 1);

            // Convert localX -> global indices
            int g[3];
            for (int i = 0; i < 3; i++)
            {
                g[i] = localX[i] + facet.minIndex[i];
            }

            // Compute center in real-world coordinates
            double cx = (g[0] + 0.5) * dx[0];
            double cy = (g[1] + 0.5) * dx[1];
            double cz = (g[2] + 0.5) * dx[2];

            // Offset by +/- dx[d]
            // The offset multiplier is for avoid bipolar edges touching dummy voronoi cells
            const double offsetMultiplier = supersample_multiplier > 0.0 ? supersample_multiplier : 1.0;
            const double signed_offset = facet.side == 0
                                             ? -dummy_offset_grid_steps
                                             : dummy_offset_grid_steps;
            double offset = signed_offset * dx[d] * offsetMultiplier;
            if (d == 0)
                cx += offset;
            else if (d == 1)
                cy += offset;
            else
                cz += offset;

            points.emplace_back(cx, cy, cz);
        }
    }

    return points;
}

static vdc::Result<std::vector<vdc::delaunay::SiteCandidate>> collect_delaunay_candidates(
    const vdc::ScalarGrid& grid,
    const std::vector<std::vector<GridFacets>>& grid_facets,
    const std::vector<Point>& surface_sites,
    const std::vector<Point>& surface_samples,
    const VdcParam& vdc_param,
    const vdc::delaunay::DelaunayBuildOptions& build_options)
{
    if (surface_sites.size() != surface_samples.size()) {
        return vdc::Error{
            vdc::ErrorCode::InvalidArgument,
            "Delaunay surface site and sample counts differ",
            {"sites=" + std::to_string(surface_sites.size()),
             "samples=" + std::to_string(surface_samples.size())}};
    }

    std::vector<vdc::delaunay::SiteCandidate> candidates;
    candidates.reserve(surface_sites.size());
    for (std::size_t index = 0; index < surface_sites.size(); ++index) {
        const Point& site = surface_sites[index];
        const Point& sample = surface_samples[index];
        candidates.push_back(vdc::delaunay::SiteCandidate{
            site,
            vdc::delaunay::SiteKind::Surface,
            vdc::Point3d{sample.x(), sample.y(), sample.z()},
            index});
    }

    const double supersampleMultiplier = vdc_param.supersample
                                             ? static_cast<double>(vdc_param.supersample_r)
                                             : 1.0;

    if (vdc_param.multi_isov)
    {
        for (int d = 0; d < 3; ++d)
        { // Assuming 3 dimensions
            for (const auto &f : grid_facets[d])
            {
                auto pointsf = add_dummy_from_facet(
                    f,
                    grid,
                    supersampleMultiplier,
                    build_options.dummy_offset_grid_steps);
                for (const Point& point : pointsf) {
                    candidates.push_back(vdc::delaunay::SiteCandidate{
                        point,
                        vdc::delaunay::SiteKind::Dummy,
                        std::nullopt,
                        candidates.size()});
                }
            }
        }
    }
    return candidates;
}

vdc::Result<vdc::delaunay::SiteCanonicalizationStats> construct_delaunay_triangulation(
    Delaunay& dt,
    const vdc::ScalarGrid& grid,
    const std::vector<std::vector<GridFacets>>& grid_facets,
    const VdcParam& vdc_param,
    const std::vector<Point>& surface_sites,
    const std::vector<Point>& surface_samples,
    const vdc::delaunay::DelaunayBuildOptions& build_options)
{
    TimingStats& timer = TimingStats::getInstance();

    if (!std::isfinite(build_options.dummy_offset_grid_steps) ||
        build_options.dummy_offset_grid_steps <= 0.0) {
        return vdc::Error{
            vdc::ErrorCode::InvalidArgument,
            "Delaunay dummy-site offset must be finite and positive",
            {"dummy_offset_grid_steps=" +
             std::to_string(build_options.dummy_offset_grid_steps)}};
    }

    timer.startTimer("Collect Delaunay points", "3. Delaunay Triangulation Construction");
    auto candidates = collect_delaunay_candidates(
        grid,
        grid_facets,
        surface_sites,
        surface_samples,
        vdc_param,
        build_options);
    timer.stopTimer("Collect Delaunay points", "3. Delaunay Triangulation Construction");
    if (!candidates) {
        return candidates.error();
    }

    auto canonicalization = vdc::delaunay::canonicalize_sites(candidates.value());
    if (!canonicalization) {
        return canonicalization.error();
    }

    std::vector<std::pair<Point, VertexInfo>> delaunay_points;
    delaunay_points.reserve(canonicalization.value().sites.size());
    for (const auto& site : canonicalization.value().sites) {
        VertexInfo info;
        info.metadata = site.metadata;
        delaunay_points.emplace_back(site.point, std::move(info));
    }

    dt.clear();

    // Batch insert all points
    timer.startTimer("Insert vertices", "3. Delaunay Triangulation Construction");
    try {
        dt.insert(delaunay_points.begin(), delaunay_points.end());
    } catch (const std::exception& error) {
        timer.stopTimer("Insert vertices", "3. Delaunay Triangulation Construction");
        return vdc::Error{
            vdc::ErrorCode::DelaunayConstructionFailed,
            "CGAL failed while constructing the Delaunay triangulation",
            {error.what()}};
    }
    timer.stopTimer("Insert vertices", "3. Delaunay Triangulation Construction");

    // Assign indices to cells for debugging and tracking
    timer.startTimer("Assign cell indices", "3. Delaunay Triangulation Construction");
    std::size_t cellIndex = 0;
    for (auto cit = dt.finite_cells_begin(); cit != dt.finite_cells_end(); ++cit)
    {
        if (cellIndex > static_cast<std::size_t>(INT_MAX)) {
            return vdc::Error{
                vdc::ErrorCode::AllocationOverflow,
                "Delaunay cell count exceeds the legacy indexing range",
                {}};
        }
        cit->info().metadata.id = vdc::delaunay::CellId{cellIndex++};
    }
    timer.stopTimer("Assign cell indices", "3. Delaunay Triangulation Construction");
    return canonicalization.value().stats;
}
