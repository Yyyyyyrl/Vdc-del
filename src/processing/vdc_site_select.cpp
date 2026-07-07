#include "processing/vdc_site_select.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>

namespace {

//! @brief Sparse bucket grid over grid cells for sep_dist proximity queries.
/*!
 * Buckets are keyed by the integer grid cell containing a point; only cells
 * that receive points are allocated. A query examines the ring of cells that
 * can contain a point within sep_dist of the query point.
 */
class SepDistBuckets {
public:
    SepDistBuckets(const UnifiedGrid &grid, double sep_dist,
                   const std::vector<SepRegion> &regions)
        : grid_(grid), sep_dist_(sep_dist), regions_(regions)
    {
        // Distances are measured in physical space: internal coordinates are in
        // index units (unit internal spacing), so each axis is scaled by the
        // physical step per cell. On unit-spacing volumes scale == 1 and the
        // arithmetic is unchanged.
        double max_sep = sep_dist_;
        for (const SepRegion &r : regions_) {
            if (r.sep_dist > max_sep) max_sep = r.sep_dist;
        }
        for (int a = 0; a < 3; ++a) {
            const double phys = grid_.physical_spacing[a];
            scale_[a] = (phys > 0.0) ? phys / grid_.spacing[a] : 1.0;
            const double cell_phys = grid_.spacing[a] * scale_[a];
            ring_[a] = static_cast<int>(std::ceil(max_sep / cell_phys));
            if (ring_[a] < 1) ring_[a] = 1;
        }
    }

    //! @brief Separation distance in effect at (physical) location of p; last matching region wins.
    double local_sep(const Point &p) const
    {
        double sep = sep_dist_;
        if (!regions_.empty()) {
            const double phys[3] = {p.x() * scale_[0], p.y() * scale_[1], p.z() * scale_[2]};
            for (const SepRegion &r : regions_) {
                if (phys[0] >= r.min_coord[0] && phys[0] <= r.max_coord[0] &&
                    phys[1] >= r.min_coord[1] && phys[1] <= r.max_coord[1] &&
                    phys[2] >= r.min_coord[2] && phys[2] <= r.max_coord[2]) {
                    sep = r.sep_dist;
                }
            }
        }
        return sep;
    }

    //! @brief True iff every stored point q lies at distance >= min(sep(p), sep(q)) from p.
    bool is_separated(const Point &p) const
    {
        const double sep_p = local_sep(p);
        int ci[3];
        cell_of(p, ci);
        for (int di = -ring_[0]; di <= ring_[0]; ++di) {
            for (int dj = -ring_[1]; dj <= ring_[1]; ++dj) {
                for (int dk = -ring_[2]; dk <= ring_[2]; ++dk) {
                    auto it = buckets_.find(pack(ci[0] + di, ci[1] + dj, ci[2] + dk));
                    if (it == buckets_.end()) continue;
                    for (const Point &q : it->second) {
                        const double dx = (p.x() - q.x()) * scale_[0];
                        const double dy = (p.y() - q.y()) * scale_[1];
                        const double dz = (p.z() - q.z()) * scale_[2];
                        const double thr = regions_.empty()
                            ? sep_p
                            : std::min(sep_p, local_sep(q));
                        if (dx * dx + dy * dy + dz * dz < thr * thr) {
                            return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    void insert(const Point &p)
    {
        int ci[3];
        cell_of(p, ci);
        buckets_[pack(ci[0], ci[1], ci[2])].push_back(p);
    }

private:
    void cell_of(const Point &p, int ci[3]) const
    {
        const double c[3] = {p.x(), p.y(), p.z()};
        for (int a = 0; a < 3; ++a) {
            ci[a] = static_cast<int>(std::floor((c[a] - grid_.min_coord[a]) / grid_.spacing[a]));
        }
    }

    static uint64_t pack(int i, int j, int k)
    {
        // 21 bits per axis, offset so slightly negative cells (boundary points) stay valid.
        const uint64_t off = 1u << 20;
        return ((static_cast<uint64_t>(i) + off) << 42) |
               ((static_cast<uint64_t>(j) + off) << 21) |
               (static_cast<uint64_t>(k) + off);
    }

    const UnifiedGrid &grid_;
    double sep_dist_;
    std::vector<SepRegion> regions_;
    double scale_[3];
    int ring_[3];
    std::unordered_map<uint64_t, std::vector<Point>> buckets_;
};

//! @brief Scalar values at the 8 corners of cube (i,j,k), corner index bit order (x,y,z).
struct CubeCorners {
    double v[2][2][2];

    CubeCorners(const UnifiedGrid &grid, int i, int j, int k)
    {
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b)
                for (int c = 0; c < 2; ++c)
                    v[a][b][c] = grid.get_value(i + a, j + b, k + c);
    }

    //! @brief Trilinear interpolation at fractional offsets in [0,1]^3.
    double at(double fx, double fy, double fz) const
    {
        const double c00 = v[0][0][0] * (1 - fx) + v[1][0][0] * fx;
        const double c10 = v[0][1][0] * (1 - fx) + v[1][1][0] * fx;
        const double c01 = v[0][0][1] * (1 - fx) + v[1][0][1] * fx;
        const double c11 = v[0][1][1] * (1 - fx) + v[1][1][1] * fx;
        const double c0 = c00 * (1 - fy) + c10 * fy;
        const double c1 = c01 * (1 - fy) + c11 * fy;
        return c0 * (1 - fz) + c1 * fz;
    }
};

struct SelectionContext {
    const UnifiedGrid &grid;
    float isovalue;
    int segments; // subdiv + 1 segments per cube axis
    SepDistBuckets buckets;
    SiteSelectionStats stats;
};

//! @brief World position of subdivision vertex (a,b,c) of cube (i,j,k).
Point subvertex_position(const UnifiedGrid &grid, int i, int j, int k,
                         int a, int b, int c, int segments)
{
    const double n = static_cast<double>(segments);
    return Point((i + a / n) * grid.spacing[0] + grid.min_coord[0],
                 (j + b / n) * grid.spacing[1] + grid.min_coord[1],
                 (k + c / n) * grid.spacing[2] + grid.min_coord[2]);
}

//! @brief Test one (sub)edge; if bipolar, add the isosurface intersection when separated.
void process_subedge(SelectionContext &ctx, const CubeCorners &corners,
                     int i, int j, int k,
                     int a0, int b0, int c0, int a1, int b1, int c1,
                     std::vector<Point> &selected)
{
    const double n = static_cast<double>(ctx.segments);
    const double s0 = corners.at(a0 / n, b0 / n, c0 / n);
    const double s1 = corners.at(a1 / n, b1 / n, c1 / n);
    const bool below0 = s0 < ctx.isovalue;
    const bool below1 = s1 < ctx.isovalue;
    if (below0 == below1) return;
    ctx.stats.bipolar_edges++;

    const double t = (ctx.isovalue - s0) / (s1 - s0);
    const Point p0 = subvertex_position(ctx.grid, i, j, k, a0, b0, c0, ctx.segments);
    const Point p1 = subvertex_position(ctx.grid, i, j, k, a1, b1, c1, ctx.segments);
    const Point p(p0.x() + t * (p1.x() - p0.x()),
                  p0.y() + t * (p1.y() - p0.y()),
                  p0.z() + t * (p1.z() - p0.z()));

    if (ctx.buckets.is_separated(p)) {
        ctx.buckets.insert(p);
        selected.push_back(p);
        ctx.stats.accepted++;
    }
}

//! @brief Boundary pass: all (sub)edges of one grid-boundary facet of cube (i,j,k).
/*!
 * @param orth_dir Axis orthogonal to the facet (0/1/2)
 * @param side 0 = facet on the min boundary plane, 1 = max
 */
void process_boundary_facet(SelectionContext &ctx, const CubeCorners &corners,
                            int i, int j, int k, int orth_dir, int side,
                            std::vector<Point> &selected)
{
    const int N = ctx.segments;
    const int fixed = (side == 0) ? 0 : N;
    const int u_axis = (orth_dir + 1) % 3;
    const int v_axis = (orth_dir + 2) % 3;

    auto lattice = [&](int u, int v, int out[3]) {
        out[orth_dir] = fixed;
        out[u_axis] = u;
        out[v_axis] = v;
    };

    int e0[3], e1[3];
    for (int u = 0; u <= N; ++u) {
        for (int v = 0; v <= N; ++v) {
            if (u < N) { // +u edge
                lattice(u, v, e0);
                lattice(u + 1, v, e1);
                process_subedge(ctx, corners, i, j, k,
                                e0[0], e0[1], e0[2], e1[0], e1[1], e1[2], selected);
            }
            if (v < N) { // +v edge
                lattice(u, v, e0);
                lattice(u, v + 1, e1);
                process_subedge(ctx, corners, i, j, k,
                                e0[0], e0[1], e0[2], e1[0], e1[1], e1[2], selected);
            }
        }
    }
}

} // namespace

std::vector<Point> select_sites_max_sep(
    const UnifiedGrid &grid,
    const std::vector<Cube> &activeCubes,
    float isovalue,
    double sep_dist,
    int subdiv,
    const std::vector<SepRegion> &regions,
    SiteSelectionStats *stats)
{
    SelectionContext ctx{grid, isovalue, std::max(0, subdiv) + 1,
                         SepDistBuckets(grid, sep_dist, regions), SiteSelectionStats{}};
    std::vector<Point> selected;

    // ------------------------------------------------------------------------
    // Pass 1: boundary facets first, so boundary points win separation conflicts
    // and the isosurface fits cleanly against the grid boundary.
    // ------------------------------------------------------------------------
    for (const Cube &cube : activeCubes) {
        const int idx[3] = {cube.indices[0], cube.indices[1], cube.indices[2]};
        const bool on_boundary =
            idx[0] == 0 || idx[0] == grid.num_cells[0] - 2 ||
            idx[1] == 0 || idx[1] == grid.num_cells[1] - 2 ||
            idx[2] == 0 || idx[2] == grid.num_cells[2] - 2;
        if (!on_boundary) continue;

        const CubeCorners corners(grid, idx[0], idx[1], idx[2]);
        for (int d = 0; d < 3; ++d) {
            if (idx[d] == 0) {
                process_boundary_facet(ctx, corners, idx[0], idx[1], idx[2], d, 0, selected);
            }
            if (idx[d] == grid.num_cells[d] - 2) {
                process_boundary_facet(ctx, corners, idx[0], idx[1], idx[2], d, 1, selected);
            }
        }
    }
    ctx.stats.boundary_accepted = ctx.stats.accepted;

    // ------------------------------------------------------------------------
    // Pass 2: interior. Each subdivision vertex not on a max face of its cube
    // owns its three outgoing (+x,+y,+z) edges, so every grid (sub)edge is
    // examined exactly once across cubes (max-boundary-plane edges were pass 1).
    // ------------------------------------------------------------------------
    const int N = ctx.segments;
    for (const Cube &cube : activeCubes) {
        const int i = cube.indices[0];
        const int j = cube.indices[1];
        const int k = cube.indices[2];
        const CubeCorners corners(grid, i, j, k);

        for (int a = 0; a < N; ++a) {
            for (int b = 0; b < N; ++b) {
                for (int c = 0; c < N; ++c) {
                    process_subedge(ctx, corners, i, j, k, a, b, c, a + 1, b, c, selected);
                    process_subedge(ctx, corners, i, j, k, a, b, c, a, b + 1, c, selected);
                    process_subedge(ctx, corners, i, j, k, a, b, c, a, b, c + 1, selected);
                }
            }
        }
    }

    if (stats) {
        *stats = ctx.stats;
    }
    return selected;
}
