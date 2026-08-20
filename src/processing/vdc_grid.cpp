#include "processing/vdc_grid.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace vdc {
namespace {

int supersampled_axis_count(std::size_t sample_count, int factor) {
    if (factor <= 0) {
        throw std::invalid_argument("Supersampling factor must be positive");
    }
    const std::size_t cell_count = sample_count - 1;
    const std::size_t maximum = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (cell_count > (maximum - 1) / static_cast<std::size_t>(factor)) {
        throw std::overflow_error("Supersampled grid dimension exceeds int range");
    }
    return static_cast<int>(cell_count * static_cast<std::size_t>(factor) + 1);
}

std::size_t checked_storage_size(int nx, int ny, int nz) {
    const std::size_t x = static_cast<std::size_t>(nx);
    const std::size_t y = static_cast<std::size_t>(ny);
    const std::size_t z = static_cast<std::size_t>(nz);
    if (x > std::numeric_limits<std::size_t>::max() / y ||
        x * y > std::numeric_limits<std::size_t>::max() / z) {
        throw std::overflow_error("Grid storage size overflows size_t");
    }
    return x * y * z;
}

} // namespace

GridFacets::GridFacets(int d, int s, const int minIdx[DIM3], const int maxIdx[DIM3])
    : orth_dir(d), side(s) {
    for (int i = 0; i < DIM3; i++) {
        minIndex[i] = minIdx[i];
        maxIndex[i] = maxIdx[i];
        localSize[i] = (maxIndex[i] - minIndex[i] + 1);
    }

    axis_dir[0] = (orth_dir + 1) % DIM3;
    axis_dir[1] = (orth_dir + 2) % DIM3;

    axis_size[0] = localSize[axis_dir[0]];
    axis_size[1] = localSize[axis_dir[1]];

    if (axis_size[0] < 0 || axis_size[1] < 0) {
        throw std::invalid_argument("Grid facet extent must be nonnegative");
    }
    const std::size_t first_size = static_cast<std::size_t>(axis_size[0]);
    const std::size_t second_size = static_cast<std::size_t>(axis_size[1]);
    if (first_size != 0 && second_size > std::numeric_limits<std::size_t>::max() / first_size) {
        throw std::overflow_error("Grid facet storage size overflows size_t");
    }
    cube_flag.resize(first_size * second_size, 0);
}

void GridFacets::SetFlag(int coord0, int coord1, bool flag) {
    cube_flag[static_cast<std::size_t>(index(coord0, coord1))] = flag ? 1U : 0U;
}

bool GridFacets::CubeFlag(int coord0, int coord1) const {
    return cube_flag[static_cast<std::size_t>(index(coord0, coord1))] != 0;
}

int GridFacets::index(int coord0, int coord1) const { return coord1 * axis_size[0] + coord0; }

void zero_boundary_shell(vdc::ScalarGrid &grid) {
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);
    if (nx <= 0 || ny <= 0 || nz <= 0)
        return;

    float fill_value = std::numeric_limits<float>::infinity();
    for (int z = 0; z < nz; ++z) {
        for (int y = 0; y < ny; ++y) {
            for (int x = 0; x < nx; ++x) {
                fill_value =
                    std::min(fill_value, grid.value_unchecked(static_cast<std::size_t>(x),
                                                              static_cast<std::size_t>(y),
                                                              static_cast<std::size_t>(z)));
            }
        }
    }

    auto assign = [&](int x, int y, int z) {
        if (x < 0 || x >= nx || y < 0 || y >= ny || z < 0 || z >= nz)
            return;
        (void)grid.set_value(static_cast<std::size_t>(x), static_cast<std::size_t>(y),
                             static_cast<std::size_t>(z), fill_value);
    };

    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            assign(x, y, 0);
            assign(x, y, nz - 1);
        }
    }

    for (int x = 0; x < nx; ++x) {
        for (int z = 0; z < nz; ++z) {
            assign(x, 0, z);
            assign(x, ny - 1, z);
        }
    }

    for (int y = 0; y < ny; ++y) {
        for (int z = 0; z < nz; ++z) {
            assign(0, y, z);
            assign(nx - 1, y, z);
        }
    }
}

bool boundary_crosses_isovalue(const vdc::ScalarGrid &grid, float isovalue) {
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);
    if (nx <= 0 || ny <= 0 || nz <= 0)
        return false;

    float boundary_min = std::numeric_limits<float>::infinity();
    float boundary_max = -std::numeric_limits<float>::infinity();

    auto consider = [&](int x, int y, int z) {
        if (x < 0 || x >= nx || y < 0 || y >= ny || z < 0 || z >= nz)
            return;
        const float val = grid.value_unchecked(
            static_cast<std::size_t>(x), static_cast<std::size_t>(y), static_cast<std::size_t>(z));
        boundary_min = std::min(boundary_min, val);
        boundary_max = std::max(boundary_max, val);
    };

    for (int x = 0; x < nx; ++x) {
        for (int y = 0; y < ny; ++y) {
            consider(x, y, 0);
            consider(x, y, nz - 1);
        }
    }

    for (int x = 0; x < nx; ++x) {
        for (int z = 1; z < nz - 1; ++z) {
            consider(x, 0, z);
            consider(x, ny - 1, z);
        }
    }

    for (int y = 1; y < ny - 1; ++y) {
        for (int z = 1; z < nz - 1; ++z) {
            consider(0, y, z);
            consider(nx - 1, y, z);
        }
    }

    if (!std::isfinite(boundary_min) || !std::isfinite(boundary_max))
        return false;

    return (boundary_min < isovalue) && (isovalue < boundary_max);
}

vdc::ScalarGrid supersample_grid(const vdc::ScalarGrid &grid, int n,
                                 vdc::PipelineMetrics *metrics) {
    std::optional<vdc::ScopedNamedTimer> timer;
    if (metrics != nullptr) {
        timer.emplace(metrics->measure_named("Supersample", "1. Load Data and Grid Formation"));
    }

    const int nx2 = supersampled_axis_count(grid.shape().sample_counts[0], n);
    const int ny2 = supersampled_axis_count(grid.shape().sample_counts[1], n);
    const int nz2 = supersampled_axis_count(grid.shape().sample_counts[2], n);
    const float factor = static_cast<float>(n);
    const float dx2 = grid_physical_spacing(grid, 0) / factor;
    const float dy2 = grid_physical_spacing(grid, 1) / factor;
    const float dz2 = grid_physical_spacing(grid, 2) / factor;

    vdc::ScalarGrid new_grid(
        vdc::GridShape{{static_cast<std::size_t>(nx2), static_cast<std::size_t>(ny2),
                        static_cast<std::size_t>(nz2)}},
        vdc::GridTransform{grid.transform().origin, {dx2, dy2, dz2}},
        std::vector<float>(checked_storage_size(nx2, ny2, nz2), 0.0F));

    for (int z = 0; z < nz2; ++z) {
        for (int y = 0; y < ny2; ++y) {
            for (int x = 0; x < nx2; ++x) {
                const float px = static_cast<float>(x) / factor;
                const float py = static_cast<float>(y) / factor;
                const float pz = static_cast<float>(z) / factor;
                const float value = trilinear_interpolate(Point(px, py, pz), grid);
                (void)new_grid.set_value(static_cast<std::size_t>(x), static_cast<std::size_t>(y),
                                         static_cast<std::size_t>(z), value);
            }
        }
    }

    return new_grid;
}

bool is_cube_active(const vdc::ScalarGrid &grid, int x, int y, int z, float isovalue) {
    if (x < 0 || y < 0 || z < 0 || x + 1 >= grid_sample_count(grid, 0) ||
        y + 1 >= grid_sample_count(grid, 1) || z + 1 >= grid_sample_count(grid, 2)) {
        throw std::out_of_range("Active-cube index is outside the grid cell range");
    }

    static const std::vector<std::tuple<int, int, int>> vertex_offsets = {
        {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};

    auto get_value = [&](int dx, int dy, int dz) -> float {
        return grid.value_unchecked(static_cast<std::size_t>(x + dx),
                                    static_cast<std::size_t>(y + dy),
                                    static_cast<std::size_t>(z + dz));
    };

    float val0 = get_value(0, 0, 0);
    bool is_val0_negative = (val0 < isovalue);

    for (std::size_t i = 1; i < vertex_offsets.size(); ++i) {
        const auto [dx, dy, dz] = vertex_offsets[i];
        float vali = get_value(dx, dy, dz);
        bool is_vali_negative = (vali < isovalue);
        if (is_vali_negative != is_val0_negative)
            return true;
    }

    return false;
}

Point adjust_outside_bound_points(const Point &p, const vdc::ScalarGrid &grid, const Point &v1,
                                  const Point &v2) {
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;
    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);

    float gx = static_cast<float>((p.x() - min_x) / dx);
    float gy = static_cast<float>((p.y() - min_y) / dy);
    float gz = static_cast<float>((p.z() - min_z) / dz);

    if (gx < 0 || gx >= static_cast<float>(nx) || gy < 0 || gy >= static_cast<float>(ny) ||
        gz < 0 || gz >= static_cast<float>(nz)) {
        const float v1_gx = static_cast<float>((v1.x() - min_x) / dx);
        const float v1_gy = static_cast<float>((v1.y() - min_y) / dy);
        const float v1_gz = static_cast<float>((v1.z() - min_z) / dz);

        const float v2_gx = static_cast<float>((v2.x() - min_x) / dx);
        const float v2_gy = static_cast<float>((v2.y() - min_y) / dy);
        const float v2_gz = static_cast<float>((v2.z() - min_z) / dz);

        float t = ((gx - v1_gx) * (v2_gx - v1_gx) + (gy - v1_gy) * (v2_gy - v1_gy) +
                   (gz - v1_gz) * (v2_gz - v1_gz)) /
                  ((v2_gx - v1_gx) * (v2_gx - v1_gx) + (v2_gy - v1_gy) * (v2_gy - v1_gy) +
                   (v2_gz - v1_gz) * (v2_gz - v1_gz));

        t = std::max(0.0f, std::min(t, 1.0f));

        float px = v1_gx + t * (v2_gx - v1_gx);
        float py = v1_gy + t * (v2_gy - v1_gy);
        float pz = v1_gz + t * (v2_gz - v1_gz);

        return Point(px * dx + min_x, py * dy + min_y, pz * dz + min_z);
    }

    return p;
}

CubeIsoCrossings compute_cube_iso_crossings(const vdc::ScalarGrid &grid, int i, int j, int k,
                                            float isovalue) {
    if (i < 0 || j < 0 || k < 0 || i + 1 >= grid_sample_count(grid, 0) ||
        j + 1 >= grid_sample_count(grid, 1) || k + 1 >= grid_sample_count(grid, 2)) {
        throw std::out_of_range("Iso-crossing cube index is outside the grid cell range");
    }

    static const int cubeVertices[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                           {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    static const int cubeEdges[12][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
                                         {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};

    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;

    const float base_x = static_cast<float>(i) * dx + min_x;
    const float base_y = static_cast<float>(j) * dy + min_y;
    const float base_z = static_cast<float>(k) * dz + min_z;

    std::array<Point, 8> vertices;
    std::array<float, 8> scalarValues;
    for (std::size_t v = 0; v < vertices.size(); ++v) {
        vertices[v] = Point(base_x + static_cast<float>(cubeVertices[v][0]) * dx,
                            base_y + static_cast<float>(cubeVertices[v][1]) * dy,
                            base_z + static_cast<float>(cubeVertices[v][2]) * dz);
        scalarValues[v] = grid.value_unchecked(static_cast<std::size_t>(i + cubeVertices[v][0]),
                                               static_cast<std::size_t>(j + cubeVertices[v][1]),
                                               static_cast<std::size_t>(k + cubeVertices[v][2]));
    }

    CubeIsoCrossings crossings;
    for (const auto &edge : cubeEdges) {
        const int idx1 = edge[0];
        const int idx2 = edge[1];
        const std::size_t first_index = static_cast<std::size_t>(idx1);
        const std::size_t second_index = static_cast<std::size_t>(idx2);
        const float val1 = scalarValues[first_index];
        const float val2 = scalarValues[second_index];

        if ((val1 < isovalue && val2 >= isovalue) || (val1 >= isovalue && val2 < isovalue)) {
            const Point intersection = interpolate(vertices[first_index], vertices[second_index],
                                                   val1, val2, isovalue, grid);
            crossings.points[crossings.count++] = intersection;
        }
    }
    return crossings;
}

// Helper function to compute iso-crossing point in an active cube
// Returns the centroid of edge/isovalue intersections (fallback: cube center).
// Note: The Delaunay site can still be chosen independently (e.g., cube center
// vs iso-crossing) via higher-level placement options.
Point compute_iso_crossing_point(const vdc::ScalarGrid &grid, int i, int j, int k, float isovalue,
                                 IsoCrossingAverage average) {
    const CubeIsoCrossings crossings = compute_cube_iso_crossings(grid, i, j, k, isovalue);
    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_z = 0.0;
    for (std::size_t index = 0; index < crossings.count; ++index) {
        sum_x += crossings.points[index].x();
        sum_y += crossings.points[index].y();
        sum_z += crossings.points[index].z();
    }

    if (crossings.count != 0U) {
        if (average == IsoCrossingAverage::DivideByCount) {
            const float count = static_cast<float>(crossings.count);
            return Point(sum_x / count, sum_y / count, sum_z / count);
        }
        const double reciprocal = 1.0 / static_cast<double>(crossings.count);
        return Point(sum_x * reciprocal, sum_y * reciprocal, sum_z * reciprocal);
    }

    return Point(static_cast<float>(i) + 0.5F, static_cast<float>(j) + 0.5F,
                 static_cast<float>(k) + 0.5F);
}

void find_active_cubes(const vdc::ScalarGrid &grid, float isovalue, std::vector<Cube> &cubes) {
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);
    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;
    cubes.clear();

    // OPT-12: is_cube_active() reads eight float corners per cube, so every interior
    // sample is read eight times - 134 M reads on a 256^3 volume - through a
    // function-local static offset table. Record each sample's side of the isovalue
    // once instead. A cube spans only slabs k and k+1, so two slabs are kept and
    // rolled rather than the whole volume: 131 KB on a 256^3 grid instead of 16.7 MB,
    // which matters because a transient allocation that large measurably disturbs the
    // allocator for later phases. The comparison is the same `value < isovalue`
    // expression, so the active set and its order are unchanged.
    const std::size_t row_stride = static_cast<std::size_t>(nx);
    const std::size_t slab_stride = row_stride * static_cast<std::size_t>(ny);
    std::vector<unsigned char> slab_signs(slab_stride * 2U, 0U);

    const auto fill_slab = [&grid, &slab_signs, isovalue, nx, ny, row_stride,
                            slab_stride](const int k) {
        unsigned char *target = slab_signs.data() +
                                (static_cast<std::size_t>(k) % 2U) * slab_stride;
        for (int j = 0; j < ny; ++j) {
            unsigned char *row = target + static_cast<std::size_t>(j) * row_stride;
            for (int i = 0; i < nx; ++i) {
                row[i] = grid.value_unchecked(static_cast<std::size_t>(i),
                                              static_cast<std::size_t>(j),
                                              static_cast<std::size_t>(k)) < isovalue
                             ? 1U
                             : 0U;
            }
        }
    };

    if (nz > 0) {
        fill_slab(0);
    }

    // ScalarGrid stores x as the contiguous axis. Scan in storage order, then
    // restore the legacy x/y/z cube order before returning; Delaunay insertion
    // order remains byte-for-byte compatible without striding through the
    // entire volume for every neighboring sample.
    for (int k = 0; k < nz - 1; ++k) {
        fill_slab(k + 1);
        const unsigned char *lower =
            slab_signs.data() + (static_cast<std::size_t>(k) % 2U) * slab_stride;
        const unsigned char *upper =
            slab_signs.data() + (static_cast<std::size_t>(k + 1) % 2U) * slab_stride;
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t corner =
                    static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * row_stride;
                const unsigned char first = lower[corner];
                const bool cube_is_active = lower[corner + 1U] != first ||
                                            lower[corner + row_stride] != first ||
                                            lower[corner + row_stride + 1U] != first ||
                                            upper[corner] != first ||
                                            upper[corner + 1U] != first ||
                                            upper[corner + row_stride] != first ||
                                            upper[corner + row_stride + 1U] != first;
                if (cube_is_active) {
                    const Point repVertex(static_cast<float>(i) * dx + min_x,
                                          static_cast<float>(j) * dy + min_y,
                                          static_cast<float>(k) * dz + min_z);
                    const Point cubeCenter((static_cast<float>(i) + 0.5F) * dx + min_x,
                                           (static_cast<float>(j) + 0.5F) * dy + min_y,
                                           (static_cast<float>(k) + 0.5F) * dz + min_z);
                    Cube cube(repVertex, cubeCenter, i, j, k);
                    cube.accurateIsoCrossing = compute_iso_crossing_point(grid, i, j, k, isovalue);
                    cubes.push_back(cube);
                }
            }
        }
    }
    std::sort(cubes.begin(), cubes.end(), [](const Cube &first, const Cube &second) {
        if (first.indices[0] != second.indices[0]) {
            return first.indices[0] < second.indices[0];
        }
        if (first.indices[1] != second.indices[1]) {
            return first.indices[1] < second.indices[1];
        }
        return first.indices[2] < second.indices[2];
    });
}

bool is_point_inside_grid(const Point &p, const vdc::ScalarGrid &grid) {
    return (p.x() >= 0.0 && p.x() <= grid_index_max(grid, 0) && p.y() >= 0.0 &&
            p.y() <= grid_index_max(grid, 1) && p.z() >= 0.0 && p.z() <= grid_index_max(grid, 2));
}

Point interpolate(const Point &p1, const Point &p2, float val1, float val2, float isovalue,
                  const vdc::ScalarGrid &grid) {
    (void)grid;
    if (std::abs(val1 - val2) < 1e-6)
        return p1;
    float t = (isovalue - val1) / (val2 - val1);
    return Point(p1.x() + t * (p2.x() - p1.x()), p1.y() + t * (p2.y() - p1.y()),
                 p1.z() + t * (p2.z() - p1.z()));
}

float trilinear_interpolate(const Point &p, const vdc::ScalarGrid &grid) {
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;
    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);

    float gx = static_cast<float>((p.x() - min_x) / dx);
    float gy = static_cast<float>((p.y() - min_y) / dy);
    float gz = static_cast<float>((p.z() - min_z) / dz);
    gx = std::max(0.0f, std::min(gx, static_cast<float>(nx - 1)));
    gy = std::max(0.0f, std::min(gy, static_cast<float>(ny - 1)));
    gz = std::max(0.0f, std::min(gz, static_cast<float>(nz - 1)));

    int x0 = static_cast<int>(std::floor(gx));
    int x1 = std::min(x0 + 1, nx - 1);
    int y0 = static_cast<int>(std::floor(gy));
    int y1 = std::min(y0 + 1, ny - 1);
    int z0 = static_cast<int>(std::floor(gz));
    int z1 = std::min(z0 + 1, nz - 1);

    const float xd = gx - static_cast<float>(x0);
    const float yd = gy - static_cast<float>(y0);
    const float zd = gz - static_cast<float>(z0);

    const auto index = [](int value) { return static_cast<std::size_t>(value); };
    const float c000 = grid.value_unchecked(index(x0), index(y0), index(z0));
    const float c001 = grid.value_unchecked(index(x0), index(y0), index(z1));
    const float c010 = grid.value_unchecked(index(x0), index(y1), index(z0));
    const float c011 = grid.value_unchecked(index(x0), index(y1), index(z1));
    const float c100 = grid.value_unchecked(index(x1), index(y0), index(z0));
    const float c101 = grid.value_unchecked(index(x1), index(y0), index(z1));
    const float c110 = grid.value_unchecked(index(x1), index(y1), index(z0));
    const float c111 = grid.value_unchecked(index(x1), index(y1), index(z1));

    const float c00 = c000 * (1.0F - zd) + c001 * zd;
    const float c01 = c010 * (1.0F - zd) + c011 * zd;
    const float c10 = c100 * (1.0F - zd) + c101 * zd;
    const float c11 = c110 * (1.0F - zd) + c111 * zd;

    const float c0 = c00 * (1.0F - yd) + c01 * yd;
    const float c1 = c10 * (1.0F - yd) + c11 * yd;

    return c0 * (1.0F - xd) + c1 * xd;
}

//! @brief Creates grid facets for active cubes.
std::vector<std::vector<GridFacets>> create_grid_facets(const std::vector<Cube> &activeCubes) {

    int minIdx[3];
    int maxIdx[3];

    minIdx[0] = minIdx[1] = minIdx[2] = INT_MAX;
    maxIdx[0] = maxIdx[1] = maxIdx[2] = INT_MIN;

    for (auto &cube : activeCubes) {
        if (cube.indices[0] < minIdx[0])
            minIdx[0] = cube.indices[0];
        if (cube.indices[0] > maxIdx[0])
            maxIdx[0] = cube.indices[0];

        if (cube.indices[1] < minIdx[1])
            minIdx[1] = cube.indices[1];
        if (cube.indices[1] > maxIdx[1])
            maxIdx[1] = cube.indices[1];

        if (cube.indices[2] < minIdx[2])
            minIdx[2] = cube.indices[2];
        if (cube.indices[2] > maxIdx[2])
            maxIdx[2] = cube.indices[2];
    }
    std::vector<std::vector<GridFacets>> grid_facets(
        3, std::vector<GridFacets>(2, GridFacets(0, 0, minIdx, maxIdx)));

    // re-construct them properly with the correct (d, side):
    for (int d = 0; d < 3; d++) {
        for (int side = 0; side < 2; side++) {
            grid_facets[static_cast<std::size_t>(d)][static_cast<std::size_t>(side)] =
                GridFacets(d, side, minIdx, maxIdx);
        }
    }

    for (auto &cube : activeCubes) {
        int g[3] = {cube.indices[0], cube.indices[1], cube.indices[2]};

        for (int d = 0; d < 3; d++) {
            int d1 = (d + 1) % 3;
            int d2 = (d + 2) % 3;

            for (int side = 0; side < 2; side++) {
                GridFacets &f =
                    grid_facets[static_cast<std::size_t>(d)][static_cast<std::size_t>(side)];

                int coord0 = g[d1] - f.minIndex[d1];
                int coord1 = g[d2] - f.minIndex[d2];

                f.SetFlag(coord0, coord1, true);
            }
        }
    }

    return grid_facets;
}

//! @brief Retrieves the centers of a list of cubes.
std::vector<Point> get_cube_centers(const std::vector<Cube> &cubes) {
    std::vector<Point> cubeCenters;
    for (auto &cube : cubes) {
        cubeCenters.push_back(cube.cubeCenter);
    }
    return cubeCenters;
}

//! @brief Retrieves the accurate iso-crossing points of a list of cubes.
std::vector<Point> get_cube_accurate_iso_crossing_points(const std::vector<Cube> &cubes) {
    std::vector<Point> accurateIsoCrossingPoints;
    for (auto &cube : cubes) {
        accurateIsoCrossingPoints.push_back(cube.accurateIsoCrossing);
    }
    return accurateIsoCrossingPoints;
}

} // namespace vdc
