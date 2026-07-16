//! @file vdc_sep_isov.cpp
//! @brief Implementation of parameterized isosurface vertex separation

#include "processing/vdc_sep_isov.h"
#include <algorithm>
#include <cmath>
#include <unordered_set>
#include <vector>

namespace vdc {

static inline int min_distance_to_boundary(int i, int j, int k, const vdc::ScalarGrid &grid) {
    const int nx = grid_sample_count(grid, 0);
    const int ny = grid_sample_count(grid, 1);
    const int nz = grid_sample_count(grid, 2);
    int dist_i = std::min(i, (nx - 2) - i);
    int dist_j = std::min(j, (ny - 2) - j);
    int dist_k = std::min(k, (nz - 2) - k);
    return std::min({dist_i, dist_j, dist_k});
}

static inline int linear_cell_index_refined(int i, int j, int k, const vdc::ScalarGrid &grid,
                                            int factor) {
    const int rx = factor * (grid_sample_count(grid, 0) - 1);
    const int ry = factor * (grid_sample_count(grid, 1) - 1);
    return k * rx * ry + j * rx + i;
}

static inline void decode_subgrid_loc(int subgrid_index, int factor, int loc[3]) {
    int index = subgrid_index;
    loc[0] = index % factor;
    index /= factor;
    loc[1] = index % factor;
    index /= factor;
    loc[2] = index;
}

static int determine_subgrid_index(const Point &isoCrossingPoint, const Cube &cube, int factor,
                                   int loc_out[3]) {
    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;

    float rel_x = static_cast<float>(
        (isoCrossingPoint.x() - (static_cast<float>(cube.indices[0]) * dx + min_x)) / dx);
    float rel_y = static_cast<float>(
        (isoCrossingPoint.y() - (static_cast<float>(cube.indices[1]) * dy + min_y)) / dy);
    float rel_z = static_cast<float>(
        (isoCrossingPoint.z() - (static_cast<float>(cube.indices[2]) * dz + min_z)) / dz);

    rel_x = std::max(0.0f, std::min(1.0f, static_cast<float>(rel_x)));
    rel_y = std::max(0.0f, std::min(1.0f, static_cast<float>(rel_y)));
    rel_z = std::max(0.0f, std::min(1.0f, static_cast<float>(rel_z)));

    const float float_factor = static_cast<float>(factor);
    loc_out[0] = static_cast<int>(rel_x * float_factor);
    loc_out[1] = static_cast<int>(rel_y * float_factor);
    loc_out[2] = static_cast<int>(rel_z * float_factor);

    if (loc_out[0] >= factor)
        loc_out[0] = factor - 1;
    if (loc_out[1] >= factor)
        loc_out[1] = factor - 1;
    if (loc_out[2] >= factor)
        loc_out[2] = factor - 1;

    return loc_out[0] + factor * loc_out[1] + factor * factor * loc_out[2];
}

static std::vector<float> allowed_offsets(int sep_split) {
    const int factor = std::max(1, sep_split + 1);
    std::vector<float> offsets;
    offsets.reserve(static_cast<std::size_t>(factor));
    for (int idx = 0; idx < factor; ++idx) {
        const float num = 2.0f * static_cast<float>(idx) + 1.0f;
        const float den = 2.0f * static_cast<float>(factor);
        offsets.push_back(num / den);
    }
    return offsets;
}

static float quantize_offset(float raw_offset, int sep_split) {
    const std::vector<float> offsets = allowed_offsets(sep_split);
    float snapped = offsets.front();
    float best_dist = std::abs(raw_offset - snapped);
    for (size_t idx = 1; idx < offsets.size(); ++idx) {
        float dist = std::abs(raw_offset - offsets[idx]);
        if (dist < best_dist || (std::abs(dist - best_dist) < 1e-6f && offsets[idx] < snapped)) {
            best_dist = dist;
            snapped = offsets[idx];
        }
    }
    return std::max(0.0f, std::min(1.0f, snapped));
}

static Point compute_snapped_center(const Cube &cube, int sep_split, int factor) {
    int loc[3];
    decode_subgrid_loc(cube.isov_subgrid_index, factor, loc);

    const float base_x = static_cast<float>(cube.indices[0]);
    const float base_y = static_cast<float>(cube.indices[1]);
    const float base_z = static_cast<float>(cube.indices[2]);

    float rel_x = (static_cast<float>(loc[0]) + 0.5f) / static_cast<float>(factor);
    float rel_y = (static_cast<float>(loc[1]) + 0.5f) / static_cast<float>(factor);
    float rel_z = (static_cast<float>(loc[2]) + 0.5f) / static_cast<float>(factor);

    rel_x = quantize_offset(rel_x, sep_split);
    rel_y = quantize_offset(rel_y, sep_split);
    rel_z = quantize_offset(rel_z, sep_split);

    const float dx = 1.0F;
    const float dy = 1.0F;
    const float dz = 1.0F;
    const float min_x = 0.0F;
    const float min_y = 0.0F;
    const float min_z = 0.0F;

    return Point((base_x + rel_x) * dx + min_x, (base_y + rel_y) * dy + min_y,
                 (base_z + rel_z) * dz + min_z);
}

std::vector<Cube> separate_active_cubes(std::vector<Cube> &activeCubes, const vdc::ScalarGrid &grid,
                                        float isovalue, int sep_dist, int sep_split) {
    const int factor = std::max(1, sep_split + 1);
    const int clearance = std::max(0, sep_dist - 1);

    for (Cube &cube : activeCubes) {
        cube.accurateIsoCrossing =
            compute_iso_crossing_point(grid, cube.indices[0], cube.indices[1], cube.indices[2],
                                       isovalue, IsoCrossingAverage::DivideByCount);

        int loc[3];
        int sub_idx = determine_subgrid_index(cube.accurateIsoCrossing, cube, factor, loc);
        cube.isov_subgrid_index = sub_idx;
    }

    // Boundary-first ordering and coordinate tie-breaks make selection deterministic.
    std::sort(activeCubes.begin(), activeCubes.end(), [&grid](const Cube &a, const Cube &b) {
        int dist_a = min_distance_to_boundary(a.indices[0], a.indices[1], a.indices[2], grid);
        int dist_b = min_distance_to_boundary(b.indices[0], b.indices[1], b.indices[2], grid);
        if (dist_a == dist_b) {
            if (a.indices[2] != b.indices[2])
                return a.indices[2] < b.indices[2];
            if (a.indices[1] != b.indices[1])
                return a.indices[1] < b.indices[1];
            return a.indices[0] < b.indices[0];
        }
        return dist_a < dist_b;
    });

    const int refine_nx = factor * (grid_sample_count(grid, 0) - 1);
    const int refine_ny = factor * (grid_sample_count(grid, 1) - 1);
    const int refine_nz = factor * (grid_sample_count(grid, 2) - 1);

    std::unordered_set<int> selected_indices;
    selected_indices.reserve(activeCubes.size());
    std::vector<Cube> out;
    out.reserve(activeCubes.size());

    for (Cube &cube : activeCubes) {
        int loc[3];
        decode_subgrid_loc(cube.isov_subgrid_index, factor, loc);

        int refined_loc[3] = {factor * cube.indices[0] + loc[0], factor * cube.indices[1] + loc[1],
                              factor * cube.indices[2] + loc[2]};

        bool conflict = false;
        for (int dk = -clearance; dk <= clearance && !conflict; ++dk) {
            for (int dj = -clearance; dj <= clearance && !conflict; ++dj) {
                for (int di = -clearance; di <= clearance && !conflict; ++di) {
                    if (di == 0 && dj == 0 && dk == 0)
                        continue;

                    int neighbor_loc[3] = {refined_loc[0] + di, refined_loc[1] + dj,
                                           refined_loc[2] + dk};

                    if (neighbor_loc[0] < 0 || neighbor_loc[1] < 0 || neighbor_loc[2] < 0)
                        continue;
                    if (neighbor_loc[0] >= refine_nx || neighbor_loc[1] >= refine_ny ||
                        neighbor_loc[2] >= refine_nz)
                        continue;

                    int neighbor_idx = linear_cell_index_refined(neighbor_loc[0], neighbor_loc[1],
                                                                 neighbor_loc[2], grid, factor);
                    if (selected_indices.find(neighbor_idx) != selected_indices.end()) {
                        conflict = true;
                    }
                }
            }
        }

        if (!conflict) {
            int my_idx = linear_cell_index_refined(refined_loc[0], refined_loc[1], refined_loc[2],
                                                   grid, factor);
            cube.cubeCenter = compute_snapped_center(cube, sep_split, factor);
            selected_indices.insert(my_idx);
            out.push_back(cube);
        }
    }

    return out;
}

} // namespace vdc
