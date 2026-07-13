#ifndef VDC_DELAUNAY_CELL_INDEX_H
#define VDC_DELAUNAY_CELL_INDEX_H

#include "core/vdc_type.h"

#include <cstddef>
#include <vector>

namespace vdc::delaunay {

//! Build the dense legacy cell-ID lookup shared by CGAL-backed pipeline stages.
[[nodiscard]] inline std::vector<Cell_handle> build_cell_index(
    const Delaunay& triangulation)
{
    std::vector<Cell_handle> cells(
        static_cast<std::size_t>(triangulation.number_of_finite_cells()));
    for (auto cell = triangulation.finite_cells_begin();
         cell != triangulation.finite_cells_end(); ++cell) {
        const int index = cell->info().metadata.id.legacy_value();
        if (index >= 0 && static_cast<std::size_t>(index) < cells.size()) {
            cells[static_cast<std::size_t>(index)] = cell;
        }
    }
    return cells;
}

} // namespace vdc::delaunay

#endif // VDC_DELAUNAY_CELL_INDEX_H
