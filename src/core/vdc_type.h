//! @file vdc_type.h
//! @brief Legacy CGAL triangulation types used by the extraction pipeline.

#ifndef VDC_CORE_VDC_TYPE_H
#define VDC_CORE_VDC_TYPE_H
#include <utility>
#include <vector>

#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/Delaunay_triangulation_cell_base_with_circumcenter_3.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_cell_base_with_info_3.h>
#include <CGAL/Triangulation_data_structure_3.h>
#include <CGAL/Triangulation_vertex_base_with_info_3.h>

#include "delaunay/delaunay_state.h"

namespace vdc {

using K = CGAL::Exact_predicates_inexact_constructions_kernel;

using Point3 = K::Point_3;

//! @brief Information associated with a vertex in the Delaunay triangulation.
/*!
 * Stores metadata for vertices in the Delaunay triangulation.
 * Extended for Delaunay-based isosurface extraction algorithm.
 */
struct VertexInfo {
    vdc::delaunay::VertexMetadata metadata;

    bool active; //!< true if vertex is incident on any isosurface facet

    //! Cycles of isosurface facets around this vertex.
    //! Each cycle is a list of (cell_index, facet_index) pairs representing facets in the cycle.
    std::vector<std::vector<std::pair<int, int>>> facet_cycles;

    //! Isosurface vertex positions for each cycle (one per cycle)
    std::vector<Point3> cycle_isovertices;

    VertexInfo() : active(false) {}

    [[nodiscard]] bool is_dummy() const noexcept {
        return metadata.kind == vdc::delaunay::SiteKind::Dummy;
    }

    [[nodiscard]] Point3 isosurface_sample_point() const {
        const auto &sample = *metadata.isosurface_sample;
        return Point3(sample.x, sample.y, sample.z);
    }
};

//! @brief Information associated with a cell in the Delaunay triangulation.
/*!
 * Stores metadata for cells (tetrahedra) in the Delaunay triangulation.
 * Each Delaunay cell (tetrahedron) has 4 facets indexed 0-3, where facet i
 * is opposite to vertex i. Each facet is dual to a Voronoi edge.
 * Extended for Delaunay-based isosurface extraction algorithm.
 */
struct CellInfo {
    vdc::delaunay::CellMetadata metadata;

    CellInfo() = default;

    [[nodiscard]] bool is_positive() const noexcept {
        return metadata.sign == vdc::delaunay::CellSign::Positive;
    }

    void set_positive(bool positive) noexcept {
        metadata.sign =
            positive ? vdc::delaunay::CellSign::Positive : vdc::delaunay::CellSign::Negative;
    }

    [[nodiscard]] Point3 circumcenter_point() const {
        return Point3(metadata.circumcenter.x, metadata.circumcenter.y, metadata.circumcenter.z);
    }

    void set_circumcenter(const Point3 &point) {
        metadata.circumcenter = vdc::Point3d{point.x(), point.y(), point.z()};
    }

    //! @brief Return the index (0, 1, 2, or 3) of the k'th vertex of facet facet_index
    /*!
     * For a Delaunay cell with facet indexed as facet_index (opposite to vertex facet_index),
     * this computes the cell vertex index of the k'th vertex (k = 0, 1, 2) on that facet.
     *
     * @param facet_index The facet index (0-3)
     * @param k The vertex position on the facet (0, 1, or 2)
     * @return The cell vertex index (0-3)
     */
    static int FacetVertexIndex(const int facet_index, const int k) {
        return (facet_index + k + 1) % 4;
    }
};

//! @brief Enum indicating the method for matching bipolar edges on a facet.
enum class BIPOLAR_MATCH_METHOD {
    SEP_POS,             // Separate positive regions: pair neg->pos to next pos->neg.
    SEP_NEG,             // Separate negative regions: pair pos->neg to next neg->pos.
    UNCONSTRAINED_MATCH, // Arbitrary pairing (e.g., consecutive pairs without sign consideration).
    UNDEFINED_MATCH_TYPE // Undefined or error state.
};

using Vb = CGAL::Triangulation_vertex_base_with_info_3<VertexInfo, K>;

using Cb2 = CGAL::Delaunay_triangulation_cell_base_with_circumcenter_3<K>;

using Cb = CGAL::Triangulation_cell_base_with_info_3<CellInfo, K, Cb2>;

using Tds = CGAL::Triangulation_data_structure_3<Vb, Cb>;

using Delaunay = CGAL::Delaunay_triangulation_3<K, Tds>;

using Point = Delaunay::Point;

using Cell_handle = Delaunay::Cell_handle;

using Vertex_handle = Delaunay::Vertex_handle;

using Edge = Delaunay::Edge;

using Facet = Delaunay::Facet;

using Segment3 = K::Segment_3;

using Vector3 = K::Vector_3;

} // namespace vdc

#endif // VDC_CORE_VDC_TYPE_H
