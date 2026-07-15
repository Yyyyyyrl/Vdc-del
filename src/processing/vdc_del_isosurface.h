//! @file vdc_del_isosurface.h
//! @brief Data structures and high-level function declarations for Delaunay-based isosurface
//! extraction.
//!
//! This header provides the high-level processing functions used by extraction
//! (compute_cell_circumcenters_and_scalars, cycle repair, and related helpers).
//!
//! For detailed cycle computation types and helpers, see vdc_del_cycles.h.

#ifndef VDC_PROCESSING_VDC_DEL_ISOSURFACE_H
#define VDC_PROCESSING_VDC_DEL_ISOSURFACE_H

#include "core/vdc_type.h"
#include "processing/vdc_del_cycles.h" // For shared types (FacetKey, ResolutionResult, etc.)
#include "processing/vdc_grid.h"
#include "vdc/diagnostics.h"
#include <vector>

namespace vdc {

// ============================================================================
// High-Level Processing Functions
// ============================================================================

/**
 * @brief Compute circumcenters and scalar values for all finite Delaunay cells.
 *
 * For each finite Delaunay cell:
 * - Computes the circumcenter (center of circumscribed sphere)
 * - Interpolates the scalar value at the circumcenter from the grid
 * - Sets the cell sign to positive when scalar >= isovalue
 *
 * @param dt The Delaunay triangulation.
 * @param grid The scalar field grid.
 * @param isovalue The isovalue threshold.
 */
void compute_cell_circumcenters_and_scalars(Delaunay &dt, const vdc::ScalarGrid &grid,
                                            float isovalue,
                                            vdc::DiagnosticSink *debug_sink = nullptr);

/**
 * @brief Flip cell signs to avoid very small dihedral angles between isosurface facets.
 *
 * For each finite Delaunay cell (tetrahedron), count the number of facets whose
 * neighboring cell has opposite sign. If that count is 3 or 4, compute internal
 * dihedral angles between the corresponding cell facets. If any dihedral angle
 * is smaller than the threshold (equivalently, cosine is greater than the given
 * cosine threshold), flip the sign of the cell's Voronoi vertex (circumcenter).
 *
 * Notes:
 * - The flip decision is computed from the current cell signs and then applied
 *   simultaneously to avoid order dependence.
 * - Cells with dummy vertices or infinite neighbors are skipped.
 *
 * @param dt The Delaunay triangulation (must have cell signs computed first).
 * @param cos_dihedral_angle_threshold Cosine threshold (default is cos(5 deg)).
 * @return Number of flipped cells.
 */
int flip_cell_signs_for_small_isofacet_dihedral(Delaunay &dt, double cos_dihedral_angle_threshold,
                                                vdc::DiagnosticSink *debug_sink = nullptr);

/**
 * @brief Mark Delaunay facets that cross the isosurface.
 *
 * A facet is marked as isosurface if it separates a positive cell from a negative cell.
 * Only marks from the positive side to avoid double processing.
 *
 * @param dt The Delaunay triangulation (must have circumcenters computed first).
 */
void mark_isosurface_facets(Delaunay &dt, vdc::DiagnosticSink *debug_sink = nullptr);

/**
 * @brief Mark active Delaunay vertices.
 *
 * A vertex is active if it is incident on any isosurface facet.
 *
 * @param dt The Delaunay triangulation (must have isosurface facets marked first).
 */
void mark_active_vertices(Delaunay &dt, vdc::DiagnosticSink *debug_sink = nullptr);

// ============================================================================
// Cycle Modification
// ============================================================================

/**
 * @brief Result structure for modify_cycles_pass function.
 */
struct ModifyCyclesResult {
    bool converged = true;     ///< final state has no unresolved repair conflicts
    int total_flips = 0;       ///< Total number of edge matching flips
    int problematic_edges = 0; ///< Number of problematic edges found
    int iterations = 0;        ///< Iterations performed in the latest repair round
    std::size_t rounds = 0;    ///< Outer conflict/seed-validation rounds performed
    int seeds_kept = 0;        ///< Decider seeds kept after verify-and-revert
    int seeds_reverted = 0;    ///< Decider seeds reverted (open/branching fans)
    std::vector<vdc::delaunay::VertexId> unresolved_vertices;
};

struct CycleRepairOptions {
    std::size_t maximum_seed_passes = 50;
    std::size_t maximum_rounds = 10;
    std::size_t maximum_vertex_recomputations = 10;
};

/**
 * @brief Modify cycles to fix non-manifold configurations from problematic matchings.
 *
 * Implements the mod_cyc algorithm:
 * - Detects edges where multiple facets share the same cycle component pair
 * - Flips the bipolar matching method (SEP_NEG <-> SEP_POS) to resolve conflicts
 * - Recomputes cycles for affected vertices
 *
 * @param dt The Delaunay triangulation (must have cycles computed first).
 * @param topology Explicit topology to update in place.
 * @param initial_states Optional per-edge pairing seeds. Unlisted edges use SEP_NEG.
 *        When non-empty, all active vertices are rebuilt from this state before repair.
 * @param options Named repair budgets.
 * @return ModifyCyclesResult containing statistics about the modifications.
 */
vdc::Result<ModifyCyclesResult> modify_cycles_pass(
    Delaunay &dt, vdc::cycles::CycleTopology &topology,
    const EdgeMatchingStateMap *initial_states = nullptr, const CycleRepairOptions &options = {},
    vdc::DiagnosticSink *debug_sink = nullptr, vdc::DiagnosticSink *progress_sink = nullptr);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_DEL_ISOSURFACE_H
