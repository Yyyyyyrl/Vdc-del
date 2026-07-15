//! @file vdc_del_cycles.h
//! @brief Header for cycle detection and isovertex computation in Delaunay-based isosurface
//! extraction.
//!
//! This header provides data structures and function declarations for facet-cycle
//! topology, cycle-isovertex positioning, and self-intersection resolution.

#ifndef VDC_PROCESSING_VDC_DEL_CYCLES_H
#define VDC_PROCESSING_VDC_DEL_CYCLES_H

#include "core/vdc_type.h"
#include "cycles/cycle_resolution_types.h"
#include "cycles/cycle_topology.h"
#include "processing/vdc_grid.h"
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace vdc {

// ============================================================================
// Facet and Edge Key Types
// ============================================================================

/**
 * @brief Identifies a Delaunay facet by its positive cell index and local facet index.
 *
 * Isosurface facets are stored using the convention that the facet is represented
 * from the positive cell side (where scalar >= isovalue). This ensures consistent
 * orientation across the algorithm.
 */
struct FacetKey {
    int cell_index = -1;  ///< Index of the positive cell containing this facet
    int facet_index = -1; ///< Local facet index within the cell (0-3)

    /**
     * @brief Equality comparison operator.
     * @param other The FacetKey to compare against.
     * @return true if both cell_index and facet_index match.
     */
    bool operator==(const FacetKey &other) const {
        return cell_index == other.cell_index && facet_index == other.facet_index;
    }
};

/**
 * @brief Hash functor for FacetKey, enabling use in unordered containers.
 */
struct FacetKeyHash {
    /**
     * @brief Computes hash value for a FacetKey.
     * @param key The FacetKey to hash.
     * @return Hash value combining cell_index and facet_index.
     */
    size_t operator()(const FacetKey &key) const noexcept {
        return (static_cast<size_t>(static_cast<uint32_t>(key.cell_index)) << 32) ^
               static_cast<size_t>(static_cast<uint32_t>(key.facet_index));
    }
};

/**
 * @brief Identifies a Delaunay edge by its two vertex indices (ordered v0 < v1).
 *
 * This provides a canonical representation of edges for use as map keys,
 * ensuring the same edge is identified regardless of vertex order.
 */
struct EdgeKey {
    int v0 = -1; ///< Lower vertex index
    int v1 = -1; ///< Higher vertex index

    /**
     * @brief Factory method to create an EdgeKey from two vertex indices.
     *
     * Automatically orders vertices so v0 < v1.
     *
     * @param a First vertex index.
     * @param b Second vertex index.
     * @return EdgeKey with vertices in canonical order.
     */
    static EdgeKey FromVertexIndices(int a, int b) {
        if (a < b) {
            return EdgeKey{a, b};
        }
        return EdgeKey{b, a};
    }

    /**
     * @brief Equality comparison operator.
     * @param other The EdgeKey to compare against.
     * @return true if both vertex indices match.
     */
    bool operator==(const EdgeKey &other) const { return v0 == other.v0 && v1 == other.v1; }
};

/**
 * @brief Hash functor for EdgeKey, enabling use in unordered containers.
 */
struct EdgeKeyHash {
    /**
     * @brief Computes hash value for an EdgeKey.
     * @param key The EdgeKey to hash.
     * @return Hash value combining v0 and v1.
     */
    size_t operator()(const EdgeKey &key) const noexcept {
        return (static_cast<size_t>(static_cast<uint32_t>(key.v0)) << 32) ^
               static_cast<size_t>(static_cast<uint32_t>(key.v1));
    }
};

// ============================================================================
// Facet Cycle Matching Data
// ============================================================================

/**
 * @brief Stores per-vertex-slot matching data for an isosurface facet.
 *
 * Each facet has 3 vertices. For each vertex slot (0, 1, 2), this structure
 * records which facet is matched to form cycles around that vertex.
 */
struct FacetMatchingData {
    FacetKey cycleMatchingFacet[3];           ///< Matched facet for each vertex slot
    bool hasMatch[3] = {false, false, false}; ///< Whether a match exists for each slot
};

// ============================================================================
// Self-Intersection Resolution Types
// ============================================================================

// Legacy pipeline aliases. New code uses vdc::cycles directly.
using ResolutionStatus = vdc::cycles::ResolutionStatus;
using ResolutionStrategy = vdc::cycles::ResolutionStrategy;
using ResolutionResult = vdc::cycles::ResolutionResult;

/**
 * @brief Stores matching method state for a Delaunay edge, used in cycle modification.
 *
 * The modify-cycles pass can flip the bipolar matching method (SEP_NEG <-> SEP_POS)
 * to resolve non-manifold configurations.
 */
struct EdgeMatchingState {
    BIPOLAR_MATCH_METHOD method = BIPOLAR_MATCH_METHOD::SEP_NEG; ///< Current matching method
    int unconstrained_offset = 0; ///< Offset for unconstrained matching
    bool flipped = false;         ///< Whether matching was flipped this pass
    int flip_count = 0;           ///< Total flip count to prevent oscillation
};

//! Per-edge matching methods, keyed by the Delaunay-vertex index pair.
using EdgeMatchingStateMap = std::unordered_map<EdgeKey, EdgeMatchingState, EdgeKeyHash>;

/**
 * @brief Statistics from the centroid pairing decider.
 */
struct PairingDeciderStats {
    size_t ambiguous_edges = 0;   ///< Edges with >= 4 valid isosurface facets examined.
    size_t sep_pos_decisions = 0; ///< Edges decided SEP_POS (differ from the SEP_NEG default).
    size_t skipped = 0;           ///< Edges skipped (infinite ring cell or centroid outside grid).
};

/**
 * @brief Decide the initial bipolar matching per ambiguous edge from the scalar field.
 *
 * For each Delaunay edge with >= 4 incident valid isosurface facets, samples the
 * scalar field (trilinear) at the centroid of the dual Voronoi polygon (the
 * circumcenters of the finite cells ringing the edge). A sample >= isovalue means
 * the positive region is connected across the polygon, so negatives are separated
 * (SEP_NEG, the default); a sample below the isovalue yields SEP_POS. This is the
 * polygon analogue of the Marching Cubes midpoint/asymptotic decider. Only SEP_POS
 * decisions are stored; the modify-cycles pass remains the manifold safety net.
 */
EdgeMatchingStateMap compute_centroid_pairing_states(const Delaunay &dt,
                                                     const vdc::ScalarGrid &grid, float isovalue,
                                                     PairingDeciderStats *stats = nullptr);

/** Compare the explicit topology with the transitional legacy cycle/cache view. */
vdc::Result<void> verify_legacy_cycle_topology_parity(const Delaunay &dt,
                                                      const vdc::cycles::CycleTopology &topology);

// ============================================================================
// Statistics Tracking
// ============================================================================

using IsovertexComputationStats = vdc::cycles::IsovertexComputationStats;

// ============================================================================
// Core Cycle Functions
// ============================================================================

using CycleIsovertexOptions = vdc::cycles::CycleIsovertexOptions;

/**
 * @brief Compute cycles of isosurface facets around each active vertex.
 *
 * For each active Delaunay vertex, finds all isosurface facets incident on it
 * and groups them into cycles (connected components) using bipolar edge matching.
 *
 * @param dt The Delaunay triangulation (must have active vertices marked).
 */
vdc::Result<vdc::cycles::CycleTopology>
compute_facet_cycles(Delaunay &dt, const EdgeMatchingStateMap &matching = {});

/**
 * @brief Compute isosurface vertex positions for each cycle around each active vertex.
 *
 * For single-cycle vertices: positions at the site-associated isosurface sample.
 * For multi-cycle vertices: computes centroids of Voronoi-edge/isovalue intersections
 * per cycle and projects them onto a sphere around the Delaunay site.
 *
 * @param dt The Delaunay triangulation (must have cycles computed).
 * @param grid The scalar field grid.
 * @param isovalue The isovalue threshold.
 * @param topology Explicit owner-local cycle topology.
 * @param options Controls multi-cycle isovertex positioning behavior.
 */
vdc::Result<vdc::cycles::CycleResolutionResult>
compute_cycle_isovertices(Delaunay &dt, const vdc::ScalarGrid &grid,
                          const vdc::cycles::CycleTopology &topology, float isovalue,
                          const CycleIsovertexOptions &options);

// ============================================================================
// Helper Functions
// ============================================================================

/**
 * @brief Find which cycle contains a given facet for a vertex.
 *
 * @param v_handle Handle to the Delaunay vertex.
 * @param cell_index Index of the cell containing the facet.
 * @param facet_index Index of the facet within the cell (0-3).
 * @return Cycle index (0-based), or -1 if not found.
 */
int find_cycle_containing_facet(Vertex_handle v_handle, int cell_index, int facet_index);

} // namespace vdc

#endif // VDC_PROCESSING_VDC_DEL_CYCLES_H
