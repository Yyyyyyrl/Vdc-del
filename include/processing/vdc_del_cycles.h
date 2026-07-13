//! @file vdc_del_cycles.h
//! @brief Header for cycle detection and isovertex computation in Delaunay-based isosurface extraction.
//!
//! This header provides data structures and function declarations for:
//! - Step 8: Computing cycles of isosurface facets around active Delaunay vertices
//! - Step 9: Computing isosurface vertex positions for each cycle
//! - Self-intersection detection and resolution for multi-cycle vertices

#ifndef VDC_DEL_CYCLES_H
#define VDC_DEL_CYCLES_H

#include "core/vdc_type.h"
#include "cycles/cycle_topology.h"
#include "processing/vdc_grid.h"
#include <vector>
#include <cstdint>
#include <string>
#include <unordered_map>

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
    int cell_index = -1;   ///< Index of the positive cell containing this facet
    int facet_index = -1;  ///< Local facet index within the cell (0-3)

    /**
     * @brief Equality comparison operator.
     * @param other The FacetKey to compare against.
     * @return true if both cell_index and facet_index match.
     */
    bool operator==(const FacetKey& other) const {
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
    size_t operator()(const FacetKey& key) const noexcept {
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
    int v0 = -1;  ///< Lower vertex index
    int v1 = -1;  ///< Higher vertex index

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
    bool operator==(const EdgeKey& other) const {
        return v0 == other.v0 && v1 == other.v1;
    }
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
    size_t operator()(const EdgeKey& key) const noexcept {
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
    FacetKey cycleMatchingFacet[3];                ///< Matched facet for each vertex slot
    bool hasMatch[3] = {false, false, false};      ///< Whether a match exists for each slot
};

// ============================================================================
// Self-Intersection Resolution Types
// ============================================================================

/**
 * @brief Outcome status of self-intersection resolution.
 */
enum class ResolutionStatus {
    NOT_NEEDED,       ///< No self-intersection detected
    RESOLVED,         ///< Successfully resolved self-intersection
    UNRESOLVED        ///< Could not resolve self-intersection
};

/**
 * @brief Strategy used to resolve self-intersection.
 */
enum class ResolutionStrategy {
    NONE,                  ///< No strategy applied
    GEOMETRIC_SEPARATION,  ///< Bisecting plane / reflection separation tests
};

/**
 * @brief Result of a self-intersection resolution attempt.
 */
struct ResolutionResult {
    ResolutionStatus status = ResolutionStatus::NOT_NEEDED;    ///< Resolution outcome
    ResolutionStrategy strategy = ResolutionStrategy::NONE;    ///< Strategy that succeeded
};

/**
 * @brief Stores matching method state for a Delaunay edge, used in cycle modification.
 *
 * The modify-cycles pass can flip the bipolar matching method (SEP_NEG <-> SEP_POS)
 * to resolve non-manifold configurations.
 */
struct EdgeMatchingState {
    BIPOLAR_MATCH_METHOD method = BIPOLAR_MATCH_METHOD::SEP_NEG;  ///< Current matching method
    int unconstrained_offset = 0;  ///< Offset for unconstrained matching
    bool flipped = false;          ///< Whether matching was flipped this pass
    int flip_count = 0;            ///< Total flip count to prevent oscillation
};

//! Per-edge matching methods, keyed by the Delaunay-vertex index pair.
typedef std::unordered_map<EdgeKey, EdgeMatchingState, EdgeKeyHash> EdgeMatchingStateMap;

/**
 * @brief Statistics from the centroid pairing decider.
 */
struct PairingDeciderStats {
    size_t ambiguous_edges = 0;    ///< Edges with >= 4 valid isosurface facets examined.
    size_t sep_pos_decisions = 0;  ///< Edges decided SEP_POS (differ from the SEP_NEG default).
    size_t skipped = 0;            ///< Edges skipped (infinite ring cell or centroid outside grid).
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
EdgeMatchingStateMap compute_centroid_pairing_states(
    const Delaunay& dt,
    const vdc::ScalarGrid& grid,
    float isovalue,
    PairingDeciderStats* stats = nullptr);

/** Compare the explicit topology with the transitional legacy cycle/cache view. */
vdc::Result<void> verify_legacy_cycle_topology_parity(
    const Delaunay& dt,
    const vdc::cycles::CycleTopology& topology);

// ============================================================================
// Statistics Tracking
// ============================================================================

/**
 * @brief Statistics collected during isovertex computation.
 *
 * Tracks counts of single/multi-cycle vertices and self-intersection
 * resolution outcomes for reporting.
 */
struct IsovertexComputationStats {
    int single_cycle_count = 0;              ///< Number of single-cycle vertices
    int multi_cycle_count = 0;               ///< Number of multi-cycle vertices
    int self_intersection_detected = 0;      ///< Total self-intersections detected
    int self_intersection_resolved = 0;      ///< Successfully resolved
    int self_intersection_unresolved = 0;    ///< Unresolved self-intersections
    bool had_unresolved = false;             ///< Whether any case remained unresolved

    // Per-strategy counts
    int64_t strat_geometric_separation = 0;  ///< Uses of GEOMETRIC_SEPARATION strategy
};

// ============================================================================
// Core Cycle Functions
// ============================================================================

/**
 * @brief Options controlling multi-cycle isovertex positioning.
 */
struct CycleIsovertexOptions {
    bool position_multi_isov_on_delv = false; ///< Debug only: place all multi-cycle isovertices at the Delaunay vertex.
    bool multi_isov_trace = false;            ///< Dump multi-cycle isovertex resolution trace (local/ + final/) as OFF/TXT.
    bool foldover = false;                    ///< Enable deterministic within-cycle fan foldover resolution (integrated into Stage 2 stabilization).
    bool use_sep_dir = false;                 ///< Use separation-direction-based resolution instead of reflection candidates.
    bool move_cap = true;                     ///< Enable deterministic move-cap for multi-cycle Stage 1 projection (acute-dihedral opposite-face constraint).
    bool move_cap_strict = false;             ///< If true, enable strict tet-preservation gating for move-cap/orientation checks.
    std::string multi_isov_trace_dir;         ///< Output directory for -multi_isov_trace (empty disables dumps).
    int sep_split = 0;                        ///< Number of cube splits per axis (K splits -> factor K+1 for effective cell size).
    int supersample_r = 1;                    ///< Supersample factor (R -> effective cell size divided by R).
    double site_sep_dist = 0.0;               ///< -max_sep site separation in grid units; > 0 overrides the subgrid-based projection radius.
};

/**
 * @brief Compute cycles of isosurface facets around each active vertex.
 *
 * For each active Delaunay vertex, finds all isosurface facets incident on it
 * and groups them into cycles (connected components) using bipolar edge matching.
 *
 * @param dt The Delaunay triangulation (must have active vertices marked).
 */
vdc::Result<vdc::cycles::CycleTopology> compute_facet_cycles(
    Delaunay& dt,
    const EdgeMatchingStateMap& matching = {});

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
 * @param position_on_isov If true, Delaunay sites are on isosurface samples.
 * @param options Controls multi-cycle isovertex positioning behavior.
 */
void compute_cycle_isovertices(
    Delaunay& dt,
    const vdc::ScalarGrid& grid,
    float isovalue,
    bool position_on_isov,
    const CycleIsovertexOptions& options
);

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
int find_cycle_containing_facet(
    Vertex_handle v_handle,
    int cell_index,
    int facet_index
);

/**
 * @brief Compute a direction that separates cycle facets.
 *
 * For each facet in the cycle, computes the unit outward normal pointing toward
 * the positive cell. Uses CGAL's Min_sphere to find the smallest enclosing sphere
 * of these normals. The center gives the separation direction.
 *
 * @param v0 The vertex around which the cycle is centered.
 * @param cycle_facets The facets in the cycle as (cell_index, facet_index) pairs.
 * @param cell_by_index Lookup table for Cell_handle by index.
 * @param dt The Delaunay triangulation.
 * @param cycle_index Cycle index (only used for trace/debug dumps).
 * @param[out] separation_direction The computed separation direction (unit vector).
 * @return true if a valid separation direction was found, false otherwise.
 */
bool compute_cycle_separating_direction(
    Vertex_handle v0,
    const std::vector<std::pair<int, int>>& cycle_facets,
    const std::vector<Cell_handle>& cell_by_index,
    const Delaunay& dt,
    int cycle_index,
    float separation_direction[3],
    const std::string& trace_suffix = ""
);

#endif // VDC_DEL_CYCLES_H
