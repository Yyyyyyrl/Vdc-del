#ifndef VDC_CYCLES_CYCLE_TYPES_H
#define VDC_CYCLES_CYCLE_TYPES_H

#include "delaunay/delaunay_state.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <vector>

namespace vdc::cycles {

using VertexId = delaunay::VertexId;
using CellId = delaunay::CellId;
using CycleId = delaunay::StrongId<struct CycleIdTag>;

inline constexpr std::uint8_t kInvalidFacetIndex =
    std::numeric_limits<std::uint8_t>::max();
inline constexpr std::uint8_t kInvalidVertexSlot =
    std::numeric_limits<std::uint8_t>::max();

template <typename Id>
struct StrongIdHash {
    [[nodiscard]] std::size_t operator()(Id id) const noexcept
    {
        return std::hash<std::size_t>{}(id.value);
    }
};

struct FacetKey {
    CellId cell;
    std::uint8_t facet_index = kInvalidFacetIndex;

    friend bool operator==(FacetKey first, FacetKey second) noexcept
    {
        return first.cell == second.cell && first.facet_index == second.facet_index;
    }
    friend bool operator!=(FacetKey first, FacetKey second) noexcept
    {
        return !(first == second);
    }
    friend bool operator<(FacetKey first, FacetKey second) noexcept
    {
        return first.cell != second.cell ? first.cell < second.cell
                                         : first.facet_index < second.facet_index;
    }
};

struct FacetKeyHash {
    [[nodiscard]] std::size_t operator()(FacetKey key) const noexcept
    {
        const std::size_t cell_hash = std::hash<std::size_t>{}(key.cell.value);
        const std::size_t facet_hash = std::hash<std::uint8_t>{}(key.facet_index);
        return cell_hash ^ (facet_hash + static_cast<std::size_t>(0x9e3779b9U) +
                            (cell_hash << 6U) + (cell_hash >> 2U));
    }
};

struct FacetVertexKey {
    FacetKey facet;
    std::uint8_t vertex_slot = kInvalidVertexSlot;

    friend bool operator==(FacetVertexKey first, FacetVertexKey second) noexcept
    {
        return first.facet == second.facet && first.vertex_slot == second.vertex_slot;
    }
    friend bool operator!=(FacetVertexKey first, FacetVertexKey second) noexcept
    {
        return !(first == second);
    }
};

struct FacetVertexKeyHash {
    [[nodiscard]] std::size_t operator()(FacetVertexKey key) const noexcept
    {
        const std::size_t facet_hash = FacetKeyHash{}(key.facet);
        const std::size_t slot_hash = std::hash<std::uint8_t>{}(key.vertex_slot);
        return facet_hash ^ (slot_hash + static_cast<std::size_t>(0x9e3779b9U) +
                             (facet_hash << 6U) + (facet_hash >> 2U));
    }
};

enum class CycleClosure {
    Closed,
    Open,
    Branched,
};

struct OrderedFacetLink {
    FacetKey from;
    FacetKey to;
    // Lower ranks are preferred. Input order breaks equal-rank ties.
    std::size_t rank = 0;
};

struct Cycle {
    // Cycle IDs are dense and local to owner, matching the legacy vector index.
    CycleId id;
    VertexId owner;
    std::vector<FacetKey> facets;
    CycleClosure closure = CycleClosure::Open;

    friend bool operator==(const Cycle& first, const Cycle& second)
    {
        return first.id == second.id && first.owner == second.owner &&
               first.facets == second.facets && first.closure == second.closure;
    }
};

struct CycleAssignment {
    // Cycle IDs are owner-local, so the owner is part of the reference.
    VertexId owner;
    CycleId cycle;

    friend bool operator==(CycleAssignment first, CycleAssignment second) noexcept
    {
        return first.owner == second.owner && first.cycle == second.cycle;
    }
    friend bool operator!=(CycleAssignment first, CycleAssignment second) noexcept
    {
        return !(first == second);
    }
};

struct CycleAssignmentHash {
    [[nodiscard]] std::size_t operator()(CycleAssignment assignment) const noexcept
    {
        const std::size_t owner_hash =
            std::hash<std::size_t>{}(assignment.owner.value);
        const std::size_t cycle_hash =
            std::hash<std::size_t>{}(assignment.cycle.value);
        return owner_hash ^ (cycle_hash + static_cast<std::size_t>(0x9e3779b9U) +
                             (owner_hash << 6U) + (owner_hash >> 2U));
    }
};

struct CycleTopology {
    std::unordered_map<VertexId, std::vector<Cycle>, StrongIdHash<VertexId>> cycles_by_vertex;
    std::unordered_map<FacetVertexKey, CycleAssignment, FacetVertexKeyHash> facet_assignments;

    [[nodiscard]] const std::vector<Cycle>* cycles(VertexId owner) const noexcept;
    [[nodiscard]] const Cycle* cycle(VertexId owner, CycleId id) const noexcept;
    [[nodiscard]] const Cycle *containing_cycle(VertexId owner, FacetKey facet) const noexcept;
    [[nodiscard]] const CycleAssignment* assignment(FacetVertexKey key) const noexcept;
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_TYPES_H
