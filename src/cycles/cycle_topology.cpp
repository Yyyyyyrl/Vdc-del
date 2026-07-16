#include "cycles/cycle_topology.h"

#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace vdc::cycles {
namespace {

Error topology_error(std::string message, std::vector<std::string> context = {})
{
    return Error{ErrorCode::InvalidCycleTopology, std::move(message), std::move(context)};
}

bool valid_facet(FacetKey facet) noexcept
{
    return facet.cell.valid() && facet.facet_index < 4U;
}

bool valid_facet_vertex(FacetVertexKey key) noexcept
{
    return valid_facet(key.facet) && key.vertex_slot < 3U;
}

std::string facet_context(FacetKey facet)
{
    return "cell=" + std::to_string(facet.cell.value) +
           ",facet=" + std::to_string(static_cast<unsigned int>(facet.facet_index));
}

using FacetCycleCountKey = std::tuple<VertexId, FacetKey, CycleId>;

bool valid_closure(CycleClosure closure) noexcept
{
    switch (closure) {
    case CycleClosure::Closed:
    case CycleClosure::Open:
    case CycleClosure::Branched:
        return true;
    }
    return false;
}

const char* closure_name(CycleClosure closure) noexcept
{
    switch (closure) {
    case CycleClosure::Closed:
        return "closed";
    case CycleClosure::Open:
        return "open";
    case CycleClosure::Branched:
        return "branched";
    }
    return "invalid";
}

struct IndexedFacet {
    FacetKey facet;
    std::size_t index = 0;
};

struct LinkKey {
    std::size_t from = 0;
    std::size_t to = 0;
    std::size_t rank = 0;
};

struct FacetWalkState {
    std::size_t incoming_link_count = 0;
    std::size_t outgoing_link_count = 0;
    std::size_t best_successor = 0;
    std::size_t best_rank = std::numeric_limits<std::size_t>::max();
    bool assigned = false;
    bool in_current_walk = false;
};

bool link_key_less(const LinkKey &first, const LinkKey &second) noexcept {
    if (first.from != second.from) {
        return first.from < second.from;
    }
    if (first.to != second.to) {
        return first.to < second.to;
    }
    return first.rank < second.rank;
}

bool link_key_equal(const LinkKey &first, const LinkKey &second) noexcept {
    return first.from == second.from && first.to == second.to && first.rank == second.rank;
}

} // namespace

const std::vector<Cycle>* CycleTopology::cycles(VertexId owner) const noexcept
{
    const auto iterator = cycles_by_vertex.find(owner);
    return iterator == cycles_by_vertex.end() ? nullptr : &iterator->second;
}

const Cycle* CycleTopology::cycle(VertexId owner, CycleId id) const noexcept
{
    const std::vector<Cycle>* owner_cycles = cycles(owner);
    if (owner_cycles == nullptr || !id.valid() || id.value >= owner_cycles->size()) {
        return nullptr;
    }
    const Cycle& candidate = (*owner_cycles)[id.value];
    return candidate.id == id && candidate.owner == owner ? &candidate : nullptr;
}

const Cycle *CycleTopology::containing_cycle(VertexId owner, FacetKey facet) const noexcept {
    const std::vector<Cycle> *owner_cycles = cycles(owner);
    if (owner_cycles == nullptr || owner_cycles->empty()) {
        return nullptr;
    }
    for (const Cycle &candidate : *owner_cycles) {
        if (std::find(candidate.facets.begin(), candidate.facets.end(), facet) !=
            candidate.facets.end()) {
            return &candidate;
        }
    }
    return nullptr;
}

const CycleAssignment* CycleTopology::assignment(FacetVertexKey key) const noexcept
{
    const auto iterator = facet_assignments.find(key);
    return iterator == facet_assignments.end() ? nullptr : &iterator->second;
}

Result<std::vector<Cycle>> build_cycles_for_vertex(const VertexCycleInput& input)
{
    if (!input.owner.valid()) {
        return topology_error("Cycle owner has an invalid vertex ID");
    }

    const std::size_t facet_count = input.facets.size();
    // Delaunay owner fans are small. A sorted contiguous lookup avoids the node allocation and
    // rehashing cost of constructing an unordered map for every active owner while retaining
    // deterministic validation of duplicate facets in input order.
    std::vector<IndexedFacet> facet_to_index;
    facet_to_index.reserve(facet_count);
    for (std::size_t index = 0; index < facet_count; ++index) {
        const FacetVertexKey key = input.facets[index];
        if (!valid_facet_vertex(key)) {
            return topology_error(
                "Cycle input contains an invalid facet ID or vertex slot",
                {facet_context(key.facet),
                 "slot=" + std::to_string(static_cast<unsigned int>(key.vertex_slot))});
        }
        const auto position = std::lower_bound(
            facet_to_index.begin(), facet_to_index.end(), key.facet,
            [](const IndexedFacet &candidate, FacetKey facet) { return candidate.facet < facet; });
        if (position != facet_to_index.end() && position->facet == key.facet) {
            return topology_error(
                "A facet repeats in the incident-facet list", {facet_context(key.facet)});
        }
        facet_to_index.insert(position, IndexedFacet{key.facet, index});
    }

    const auto find_facet_index = [&](FacetKey facet) {
        const auto position = std::lower_bound(facet_to_index.begin(), facet_to_index.end(), facet,
                                               [](const IndexedFacet &candidate, FacetKey sought) {
                                                   return candidate.facet < sought;
                                               });
        return position == facet_to_index.end() || position->facet != facet
                   ? std::numeric_limits<std::size_t>::max()
                   : position->index;
    };

    std::vector<FacetWalkState> states(facet_count);
    std::vector<LinkKey> unique_links;
    unique_links.reserve(input.ordered_links.size());
    for (const OrderedFacetLink& link : input.ordered_links) {
        if (!valid_facet(link.from) || !valid_facet(link.to)) {
            return topology_error("An ordered link contains an invalid facet key");
        }
        const std::size_t from = find_facet_index(link.from);
        const std::size_t to = find_facet_index(link.to);
        if (from == std::numeric_limits<std::size_t>::max() ||
            to == std::numeric_limits<std::size_t>::max()) {
            return topology_error(
                "An ordered link references a facet not incident on the owner");
        }

        const LinkKey key{from, to, link.rank};
        const auto duplicate =
            std::lower_bound(unique_links.begin(), unique_links.end(), key, link_key_less);
        if (duplicate != unique_links.end() && link_key_equal(*duplicate, key)) {
            return topology_error(
                "An ordered facet link is duplicated exactly",
                {facet_context(link.from), facet_context(link.to),
                 "rank=" + std::to_string(link.rank)});
        }
        unique_links.insert(duplicate, key);

        FacetWalkState &from_state = states[from];
        if (from_state.outgoing_link_count == 0U || link.rank < from_state.best_rank) {
            from_state.best_successor = to;
            from_state.best_rank = link.rank;
        }
        ++from_state.outgoing_link_count;
        ++states[to].incoming_link_count;
    }

    if (facet_count == 0U) {
        return std::vector<Cycle>{};
    }

    std::vector<Cycle> cycles;
    std::vector<std::size_t> walk;
    walk.reserve(facet_count);
    // Owner-local IDs and facet order are externally observable. Seed walks
    // in incident-facet input order and follow the lowest-rank successor.
    for (std::size_t seed = 0; seed < facet_count; ++seed) {
        if (states[seed].assigned) {
            continue;
        }

        walk.clear();
        bool encountered_branch = false;
        CycleClosure terminal_closure = CycleClosure::Open;
        std::size_t current = seed;
        while (true) {
            FacetWalkState &state = states[current];
            if (state.in_current_walk) {
                encountered_branch = encountered_branch || state.outgoing_link_count > 1U ||
                                     state.incoming_link_count > 1U;
                terminal_closure = current == seed ? CycleClosure::Closed : CycleClosure::Open;
                break;
            }
            if (state.assigned) {
                encountered_branch = encountered_branch || state.outgoing_link_count > 1U ||
                                     state.incoming_link_count > 1U;
                terminal_closure = CycleClosure::Open;
                break;
            }

            state.assigned = true;
            state.in_current_walk = true;
            walk.push_back(current);

            encountered_branch = encountered_branch || state.outgoing_link_count > 1U ||
                                 state.incoming_link_count > 1U;
            if (state.outgoing_link_count == 0U) {
                terminal_closure = CycleClosure::Open;
                break;
            }
            current = state.best_successor;
        }
        for (std::size_t index : walk) {
            states[index].in_current_walk = false;
        }

        Cycle cycle{CycleId{cycles.size()}, input.owner, {}, CycleClosure::Open};
        cycle.facets.reserve(walk.size());
        for (std::size_t index : walk) {
            cycle.facets.push_back(input.facets[index].facet);
        }
        cycle.closure = encountered_branch ? CycleClosure::Branched : terminal_closure;
        cycles.push_back(std::move(cycle));
    }

    return cycles;
}

Result<CycleTopology> build_cycle_topology(const std::vector<VertexCycleInput>& inputs)
{
    CycleTopology topology;
    std::size_t total_facet_count = 0;
    for (const VertexCycleInput &input : inputs) {
        if (total_facet_count > std::numeric_limits<std::size_t>::max() - input.facets.size()) {
            return topology_error("Cycle input facet count overflows size_t");
        }
        total_facet_count += input.facets.size();
    }
    topology.cycles_by_vertex.reserve(inputs.size());
    topology.facet_assignments.reserve(total_facet_count);

    for (const VertexCycleInput& input : inputs) {
        if (topology.cycles_by_vertex.find(input.owner) != topology.cycles_by_vertex.end()) {
            return topology_error("Cycle input repeats an owner vertex",
                                  {"vertex=" + std::to_string(input.owner.value)});
        }

        Result<std::vector<Cycle>> cycles_result = build_cycles_for_vertex(input);
        if (!cycles_result) {
            return cycles_result.error();
        }
        std::vector<Cycle> owner_cycles = std::move(cycles_result).value();

        if (owner_cycles.size() == 1U) {
            // build_cycles_for_vertex() guarantees complete, unique facet coverage. Avoid
            // allocating and sorting a reverse lookup for the overwhelmingly common one-cycle
            // owner while retaining input-order assignment insertion.
            const CycleId cycle_id = owner_cycles.front().id;
            for (FacetVertexKey key : input.facets) {
                if (!topology.facet_assignments.emplace(key, CycleAssignment{input.owner, cycle_id})
                         .second) {
                    return topology_error(
                        "A facet-vertex key has more than one assignment",
                        {facet_context(key.facet),
                         "slot=" + std::to_string(static_cast<unsigned int>(key.vertex_slot))});
                }
            }
            topology.cycles_by_vertex.emplace(input.owner, std::move(owner_cycles));
            continue;
        }

        std::vector<std::pair<FacetKey, CycleId>> facet_to_cycle;
        facet_to_cycle.reserve(input.facets.size());
        for (const Cycle& cycle : owner_cycles) {
            for (FacetKey facet : cycle.facets) {
                facet_to_cycle.emplace_back(facet, cycle.id);
            }
        }
        std::sort(facet_to_cycle.begin(), facet_to_cycle.end(),
                  [](const auto &first, const auto &second) { return first.first < second.first; });
        for (FacetVertexKey key : input.facets) {
            const auto cycle = std::lower_bound(
                facet_to_cycle.begin(), facet_to_cycle.end(), key.facet,
                [](const auto &candidate, FacetKey facet) { return candidate.first < facet; });
            if (cycle == facet_to_cycle.end() || cycle->first != key.facet) {
                return topology_error(
                    "An incident facet has no cycle assignment", {facet_context(key.facet)});
            }
            if (!topology.facet_assignments.emplace(
                    key, CycleAssignment{input.owner, cycle->second}).second) {
                return topology_error(
                    "A facet-vertex key has more than one assignment",
                    {facet_context(key.facet),
                     "slot=" + std::to_string(static_cast<unsigned int>(key.vertex_slot))});
            }
        }
        topology.cycles_by_vertex.emplace(input.owner, std::move(owner_cycles));
    }

    // Construction above establishes the same invariants checked by
    // validate_cycle_topology(): owners and facets are validated before the
    // walks, cycle IDs are assigned densely here, and every input facet is
    // inserted into exactly one assignment. Keep the standalone validator for
    // externally assembled topologies without rescanning builder-owned state.
    return topology;
}

Result<void> validate_cycle_topology(const CycleTopology& topology)
{
    std::map<FacetCycleCountKey, std::size_t> expected_assignments;
    for (const auto& [owner, cycles] : topology.cycles_by_vertex) {
        if (!owner.valid()) {
            return topology_error("Topology contains an invalid owner vertex ID");
        }
        std::set<FacetKey> owner_facets;
        for (std::size_t index = 0; index < cycles.size(); ++index) {
            const Cycle& cycle = cycles[index];
            if (!cycle.id.valid() || cycle.id.value != index || cycle.owner != owner) {
                return topology_error(
                    "Cycle IDs must be dense, owner-local, and owned by their map key");
            }
            if (cycle.facets.empty()) {
                return topology_error("Topology contains an empty cycle",
                                      {"vertex=" + std::to_string(owner.value)});
            }
            if (!valid_closure(cycle.closure)) {
                return topology_error("Topology contains an invalid cycle closure state");
            }
            std::set<FacetKey> cycle_facets;
            for (FacetKey facet : cycle.facets) {
                if (!valid_facet(facet)) {
                    return topology_error("Topology contains an invalid cycle facet");
                }
                if (!cycle_facets.insert(facet).second || !owner_facets.insert(facet).second) {
                    return topology_error(
                        "A facet repeats within the cycles of one owner",
                        {facet_context(facet), "vertex=" + std::to_string(owner.value)});
                }
                ++expected_assignments[{owner, facet, cycle.id}];
            }
        }
    }

    std::map<FacetCycleCountKey, std::size_t> actual_assignments;
    for (const auto& [key, assignment] : topology.facet_assignments) {
        if (!valid_facet_vertex(key) || !assignment.owner.valid() ||
            !assignment.cycle.valid()) {
            return topology_error("Topology contains an invalid facet assignment");
        }
        const Cycle* cycle = topology.cycle(assignment.owner, assignment.cycle);
        if (cycle == nullptr ||
            std::find(cycle->facets.begin(), cycle->facets.end(), key.facet) ==
                cycle->facets.end()) {
            return topology_error(
                "A facet assignment does not reference its owner's containing cycle",
                {facet_context(key.facet),
                 "vertex=" + std::to_string(assignment.owner.value),
                 "cycle=" + std::to_string(assignment.cycle.value)});
        }
        ++actual_assignments[{assignment.owner, key.facet, assignment.cycle}];
    }
    if (expected_assignments != actual_assignments) {
        return topology_error(
            "Cycle facets and facet-vertex assignments are not one-to-one",
            {"cycle_facets=" + std::to_string(expected_assignments.size()),
             "assignment_groups=" + std::to_string(actual_assignments.size())});
    }

    return Result<void>{};
}

Result<void> require_closed_topology(const CycleTopology& topology)
{
    Result<void> validation = validate_cycle_topology(topology);
    if (!validation) {
        return validation.error();
    }
    for (const auto& [owner, cycles] : topology.cycles_by_vertex) {
        for (const Cycle& cycle : cycles) {
            if (cycle.closure != CycleClosure::Closed) {
                return topology_error(
                    "Strict cycle topology requires every walk to be closed",
                    {"vertex=" + std::to_string(owner.value),
                     "cycle=" + std::to_string(cycle.id.value),
                     "closure=" + std::string(closure_name(cycle.closure))});
            }
        }
    }
    return Result<void>{};
}

} // namespace vdc::cycles
