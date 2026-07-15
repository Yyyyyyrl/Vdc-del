//! @file vdc_del_cycles.cpp
//! @brief Cycle detection and topology repair for Delaunay-based isosurface extraction.
//!
//! This file computes cycles of isosurface facets around active vertices and
//! repairs their edge matching when required.

#include "processing/vdc_del_cycles.h"
#include "delaunay/cell_index.h"
#include "processing/vdc_del_isosurface.h"
#include "vdc_debug.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace vdc {

static inline Cell_handle lookup_cell(const std::vector<Cell_handle> &cells, int idx) {
    if (idx < 0 || static_cast<size_t>(idx) >= cells.size()) {
        return Cell_handle();
    }
    return cells[static_cast<size_t>(idx)];
}

// ============================================================================
// Helpers: Matching + adjacency on a Delaunay edge
// ============================================================================
// Note: FacetKey, FacetKeyHash, EdgeKey, EdgeKeyHash are now declared in vdc_del_cycles.h

static int find_vertex_index_in_cell(const Cell_handle &cell, const Vertex_handle &vertex) {
    for (int i = 0; i < 4; ++i) {
        if (cell->vertex(i) == vertex) {
            return i;
        }
    }
    return -1;
}

static Cell_handle cell_between_facet_and_next_facet(const Delaunay &dt, const Facet &facet0,
                                                     const Facet &facet1) {
    // Common cell between consecutive facets is either facet0.first or facet1.first.
    const Facet facet1_mirror = dt.mirror_facet(facet1);
    if (facet0.first == facet1_mirror.first) {
        return facet0.first;
    }
    return facet1.first;
}

static std::optional<FacetKey> oriented_isosurface_facet_key(const Delaunay &dt,
                                                             const Facet &facet) {
    Cell_handle cell0 = facet.first;
    if (dt.is_infinite(cell0)) {
        return std::nullopt;
    }

    const int facet_index0 = facet.second;
    Cell_handle cell1 = cell0->neighbor(facet_index0);
    if (dt.is_infinite(cell1)) {
        return std::nullopt;
    }

    const bool cell0_pos = cell0->info().is_positive();
    const bool cell1_pos = cell1->info().is_positive();
    if (cell0_pos == cell1_pos) {
        return std::nullopt;
    }

    if (cell0_pos) {
        // represent an isosurface facet by (positive_cell, facet_index).
        return FacetKey{cell0->info().metadata.id.legacy_value(), facet_index0};
    }

    // Mirror into the positive cell to match the convention.
    const Facet mirror = dt.mirror_facet(facet);
    if (dt.is_infinite(mirror.first) || !mirror.first->info().is_positive()) {
        return std::nullopt;
    }
    return FacetKey{mirror.first->info().metadata.id.legacy_value(), mirror.second};
}

static bool facet_is_valid_for_cycle_matching(const Delaunay &dt, const FacetKey &key,
                                              const std::vector<Cell_handle> &cell_by_index) {
    Cell_handle cell = lookup_cell(cell_by_index, key.cell_index);
    if (cell == Cell_handle()) {
        return false;
    }
    if (dt.is_infinite(cell)) {
        return false;
    }

    if (key.facet_index < 0 || key.facet_index >= 4) {
        return false;
    }

    if (!cell->info().metadata.isosurface_facets[static_cast<std::size_t>(key.facet_index)]) {
        return false;
    }

    // Ignore any isosurface facets involving dummy Delaunay sites.
    for (int i = 0; i < 4; ++i) {
        if (i == key.facet_index) {
            continue;
        }
        Vertex_handle vh = cell->vertex(i);
        if (dt.is_infinite(vh) || vh->info().is_dummy()) {
            return false;
        }
    }

    return true;
}

static std::vector<std::pair<FacetKey, FacetKey>>
compute_edge_bipolar_matching(const Delaunay &dt, const Edge &edge, BIPOLAR_MATCH_METHOD method,
                              const std::vector<Cell_handle> &cell_by_index) {

    Delaunay::Facet_circulator fc_start = dt.incident_facets(edge);
    if (fc_start == Delaunay::Facet_circulator()) {
        return {};
    }

    std::vector<Facet> ring_facets;
    auto fc = fc_start;
    do {
        ring_facets.push_back(*fc);
        ++fc;
    } while (fc != fc_start);

    if (ring_facets.empty()) {
        return {};
    }

    std::vector<Cell_handle> between_cells(ring_facets.size());
    for (size_t i = 0; i < ring_facets.size(); ++i) {
        const Facet &curr = ring_facets[i];
        const Facet &next = ring_facets[(i + 1) % ring_facets.size()];
        between_cells[i] = cell_between_facet_and_next_facet(dt, curr, next);

        // Require a fully finite ring; otherwise matching is ambiguous/incomplete.
        if (dt.is_infinite(between_cells[i])) {
            return {};
        }
    }

    struct BipolarFacetSlot {
        FacetKey key;
        bool between_is_positive = false; // sign of the cell sector immediately after this facet
    };

    std::vector<BipolarFacetSlot> bipolar;
    bipolar.reserve(ring_facets.size());

    for (size_t i = 0; i < ring_facets.size(); ++i) {
        const auto key_opt = oriented_isosurface_facet_key(dt, ring_facets[i]);
        if (!key_opt.has_value()) {
            continue;
        }

        const FacetKey &key = key_opt.value();
        if (!facet_is_valid_for_cycle_matching(dt, key, cell_by_index)) {
            continue;
        }

        bipolar.push_back(BipolarFacetSlot{key, between_cells[i]->info().is_positive()});
    }

    if (bipolar.size() < 2 || (bipolar.size() % 2 != 0)) {
        return {};
    }

    bool desired_between_positive = false;
    switch (method) {
    case BIPOLAR_MATCH_METHOD::SEP_NEG:
        // Separate negative regions: between-cell should be POSITIVE
        // Skip when the first cell sign does not match the side being separated.
        desired_between_positive = true;
        break;
    case BIPOLAR_MATCH_METHOD::SEP_POS:
        // Separate positive regions: between-cell should be NEGATIVE
        desired_between_positive = false;
        break;
    case BIPOLAR_MATCH_METHOD::UNCONSTRAINED_MATCH:
        // Default to the first consecutive pairing.
        desired_between_positive = bipolar[0].between_is_positive;
        break;
    default:
        return {};
    }

    size_t start = 0;
    if (method != BIPOLAR_MATCH_METHOD::UNCONSTRAINED_MATCH) {
        bool found = false;
        for (size_t i = 0; i < bipolar.size(); ++i) {
            if (bipolar[i].between_is_positive == desired_between_positive) {
                start = i;
                found = true;
                break;
            }
        }
        if (!found) {
            return {};
        }
    }

    std::vector<std::pair<FacetKey, FacetKey>> pairs;
    pairs.reserve(bipolar.size() / 2);
    for (size_t k = 0; k < bipolar.size(); k += 2) {
        const FacetKey &a = bipolar[(start + k) % bipolar.size()].key;
        const FacetKey &b = bipolar[(start + k + 1) % bipolar.size()].key;
        pairs.push_back({a, b});
    }
    return pairs;
}

static bool
edge_has_at_least_n_valid_isosurface_facets(const Delaunay &dt, const Edge &edge,
                                            const std::vector<Cell_handle> &cell_by_index,
                                            size_t min_count) {
    Delaunay::Facet_circulator fc_start = dt.incident_facets(edge);
    if (fc_start == Delaunay::Facet_circulator()) {
        return false;
    }

    size_t count = 0;
    auto fc = fc_start;
    do {
        const auto key_opt = oriented_isosurface_facet_key(dt, *fc);
        if (key_opt.has_value() &&
            facet_is_valid_for_cycle_matching(dt, key_opt.value(), cell_by_index)) {
            ++count;
            if (count >= min_count) {
                return true;
            }
        }
        ++fc;
    } while (fc != fc_start);

    return false;
}

// ============================================================================
// Facet-cycle computation
// ============================================================================
// Note: FacetMatchingData is now declared in vdc_del_cycles.h

// Helper: Get index (0, 1, or 2) of vertex v in the facet (cell, facet_idx)
static int get_vertex_index_in_facet(Cell_handle cell, int facet_idx, Vertex_handle v) {
    // Facet facet_idx is opposite vertex facet_idx
    // The three vertices of the facet are at positions (facet_idx+1)%4, (facet_idx+2)%4,
    // (facet_idx+3)%4
    for (int i = 0; i < 3; ++i) {
        int cell_vertex_idx = (facet_idx + 1 + i) % 4;
        if (cell->vertex(cell_vertex_idx) == v) {
            return i; // Return 0, 1, or 2 (position within the 3 vertices of the facet)
        }
    }
    return -1; // Not found
}

static vdc::Error cycle_topology_error(std::string message, std::vector<std::string> context = {}) {
    return vdc::Error{vdc::ErrorCode::InvalidCycleTopology, std::move(message), std::move(context)};
}

static vdc::cycles::FacetKey explicit_facet_key(const FacetKey &key) {
    if (key.cell_index < 0 || key.facet_index < 0 || key.facet_index >= 4) {
        return {};
    }
    return vdc::cycles::FacetKey{vdc::delaunay::CellId{static_cast<std::size_t>(key.cell_index)},
                                 static_cast<std::uint8_t>(key.facet_index)};
}

static FacetKey legacy_facet_key(vdc::cycles::FacetKey key) {
    return FacetKey{key.cell.legacy_value(), static_cast<int>(key.facet_index)};
}

static vdc::Result<void>
replace_vertex_cycle_topology(Vertex_handle vertex, const std::vector<Cell_handle> &cell_by_index,
                              const vdc::cycles::CycleTopology &replacement,
                              vdc::cycles::CycleTopology &topology) {
    if (vertex == Vertex_handle() || !vertex->info().metadata.id.valid()) {
        return cycle_topology_error("Cannot replace topology for an invalid Delaunay vertex");
    }
    const vdc::delaunay::VertexId owner = vertex->info().metadata.id;
    const auto *replacement_cycles = replacement.cycles(owner);
    if (replacement_cycles == nullptr || replacement.cycles_by_vertex.size() != 1U) {
        return cycle_topology_error("Vertex topology replacement must contain exactly its owner",
                                    {"vertex=" + std::to_string(owner.value)});
    }

    std::vector<vdc::cycles::FacetVertexKey> old_assignment_keys;
    std::unordered_set<vdc::cycles::FacetVertexKey, vdc::cycles::FacetVertexKeyHash>
        old_assignment_key_set;
    const auto old_cycles = topology.cycles_by_vertex.find(owner);
    if (old_cycles != topology.cycles_by_vertex.end()) {
        for (const vdc::cycles::Cycle &cycle : old_cycles->second) {
            for (vdc::cycles::FacetKey facet : cycle.facets) {
                Cell_handle cell = lookup_cell(cell_by_index, facet.cell.legacy_value());
                if (cell == Cell_handle()) {
                    return cycle_topology_error(
                        "Stored topology references a missing Delaunay cell");
                }
                const int slot =
                    get_vertex_index_in_facet(cell, static_cast<int>(facet.facet_index), vertex);
                if (slot < 0 || slot >= 3) {
                    return cycle_topology_error(
                        "Stored topology facet no longer contains its owner");
                }
                const vdc::cycles::FacetVertexKey key{facet, static_cast<std::uint8_t>(slot)};
                const auto *assignment = topology.assignment(key);
                if (assignment == nullptr || assignment->owner != owner ||
                    assignment->cycle != cycle.id) {
                    return cycle_topology_error(
                        "Stored owner topology has an invalid existing assignment");
                }
                old_assignment_keys.push_back(key);
                old_assignment_key_set.insert(key);
            }
        }
    }

    for (const auto &[key, assignment] : replacement.facet_assignments) {
        (void)assignment;
        if (topology.assignment(key) != nullptr && old_assignment_key_set.count(key) == 0U) {
            return cycle_topology_error(
                "Vertex topology replacement collides with another owner's assignment");
        }
    }

    for (const vdc::cycles::FacetVertexKey key : old_assignment_keys) {
        topology.facet_assignments.erase(key);
    }
    for (const auto &[key, assignment] : replacement.facet_assignments) {
        if (!topology.facet_assignments.emplace(key, assignment).second) {
            return cycle_topology_error(
                "Vertex topology replacement could not install an assignment");
        }
    }
    topology.cycles_by_vertex[owner] = *replacement_cycles;
    return {};
}

vdc::Result<void> verify_legacy_cycle_topology_parity(const Delaunay &dt,
                                                      const vdc::cycles::CycleTopology &topology) {
    for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end(); ++vertex) {
        if (!vertex->info().active || vertex->info().is_dummy()) {
            continue;
        }
        const auto *cycles = topology.cycles(vertex->info().metadata.id);
        if (cycles == nullptr || cycles->size() != vertex->info().facet_cycles.size()) {
            return cycle_topology_error(
                "Explicit and legacy topology disagree on an owner's cycle count",
                {"vertex=" + std::to_string(vertex->info().metadata.id.value)});
        }
        for (std::size_t cycle_index = 0; cycle_index < cycles->size(); ++cycle_index) {
            const auto &explicit_cycle = (*cycles)[cycle_index];
            const auto &legacy_cycle = vertex->info().facet_cycles[cycle_index];
            if (explicit_cycle.facets.size() != legacy_cycle.size()) {
                return cycle_topology_error(
                    "Explicit and legacy topology disagree on cycle size",
                    {"vertex=" + std::to_string(vertex->info().metadata.id.value),
                     "cycle=" + std::to_string(cycle_index)});
            }
            std::vector<FacetKey> explicit_facets;
            explicit_facets.reserve(explicit_cycle.facets.size());
            for (vdc::cycles::FacetKey facet : explicit_cycle.facets) {
                explicit_facets.push_back(legacy_facet_key(facet));
            }
            std::vector<FacetKey> legacy_facets;
            legacy_facets.reserve(legacy_cycle.size());
            for (const auto &[cell_index, facet_index] : legacy_cycle) {
                legacy_facets.push_back(FacetKey{cell_index, facet_index});
            }
            if (explicit_facets == legacy_facets) {
                continue;
            }
            const auto describe = [](const std::vector<FacetKey> &facets) {
                std::ostringstream stream;
                for (const FacetKey &facet : facets) {
                    stream << "(" << facet.cell_index << "," << facet.facet_index << ")";
                }
                return stream.str();
            };
            const std::string explicit_order = describe(explicit_facets);
            const std::string legacy_order = describe(legacy_facets);
            const auto facet_less = [](const FacetKey &first, const FacetKey &second) {
                return first.cell_index != second.cell_index
                           ? first.cell_index < second.cell_index
                           : first.facet_index < second.facet_index;
            };
            std::sort(explicit_facets.begin(), explicit_facets.end(), facet_less);
            std::sort(legacy_facets.begin(), legacy_facets.end(), facet_less);
            if (explicit_facets != legacy_facets) {
                return cycle_topology_error(
                    "Explicit and legacy topology disagree on cycle membership",
                    {"vertex=" + std::to_string(vertex->info().metadata.id.value),
                     "cycle=" + std::to_string(cycle_index),
                     "explicit=" + describe(explicit_facets), "legacy=" + describe(legacy_facets)});
            }
            return cycle_topology_error(
                "Explicit and legacy topology disagree on ordered cycle membership",
                {"vertex=" + std::to_string(vertex->info().metadata.id.value),
                 "cycle=" + std::to_string(cycle_index), "explicit=" + explicit_order,
                 "legacy=" + legacy_order});
        }
    }

    for (auto cell = dt.finite_cells_begin(); cell != dt.finite_cells_end(); ++cell) {
        for (int facet_index = 0; facet_index < 4; ++facet_index) {
            if (!cell->info().metadata.isosurface_facets[static_cast<std::size_t>(facet_index)]) {
                continue;
            }
            const vdc::cycles::FacetKey facet{cell->info().metadata.id,
                                              static_cast<std::uint8_t>(facet_index)};
            for (int slot = 0; slot < 3; ++slot) {
                const int local_vertex = (facet_index + 1 + slot) % 4;
                const Vertex_handle owner = cell->vertex(local_vertex);
                const vdc::cycles::FacetVertexKey key{facet, static_cast<std::uint8_t>(slot)};
                const auto *assignment = topology.assignment(key);
                if (assignment == nullptr) {
                    return cycle_topology_error(
                        "Explicit topology is missing a marked facet-slot assignment",
                        {"cell=" + std::to_string(cell->info().metadata.id.value),
                         "facet=" + std::to_string(facet_index), "slot=" + std::to_string(slot)});
                }
                if (assignment->owner != owner->info().metadata.id) {
                    return cycle_topology_error("Facet-slot assignment references the wrong owner");
                }
                const auto *owner_cycle = topology.cycle(assignment->owner, assignment->cycle);
                if (owner_cycle == nullptr ||
                    std::find(owner_cycle->facets.begin(), owner_cycle->facets.end(), facet) ==
                        owner_cycle->facets.end()) {
                    return cycle_topology_error(
                        "Facet-slot assignment does not reference the owner's containing cycle");
                }
            }
        }
    }
    return {};
}

using DirectedFacetMatchingMap = std::unordered_map<FacetKey, FacetMatchingData, FacetKeyHash>;

static DirectedFacetMatchingMap
build_directed_facet_matching(const Delaunay &dt, const std::vector<Cell_handle> &cell_by_index,
                              const EdgeMatchingStateMap &matching) {
    DirectedFacetMatchingMap facet_matching;
    std::unordered_set<EdgeKey, EdgeKeyHash> processed_edges;
    std::vector<Edge> incident_edges;

    for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end(); ++vertex) {
        if (!vertex->info().active || vertex->info().is_dummy()) {
            continue;
        }
        const Vertex_handle first_owner = vertex;
        const int first_index = first_owner->info().metadata.id.legacy_value();
        incident_edges.clear();
        dt.incident_edges(first_owner, std::back_inserter(incident_edges));

        for (const Edge &edge : incident_edges) {
            Vertex_handle first = edge.first->vertex(edge.second);
            Vertex_handle second = edge.first->vertex(edge.third);
            Vertex_handle second_owner = first == first_owner ? second : first;
            if (dt.is_infinite(second_owner) || second_owner->info().is_dummy()) {
                continue;
            }

            const int second_index = second_owner->info().metadata.id.legacy_value();
            const EdgeKey edge_key = EdgeKey::FromVertexIndices(first_index, second_index);
            if (!processed_edges.insert(edge_key).second) {
                continue;
            }

            BIPOLAR_MATCH_METHOD method = BIPOLAR_MATCH_METHOD::SEP_NEG;
            const auto state = matching.find(edge_key);
            if (state != matching.end()) {
                method = state->second.method;
            }
            const auto pairs = compute_edge_bipolar_matching(dt, edge, method, cell_by_index);
            for (const auto &[first_facet, second_facet] : pairs) {
                Cell_handle first_cell = lookup_cell(cell_by_index, first_facet.cell_index);
                Cell_handle second_cell = lookup_cell(cell_by_index, second_facet.cell_index);
                if (first_cell == Cell_handle() || second_cell == Cell_handle()) {
                    continue;
                }
                const int first_slot =
                    get_vertex_index_in_facet(first_cell, first_facet.facet_index, first_owner);
                const int second_slot =
                    get_vertex_index_in_facet(second_cell, second_facet.facet_index, second_owner);
                if (first_slot < 0 || second_slot < 0) {
                    continue;
                }
                facet_matching[first_facet].cycleMatchingFacet[first_slot] = second_facet;
                facet_matching[first_facet].hasMatch[first_slot] = true;
                facet_matching[second_facet].cycleMatchingFacet[second_slot] = first_facet;
                facet_matching[second_facet].hasMatch[second_slot] = true;
            }
        }
    }
    return facet_matching;
}

static vdc::Result<vdc::cycles::VertexCycleInput>
collect_directed_vertex_cycle_input(const Delaunay &dt, Vertex_handle owner,
                                    const DirectedFacetMatchingMap &facet_matching) {
    if (owner == Vertex_handle() || dt.is_infinite(owner) || !owner->info().metadata.id.valid()) {
        return cycle_topology_error("Directed cycle builder received an invalid owner");
    }

    std::vector<Cell_handle> incident_cells;
    std::vector<FacetKey> isosurface_facets;
    std::vector<std::int8_t> owner_slots;
    dt.incident_cells(owner, std::back_inserter(incident_cells));

    for (Cell_handle cell : incident_cells) {
        if (dt.is_infinite(cell)) {
            continue;
        }
        const int owner_local = find_vertex_index_in_cell(cell, owner);
        if (owner_local < 0) {
            continue;
        }
        for (int facet_index = 0; facet_index < 4; ++facet_index) {
            if (!cell->info().metadata.isosurface_facets[static_cast<std::size_t>(facet_index)] ||
                owner_local == facet_index) {
                continue;
            }
            bool has_dummy = false;
            for (int local = 0; local < 4; ++local) {
                if (local != facet_index && cell->vertex(local)->info().is_dummy()) {
                    has_dummy = true;
                    break;
                }
            }
            if (has_dummy) {
                continue;
            }
            const int owner_slot = get_vertex_index_in_facet(cell, facet_index, owner);
            if (owner_slot < 0 || owner_slot >= 3) {
                return cycle_topology_error(
                    "Marked facet does not contain its directed-cycle owner",
                    {"vertex=" + std::to_string(owner->info().metadata.id.value),
                     "cell=" + std::to_string(cell->info().metadata.id.value),
                     "facet=" + std::to_string(facet_index)});
            }
            isosurface_facets.push_back(
                FacetKey{cell->info().metadata.id.legacy_value(), facet_index});
            owner_slots.push_back(static_cast<std::int8_t>(owner_slot));
        }
    }

    vdc::cycles::VertexCycleInput input;
    input.owner = owner->info().metadata.id;
    input.facets.reserve(isosurface_facets.size());
    input.ordered_links.reserve(isosurface_facets.size());
    for (std::size_t index = 0; index < isosurface_facets.size(); ++index) {
        input.facets.push_back(
            vdc::cycles::FacetVertexKey{explicit_facet_key(isosurface_facets[index]),
                                        static_cast<std::uint8_t>(owner_slots[index])});
    }
    for (std::size_t index = 0; index < isosurface_facets.size(); ++index) {
        const FacetKey &current = isosurface_facets[index];
        const int slot = static_cast<int>(owner_slots[index]);
        const auto match = facet_matching.find(current);
        if (slot < 0 || slot >= 3 || match == facet_matching.end() ||
            !match->second.hasMatch[slot]) {
            continue;
        }
        const FacetKey next = match->second.cycleMatchingFacet[slot];
        if (std::find(isosurface_facets.begin(), isosurface_facets.end(), next) ==
            isosurface_facets.end()) {
            continue;
        }
        input.ordered_links.push_back(vdc::cycles::OrderedFacetLink{
            explicit_facet_key(current), explicit_facet_key(next), index});
    }
    return input;
}

static vdc::Result<vdc::cycles::VertexCycleInput>
collect_repair_vertex_cycle_input(const Delaunay &dt, Vertex_handle owner,
                                  const std::vector<Cell_handle> &cell_by_index,
                                  const EdgeMatchingStateMap &matching) {
    auto base = collect_directed_vertex_cycle_input(dt, owner, DirectedFacetMatchingMap{});
    if (!base) {
        return base.error();
    }
    vdc::cycles::VertexCycleInput input = std::move(base).value();
    input.ordered_links.clear();

    const std::size_t facet_count = input.facets.size();
    std::unordered_map<vdc::cycles::FacetKey, std::size_t, vdc::cycles::FacetKeyHash>
        facet_to_index;
    facet_to_index.reserve(facet_count);
    for (std::size_t index = 0; index < facet_count; ++index) {
        facet_to_index.emplace(input.facets[index].facet, index);
    }

    std::unordered_map<int, std::vector<std::size_t>> neighbor_to_facets;
    for (std::size_t index = 0; index < facet_count; ++index) {
        const auto facet = input.facets[index].facet;
        Cell_handle cell = lookup_cell(cell_by_index, facet.cell.legacy_value());
        if (cell == Cell_handle()) {
            return cycle_topology_error("Repair cycle input references an invalid Delaunay cell");
        }
        const int facet_index = static_cast<int>(facet.facet_index);
        for (int local = 0; local < 4; ++local) {
            if (local == facet_index) {
                continue;
            }
            Vertex_handle vertex = cell->vertex(local);
            if (vertex == owner) {
                continue;
            }
            neighbor_to_facets[vertex->info().metadata.id.legacy_value()].push_back(index);
        }
    }

    std::vector<Edge> incident_edges;
    dt.incident_edges(owner, std::back_inserter(incident_edges));
    std::unordered_map<int, Edge> neighbor_edges;
    for (const Edge &edge : incident_edges) {
        Vertex_handle first = edge.first->vertex(edge.second);
        Vertex_handle second = edge.first->vertex(edge.third);
        if (first != owner && second != owner) {
            continue;
        }
        Vertex_handle neighbor = first == owner ? second : first;
        neighbor_edges[neighbor->info().metadata.id.legacy_value()] = edge;
    }

    std::vector<std::vector<std::size_t>> adjacency(facet_count);
    for (const auto &[neighbor_index, facet_indices] : neighbor_to_facets) {
        if (facet_indices.size() < 2U) {
            continue;
        }
        if (facet_indices.size() == 2U) {
            adjacency[facet_indices[0]].push_back(facet_indices[1]);
            adjacency[facet_indices[1]].push_back(facet_indices[0]);
            continue;
        }

        BIPOLAR_MATCH_METHOD method = BIPOLAR_MATCH_METHOD::SEP_NEG;
        const EdgeKey edge_key =
            EdgeKey::FromVertexIndices(owner->info().metadata.id.legacy_value(), neighbor_index);
        const auto state = matching.find(edge_key);
        if (state != matching.end()) {
            method = state->second.method;
        }
        const auto edge = neighbor_edges.find(neighbor_index);
        if (edge == neighbor_edges.end()) {
            continue;
        }
        const auto pairs = compute_edge_bipolar_matching(dt, edge->second, method, cell_by_index);
        const std::unordered_set<std::size_t> group(facet_indices.begin(), facet_indices.end());
        for (const auto &[first_legacy, second_legacy] : pairs) {
            const auto first = facet_to_index.find(explicit_facet_key(first_legacy));
            const auto second = facet_to_index.find(explicit_facet_key(second_legacy));
            if (first == facet_to_index.end() || second == facet_to_index.end() ||
                group.count(first->second) == 0U || group.count(second->second) == 0U) {
                continue;
            }
            adjacency[first->second].push_back(second->second);
            adjacency[second->second].push_back(first->second);
        }
    }

    std::vector<bool> visited(facet_count, false);
    std::size_t rank = 0;
    for (std::size_t seed = 0; seed < facet_count; ++seed) {
        if (visited[seed]) {
            continue;
        }
        std::vector<std::size_t> component;
        std::vector<std::size_t> stack{seed};
        bool component_closed = true;
        bool component_branched = false;
        while (!stack.empty()) {
            const std::size_t current = stack.back();
            stack.pop_back();
            if (visited[current]) {
                continue;
            }
            visited[current] = true;
            component.push_back(current);
            component_closed = component_closed && adjacency[current].size() == 2U;
            component_branched = component_branched || adjacency[current].size() > 2U;
            for (std::size_t neighbor : adjacency[current]) {
                if (!visited[neighbor]) {
                    stack.push_back(neighbor);
                }
            }
        }
        for (std::size_t index = 1; index < component.size(); ++index) {
            input.ordered_links.push_back(
                vdc::cycles::OrderedFacetLink{input.facets[component[index - 1]].facet,
                                              input.facets[component[index]].facet, rank++});
        }
        if (component_closed && !component.empty()) {
            input.ordered_links.push_back(
                vdc::cycles::OrderedFacetLink{input.facets[component.back()].facet,
                                              input.facets[component.front()].facet, rank++});
        } else if (component_branched && component.size() > 1U) {
            // A second ranked successor records the legacy branching status;
            // the primary component order above remains the compatibility walk.
            input.ordered_links.push_back(
                vdc::cycles::OrderedFacetLink{input.facets[component.front()].facet,
                                              input.facets[component.back()].facet, rank++});
        }
    }
    return input;
}

static vdc::Result<void>
apply_explicit_cycles_to_legacy_view(Vertex_handle owner,
                                     const vdc::cycles::CycleTopology &topology) {
    if (owner == Vertex_handle() || !owner->info().metadata.id.valid()) {
        return cycle_topology_error("Cannot project cycles onto an invalid owner");
    }
    const auto *cycles = topology.cycles(owner->info().metadata.id);
    if (cycles == nullptr) {
        return cycle_topology_error("Explicit topology omitted an active cycle owner",
                                    {"vertex=" + std::to_string(owner->info().metadata.id.value)});
    }

    owner->info().facet_cycles.clear();
    owner->info().facet_cycles.reserve(cycles->size());
    for (const vdc::cycles::Cycle &cycle : *cycles) {
        std::vector<std::pair<int, int>> legacy_cycle;
        legacy_cycle.reserve(cycle.facets.size());
        for (vdc::cycles::FacetKey facet : cycle.facets) {
            legacy_cycle.emplace_back(facet.cell.legacy_value(),
                                      static_cast<int>(facet.facet_index));
        }
        owner->info().facet_cycles.push_back(std::move(legacy_cycle));
    }
    return {};
}

vdc::Result<vdc::cycles::CycleTopology> compute_facet_cycles(Delaunay &dt,
                                                             const EdgeMatchingStateMap &matching) {
    const std::vector<Cell_handle> cell_by_index = vdc::delaunay::build_cell_index(dt);

    const DirectedFacetMatchingMap facet_matching =
        build_directed_facet_matching(dt, cell_by_index, matching);

    std::vector<vdc::cycles::VertexCycleInput> topology_inputs;
    std::vector<Vertex_handle> topology_owners;

    for (auto vit = dt.finite_vertices_begin(); vit != dt.finite_vertices_end(); ++vit) {
        if (!vit->info().active)
            continue;
        if (vit->info().is_dummy())
            continue;
        const Vertex_handle v_handle = vit;
        auto input = collect_directed_vertex_cycle_input(dt, v_handle, facet_matching);
        if (!input) {
            return input.error();
        }
        topology_inputs.push_back(std::move(input).value());
        topology_owners.push_back(v_handle);
    }

    auto topology_result = vdc::cycles::build_cycle_topology(topology_inputs);
    if (!topology_result) {
        return topology_result.error();
    }
    vdc::cycles::CycleTopology topology = std::move(topology_result).value();
    for (Vertex_handle owner : topology_owners) {
        auto compatibility = apply_explicit_cycles_to_legacy_view(owner, topology);
        if (!compatibility) {
            return compatibility.error();
        }
    }
    return topology;
}

// ============================================================================
// Helper: Find cycle containing a facet
// ============================================================================

int find_cycle_containing_facet(Vertex_handle v_handle, int cell_index, int facet_index) {
    const auto &cycles = v_handle->info().facet_cycles;

    // Straight forward case: single-cycle vertices only have one cycle, so every incident
    // isosurface facet must belong to cycle 0.
    if (cycles.size() == 1) {
        return 0;
    }

    for (size_t c = 0; c < cycles.size(); ++c) {
        for (const auto &[ci, fi] : cycles[c]) {
            if (ci == cell_index && fi == facet_index) {
                return static_cast<int>(c);
            }
        }
    }

    return -1; // Not found
}

// ============================================================================
// Modify Cycles Pass: Fix non-manifolds by flipping problematic matchings
// ============================================================================
// Note: EdgeMatchingState is now declared in vdc_del_cycles.h

//! @brief Flip the matching method for an edge
static void flip_edge_matching(EdgeMatchingState &state) {
    state.flip_count++;
    state.flipped = true;

    // After being flipped twice, switch to UNCONSTRAINED mode
    // This prevents oscillation between SEP_NEG and SEP_POS
    if (state.flip_count >= 2 && state.method != BIPOLAR_MATCH_METHOD::UNCONSTRAINED_MATCH) {
        state.method = BIPOLAR_MATCH_METHOD::UNCONSTRAINED_MATCH;
        state.unconstrained_offset = 0;
        return;
    }

    switch (state.method) {
    case BIPOLAR_MATCH_METHOD::SEP_POS:
        state.method = BIPOLAR_MATCH_METHOD::SEP_NEG;
        break;
    case BIPOLAR_MATCH_METHOD::SEP_NEG:
        state.method = BIPOLAR_MATCH_METHOD::SEP_POS;
        break;
    case BIPOLAR_MATCH_METHOD::UNCONSTRAINED_MATCH:
        ++state.unconstrained_offset;
        break;
    default:
        state.method = BIPOLAR_MATCH_METHOD::SEP_NEG;
        break;
    }
}

static vdc::Result<bool> rebuild_repair_cycles_for_vertex(
    const Delaunay &dt, Vertex_handle owner, const std::vector<Cell_handle> &cell_by_index,
    const EdgeMatchingStateMap &matching, vdc::cycles::CycleTopology &topology) {
    if (!owner->info().active || owner->info().is_dummy()) {
        return true;
    }
    auto input = collect_repair_vertex_cycle_input(dt, owner, cell_by_index, matching);
    if (!input) {
        return input.error();
    }
    auto rebuilt = vdc::cycles::build_cycle_topology({std::move(input).value()});
    if (!rebuilt) {
        return rebuilt.error();
    }

    auto replaced = replace_vertex_cycle_topology(owner, cell_by_index, rebuilt.value(), topology);
    if (!replaced) {
        return replaced.error();
    }
    auto compatibility = apply_explicit_cycles_to_legacy_view(owner, rebuilt.value());
    if (!compatibility) {
        return compatibility.error();
    }

    const auto *rebuilt_cycles = rebuilt.value().cycles(owner->info().metadata.id);
    if (rebuilt_cycles == nullptr) {
        return cycle_topology_error("Directed rebuild omitted its owner vertex");
    }
    const bool closed = std::all_of(rebuilt_cycles->begin(), rebuilt_cycles->end(),
                                    [](const vdc::cycles::Cycle &cycle) {
                                        return cycle.closure == vdc::cycles::CycleClosure::Closed;
                                    });
    return closed;
}

EdgeMatchingStateMap compute_centroid_pairing_states(const Delaunay &dt,
                                                     const vdc::ScalarGrid &grid, float isovalue,
                                                     PairingDeciderStats *stats) {
    EdgeMatchingStateMap states;
    PairingDeciderStats local_stats;

    const std::vector<Cell_handle> cell_by_index = vdc::delaunay::build_cell_index(dt);

    for (auto eit = dt.finite_edges_begin(); eit != dt.finite_edges_end(); ++eit) {
        const Edge &e = *eit;
        Vertex_handle a = e.first->vertex(e.second);
        Vertex_handle b = e.first->vertex(e.third);
        if (dt.is_infinite(a) || dt.is_infinite(b))
            continue;
        if (a->info().is_dummy() || b->info().is_dummy())
            continue;
        if (!a->info().active || !b->info().active)
            continue;
        if (!edge_has_at_least_n_valid_isosurface_facets(dt, e, cell_by_index, 4))
            continue;

        local_stats.ambiguous_edges++;

        // Centroid of the dual Voronoi polygon = mean of the circumcenters of the
        // finite cells ringing the edge.
        Delaunay::Cell_circulator cc_start = dt.incident_cells(e);
        Delaunay::Cell_circulator cc = cc_start;
        double cx = 0.0, cy = 0.0, cz = 0.0;
        int ring_size = 0;
        bool has_infinite = false;
        do {
            if (dt.is_infinite(cc)) {
                has_infinite = true;
                break;
            }
            const Point &c = cc->info().circumcenter_point();
            cx += c.x();
            cy += c.y();
            cz += c.z();
            ring_size++;
            ++cc;
        } while (cc != cc_start);

        if (has_infinite || ring_size == 0) {
            local_stats.skipped++;
            continue;
        }

        const Point centroid(cx / ring_size, cy / ring_size, cz / ring_size);

        // Circumcenters (and hence the centroid) can lie outside the grid near the
        // boundary; the field is undefined there, so keep the default pairing.
        if (centroid.x() < 0.0 || centroid.x() > grid_index_max(grid, 0) || centroid.y() < 0.0 ||
            centroid.y() > grid_index_max(grid, 1) || centroid.z() < 0.0 ||
            centroid.z() > grid_index_max(grid, 2)) {
            local_stats.skipped++;
            continue;
        }

        const float value = trilinear_interpolate(centroid, grid);
        if (value < isovalue) {
            // Negative interior: the negative region crosses the polygon, so keep
            // negatives connected and separate the positive regions instead.
            EdgeKey ekey = EdgeKey::FromVertexIndices(a->info().metadata.id.legacy_value(),
                                                      b->info().metadata.id.legacy_value());
            EdgeMatchingState state;
            state.method = BIPOLAR_MATCH_METHOD::SEP_POS;
            states.emplace(ekey, state);
            local_stats.sep_pos_decisions++;
        }
        // value >= isovalue: SEP_NEG, which is the implicit default; store nothing.
    }

    if (stats != nullptr) {
        *stats = local_stats;
    }
    return states;
}

//! @brief Cycle index of facet (cell_index, facet_index) at vertex x.
static int cycle_index_at_vertex(const vdc::cycles::CycleTopology &topology, Vertex_handle x,
                                 Cell_handle cell, int facet_index) {
    const int local_vertex = find_vertex_index_in_cell(cell, x);
    if (local_vertex < 0 || facet_index < 0 || facet_index >= 4) {
        return -1;
    }
    const int slot = (local_vertex - ((facet_index + 1) % 4) + 4) % 4;
    if (slot < 0 || slot >= 3) {
        return -1;
    }
    const auto *assignment = topology.assignment(vdc::cycles::FacetVertexKey{
        vdc::cycles::FacetKey{cell->info().metadata.id, static_cast<std::uint8_t>(facet_index)},
        static_cast<std::uint8_t>(slot)});
    if (assignment == nullptr || assignment->owner != x->info().metadata.id ||
        topology.cycle(assignment->owner, assignment->cycle) == nullptr) {
        return -1;
    }
    return assignment->cycle.legacy_value();
}

struct CyclePairConflictScan {
    std::vector<Edge> edges;
    std::vector<Vertex_handle> vertices;
};

static CyclePairConflictScan
find_cycle_pair_conflicts(const Delaunay &dt, const std::vector<Edge> &ambiguous_edges,
                          const std::vector<Cell_handle> &cell_by_index,
                          const EdgeMatchingStateMap &edge_matching_states,
                          const vdc::cycles::CycleTopology &topology) {
    CyclePairConflictScan scan;
    for (const Edge &edge : ambiguous_edges) {
        Vertex_handle first_owner = edge.first->vertex(edge.second);
        Vertex_handle second_owner = edge.first->vertex(edge.third);
        if (dt.is_infinite(first_owner) || dt.is_infinite(second_owner) ||
            first_owner->info().is_dummy() || second_owner->info().is_dummy() ||
            !first_owner->info().active || !second_owner->info().active) {
            continue;
        }

        const EdgeKey edge_key =
            EdgeKey::FromVertexIndices(first_owner->info().metadata.id.legacy_value(),
                                       second_owner->info().metadata.id.legacy_value());
        const auto state = edge_matching_states.find(edge_key);
        if (state != edge_matching_states.end() && state->second.flipped) {
            continue;
        }

        const BIPOLAR_MATCH_METHOD method = state == edge_matching_states.end()
                                                ? BIPOLAR_MATCH_METHOD::SEP_NEG
                                                : state->second.method;
        const auto pairs = compute_edge_bipolar_matching(dt, edge, method, cell_by_index);
        if (pairs.size() < 2U) {
            continue;
        }

        if (first_owner->info().metadata.id.value > second_owner->info().metadata.id.value) {
            std::swap(first_owner, second_owner);
        }
        const auto cycle_on_facet = [&](Vertex_handle owner, const FacetKey &facet) {
            Cell_handle cell = lookup_cell(cell_by_index, facet.cell_index);
            return cell == Cell_handle()
                       ? -1
                       : cycle_index_at_vertex(topology, owner, cell, facet.facet_index);
        };

        bool duplicate = false;
        std::vector<std::pair<int, int>> seen_cycle_pairs;
        seen_cycle_pairs.reserve(pairs.size());
        for (const auto &[first_facet, second_facet] : pairs) {
            int first_cycle = cycle_on_facet(first_owner, first_facet);
            int second_cycle = cycle_on_facet(second_owner, first_facet);
            if (first_cycle < 0 || second_cycle < 0) {
                first_cycle = cycle_on_facet(first_owner, second_facet);
                second_cycle = cycle_on_facet(second_owner, second_facet);
            }
            if (first_cycle < 0 || second_cycle < 0) {
                continue;
            }

            const std::pair<int, int> cycle_pair{first_cycle, second_cycle};
            if (std::find(seen_cycle_pairs.begin(), seen_cycle_pairs.end(), cycle_pair) !=
                seen_cycle_pairs.end()) {
                duplicate = true;
                break;
            }
            seen_cycle_pairs.push_back(cycle_pair);
        }
        if (duplicate) {
            scan.edges.push_back(edge);
            scan.vertices.push_back(first_owner);
            scan.vertices.push_back(second_owner);
        }
    }
    return scan;
}

//! @brief True iff every cycle at u forms a single mesh-connected fan.
/*!
 * Two facets of a cycle at u share an output-mesh edge iff they share another
 * Delaunay vertex x and are assigned the same cycle at x. A cycle whose facets
 * split into several mesh-connected components produces a non-manifold output
 * vertex (disjoint closed fans meeting at one vertex) even though the
 * per-vertex adjacency is a single closed loop. Requires the per-facet cycle
 * indices of all neighbors to be up to date.
 */
static bool vertex_mesh_links_connected(Vertex_handle u,
                                        const std::vector<Cell_handle> &cell_by_index,
                                        const vdc::cycles::CycleTopology &topology) {
    const auto *cycles = topology.cycles(u->info().metadata.id);
    if (cycles == nullptr) {
        return false;
    }
    for (const vdc::cycles::Cycle &cycle : *cycles) {
        const std::size_t n = cycle.facets.size();
        if (n < 2U)
            continue;

        std::vector<std::size_t> parent(n);
        for (std::size_t i = 0; i < n; ++i)
            parent[i] = i;
        auto find = [&parent](std::size_t a) {
            while (parent[a] != a) {
                parent[a] = parent[parent[a]];
                a = parent[a];
            }
            return a;
        };

        // Union facets that share a mesh vertex (neighbor delv, cycle-at-delv).
        std::unordered_map<vdc::cycles::CycleAssignment, std::size_t,
                           vdc::cycles::CycleAssignmentHash>
            key_to_facet;
        for (std::size_t i = 0; i < n; ++i) {
            const vdc::cycles::FacetKey facet = cycle.facets[i];
            Cell_handle cell = lookup_cell(cell_by_index, facet.cell.legacy_value());
            if (cell == Cell_handle())
                return false;
            const int facet_index = static_cast<int>(facet.facet_index);
            for (int j = 0; j < 4; ++j) {
                if (j == facet_index)
                    continue;
                Vertex_handle x = cell->vertex(j);
                if (x == u)
                    continue;
                const int cx = cycle_index_at_vertex(topology, x, cell, facet_index);
                if (cx < 0)
                    continue;
                const vdc::cycles::CycleAssignment key{
                    x->info().metadata.id, vdc::cycles::CycleId{static_cast<std::size_t>(cx)}};
                auto it = key_to_facet.find(key);
                if (it == key_to_facet.end()) {
                    key_to_facet.emplace(key, i);
                } else {
                    parent[find(it->second)] = find(i);
                }
            }
        }

        const std::size_t root = find(0U);
        for (std::size_t i = 1U; i < n; ++i) {
            if (find(i) != root) {
                return false;
            }
        }
    }
    return true;
}

vdc::Result<ModifyCyclesResult>
modify_cycles_pass(Delaunay &dt, vdc::cycles::CycleTopology &topology,
                   const EdgeMatchingStateMap *initial_states, const CycleRepairOptions &options,
                   vdc::DiagnosticSink *debug_sink, vdc::DiagnosticSink *progress_sink) {
    ModifyCyclesResult result;
    const int maximum_recomputations =
        static_cast<int>(std::min(options.maximum_vertex_recomputations,
                                  static_cast<std::size_t>(std::numeric_limits<int>::max())));

    const std::vector<Cell_handle> cell_by_index = vdc::delaunay::build_cell_index(dt);

    // Store only edges whose matching has been modified; all other edges implicitly use SEP_NEG.
    // When a pairing decider provided initial methods, seed the map with them so
    // conflict detection and flips build on the same baseline as the initial cycles.
    std::unordered_map<EdgeKey, EdgeMatchingState, EdgeKeyHash> edge_matching_states;
    if (initial_states != nullptr) {
        edge_matching_states = *initial_states;
    }

    // Precompute ambiguous edges (>=4 incident valid isosurface facets) since only these can change
    // under flips.
    std::vector<Edge> ambiguous_edges;
    ambiguous_edges.reserve(1024);
    for (auto eit = dt.finite_edges_begin(); eit != dt.finite_edges_end(); ++eit) {
        const Edge &e = *eit;
        Vertex_handle a = e.first->vertex(e.second);
        Vertex_handle b = e.first->vertex(e.third);
        if (dt.is_infinite(a) || dt.is_infinite(b))
            continue;
        if (a->info().is_dummy() || b->info().is_dummy())
            continue;
        if (!a->info().active || !b->info().active)
            continue;
        if (!edge_has_at_least_n_valid_isosurface_facets(dt, e, cell_by_index, 4))
            continue;
        ambiguous_edges.push_back(e);
    }

    if (ambiguous_edges.empty()) {
        return result;
    }

    const auto rebuild_and_find_invalid = [&]() -> vdc::Result<std::vector<Vertex_handle>> {
        std::vector<Vertex_handle> invalid;
        for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end();
             ++vertex) {
            if (!vertex->info().active || vertex->info().is_dummy()) {
                continue;
            }
            auto recomputed = rebuild_repair_cycles_for_vertex(dt, vertex, cell_by_index,
                                                               edge_matching_states, topology);
            if (!recomputed) {
                return recomputed.error();
            }
            if (!recomputed.value()) {
                invalid.push_back(vertex);
            }
        }
        for (auto vertex = dt.finite_vertices_begin(); vertex != dt.finite_vertices_end();
             ++vertex) {
            if (!vertex->info().active || vertex->info().is_dummy()) {
                continue;
            }
            if (!vertex_mesh_links_connected(vertex, cell_by_index, topology)) {
                invalid.push_back(vertex);
            }
        }
        return invalid;
    };

    // Apply decider-provided initial methods through the recompute machinery,
    // with verify-and-revert. Two consistency requirements drive the design:
    // (1) mixed per-edge methods can leave a vertex with an open or branching
    // fan (validated per vertex: closed fans only); (2) the slot/chain-based
    // initial construction and this DFS-based recompute can group unmatched
    // facets differently, so once any per-edge method differs from the uniform
    // convention, ALL active vertices are rebuilt here — one grouping authority
    // — otherwise a fan can silently split across an initial/recomputed vertex
    // pair (observed as non-manifold vertices on single-cycle fans). Seeds
    // touching invalid vertices are reverted until every fan closes, keeping
    // the maximal safe subset of the decider's decisions.
    std::vector<Vertex_handle> decider_invalid;
    if (initial_states != nullptr && !initial_states->empty()) {
        bool seed_state_valid = false;
        auto revert_seeds_at = [&](Vertex_handle vh) -> size_t {
            size_t reverted = 0;
            std::vector<Edge> vertex_edges;
            dt.incident_edges(vh, std::back_inserter(vertex_edges));
            for (const Edge &e : vertex_edges) {
                Vertex_handle a = e.first->vertex(e.second);
                Vertex_handle b = e.first->vertex(e.third);
                if (dt.is_infinite(a) || dt.is_infinite(b))
                    continue;
                EdgeKey ekey = EdgeKey::FromVertexIndices(a->info().metadata.id.legacy_value(),
                                                          b->info().metadata.id.legacy_value());
                if (initial_states->find(ekey) == initial_states->end())
                    continue;
                if (edge_matching_states.erase(ekey) > 0) {
                    reverted++;
                }
            }
            return reverted;
        };

        for (std::size_t pass = 0; pass < options.maximum_seed_passes; ++pass) {
            // Phase 1: rebuild every active vertex so all per-facet cycle
            // indices are fresh; collect open/branching fans.
            auto validation = rebuild_and_find_invalid();
            if (!validation) {
                return validation.error();
            }
            decider_invalid = std::move(validation).value();
            if (decider_invalid.empty()) {
                seed_state_valid = true;
                break;
            }

            // Revert seeds at invalid vertices; if none are incident, widen to
            // their Delaunay neighbors (pocket-type defects involve edges of a
            // cell not all incident on the defective vertex).
            size_t reverted_this_pass = 0;
            for (Vertex_handle vh : decider_invalid) {
                reverted_this_pass += revert_seeds_at(vh);
            }
            if (reverted_this_pass == 0) {
                for (Vertex_handle vh : decider_invalid) {
                    std::vector<Vertex_handle> neighbors;
                    dt.finite_adjacent_vertices(vh, std::back_inserter(neighbors));
                    for (Vertex_handle nb : neighbors) {
                        if (nb->info().is_dummy())
                            continue;
                        reverted_this_pass += revert_seeds_at(nb);
                    }
                }
            }
            result.seeds_reverted += static_cast<int>(reverted_this_pass);

            // No seed left to blame but a vertex is still bad: stop (defensive;
            // the uniform-convention baseline is valid everywhere).
            if (reverted_this_pass == 0) {
                break;
            }
        }
        if (!seed_state_valid) {
            // A pass can end immediately after reverting seeds. Rebuild once
            // from the resulting state so topology and matching never diverge.
            auto final_seed_validation = rebuild_and_find_invalid();
            if (!final_seed_validation) {
                return final_seed_validation.error();
            }
            decider_invalid = std::move(final_seed_validation).value();
        }
    }

    std::vector<Vertex_handle> dirty_vertices;
    dirty_vertices.reserve(1024);
    std::unordered_map<vdc::delaunay::VertexId, Vertex_handle,
                       vdc::cycles::StrongIdHash<vdc::delaunay::VertexId>>
        repair_touched_vertices;

    // With decider seeds, conflict repair and seed validation interact: fixing
    // duplicate-pair conflicts can break fans near seeds, and reverting seeds
    // can reintroduce conflicts. Alternate the two until both are satisfied.
    const bool decider_active = (initial_states != nullptr && !initial_states->empty());
    const std::size_t maximum_rounds = decider_active ? options.maximum_rounds : 1U;
    for (std::size_t round = 0; round < maximum_rounds; ++round) {
        result.rounds = round + 1U;

        // Iterate until no conflicts or max iterations.
        for (int iter = 0; iter < maximum_recomputations; ++iter) {
            result.iterations = iter + 1;
            CyclePairConflictScan conflicts = find_cycle_pair_conflicts(
                dt, ambiguous_edges, cell_by_index, edge_matching_states, topology);
            result.problematic_edges = static_cast<int>(conflicts.edges.size());
            if (conflicts.edges.empty()) {
                break;
            }

            dirty_vertices = std::move(conflicts.vertices);
            for (const Edge &edge : conflicts.edges) {
                Vertex_handle first = edge.first->vertex(edge.second);
                Vertex_handle second = edge.first->vertex(edge.third);
                const EdgeKey edge_key =
                    EdgeKey::FromVertexIndices(first->info().metadata.id.legacy_value(),
                                               second->info().metadata.id.legacy_value());
                EdgeMatchingState &state = edge_matching_states[edge_key];
                flip_edge_matching(state);
                ++result.total_flips;
            }

            std::sort(dirty_vertices.begin(), dirty_vertices.end(),
                      [](Vertex_handle lhs, Vertex_handle rhs) {
                          return lhs->info().metadata.id.legacy_value() <
                                 rhs->info().metadata.id.legacy_value();
                      });
            dirty_vertices.erase(std::unique(dirty_vertices.begin(), dirty_vertices.end(),
                                             [](Vertex_handle lhs, Vertex_handle rhs) {
                                                 return lhs->info().metadata.id.legacy_value() ==
                                                        rhs->info().metadata.id.legacy_value();
                                             }),
                                 dirty_vertices.end());

            for (Vertex_handle vh : dirty_vertices) {
                auto recomputed = rebuild_repair_cycles_for_vertex(dt, vh, cell_by_index,
                                                                   edge_matching_states, topology);
                if (!recomputed) {
                    return recomputed.error();
                }
                repair_touched_vertices[vh->info().metadata.id] = vh;
            }

            // Reset flipped flags for next iteration.
            for (auto &[key, state] : edge_matching_states) {
                (void)key;
                state.flipped = false;
            }
        }

        // Post-conflict validation for decider seeds: conflict-driven flips may
        // break fans near seeds. Revert those seeds and repeat from that state.
        if (!decider_active) {
            break;
        }
        {
            auto revert_seeds_near = [&](Vertex_handle vh) -> size_t {
                size_t reverted = 0;
                std::vector<Edge> vertex_edges;
                dt.incident_edges(vh, std::back_inserter(vertex_edges));
                for (const Edge &edge : vertex_edges) {
                    Vertex_handle first = edge.first->vertex(edge.second);
                    Vertex_handle second = edge.first->vertex(edge.third);
                    if (dt.is_infinite(first) || dt.is_infinite(second)) {
                        continue;
                    }
                    const EdgeKey edge_key =
                        EdgeKey::FromVertexIndices(first->info().metadata.id.legacy_value(),
                                                   second->info().metadata.id.legacy_value());
                    if (initial_states->find(edge_key) == initial_states->end()) {
                        continue;
                    }
                    if (edge_matching_states.erase(edge_key) > 0U) {
                        ++reverted;
                    }
                }
                return reverted;
            };

            auto validation = rebuild_and_find_invalid();
            if (!validation) {
                return validation.error();
            }
            decider_invalid = std::move(validation).value();
            if (decider_invalid.empty()) {
                break;
            }

            size_t reverted_this_round = 0;
            for (Vertex_handle vh : decider_invalid) {
                reverted_this_round += revert_seeds_near(vh);
            }
            if (reverted_this_round == 0U) {
                for (Vertex_handle vh : decider_invalid) {
                    std::vector<Vertex_handle> neighbors;
                    dt.finite_adjacent_vertices(vh, std::back_inserter(neighbors));
                    for (Vertex_handle neighbor : neighbors) {
                        if (!neighbor->info().is_dummy()) {
                            reverted_this_round += revert_seeds_near(neighbor);
                        }
                    }
                }
            }
            result.seeds_reverted += static_cast<int>(reverted_this_round);
            if (reverted_this_round == 0U) {
                break;
            }

            auto reduced_validation = rebuild_and_find_invalid();
            if (!reduced_validation) {
                return reduced_validation.error();
            }
            decider_invalid = std::move(reduced_validation).value();
        }
    } // outer conflict/validation rounds

    const CyclePairConflictScan final_conflicts = find_cycle_pair_conflicts(
        dt, ambiguous_edges, cell_by_index, edge_matching_states, topology);
    std::vector<Vertex_handle> repair_invalid;
    for (const auto &[vertex_id, vertex] : repair_touched_vertices) {
        const auto *cycles = topology.cycles(vertex_id);
        const bool closed =
            cycles != nullptr &&
            std::all_of(cycles->begin(), cycles->end(), [](const vdc::cycles::Cycle &cycle) {
                return cycle.closure == vdc::cycles::CycleClosure::Closed;
            });
        if (!closed || !vertex_mesh_links_connected(vertex, cell_by_index, topology)) {
            repair_invalid.push_back(vertex);
        }
    }
    result.problematic_edges = static_cast<int>(final_conflicts.edges.size());
    result.converged = final_conflicts.edges.empty() && repair_invalid.empty() &&
                       (!decider_active || decider_invalid.empty());
    for (Vertex_handle vertex : final_conflicts.vertices) {
        result.unresolved_vertices.push_back(vertex->info().metadata.id);
    }
    if (decider_active) {
        for (Vertex_handle vertex : decider_invalid) {
            result.unresolved_vertices.push_back(vertex->info().metadata.id);
        }
    }
    for (Vertex_handle vertex : repair_invalid) {
        result.unresolved_vertices.push_back(vertex->info().metadata.id);
    }

    if (initial_states != nullptr) {
        result.seeds_kept = static_cast<int>(initial_states->size()) - result.seeds_reverted;
    }
    std::sort(result.unresolved_vertices.begin(), result.unresolved_vertices.end());
    result.unresolved_vertices.erase(
        std::unique(result.unresolved_vertices.begin(), result.unresolved_vertices.end()),
        result.unresolved_vertices.end());

    if (result.total_flips > 0) {
        vdc::debug::emit_progress(progress_sink, [&](std::ostream &message) {
            message << "  ModCyc: " << result.total_flips << " edge flips (" << result.iterations
                    << " iterations)";
        });
    }

    vdc::debug::emit_debug(debug_sink, [&](std::ostream &message) {
        message << "[CYC-MOD] mod_cyc: flips=" << result.total_flips
                << ", iterations=" << result.iterations;
    });

    return result;
}

} // namespace vdc
