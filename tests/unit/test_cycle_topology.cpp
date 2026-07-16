#include "cycles/cycle_topology.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cstdint>
#include <vector>

namespace {

using vdc::cycles::CellId;
using vdc::cycles::CycleAssignment;
using vdc::cycles::CycleClosure;
using vdc::cycles::CycleId;
using vdc::cycles::CycleTopology;
using vdc::cycles::FacetKey;
using vdc::cycles::FacetVertexKey;
using vdc::cycles::OrderedFacetLink;
using vdc::cycles::VertexCycleInput;
using vdc::cycles::VertexId;

FacetKey facet(std::size_t cell, std::uint8_t facet_index = 0)
{
    return FacetKey{CellId{cell}, facet_index};
}

FacetVertexKey facet_vertex(
    std::size_t cell, std::uint8_t slot = 0, std::uint8_t facet_index = 0)
{
    return FacetVertexKey{facet(cell, facet_index), slot};
}

OrderedFacetLink link(FacetKey from, FacetKey to, std::size_t rank = 0)
{
    return OrderedFacetLink{from, to, rank};
}

VertexCycleInput closed_triangle(std::size_t owner = 7, std::size_t first_cell = 10)
{
    const FacetKey a = facet(first_cell);
    const FacetKey b = facet(first_cell + 1);
    const FacetKey c = facet(first_cell + 2);
    return VertexCycleInput{
        VertexId{owner},
        {{a, 0}, {b, 1}, {c, 2}},
        {link(a, b), link(b, c), link(c, a)}};
}

template <typename T>
void check_invalid(const vdc::Result<T>& result)
{
    REQUIRE_FALSE(result);
    CHECK(result.error().code == vdc::ErrorCode::InvalidCycleTopology);
}

const std::vector<vdc::cycles::Cycle>& owner_cycles(
    const CycleTopology& topology, VertexId owner)
{
    const auto* cycles = topology.cycles(owner);
    REQUIRE(cycles != nullptr);
    return *cycles;
}

} // namespace

TEST_CASE("closed directed walk preserves order and creates owner-local assignments")
{
    const auto result = vdc::cycles::build_cycle_topology({closed_triangle()});
    REQUIRE(result);

    const CycleTopology& topology = result.value();
    const auto& cycles = owner_cycles(topology, VertexId{7});
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].id == CycleId{0});
    CHECK(cycles[0].owner == VertexId{7});
    CHECK(cycles[0].closure == CycleClosure::Closed);
    CHECK(cycles[0].facets ==
          std::vector<FacetKey>{facet(10), facet(11), facet(12)});

    for (FacetVertexKey key : closed_triangle().facets) {
        const CycleAssignment* assignment = topology.assignment(key);
        REQUIRE(assignment != nullptr);
        CHECK(assignment->owner == VertexId{7});
        CHECK(assignment->cycle == CycleId{0});
    }
    CHECK(topology.cycle(VertexId{7}, CycleId{0}) != nullptr);
    CHECK(topology.cycle(VertexId{8}, CycleId{0}) == nullptr);
    CHECK(topology.cycle(VertexId{7}, CycleId{1}) == nullptr);
    CHECK(topology.containing_cycle(VertexId{7}, facet(11)) == &cycles[0]);
    CHECK(topology.containing_cycle(VertexId{7}, facet(99)) == nullptr);
    CHECK(topology.containing_cycle(VertexId{8}, facet(11)) == nullptr);
    CHECK(vdc::cycles::validate_cycle_topology(topology));
    CHECK(vdc::cycles::require_closed_topology(topology));
}

TEST_CASE("open directed walk is retained with complete assignments")
{
    VertexCycleInput input = closed_triangle();
    input.ordered_links.pop_back();

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const CycleTopology& topology = result.value();
    const auto& cycles = owner_cycles(topology, input.owner);
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].closure == CycleClosure::Open);
    CHECK(cycles[0].facets ==
          std::vector<FacetKey>{facet(10), facet(11), facet(12)});
    for (FacetVertexKey key : input.facets) {
        REQUIRE(topology.assignment(key) != nullptr);
    }
    CHECK(vdc::cycles::validate_cycle_topology(topology));
    check_invalid(vdc::cycles::require_closed_topology(topology));
}

TEST_CASE("branch metadata follows the lowest-rank successor and covers outer seeds")
{
    const FacetKey a = facet(20);
    const FacetKey b = facet(21);
    const FacetKey c = facet(22);
    const VertexCycleInput input{
        VertexId{3},
        {{a, 0}, {b, 1}, {c, 2}},
        {link(a, c, 8), link(c, c), link(a, b, 1), link(b, a)}};

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const CycleTopology& topology = result.value();
    const auto& cycles = owner_cycles(topology, input.owner);
    REQUIRE(cycles.size() == 2);
    CHECK(cycles[0].id == CycleId{0});
    CHECK(cycles[0].facets == std::vector<FacetKey>{a, b});
    CHECK(cycles[0].closure == CycleClosure::Branched);
    CHECK(cycles[1].id == CycleId{1});
    CHECK(cycles[1].facets == std::vector<FacetKey>{c});
    CHECK(cycles[1].closure == CycleClosure::Branched);
    REQUIRE(topology.assignment(input.facets[0]) != nullptr);
    REQUIRE(topology.assignment(input.facets[1]) != nullptr);
    REQUIRE(topology.assignment(input.facets[2]) != nullptr);
    CHECK(topology.assignment(input.facets[0])->cycle == CycleId{0});
    CHECK(topology.assignment(input.facets[1])->cycle == CycleId{0});
    CHECK(topology.assignment(input.facets[2])->cycle == CycleId{1});
    CHECK(vdc::cycles::validate_cycle_topology(topology));
    check_invalid(vdc::cycles::require_closed_topology(topology));
}

TEST_CASE("walks entering an already-assigned merge remain branched")
{
    const FacetKey target = facet(25);
    const FacetKey first = facet(26);
    const FacetKey second = facet(27);
    const VertexCycleInput input{
        VertexId{13},
        {{target, 0}, {first, 1}, {second, 2}},
        {link(target, target), link(first, target), link(second, target)}};

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const auto& cycles = owner_cycles(result.value(), input.owner);
    REQUIRE(cycles.size() == 3);
    CHECK(cycles[0].facets == std::vector<FacetKey>{target});
    CHECK(cycles[1].facets == std::vector<FacetKey>{first});
    CHECK(cycles[2].facets == std::vector<FacetKey>{second});
    CHECK(cycles[0].closure == CycleClosure::Branched);
    CHECK(cycles[1].closure == CycleClosure::Branched);
    CHECK(cycles[2].closure == CycleClosure::Branched);
}

TEST_CASE("singleton self-link is a closed compatibility cycle")
{
    const FacetKey only = facet(30);
    const VertexCycleInput input{VertexId{4}, {{only, 0}}, {link(only, only)}};

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const auto& cycles = owner_cycles(result.value(), input.owner);
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].facets == std::vector<FacetKey>{only});
    CHECK(cycles[0].closure == CycleClosure::Closed);
    CHECK(vdc::cycles::require_closed_topology(result.value()));
}

TEST_CASE("two-facet directed loop is a closed compatibility cycle")
{
    const FacetKey first = facet(40);
    const FacetKey second = facet(41);
    const VertexCycleInput input{
        VertexId{5}, {{first, 0}, {second, 1}}, {link(first, second), link(second, first)}};

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const auto& cycles = owner_cycles(result.value(), input.owner);
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].facets == std::vector<FacetKey>{first, second});
    CHECK(cycles[0].closure == CycleClosure::Closed);
}

TEST_CASE("disconnected walks use incident-facet seed order for owner-local IDs")
{
    const FacetKey a = facet(50);
    const FacetKey b = facet(51);
    const FacetKey c = facet(52);
    const FacetKey d = facet(60);
    const FacetKey e = facet(61);
    const FacetKey f = facet(62);
    const VertexCycleInput input{
        VertexId{9},
        {{d, 0}, {a, 0}, {e, 1}, {b, 1}, {f, 2}, {c, 2}},
        {link(e, f), link(c, a), link(d, e), link(b, c), link(f, d), link(a, b)}};

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const auto& cycles = owner_cycles(result.value(), input.owner);
    REQUIRE(cycles.size() == 2);
    CHECK(cycles[0].id == CycleId{0});
    CHECK(cycles[0].facets == std::vector<FacetKey>{d, e, f});
    CHECK(cycles[0].closure == CycleClosure::Closed);
    CHECK(cycles[1].id == CycleId{1});
    CHECK(cycles[1].facets == std::vector<FacetKey>{a, b, c});
    CHECK(cycles[1].closure == CycleClosure::Closed);
}

TEST_CASE("malformed IDs references facets and exact duplicate links are errors")
{
    VertexCycleInput invalid_owner = closed_triangle();
    invalid_owner.owner = VertexId{};
    check_invalid(vdc::cycles::build_cycle_topology({invalid_owner}));

    VertexCycleInput duplicate_facet = closed_triangle();
    duplicate_facet.facets.push_back(facet_vertex(10, 1));
    check_invalid(vdc::cycles::build_cycle_topology({duplicate_facet}));

    VertexCycleInput invalid_cell = closed_triangle();
    invalid_cell.facets[0].facet.cell = CellId{};
    check_invalid(vdc::cycles::build_cycle_topology({invalid_cell}));

    VertexCycleInput invalid_facet = closed_triangle();
    invalid_facet.facets[0].facet.facet_index = 4;
    check_invalid(vdc::cycles::build_cycle_topology({invalid_facet}));

    VertexCycleInput invalid_slot = closed_triangle();
    invalid_slot.facets[0].vertex_slot = 3;
    check_invalid(vdc::cycles::build_cycle_topology({invalid_slot}));

    VertexCycleInput invalid_link = closed_triangle();
    invalid_link.ordered_links[0].from.cell = CellId{};
    check_invalid(vdc::cycles::build_cycle_topology({invalid_link}));

    VertexCycleInput unknown_link = closed_triangle();
    unknown_link.ordered_links[0].to = facet(999);
    check_invalid(vdc::cycles::build_cycle_topology({unknown_link}));

    VertexCycleInput duplicate_link = closed_triangle();
    duplicate_link.ordered_links.push_back(duplicate_link.ordered_links.front());
    check_invalid(vdc::cycles::build_cycle_topology({duplicate_link}));

    const FacetKey missing = facet(1000);
    check_invalid(vdc::cycles::build_cycle_topology(
        {VertexCycleInput{VertexId{2}, {}, {link(missing, missing)}}}));

    check_invalid(vdc::cycles::build_cycle_topology(
        {closed_triangle(12, 70), closed_triangle(12, 80)}));
}

TEST_CASE("different ranks on the same link are allowed and marked branched")
{
    VertexCycleInput input = closed_triangle();
    input.ordered_links.push_back(link(facet(10), facet(11), 3));

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const auto& cycles = owner_cycles(result.value(), input.owner);
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].closure == CycleClosure::Branched);
}

TEST_CASE("ranked directed construction is deterministic without sorting incident facets")
{
    const FacetKey a = facet(90);
    const FacetKey b = facet(91);
    const FacetKey c = facet(92);
    const VertexCycleInput first{
        VertexId{11},
        {{c, 2}, {a, 0}, {b, 1}},
        {link(a, c, 9), link(b, c), link(c, a), link(a, b, 1)}};
    VertexCycleInput second = first;
    std::reverse(second.ordered_links.begin(), second.ordered_links.end());

    const auto first_result = vdc::cycles::build_cycle_topology({first});
    const auto second_result = vdc::cycles::build_cycle_topology({second});
    REQUIRE(first_result);
    REQUIRE(second_result);
    const auto& first_cycles = owner_cycles(first_result.value(), first.owner);
    const auto& second_cycles = owner_cycles(second_result.value(), second.owner);
    CHECK(first_cycles == second_cycles);
    CHECK(first_result.value().facet_assignments ==
          second_result.value().facet_assignments);
    REQUIRE(first_cycles.size() == 1);
    CHECK(first_cycles[0].facets == std::vector<FacetKey>{c, a, b});
    CHECK(first_cycles[0].closure == CycleClosure::Branched);
}

TEST_CASE("large owner fan preserves incident order and complete assignments") {
    constexpr std::size_t kFacetCount = 128;
    VertexCycleInput input;
    input.owner = VertexId{18};
    input.facets.reserve(kFacetCount);
    input.ordered_links.reserve(kFacetCount);
    std::vector<FacetKey> expected;
    expected.reserve(kFacetCount);

    for (std::size_t index = 0; index < kFacetCount; ++index) {
        const FacetKey current = facet(1000 + (index * 37U) % kFacetCount);
        input.facets.push_back(FacetVertexKey{current, static_cast<std::uint8_t>(index % 3U)});
        expected.push_back(current);
    }
    for (std::size_t index = 0; index < kFacetCount; ++index) {
        input.ordered_links.push_back(
            link(expected[index], expected[(index + 1U) % kFacetCount], kFacetCount - index));
    }

    const auto result = vdc::cycles::build_cycle_topology({input});
    REQUIRE(result);
    const CycleTopology &topology = result.value();
    const auto &cycles = owner_cycles(topology, input.owner);
    REQUIRE(cycles.size() == 1);
    CHECK(cycles[0].facets == expected);
    CHECK(cycles[0].closure == CycleClosure::Closed);
    for (FacetVertexKey key : input.facets) {
        const CycleAssignment *assignment = topology.assignment(key);
        REQUIRE(assignment != nullptr);
        CHECK(assignment->owner == input.owner);
        CHECK(assignment->cycle == CycleId{0});
    }
    CHECK(vdc::cycles::validate_cycle_topology(topology));
}

TEST_CASE("equal-rank successors use their stable input order")
{
    const FacetKey a = facet(95);
    const FacetKey b = facet(96);
    const FacetKey c = facet(97);
    const VertexCycleInput input{
        VertexId{14},
        {{a, 0}, {b, 1}, {c, 2}},
        {link(a, b, 2), link(a, c, 2), link(b, a), link(c, c)}};

    auto built = vdc::cycles::build_cycle_topology({input});
    REQUIRE(built);
    const auto& cycles = owner_cycles(built.value(), input.owner);
    REQUIRE(cycles.size() == 2);
    CHECK(cycles[0].facets == std::vector<FacetKey>{a, b});
    CHECK(cycles[0].closure == CycleClosure::Branched);
    CHECK(cycles[1].facets == std::vector<FacetKey>{c});
    CHECK(cycles[1].closure == CycleClosure::Branched);
}

TEST_CASE("legacy seed order splits a backwards open chain deterministically")
{
    const FacetKey a = facet(98);
    const FacetKey b = facet(99);
    const FacetKey c = facet(100);
    const VertexCycleInput input{
        VertexId{15},
        {{a, 0}, {b, 1}, {c, 2}},
        {link(c, a), link(a, b)}};

    auto built = vdc::cycles::build_cycle_topology({input});
    REQUIRE(built);
    const auto& cycles = owner_cycles(built.value(), input.owner);
    REQUIRE(cycles.size() == 2);
    CHECK(cycles[0].facets == std::vector<FacetKey>{a, b});
    CHECK(cycles[0].closure == CycleClosure::Open);
    CHECK(cycles[1].facets == std::vector<FacetKey>{c});
    CHECK(cycles[1].closure == CycleClosure::Open);
}

TEST_CASE("topology validation enforces IDs uniqueness coverage and closure enum validity")
{
    auto built = vdc::cycles::build_cycle_topology({closed_triangle()});
    REQUIRE(built);

    CycleTopology missing = built.value();
    missing.facet_assignments.erase(closed_triangle().facets.front());
    check_invalid(vdc::cycles::validate_cycle_topology(missing));

    CycleTopology invalid_slot = built.value();
    const CycleAssignment assignment =
        *invalid_slot.assignment(closed_triangle().facets.front());
    invalid_slot.facet_assignments.erase(closed_triangle().facets.front());
    invalid_slot.facet_assignments.emplace(facet_vertex(10, 3), assignment);
    check_invalid(vdc::cycles::validate_cycle_topology(invalid_slot));

    CycleTopology invalid_cycle = built.value();
    invalid_cycle.cycles_by_vertex.at(VertexId{7})[0].id = CycleId{4};
    check_invalid(vdc::cycles::validate_cycle_topology(invalid_cycle));

    CycleTopology invalid_assignment = built.value();
    invalid_assignment.facet_assignments.at(closed_triangle().facets.front()).cycle =
        CycleId{4};
    check_invalid(vdc::cycles::validate_cycle_topology(invalid_assignment));

    CycleTopology invalid_owner = built.value();
    invalid_owner.facet_assignments.at(closed_triangle().facets.front()).owner =
        VertexId{99};
    check_invalid(vdc::cycles::validate_cycle_topology(invalid_owner));

    CycleTopology invalid_closure = built.value();
    invalid_closure.cycles_by_vertex.at(VertexId{7})[0].closure =
        static_cast<CycleClosure>(255);
    check_invalid(vdc::cycles::validate_cycle_topology(invalid_closure));

    CycleTopology repeated_facet = built.value();
    repeated_facet.cycles_by_vertex.at(VertexId{7})[0].facets.push_back(facet(10));
    check_invalid(vdc::cycles::validate_cycle_topology(repeated_facet));
}

TEST_CASE("owner-local assignment IDs cannot be exchanged across facet slots")
{
    const FacetKey shared = facet(120);
    const FacetKey first_for_second_owner = facet(121);
    const VertexCycleInput first{
        VertexId{30}, {{shared, 0}}, {link(shared, shared)}};
    const VertexCycleInput second{
        VertexId{31},
        {{first_for_second_owner, 1}, {shared, 1}},
        {link(first_for_second_owner, first_for_second_owner),
         link(shared, shared)}};

    auto built = vdc::cycles::build_cycle_topology({first, second});
    REQUIRE(built);
    CycleTopology exchanged = built.value();
    std::swap(
        exchanged.facet_assignments.at(first.facets[0]).cycle,
        exchanged.facet_assignments.at(second.facets[1]).cycle);

    check_invalid(vdc::cycles::validate_cycle_topology(exchanged));
}

TEST_CASE("strict closure policy accepts closed topology and rejects open or branched topology")
{
    auto closed = vdc::cycles::build_cycle_topology({closed_triangle()});
    REQUIRE(closed);
    CHECK(vdc::cycles::require_closed_topology(closed.value()));

    VertexCycleInput open_input = closed_triangle(20, 100);
    open_input.ordered_links.pop_back();
    auto open = vdc::cycles::build_cycle_topology({open_input});
    REQUIRE(open);
    CHECK(vdc::cycles::validate_cycle_topology(open.value()));
    check_invalid(vdc::cycles::require_closed_topology(open.value()));

    VertexCycleInput branched_input = closed_triangle(21, 110);
    branched_input.ordered_links.push_back(link(facet(110), facet(112), 4));
    auto branched = vdc::cycles::build_cycle_topology({branched_input});
    REQUIRE(branched);
    CHECK(vdc::cycles::validate_cycle_topology(branched.value()));
    check_invalid(vdc::cycles::require_closed_topology(branched.value()));
}
