#include "cycles/cycle_resolution_types.h"

#include <catch2/catch_test_macros.hpp>

namespace {

using vdc::Point3d;
using vdc::cycles::CycleAssignment;
using vdc::cycles::CycleId;
using vdc::cycles::CycleIsovertexOptions;
using vdc::cycles::CyclePositions;
using vdc::cycles::VertexId;

} // namespace

TEST_CASE("cycle resolution defaults preserve strict legacy caps")
{
    const CycleIsovertexOptions options;

    CHECK(options.move_cap);
    CHECK(options.move_cap_strict);
    CHECK(options.maximum_pairwise_passes == 6);
    CHECK(options.maximum_stabilization_passes == 3);
}

TEST_CASE("cycle positions are keyed by owner and owner-local cycle")
{
    CyclePositions positions;
    const CycleAssignment first{VertexId{4}, CycleId{0}};
    const CycleAssignment second_owner{VertexId{5}, CycleId{0}};
    const CycleAssignment second_cycle{VertexId{4}, CycleId{1}};

    positions.by_cycle.emplace(first, Point3d{1.0, 2.0, 3.0});
    positions.by_cycle.emplace(second_owner, Point3d{4.0, 5.0, 6.0});
    positions.by_cycle.emplace(second_cycle, Point3d{7.0, 8.0, 9.0});

    REQUIRE(positions.find(first) != nullptr);
    CHECK(positions.find(first)->x == 1.0);
    CHECK(positions.find(second_owner)->y == 5.0);
    CHECK(positions.find(second_cycle)->z == 9.0);
    CHECK(positions.find(CycleAssignment{VertexId{4}, CycleId{2}}) == nullptr);

    const CyclePositions& const_positions = positions;
    REQUIRE(const_positions.find(first) != nullptr);
    CHECK(const_positions.find(first)->y == 2.0);
}
