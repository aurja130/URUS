// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Tip elevations, rodded fractions and flux weights of the rod banks (TM §8.1, §8.2; contract
// §6a). The reactor is 2 x 1 x 3 with one excluded position; two banks are at (0, 0) and (1, 0).

#include "nts/io/problem.hpp"
#include "nts/xs/control_rods.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <vector>

namespace nts::test {
namespace {

// Positions are layer-major: position = k * nx * ny + j * nx + i. Layers are 20, 30 and 20 cm,
// so the node edges are 0, 20, 50 and 70 cm. Position 3 (i = 1, layer 1) is excluded.
ReactorDescription make_reactor() {
    ReactorDescription reactor;
    reactor.width_x_cm = {10.0, 10.0};
    reactor.width_y_cm = {10.0};
    reactor.width_z_cm = {20.0, 30.0, 20.0};
    reactor.composition_map = {0, 0, 0, -1, 0, 1};
    reactor.node_positions = {0, 1, 2, 4, 5};
    reactor.position_nodes = {0, 1, 2, -1, 3, 4};
    return reactor;
}

// Bank A at (0, 0): tip at 20 cm at step 0, step 1.5 cm. Zone 0 (20 cm, tip) acts on input 0
// only; zone 1 (30 cm) does not act. Zone 0 has α = 0.6 in group 1 and 1 in group 2.
// Bank B at (1, 0): tip at 40 cm, step 1 cm. Zone 1 (10 cm) acts on input 1 only, with α = 0.6.
std::vector<RodBank> make_banks() {
    const RodBank bank_a{
        .name = "A",
        .assembly_positions = {std::array<std::size_t, 2>{0, 0}},
        .step_length_cm = 1.5,
        .tip_elevation_at_step_zero_cm = 20.0,
        .maximum_step = 200.0,
        .zone_length_cm = {20.0, 30.0},
        .rodded_composition = {{1, -1}, {-1, -1}},
        .flux_weighting_factor = {{0.6, 1.0}, {0.6, 0.6}},
    };
    const RodBank bank_b{
        .name = "B",
        .assembly_positions = {std::array<std::size_t, 2>{1, 0}},
        .step_length_cm = 1.0,
        .tip_elevation_at_step_zero_cm = 40.0,
        .maximum_step = 100.0,
        .zone_length_cm = {10.0, 10.0},
        .rodded_composition = {{-1, -1}, {-1, 0}},
        .flux_weighting_factor = {{1.0, 1.0}, {0.6, 0.6}},
    };
    return {bank_a, bank_b};
}

RodWeights weights_at(double steps_a, double steps_b) {
    const ReactorDescription reactor = make_reactor();
    const std::vector<RodBank> banks = make_banks();
    const std::vector<double> positions{steps_a, steps_b};
    return rod_weights(reactor, banks, positions);
}

TEST(ControlRodsTipElevation, FollowsTheStepsFromTheStepZeroTip) {
    // TM §8.1: z_tip = z_tip(0) + s Δz_step.
    const std::vector<RodBank> banks = make_banks();
    EXPECT_EQ(tip_elevation_cm(banks[0], 0.0), 20.0);
    EXPECT_EQ(tip_elevation_cm(banks[0], 10.0), 35.0);
    EXPECT_EQ(tip_elevation_cm(banks[0], 200.0), 320.0);
    EXPECT_EQ(tip_elevation_cm(banks[1], 0.0), 40.0);
}

TEST(ControlRodsRoddedFraction, MatchesTheOverlapOfNodeAndZone) {
    // TM Eq. (8.1): the overlap over the node height, with the zone clipped to the node.
    EXPECT_NEAR(rodded_fraction(20.0, 50.0, 35.0, 55.0), 0.5, 1e-15);
    EXPECT_NEAR(rodded_fraction(50.0, 70.0, 50.0, 60.0), 0.5, 1e-15);
    EXPECT_NEAR(rodded_fraction(50.0, 70.0, 55.0, 85.0), 0.75, 1e-15);
    EXPECT_NEAR(rodded_fraction(0.0, 20.0, -30.0, 10.0), 0.5, 1e-15);
}

TEST(ControlRodsRoddedFraction, IsExactlyZeroAndOneWhenTheZoneMissesOrCovers) {
    // ζ is exactly 0 for a zone above or below the node and exactly 1 for a covering zone.
    EXPECT_EQ(rodded_fraction(50.0, 70.0, 80.0, 90.0), 0.0);
    EXPECT_EQ(rodded_fraction(20.0, 50.0, 0.0, 100.0), 1.0);
    EXPECT_EQ(rodded_fraction(20.0, 50.0, 20.0, 50.0), 1.0);
}

TEST(ControlRodsNodes, LieInNodeOrderAndSkipExcludedPositions) {
    // At step 10 the tip of bank A is at 35 cm; bank B is at step 0. Nodes 0, 2, 3 are at bank A
    // positions (0, 0) and nodes 1, 4 at bank B positions (1, 0); the excluded position 3 has
    // no node.
    const RodWeights rods = weights_at(10.0, 0.0);
    ASSERT_EQ(rods.tip_elevation_cm.size(), 2U);
    EXPECT_EQ(rods.tip_elevation_cm[0], 35.0);
    EXPECT_EQ(rods.tip_elevation_cm[1], 40.0);
    ASSERT_EQ(rods.nodes.size(), 5U);
    const std::array<std::size_t, 5> node_index{0, 1, 2, 3, 4};
    const std::array<std::size_t, 5> bank_index{0, 1, 0, 0, 1};
    for (std::size_t n = 0; n < rods.nodes.size(); ++n) {
        EXPECT_EQ(rods.nodes[n].node, node_index[n]);
        EXPECT_EQ(rods.nodes[n].bank, bank_index[n]);
    }
}

TEST(ControlRodsZones, ActingZonesCarryAlphaTimesFractionAndNonActingZonesReportOnly) {
    // Node 2 (layer 1, 20 to 50 cm): zone 0 of A is 15 cm of 30 cm, so ζ = 0.5, and it acts on
    // input 0 with α = (0.6, 1): w = (0.3, 0.5). Zone 1 of A (above) has ζ = 0 and does not act.
    // Node 3 (layer 2, 50 to 70 cm): zone 0 of A has ζ = 0.25 and acts with w = (0.15, 0.25);
    // zone 1 of A has ζ = 0.75 but does not act on input 0, so its weight is 0 and its
    // composition is -1 (contract §6a, output §5a).
    const RodWeights rods = weights_at(10.0, 0.0);
    const ZoneWeight& node2_zone0 = rods.nodes[2].zones[0];
    EXPECT_NEAR(node2_zone0.rodded_fraction, 0.5, 1e-15);
    EXPECT_NEAR(node2_zone0.flux_weight[0], 0.3, 1e-15);
    EXPECT_NEAR(node2_zone0.flux_weight[1], 0.5, 1e-15);
    EXPECT_EQ(node2_zone0.rodded_composition, 1);

    const ZoneWeight& node3_zone0 = rods.nodes[3].zones[0];
    EXPECT_NEAR(node3_zone0.rodded_fraction, 0.25, 1e-15);
    EXPECT_NEAR(node3_zone0.flux_weight[0], 0.15, 1e-15);
    EXPECT_NEAR(node3_zone0.flux_weight[1], 0.25, 1e-15);
    EXPECT_EQ(node3_zone0.rodded_composition, 1);

    const ZoneWeight& node3_zone1 = rods.nodes[3].zones[1];
    EXPECT_NEAR(node3_zone1.rodded_fraction, 0.75, 1e-15);
    EXPECT_EQ(node3_zone1.flux_weight[0], 0.0);
    EXPECT_EQ(node3_zone1.flux_weight[1], 0.0);
    EXPECT_EQ(node3_zone1.rodded_composition, -1);
}

TEST(ControlRodsZones, AnActingZoneWithNoOverlapKeepsItsCompositionWithZeroWeight) {
    // Node 0 (layer 0, 0 to 20 cm) is below the tip of A at 35 cm: zone 0 acts on input 0 with
    // ζ = 0, so its weight is 0 and its composition is kept.
    const RodWeights rods = weights_at(10.0, 0.0);
    const ZoneWeight& zone = rods.nodes[0].zones[0];
    EXPECT_EQ(zone.rodded_fraction, 0.0);
    EXPECT_EQ(zone.flux_weight[0], 0.0);
    EXPECT_EQ(zone.flux_weight[1], 0.0);
    EXPECT_EQ(zone.rodded_composition, 1);
}

TEST(ControlRodsZones, FullyCoveredActingZoneWeighsExactlyOneWhatever) {
    // At step 20 the tip of A is at 50 cm, so zone 0 covers node 3 (50 to 70 cm) exactly; its
    // weight is ζ = 1 whatever α is (TM §8.2, Proposal 3).
    const RodWeights rods = weights_at(20.0, 0.0);
    const ZoneWeight& zone = rods.nodes[3].zones[0];
    EXPECT_EQ(zone.rodded_fraction, 1.0);
    EXPECT_EQ(zone.flux_weight[0], 1.0);
    EXPECT_EQ(zone.flux_weight[1], 1.0);
    EXPECT_FALSE(rods.nodes[3].partly_rodded);
}

TEST(ControlRodsPartlyRodded, CountsOnlyNodesWithAnActingZoneStrictlyInside) {
    // At step 10 of A and step 0 of B, nodes 2, 3 and 4 have an acting zone with 0 < ζ < 1;
    // nodes 0 and 1 do not.
    const RodWeights rods = weights_at(10.0, 0.0);
    EXPECT_FALSE(rods.nodes[0].partly_rodded);
    EXPECT_FALSE(rods.nodes[1].partly_rodded);
    EXPECT_TRUE(rods.nodes[2].partly_rodded);
    EXPECT_TRUE(rods.nodes[3].partly_rodded);
    EXPECT_TRUE(rods.nodes[4].partly_rodded);
    EXPECT_EQ(rods.partly_rodded_node_count, 3U);
}

TEST(ControlRodsPartlyRodded, FullInsertionOfABankLeavesItsNodesUnweighted) {
    // At step 20 bank A covers node 3 exactly and does not reach node 2. Bank B at step 0 is
    // partly inside node 4 only, so exactly one node is partly rodded.
    const RodWeights rods = weights_at(20.0, 0.0);
    EXPECT_EQ(rods.partly_rodded_node_count, 1U);
    EXPECT_FALSE(rods.nodes[2].partly_rodded);
    EXPECT_FALSE(rods.nodes[3].partly_rodded);
    EXPECT_TRUE(rods.nodes[4].partly_rodded);
}

// The node at `node` among the rods' nodes, or null when the node is not at a bank position.
const NodeRods* find_node(const RodWeights& weights, std::size_t node) {
    for (const NodeRods& entry : weights.nodes) {
        if (entry.node == node) {
            return &entry;
        }
    }
    return nullptr;
}

TEST(ControlRodsWithdrawn, BanksWithTipsAboveTheCoreRodNoNode) {
    // TM Eq. (8.1): a tip above the core leaves every zone with zero overlap.
    const RodWeights weights = weights_at(200.0, 100.0);
    EXPECT_EQ(weights.partly_rodded_node_count, 0U);
    for (const NodeRods& node : weights.nodes) {
        for (const ZoneWeight& zone : node.zones) {
            EXPECT_EQ(zone.rodded_fraction, 0.0) << "node " << node.node;
        }
    }
}

TEST(ControlRodsNodeEdges, TipOnNodeEdgeGivesExactZeroAboveAndExactOverlapInside) {
    // Bank A tip at 20 cm is the top edge of node 0 (zero overlap) and inside node 2 (layer 1,
    // edges 20 and 50 cm): overlap 20 cm over 30 cm.
    const RodWeights weights = weights_at(0.0, 0.0);
    const NodeRods* lower = find_node(weights, 0);
    const NodeRods* middle = find_node(weights, 2);
    ASSERT_NE(lower, nullptr);
    ASSERT_NE(middle, nullptr);
    EXPECT_EQ(lower->zones[0].rodded_fraction, 0.0);
    EXPECT_NEAR(middle->zones[0].rodded_fraction, 20.0 / 30.0, 1e-15);
}

// TM Eq. (8.2): the unrodded weight is 1 - Σ_a w_{a,g} summed in zone order. Zones of 0.8 cm and
// 100 cm cover the node [0, 10] cm with fractions 0.08 and 0.9199999999999999, whose sum rounds
// to 0.9999999999999999, so the unrodded weight is the tiny positive residue, not zero.
TEST(ControlRodsUnroddedWeight, IsTheExactResidueOfTheZoneSumInZoneOrder) {
    NodeRods node;
    node.zones.resize(2);
    node.zones[0].flux_weight = {rodded_fraction(0.0, 10.0, 0.0, 0.8),
                                 rodded_fraction(0.0, 10.0, 0.0, 0.8)};
    node.zones[1].flux_weight = {rodded_fraction(0.0, 10.0, 0.8, 100.8),
                                 rodded_fraction(0.0, 10.0, 0.8, 100.8)};
    EXPECT_EQ(unrodded_weight(node, 0), 1.0 - (0.08 + 0.9199999999999999));
    EXPECT_GT(unrodded_weight(node, 1), 0.0);
}

} // namespace
} // namespace nts::test
