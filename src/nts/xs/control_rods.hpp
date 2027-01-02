// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Rod banks: tip elevations, rodded fractions and flux weights (TM §8.1, §8.2; problem input
// contract §6a, §9). The weight of a zone in a partly rodded node is its fraction times the
// constant input α of the zone and group (milestone 2 plan §1.2 Proposal 3) or, with the cusping
// correction (TM §8.3), times how high the flux stands in it: a TipShape.

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace nts {

// z_tip = z_tip(0) + s Δz_step, in cm from the z_minus bounding face (TM §8.1).
[[nodiscard]] double tip_elevation_cm(const RodBank& bank, double position_steps);

// TM Eq. (8.1): the fraction of the node [node_bottom_cm, node_top_cm] inside the zone
// [zone_bottom_cm, zone_top_cm], max(0, min(z_t, z_hi) - max(z_b, z_lo)) / (z_t - z_b).
// Precondition: node_top_cm > node_bottom_cm.
[[nodiscard]] double rodded_fraction(double node_bottom_cm, double node_top_cm,
                                     double zone_bottom_cm, double zone_top_cm);

// One absorber zone of the bank at one node.
struct ZoneWeight {
    double rodded_fraction = 0.0;                         // ζ_a
    std::array<double, energy_group_count> flux_weight{}; // w_{a,g} as applied; 0 when not acting
    std::int64_t rodded_composition = -1; // the rodded input composition; -1 when not acting
};

// One material of a partly rodded node, from `bottom` to `top`, fractions of its height.
struct RodSegment {
    double bottom = 0.0;
    double top = 1.0;
    std::int64_t zone = -1; // of the bank; -1: no acting zone
};

// The mean flux of the materials of a partly rodded node, each over that of the node (TM §8.3).
struct TipShape {
    std::size_t node = 0;                                           // node index
    std::array<double, energy_group_count> unrodded{1.0, 1.0};      // outside every acting zone
    std::vector<std::array<double, energy_group_count>> zones = {}; // every zone of the bank
};

// The bank at one node's assembly position and its zones there.
struct NodeRods {
    std::size_t node = 0;                  // node index (problem input contract §3 order)
    std::size_t bank = 0;                  // index into the rod banks
    std::vector<ZoneWeight> zones;         // every zone of the bank, in zone order
    bool partly_rodded = false;            // an acting zone with 0 < ζ_a < 1
    std::vector<RodSegment> segments = {}; // when partly rodded: from the bottom up
};

struct RodWeights {
    std::vector<double> tip_elevation_cm; // per bank
    std::vector<NodeRods> nodes;          // every node at a bank position, in node order
    std::size_t partly_rodded_node_count = 0;
};

// The rodded fractions and flux weights of every node at a bank position, with the banks at
// `positions_steps` (one per bank). The node edges are the cumulative sums of width_z_cm in layer
// order from 0. Preconditions: the reactor and the banks satisfy problem input contract §3 and
// §6a, and every position lies in [0, maximum_step] of its bank. A partly rodded node named in
// `shapes`, which is in node order, gets the weights w_{a,g} = ζ_a r_{a,g} / Σ ζ r of TM §8.3.
[[nodiscard]] RodWeights rod_weights(const ReactorDescription& reactor,
                                     std::span<const RodBank> banks,
                                     std::span<const double> positions_steps,
                                     std::span<const TipShape> shapes = {});

// The unrodded weight u_g = max(0, 1 - Σ_a w_{a,g}) of one node and group (TM Eq. (8.2)): the
// sum of the zones' flux weights of `group` is taken in zone order.
[[nodiscard]] double unrodded_weight(const NodeRods& node, std::size_t group);

} // namespace nts
