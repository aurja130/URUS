// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/xs/control_rods.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// The bank at each radial position, or -1 when no bank is there (TM §8.1; contract §6a: a
// bank's assembly positions are distinct). Indexed j * nx + i.
std::vector<std::int64_t> radial_bank_map(const ReactorDescription& reactor,
                                          std::span<const RodBank> banks) {
    std::vector<std::int64_t> bank_at(reactor.nx() * reactor.ny(), -1);
    for (std::size_t b = 0; b < banks.size(); ++b) {
        for (const std::array<std::size_t, 2>& assembly : banks[b].assembly_positions) {
            const std::size_t i = assembly[0];
            const std::size_t j = assembly[1];
            NTS_ASSERT(i < reactor.nx() && j < reactor.ny(), "a bank position is in the core");
            std::int64_t& slot = bank_at[(j * reactor.nx()) + i];
            NTS_ASSERT(slot < 0, "no assembly position belongs to two banks");
            slot = static_cast<std::int64_t>(b);
        }
    }
    return bank_at;
}

// The axial node edges: cumulative sums of width_z_cm from 0 in layer order (TM §8.1).
std::vector<double> axial_edges(const ReactorDescription& reactor) {
    std::vector<double> edges(reactor.nz() + 1, 0.0);
    for (std::size_t k = 0; k < reactor.nz(); ++k) {
        edges[k + 1] = edges[k] + reactor.width_z_cm[k];
    }
    return edges;
}

// The elevations [z_a^lo, z_a^hi] of every zone of a bank with its tip at `tip_cm` (TM §8.1):
// z_a^lo = z_tip + Σ_{b<a} L_b and z_a^hi = z_a^lo + L_a.
std::vector<std::array<double, 2>> zone_edges(const RodBank& bank, double tip_cm) {
    std::vector<std::array<double, 2>> edges;
    edges.reserve(bank.zone_length_cm.size());
    double below_cm = 0.0;
    for (const double length_cm : bank.zone_length_cm) {
        const double lo = tip_cm + below_cm;
        edges.push_back({lo, lo + length_cm});
        below_cm += length_cm;
    }
    return edges;
}

// The flux weight of an acting zone (TM §8.2; Proposal 3): w = α ζ for 0 < ζ < 1, and w = ζ
// exactly at ζ in {0, 1}.
double flux_weight(double rodded, double alpha) {
    if (rodded == 0.0 || rodded == 1.0) {
        return rodded;
    }
    return alpha * rodded;
}

// The materials of the node [bottom_cm, top_cm] from the bottom up; `zones` are the edges of the
// bank's zones, which rise, and `entry` tells which of them act.
std::vector<RodSegment> segments_of(const NodeRods& entry,
                                    std::span<const std::array<double, 2>> zones, double bottom_cm,
                                    double top_cm) {
    const double height_cm = top_cm - bottom_cm;
    std::vector<RodSegment> segments;
    double filled = 0.0;
    for (std::size_t a = 0; a < zones.size(); ++a) {
        if (entry.zones[a].rodded_composition < 0 || entry.zones[a].rodded_fraction == 0.0) {
            continue;
        }
        const double low = std::max(0.0, (zones[a][0] - bottom_cm) / height_cm);
        const double high = std::min(1.0, (zones[a][1] - bottom_cm) / height_cm);
        if (low > filled) {
            segments.push_back({.bottom = filled, .top = low, .zone = -1});
        }
        segments.push_back({.bottom = low, .top = high, .zone = static_cast<std::int64_t>(a)});
        filled = high;
    }
    if (filled < 1.0) {
        segments.push_back({.bottom = filled, .top = 1.0, .zone = -1});
    }
    return segments;
}

// TM §8.3: the weights of a partly rodded node from the flux around the tip.
void weigh_by_flux(const TipShape& shape, NodeRods& entry) {
    NTS_ASSERT(shape.zones.size() == entry.zones.size(), "a shape has every zone of the bank");
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        double sum = 0.0;
        double rodded = 0.0;
        for (std::size_t a = 0; a < entry.zones.size(); ++a) {
            if (entry.zones[a].rodded_composition >= 0) {
                sum += entry.zones[a].rodded_fraction * shape.zones[a][g];
                rodded += entry.zones[a].rodded_fraction;
            }
        }
        sum += std::max(0.0, 1.0 - rodded) * shape.unrodded[g];
        for (std::size_t a = 0; a < entry.zones.size(); ++a) {
            if (entry.zones[a].rodded_composition >= 0) {
                entry.zones[a].flux_weight[g] =
                    entry.zones[a].rodded_fraction * shape.zones[a][g] / sum;
            }
        }
    }
}

} // namespace

double tip_elevation_cm(const RodBank& bank, double position_steps) {
    return bank.tip_elevation_at_step_zero_cm + (position_steps * bank.step_length_cm);
}

double rodded_fraction(double node_bottom_cm, double node_top_cm, double zone_bottom_cm,
                       double zone_top_cm) {
    NTS_ASSERT(node_top_cm > node_bottom_cm, "a node has a positive height");
    // The numerator is at most the denominator: the subtraction rounds monotonically.
    const double inside =
        std::min(node_top_cm, zone_top_cm) - std::max(node_bottom_cm, zone_bottom_cm);
    return std::max(0.0, inside) / (node_top_cm - node_bottom_cm);
}

double unrodded_weight(const NodeRods& node, std::size_t group) {
    NTS_ASSERT(group < energy_group_count, "the group is in the model");
    double rodded_sum = 0.0;
    for (const ZoneWeight& zone : node.zones) {
        rodded_sum += zone.flux_weight[group];
    }
    return std::max(0.0, 1.0 - rodded_sum);
}

RodWeights rod_weights(const ReactorDescription& reactor, std::span<const RodBank> banks,
                       std::span<const double> positions_steps, std::span<const TipShape> shapes) {
    NTS_ASSERT(positions_steps.size() == banks.size(), "there is one bank position per bank");
    const std::size_t radial_count = reactor.nx() * reactor.ny();
    const std::vector<std::int64_t> bank_at = radial_bank_map(reactor, banks);
    const std::vector<double> edges = axial_edges(reactor);

    RodWeights result;
    std::vector<std::vector<std::array<double, 2>>> zones_of_bank;
    result.tip_elevation_cm.reserve(banks.size());
    zones_of_bank.reserve(banks.size());
    for (std::size_t b = 0; b < banks.size(); ++b) {
        NTS_ASSERT(positions_steps[b] >= 0.0 && positions_steps[b] <= banks[b].maximum_step,
                   "a bank position is within the bank's steps");
        const double tip_cm = tip_elevation_cm(banks[b], positions_steps[b]);
        result.tip_elevation_cm.push_back(tip_cm);
        zones_of_bank.push_back(zone_edges(banks[b], tip_cm));
    }

    // Nodes are visited in node order, so the entries come out in node order.
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        const std::size_t radial = position % radial_count;
        const std::int64_t bank_index = bank_at[radial];
        if (bank_index < 0) {
            continue;
        }
        const auto bank = static_cast<std::size_t>(bank_index);
        const RodBank& rod = banks[bank];
        const std::size_t layer = position / radial_count;
        NTS_ASSERT(reactor.composition_map[position] >= 0, "a node position holds a composition");
        const auto input = static_cast<std::size_t>(reactor.composition_map[position]);

        NodeRods entry;
        entry.node = node;
        entry.bank = bank;
        entry.zones.reserve(rod.zone_length_cm.size());
        const double bottom_cm = edges[layer];
        const double top_cm = edges[layer + 1];
        for (std::size_t a = 0; a < rod.zone_length_cm.size(); ++a) {
            const std::array<double, 2>& zone = zones_of_bank[bank][a];
            ZoneWeight weight;
            weight.rodded_fraction = rodded_fraction(bottom_cm, top_cm, zone[0], zone[1]);
            // The zone acts on this node only when its rodded composition for the node's input
            // composition is set (contract §6a); a zone that does not act reports ζ and no weight.
            NTS_ASSERT(input < rod.rodded_composition[a].size(),
                       "the zone has a rodded composition for every input");
            const std::int64_t rodded = rod.rodded_composition[a][input];
            if (rodded >= 0) {
                weight.rodded_composition = rodded;
                for (std::size_t g = 0; g < energy_group_count; ++g) {
                    weight.flux_weight[g] =
                        flux_weight(weight.rodded_fraction, rod.flux_weighting_factor[a][g]);
                }
                if (weight.rodded_fraction > 0.0 && weight.rodded_fraction < 1.0) {
                    entry.partly_rodded = true;
                }
            }
            entry.zones.push_back(weight);
        }
        if (entry.partly_rodded) {
            entry.segments = segments_of(entry, zones_of_bank[bank], bottom_cm, top_cm);
            const auto shape = std::ranges::lower_bound(shapes, node, {}, &TipShape::node);
            if (shape != shapes.end() && shape->node == node) {
                weigh_by_flux(*shape, entry);
            }
            ++result.partly_rodded_node_count;
        }
        result.nodes.push_back(std::move(entry));
    }
    return result;
}

} // namespace nts
