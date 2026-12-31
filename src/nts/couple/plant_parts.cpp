// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#include "nts/couple/plant_parts.hpp"

#include "nts/common/invariant.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts::couple {

plant::PartKnobs part_knobs(const plant::LoopNetwork& network, const plant::LoopMesh& mesh,
                            std::span<const std::pair<std::size_t, double>> parts) {
    if (parts.empty()) {
        return {};
    }
    plant::PartKnobs knobs;
    for (const plant::LoopValve& valve : mesh.valves) {
        knobs.valve_opening.push_back(valve.opening);
    }
    knobs.source_fraction.assign(mesh.sources.size(), 1.0);
    knobs.heat_fraction.assign(network.components.size(), 1.0);
    for (const auto& [component, value] : parts) {
        const auto valve = std::ranges::find(mesh.valves, component, &plant::LoopValve::component);
        const auto source =
            std::ranges::find(mesh.sources, component, &plant::LoopSource::component);
        if (valve != mesh.valves.end()) {
            knobs.valve_opening[static_cast<std::size_t>(valve - mesh.valves.begin())] = value;
        } else if (source != mesh.sources.end()) {
            knobs.source_fraction[static_cast<std::size_t>(source - mesh.sources.begin())] = value;
        } else {
            knobs.heat_fraction[component] = value;
        }
    }
    return knobs;
}

std::optional<kinetics::PartsLevel> parts_level(const plant::LoopNetwork& network,
                                                const plant::LoopMesh& mesh,
                                                const plant::LoopTimeState& state,
                                                std::span<const double> link_to_w,
                                                const plant::PartKnobs& knobs) {
    plant::LoopConditions at;
    plant::set_parts(mesh, knobs, at);
    if (mesh.has_core() && mesh.circuits.size() == 1 && mesh.valves.empty() &&
        mesh.sources.empty() && mesh.heat_links.empty() && at.cell_heat_w.empty()) {
        return std::nullopt;
    }
    kinetics::PartsLevel level;
    const std::vector<double>& flow = state.x.flow_kg_per_s;
    level.connection_flow_kg_per_s.assign(
        flow.begin(), flow.begin() + static_cast<std::ptrdiff_t>(network.connections.size()));
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const std::size_t last = mesh.first_cell[c + 1] - 1;
        const auto water = plant::loop_water(state.circuits[mesh.cells[last].circuit].pressure_pa,
                                             state.x.enthalpy_j_per_kg[last]);
        NTS_ASSERT(water.has_value(), "the state of a plant is water");
        level.temperature_k.push_back(water->temperature_k);
        const auto valve = std::ranges::find(mesh.valves, c, &plant::LoopValve::component);
        if (valve != mesh.valves.end()) {
            level.valve_opening.push_back(
                at.valve_opening[static_cast<std::size_t>(valve - mesh.valves.begin())]);
        }
    }
    level.heat_connection_heat_w.assign(network.heat_connections.size(), 0.0);
    for (std::size_t link = 0; link < mesh.heat_links.size(); ++link) {
        level.heat_connection_heat_w[mesh.heat_links[link].connection] += link_to_w[link];
    }
    level.heater_power_w = std::reduce(at.cell_heat_w.begin(), at.cell_heat_w.end());
    return level;
}

} // namespace nts::couple
