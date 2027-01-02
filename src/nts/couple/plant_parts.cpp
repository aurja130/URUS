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
#include "nts/plant/steam_side.hpp"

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
            // Of a valve that held the temperature the schedule gives a part of the opening found.
            knobs.valve_opening[static_cast<std::size_t>(valve - mesh.valves.begin())] =
                valve->holds ? std::min(1.0, value * valve->opening) : value;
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

plant::SteamKnobs steam_knobs(const plant::LoopNetwork& network, double steady_demand_kg_per_s,
                              const kinetics::PlantKnobs& knobs) {
    NTS_ASSERT(network.steam_side.has_value(), "the plant has a secondary side");
    plant::SteamKnobs steam{
        .demand_kg_per_s = (knobs.steam_demand.steady_share * steady_demand_kg_per_s) +
                           (knobs.steam_demand.fraction * plant::full_steam_flow_kg_per_s(network)),
        .feedwater_temperature_k = knobs.feedwater_temperature_k,
        .valve_opening = {}};
    if (!knobs.steam_valves.empty()) {
        steam.valve_opening.resize(network.steam_side->valves.size());
        for (const auto& [valve, opening] : knobs.steam_valves) {
            steam.valve_opening[valve] = opening;
        }
    }
    return steam;
}

kinetics::SteamLevel steam_level(const plant::LoopNetwork& network,
                                 const plant::SteamSideResult& steam) {
    kinetics::SteamLevel level{.demand_kg_per_s = steam.state.demand_kg_per_s,
                               .demand_fraction = steam.state.demand_kg_per_s /
                                                  plant::full_steam_flow_kg_per_s(network),
                               .line_pressure_pa = steam.state.line_pressure_pa,
                               .feedwater_temperature_k = steam.feedwater_temperature_k,
                               .volumes = {},
                               .valve_flow_kg_per_s = steam.valve_kg_per_s,
                               .mass_defect = steam.mass_defect,
                               .energy_defect = steam.energy_defect};
    for (std::size_t i = 0; i < steam.flows.size(); ++i) {
        const plant::BoilingVolume& volume = steam.state.volumes[i];
        const plant::ShellFlows& flows = steam.flows[i];
        level.volumes.push_back({.temperature_k = volume.temperature_k,
                                 .pressure_pa = volume.pressure_pa,
                                 .water_volume_m3 = volume.water_volume_m3,
                                 .mass_kg = volume.mass_kg,
                                 .heat_w = flows.heat_w,
                                 .steam_flow_kg_per_s = flows.steam_kg_per_s,
                                 .valve_flow_kg_per_s = flows.valves_kg_per_s,
                                 .feedwater_flow_kg_per_s = flows.feedwater_kg_per_s});
    }
    return level;
}

} // namespace nts::couple
