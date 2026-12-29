// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "small_plant.hpp"

#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <string_view>

namespace nts::test {

using plant::Component;
using plant::Connection;
using plant::Core;
using plant::find_end;
using plant::HomologousCurve;
using plant::LoopNetwork;
using plant::Pipe;
using plant::Plenum;
using plant::PressureBoundary;
using plant::Pump;
using plant::SteadyCore;
using plant::SteamGenerator;

Pipe small_pipe(double length, double from, double to) {
    return Pipe{.length_m = length,
                .flow_area_m2 = 0.4,
                .loss_coefficient = 0.6,
                .inlet_elevation_m = from,
                .outlet_elevation_m = to,
                .cells = 2,
                .side_position = std::nullopt};
}

void connect(LoopNetwork& network, std::string_view from, std::string_view to) {
    const auto start = find_end(network.components, from);
    const auto stop = find_end(network.components, to);
    ASSERT_TRUE(start.has_value()) << start.error();
    ASSERT_TRUE(stop.has_value()) << stop.error();
    network.connections.push_back(Connection{.from = *start, .to = *stop});
}

LoopNetwork small_network() {
    const HomologousCurve curve{.by_speed = {{-1.0, 3.0}, {0.0, 1.5}, {1.0, 1.0}},
                                .by_forward_flow = {{0.0, -0.9}, {1.0, 1.0}},
                                .by_reversed_flow = {{-1.0, 3.0}, {0.0, 1.4}}};
    Pipe hot = small_pipe(6.0, 4.0, 4.5);
    hot.side_position = 1.0; // at the end of the pipe: its last cell
    LoopNetwork network;
    network.components = {
        {.name = "bottom",
         .data = Plenum{.volume_m3 = 9.0, .bottom_elevation_m = -1.0, .top_elevation_m = 0.0}},
        {.name = "core", .data = Core{.outlet_elevation_m = 3.0}},
        {.name = "top",
         .data = Plenum{.volume_m3 = 8.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0}},
        {.name = "hot", .data = hot},
        {.name = "boiler",
         .data = SteamGenerator{.tube_count = 4000,
                                .tube_inner_diameter_m = 0.02,
                                .tube_length_m = 12.0,
                                .tube_cells = 6,
                                .inlet_plenum_volume_m3 = 2.0,
                                .outlet_plenum_volume_m3 = 2.0,
                                .loss_coefficient = 10.0,
                                .conductance_w_per_k = 2.0e7,
                                .nozzle_elevation_m = 4.5,
                                .tube_sheet_elevation_m = 5.0,
                                .tube_top_elevation_m = 11.0}},
        {.name = "suction", .data = small_pipe(8.0, 4.5, 4.0)},
        {.name = "pump",
         .data = Pump{.elevation_m = 4.0,
                      .volume_m3 = 1.0,
                      .rated_head_m = 60.0,
                      .rated_flow_m3_per_s = 4.0,
                      .rated_speed_rad_per_s = 150.0,
                      .rated_torque_n_m = 1.6e4,
                      .rated_density_kg_per_m3 = 750.0,
                      .inertia_kg_m2 = 900.0,
                      .head = curve,
                      .torque = curve}},
        {.name = "cold", .data = small_pipe(9.0, 4.0, 0.0)},
        {.name = "surge", .data = small_pipe(12.0, 4.5, 8.0)},
        {.name = "pressure", .data = PressureBoundary{.insurge_enthalpy_j_per_kg = 1.63e6}},
    };
    connect(network, "bottom", "core.inlet");
    connect(network, "core.outlet", "top");
    connect(network, "top", "hot.inlet");
    connect(network, "hot.outlet", "boiler.inlet");
    connect(network, "boiler.outlet", "suction.inlet");
    connect(network, "suction.outlet", "pump.inlet");
    connect(network, "pump.outlet", "cold.inlet");
    connect(network, "cold.outlet", "bottom");
    connect(network, "hot.side", "surge.inlet");
    connect(network, "surge.outlet", "pressure");
    return network;
}

SteadyCore small_core() {
    return SteadyCore{.system_pressure_pa = 15.5e6,
                      .inlet_enthalpy_j_per_kg = 1.27e6,
                      .flow_kg_per_s = 3000.0,
                      .heat_w = 5.0e8,
                      .pressure_drop_pa = 9.0e4};
}

std::size_t index_of(const LoopNetwork& network, std::string_view name) {
    const auto found = std::ranges::find(network.components, name, &Component::name);
    EXPECT_NE(found, network.components.end()) << name;
    return static_cast<std::size_t>(found - network.components.begin());
}

} // namespace nts::test
