// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The steady loop (TM §17.8) on a small network: what it conserves, the order in which the input
// lists its parts, water at rest, and the loops that have no steady state. The comparison with the
// independent reference is in tests/verification/primary_loop_test.cpp.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace {

using nts::plant::Component;
using nts::plant::Connection;
using nts::plant::Core;
using nts::plant::find_end;
using nts::plant::HomologousCurve;
using nts::plant::LoopNetwork;
using nts::plant::Pipe;
using nts::plant::Plenum;
using nts::plant::PressureBoundary;
using nts::plant::Pump;
using nts::plant::secondary_temperature_k;
using nts::plant::solve_steady_loop;
using nts::plant::SteadyCore;
using nts::plant::SteadyLoop;
using nts::plant::SteamGenerator;

constexpr double tolerance = 1.0e-12;

Pipe pipe(double length, double from, double to) {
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

// One loop around a core of 3 m, a surge line at the hot leg.
LoopNetwork small_network() {
    const HomologousCurve curve{.by_speed = {{-1.0, 3.0}, {0.0, 1.5}, {1.0, 1.0}},
                                .by_forward_flow = {{0.0, -0.9}, {1.0, 1.0}},
                                .by_reversed_flow = {{-1.0, 3.0}, {0.0, 1.4}}};
    Pipe hot = pipe(6.0, 4.0, 4.5);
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
        {.name = "suction", .data = pipe(8.0, 4.5, 4.0)},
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
        {.name = "cold", .data = pipe(9.0, 4.0, 0.0)},
        {.name = "surge", .data = pipe(12.0, 4.5, 8.0)},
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

SteadyLoop solved(const LoopNetwork& network, const SteadyCore& core) {
    const auto loop = solve_steady_loop(network, core, tolerance);
    EXPECT_TRUE(loop.has_value()) << (loop ? "" : loop.error());
    return loop.value_or(SteadyLoop{});
}

std::size_t index_of(const LoopNetwork& network, std::string_view name) {
    const auto found = std::ranges::find(network.components, name, &Component::name);
    EXPECT_NE(found, network.components.end()) << name;
    return static_cast<std::size_t>(found - network.components.begin());
}

TEST(SteadyLoop, BalancesHoldAndTheImposedInletIsMet) {
    const LoopNetwork network = small_network();
    const SteadyCore core = small_core();
    const SteadyLoop loop = solved(network, core);
    ASSERT_EQ(loop.cells.size(), network.components.size());

    // TM (17.8), and what the pump puts in from its curve: more than nothing.
    EXPECT_GT(loop.pump_power_w, 0.0);
    EXPECT_NEAR(loop.heat_load_w, core.heat_w + loop.pump_power_w, 1e-11 * core.heat_w);
    EXPECT_NEAR(loop.cells[index_of(network, "bottom")][0].enthalpy_j_per_kg,
                core.inlet_enthalpy_j_per_kg, 1e-6);
    // The way round carries the core flow, the surge line nothing.
    for (std::size_t n = 0; n < 8; ++n) {
        EXPECT_NEAR(loop.connection_flow_kg_per_s[n], core.flow_kg_per_s, 1e-8) << n;
    }
    for (std::size_t n = 8; n < 10; ++n) {
        EXPECT_NEAR(loop.connection_flow_kg_per_s[n], 0.0, 1e-8) << n;
    }
    EXPECT_LE(std::max({loop.mass_residual, loop.energy_residual, loop.momentum_residual}),
              tolerance);
}

// Near and at zero power the pumps are what heats the loop.
TEST(SteadyLoop, ACoreWithoutPowerLeavesThePumpHeat) {
    for (const double heat : {1.0, 0.0}) {
        SteadyCore core = small_core();
        core.heat_w = heat;
        const SteadyLoop loop = solved(small_network(), core);
        EXPECT_GT(loop.pump_power_w, 1.0e5);
        EXPECT_NEAR(loop.heat_load_w, heat + loop.pump_power_w, 1e-11 * loop.pump_power_w);
    }
}

TEST(SteadyLoop, WaterAtRestIsThatOfTheHotLegUnderTheSystemPressure) {
    const LoopNetwork network = small_network();
    const SteadyCore core = small_core();
    const SteadyLoop loop = solved(network, core);
    ASSERT_EQ(loop.cells.size(), network.components.size());
    const auto& hot = loop.cells[index_of(network, "hot")];
    const auto& surge = loop.cells[index_of(network, "surge")];
    for (const auto& cell : surge) {
        EXPECT_NEAR(cell.enthalpy_j_per_kg, hot.back().enthalpy_j_per_kg, 1e-6);
    }
    // The pressure boundary is at 8 m; the middle of the hot leg's last cell at 4.375 m.
    const double weight = hot.back().density_kg_per_m3 * 9.80665 * (8.0 - 4.375);
    EXPECT_NEAR(hot.back().pressure_pa, core.system_pressure_pa + weight, 1e-3);
}

// The input may list components and connections in any order.
TEST(SteadyLoop, TheOrderOfTheInputDoesNotMatter) {
    const LoopNetwork network = small_network();
    LoopNetwork turned = network;
    const std::size_t last = turned.components.size() - 1;
    std::ranges::reverse(turned.components);
    std::ranges::reverse(turned.connections);
    for (Connection& connection : turned.connections) {
        connection.from.component = last - connection.from.component;
        connection.to.component = last - connection.to.component;
    }
    const SteadyLoop a = solved(network, small_core());
    const SteadyLoop b = solved(turned, small_core());
    ASSERT_EQ(b.cells.size(), network.components.size());
    EXPECT_NEAR(b.relative_speed, a.relative_speed, 1e-11);
    EXPECT_NEAR(b.secondary_temperature_k, a.secondary_temperature_k, 1e-8);
    for (std::size_t c = 0; c <= last; ++c) {
        ASSERT_EQ(a.cells[c].size(), b.cells[last - c].size());
        for (std::size_t k = 0; k < a.cells[c].size(); ++k) {
            EXPECT_NEAR(b.cells[last - c][k].temperature_k, a.cells[c][k].temperature_k, 1e-8);
            EXPECT_NEAR(b.cells[last - c][k].pressure_pa, a.cells[c][k].pressure_pa, 1e-4);
        }
    }
}

// A connection written against the flow carries a negative one.
TEST(SteadyLoop, FlowAgainstAConnectionIsNegative) {
    LoopNetwork network = small_network();
    // A second way from the top plenum to the bottom one, listed from bottom to top.
    network.components.push_back(Component{.name = "leak", .data = pipe(3.5, 0.0, 3.0)});
    connect(network, "bottom", "leak.inlet");
    connect(network, "leak.outlet", "top");
    std::get<Pipe>(network.components.back().data).loss_coefficient = 200.0;
    SteadyCore core = small_core();
    core.pressure_drop_pa = -9.0e4; // a core that pumps: the leak runs down
    const SteadyLoop loop = solved(network, core);
    ASSERT_EQ(loop.connection_flow_kg_per_s.size(), 12U);
    EXPECT_LT(loop.connection_flow_kg_per_s[10], -10.0);
    EXPECT_NEAR(loop.connection_flow_kg_per_s[10], loop.connection_flow_kg_per_s[11], 1e-8);
    // Its water comes from the top.
    EXPECT_NEAR(loop.cells.back()[0].enthalpy_j_per_kg,
                loop.cells[index_of(network, "top")][0].enthalpy_j_per_kg, 1e-6);
}

TEST(SteadyLoop, ALoopThatBoilsNamesTheCell) {
    SteadyCore core = small_core();
    core.heat_w = 1.5e9;
    const auto loop = solve_steady_loop(small_network(), core);
    ASSERT_FALSE(loop.has_value());
    EXPECT_TRUE(loop.error().contains("the core's outlet")) << loop.error();
}

TEST(SteadyLoop, ABranchWithAClosedPathIsNamed) {
    LoopNetwork network = small_network();
    // Behind the pipe "neck" two pipes join two plena in a ring of their own.
    network.components.push_back(Component{.name = "neck", .data = pipe(2.0, 4.0, 4.0)});
    for (const char* name : {"near", "far"}) {
        network.components.push_back(Component{
            .name = name,
            .data = Plenum{.volume_m3 = 1.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0}});
    }
    for (const char* name : {"over", "under"}) {
        network.components.push_back(Component{.name = name, .data = pipe(2.0, 4.0, 4.0)});
    }
    connect(network, "top", "neck.inlet");
    connect(network, "neck.outlet", "near");
    connect(network, "near", "over.inlet");
    connect(network, "over.outlet", "far");
    connect(network, "far", "under.inlet");
    connect(network, "under.outlet", "near");
    const auto loop = solve_steady_loop(network, small_core());
    ASSERT_FALSE(loop.has_value());
    EXPECT_TRUE(loop.error().contains("neck") && loop.error().contains("closed path"))
        << loop.error();
}

// A pump or a steam generator without flow has no steady temperature.
TEST(SteadyLoop, APumpOrASteamGeneratorOnABranchAtRestIsNamed) {
    for (const std::string own : {"pump", "boiler"}) {
        LoopNetwork network = small_network();
        const auto copy = network.components[index_of(network, own)].data;
        const double height = own == "pump" ? 4.0 : 4.5;
        network.components.push_back(Component{.name = "way", .data = pipe(2.0, height, height)});
        network.components.push_back(Component{.name = "spare", .data = copy});
        network.components.push_back(Component{.name = "stub", .data = pipe(2.0, height, height)});
        network.components.push_back(Component{
            .name = "dead",
            .data = Plenum{.volume_m3 = 1.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0}});
        connect(network, "top", "way.inlet");
        connect(network, "way.outlet", "spare.inlet");
        connect(network, "spare.outlet", "stub.inlet");
        connect(network, "stub.outlet", "dead");
        ASSERT_TRUE(nts::plant::check_network(network).empty());
        const auto loop = solve_steady_loop(network, small_core());
        ASSERT_FALSE(loop.has_value()) << own;
        EXPECT_TRUE(loop.error().starts_with(own == "pump" ? "pump spare lies on a branch"
                                                           : "steam generator spare lies on"))
            << loop.error();
    }
}

// TM (17.7) against its own definition by bisection, at loads that leave all cells, some and one
// at work (milestone 4 plan §5, steam generator).
TEST(SecondaryTemperature, RemovesTheHeatLoadWithCellsCutOff) {
    const std::vector<double> temperature{595.0, 570.0, 583.0, 566.0, 575.0, 568.0};
    const std::vector<double> conductance{2.0e6, 1.0e6, 1.5e6, 3.0e6, 1.0e6, 2.0e6};
    const auto removed = [&](double secondary) {
        double sum = 0.0;
        for (std::size_t c = 0; c < temperature.size(); ++c) {
            sum += conductance[c] * std::max(temperature[c] - secondary, 0.0);
        }
        return sum;
    };
    for (const double heat : {5.0e8, 9.0e7, 5.0e7, 1.0e7, 1.0e3}) {
        double low = 0.0;
        double high = 595.0;
        for (int step = 0; step < 200; ++step) {
            const double middle = 0.5 * (low + high);
            (removed(middle) > heat ? low : high) = middle;
        }
        const double secondary = secondary_temperature_k(temperature, conductance, heat);
        EXPECT_NEAR(secondary, low, 1e-10 * low) << heat;
        EXPECT_NEAR(removed(secondary), heat, 1e-6) << heat;
    }
    // The coldest cells do not work at the lowest loads.
    EXPECT_GT(secondary_temperature_k(temperature, conductance, 1.0e7), 583.0);
}

} // namespace
