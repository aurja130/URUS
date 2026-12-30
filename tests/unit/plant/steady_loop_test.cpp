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
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "small_plant.hpp"

namespace {

using nts::plant::Component;
using nts::plant::Connection;
using nts::plant::LoopNetwork;
using nts::plant::Pipe;
using nts::plant::Plenum;
using nts::plant::secondary_temperature_k;
using nts::plant::solve_steady_loop;
using nts::plant::SteadyCore;
using nts::plant::SteadyLoop;
using nts::test::connect;
using nts::test::index_of;
using nts::test::small_core;
using nts::test::small_network;
using nts::test::small_pipe;

constexpr double tolerance = 1.0e-12;

SteadyLoop solved(const LoopNetwork& network, const SteadyCore& core) {
    const auto loop = solve_steady_loop(network, core, tolerance);
    EXPECT_TRUE(loop.has_value()) << (loop ? "" : loop.error());
    return loop.value_or(SteadyLoop{});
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
    network.components.push_back(Component{.name = "leak", .data = small_pipe(3.5, 0.0, 3.0)});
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

// Steam in the hot half of the loop is counted; steam alone ends the solve with the cell's name.
TEST(SteadyLoop, ALoopMayBoilButNotDry) {
    SteadyCore core = small_core();
    core.heat_w = 1.5e9;
    const SteadyLoop loop = solved(small_network(), core);
    EXPECT_GT(loop.steam.cells, 0U);
    ASSERT_TRUE(loop.steam.component.has_value());
    EXPECT_GT(loop.steam.quality, 0.0);
    EXPECT_LE(loop.energy_residual, 1e-10);
    core.heat_w = 4.4e9;
    const auto dry = solve_steady_loop(small_network(), core);
    ASSERT_FALSE(dry.has_value());
    EXPECT_TRUE(dry.error().contains("steam without water")) << dry.error();
}

TEST(SteadyLoop, ABranchWithAClosedPathIsNamed) {
    LoopNetwork network = small_network();
    // Behind the pipe "neck" two pipes join two plena in a ring of their own.
    network.components.push_back(Component{.name = "neck", .data = small_pipe(2.0, 4.0, 4.0)});
    for (const char* name : {"near", "far"}) {
        network.components.push_back(Component{
            .name = name,
            .data = Plenum{.volume_m3 = 1.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0}});
    }
    for (const char* name : {"over", "under"}) {
        network.components.push_back(Component{.name = name, .data = small_pipe(2.0, 4.0, 4.0)});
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
        network.components.push_back(
            Component{.name = "way", .data = small_pipe(2.0, height, height)});
        network.components.push_back(Component{.name = "spare", .data = copy});
        network.components.push_back(
            Component{.name = "stub", .data = small_pipe(2.0, height, height)});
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
