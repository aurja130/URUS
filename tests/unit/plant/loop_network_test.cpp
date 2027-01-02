// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The rules of a loop network (docs/contracts/problem_input.md §9a): one valid network, and each
// rule broken once gives one fault at its place.

#include "nts/plant/loop_network.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using nts::plant::check_network;
using nts::plant::Component;
using nts::plant::ComponentEnd;
using nts::plant::Connection;
using nts::plant::Core;
using nts::plant::EndKind;
using nts::plant::find_end;
using nts::plant::LoopNetwork;
using nts::plant::NetworkFault;
using nts::plant::Pipe;
using nts::plant::Plenum;
using nts::plant::PressureBoundary;
using nts::plant::Pressurizer;
using nts::plant::Pump;
using nts::plant::ReliefTank;
using nts::plant::SteamGenerator;
using nts::plant::Valve;
using nts::plant::WaterSource;

Pipe pipe(double length, double from, double to) {
    return Pipe{.length_m = length,
                .flow_area_m2 = 0.4,
                .loss_coefficient = 0.3,
                .inlet_elevation_m = from,
                .outlet_elevation_m = to,
                .cells = 2,
                .side_position = std::nullopt};
}

Pump pump_at(double elevation) {
    Pump pump;
    pump.elevation_m = elevation;
    return pump;
}

nts::plant::Sectors sectors(std::vector<std::string> names) {
    const std::size_t count = names.size();
    return {.component = std::move(names),
            .direction_degree = std::vector<double>(count, 0.0),
            .mixing_width = 0.2};
}

std::size_t index_of(const LoopNetwork& network, std::string_view name) {
    const auto found = std::ranges::find(network.components, name, &Component::name);
    EXPECT_NE(found, network.components.end()) << name;
    return static_cast<std::size_t>(found - network.components.begin());
}

template <typename Data> Data& data_of(LoopNetwork& network, std::string_view name) {
    return std::get<Data>(network.components[index_of(network, name)].data);
}

void connect(LoopNetwork& network, std::string_view from, std::string_view to) {
    const auto start = find_end(network.components, from);
    const auto stop = find_end(network.components, to);
    ASSERT_TRUE(start.has_value()) << start.error();
    ASSERT_TRUE(stop.has_value()) << stop.error();
    network.connections.push_back(Connection{.from = *start, .to = *stop});
}

// Two parallel loops around a core of 3 m, written as one of count 2; the surge line leaves the
// hot legs' side at half their length, 4.25 m high.
LoopNetwork valid_network() {
    LoopNetwork network;
    Pipe hot = pipe(6.0, 4.0, 4.5);
    hot.side_position = 0.5;
    network.components = {
        {.name = "bottom",
         .count = 1,
         .data = Plenum{.volume_m3 = 9.0, .bottom_elevation_m = -1.0, .top_elevation_m = 0.0}},
        {.name = "core", .count = 1, .data = Core{.outlet_elevation_m = 3.0}},
        {.name = "top",
         .count = 1,
         .data = Plenum{.volume_m3 = 8.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0}},
        {.name = "hot", .count = 2, .data = hot},
        {.name = "boiler",
         .count = 2,
         .data = SteamGenerator{.tube_count = 100,
                                .tube_inner_diameter_m = 0.02,
                                .tube_length_m = 12.0,
                                .tube_cells = 4,
                                .inlet_plenum_volume_m3 = 2.0,
                                .outlet_plenum_volume_m3 = 2.0,
                                .loss_coefficient = 10.0,
                                .conductance_w_per_k = 1.0e7,
                                .nozzle_elevation_m = 4.5,
                                .tube_sheet_elevation_m = 5.0,
                                .tube_top_elevation_m = 11.0}},
        {.name = "suction", .count = 2, .data = pipe(8.0, 4.5, 4.0)},
        {.name = "pump", .count = 2, .data = pump_at(4.0)},
        {.name = "cold", .count = 2, .data = pipe(9.0, 4.0, 0.0)},
        {.name = "surge", .count = 1, .data = pipe(12.0, 4.25, 8.0)},
        {.name = "pressure", .count = 1, .data = PressureBoundary{}},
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

// The same with a pressurizer in the place of the pressure boundary.
Pressurizer vessel() {
    return Pressurizer{
        .volume_m3 = 10.0,
        .water_volume_m3 = 6.0,
        .proportional_heaters = {.capacity = 8.0e4, .none_at_pa = 15.6e6, .full_at_pa = 15.4e6},
        .backup_heaters = {.capacity = 2.8e5, .none_at_pa = 15.2e6, .full_at_pa = 15.1e6},
        .spray = {.capacity = 7.0, .none_at_pa = 15.7e6, .full_at_pa = 16.0e6},
        .spray_from = {"cold"},
        .relief_valves = {.capacity = 10.0, .none_at_pa = 16.2e6, .full_at_pa = 16.3e6},
        .safety_valves = {.capacity = 30.0, .none_at_pa = 17.2e6, .full_at_pa = 17.7e6},
        .relief_tank = ReliefTank{.volume_m3 = 10.0,
                                  .water_volume_m3 = 7.5,
                                  .temperature_k = 322.0,
                                  .pressure_pa = 1.22e5,
                                  .rupture_pressure_pa = 7.9e5}};
}

std::string text_of(const std::vector<NetworkFault>& faults) {
    std::string text;
    for (const NetworkFault& fault : faults) {
        text += fault.message + "\n";
    }
    return text;
}

TEST(LoopNetwork, AValidNetworkHasNoFault) {
    const std::vector<NetworkFault> faults = check_network(valid_network());
    EXPECT_TRUE(faults.empty()) << text_of(faults);
}

// Heights that round-off separates are equal.
TEST(LoopNetwork, HeightsWithinTheToleranceMeet) {
    LoopNetwork network = valid_network();
    data_of<Pump>(network, "pump").elevation_m += 5.0e-7;
    data_of<Plenum>(network, "top").bottom_elevation_m += 5.0e-7;
    EXPECT_TRUE(check_network(network).empty());
}

// A core whose length is not known leaves the heights at its outlet unchecked.
TEST(LoopNetwork, AnUnknownCoreOutletIsNotCompared) {
    LoopNetwork network = valid_network();
    data_of<Core>(network, "core").outlet_elevation_m = std::nullopt;
    EXPECT_TRUE(check_network(network).empty());
}

// One mistake in the valid network and the one fault it gives: at the component `component`, at
// the connection `connection`, or in the network as a whole.
struct Mistake {
    std::string name;
    std::function<void(LoopNetwork&)> make;
    std::string component;
    std::optional<std::size_t> connection;
    std::string message;
};

class OneMistake : public testing::TestWithParam<Mistake> {};

TEST_P(OneMistake, GivesOneFaultAtItsPlace) {
    LoopNetwork network = valid_network();
    GetParam().make(network);
    const std::vector<NetworkFault> faults = check_network(network);
    ASSERT_EQ(faults.size(), 1U) << text_of(faults);
    const NetworkFault& fault = faults.front();
    EXPECT_TRUE(fault.message.contains(GetParam().message)) << fault.message;
    EXPECT_EQ(fault.connection, GetParam().connection);
    if (GetParam().component.empty()) {
        EXPECT_FALSE(fault.component.has_value());
    } else {
        ASSERT_TRUE(fault.component.has_value());
        EXPECT_EQ(network.components[fault.component.value_or(0)].name, GetParam().component);
    }
}

Mistake at_component(std::string name, std::function<void(LoopNetwork&)> make,
                     std::string component, std::string message) {
    return {.name = std::move(name),
            .make = std::move(make),
            .component = std::move(component),
            .connection = std::nullopt,
            .message = std::move(message)};
}

Mistake at_connection(std::string name, std::function<void(LoopNetwork&)> make,
                      std::size_t connection, std::string message) {
    return {.name = std::move(name),
            .make = std::move(make),
            .component = {},
            .connection = connection,
            .message = std::move(message)};
}

std::vector<Mistake> mistakes() {
    return {
        at_component(
            "PipeShorterThanItsRise",
            [](LoopNetwork& n) { data_of<Pipe>(n, "cold").length_m = 3.9; }, "cold",
            "length 3.9 m is shorter than the 4 m"),
        at_component(
            "PlenumWithoutHeight",
            [](LoopNetwork& n) { data_of<Plenum>(n, "bottom").bottom_elevation_m = 0.0; }, "bottom",
            "bottom_elevation 0 m is not below top_elevation 0 m"),
        at_component(
            "PlenumUpsideDown",
            [](LoopNetwork& n) {
                std::swap(data_of<Plenum>(n, "bottom").bottom_elevation_m,
                          data_of<Plenum>(n, "bottom").top_elevation_m);
            },
            "bottom", "bottom_elevation 0 m is not below top_elevation -1 m"),
        at_component(
            "TubesAndNozzleOutOfOrder",
            [](LoopNetwork& n) { data_of<SteamGenerator>(n, "boiler").nozzle_elevation_m = 5.5; },
            "boiler", "the heights do not rise"),
        at_component(
            "PipeWithAnEndFarOff",
            [](LoopNetwork& n) { data_of<Pipe>(n, "suction").outlet_elevation_m = -40.0; },
            "suction", "length 8 m is shorter than the 44.5 m"),
        at_component(
            "TubeSheetAboveTheTop",
            [](LoopNetwork& n) { data_of<SteamGenerator>(n, "boiler").tube_top_elevation_m = 5.0; },
            "boiler", "the heights do not rise"),
        at_component(
            "NozzleAboveTheTubeSheet",
            [](LoopNetwork& n) {
                data_of<SteamGenerator>(n, "boiler").tube_sheet_elevation_m = 4.4;
            },
            "boiler", "the heights do not rise"),
        at_component(
            "TubesTooShort",
            [](LoopNetwork& n) { data_of<SteamGenerator>(n, "boiler").tube_length_m = 11.0; },
            "boiler", "tube_length 11 m is shorter than the 12 m"),
        at_connection(
            "HeightsThatDoNotMeet",
            [](LoopNetwork& n) { data_of<Pipe>(n, "suction").outlet_elevation_m = 3.8; }, 5,
            "suction.outlet lies at 3.8 m and pump.inlet at 4 m"),
        at_connection(
            "SideHeightThatDoesNotMeet",
            [](LoopNetwork& n) { data_of<Pipe>(n, "surge").inlet_elevation_m = 4.0; }, 8,
            "hot.side lies at 4.25 m and surge.inlet at 4 m"),
        at_connection(
            "BelowAPlenum",
            [](LoopNetwork& n) { data_of<Plenum>(n, "top").bottom_elevation_m = 3.5; }, 1,
            "the connection lies at 3 m, outside plenum top from 3.5 m to 5 m"),
        at_connection(
            "AboveAPlenum",
            [](LoopNetwork& n) { data_of<Pipe>(n, "cold").outlet_elevation_m = 0.1; }, 7,
            "the connection lies at 0.1 m, outside plenum bottom"),
        at_connection(
            "ParallelNumbersDiffer",
            [](LoopNetwork& n) { n.components[index_of(n, "hot")].count = 1; }, 3,
            "hot stands for 1 and boiler for 2 in parallel"),
        at_component(
            "SideWithoutAPosition",
            [](LoopNetwork& n) { data_of<Pipe>(n, "hot").side_position = std::nullopt; }, "hot",
            "side_position is required"),
        at_component(
            "PositionWithoutASide",
            [](LoopNetwork& n) { data_of<Pipe>(n, "cold").side_position = 0.5; }, "cold",
            "no connection uses the side end"),
        at_component(
            "InletNotConnected", [](LoopNetwork& n) { n.connections.erase(n.connections.begin()); },
            "core", "inlet connected 0 times instead of once"),
        at_component(
            "OutletConnectedTwice", [](LoopNetwork& n) { connect(n, "cold.outlet", "bottom"); },
            "cold", "outlet connected 2 times instead of once"),
        at_component(
            "BoundaryConnectedTwice",
            [](LoopNetwork& n) {
                data_of<Pipe>(n, "cold").side_position = 0.5;
                connect(n, "cold.side", "pressure");
            },
            "pressure", "connected 2 times instead of once"),
        at_component(
            "TheLoopRunsTheWrongWay",
            [](LoopNetwork& n) {
                // The core turned round: its outlet feeds the bottom and its inlet hangs at the
                // top.
                data_of<Core>(n, "core").outlet_elevation_m = std::nullopt;
                n.connections[0] = {
                    .from = {.component = index_of(n, "core"), .kind = EndKind::outlet},
                    .to = {.component = index_of(n, "bottom"), .kind = EndKind::volume}};
                n.connections[1] = {
                    .from = {.component = index_of(n, "top"), .kind = EndKind::volume},
                    .to = {.component = index_of(n, "core"), .kind = EndKind::inlet}};
                data_of<Plenum>(n, "top").bottom_elevation_m = 0.0;
            },
            "core", "no path leads from its outlet back to its inlet"),
        at_component(
            "AComponentByItself",
            [](LoopNetwork& n) {
                n.components.push_back({.name = "ring", .count = 1, .data = pipe(1.0, 2.0, 2.0)});
                connect(n, "ring.outlet", "ring.inlet");
            },
            "ring", "its circuit has no place that sets the pressure"),
        at_connection(
            "AnInletAsStart",
            [](LoopNetwork& n) { std::swap(n.connections[6].from, n.connections[6].to); }, 6,
            "from names cold.inlet; an inlet belongs in to"),
        at_connection(
            "AnOutletAsEnd",
            [](LoopNetwork& n) { std::swap(n.connections[1].from, n.connections[1].to); }, 1,
            "to names core.outlet; an outlet belongs in from"),
        at_component(
            "SectorsAwayFromTheCore",
            [](LoopNetwork& n) {
                n.components.push_back({.name = "drum",
                                        .count = 1,
                                        .data = Plenum{.volume_m3 = 1.0,
                                                       .bottom_elevation_m = 7.0,
                                                       .top_elevation_m = 9.0,
                                                       .sectors = sectors({"surge"})}});
                n.connections.back().to.component = n.components.size() - 1;
                n.components.push_back({.name = "last", .count = 1, .data = pipe(1.0, 8.0, 8.0)});
                connect(n, "drum", "last.inlet");
                connect(n, "last.outlet", "pressure");
            },
            "drum", "a plenum with sectors borders the core"),
        at_component(
            "SectorsOfAnUnknownComponent",
            [](LoopNetwork& n) { data_of<Plenum>(n, "top").sectors = sectors({"warm"}); }, "top",
            "'warm' is not a loop's component"),
        at_component(
            "SectorsOfTheCore",
            [](LoopNetwork& n) { data_of<Plenum>(n, "top").sectors = sectors({"core"}); }, "top",
            "'core' is not a loop's component"),
        at_component(
            "SectorsOfAComponentElsewhere",
            [](LoopNetwork& n) { data_of<Plenum>(n, "top").sectors = sectors({"cold"}); }, "top",
            "cold is connected 0 times to the plenum instead of once"),
        at_component(
            "SectorsNamedTwice",
            [](LoopNetwork& n) { data_of<Plenum>(n, "top").sectors = sectors({"hot", "hot"}); },
            "top", "hot is named more than once"),
        at_component(
            "SectorsOfMergedLoopsBesideAnother",
            [](LoopNetwork& n) {
                data_of<Plenum>(n, "top").sectors = sectors({"hot", "vent"});
                n.components.push_back({.name = "vent", .count = 1, .data = pipe(9.0, 4.0, 0.0)});
                connect(n, "top", "vent.inlet");
                connect(n, "vent.outlet", "bottom");
            },
            "top", "hot stands for 2 loops"),
        {.name = "NoPumpForTheCoreFlow",
         .make = [](LoopNetwork& n) { data_of<Pump>(n, "pump").drives_core_flow = false; },
         .component = {},
         .connection = std::nullopt,
         .message = "no pump of the core's circuit drives the core flow"},
        at_component(
            "AClosedValveHoldsTheTemperature",
            [](LoopNetwork& n) {
                n.components.push_back({.name = "valve",
                                        .count = 2,
                                        .data = Valve{.elevation_m = 4.0,
                                                      .volume_m3 = 0.1,
                                                      .flow_area_m2 = 0.1,
                                                      .loss_coefficient = 1.0,
                                                      .opening = 0.0,
                                                      .holds_temperature = true}});
                n.components.push_back({.name = "after", .count = 2, .data = pipe(9.0, 4.0, 4.0)});
                n.components.push_back({.name = "before", .count = 2, .data = pipe(9.0, 4.0, 4.0)});
                data_of<Pipe>(n, "cold").inlet_elevation_m = 4.0;
                data_of<Pipe>(n, "suction").side_position = 1.0;
                data_of<Pipe>(n, "cold").side_position = 0.0;
                connect(n, "suction.side", "before.inlet");
                connect(n, "before.outlet", "valve.inlet");
                connect(n, "valve.outlet", "after.inlet");
                connect(n, "after.outlet", "cold.side");
            },
            "valve", "holds the temperature and is closed"),
        at_component(
            "AValveOfAnotherCircuitHoldsTheTemperature",
            [](LoopNetwork& n) {
                n.components.push_back(
                    {.name = "source",
                     .count = 1,
                     .data = WaterSource{.flow_kg_per_s = 1.0, .enthalpy_j_per_kg = 2.0e5}});
                n.components.push_back({.name = "before", .count = 1, .data = pipe(9.0, 4.0, 4.0)});
                n.components.push_back({.name = "valve",
                                        .count = 1,
                                        .data = Valve{.elevation_m = 4.0,
                                                      .volume_m3 = 0.1,
                                                      .flow_area_m2 = 0.1,
                                                      .loss_coefficient = 1.0,
                                                      .holds_temperature = true}});
                n.components.push_back({.name = "after", .count = 1, .data = pipe(9.0, 4.0, 4.0)});
                n.components.push_back(
                    {.name = "end", .count = 1, .data = PressureBoundary{.pressure_pa = 6.0e5}});
                connect(n, "source", "before.inlet");
                connect(n, "before.outlet", "valve.inlet");
                connect(n, "valve.outlet", "after.inlet");
                connect(n, "after.outlet", "end");
            },
            "valve", "only in the circuit of the core")};
}

// One loop that stands for several may have the plenum to itself.
TEST(LoopNetwork, MergedLoopsAloneMayHaveSectors) {
    LoopNetwork network = valid_network();
    data_of<Plenum>(network, "top").sectors = sectors({"hot"});
    EXPECT_TRUE(check_network(network).empty()) << text_of(check_network(network));
}

INSTANTIATE_TEST_SUITE_P(Rules, OneMistake, testing::ValuesIn(mistakes()),
                         [](const testing::TestParamInfo<Mistake>& param_info) {
                             return param_info.param.name;
                         });

// A pump between two plena leaves its connections without length: one fault at each.
TEST(LoopNetwork, AConnectionNeedsAComponentWithLength) {
    LoopNetwork network = valid_network();
    network.components[index_of(network, "suction")].data =
        Plenum{.volume_m3 = 1.0, .bottom_elevation_m = 3.0, .top_elevation_m = 6.0};
    network.connections[4].to.kind = EndKind::volume;
    network.connections[5].from.kind = EndKind::volume;
    const std::vector<NetworkFault> faults = check_network(network);
    ASSERT_EQ(faults.size(), 1U) << text_of(faults);
    EXPECT_EQ(faults[0].connection, 5U);
    EXPECT_TRUE(faults[0].message.contains("suction and pump are joined directly"));
}

// The number of each kind, on networks without that kind or with two.
TEST(LoopNetwork, OneCoreOnePressureBoundaryAndAtLeastOneOfTheOthers) {
    const auto messages = [](const LoopNetwork& network) {
        return text_of(check_network(network));
    };
    const std::string none = messages(LoopNetwork{});
    EXPECT_TRUE(none.contains("0 components of kind core; exactly one")) << none;
    EXPECT_TRUE(none.contains("0 components of kind pressure_boundary or pressurizer; exactly one"))
        << none;
    EXPECT_TRUE(none.contains("no component of kind steam_generator")) << none;
    EXPECT_TRUE(none.contains("no component of kind pump")) << none;

    LoopNetwork twice = valid_network();
    twice.components.push_back({.name = "core2", .count = 1, .data = Core{}});
    const std::string two = messages(twice);
    EXPECT_TRUE(two.contains("2 components of kind core; exactly one")) << two;
}

TEST(LoopNetwork, APressurizerStandsInThePlaceOfThePressureBoundary) {
    LoopNetwork network = valid_network();
    network.components[index_of(network, "pressure")].data = vessel();
    EXPECT_TRUE(check_network(network).empty()) << text_of(check_network(network));
    network.components.push_back({.name = "line", .count = 1, .data = pipe(1.0, 4.0, 4.0)});
    network.components.push_back({.name = "other", .count = 1, .data = PressureBoundary{}});
    connect(network, "line.outlet", "other");
    connect(network, "top", "line.inlet");
    const std::string second = text_of(check_network(network));
    EXPECT_TRUE(second.contains("the pressure of its circuit is already set at")) << second;
}

// Each rule of a pressurizer broken once gives one fault, at the vessel.
TEST(LoopNetwork, APressurizersDataAreChecked) {
    const std::vector<std::pair<std::function<void(Pressurizer&)>, std::string>> cases{
        {[](Pressurizer& v) { v.water_volume_m3 = 10.0; },
         "a vessel full of water needs water_temperature"},
        {[](Pressurizer& v) { v.water_volume_m3 = 10.5; }, "is above volume 10 m^3"},
        {[](Pressurizer& v) { v.water_temperature_k = 400.0; }, "both are saturated"},
        {[](Pressurizer& v) { v.proportional_heaters.full_at_pa = 15.6e6; },
         "proportional_heaters: full_at 15600000 Pa is not below none_at"},
        {[](Pressurizer& v) { v.backup_heaters.full_at_pa = 15.3e6; }, "backup_heaters: full_at"},
        {[](Pressurizer& v) { v.spray.full_at_pa = 15.7e6; }, "spray: full_at 15700000 Pa is not "
                                                              "above none_at"},
        {[](Pressurizer& v) { v.relief_valves.full_at_pa = 16.1e6; }, "relief_valves: full_at"},
        {[](Pressurizer& v) { v.safety_valves.full_at_pa = 17.1e6; }, "safety_valves: full_at"},
        {[](Pressurizer& v) { v.spray_from = {"warm"}; }, "spray: 'warm' is not a pipe"},
        {[](Pressurizer& v) { v.spray_from = {"pump"}; }, "spray: 'pump' is not a pipe"},
        {[](Pressurizer& v) { v.spray_from = {"cold", "cold"}; },
         "spray: cold is named more than once"},
        {[](Pressurizer& v) {
             v.relief_valves.capacity = 0.0;
             v.safety_valves.capacity = 0.0;
         },
         "no valve lets steam into it"},
        {[](Pressurizer& v) { v.relief_tank->water_volume_m3 = 10.0; },
         "relief_tank: water_volume 10 m^3 is not below"},
        {[](Pressurizer& v) { v.relief_tank->temperature_k = 200.0; }, "relief_tank: "},
        {[](Pressurizer& v) { v.relief_tank->pressure_pa = 1.0e4; },
         "is not above that of the vapour"},
        {[](Pressurizer& v) { v.relief_tank->rupture_pressure_pa = 1.0e5; },
         "relief_tank: rupture_pressure"}};
    for (const auto& [change, message] : cases) {
        LoopNetwork network = valid_network();
        const std::size_t place = index_of(network, "pressure");
        Pressurizer data = vessel();
        change(data);
        network.components[place].data = data;
        const std::vector<NetworkFault> faults = check_network(network);
        ASSERT_EQ(faults.size(), 1U) << message << ": " << text_of(faults);
        EXPECT_EQ(faults[0].component, place);
        EXPECT_TRUE(faults[0].message.contains(message)) << faults[0].message;
    }
}

TEST(LoopNetwork, EndsAreFoundByName) {
    const LoopNetwork network = valid_network();
    const auto found = [&](std::string_view text) {
        const auto end = find_end(network.components, text);
        return end ? std::optional(*end) : std::nullopt;
    };
    const auto is = [&](std::string_view text, std::string_view component, EndKind kind) {
        const std::optional<ComponentEnd> end = found(text);
        return end && end->component == index_of(network, component) && end->kind == kind;
    };
    EXPECT_TRUE(is("hot.inlet", "hot", EndKind::inlet));
    EXPECT_TRUE(is("pump.outlet", "pump", EndKind::outlet));
    EXPECT_TRUE(is("cold.side", "cold", EndKind::side));
    EXPECT_TRUE(is("top", "top", EndKind::volume));
    EXPECT_TRUE(is("pressure", "pressure", EndKind::volume));

    const auto message = [&](std::string_view text) {
        const auto end = find_end(network.components, text);
        return end ? std::string{} : end.error();
    };
    EXPECT_EQ(message("warm.inlet"), "'warm.inlet': there is no component 'warm'");
    EXPECT_EQ(message(""), "'': there is no component ''");
    EXPECT_EQ(message("top.inlet"), "'top.inlet': top has no ends; write its name alone");
    EXPECT_EQ(message("hot"), "'hot': the ends of hot are inlet, outlet and side");
    EXPECT_EQ(message("pump.side"), "'pump.side': the ends of pump are inlet and outlet");
    EXPECT_EQ(message("core.top.inlet"), "'core.top.inlet': the ends of core are inlet and outlet");
}

} // namespace
