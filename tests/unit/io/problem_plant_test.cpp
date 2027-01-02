// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The plant document of the problem input (docs/contracts/problem_input.md §9a, §10 item 20): how
// a loop is read, and one diagnostic, with its place, for each rule broken once. The rules of the
// network itself are swept in plant/loop_network_test.cpp.

#include "nts/common/diagnostic.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/th/metal_wall.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace {

using nts::Problem;
using nts::plant::Component;
using nts::plant::EndKind;
using nts::plant::LoopNetwork;
using nts::test::all_text;
using nts::test::expect_one;
using nts::test::FixtureDataset;
using nts::test::FixtureExternalLink;
using nts::test::FixtureGroup;
using nts::test::float64_array;
using nts::test::float64_scalar;
using nts::test::has_diagnostic;
using nts::test::has_entry_diagnostic;
using nts::test::integer_scalar;
using nts::test::ProblemTest;
using nts::test::string_array;
using nts::test::string_scalar;

FixtureGroup component(const std::string& kind) {
    FixtureGroup group;
    group.attributes["kind"] = kind;
    return group;
}

FixtureGroup pipe(double length, double inlet, double outlet) {
    FixtureGroup group = component("pipe");
    group.datasets["length"] = float64_scalar(length, "m");
    group.datasets["flow_area"] = float64_scalar(0.4, "m^2");
    group.datasets["loss_coefficient"] = float64_scalar(0.3, "1");
    group.datasets["inlet_elevation"] = float64_scalar(inlet, "m");
    group.datasets["outlet_elevation"] = float64_scalar(outlet, "m");
    group.datasets["cells"] = integer_scalar(3);
    return group;
}

FixtureGroup plenum(double volume, double bottom, double top) {
    FixtureGroup group = component("plenum");
    group.datasets["volume"] = float64_scalar(volume, "m^3");
    group.datasets["bottom_elevation"] = float64_scalar(bottom, "m");
    group.datasets["top_elevation"] = float64_scalar(top, "m");
    return group;
}

// Points of argument and value, row by row.
FixtureDataset points(std::vector<double> values) {
    const std::size_t rows = values.size() / 2;
    return float64_array(std::move(values), {rows, 2}, "1");
}

// A curve with the value `still` at a rotor at rest in forward flow.
FixtureGroup curve(double still) {
    FixtureGroup group;
    group.datasets["by_speed"] = points({-1.0, 3.0, 0.0, 1.5, 1.0, 1.0});
    group.datasets["by_forward_flow"] = points({0.0, still, 1.0, 1.0});
    group.datasets["by_reversed_flow"] = points({-1.0, 3.0, 0.0, 1.25});
    return group;
}

FixtureGroup steam_generator() {
    FixtureGroup group = component("steam_generator");
    group.datasets["tube_count"] = integer_scalar(120);
    group.datasets["tube_inner_diameter"] = float64_scalar(0.02, "m");
    group.datasets["tube_length"] = float64_scalar(9.0, "m");
    group.datasets["tube_cells"] = integer_scalar(6);
    group.datasets["inlet_plenum_volume"] = float64_scalar(1.5, "m^3");
    group.datasets["outlet_plenum_volume"] = float64_scalar(1.75, "m^3");
    group.datasets["loss_coefficient"] = float64_scalar(12.0, "1");
    group.datasets["conductance"] = float64_scalar(2.0e6, "W K^-1");
    group.datasets["nozzle_elevation"] = float64_scalar(1.5, "m");
    group.datasets["tube_sheet_elevation"] = float64_scalar(2.0, "m");
    group.datasets["tube_top_elevation"] = float64_scalar(6.0, "m");
    return group;
}

FixtureGroup pump() {
    FixtureGroup group = component("pump");
    group.datasets["elevation"] = float64_scalar(1.0, "m");
    group.datasets["volume"] = float64_scalar(0.5, "m^3");
    group.datasets["rated_head"] = float64_scalar(40.0, "m");
    group.datasets["rated_flow"] = float64_scalar(1.6, "m^3 s^-1");
    group.datasets["rated_speed"] = float64_scalar(150.0, "rad s^-1");
    group.datasets["rated_torque"] = float64_scalar(5000.0, "N m");
    group.datasets["rated_density"] = float64_scalar(750.0, "kg m^-3");
    group.datasets["inertia"] = float64_scalar(200.0, "kg m^2");
    group.groups["head_curve"] = curve(-1.0);
    group.groups["torque_curve"] = curve(-0.75);
    return group;
}

FixtureGroup wall(const std::string& material) {
    FixtureGroup group;
    group.datasets["area"] = float64_scalar(20.0, "m^2");
    group.datasets["thickness"] = float64_scalar(0.06, "m");
    group.datasets["material"] = string_scalar(material);
    group.datasets["layers"] = integer_scalar(12);
    group.datasets["heat_transfer_coefficient"] = float64_scalar(3.0e4, "W m^-2 K^-1");
    return group;
}

FixtureGroup sectors() {
    FixtureGroup group;
    group.datasets["component"] = string_array({"hot"});
    group.datasets["direction"] = float64_array({22.0}, {1}, "degree");
    group.datasets["mixing_width"] = float64_scalar(0.2, "1");
    return group;
}

// The feedback 1 problem of the thermal-hydraulic tests, whose heated length is 0.5 m, in a loop
// of two equal halves: bottom, core, top, hot, boiler, suction, pump, cold.
class PlantTest : public ProblemTest {
protected:
    void SetUp() override {
        settings().datasets["feedback"] = integer_scalar(1);
        nts::test::add_thermal_hydraulics(reactor());
        nts::test::make_feedback_operating_state(operating_state());
        auto& parts = components();
        parts["bottom"] = plenum(2.0, -1.0, 0.0);
        parts["core"] = component("core");
        parts["top"] = plenum(3.0, 0.5, 1.5);
        parts["hot"] = pipe(4.0, 1.0, 1.5);
        parts["hot"].datasets["side_position"] = float64_scalar(0.25, "1");
        parts["boiler"] = steam_generator();
        parts["suction"] = pipe(3.0, 1.5, 1.0);
        parts["pump"] = pump();
        parts["cold"] = pipe(5.0, 1.0, 0.0);
        for (const char* name : {"hot", "boiler", "suction", "pump", "cold"}) {
            parts[name].datasets["count"] = integer_scalar(2);
        }
        parts["pressure"] = component("pressure_boundary");
        parts["pressure"].datasets["insurge_enthalpy"] = float64_scalar(1.6e6, "J kg^-1");
        set_connections({"bottom", "core.outlet", "top", "hot.outlet", "boiler.outlet",
                         "suction.outlet", "pump.outlet", "cold.outlet", "hot.side"},
                        {"core.inlet", "top", "hot.inlet", "boiler.inlet", "suction.inlet",
                         "pump.inlet", "cold.inlet", "bottom", "pressure"});
    }

    std::map<std::string, FixtureGroup>& components() {
        return document("plant").groups["components"].groups;
    }
    void set_connections(std::vector<std::string> from, std::vector<std::string> to) {
        FixtureGroup& group = document("plant").groups["connections"];
        group.datasets["from"] = string_array(std::move(from));
        group.datasets["to"] = string_array(std::move(to));
    }
};

const Component& named(const LoopNetwork& network, std::string_view name) {
    return *std::ranges::find(network.components, name, &Component::name);
}

TEST_F(PlantTest, EveryValueReachesItsPlace) {
    const Problem problem = accepted();
    ASSERT_TRUE(problem.input.loop_network.has_value());
    const LoopNetwork network = problem.input.loop_network.value_or(LoopNetwork{});
    ASSERT_EQ(network.components.size(), 9U);

    const Component& hot = named(network, "hot");
    EXPECT_EQ(hot.count, 2U);
    const auto& hot_pipe = std::get<nts::plant::Pipe>(hot.data);
    EXPECT_EQ(hot_pipe.length_m, 4.0);
    EXPECT_EQ(hot_pipe.flow_area_m2, 0.4);
    EXPECT_EQ(hot_pipe.loss_coefficient, 0.3);
    EXPECT_EQ(hot_pipe.inlet_elevation_m, 1.0);
    EXPECT_EQ(hot_pipe.outlet_elevation_m, 1.5);
    EXPECT_EQ(hot_pipe.cells, 3U);
    EXPECT_EQ(hot_pipe.side_position, 0.25);
    EXPECT_FALSE(std::get<nts::plant::Pipe>(named(network, "cold").data).side_position);

    const Component& top = named(network, "top");
    EXPECT_EQ(top.count, 1U); // the default
    const auto& top_plenum = std::get<nts::plant::Plenum>(top.data);
    EXPECT_EQ(top_plenum.volume_m3, 3.0);
    EXPECT_EQ(top_plenum.bottom_elevation_m, 0.5);
    EXPECT_EQ(top_plenum.top_elevation_m, 1.5);

    const auto& boiler = std::get<nts::plant::SteamGenerator>(named(network, "boiler").data);
    EXPECT_EQ(boiler.tube_count, 120U);
    EXPECT_EQ(boiler.tube_inner_diameter_m, 0.02);
    EXPECT_EQ(boiler.tube_length_m, 9.0);
    EXPECT_EQ(boiler.tube_cells, 6U);
    EXPECT_EQ(boiler.inlet_plenum_volume_m3, 1.5);
    EXPECT_EQ(boiler.outlet_plenum_volume_m3, 1.75);
    EXPECT_EQ(boiler.loss_coefficient, 12.0);
    EXPECT_EQ(boiler.conductance_w_per_k, 2.0e6);
    EXPECT_EQ(boiler.nozzle_elevation_m, 1.5);
    EXPECT_EQ(boiler.tube_sheet_elevation_m, 2.0);
    EXPECT_EQ(boiler.tube_top_elevation_m, 6.0);

    const auto& pump_data = std::get<nts::plant::Pump>(named(network, "pump").data);
    EXPECT_EQ(pump_data.elevation_m, 1.0);
    EXPECT_EQ(pump_data.volume_m3, 0.5);
    EXPECT_EQ(pump_data.rated_head_m, 40.0);
    EXPECT_EQ(pump_data.rated_flow_m3_per_s, 1.6);
    EXPECT_EQ(pump_data.rated_speed_rad_per_s, 150.0);
    EXPECT_EQ(pump_data.rated_torque_n_m, 5000.0);
    EXPECT_EQ(pump_data.rated_density_kg_per_m3, 750.0);
    EXPECT_EQ(pump_data.inertia_kg_m2, 200.0);
    using Points = std::vector<nts::plant::CurvePoint>;
    EXPECT_EQ(pump_data.head.by_speed, (Points{{-1.0, 3.0}, {0.0, 1.5}, {1.0, 1.0}}));
    EXPECT_EQ(pump_data.head.by_forward_flow, (Points{{0.0, -1.0}, {1.0, 1.0}}));
    EXPECT_EQ(pump_data.head.by_reversed_flow, (Points{{-1.0, 3.0}, {0.0, 1.25}}));
    EXPECT_EQ(pump_data.torque.by_forward_flow, (Points{{0.0, -0.75}, {1.0, 1.0}}));

    const auto& core = std::get<nts::plant::Core>(named(network, "core").data);
    EXPECT_NEAR(core.outlet_elevation_m.value_or(0.0), 0.5, 1e-15);
    EXPECT_EQ(std::get<nts::plant::PressureBoundary>(named(network, "pressure").data)
                  .insurge_enthalpy_j_per_kg,
              1.6e6);

    ASSERT_EQ(network.connections.size(), 9U);
    const nts::plant::Connection& surge = network.connections[8];
    EXPECT_EQ(network.components[surge.from.component].name, "hot");
    EXPECT_EQ(surge.from.kind, EndKind::side);
    EXPECT_EQ(network.components[surge.to.component].name, "pressure");
    EXPECT_EQ(surge.to.kind, EndKind::volume);
}

TEST_F(PlantTest, SectorsWallsAndTheCoresInletLossAreRead) {
    components()["top"].groups["sectors"] = sectors();
    components()["hot"].groups["walls"].groups["steel"] = wall("stainless_steel");
    components()["boiler"].groups["walls"].groups["tubes"] = wall("inconel");
    components()["core"].groups["walls"].groups["barrel"] = wall("stainless_steel");
    components()["core"].datasets["inlet_loss_coefficient"] = float64_scalar(4.5, "1");
    components()["core"].datasets["inlet_flow_area"] = float64_scalar(5.0, "m^2");
    const Problem problem = accepted();
    const LoopNetwork network = problem.input.loop_network.value_or(LoopNetwork{});
    ASSERT_EQ(network.components.size(), 9U);
    const auto& top = std::get<nts::plant::Plenum>(named(network, "top").data);
    ASSERT_TRUE(top.sectors.has_value());
    const nts::plant::Sectors read = top.sectors.value_or(nts::plant::Sectors{});
    EXPECT_EQ(read.component, std::vector<std::string>{"hot"});
    EXPECT_EQ(read.direction_degree, std::vector<double>{22.0});
    EXPECT_EQ(read.mixing_width, 0.2);
    EXPECT_FALSE(std::get<nts::plant::Plenum>(named(network, "bottom").data).sectors);
    ASSERT_EQ(named(network, "hot").walls.size(), 1U);
    const nts::th::MetalWall steel = named(network, "hot").walls.front();
    EXPECT_EQ(steel.area_m2, 20.0);
    EXPECT_EQ(steel.thickness_m, 0.06);
    EXPECT_EQ(steel.material, nts::th::WallMaterial::stainless_steel);
    EXPECT_EQ(steel.layers, 12U);
    EXPECT_EQ(steel.heat_transfer_coefficient_w_per_m2_k, 3.0e4);
    ASSERT_EQ(named(network, "boiler").walls.size(), 1U);
    EXPECT_EQ(named(network, "boiler").walls.front().material, nts::th::WallMaterial::inconel);
    EXPECT_EQ(named(network, "core").walls.size(), 1U);
    const auto& core = std::get<nts::plant::Core>(named(network, "core").data);
    EXPECT_EQ(core.inlet_loss_coefficient, 4.5);
    EXPECT_EQ(core.inlet_flow_area_m2, 5.0);
}

TEST_F(PlantTest, WallsOfTheCoreNeedABypass) {
    components()["core"].groups["walls"].groups["barrel"] = wall("stainless_steel");
    auto& hydraulics = reactor().groups["thermal_hydraulics"].datasets;
    hydraulics["bypass_fraction"] = float64_scalar(0.0, "1");
    hydraulics.erase("bypass_flow_area");
    hydraulics.erase("bypass_wetted_perimeter");
    expect_one(rejected(), "/plant/components/core/walls",
               "touch the water of the bypass, and it has none");
}

TEST_F(PlantTest, WithoutAPlantThereIsNoNetwork) {
    problem().groups.erase("plant");
    const Problem loaded = accepted();
    EXPECT_FALSE(loaded.input.loop_network.has_value());
    EXPECT_TRUE(loaded.input.document_files.at(static_cast<std::size_t>(nts::InputDocument::plant))
                    .empty());
}

TEST_F(PlantTest, ALinkedPlantIsReadAndReportedInItsFile) {
    link("plant", "plant.h5");
    const Problem loaded = accepted();
    ASSERT_TRUE(loaded.input.loop_network.has_value());
    EXPECT_EQ(loaded.input.document_files.at(static_cast<std::size_t>(nts::InputDocument::plant)),
              directory() / "plant.h5");
}

TEST_F(PlantTest, AnotherKindOfDocumentIsNoPlant) {
    document("plant").attributes["document"] = std::string("settings");
    expect_one(rejected(), "/plant@document", "document kind 'settings' is not 'plant'");
}

TEST_F(PlantTest, AFaultOfALinkedPlantNamesItsFile) {
    components()["cold"].datasets["length"] = float64_scalar(0.5, "m");
    link("plant", "plant.h5");
    const nts::Diagnostics diagnostics = rejected();
    expect_one(diagnostics, "/components/cold", "is shorter than");
    EXPECT_EQ(diagnostics.front().file, (directory() / "plant.h5").string());
}

// ----- One broken rule, one diagnostic ------------------------------------------------------

using Parts = std::map<std::string, FixtureGroup>;

struct BrokenRule {
    std::string name;
    std::function<void(Parts&)> make; // on the components
    std::string location;             // below /plant/components
    std::string message;
};

class OneBrokenRule : public PlantTest, public testing::WithParamInterface<BrokenRule> {};

TEST_P(OneBrokenRule, GivesOneDiagnostic) {
    GetParam().make(components());
    expect_one(rejected(), "/plant/components/" + GetParam().location, GetParam().message);
}

BrokenRule wrong_number(const std::string& part, const std::string& dataset, double value,
                        const std::string& units, const std::string& message) {
    std::string name = part + "_" + dataset;
    return {
        .name = std::move(name),
        .make = [=](Parts& parts) { parts[part].datasets[dataset] = float64_scalar(value, units); },
        .location = part + "/" + dataset,
        .message = message};
}

BrokenRule wrong_integer(const std::string& part, const std::string& dataset, std::int64_t value,
                         const std::string& message) {
    return {.name = part + "_" + dataset,
            .make = [=](Parts& parts) { parts[part].datasets[dataset] = integer_scalar(value); },
            .location = part + "/" + dataset,
            .message = message};
}

BrokenRule wrong_branch(const std::string& name, const std::string& branch,
                        const FixtureDataset& points_of_branch, const std::string& message) {
    return {.name = name,
            .make =
                [=](Parts& parts) {
                    parts["pump"].groups["torque_curve"].datasets[branch] = points_of_branch;
                },
            .location = "pump/torque_curve/" + branch,
            .message = message};
}

constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity = std::numeric_limits<double>::infinity();

INSTANTIATE_TEST_SUITE_P(
    Values, OneBrokenRule,
    testing::Values(
        wrong_number("hot", "length", 0.0, "m", "0 m is not finite and positive"),
        wrong_number("hot", "flow_area", -0.4, "m^2", "is not finite and positive"),
        wrong_number("hot", "loss_coefficient", -0.1, "1", "is not finite and non-negative"),
        wrong_number("hot", "inlet_elevation", nan_value, "m", "is not finite"),
        wrong_number("hot", "outlet_elevation", infinity, "m", "is not finite"),
        wrong_number("hot", "side_position", 1.5, "1", "is not in [0, 1]"),
        wrong_integer("hot", "cells", 0, "value 0 is not at least 1"),
        wrong_integer("hot", "count", 0, "value 0 is not at least 1"),
        wrong_number("top", "volume", 0.0, "m^3", "is not finite and positive"),
        wrong_number("top", "bottom_elevation", nan_value, "m", "is not finite"),
        wrong_number("top", "top_elevation", nan_value, "m", "is not finite"),
        wrong_integer("boiler", "tube_count", 0, "value 0 is not at least 1"),
        wrong_integer("boiler", "tube_cells", 5, "value 5 is not even"),
        wrong_number("boiler", "tube_inner_diameter", 0.0, "m", "is not finite and positive"),
        wrong_number("boiler", "tube_length", 0.0, "m", "is not finite and positive"),
        wrong_number("boiler", "inlet_plenum_volume", 0.0, "m^3", "is not finite and positive"),
        wrong_number("boiler", "outlet_plenum_volume", 0.0, "m^3", "is not finite and positive"),
        wrong_number("boiler", "loss_coefficient", -1.0, "1", "is not finite and non-negative"),
        wrong_number("boiler", "conductance", 0.0, "W K^-1", "is not finite and positive"),
        wrong_number("boiler", "nozzle_elevation", nan_value, "m", "is not finite"),
        wrong_number("boiler", "tube_sheet_elevation", nan_value, "m", "is not finite"),
        wrong_number("boiler", "tube_top_elevation", nan_value, "m", "is not finite"),
        wrong_number("pump", "elevation", nan_value, "m", "is not finite"),
        wrong_number("pump", "volume", 0.0, "m^3", "is not finite and positive"),
        wrong_number("pump", "rated_head", 0.0, "m", "is not finite and positive"),
        wrong_number("pump", "rated_flow", 0.0, "m^3 s^-1", "is not finite and positive"),
        wrong_number("pump", "rated_speed", 0.0, "rad s^-1", "is not finite and positive"),
        wrong_number("pump", "rated_torque", 0.0, "N m", "is not finite and positive"),
        wrong_number("pump", "rated_density", 0.0, "kg m^-3", "is not finite and positive"),
        wrong_number("pump", "inertia", 0.0, "kg m^2", "is not finite and positive"),
        wrong_number("pressure", "insurge_enthalpy", 0.0, "J kg^-1", "is not finite and positive")),
    [](const testing::TestParamInfo<BrokenRule>& param_info) { return param_info.param.name; });

INSTANTIATE_TEST_SUITE_P(
    Curves, OneBrokenRule,
    testing::Values(wrong_branch("StartsLate", "by_speed", points({-0.9, 3.0, 1.0, 1.0}),
                                 "the arguments do not rise from -1 to 1"),
                    wrong_branch("EndsEarly", "by_forward_flow", points({0.0, -1.0, 0.9, 1.0}),
                                 "the arguments do not rise from 0 to 1"),
                    wrong_branch("FallsBack", "by_reversed_flow",
                                 points({-1.0, 3.0, -0.4, 2.0, -0.5, 1.9, 0.0, 1.25}),
                                 "the arguments do not rise from -1 to 0"),
                    wrong_branch("RepeatsAnArgument", "by_reversed_flow",
                                 points({-1.0, 3.0, -0.5, 2.0, -0.5, 1.9, 0.0, 1.25}),
                                 "the arguments do not rise from -1 to 0"),
                    wrong_branch("NotFinite", "by_reversed_flow",
                                 points({-1.0, 3.0, 0.0, nan_value}), "a value is not finite"),
                    wrong_branch("RatedPointNotOne", "by_speed", points({-1.0, 3.0, 1.0, 1.1}),
                                 "the value at the rated point, argument 1, is 1.1, not 1"),
                    wrong_branch("ForwardBranchApart", "by_forward_flow",
                                 points({0.0, -1.0, 1.0, 0.9}),
                                 "the value at argument 1 is 0.9, that of by_speed is 1"),
                    wrong_branch("ReversedBranchApart", "by_reversed_flow",
                                 points({-1.0, 2.9, 0.0, 1.25}),
                                 "the value at argument -1 is 2.9, that of by_speed is 3"),
                    wrong_branch("OnePoint", "by_speed", float64_array({1.0, 1.0}, {1, 2}, "1"),
                                 "shape [1, 2] is not [n, 2]"),
                    wrong_branch("NotPairs", "by_speed", float64_array({-1.0, 0.0, 1.0}, {3}, "1"),
                                 "shape [3] is not [n, 2]")),
    [](const testing::TestParamInfo<BrokenRule>& param_info) { return param_info.param.name; });

INSTANTIATE_TEST_SUITE_P(
    Members, OneBrokenRule,
    testing::Values(
        BrokenRule{"UnknownKind",
                   [](Parts& parts) { parts["pump"].attributes["kind"] = std::string("turbine"); },
                   "pump@kind", "unknown component kind 'turbine'; expected pipe, plenum"},
        BrokenRule{"NoKind", [](Parts& parts) { parts["pump"].attributes.erase("kind"); },
                   "pump@kind", ""},
        BrokenRule{"MissingDataset", [](Parts& parts) { parts["cold"].datasets.erase("cells"); },
                   "cold/cells", "dataset is missing"},
        BrokenRule{"MissingCurve", [](Parts& parts) { parts["pump"].groups.erase("head_curve"); },
                   "pump/head_curve", "group is missing"},
        BrokenRule{
            "WrongUnitsOfACurve",
            [](Parts& parts) {
                parts["pump"].groups["torque_curve"].datasets["by_speed"].attributes["units"] =
                    std::string("m");
            },
            "pump/torque_curve/by_speed@units", "units 'm' are not the accepted '1'"},
        BrokenRule{
            "WrongUnits",
            [](Parts& parts) { parts["cold"].datasets["length"] = float64_scalar(5.0, "cm"); },
            "cold/length@units", "units 'cm' are not the accepted 'm'"},
        BrokenRule{
            "UnknownDataset",
            [](Parts& parts) { parts["cold"].datasets["diameter"] = float64_scalar(0.7, "m"); },
            "cold/diameter", "not a member of the problem input contract"},
        BrokenRule{"CoreWithData",
                   [](Parts& parts) { parts["core"].datasets["count"] = integer_scalar(1); },
                   "core/count", "not a member of the problem input contract"},
        BrokenRule{"BoundaryWithACount",
                   [](Parts& parts) { parts["pressure"].datasets["count"] = integer_scalar(2); },
                   "pressure/count", "not a member of the problem input contract"},
        BrokenRule{"LossWithoutItsArea",
                   [](Parts& parts) {
                       parts["core"].datasets["inlet_loss_coefficient"] = float64_scalar(1.0, "1");
                   },
                   "core", "inlet_loss_coefficient and inlet_flow_area are given together"},
        BrokenRule{"WallOfAnUnknownMaterial",
                   [](Parts& parts) { parts["hot"].groups["walls"].groups["w"] = wall("copper"); },
                   "hot/walls/w/material", "unknown material 'copper'"},
        BrokenRule{"WallWithoutLayers",
                   [](Parts& parts) {
                       parts["hot"].groups["walls"].groups["w"] = wall("inconel");
                       parts["hot"].groups["walls"].groups["w"].datasets["layers"] =
                           integer_scalar(0);
                   },
                   "hot/walls/w/layers", "value 0 is not at least 1"},
        BrokenRule{"WallWithoutMaterial",
                   [](Parts& parts) {
                       parts["hot"].groups["walls"].groups["w"] = wall("inconel");
                       parts["hot"].groups["walls"].groups["w"].datasets.erase("material");
                   },
                   "hot/walls/w/material", "dataset is missing"},
        BrokenRule{
            "WallsOfTheBoundary",
            [](Parts& parts) { parts["pressure"].groups["walls"].groups["w"] = wall("inconel"); },
            "pressure/walls", "not a member of the problem input contract"},
        BrokenRule{"MixingWidthOfZero",
                   [](Parts& parts) {
                       parts["top"].groups["sectors"] = sectors();
                       parts["top"].groups["sectors"].datasets["mixing_width"] =
                           float64_scalar(0.0, "1");
                   },
                   "top/sectors/mixing_width", "is not finite and positive"},
        BrokenRule{"DirectionsOfAnotherNumber",
                   [](Parts& parts) {
                       parts["top"].groups["sectors"] = sectors();
                       parts["top"].groups["sectors"].datasets["direction"] =
                           float64_array({22.0, 158.0}, {2}, "degree");
                   },
                   "top/sectors/direction", "shape [2] is not [1], one per component"},
        BrokenRule{"DirectionThatIsNoNumber",
                   [](Parts& parts) {
                       parts["top"].groups["sectors"] = sectors();
                       parts["top"].groups["sectors"].datasets["direction"] =
                           float64_array({nan_value}, {1}, "degree");
                   },
                   "top/sectors/direction", "a value is not finite"},
        BrokenRule{"SectorsOfAnotherComponent",
                   [](Parts& parts) { parts["bottom"].groups["sectors"] = sectors(); }, "bottom",
                   "hot is connected 0 times to the plenum instead of once"},
        BrokenRule{"HeightOfTheTubes",
                   [](Parts& parts) {
                       parts["boiler"].datasets["tube_length"] = float64_scalar(7.0, "m");
                   },
                   "boiler", "tube_length 7 m is shorter than the 8 m"}),
    [](const testing::TestParamInfo<BrokenRule>& param_info) { return param_info.param.name; });

// ----- The connections and the document as a whole ------------------------------------------

TEST_F(PlantTest, AnEndThatDoesNotExistIsNamedWithItsConnection) {
    document("plant").groups["connections"].datasets["to"].strings[3] = "kettle.inlet";
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/plant/connections/to", "index 3",
                                     "there is no component 'kettle'"));
}

TEST_F(PlantTest, AHeightThatDoesNotCloseIsNamedWithItsConnection) {
    components()["suction"].datasets["outlet_elevation"] = float64_scalar(0.8, "m");
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/plant/connections", "index 5",
                                     "suction.outlet lies at 0.8 m and pump.inlet at 1 m"));
}

// The core's outlet stands where the reactor document puts the top of the heated length.
TEST_F(PlantTest, TheCoreOutletStandsAtTheHeatedLength) {
    components()["top"].datasets["bottom_elevation"] = float64_scalar(0.6, "m");
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/plant/connections", "index 1",
                                     "the connection lies at 0.5 m, outside plenum top"));
}

TEST_F(PlantTest, AnOpenEndIsNamedAtItsComponent) {
    set_connections({"core.outlet", "top", "hot.outlet", "boiler.outlet", "suction.outlet",
                     "pump.outlet", "cold.outlet", "hot.side"},
                    {"top", "hot.inlet", "boiler.inlet", "suction.inlet", "pump.inlet",
                     "cold.inlet", "bottom", "pressure"});
    expect_one(rejected(), "/plant/components/core", "inlet connected 0 times instead of once");
}

TEST_F(PlantTest, AMissingKindIsReportedAtTheComponents) {
    components().erase("pressure");
    components()["hot"].datasets.erase("side_position");
    FixtureGroup& connections = document("plant").groups["connections"];
    for (const char* list : {"from", "to"}) {
        connections.datasets[list].strings.pop_back();
        connections.datasets[list].shape = {8};
    }
    expect_one(rejected(), "/plant/components", "0 components of kind pressure_boundary");
}

TEST_F(PlantTest, ConnectionListsOfTwoLengths) {
    FixtureDataset& to = document("plant").groups["connections"].datasets["to"];
    to.strings.pop_back();
    to.shape = {8};
    expect_one(rejected(), "/plant/connections/to", "8 entries do not match the 9 of from");
}

TEST_F(PlantTest, ConnectionsThatAreNoListOfStrings) {
    FixtureGroup& connections = document("plant").groups["connections"];
    connections.datasets["from"] = string_scalar("bottom");
    connections.datasets["to"] = float64_scalar(1.0, "1");
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/connections/from", "is not [M]"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/connections/to", "not a string dataset"));
}

TEST_F(PlantTest, MissingGroupsUnknownMembersAndLinks) {
    document("plant").groups.erase("connections");
    document("plant").datasets["note"] = string_scalar("loop");
    components()["a.b"] = component("core");
    document("plant").groups["components"].external_links["far"] =
        FixtureExternalLink{.file = "far.h5"};
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 4U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/connections", "group is missing"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/note", "not a member"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/components/a.b", "holds no '.'"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/plant/components/far", "an external link"));
}

// Without feedback the core has no coolant for a loop to carry.
TEST_F(PlantTest, APlantNeedsFeedback) {
    FixtureGroup plant = std::move(document("plant"));
    problem() = nts::test::make_valid_problem("library.h5");
    problem().groups["plant"] = std::move(plant);
    expect_one(rejected(), "/plant", "a plant needs feedback = 1");
}

// A transient of 1 s in steps of 0.5 s in the settings.
void add_transient(FixtureGroup& settings) {
    FixtureGroup& transient = settings.groups["transient"];
    transient.datasets["step_end_time"] = float64_array({1.0}, {1}, "");
    transient.datasets["step_size"] = float64_array({0.5}, {1}, "");
    transient.datasets["delayed_fractions"] = string_scalar("physical");
    for (auto& [name, dataset] : transient.datasets) {
        dataset.attributes.clear();
    }
}

TEST_F(PlantTest, TheKnobsOfThePlantAreRead) {
    add_transient(settings());
    const auto set = [this](const std::string& knob, const std::string& member,
                            const std::vector<double>& values, const std::string& units) {
        FixtureGroup& group = control_signals().groups["schedules"].groups[knob];
        group.datasets.clear();
        group.datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
        group.datasets[member] = float64_array(values, {2}, units);
    };
    set("heat_load", "fraction", {1.0, 0.0}, "1");
    set("flow", "fraction", {1.0, 0.9}, "1");
    set("pressure", "change", {0.0, -1.0e5}, "Pa");
    const nts::Problem loaded = accepted();
    const nts::KnobSchedules& schedules = loaded.input.control_signals.schedules;
    const auto values_of = [](const std::optional<nts::KnobTable>& table) {
        return table ? table->value : std::vector<double>{};
    };
    EXPECT_EQ(values_of(schedules.heat_load_fraction), (std::vector<double>{1.0, 0.0}));
    EXPECT_EQ(values_of(schedules.flow_fraction), (std::vector<double>{1.0, 0.9}));
    EXPECT_EQ(values_of(schedules.pressure_change_pa), (std::vector<double>{0.0, -1.0e5}));

    // First values, and signs: a heat load may stop, a flow may not.
    set("heat_load", "fraction", {0.9, 1.0}, "1");
    expect_one(rejected(), "/control_signals/schedules/heat_load/fraction", "is not 1");
    set("heat_load", "fraction", {1.0, -0.1}, "1");
    EXPECT_FALSE(rejected().empty());
    set("heat_load", "fraction", {1.0, 1.0}, "1");
    set("flow", "fraction", {1.0, 0.0}, "1");
    EXPECT_FALSE(rejected().empty());
    set("flow", "fraction", {1.0, 1.0}, "1");
    set("pressure", "change", {1.0, 0.0}, "Pa");
    expect_one(rejected(), "/control_signals/schedules/pressure/change", "is not 0");
    set("pressure", "change", {0.0, 0.0}, "Pa");

    problem().groups.erase("plant");
    const nts::Diagnostics alone = rejected();
    for (const char* knob : {"heat_load", "flow", "pressure"}) {
        EXPECT_TRUE(has_diagnostic(alone, std::string("/control_signals/schedules/") + knob,
                                   "needs a plant"))
            << knob;
    }
}

TEST_F(PlantTest, APumpHasAScheduleOrATrip) {
    add_transient(settings());
    std::string name;
    for (const auto& [component, group] : document("plant").groups["components"].groups) {
        if (group.datasets.contains("rated_head")) {
            name = component;
        }
    }
    ASSERT_FALSE(name.empty());
    FixtureGroup& schedules = control_signals().groups["schedules"];
    FixtureGroup& pumps = schedules.groups["pumps"];
    const std::string at = "/control_signals/schedules/pumps/" + name;

    pumps.groups[name].datasets["trip_time"] = float64_scalar(0.5, "s");
    const nts::Problem tripped = accepted();
    ASSERT_EQ(tripped.input.control_signals.schedules.pumps.size(), 1U);
    const nts::PumpSchedule& trip = tripped.input.control_signals.schedules.pumps.front();
    EXPECT_EQ(trip.trip_time_s, 0.5);
    EXPECT_FALSE(trip.speed_fraction.has_value());
    ASSERT_TRUE(tripped.input.loop_network.has_value());
    if (tripped.input.loop_network) {
        EXPECT_EQ(tripped.input.loop_network->components[trip.component].name, name);
    }

    pumps.groups[name].datasets["trip_time"] = float64_scalar(-0.5, "s");
    expect_one(rejected(), at + "/trip_time", "not finite and non-negative");
    pumps.groups[name].datasets["trip_time"] = float64_scalar(0.5, "s");
    pumps.groups[name].datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
    expect_one(rejected(), at, "a pump has one of the two");
    pumps.groups[name].datasets.erase("trip_time");
    pumps.groups[name].datasets["speed"] = float64_array({1.0, 0.0}, {2}, "1");
    const nts::Problem slowed = accepted();
    const nts::PumpSchedule& speed = slowed.input.control_signals.schedules.pumps.front();
    EXPECT_EQ(speed.speed_fraction ? speed.speed_fraction->value : std::vector<double>{},
              (std::vector<double>{1.0, 0.0}));

    schedules.groups["flow"].datasets["time"] = float64_array({0.0}, {1}, "s");
    schedules.groups["flow"].datasets["fraction"] = float64_array({1.0}, {1}, "1");
    expect_one(rejected(), "/control_signals/schedules/pumps", "rejected with schedules/flow");
    schedules.groups.erase("flow");
    pumps.groups["no pump"] = std::move(pumps.groups[name]);
    pumps.groups.erase(name);
    expect_one(rejected(), "/control_signals/schedules/pumps/no pump", "is not a pump");
}

TEST_F(PlantTest, APumpMayStandStillAtTheStart) {
    std::vector<std::string> names;
    for (const auto& [component, group] : document("plant").groups["components"].groups) {
        if (group.datasets.contains("rated_head")) {
            names.push_back(component);
        }
    }
    const std::string at = "/control_signals/pumps_at_rest";
    FixtureDataset& at_rest = control_signals().datasets["pumps_at_rest"];
    // The schedule, wrong or not beside this list, is not judged by a list that is wrong itself.
    add_transient(settings());
    FixtureGroup& pump =
        control_signals().groups["schedules"].groups["pumps"].groups[names.front()];
    pump.datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
    pump.datasets["speed"] = float64_array({0.0, 1.0}, {2}, "1");
    at_rest = string_array({"no pump"});
    expect_one(rejected(), at, "no pump is not a pump of the plant");
    at_rest = string_array({"no pump", "no pump"});
    const nts::Diagnostics twice = rejected();
    EXPECT_EQ(twice.size(), 2U);
    EXPECT_TRUE(has_diagnostic(twice, at, "no pump is named twice"));
    at_rest = string_array(names);
    expect_one(rejected(), at, "names every pump");
    at_rest = float64_scalar(1.0, "1");
    expect_one(rejected(), at, "not a string dataset");
    control_signals().groups.clear();
    at_rest = string_array({"no pump"});
    problem().groups.erase("plant");
    expect_one(rejected(), at, "needs a plant");
}

// A pump beside the coolant pumps (contract §9a): the plant needs one that drives the core flow.
TEST_F(PlantTest, APumpMayLeaveTheCoreFlowToOthers) {
    components().at("pump").datasets["drives_core_flow"] = integer_scalar(2);
    expect_one(rejected(), "/plant/components/pump/drives_core_flow", "0 or 1");
    components().at("pump").datasets["drives_core_flow"] = integer_scalar(0);
    expect_one(rejected(), "/plant/components", "drives the core flow");
}

// A valve that holds the temperature (contract §9a): its flag, and a schedule that is a part of the
// opening found.
TEST_F(PlantTest, AValveMayHoldTheTemperature) {
    FixtureGroup& valve = components()["valve"];
    valve.attributes["kind"] = "valve";
    valve.datasets["elevation"] = float64_scalar(1.0, "m");
    valve.datasets["volume"] = float64_scalar(0.1, "m^3");
    valve.datasets["flow_area"] = float64_scalar(0.4, "m^2");
    valve.datasets["loss_coefficient"] = float64_scalar(2.0, "1");
    valve.datasets["opening"] = float64_scalar(0.25, "1");
    valve.datasets["holds_temperature"] = integer_scalar(1);
    valve.datasets["count"] = integer_scalar(2);
    components()["after"] = pipe(5.0, 1.0, 1.0);
    components()["after"].datasets["count"] = integer_scalar(2);
    set_connections(
        {"bottom", "core.outlet", "top", "hot.outlet", "boiler.outlet", "suction.outlet",
         "valve.outlet", "after.outlet", "pump.outlet", "cold.outlet", "hot.side"},
        {"core.inlet", "top", "hot.inlet", "boiler.inlet", "suction.inlet", "valve.inlet",
         "after.inlet", "pump.inlet", "cold.inlet", "bottom", "pressure"});
    add_transient(settings());
    FixtureGroup& schedule = control_signals().groups["schedules"].groups["valves"].groups["valve"];
    schedule.datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
    schedule.datasets["opening"] = float64_array({1.0, 3.0}, {2}, "1");
    const nts::Problem loaded = accepted();
    const LoopNetwork network = loaded.input.loop_network.value_or(LoopNetwork{});
    const auto& read = std::get<nts::plant::Valve>(named(network, "valve").data);
    EXPECT_TRUE(read.holds_temperature);
    EXPECT_EQ(read.opening, 0.25);

    const std::string at = "/control_signals/schedules/valves/valve/opening";
    schedule.datasets["opening"] = float64_array({0.25, 1.0}, {2}, "1");
    expect_one(rejected(), at, "is not 1");
    schedule.datasets["opening"] = float64_array({1.0, -0.5}, {2}, "1");
    EXPECT_TRUE(has_entry_diagnostic(rejected(), at, "index 1", ""));
    control_signals().groups.clear();
    components()["valve"].datasets["holds_temperature"] = integer_scalar(2);
    expect_one(rejected(), "/plant/components/valve/holds_temperature", "0 or 1");
}

FixtureGroup device(double capacity, const std::string& units, double none_at, double full_at) {
    FixtureGroup group;
    group.datasets["capacity"] = float64_scalar(capacity, units);
    group.datasets["none_at"] = float64_scalar(none_at, "Pa");
    group.datasets["full_at"] = float64_scalar(full_at, "Pa");
    return group;
}

nts::plant::Pressurizer vessel_of(const Problem& problem) {
    const LoopNetwork network = problem.input.loop_network.value_or(LoopNetwork{});
    return std::get<nts::plant::Pressurizer>(named(network, "pressure").data);
}

// A pressurizer for the operating pressure of the fixture, 15.5 MPa.
FixtureGroup pressurizer() {
    FixtureGroup group = component("pressurizer");
    group.datasets["volume"] = float64_scalar(1.0, "m^3");
    group.datasets["water_volume"] = float64_scalar(0.6, "m^3");
    group.groups["proportional_heaters"] = device(1.0e4, "W", 15.6e6, 15.4e6);
    group.groups["backup_heaters"] = device(3.0e4, "W", 15.2e6, 15.1e6);
    group.groups["spray"] = device(0.7, "kg s^-1", 15.7e6, 16.0e6);
    group.groups["spray"].datasets["from"] = string_array({"cold"});
    group.groups["relief_valves"] = device(1.0, "kg s^-1", 16.2e6, 16.3e6);
    group.groups["safety_valves"] = device(3.0, "kg s^-1", 17.2e6, 17.7e6);
    FixtureGroup& tank = group.groups["relief_tank"];
    tank.datasets["volume"] = float64_scalar(1.5, "m^3");
    tank.datasets["water_volume"] = float64_scalar(1.1, "m^3");
    tank.datasets["temperature"] = float64_scalar(320.0, "K");
    tank.datasets["pressure"] = float64_scalar(1.2e5, "Pa");
    tank.datasets["rupture_pressure"] = float64_scalar(7.9e5, "Pa");
    return group;
}

TEST_F(PlantTest, APressurizerIsRead) {
    components()["pressure"] = pressurizer();
    const Problem problem = accepted();
    const nts::plant::Pressurizer vessel = vessel_of(problem);
    EXPECT_EQ(vessel.volume_m3, 1.0);
    EXPECT_EQ(vessel.water_volume_m3, 0.6);
    const auto expect_device = [](const nts::plant::PressureRamp& ramp, double capacity,
                                  double none_at, double full_at) {
        EXPECT_EQ(ramp.capacity, capacity);
        EXPECT_EQ(ramp.none_at_pa, none_at);
        EXPECT_EQ(ramp.full_at_pa, full_at);
    };
    expect_device(vessel.proportional_heaters, 1.0e4, 15.6e6, 15.4e6);
    expect_device(vessel.backup_heaters, 3.0e4, 15.2e6, 15.1e6);
    expect_device(vessel.spray, 0.7, 15.7e6, 16.0e6);
    expect_device(vessel.relief_valves, 1.0, 16.2e6, 16.3e6);
    expect_device(vessel.safety_valves, 3.0, 17.2e6, 17.7e6);
    EXPECT_EQ(vessel.spray_from, (std::vector<std::string>{"cold"}));
    const nts::plant::ReliefTank tank = vessel.relief_tank.value_or(nts::plant::ReliefTank{});
    EXPECT_EQ(tank.volume_m3, 1.5);
    EXPECT_EQ(tank.water_volume_m3, 1.1);
    EXPECT_EQ(tank.temperature_k, 320.0);
    EXPECT_EQ(tank.pressure_pa, 1.2e5);
    EXPECT_EQ(tank.rupture_pressure_pa, 7.9e5);

    // Every device and the tank may be left out.
    components()["pressure"].groups.clear();
    const Problem bare = accepted();
    const nts::plant::Pressurizer plain = vessel_of(bare);
    EXPECT_EQ(plain.proportional_heaters.at(1.0e6), 0.0);
    EXPECT_EQ(plain.safety_valves.at(19.0e6), 0.0);
    EXPECT_FALSE(plain.relief_tank.has_value());
}

TEST_F(PlantTest, APressurizersMistakesAreNamed) {
    const std::string at = "/plant/components/pressure";
    const auto broken = [&](const std::function<void(FixtureGroup&)>& change,
                            const std::string& location, const std::string& message) {
        components()["pressure"] = pressurizer();
        change(components()["pressure"]);
        expect_one(rejected(), at + location, message);
    };
    broken([](FixtureGroup& p) { p.datasets.erase("volume"); }, "/volume", "missing");
    broken([](FixtureGroup& p) { p.datasets["walls"] = float64_scalar(1.0, "1"); }, "/walls",
           "not a member");
    broken([](FixtureGroup& p) { p.datasets["water_volume"] = float64_scalar(1.0, "m^3"); }, "",
           "a vessel full of water needs water_temperature");
    broken([](FixtureGroup& p) { p.datasets["water_volume"] = float64_scalar(1.1, "m^3"); }, "",
           "is above volume 1 m^3");
    broken([](FixtureGroup& p) { p.datasets["water_temperature"] = float64_scalar(500.0, "K"); },
           "", "both are saturated");
    broken(
        [](FixtureGroup& p) {
            p.datasets["water_volume"] = float64_scalar(1.0, "m^3");
            p.datasets["water_temperature"] = float64_scalar(640.0, "K");
        },
        "/water_temperature", "above saturation at the system pressure");
    broken(
        [](FixtureGroup& p) {
            p.groups["spray"].datasets["capacity"] = float64_scalar(0.0, "kg s^-1");
        },
        "/spray/capacity", "is not finite and positive");
    broken(
        [](FixtureGroup& p) {
            p.groups["backup_heaters"].datasets["capacity"] = float64_scalar(3.0e4, "kg s^-1");
        },
        "/backup_heaters/capacity@units", "are not the accepted 'W'");
    broken([](FixtureGroup& p) { p.groups["spray"].datasets["from"] = string_array({}); },
           "/spray/from", "names no pipe");
    broken([](FixtureGroup& p) { p.groups["spray"].datasets.erase("from"); }, "/spray/from",
           "missing");
    broken([](FixtureGroup& p) { p.groups["relief_tank"].datasets.erase("temperature"); },
           "/relief_tank/temperature", "missing");
    // Open from the start.
    broken(
        [](FixtureGroup& p) {
            p.groups["relief_valves"].datasets["none_at"] = float64_scalar(15.4e6, "Pa");
        },
        "/relief_valves", "is below the system_pressure of the operating state");
}

// Charging for the fixture's plant: into its cold leg, out of its hot one.
FixtureGroup charging() {
    FixtureGroup group;
    group.datasets["into"] = string_scalar("cold");
    group.datasets["letdown_from"] = string_scalar("hot");
    group.datasets["flow"] = float64_scalar(3.5, "kg s^-1");
    group.datasets["temperature"] = float64_scalar(533.0, "K");
    group.datasets["seal_flow"] = float64_scalar(0.3, "kg s^-1");
    group.datasets["seal_temperature"] = float64_scalar(328.0, "K");
    return group;
}

TEST_F(PlantTest, ChargingIsRead) {
    FixtureGroup& plant = problem().groups["plant"];
    plant.groups["charging"] = charging();
    const Problem loaded = accepted();
    const nts::plant::Charging read =
        loaded.input.loop_network.value_or(LoopNetwork{}).charging.value_or(nts::plant::Charging{});
    EXPECT_EQ(read.into, "cold");
    EXPECT_EQ(read.letdown_from, "hot");
    EXPECT_EQ(read.flow_kg_per_s, 3.5);
    EXPECT_EQ(read.seal_flow_kg_per_s, 0.3);
    // At the 15.5 MPa of the operating state, from another program (iapws, Python).
    EXPECT_NEAR(read.enthalpy_j_per_kg, 1133092.9, 1.0);
    EXPECT_NEAR(read.seal_enthalpy_j_per_kg, 242764.6, 1.0);

    const std::string at = "/plant/charging";
    const auto broken = [&](const std::function<void(FixtureGroup&)>& change,
                            const std::string& location, const std::string& message) {
        plant.groups["charging"] = charging();
        change(plant.groups["charging"]);
        expect_one(rejected(), at + location, message);
    };
    broken([](FixtureGroup& c) { c.datasets["into"] = string_scalar("pump"); }, "/into",
           "pump is not a pipe of the plant");
    broken([](FixtureGroup& c) { c.datasets["letdown_from"] = string_scalar("no"); },
           "/letdown_from", "no is not a pipe of the plant");
    broken([](FixtureGroup& c) { c.datasets.erase("flow"); }, "/flow", "missing");
    broken([](FixtureGroup& c) { c.datasets["flow"] = float64_scalar(-1.0, "kg s^-1"); }, "/flow",
           "is not finite and non-negative");
    broken([](FixtureGroup& c) { c.datasets["temperature"] = float64_scalar(640.0, "K"); },
           "/temperature", "above saturation");
    broken([](FixtureGroup& c) { c.datasets.erase("seal_temperature"); }, "",
           "must be given together");
    broken([](FixtureGroup& c) { c.datasets["boron"] = float64_scalar(1.0, "ppm"); }, "/boron",
           "not a member");
}

TEST_F(PlantTest, ChargingHasSchedules) {
    add_transient(settings());
    problem().groups["plant"].groups["charging"] = charging();
    FixtureGroup& schedules = control_signals().groups["schedules"];
    FixtureGroup& own = schedules.groups["charging"];
    own.groups["flow"].datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
    own.groups["flow"].datasets["flow"] = float64_array({3.5, 7.0}, {2}, "kg s^-1");
    own.groups["boron"].datasets["time"] = float64_array({0.5}, {1}, "s");
    own.groups["boron"].datasets["boron"] = float64_array({0.0}, {1}, "ppm");
    const Problem loaded = accepted();
    const nts::KnobSchedules& read = loaded.input.control_signals.schedules;
    EXPECT_EQ(read.charging_flow_kg_per_s.value_or(nts::KnobTable{}).value,
              (std::vector<double>{3.5, 7.0}));
    EXPECT_EQ(read.charged_boron_ppm.value_or(nts::KnobTable{}).time_s, std::vector<double>{0.5});

    const std::string at = "/control_signals/schedules/charging";
    own.groups["flow"].datasets["flow"] = float64_array({3.0, 7.0}, {2}, "kg s^-1");
    expect_one(rejected(), at + "/flow/flow", "the first value 3 is not 3.5");
    own.groups.erase("flow");
    own.groups["boron"].datasets["time"] = float64_array({-0.5}, {1}, "s");
    expect_one(rejected(), at + "/boron/time", "is negative");
    own.groups["boron"].datasets["time"] = float64_array({0.0}, {1}, "s");
    schedules.groups["boron"].datasets["time"] = float64_array({0.0}, {1}, "s");
    schedules.groups["boron"].datasets["change"] = float64_array({0.0}, {1}, "ppm");
    expect_one(rejected(), at + "/boron", "rejected with schedules/boron");
    schedules.groups.erase("boron");
    problem().groups["plant"].groups.erase("charging");
    expect_one(rejected(), at, "needs a plant with charging");
}

TEST_F(PlantTest, TheWaterContentHasSchedules) {
    add_transient(settings());
    FixtureGroup boundary = std::move(components()["pressure"]);
    components()["pressure"] = pressurizer();
    FixtureGroup& own = problem().groups["plant"].groups["charging"];
    own = charging();
    own.datasets["largest_flow"] = float64_scalar(6.0, "kg s^-1");
    own.datasets["largest_letdown"] = float64_scalar(7.5, "kg s^-1");
    own.datasets["auxiliary_spray_temperature"] = float64_scalar(328.0, "K");
    FixtureGroup& schedules = control_signals().groups["schedules"];
    const auto set = [&schedules](const std::string& group, const std::string& name,
                                  const std::string& member, double start, double value,
                                  const std::string& units) {
        FixtureGroup& table = schedules.groups[group].groups[name];
        table.datasets["time"] = float64_array({start}, {1}, "s");
        table.datasets[member] = float64_array({value}, {1}, units);
    };
    set("charging", "auxiliary_spray", "fraction", 0.5, 1.0, "1");
    set("letdown", "flow", "flow", 0.0, 7.5, "kg s^-1");
    set("letdown", "pressure", "pressure", 0.25, 15.0e6, "Pa");
    set("letdown", "water_volume", "water_volume", 0.5, 0.5, "m^3");
    const Problem loaded = accepted();
    const nts::plant::Charging read =
        loaded.input.loop_network.value_or(LoopNetwork{}).charging.value_or(nts::plant::Charging{});
    EXPECT_EQ(read.largest_flow_kg_per_s, 6.0);
    EXPECT_EQ(read.largest_letdown_kg_per_s, 7.5);
    EXPECT_EQ(read.spray_enthalpy_j_per_kg, read.seal_enthalpy_j_per_kg);
    const nts::KnobSchedules& knobs = loaded.input.control_signals.schedules;
    const auto only = [](const std::optional<nts::KnobTable>& table) {
        return table ? table->value : std::vector<double>{};
    };
    EXPECT_EQ(only(knobs.auxiliary_spray_part), std::vector<double>{1.0});
    EXPECT_EQ(only(knobs.letdown_flow_kg_per_s), std::vector<double>{7.5});
    EXPECT_EQ(only(knobs.letdown_pressure_pa), std::vector<double>{15.0e6});
    EXPECT_EQ(only(knobs.letdown_water_volume_m3), std::vector<double>{0.5});

    const std::string at = "/control_signals/schedules";
    set("letdown", "flow", "flow", 0.0, 7.6, "kg s^-1");
    expect_one(rejected(), at + "/letdown/flow/flow", "7.6 is above the largest_letdown");
    set("letdown", "flow", "flow", 0.25, 7.5, "kg s^-1");
    expect_one(rejected(), at + "/letdown", "begin at the same time");
    schedules.groups["letdown"].groups.erase("flow");
    set("letdown", "pressure", "pressure", 0.25, 21.0e6, "Pa");
    expect_one(rejected(), at + "/letdown/pressure/pressure", "is not below 2e+07");
    set("letdown", "pressure", "pressure", 0.25, 500.0, "Pa");
    expect_one(rejected(), at + "/letdown/pressure/pressure", "500 is below");
    set("letdown", "pressure", "pressure", 0.25, 15.0e6, "Pa");
    set("letdown", "water_volume", "water_volume", 0.5, 0.0, "m^3");
    expect_one(rejected(), at + "/letdown/water_volume/water_volume", "positive");
    set("letdown", "level", "level", 0.5, 1.0, "m");
    set("letdown", "water_volume", "water_volume", 0.5, 0.5, "m^3");
    expect_one(rejected(), at + "/letdown/level", "");
    schedules.groups["letdown"].groups.erase("level");
    set("charging", "auxiliary_spray", "fraction", 0.5, 1.1, "1");
    expect_one(rejected(), at + "/charging/auxiliary_spray/fraction", "in [0, 1]");
    set("charging", "auxiliary_spray", "fraction", 0.5, 1.0, "1");
    own.datasets["auxiliary_spray_temperature"] = float64_scalar(700.0, "K");
    expect_one(rejected(), "/plant/charging/auxiliary_spray_temperature", "");
    own.datasets["auxiliary_spray_temperature"] = float64_scalar(328.0, "K");
    components()["pressure"] = std::move(boundary);
    const nts::Diagnostics without = rejected();
    EXPECT_TRUE(has_diagnostic(without, at + "/letdown/pressure", "needs a pressurizer"));
    EXPECT_TRUE(has_diagnostic(without, at + "/letdown/water_volume", "needs a pressurizer"));
    EXPECT_TRUE(has_diagnostic(without, at + "/charging/auxiliary_spray", "needs a pressurizer"));
    components()["pressure"] = pressurizer();
    set("letdown", "water_volume", "water_volume", 0.5, 1.0, "m^3");
    expect_one(rejected(), at + "/letdown/water_volume/water_volume", "1 is not below 1");
    set("letdown", "water_volume", "water_volume", 0.5, 0.5, "m^3");
    set("charging", "flow", "flow", 0.0, 3.5, "kg s^-1");
    schedules.groups["charging"].groups["flow"].datasets["time"] =
        float64_array({0.0, 1.0}, {2}, "s");
    schedules.groups["charging"].groups["flow"].datasets["flow"] =
        float64_array({3.5, 6.5}, {2}, "kg s^-1");
    expect_one(rejected(), at + "/charging/flow/flow", "6.5 is above the largest_flow");
    schedules.groups["charging"].groups.erase("flow");

    own.datasets.erase("auxiliary_spray_temperature");
    expect_one(rejected(), at + "/charging/auxiliary_spray", "needs a pressurizer and");
    schedules.groups.erase("charging");
    own.datasets.erase("largest_letdown");
    const nts::Diagnostics unlimited = rejected();
    EXPECT_TRUE(has_diagnostic(unlimited, at + "/letdown/pressure", "a largest_letdown"));
    EXPECT_TRUE(has_diagnostic(unlimited, at + "/letdown/water_volume", "a largest_letdown"));
    own.datasets["largest_flow"] = float64_scalar(3.0, "kg s^-1");
    schedules.groups.erase("letdown");
    expect_one(rejected(), "/plant/charging/flow", "is above largest_flow 3 kg/s");
    problem().groups["plant"].groups.erase("charging");
    set("letdown", "flow", "flow", 0.0, 1.0, "kg s^-1");
    expect_one(rejected(), at + "/letdown", "needs a plant with charging");
}

TEST_F(PlantTest, AFullPressurizerNeedsAWordOnItsHeaters) {
    add_transient(settings());
    components()["pressure"] = pressurizer();
    components()["pressure"].datasets["water_volume"] = float64_scalar(1.0, "m^3");
    components()["pressure"].datasets["water_temperature"] = float64_scalar(500.0, "K");
    const std::string at = "/control_signals/schedules/pressurizer/heaters";
    expect_one(rejected(), at, "missing: the pressurizer starts full of water");
    FixtureGroup& heaters =
        control_signals().groups["schedules"].groups["pressurizer"].groups["heaters"];
    heaters.datasets["time"] = float64_array({0.0}, {1}, "s");
    heaters.datasets["fraction"] = float64_array({1.0}, {1}, "1");
    EXPECT_EQ(vessel_of(accepted()).water_temperature_k, 500.0);

    // What stands in the place of the group is named, and nothing else is lost.
    control_signals().groups["schedules"].groups.erase("pressurizer");
    control_signals().groups["schedules"].datasets["pressurizer"] = float64_scalar(1.0, "1");
    expect_one(rejected(), "/control_signals/schedules/pressurizer", "");
}

TEST_F(PlantTest, ThePressurizersDevicesAreWorkedByHand) {
    add_transient(settings());
    components()["pressure"] = pressurizer();
    FixtureGroup& schedules = control_signals().groups["schedules"];
    const auto set = [&schedules](const std::string& device, const std::vector<double>& values) {
        FixtureGroup& group = schedules.groups["pressurizer"].groups[device];
        group.datasets["time"] = float64_array({0.0, 1.0}, {2}, "s");
        group.datasets["fraction"] = float64_array(values, {2}, "1");
    };
    set("heaters", {0.25, 1.0});
    set("spray", {0.0, 0.5});
    set("relief_valves", {0.0, 1.0});
    const Problem loaded = accepted();
    const nts::KnobSchedules& read = loaded.input.control_signals.schedules;
    const auto values_of = [](const std::optional<nts::KnobTable>& table) {
        return table ? table->value : std::vector<double>{};
    };
    EXPECT_EQ(values_of(read.pressurizer_heaters), (std::vector<double>{0.25, 1.0}));
    EXPECT_EQ(values_of(read.pressurizer_spray), (std::vector<double>{0.0, 0.5}));
    EXPECT_EQ(values_of(read.pressurizer_relief_valves), (std::vector<double>{0.0, 1.0}));

    const std::string at = "/control_signals/schedules/pressurizer";
    set("spray", {0.5, 0.5});
    expect_one(rejected(), at + "/spray/fraction", "the first value 0.5 is not 0");
    set("spray", {0.0, 1.5});
    expect_one(rejected(), at + "/spray/fraction", "in [0, 1]");
    set("spray", {0.0, 0.5});
    components()["pressure"].groups.erase("spray");
    expect_one(rejected(), at + "/spray", "the pressurizer has no spray");
    components()["pressure"] = pressurizer();
    schedules.groups["pressure"].datasets["time"] = float64_array({0.0}, {1}, "s");
    schedules.groups["pressure"].datasets["change"] = float64_array({0.0}, {1}, "Pa");
    expect_one(rejected(), "/control_signals/schedules/pressure", "rejected with a pressurizer");
    schedules.groups.erase("pressure");
    schedules.groups["pressurizer"].groups["safety_valves"] = {};
    expect_one(rejected(), at + "/safety_valves", "not a member");
    schedules.groups["pressurizer"].groups.erase("safety_valves");

    components()["pressure"] = component("pressure_boundary");
    components()["pressure"].datasets["insurge_enthalpy"] = float64_scalar(1.6e6, "J kg^-1");
    expect_one(rejected(), at, "needs a plant with a pressurizer");
    problem().groups.erase("plant");
    EXPECT_TRUE(has_diagnostic(rejected(), at, "needs a plant"));
}

// A secondary side for the fixture's two boilers.
FixtureGroup shell() {
    FixtureGroup group;
    group.datasets["volume"] = float64_scalar(12.0, "m^3");
    group.datasets["full_load_water_volume"] = float64_scalar(4.0, "m^3");
    group.datasets["no_load_water_volume"] = float64_scalar(7.0, "m^3");
    group.datasets["full_steam_flow"] = float64_scalar(30.0, "kg s^-1");
    group.groups["walls"].groups["shell"] = wall("stainless_steel");
    return group;
}

FixtureGroup steam_valve() {
    FixtureGroup group;
    group.datasets["capacity"] = float64_scalar(6.0, "kg s^-1");
    group.datasets["capacity_pressure"] = float64_scalar(7.0e6, "Pa");
    group.datasets["shut_at"] = float64_scalar(7.5e6, "Pa");
    group.datasets["open_at"] = float64_scalar(8.0e6, "Pa");
    return group;
}

FixtureGroup steam_side() {
    FixtureGroup group;
    FixtureGroup& feedwater = group.groups["feedwater"];
    feedwater.datasets["steam_demand"] = float64_array({0.0, 1.0}, {2}, "1");
    feedwater.datasets["temperature"] = float64_array({320.0, 490.0}, {2}, "K");
    feedwater.datasets["control_time"] = float64_scalar(60.0, "s");
    feedwater.datasets["largest_flow"] = float64_scalar(1.4, "1");
    group.groups["valves"].groups["dump"] = steam_valve();
    group.groups["valves"].groups["relief"] = steam_valve();
    group.groups["valves"].groups["relief"].datasets["at"] = string_array({"boiler"});
    group.groups["valves"].groups["relief"].datasets["count"] = integer_scalar(3);
    return group;
}

TEST_F(PlantTest, ASecondarySideIsRead) {
    components()["boiler"].groups["shell"] = shell();
    problem().groups["plant"].groups["steam_side"] = steam_side();
    const Problem loaded = accepted();
    const LoopNetwork network = loaded.input.loop_network.value_or(LoopNetwork{});
    const nts::plant::Shell read =
        std::get<nts::plant::SteamGenerator>(named(network, "boiler").data)
            .shell.value_or(nts::plant::Shell{});
    EXPECT_EQ(read.volume_m3, 12.0);
    EXPECT_EQ(read.full_load_water_volume_m3, 4.0);
    EXPECT_EQ(read.no_load_water_volume_m3, 7.0);
    EXPECT_EQ(read.full_steam_flow_kg_per_s, 30.0);
    ASSERT_EQ(read.walls.size(), 1U);
    EXPECT_EQ(read.walls.front().layers, 12U);
    const nts::plant::SteamSideData side = network.steam_side.value_or(nts::plant::SteamSideData{});
    ASSERT_EQ(side.feedwater.temperature_k.size(), 2U);
    EXPECT_EQ(side.feedwater.temperature_k.back()[1], 490.0);
    EXPECT_EQ(side.feedwater.control_time_s, 60.0);
    EXPECT_EQ(side.feedwater.largest_flow, 1.4);
    ASSERT_EQ(side.valves.size(), 2U);
    EXPECT_EQ(side.valves[0].name, "dump");
    EXPECT_TRUE(side.valves[0].at.empty());
    EXPECT_EQ(side.valves[0].count, 1U);
    EXPECT_EQ(side.valves[0].shut_at_pa, 7.5e6);
    EXPECT_EQ(side.valves[1].count, 3U);
    ASSERT_EQ(side.valves[1].at.size(), 1U);
    EXPECT_EQ(network.components[side.valves[1].at.front()].name, "boiler");
}

TEST_F(PlantTest, MistakesOfASecondarySideAreNamed) {
    FixtureGroup& plant = problem().groups["plant"];
    const std::string boiler = "/plant/components/boiler";
    const std::string side = "/plant/steam_side";
    const auto broken = [&](const std::function<void(FixtureGroup&, FixtureGroup&)>& change,
                            const std::string& location, const std::string& message) {
        components()["boiler"].groups["shell"] = shell();
        plant.groups["steam_side"] = steam_side();
        change(components()["boiler"], plant.groups["steam_side"]);
        SCOPED_TRACE(location + message);
        expect_one(rejected(), location, message);
    };
    // Shells and the steam side need each other.
    broken([](FixtureGroup& b, FixtureGroup&) { b.groups.erase("shell"); }, boiler,
           "has no shell, but the plant has a steam_side");
    broken(
        [](FixtureGroup& b, FixtureGroup&) {
            b.groups["shell"].datasets["no_load_water_volume"] = float64_scalar(12.0, "m^3");
        },
        boiler, "is not below volume 12 m^3");
    broken([](FixtureGroup& b, FixtureGroup&) { b.groups["shell"].datasets.erase("volume"); },
           boiler + "/shell/volume", "missing");
    broken(
        [](FixtureGroup& b, FixtureGroup&) {
            b.groups["shell"].datasets["full_steam_flow"] = float64_scalar(0.0, "kg s^-1");
        },
        boiler + "/shell/full_steam_flow", "is not finite and positive");
    broken([](FixtureGroup& b,
              FixtureGroup&) { b.groups["shell"].datasets["level"] = float64_scalar(1.0, "m"); },
           boiler + "/shell/level", "not a member");

    const auto feedwater = [&](const std::string& dataset, const FixtureDataset& value,
                               const std::string& message) {
        broken([&](FixtureGroup&,
                   FixtureGroup& s) { s.groups["feedwater"].datasets[dataset] = value; },
               side + "/feedwater/" + dataset, message);
    };
    feedwater("steam_demand", float64_array({0.0, 0.0}, {2}, "1"), "the values do not rise");
    feedwater("steam_demand", float64_array({-0.1, 1.0}, {2}, "1"), "is not finite and non-neg");
    feedwater("temperature", float64_array({320.0}, {1}, "K"), "one per steam_demand");
    feedwater("temperature", float64_array({270.0, 490.0}, {2}, "K"), "is not in [273.16, 638]");
    feedwater("control_time", float64_scalar(0.0, "s"), "is not finite and positive");
    feedwater("largest_flow", float64_scalar(-1.0, "1"), "is not finite and positive");
    broken([](FixtureGroup&, FixtureGroup& s) { s.groups.erase("feedwater"); }, side + "/feedwater",
           "missing");

    const auto valve = [&](const std::string& dataset, const FixtureDataset& value,
                           const std::string& message) {
        broken(
            [&](FixtureGroup&, FixtureGroup& s) {
                s.groups["valves"].groups["dump"].datasets[dataset] = value;
            },
            side + "/valves/dump/" + dataset, message);
    };
    valve("open_at", float64_scalar(7.5e6, "Pa"), "is not above shut_at");
    valve("capacity", float64_scalar(0.0, "kg s^-1"), "is not finite and positive");
    valve("capacity_pressure", float64_scalar(0.0, "Pa"), "is not finite and positive");
    valve("count", integer_scalar(0), "is not at least 1");
    valve("at", string_array({"hot"}), "hot is not a steam generator of the plant");
    valve("at", string_array({"boiler", "boiler"}), "boiler is named twice");

    components()["boiler"].groups["shell"] = shell();
    plant.groups.erase("steam_side");
    expect_one(rejected(), boiler, "has a shell, but the plant has no steam_side");
}

TEST_F(PlantTest, TheSteamIsDrawnBySchedule) {
    add_transient(settings());
    components()["boiler"].groups["shell"] = shell();
    problem().groups["plant"].groups["steam_side"] = steam_side();
    FixtureGroup& schedules = control_signals().groups["schedules"];
    const auto set = [](FixtureGroup& group, const std::string& member,
                        const std::vector<double>& values, const std::string& units) {
        group.datasets["time"] = float64_array({0.5, 1.0}, {2}, "s");
        group.datasets[member] = float64_array(values, {2}, units);
    };
    FixtureGroup& demand = schedules.groups["steam_demand"];
    set(demand, "fraction", {0.5, 1.2}, "1");
    demand.datasets["hold_until"] = float64_scalar(0.25, "s");
    set(schedules.groups["feedwater_temperature"], "temperature", {480.0, 400.0}, "K");
    set(schedules.groups["steam_valves"].groups["relief"], "opening", {0.0, 1.0}, "1");
    const Problem loaded = accepted();
    const nts::KnobSchedules& read = loaded.input.control_signals.schedules;
    const nts::SteamDemandSchedule own = read.steam_demand.value_or(nts::SteamDemandSchedule{});
    EXPECT_EQ(own.hold_until_s, 0.25);
    EXPECT_EQ(own.fraction.time_s, (std::vector<double>{0.5, 1.0}));
    EXPECT_EQ(own.fraction.value, (std::vector<double>{0.5, 1.2}));
    EXPECT_EQ(read.feedwater_temperature_k.value_or(nts::KnobTable{}).value,
              (std::vector<double>{480.0, 400.0}));
    ASSERT_EQ(read.steam_valves.size(), 1U);
    EXPECT_EQ(read.steam_valves.front().valve, 1U);
    EXPECT_EQ(read.steam_valves.front().opening.value, (std::vector<double>{0.0, 1.0}));

    const std::string at = "/control_signals/schedules";
    demand.datasets["hold_until"] = float64_scalar(0.75, "s");
    expect_one(rejected(), at + "/steam_demand/time", "before hold_until 0.75");
    demand.datasets["hold_until"] = float64_scalar(-1.0, "s");
    expect_one(rejected(), at + "/steam_demand/hold_until", "is not finite and non-negative");
    demand.datasets.erase("hold_until");
    set(demand, "fraction", {-0.5, 1.2}, "1");
    expect_one(rejected(), at + "/steam_demand/fraction", "is not finite and non-negative");
    set(demand, "fraction", {0.5, 1.2}, "1");
    set(schedules.groups["steam_valves"].groups["relief"], "opening", {0.0, 1.5}, "1");
    expect_one(rejected(), at + "/steam_valves/relief/opening", "in [0, 1]");
    set(schedules.groups["steam_valves"].groups["relief"], "opening", {0.0, 1.0}, "1");
    set(schedules.groups["steam_valves"].groups["chimney"], "opening", {0.0, 1.0}, "1");
    expect_one(rejected(), at + "/steam_valves/chimney", "is not a steam valve of the plant");
    schedules.groups["steam_valves"].groups.erase("chimney");
    set(schedules.groups["feedwater_temperature"], "temperature", {480.0, 700.0}, "K");
    expect_one(rejected(), at + "/feedwater_temperature/temperature", "is not in [273.16, 638]");
    set(schedules.groups["feedwater_temperature"], "temperature", {480.0, 400.0}, "K");

    // The demand decides the heat, and without a secondary side there is nothing to draw from.
    schedules.groups["heat_load"].datasets["time"] = float64_array({0.0}, {1}, "s");
    schedules.groups["heat_load"].datasets["fraction"] = float64_array({1.0}, {1}, "1");
    expect_one(rejected(), at + "/heat_load", "rejected with a secondary side");
    schedules.groups.erase("heat_load");
    components()["boiler"].groups.erase("shell");
    problem().groups["plant"].groups.erase("steam_side");
    const nts::Diagnostics without = rejected();
    for (const char* knob : {"/steam_demand", "/steam_valves", "/feedwater_temperature"}) {
        EXPECT_TRUE(has_diagnostic(without, at + knob, "needs steam generators")) << knob;
    }
}

// An unusable description of the core is reported alone: its outlet is then not compared,
// nor the bypass missed that its walls need.
TEST_F(PlantTest, AnUnusableCoreDescriptionAddsNoFaultOfThePlant) {
    components()["core"].groups["walls"].groups["barrel"] = wall("stainless_steel");
    reactor().groups["thermal_hydraulics"].datasets["bypass_fraction"] = float64_scalar(1.5, "1");
    const nts::Diagnostics diagnostics = rejected();
    for (const nts::Diagnostic& diagnostic : diagnostics) {
        EXPECT_FALSE(diagnostic.location.starts_with("/plant")) << nts::to_string(diagnostic);
    }
}

} // namespace
