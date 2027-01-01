// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The secondary side over time against tools/references/secondary_side.py, which solves TM
// Eqs. (17.14) to (17.18) with every quantity an unknown and its own steam tables (milestone 5 plan
// §5). The inputs of the cases stand at the head of
// tests/verification/secondary_side_reference.csv.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/steam_side.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module

constexpr double agreement = 1.0e-8; // plan §5, in pressure; of the full values for the rest
constexpr double full_flow = 441.0;
constexpr double water_without_load = 99.8;
constexpr double water_at_full_load = 52.0;
constexpr double conductance = 29.8e6;
constexpr double full_heat_w = 8.1e8; // of one steam generator

struct Case {
    std::string name;
    std::vector<std::vector<double>> tubes_k; // per steam generator
    double start_k = 0.0;
    double start_demand = 0.0;
    double demand = 0.0;
    double feedwater_k = 0.0;
    std::size_t steps = 0;
    double step_s = 0.0;
    std::optional<SteamValve> valve = std::nullopt;
    std::optional<double> opening = std::nullopt;
};

SteamValve relief() {
    return {.name = "relief",
            .at = {0, 1},
            .count = 1,
            .capacity_kg_per_s = 44.1,
            .capacity_pressure_pa = 7.630e6,
            .shut_at_pa = 7.858e6,
            .open_at_pa = 8.168e6};
}
SteamValve dump() {
    return {.name = "dump",
            .at = {},
            .count = 1,
            .capacity_kg_per_s = 176.4,
            .capacity_pressure_pa = 4.960e6,
            .shut_at_pa = 7.630e6,
            .open_at_pa = 8.320e6};
}

std::vector<Case> cases() {
    const std::vector<double> warm = {590.0, 575.0, 560.0};
    const std::vector<std::vector<double>> unequal = {{585.0, 570.0}, {538.0, 538.0}};
    return {
        {.name = "load_step",
         .tubes_k = {warm},
         .start_k = 545.0,
         .start_demand = 0.9,
         .demand = 0.5,
         .feedwater_k = 470.0,
         .steps = 40,
         .step_s = 5.0},
        {.name = "heat_backwards",
         .tubes_k = {{500.0}},
         .start_k = 540.0,
         .start_demand = 0.0,
         .demand = 0.0,
         .feedwater_k = 320.0,
         .steps = 30,
         .step_s = 20.0},
        {.name = "two_unequal",
         .tubes_k = unequal,
         .start_k = 545.0,
         .start_demand = 0.5,
         .demand = 0.25,
         .feedwater_k = 430.0,
         .steps = 40,
         .step_s = 5.0,
         .valve = relief()},
        {.name = "dump",
         .tubes_k = {{575.0, 568.0}},
         .start_k = 560.0,
         .start_demand = 0.1,
         .demand = 0.0,
         .feedwater_k = 322.0,
         .steps = 40,
         .step_s = 5.0,
         .valve = dump()},
        {.name = "dump_by_hand",
         .tubes_k = {{450.0, 450.0}},
         .start_k = 560.0,
         .start_demand = 0.1,
         .demand = 0.0,
         .feedwater_k = 322.0,
         .steps = 60,
         .step_s = 30.0,
         .valve = dump(),
         .opening = 0.3},
        {.name = "demand_beyond_feedwater",
         .tubes_k = {warm},
         .start_k = 545.0,
         .start_demand = 0.9,
         .demand = 1.5,
         .feedwater_k = 470.0,
         .steps = 40,
         .step_s = 5.0},
        {.name = "no_load_start",
         .tubes_k = unequal,
         .start_k = 545.0,
         .start_demand = 0.0,
         .demand = 0.25,
         .feedwater_k = 430.0,
         .steps = 40,
         .step_s = 5.0,
         .valve = relief()},
        {.name = "both_on_line",
         .tubes_k = {{582.0, 577.0}, {581.0, 576.0}},
         .start_k = 566.0,
         .start_demand = 0.1,
         .demand = 0.1,
         .feedwater_k = 430.0,
         .steps = 40,
         .step_s = 5.0,
         .valve = relief()},
    };
}

double water_programme(double demand) {
    return water_without_load + ((water_at_full_load - water_without_load) * std::min(demand, 1.0));
}

LoopNetwork network_of(const Case& data) {
    LoopNetwork network;
    for (std::size_t n = 0; n < data.tubes_k.size(); ++n) {
        network.components.push_back(
            {.name = "boiler_" + std::to_string(n + 1),
             .data = SteamGenerator{.shell = Shell{.volume_m3 = 166.0,
                                                   .full_load_water_volume_m3 = water_at_full_load,
                                                   .no_load_water_volume_m3 = water_without_load,
                                                   .full_steam_flow_kg_per_s = full_flow,
                                                   .walls = {}}}});
    }
    network.steam_side = SteamSideData{
        .feedwater = {.temperature_k = {{0.0, data.feedwater_k}, {1.0, data.feedwater_k}},
                      .control_time_s = 120.0,
                      .largest_flow = 1.4},
        .valves = {}};
    if (data.valve) {
        network.steam_side->valves.push_back(*data.valve);
    }
    return network;
}

BoilingVolume volume_at(double temperature_k, double water_m3) {
    const Saturated saturated = saturated_at(temperature_k);
    const double water = water_m3 / saturated.water_volume_m3_per_kg;
    const double steam = (166.0 - water_m3) / saturated.steam_volume_m3_per_kg;
    return {.temperature_k = temperature_k,
            .pressure_pa = saturated.pressure_pa,
            .water_kg = water,
            .water_volume_m3 = water_m3,
            .mass_kg = water + steam,
            .energy_j = (water * saturated.water_energy_j_per_kg) +
                        (steam * saturated.steam_energy_j_per_kg),
            .wall_temperature_k = {}};
}

using Row = std::map<std::string, double>;

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> fields;
    std::istringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) {
        fields.push_back(field);
    }
    return fields;
}

// The rows of a case by step and steam generator, from 1.
std::map<std::pair<std::size_t, std::size_t>, Row> reference(const std::string& name) {
    std::ifstream file(NTS_SECONDARY_SIDE_REFERENCE);
    std::string line;
    while (std::getline(file, line) && line.starts_with('#')) {
    }
    const std::vector<std::string> columns = split(line);
    std::map<std::pair<std::size_t, std::size_t>, Row> rows;
    while (std::getline(file, line)) {
        const std::vector<std::string> fields = split(line);
        if (fields.at(0) != name) {
            continue;
        }
        Row row;
        for (std::size_t n = 1; n < columns.size(); ++n) {
            const std::string& text = fields.at(n);
            double value = 0.0;
            EXPECT_EQ(std::from_chars(text.data(), text.data() + text.size(), value).ptr,
                      text.data() + text.size())
                << line;
            row[columns[n]] = value;
        }
        rows[{static_cast<std::size_t>(row.at("step")),
              static_cast<std::size_t>(row.at("steam_generator"))}] = row;
    }
    EXPECT_FALSE(rows.empty()) << name;
    return rows;
}

// Largest differences, each over the scale its tolerance refers to.
struct Differences {
    double pressure = 0.0;
    double contents = 0.0; // of water volume, mass and energy
    double flows = 0.0;    // over the full steam flow
};

Differences compared(const SteamSideResult& end, std::size_t shell, const Row& row,
                     bool line_valve) {
    const auto relative = [&row](double value, const char* name) {
        return std::abs((value / row.at(name)) - 1.0);
    };
    const auto of_flow = [&row](double value, const char* name) {
        return std::abs(value - row.at(name)) / full_flow;
    };
    const BoilingVolume& volume = end.state.volumes.at(shell);
    const ShellFlows& flows = end.flows.at(shell);
    double at_line = 0.0;
    if (line_valve) {
        at_line = end.valve_kg_per_s.front();
    }
    return {.pressure = relative(volume.pressure_pa, "pressure_pa"),
            .contents = std::max({relative(volume.water_volume_m3, "water_volume_m3"),
                                  relative(volume.mass_kg, "mass_kg"),
                                  relative(volume.energy_j, "energy_j")}),
            .flows = std::max({of_flow(flows.steam_kg_per_s, "steam_flow_kg_s"),
                               of_flow(at_line, "line_valve_kg_s"),
                               std::abs(flows.heat_w - row.at("heat_w")) / full_heat_w,
                               of_flow(flows.valves_kg_per_s, "valve_flow_kg_s"),
                               of_flow(flows.feedwater_kg_per_s, "feedwater_flow_kg_s")})};
}

class SecondarySide : public testing::TestWithParam<Case> {};

TEST_P(SecondarySide, EveryStepAgreesWithTheReference) {
    const Case& data = GetParam();
    const LoopNetwork network = network_of(data);
    const auto rows = reference(data.name);
    SteamSideState state;
    std::vector<TubeHeat> tubes;
    for (const std::vector<double>& cells : data.tubes_k) {
        state.volumes.push_back(volume_at(data.start_k, water_programme(data.start_demand)));
        TubeHeat heat{.conductance_w_per_k = conductance, .warm_w = 0.0};
        for (const double cell : cells) {
            heat.warm_w += conductance / static_cast<double>(cells.size()) * cell;
        }
        tubes.push_back(heat);
    }
    state.line_temperature_k = data.start_k;
    state.line_pressure_pa = saturated_at(data.start_k).pressure_pa;
    const SteamKnobs knobs{
        .demand_kg_per_s = data.demand * full_flow * static_cast<double>(data.tubes_k.size()),
        .valve_opening = data.opening ? std::vector<std::optional<double>>{data.opening}
                                      : std::vector<std::optional<double>>{}};
    Differences largest;
    std::size_t rows_compared = 0;
    for (std::size_t n = 1; n <= data.steps; ++n) {
        const SteamStep step(network, state, knobs, data.step_s);
        const auto solution = step.solve(tubes);
        ASSERT_TRUE(solution.has_value()) << solution.error();
        const auto end = step.finish(*solution, tubes, 1.0e9);
        ASSERT_TRUE(end.has_value()) << end.error();
        for (std::size_t shell = 0; shell < tubes.size(); ++shell) {
            const auto row = rows.find({n, shell + 1});
            if (row != rows.end()) {
                const Differences own =
                    compared(*end, shell, row->second, data.valve && data.valve->at.empty());
                largest.pressure = std::max(largest.pressure, own.pressure);
                largest.contents = std::max(largest.contents, own.contents);
                largest.flows = std::max(largest.flows, own.flows);
                EXPECT_NEAR(end->state.line_temperature_k, row->second.at("line_temperature_k"),
                            1e-6);
                ++rows_compared;
            }
        }
        state = end->state;
    }
    EXPECT_EQ(rows_compared, rows.size());
    EXPECT_LE(largest.pressure, agreement);
    EXPECT_LE(largest.contents, agreement);
    EXPECT_LE(largest.flows, 1.0e-6);
    std::cout << "[ measured ] " << data.name << ": pressure " << largest.pressure << ", contents "
              << largest.contents << ", flows " << largest.flows << '\n';
}

INSTANTIATE_TEST_SUITE_P(Reference, SecondarySide, testing::ValuesIn(cases()),
                         [](const auto& own) { return own.param.name; });

} // namespace
