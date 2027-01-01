// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The pressurizer by itself through its first steam and its last, against
// tools/references/full_pressurizer.py, which solves TM (17.4a) to (17.4c) and (17.4e) its own way
// with its own steam tables (milestone 5 plan §5). Every step starts from the engine's own state.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/pressurizer.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <expected>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module

constexpr double agreement = 1.0e-8; // plan §5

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

std::vector<Row> reference(const std::string& name) {
    std::ifstream file(NTS_FULL_PRESSURIZER_REFERENCE);
    std::string line;
    while (std::getline(file, line) && line.starts_with('#')) {
    }
    const std::vector<std::string> columns = split(line);
    std::vector<Row> rows;
    while (std::getline(file, line)) {
        const std::vector<std::string> fields = split(line);
        if (fields.at(0) != name) {
            continue;
        }
        Row row;
        for (std::size_t n = 1; n < columns.size(); ++n) {
            const std::string& text = fields.at(n);
            if (!text.empty()) { // an opening that the ramp sets
                double value = 0.0;
                EXPECT_EQ(std::from_chars(text.data(), text.data() + text.size(), value).ptr,
                          text.data() + text.size())
                    << line;
                row[columns[n]] = value;
            }
        }
        rows.push_back(row);
    }
    EXPECT_GT(rows.size(), 1U) << name;
    return rows;
}

// The step at the pressure that fills the vessel, the one nearest the start.
PressurizerTrial settled(const Pressurizer& vessel, const PressurizerState& start, const Row& row) {
    PressurizerKnobs knobs;
    knobs.heaters = row.at("heater_w") / vessel.proportional_heaters.capacity;
    if (row.contains("valve_opening")) {
        knobs.relief_valves = row.at("valve_opening");
    }
    const double surge = row.at("surge_kg_s");
    const double spray = row.at("spray_kg_s");
    const auto at = [&](double pressure_pa) {
        // Water that leaves has the enthalpy of the start, at most that of saturation.
        const double boiling =
            steady_pressurizer(vessel, pressure_pa, {}).value().water_enthalpy_j_per_kg;
        const double carried =
            surge > 0.0 ? row.at("surge_h_j_kg") : std::min(start.water_enthalpy_j_per_kg, boiling);
        const auto trial = try_pressure(vessel, start, knobs,
                                        {.surge_kg_per_s = surge,
                                         .surge_w = surge * carried,
                                         .spray_kg_per_s = spray,
                                         .spray_w = spray * row.at("spray_h_j_kg")},
                                        pressure_pa, row.at("dt_s"));
        EXPECT_TRUE(trial.has_value()) << (trial ? "" : trial.error());
        return trial.value_or(PressurizerTrial{});
    };
    double low = start.pressure_pa;
    double high = start.pressure_pa;
    double move = 1.0e3;
    while (at(low).excess < 0.0) {
        low = std::max(1.0e3, low - move);
        move *= 1.5;
    }
    while (at(high).excess > 0.0) {
        high += move;
        move *= 1.5;
    }
    for (int n = 0; n < 80; ++n) {
        const double middle = 0.5 * (low + high);
        (at(middle).excess > 0.0 ? low : high) = middle;
    }
    return at(high);
}

class FullPressurizer : public testing::TestWithParam<std::string> {};

TEST_P(FullPressurizer, EveryStepAgreesWithTheReference) {
    const std::vector<Row> rows = reference(GetParam());
    Pressurizer vessel{.volume_m3 = 10.0, .water_volume_m3 = 5.0, .spray_from = {}};
    vessel.proportional_heaters = {.capacity = 1.8e6, .none_at_pa = 2.0e7, .full_at_pa = 1.9e7};
    const bool ramp = GetParam() == "valve_passes_water";
    vessel.relief_valves = {.capacity = ramp                                         ? 20.0
                                        : GetParam() == "valve_takes_the_last_steam" ? 24.0
                                                                                     : 10.0,
                            .none_at_pa = ramp ? 3.0e6 : 1.9e7,
                            .full_at_pa = ramp ? 3.5e6 : 2.0e7};
    PressurizerState state{.pressure_pa = rows.front().at("pressure_pa"),
                           .water_mass_kg = rows.front().at("water_kg"),
                           .water_enthalpy_j_per_kg = rows.front().at("water_h_j_kg"),
                           .steam_mass_kg = rows.front().at("steam_kg"),
                           .steam_enthalpy_j_per_kg = rows.front().at("steam_h_j_kg"),
                           .heat_loss_w = 0.0,
                           .relief_tank = std::nullopt};
    double largest = 0.0;
    const auto compare = [&largest](double value, double wanted, double scale) {
        largest = std::max(largest, std::abs(value - wanted) / scale);
    };
    for (std::size_t n = 1; n < rows.size(); ++n) {
        const Row& row = rows[n];
        const PressurizerTrial trial = settled(vessel, state, row);
        state = trial.end;
        const double water = row.at("water_kg");
        compare(state.pressure_pa, row.at("pressure_pa"), row.at("pressure_pa"));
        compare(state.water_mass_kg, water, water);
        compare(state.water_enthalpy_j_per_kg, row.at("water_h_j_kg"), row.at("water_h_j_kg"));
        compare(state.steam_mass_kg, row.at("steam_kg"), water);
        if (row.at("steam_kg") > 0.0) {
            compare(state.steam_enthalpy_j_per_kg, row.at("steam_h_j_kg"), row.at("steam_h_j_kg"));
        }
        compare(trial.valve_water_kg, row.at("valve_water_kg_s") * row.at("dt_s"), water);
        ASSERT_LE(largest, agreement) << "step " << n;
    }
    std::cout << "[ measured ] " << GetParam() << ": " << largest << '\n';
}

INSTANTIATE_TEST_SUITE_P(Reference, FullPressurizer,
                         testing::Values("water_added", "first_steam", "collapse",
                                         "valve_passes_water", "valve_takes_the_last_steam",
                                         "flash_through_the_valve", "squeezed"),
                         [](const auto& own) { return own.param; });

} // namespace
