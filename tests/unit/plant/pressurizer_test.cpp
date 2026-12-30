// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The pressurizer by itself (TM (17.4a) to (17.4d)), without the loop: steam let off at saturation,
// squeezed, sprayed, vented, and its relief tank.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module

constexpr double operating_pa = 15.51e6;

Pressurizer vessel() {
    return Pressurizer{
        .volume_m3 = 50.97,
        .water_volume_m3 = 30.58,
        .proportional_heaters = {.capacity = 415.0e3, .none_at_pa = 15.61e6, .full_at_pa = 15.41e6},
        .backup_heaters = {.capacity = 1385.0e3, .none_at_pa = 15.21e6, .full_at_pa = 15.17e6},
        .spray = {.capacity = 38.0, .none_at_pa = 15.68e6, .full_at_pa = 16.03e6},
        .spray_from = {},
        .relief_valves = {.capacity = 52.9, .none_at_pa = 16.20e6, .full_at_pa = 16.30e6},
        .safety_valves = {.capacity = 158.8, .none_at_pa = 17.24e6, .full_at_pa = 17.75e6},
        .relief_tank = ReliefTank{.volume_m3 = 50.97,
                                  .water_volume_m3 = 38.2,
                                  .temperature_k = 322.0,
                                  .pressure_pa = 1.22e5,
                                  .rupture_pressure_pa = 7.91e5}};
}

// The step at the pressure at which the vessel is just filled.
PressurizerTrial settle(const Pressurizer& data, const PressurizerState& start,
                        const PressurizerKnobs& knobs, const PressurizerInflow& inflow,
                        double step_s) {
    double low = start.pressure_pa - 1.0e6;
    double high = start.pressure_pa + 0.9e6;
    PressurizerTrial trial;
    for (int n = 0; n < 60; ++n) {
        const double middle = 0.5 * (low + high);
        const auto tried = try_pressure(data, start, knobs, inflow, middle, step_s);
        EXPECT_TRUE(tried.has_value()) << (tried ? "" : tried.error());
        if (!tried) {
            return trial;
        }
        trial = *tried;
        (trial.excess > 0.0 ? low : high) = middle;
    }
    EXPECT_NEAR(trial.excess, 0.0, 1e-12);
    return trial;
}

double mass_kg(const PressurizerState& state) {
    return state.water_mass_kg + state.steam_mass_kg;
}

double energy_j(const Pressurizer& data, const PressurizerState& state) { // internal
    return (state.water_mass_kg * state.water_enthalpy_j_per_kg) +
           (state.steam_mass_kg * state.steam_enthalpy_j_per_kg) -
           (data.volume_m3 * state.pressure_pa);
}

TEST(Pressurizer, TheSteadyStateStays) {
    const Pressurizer data = vessel();
    const PressurizerState start = steady_pressurizer(data, operating_pa, {}).value();
    EXPECT_NEAR(start.heat_loss_w, 0.5 * 415.0e3, 1.0);
    const PressurizerTrial trial = settle(data, start, {}, {}, 100.0);
    EXPECT_NEAR(trial.end.pressure_pa, operating_pa, 1e-9 * operating_pa);
    EXPECT_NEAR(trial.end.water_mass_kg, start.water_mass_kg, 1e-9 * start.water_mass_kg);
}

// As steam is let off the pressure falls, water boils and steam condenses: both stay saturated, so
// that total mass, energy and volume decide the state. (Rising pressure superheats the steam, and a
// heat loss alone cools the water below saturation.)
TEST(Pressurizer, LettingSteamOffItFollowsTheSaturatedMixture) {
    const Pressurizer data = vessel();
    const PressurizerKnobs knobs{.heaters = 0.0, .spray = 0.0, .relief_valves = 0.1};
    PressurizerState state = steady_pressurizer(data, operating_pa, knobs).value();
    double mass = mass_kg(state);
    double energy = energy_j(data, state);
    for (int n = 0; n < 20; ++n) {
        const PressurizerTrial trial = settle(data, state, knobs, {}, 5.0);
        state = trial.end;
        mass -= 5.0 * trial.relief_kg_per_s;
        energy -= 5.0 * trial.relief_kg_per_s * state.steam_enthalpy_j_per_kg;
    }
    EXPECT_LT(state.pressure_pa, operating_pa - 1.0e5);
    EXPECT_NEAR(mass_kg(state), mass, 1e-10 * mass);
    const auto miss = [&](double pressure_pa) {
        const auto saturated = nts::th::saturation_at(pressure_pa).value();
        const double v_f = 1.0 / saturated.liquid.density_kg_per_m3;
        const double v_g = 1.0 / saturated.vapour.density_kg_per_m3;
        const double steam = (data.volume_m3 - (mass * v_f)) / (v_g - v_f);
        return ((mass - steam) * saturated.liquid.enthalpy_j_per_kg) +
               (steam * saturated.vapour.enthalpy_j_per_kg) - (data.volume_m3 * pressure_pa) -
               energy;
    };
    double low = 14.0e6;
    double high = operating_pa;
    for (int n = 0; n < 60; ++n) {
        const double middle = 0.5 * (low + high);
        (miss(middle) < 0.0 ? low : high) = middle;
    }
    EXPECT_NEAR(state.pressure_pa, low, 1e-8 * low);
}

// Water surges in, no steam condenses: the steam follows its isentrope, at first order in the step.
TEST(Pressurizer, SqueezedSteamKeepsItsEntropy) {
    const Pressurizer data = vessel();
    const PressurizerKnobs idle{.heaters = 0.0, .spray = 0.0, .relief_valves = 0.0};
    PressurizerState first = steady_pressurizer(data, operating_pa, idle).value();
    first.steam_enthalpy_j_per_kg += 2.0e4; // clear of saturation
    first.steam_mass_kg = (data.volume_m3 - data.water_volume_m3) *
                          nts::th::water_state_ph(operating_pa, first.steam_enthalpy_j_per_kg)
                              .value()
                              .properties.density_kg_per_m3;
    const auto entropy = [](const PressurizerState& state) {
        return nts::th::water_state_ph(state.pressure_pa, state.steam_enthalpy_j_per_kg)
            .value()
            .properties.entropy_j_per_kg_k;
    };
    std::vector<double> error;
    for (const int steps : {10, 20, 40}) {
        PressurizerState state = first;
        const double step_s = 20.0 / steps;
        const double surge = 25.0;
        for (int n = 0; n < steps; ++n) {
            state = settle(data, state, idle,
                           {.surge_kg_per_s = surge,
                            .surge_w = surge * 1.5e6,
                            .spray_kg_per_s = 0.0,
                            .spray_w = 0.0},
                           step_s)
                        .end;
        }
        EXPECT_GT(state.pressure_pa, operating_pa + 1.0e5);
        EXPECT_EQ(state.steam_mass_kg, first.steam_mass_kg);
        error.push_back(std::abs(entropy(state) - entropy(first)));
    }
    EXPECT_NEAR(std::log2(error[0] / error[1]), 1.0, 0.1);
    EXPECT_NEAR(std::log2(error[1] / error[2]), 1.0, 0.1);
}

// All at once, against the sums of what goes in and out.
TEST(Pressurizer, MassAndEnergyBalance) {
    const Pressurizer data = vessel();
    PressurizerState state = steady_pressurizer(data, operating_pa, {}).value();
    for (const double surge : {60.0, 40.0, 0.0, -50.0, -80.0}) {
        for (const double relief : {0.0, 0.3}) {
            const PressurizerInflow inflow{.surge_kg_per_s = surge,
                                           .surge_w = surge * 1.5e6,
                                           .spray_kg_per_s = 8.0,
                                           .spray_w = 8.0 * 1.25e6};
            const PressurizerKnobs knobs{
                .heaters = std::nullopt, .spray = std::nullopt, .relief_valves = relief};
            const double step_s = 0.5;
            const PressurizerTrial trial = settle(data, state, knobs, inflow, step_s);
            const double vented = trial.relief_kg_per_s + trial.safety_kg_per_s;
            EXPECT_NEAR(mass_kg(trial.end) - mass_kg(state), step_s * (surge + 8.0 - vented),
                        1e-10 * mass_kg(state));
            const double in_w = inflow.surge_w + inflow.spray_w + trial.heater_w -
                                state.heat_loss_w - (vented * trial.end.steam_enthalpy_j_per_kg);
            EXPECT_NEAR(energy_j(data, trial.end) - energy_j(data, state), step_s * in_w,
                        1e-10 * energy_j(data, state))
                << surge << " " << relief;
            state = trial.end;
        }
    }
}

// Set points: nothing, half and all of a device, whichever way it opens.
TEST(Pressurizer, DevicesFollowTheirSetPoints) {
    const Pressurizer data = vessel();
    EXPECT_EQ(heater_power_w(data, {}, 15.61e6), 0.0);
    EXPECT_NEAR(heater_power_w(data, {}, 15.51e6), 207.5e3, 1e-6);
    EXPECT_NEAR(heater_power_w(data, {}, 15.0e6), 1800.0e3, 1e-6);
    EXPECT_EQ(spray_kg_per_s(data, {}, 15.68e6), 0.0);
    EXPECT_EQ(spray_kg_per_s(data, {}, 17.0e6), 38.0);
    EXPECT_EQ(data.relief_valves.at(16.20e6), 0.0);
    EXPECT_NEAR(data.relief_valves.at(16.25e6), 26.45, 1e-9);
    EXPECT_EQ(heater_power_w(data, {.heaters = 0.25, .spray = {}, .relief_valves = {}}, 17.0e6),
              450.0e3);
}

TEST(Pressurizer, TheReliefTankTakesSteamUntilItsDisksBreak) {
    const Pressurizer data = vessel();
    const ReliefTank tank = data.relief_tank.value_or(ReliefTank{});
    const ReliefTankState start =
        steady_pressurizer(data, operating_pa, {}).value().relief_tank.value_or(ReliefTankState{});
    EXPECT_NEAR(start.pressure_pa, tank.pressure_pa, 1e-9 * tank.pressure_pa);
    const double steam = 1000.0;
    const double enthalpy = 2.596e6;
    const ReliefTankState once = condense_in_tank(tank, start, steam, steam * enthalpy).value();
    EXPECT_FALSE(once.broken);
    EXPECT_NEAR(once.energy_j, start.energy_j + (steam * enthalpy), 1e-12 * once.energy_j);
    // About 1000 kg of steam of 2.6 MJ/kg into 37.7 t of water of 49 degrees.
    EXPECT_NEAR(once.temperature_k - start.temperature_k, 14.8, 0.5);
    EXPECT_GT(once.pressure_pa, start.pressure_pa);
    // In two halves the same.
    const ReliefTankState half =
        condense_in_tank(tank, start, 0.5 * steam, 0.5 * steam * enthalpy).value();
    const ReliefTankState twice =
        condense_in_tank(tank, half, 0.5 * steam, 0.5 * steam * enthalpy).value();
    EXPECT_NEAR(twice.temperature_k, once.temperature_k, 1e-9 * once.temperature_k);
    ReliefTankState state = start;
    std::size_t doses = 0;
    while (!state.broken && doses < 40) {
        state = condense_in_tank(tank, state, steam, steam * enthalpy).value();
        ++doses;
    }
    EXPECT_TRUE(state.broken);
    EXPECT_GT(doses, 4U);
    const ReliefTankState after = condense_in_tank(tank, state, steam, steam * enthalpy).value();
    EXPECT_EQ(after.water_mass_kg, state.water_mass_kg);
}

} // namespace
