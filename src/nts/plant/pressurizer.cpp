// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/pressurizer.hpp"

#include "nts/plant/loop_network.hpp"
#include "nts/th/if97.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <expected>
#include <format>
#include <optional>
#include <string>

namespace nts::plant {
namespace {

constexpr double gas_constant_j_per_mol_k = 8.314462618;
constexpr double nitrogen_cv_j_per_mol_k = 2.5 * gas_constant_j_per_mol_k;

std::expected<double, std::string> density(double pressure_pa, double enthalpy_j_per_kg) {
    return th::water_state_ph(pressure_pa, enthalpy_j_per_kg)
        .transform([](const th::WaterState& state) { return state.properties.density_kg_per_m3; })
        .transform_error([](const th::WaterStateError& error) { return error.message; });
}

double by_hand_or(const std::optional<double>& fraction, double capacity, double by_pressure) {
    return fraction ? *fraction * capacity : by_pressure;
}

// Saturated water of the relief tank and the pressure of its vapour.
struct TankWater {
    double vapour_pressure_pa = 0.0;
    double volume_m3_per_kg = 0.0;
    double energy_j_per_kg = 0.0;
    double heat_capacity_j_per_kg_k = 0.0; // for the size of a Newton step
};

std::expected<TankWater, std::string> tank_water(double temperature_k) {
    return th::saturation_pressure_at(temperature_k)
        .and_then(
            [&](double pressure_pa) { return th::water_state_pt(pressure_pa, temperature_k); })
        .transform([](const th::WaterState& state) {
            const th::if97::ThermodynamicState& p = state.properties;
            return TankWater{.vapour_pressure_pa = p.pressure_pa,
                             .volume_m3_per_kg = p.specific_volume_m3_per_kg,
                             .energy_j_per_kg = p.internal_energy_j_per_kg,
                             .heat_capacity_j_per_kg_k = p.cp_j_per_kg_k};
        })
        .transform_error([](const th::WaterStateError& error) { return error.message; });
}

std::expected<ReliefTankState, std::string> steady_tank(const ReliefTank& tank) {
    return tank_water(tank.temperature_k).transform([&](const TankWater& water) {
        ReliefTankState state{.water_mass_kg = tank.water_volume_m3 / water.volume_m3_per_kg,
                              .nitrogen_mol = (tank.pressure_pa - water.vapour_pressure_pa) *
                                              (tank.volume_m3 - tank.water_volume_m3) /
                                              (gas_constant_j_per_mol_k * tank.temperature_k),
                              .energy_j = 0.0,
                              .temperature_k = tank.temperature_k,
                              .pressure_pa = tank.pressure_pa,
                              .broken = false};
        state.energy_j = (state.water_mass_kg * water.energy_j_per_kg) +
                         (state.nitrogen_mol * nitrogen_cv_j_per_mol_k * tank.temperature_k);
        return state;
    });
}

} // namespace

double heater_power_w(const Pressurizer& vessel, const PressurizerKnobs& knobs,
                      double pressure_pa) {
    return by_hand_or(
        knobs.heaters, vessel.proportional_heaters.capacity + vessel.backup_heaters.capacity,
        vessel.proportional_heaters.at(pressure_pa) + vessel.backup_heaters.at(pressure_pa));
}

double spray_kg_per_s(const Pressurizer& vessel, const PressurizerKnobs& knobs,
                      double pressure_pa) {
    return by_hand_or(knobs.spray, vessel.spray.capacity, vessel.spray.at(pressure_pa));
}

std::expected<PressurizerState, std::string>
steady_pressurizer(const Pressurizer& vessel, double pressure_pa, const PressurizerKnobs& knobs) {
    const auto saturated = th::saturation_at(pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    PressurizerState state{.pressure_pa = pressure_pa,
                           .water_mass_kg =
                               vessel.water_volume_m3 * saturated->liquid.density_kg_per_m3,
                           .water_enthalpy_j_per_kg = saturated->liquid.enthalpy_j_per_kg,
                           .steam_mass_kg = (vessel.volume_m3 - vessel.water_volume_m3) *
                                            saturated->vapour.density_kg_per_m3,
                           .steam_enthalpy_j_per_kg = saturated->vapour.enthalpy_j_per_kg,
                           .heat_loss_w = heater_power_w(vessel, knobs, pressure_pa),
                           .relief_tank = std::nullopt};
    if (vessel.relief_tank) {
        const std::expected<ReliefTankState, std::string> tank = steady_tank(*vessel.relief_tank);
        if (!tank) {
            return std::unexpected(tank.error());
        }
        state.relief_tank = *tank;
    }
    return state;
}

std::expected<PressurizerTrial, std::string> try_pressure(const Pressurizer& vessel,
                                                          const PressurizerState& start,
                                                          const PressurizerKnobs& knobs,
                                                          const PressurizerInflow& inflow,
                                                          double pressure_pa, double step_s) {
    const auto saturated = th::saturation_at(pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    const double h_f = saturated->liquid.enthalpy_j_per_kg;
    const double h_g = saturated->vapour.enthalpy_j_per_kg;
    const double rise = pressure_pa - start.pressure_pa;

    PressurizerTrial trial;
    trial.end = start;
    trial.end.pressure_pa = pressure_pa;
    trial.heater_w = heater_power_w(vessel, knobs, pressure_pa);
    trial.relief_kg_per_s = by_hand_or(knobs.relief_valves, vessel.relief_valves.capacity,
                                       vessel.relief_valves.at(pressure_pa));
    trial.safety_kg_per_s = vessel.safety_valves.at(pressure_pa);
    const double released = step_s * (trial.relief_kg_per_s + trial.safety_kg_per_s);
    const double sprayed = step_s * inflow.spray_kg_per_s;
    // What the droplets take up from the steam until they are saturated.
    const double droplet_heat = (sprayed * h_f) - (step_s * inflow.spray_w);

    // The volumes weigh the work of the pressure, and the steam's enthalpy the condensate, but
    // both only as their changes over the step: a few rounds settle them.
    double water_volume = start.water_mass_kg / saturated->liquid.density_kg_per_m3;
    double steam_enthalpy = std::max(start.steam_enthalpy_j_per_kg, h_g);
    constexpr int round_limit = 60;
    bool settled = false;
    for (int round = 0; round < round_limit && !settled; ++round) {
        const double volume_before = water_volume;
        const double enthalpy_before = steam_enthalpy;
        const double by_spray = droplet_heat / (steam_enthalpy - h_f);
        // Steam: the work of the pressure, then what condenses.
        double steam = start.steam_mass_kg;
        steam_enthalpy =
            start.steam_enthalpy_j_per_kg + ((vessel.volume_m3 - water_volume) * rise / steam);
        double condensed = 0.0;
        if (steam_enthalpy < h_g) {
            condensed = steam * (h_g - steam_enthalpy) / (h_g - h_f);
            steam -= condensed;
            steam_enthalpy = h_g;
        }
        // Water: all that comes in, then what boils off.
        const double joined = sprayed + by_spray + condensed;
        double water = start.water_mass_kg + (step_s * inflow.surge_kg_per_s) + joined;
        const double water_energy = (start.water_mass_kg * start.water_enthalpy_j_per_kg) +
                                    (step_s * inflow.surge_w) + (joined * h_f) +
                                    (step_s * (trial.heater_w - start.heat_loss_w)) +
                                    (water_volume * rise);
        if (water <= 0.0) {
            trial.excess = -1.0;
            trial.without_water = true;
            return trial;
        }
        double water_enthalpy = water_energy / water;
        if (water_enthalpy > h_f) {
            const double boiled = (water_energy - (water * h_f)) / (h_g - h_f);
            water -= boiled;
            water_enthalpy = h_f;
            steam_enthalpy = ((steam * steam_enthalpy) + (boiled * h_g)) / (steam + boiled);
            steam += boiled;
        }
        steam -= by_spray + released;
        if (water <= 0.0 || steam <= 0.0) {
            trial.excess = -1.0;
            trial.without_water = water <= 0.0;
            return trial;
        }
        const std::expected<double, std::string> water_density =
            density(pressure_pa, water_enthalpy);
        if (!water_density) {
            return std::unexpected(water_density.error());
        }
        water_volume = water / *water_density;
        trial.end.water_mass_kg = water;
        trial.end.water_enthalpy_j_per_kg = water_enthalpy;
        trial.end.steam_mass_kg = steam;
        trial.end.steam_enthalpy_j_per_kg = steam_enthalpy;
        settled = std::abs(water_volume - volume_before) <= 1.0e-12 * vessel.volume_m3 &&
                  std::abs(steam_enthalpy - enthalpy_before) <= 1.0e-12 * steam_enthalpy;
    }
    if (!settled) {
        return std::unexpected(std::format("water and steam do not settle at {} Pa", pressure_pa));
    }
    const std::expected<double, std::string> steam_density =
        density(pressure_pa, trial.end.steam_enthalpy_j_per_kg);
    if (!steam_density) {
        return std::unexpected(steam_density.error());
    }
    trial.water_volume_m3 = water_volume;
    trial.steam_volume_m3 = trial.end.steam_mass_kg / *steam_density;
    trial.excess = ((trial.water_volume_m3 + trial.steam_volume_m3) / vessel.volume_m3) - 1.0;
    return trial;
}

std::expected<ReliefTankState, std::string> condense_in_tank(const ReliefTank& tank,
                                                             const ReliefTankState& start,
                                                             double steam_kg, double enthalpy_j) {
    if (start.broken || steam_kg == 0.0) {
        return start;
    }
    ReliefTankState end = start;
    end.water_mass_kg += steam_kg;
    end.energy_j += enthalpy_j;
    // The energy decides the temperature, and this the pressure.
    std::expected<TankWater, std::string> water = tank_water(end.temperature_k);
    double miss = 0.0;
    constexpr int step_limit = 50;
    for (int step = 0; step <= step_limit && water; ++step) {
        miss = end.energy_j - (end.water_mass_kg * water->energy_j_per_kg) -
               (end.nitrogen_mol * nitrogen_cv_j_per_mol_k * end.temperature_k);
        if (std::abs(miss) <= 1.0e-13 * std::abs(end.energy_j)) {
            break;
        }
        end.temperature_k += miss / ((end.water_mass_kg * water->heat_capacity_j_per_kg_k) +
                                     (end.nitrogen_mol * nitrogen_cv_j_per_mol_k));
        water = tank_water(end.temperature_k);
    }
    if (!water) {
        return std::unexpected(water.error());
    }
    if (std::abs(miss) > 1.0e-12 * std::abs(end.energy_j)) {
        return std::unexpected(
            std::format("no temperature found, the energy misses by {:.3e} J", miss));
    }
    const double gas_volume = tank.volume_m3 - (end.water_mass_kg * water->volume_m3_per_kg);
    if (gas_volume <= 0.0) { // full of water
        end.broken = true;
        end.pressure_pa = tank.rupture_pressure_pa;
        return end;
    }
    end.pressure_pa =
        (end.nitrogen_mol * gas_constant_j_per_mol_k * end.temperature_k / gas_volume) +
        water->vapour_pressure_pa;
    end.broken = end.pressure_pa >= tank.rupture_pressure_pa;
    return end;
}

} // namespace nts::plant
