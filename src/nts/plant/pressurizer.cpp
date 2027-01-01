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
    double heat_loss_w = heater_power_w(vessel, knobs, pressure_pa);
    th::if97::ThermodynamicState water_state = saturated->liquid;
    if (vessel.water_temperature_k) {
        const auto water = th::water_state_pt(pressure_pa, *vessel.water_temperature_k);
        if (!water || water->phase != th::WaterPhase::liquid) {
            return std::unexpected(water ? std::format("no water of {} K at {} Pa",
                                                       *vessel.water_temperature_k, pressure_pa)
                                         : water.error().message);
        }
        water_state = water->properties;
        heat_loss_w = 0.0;
    }
    PressurizerState state{.pressure_pa = pressure_pa,
                           .water_mass_kg = vessel.water_volume_m3 * water_state.density_kg_per_m3,
                           .water_enthalpy_j_per_kg = water_state.enthalpy_j_per_kg,
                           .steam_mass_kg = (vessel.volume_m3 - vessel.water_volume_m3) *
                                            saturated->vapour.density_kg_per_m3,
                           .steam_enthalpy_j_per_kg = saturated->vapour.enthalpy_j_per_kg,
                           .heat_loss_w = heat_loss_w,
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

namespace {

// Two arguments with the values of a falling function there, which its root lies between.
struct Bracket {
    double low = 0.0;
    double at_low = 0.0;
    double high = 0.0;
    double at_high = 0.0;
};

// The root of `value` in `bracket`, by the secant that halves the value of an end that stays, until
// the ends are `width` or neighbouring numbers apart; the upper end, unless one hits it.
template <typename Value>
std::expected<double, std::string> falling_root(Bracket bracket, double width, const Value& value) {
    auto& [low, at_low, high, at_high] = bracket;
    int kept = 0; // the end that stayed in the last step: 1 high, -1 low
    for (int n = 0; n < 200 && high - low > width; ++n) {
        double middle = high - (at_high * (high - low) / (at_high - at_low));
        if (middle <= low || middle >= high) {
            middle = 0.5 * (low + high);
        }
        if (middle <= low || middle >= high) {
            break;
        }
        const std::expected<double, std::string> here = value(middle);
        if (!here || *here == 0.0) {
            return here.transform([middle](double) { return middle; });
        }
        if (*here > 0.0) {
            low = middle;
            at_low = *here;
            at_high = kept == 1 ? 0.5 * at_high : at_high;
            kept = 1;
        } else {
            high = middle;
            at_high = *here;
            at_low = kept == -1 ? 0.5 * at_low : at_low;
            kept = -1;
        }
    }
    return high;
}

// A step that is to end at one pressure.
class VesselStep {
public:
    VesselStep(const Pressurizer& vessel, const PressurizerState& start,
               const PressurizerKnobs& knobs, const PressurizerInflow& inflow,
               const th::SaturationState& saturated, double pressure_pa, double step_s)
        : start_(&start), inflow_(&inflow), volume_(vessel.volume_m3), pressure_(pressure_pa),
          rise_(pressure_pa - start.pressure_pa), step_(step_s),
          h_f_(saturated.liquid.enthalpy_j_per_kg), h_g_(saturated.vapour.enthalpy_j_per_kg),
          water_density_(saturated.liquid.density_kg_per_m3) {
        trial_.end = start;
        trial_.end.pressure_pa = pressure_pa;
        trial_.heater_w = heater_power_w(vessel, knobs, pressure_pa);
        trial_.relief_kg_per_s = by_hand_or(knobs.relief_valves, vessel.relief_valves.capacity,
                                            vessel.relief_valves.at(pressure_pa));
        trial_.safety_kg_per_s = vessel.safety_valves.at(pressure_pa);
        released_ = step_s * (trial_.relief_kg_per_s + trial_.safety_kg_per_s);
        sprayed_ = step_s * inflow.spray_kg_per_s;
        // What the droplets take up from the steam until they are saturated.
        droplet_heat_ = (sprayed_ * h_f_) - (step_s * inflow.spray_w);
    }

    // TM (17.4a), (17.4b). Unset where no steam would be left, or water and steam do not settle.
    [[nodiscard]] std::expected<std::optional<PressurizerTrial>, std::string> with_steam() {
        // The volumes weigh the work of the pressure, and the steam's enthalpy the condensate, but
        // both only as their changes over the step: a few rounds settle them.
        double water_volume = start_->water_mass_kg / water_density_;
        double steam_enthalpy = std::max(start_->steam_enthalpy_j_per_kg, h_g_);
        constexpr int round_limit = 60;
        for (int round = 0; round < round_limit; ++round) {
            const double volume_before = water_volume;
            const double enthalpy_before = steam_enthalpy;
            const double by_spray = droplet_heat_ / (steam_enthalpy - h_f_);
            // Steam: the work of the pressure, then what condenses.
            double steam = start_->steam_mass_kg;
            steam_enthalpy =
                start_->steam_enthalpy_j_per_kg + ((volume_ - water_volume) * rise_ / steam);
            double condensed = 0.0;
            if (steam_enthalpy < h_g_) {
                condensed = steam * (h_g_ - steam_enthalpy) / (h_g_ - h_f_);
                steam -= condensed;
                steam_enthalpy = h_g_;
            }
            // Water: all that comes in, then what boils off.
            const double joined = sprayed_ + by_spray + condensed;
            double water = start_->water_mass_kg + (step_ * inflow_->surge_kg_per_s) + joined;
            const double water_energy = water_energy_j(joined, water_volume);
            if (water <= 0.0) {
                return without_water();
            }
            double water_enthalpy = water_energy / water;
            if (water_enthalpy > h_f_) {
                const double boiled = (water_energy - (water * h_f_)) / (h_g_ - h_f_);
                water -= boiled;
                water_enthalpy = h_f_;
                steam_enthalpy = ((steam * steam_enthalpy) + (boiled * h_g_)) / (steam + boiled);
                steam += boiled;
            }
            steam -= by_spray + released_;
            if (water <= 0.0) {
                return without_water();
            }
            if (steam <= 0.0) {
                return std::nullopt;
            }
            const std::expected<double, std::string> water_density =
                density(pressure_, water_enthalpy);
            if (!water_density) {
                return std::unexpected(water_density.error());
            }
            water_volume = water / *water_density;
            trial_.end.water_mass_kg = water;
            trial_.end.water_enthalpy_j_per_kg = water_enthalpy;
            trial_.end.steam_mass_kg = steam;
            trial_.end.steam_enthalpy_j_per_kg = steam_enthalpy;
            if (std::abs(water_volume - volume_before) <= 1.0e-12 * volume_ &&
                std::abs(steam_enthalpy - enthalpy_before) <= 1.0e-12 * steam_enthalpy) {
                trial_.valve_heat_j = released_ * steam_enthalpy;
                return filled(water_volume);
            }
        }
        return std::nullopt;
    }

    // The same where little steam is there: the volume of the water by a root, and the vessel
    // without steam where none is left.
    [[nodiscard]] std::expected<PressurizerTrial, std::string> with_little_steam() {
        const auto miss = [this](double at) -> std::expected<double, std::string> {
            return at_volume(at).transform(
                [at](const PressurizerTrial& trial) { return trial.water_volume_m3 - at; });
        };
        constexpr double low = 0.0;
        double high = volume_;
        const std::expected<double, std::string> at_low = miss(low);
        std::expected<double, std::string> at_high = miss(high);
        for (int n = 0; n < 60 && at_high && *at_high > 0.0; ++n) {
            high *= 2.0;
            at_high = miss(high);
        }
        if (!at_low || !at_high) {
            return std::unexpected(at_low ? at_high.error() : at_low.error());
        }
        return falling_root({.low = low, .at_low = *at_low, .high = high, .at_high = *at_high},
                            1.0e-14 * volume_, miss)
            .and_then([this](double at) { return at_volume(at); });
    }

    // TM (17.4e), after the valves have let off `steam_kg` of steam of `steam_enthalpy`.
    [[nodiscard]] std::expected<PressurizerTrial, std::string>
    together(double steam_kg, double steam_enthalpy) const {
        const double mass = start_->water_mass_kg + start_->steam_mass_kg +
                            (step_ * inflow_->surge_kg_per_s) + sprayed_ - steam_kg;
        const double energy = (start_->water_mass_kg * start_->water_enthalpy_j_per_kg) +
                              (start_->steam_mass_kg * start_->steam_enthalpy_j_per_kg) +
                              (step_ * (inflow_->surge_w + inflow_->spray_w + trial_.heater_w -
                                        start_->heat_loss_w)) +
                              (volume_ * rise_) - (steam_kg * steam_enthalpy);
        if (mass <= 0.0) {
            return without_water();
        }
        const double boiled = std::max(0.0, (energy - (mass * h_f_)) / (h_g_ - h_f_));
        const double boiled_let_off = std::min(boiled, released_ - steam_kg);
        const double let_off = released_ - steam_kg - boiled_let_off;
        const double water = mass - boiled - let_off;
        if (water <= 0.0) {
            return without_water();
        }
        const double water_enthalpy = boiled > 0.0 ? h_f_ : energy / mass;
        const std::expected<double, std::string> water_density = density(pressure_, water_enthalpy);
        if (!water_density) {
            return std::unexpected(water_density.error());
        }
        VesselStep result = *this;
        result.trial_.end.water_mass_kg = water;
        result.trial_.end.water_enthalpy_j_per_kg = water_enthalpy;
        result.trial_.end.steam_mass_kg = boiled - boiled_let_off;
        result.trial_.end.steam_enthalpy_j_per_kg = h_g_;
        result.trial_.valve_water_kg = let_off;
        result.trial_.valve_heat_j =
            (steam_kg * steam_enthalpy) + (boiled_let_off * h_g_) + (let_off * water_enthalpy);
        return result.filled(water / *water_density);
    }

private:
    // Of the water before it boils, with `joined` saturated water, in the volume `water_volume`.
    [[nodiscard]] double water_energy_j(double joined, double water_volume) const {
        return (start_->water_mass_kg * start_->water_enthalpy_j_per_kg) +
               (step_ * inflow_->surge_w) + (joined * h_f_) +
               (step_ * (trial_.heater_w - start_->heat_loss_w)) + (water_volume * rise_);
    }

    // (17.4a) with the work of a water volume: explicit, since what boils does not depend on what
    // the spray condenses.
    [[nodiscard]] std::expected<PressurizerTrial, std::string>
    at_volume(double water_volume) const {
        double steam = start_->steam_mass_kg;
        double steam_enthalpy =
            start_->steam_enthalpy_j_per_kg + ((volume_ - water_volume) * rise_ / steam);
        double condensed = 0.0;
        if (steam_enthalpy < h_g_) {
            condensed = steam * (h_g_ - steam_enthalpy) / (h_g_ - h_f_);
            steam -= condensed;
            steam_enthalpy = h_g_;
        }
        const double joined = sprayed_ + condensed;
        double water = start_->water_mass_kg + (step_ * inflow_->surge_kg_per_s) + joined;
        double water_energy = water_energy_j(joined, water_volume);
        const double boiled = std::max(0.0, (water_energy - (water * h_f_)) / (h_g_ - h_f_));
        if (boiled > 0.0) {
            water -= boiled;
            water_energy = water * h_f_;
            if (steam + boiled > 0.0) {
                steam_enthalpy = ((steam * steam_enthalpy) + (boiled * h_g_)) / (steam + boiled);
            }
            steam += boiled;
        }
        const double by_spray = droplet_heat_ / (steam_enthalpy - h_f_);
        const double left = steam - by_spray - released_;
        if (left <= 0.0) {
            return together(std::clamp(steam - by_spray, 0.0, released_), steam_enthalpy);
        }
        water += by_spray;
        water_energy += by_spray * h_f_;
        if (water <= 0.0) {
            return without_water();
        }
        const std::expected<double, std::string> water_density =
            density(pressure_, water_energy / water);
        if (!water_density) {
            return std::unexpected(water_density.error());
        }
        VesselStep result = *this;
        result.trial_.end.water_mass_kg = water;
        result.trial_.end.water_enthalpy_j_per_kg = water_energy / water;
        result.trial_.end.steam_mass_kg = left;
        result.trial_.end.steam_enthalpy_j_per_kg = steam_enthalpy;
        result.trial_.valve_heat_j = released_ * steam_enthalpy;
        return result.filled(water / *water_density);
    }

    [[nodiscard]] PressurizerTrial without_water() const {
        PressurizerTrial trial = trial_;
        trial.excess = -1.0;
        trial.without_water = true;
        return trial;
    }

    // The trial with the volumes of what it ends with.
    [[nodiscard]] std::expected<PressurizerTrial, std::string> filled(double water_volume) const {
        PressurizerTrial trial = trial_;
        trial.water_volume_m3 = water_volume;
        if (trial.end.steam_mass_kg > 0.0) {
            const auto hottest = th::water_state_pt(pressure_, th::envelope_max_temperature_k);
            if (!hottest) {
                return std::unexpected(hottest.error().message);
            }
            trial.too_hot =
                trial.end.steam_enthalpy_j_per_kg > hottest->properties.enthalpy_j_per_kg;
            const std::expected<double, std::string> steam_density =
                trial.too_hot ? hottest->properties.density_kg_per_m3
                              : density(pressure_, trial.end.steam_enthalpy_j_per_kg);
            if (!steam_density) {
                return std::unexpected(steam_density.error());
            }
            trial.steam_volume_m3 = trial.end.steam_mass_kg / *steam_density;
        }
        trial.excess = ((trial.water_volume_m3 + trial.steam_volume_m3) / volume_) - 1.0;
        return trial;
    }

    const PressurizerState* start_;
    const PressurizerInflow* inflow_;
    double volume_;
    double pressure_;
    double rise_;
    double step_;
    double h_f_;
    double h_g_;
    double water_density_;  // saturated
    double released_ = 0.0; // kg, by all valves
    double sprayed_ = 0.0;  // kg
    double droplet_heat_ = 0.0;
    PressurizerTrial trial_;
};

// Less steam than this part of the vessel is none: its collapse moves the pressure by some 1 Pa.
constexpr double least_steam_volume = 1.0e-9;

bool holds_steam(const Pressurizer& vessel, const PressurizerState& state) {
    // Steam is lighter than 200 kg/m^3.
    if (state.steam_mass_kg > 200.0 * least_steam_volume * vessel.volume_m3) {
        return true;
    }
    const auto saturated = th::saturation_at(state.pressure_pa);
    return saturated && state.steam_mass_kg > least_steam_volume * vessel.volume_m3 *
                                                  saturated->vapour.density_kg_per_m3;
}

} // namespace

std::expected<PressurizerTrial, std::string> try_pressure(const Pressurizer& vessel,
                                                          const PressurizerState& start,
                                                          const PressurizerKnobs& knobs,
                                                          const PressurizerInflow& inflow,
                                                          double pressure_pa, double step_s) {
    const auto saturated = th::saturation_at(pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    VesselStep step(vessel, start, knobs, inflow, *saturated, pressure_pa, step_s);
    if (!holds_steam(vessel, start)) {
        return step.together(0.0, 0.0);
    }
    const std::expected<std::optional<PressurizerTrial>, std::string> trial = step.with_steam();
    if (!trial) {
        return std::unexpected(trial.error());
    }
    return *trial ? **trial : step.with_little_steam();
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
