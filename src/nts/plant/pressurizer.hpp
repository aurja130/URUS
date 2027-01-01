// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The pressurizer by itself: water and steam over a time step at a given pressure, its heaters,
// spray and valves, and the tank that takes the steam (TM (17.4a) to (17.4e)). It may hold water
// alone. SI units.

#include "nts/plant/loop_network.hpp"

#include <expected>
#include <optional>
#include <string>

namespace nts::plant {

struct ReliefTankState {
    double water_mass_kg = 0.0;
    double nitrogen_mol = 0.0;
    double energy_j = 0.0; // internal, of water and nitrogen
    double temperature_k = 0.0;
    double pressure_pa = 0.0;
    bool broken = false; // the rupture disks; the tank then keeps its state
};

struct PressurizerState {
    double pressure_pa = 0.0;
    double water_mass_kg = 0.0;
    double water_enthalpy_j_per_kg = 0.0;
    double steam_mass_kg = 0.0;           // 0: full of water
    double steam_enthalpy_j_per_kg = 0.0; // without steam that of saturation
    double heat_loss_w = 0.0;             // constant
    std::optional<ReliefTankState> relief_tank;
};

// Devices worked by hand, as fractions of their capacity; the others follow the pressure.
struct PressurizerKnobs {
    std::optional<double> heaters; // of proportional and backup heaters together
    std::optional<double> spray;
    std::optional<double> relief_valves;
    // What the letdown holds at the end of the step, at most one of the two (TM §17.7).
    std::optional<double> held_pressure_pa = std::nullopt;
    std::optional<double> held_water_volume_m3 = std::nullopt;
};

// What the loop does to the vessel over a step.
struct PressurizerInflow {
    double surge_kg_per_s = 0.0; // into the vessel
    double surge_w = 0.0;        // the enthalpy it carries
    double spray_kg_per_s = 0.0;
    double spray_w = 0.0;
};

// The vessel at the end of a step at one pressure.
struct PressurizerTrial {
    PressurizerState end; // the relief tank still as at the start
    double water_volume_m3 = 0.0;
    double steam_volume_m3 = 0.0; // of the steam at that pressure
    double heater_w = 0.0;
    double relief_kg_per_s = 0.0; // steam, then water
    double safety_kg_per_s = 0.0;
    double valve_water_kg = 0.0; // of what both let off over the step, as water
    double valve_heat_j = 0.0;   // the enthalpy of all they let off
    // The two volumes over that of the vessel, less 1: above 0 the pressure must rise.
    double excess = 0.0;
    bool without_water = false; // none is left; the rest is then not set
    // The steam would be hotter than the water properties reach: at a pressure far above the right
    // one, where its volume is only a guide, or a vessel that cannot go on.
    bool too_hot = false;
};

// Both regions saturated at `pressure_pa`, the heat loss what the heaters give there; or full of
// water of its own temperature, without heat and loss.
[[nodiscard]] std::expected<PressurizerState, std::string>
steady_pressurizer(const Pressurizer& vessel, double pressure_pa, const PressurizerKnobs& knobs);

[[nodiscard]] double heater_power_w(const Pressurizer& vessel, const PressurizerKnobs& knobs,
                                    double pressure_pa);
// With all pumps of its legs at their steady flow.
[[nodiscard]] double spray_kg_per_s(const Pressurizer& vessel, const PressurizerKnobs& knobs,
                                    double pressure_pa);

// The step from `start` over `step_s` if it ended at `pressure_pa`, with steam or without. Without
// water left the excess is -1: too much has left. The error is that of the water properties.
[[nodiscard]] std::expected<PressurizerTrial, std::string>
try_pressure(const Pressurizer& vessel, const PressurizerState& start,
             const PressurizerKnobs& knobs, const PressurizerInflow& inflow, double pressure_pa,
             double step_s);

// The relief tank after it has taken `steam_kg` of steam or water with `enthalpy_j`.
[[nodiscard]] std::expected<ReliefTankState, std::string>
condense_in_tank(const ReliefTank& tank, const ReliefTankState& start, double steam_kg,
                 double enthalpy_j);

} // namespace nts::plant
