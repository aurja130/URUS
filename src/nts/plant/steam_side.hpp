// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The secondary sides of the steam generators and the steam line that joins them (TM §17.11):
// boiling volumes, feedwater, steam valves. SI units.

#include "nts/plant/loop_network.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::plant {

// Water and steam in the shell of a steam generator, of all parallel ones together.
struct BoilingVolume {
    double temperature_k = 0.0;
    double pressure_pa = 0.0;
    double water_kg = 0.0;
    double water_volume_m3 = 0.0;
    double mass_kg = 0.0;                   // with the steam
    double energy_j = 0.0;                  // internal, of both
    std::vector<double> wall_temperature_k; // the layers of Shell::walls, one wall after the other
};

struct SteamSideState {
    std::vector<BoilingVolume> volumes; // per steam generator, in the order of the components
    double line_temperature_k = 0.0;
    double line_pressure_pa = 0.0;
    double demand_kg_per_s = 0.0; // of the turbine
};

struct SteamKnobs {
    double demand_kg_per_s = 0.0;
    std::optional<double> feedwater_temperature_k = std::nullopt; // in the place of the table
    std::vector<std::optional<double>> valve_opening; // by hand, per valve; empty: none is
};

// What the tubes of a steam generator give to steam of a temperature: warm_w - conductance T.
struct TubeHeat {
    double conductance_w_per_k = 0.0;
    double warm_w = 0.0; // sum of conductance and temperature over the cells
    [[nodiscard]] double at(double temperature_k) const {
        return warm_w - (conductance_w_per_k * temperature_k);
    }
};

// Flows over a step, or at the steady state.
struct ShellFlows {
    double steam_kg_per_s = 0.0;  // to the common line
    double valves_kg_per_s = 0.0; // through those at the steam generator
    double feedwater_kg_per_s = 0.0;
    double heat_w = 0.0; // from the tubes
};
struct SteamSideResult {
    SteamSideState state; // at the end
    std::vector<ShellFlows> flows;
    std::vector<double> valve_kg_per_s; // per steam valve, at all its places
    double feedwater_temperature_k = 0.0;
    // Change of the mass and energy of all volumes less what came in, over the full steam flow and
    // over `heat_scale_w`, times the step; 0 at the steady state.
    double mass_defect = 0.0;
    double energy_defect = 0.0;
};

[[nodiscard]] bool has_steam_side(const LoopNetwork& network);
[[nodiscard]] double full_steam_flow_kg_per_s(const LoopNetwork& network); // of all together

// Saturated water and steam as the balances take them, at a temperature within steam_range.
struct Saturated {
    double pressure_pa = 0.0;
    double water_volume_m3_per_kg = 0.0;
    double steam_volume_m3_per_kg = 0.0;
    double water_energy_j_per_kg = 0.0;
    double steam_energy_j_per_kg = 0.0;
    double steam_enthalpy_j_per_kg = 0.0;
};
inline constexpr double coldest_steam_k = 273.16;
inline constexpr double hottest_steam_k = 638.0; // some 19.8 MPa
[[nodiscard]] Saturated saturated_at(double temperature_k);

// One step of all secondary sides (TM (17.14) to (17.18)) as a function of the heat of the tubes.
// The network outlives the object.
class SteamStep {
public:
    // Preconditions: has_steam_side; the knobs hold one opening per valve or none.
    SteamStep(const LoopNetwork& network, const SteamSideState& start, SteamKnobs knobs,
              double step_s);

    // The temperatures at which the line gets what it asks for (TM (17.17)).
    struct Solution {
        double line_temperature_k = 0.0;
        std::vector<double> temperature_k; // per steam generator
        std::vector<bool> on_line;         // whether it has the temperature of the line
    };
    // The error says that no temperature of steam satisfies the balances.
    [[nodiscard]] std::expected<Solution, std::string> solve(std::span<const TubeHeat> tubes) const;

    // The steam F_i that a steam generator must give to the line to end at a temperature; below 0
    // it would have to take some.
    [[nodiscard]] double supply_kg_per_s(std::size_t shell, double temperature_k,
                                         double heat_w) const;
    // What demand and valves draw from the line.
    [[nodiscard]] double drawn_kg_per_s(double line_temperature_k) const;

    // The end of the step at a solution. The error names a steam generator without water or
    // without steam.
    [[nodiscard]] std::expected<SteamSideResult, std::string>
    finish(const Solution& solution, std::span<const TubeHeat> tubes, double heat_scale_w) const;

private:
    // All parallel ones of a component.
    struct Volume {
        const Shell* shell = nullptr;
        std::size_t component = 0;
        double count = 1.0;
        double wanted_water_m3 = 0.0;
        double feedwater_enthalpy_j_per_kg = 0.0;
        double wall_conductance_w_per_k = 0.0; // over the step, TM (17.2b)
        double wall_warm_w = 0.0;
    };
    struct Balance {
        double outflow_kg_per_s = 0.0; // to the line and through the valves
        double valves_kg_per_s = 0.0;
        double feedwater_kg_per_s = 0.0;
        double water_kg = 0.0;
    };
    // The balances of a volume that ends at a temperature, in closed form.
    [[nodiscard]] Balance balance(std::size_t shell, double temperature_k, double heat_w) const;
    [[nodiscard]] double valve_kg_per_s(std::size_t valve,
                                        double pressure_pa) const; // of one place

    const LoopNetwork* network_;
    const SteamSideState* start_;
    SteamKnobs knobs_;
    double step_s_;
    double feedwater_temperature_k_ = 0.0;
    std::vector<Volume> volumes_;
};

// The steady state at the temperatures a loop was solved with: `line_temperature_k`, and per steam
// generator its own and the heat it receives there (TM (17.19)). The valves follow the pressure.
// The error says why there is none: valves that take more steam than boils, no heat.
[[nodiscard]] std::expected<SteamSideResult, std::string>
steady_steam_side(const LoopNetwork& network, double line_temperature_k,
                  std::span<const double> temperature_k, std::span<const double> heat_w);

// The heat that turns feedwater into the steam the knobs ask for at the pressures of `state`, W.
[[nodiscard]] double steam_heat_w(const LoopNetwork& network, const SteamSideState& state,
                                  const SteamKnobs& knobs);
// What water, steam and, within a step, the metal of all shells take up per kelvin, J/K.
[[nodiscard]] double steam_heat_capacity_j_per_k(const LoopNetwork& network,
                                                 const SteamSideState& state, double step_s);

} // namespace nts::plant
