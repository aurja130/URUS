// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/steam_side.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace nts::plant {
namespace {

struct Place {
    std::size_t component = 0;
    double count = 1.0;
    const Shell* shell = nullptr;
};

// The steam generators with their shells, in the order of the components.
std::vector<Place> shells_of(const LoopNetwork& network) {
    std::vector<Place> places;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const Component& component = network.components[c];
        const auto* generator = std::get_if<SteamGenerator>(&component.data);
        if (generator != nullptr && generator->shell) {
            places.push_back({.component = c,
                              .count = static_cast<double>(component.count),
                              .shell = &*generator->shell});
        }
    }
    return places;
}

const SteamSideData& data_of(const LoopNetwork& network) {
    NTS_ASSERT(network.steam_side.has_value(), "the plant has a secondary side");
    return *network.steam_side;
}

double programmed_water_m3(const Shell& shell, double demand) {
    return shell.no_load_water_volume_m3 +
           ((shell.full_load_water_volume_m3 - shell.no_load_water_volume_m3) *
            std::clamp(demand, 0.0, 1.0));
}

double table_value(const std::vector<CurvePoint>& points, double argument) {
    const auto above = std::ranges::lower_bound(
        points, argument, {}, [](const CurvePoint& point) { return point[0]; });
    if (above == points.begin()) {
        return points.front()[1];
    }
    if (above == points.end()) {
        return points.back()[1];
    }
    const CurvePoint& below = *(above - 1);
    return below[1] +
           (((*above)[1] - below[1]) * (argument - below[0]) / ((*above)[0] - below[0]));
}

// Of water at a temperature, at a pressure or at least that of its saturation.
double feedwater_enthalpy(double temperature_k, double pressure_pa) {
    const auto saturation = th::saturation_pressure_at(temperature_k);
    NTS_ASSERT(saturation.has_value(), "feedwater has a saturation pressure");
    const auto water = th::water_state_pt(std::max(pressure_pa, *saturation), temperature_k);
    NTS_ASSERT(water.has_value(), "feedwater is water");
    return water->properties.enthalpy_j_per_kg;
}

// TM (17.18), all equal ones of a valve at one place.
double valve_flow(const SteamValve& valve, const std::optional<double>& by_hand,
                  double pressure_pa) {
    const double opening =
        by_hand.value_or(std::clamp((pressure_pa - valve.shut_at_pa) /
                                        (valve.open_at_pa - valve.shut_at_pa),
                                    0.0, 1.0));
    return static_cast<double>(valve.count) * valve.capacity_kg_per_s * opening * pressure_pa /
           valve.capacity_pressure_pa;
}

std::optional<double> opening_of(const SteamKnobs& knobs, std::size_t valve) {
    return knobs.valve_opening.empty() ? std::nullopt : knobs.valve_opening[valve];
}

// The valves at the line, or at the steam generator `component` with `count` parallel ones.
double valves_at(const LoopNetwork& network, const SteamKnobs& knobs,
                 std::optional<std::size_t> component, double count, double pressure_pa) {
    double flow = 0.0;
    const std::vector<SteamValve>& valves = data_of(network).valves;
    for (std::size_t v = 0; v < valves.size(); ++v) {
        const bool here = component ? std::ranges::contains(valves[v].at, *component)
                                    : valves[v].at.empty();
        if (here) {
            flow += count * valve_flow(valves[v], opening_of(knobs, v), pressure_pa);
        }
    }
    return flow;
}

// Per valve over all its places.
std::vector<double> valve_flows(const LoopNetwork& network, const SteamKnobs& knobs,
                                const SteamSideState& state) {
    const std::vector<Place> places = shells_of(network);
    std::vector<double> flows;
    const std::vector<SteamValve>& valves = data_of(network).valves;
    for (std::size_t v = 0; v < valves.size(); ++v) {
        const std::optional<double> by_hand = opening_of(knobs, v);
        double flow =
            valves[v].at.empty() ? valve_flow(valves[v], by_hand, state.line_pressure_pa) : 0.0;
        for (std::size_t i = 0; i < places.size(); ++i) {
            if (std::ranges::contains(valves[v].at, places[i].component)) {
                flow += places[i].count *
                        valve_flow(valves[v], by_hand, state.volumes[i].pressure_pa);
            }
        }
        flows.push_back(flow);
    }
    return flows;
}

// TM (17.14) at `water_kg`, in a volume `volume_m3`.
BoilingVolume boiling_volume(double temperature_k, double water_kg, double volume_m3) {
    const Saturated at = saturated_at(temperature_k);
    const double water_m3 = water_kg * at.water_volume_m3_per_kg;
    const double steam_kg = (volume_m3 - water_m3) / at.steam_volume_m3_per_kg;
    return {.temperature_k = temperature_k,
            .pressure_pa = at.pressure_pa,
            .water_kg = water_kg,
            .water_volume_m3 = water_m3,
            .mass_kg = water_kg + steam_kg,
            .energy_j =
                (water_kg * at.water_energy_j_per_kg) + (steam_kg * at.steam_energy_j_per_kg),
            .wall_temperature_k = {}};
}

// The wall of all parallel ones.
th::MetalWall of_all(th::MetalWall wall, double count) {
    wall.area_m2 *= count;
    return wall;
}

// Where a falling function is 0 between two temperatures at which its values differ in sign, to
// round-off: the false position with Illinois's halving.
template <typename Falling>
double root_between(double low, double low_value, double high, double high_value,
                    const Falling& falling) {
    constexpr int step_limit = 200;
    constexpr double tolerance_k = 1.0e-12;
    int kept = 0; // the end that stayed in the last step: 1 high, -1 low
    for (int step = 0; step < step_limit && high - low > tolerance_k; ++step) {
        double middle = high - (high_value * (high - low) / (high_value - low_value));
        if (!(middle > low && middle < high)) {
            middle = 0.5 * (low + high);
        }
        if (middle == low || middle == high) {
            break;
        }
        const double value = falling(middle);
        if (value == 0.0) {
            return middle;
        }
        if (value > 0.0) {
            high_value *= kept == 1 ? 0.5 : 1.0;
            kept = 1;
            low = middle;
            low_value = value;
        } else {
            low_value *= kept == -1 ? 0.5 : 1.0;
            kept = -1;
            high = middle;
            high_value = value;
        }
    }
    return std::abs(low_value) < std::abs(high_value) ? low : high;
}

// Where `falling` is 0, sought from `start` in growing moves; nullopt beyond the temperatures of
// steam.
template <typename Falling>
std::optional<double> root_from(double start, const Falling& falling) {
    double near = std::clamp(start, coldest_steam_k, hottest_steam_k);
    double near_value = falling(near);
    if (near_value == 0.0) {
        return near;
    }
    const bool up = near_value > 0.0;
    const double end = up ? hottest_steam_k : coldest_steam_k;
    for (double move = 0.01; near != end; move *= 4.0) {
        const double far = up ? std::min(end, near + move) : std::max(end, near - move);
        const double far_value = falling(far);
        if (up ? far_value <= 0.0 : far_value >= 0.0) {
            return up ? root_between(near, near_value, far, far_value, falling)
                      : root_between(far, far_value, near, near_value, falling);
        }
        near = far;
        near_value = far_value;
    }
    return std::nullopt;
}

} // namespace

bool has_steam_side(const LoopNetwork& network) {
    return network.steam_side.has_value();
}

double full_steam_flow_kg_per_s(const LoopNetwork& network) {
    double flow = 0.0;
    for (const Place& place : shells_of(network)) {
        flow += place.count * place.shell->full_steam_flow_kg_per_s;
    }
    return flow;
}

Saturated saturated_at(double temperature_k) {
    const auto pressure = th::saturation_pressure_at(temperature_k);
    NTS_ASSERT(pressure.has_value(), "steam has a temperature within its range");
    const auto both = th::saturation_at(*pressure);
    NTS_ASSERT(both.has_value(), "a saturation pressure has a saturated state");
    return {.pressure_pa = *pressure,
            .water_volume_m3_per_kg = both->liquid.specific_volume_m3_per_kg,
            .steam_volume_m3_per_kg = both->vapour.specific_volume_m3_per_kg,
            .water_energy_j_per_kg = both->liquid.internal_energy_j_per_kg,
            .steam_energy_j_per_kg = both->vapour.internal_energy_j_per_kg,
            .steam_enthalpy_j_per_kg = both->vapour.enthalpy_j_per_kg};
}

SteamStep::SteamStep(const LoopNetwork& network, const SteamSideState& start, SteamKnobs knobs,
                     double step_s)
    : network_(&network), start_(&start), knobs_(std::move(knobs)), step_s_(step_s) {
    const SteamSideData& data = data_of(network);
    const std::vector<Place> places = shells_of(network);
    NTS_ASSERT(start.volumes.size() == places.size() && step_s > 0.0 &&
                   (knobs_.valve_opening.empty() ||
                    knobs_.valve_opening.size() == data.valves.size()),
               "a step of the steam side has a start, a length and its knobs");
    const double demand = knobs_.demand_kg_per_s / full_steam_flow_kg_per_s(network);
    feedwater_temperature_k_ = knobs_.feedwater_temperature_k.value_or(
        table_value(data.feedwater.temperature_k, demand));
    for (std::size_t i = 0; i < places.size(); ++i) {
        const auto& [component, count, shell] = places[i];
        const BoilingVolume& before = start.volumes[i];
        Volume volume{.shell = shell,
                      .component = component,
                      .count = count,
                      .wanted_water_m3 = count * programmed_water_m3(*shell, demand),
                      .feedwater_enthalpy_j_per_kg =
                          feedwater_enthalpy(feedwater_temperature_k_, before.pressure_pa)};
        std::span<const double> layers = before.wall_temperature_k;
        for (const th::MetalWall& wall : shell->walls) {
            const th::WallExchange exchange =
                th::wall_exchange(of_all(wall, count), layers.first(wall.layers), step_s);
            volume.wall_conductance_w_per_k += exchange.conductance_w_per_k;
            volume.wall_warm_w += exchange.conductance_w_per_k * exchange.rest_temperature_k;
            layers = layers.subspan(wall.layers);
        }
        volumes_.push_back(volume);
    }
}

SteamStep::Balance SteamStep::balance(std::size_t shell, double temperature_k,
                                      double heat_w) const {
    const Volume& own = volumes_[shell];
    const BoilingVolume& before = start_->volumes[shell];
    const Feedwater& feedwater = data_of(*network_).feedwater;
    const Saturated at = saturated_at(temperature_k);
    const double volume = own.count * own.shell->volume_m3;
    const double largest =
        feedwater.largest_flow * own.count * own.shell->full_steam_flow_kg_per_s;
    // By the water M_w: M = a M_w + steam_only, U = b M_w + energy of steam_only.
    const double steam_only = volume / at.steam_volume_m3_per_kg;
    const double ratio = at.water_volume_m3_per_kg / at.steam_volume_m3_per_kg;
    const double a = 1.0 - ratio;
    const double b = at.water_energy_j_per_kg - (ratio * at.steam_energy_j_per_kg);
    const double received = heat_w + own.wall_warm_w -
                            (own.wall_conductance_w_per_k * temperature_k); // tubes and metal
    const double h_g = at.steam_enthalpy_j_per_kg;
    const double h_fw = own.feedwater_enthalpy_j_per_kg;

    Balance result{.valves_kg_per_s =
                       valves_at(*network_, knobs_, own.component, own.count, at.pressure_pa)};
    // The controller free: the water does not depend on the outflow.
    const double wanted = own.wanted_water_m3 / at.water_volume_m3_per_kg;
    const double gain = step_s_ / feedwater.control_time_s;
    result.water_kg = (before.mass_kg - steam_only + (gain * wanted)) / (a + gain);
    const double correction = (wanted - result.water_kg) / feedwater.control_time_s;
    const double stored = ((b * result.water_kg) + (steam_only * at.steam_energy_j_per_kg) -
                           before.energy_j) /
                          step_s_;
    result.outflow_kg_per_s = (received + (correction * h_fw) - stored) / (h_g - h_fw);
    result.feedwater_kg_per_s = result.outflow_kg_per_s + correction;
    const double held = std::clamp(result.feedwater_kg_per_s, 0.0, largest);
    if (held != result.feedwater_kg_per_s) {
        // The controller at its end: the feedwater is given and the water follows.
        result.feedwater_kg_per_s = held;
        const double slope = b / a;
        const double filled = before.mass_kg - steam_only + (step_s_ * held);
        result.outflow_kg_per_s =
            (received + (held * h_fw) -
             (((slope * filled) + (steam_only * at.steam_energy_j_per_kg) - before.energy_j) /
              step_s_)) /
            (h_g - slope);
        result.water_kg = (filled - (step_s_ * result.outflow_kg_per_s)) / a;
    }
    return result;
}

double SteamStep::supply_kg_per_s(std::size_t shell, double temperature_k, double heat_w) const {
    const Balance at = balance(shell, temperature_k, heat_w);
    return at.outflow_kg_per_s - at.valves_kg_per_s;
}

double SteamStep::drawn_kg_per_s(double line_temperature_k) const {
    return knobs_.demand_kg_per_s + valves_at(*network_, knobs_, std::nullopt, 1.0,
                                              saturated_at(line_temperature_k).pressure_pa);
}

std::expected<SteamStep::Solution, std::string>
SteamStep::solve(std::span<const TubeHeat> tubes) const {
    NTS_ASSERT(tubes.size() == volumes_.size(), "every steam generator has tubes");
    const auto supply = [&](std::size_t shell, double temperature) {
        return supply_kg_per_s(shell, temperature, tubes[shell].at(temperature));
    };
    Solution solution;
    // First every one by itself, shut off.
    for (std::size_t i = 0; i < volumes_.size(); ++i) {
        const std::optional<double> alone =
            root_from(start_->volumes[i].temperature_k,
                      [&](double temperature) { return supply(i, temperature); });
        if (!alone) {
            return std::unexpected(
                std::format("{}: no steam between {} and {} K balances its secondary side",
                            network_->components[volumes_[i].component].name, coldest_steam_k,
                            hottest_steam_k));
        }
        solution.temperature_k.push_back(*alone);
    }
    solution.on_line.assign(volumes_.size(), false);
    const double highest = std::ranges::max(solution.temperature_k);
    solution.line_temperature_k = highest;
    if (drawn_kg_per_s(highest) <= 0.0) {
        return solution;
    }
    const std::vector<double> alone = solution.temperature_k;
    const std::optional<double> line = root_from(highest, [&](double temperature) {
        double given = 0.0;
        for (std::size_t i = 0; i < volumes_.size(); ++i) {
            given += temperature < alone[i] ? std::max(0.0, supply(i, temperature)) : 0.0;
        }
        return given - drawn_kg_per_s(temperature);
    });
    if (!line) {
        return std::unexpected(std::format("steam line: no pressure down to that of {} K gives the "
                                           "steam that demand and valves ask for",
                                           coldest_steam_k));
    }
    solution.line_temperature_k = *line;
    for (std::size_t i = 0; i < volumes_.size(); ++i) {
        if (alone[i] > *line) {
            solution.on_line[i] = true;
            solution.temperature_k[i] = *line;
        }
    }
    return solution;
}

std::expected<SteamSideResult, std::string> SteamStep::finish(const Solution& solution,
                                                              std::span<const TubeHeat> tubes,
                                                              double heat_scale_w) const {
    SteamSideResult result{.state = {.volumes = {},
                                     .line_temperature_k = solution.line_temperature_k,
                                     .line_pressure_pa =
                                         saturated_at(solution.line_temperature_k).pressure_pa,
                                     .demand_kg_per_s = knobs_.demand_kg_per_s},
                           .flows = {},
                           .valve_kg_per_s = {},
                           .feedwater_temperature_k = feedwater_temperature_k_};
    double mass_miss = 0.0;
    double energy_miss = 0.0;
    for (std::size_t i = 0; i < volumes_.size(); ++i) {
        const Volume& own = volumes_[i];
        const BoilingVolume& before = start_->volumes[i];
        const double temperature = solution.temperature_k[i];
        const double volume = own.count * own.shell->volume_m3;
        const double heat = tubes[i].at(temperature);
        const Balance at = balance(i, temperature, heat);
        BoilingVolume end = boiling_volume(temperature, at.water_kg, volume);
        const std::string& name = network_->components[own.component].name;
        if (end.water_kg <= 0.0) {
            return std::unexpected(std::format("{} has no water left on its secondary side", name));
        }
        if (end.water_volume_m3 >= volume) {
            return std::unexpected(
                std::format("{} is full of water on its secondary side", name));
        }
        const double steam =
            solution.on_line[i] ? at.outflow_kg_per_s - at.valves_kg_per_s : 0.0;
        const ShellFlows flows{.steam_kg_per_s = steam,
                               .valves_kg_per_s = at.valves_kg_per_s,
                               .feedwater_kg_per_s = at.feedwater_kg_per_s,
                               .heat_w = heat};
        end.wall_temperature_k = before.wall_temperature_k;
        std::span<double> layers = end.wall_temperature_k;
        double metal_j = 0.0;
        for (const th::MetalWall& wall : own.shell->walls) {
            metal_j += th::advance_wall(of_all(wall, own.count), temperature, step_s_,
                                        layers.first(wall.layers));
            layers = layers.subspan(wall.layers);
        }
        const double out = steam + at.valves_kg_per_s;
        mass_miss += end.mass_kg - before.mass_kg - (step_s_ * (at.feedwater_kg_per_s - out));
        energy_miss += end.energy_j - before.energy_j + metal_j -
                       (step_s_ * (heat + (at.feedwater_kg_per_s * own.feedwater_enthalpy_j_per_kg) -
                                   (out * saturated_at(temperature).steam_enthalpy_j_per_kg)));
        result.flows.push_back(flows);
        result.state.volumes.push_back(std::move(end));
    }
    result.valve_kg_per_s = valve_flows(*network_, knobs_, result.state);
    result.mass_defect = mass_miss / (step_s_ * full_steam_flow_kg_per_s(*network_));
    result.energy_defect = energy_miss / (step_s_ * heat_scale_w);
    return result;
}

std::expected<SteamSideResult, std::string>
steady_steam_side(const LoopNetwork& network, double line_temperature_k,
                  std::span<const double> temperature_k, std::span<const double> heat_w) {
    const std::vector<Place> places = shells_of(network);
    NTS_ASSERT(temperature_k.size() == places.size() && heat_w.size() == places.size(),
               "every steam generator has a temperature and its heat");
    const auto in_range = [](double temperature) {
        return temperature >= coldest_steam_k && temperature <= hottest_steam_k;
    };
    if (!in_range(line_temperature_k) || !std::ranges::all_of(temperature_k, in_range)) {
        return std::unexpected(std::format("steam at {} K is outside {} to {} K",
                                           line_temperature_k, coldest_steam_k, hottest_steam_k));
    }
    const SteamSideData& data = data_of(network);
    const double full = full_steam_flow_kg_per_s(network);
    const Saturated line = saturated_at(line_temperature_k);
    const SteamKnobs automatic;
    SteamSideResult result{.state = {.volumes = {},
                                     .line_temperature_k = line_temperature_k,
                                     .line_pressure_pa = line.pressure_pa,
                                     .demand_kg_per_s = 0.0},
                           .flows = {},
                           .valve_kg_per_s = {}};
    const double line_valves = valves_at(network, automatic, std::nullopt, 1.0, line.pressure_pa);
    // All flows with the feedwater of a demand; returns what is left of them for the turbine.
    const auto flows_at = [&](double demand) {
        result.feedwater_temperature_k = table_value(data.feedwater.temperature_k, demand);
        result.flows.clear();
        double left = -line_valves;
        for (std::size_t i = 0; i < places.size(); ++i) {
            const Saturated at = saturated_at(temperature_k[i]);
            const double h_fw =
                feedwater_enthalpy(result.feedwater_temperature_k, at.pressure_pa);
            const double boiled = heat_w[i] / (at.steam_enthalpy_j_per_kg - h_fw);
            const double valves = valves_at(network, automatic, places[i].component,
                                            places[i].count, at.pressure_pa);
            result.flows.push_back({.steam_kg_per_s = boiled - valves,
                                    .valves_kg_per_s = valves,
                                    .feedwater_kg_per_s = boiled,
                                    .heat_w = heat_w[i]});
            left += boiled - valves;
        }
        return left;
    };
    // (17.19): the demand less what is left rises with the demand.
    double low = 0.0;
    double high = 1.0;
    while ((high * full) < flows_at(high)) {
        high *= 2.0;
    }
    for (int step = 0; step < 200; ++step) {
        const double middle = 0.5 * (low + high);
        if (middle == low || middle == high) {
            break;
        }
        ((middle * full) < flows_at(middle) ? low : high) = middle;
    }
    const double left = flows_at(high);
    constexpr double rounding = 1.0e-9;
    for (std::size_t i = 0; i < places.size(); ++i) {
        if (result.flows[i].steam_kg_per_s < -rounding * full) {
            return std::unexpected(std::format(
                "{}: its steam valves take more steam at {:.3f} MPa than it boils at the steady "
                "state",
                network.components[places[i].component].name,
                saturated_at(temperature_k[i]).pressure_pa * 1.0e-6));
        }
    }
    if (left < -rounding * full) {
        return std::unexpected(std::format("steam line: its valves take more steam at {:.3f} MPa "
                                           "than boils at the steady state",
                                           line.pressure_pa * 1.0e-6));
    }
    result.state.demand_kg_per_s = std::max(0.0, left);
    for (std::size_t i = 0; i < places.size(); ++i) {
        const auto& [component, count, shell] = places[i];
        const double water_m3 = count * programmed_water_m3(*shell, high);
        BoilingVolume volume = boiling_volume(
            temperature_k[i], water_m3 / saturated_at(temperature_k[i]).water_volume_m3_per_kg,
            count * shell->volume_m3);
        for (const th::MetalWall& wall : shell->walls) {
            volume.wall_temperature_k.insert(volume.wall_temperature_k.end(), wall.layers,
                                             temperature_k[i]);
        }
        result.state.volumes.push_back(std::move(volume));
    }
    result.valve_kg_per_s = valve_flows(network, automatic, result.state);
    return result;
}

double steam_heat_w(const LoopNetwork& network, const SteamSideState& state,
                    const SteamKnobs& knobs) {
    const SteamSideData& data = data_of(network);
    const double feedwater_k = knobs.feedwater_temperature_k.value_or(
        table_value(data.feedwater.temperature_k,
                    knobs.demand_kg_per_s / full_steam_flow_kg_per_s(network)));
    const auto heat_per_kg = [feedwater_k](double temperature_k) {
        const Saturated at = saturated_at(temperature_k);
        return at.steam_enthalpy_j_per_kg - feedwater_enthalpy(feedwater_k, at.pressure_pa);
    };
    double heat = (knobs.demand_kg_per_s +
                   valves_at(network, knobs, std::nullopt, 1.0, state.line_pressure_pa)) *
                  heat_per_kg(state.line_temperature_k);
    const std::vector<Place> places = shells_of(network);
    for (std::size_t i = 0; i < places.size(); ++i) {
        const BoilingVolume& volume = state.volumes[i];
        heat += valves_at(network, knobs, places[i].component, places[i].count,
                          volume.pressure_pa) *
                heat_per_kg(volume.temperature_k);
    }
    return heat;
}

double steam_heat_capacity_j_per_k(const LoopNetwork& network, const SteamSideState& state,
                                   double step_s) {
    double capacity = 0.0;
    const std::vector<Place> places = shells_of(network);
    for (std::size_t i = 0; i < places.size(); ++i) {
        const BoilingVolume& volume = state.volumes[i];
        const double size = places[i].count * places[i].shell->volume_m3;
        // At constant mass, which decides the water at the higher temperature.
        constexpr double rise = 0.01;
        const double warm = std::min(volume.temperature_k + rise, hottest_steam_k);
        const Saturated at = saturated_at(warm);
        const double ratio = at.water_volume_m3_per_kg / at.steam_volume_m3_per_kg;
        const double water =
            (volume.mass_kg - (size / at.steam_volume_m3_per_kg)) / (1.0 - ratio);
        capacity += (boiling_volume(warm, water, size).energy_j - volume.energy_j) / rise;
        std::span<const double> layers = volume.wall_temperature_k;
        for (const th::MetalWall& wall : places[i].shell->walls) {
            capacity += step_s * th::wall_exchange(of_all(wall, places[i].count),
                                                   layers.first(wall.layers), step_s)
                                     .conductance_w_per_k;
            layers = layers.subspan(wall.layers);
        }
    }
    return capacity;
}

} // namespace nts::plant
