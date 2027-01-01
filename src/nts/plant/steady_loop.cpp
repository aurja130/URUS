// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/steady_loop.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/plant_alone.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/metal_wall.hpp"

#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {
namespace {

// The speed at which the head curve gives `head` at `relative_flow`, by bisection.
double speed_for(const Pump& pump, double relative_flow, double head) {
    double low = 0.0;
    double high = 1.0;
    while (evaluate(pump.head, relative_flow, high).value < head && high < 1.0e3) {
        high *= 2.0;
    }
    for (int step = 0; step < 40; ++step) {
        const double middle = 0.5 * (low + high);
        (evaluate(pump.head, relative_flow, middle).value < head ? low : high) = middle;
    }
    return 0.5 * (low + high);
}

// TM §17.8, the start.
std::expected<LoopUnknowns, std::string> steady_start(const LoopNetwork& network,
                                                      const LoopMesh& mesh, const SteadyCore& core,
                                                      const LoopConditions& conditions,
                                                      const NetworkEquations& equations) {
    const double outlet = core.inlet_enthalpy_j_per_kg + (core.heat_w / core.flow_kg_per_s);
    LoopUnknowns x;
    x.enthalpy_j_per_kg.assign(mesh.cells.size(), core.inlet_enthalpy_j_per_kg);
    x.enthalpy_j_per_kg[mesh.core] = outlet;
    x.pressure_pa.assign(mesh.cells.size(), core.system_pressure_pa);
    x.flow_kg_per_s.assign(mesh.junctions.size(), core.flow_kg_per_s);
    x.core_stream_flow_kg_per_s = core.streams.flow_kg_per_s;
    const std::expected<LoopWater, std::string> inlet =
        loop_water(core.system_pressure_pa, core.inlet_enthalpy_j_per_kg);
    const std::expected<LoopWater, std::string> hot = loop_water(core.system_pressure_pa, outlet);
    if (!inlet || !hot) {
        return std::unexpected(std::format("the core's {}: {}", inlet ? "outlet" : "inlet",
                                           inlet ? hot.error() : inlet.error()));
    }
    const std::expected<double, std::string> rise =
        equations.linear_flows(inlet->density_kg_per_m3, core.pressure_drop_pa, x);
    if (!rise) {
        return std::unexpected(rise.error());
    }
    // Any running pump gives the speed that raises the pressure so far.
    const auto running =
        std::ranges::find(conditions.pumps, PumpDrive::core_flow, &PumpCondition::drive);
    double speed = 0.0;
    if (running != conditions.pumps.end()) {
        const LoopPump& first =
            mesh.pumps[static_cast<std::size_t>(running - conditions.pumps.begin())];
        const Component& component = network.components[first.component];
        const Pump& pump = std::get<Pump>(component.data);
        const double flow_unit = inlet->density_kg_per_m3 * static_cast<double>(component.count) *
                                 pump.rated_flow_m3_per_s;
        speed = speed_for(pump, x.flow_kg_per_s[first.junction] / flow_unit, *rise);
    }
    for (const PumpCondition& pump : conditions.pumps) {
        x.relative_speed.push_back(pump.drive == PumpDrive::core_flow ? speed
                                                                      : pump.relative_speed);
    }

    std::vector<double> conductance;
    for (const LoopCell& cell : mesh.cells) {
        if (cell.conductance_w_per_k > 0.0) {
            conductance.push_back(cell.conductance_w_per_k);
        }
    }
    const std::vector<double> tubes(conductance.size(), inlet->temperature_k);
    x.secondary_temperature_k =
        secondary_temperature_k(tubes, conductance, conditions.circuits.front().heat_scale_w);
    return x;
}

} // namespace

std::vector<double> settled_walls(const LoopMesh& mesh, const LoopTimeState& state) {
    std::vector<double> temperature_k;
    temperature_k.reserve(state.x.enthalpy_j_per_kg.size());
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        const auto water = loop_water(state.circuits[mesh.cells[cell].circuit].pressure_pa,
                                      state.x.enthalpy_j_per_kg[cell]);
        NTS_ASSERT(water.has_value(), "the state of a loop is water");
        temperature_k.push_back(water->temperature_k);
    }
    std::vector<double> walls(mesh.wall_layers);
    for (const CellWall& wall : mesh.walls) {
        std::ranges::fill(std::span(walls).subspan(wall.first_layer, wall.wall.layers),
                          temperature_k[wall.cell]);
    }
    for (const HeatLink& link : mesh.heat_links) {
        if (link.wall) {
            const th::SteadyDividingWall steady = th::steady_dividing_wall(
                *link.wall, temperature_k[link.from], temperature_k[link.to]);
            std::ranges::copy(steady.layer_temperature_k,
                              walls.begin() + static_cast<std::ptrdiff_t>(link.first_layer));
        }
    }
    return walls;
}

SteadyLoop steady_result(const LoopNetwork& network, const LoopMesh& mesh, const LoopIterate& last,
                         const LoopConditions& conditions, std::size_t iterations) {
    double speed = 0.0;
    for (std::size_t pump = 0; pump < mesh.pumps.size(); ++pump) {
        if (mesh.circuit_of(mesh.junctions[mesh.pumps[pump].junction]) == 0) {
            speed = std::max(speed, last.x.relative_speed[pump]);
        }
    }
    SteadyLoop loop{.cells = cell_states(network, mesh, last),
                    .connection_flow_kg_per_s = last.x.flow_kg_per_s,
                    .relative_speed = speed,
                    .secondary_temperature_k = last.x.secondary_temperature_k,
                    .heat_load_w = last.heat_load_w,
                    .pump_power_w = last.pump_power_w,
                    .charged = conditions.charged,
                    .charging_w = last.charging_w,
                    .circuit_heat_w = last.circuit_heat_w,
                    .link_from_w = last.link_from_w,
                    .link_to_w = last.link_to_w,
                    .iterations = iterations,
                    .mass_residual = last.largest.mass,
                    .energy_residual = last.largest.energy,
                    .momentum_residual = last.largest.momentum,
                    .core_stream_inlet_j_per_kg = last.core_stream_inlet_j_per_kg,
                    .lower_share = last.lower_share,
                    .upper_share = last.upper_share,
                    .state = loop_time_state(last, conditions, {}),
                    .steam = steam_in(mesh, last)};
    loop.connection_flow_kg_per_s.resize(network.connections.size()); // the connections come first
    loop.state.wall_temperature_k = settled_walls(mesh, loop.state);
    return loop;
}

std::vector<std::vector<LoopCellState>> cell_states(const LoopNetwork& network,
                                                    const LoopMesh& mesh, const LoopIterate& at) {
    std::vector<std::vector<LoopCellState>> cells(network.components.size());
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (!mesh.is_boundary(cell) && !mesh.cells[cell].source && !mesh.cells[cell].mixing_plane) {
            cells[mesh.cells[cell].component].push_back(
                LoopCellState{.enthalpy_j_per_kg = at.x.enthalpy_j_per_kg[cell],
                              .temperature_k = at.water[cell].temperature_k,
                              .density_kg_per_m3 = at.water[cell].density_kg_per_m3,
                              .pressure_pa = at.x.pressure_pa[cell],
                              .quality = at.water[cell].quality});
        }
    }
    return cells;
}

LoopSteam steam_in(const LoopMesh& mesh, const LoopIterate& at) {
    std::vector<bool> beside_boundary(mesh.cells.size(), false);
    for (const LoopCircuit& circuit : mesh.circuits) {
        for (std::optional<std::size_t> cell = circuit.boundary; cell && mesh.cells[*cell].hangs_on;
             cell = mesh.cells[*cell].hangs_on) {
            beside_boundary[*cell] = true;
        }
    }
    LoopSteam steam;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        const LoopCell& own = mesh.cells[cell];
        const double quality = at.water[cell].quality;
        if (quality > 0.0 && cell != mesh.core && !own.mixing_plane && !own.source &&
            !mesh.is_boundary(cell) && !beside_boundary[cell]) {
            ++steam.cells;
            if (quality > steam.quality) {
                steam.quality = quality;
                steam.component = own.component;
            }
        }
    }
    return steam;
}

LoopTimeState loop_time_state(const LoopIterate& at, const LoopConditions& conditions,
                              std::vector<double> wall_temperature_k) {
    LoopTimeState state{.x = at.x,
                        .density_kg_per_m3 = {},
                        .wall_temperature_k = std::move(wall_temperature_k),
                        .circuits = conditions.circuits};
    state.density_kg_per_m3.reserve(at.water.size());
    for (const LoopWater& water : at.water) {
        state.density_kg_per_m3.push_back(water.density_kg_per_m3);
    }
    return state;
}

double secondary_temperature_k(std::span<const double> temperature_k,
                               std::span<const double> conductance_w_per_k, double heat_w) {
    NTS_ASSERT(!temperature_k.empty() && temperature_k.size() == conductance_w_per_k.size() &&
                   heat_w > 0.0,
               "the secondary temperature needs cells and a heat load");
    std::vector<std::size_t> hottest_first(temperature_k.size());
    std::ranges::iota(hottest_first, std::size_t{0});
    std::ranges::sort(hottest_first, [&](std::size_t a, std::size_t b) {
        return temperature_k[a] > temperature_k[b];
    });
    // With the k hottest cells at work the temperature follows; it is the solution when the next
    // cell is not above it.
    double conductance = 0.0;
    double weighted = 0.0;
    double result = 0.0;
    for (std::size_t k = 0; k < hottest_first.size(); ++k) {
        const std::size_t cell = hottest_first[k];
        conductance += conductance_w_per_k[cell];
        weighted += conductance_w_per_k[cell] * temperature_k[cell];
        result = (weighted - heat_w) / conductance;
        if (k + 1 == hottest_first.size() || temperature_k[hottest_first[k + 1]] <= result) {
            break;
        }
    }
    return result;
}

std::expected<SteadyLoop, std::string> solve_steady_loop(const LoopNetwork& network,
                                                         const SteadyCore& core, double tolerance) {
    return solve_steady_loop(network, core, {}, {}, tolerance);
}

namespace {

// What the steady equations hold fixed: the pumps of the core's circuit give the core its flow but
// for those at rest, the others turn at rated speed.
std::expected<LoopConditions, std::string> steady_conditions(const LoopNetwork& network,
                                                             const LoopMesh& mesh,
                                                             const SteadyCore& core,
                                                             std::span<const std::size_t> at_rest) {
    std::vector<PumpCondition> pumps = pumps_for_core_flow(mesh);
    for (std::size_t pump = 0; pump < pumps.size(); ++pump) {
        if (std::ranges::contains(at_rest, mesh.pumps[pump].component)) {
            pumps[pump] = {.drive = PumpDrive::imposed, .relative_speed = 0.0};
        }
    }
    LoopConditions conditions{
        .circuits = {CircuitConditions{
            .pressure_pa = core.system_pressure_pa,
            .start_pressure_pa = core.system_pressure_pa,
            .insurge_enthalpy_j_per_kg = 0.0,
            .flow_scale_kg_per_s = core.flow_kg_per_s,
            .heat_scale_w = core.heat_w + rated_pump_power_w(network, mesh, 0),
            .pressure_scale_pa = rated_pressure_rise_pa(network, mesh, 0)}},
        .pumps = std::move(pumps),
        .core_inlet_enthalpy_j_per_kg = core.inlet_enthalpy_j_per_kg,
        .heat_load_w = 0.0,
        .start = std::nullopt,
        .core_streams = core.streams.place,
        .metal = {},
        .spray = {},
        .charged = charged_water(network, mesh)};
    for (std::size_t circuit = 1; circuit < mesh.circuits.size(); ++circuit) {
        const std::expected<CircuitConditions, std::string> own =
            circuit_alone(network, mesh, circuit);
        if (!own) {
            return std::unexpected(own.error());
        }
        conditions.circuits.push_back(*own);
    }
    set_parts(mesh, {}, conditions);
    return conditions;
}

} // namespace

std::expected<SteadyLoop, std::string> solve_steady_loop(const LoopNetwork& network,
                                                         const SteadyCore& core,
                                                         std::span<const std::size_t> at_rest,
                                                         const CoreFunction& answers,
                                                         double tolerance) {
    const std::expected<LoopMesh, std::string> mesh = make_loop_mesh(network, at_rest);
    if (!mesh) {
        return std::unexpected(mesh.error());
    }
    const std::expected<LoopConditions, std::string> given =
        steady_conditions(network, *mesh, core, at_rest);
    if (!given) {
        return std::unexpected(given.error());
    }
    const LoopConditions& conditions = *given;
    const bool circulates = !mesh->pumps.empty() &&
                            std::ranges::none_of(conditions.pumps, [](const PumpCondition& pump) {
                                return pump.drive == PumpDrive::core_flow;
                            });
    NTS_ASSERT(!mesh->has_planes() ||
                   (!core.streams.place.empty() &&
                    core.streams.flow_kg_per_s.size() == core.streams.place.size() &&
                    core.streams.gain_j_per_kg.size() == core.streams.place.size()),
               "sectors need the streams of the core");
    // The mean at the inlet being imposed, that at the core's outlet is known.
    const CoreFunction imposed =
        [&core](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const std::vector<double>& gain = core.streams.gain_j_per_kg;
        std::vector<double> outlet(gain.size());
        for (std::size_t c = 0; c < gain.size(); ++c) {
            outlet[c] = gain[c] + (inlet.stream_enthalpy_j_per_kg.empty()
                                       ? inlet.enthalpy_j_per_kg
                                       : inlet.stream_enthalpy_j_per_kg[c]);
        }
        return CoreAnswer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                          .outlet_enthalpy_j_per_kg =
                              core.inlet_enthalpy_j_per_kg + (core.heat_w / core.flow_kg_per_s),
                          .pressure_drop_pa = core.pressure_drop_pa,
                          .streams = {.inlet_flow_kg_per_s = core.streams.flow_kg_per_s,
                                      .outlet_flow_kg_per_s = core.streams.flow_kg_per_s,
                                      .outlet_enthalpy_j_per_kg = std::move(outlet)}};
    };
    CoreDerivatives derivatives;
    derivatives.by_flow.outlet_flow_kg_per_s = 1.0;
    derivatives.by_enthalpy.streams.outlet_enthalpy_j_per_kg.assign(core.streams.place.size(), 1.0);

    const NetworkEquations equations(network, *mesh, conditions, circulates ? answers : imposed);
    std::expected<LoopUnknowns, std::string> start =
        steady_start(network, *mesh, core, conditions, equations);
    if (!start) {
        return std::unexpected(std::move(start.error()));
    }
    if (mesh->circuits.size() > 1) {
        if (const auto others = start_beside_core(network, *mesh, core, at_rest, *start); !others) {
            return std::unexpected(others.error());
        }
    }
    std::expected<LoopIterate, std::string> now =
        equations.evaluate(std::move(*start), derivatives);
    if (!now) {
        return std::unexpected(std::move(now.error()));
    }
    if (circulates) {
        const std::expected<CoreDerivatives, std::string> taken = equations.core_derivatives(*now);
        if (!taken) {
            return std::unexpected(taken.error());
        }
        derivatives = *taken;
        now = equations.evaluate(std::move(now->x), derivatives);
        if (!now) {
            return std::unexpected(std::move(now.error()));
        }
    }
    const std::expected<std::size_t, std::string> iterations =
        solve_network(equations, tolerance, /*renew=*/circulates, derivatives, *now);
    if (!iterations) {
        return std::unexpected(iterations.error());
    }
    SteadyLoop loop = steady_result(network, *mesh, *now, conditions, *iterations);
    if (!mesh->shells.empty()) {
        std::vector<double> heat_w;
        heat_w.reserve(mesh->shells.size());
        for (std::size_t shell = 0; shell < mesh->shells.size(); ++shell) {
            heat_w.push_back(now->tube_heat[shell].at(now->x.shell_temperature_k[shell]));
        }
        std::expected<SteamSideResult, std::string> steam = steady_steam_side(
            network, now->x.secondary_temperature_k, now->x.shell_temperature_k, heat_w);
        if (!steam) {
            return std::unexpected(std::move(steam.error()));
        }
        loop.state.steam_side = steam->state;
        loop.steam_side = std::move(*steam);
    }
    return loop;
}

} // namespace nts::plant
