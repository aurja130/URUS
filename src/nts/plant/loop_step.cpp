// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/loop_step.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/plant/steam_side.hpp"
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

// The enthalpy of the water that enters where the pressure of a circuit is given: that of the input
// or of the pressurizer, at most that of saturated water at the pressure of the step.
std::expected<double, std::string>
insurge_enthalpy_j_per_kg(const LoopNetwork& network, const LoopMesh& mesh, std::size_t circuit,
                          double pressure_pa, const LoopKnobs& knobs) {
    const auto saturated = th::saturation_at(pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    const Component& boundary =
        network.components[mesh.cells[mesh.circuits[circuit].boundary].component];
    const auto* imposed = std::get_if<PressureBoundary>(&boundary.data);
    const std::optional<double> given = imposed != nullptr
                                            ? std::optional(imposed->insurge_enthalpy_j_per_kg)
                                            : knobs.vessel_enthalpy_j_per_kg;
    NTS_ASSERT(given.has_value(), "the water of a pressurizer has an enthalpy");
    return std::min(*given, saturated->liquid.enthalpy_j_per_kg);
}

// What leaves a circuit through its pressure boundary.
struct Surge {
    double flow_kg_per_s = 0.0;
    double enthalpy_w = 0.0;
};
Surge surge_of(const LoopMesh& mesh, std::size_t circuit, const LoopUnknowns& x) {
    const std::size_t boundary = mesh.circuits[circuit].boundary;
    Surge surge;
    for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
        const LoopJunction& junction = mesh.junctions[j];
        const bool leaves = junction.to == boundary;
        if (!leaves && junction.from != boundary) {
            continue;
        }
        const double flow = x.flow_kg_per_s[j];
        const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
        const double outward = leaves ? flow : -flow;
        surge.flow_kg_per_s += outward;
        surge.enthalpy_w += outward * x.enthalpy_j_per_kg[donor];
    }
    return surge;
}

std::span<const double> layers_of(const CellWall& wall, const LoopTimeState& state) {
    return std::span(state.wall_temperature_k).subspan(wall.first_layer, wall.wall.layers);
}

// What the walls of each cell give over a step of `step_s` from `start`.
std::vector<th::WallExchange> metal_of(const LoopMesh& mesh, const LoopTimeState& start,
                                       double step_s) {
    if (mesh.walls.empty()) {
        return {};
    }
    std::vector<th::WallExchange> metal(mesh.cells.size());
    for (const CellWall& wall : mesh.walls) {
        metal[wall.cell] = th::together(
            metal[wall.cell], th::wall_exchange(wall.wall, layers_of(wall, start), step_s));
    }
    return metal;
}

// Per heat link with a wall over a step of `step_s` from `start`.
std::vector<th::DividingExchange> dividing_of(const LoopMesh& mesh, const LoopTimeState& start,
                                              double step_s) {
    std::vector<th::DividingExchange> dividing(mesh.heat_links.size());
    for (std::size_t index = 0; index < mesh.heat_links.size(); ++index) {
        const HeatLink& link = mesh.heat_links[index];
        if (link.wall) {
            dividing[index] =
                th::dividing_exchange(*link.wall,
                                      std::span(start.wall_temperature_k)
                                          .subspan(link.first_layer, link.wall->metal.layers),
                                      step_s);
        }
    }
    return dividing;
}

// What a circuit without the core takes in, and the whole of its balances.
void set_defects_alone(const LoopMesh& mesh, const LoopTimeState& start, std::size_t circuit,
                       const LoopIterate& now, double metal_change_j, double step_s,
                       LoopStep& step) {
    const Surge surge = surge_of(mesh, circuit, now.x);
    double mass_in = -surge.flow_kg_per_s;
    double energy_in = now.circuit_heat_w[circuit] - surge.enthalpy_w;
    for (const LoopSource& source : mesh.sources) {
        if (mesh.circuit_of(mesh.junctions[source.junction]) == circuit) {
            const double flow = now.x.flow_kg_per_s[source.junction];
            mass_in += flow;
            energy_in += flow * source.enthalpy_j_per_kg;
        }
    }
    const CircuitConditions& scales = step.end.circuits[circuit];
    const double mass = (loop_mass_kg(mesh, step.end, circuit) -
                         loop_mass_kg(mesh, start, circuit) - (mass_in * step_s)) /
                        (scales.flow_scale_kg_per_s * step_s);
    const double energy =
        (loop_energy_j(mesh, step.end, circuit) - loop_energy_j(mesh, start, circuit) +
         metal_change_j - (energy_in * step_s)) /
        (scales.heat_scale_w * step_s);
    if (std::abs(mass) > std::abs(step.mass_defect)) {
        step.mass_defect = mass;
    }
    if (std::abs(energy) > std::abs(step.energy_defect)) {
        step.energy_defect = energy;
    }
}

void set_core_defects(const LoopMesh& mesh, const LoopTimeState& start, const LoopIterate& now,
                      double step_s, LoopStep& step) {
    const CoreAnswer& core = step.core;
    const double mass_in = core.outlet_flow_kg_per_s - step.core_inlet_flow_kg_per_s -
                           step.surge_flow_kg_per_s - step.spray_flow_kg_per_s +
                           (step.charged.entering_kg_per_s - step.charged.letdown_kg_per_s);
    const double energy_in = (core.outlet_flow_kg_per_s * core.outlet_enthalpy_j_per_kg) -
                             (step.core_inlet_flow_kg_per_s * step.core_inlet_enthalpy_j_per_kg) +
                             now.circuit_heat_w.front() - step.heat_load_w - step.surge_enthalpy_w -
                             step.spray_enthalpy_w + step.charging_w;
    const CircuitConditions& at = step.end.circuits.front();
    const double compression =
        loop_volume_m3(mesh) * (at.pressure_pa - start.circuits.front().pressure_pa);
    step.mass_defect =
        (loop_mass_kg(mesh, step.end) - loop_mass_kg(mesh, start) - (mass_in * step_s)) /
        (at.flow_scale_kg_per_s * step_s);
    step.energy_defect = (loop_energy_j(mesh, step.end) - loop_energy_j(mesh, start) +
                          step.metal_energy_change_j - (energy_in * step_s) - compression) /
                         (at.heat_scale_w * step_s);
}

// The walls at the end of a step, and what the balances of every circuit miss.
void finish(const LoopMesh& mesh, const LoopTimeState& start, const LoopIterate& now, double step_s,
            LoopStep& step) {
    std::vector<double> walls = start.wall_temperature_k;
    std::vector<double> metal_change_j(mesh.circuits.size());
    for (const CellWall& wall : mesh.walls) {
        metal_change_j[mesh.cells[wall.cell].circuit] +=
            th::advance_wall(wall.wall, now.water[wall.cell].temperature_k, step_s,
                             std::span(walls).subspan(wall.first_layer, wall.wall.layers));
    }
    step.metal_energy_change_j = metal_change_j.front();
    double largest_wall_defect = 0.0;
    for (std::size_t index = 0; index < mesh.heat_links.size(); ++index) {
        const HeatLink& link = mesh.heat_links[index];
        if (!link.wall) {
            continue;
        }
        const double stored = th::advance_dividing_wall(
            *link.wall, now.water[link.from].temperature_k, now.water[link.to].temperature_k,
            step_s, std::span(walls).subspan(link.first_layer, link.wall->metal.layers));
        const double defect = ((stored / step_s) + now.link_from_w[index] + now.link_to_w[index]) /
                              step.end.circuits[mesh.cells[link.from].circuit].heat_scale_w;
        if (std::abs(defect) > std::abs(largest_wall_defect)) {
            largest_wall_defect = defect;
        }
    }
    step.end.wall_temperature_k = std::move(walls);
    if (mesh.has_core()) {
        set_core_defects(mesh, start, now, step_s, step);
    }
    for (std::size_t circuit = mesh.has_core() ? 1 : 0; circuit < mesh.circuits.size(); ++circuit) {
        set_defects_alone(mesh, start, circuit, now, metal_change_j[circuit], step_s, step);
    }
    if (std::abs(largest_wall_defect) > std::abs(step.energy_defect)) {
        step.energy_defect = largest_wall_defect;
    }
}

// Continuation in the length of the step, where Newton's method finds no way from the start.
constexpr double first_continuation_s = 10.0;
constexpr double continuation_tolerance = 1.0e-4;

// The equations solved from what `memory` holds, else from the start of the step. A solution is
// left in `memory`; its Newton steps are added to `iterations`.
std::expected<LoopIterate, std::string> solve_step(const NetworkEquations& equations,
                                                   const LoopTimeState& start, double tolerance,
                                                   LoopStepMemory& memory,
                                                   std::size_t& iterations) {
    CoreDerivatives derivatives = memory.derivatives.value_or(CoreDerivatives{});
    std::expected<LoopIterate, std::string> now =
        equations.evaluate(memory.x.value_or(start.x), derivatives);
    if (now && !memory.derivatives) {
        const std::expected<CoreDerivatives, std::string> taken = equations.core_derivatives(*now);
        if (!taken) {
            return std::unexpected(taken.error());
        }
        derivatives = *taken;
        now = equations.evaluate(std::move(now->x), derivatives);
    }
    if (!now) {
        return now;
    }
    const std::expected<std::size_t, std::string> taken =
        solve_network(equations, LoopTolerance{.balances = tolerance, .momentum = tolerance},
                      /*renew_above=*/0.1, derivatives, *now);
    if (!taken) {
        return std::unexpected(taken.error());
    }
    iterations += *taken;
    memory.x = now->x;
    memory.derivatives = derivatives;
    return now;
}

} // namespace

std::vector<PumpCondition> pumps_for_core_flow(const LoopMesh& mesh) {
    std::vector<PumpCondition> pumps(mesh.pumps.size());
    for (std::size_t pump = 0; pump < pumps.size(); ++pump) {
        if (!mesh.pumps[pump].drives_core) {
            pumps[pump] = {.drive = PumpDrive::imposed, .relative_speed = 1.0};
        }
    }
    return pumps;
}

double loop_mass_kg(const LoopMesh& mesh, const LoopTimeState& state, std::size_t circuit) {
    double mass = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].circuit == circuit) {
            mass += mesh.cells[cell].volume_m3 * state.density_kg_per_m3[cell];
        }
    }
    return mass;
}

double loop_energy_j(const LoopMesh& mesh, const LoopTimeState& state, std::size_t circuit) {
    double energy = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].circuit == circuit) {
            energy += mesh.cells[cell].volume_m3 * state.density_kg_per_m3[cell] *
                      state.x.enthalpy_j_per_kg[cell];
        }
    }
    return energy;
}

double loop_heat_capacity_j_per_k(const LoopMesh& mesh, const LoopTimeState& state, double step_s) {
    double capacity = 0.0;
    const std::vector<th::WallExchange> metal = metal_of(mesh, state, step_s);
    for (std::size_t cell = 0; cell < metal.size(); ++cell) {
        if (mesh.cells[cell].circuit == 0) {
            capacity += metal[cell].conductance_w_per_k * step_s;
        }
    }
    const double pressure_pa = state.circuits.front().pressure_pa;
    const auto saturated = th::saturation_at(pressure_pa);
    NTS_ASSERT(saturated.has_value(), "the pressure of a loop has a saturated state");
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].circuit == 0 && mesh.cells[cell].volume_m3 > 0.0) {
            // Water that boils counts as if it were just saturated.
            const auto water =
                loop_water(pressure_pa, std::min(state.x.enthalpy_j_per_kg[cell],
                                                 saturated->liquid.enthalpy_j_per_kg));
            NTS_ASSERT(water.has_value(), "the state of a loop is water");
            capacity += mesh.cells[cell].volume_m3 * water->density_kg_per_m3 /
                        water->temperature_by_enthalpy;
        }
    }
    return capacity;
}

double loop_volume_m3(const LoopMesh& mesh, std::size_t circuit) {
    double volume = 0.0;
    for (const LoopCell& cell : mesh.cells) {
        if (cell.circuit == circuit) {
            volume += cell.volume_m3;
        }
    }
    return volume;
}

std::expected<LoopStep, std::string> advance_loop(const LoopNetwork& network, const LoopMesh& mesh,
                                                  const LoopTimeState& start,
                                                  const LoopKnobs& knobs, double step_s,
                                                  const CoreFunction& core, LoopStepMemory& memory,
                                                  double tolerance) {
    NTS_ASSERT(knobs.pumps.size() == mesh.pumps.size(), "every pump has a condition");
    NTS_ASSERT(step_s > 0.0 && (knobs.core_flow_kg_per_s > 0.0 || !mesh.has_core()) &&
                   knobs.heat_load_w >= 0.0,
               "a time step of the loop has a length, a flow and a heat load");
    std::vector<CircuitConditions> circuits = start.circuits;
    for (std::size_t circuit = 0; circuit < circuits.size(); ++circuit) {
        CircuitConditions& at = circuits[circuit];
        at.start_pressure_pa = at.pressure_pa;
        if (circuit == 0 && mesh.has_core()) {
            at.pressure_pa = knobs.system_pressure_pa;
            at.flow_scale_kg_per_s = knobs.core_flow_kg_per_s;
        }
        const std::expected<double, std::string> insurge =
            insurge_enthalpy_j_per_kg(network, mesh, circuit, at.pressure_pa, knobs);
        if (!insurge) {
            return std::unexpected(std::format("pressure boundary: {}", insurge.error()));
        }
        at.insurge_enthalpy_j_per_kg = *insurge;
    }
    LoopConditions conditions{.circuits = std::move(circuits),
                              .pumps = knobs.pumps,
                              .core_inlet_enthalpy_j_per_kg = 0.0,
                              .heat_load_w = knobs.heat_load_w,
                              .start =
                                  LoopStepStart{.enthalpy_j_per_kg = &start.x.enthalpy_j_per_kg,
                                                .density_kg_per_m3 = &start.density_kg_per_m3,
                                                .flow_kg_per_s = &start.x.flow_kg_per_s,
                                                .step_s = step_s},
                              .still_exchange_kg_per_s = start.still_exchange_kg_per_s,
                              .core_streams = knobs.core_streams,
                              .metal = {},
                              .spray = knobs.spray,
                              .charged = charged_water(network, mesh, knobs.charging)};
    set_parts(mesh, knobs.parts, conditions);
    const auto set_step = [&](double length_s) {
        conditions.start->step_s = length_s;
        conditions.metal = metal_of(mesh, start, length_s);
        conditions.dividing = dividing_of(mesh, start, length_s);
        if (start.steam_side) {
            NTS_ASSERT(knobs.steam.has_value(), "a secondary side has its knobs");
            conditions.steam.emplace(network, *start.steam_side, *knobs.steam, length_s);
        }
    };
    set_step(step_s);
    if (const std::optional<std::size_t> shut = cut_off(mesh, conditions.valve_opening)) {
        return std::unexpected(cut_off_message(network, *shut));
    }
    const NetworkEquations equations(network, mesh, conditions, core);
    std::size_t iterations = 0;
    std::expected<LoopIterate, std::string> now =
        solve_step(equations, start, tolerance, memory, iterations);
    if (!now && step_s > first_continuation_s) {
        // TM §17.8: the loop's own storage over a time that grows to the step's.
        memory = {};
        double time_s = first_continuation_s;
        bool found = true;
        while (found && time_s < step_s) {
            set_step(time_s);
            found = solve_step(equations, start, continuation_tolerance, memory, iterations)
                        .has_value();
            time_s *= 4.0;
        }
        set_step(step_s);
        now = solve_step(equations, start, tolerance, memory, iterations);
    }
    if (!now) {
        return std::unexpected(std::move(now.error()));
    }

    LoopStep step;
    step.end = loop_time_state(*now, conditions, {});
    step.cells = cell_states(network, mesh, *now);
    step.core_inlet_flow_kg_per_s = mesh.has_core() ? now->x.flow_kg_per_s[mesh.core_inlet] : 0.0;
    step.core_inlet_enthalpy_j_per_kg = now->core_inlet_enthalpy_j_per_kg;
    step.core_stream_inlet_j_per_kg = now->core_stream_inlet_j_per_kg;
    step.core = now->core;
    step.heat_load_w = now->heat_load_w;
    step.pump_power_w = now->pump_power_w;
    step.spray_flow_kg_per_s = now->spray_kg_per_s;
    step.spray_enthalpy_w = now->spray_w;
    step.spray_leg_flow_kg_per_s = now->spray_leg_kg_per_s;
    step.spray_leg_flow_kg_per_s.resize(mesh.spray_legs.size());
    step.charging_w = now->charging_w;
    step.heater_w = now->heater_w;
    step.link_from_w = now->link_from_w;
    step.link_to_w = now->link_to_w;
    step.iterations = iterations;
    step.core_solves = equations.core_solves();
    step.residuals = now->largest;
    step.steam = steam_in(mesh, *now);
    for (const LoopPump& pump : mesh.pumps) {
        step.pump_flow_kg_per_s.push_back(now->x.flow_kg_per_s[pump.junction]);
    }
    step.charged = std::move(conditions.charged);
    const Surge surge = surge_of(mesh, 0, now->x);
    step.surge_flow_kg_per_s = surge.flow_kg_per_s;
    step.surge_enthalpy_w = surge.enthalpy_w;
    step.circuit_heat_w = now->circuit_heat_w;
    if (now->steam) {
        NTS_ASSERT(conditions.steam.has_value(), "a solution of the secondary side has its step");
        std::expected<SteamSideResult, std::string> steam = conditions.steam->finish(
            *now->steam, now->tube_heat, conditions.circuits.front().heat_scale_w);
        if (!steam) {
            return std::unexpected(std::move(steam.error()));
        }
        step.end.steam_side = steam->state;
        step.steam_side = std::move(*steam);
    }
    finish(mesh, start, *now, step_s, step);
    return step;
}

} // namespace nts::plant
