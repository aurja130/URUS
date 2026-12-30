// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/loop_step.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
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

// The enthalpy of the water that enters where the pressure is given: that of the input or of the
// pressurizer, at most that of saturated water at the pressure of the step.
std::expected<double, std::string> insurge_enthalpy_j_per_kg(const LoopNetwork& network,
                                                             const LoopMesh& mesh,
                                                             const LoopKnobs& knobs) {
    const auto saturated = th::saturation_at(knobs.system_pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    const Component& boundary = network.components[mesh.cells[mesh.boundary].component];
    const auto* imposed = std::get_if<PressureBoundary>(&boundary.data);
    const std::optional<double> given = imposed != nullptr
                                            ? std::optional(imposed->insurge_enthalpy_j_per_kg)
                                            : knobs.vessel_enthalpy_j_per_kg;
    NTS_ASSERT(given.has_value(), "the water of a pressurizer has an enthalpy");
    return std::min(*given, saturated->liquid.enthalpy_j_per_kg);
}

// The flow out of the loop through the pressure boundary, and the enthalpy it carries.
void set_surge(const LoopMesh& mesh, const LoopUnknowns& x, LoopStep& step) {
    for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
        const LoopJunction& junction = mesh.junctions[j];
        const bool leaves = junction.to == mesh.boundary;
        if (!leaves && junction.from != mesh.boundary) {
            continue;
        }
        const double flow = x.flow_kg_per_s[j];
        const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
        const double outward = leaves ? flow : -flow;
        step.surge_flow_kg_per_s += outward;
        step.surge_enthalpy_w += outward * x.enthalpy_j_per_kg[donor];
    }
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

void set_defects(const LoopMesh& mesh, const LoopTimeState& start, double core_flow_kg_per_s,
                 double step_s, LoopStep& step) {
    const CoreAnswer& core = step.core;
    const double mass_in = core.outlet_flow_kg_per_s - step.core_inlet_flow_kg_per_s -
                           step.surge_flow_kg_per_s - step.spray_flow_kg_per_s;
    const double energy_in = (core.outlet_flow_kg_per_s * core.outlet_enthalpy_j_per_kg) -
                             (step.core_inlet_flow_kg_per_s * step.core_inlet_enthalpy_j_per_kg) +
                             step.pump_power_w - step.heat_load_w - step.surge_enthalpy_w -
                             step.spray_enthalpy_w + step.charging_w;
    const double compression =
        loop_volume_m3(mesh) * (step.end.system_pressure_pa - start.system_pressure_pa);
    step.mass_defect =
        (loop_mass_kg(mesh, step.end) - loop_mass_kg(mesh, start) - (mass_in * step_s)) /
        (core_flow_kg_per_s * step_s);
    step.energy_defect = (loop_energy_j(mesh, step.end) - loop_energy_j(mesh, start) +
                          step.metal_energy_change_j - (energy_in * step_s) - compression) /
                         (start.heat_scale_w * step_s);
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
        solve_network(equations, tolerance, /*renew=*/true, derivatives, *now);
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
    return std::vector<PumpCondition>(mesh.pumps.size());
}

double loop_mass_kg(const LoopMesh& mesh, const LoopTimeState& state) {
    double mass = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        mass += mesh.cells[cell].volume_m3 * state.density_kg_per_m3[cell];
    }
    return mass;
}

double loop_energy_j(const LoopMesh& mesh, const LoopTimeState& state) {
    double energy = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        energy += mesh.cells[cell].volume_m3 * state.density_kg_per_m3[cell] *
                  state.x.enthalpy_j_per_kg[cell];
    }
    return energy;
}

double loop_heat_capacity_j_per_k(const LoopMesh& mesh, const LoopTimeState& state, double step_s) {
    double capacity = 0.0;
    for (const th::WallExchange& metal : metal_of(mesh, state, step_s)) {
        capacity += metal.conductance_w_per_k * step_s;
    }
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].volume_m3 > 0.0) {
            // Water that boils counts as if it were just saturated.
            const auto saturated = th::saturation_at(state.system_pressure_pa);
            NTS_ASSERT(saturated.has_value(), "the pressure of a loop has a saturated state");
            const auto water =
                loop_water(state.system_pressure_pa, std::min(state.x.enthalpy_j_per_kg[cell],
                                                              saturated->liquid.enthalpy_j_per_kg));
            NTS_ASSERT(water.has_value(), "the state of a loop is water");
            capacity += mesh.cells[cell].volume_m3 * water->density_kg_per_m3 /
                        water->temperature_by_enthalpy;
        }
    }
    return capacity;
}

double loop_volume_m3(const LoopMesh& mesh) {
    double volume = 0.0;
    for (const LoopCell& cell : mesh.cells) {
        volume += cell.volume_m3;
    }
    return volume;
}

std::expected<LoopStep, std::string> advance_loop(const LoopNetwork& network, const LoopMesh& mesh,
                                                  const LoopTimeState& start,
                                                  const LoopKnobs& knobs, double step_s,
                                                  const CoreFunction& core, LoopStepMemory& memory,
                                                  double tolerance) {
    NTS_ASSERT(knobs.pumps.size() == mesh.pumps.size(), "every pump has a condition");
    NTS_ASSERT(step_s > 0.0 && knobs.core_flow_kg_per_s > 0.0 && knobs.heat_load_w >= 0.0,
               "a time step of the loop has a length, a flow and a heat load");
    const std::expected<double, std::string> insurge =
        insurge_enthalpy_j_per_kg(network, mesh, knobs);
    if (!insurge) {
        return std::unexpected(std::format("pressure boundary: {}", insurge.error()));
    }
    LoopConditions conditions{.system_pressure_pa = knobs.system_pressure_pa,
                              .core_flow_kg_per_s = knobs.core_flow_kg_per_s,
                              .pumps = knobs.pumps,
                              .core_inlet_enthalpy_j_per_kg = 0.0,
                              .heat_load_w = knobs.heat_load_w,
                              .insurge_enthalpy_j_per_kg = *insurge,
                              .start =
                                  LoopStepStart{.enthalpy_j_per_kg = &start.x.enthalpy_j_per_kg,
                                                .density_kg_per_m3 = &start.density_kg_per_m3,
                                                .flow_kg_per_s = &start.x.flow_kg_per_s,
                                                .system_pressure_pa = start.system_pressure_pa,
                                                .step_s = step_s},
                              .heat_scale_w = start.heat_scale_w,
                              .core_streams = knobs.core_streams,
                              .metal = metal_of(mesh, start, step_s),
                              .spray = knobs.spray,
                              .charged = charged_water(network, mesh, knobs.charging_kg_per_s)};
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
            conditions.start->step_s = time_s;
            conditions.metal = metal_of(mesh, start, time_s);
            found = solve_step(equations, start, continuation_tolerance, memory, iterations)
                        .has_value();
            time_s *= 4.0;
        }
        conditions.start->step_s = step_s;
        conditions.metal = metal_of(mesh, start, step_s);
        now = solve_step(equations, start, tolerance, memory, iterations);
    }
    if (!now) {
        return std::unexpected(std::move(now.error()));
    }

    LoopStep step;
    std::vector<double> walls = start.wall_temperature_k;
    for (const CellWall& wall : mesh.walls) {
        step.metal_energy_change_j +=
            th::advance_wall(wall.wall, now->water[wall.cell].temperature_k, step_s,
                             std::span(walls).subspan(wall.first_layer, wall.wall.layers));
    }
    step.end = loop_time_state(*now, conditions, std::move(walls));
    step.cells = cell_states(network, mesh, *now);
    step.core_inlet_flow_kg_per_s = now->x.flow_kg_per_s[mesh.core_inlet];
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
    step.iterations = iterations;
    step.core_solves = equations.core_solves();
    step.residuals = now->largest;
    step.steam = steam_in(mesh, *now);
    for (const LoopPump& pump : mesh.pumps) {
        step.pump_flow_kg_per_s.push_back(now->x.flow_kg_per_s[pump.junction]);
    }
    step.charged = std::move(conditions.charged);
    set_surge(mesh, now->x, step);
    set_defects(mesh, start, knobs.core_flow_kg_per_s, step_s, step);
    return step;
}

} // namespace nts::plant
