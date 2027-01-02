// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#include "nts/plant/plant_alone.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {
namespace {

// Below these a circuit has no motion or heat worth a finer measure.
constexpr double least_flow_kg_per_s = 1.0e-3;
constexpr double least_heat_w = 1.0e3;
constexpr double least_pressure_pa = 1.0e3;

// The flow of TM §17.10 that `heat_w` drives through `loss` over a height, W^3 = rho |drho/dh| g H
// Q / R.
double circulation_kg_per_s(const LoopWater& water, double height_m, double loss, double heat_w) {
    if (loss <= 0.0) {
        return 0.0;
    }
    return std::cbrt(water.density_kg_per_m3 * std::abs(water.density_by_enthalpy) *
                     loop_gravity_m_per_s2 * height_m * heat_w / loss);
}

std::vector<PumpCondition> pumps_alone(const LoopMesh& mesh, std::span<const std::size_t> at_rest) {
    std::vector<PumpCondition> pumps;
    pumps.reserve(mesh.pumps.size());
    for (const LoopPump& pump : mesh.pumps) {
        pumps.push_back(
            {.drive = PumpDrive::imposed,
             .relative_speed = std::ranges::contains(at_rest, pump.component) ? 0.0 : 1.0});
    }
    return pumps;
}

// Time steps from water at rest, each twice the last where Newton's method finds the end.
std::expected<LoopTimeState, std::string> settle(const LoopNetwork& network, const LoopMesh& mesh,
                                                 const std::vector<CircuitConditions>& circuits,
                                                 const LoopKnobs& knobs) {
    LoopTimeState state;
    state.circuits = circuits;
    for (const LoopCell& cell : mesh.cells) {
        const CircuitConditions& circuit = circuits[cell.circuit];
        const double enthalpy = cell.source ? mesh.sources[*cell.source].enthalpy_j_per_kg
                                            : circuit.insurge_enthalpy_j_per_kg;
        const auto water = loop_water(circuit.pressure_pa, enthalpy);
        if (!water) {
            return std::unexpected(
                std::format("{}: {}", network.components[cell.component].name, water.error()));
        }
        state.x.enthalpy_j_per_kg.push_back(enthalpy);
        state.x.pressure_pa.push_back(circuit.pressure_pa);
        state.density_kg_per_m3.push_back(water->density_kg_per_m3);
    }
    state.x.flow_kg_per_s.assign(mesh.junctions.size(), 0.0);
    for (const PumpCondition& pump : knobs.pumps) {
        state.x.relative_speed.push_back(pump.relative_speed);
    }
    state.wall_temperature_k = settled_walls(mesh, state);

    constexpr double longest_s = 1.0e8;
    constexpr double shortest_s = 1.0e-4;
    constexpr std::size_t most_steps = 2000;
    constexpr double step_tolerance = 1.0e-8;
    double step_s = 1.0;
    for (std::size_t n = 0; n < most_steps; ++n) {
        LoopStepMemory memory;
        std::expected<LoopStep, std::string> step =
            advance_loop(network, mesh, state, knobs, step_s, {}, memory, step_tolerance);
        if (!step) {
            step_s *= 0.5;
            if (step_s < shortest_s) {
                return std::unexpected(std::format("the plant does not settle: {}", step.error()));
            }
            continue;
        }
        state = std::move(step->end);
        if (step_s >= longest_s) {
            return state;
        }
        step_s *= 2.0;
    }
    return std::unexpected(
        std::format("the plant does not settle within {} time steps", most_steps));
}

} // namespace

std::expected<CircuitConditions, std::string>
circuit_alone(const LoopNetwork& network, const LoopMesh& mesh, std::size_t circuit) {
    const LoopCircuit& own = mesh.circuits[circuit];
    NTS_ASSERT(own.pressure_pa.has_value(), "a circuit without the core has a pressure");
    const std::string& boundary = network.components[mesh.cells[own.boundary].component].name;
    const auto saturated = th::saturation_at(*own.pressure_pa);
    if (!saturated) {
        return std::unexpected(std::format("{}: {}", boundary, saturated.error().message));
    }
    const double enthalpy =
        std::min(own.insurge_enthalpy_j_per_kg, saturated->liquid.enthalpy_j_per_kg);
    const auto water = loop_water(*own.pressure_pa, enthalpy);
    if (!water) {
        return std::unexpected(std::format("{}: {}", boundary, water.error()));
    }

    double pump_flow = 0.0;
    for (const LoopPump& pump : mesh.pumps) {
        if (mesh.circuit_of(mesh.junctions[pump.junction]) == circuit) {
            const Component& component = network.components[pump.component];
            const Pump& data = std::get<Pump>(component.data);
            pump_flow += static_cast<double>(component.count) * data.rated_flow_m3_per_s *
                         data.rated_density_kg_per_m3;
        }
    }
    double source_flow = 0.0;
    double loss = 0.0;
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (const LoopJunction& junction : mesh.junctions) {
        if (mesh.circuit_of(junction) != circuit) {
            continue;
        }
        loss += junction.from_loss + junction.to_loss;
        low = std::min(low, junction.elevation_m);
        high = std::max(high, junction.elevation_m);
        if (junction.source) {
            source_flow += mesh.sources[*junction.source].flow_kg_per_s;
        }
    }
    double heat = least_heat_w;
    double heaters = 0.0;
    double paths = 0.0;
    for (const LoopCell& cell : mesh.cells) {
        heaters += cell.circuit == circuit ? cell.heat_w : 0.0;
    }
    for (const HeatLink& link : mesh.heat_links) {
        constexpr double difference_k = 10.0;
        double conductance = link.conductance_w_per_k;
        if (link.wall) {
            conductance =
                th::steady_dividing_wall(*link.wall, water->temperature_k, water->temperature_k)
                    .conductance_w_per_k;
        }
        for (const std::size_t cell : {link.from, link.to}) {
            paths += mesh.cells[cell].circuit == circuit ? difference_k * conductance : 0.0;
        }
    }
    heat = std::max({heat, heaters, paths, rated_pump_power_w(network, mesh, circuit)});
    double flow = std::max(pump_flow, source_flow);
    if (flow == 0.0) {
        flow = circulation_kg_per_s(*water, high - low, loss, heat);
    }
    return CircuitConditions{
        .pressure_pa = *own.pressure_pa,
        .start_pressure_pa = *own.pressure_pa,
        .insurge_enthalpy_j_per_kg = enthalpy,
        .flow_scale_kg_per_s = std::max(flow, least_flow_kg_per_s),
        .heat_scale_w = heat,
        .pressure_scale_pa =
            std::max(rated_pressure_rise_pa(network, mesh, circuit), least_pressure_pa)};
}

std::expected<SteadyLoop, std::string> solve_steady_alone(const LoopNetwork& network,
                                                          std::span<const std::size_t> at_rest,
                                                          double tolerance) {
    const std::expected<LoopMesh, std::string> mesh = make_loop_mesh(network, at_rest);
    if (!mesh) {
        return std::unexpected(mesh.error());
    }
    LoopConditions conditions;
    for (std::size_t circuit = 0; circuit < mesh->circuits.size(); ++circuit) {
        const std::expected<CircuitConditions, std::string> own =
            circuit_alone(network, *mesh, circuit);
        if (!own) {
            return std::unexpected(own.error());
        }
        conditions.circuits.push_back(*own);
    }
    conditions.pumps = pumps_alone(*mesh, at_rest);
    set_parts(*mesh, {}, conditions);

    LoopKnobs knobs;
    knobs.pumps = conditions.pumps;
    std::expected<LoopTimeState, std::string> settled =
        settle(network, *mesh, conditions.circuits, knobs);
    if (!settled) {
        return std::unexpected(std::move(settled.error()));
    }
    const CoreFunction no_core;
    const NetworkEquations equations(network, *mesh, conditions, no_core);
    CoreDerivatives derivatives;
    std::expected<LoopIterate, std::string> now =
        equations.evaluate(std::move(settled->x), derivatives);
    if (!now) {
        return std::unexpected(std::move(now.error()));
    }
    const std::expected<std::size_t, std::string> iterations =
        solve_network(equations, LoopTolerance{.balances = tolerance, .momentum = tolerance},
                      /*renew_above=*/1.0, derivatives, *now);
    if (!iterations) {
        return std::unexpected(iterations.error());
    }
    return steady_result(network, *mesh, *now, conditions, *iterations);
}

namespace {

// The circuits of a network beside that of the core, by themselves.
struct CircuitsBeside {
    LoopNetwork network;
    std::vector<std::size_t> place; // of each component of the whole network; nowhere if left out
    std::vector<std::size_t> at_rest;
};

// They, and of the core's circuit the pipes that they exchange heat with, through each of which
// water of the core's inlet flows.
class CircuitsBesideBuilder {
public:
    CircuitsBesideBuilder(const LoopNetwork& network, const LoopMesh& mesh, const SteadyCore& core,
                          std::span<const std::size_t> at_rest)
        : network_(network), mesh_(mesh), core_(core), at_rest_(at_rest) {
        rest_.place.assign(network.components.size(), nowhere);
    }

    CircuitsBeside build() && {
        for (std::size_t c = 0; c < network_.components.size(); ++c) {
            if (beside(c)) {
                keep(c);
            }
        }
        for (const Connection& connection : network_.connections) {
            if (beside(connection.from.component)) {
                Connection own = connection;
                own.from.component = rest_.place[connection.from.component];
                own.to.component = rest_.place[connection.to.component];
                rest_.network.connections.push_back(own);
            }
        }
        for (const HeatConnection& connection : network_.heat_connections) {
            if (beside(connection.from) || beside(connection.to)) {
                HeatConnection own = connection;
                own.from = placed(connection.from);
                own.to = placed(connection.to);
                rest_.network.heat_connections.push_back(std::move(own));
            }
        }
        return std::move(rest_);
    }

private:
    [[nodiscard]] bool beside(std::size_t component) const {
        return mesh_.cells[mesh_.first_cell[component]].circuit != 0;
    }
    void keep(std::size_t component) {
        rest_.place[component] = rest_.network.components.size();
        rest_.network.components.push_back(network_.components[component]);
        if (std::ranges::contains(at_rest_, component)) {
            rest_.at_rest.push_back(rest_.place[component]);
        }
    }
    // The place of a pipe; one of the core's circuit gets water of its own first.
    std::size_t placed(std::size_t pipe) {
        if (rest_.place[pipe] != nowhere) {
            return rest_.place[pipe];
        }
        keep(pipe);
        const std::size_t at = rest_.place[pipe];
        const std::string& name = network_.components[pipe].name;
        rest_.network.components.push_back(
            {.name = name + " water",
             .data = WaterSource{.flow_kg_per_s = core_.flow_kg_per_s,
                                 .enthalpy_j_per_kg = core_.inlet_enthalpy_j_per_kg}});
        rest_.network.components.push_back(
            {.name = name + " pressure",
             .data = PressureBoundary{.insurge_enthalpy_j_per_kg = core_.inlet_enthalpy_j_per_kg,
                                      .pressure_pa = core_.system_pressure_pa}});
        rest_.network.connections.push_back({.from = {.component = at + 1, .kind = EndKind::volume},
                                             .to = {.component = at, .kind = EndKind::inlet}});
        rest_.network.connections.push_back({.from = {.component = at, .kind = EndKind::outlet},
                                             .to = {.component = at + 2, .kind = EndKind::volume}});
        return at;
    }

    const LoopNetwork& network_;
    const LoopMesh& mesh_;
    const SteadyCore& core_;
    std::span<const std::size_t> at_rest_;
    CircuitsBeside rest_;
};

} // namespace

std::expected<void, std::string> start_beside_core(const LoopNetwork& network, const LoopMesh& mesh,
                                                   const SteadyCore& core,
                                                   std::span<const std::size_t> at_rest,
                                                   LoopUnknowns& x) {
    const CircuitsBeside rest = CircuitsBesideBuilder(network, mesh, core, at_rest).build();
    constexpr double start_tolerance = 1.0e-6;
    const std::expected<SteadyLoop, std::string> found =
        solve_steady_alone(rest.network, rest.at_rest, start_tolerance);
    if (!found) {
        return std::unexpected(found.error());
    }
    const std::expected<LoopMesh, std::string> small = make_loop_mesh(rest.network, rest.at_rest);
    NTS_ASSERT(small.has_value(), "the mesh of the solution above");
    const LoopUnknowns& from = found->state.x;
    // Of each cell of `mesh` beside the core that of `small`.
    std::vector<std::size_t> own(mesh.cells.size(), nowhere);
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].circuit != 0) {
            const std::size_t c = mesh.cells[cell].component;
            own[cell] = small->first_cell[rest.place[c]] + cell - mesh.first_cell[c];
            x.enthalpy_j_per_kg[cell] = from.enthalpy_j_per_kg[own[cell]];
            x.pressure_pa[cell] = from.pressure_pa[own[cell]];
        }
    }
    // Parallel connections of the same two cells may trade their flows: it is a start.
    std::map<std::pair<std::size_t, std::size_t>, double> flow;
    for (std::size_t j = 0; j < small->junctions.size(); ++j) {
        flow[{small->junctions[j].from, small->junctions[j].to}] = from.flow_kg_per_s[j];
    }
    for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
        if (mesh.circuit_of(mesh.junctions[j]) != 0) {
            x.flow_kg_per_s[j] = flow.at({own[mesh.junctions[j].from], own[mesh.junctions[j].to]});
        }
    }
    return {};
}

} // namespace nts::plant
