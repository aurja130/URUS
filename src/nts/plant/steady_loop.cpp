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
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

// In the circuit of the core, by itself and not for the core flow.
bool a_pump_turns(const LoopMesh& mesh, const LoopConditions& conditions) {
    for (std::size_t pump = 0; pump < mesh.pumps.size(); ++pump) {
        if (mesh.circuit_of(mesh.junctions[mesh.pumps[pump].junction]) == 0 &&
            conditions.pumps[pump].relative_speed > 0.0) {
            return true;
        }
    }
    return false;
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
    if (a_pump_turns(mesh, conditions) && running == conditions.pumps.end() && *rise > 1.0) {
        // A pump that turns by itself would have to do more than it can for the guessed flow.
        const double slower = 1.0 / std::sqrt(*rise);
        for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
            if (mesh.circuit_of(mesh.junctions[j]) == 0) {
                x.flow_kg_per_s[j] *= slower;
            }
        }
    }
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

    if (conditions.unknown != SteadyUnknown::secondary_temperature) {
        x.secondary_temperature_k = no_heat_secondary_k;
        const auto valve = std::ranges::find_if(mesh.valves, &LoopValve::holds);
        x.holding_opening =
            conditions.valve_opening[static_cast<std::size_t>(valve - mesh.valves.begin())];
        return x;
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
        if (mesh.pumps[pump].drives_core) {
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
                        .circuits = conditions.circuits,
                        .still_exchange_kg_per_s = conditions.still_exchange_kg_per_s};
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
    if (std::ranges::any_of(mesh.valves, &LoopValve::holds)) {
        conditions.unknown = SteadyUnknown::valve_opening;
    }
    return conditions;
}

// The state from which Newton's method starts, all circuits together.
std::expected<LoopUnknowns, std::string> whole_start(const LoopNetwork& network,
                                                     const LoopMesh& mesh, const SteadyCore& core,
                                                     std::span<const std::size_t> at_rest,
                                                     const LoopConditions& conditions,
                                                     const NetworkEquations& equations) {
    std::expected<LoopUnknowns, std::string> start =
        steady_start(network, mesh, core, conditions, equations);
    if (start && mesh.circuits.size() > 1) {
        if (const auto others = start_beside_core(network, mesh, core, at_rest, *start); !others) {
            return std::unexpected(others.error());
        }
    }
    return start;
}

// Newton's method from `start`; the steps taken and the solution.
std::expected<std::pair<std::size_t, LoopIterate>, std::string>
solve_from(const NetworkEquations& equations, LoopUnknowns start, CoreDerivatives derivatives,
           LoopTolerance tolerance, double renew_above) {
    std::expected<LoopIterate, std::string> now = equations.evaluate(std::move(start), derivatives);
    if (now && renew_above < 1.0) {
        const std::expected<CoreDerivatives, std::string> taken = equations.core_derivatives(*now);
        if (!taken) {
            return std::unexpected(taken.error());
        }
        derivatives = *taken;
        now = equations.evaluate(std::move(now->x), derivatives);
    }
    if (!now) {
        return std::unexpected(std::move(now.error()));
    }
    const std::expected<std::size_t, std::string> iterations =
        solve_network(equations, tolerance, renew_above, derivatives, *now);
    if (!iterations) {
        return std::unexpected(
            now->x.holding_opening > 0.0
                ? std::format("{}; the valves that hold the temperature, {:.3g} open at the last "
                              "step, may not suffice",
                              iterations.error(), now->x.holding_opening)
                : iterations.error());
    }
    return std::pair{*iterations, std::move(*now)};
}

double core_height_m(const LoopNetwork& network, const LoopMesh& mesh) {
    const ComponentData& data = network.components[mesh.cells[mesh.core].component].data;
    const std::optional<double> outlet = std::get<Core>(data).outlet_elevation_m;
    NTS_ASSERT(outlet.has_value(), "a checked network knows its core's outlet");
    return outlet.value_or(0.0);
}

// A core with the heat of `core` and its pressure drop at its flow; elsewhere the loss goes with
// the flow to the 1.8 and the weight with the mean enthalpy. It costs nothing to solve.
CoreFunction simple_core(const SteadyCore& core, double height_m) {
    const auto weight_pa = [&core, height_m](double mean_enthalpy) {
        const auto water = loop_water(core.system_pressure_pa, mean_enthalpy);
        return water.transform([height_m](const LoopWater& at) {
            return at.density_kg_per_m3 * loop_gravity_m_per_s2 * height_m;
        });
    };
    return [&core, weight_pa](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const double share = inlet.flow_kg_per_s / core.flow_kg_per_s;
        if (!(share > 0.0)) {
            return std::unexpected(std::string("the flow into the core is not upward"));
        }
        const double gain = core.heat_w / inlet.flow_kg_per_s;
        const auto weight = weight_pa(inlet.enthalpy_j_per_kg + (0.5 * gain));
        const auto own_weight =
            weight_pa(core.inlet_enthalpy_j_per_kg + (0.5 * core.heat_w / core.flow_kg_per_s));
        if (!weight || !own_weight) {
            return std::unexpected(weight ? own_weight.error() : weight.error());
        }
        const double loss = std::max(0.0, core.pressure_drop_pa - *own_weight);
        CoreAnswer answer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                          .outlet_enthalpy_j_per_kg = inlet.enthalpy_j_per_kg + gain,
                          .pressure_drop_pa = *weight + (loss * std::pow(share, 1.8))};
        for (std::size_t c = 0; c < core.streams.gain_j_per_kg.size(); ++c) {
            answer.streams.inlet_flow_kg_per_s.push_back(share * core.streams.flow_kg_per_s[c]);
            answer.streams.outlet_enthalpy_j_per_kg.push_back(
                (core.streams.gain_j_per_kg[c] / share) +
                (inlet.stream_enthalpy_j_per_kg.empty() ? inlet.enthalpy_j_per_kg
                                                        : inlet.stream_enthalpy_j_per_kg[c]));
        }
        answer.streams.outlet_flow_kg_per_s = answer.streams.inlet_flow_kg_per_s;
        return answer;
    };
}

// The steady equations with a simple core, whose conditions may change between two solves.
class SimpleLoop {
public:
    // All but the last outlive the object.
    SimpleLoop(const LoopNetwork& network, const LoopMesh& mesh, const SteadyCore& core,
               LoopConditions conditions)
        : heat_w_(core.heat_w), mesh_(&mesh), conditions_(std::move(conditions)),
          simple_(simple_core(core, core_height_m(network, mesh))),
          equations_(network, mesh, conditions_, simple_) {}
    SimpleLoop(const SimpleLoop&) = delete;
    SimpleLoop& operator=(const SimpleLoop&) = delete;
    SimpleLoop(SimpleLoop&&) = delete;
    SimpleLoop& operator=(SimpleLoop&&) = delete;
    ~SimpleLoop() = default;

    [[nodiscard]] LoopConditions& conditions() { return conditions_; }
    [[nodiscard]] const NetworkEquations& equations() const { return equations_; }
    // Moves `x` to the solution: step by step in time, in ever longer steps from `step_s` on. With
    // `holds` the valves that hold the temperature follow it from their first guess on.
    std::expected<void, std::string> settle(LoopUnknowns& x, bool holds, double step_s) {
        constexpr LoopTolerance enough{.balances = 1.0e-4, .momentum = 1.0e-2};
        constexpr double slow_s = 1.0e4;
        constexpr int step_limit = 300;
        constexpr double least_s = 1.0e-3;
        constexpr double longest_s = 1.0e8;
        std::string refused = "the limit is reached";
        bool moved = false;
        for (int step = 0; step < step_limit && step_s >= least_s; ++step) {
            std::expected<LoopIterate, std::string> now = equations_.evaluate(x, {});
            if (!now) {
                return std::unexpected(std::move(now.error()));
            }
            const double off = holds ? opening_off(*now) : 1.0;
            if (enough.met(now->largest) && step_s > slow_s && std::abs(off - 1.0) < 1.0e-2) {
                return {};
            }
            const auto derivatives = equations_.core_derivatives(*now);
            if (!derivatives) {
                return std::unexpected(derivatives.error());
            }
            now = equations_.evaluate(x, *derivatives);
            NTS_ASSERT(now.has_value(), "the same state as before");
            auto there = equations_.settling_move(*now, *derivatives, step_s);
            const double change = there ? largest_change(x, there->x) : 0.0;
            if (!there || (change > 1.0 && moved)) { // the first move sets the mass right
                refused = there ? "the state still moves" : std::move(there.error());
                step_s *= 0.25;
                continue;
            }
            moved = true;
            if (holds) {
                follow(*there, step_s);
            }
            x = std::move(there->x);
            step_s = std::min(longest_s, step_s * (change < 0.5 ? 2.0 : 1.0));
        }
        return std::unexpected("no steady state found: " + refused);
    }

private:
    // Moves the valves that hold the temperature after a step that led to `there`.
    void follow(LoopIterate& there, double step_s) {
        // At first the valves let pass what removes the heat, so that no cold or warm water
        // is left in a branch that hardly moves; then what gives the temperature.
        constexpr double round_s = 500.0;    // about once around the loops
        constexpr double exchanger_s = 20.0; // once through an exchanger
        const double late = step_s / (step_s + round_s);
        there.x.holding_opening *= std::pow(opening_off(there), late);
        const double by_heat =
            std::pow(heat_off(there), (1.0 - late) * step_s / (step_s + exchanger_s));
        if (by_heat < 1.0 || there.x.holding_opening < 1.0) {
            there.x.holding_opening *= by_heat;
        }
        set_opening(there.x.holding_opening);
    }
    // Of the valves that hold the temperature.
    void set_opening(double opening) {
        for (std::size_t v = 0; v < mesh_->valves.size(); ++v) {
            if (mesh_->valves[v].holds) {
                conditions_.valve_opening[v] = opening;
            }
        }
    }
    // The factor on the opening that would bring the water into the core to the wanted enthalpy:
    // the heat that the exchangers carry goes about with the opening and with how much warmer that
    // water is than the coldest of the plant.
    [[nodiscard]] double opening_off(const LoopIterate& now) const {
        const double coldest = std::ranges::min(now.x.enthalpy_j_per_kg);
        const double wanted = conditions_.core_inlet_enthalpy_j_per_kg - coldest;
        constexpr double most = 1.5;
        return wanted > 0.0 ? std::clamp((now.core_inlet_enthalpy_j_per_kg - coldest) / wanted,
                                         1.0 / most, most)
                            : most;
    }
    // And for the heat that they remove to be that of the core and the pumps.
    [[nodiscard]] double heat_off(const LoopIterate& now) const {
        constexpr double most = 1.5;
        const double brought = heat_w_ + now.pump_power_w;
        const double removed = now.pump_power_w - now.circuit_heat_w.front();
        return removed > 0.0 ? std::clamp(brought / removed, 1.0 / most, most) : most;
    }
    // Of the enthalpies, by 2e4 J/kg or some 5 K, and of the flows, by a tenth of that of the core.
    [[nodiscard]] double largest_change(const LoopUnknowns& from, const LoopUnknowns& to) const {
        constexpr double enthalpy_unit = 2.0e4;
        constexpr double flow_part = 0.1;
        const double flow_unit = flow_part * conditions_.circuits.front().flow_scale_kg_per_s;
        double largest = 0.0;
        for (std::size_t cell = 0; cell < from.enthalpy_j_per_kg.size(); ++cell) {
            if (mesh_->cells[cell].volume_m3 > 0.0) { // the others follow at once
                largest = std::max(
                    largest, std::abs(to.enthalpy_j_per_kg[cell] - from.enthalpy_j_per_kg[cell]) /
                                 enthalpy_unit);
            }
        }
        for (std::size_t j = 0; j < from.flow_kg_per_s.size(); ++j) {
            largest = std::max(largest,
                               std::abs(to.flow_kg_per_s[j] - from.flow_kg_per_s[j]) / flow_unit);
        }
        return largest;
    }

    double heat_w_;
    const LoopMesh* mesh_;
    LoopConditions conditions_;
    CoreFunction simple_;
    NetworkEquations equations_;
};

// `core` as `real` answers at the state `x`.
std::expected<SteadyCore, std::string> core_at(const LoopMesh& mesh, const SteadyCore& core,
                                               const NetworkEquations& equations,
                                               const CoreFunction& real, const LoopUnknowns& x) {
    const std::expected<LoopIterate, std::string> at = equations.evaluate(x, {});
    if (!at) {
        return std::unexpected(at.error());
    }
    SteadyCore there = core;
    there.flow_kg_per_s = x.flow_kg_per_s[mesh.core_inlet];
    const std::vector<double>& inlet = at->core_stream_inlet_j_per_kg;
    const std::expected<CoreAnswer, std::string> answer =
        real({.system_pressure_pa = core.system_pressure_pa,
              .flow_kg_per_s = there.flow_kg_per_s,
              .enthalpy_j_per_kg = at->core_inlet_enthalpy_j_per_kg,
              .stream_enthalpy_j_per_kg = inlet});
    if (!answer) {
        return std::unexpected(answer.error());
    }
    there.pressure_drop_pa = answer->pressure_drop_pa;
    there.streams.flow_kg_per_s = answer->streams.inlet_flow_kg_per_s;
    for (std::size_t c = 0; c < there.streams.gain_j_per_kg.size(); ++c) {
        there.streams.gain_j_per_kg[c] =
            answer->streams.outlet_enthalpy_j_per_kg[c] -
            (inlet.empty() ? at->core_inlet_enthalpy_j_per_kg : inlet[c]);
    }
    return there;
}

// TM §17.12: a start for a core flow that the loop decides, or for valves that hold the
// temperature, is the solution with a simple core. Where a branch stands almost still a pascal
// turns it round, so that the simple core is made to answer as `real` does, if there is one, at the
// flow found, until that flow stays.
std::expected<LoopUnknowns, std::string> slow_start(const LoopNetwork& network,
                                                    const LoopMesh& mesh, SteadyCore core,
                                                    std::span<const std::size_t> at_rest,
                                                    const LoopConditions& conditions,
                                                    const CoreFunction* real) {
    SimpleLoop loop(network, mesh, core, conditions);
    const bool holds = conditions.unknown == SteadyUnknown::valve_opening;
    if (holds) {
        loop.conditions().unknown = SteadyUnknown::inlet_enthalpy;
    }
    std::expected<LoopUnknowns, std::string> x =
        whole_start(network, mesh, core, at_rest, loop.conditions(), loop.equations());
    if (!x) {
        return x;
    }
    constexpr int rounds = 8;
    constexpr double enough = 1.0e-3; // of the flow
    double step_s = 0.1;
    for (int round = 0; round < rounds; ++round) {
        if (std::expected<void, std::string> settled = loop.settle(*x, holds, step_s); !settled) {
            return std::unexpected(std::move(settled.error()));
        }
        const double flow = x->flow_kg_per_s[mesh.core_inlet];
        if (real == nullptr || std::abs(flow - core.flow_kg_per_s) < enough * flow) {
            break;
        }
        std::expected<SteadyCore, std::string> there =
            core_at(mesh, core, loop.equations(), *real, *x);
        if (!there) {
            return std::unexpected(std::move(there.error()));
        }
        core = std::move(*there);
        step_s = 10.0;
    }
    return x;
}

// The opening found, if it is one.
std::expected<void, std::string> settle_opening(LoopUnknowns& x) {
    if (x.holding_opening > 1.0) {
        return std::unexpected(std::format(
            "the heat of core and pumps would need the valves that hold the temperature open "
            "to {:.3f} of fully open",
            x.holding_opening));
    }
    if (!x.shell_temperature_k.empty()) { // the steam line stands at the hottest of them
        x.secondary_temperature_k = std::ranges::max(x.shell_temperature_k);
    }
    return {};
}

// A core whose flow, heat and pressure drop are those of `core`, which outlives it. The mean at the
// inlet being imposed, that at its outlet is known.
CoreFunction imposed_core(const SteadyCore& core) {
    return [&core](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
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
}

// What gives the core its flow (TM §17.8, §17.12).
enum class FlowDriver : std::uint8_t {
    coolant_pumps,
    buoyancy,
    low_flow // a pump beside the coolant pumps at rest, or valves that hold the temperature
};

FlowDriver flow_driver(const LoopMesh& mesh, const LoopConditions& conditions) {
    if (conditions.pumps.empty() ||
        std::ranges::contains(conditions.pumps, PumpDrive::core_flow, &PumpCondition::drive)) {
        return FlowDriver::coolant_pumps;
    }
    return conditions.unknown == SteadyUnknown::valve_opening || a_pump_turns(mesh, conditions)
               ? FlowDriver::low_flow
               : FlowDriver::buoyancy;
}

// The secondary sides at the solution `now`, into `loop`.
std::expected<void, std::string> add_steam_side(const LoopNetwork& network, const LoopIterate& now,
                                                SteadyLoop& loop) {
    std::vector<double> heat_w;
    heat_w.reserve(now.tube_heat.size());
    for (std::size_t shell = 0; shell < now.tube_heat.size(); ++shell) {
        heat_w.push_back(now.tube_heat[shell].at(now.x.shell_temperature_k[shell]));
    }
    std::expected<SteamSideResult, std::string> steam = steady_steam_side(
        network, now.x.secondary_temperature_k, now.x.shell_temperature_k, heat_w);
    if (!steam) {
        return std::unexpected(std::move(steam.error()));
    }
    loop.state.steam_side = steam->state;
    loop.steam_side = std::move(*steam);
    return {};
}

} // namespace

std::expected<SteadyLoop, std::string>
solve_steady_loop(const LoopNetwork& network, const SteadyCore& core,
                  std::span<const std::size_t> at_rest, const CoreFunction& answers,
                  double tolerance, const LoopUnknowns* before) {
    const std::expected<LoopMesh, std::string> mesh = make_loop_mesh(network, at_rest);
    if (!mesh) {
        return std::unexpected(mesh.error());
    }
    std::expected<LoopConditions, std::string> given =
        steady_conditions(network, *mesh, core, at_rest);
    if (!given) {
        return std::unexpected(given.error());
    }
    LoopConditions& conditions = *given;
    const FlowDriver driver = flow_driver(*mesh, conditions);
    const bool low_flow = driver == FlowDriver::low_flow;
    const bool holds = conditions.unknown == SteadyUnknown::valve_opening;
    // [OURS] Somewhat more than conduction does in still water between cells of a square metre,
    // 0.3 m apart: 2 W/K.
    constexpr double still_exchange_kg_per_s = 1.0e-3;
    conditions.still_exchange_kg_per_s = low_flow ? still_exchange_kg_per_s : 0.0;
    NTS_ASSERT(!mesh->has_planes() ||
                   (!core.streams.place.empty() &&
                    core.streams.flow_kg_per_s.size() == core.streams.place.size() &&
                    core.streams.gain_j_per_kg.size() == core.streams.place.size()),
               "sectors need the streams of the core");
    CoreDerivatives derivatives;
    derivatives.by_flow.outlet_flow_kg_per_s = 1.0;
    derivatives.by_enthalpy.streams.outlet_enthalpy_j_per_kg.assign(core.streams.place.size(), 1.0);

    const CoreFunction imposed = imposed_core(core);
    const NetworkEquations equations(network, *mesh, conditions,
                                     driver == FlowDriver::coolant_pumps ? imposed : answers);
    // Without coolant pumps the losses are a small part of the pressure scale, a pump's rise.
    const LoopTolerance wanted{.balances = tolerance,
                               .momentum =
                                   low_flow ? std::max(1.0e-3 * tolerance, 1.0e-12) : tolerance};
    constexpr std::array<double, 3> renewals{1.0, 0.1, 0.5}; // by the driver
    const double renew_above = renewals[static_cast<std::size_t>(driver)];
    std::expected<std::pair<std::size_t, LoopIterate>, std::string> solved =
        std::unexpected(std::string("not tried"));
    if (low_flow && before != nullptr) {
        solved = solve_from(equations, *before, derivatives, wanted, renew_above);
    }
    if (!solved) {
        std::expected<LoopUnknowns, std::string> start =
            low_flow || holds ? slow_start(network, *mesh, core, at_rest, conditions,
                                           low_flow ? &answers : nullptr)
                              : whole_start(network, *mesh, core, at_rest, conditions, equations);
        if (!start) {
            return std::unexpected(std::move(start.error()));
        }
        solved =
            solve_from(equations, std::move(*start), std::move(derivatives), wanted, renew_above);
    }
    if (!solved) {
        return std::unexpected(std::move(solved.error()));
    }
    LoopIterate* const now = &solved->second;
    if (holds) {
        if (const auto settled = settle_opening(now->x); !settled) {
            return std::unexpected(settled.error());
        }
    }
    SteadyLoop loop = steady_result(network, *mesh, *now, conditions, solved->first);
    if (holds) {
        loop.holding_opening = now->x.holding_opening;
    }
    if (!mesh->shells.empty()) {
        if (const auto added = add_steam_side(network, *now, loop); !added) {
            return std::unexpected(added.error());
        }
    }
    return loop;
}

} // namespace nts::plant
