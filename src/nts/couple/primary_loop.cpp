// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/primary_loop.hpp"

#include "nts/common/invariant.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurized_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace nts::couple {
namespace {

plant::LoopMesh mesh_of(const plant::LoopNetwork& network) {
    std::expected<plant::LoopMesh, std::string> mesh = plant::make_loop_mesh(network);
    NTS_ASSERT(mesh.has_value(), "a network whose steady loop was solved has cells");
    return std::move(*mesh);
}

// TM (17.11): the water of the channels and the bypass, mixed.
plant::CoreAnswer answer_of(const th::CoreFlowStep& step) {
    double flow = 0.0;
    double enthalpy_w = 0.0;
    plant::CoreAnswer::Streams streams;
    const auto add = [&](const th::ChannelSolution& channel, const th::ChannelTimeState& end) {
        flow += end.edge_mass_flow_kg_per_s.back();
        enthalpy_w += end.edge_mass_flow_kg_per_s.back() * channel.edge_enthalpy_j_per_kg.back();
        streams.inlet_flow_kg_per_s.push_back(end.edge_mass_flow_kg_per_s.front());
        streams.outlet_flow_kg_per_s.push_back(end.edge_mass_flow_kg_per_s.back());
        streams.outlet_enthalpy_j_per_kg.push_back(channel.edge_enthalpy_j_per_kg.back());
    };
    for (std::size_t c = 0; c < step.flow.channels.size(); ++c) {
        add(step.flow.channels[c], step.end.channels[c]);
    }
    if (step.flow.bypass && step.end.bypass) {
        add(*step.flow.bypass, *step.end.bypass);
    }
    return plant::CoreAnswer{.outlet_flow_kg_per_s = flow,
                             .outlet_enthalpy_j_per_kg = enthalpy_w / flow,
                             .pressure_drop_pa = step.flow.core_pressure_drop_pa,
                             .streams = std::move(streams)};
}

// The same of the steady core, as the steady loop takes it.
plant::SteadyCore::Streams streams_of(const CoreLayout& layout,
                                      const th::FlowDistributionSolution& flow) {
    plant::SteadyCore::Streams streams{
        .place = layout.streams, .flow_kg_per_s = flow.mass_flow_kg_per_s, .gain_j_per_kg = {}};
    const auto add_gain = [&streams](const th::ChannelSolution& channel) {
        streams.gain_j_per_kg.push_back(channel.edge_enthalpy_j_per_kg.back() -
                                        channel.edge_enthalpy_j_per_kg.front());
    };
    for (const th::ChannelSolution& channel : flow.channels) {
        add_gain(channel);
    }
    if (flow.bypass) {
        streams.flow_kg_per_s.push_back(flow.bypass_mass_flow_kg_per_s);
        add_gain(*flow.bypass);
    }
    return streams;
}

} // namespace

bool loop_shapes_inlet(const Problem& problem) {
    if (!problem.input.loop_network) {
        return false;
    }
    const plant::LoopNetwork& network = *problem.input.loop_network;
    return std::ranges::any_of(network.connections, [&network](const plant::Connection& c) {
        const auto* plenum = std::get_if<plant::Plenum>(&network.components[c.from.component].data);
        return plenum != nullptr && plenum->sectors &&
               std::holds_alternative<plant::Core>(network.components[c.to.component].data);
    });
}

std::expected<plant::SteadyLoop, ThermalHydraulicFailure>
initialize_loop(const Problem& problem, const CoreLayout& layout,
                const ThermalHydraulicState& thermal) {
    NTS_ASSERT(problem.input.loop_network.has_value(), "the problem has a loop network");
    const CoreBoundary boundary = imposed_core_boundary(problem);
    std::expected<plant::SteadyLoop, std::string> loop = plant::solve_steady_loop(
        *problem.input.loop_network,
        plant::SteadyCore{.system_pressure_pa = boundary.system_pressure_pa,
                          .inlet_enthalpy_j_per_kg = boundary.inlet_enthalpy_j_per_kg,
                          .flow_kg_per_s = boundary.core_flow_kg_per_s,
                          .heat_w = thermal.coolant_heat_w,
                          .pressure_drop_pa = thermal.flow.core_pressure_drop_pa,
                          .streams = streams_of(layout, thermal.flow)},
        problem.input.control_signals.pumps_at_rest, plant::CoreFunction{},
        plant::network_tolerance);
    if (const plant::Pressurizer* vessel = plant::pressurizer_of(*problem.input.loop_network);
        loop && vessel != nullptr) {
        const std::optional<KnobTable>& by_hand =
            problem.input.control_signals.schedules.pressurizer_heaters;
        const plant::PressurizerKnobs devices{
            .heaters =
                by_hand.transform([](const KnobTable& table) { return table.value.front(); }),
            .spray = 0.0,
            .relief_valves = 0.0};
        std::expected<plant::PressurizerState, std::string> state =
            plant::steady_pressurizer(*vessel, boundary.system_pressure_pa, devices);
        if (state) {
            loop->pressurizer = *state;
        } else {
            loop = std::unexpected("pressurizer: " + state.error());
        }
    }
    return loop.transform_error([](const std::string& message) {
        return ThermalHydraulicFailure{.message = std::format("primary loop: {}", message)};
    });
}

LoopInTime::LoopInTime(const plant::LoopNetwork& network, const plant::SteadyLoop& steady,
                       const CoreBoundary& boundary, std::vector<plant::PlaneVector> streams,
                       std::size_t channels)
    : network_(&network), mesh_(mesh_of(network)), streams_(std::move(streams)),
      channels_(channels), steady_heat_load_w_(steady.heat_load_w),
      steady_core_flow_kg_per_s_(boundary.core_flow_kg_per_s),
      steady_pressure_pa_(boundary.system_pressure_pa),
      steady_energy_j_(plant::loop_energy_j(mesh_, steady.state)),
      steady_mass_kg_(plant::loop_mass_kg(mesh_, steady.state)), committed_(steady.state),
      committed_vessel_(steady.pressurizer), boundary_(boundary) {
    level_.heat_load_w = steady.heat_load_w;
    level_.pump_power_w = steady.pump_power_w;
    level_.core_flow_kg_per_s = boundary.core_flow_kg_per_s;
    level_.inlet_enthalpy_j_per_kg = boundary.inlet_enthalpy_j_per_kg;
    level_.outlet_enthalpy_j_per_kg = steady.state.x.enthalpy_j_per_kg[mesh_.core];
    level_.system_pressure_pa = boundary.system_pressure_pa;
    level_.relative_pump_speed = steady.state.x.relative_speed;
    for (const plant::LoopPump& pump : mesh_.pumps) {
        level_.pump_flow_kg_per_s.push_back(steady.state.x.flow_kg_per_s[pump.junction]);
    }
    steady_speed_ = steady.state.x.relative_speed;
    level_.secondary_temperature_k = steady.secondary_temperature_k;
    set_channel_inlets();
    set_steam_level(steady.steam);
    if (committed_vessel_) {
        spray_reference_kg_per_s_ = plant::spray_reference_flow(network, mesh_, steady.state.x);
        // The heaters make up for the heat loss.
        set_pressurizer_level(committed_vessel_->heat_loss_w,
                              {.end = *committed_vessel_,
                               .water_volume_m3 = plant::pressurizer_of(network)->water_volume_m3},
                              0.0);
    }
    if (!mesh_.walls.empty()) {
        level_.metal_energy_j = 0.0;
    }
}

void LoopInTime::set_steam_level(const plant::LoopSteam& steam) {
    level_.steam_cells = static_cast<std::int64_t>(steam.cells);
    level_.steam_quality = steam.quality;
    level_.steam_component = steam.component.transform(
        [&](std::size_t component) { return network_->components[component].name; });
}

void LoopInTime::set_channel_inlets() {
    const std::vector<double>& inlet = boundary_.stream_inlet_enthalpy_j_per_kg;
    if (!inlet.empty()) {
        // The bypass, at the centre, is no channel.
        const auto [lowest, highest] = std::ranges::minmax(std::span(inlet).first(channels_));
        level_.lowest_inlet_enthalpy_j_per_kg = lowest;
        level_.highest_inlet_enthalpy_j_per_kg = highest;
    }
}

void LoopInTime::set_pressurizer_level(double heater_w, const plant::PressurizerTrial& trial,
                                       double spray_kg_per_s) {
    const plant::PressurizerState& end = trial.end;
    level_.pressurizer = kinetics::PressurizerLevel{
        .water_volume_m3 = trial.water_volume_m3,
        .water_mass_kg = end.water_mass_kg,
        .steam_mass_kg = end.steam_mass_kg,
        .water_enthalpy_j_per_kg = end.water_enthalpy_j_per_kg,
        .steam_enthalpy_j_per_kg = end.steam_enthalpy_j_per_kg,
        .heater_power_w = heater_w,
        .spray_flow_kg_per_s = spray_kg_per_s,
        .relief_flow_kg_per_s = trial.relief_kg_per_s,
        .safety_flow_kg_per_s = trial.safety_kg_per_s,
        .volume_defect = trial.excess,
        .relief_tank = end.relief_tank.transform([](const plant::ReliefTankState& tank) {
            return kinetics::PressurizerLevel::ReliefTank{.temperature_k = tank.temperature_k,
                                                          .pressure_pa = tank.pressure_pa,
                                                          .broken = tank.broken};
        })};
}

void LoopInTime::forget_step() {
    // A step taken again starts from the same derivatives as the first time.
    memory_ = {.loop = {.x = std::nullopt, .derivatives = committed_derivatives_},
               .pressure_pa = std::nullopt,
               .held_back_kg_per_pa = committed_held_back_};
    last_.reset();
    last_vessel_.reset();
    iterations_ = 0;
    core_solves_ = 0;
}

std::vector<plant::PumpCondition>
LoopInTime::pump_conditions(const kinetics::PlantKnobs& knobs) const {
    std::vector<plant::PumpCondition> pumps = plant::pumps_for_core_flow(mesh_);
    const double running = std::ranges::max(steady_speed_); // of every pump not at rest
    for (std::size_t pump = 0; pump < pumps.size(); ++pump) {
        if (knobs.flow_fraction && steady_speed_[pump] > 0.0) {
            continue;
        }
        pumps[pump] = {.drive = plant::PumpDrive::imposed, .relative_speed = steady_speed_[pump]};
        const auto knob = std::ranges::find(knobs.pumps, mesh_.pumps[pump].component,
                                            &kinetics::PlantKnobs::PumpKnob::component);
        if (knob != knobs.pumps.end() && knob->tripped) {
            pumps[pump] = {.drive = plant::PumpDrive::coasting,
                           .relative_speed = committed_.x.relative_speed[pump]};
        } else if (knob != knobs.pumps.end()) {
            pumps[pump].relative_speed = running * knob->speed_fraction;
        }
    }
    return pumps;
}

void LoopInTime::start_step(const kinetics::PlantKnobs& knobs) {
    forget_step();
    knobs_ = plant::LoopKnobs{
        .system_pressure_pa = steady_pressure_pa_ + knobs.pressure_change_pa,
        .heat_load_w = steady_heat_load_w_ * knobs.heat_load_fraction,
        .core_flow_kg_per_s = steady_core_flow_kg_per_s_ * knobs.flow_fraction.value_or(1.0),
        .pumps = pump_conditions(knobs),
        .core_streams = streams_,
        .spray = {.leg_kg_per_s = 0.0, .reference_flow_kg_per_s = spray_reference_kg_per_s_}};
    devices_ = {
        .heaters = knobs.heaters, .spray = knobs.spray, .relief_valves = knobs.relief_valves};
}

std::expected<CoreBoundary, std::string> LoopInTime::advance(const CoreSolve& solve, double step_s,
                                                             double tolerance) {
    const auto boundary_at = [this](double pressure, double flow, double enthalpy,
                                    std::span<const double> stream_enthalpy) {
        return CoreBoundary{
            .system_pressure_pa = pressure,
            .core_flow_kg_per_s = flow,
            .inlet_enthalpy_j_per_kg = enthalpy,
            .stream_inlet_enthalpy_j_per_kg = {stream_enthalpy.begin(), stream_enthalpy.end()},
            .inlet_boron_ppm = boundary_.inlet_boron_ppm};
    };
    const plant::CoreFunction core =
        [&](const plant::CoreInlet& inlet) -> std::expected<plant::CoreAnswer, std::string> {
        return solve(boundary_at(inlet.system_pressure_pa, inlet.flow_kg_per_s,
                                 inlet.enthalpy_j_per_kg, inlet.stream_enthalpy_j_per_kg))
            .transform([](const th::CoreFlowStep* step) { return answer_of(*step); });
    };
    std::expected<plant::LoopStep, std::string> step;
    if (committed_vessel_) {
        step = plant::advance_pressurized_loop(*network_, mesh_, committed_, *committed_vessel_,
                                               knobs_, devices_, step_s, core, memory_, tolerance)
                   .transform([this](plant::PressurizedStep&& taken) {
                       last_vessel_ = taken.vessel;
                       return std::move(taken.loop);
                   });
    } else {
        step = plant::advance_loop(*network_, mesh_, committed_, knobs_, step_s, core, memory_.loop,
                                   tolerance);
    }
    if (!step) {
        return std::unexpected(std::format("primary loop: {}", step.error()));
    }
    iterations_ += step->iterations;
    core_solves_ += step->core_solves;
    last_ = std::move(*step);
    return boundary_at(last_->end.system_pressure_pa, last_->core_inlet_flow_kg_per_s,
                       last_->core_inlet_enthalpy_j_per_kg, last_->core_stream_inlet_j_per_kg);
}

void LoopInTime::commit() {
    NTS_ASSERT(last_.has_value(), "a step of the loop is taken before it is committed");
    plant::LoopStep& step = *last_;
    const std::optional<double> metal_before = level_.metal_energy_j;
    level_ = kinetics::LoopLevel{
        .heat_load_w = step.heat_load_w,
        .pump_power_w = step.pump_power_w,
        .core_flow_kg_per_s = step.core_inlet_flow_kg_per_s,
        .inlet_enthalpy_j_per_kg = step.core_inlet_enthalpy_j_per_kg,
        .outlet_enthalpy_j_per_kg = step.core.outlet_enthalpy_j_per_kg,
        .system_pressure_pa = step.end.system_pressure_pa,
        .secondary_temperature_k = step.end.x.secondary_temperature_k,
        .surge_flow_kg_per_s = step.surge_flow_kg_per_s,
        .loop_energy_j = plant::loop_energy_j(mesh_, step.end) - steady_energy_j_,
        .loop_mass_kg = plant::loop_mass_kg(mesh_, step.end) - steady_mass_kg_,
        .mass_defect = step.mass_defect,
        .energy_defect = step.energy_defect,
        .relative_pump_speed = step.end.x.relative_speed,
        .pump_flow_kg_per_s = step.pump_flow_kg_per_s,
        .residual = step.residuals.largest(),
        .iterations = static_cast<std::int64_t>(iterations_),
        .core_solves = static_cast<std::int64_t>(core_solves_)};
    boundary_ = CoreBoundary{.system_pressure_pa = step.end.system_pressure_pa,
                             .core_flow_kg_per_s = step.core_inlet_flow_kg_per_s,
                             .inlet_enthalpy_j_per_kg = step.core_inlet_enthalpy_j_per_kg,
                             .stream_inlet_enthalpy_j_per_kg = step.core_stream_inlet_j_per_kg,
                             .inlet_boron_ppm = boundary_.inlet_boron_ppm};
    set_channel_inlets();
    set_steam_level(step.steam);
    if (metal_before) {
        level_.metal_energy_j = *metal_before + step.metal_energy_change_j;
    }
    if (const std::optional<plant::PressurizerTrial> vessel = last_vessel_; vessel) {
        set_pressurizer_level(vessel->heater_w, *vessel, step.spray_flow_kg_per_s);
        committed_vessel_ = vessel->end;
        committed_held_back_ = memory_.held_back_kg_per_pa;
    }
    committed_ = std::move(step.end);
    committed_derivatives_ = memory_.loop.derivatives;
    forget_step();
}

double LoopInTime::heat_wanted_w() const {
    return knobs_.heat_load_w - level_.pump_power_w;
}

double LoopInTime::heat_capacity_j_per_k(double step_s) const {
    return plant::loop_heat_capacity_j_per_k(mesh_, committed_, step_s);
}

void LoopInTime::reject() {
    forget_step();
}

} // namespace nts::couple
