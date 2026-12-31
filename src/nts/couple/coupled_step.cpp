// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/coupled_step.hpp"

#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/decay_heat.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/primary_loop.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_boron.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/boron_transport.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::couple {
namespace {

double sum_of(std::span<const double> values) {
    double sum = 0.0;
    for (const double value : values) {
        sum += value;
    }
    return sum;
}

const TransientOptions& options_of(const Problem& problem) {
    NTS_ASSERT(problem.input.transient.has_value(), "the problem has a transient");
    return *problem.input.transient;
}

// The imposed inlet with the boron of the steady state, which a boron search may have moved.
CoreBoundary steady_boundary(const Problem& problem, const ThermalHydraulicState& steady) {
    CoreBoundary boundary = imposed_core_boundary(problem);
    boundary.inlet_boron_ppm = steady.node_states.front().boron_ppm;
    boundary.stream_inlet_enthalpy_j_per_kg = steady.stream_inlet_enthalpy_j_per_kg;
    return boundary;
}

// Calls `visit` with the description of every stream of the core, the channels and then the bypass,
// and its state in `flow`, or its states in `start` and `end`.
template <typename Visit>
void for_each_pair(const CoreLayout& layout, const th::CoreFlowState& start,
                   const th::CoreFlowState& end, const Visit& visit) {
    for (std::size_t c = 0; c < layout.channels.size(); ++c) {
        visit(layout.channels[c], start.channels[c], end.channels[c]);
    }
    if (layout.bypass && start.bypass && end.bypass) {
        visit(*layout.bypass, *start.bypass, *end.bypass);
    }
}
template <typename Visit>
void for_each_stream(const CoreLayout& layout, const th::CoreFlowState& flow, const Visit& visit) {
    for_each_pair(layout, flow, flow,
                  [&visit](const th::ChannelDescription& channel, const th::ChannelTimeState& state,
                           const th::ChannelTimeState&) { visit(channel, state); });
}

} // namespace

void set_largest_temperatures(const ThermalHydraulicState& state, kinetics::ThermalLevel& level) {
    level.doppler_temperature_k = 0.0;
    level.fuel_centre_temperature_k = 0.0;
    for (std::size_t node = 0; node < state.node_states.size(); ++node) {
        if (std::isfinite(state.centreline_temperature_k[node])) {
            level.doppler_temperature_k = std::max(level.doppler_temperature_k,
                                                   state.node_states[node].doppler_temperature_k);
            level.fuel_centre_temperature_k =
                std::max(level.fuel_centre_temperature_k, state.centreline_temperature_k[node]);
        }
    }
}

ThermalFeedback::ThermalFeedback(const Problem& problem, const CoreLayout& layout,
                                 const ThermalHydraulicState& steady, std::vector<double> power_w,
                                 const Parallelism& parallelism, const plant::SteadyLoop* loop)
    : problem_(&problem), layout_(&layout), parallelism_(&parallelism),
      boundary_(steady_boundary(problem, steady)),
      start_(thermal_time_state(problem, layout, boundary_, steady)), committed_(steady),
      power_w_(std::move(power_w)), steady_power_w_(sum_of(power_w_)),
      coolant_start_j_(coolant_energy_j(layout, start_)), last_(steady) {
    if (options_of(problem).decay_heat) {
        NTS_ASSERT(problem.library.decay_heat.has_value(), "the library has decay-heat groups");
        decay_constant_ = problem.library.decay_heat->decay_constant;
    }
    const std::size_t groups = decay_constant_.size();
    decay_fraction_.assign(power_w_.size() * groups, 0.0);
    decay_j_.assign(power_w_.size() * groups, 0.0);
    if (groups > 0) {
        const ReactorDescription& reactor = problem.input.reactor;
        for (std::size_t node = 0; node < power_w_.size(); ++node) {
            if (layout.nodes[node].role != NodeRole::heated) {
                continue;
            }
            const BoundComposition& bound = problem.compositions[static_cast<std::size_t>(
                reactor.composition_map[reactor.node_positions[node]])];
            const std::vector<double> fraction = interpolate_quantity(
                problem.library.composition_sets[bound.set], Quantity::decay_heat_fraction,
                bound.composition, steady.node_states[node]);
            NTS_ASSERT(fraction.size() == groups, "a heated node has decay-heat fractions");
            std::ranges::copy(fraction,
                              decay_fraction_.begin() + static_cast<std::ptrdiff_t>(node * groups));
            set_equilibrium_decay_energy(fraction, decay_constant_, power_w_[node],
                                         std::span(decay_j_).subspan(node * groups, groups));
        }
    }
    level_.thermal_power_w = steady_power_w_;
    level_.coolant_heat_w = steady.node_power_w;
    level_.coolant_outflow_w = steady.coolant_heat_w;
    set_largest_temperatures(steady, level_);
    if (loop != nullptr) {
        NTS_ASSERT(problem.input.loop_network.has_value(), "a loop has a network");
        loop_.emplace(*problem.input.loop_network, *loop, boundary_, layout.streams,
                      problem.input.control_signals.pumps_at_rest, layout.channels.size());
        if (problem.input.control_signals.schedules.charged_boron_ppm) {
            const double ppm = boundary_.inlet_boron_ppm;
            loop_->carry_boron(ppm);
            boron_ = CoreBoronState{.mean_inlet_ppm = ppm,
                                    .inlet_ppm = std::vector<double>(layout.streams.size(), ppm),
                                    .cell_ppm = {}};
            for_each_stream(layout, start_.flow,
                            [&](const th::ChannelDescription& channel, const auto&) {
                                boron_->cell_ppm.emplace_back(channel.cell_heights_m.size(), ppm);
                            });
            boron_mass_kg_ = boron_mass_kg(start_.flow, *boron_, *loop_);
        }
        set_loop_level(*loop_);
    }
}

std::expected<void, std::string> ThermalFeedback::advance_boron(const ThermalStep& step,
                                                                double step_s) {
    NTS_ASSERT(boron_ && loop_, "boron moves with the water of a loop");
    plant::CoreBoron answers;
    std::size_t stream = 0;
    for_each_pair(*layout_, start_.flow, step.end.flow,
                  [&](const th::ChannelDescription& channel, const th::ChannelTimeState& start,
                      const th::ChannelTimeState& end) {
                      const th::ChannelBoronAnswer answer =
                          th::boron_answer(channel, start, end, boron_->cell_ppm[stream++], step_s);
                      answers.held_ppm.push_back(answer.held_ppm);
                      answers.passes.push_back(answer.passes);
                  });
    const std::expected<const plant::LoopBoron*, std::string> loop =
        loop_->advance_boron(answers, step_s);
    if (!loop) {
        return std::unexpected(loop.error());
    }
    CoreBoronState end{.mean_inlet_ppm = (*loop)->core_inlet_ppm,
                       .inlet_ppm = (*loop)->stream_inlet_ppm,
                       .cell_ppm = {}};
    stream = 0;
    for_each_pair(*layout_, start_.flow, step.end.flow,
                  [&](const th::ChannelDescription& channel, const th::ChannelTimeState& start,
                      const th::ChannelTimeState& after) {
                      end.cell_ppm.push_back(th::advance_boron(channel, start, after,
                                                               boron_->cell_ppm[stream],
                                                               end.inlet_ppm[stream], step_s));
                      ++stream;
                  });
    last_boron_ = std::move(end);
    return {};
}

double ThermalFeedback::boron_mass_kg(const th::CoreFlowState& core, const CoreBoronState& boron,
                                      const LoopInTime& loop) const {
    double mass = loop.boron_held_kg();
    std::size_t stream = 0;
    for_each_stream(*layout_, core,
                    [&](const th::ChannelDescription& channel, const th::ChannelTimeState& state) {
                        mass += th::boron_mass_kg(channel, state, boron.cell_ppm[stream++]);
                    });
    return mass;
}

void ThermalFeedback::set_loop_level(const LoopInTime& loop) {
    kinetics::LoopLevel level = loop.level();
    if (level.boron) {
        double water = 0.0;
        double mass = 0.0;
        std::size_t stream = 0;
        for_each_stream(
            *layout_, start_.flow,
            [&](const th::ChannelDescription& channel, const th::ChannelTimeState& state) {
                water += th::water_mass_kg(channel, state);
                mass += th::boron_mass_kg(channel, state, boron_->cell_ppm[stream++]);
            });
        level.boron->core_ppm = mass / (th::ppm_mass_fraction * water);
        level.boron->mass_kg = boron_mass_kg_;
        level.boron->defect = boron_defect_;
    }
    if (!layout_->bypass_walls.empty()) {
        level.metal_energy_j = level.metal_energy_j.value_or(0.0) + bypass_metal_j_;
    }
    level_.loop = std::move(level);
}

void ThermalFeedback::start_step(const kinetics::PlantKnobs& knobs) {
    if (loop_) {
        loop_->start_step(knobs);
    }
}

std::optional<kinetics::PlantHeatBalance> ThermalFeedback::plant_heat_balance(double step_s,
                                                                              double theta) const {
    if (!loop_) {
        return std::nullopt;
    }
    // The heat of the step is linear in the powers at its end.
    Decay decay;
    const double without_w =
        sum_of(mean_powers(std::vector<double>(power_w_.size(), 0.0), step_s, theta, decay));
    const double at_start_w = sum_of(mean_powers(power_w_, step_s, theta, decay));
    const double share = (at_start_w - without_w) / sum_of(power_w_);
    return kinetics::PlantHeatBalance{.end_power_w = (loop_->heat_wanted_w() - without_w) / share,
                                      .heating_k_per_w =
                                          share * step_s / loop_->heat_capacity_j_per_k(step_s)};
}

std::vector<double> ThermalFeedback::mean_powers(std::span<const double> power_w, double step_s,
                                                 double theta, Decay& decay) const {
    const std::size_t groups = decay_constant_.size();
    std::vector<double> mean_w(power_w.size());
    decay = {.energy_j = decay_j_, .change_j = 0.0, .fission_j = 0.0};
    const DecayHeatStep decay_step(decay_constant_, step_s);
    for (std::size_t node = 0; node < mean_w.size(); ++node) {
        // TM Eq. (18.1) with the θ of the step: the fission power goes linearly from a start value
        // to its end so that its mean is (1 − θ) P_start + θ P_end.
        const double start_w =
            (2.0 * (1.0 - theta) * power_w_[node]) + (((2.0 * theta) - 1.0) * power_w[node]);
        const double fission_w = 0.5 * (start_w + power_w[node]);
        mean_w[node] = decay_step.advance(std::span(decay_fraction_).subspan(node * groups, groups),
                                          start_w, power_w[node],
                                          std::span(decay.energy_j).subspan(node * groups, groups));
        decay.change_j += (fission_w - mean_w[node]) * step_s;
        decay.fission_j += fission_w * step_s;
    }
    return mean_w;
}

std::expected<ThermalStep, std::string>
ThermalFeedback::advance(std::span<const double> power_w, double step_s, double theta,
                         bool advance_coolant, double loop_tolerance, Decay& decay) {
    const std::vector<double> mean_w = mean_powers(power_w, step_s, theta, decay);
    std::expected<ThermalStep, ThermalHydraulicFailure> step = advance_thermal_hydraulics(
        *problem_, *layout_, boundary_, start_, last_, mean_w, step_s, advance_coolant,
        *parallelism_,
        loop_ && advance_coolant
            ? CoreClosure([this, step_s, loop_tolerance](const CoreSolve& solve) {
                  return loop_->advance(solve, step_s, loop_tolerance);
              })
            : CoreClosure{});
    if (!step) {
        return std::unexpected(std::move(step.error().message));
    }
    if (boron_) {
        if (advance_coolant) {
            if (std::expected<void, std::string> moved = advance_boron(*step, step_s); !moved) {
                return std::unexpected(std::move(moved.error()));
            }
        }
        const std::optional<CoreBoronState>& now = last_boron_ ? last_boron_ : boron_;
        NTS_ASSERT(now.has_value(), "the core has its boron");
        set_boron(*layout_, *now, step->state.node_states);
    }
    return std::move(*step);
}

std::expected<std::span<const NodeState>, std::string>
ThermalFeedback::propose(std::span<const double> power_w, double step_s, double theta) {
    Decay decay;
    // The powers of a pass are only as good as the tolerance of the passes; so may the loop be.
    const double loop_tolerance = std::clamp(1.0e-2 * options_of(*problem_).coupled_tolerance,
                                             plant::loop_step_tolerance, 1.0e-6);
    std::expected<ThermalStep, std::string> step =
        advance(power_w, step_s, theta,
                options_of(*problem_).coupling_sequence == CouplingSequence::converged,
                loop_tolerance, decay);
    if (!step) {
        return std::unexpected(std::move(step.error()));
    }
    last_ = std::move(step->state);
    return std::span<const NodeState>(last_.node_states);
}

std::expected<void, std::string> ThermalFeedback::finish(std::span<const double> power_w,
                                                         double step_s, double theta) {
    Decay decay;
    std::expected<ThermalStep, std::string> step =
        advance(power_w, step_s, theta, true, plant::loop_step_tolerance, decay);
    if (!step) {
        return std::unexpected(std::move(step.error()));
    }
    const double coolant_before_j = level_.coolant_energy_j;
    level_.coolant_heat_w = step->heat_to_coolant_w;
    level_.coolant_outflow_w = step->outflow_w;
    level_.fuel_energy_j += step->fuel_energy_change_j;
    level_.coolant_energy_j = coolant_energy_j(*layout_, step->end) - coolant_start_j_;
    level_.decay_energy_j += decay.change_j;
    double compression_j = 0.0; // V dp of the coolant
    if (loop_) {
        if (boron_ && last_boron_) {
            const double before_kg = boron_mass_kg_;
            const double received_kg = loop_->boron_received_kg(step_s);
            boron_mass_kg_ = boron_mass_kg(step->end.flow, *last_boron_, *loop_);
            const double largest_kg = std::max(boron_mass_kg_, before_kg);
            boron_defect_ =
                largest_kg > 0.0 ? (boron_mass_kg_ - before_kg - received_kg) / largest_kg : 0.0;
        }
        loop_->commit();
        bypass_metal_j_ += step->metal_energy_change_j;
        compression_j = coolant_volume_m3(*layout_) *
                        (loop_->boundary().system_pressure_pa - boundary_.system_pressure_pa);
        boundary_ = loop_->boundary();
    }
    level_.energy_defect = (decay.fission_j + compression_j - (step->outflow_w * step_s) -
                            step->fuel_energy_change_j - step->metal_energy_change_j -
                            (level_.coolant_energy_j - coolant_before_j) - decay.change_j) /
                           (steady_power_w_ * step_s);
    level_.thermal_power_w = 0.0;
    const std::size_t groups = decay_constant_.size();
    for (std::size_t node = 0; node < power_w.size(); ++node) {
        level_.thermal_power_w += thermal_power_w(
            std::span(decay_fraction_).subspan(node * groups, groups), decay_constant_,
            std::span(decay.energy_j).subspan(node * groups, groups), power_w[node]);
    }
    set_largest_temperatures(step->state, level_);
    start_ = std::move(step->end);
    if (boron_) {
        boron_ = std::move(last_boron_);
        last_boron_.reset();
    }
    if (loop_) {
        set_loop_level(*loop_);
    }
    committed_ = std::move(step->state);
    last_ = committed_;
    power_w_.assign(power_w.begin(), power_w.end());
    decay_j_ = std::move(decay.energy_j);
    return {};
}

void ThermalFeedback::reject() {
    last_ = committed_;
    last_boron_.reset();
    if (loop_) {
        loop_->reject();
    }
}

} // namespace nts::couple
