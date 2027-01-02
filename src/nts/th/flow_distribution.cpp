// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/flow_distribution.hpp"

#include "nts/common/parallel.hpp"
#include "nts/th/coolant_channel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

ChannelError invalid_input(std::string message) {
    return ChannelError{.kind = ChannelErrorKind::invalid_input, .message = std::move(message)};
}

bool is_finite_positive(double x) {
    return std::isfinite(x) && x > 0.0;
}

std::optional<ChannelError> validate(const CoreChannels& core,
                                     const FlowDistributionOptions& options) {
    if (core.channels.empty()) {
        return invalid_input("at least one channel is required");
    }
    if (core.heat.size() != core.channels.size()) {
        return invalid_input(
            std::format("{} heat entries for {} channels", core.heat.size(), core.channels.size()));
    }
    for (std::size_t i = 0; i < core.channels.size(); ++i) {
        const double area_m2 = core.channels[i].geometry.flow_area_m2;
        if (!is_finite_positive(area_m2)) {
            return invalid_input(
                std::format("channel {}: flow area must be finite and positive", i));
        }
    }
    const std::size_t inlets = core.stream_inlet_enthalpy_j_per_kg.size();
    if (inlets != 0 && inlets != core.channels.size() + (core.bypass ? 1U : 0U)) {
        return invalid_input(std::format("{} inlet enthalpies for {} channels{}", inlets,
                                         core.channels.size(),
                                         core.bypass ? " and the bypass" : ""));
    }
    const double fraction = core.bypass_fraction;
    if (!std::isfinite(fraction) || fraction < 0.0 || fraction >= 1.0) {
        return invalid_input(std::format("bypass fraction {} is not in [0, 1)", fraction));
    }
    if (fraction > 0.0 && !core.bypass) {
        return invalid_input("a bypass fraction above zero needs a bypass channel");
    }
    if (!is_finite_positive(core.core_mass_flow_kg_per_s)) {
        return invalid_input(std::format("core mass flow {} kg/s must be finite and positive",
                                         core.core_mass_flow_kg_per_s));
    }
    if (!is_finite_positive(options.flow_tolerance)) {
        return invalid_input("flow tolerance must be finite and positive");
    }
    if (options.max_iterations < 1) {
        return invalid_input("max iterations must be at least 1");
    }
    if (!is_finite_positive(options.derivative_step)) {
        return invalid_input("derivative step must be finite and positive");
    }
    return std::nullopt;
}

// Prefixes the message with the channel label; the kind is unchanged.
ChannelError with_label(const ChannelError& error, const std::string& label) {
    return ChannelError{.kind = error.kind, .message = std::format("{}: {}", label, error.message)};
}

// One core channel at one inlet flow, by its index: steady, or over a time step.
using ChannelSolver =
    std::function<std::expected<ChannelSolution, ChannelError>(std::size_t, double)>;

ChannelSolver steady_solver(const CoreChannels& core, const ChannelOptions& options) {
    return [&core, &options](std::size_t index, double mass_flow_kg_per_s) {
        const ChannelBoundary boundary{
            .inlet_enthalpy_j_per_kg = core.channel_inlet_j_per_kg(index),
            .outlet_pressure_pa = core.outlet_pressure_pa,
            .mass_flow_kg_per_s = mass_flow_kg_per_s,
        };
        return solve_channel(core.channels[index], core.heat[index], boundary, options)
            .transform_error([index](const ChannelError& error) {
                return with_label(error, std::format("channel {}", index));
            });
    };
}

// Every core channel at its own mass flow. Each result is stored at its channel's index, so the
// error returned is the first in index order whichever thread met one first.
std::expected<std::vector<ChannelSolution>, ChannelError>
solve_core_channels(const ChannelSolver& solve, const std::vector<double>& mass_flows_kg_per_s,
                    const Parallelism& parallelism) {
    const std::size_t count = mass_flows_kg_per_s.size();
    std::vector<std::expected<ChannelSolution, ChannelError>> solved(count);
    for_each_range(parallelism, count, channel_block_size, [&](BlockRange range) {
        for (std::size_t i = range.begin; i < range.end; ++i) {
            solved[i] = solve(i, mass_flows_kg_per_s[i]);
        }
    });
    std::vector<ChannelSolution> solutions;
    solutions.reserve(count);
    for (std::expected<ChannelSolution, ChannelError>& channel : solved) {
        if (!channel) {
            return std::unexpected(std::move(channel.error()));
        }
        solutions.push_back(std::move(*channel));
    }
    return solutions;
}

// Δp_i(W_i (1 + δ)) of every core channel, stored at its index.
std::vector<std::expected<double, ChannelError>>
perturbed_pressure_drops(const ChannelSolver& solve, const FlowDistributionOptions& options,
                         const std::vector<double>& mass_flows_kg_per_s,
                         const Parallelism& parallelism) {
    const std::size_t count = mass_flows_kg_per_s.size();
    std::vector<std::expected<double, ChannelError>> drops_pa(count);
    for_each_range(parallelism, count, channel_block_size, [&](BlockRange range) {
        for (std::size_t i = range.begin; i < range.end; ++i) {
            const double flow_kg_per_s = mass_flows_kg_per_s[i] * (1.0 + options.derivative_step);
            drops_pa[i] = solve(i, flow_kg_per_s).transform([](const ChannelSolution& solution) {
                return solution.pressure_drop_pa;
            });
        }
    });
    return drops_pa;
}

// max_i |Δp_i − Δp_c| / |Δp_c| over the core channel solutions.
double pressure_drop_spread(const std::vector<ChannelSolution>& solutions,
                            double core_pressure_drop_pa) {
    double spread = 0.0;
    for (const ChannelSolution& solution : solutions) {
        const double relative = std::abs(solution.pressure_drop_pa - core_pressure_drop_pa) /
                                std::abs(core_pressure_drop_pa);
        spread = std::max(spread, relative);
    }
    return spread;
}

// W_i = W A_i / ΣA: the area-weighted split of the core flow W, the initial flows of the
// equal-pressure-drop iteration and the whole of the uniform option.
std::vector<double> area_weighted_flows(const CoreChannels& core, double flow_kg_per_s) {
    double area_sum_m2 = 0.0;
    for (const ChannelDescription& channel : core.channels) {
        area_sum_m2 += channel.geometry.flow_area_m2;
    }
    std::vector<double> flows;
    flows.reserve(core.channels.size());
    for (const ChannelDescription& channel : core.channels) {
        flows.push_back(flow_kg_per_s * (channel.geometry.flow_area_m2 / area_sum_m2));
    }
    return flows;
}

// Δp_c = Σ W_i Δp_i / Σ W_i, the flow-weighted mean of the channel pressure drops.
double flow_weighted_pressure_drop(const std::vector<double>& mass_flows_kg_per_s,
                                   const std::vector<ChannelSolution>& solutions) {
    double weighted_sum_pa_kg_per_s = 0.0;
    double flow_sum_kg_per_s = 0.0;
    for (std::size_t i = 0; i < solutions.size(); ++i) {
        weighted_sum_pa_kg_per_s += mass_flows_kg_per_s[i] * solutions[i].pressure_drop_pa;
        flow_sum_kg_per_s += mass_flows_kg_per_s[i];
    }
    return weighted_sum_pa_kg_per_s / flow_sum_kg_per_s;
}

// Uniform inlet flow: W_i ∝ A_i, one solve per channel, no iteration.
std::expected<FlowDistributionSolution, ChannelError>
distribute_uniform(const ChannelSolver& solve, std::vector<double> flows,
                   const Parallelism& parallelism) {
    auto solved = solve_core_channels(solve, flows, parallelism);
    if (!solved) {
        return std::unexpected(std::move(solved.error()));
    }
    FlowDistributionSolution result;
    result.core_pressure_drop_pa = flow_weighted_pressure_drop(flows, *solved);
    result.pressure_drop_spread = pressure_drop_spread(*solved, result.core_pressure_drop_pa);
    result.mass_flow_kg_per_s = std::move(flows);
    result.channels = std::move(*solved);
    return result;
}

// Equal pressure drop (TM Eq. (15.15)): Newton on Δp_i(W_i) = Δp_c and Σ W_i = W_core, with the
// derivatives dΔp_i/dW_i by forward differences. On entry `flows` are the initial flows; the
// channel solutions are always those at `flows`.
std::expected<FlowDistributionSolution, ChannelError>
distribute_equal_pressure_drop(const ChannelSolver& solve, const FlowDistributionOptions& options,
                               double core_flow_kg_per_s, std::vector<double> flows,
                               const Parallelism& parallelism) {
    const std::size_t count = flows.size();
    auto initial = solve_core_channels(solve, flows, parallelism);
    if (!initial) {
        return std::unexpected(std::move(initial.error()));
    }
    std::vector<ChannelSolution> solutions = std::move(*initial);
    double core_pressure_drop_pa = flow_weighted_pressure_drop(flows, solutions);

    int iterations = 0;
    double last_relative_change = std::numeric_limits<double>::infinity();
    // In slow flow the losses are so small that the round-off of the pressures decides the flows
    // before they meet the tolerance: some units in the last place of 10 MPa.
    constexpr double round_off_pa = 1.0e-8;
    for (;;) {
        ++iterations;

        std::vector<std::expected<double, ChannelError>> perturbed_pa =
            perturbed_pressure_drops(solve, options, flows, parallelism);
        // d_i = [Δp_i(W_i (1 + δ)) − Δp_i(W_i)] / (δ W_i) and r_i = Δp_i − Δp_c.
        std::vector<double> derivative_pa_s_per_kg(count);
        std::vector<double> residual_pa(count);
        double sum_inverse_derivative = 0.0;
        double sum_residual_over_derivative = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            if (!perturbed_pa[i]) {
                return std::unexpected(std::move(perturbed_pa[i].error()));
            }
            const double derivative = (*perturbed_pa[i] - solutions[i].pressure_drop_pa) /
                                      (options.derivative_step * flows[i]);
            if (!(derivative > 0.0)) {
                return std::unexpected(ChannelError{
                    .kind = ChannelErrorKind::not_converged,
                    .message = std::format("channel {}: pressure drop does not rise with flow "
                                           "(dΔp/dW = {:.6g} Pa s kg⁻¹) at iteration {}",
                                           i, derivative, iterations),
                });
            }
            derivative_pa_s_per_kg[i] = derivative;
            residual_pa[i] = solutions[i].pressure_drop_pa - core_pressure_drop_pa;
            sum_inverse_derivative += 1.0 / derivative;
            sum_residual_over_derivative += residual_pa[i] / derivative;
        }

        // ΔΔp_c = (s + Σ r_i/d_i) / Σ(1/d_i), s = W_core − Σ W_i; ΔW_i = (ΔΔp_c − r_i)/d_i.
        double flow_sum_kg_per_s = 0.0;
        for (const double flow : flows) {
            flow_sum_kg_per_s += flow;
        }
        const double flow_surplus_kg_per_s = core_flow_kg_per_s - flow_sum_kg_per_s;
        const double pressure_step_pa =
            (flow_surplus_kg_per_s + sum_residual_over_derivative) / sum_inverse_derivative;

        std::vector<double> next_flows(count);
        double largest_relative_change = 0.0;
        double largest_miss_pa = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            const double flow_step_kg_per_s =
                (pressure_step_pa - residual_pa[i]) / derivative_pa_s_per_kg[i];
            next_flows[i] = flows[i] + flow_step_kg_per_s;
            if (!(next_flows[i] > 0.0)) {
                return std::unexpected(ChannelError{
                    .kind = ChannelErrorKind::flow_reversal,
                    .message = std::format("channel {}: mass flow {:.6g} kg/s is not positive "
                                           "at iteration {}",
                                           i, next_flows[i], iterations),
                });
            }
            largest_relative_change =
                std::max(largest_relative_change, std::abs(flow_step_kg_per_s) / flows[i]);
            largest_miss_pa =
                std::max(largest_miss_pa, std::abs(pressure_step_pa - residual_pa[i]));
        }
        const bool at_round_off =
            largest_miss_pa <= round_off_pa && largest_relative_change > 0.5 * last_relative_change;

        flows = std::move(next_flows);
        core_pressure_drop_pa += pressure_step_pa;
        last_relative_change = largest_relative_change;
        if (last_relative_change <= options.flow_tolerance || at_round_off) {
            break;
        }
        if (iterations >= options.max_iterations) {
            return std::unexpected(ChannelError{
                .kind = ChannelErrorKind::not_converged,
                .message = std::format("equal-pressure-drop flow split not converged after {} "
                                       "iterations; last relative flow change {:.6g}",
                                       iterations, last_relative_change),
            });
        }
        auto resolved = solve_core_channels(solve, flows, parallelism);
        if (!resolved) {
            return std::unexpected(std::move(resolved.error()));
        }
        solutions = std::move(*resolved);
    }

    // Final solves at the converged flows, so that the returned solutions match them.
    auto final_solutions = solve_core_channels(solve, flows, parallelism);
    if (!final_solutions) {
        return std::unexpected(std::move(final_solutions.error()));
    }
    FlowDistributionSolution result;
    result.core_pressure_drop_pa = core_pressure_drop_pa;
    result.iterations = iterations;
    result.last_relative_flow_change = last_relative_change;
    result.pressure_drop_spread = pressure_drop_spread(*final_solutions, core_pressure_drop_pa);
    result.mass_flow_kg_per_s = std::move(flows);
    result.channels = std::move(*final_solutions);
    return result;
}

} // namespace

std::expected<FlowDistributionSolution, ChannelError>
distribute_flow(const CoreChannels& core, const FlowDistributionOptions& options,
                const Parallelism& parallelism) {
    if (auto error = validate(core, options)) {
        return std::unexpected(std::move(*error));
    }

    const double core_flow_kg_per_s = (1.0 - core.bypass_fraction) * core.core_mass_flow_kg_per_s;
    std::optional<ChannelSolution> bypass;
    double bypass_flow_kg_per_s = 0.0;
    if (core.bypass && core.bypass_fraction > 0.0) {
        bypass_flow_kg_per_s = core.bypass_fraction * core.core_mass_flow_kg_per_s;
        const ChannelBoundary boundary{
            .inlet_enthalpy_j_per_kg = core.bypass_inlet_j_per_kg(),
            .outlet_pressure_pa = core.outlet_pressure_pa,
            .mass_flow_kg_per_s = bypass_flow_kg_per_s,
        };
        auto solved = solve_channel(*core.bypass, core.bypass_heat, boundary, options.channel);
        if (!solved) {
            return std::unexpected(with_label(solved.error(), "bypass"));
        }
        bypass = std::move(*solved);
    }

    const ChannelSolver solve = steady_solver(core, options.channel);
    std::vector<double> flows = area_weighted_flows(core, core_flow_kg_per_s);
    auto split = options.split == InletFlowSplit::uniform_mass_flux
                     ? distribute_uniform(solve, std::move(flows), parallelism)
                     : distribute_equal_pressure_drop(solve, options, core_flow_kg_per_s,
                                                      std::move(flows), parallelism);
    if (!split) {
        return std::unexpected(std::move(split.error()));
    }
    split->bypass_mass_flow_kg_per_s = bypass_flow_kg_per_s;
    split->bypass = std::move(bypass);
    return split;
}

CoreFlowState core_flow_state(const CoreChannels& core, const FlowDistributionSolution& steady) {
    const auto state_of = [&core](const ChannelSolution& solution, double mass_flow_kg_per_s) {
        return channel_time_state(
            solution, ChannelBoundary{.inlet_enthalpy_j_per_kg = core.inlet_enthalpy_j_per_kg,
                                      .outlet_pressure_pa = core.outlet_pressure_pa,
                                      .mass_flow_kg_per_s = mass_flow_kg_per_s});
    };
    CoreFlowState state;
    state.channels.reserve(steady.channels.size());
    for (std::size_t i = 0; i < steady.channels.size(); ++i) {
        state.channels.push_back(state_of(steady.channels[i], steady.mass_flow_kg_per_s[i]));
    }
    if (steady.bypass) {
        state.bypass = state_of(*steady.bypass, steady.bypass_mass_flow_kg_per_s);
    }
    return state;
}

std::expected<CoreFlowStep, ChannelError> advance_flow(const CoreChannels& core,
                                                       const CoreFlowState& start, double step_s,
                                                       const FlowDistributionOptions& options,
                                                       const Parallelism& parallelism) {
    if (auto error = validate(core, options)) {
        return std::unexpected(std::move(*error));
    }
    if (!is_finite_positive(step_s)) {
        return std::unexpected(
            invalid_input(std::format("time step {} s must be finite and positive", step_s)));
    }
    const bool has_bypass = core.bypass && core.bypass_fraction > 0.0;
    if ((start.channels.size() != core.channels.size()) ||
        (has_bypass != start.bypass.has_value())) {
        return std::unexpected(
            invalid_input("the start of the step does not hold the core's channels"));
    }
    for (std::size_t i = 0; i < start.channels.size(); ++i) {
        if (start.channels[i].edge_mass_flow_kg_per_s.empty()) {
            return std::unexpected(
                invalid_input(std::format("channel {}: the start of the step is empty", i)));
        }
    }
    const auto boundary = [&core](double inlet_enthalpy_j_per_kg, double mass_flow_kg_per_s) {
        return ChannelBoundary{.inlet_enthalpy_j_per_kg = inlet_enthalpy_j_per_kg,
                               .outlet_pressure_pa = core.outlet_pressure_pa,
                               .mass_flow_kg_per_s = mass_flow_kg_per_s};
    };

    CoreFlowStep step;
    step.end.channels.resize(core.channels.size());
    // The bypass first, as in distribute_flow: of two errors both report the same one.
    double bypass_flow_kg_per_s = 0.0;
    std::optional<ChannelSolution> bypass;
    if (has_bypass) {
        bypass_flow_kg_per_s = core.bypass_fraction * core.core_mass_flow_kg_per_s;
        auto advanced =
            advance_channel(*core.bypass, *start.bypass, core.bypass_heat,
                            boundary(core.bypass_inlet_j_per_kg(), bypass_flow_kg_per_s), step_s);
        if (!advanced) {
            return std::unexpected(with_label(advanced.error(), "bypass"));
        }
        bypass = std::move(advanced->solution);
        step.end.bypass = std::move(advanced->end);
    }
    // Every channel is solved last at the final flows, so its end state is the one kept.
    const ChannelSolver solve =
        [&](std::size_t index,
            double mass_flow_kg_per_s) -> std::expected<ChannelSolution, ChannelError> {
        auto advanced = advance_channel(
            core.channels[index], start.channels[index], core.heat[index],
            boundary(core.channel_inlet_j_per_kg(index), mass_flow_kg_per_s), step_s);
        if (!advanced) {
            return std::unexpected(with_label(advanced.error(), std::format("channel {}", index)));
        }
        step.end.channels[index] = std::move(advanced->end);
        return std::move(advanced->solution);
    };

    const double core_flow_kg_per_s = (1.0 - core.bypass_fraction) * core.core_mass_flow_kg_per_s;
    // The equal-pressure-drop iteration starts from the shares of the start of the step.
    std::vector<double> flows = area_weighted_flows(core, core_flow_kg_per_s);
    if (options.split == InletFlowSplit::equal_pressure_drop) {
        double start_flow_kg_per_s = 0.0;
        for (const ChannelTimeState& channel : start.channels) {
            start_flow_kg_per_s += channel.edge_mass_flow_kg_per_s.front();
        }
        for (std::size_t i = 0; i < flows.size(); ++i) {
            flows[i] = core_flow_kg_per_s *
                       (start.channels[i].edge_mass_flow_kg_per_s.front() / start_flow_kg_per_s);
        }
    }
    auto split = options.split == InletFlowSplit::uniform_mass_flux
                     ? distribute_uniform(solve, std::move(flows), parallelism)
                     : distribute_equal_pressure_drop(solve, options, core_flow_kg_per_s,
                                                      std::move(flows), parallelism);
    if (!split) {
        return std::unexpected(std::move(split.error()));
    }
    step.flow = std::move(*split);
    step.flow.bypass_mass_flow_kg_per_s = bypass_flow_kg_per_s;
    step.flow.bypass = std::move(bypass);
    return step;
}

} // namespace nts::th
