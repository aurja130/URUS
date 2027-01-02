// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/power_held.hpp"

#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/coupled_step.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/knob_schedule.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace nts::couple {
namespace {

using kinetics::ThermalLevel;
using kinetics::TimeLevel;
using kinetics::Transient;
using kinetics::TransientFields;
using kinetics::TransientLevel;

// The solution of one time level, whichever solver gave it.
struct LevelState {
    SteadyState steady;
    CrossSectionField cross_sections;
    std::vector<NodeState> node_states;
    PoisonDensities poisons;
    std::optional<ThermalHydraulicState> thermal;
};

ThermalLevel thermal_level(const ThermalHydraulicState& state, double power_w) {
    ThermalLevel level{.thermal_power_w = power_w,
                       .coolant_heat_w = state.coolant_heat_w,
                       .coolant_outflow_w = state.coolant_heat_w};
    set_largest_temperatures(state, level);
    return level;
}

class HeldRun {
public:
    HeldRun(const Problem& problem, TransientOptions options, const HeldStart& start,
            const Parallelism& parallelism, const kinetics::LevelObserver& observer)
        : problem_(problem), options_(std::move(options)), parallelism_(&parallelism),
          observer_(&observer), steady_power_w_(problem.input.operating_state.thermal_power_w),
          start_boron_ppm_(start.node_states.front().boron_ppm), boron_ppm_(start_boron_ppm_) {
        grid_ = kinetics::time_grid(options_, problem_.input.control_signals.schedules);
        problem_.input.critical_boron.search = true;
        problem_.input.critical_boron.target_eigenvalue = start.steady->k_eff;
        problem_.input.solver_options.adjoint = false;
        set_level(grid_.levels.front().time_s);
        if (start.thermal != nullptr) {
            layout_ = make_core_layout(problem_);
        }
        // The rates of the start, with its cross sections.
        LevelState first{.steady = *start.steady,
                         .cross_sections = evaluate_cross_sections(
                             problem_, start.node_states,
                             problem_.input.control_signals.rod_bank_position,
                             start.steady->tip_shapes),
                         .node_states = {start.node_states.begin(), start.node_states.end()},
                         .poisons = *start.poisons,
                         .thermal = start.thermal == nullptr
                                        ? std::nullopt
                                        : std::optional<ThermalHydraulicState>(*start.thermal)};
        apply_neighbour_correction(first.cross_sections, first.steady.neighbour_states);
        keep(std::move(first));
        record(grid_.levels.front(), {});
    }

    [[nodiscard]] Transient run() {
        for (std::size_t n = 1; n < grid_.levels.size(); ++n) {
            const TimeLevel& before = grid_.levels[n - 1];
            const TimeLevel& level = grid_.levels[n];
            step_.step_s = level.time_s - before.time_s;
            step_.theta = theta_of(before, level);
            set_level(level.time_s);
            std::expected<LevelState, std::string> solved = solve();
            const std::string failure = solved ? failure_of(*solved) : std::move(solved.error());
            if (!failure.empty()) {
                result_.failed_step = static_cast<std::int64_t>(n);
                result_.failed_time_s = level.time_s;
                result_.failure = failure;
                return std::move(result_);
            }
            keep(std::move(*solved));
            const ConvergenceState& convergence = last_.steady.convergence;
            result_.skipped_face_updates += convergence.skipped_face_updates;
            result_.largest_coupling_correction_ratio =
                std::max(result_.largest_coupling_correction_ratio,
                         convergence.largest_coupling_correction_ratio);
            if (last_power_w_ <= kinetics::source_level * steady_power_w_) {
                ++result_.source_level_steps;
            }
            record(level,
                   TransientLevel{.step_s = step_.step_s,
                                  .theta = step_.theta,
                                  .residual = convergence.residual,
                                  .linear_iterations = convergence.inner_iterations,
                                  .nodal_updates = convergence.nodal_updates,
                                  .rod_bank_position = {},
                                  .coupled_passes = convergence.coupled_passes,
                                  .pass_power_change = convergence.fission_source_linf_change,
                                  .pass_state_change =
                                      std::max({convergence.moderator_density_change,
                                                convergence.doppler_temperature_change,
                                                convergence.poison_update.xenon_density_change}),
                                  .thermal = {},
                                  .poisons = {},
                                  .edits = {}});
        }
        result_.converged = true;
        return std::move(result_);
    }

private:
    // Why the solve of a level is not accepted; empty when it is.
    [[nodiscard]] static std::string failure_of(const LevelState& level) {
        const ConvergenceState& state = level.steady.convergence;
        if (state.boron_range_end_stop) {
            return std::format("critical boron outside the library boron range, stopped at {} ppm",
                               state.boron_step.boron_ppm);
        }
        if (state.fission_source_not_positive || state.eigenvalue_not_positive) {
            return std::format("{} not positive at outer iteration {}",
                               state.fission_source_not_positive ? "fission source" : "eigenvalue",
                               state.outer_iterations);
        }
        if (!state.converged) {
            return std::format("the eigenvalue solve did not converge in {} outer iterations",
                               state.outer_iterations);
        }
        if (state.non_positive_flux_entries > 0) {
            return std::format("{} flux entries are not positive", state.non_positive_flux_entries);
        }
        return {};
    }

    // θ of the step from `before` to `level`.
    [[nodiscard]] double theta_of(const TimeLevel& before, const TimeLevel& level) const {
        if (before.jump) {
            return 1.0;
        }
        return options_.theta.size() == 1 ? options_.theta.front() : options_.theta[level.interval];
    }

    // The knobs of the level: rods, power, and the boron of the last level as the first guess.
    void set_level(double time_s) {
        const KnobSchedules& schedules = grid_.schedules;
        std::vector<double>& rods = problem_.input.control_signals.rod_bank_position;
        for (std::size_t bank = 0; bank < schedules.rod_banks.size(); ++bank) {
            if (const std::optional<KnobTable>& table = schedules.rod_banks[bank]) {
                rods[bank] = kinetics::knob_value(*table, time_s);
            }
        }
        const double fraction = schedules.power_fraction
                                    ? kinetics::knob_value(*schedules.power_fraction, time_s)
                                    : 1.0;
        problem_.input.operating_state.thermal_power_w =
            std::max(fraction, kinetics::source_level) * steady_power_w_;
        if (problem_.input.operating_state.core_conditions) {
            problem_.input.operating_state.core_conditions->boron_ppm = boron_ppm_;
        }
        for (NodeState& state : problem_.input.operating_state.node_states) {
            state.boron_ppm = boron_ppm_;
        }
    }

    [[nodiscard]] std::expected<LevelState, std::string> solve() const {
        if (!last_.thermal) {
            StatedSteadyState solved = solve_stated_with_updates(problem_, *parallelism_, &step_);
            NTS_ASSERT(solved.poisons.has_value(), "a step of the poisons gives densities");
            return LevelState{.steady = std::move(solved.steady),
                              .cross_sections = std::move(solved.cross_sections),
                              .node_states = std::move(solved.node_states),
                              .poisons = std::move(*solved.poisons),
                              .thermal = std::nullopt};
        }
        // From the last level, its powers scaled to the new one.
        const double scale = problem_.input.operating_state.thermal_power_w / last_power_w_;
        CoupledStart start{.layout = layout_,
                           .node_power_w = last_.steady.power_w,
                           .thermal_hydraulics = *last_.thermal,
                           .cross_sections = evaluate_cross_sections(
                               problem_, last_.thermal->node_states,
                               problem_.input.control_signals.rod_bank_position,
                               last_.steady.tip_shapes),
                           .tip_shapes = last_.steady.tip_shapes};
        for (double& power : start.node_power_w) {
            power *= scale;
        }
        apply_poison_absorption(start.cross_sections, step_.start);
        std::expected<CoupledSteadyState, ThermalHydraulicFailure> solved =
            solve_coupled_steady_state(problem_, std::move(start), *parallelism_, &step_);
        if (!solved) {
            return std::unexpected(std::move(solved.error().message));
        }
        NTS_ASSERT(solved->poisons.has_value(), "a step of the poisons gives densities");
        std::vector<NodeState> states = solved->thermal_hydraulics.node_states;
        return LevelState{.steady = std::move(solved->steady),
                          .cross_sections = std::move(solved->cross_sections),
                          .node_states = std::move(states),
                          .poisons = std::move(*solved->poisons),
                          .thermal = std::move(solved->thermal_hydraulics)};
    }

    // The level becomes the start of the next step.
    void keep(LevelState level) {
        last_ = std::move(level);
        last_power_w_ = problem_.input.operating_state.thermal_power_w;
        boron_ppm_ = last_.node_states.front().boron_ppm;
        step_.start = last_.poisons;
        step_.rates_start = poison_rates(last_.cross_sections.nodes, last_.steady.flux);
    }

    void record(const TimeLevel& level, TransientLevel entry) {
        const ReactorDescription& reactor = problem_.input.reactor;
        entry.time_s = level.time_s;
        entry.power_w = last_power_w_;
        entry.axial_offset = kinetics::axial_offset(reactor, last_.steady.power_w);
        entry.boron_change_ppm = boron_ppm_ - start_boron_ppm_;
        entry.rod_bank_position = problem_.input.control_signals.rod_bank_position;
        std::size_t clamps = 0;
        for (const auto& [below, above] : last_.cross_sections.clamp_counts) {
            clamps += below + above;
        }
        entry.clamped_nodes = static_cast<std::int64_t>(clamps);
        if (last_.thermal) {
            entry.thermal = thermal_level(*last_.thermal, last_power_w_);
        }
        entry.poisons = kinetics::poison_means(reactor, last_.cross_sections.nodes, last_.poisons);
        result_.history.push_back(std::move(entry));
        if (*observer_) {
            (*observer_)(result_.history.back());
        }
        if (level.field >= 0) {
            result_.fields.push_back(TransientFields{
                .time_s = level.time_s,
                .power_w = last_.steady.power_w,
                .flux = last_.steady.flux,
                .node_states = last_.thermal ? last_.node_states : std::vector<NodeState>{},
                .poisons = last_.poisons});
        }
    }

    Problem problem_; // at the power, the rods and the boron of the level
    TransientOptions options_;
    const Parallelism* parallelism_;
    const kinetics::LevelObserver* observer_; // never null, may be empty
    double steady_power_w_;
    double start_boron_ppm_;
    double boron_ppm_;
    kinetics::TimeGrid grid_;
    CoreLayout layout_;
    LevelState last_;
    double last_power_w_ = 0.0;
    PoisonStep step_;
    Transient result_;
};

} // namespace

Transient solve_power_held(const Problem& problem, const HeldStart& start,
                           const Parallelism& parallelism,
                           const kinetics::LevelObserver& observer) {
    NTS_ASSERT(problem.input.transient.has_value() && problem.input.transient->power_held,
               "the transient holds its power");
    NTS_ASSERT(start.steady != nullptr && start.poisons != nullptr && !start.node_states.empty(),
               "a transient with held power starts from a steady state with poisons");
    NTS_ASSERT(start.steady->convergence.converged, "a transient starts from a converged state");
    return HeldRun(problem, *problem.input.transient, start, parallelism, observer).run();
}

} // namespace nts::couple
