// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/critical_boron.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

namespace nts::couple {

std::string_view boron_step_rule_name(BoronStepRule rule) {
    switch (rule) {
    case BoronStepRule::worth_estimate:
        return "worth estimate";
    case BoronStepRule::secant:
        return "secant";
    }
    return "";
}

CriticalBoronSearch::CriticalBoronSearch(const CriticalBoronOptions& options,
                                         double eigenvalue_tolerance,
                                         std::array<double, 2> range_ppm, double start_ppm)
    : options_(options), eigenvalue_tolerance_(eigenvalue_tolerance) {
    NTS_ASSERT(std::isfinite(options.target_eigenvalue) && options.target_eigenvalue > 0.0,
               "the target eigenvalue must be finite and positive");
    NTS_ASSERT(std::isfinite(options.worth_estimate) && options.worth_estimate > 0.0,
               "the boron worth estimate must be finite and positive");
    NTS_ASSERT(std::isfinite(options.step_limit_ppm) && options.step_limit_ppm > 0.0,
               "the boron step limit must be finite and positive");
    NTS_ASSERT(std::isfinite(options.tolerance_ppm) && options.tolerance_ppm > 0.0,
               "the boron tolerance must be finite and positive");
    NTS_ASSERT(eigenvalue_tolerance > 0.0, "the eigenvalue tolerance must be positive");
    NTS_ASSERT(range_ppm[0] <= start_ppm && start_ppm <= range_ppm[1],
               "the start boron must lie in the search range");
    result_.boron_ppm = start_ppm;
    result_.target_eigenvalue = options.target_eigenvalue;
    result_.range_ppm = range_ppm;
}

BoronStepOutcome CriticalBoronSearch::step(double k_eff, bool tests_held, bool fields_converged) {
    NTS_ASSERT(!result_.stopped_at_range_end, "the search has stopped");
    const double boron_before = result_.boron_ppm;
    const double k_target = options_.target_eigenvalue;
    const double lower = result_.range_ppm[0];
    const double upper = result_.range_ppm[1];

    // TM §6.3: the pair (C^(n−1), k_n) joins the history; the slope is the secant of the two
    // latest pairs when that is finite and negative, else −w.
    result_.history.push_back(BoronSearchStep{.boron_ppm = boron_before, .k_eff = k_eff});
    BoronStepRule rule = BoronStepRule::worth_estimate;
    double slope = -options_.worth_estimate;
    const std::size_t pairs = result_.history.size();
    if (pairs >= 2) {
        const BoronSearchStep& earlier = result_.history[pairs - 2];
        const BoronSearchStep& latest = result_.history[pairs - 1];
        const double boron_difference = latest.boron_ppm - earlier.boron_ppm;
        if (boron_difference != 0.0) {
            const double secant = (latest.k_eff - earlier.k_eff) / boron_difference;
            if (std::isfinite(secant) && secant < 0.0) {
                slope = secant;
                rule = BoronStepRule::secant;
            }
        }
    }

    // ΔC = (k_target − k_n)/s, limited to |ΔC| ≤ ΔC_max; C^(n) clamped to the range.
    const double raw_change = (k_target - k_eff) / slope;
    const bool step_limited = std::abs(raw_change) > options_.step_limit_ppm;
    const double change =
        step_limited ? std::copysign(options_.step_limit_ppm, raw_change) : raw_change;
    const double unclamped = boron_before + change;
    std::int8_t range_clamp = 0;
    double next = unclamped;
    if (unclamped < lower) {
        range_clamp = -1;
        next = lower;
    } else if (unclamped > upper) {
        range_clamp = 1;
        next = upper;
    }

    // The range-end stop: the boron already sits at an end and the step is beyond that end, with
    // Eq. (4.10) held and the coupled fields converged at this outer iteration.
    const bool at_end_and_beyond =
        (range_clamp == -1 && boron_before == lower) || (range_clamp == 1 && boron_before == upper);
    const bool range_end_stop = at_end_and_beyond && tests_held && fields_converged;

    BoronSearchStep& entry = result_.history.back();
    entry.next_boron_ppm = next;
    entry.rule = rule;
    entry.step_limited = step_limited;
    entry.range_clamp = range_clamp;

    const double boron_change = next - boron_before;
    const double eigenvalue_deviation = k_eff - k_target;
    const bool boron_test = std::abs(eigenvalue_deviation) < eigenvalue_tolerance_ &&
                            std::abs(boron_change) < options_.tolerance_ppm && range_clamp == 0;

    result_.boron_ppm = next;
    result_.boron_converged = boron_test;
    result_.stopped_at_range_end = range_end_stop;
    return BoronStepOutcome{
        .record =
            BoronStepRecord{
                .boron_ppm = next,
                .boron_change_ppm = boron_change,
                .eigenvalue_deviation = eigenvalue_deviation,
                .converged = boron_test,
            },
        .range_end_stop = range_end_stop,
    };
}

std::vector<NodeState> with_boron(std::span<const NodeState> stated, double boron_ppm) {
    std::vector<NodeState> states(stated.begin(), stated.end());
    for (NodeState& state : states) {
        state.boron_ppm = boron_ppm;
    }
    return states;
}

StatedCriticalBoron solve_critical_boron_stated(const Problem& problem,
                                                const Parallelism& parallelism) {
    const ReactorDescription& reactor = problem.input.reactor;
    const SolverOptions& options = problem.input.solver_options;
    const double thermal_power_w = problem.input.operating_state.thermal_power_w;
    const std::vector<NodeState>& stated = problem.input.operating_state.node_states;
    NTS_ASSERT(problem.input.critical_boron.search, "the critical boron search must be on");
    NTS_ASSERT(stated.size() == reactor.node_count(), "one node state is needed per node");
    const std::optional<std::array<double, 2>> range =
        boron_search_range(problem.library, problem.compositions);
    NTS_ASSERT(range.has_value(), "the boron search needs a boron axis in the compositions");

    CriticalBoronSearch search(problem.input.critical_boron, options.eigenvalue_tolerance, *range,
                               stated.front().boron_ppm);
    std::vector<NodeState> node_states = with_boron(stated, search.boron_ppm());
    CrossSectionField cross_sections = evaluate_cross_sections(problem, node_states);
    CmfdCoupling coupling = make_cmfd_coupling(reactor, cross_sections.nodes);
    const CmfdSystem system =
        assemble_cmfd_system(reactor, coupling, cross_sections.nodes, parallelism);
    // The record of a range-end stop: the solve does not record the update that stopped it.
    std::optional<BoronStepRecord> stop_record;

    // TM §18.2 step 3 item 5 without the thermal hydraulics: at each nodal-update point the
    // coupling corrections (nodal kernels), the boron step, then the cross sections at the new
    // boron, D̃ with D̂ kept, and the reassembly.
    const NodalUpdateHook hook = [&](std::span<const double> flux, double k_eff, bool tests_held) {
        NodalUpdate update;
        if (options.kernel == KernelChoice::finite_difference) {
            update.coupling_corrections_updated = false;
        } else {
            update.record = update_coupling_corrections(reactor, cross_sections.nodes, options,
                                                        flux, k_eff, coupling, parallelism);
        }
        const BoronStepOutcome outcome = search.step(k_eff, tests_held, /*fields_converged=*/true);
        update.boron_step = outcome.record;
        if (outcome.range_end_stop) {
            stop_record = outcome.record;
            update.stop = true;
            return update;
        }
        node_states = with_boron(stated, search.boron_ppm());
        cross_sections = evaluate_cross_sections(problem, node_states);
        CmfdCoupling rebuilt = make_cmfd_coupling(reactor, cross_sections.nodes);
        rebuilt.d_hat = std::move(coupling.d_hat);
        coupling = std::move(rebuilt);
        update.system = assemble_cmfd_system(reactor, coupling, cross_sections.nodes, parallelism);
        return update;
    };

    EigenvalueSolution eigen = solve_eigenvalue(system, options, parallelism, hook);
    if (stop_record) {
        ++eigen.convergence.boron_steps;
        eigen.convergence.boron_step = *stop_record;
    }
    SteadyState steady =
        finish_steady_state(reactor, cross_sections.nodes, options, thermal_power_w, system,
                            std::move(eigen), parallelism);
    steady.convergence.boron_range_end_stop = search.result().stopped_at_range_end;
    return StatedCriticalBoron{
        .steady = std::move(steady),
        .cross_sections = std::move(cross_sections),
        .node_states = std::move(node_states),
        .search = search.result(),
    };
}

} // namespace nts::couple
