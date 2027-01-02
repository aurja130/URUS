// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/stated_steady_state.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <array>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts::couple {
namespace {

// Sets the boron of every state in `states` to `boron_ppm`, in place.
void set_boron(std::span<NodeState> states, double boron_ppm) {
    for (NodeState& state : states) {
        state.boron_ppm = boron_ppm;
    }
}

// The poison update at a nodal-update point (TM §10.2; with `step`, TM §18.7). The flux is scaled
// to the thermal power with the cross sections of the update (TM Eq. (3.10)) to give the absolute
// flux. Not `applied` (at a range-end stop), it runs on a copy and leaves `poisons` as they are;
// its record is returned either way.
PoisonUpdateRecord poison_update_at_power(const NodalMesh& mesh, const DecayChains& chains,
                                          std::span<const NodeCrossSections> solve_nodes,
                                          std::span<const NodeCrossSections> nodes,
                                          std::span<const double> solve_flux,
                                          double thermal_power_w, const Parallelism& parallelism,
                                          bool applied, const PoisonStep* step,
                                          PoisonDensities& poisons) {
    const double scale =
        node_powers(mesh.solve(), solve_nodes, solve_flux, thermal_power_w, parallelism).scale;
    // §3: the poison update works per coarse node, on the flux averaged over its solve nodes.
    std::vector<double> absolute_flux = mesh.average_flux(solve_flux);
    for (double& value : absolute_flux) {
        value *= scale;
    }
    if (applied) {
        return poison_update(nodes, absolute_flux, chains, step, poisons);
    }
    PoisonDensities discarded = poisons;
    return poison_update(nodes, absolute_flux, chains, step, discarded);
}

// The cross sections at the current neighbour states and densities (TM §7.4 steps 3 and 4): the
// lattice field, corrected, plus the absorption of the densities, each when there are any.
void refresh_cross_sections(CrossSectionField& cross_sections, const CrossSectionField& evaluated,
                            const NeighbourCorrection& neighbours,
                            const std::optional<PoisonDensities>& poisons) {
    cross_sections = evaluated;
    neighbours.apply(cross_sections);
    if (poisons.has_value()) {
        apply_poison_absorption(cross_sections, *poisons);
    }
}

// The update that stopped the solve at a range-end stop. The solve does not record it, so its
// records are added to the convergence state by the caller.
struct RangeEndStop {
    std::optional<PoisonUpdateRecord> poison_update; // with equilibrium, recorded, not applied
    BoronStepRecord boron_step;
};

// The densities a solve starts with: those at the start of `step` when it is given, zero with
// `equilibrium` and the input densities, held without an update, with `input` (TM §10.5).
std::optional<PoisonDensities> starting_poisons(const Problem& problem, const PoisonStep* step) {
    if (step != nullptr) {
        return step->start;
    }
    switch (problem.input.xenon_samarium) {
    case PoisonOption::equilibrium:
        return zero_poison_densities(problem.input.reactor.node_count());
    case PoisonOption::input:
        return input_poison_densities(problem.input.operating_state);
    case PoisonOption::none:
        break;
    }
    return std::nullopt;
}

} // namespace

StatedSteadyState solve_stated_with_updates(const Problem& problem, const Parallelism& parallelism,
                                            const PoisonStep* step) {
    const ReactorDescription& reactor = problem.input.reactor;
    const SolverOptions& options = problem.input.solver_options;
    const OperatingState& operating = problem.input.operating_state;
    const double thermal_power_w = operating.thermal_power_w;
    const std::vector<NodeState>& stated = operating.node_states;
    const bool poison_updates =
        step != nullptr || problem.input.xenon_samarium == PoisonOption::equilibrium;
    NTS_ASSERT(stated.size() == reactor.node_count(), "one node state is needed per node");
    NTS_ASSERT(problem.input.critical_boron.search || poison_updates ||
                   options.neighbour_correction || options.cusping_correction,
               "the stated solve with updates needs something to update");
    NTS_ASSERT(!poison_updates || problem.library.decay_chains.has_value(),
               "the poison update needs the decay chains");

    std::optional<CriticalBoronSearch> search;
    if (problem.input.critical_boron.search) {
        const std::optional<std::array<double, 2>> range =
            boron_search_range(problem.library, problem.compositions);
        NTS_ASSERT(range.has_value(), "the boron search needs a boron axis in the compositions");
        search.emplace(problem.input.critical_boron, options.eigenvalue_tolerance, *range,
                       stated.front().boron_ppm);
    }

    std::optional<PoisonDensities> poisons = starting_poisons(problem, step);

    std::vector<NodeState> node_states = stated;
    if (search.has_value()) {
        set_boron(node_states, search->boron_ppm());
    }
    // The poison-free cross sections at the node states; `cross_sections` adds the absorption of
    // the current densities to them.
    CrossSectionField evaluated = evaluate_cross_sections(problem, node_states);
    CrossSectionField cross_sections = evaluated;
    if (poisons.has_value()) {
        apply_poison_absorption(cross_sections, *poisons);
    }
    // The solve nodes: the expanded cross sections (§3), kept in `expanded` and refreshed with
    // `cross_sections`.
    const NodalMesh mesh(reactor);
    std::vector<NodeCrossSections> expanded;
    std::span<const NodeCrossSections> solve_nodes = mesh.expand(cross_sections.nodes, expanded);
    CmfdCoupling coupling = make_cmfd_coupling(mesh.solve(), solve_nodes);
    const CmfdSystem system =
        assemble_cmfd_system(mesh.solve(), coupling, solve_nodes, parallelism);
    std::vector<NodeKernelHistory> kernel_history(solve_nodes.size());
    NeighbourCorrection neighbours(options, reactor.node_count());
    CuspingState cusping{.tips = mesh.parts_of(cross_sections.tips), .shapes = {}, .last = {}};
    // The records of a range-end stop: the solve does not record the update that stopped it.
    std::optional<RangeEndStop> stop;

    // TM §18.2 step 3 item 5 without the thermal hydraulics: at each nodal-update point the
    // coupling corrections, the poison update (TM §10.2), the boron step (TM §6.3), then the cross
    // sections at the new boron and densities, the coupling rebuilt with D̂ kept, and the
    // reassembly. The boron step reads only k_eff and the tests, not the densities, so it is taken
    // first; a range-end stop then keeps the densities with the rest of the previous state.
    const NodalUpdateHook hook = [&](std::span<const double> flux, double k_eff, bool tests_held) {
        NodalUpdate update;
        if (options.kernel == KernelChoice::finite_difference) {
            update.coupling_corrections_updated = false;
        } else {
            update.record =
                update_coupling_corrections(mesh.solve(), solve_nodes, options, flux, k_eff,
                                            coupling, parallelism, {}, kernel_history, &cusping);
            if (!cusping.tips.empty()) {
                update.cusping_update = cusping.last;
            }
        }
        // TM §7.6, before the boron step: a search must not stop at a range end for a k that the
        // correction is still moving.
        update.neighbour_update = neighbours.propose(mesh, cross_sections.nodes, flux, k_eff);
        bool boron_changed = false;
        std::optional<BoronStepOutcome> outcome;
        if (search.has_value()) {
            const double boron_before = search->boron_ppm();
            outcome = search->step(k_eff, tests_held, neighbours.settled());
            update.boron_step = outcome->record;
            boron_changed = search->boron_ppm() != boron_before;
        }
        const bool range_end_stop = outcome.has_value() && outcome->range_end_stop;
        // At a range-end stop the poison update is recorded and not applied, so that the
        // densities stay those of the final cross sections (output contract §5).
        std::optional<PoisonUpdateRecord> poison_record;
        if (poison_updates) {
            poison_record = poison_update_at_power(
                mesh, *problem.library.decay_chains, solve_nodes, cross_sections.nodes, flux,
                thermal_power_w, parallelism, /*applied=*/!range_end_stop, step, *poisons);
            update.poison_update = poison_record;
        }
        if (range_end_stop) {
            stop = RangeEndStop{.poison_update = poison_record, .boron_step = outcome->record};
            update.stop = true;
            return update;
        }
        neighbours.accept();
        // The cross sections are evaluated again only when the boron or a tip changed; they take
        // the current neighbour states and densities whenever something changed them.
        if (boron_changed) {
            set_boron(node_states, search->boron_ppm());
        }
        const bool tips_changed = update.cusping_update.has_value();
        if (boron_changed || tips_changed) {
            evaluated = evaluate_cross_sections(problem, node_states,
                                                problem.input.control_signals.rod_bank_position,
                                                cusping.shapes);
        }
        if (poison_record.has_value() || boron_changed || update.neighbour_update.has_value() ||
            tips_changed) {
            refresh_cross_sections(cross_sections, evaluated, neighbours, poisons);
            solve_nodes = mesh.expand(cross_sections.nodes, expanded);
            cusping.tips = mesh.parts_of(cross_sections.tips);
        }
        CmfdCoupling rebuilt = make_cmfd_coupling(mesh.solve(), solve_nodes);
        rebuilt.d_hat = std::move(coupling.d_hat);
        coupling = std::move(rebuilt);
        update.system = assemble_cmfd_system(mesh.solve(), coupling, solve_nodes, parallelism);
        return update;
    };

    EigenvalueSolution eigen = solve_eigenvalue(system, options, parallelism, hook);
    if (stop.has_value()) {
        if (stop->poison_update.has_value()) {
            ++eigen.convergence.poison_updates;
            eigen.convergence.poison_update = *stop->poison_update;
        }
        ++eigen.convergence.boron_steps;
        eigen.convergence.boron_step = stop->boron_step;
    }
    SteadyState steady = finish_steady_state(mesh, solve_nodes, options, thermal_power_w, system,
                                             std::move(eigen), parallelism);
    if (options.kernel != KernelChoice::finite_difference) {
        steady.coupling_corrections = std::move(coupling.d_hat);
        steady.kernel_history = std::move(kernel_history);
    }
    steady.neighbour_states = neighbours.states();
    steady.tip_shapes = std::move(cusping.shapes);
    std::optional<CriticalBoronResult> search_result;
    if (search.has_value()) {
        steady.convergence.boron_range_end_stop = search->result().stopped_at_range_end;
        search_result = search->result();
    }
    return StatedSteadyState{
        .steady = std::move(steady),
        .cross_sections = std::move(cross_sections),
        .node_states = std::move(node_states),
        .search = std::move(search_result),
        .poisons = std::move(poisons),
    };
}

} // namespace nts::couple
