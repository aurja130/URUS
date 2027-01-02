// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/coupled_steady_state.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/diagnostic.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/primary_loop.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts::couple {
namespace {

// TM §18.2 step 4: the coupled pass record, the relative change of the moderator density and
// the Doppler temperature over all nodes, against the new values.
CoupledPassRecord pass_record(std::span<const NodeState> before, std::span<const NodeState> after,
                              double field_tolerance) {
    double moderator_change = 0.0;
    double doppler_change = 0.0;
    for (std::size_t node = 0; node < after.size(); ++node) {
        moderator_change =
            std::max(moderator_change, std::abs(after[node].moderator_density_kg_m3 -
                                                before[node].moderator_density_kg_m3) /
                                           after[node].moderator_density_kg_m3);
        doppler_change = std::max(doppler_change, std::abs(after[node].doppler_temperature_k -
                                                           before[node].doppler_temperature_k) /
                                                      after[node].doppler_temperature_k);
    }
    return CoupledPassRecord{
        .moderator_density_change = moderator_change,
        .doppler_temperature_change = doppler_change,
        .fields_converged =
            moderator_change <= field_tolerance && doppler_change <= field_tolerance,
    };
}

// The largest relative change of what enters a stream of the core; `before` is empty when all got
// `mean`.
double inlet_change(std::span<const double> before, double mean, std::span<const double> after) {
    double largest = 0.0;
    for (std::size_t c = 0; c < after.size(); ++c) {
        largest =
            std::max(largest, std::abs(after[c] - (before.empty() ? mean : before[c])) / after[c]);
    }
    return largest;
}

// TM §17.2a, §17.12: the loops around the core at `thermal` give each channel its inlet for the
// next pass, and the core its flow where no coolant pump runs. Whether both have settled within
// `tolerance`.
std::expected<bool, ThermalHydraulicFailure>
update_boundary(const Problem& problem, const CoreLayout& layout, ThermalHydraulicState& thermal,
                double tolerance, CoreBoundary& boundary, const Parallelism& parallelism) {
    std::expected<plant::SteadyLoop, ThermalHydraulicFailure> loop =
        initialize_loop(problem, layout, thermal, parallelism);
    if (!loop) {
        return std::unexpected(std::move(loop.error()));
    }
    double change =
        inlet_change(boundary.stream_inlet_enthalpy_j_per_kg, boundary.inlet_enthalpy_j_per_kg,
                     loop->core_stream_inlet_j_per_kg);
    const std::optional<plant::LoopNetwork>& network = problem.input.loop_network;
    if (network && loop_gives_flow(problem)) {
        const double flow = core_flow_kg_per_s(*network, *loop);
        change = std::max(change, std::abs(flow - boundary.core_flow_kg_per_s) / flow);
        boundary.core_flow_kg_per_s = flow;
        thermal.loop_start = std::move(loop->state.x);
    }
    boundary.stream_inlet_enthalpy_j_per_kg = std::move(loop->core_stream_inlet_j_per_kg);
    return change <= tolerance;
}

// The thermal hydraulics of one coupled pass (TM §18.2 steps 2 and 4), with what each channel gets
// next where the loops decide it.
struct ThermalPass {
    ThermalHydraulicState state;
    CoupledPassRecord record;
};

std::expected<ThermalPass, ThermalHydraulicFailure>
thermal_pass(const Problem& problem, const CoreLayout& layout, CoreBoundary& boundary,
             std::span<const double> node_power_w, const ThermalHydraulicState& previous,
             const Parallelism& parallelism) {
    const double tolerance = problem.input.coupling_options.field_tolerance;
    std::expected<ThermalHydraulicState, ThermalHydraulicFailure> next =
        solve_thermal_hydraulics(problem, layout, boundary, node_power_w, &previous, parallelism);
    if (!next) {
        return std::unexpected(std::move(next.error()));
    }
    CoupledPassRecord record = pass_record(previous.node_states, next->node_states, tolerance);
    if (loop_shapes_inlet(problem) || loop_gives_flow(problem)) {
        next->loop_start = previous.loop_start;
        const std::expected<bool, ThermalHydraulicFailure> settled =
            update_boundary(problem, layout, *next, tolerance, boundary, parallelism);
        if (!settled) {
            return std::unexpected(settled.error());
        }
        record.fields_converged = record.fields_converged && *settled;
    }
    return ThermalPass{.state = std::move(*next), .record = record};
}

// TM §10.2: the poison densities at the start, zero with equilibrium, the input densities with
// input (held with no update), none without poisons.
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
        return std::nullopt;
    }
    std::unreachable();
}

// TM §10.2: the equilibrium poison update with the flux scaled to the thermal power by `scale`,
// the scale of the node powers (TM Eq. (3.10)). Not `applied` (at a range-end stop), it runs on a
// copy and leaves `poisons` as they are; its record is returned either way.
PoisonUpdateRecord scaled_poison_update(const Problem& problem,
                                        std::span<const NodeCrossSections> cross_sections,
                                        std::span<const double> flux, double scale, bool applied,
                                        const PoisonStep* step, PoisonDensities& poisons) {
    NTS_ASSERT(problem.library.decay_chains.has_value(),
               "the equilibrium poison update needs the library's decay chains");
    std::vector<double> absolute_flux(flux.size());
    for (std::size_t i = 0; i < flux.size(); ++i) {
        absolute_flux[i] = scale * flux[i];
    }
    if (applied) {
        return poison_update(cross_sections, absolute_flux, *problem.library.decay_chains, step,
                             poisons);
    }
    PoisonDensities discarded = poisons;
    return poison_update(cross_sections, absolute_flux, *problem.library.decay_chains, step,
                         discarded);
}

// Sets the boron of every state in `states` to `boron_ppm`, in place.
void set_boron(std::span<NodeState> states, double boron_ppm) {
    for (NodeState& state : states) {
        state.boron_ppm = boron_ppm;
    }
}

// TM §6.3: the range-end stop of the boron search, its pass, boron step and, with equilibrium,
// the poison update of the stopping point (recorded, not applied).
struct SearchStop {
    CoupledPassRecord pass;
    BoronStepRecord boron;
    std::optional<PoisonUpdateRecord> poison;
};

// The solve does not record the update that stopped it: its pass, boron step and poison update
// are counted here.
void count_search_stop(const SearchStop& stop, ConvergenceState& convergence) {
    ++convergence.coupled_passes;
    convergence.moderator_density_change = stop.pass.moderator_density_change;
    convergence.doppler_temperature_change = stop.pass.doppler_temperature_change;
    convergence.fields_converged = stop.pass.fields_converged;
    ++convergence.boron_steps;
    convergence.boron_step = stop.boron;
    if (stop.poison.has_value()) {
        ++convergence.poison_updates;
        convergence.poison_update = *stop.poison;
    }
}

} // namespace

std::expected<CoupledStart, ThermalHydraulicFailure>
start_coupled_steady_state(const Problem& problem, const Parallelism& parallelism) {
    CoreLayout layout = make_core_layout(problem);
    std::vector<double> node_power_w =
        initial_node_power(problem, layout, problem.input.coupling_options.initial_power_shape);
    std::expected<ThermalHydraulicState, ThermalHydraulicFailure> thermal =
        solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem), node_power_w,
                                 nullptr, parallelism);
    if (!thermal.has_value()) {
        return std::unexpected(std::move(thermal.error()));
    }
    CrossSectionField cross_sections = evaluate_cross_sections(problem, thermal->node_states);
    if (problem.input.xenon_samarium == PoisonOption::input) {
        apply_poison_absorption(cross_sections,
                                input_poison_densities(problem.input.operating_state));
    }
    return CoupledStart{.layout = std::move(layout),
                        .node_power_w = std::move(node_power_w),
                        .thermal_hydraulics = std::move(*thermal),
                        .cross_sections = std::move(cross_sections)};
}

Diagnostics check_reflector_fission(const Problem& problem, const CoreLayout& layout,
                                    std::span<const NodeCrossSections> cross_sections) {
    Diagnostics diagnostics;
    std::size_t count = 0;
    std::size_t first = no_index;
    for (std::size_t node = 0; node < cross_sections.size(); ++node) {
        if (layout.nodes[node].role == NodeRole::heated) {
            continue;
        }
        const NodeCrossSections& xs = cross_sections[node];
        if (xs.kappa_fission_j_per_cm[0] + xs.kappa_fission_j_per_cm[1] > 0.0) {
            if (count == 0) {
                first = node;
            }
            ++count;
        }
    }
    if (count > 0) {
        const ReactorDescription& reactor = problem.input.reactor;
        const std::size_t position = reactor.node_positions[first];
        const std::size_t nx = reactor.nx();
        const std::size_t ny = reactor.ny();
        diagnostics.push_back(Diagnostic{
            .file = problem.input.file.string(),
            .location = "cross sections",
            .entry = {},
            .message =
                std::format("reflector node ({}, {}, {}) has κΣ_f > 0 at its initial "
                            "state, so its power would reach no channel (TM §18.1); "
                            "{} such node(s) in all",
                            position % nx, (position / nx) % ny, position / (nx * ny), count),
        });
    }
    return diagnostics;
}

std::expected<CoupledSteadyState, ThermalHydraulicFailure>
solve_coupled_steady_state(const Problem& problem, CoupledStart start,
                           const Parallelism& parallelism, const PoisonStep* step) {
    const ReactorDescription& reactor = problem.input.reactor;
    const SolverOptions& options = problem.input.solver_options;
    const CouplingOptions& coupling_options = problem.input.coupling_options;
    const double thermal_power_w = problem.input.operating_state.thermal_power_w;
    const double omega = coupling_options.power_relaxation;

    CoreBoundary boundary = imposed_core_boundary(problem);
    CoreLayout layout = std::move(start.layout);
    std::vector<double> node_power_w = std::move(start.node_power_w);
    ThermalHydraulicState thermal = std::move(start.thermal_hydraulics);
    CrossSectionField cross_sections = std::move(start.cross_sections);
    const bool poison_updates =
        step != nullptr || problem.input.xenon_samarium == PoisonOption::equilibrium;
    std::optional<PoisonDensities> poisons = starting_poisons(problem, step);
    const NodalMesh mesh(reactor);
    // The solve nodes: the expanded cross sections (§3), kept in `expanded` and refreshed with
    // `cross_sections`.
    std::vector<NodeCrossSections> expanded;
    std::span<const NodeCrossSections> solve_nodes = mesh.expand(cross_sections.nodes, expanded);
    CmfdCoupling coupling = make_cmfd_coupling(mesh.solve(), solve_nodes);
    const CmfdSystem initial_system =
        assemble_cmfd_system(mesh.solve(), coupling, solve_nodes, parallelism);
    std::vector<NodeKernelHistory> kernel_history(solve_nodes.size());
    NeighbourCorrection neighbours(options, reactor.node_count());
    CuspingState cusping{.tips = mesh.parts_of(cross_sections.tips), .shapes = {}, .last = {}};
    std::optional<ThermalHydraulicFailure> failure;
    // TM §6.3: the boron search starts at the inlet boron of the core conditions; its range-end
    // stop ends the solve not converged.
    std::optional<CriticalBoronSearch> search;
    std::optional<SearchStop> stop;
    if (problem.input.critical_boron.search) {
        const std::optional<std::array<double, 2>> range =
            boron_search_range(problem.library, problem.compositions);
        NTS_ASSERT(range.has_value(), "the boron search needs a boron axis in the compositions");
        NTS_ASSERT(problem.input.operating_state.core_conditions.has_value(),
                   "the coupled solve needs the core conditions");
        search.emplace(problem.input.critical_boron, options.eigenvalue_tolerance, *range,
                       problem.input.operating_state.core_conditions->boron_ppm);
    }

    // TM §18.2: each nodal-update point runs steps 1 to 4 and 6 of the coupled pass: the
    // coupling corrections, the node powers from the flux, the thermal-hydraulic solve, and
    // the cross sections and D̃ at the new states. With the critical boron search the boron
    // step follows the thermal hydraulics (TM §6.3). The field test follows the pass.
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
        // TM §18.2 step 1: node powers from the flux, scaled to the thermal power, relaxed. The
        // powers are summed over the solve nodes of each coarse node (§3).
        NodePowers powers =
            node_powers(mesh.solve(), solve_nodes, flux, thermal_power_w, parallelism);
        const std::vector<double> power_w = mesh.sum_parts(std::move(powers.power_w));
        for (std::size_t node = 0; node < node_power_w.size(); ++node) {
            node_power_w[node] = (omega * power_w[node]) + ((1.0 - omega) * node_power_w[node]);
        }
        // TM §18.2 steps 2 and 4: the thermal-hydraulic solve from the previous state, and the
        // record of the field changes.
        std::expected<ThermalPass, ThermalHydraulicFailure> next =
            thermal_pass(problem, layout, boundary, node_power_w, thermal, parallelism);
        if (!next.has_value()) {
            failure = std::move(next.error());
            update.stop = true;
            return update;
        }
        const CoupledPassRecord& pass = next->record;
        update.coupled_pass = pass;
        // TM §7.6, before the boron step: a search must not stop at a range end for a k that the
        // correction is still moving.
        update.neighbour_update = neighbours.propose(mesh, cross_sections.nodes, flux, k_eff);
        // TM §6.3, §18.2 step 3 item 5: the boron step follows the thermal hydraulics. It reads
        // only k_eff and the tests, so it is taken before the poison update (TM §10.2) of the same
        // point, whose result it does not see; a range-end stop then keeps the densities with the
        // rest of the previous state.
        std::optional<BoronStepOutcome> outcome;
        if (search.has_value()) {
            outcome =
                search->step(k_eff, tests_held, pass.fields_converged && neighbours.settled());
            update.boron_step = outcome->record;
        }
        const bool range_end_stop = outcome.has_value() && outcome->range_end_stop;
        // TM §10.2: the equilibrium poison update at this nodal-update point. At a range-end stop
        // it is evaluated on a copy, recorded and not applied, so that the densities stay those of
        // the final cross sections (output contract §5).
        std::optional<PoisonUpdateRecord> poison_record;
        if (poison_updates) {
            // §3: the poison update works per coarse node, on the flux averaged over its solve
            // nodes.
            const std::vector<double> coarse_flux = mesh.average_flux(flux);
            poison_record =
                scaled_poison_update(problem, cross_sections.nodes, coarse_flux, powers.scale,
                                     /*applied=*/!range_end_stop, step, *poisons);
            update.poison_update = poison_record;
        }
        if (range_end_stop) {
            stop = SearchStop{.pass = pass, .boron = outcome->record, .poison = poison_record};
            update.stop = true;
            return update;
        }
        neighbours.accept();
        // The boron of every node state is the search's, before the cross sections. The field
        // changes above do not see the boron.
        if (search.has_value()) {
            set_boron(next->state.node_states, search->boron_ppm());
        }
        thermal = std::move(next->state);
        // TM §18.2 step 6: the cross sections at the new states, and D̃ from them with the
        // current D̂ kept.
        cross_sections = evaluate_cross_sections(problem, thermal.node_states,
                                                 problem.input.control_signals.rod_bank_position,
                                                 cusping.shapes);
        neighbours.apply(cross_sections);
        if (poisons.has_value()) {
            apply_poison_absorption(cross_sections, *poisons);
        }
        solve_nodes = mesh.expand(cross_sections.nodes, expanded);
        cusping.tips = mesh.parts_of(cross_sections.tips);
        CmfdCoupling rebuilt = make_cmfd_coupling(mesh.solve(), solve_nodes);
        rebuilt.d_hat = std::move(coupling.d_hat);
        coupling = std::move(rebuilt);
        update.system = assemble_cmfd_system(mesh.solve(), coupling, solve_nodes, parallelism);
        return update;
    };

    EigenvalueSolution eigen = solve_eigenvalue(initial_system, options, parallelism, hook);
    if (failure.has_value()) {
        return std::unexpected(std::move(*failure));
    }
    if (stop.has_value()) {
        count_search_stop(*stop, eigen.convergence);
    }
    SteadyState steady = finish_steady_state(mesh, solve_nodes, options, thermal_power_w,
                                             initial_system, std::move(eigen), parallelism);
    steady.neighbour_states = neighbours.states();
    steady.tip_shapes = std::move(cusping.shapes);
    if (options.kernel != KernelChoice::finite_difference) { // what a transient starts from
        steady.coupling_corrections = std::move(coupling.d_hat);
        steady.kernel_history = std::move(kernel_history);
    }
    std::optional<CriticalBoronResult> boron_search;
    if (search.has_value()) {
        steady.convergence.boron_range_end_stop = search->result().stopped_at_range_end;
        boron_search = search->result();
    }
    return CoupledSteadyState{
        .steady = std::move(steady),
        .cross_sections = std::move(cross_sections),
        .thermal_hydraulics = std::move(thermal),
        .boron_search = std::move(boron_search),
        .poisons = std::move(poisons),
    };
}

} // namespace nts::couple
