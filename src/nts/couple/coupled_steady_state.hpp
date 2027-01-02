// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The steady coupled solve (TM §18.2 steps 1–4 and 6): a Picard iteration of node powers and
// node states nested in the outer iteration, the coupled pass riding on the nodal update.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <expected>
#include <optional>
#include <span>
#include <vector>

namespace nts::couple {

// TM §18.2 step 1: the layout, the initial node powers (the setting initial_power_shape), the
// thermal hydraulics at them and the cross sections at the resulting node states, with the
// input densities' absorption (TM Eq. (10.9)) under the poison option `input`.
struct CoupledStart {
    CoreLayout layout;
    std::vector<double> node_power_w;
    ThermalHydraulicState thermal_hydraulics;
    CrossSectionField cross_sections;
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<TipShape> tip_shapes = {}; // those of cross_sections (TM §8.3)
};

// Preconditions: the problem passed load_problem with the setting feedback 1.
[[nodiscard]] std::expected<CoupledStart, ThermalHydraulicFailure>
start_coupled_steady_state(const Problem& problem, const Parallelism& parallelism);

// TM §18.1: one diagnostic naming the problem input at "cross sections" and the first reflector
// node (position (i, j, k)) with κΣ_f1 + κΣ_f2 > 0, and the number of such nodes; empty when none
// (output contract §6, exit status 2).
[[nodiscard]] Diagnostics
check_reflector_fission(const Problem& problem, const CoreLayout& layout,
                        std::span<const NodeCrossSections> cross_sections);

struct CoupledSteadyState {
    // k_eff, the flux and node powers scaled to the thermal power with the final cross sections,
    // the eigenvalue convergence state (with the coupled-pass members) and the adjoint at the
    // coupled state when the setting adjoint is 1 and the solve converged.
    SteadyState steady;
    // The cross sections of the last coupled pass (the final ones), with their clamps.
    CrossSectionField cross_sections;
    // The thermal hydraulics of the last coupled pass (the start's when no pass ran).
    ThermalHydraulicState thermal_hydraulics;
    // The critical boron search, when the setting critical_boron_search is 1 (TM §6.3).
    std::optional<CriticalBoronResult> boron_search;
    // Present exactly when the poison option is not none: with `equilibrium` those of the last
    // poison update (zeros when none ran), with `input` the input densities.
    std::optional<PoisonDensities> poisons;
};

// TM §18.2 steps 2–4 and 6 from `start`. With every kernel the eigenvalue hook runs at each
// nodal-update point (TM §6.1): the nodal update when the kernel is nodal; the node powers of the
// current flux normalized to the thermal power, relaxed P ← ω P_new + (1 − ω) P_old (Dem
// Eq. (6.26), ω the setting power_relaxation); solve_thermal_hydraulics from the previous pass;
// δ_ρ = max_m |Δρ_m|/ρ_m,new and δ_TD = max_m |ΔT_D|/T_D,new over all nodes; the cross sections
// at the new node states; D̃ from make_cmfd_coupling with the current D̂ kept; reassembly.
// Converged when TM Eq. (4.10) holds at the outer iteration directly after a coupled pass whose
// two field changes were ≤ field_tolerance and, with the critical boron search, whose boron step
// passed the boron test. With the search (TM §6.3, §18.2 step 3 item 5) the boron step follows the
// thermal hydraulics of each pass: the boron of every node state is the search's boron, from the
// start (the stated inlet boron) and after every thermal-hydraulic solve, and the cross sections
// are evaluated after the step; a range-end stop ends the solve not converged with
// convergence.boron_range_end_stop set. With the poison option `equilibrium` the densities start
// at zero and the poison update (TM Eq. (10.3)) is item 4 of the pass (TM §18.2 step 3), after
// the thermal-hydraulic solve and before the boron step, from the flux scaled to the thermal power
// with the cross sections it was computed with (the scale of the pass's node powers); with
// `input` the input densities are held. The poison absorption of the current densities (TM
// Eq. (10.9)) is added to every evaluation of the cross sections. The stopping point's poison
// update is recorded. A sub-solve failure stops the solve and is returned.
// With `step` the poisons are those after a time step (TM §18.7), whatever the poison option: the
// update of the pass is poison_update from step->start, whose absorption start.cross_sections
// holds. The result is bit-for-bit the same for every thread count. Preconditions: start made for
// `problem`; check_solvable and check_reflector_fission empty for start.cross_sections.
[[nodiscard]] std::expected<CoupledSteadyState, ThermalHydraulicFailure>
solve_coupled_steady_state(const Problem& problem, CoupledStart start,
                           const Parallelism& parallelism, const PoisonStep* step = nullptr);

} // namespace nts::couple
