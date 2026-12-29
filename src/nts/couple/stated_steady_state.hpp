// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The steady state with stated node states (feedback 0) and updates at the nodal-update points:
// the critical boron search (TM §6.3), the equilibrium poison update (TM §10.2), or both.

#include "nts/common/parallel.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <optional>
#include <vector>

namespace nts::couple {

struct StatedSteadyState {
    // At the final boron and densities; convergence carries the boron and poison members.
    SteadyState steady;
    // The final cross sections, the poison absorption (TM Eq. (10.9)) included.
    CrossSectionField cross_sections;
    // The stated node states, their boron the search's final boron when the search is on.
    std::vector<NodeState> node_states;
    // Present exactly when critical_boron.search.
    std::optional<CriticalBoronResult> search;
    // Present exactly when the poison option is not none: with `equilibrium` those of the last
    // poison update (zeros when none ran), with `input` the input densities.
    std::optional<PoisonDensities> poisons;
};

// The steady state of solve_steady_state with updates at every nodal-update point (TM §6.1),
// with every kernel, in this order: the nodal update when the kernel is nodal (D̂ from the flux
// and the cross sections it was computed with); with the poison option `equilibrium`, the poison
// update (TM Eq. (10.3)) from that flux scaled to the thermal power by TM Eq. (3.10) with those
// cross sections; with the search, the boron step (TM §6.3) and the boron of every node state set
// to the search's. Then the cross sections at the node states (evaluated again only when the boron
// changed), the poison absorption of the current densities added (TM Eq. (10.9)), D̃ from
// make_cmfd_coupling with the current D̂ kept, and the reassembly. The densities start at zero
// with `equilibrium` and are the input densities, from the start, with `input`. The search starts
// at the stated boron (uniform by problem input contract §10 items 11 and 14). A range-end stop
// With `step` the poisons are those after a time step (TM §18.7) from step->start, whatever the
// poison option. A range-end stop
// ends the solve not converged with convergence.boron_range_end_stop set; the stopping point's
// boron step and poison update are recorded. Bit-for-bit the same for every thread count.
// Preconditions: load_problem passed with feedback 0, and critical_boron.search or the poison
// option `equilibrium`; check_solvable empty for the cross sections at the stated node states.
[[nodiscard]] StatedSteadyState solve_stated_with_updates(const Problem& problem,
                                                          const Parallelism& parallelism,
                                                          const PoisonStep* step = nullptr);

} // namespace nts::couple
