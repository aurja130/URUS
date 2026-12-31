// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/poisons.hpp"

#include <span>

namespace nts::couple {

// The steady state a transient with held power starts from.
struct HeldStart {
    const SteadyState* steady = nullptr;            // never null
    const PoisonDensities* poisons = nullptr;       // never null, all four densities
    std::span<const NodeState> node_states;         // at which it was solved, one boron
    const ThermalHydraulicState* thermal = nullptr; // with feedback 1, else null
};

// The transient whose power is held by boron (TM §18.7): at every time level of the transient
// options the steady state at the power of the schedule, critical at the eigenvalue of the start,
// with the poisons after the step from the level before. The step after a jump of a knob takes θ
// = 1. A level that does not converge, or whose thermal hydraulics fails, ends the transient, not
// converged, with the levels before it. Bit-for-bit the same for every thread count.
// Preconditions: problem.input.transient is set with moving poisons and the power held; the start
// is converged and solved for `problem`.
[[nodiscard]] kinetics::Transient solve_power_held(const Problem& problem, const HeldStart& start,
                                                   const Parallelism& parallelism,
                                                   const kinetics::LevelObserver& observer = {});

} // namespace nts::couple
