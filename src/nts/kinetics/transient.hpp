// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The transient with stated node states (TM §11.1–§11.7): rod and boron schedules, theta method
// with exponential transform, analytic precursors, one fixed-source problem per step, and the
// coupling corrections of the nodal kernels updated when the cross sections have moved; with an
// adjoint flux, the reactivity and the point-kinetics parameters of every level (TM §9.2, §9.3).

#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/reactivity.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/poisons.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace nts::kinetics {

// The adjoint-weighted edits of one level (output contract §5c).
struct AdjointEdits {
    Reactivity reactivity;
    PointKineticsParameters point_kinetics;
    double amplitude = 0.0; // F(t_n) / F(0)
};

// Entry n of the history (output contract §5c): entry 0 is the steady state, entry n the end of
// step n. Knob values are those before a jump at that time.
struct TransientLevel {
    double time_s = 0.0;
    double power_w = 0.0;  // Σ_m V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2)
    double step_s = 0.0;   // 0 at entry 0
    double theta = 0.0;    // θ of the step, 1 after a jump; 0 at entry 0
    double residual = 0.0; // δ_2 of TM Eq. (11.9), from the returned flux; 0 at entry 0
    std::int64_t linear_iterations = 0;
    std::int64_t nodal_updates = 0; // of the step (TM §11.7)
    std::int64_t clamped_nodes = 0; // node-axis clamps at the node states of this level
    double boron_change_ppm = 0.0;
    std::vector<double> rod_bank_position; // steps, per rod bank; empty without banks
    // Present in every entry or in none: with a converged adjoint of the steady state.
    std::optional<AdjointEdits> edits;
};

// The fields at a requested time, per node of the input (problem input contract §3).
struct TransientFields {
    double time_s = 0.0;
    std::vector<double> power_w; // per node
    std::vector<double> flux;    // unknown_index layout, cm^-2 s^-1
};

struct Transient {
    std::vector<TransientLevel> history; // accepted levels, entry 0 included
    std::vector<TransientFields> fields; // the field times reached, in order
    bool converged = false;              // every step up to the end was accepted
    // The step that was not accepted and the time it would have ended at; 0 when converged.
    std::int64_t failed_step = 0;
    double failed_time_s = 0.0;
    std::int64_t non_positive_flux_steps = 0; // accepted steps with a flux entry <= 0
    // Over the nodal updates of the accepted steps (output contract §6).
    std::int64_t skipped_face_updates = 0;
    double largest_coupling_correction_ratio = 0.0;
    // The largest relative change of a node's power by the last nodal update of an accepted step.
    double largest_nodal_power_change = 0.0;
};

// Advances the core from `steady` through the time levels of the problem's transient options.
// Every step: knobs at the level; the node states `node_states` with the boron change added; cross
// sections there with the delayed-fraction ratios (Problem::delayed_fraction_ratio) and the poison
// densities `poisons` held fixed; TM Eq. (11.7) on the nodal mesh with the current D̂, solved by
// solve_inner from φ^{n-1} e^{αΔt} until δ_2 <= step_residual_tolerance (at once when it holds
// already). With a nodal kernel and removal cross sections that have changed by
// nodal_update_threshold since the last update, new D̂ by TM §11.6 and the system solved again until
// no node power changes by more than nodal_update_tolerance. Then R^n by (11.8) with the defect of
// the solve and the precursors by (11.4).
// A step after a jump takes θ = 1; it and the first step take α = 0 and the linear source. α = 0
// also after a step whose size differs from the one before by more than transform_step_ratio_limit,
// and the linear source when it is longer by more.
// A step ends the transient, not converged, and nothing of it is kept: when its residual stays
// above the tolerance after step_iteration_limit iterations of one solve, when its node powers
// still change after nodal_update_limit updates, or when a flux entry is not finite. Bit-for-bit
// the same for every thread count. Preconditions: problem.input.transient is set, feedback is 0;
// steady.convergence.converged, with coupling_corrections and kernel_history exactly with a nodal
// kernel; node_states holds one state per node, those the steady state was solved at; poisons is
// present exactly when the poison option is not none.
[[nodiscard]] Transient solve_transient(const Problem& problem, const SteadyState& steady,
                                        std::span<const NodeState> node_states,
                                        const std::optional<PoisonDensities>& poisons,
                                        const Parallelism& parallelism);

} // namespace nts::kinetics
