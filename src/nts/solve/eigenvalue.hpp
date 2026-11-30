// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The steady-state eigenvalue of the CMFD system: Wielandt-shifted inverse iteration
// (TM §4.4-§4.6, Eqs. (4.8)-(4.10)), with the nodal update of the coupling corrections for the
// nodal kernels (TM §6.1).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/inner_solve.hpp"

#include <Eigen/Core>

#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <vector>

namespace nts {

// The convergence state of one eigenvalue solve (output contract §6, `convergence/`).
// The changes are dimensionless.
struct ConvergenceState {
    bool converged = false;
    std::int64_t outer_iterations = 0;
    std::int64_t inner_iterations = 0;       // BiCGSTAB iterations summed over all outer iterations
    std::int64_t nodal_updates = 0;          // 0 for the finite-difference kernel
    std::int64_t skipped_face_updates = 0;   // face-group updates skipped, summed over the run
    std::int64_t dominance_loss_faces = 0;   // face-group pairs with |D̂| > D̃, last update
    double eigenvalue_change = 0.0;          // δ_k of the last outer iteration, TM Eq. (4.10)
    double fission_source_l2_change = 0.0;   // δ_L2 of the last outer iteration
    double fission_source_linf_change = 0.0; // δ_L∞, over nodes with νΣ_f > 0
    double residual = 0.0; // ‖Mφ − λFφ‖₂ / ‖λFφ‖₂ at the returned flux and eigenvalue, λ = 1/k
    double coupling_correction_change = 0.0; // largest D̂ change of the last nodal update
};

// The result of a nodal update (TM §6.1 step 4–5): the record and the CMFD system rebuilt with
// the new D̂.
struct NodalUpdate {
    NodalUpdateRecord record;
    CmfdSystem system;
};

// Performs the nodal update for the flux (unknown_index layout, sign normalised) and eigenvalue
// k_eff of the current outer iteration, and returns the rebuilt system.
using NodalUpdateHook = std::function<NodalUpdate(std::span<const double> flux, double k_eff)>;

struct EigenvalueSolution {
    double k_eff = 0.0;       // the eigenvalue of the last outer iteration
    std::vector<double> flux; // unknown_index layout; arbitrary amplitude, Σ Fφ > 0
    ConvergenceState convergence;
    // The system of the last nodal update (TM §6.1), the one the residual is taken on; empty when
    // no nodal update ran, the input system then being the final one.
    std::optional<CmfdSystem> final_system;
};

// TM Eqs. (4.8)-(4.10), starting from φ = 1 in every unknown and k = 1. Each outer iteration:
// k_s = k + options.wielandt_shift; A = M − F / k_s; ψ = F φ; solve
// A φ' = (1/k − 1/k_s) ψ by solve_inner from φ (reduction options.inner_reduction, limit
// options.inner_iteration_limit, system.layout); ψ' = F φ'; γ = ⟨ψ', ψ⟩ / ⟨ψ', ψ'⟩;
// 1/k' = 1/k_s + γ (1/k − 1/k_s); then the tests of Eq. (4.10) against
// options.eigenvalue_tolerance, fission_source_l2_tolerance and fission_source_linf_tolerance
// (δ_L∞ over nodes with a non-zero entry in F, both group rows; TM Eq. (4.10)). φ is not rescaled
// between iterations.
//
// Without `nodal_update` (finite-difference kernel, TM §4.6): stops when all three tests hold
// (converged) or after options.outer_iteration_limit iterations (not converged).
//
// With `nodal_update` (nodal kernels, TM §6.1): after each outer iteration, if the tests hold
// and the previous iteration was a nodal update, the solve is converged. If the tests hold
// otherwise, or if nodal_update_period outer iterations have passed since the start or the last
// update, a nodal update is performed and the system is rebuilt from it. The outer iteration
// limit counts all iterations; reaching it ends the solve not converged, also right after an
// update. The residual uses the last system, returned as final_system.
// Products with M and F run in row blocks and every inner product, norm and largest change is a
// deterministic reduction (vector_block_size entries per block) on `parallelism`'s threads; the
// solution and convergence state are bit-for-bit the same for every thread count.
// Preconditions: M and F square of the same size, F has a non-zero entry, system.layout made for
// the same reactor.
[[nodiscard]] EigenvalueSolution solve_eigenvalue(const CmfdSystem& system,
                                                  const SolverOptions& options,
                                                  const Parallelism& parallelism,
                                                  const NodalUpdateHook& nodal_update = {});

} // namespace nts
