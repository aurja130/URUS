// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The inner iteration of TM §4.5: BiCGSTAB (PARCS §3.2.1) preconditioned by BILU3D (PARCS
// §3.2.3–3.2.6), on the shifted CMFD system of TM Eq. (4.8).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"

#include <Eigen/Core>

#include <cstdint>

namespace nts {

// y = A x. Rows run in work blocks of vector_block_size rows on `parallelism`'s threads; each row
// sums its stored entries in storage order from 0.0, so y is the same for every thread count.
// y is resized to A's row count. Preconditions (asserted): A compressed, x.size() == A's column
// count, &x != &y.
void parallel_multiply(const SparseMatrix& a, const Eigen::VectorXd& x, Eigen::VectorXd& y,
                       const Parallelism& parallelism);

// ⟨x, y⟩ = Σ x_i y_i by deterministic_sum in work blocks of vector_block_size entries.
// Precondition (asserted): x.size() == y.size().
[[nodiscard]] double parallel_dot(const Eigen::VectorXd& x, const Eigen::VectorXd& y,
                                  const Parallelism& parallelism);

// The result of one linear solve (TM §4.5). Residual norms are ‖b − A x‖₂, the final one
// recomputed from the returned x.
struct InnerSolveResult {
    std::int64_t iterations = 0;
    double initial_residual = 0.0;
    double final_residual = 0.0;
    // True when BiCGSTAB met a zero denominator with a non-zero residual (ρ_i = 0, ω_{i−1} = 0,
    // (r̂₀, v_i) = 0 or (t, t) = 0) and stopped at its current iterate before the reduction or
    // the limit.
    bool breakdown = false;
};

// Solves A x = b from the given x by BiCGSTAB as listed in PARCS §3.2.1, with the BILU3D
// preconditioner of A built for this call (Bilu3d). Iteration i counts one full step (both
// half-steps). Stops after the first step whose recurrence residual satisfies
// ‖r_i‖₂ <= reduction · ‖b − A x₀‖₂, or after `iteration_limit` steps (TM §4.5). Zero
// denominators: s = 0 makes x + α ŷ the solution and the solve ends there; ρ_i = 0,
// ω_{i−1} = 0, (r̂₀, v_i) = 0 or (t, t) = 0 ends it at the current x with `breakdown`. A zero
// starting residual returns at once with 0 iterations; b = 0 (every entry) with a non-zero
// residual sets x = 0, the solution, with 0 iterations.
// Inner products and norms are deterministic reductions in work blocks of vector_block_size
// entries; the matrix-vector products run in row blocks; the result is bit-for-bit the same for
// every thread count.
// Preconditions (asserted): A square with 2 · node count rows for `layout`, with entries only
// where CmfdSystem says (the 2 × 2 block of each node and the same-group entry of each
// neighbour); b and x of that size; 0 < reduction < 1; iteration_limit >= 1.
[[nodiscard]] InnerSolveResult solve_inner(const CmfdLayout& layout, const SparseMatrix& a,
                                           const Eigen::VectorXd& b, Eigen::VectorXd& x,
                                           double reduction, std::int64_t iteration_limit,
                                           const Parallelism& parallelism);

} // namespace nts
