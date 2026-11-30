// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/eigenvalue.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/inner_solve.hpp"

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// num / den for the convergence measures: 0 when the numerator is 0, +inf when the
// denominator is not positive (no division by zero, so the FP traps stay quiet).
[[nodiscard]] double safe_ratio(double numerator, double denominator) {
    if (numerator == 0.0) {
        return 0.0;
    }
    if (denominator <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return numerator / denominator;
}

// Nodes whose row of F is non-zero (nodes with νΣ_f > 0), in increasing order.
[[nodiscard]] std::vector<std::size_t> fissile_nodes(const SparseMatrix& production) {
    const std::size_t node_count = static_cast<std::size_t>(production.rows()) / energy_group_count;
    std::vector<bool> has_production(node_count, false);
    for (Eigen::Index outer = 0; outer < production.outerSize(); ++outer) {
        for (SparseMatrix::InnerIterator it(production, outer); it; ++it) {
            if (it.value() != 0.0) {
                has_production[static_cast<std::size_t>(it.row()) / energy_group_count] = true;
            }
        }
    }
    std::vector<std::size_t> nodes;
    for (std::size_t node = 0; node < node_count; ++node) {
        if (has_production[node]) {
            nodes.push_back(node);
        }
    }
    return nodes;
}

// Σ v_i, summed in the deterministic block order of deterministic_sum.
[[nodiscard]] double sum_of(const Eigen::VectorXd& v, const Parallelism& parallelism) {
    return deterministic_sum(parallelism, static_cast<std::size_t>(v.size()), vector_block_size,
                             [&v](std::size_t i) { return v[static_cast<Eigen::Index>(i)]; });
}

// TM Eq. (4.10): the largest relative change of the fission source over the fissile nodes, both
// group rows of each node: Fᵀ has the non-zero row (n,1) = νΣ_f2 w_{n,0} when νΣ_f1 = 0, while the
// forward row (n,1) is zero. A row with zero numerator counts 0. Max over blocks of
// node_block_size.
[[nodiscard]] double fissile_linf_change(const Eigen::VectorXd& psi_new, const Eigen::VectorXd& psi,
                                         const std::vector<std::size_t>& fissile,
                                         const Parallelism& parallelism) {
    return reduce_blocks(
        parallelism, fissile.size(), node_block_size, 0.0,
        [&psi_new, &psi, &fissile](BlockRange range) {
            double linf = 0.0;
            for (std::size_t i = range.begin; i < range.end; ++i) {
                for (std::size_t group = 0; group < energy_group_count; ++group) {
                    const auto row = static_cast<Eigen::Index>(unknown_index(fissile[i], group));
                    const double change = std::abs(psi_new[row] - psi[row]);
                    linf = std::max(linf, safe_ratio(change, std::abs(psi_new[row])));
                }
            }
            return linf;
        },
        [](double a, double b) { return std::max(a, b); });
}

} // namespace

EigenvalueSolution solve_eigenvalue(const CmfdSystem& system, const SolverOptions& options,
                                    const Parallelism& parallelism,
                                    const NodalUpdateHook& nodal_update) {
    NTS_ASSERT(system.migration.rows() == system.migration.cols(), "M must be square");
    NTS_ASSERT(system.production.rows() == system.migration.rows() &&
                   system.production.cols() == system.migration.cols(),
               "F must have the shape of M");
    NTS_ASSERT(system.migration.rows() % static_cast<Eigen::Index>(energy_group_count) == 0,
               "the unknowns must come in groups of two per node");
    NTS_ASSERT(system.production.nonZeros() > 0, "F must have a non-zero entry");
    NTS_ASSERT(options.outer_iteration_limit >= 1, "at least one outer iteration is needed");
    NTS_ASSERT(!nodal_update || options.nodal_update_period >= 1,
               "the nodal update period must be at least one outer iteration");

    // The system in use: `system` until the first nodal update, then the rebuilt one (TM §6.1).
    // F does not depend on D̂, so `fissile` holds for every system.
    const std::vector<std::size_t> fissile = fissile_nodes(system.production);
    const auto n = static_cast<Eigen::Index>(system.migration.rows());
    const CmfdSystem* active = &system;
    std::optional<CmfdSystem> rebuilt;
    Eigen::VectorXd phi = Eigen::VectorXd::Ones(n);
    double k = 1.0;
    // Outer iterations since the start or the last nodal update, and whether the previous outer
    // iteration was a nodal update.
    std::int64_t since_update = 0;
    bool after_update = false;

    EigenvalueSolution solution;
    ConvergenceState& conv = solution.convergence;
    while (!conv.converged && conv.outer_iterations < options.outer_iteration_limit) {
        ++conv.outer_iterations;
        const SparseMatrix& m = active->migration;
        const SparseMatrix& f = active->production;
        // TM Eq. (4.8): Wielandt shift k_s = k + δk; A = M − F/k_s.
        const double inv_k = 1.0 / k;
        const double k_s = k + options.wielandt_shift;
        NTS_ASSERT(k_s > 0.0, "the shifted eigenvalue must be positive");
        const double inv_k_s = 1.0 / k_s;
        const SparseMatrix a = m - (inv_k_s * f);
        Eigen::VectorXd psi;
        parallel_multiply(f, phi, psi, parallelism);
        const Eigen::VectorXd rhs = (inv_k - inv_k_s) * psi;

        Eigen::VectorXd phi_new = phi;
        const InnerSolveResult inner =
            solve_inner(active->layout, a, rhs, phi_new, options.inner_reduction,
                        options.inner_iteration_limit, parallelism);
        conv.inner_iterations += inner.iterations;

        // TM Eq. (4.8): γ = ⟨ψ', ψ⟩ / ⟨ψ', ψ'⟩ and 1/k' = 1/k_s + γ (1/k − 1/k_s).
        Eigen::VectorXd psi_new;
        parallel_multiply(f, phi_new, psi_new, parallelism);
        const double overlap = parallel_dot(psi_new, psi, parallelism);
        const double self = parallel_dot(psi_new, psi_new, parallelism);
        NTS_ASSERT(self > 0.0, "the fission source of the new flux must not vanish");
        const double gamma = overlap / self;
        const double inv_k_new = inv_k_s + (gamma * (inv_k - inv_k_s));
        NTS_ASSERT(inv_k_new > 0.0, "the Wielandt eigenvalue must be positive");
        const double k_new = 1.0 / inv_k_new;

        // TM Eq. (4.10).
        conv.eigenvalue_change = std::abs(k_new - k);
        const double l2_norm_overlap = overlap > 0.0 ? std::sqrt(overlap) : 0.0;
        const Eigen::VectorXd psi_change = psi_new - psi;
        conv.fission_source_l2_change = safe_ratio(
            std::sqrt(parallel_dot(psi_change, psi_change, parallelism)), l2_norm_overlap);
        conv.fission_source_linf_change = fissile_linf_change(psi_new, psi, fissile, parallelism);
        const bool tests_hold =
            conv.eigenvalue_change < options.eigenvalue_tolerance &&
            conv.fission_source_l2_change < options.fission_source_l2_tolerance &&
            conv.fission_source_linf_change < options.fission_source_linf_tolerance;

        phi = phi_new;
        k = k_new;
        ++since_update;
        conv.converged = false;
        bool updated = false;
        if (!nodal_update) {
            conv.converged = tests_hold;
        } else if (tests_hold && after_update) {
            conv.converged = true;
        } else if (tests_hold || since_update >= options.nodal_update_period) {
            // The hook takes the sign-normalised flux: D̂ is invariant under a sign change of φ.
            Eigen::VectorXd flux_for_update = phi;
            if (sum_of(psi_new, parallelism) < 0.0) {
                flux_for_update = -flux_for_update;
            }
            NodalUpdate update = nodal_update(
                std::span<const double>(flux_for_update.data(),
                                        static_cast<std::size_t>(flux_for_update.size())),
                k);
            ++conv.nodal_updates;
            conv.skipped_face_updates += update.record.skipped_face_updates;
            conv.dominance_loss_faces = update.record.dominance_loss_faces;
            conv.coupling_correction_change = update.record.largest_change;
            rebuilt = std::move(update.system);
            active = &*rebuilt;
            since_update = 0;
            updated = true;
        }
        after_update = updated;
    }

    // Final residual ‖Mφ − λFφ‖₂ / ‖λFφ‖₂ with λ = 1/k (TM §4.6), on the last system.
    const double lambda = 1.0 / k;
    Eigen::VectorXd m_phi;
    parallel_multiply(active->migration, phi, m_phi, parallelism);
    Eigen::VectorXd f_phi;
    parallel_multiply(active->production, phi, f_phi, parallelism);
    const Eigen::VectorXd lambda_f_phi = lambda * f_phi;
    const Eigen::VectorXd residual = m_phi - lambda_f_phi;
    solution.convergence.residual =
        safe_ratio(std::sqrt(parallel_dot(residual, residual, parallelism)),
                   std::sqrt(parallel_dot(lambda_f_phi, lambda_f_phi, parallelism)));
    solution.k_eff = k;
    // While k_s lies below the eigenvalue, A is indefinite and each solve flips the sign of φ;
    // Eq. (4.9) is invariant under that. Return the eigenvector with a positive total fission
    // source.
    if (sum_of(f_phi, parallelism) < 0.0) {
        phi = -phi;
    }
    solution.final_system = std::move(rebuilt);
    solution.flux.assign(phi.data(), phi.data() + phi.size());
    return solution;
}

} // namespace nts
