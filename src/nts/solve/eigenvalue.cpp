// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/eigenvalue.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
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
#include <tuple>
#include <utility>
#include <vector>

namespace nts {
namespace {

// Extra inner solves per outer iteration before a non-positive fission source stops the solve
// (TM §4.7, positivity continuation), and inner solves allowed for the bound vector w.
constexpr std::int64_t positivity_continuation_limit = 20;
constexpr std::int64_t bound_vector_solve_limit = 20;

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

// TM §4.7, M-matrix test: M has no positive off-diagonal entry.
[[nodiscard]] bool has_no_positive_off_diagonal(const SparseMatrix& migration) {
    for (Eigen::Index outer = 0; outer < migration.outerSize(); ++outer) {
        for (SparseMatrix::InnerIterator it(migration, outer); it; ++it) {
            if (it.row() != it.col() && it.value() > 0.0) {
                return false;
            }
        }
    }
    return true;
}

// ψ_m of TM Eq. (4.11): the sum over both group rows of fissile node `node`.
[[nodiscard]] double node_sum(const Eigen::VectorXd& psi, std::size_t node) {
    double sum = 0.0;
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        sum += psi[static_cast<Eigen::Index>(unknown_index(node, group))];
    }
    return sum;
}

// TM §4.7: the fission source is positive when ψ'_m > 0 at every fissile node and ⟨ψ', ψ⟩ > 0,
// so that γ > 0 and 1/k' > 0.
[[nodiscard]] bool fission_source_positive(const Eigen::VectorXd& psi_new, double overlap,
                                           const std::vector<std::size_t>& fissile,
                                           const Parallelism& parallelism) {
    if (!(overlap > 0.0)) {
        return false;
    }
    const std::int64_t non_positive = reduce_blocks(
        parallelism, fissile.size(), node_block_size, std::int64_t{0},
        [&psi_new, &fissile](BlockRange range) {
            std::int64_t count = 0;
            for (std::size_t i = range.begin; i < range.end; ++i) {
                if (!(node_sum(psi_new, fissile[i]) > 0.0)) {
                    ++count;
                }
            }
            return count;
        },
        [](std::int64_t a, std::int64_t b) { return a + b; });
    return non_positive == 0;
}

} // namespace

namespace detail {

bool continue_until_positive(const CmfdSystem& system, const SparseMatrix& a,
                             const Eigen::VectorXd& rhs, const std::vector<std::size_t>& fissile,
                             const SolverOptions& options, const Parallelism& parallelism,
                             const Eigen::VectorXd& psi, Eigen::VectorXd& phi_new,
                             Eigen::VectorXd& psi_new, double& overlap,
                             std::int64_t& inner_iterations) {
    std::int64_t continuations = 0;
    while (!fission_source_positive(psi_new, overlap, fissile, parallelism)) {
        if (continuations == positivity_continuation_limit) {
            return false;
        }
        ++continuations;
        const InnerSolveResult inner =
            solve_inner(system.layout, a, rhs, phi_new, options.inner_reduction,
                        options.inner_iteration_limit, parallelism);
        inner_iterations += inner.iterations;
        parallel_multiply(system.production, phi_new, psi_new, parallelism);
        overlap = parallel_dot(psi_new, psi, parallelism);
    }
    return true;
}

} // namespace detail

namespace {

// One outer iteration's eigenvalue bracket: the lowest and highest row or node estimate, and the
// number of rows or nodes at which the estimate is not defined. Such an iteration has no bracket.
struct NodeBounds {
    double lowest = std::numeric_limits<double>::infinity();
    double highest = -std::numeric_limits<double>::infinity();
    std::int64_t undefined = 0;
};

[[nodiscard]] NodeBounds node_bounds(const Eigen::VectorXd& psi, const Eigen::VectorXd& psi_new,
                                     const std::vector<std::size_t>& fissile, double inv_k,
                                     double inv_k_s, const Parallelism& parallelism) {
    return reduce_blocks(
        parallelism, fissile.size(), node_block_size, NodeBounds{},
        [&psi, &psi_new, &fissile, inv_k, inv_k_s](BlockRange range) {
            NodeBounds bounds;
            for (std::size_t i = range.begin; i < range.end; ++i) {
                const double psi_m = node_sum(psi, fissile[i]);
                const double psi_new_m = node_sum(psi_new, fissile[i]);
                if (!(psi_m > 0.0) || !(psi_new_m > 0.0)) {
                    ++bounds.undefined;
                    continue;
                }
                const double inv_k_m = inv_k_s + ((inv_k - inv_k_s) * (psi_m / psi_new_m));
                if (!(inv_k_m > 0.0)) {
                    ++bounds.undefined;
                    continue;
                }
                const double k_m = 1.0 / inv_k_m;
                bounds.lowest = std::min(bounds.lowest, k_m);
                bounds.highest = std::max(bounds.highest, k_m);
            }
            return bounds;
        },
        [](NodeBounds a, const NodeBounds& b) {
            return NodeBounds{.lowest = std::min(a.lowest, b.lowest),
                              .highest = std::max(a.highest, b.highest),
                              .undefined = a.undefined + b.undefined};
        });
}

// Rows of F with a non-zero entry: the rows on which G = F M⁻¹ can be non-zero (TM §4.7).
[[nodiscard]] std::vector<bool> fission_row_mask(const SparseMatrix& production) {
    std::vector<bool> mask(static_cast<std::size_t>(production.rows()), false);
    for (Eigen::Index outer = 0; outer < production.outerSize(); ++outer) {
        for (SparseMatrix::InnerIterator it(production, outer); it; ++it) {
            if (it.value() != 0.0) {
                mask[static_cast<std::size_t>(it.row())] = true;
            }
        }
    }
    return mask;
}

// TM §4.7, bound vector: w > 0 with M w ≥ 1. With no positive off-diagonal entry in M this proves
// M a nonsingular M-matrix, and M⁻¹ v ≤ ‖v‖∞ w for v ≥ 0. Solves M w = 1 from the given w (the
// previous matrix's, or ones) until w > 0 and M w > 0, then scales w to min(M w) = 1. Returns F w,
// or nothing when bound_vector_solve_limit solves do not reach that; the inner iterations are
// added to inner_iterations.
[[nodiscard]] std::optional<Eigen::VectorXd>
bound_vector(const CmfdSystem& system, const SolverOptions& options, const Parallelism& parallelism,
             Eigen::VectorXd& w, std::int64_t& inner_iterations) {
    const Eigen::VectorXd ones = Eigen::VectorXd::Ones(w.size());
    Eigen::VectorXd m_w;
    for (std::int64_t solves = 0;; ++solves) {
        parallel_multiply(system.migration, w, m_w, parallelism);
        const double lowest = m_w.minCoeff();
        if (w.allFinite() && w.minCoeff() > 0.0 && lowest > 0.0 && std::isfinite(lowest)) {
            w /= lowest;
            Eigen::VectorXd f_w;
            parallel_multiply(system.production, w, f_w, parallelism);
            return f_w;
        }
        if (solves == bound_vector_solve_limit) {
            return std::nullopt;
        }
        const InnerSolveResult inner =
            solve_inner(system.layout, system.migration, ones, w, options.inner_reduction,
                        options.inner_iteration_limit, parallelism);
        inner_iterations += inner.iterations;
    }
}

// TM Eq. (4.11): the bracket of the flux phi_new, with z = Mφ', over the fission rows i (those of
// `fission_rows`):
//   min_i (ψ'_i − ‖z_n⁺‖∞ (Fw)_i)/z_i ≤ k_0 ≤ max_i (ψ'_i + ‖z_n⁻‖∞ (Fw)_i)/z_i,
// where z_n⁺ and z_n⁻ are the positive and negative parts of z on the other rows. With `f_w` (F w
// of a bound vector w > 0 with M w ≥ 1) the correction terms are included and the bracket is a
// bound. Without it (nullptr) they are dropped: min_i ψ'_i/z_i to max_i ψ'_i/z_i is an estimate,
// not a bound (1.10). A fission row with z_i ≤ 0 or non-finite is undefined. The lower bound is at
// least 0.
[[nodiscard]] NodeBounds
fission_row_bounds(const SparseMatrix& migration, const Eigen::VectorXd& phi_new,
                   const Eigen::VectorXd& psi_new, const std::vector<bool>& fission_rows,
                   const Eigen::VectorXd* f_w, const Parallelism& parallelism) {
    Eigen::VectorXd z;
    parallel_multiply(migration, phi_new, z, parallelism);
    double positive_part = 0.0;
    double negative_part = 0.0;
    if (f_w != nullptr) {
        for (Eigen::Index i = 0; i < z.size(); ++i) {
            if (!fission_rows[static_cast<std::size_t>(i)]) {
                positive_part = std::max(positive_part, z[i]);
                negative_part = std::max(negative_part, -z[i]);
            }
        }
    }
    NodeBounds bounds;
    for (Eigen::Index i = 0; i < z.size(); ++i) {
        if (!fission_rows[static_cast<std::size_t>(i)]) {
            continue;
        }
        if (!(z[i] > 0.0) || !std::isfinite(z[i])) {
            ++bounds.undefined;
            continue;
        }
        const double low = f_w == nullptr ? psi_new[i] : psi_new[i] - (positive_part * (*f_w)[i]);
        const double high = f_w == nullptr ? psi_new[i] : psi_new[i] + (negative_part * (*f_w)[i]);
        bounds.lowest = std::min(bounds.lowest, low / z[i]);
        bounds.highest = std::max(bounds.highest, high / z[i]);
    }
    if (!std::isfinite(bounds.highest) ||
        (f_w != nullptr && (!std::isfinite(positive_part) || !std::isfinite(negative_part)))) {
        ++bounds.undefined;
    }
    bounds.lowest = std::max(bounds.lowest, 0.0);
    return bounds;
}

// The Wielandt shift of one outer iteration: k_s and 1/k_s (0 for the unshifted iteration).
struct WielandtShift {
    double k_s = 0.0;
    double inv_k_s = 0.0;
};

[[nodiscard]] WielandtShift wielandt_shift(WielandtShiftRule rule, double k, double k_hi,
                                           double delta_k) {
    if (rule == WielandtShiftRule::parcs) {
        // TM Eq. (4.8) with the PARCS shift k_s = k + δk (§4.4).
        const double k_s = k + delta_k;
        NTS_ASSERT(k_s > 0.0, "the shifted eigenvalue must be positive");
        return {.k_s = k_s, .inv_k_s = 1.0 / k_s};
    }
    // TM Eq. (4.12): k_s = max(k_hi, k) + δk. k_hi is +inf when the bracket held gives no bound
    // (the first outer iteration of a solve, or an undefined bracket after a nodal update), so the
    // shift is then +inf: the unshifted power iteration, 1/k_s = 0.
    const double k_s = std::max(k_hi, k) + delta_k;
    return {.k_s = k_s, .inv_k_s = std::isinf(k_s) ? 0.0 : 1.0 / k_s};
}

// TM Eq. (4.9): γ = ⟨ψ', ψ⟩ / ⟨ψ', ψ'⟩ and 1/k' = 1/k_s + γ (1/k − 1/k_s), with
// overlap = ⟨ψ', ψ⟩ and self = ⟨ψ', ψ'⟩. [OURS] TM §4.4: 0 when k' is not positive and finite
// (ψ' = 0, or 1/k' ≤ 0 when ψ' points against ψ), the eigenvalue stop; reachable under PARCS's
// rule, since the positivity check of the safeguarded rule makes ⟨ψ', ψ⟩ > 0.
[[nodiscard]] double rayleigh_eigenvalue(double overlap, double self, double inv_k,
                                         double inv_k_s) {
    if (!(self > 0.0)) {
        return 0.0;
    }
    const double inv_k_new = inv_k_s + ((overlap / self) * (inv_k - inv_k_s));
    if (!(inv_k_new > 0.0)) {
        return 0.0;
    }
    const double k_new = 1.0 / inv_k_new;
    return std::isfinite(k_new) ? k_new : 0.0;
}

// TM Eq. (4.10): records the three changes of the outer iteration in conv and returns whether
// the tests hold. A stopped iteration (positivity or eigenvalue stop) has an infinite eigenvalue
// change.
[[nodiscard]] bool measure_changes(bool stopped, double k_new, double k,
                                   const Eigen::VectorXd& psi_new, const Eigen::VectorXd& psi,
                                   double overlap, const std::vector<std::size_t>& fissile,
                                   const SolverOptions& options, const Parallelism& parallelism,
                                   ConvergenceState& conv) {
    conv.eigenvalue_change =
        stopped ? std::numeric_limits<double>::infinity() : std::abs(k_new - k);
    const double l2_norm_overlap = overlap > 0.0 ? std::sqrt(overlap) : 0.0;
    const Eigen::VectorXd psi_change = psi_new - psi;
    conv.fission_source_l2_change =
        safe_ratio(std::sqrt(parallel_dot(psi_change, psi_change, parallelism)), l2_norm_overlap);
    conv.fission_source_linf_change = fissile_linf_change(psi_new, psi, fissile, parallelism);
    return conv.eigenvalue_change < options.eigenvalue_tolerance &&
           conv.fission_source_l2_change < options.fission_source_l2_tolerance &&
           conv.fission_source_linf_change < options.fission_source_linf_tolerance;
}

// TM §6.1 step 4: the nodal update at the sign-normalised flux of the outer iteration; `tests_held`
// is TM Eq. (4.10) at this iteration (the boron step of TM §6.3 reads it).
[[nodiscard]] NodalUpdate perform_nodal_update(const NodalUpdateHook& nodal_update,
                                               const Eigen::VectorXd& phi,
                                               const Eigen::VectorXd& psi_new, double k,
                                               bool tests_held, const Parallelism& parallelism) {
    // The hook takes the sign-normalised flux: D̂ is invariant under a sign change of φ.
    Eigen::VectorXd flux_for_update = phi;
    if (sum_of(psi_new, parallelism) < 0.0) {
        flux_for_update = -flux_for_update;
    }
    return nodal_update(std::span<const double>(flux_for_update.data(),
                                                static_cast<std::size_t>(flux_for_update.size())),
                        k, tests_held);
}

// TM §4.7, fundamental-mode check: entries of phi that are not positive (≤ 0 or not finite).
[[nodiscard]] std::int64_t non_positive_flux_entries(const Eigen::VectorXd& phi,
                                                     const Parallelism& parallelism) {
    return reduce_blocks(
        parallelism, static_cast<std::size_t>(phi.size()), vector_block_size, std::int64_t{0},
        [&phi](BlockRange range) {
            std::int64_t count = 0;
            for (std::size_t i = range.begin; i < range.end; ++i) {
                const double value = phi[static_cast<Eigen::Index>(i)];
                if (!std::isfinite(value) || value <= 0.0) {
                    ++count;
                }
            }
            return count;
        },
        [](std::int64_t a, std::int64_t b) { return a + b; });
}

// TM §4.7, safeguarded rule: a shifted step (A = M − F/k_s) whose new fission source is not
// positive is redone unshifted (A = M, from φ); then continue_until_positive continues the step's
// final solve A φ' = (1/k − 1/k_s) ψ. Returns whether the fission source is positive at the end;
// shift and a hold the step's final shift and matrix, psi_new and overlap follow phi_new, and the
// inner iterations are added to inner_iterations.
[[nodiscard]] bool restore_positivity(const CmfdSystem& system, const Eigen::VectorXd& phi,
                                      const Eigen::VectorXd& psi, double inv_k,
                                      const std::vector<std::size_t>& fissile,
                                      const SolverOptions& options, const Parallelism& parallelism,
                                      WielandtShift& shift, SparseMatrix& a,
                                      Eigen::VectorXd& phi_new, Eigen::VectorXd& psi_new,
                                      double& overlap, std::int64_t& inner_iterations) {
    if (fission_source_positive(psi_new, overlap, fissile, parallelism)) {
        return true;
    }
    if (shift.inv_k_s != 0.0) {
        shift = WielandtShift{.k_s = std::numeric_limits<double>::infinity(), .inv_k_s = 0.0};
        a = system.migration;
        phi_new = phi;
        const InnerSolveResult retry =
            solve_inner(system.layout, a, inv_k * psi, phi_new, options.inner_reduction,
                        options.inner_iteration_limit, parallelism);
        inner_iterations += retry.iterations;
        parallel_multiply(system.production, phi_new, psi_new, parallelism);
        overlap = parallel_dot(psi_new, psi, parallelism);
    }
    return detail::continue_until_positive(system, a, (inv_k - shift.inv_k_s) * psi, fissile,
                                           options, parallelism, psi, phi_new, psi_new, overlap,
                                           inner_iterations);
}

// TM Eq. (4.11): the bracket of one outer iteration, a bound when f_w (F w of the bound vector)
// is given, else the estimate from the node ratios; [0, +inf] when it gives none.
[[nodiscard]] std::pair<double, double>
iteration_bracket(const SparseMatrix& m, const Eigen::VectorXd& psi, const Eigen::VectorXd& phi_new,
                  const Eigen::VectorXd& psi_new, const std::vector<std::size_t>& fissile,
                  const std::vector<bool>& fission_rows, const std::optional<Eigen::VectorXd>& f_w,
                  double inv_k, double inv_k_s, const Parallelism& parallelism) {
    const NodeBounds bounds =
        f_w ? fission_row_bounds(m, phi_new, psi_new, fission_rows, &*f_w, parallelism)
            : node_bounds(psi, psi_new, fissile, inv_k, inv_k_s, parallelism);
    if (bounds.undefined != 0) {
        return {0.0, std::numeric_limits<double>::infinity()};
    }
    return {bounds.lowest, bounds.highest};
}

// TM §4.7: the bracket is proven when it is Eq. (4.11) with a bound vector and is defined.
[[nodiscard]] bool bracket_is_proven(const std::optional<Eigen::VectorXd>& f_w, double bracket_hi) {
    return f_w.has_value() && std::isfinite(bracket_hi);
}

// TM §4.7 at a nodal update: the M-matrix test and the bound vector restart on the rebuilt matrix
// `active`, and, under the safeguarded rule, Eq. (4.11) is evaluated on it at the current flux φ
// (1.10). `psi` is ψ = Fφ of the active F: a nodal update leaves F unchanged, and a coupled pass,
// which may change F (never its fissile node set), passes the ψ recomputed with it. The bound
// vector's correction applies when it has one. Returns the bracket, 0 and +inf when undefined.
[[nodiscard]] std::pair<double, double>
bracket_after_update(const CmfdSystem& active, const Eigen::VectorXd& phi,
                     const Eigen::VectorXd& psi, const std::vector<bool>& fission_rows,
                     const SolverOptions& options, const Parallelism& parallelism, bool& m_matrix,
                     Eigen::VectorXd& w, std::optional<Eigen::VectorXd>& f_w,
                     std::int64_t& inner_iterations) {
    m_matrix = has_no_positive_off_diagonal(active.migration);
    f_w.reset();
    if (options.wielandt_shift_rule != WielandtShiftRule::safeguarded) {
        return {0.0, std::numeric_limits<double>::infinity()};
    }
    if (m_matrix) {
        f_w = bound_vector(active, options, parallelism, w, inner_iterations);
    }
    const NodeBounds bounds = fission_row_bounds(active.migration, phi, psi, fission_rows,
                                                 f_w ? &*f_w : nullptr, parallelism);
    if (bounds.undefined != 0) {
        return {0.0, std::numeric_limits<double>::infinity()};
    }
    return {bounds.lowest, bounds.highest};
}

// Adds the counts of one nodal-update point to `conv` (TM §6.1), the field changes of its coupled
// pass (TM §18.2 step 4), its boron step (TM §6.3) and its poison update (TM §10.2). Returns
// whether the next outer iteration may converge: its coupled pass, if any, had its fields
// converged, its boron step, if any, passed the boron test, and its poison update, if any, skipped
// no node.
[[nodiscard]] bool record_nodal_update(const NodalUpdate& update, double neighbour_tolerance,
                                       ConvergenceState& conv) {
    if (update.coupling_corrections_updated) {
        ++conv.nodal_updates;
        conv.skipped_face_updates += update.record.skipped_face_updates;
        conv.dominance_loss_faces = update.record.dominance_loss_faces;
        conv.coupling_correction_change = update.record.largest_change;
        conv.largest_coupling_correction_ratio = update.record.largest_coupling_correction_ratio;
    }
    bool may_converge = true;
    if (update.coupled_pass) {
        ++conv.coupled_passes;
        conv.moderator_density_change = update.coupled_pass->moderator_density_change;
        conv.doppler_temperature_change = update.coupled_pass->doppler_temperature_change;
        conv.fields_converged = update.coupled_pass->fields_converged;
        may_converge = conv.fields_converged;
    }
    if (update.boron_step) {
        ++conv.boron_steps;
        conv.boron_step = *update.boron_step;
        may_converge = may_converge && update.boron_step->converged;
    }
    if (update.poison_update) {
        ++conv.poison_updates;
        conv.poison_update = *update.poison_update;
        may_converge = may_converge && update.poison_update->skipped_nodes == 0;
    }
    if (update.neighbour_update) {
        ++conv.neighbour_updates;
        conv.neighbour_update = *update.neighbour_update;
        may_converge = may_converge && update.neighbour_update->skipped_nodes == 0 &&
                       update.neighbour_update->largest_change <= neighbour_tolerance;
    }
    if (update.cusping_update) {
        ++conv.cusping_updates;
        conv.cusping_update = *update.cusping_update;
        may_converge = may_converge && update.cusping_update->refused_nodes == 0 &&
                       update.cusping_update->largest_change <= cusping_tolerance;
    }
    return may_converge;
}

// After a coupled pass or a boron step, which may have changed F: the fissile set holds, and
// ψ = Fφ is recomputed with the new F for the bracket. Without either, F is unchanged. A poison
// update changes M only (TM §10.2), so it does not call for this.
void refresh_fission_source(bool f_changed, const CmfdSystem& active,
                            const std::vector<std::size_t>& fissile,
                            const std::vector<bool>& fission_rows, const Eigen::VectorXd& phi,
                            Eigen::VectorXd& psi, const Parallelism& parallelism) {
    if (!f_changed) {
        return;
    }
    NTS_ASSERT(fissile_nodes(active.production) == fissile &&
                   fission_row_mask(active.production) == fission_rows,
               "a coupled pass or boron step must not change the fissile node set");
    parallel_multiply(active.production, phi, psi, parallelism);
}

// Hands one report to the observer, if there is one.
void report_to(const OuterIterationObserver& observer, const OuterIterationReport& report) {
    if (observer) {
        observer(report);
    }
}

} // namespace

EigenvalueSolution solve_eigenvalue(const CmfdSystem& system, const SolverOptions& options,
                                    const Parallelism& parallelism,
                                    const NodalUpdateHook& nodal_update,
                                    const OuterIterationObserver& observer) {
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
    const bool safeguarded = options.wielandt_shift_rule == WielandtShiftRule::safeguarded;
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
    // Whether the coupled pass and boron step of the last nodal update allow the next outer
    // iteration to converge (true when that update ran neither).
    bool may_converge_after_update = true;
    // TM §4.7: this outer iteration's bracket (Eq. (4.11)), the M-matrix test of the active
    // matrix and, for the safeguarded rule, F w of its bound vector. The M-matrix test and F w
    // restart at each nodal update (matrix change); the bracket is evaluated on the new matrix
    // there (1.10).
    double bracket_lo = 0.0;
    double bracket_hi = std::numeric_limits<double>::infinity();
    bool m_matrix = has_no_positive_off_diagonal(system.migration);
    const std::vector<bool> fission_rows = fission_row_mask(system.production);
    Eigen::VectorXd w = Eigen::VectorXd::Ones(n);
    std::optional<Eigen::VectorXd> f_w;

    EigenvalueSolution solution;
    ConvergenceState& conv = solution.convergence;
    if (safeguarded && m_matrix) {
        f_w = bound_vector(system, options, parallelism, w, conv.inner_iterations);
    }
    while (!conv.converged && conv.outer_iterations < options.outer_iteration_limit) {
        ++conv.outer_iterations;
        const SparseMatrix& m = active->migration;
        const SparseMatrix& f = active->production;
        // TM Eq. (4.8): A = M − F/k_s.
        const double inv_k = 1.0 / k;
        WielandtShift shift =
            wielandt_shift(options.wielandt_shift_rule, k, bracket_hi, options.wielandt_shift);
        Eigen::VectorXd psi;
        parallel_multiply(f, phi, psi, parallelism);
        SparseMatrix a = m - (shift.inv_k_s * f);
        Eigen::VectorXd phi_new = phi;
        const InnerSolveResult inner =
            solve_inner(active->layout, a, (inv_k - shift.inv_k_s) * psi, phi_new,
                        options.inner_reduction, options.inner_iteration_limit, parallelism);
        conv.inner_iterations += inner.iterations;

        Eigen::VectorXd psi_new;
        parallel_multiply(f, phi_new, psi_new, parallelism);
        double overlap = parallel_dot(psi_new, psi, parallelism);
        const bool fission_source_lost =
            safeguarded &&
            !restore_positivity(*active, phi, psi, inv_k, fissile, options, parallelism, shift, a,
                                phi_new, psi_new, overlap, conv.inner_iterations);
        const double inv_k_s = shift.inv_k_s;

        // TM Eq. (4.9); a stopped iteration keeps k. A k' that is not positive is the eigenvalue
        // stop.
        double k_new = k;
        if (!fission_source_lost) {
            k_new = rayleigh_eigenvalue(overlap, parallel_dot(psi_new, psi_new, parallelism), inv_k,
                                        inv_k_s);
        }
        const bool eigenvalue_lost = !(k_new > 0.0);

        const bool tests_hold =
            measure_changes(fission_source_lost || eigenvalue_lost, k_new, k, psi_new, psi, overlap,
                            fissile, options, parallelism, conv);
        if (eigenvalue_lost) {
            // The flux of the last completed iteration is kept with its k.
            conv.eigenvalue_not_positive = true;
            break;
        }
        phi = phi_new;
        k = k_new;
        if (fission_source_lost) {
            conv.fission_source_not_positive = true;
            break;
        }

        // TM Eq. (4.11): this iteration's bracket.
        std::tie(bracket_lo, bracket_hi) = iteration_bracket(
            m, psi, phi_new, psi_new, fissile, fission_rows, f_w, inv_k, inv_k_s, parallelism);
        report_to(observer, OuterIterationReport{
                                .iteration = conv.outer_iterations,
                                .shifted_eigenvalue = shift.k_s,
                                .k_eff = k,
                                .lower_bound = bracket_lo,
                                .upper_bound = bracket_hi,
                                .bracket_proven = bracket_is_proven(f_w, bracket_hi),
                            });

        ++since_update;
        conv.converged = false;
        bool updated = false;
        if (!nodal_update) {
            conv.converged = tests_hold;
        } else if (tests_hold && after_update && may_converge_after_update) {
            conv.converged = true;
        } else if (tests_hold || since_update >= options.nodal_update_period) {
            NodalUpdate update =
                perform_nodal_update(nodal_update, phi, psi_new, k, tests_hold, parallelism);
            if (update.stop) {
                break;
            }
            may_converge_after_update =
                record_nodal_update(update, options.neighbour_correction_tolerance, conv);
            rebuilt = std::move(update.system);
            active = &*rebuilt;
            since_update = 0;
            updated = true;
            refresh_fission_source(
                update.coupled_pass.has_value() || update.boron_step.has_value() ||
                    update.neighbour_update.has_value() || update.cusping_update.has_value(),
                *active, fissile, fission_rows, phi, psi_new, parallelism);
            std::tie(bracket_lo, bracket_hi) =
                bracket_after_update(*active, phi, psi_new, fission_rows, options, parallelism,
                                     m_matrix, w, f_w, conv.inner_iterations);
            report_to(observer,
                      OuterIterationReport{
                          .iteration = conv.outer_iterations,
                          .shifted_eigenvalue = wielandt_shift(options.wielandt_shift_rule, k,
                                                               bracket_hi, options.wielandt_shift)
                                                    .k_s,
                          .k_eff = k,
                          .lower_bound = bracket_lo,
                          .upper_bound = bracket_hi,
                          .nodal_update = true,
                          .bracket_proven = bracket_is_proven(f_w, bracket_hi),
                      });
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
    conv.eigenvalue_lower_bound = bracket_lo;
    conv.eigenvalue_upper_bound = bracket_hi;
    conv.m_matrix = m_matrix;
    conv.eigenvalue_bracket_proven = safeguarded && bracket_is_proven(f_w, bracket_hi);
    conv.non_positive_flux_entries = non_positive_flux_entries(phi, parallelism);
    solution.final_system = std::move(rebuilt);
    solution.flux.assign(phi.data(), phi.data() + phi.size());
    return solution;
}

} // namespace nts
