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
#include "nts/solve/neighbour_correction.hpp"
#include "nts/xs/poisons.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace nts {

// One step of the critical boron search (TM §6.3) reported by the hook: the boron C^(n) after
// the step, ΔC = C^(n) − C^(n−1), k_n − k_target and the boron test.
struct BoronStepRecord {
    double boron_ppm = 0.0;
    double boron_change_ppm = 0.0;
    double eigenvalue_deviation = 0.0;
    bool converged = false; // the boron test (TM §6.3) passed
};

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
    // max |D̂_g| / D̃_g of the last D̂ update (TM §18.4); 0 when there was none
    double largest_coupling_correction_ratio = 0.0;
    std::int64_t coupled_passes = 0; // coupled passes (TM §18.2 step 3) run by the hook
    // δ_ρ and δ_TD of the last coupled pass (TM §18.2 step 4)
    double moderator_density_change = 0.0;
    double doppler_temperature_change = 0.0;
    bool fields_converged = false; // both field changes of the last pass within tolerance
    // TM Eq. (4.11): the eigenvalue bracket of the last completed outer iteration, or, when the
    // outer limit stopped the solve right after a nodal update, that of the rebuilt matrix (1.10);
    // an iteration stopped by the positivity check keeps the bracket held before it (right after
    // a nodal update, that of the rebuilt matrix). 0 and +inf when it gave none.
    double eigenvalue_lower_bound = 0.0;
    double eigenvalue_upper_bound = std::numeric_limits<double>::infinity();
    // The shift rule is safeguarded, a bound vector w > 0 with M w ≥ 1 of the final matrix was
    // found (so M is an M-matrix and the bracket is a bound), and the upper bound is finite.
    bool eigenvalue_bracket_proven = false;
    // The final matrix passed the M-matrix test; selects the reason of a failed
    // fundamental-mode check.
    bool m_matrix = false;
    // TM §4.7, fundamental-mode check: entries of the returned flux (both groups, every node)
    // that are not positive (≤ 0 or not finite).
    std::int64_t non_positive_flux_entries = 0;
    // Of an adjoint solve only (solve_adjoint, TM §9.1): those of them in nodes with fission, and
    // the smallest entry over the largest.
    std::int64_t non_positive_fission_entries = 0;
    double smallest_flux_ratio = 0.0;
    // TM §6.3: boron steps run by the hook and the last one (zero when none).
    std::int64_t boron_steps = 0;
    BoronStepRecord boron_step;
    // The solve stopped because the fission source stayed non-positive at a fissile node after
    // the positivity continuation (safeguarded rule); `outer_iterations` names the iteration.
    bool fission_source_not_positive = false;
    // [OURS] TM §4.4: the solve stopped because Eq. (4.9) gave a new eigenvalue that is not
    // positive and finite (in practice under PARCS's rule); `outer_iterations` names the
    // iteration, and k and the flux are those of the iteration before.
    bool eigenvalue_not_positive = false;
    // TM §6.3: the critical boron search ended with the range-end stop; set by the search's
    // driver, not by solve_eigenvalue. boron_step.boron_ppm is then the range end.
    bool boron_range_end_stop = false;
    // TM §10.2: poison updates run by the hook and the record of the last one (skipped_nodes 0
    // and xenon_density_change +inf when none ran).
    std::int64_t poison_updates = 0;
    PoisonUpdateRecord poison_update;
    // TM §7.6: updates of the neighbour correction run by the hook and the record of the last one.
    std::int64_t neighbour_updates = 0;
    NeighbourUpdateRecord neighbour_update;
    // TM §8.3: updates of the cusping correction run by the hook and the record of the last one.
    std::int64_t cusping_updates = 0;
    CuspingUpdateRecord cusping_update;
};

// One coupled pass (TM §18.2 step 3) reported by the hook: the field changes of TM §18.2 step 4.
struct CoupledPassRecord {
    double moderator_density_change = 0.0;   // δ_ρ = max_m |Δρ_m| / ρ_m,new
    double doppler_temperature_change = 0.0; // δ_TD = max_m |ΔT_D| / T_D,new
    bool fields_converged = false;           // both ≤ field_tolerance
};

// The result of a nodal update (TM §6.1 step 4–5) and of a coupled pass (TM §18.2 step 3): the
// record and the CMFD system rebuilt with the new D̂ (and the cross sections of the pass). The
// system is ignored when `stop` is set.
struct NodalUpdate {
    NodalUpdateRecord record;
    CmfdSystem system;
    // false: no D̂ update (finite differences in a coupled solve); `record` is then ignored.
    bool coupling_corrections_updated = true;
    std::optional<CoupledPassRecord> coupled_pass = std::nullopt; // when the hook ran a pass
    std::optional<BoronStepRecord> boron_step = std::nullopt;     // when the hook ran a boron step
    // When the hook ran a poison update (TM §10.2); one with skipped nodes bars convergence at the
    // next outer iteration. It changes no νΣ_f, so alone it does not refresh the fission source.
    std::optional<PoisonUpdateRecord> poison_update = std::nullopt;
    // When the hook updated the neighbour correction (TM §7.6): a change above the tolerance or a
    // skipped node bars convergence at the next outer iteration. It changes νΣ_f.
    std::optional<NeighbourUpdateRecord> neighbour_update = std::nullopt;
    // When the hook updated the cusping correction (TM §8.3): a change of a weight above
    // cusping_tolerance or a refused node bars convergence at the next outer iteration.
    std::optional<CuspingUpdateRecord> cusping_update = std::nullopt;
    bool stop = false; // the hook failed or the search stopped: the solve ends not converged
};

// Performs the nodal update for the flux (unknown_index layout, sign normalised) and eigenvalue
// k_eff of the current outer iteration, and returns its result: the update of D̂ and, in a coupled
// solve, the coupled pass (TM §18.2 step 3), and with the critical boron search the boron step
// (TM §6.3), with the rebuilt system. `tests_held`: TM Eq. (4.10) held at this outer iteration.
// Called at each nodal-update point of solve_eigenvalue (TM §6.1); a result with `stop` ends the
// solve.
using NodalUpdateHook =
    std::function<NodalUpdate(std::span<const double> flux, double k_eff, bool tests_held)>;

// What one outer iteration reports to an observer (tests of TM Eqs. (4.11)-(4.12)).
// `shifted_eigenvalue` is +inf for an unshifted iteration. The bounds are the bracket of the
// iteration, 0 and +inf when it gave none. A report with `nodal_update` set is the one after a
// nodal update: its bounds are the bracket on the rebuilt matrix, its `shifted_eigenvalue` is the
// shift the next outer iteration starts with (a step failing the positivity check is redone
// unshifted; none follows at the outer limit), and its `iteration` and `k_eff` are those of the
// outer iteration the update followed. `bracket_proven`: the bracket comes from a bound vector
// (TM §4.7) and is defined.
struct OuterIterationReport {
    std::int64_t iteration = 0;
    double shifted_eigenvalue = 0.0;
    double k_eff = 0.0;
    double lower_bound = 0.0;
    double upper_bound = 0.0;
    bool nodal_update = false;
    bool bracket_proven = false;
};
using OuterIterationObserver = std::function<void(const OuterIterationReport&)>;

struct EigenvalueSolution {
    double k_eff = 0.0;       // the eigenvalue of the last outer iteration
    std::vector<double> flux; // unknown_index layout; arbitrary amplitude, Σ Fφ > 0
    ConvergenceState convergence;
    // The system of the last nodal update (TM §6.1), the one the residual is taken on; empty when
    // no nodal update ran, the input system then being the final one.
    std::optional<CmfdSystem> final_system;
};

// TM Eqs. (4.8)-(4.12), starting from φ = 1 in every unknown and k = 1. Each outer iteration:
// the shift is k_s = max(k_hi, k) + δk under the safeguarded rule (TM Eq. (4.12); k_hi is the
// upper bound of the bracket held: that of the previous iteration, or after a nodal update that of
// the rebuilt matrix (1.10); +inf when there is none, which makes the iteration unshifted, as for
// the first iteration of a solve) or k_s = k + δk under the PARCS rule
// (options.wielandt_shift_rule); 1/k_s = 0 when
// k_s = +inf. A = M − F / k_s; ψ = F φ; solve A φ' = (1/k − 1/k_s) ψ by solve_inner from φ
// (reduction options.inner_reduction, limit options.inner_iteration_limit, system.layout);
// ψ' = F φ'; γ = ⟨ψ', ψ⟩ / ⟨ψ', ψ'⟩; 1/k' = 1/k_s + γ (1/k − 1/k_s); then the tests of
// Eq. (4.10) against options.eigenvalue_tolerance, fission_source_l2_tolerance and
// fission_source_linf_tolerance (δ_L∞ over nodes with a non-zero entry in F, both group rows).
// φ is not rescaled between iterations.
//
// Without `nodal_update` (finite-difference kernel, TM §4.6): stops when all three tests hold
// (converged) or after options.outer_iteration_limit iterations (not converged).
//
// With `nodal_update` (nodal kernels, TM §6.1; any kernel in a coupled solve, a critical boron
// search or an equilibrium poison solve): after each outer iteration, if the tests hold and the
// previous iteration was a nodal update whose coupled pass, if it ran one, had its fields
// converged, whose boron step, if it ran one, passed the boron test, and whose poison update, if
// it ran one, skipped no node, the solve is converged. If the tests hold otherwise, or if
// nodal_update_period outer iterations have passed since the start or the last update, the hook is
// called with tests_held = the tests of this iteration. Its result updates the counts and the
// correction change when coupling_corrections_updated, records a coupled pass and a boron step
// when present (they decide the next convergence test; the fissile node set must not change, and
// the bracket is evaluated on the new F at the current flux), and rebuilds the system; `stop` ends
// the solve not converged, with the system and the rebuilt matrix left as they were. The outer
// iteration limit counts all iterations; reaching it ends the solve not converged, also right
// after an update. The residual uses the last system, returned as final_system.
// Products with M and F run in row blocks and every inner product, norm and largest change is a
// deterministic reduction (vector_block_size entries per block) on `parallelism`'s threads; the
// solution and convergence state are bit-for-bit the same for every thread count.
// Safeguarded rule (TM §4.7): when ψ' of a shifted iteration is not positive at every fissile
// node, or ⟨ψ', ψ⟩ ≤ 0, the iteration is redone unshifted (A = M); then, while that still holds,
// the same linear solve (same A and right-hand side) continues from φ' at most 20 times. If the
// fission source is still not positive, the solve stops after that outer iteration: not
// converged, k kept, δ_k = +inf, fission_source_not_positive set, and no observer report or
// nodal update for it. Either rule ([OURS], TM §4.4): when 1/k' of Eq. (4.9) is not positive or
// k' not finite (ψ' = 0, or ψ' against ψ; under the safeguarded rule excluded by the check above),
// the solve stops after that outer iteration: not converged, k and φ of the iteration before kept,
// δ_k = +inf, eigenvalue_not_positive set, and no observer report or nodal update for it. Under the
// safeguarded rule with an M-matrix, a bound vector w > 0 with M w ≥ 1 is found at the start and
// after each nodal update (up to 20 solves of M w = 1, counted as inner iterations), and the
// bracket of each iteration is the residual-corrected Eq. (4.11) at φ'; otherwise it is the node
// estimate 1/k^m = 1/k_s + (1/k − 1/k_s) ψ^m/ψ'^m over the fissile nodes. After a nodal update the
// bracket of the rebuilt matrix is evaluated at the current flux, ψ' = Fφ, by Eq. (4.11): with the
// bound vector's correction (proven), else without it (an estimate, not a bound; 1.10). The
// observer, if given, is called after each completed outer iteration with the shifted eigenvalue
// (+inf when unshifted) and the iteration's bracket, and after each nodal update with the bracket
// on the rebuilt matrix (nodal_update set; no bracket under the PARCS rule).
// convergence.m_matrix is the sign test of the final matrix (no positive off-diagonal entry);
// eigenvalue_bracket_proven holds for the safeguarded rule with a bound vector of the final
// matrix and a finite upper bound.
// Preconditions: M and F square of the same size, F has a non-zero entry, system.layout made for
// the same reactor.
[[nodiscard]] EigenvalueSolution solve_eigenvalue(const CmfdSystem& system,
                                                  const SolverOptions& options,
                                                  const Parallelism& parallelism,
                                                  const NodalUpdateHook& nodal_update = {},
                                                  const OuterIterationObserver& observer = {});

namespace detail {

// TM §4.7 positivity continuation, used by solve_eigenvalue and declared here for its regression
// test. While the fission source psi_new = F phi_new is not positive at every node of `fissile`
// (node indices) or overlap = ⟨psi_new, psi⟩ ≤ 0, continues the solve A phi_new = rhs of the
// outer iteration from the current phi_new, at most 20 times. Returns whether the fission source
// is positive at the end; psi_new and overlap follow phi_new, and the inner iterations are added
// to inner_iterations. Preconditions: as for solve_inner; psi_new = F phi_new and overlap match
// phi_new on entry.
[[nodiscard]] bool
continue_until_positive(const CmfdSystem& system, const SparseMatrix& a, const Eigen::VectorXd& rhs,
                        const std::vector<std::size_t>& fissile, const SolverOptions& options,
                        const Parallelism& parallelism, const Eigen::VectorXd& psi,
                        Eigen::VectorXd& phi_new, Eigen::VectorXd& psi_new, double& overlap,
                        std::int64_t& inner_iterations);

} // namespace detail

} // namespace nts
