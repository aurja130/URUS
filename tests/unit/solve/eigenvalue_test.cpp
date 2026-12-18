// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/inner_solve.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <string>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// The slab of the heterogeneous cases: four nodes along x (fuel, fuel, reflector, reflector),
// vacuum on the x faces, reflective on y and z.
struct Slab {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

[[nodiscard]] Slab make_slab() {
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    Slab slab{.reactor = make_reactor(uniform_widths(60.0, 4), uniform_widths(10.0, 1),
                                      uniform_widths(10.0, 1), faces),
              .xs = {}};
    slab.xs = {example_fuel(), example_fuel(), example_reflector(), example_reflector()};
    return slab;
}

} // namespace

TEST(EigenvalueSolve, InfiniteMediumGivesTheInfiniteMultiplicationFactor) {
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    const ReactorDescription reactor =
        make_reactor(uniform_widths(2.0, 2), uniform_widths(2.0, 2), uniform_widths(2.0, 2), faces);
    const std::vector<NodeCrossSections> xs(reactor.node_count(), example_fuel());
    const CmfdSystem system =
        assemble_cmfd_system(reactor, make_cmfd_coupling(reactor, xs), xs, Parallelism::serial());

    const EigenvalueSolution solution =
        solve_eigenvalue(system, verification_options(), Parallelism::serial());
    // k∞ = (νΣ_f1 + νΣ_f2 Σ_12 / Σ_r2) / Σ_r1 = 0.029375 / 0.027 (TM §4.1 homogeneous limit).
    const double k_inf = 0.029375 / 0.027;
    EXPECT_NEAR(solution.k_eff, k_inf, 1.0e-11);
    EXPECT_TRUE(solution.convergence.converged);
    ASSERT_EQ(solution.flux.size(), 2 * reactor.node_count());
    // Flat in space, positive, with the infinite-medium spectrum φ2/φ1 = Σ_12 / Σ_a2.
    const double fast = solution.flux[unknown_index(0, 0)];
    EXPECT_GT(fast, 0.0);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        EXPECT_NEAR(solution.flux[unknown_index(node, 0)], fast, 1.0e-9 * fast);
        EXPECT_NEAR(solution.flux[unknown_index(node, 1)], fast * 0.017 / 0.08, 1.0e-9 * fast);
    }
}

TEST(EigenvalueSolve, HeterogeneousSlabIsIndependentOfTheWielandtShift) {
    const Slab slab = make_slab();
    const CmfdSystem system = assemble_cmfd_system(
        slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs, Parallelism::serial());

    SolverOptions options = verification_options();
    const EigenvalueSolution first = solve_eigenvalue(system, options, Parallelism::serial());
    options.wielandt_shift = 0.2;
    const EigenvalueSolution second = solve_eigenvalue(system, options, Parallelism::serial());

    EXPECT_TRUE(first.convergence.converged);
    EXPECT_TRUE(second.convergence.converged);
    EXPECT_GT(first.k_eff, 0.0);
    EXPECT_NEAR(first.k_eff, second.k_eff, 1.0e-10);
    EXPECT_LE(first.convergence.residual, 1.0e-9);
    EXPECT_LT(first.convergence.eigenvalue_change, verification_options().eigenvalue_tolerance);
    EXPECT_LT(first.convergence.fission_source_l2_change,
              verification_options().fission_source_l2_tolerance);
    EXPECT_LT(first.convergence.fission_source_linf_change,
              verification_options().fission_source_linf_tolerance);
    EXPECT_GT(first.convergence.inner_iterations, 0);
    EXPECT_EQ(first.convergence.nodal_updates, 0);
}

TEST(EigenvalueSolve, OuterIterationLimitStopsWithoutConvergence) {
    const Slab slab = make_slab();
    const CmfdSystem system = assemble_cmfd_system(
        slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs, Parallelism::serial());

    SolverOptions options = verification_options();
    options.outer_iteration_limit = 2;
    const EigenvalueSolution solution = solve_eigenvalue(system, options, Parallelism::serial());
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, 2);
    EXPECT_GT(solution.k_eff, 0.0);
}

// TM Eq. (4.10): the convergence measures of the last outer iteration are the changes between
// the last two iterates. Limits 3 and 4 with zero tolerances (so neither run stops early) return
// φ³ and φ⁴; the flux is returned unflipped because positive iterates have ΣFφ > 0, so
// ψ = Fφ can be recomputed from the returned fluxes and compared with the reported measures.
TEST(EigenvalueSolve, ChangeMeasuresMatchSuccessiveIterates) {
    const Slab slab = make_slab();
    const CmfdSystem system = assemble_cmfd_system(
        slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs, Parallelism::serial());

    SolverOptions options = verification_options();
    options.eigenvalue_tolerance = 0.0;
    options.fission_source_l2_tolerance = 0.0;
    options.fission_source_linf_tolerance = 0.0;
    options.outer_iteration_limit = 3;
    const EigenvalueSolution third = solve_eigenvalue(system, options, Parallelism::serial());
    options.outer_iteration_limit = 4;
    const EigenvalueSolution fourth = solve_eigenvalue(system, options, Parallelism::serial());
    ASSERT_EQ(third.convergence.outer_iterations, 3);
    ASSERT_EQ(fourth.convergence.outer_iterations, 4);
    ASSERT_FALSE(fourth.convergence.converged);
    for (const double phi : third.flux) {
        ASSERT_GT(phi, 0.0);
    }
    for (const double phi : fourth.flux) {
        ASSERT_GT(phi, 0.0);
    }

    const auto n = static_cast<Eigen::Index>(third.flux.size());
    const Eigen::VectorXd phi3 = Eigen::Map<const Eigen::VectorXd>(third.flux.data(), n);
    const Eigen::VectorXd phi4 = Eigen::Map<const Eigen::VectorXd>(fourth.flux.data(), n);
    const Eigen::VectorXd psi3 = system.production * phi3;
    const Eigen::VectorXd psi4 = system.production * phi4;
    const Eigen::VectorXd diff = psi4 - psi3;
    ASSERT_GT(psi4.dot(psi3), 0.0);

    // Eq. (4.10): δ_L2 = ‖ψ⁴ − ψ³‖₂ / ⟨ψ⁴, ψ³⟩^½; δ_L∞ = max |Δψ| / |ψ⁴| over fissile nodes.
    const double l2_want = diff.norm() / std::sqrt(psi4.dot(psi3));
    double linf_want = 0.0;
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        if (slab.xs[node].nu_fission_per_cm[0] > 0.0) {
            const auto row = static_cast<Eigen::Index>(unknown_index(node, 0));
            linf_want = std::max(linf_want, std::abs(diff[row]) / std::abs(psi4[row]));
        }
    }

    const ConvergenceState& conv = fourth.convergence;
    const double k_change_want = std::abs(fourth.k_eff - third.k_eff);
    EXPECT_GT(k_change_want, 0.0);
    EXPECT_NEAR(conv.eigenvalue_change, k_change_want, 1.0e-12 * k_change_want);
    EXPECT_GT(l2_want, 0.0);
    EXPECT_NEAR(conv.fission_source_l2_change, l2_want, 1.0e-12 * l2_want);
    EXPECT_GT(linf_want, 0.0);
    EXPECT_NEAR(conv.fission_source_linf_change, linf_want, 1.0e-12 * linf_want);
}

namespace {

// The nodal update of solve_steady_state (TM §6.1): D̂ from the flux and k_eff, then the system
// rebuilt with the new D̂.
[[nodiscard]] NodalUpdateHook nodal_hook(const ReactorDescription& reactor,
                                         const std::vector<NodeCrossSections>& xs,
                                         const SolverOptions& options, CmfdCoupling& coupling) {
    return [&reactor, &xs, &options, &coupling](std::span<const double> flux, double k_eff,
                                                bool /*tests_held*/) {
        const NodalUpdateRecord record = update_coupling_corrections(
            reactor, xs, options, flux, k_eff, coupling, Parallelism::serial());
        return NodalUpdate{.record = record,
                           .system =
                               assemble_cmfd_system(reactor, coupling, xs, Parallelism::serial())};
    };
}

// Solves the slab with the nodal kernel `options.kernel` and the update period given.
[[nodiscard]] EigenvalueSolution solve_nodal_slab(const Slab& slab, SolverOptions options,
                                                  std::int64_t period) {
    options.kernel = KernelChoice::anm;
    options.nodal_update_period = period;
    CmfdCoupling coupling = make_cmfd_coupling(slab.reactor, slab.xs);
    const CmfdSystem system =
        assemble_cmfd_system(slab.reactor, coupling, slab.xs, Parallelism::serial());
    return solve_eigenvalue(system, options, Parallelism::serial(),
                            nodal_hook(slab.reactor, slab.xs, options, coupling));
}

} // namespace

TEST(EigenvalueSolve, NodalUpdatesRunInTheOuterLoopAndConverge) {
    const Slab slab = make_slab();
    const EigenvalueSolution solution = solve_nodal_slab(slab, verification_options(), 5);
    EXPECT_TRUE(solution.convergence.converged);
    EXPECT_GE(solution.convergence.nodal_updates, 1);
    EXPECT_GT(solution.k_eff, 0.0);
    EXPECT_LE(solution.convergence.residual, 1.0e-9);
}

// The converged state is a fixed point of the nodal iteration, so the update period moves only
// the path to it: both periods converge to the same k_eff.
TEST(EigenvalueSolve, UpdatePeriodDoesNotChangeTheConvergedEigenvalue) {
    const Slab slab = make_slab();
    const EigenvalueSolution every = solve_nodal_slab(slab, verification_options(), 1);
    const EigenvalueSolution fifth = solve_nodal_slab(slab, verification_options(), 5);
    ASSERT_TRUE(every.convergence.converged);
    ASSERT_TRUE(fifth.convergence.converged);
    EXPECT_NEAR(every.k_eff, fifth.k_eff, 1.0e-9);
}

// The outer loop is not converged when the limit falls right after an update (the update
// itself never declares convergence).
TEST(EigenvalueSolve, NodalUpdateAtTheOuterLimitIsNotConverged) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.outer_iteration_limit = 1;
    const EigenvalueSolution solution = solve_nodal_slab(slab, options, 1);
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, 1);
    EXPECT_EQ(solution.convergence.nodal_updates, 1);
}

namespace {
// One nodal call as the hook saw it: k_eff, and the total fission source Σ νΣf φ of the flux it
// received (the hook returns the system unchanged).
struct HookCall {
    double k_eff = 0.0;
    double production_sum = 0.0;
};

[[nodiscard]] NodalUpdateHook recording_hook(const CmfdSystem& system,
                                             std::vector<HookCall>& calls) {
    return [&system, &calls](std::span<const double> flux, double k_eff, bool /*tests_held*/) {
        const auto n = static_cast<Eigen::Index>(flux.size());
        const Eigen::VectorXd phi = Eigen::Map<const Eigen::VectorXd>(flux.data(), n);
        calls.push_back({.k_eff = k_eff, .production_sum = (system.production * phi).sum()});
        return NodalUpdate{.record = {}, .system = system};
    };
}

// Appends each outer iteration report to `reports`.
[[nodiscard]] OuterIterationObserver
recording_observer(std::vector<OuterIterationReport>& reports) {
    return [&reports](const OuterIterationReport& report) { reports.push_back(report); };
}

[[nodiscard]] CmfdSystem slab_system(const Slab& slab) {
    return assemble_cmfd_system(slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs,
                                Parallelism::serial());
}

} // namespace

// Outer iteration N is the first to meet the tests in the FD run. With the update period beyond the
// run, the update is due there (no update has happened yet) and is called with the k of that
// iteration, bit for bit the FD k. Outer N+1 then converges on the unchanged system; with the outer
// limit at N the same update happens and the run stops unconverged, reporting the bracket of the
// rebuilt matrix (1.10), the one its nodal report carries: proven, the matrix being the same
// M-matrix.
TEST(EigenvalueSolve, NodalUpdateAtFiniteDifferenceConvergenceTakesOneMoreOuterIteration) {
    const Slab slab = make_slab();
    const CmfdSystem system = assemble_cmfd_system(
        slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs, Parallelism::serial());
    const EigenvalueSolution fd =
        solve_eigenvalue(system, verification_options(), Parallelism::serial());
    ASSERT_TRUE(fd.convergence.converged);
    const std::int64_t n = fd.convergence.outer_iterations;

    SolverOptions options = verification_options();
    options.nodal_update_period = 10000;
    std::vector<HookCall> calls;
    const EigenvalueSolution nodal =
        solve_eigenvalue(system, options, Parallelism::serial(), recording_hook(system, calls));
    EXPECT_TRUE(nodal.convergence.converged);
    EXPECT_EQ(nodal.convergence.outer_iterations, n + 1);
    EXPECT_EQ(nodal.convergence.nodal_updates, 1);
    ASSERT_EQ(calls.size(), 1U);
    EXPECT_EQ(calls[0].k_eff, fd.k_eff);
    // Outer N+1 is one more outer iteration, shifted by the bracket of the rebuilt matrix (1.10),
    // so its k differs from the FD k by less than one tolerance.
    EXPECT_NEAR(nodal.k_eff, fd.k_eff, options.eigenvalue_tolerance);

    options.outer_iteration_limit = n;
    std::vector<HookCall> limited_calls;
    std::vector<OuterIterationReport> limited_reports;
    const EigenvalueSolution limited = solve_eigenvalue(system, options, Parallelism::serial(),
                                                        recording_hook(system, limited_calls),
                                                        recording_observer(limited_reports));
    EXPECT_FALSE(limited.convergence.converged);
    EXPECT_EQ(limited.convergence.outer_iterations, n);
    EXPECT_EQ(limited.convergence.nodal_updates, 1);
    EXPECT_EQ(limited_calls.size(), 1U);
    ASSERT_FALSE(limited_reports.empty());
    const OuterIterationReport& last = limited_reports.back();
    EXPECT_TRUE(last.nodal_update);
    EXPECT_TRUE(last.bracket_proven);
    EXPECT_TRUE(std::isfinite(last.upper_bound));
    EXPECT_EQ(limited.convergence.eigenvalue_lower_bound, last.lower_bound);
    EXPECT_EQ(limited.convergence.eigenvalue_upper_bound, last.upper_bound);
    EXPECT_TRUE(limited.convergence.eigenvalue_bracket_proven);
}

// The nodal update receives the sign-normalised flux (TM §6.2): its fission source is positive
// even when the raw iterate is not. With the smallest Wielandt shift and k_eff above 1 + shift,
// the first solve (φ = 1, k = 1) returns a raw iterate with a negative fission source, which the
// solver flips before the update.
TEST(EigenvalueSolve, NodalUpdateReceivesPositiveFissionSourcesFromAnIndefiniteStart) {
    // A 240 cm fuel slab, reflective at x = 0 and vacuum at the far end: k_eff lies above
    // 1 + shift (asserted below), and the flux is not flat.
    Slab slab = make_slab();
    slab.reactor =
        make_reactor(uniform_widths(60.0, 4), uniform_widths(10.0, 1), uniform_widths(10.0, 1),
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)});
    slab.xs = {example_fuel(), example_fuel(), example_fuel(), example_fuel()};
    const CmfdSystem system = assemble_cmfd_system(
        slab.reactor, make_cmfd_coupling(slab.reactor, slab.xs), slab.xs, Parallelism::serial());
    const EigenvalueSolution reference =
        solve_eigenvalue(system, verification_options(), Parallelism::serial());
    ASSERT_GT(reference.k_eff, 1.0 + minimum_wielandt_shift);

    // Precondition: the solver's first step, reproduced with the same inner solve.
    const auto n = static_cast<Eigen::Index>(system.migration.rows());
    const double inv_k_s = 1.0 / (1.0 + minimum_wielandt_shift);
    const SparseMatrix a = system.migration - (inv_k_s * system.production);
    const Eigen::VectorXd ones = Eigen::VectorXd::Ones(n);
    const Eigen::VectorXd rhs = (1.0 - inv_k_s) * (system.production * ones);
    Eigen::VectorXd raw = ones;
    const SolverOptions defaults = verification_options();
    const InnerSolveResult inner =
        solve_inner(system.layout, a, rhs, raw, defaults.inner_reduction,
                    defaults.inner_iteration_limit, Parallelism::serial());
    ASSERT_GT(inner.iterations, 0);
    ASSERT_LT((system.production * raw).sum(), 0.0);

    SolverOptions options = verification_options();
    options.wielandt_shift = minimum_wielandt_shift;
    options.wielandt_shift_rule = WielandtShiftRule::parcs;
    options.nodal_update_period = 1;
    std::vector<HookCall> calls;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), recording_hook(system, calls));
    ASSERT_FALSE(calls.empty());
    EXPECT_EQ(static_cast<std::int64_t>(calls.size()), solution.convergence.nodal_updates);
    for (const HookCall& call : calls) {
        EXPECT_GT(call.production_sum, 0.0);
    }
}

// TM §4.7: the PARCS rule shifts every outer iteration by δk from the last eigenvalue (Eq. (4.8)),
// and it gives no bracket bound (eigenvalue_bracket_proven is false).
TEST(EigenvalueSolve, ParcsRuleShiftsByTheLastEigenvalueAndProvesNoBracket) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    SolverOptions options = verification_options();
    options.wielandt_shift_rule = WielandtShiftRule::parcs;
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), {}, recording_observer(reports));
    ASSERT_TRUE(solution.convergence.converged);
    ASSERT_FALSE(reports.empty());
    EXPECT_EQ(reports.front().shifted_eigenvalue, 1.0 + options.wielandt_shift);
    for (std::size_t j = 1; j < reports.size(); ++j) {
        EXPECT_EQ(reports[j].shifted_eigenvalue, reports[j - 1].k_eff + options.wielandt_shift);
    }
    EXPECT_FALSE(solution.convergence.eigenvalue_bracket_proven);
}

// TM Eq. (4.12): the first outer iteration is unshifted (k_hi = +inf); afterwards
// k_s = max(k_hi, k) + δk from the bracket upper bound and eigenvalue of the iteration before.
TEST(EigenvalueSolve, SafeguardedShiftStartsUnshiftedAndFollowsTheBracket) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    const SolverOptions options = verification_options();
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), {}, recording_observer(reports));
    ASSERT_TRUE(solution.convergence.converged);
    ASSERT_GE(reports.size(), 2U);
    EXPECT_TRUE(std::isinf(reports.front().shifted_eigenvalue));
    for (std::size_t j = 1; j < reports.size(); ++j) {
        const OuterIterationReport& before = reports[j - 1];
        if (std::isinf(before.upper_bound)) {
            EXPECT_TRUE(std::isinf(reports[j].shifted_eigenvalue));
        } else {
            EXPECT_EQ(reports[j].shifted_eigenvalue,
                      std::max(before.upper_bound, before.k_eff) + options.wielandt_shift);
        }
    }
}

// TM Eq. (4.11): every outer iteration's bracket contains the eigenvalue k0, however early the
// inner solves stop: here after one inner iteration each.
TEST(EigenvalueSolve, SafeguardedBracketContainsTheEigenvalueAtEveryOuterIteration) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    SolverOptions options = verification_options();
    options.inner_iteration_limit = 1;
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), {}, recording_observer(reports));
    ASSERT_TRUE(solution.convergence.converged);
    ASSERT_FALSE(reports.empty());
    const double k0 = solution.k_eff;
    const double tolerance = 1.0e-9 * k0;
    for (const OuterIterationReport& report : reports) {
        EXPECT_LE(report.lower_bound, k0 + tolerance);
        EXPECT_GE(report.upper_bound + tolerance, k0);
    }
}

// TM Eqs. (4.11)-(4.12), 1.10: after a nodal update the bracket of the rebuilt matrix, evaluated at
// the current flux, shifts the next outer iteration. With an update after every outer iteration,
// each update is reported as a nodal report, followed by the ordinary report of the iteration it
// shifts; both carry the same shift.
TEST(EigenvalueSolve, FirstIterationAfterANodalUpdateIsShiftedByTheBracketOnTheNewMatrix) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    std::vector<HookCall> calls;
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), recording_hook(system, calls),
                         recording_observer(reports));
    ASSERT_TRUE(solution.convergence.converged);
    ASSERT_FALSE(reports.empty());
    EXPECT_FALSE(reports.front().nodal_update);
    EXPECT_TRUE(std::isinf(reports.front().shifted_eigenvalue));
    EXPECT_FALSE(reports.back().nodal_update);

    const double tolerance = 1.0e-9 * solution.k_eff;
    std::int64_t nodal_reports = 0;
    for (std::size_t j = 0; j < reports.size(); ++j) {
        const OuterIterationReport& report = reports[j];
        if (!report.nodal_update) {
            continue;
        }
        ++nodal_reports;
        ASSERT_GT(j, 0U);
        EXPECT_FALSE(reports[j - 1].nodal_update);
        EXPECT_EQ(report.iteration, reports[j - 1].iteration);
        EXPECT_EQ(report.k_eff, reports[j - 1].k_eff);
        ASSERT_LT(j + 1, reports.size());
        const OuterIterationReport& next = reports[j + 1];
        EXPECT_FALSE(next.nodal_update);
        EXPECT_TRUE(report.bracket_proven);
        EXPECT_TRUE(std::isfinite(report.upper_bound));
        EXPECT_LE(report.lower_bound, solution.k_eff + tolerance);
        EXPECT_GE(report.upper_bound + tolerance, solution.k_eff);
        EXPECT_EQ(report.shifted_eigenvalue,
                  std::max(report.upper_bound, report.k_eff) + options.wielandt_shift);
        EXPECT_EQ(next.shifted_eigenvalue, report.shifted_eigenvalue);
    }
    EXPECT_EQ(nodal_reports, solution.convergence.nodal_updates);
    EXPECT_EQ(static_cast<std::int64_t>(calls.size()), solution.convergence.nodal_updates);
}

// TM §4.7: the finite-difference matrix is an M-matrix, so the safeguarded bracket is proven on it;
// the PARCS rule proves no bracket. The converged flux is positive at every entry.
TEST(EigenvalueSolve, MMatrixAndBracketProofFollowTheShiftRule) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    SolverOptions options = verification_options();
    const EigenvalueSolution safeguarded = solve_eigenvalue(system, options, Parallelism::serial());
    EXPECT_TRUE(safeguarded.convergence.m_matrix);
    EXPECT_TRUE(safeguarded.convergence.eigenvalue_bracket_proven);
    EXPECT_TRUE(std::isfinite(safeguarded.convergence.eigenvalue_upper_bound));
    EXPECT_EQ(safeguarded.convergence.non_positive_flux_entries, 0);

    options.wielandt_shift_rule = WielandtShiftRule::parcs;
    const EigenvalueSolution parcs = solve_eigenvalue(system, options, Parallelism::serial());
    EXPECT_TRUE(parcs.convergence.m_matrix);
    EXPECT_FALSE(parcs.convergence.eigenvalue_bracket_proven);
    EXPECT_EQ(parcs.convergence.non_positive_flux_entries, 0);
}

// TM §4.7: a positive off-diagonal entry of M fails the M-matrix test, so no bracket is proven.
TEST(EigenvalueSolve, PositiveOffDiagonalOfMFailsTheMMatrixTest) {
    const Slab slab = make_slab();
    CmfdSystem system = slab_system(slab);
    Eigen::Index row = -1;
    Eigen::Index col = -1;
    for (Eigen::Index outer = 0; outer < system.migration.outerSize() && row < 0; ++outer) {
        for (SparseMatrix::InnerIterator it(system.migration, outer); it; ++it) {
            if (it.row() != it.col() && it.value() < 0.0) {
                row = it.row();
                col = it.col();
                break;
            }
        }
    }
    ASSERT_GE(row, 0);
    system.migration.coeffRef(row, col) = 1.0e-4;

    const EigenvalueSolution solution =
        solve_eigenvalue(system, verification_options(), Parallelism::serial());
    EXPECT_FALSE(solution.convergence.m_matrix);
    EXPECT_FALSE(solution.convergence.eigenvalue_bracket_proven);
}

namespace {

// Sets the first negative off-diagonal entry of `m` to a small positive value, so that m is no
// M-matrix and no bound vector exists. False when m has no negative off-diagonal entry.
[[nodiscard]] bool make_one_off_diagonal_positive(SparseMatrix& m) {
    for (Eigen::Index outer = 0; outer < m.outerSize(); ++outer) {
        for (SparseMatrix::InnerIterator it(m, outer); it; ++it) {
            if (it.row() != it.col() && it.value() < 0.0) {
                it.valueRef() = 1.0e-4;
                return true;
            }
        }
    }
    return false;
}

// The uncorrected estimate of TM Eq. (4.11): min and max of (Fφ)_i / (Mφ)_i over the rows of F
// with a non-zero entry; undefined when (Mφ)_i ≤ 0 or not finite on one of them.
struct RatioBracket {
    bool defined = true;
    double lower = std::numeric_limits<double>::infinity();
    double upper = -std::numeric_limits<double>::infinity();
};

[[nodiscard]] RatioBracket uncorrected_estimate(const CmfdSystem& system,
                                                const Eigen::VectorXd& phi) {
    std::vector<bool> fission_rows(static_cast<std::size_t>(system.production.rows()), false);
    for (Eigen::Index outer = 0; outer < system.production.outerSize(); ++outer) {
        for (SparseMatrix::InnerIterator it(system.production, outer); it; ++it) {
            fission_rows[static_cast<std::size_t>(it.row())] =
                fission_rows[static_cast<std::size_t>(it.row())] || it.value() != 0.0;
        }
    }
    const Eigen::VectorXd psi = system.production * phi;
    const Eigen::VectorXd z = system.migration * phi;
    RatioBracket bracket;
    for (Eigen::Index i = 0; i < z.size(); ++i) {
        if (!fission_rows[static_cast<std::size_t>(i)]) {
            continue;
        }
        bracket.defined = bracket.defined && z[i] > 0.0 && std::isfinite(z[i]);
        bracket.lower = std::min(bracket.lower, psi[i] / z[i]);
        bracket.upper = std::max(bracket.upper, psi[i] / z[i]);
    }
    return bracket;
}

} // namespace

// TM §4.7, 1.10: without a bound vector the nodal report's bracket is the uncorrected estimate, the
// min and max of (Fφ)_i / (Mφ)_i over the fission rows of the rebuilt matrix at the flux the hook
// received. It is an estimate, not a bound, so none is proven. The solve starts on the slab's
// M-matrix, whose first iteration is proven, and every update returns the slab with one positive
// off-diagonal entry, so a bracket on the old matrix or a stale bound vector is caught.
TEST(EigenvalueSolve, NodalBracketWithoutABoundVectorIsTheUncorrectedEstimate) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    CmfdSystem rebuilt = system;
    ASSERT_TRUE(make_one_off_diagonal_positive(rebuilt.migration));

    std::vector<Eigen::VectorXd> fluxes;
    const NodalUpdateHook hook = [&rebuilt, &fluxes](std::span<const double> flux, double,
                                                     bool /*tests_held*/) {
        const auto n = static_cast<Eigen::Index>(flux.size());
        fluxes.emplace_back(Eigen::Map<const Eigen::VectorXd>(flux.data(), n));
        return NodalUpdate{.record = {}, .system = rebuilt};
    };
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), hook, recording_observer(reports));
    EXPECT_FALSE(solution.convergence.m_matrix);
    EXPECT_FALSE(solution.convergence.eigenvalue_bracket_proven);
    EXPECT_TRUE(solution.convergence.converged);
    EXPECT_EQ(static_cast<std::int64_t>(fluxes.size()), solution.convergence.nodal_updates);
    ASSERT_FALSE(reports.empty());
    EXPECT_FALSE(reports.front().nodal_update);
    EXPECT_TRUE(reports.front().bracket_proven);

    std::size_t call = 0;
    std::size_t defined_reports = 0;
    for (std::size_t j = 1; j < reports.size(); ++j) {
        const OuterIterationReport& report = reports[j];
        if (!report.nodal_update) {
            continue;
        }
        EXPECT_EQ(report.iteration, reports[j - 1].iteration);
        EXPECT_EQ(report.k_eff, reports[j - 1].k_eff);
        ASSERT_LT(call, fluxes.size());
        const RatioBracket expected = uncorrected_estimate(rebuilt, fluxes[call++]);
        EXPECT_FALSE(report.bracket_proven);
        if (expected.defined) {
            ++defined_reports;
            EXPECT_TRUE(std::isfinite(report.upper_bound));
            EXPECT_NEAR(report.lower_bound, std::max(0.0, expected.lower), 1.0e-12 * report.k_eff);
            EXPECT_NEAR(report.upper_bound, expected.upper, 1.0e-12 * report.k_eff);
        } else {
            EXPECT_EQ(report.lower_bound, 0.0);
            EXPECT_TRUE(std::isinf(report.upper_bound));
        }
        ASSERT_LT(j + 1, reports.size());
        EXPECT_EQ(reports[j + 1].shifted_eigenvalue,
                  std::max(report.upper_bound, report.k_eff) + options.wielandt_shift);
    }
    EXPECT_EQ(static_cast<std::int64_t>(call), solution.convergence.nodal_updates);
    EXPECT_GT(defined_reports, 0U);
}

// TM §4.7 positivity continuation: it continues the outer iteration's own solve A φ' = rhs from
// the current iterate, so from an iterate with a negative fission source it ends at the solution
// of that system, which is positive for the M-matrix of finite differences; a solve with the new
// iterate's own fission source would stay negative and give up.
TEST(EigenvalueSolve, PositivityContinuationContinuesTheSameLinearSolve) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    const auto n = static_cast<Eigen::Index>(system.migration.rows());
    const Eigen::VectorXd psi = system.production * Eigen::VectorXd::Ones(n);
    std::vector<std::size_t> fissile;
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        if (psi[static_cast<Eigen::Index>(unknown_index(node, 0))] +
                psi[static_cast<Eigen::Index>(unknown_index(node, 1))] >
            0.0) {
            fissile.push_back(node);
        }
    }
    ASSERT_EQ(fissile.size(), 2U);

    // The unshifted step at k = 1: A = M, rhs = ψ, from φ' = −1.
    SolverOptions options = verification_options();
    options.inner_reduction = 1.0e-13;
    options.inner_iteration_limit = 1000;
    Eigen::VectorXd phi_new = -Eigen::VectorXd::Ones(n);
    Eigen::VectorXd psi_new = system.production * phi_new;
    double overlap = psi_new.dot(psi);
    std::int64_t inner_iterations = 0;
    const bool positive = detail::continue_until_positive(
        system, system.migration, psi, fissile, options, Parallelism::serial(), psi, phi_new,
        psi_new, overlap, inner_iterations);
    ASSERT_TRUE(positive);
    EXPECT_GT(inner_iterations, 0);

    const Eigen::SparseMatrix<double> m = system.migration;
    const Eigen::SparseLU<Eigen::SparseMatrix<double>> lu(m);
    ASSERT_EQ(lu.info(), Eigen::Success);
    const Eigen::VectorXd exact = lu.solve(psi);
    EXPECT_LE((phi_new - exact).lpNorm<Eigen::Infinity>(),
              1.0e-9 * exact.lpNorm<Eigen::Infinity>());
    Eigen::VectorXd f_phi;
    parallel_multiply(system.production, phi_new, f_phi, Parallelism::serial());
    EXPECT_EQ(psi_new, f_phi);
    EXPECT_EQ(overlap, parallel_dot(psi_new, psi, Parallelism::serial()));
}

// TM §4.7: when the exact solve itself has a non-positive fission source (here M is no
// M-matrix: a large positive coupling of the fast flux of fuel node 0 to fuel node 1), the
// continuation cannot restore positivity and the solve stops after that outer iteration: not
// converged, k kept, δ_k = +inf, and no observer report.
TEST(EigenvalueSolve, FissionSourceThatStaysNonPositiveStopsTheSolve) {
    const Slab slab = make_slab();
    CmfdSystem system = slab_system(slab);
    const auto row = static_cast<Eigen::Index>(unknown_index(0, 0));
    const auto col = static_cast<Eigen::Index>(unknown_index(1, 0));
    system.migration.coeffRef(row, col) = 10.0 * system.migration.coeff(row, row);

    // Precondition: the exact first (unshifted) step from φ = 1 has a negative fission source in
    // fuel node 0.
    const auto n = static_cast<Eigen::Index>(system.migration.rows());
    const Eigen::VectorXd psi = system.production * Eigen::VectorXd::Ones(n);
    const Eigen::SparseMatrix<double> m = system.migration;
    const Eigen::SparseLU<Eigen::SparseMatrix<double>> lu(m);
    ASSERT_EQ(lu.info(), Eigen::Success);
    const Eigen::VectorXd step = system.production * lu.solve(psi);
    ASSERT_LT(step[row] + step[static_cast<Eigen::Index>(unknown_index(0, 1))], 0.0);

    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution = solve_eigenvalue(
        system, verification_options(), Parallelism::serial(), {}, recording_observer(reports));
    EXPECT_TRUE(solution.convergence.fission_source_not_positive);
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, 1);
    EXPECT_EQ(solution.k_eff, 1.0);
    EXPECT_TRUE(std::isinf(solution.convergence.eigenvalue_change));
    EXPECT_FALSE(solution.convergence.eigenvalue_bracket_proven);
    EXPECT_TRUE(reports.empty());
}

// TM §4.7, 1.10: when the first outer iteration after a nodal update loses the fission source,
// the solve keeps the bracket held before it: that of the rebuilt matrix at the flux of the
// iteration before, as its nodal report carries. The rebuilt M has the large positive fast
// coupling of the test above, so the bracket is the uncorrected estimate, not proven.
TEST(EigenvalueSolve, PositivityStopRightAfterANodalUpdateKeepsTheBracketOfTheRebuiltMatrix) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    CmfdSystem coupled = system;
    const auto row = static_cast<Eigen::Index>(unknown_index(0, 0));
    const auto col = static_cast<Eigen::Index>(unknown_index(1, 0));
    coupled.migration.coeffRef(row, col) = 10.0 * coupled.migration.coeff(row, row);
    const NodalUpdateHook hook = [&coupled](std::span<const double>, double, bool /*tests_held*/) {
        return NodalUpdate{.record = {}, .system = coupled};
    };
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    std::vector<OuterIterationReport> reports;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), hook, recording_observer(reports));
    EXPECT_TRUE(solution.convergence.fission_source_not_positive);
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, 2);
    EXPECT_EQ(solution.convergence.nodal_updates, 1);
    ASSERT_EQ(reports.size(), 2U);
    const OuterIterationReport& nodal = reports.back();
    ASSERT_TRUE(nodal.nodal_update);
    EXPECT_TRUE(std::isfinite(nodal.upper_bound));
    EXPECT_FALSE(nodal.bracket_proven);
    EXPECT_EQ(solution.convergence.eigenvalue_lower_bound, nodal.lower_bound);
    EXPECT_EQ(solution.convergence.eigenvalue_upper_bound, nodal.upper_bound);
    EXPECT_FALSE(solution.convergence.eigenvalue_bracket_proven);
}

// [OURS] TM §4.4, PostM1.10-x1: under PARCS's rule a nodal update after every outer iteration
// makes the hybrid solve of the vacuum grid diverge until Eq. (4.9) gives 1/k' ≤ 0. The solve
// stops not converged on that iteration, keeping the k of the iteration before, instead of
// aborting; the steady state is still scaled to the core power.
TEST(EigenvalueSolve, ParcsRuleStopsWhenTheEigenvalueIsNotPositive) {
    const std::vector<HeterogeneousGrid> grids = heterogeneous_grids();
    const auto vacuum =
        std::ranges::find(grids, std::string("vacuum_exterior"), &HeterogeneousGrid::name);
    ASSERT_NE(vacuum, grids.end());
    SolverOptions options = verification_options();
    options.kernel = KernelChoice::hybrid;
    options.wielandt_shift_rule = WielandtShiftRule::parcs;
    options.nodal_update_period = 1;
    const SteadyState result =
        solve_steady_state(vacuum->reactor, vacuum->xs, options, 1.0e6, Parallelism::serial());
    const ConvergenceState& convergence = result.convergence;
    EXPECT_FALSE(convergence.converged);
    EXPECT_TRUE(convergence.eigenvalue_not_positive);
    EXPECT_FALSE(convergence.fission_source_not_positive);
    EXPECT_LT(convergence.outer_iterations, options.outer_iteration_limit);
    EXPECT_TRUE(std::isinf(convergence.eigenvalue_change));
    EXPECT_TRUE(std::isfinite(result.k_eff));
    EXPECT_GT(result.k_eff, 0.0);
    const double total_w = std::accumulate(result.power_w.begin(), result.power_w.end(), 0.0);
    EXPECT_NEAR(total_w, 1.0e6, 1.0e-9 * 1.0e6);
}

// TM §6.2 and the coupled pass: a pass whose fields are not converged keeps the outer iteration
// going, so the solve reaches its limit without converging.
TEST(EigenvalueSolve, UnconvergedFieldsKeepTheSolveGoing) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    const NodalUpdateHook hook = [&system](std::span<const double>, double, bool /*tests_held*/) {
        return NodalUpdate{
            .record = {},
            .system = system,
            .coupled_pass = CoupledPassRecord{.moderator_density_change = 1.0,
                                              .doppler_temperature_change = 1.0,
                                              .fields_converged = false},
        };
    };
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    options.outer_iteration_limit = 40;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), hook);
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, 40);
    EXPECT_GT(solution.convergence.coupled_passes, 0);
}

// A stop from the hook ends the solve at once and unconverged; the k_eff returned is the one the
// hook received.
TEST(EigenvalueSolve, HookStopEndsTheSolveAtTheEigenvalueItReceived) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    std::vector<double> k_seen;
    const NodalUpdateHook hook = [&system, &k_seen](std::span<const double>, double k_eff,
                                                    bool /*tests_held*/) {
        k_seen.push_back(k_eff);
        return NodalUpdate{.record = {}, .system = system, .stop = true};
    };
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    const EigenvalueSolution solution =
        solve_eigenvalue(system, options, Parallelism::serial(), hook);
    ASSERT_EQ(k_seen.size(), 1U);
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_DOUBLE_EQ(solution.k_eff, k_seen.front());
}

// A poison update that skipped nodes blocks convergence at each nodal update, while a clean update
// of the same run lets the solve converge; the record of the last update is kept in the state.
TEST(EigenvalueSolve, SkippedPoisonUpdateBlocksConvergence) {
    const Slab slab = make_slab();
    const CmfdSystem system = slab_system(slab);
    SolverOptions options = verification_options();
    options.nodal_update_period = 1;
    const PoisonUpdateRecord skipped{.skipped_nodes = 1, .xenon_density_change = 2.0e-6};
    const PoisonUpdateRecord clean{.skipped_nodes = 0, .xenon_density_change = 2.0e-6};
    const auto run = [&](const PoisonUpdateRecord& record) {
        const NodalUpdateHook hook = [&system, &record](std::span<const double>, double, bool) {
            return NodalUpdate{.record = {}, .system = system, .poison_update = record};
        };
        return solve_eigenvalue(system, options, Parallelism::serial(), hook);
    };
    const EigenvalueSolution blocked = run(skipped);
    EXPECT_FALSE(blocked.convergence.converged);
    EXPECT_GT(blocked.convergence.poison_updates, 0);
    EXPECT_EQ(blocked.convergence.poison_updates, blocked.convergence.nodal_updates);
    EXPECT_EQ(blocked.convergence.poison_update.skipped_nodes, 1);
    EXPECT_EQ(blocked.convergence.poison_update.xenon_density_change, 2.0e-6);

    const EigenvalueSolution unblocked = run(clean);
    EXPECT_TRUE(unblocked.convergence.converged);
    EXPECT_EQ(unblocked.convergence.poison_update.skipped_nodes, 0);
}
} // namespace nts::test
