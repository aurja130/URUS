// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::couple {
namespace {

using ::nts::test::boundary;
using ::nts::test::example_fuel;
using ::nts::test::make_reactor;
using ::nts::test::uniform_widths;

constexpr std::array<double, 2> wide_range{0.0, 2500.0};

CriticalBoronOptions search_options(double worth = 1e-4, double step_limit = 500.0,
                                    double tolerance = 0.05) {
    CriticalBoronOptions options;
    options.search = true;
    options.target_eigenvalue = 1.0;
    options.worth_estimate = worth;
    options.step_limit_ppm = step_limit;
    options.tolerance_ppm = tolerance;
    return options;
}

// k(C) = 1 + slope (C − root): the eigenvalue is linear in the boron, so the secant is exact.
double linear_k(double boron_ppm, double root_ppm, double slope) {
    return 1.0 + (slope * (boron_ppm - root_ppm));
}

TEST(CriticalBoronSearch, FirstStepUsesTheWorthEstimateAndTheSecondTheSecant) {
    // TM §6.3: s = −w at n = 1; the secant of the two latest pairs at n = 2. With k linear in C
    // (root 1200 ppm, slope −5e-5 per ppm) the second secant step lands on the root.
    CriticalBoronSearch search(search_options(), 1e-6, wide_range, 1000.0);
    const double slope = -5e-5;
    const BoronStepOutcome first = search.step(linear_k(1000.0, 1200.0, slope), true, true);
    EXPECT_FALSE(first.record.converged);
    EXPECT_NEAR(search.boron_ppm(), 1100.0, 1e-9);

    const BoronStepOutcome second = search.step(linear_k(1100.0, 1200.0, slope), true, true);
    EXPECT_FALSE(second.record.converged);
    EXPECT_NEAR(search.boron_ppm(), 1200.0, 1e-9);

    const CriticalBoronResult& result = search.result();
    ASSERT_EQ(result.history.size(), 2U);
    EXPECT_EQ(result.history[0].rule, BoronStepRule::worth_estimate);
    EXPECT_EQ(result.history[1].rule, BoronStepRule::secant);
    EXPECT_NEAR(result.history[0].boron_ppm, 1000.0, 0.0);
    EXPECT_NEAR(result.history[1].boron_ppm, 1100.0, 1e-9);
    EXPECT_NEAR(result.history[1].next_boron_ppm, 1200.0, 1e-9);
}

TEST(CriticalBoronSearch, PassesOnlyWhenTheEigenvalueAndTheBoronStepAreWithinTolerance) {
    // The boron test: |k − k_target| < ε_k, |ΔC| < ε_B and no clamp; both boundaries are strict.
    // The values are dyadic, so ΔC = (1 − k)/(−w) and |Δk| are exact in floating point.
    {
        // |Δk| = 0.25 = ε_k with |ΔC| = 0.25 < ε_B = 0.5: the eigenvalue term alone fails.
        CriticalBoronSearch search(search_options(1.0, 500.0, 0.5), 0.25, wide_range, 1000.0);
        const BoronStepOutcome outcome = search.step(1.25, true, true);
        EXPECT_EQ(outcome.record.eigenvalue_deviation, 0.25);
        EXPECT_EQ(outcome.record.boron_change_ppm, 0.25);
        EXPECT_FALSE(outcome.record.converged) << "|Δk| = ε_k must fail";
        EXPECT_FALSE(search.result().boron_converged);
    }
    {
        // |Δk| = 0.125 < ε_k = 0.25 with |ΔC| = 0.5 = ε_B: the boron step term alone fails.
        CriticalBoronSearch search(search_options(0.25, 500.0, 0.5), 0.25, wide_range, 1000.0);
        const BoronStepOutcome outcome = search.step(1.125, true, true);
        EXPECT_EQ(outcome.record.eigenvalue_deviation, 0.125);
        EXPECT_EQ(outcome.record.boron_change_ppm, 0.5);
        EXPECT_FALSE(outcome.record.converged) << "|ΔC| = ε_B must fail";
        EXPECT_FALSE(search.result().boron_converged);
    }
    {
        CriticalBoronSearch search(search_options(0.5, 500.0, 0.5), 0.25, wide_range, 1000.0);
        const BoronStepOutcome outcome = search.step(1.2, true, true);
        EXPECT_TRUE(outcome.record.converged);
        EXPECT_TRUE(search.result().boron_converged);
        EXPECT_NEAR(outcome.record.eigenvalue_deviation, 0.2, 1e-12);
        EXPECT_NEAR(outcome.record.boron_change_ppm, 0.4, 1e-12);
    }
}

TEST(CriticalBoronSearch, NonNegativeSecantFallsBackToTheWorthEstimate) {
    // k rises as C falls (secant ≥ 0, not negative): the step uses −w, not the secant.
    CriticalBoronSearch search(search_options(), 1e-6, wide_range, 1000.0);
    (void)search.step(0.99, true, true);
    EXPECT_NEAR(search.boron_ppm(), 900.0, 1e-9);
    (void)search.step(0.985, true, true);
    ASSERT_EQ(search.result().history.size(), 2U);
    EXPECT_EQ(search.result().history[1].rule, BoronStepRule::worth_estimate);
    EXPECT_NEAR(search.boron_ppm(), 750.0, 1e-9);
}

TEST(CriticalBoronSearch, ZeroDenominatorFallsBackToTheWorthEstimate) {
    // Repeated clamping at C_lo: C^(n−1) = C^(n−2) = 0, so the secant is 0/0 and not finite.
    CriticalBoronSearch search(search_options(), 1e-6, wide_range, 100.0);
    (void)search.step(0.95, false, true);
    (void)search.step(0.96, false, true);
    (void)search.step(0.97, true, true);
    const CriticalBoronResult& result = search.result();
    ASSERT_EQ(result.history.size(), 3U);
    EXPECT_EQ(result.history[2].rule, BoronStepRule::worth_estimate);
    EXPECT_NEAR(search.boron_ppm(), 0.0, 0.0);
}

TEST(CriticalBoronSearch, StepLimitCutsALargeStepAndRecordsIt) {
    // ΔC = (1.1 − 1)/1e-4 = 1000 ppm, cut to the 500 ppm limit.
    CriticalBoronSearch search(search_options(), 1e-6, wide_range, 1000.0);
    (void)search.step(1.1, true, true);
    ASSERT_EQ(search.result().history.size(), 1U);
    EXPECT_TRUE(search.result().history[0].step_limited);
    EXPECT_NEAR(search.boron_ppm(), 1500.0, 1e-9);
}

TEST(CriticalBoronSearch, RangeClampActsAtBothEndsAndFailsTheBoronTest) {
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 100.0);
        const BoronStepOutcome outcome = search.step(0.95, true, true);
        EXPECT_FALSE(outcome.record.converged);
        EXPECT_EQ(search.result().history[0].range_clamp, -1);
        EXPECT_EQ(search.boron_ppm(), 0.0);
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 2400.0);
        const BoronStepOutcome outcome = search.step(1.04, true, true);
        EXPECT_FALSE(outcome.record.converged);
        EXPECT_EQ(search.result().history[0].range_clamp, 1);
        EXPECT_EQ(search.boron_ppm(), 2500.0);
    }
}

TEST(CriticalBoronSearch, ClampActingFailsTheBoronTestEvenWithinTolerances) {
    // k is within ε_k = 1e-6 and |ΔC| = 5e-4 < ε_B = 1e-3, but the unclamped 2500.0005 is clamped
    // to 2500: the clamp alone fails the boron test, and the boron is the end.
    CriticalBoronSearch search(search_options(1e-4, 500.0, 1e-3), 1e-6, wide_range, 2499.9995);
    const BoronStepOutcome outcome = search.step(1.0 + 1e-7, true, true);
    EXPECT_LT(std::abs(outcome.record.boron_change_ppm), 1e-3);
    EXPECT_LT(std::abs(outcome.record.eigenvalue_deviation), 1e-6);
    EXPECT_FALSE(outcome.record.converged);
    EXPECT_FALSE(search.result().boron_converged);
    ASSERT_EQ(search.result().history.size(), 1U);
    EXPECT_EQ(search.result().history[0].range_clamp, 1);
    EXPECT_EQ(search.boron_ppm(), 2500.0);
}

TEST(CriticalBoronSearch, RangeEndStopNeedsEveryCondition) {
    // Start at C_lo = 0 with k below the target: the unclamped step lies below the end.
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 0.0);
        const BoronStepOutcome outcome = search.step(0.95, true, true);
        EXPECT_TRUE(outcome.range_end_stop);
        EXPECT_TRUE(search.result().stopped_at_range_end);
        EXPECT_EQ(search.boron_ppm(), 0.0);
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 0.0);
        const BoronStepOutcome outcome = search.step(0.95, false, true);
        EXPECT_FALSE(outcome.range_end_stop) << "Eq. (4.10) must hold at this iteration";
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 0.0);
        const BoronStepOutcome outcome = search.step(0.95, true, false);
        EXPECT_FALSE(outcome.range_end_stop) << "the coupled pass must meet the field test";
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 100.0);
        const BoronStepOutcome outcome = search.step(0.95, true, true);
        EXPECT_FALSE(outcome.range_end_stop) << "C^(n−1) is not a range end";
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 0.0);
        const BoronStepOutcome outcome = search.step(1.05, true, true);
        EXPECT_FALSE(outcome.range_end_stop) << "the unclamped step does not leave the range";
    }
}

TEST(CriticalBoronSearch, UpperRangeEndStopsWhenTheStepPointsBeyondIt) {
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 2500.0);
        const BoronStepOutcome outcome = search.step(1.05, true, true);
        EXPECT_TRUE(outcome.range_end_stop);
        EXPECT_TRUE(search.result().stopped_at_range_end);
        EXPECT_EQ(search.result().history[0].range_clamp, 1);
        EXPECT_EQ(search.boron_ppm(), 2500.0);
    }
    {
        // The step at the upper end points down (k below the target): it stays in the range.
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 2500.0);
        const BoronStepOutcome outcome = search.step(0.95, true, true);
        EXPECT_FALSE(outcome.range_end_stop) << "a downward step from the upper end is not a stop";
        EXPECT_FALSE(search.result().stopped_at_range_end);
        EXPECT_NEAR(search.boron_ppm(), 2000.0, 1e-9);
    }
    {
        CriticalBoronSearch search(search_options(), 1e-6, wide_range, 2500.0);
        const BoronStepOutcome outcome = search.step(1.05, false, true);
        EXPECT_FALSE(outcome.range_end_stop) << "Eq. (4.10) must hold at the upper end too";
    }
}

TEST(CriticalBoronSearch, HistoryRecordsEachStepAndTheResultTheBoronInEffect) {
    CriticalBoronSearch search(search_options(), 1e-6, wide_range, 1000.0);
    (void)search.step(1.01, true, true);
    (void)search.step(1.005, true, true);
    const CriticalBoronResult& result = search.result();
    EXPECT_EQ(result.target_eigenvalue, 1.0);
    EXPECT_EQ(result.range_ppm, wide_range);
    EXPECT_EQ(result.history.size(), 2U);
    EXPECT_NEAR(result.history[1].k_eff, 1.005, 0.0);
    EXPECT_EQ(result.boron_ppm, search.boron_ppm());
    EXPECT_FALSE(result.stopped_at_range_end);
}

// A homogeneous reflective 2 x 2 x 2 core, the eigenvalue solve of the nodal hook tests.
struct Homogeneous {
    ReactorDescription reactor =
        make_reactor(uniform_widths(2.0, 2), uniform_widths(2.0, 2), uniform_widths(2.0, 2),
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)});
    std::vector<NodeCrossSections> xs =
        std::vector<NodeCrossSections>(reactor.node_count(), example_fuel());
};

// The boron steps the hook reports: each call returns the boron record of `steps[call]`, the
// last one repeated. The system is returned unchanged (no coupling correction update).
NodalUpdateHook boron_hook(const CmfdSystem& system, std::vector<BoronStepRecord> steps,
                           std::vector<bool>& tests_seen) {
    std::size_t call = 0;
    return [&system, steps = std::move(steps), &tests_seen,
            call](std::span<const double> /*flux*/, double /*k_eff*/, bool tests_held) mutable {
        tests_seen.push_back(tests_held);
        const std::size_t index = std::min(call, steps.size() - 1);
        ++call;
        NodalUpdate update{.record = {},
                           .system = system,
                           .coupling_corrections_updated = false,
                           .boron_step = steps[index]};
        return update;
    };
}

TEST(EigenvalueBoronGating, ConvergenceNeedsTheBoronStepToPass) {
    Homogeneous core;
    const CmfdSystem system = assemble_cmfd_system(
        core.reactor, make_cmfd_coupling(core.reactor, core.xs), core.xs, Parallelism::serial());
    SolverOptions options = ::nts::test::verification_options();
    options.nodal_update_period = 1;

    std::vector<bool> tests_seen;
    const BoronStepRecord failing{.boron_ppm = 1000.0,
                                  .boron_change_ppm = 1.0,
                                  .eigenvalue_deviation = 0.0,
                                  .converged = false};
    const BoronStepRecord passing{.boron_ppm = 1000.0,
                                  .boron_change_ppm = 0.0,
                                  .eigenvalue_deviation = 0.0,
                                  .converged = true};
    const EigenvalueSolution solution = solve_eigenvalue(
        system, options, Parallelism::serial(), boron_hook(system, {failing, passing}, tests_seen));
    EXPECT_TRUE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.boron_steps, 2);
    EXPECT_EQ(solution.convergence.boron_step.converged, true);
    EXPECT_EQ(solution.convergence.boron_step.boron_ppm, 1000.0);
    ASSERT_FALSE(tests_seen.empty());
    EXPECT_FALSE(tests_seen.front()) << "the first outer iteration cannot pass Eq. (4.10)";
    EXPECT_TRUE(tests_seen.back());
}

TEST(EigenvalueBoronGating, AFailingBoronStepKeepsTheSolveNotConverged) {
    Homogeneous core;
    const CmfdSystem system = assemble_cmfd_system(
        core.reactor, make_cmfd_coupling(core.reactor, core.xs), core.xs, Parallelism::serial());
    SolverOptions options = ::nts::test::verification_options();
    options.nodal_update_period = 10000;
    options.outer_iteration_limit = 40;

    std::vector<bool> tests_seen;
    const BoronStepRecord failing{.boron_ppm = 1000.0,
                                  .boron_change_ppm = 1.0,
                                  .eigenvalue_deviation = 0.0,
                                  .converged = false};
    const EigenvalueSolution solution = solve_eigenvalue(system, options, Parallelism::serial(),
                                                         boron_hook(system, {failing}, tests_seen));
    EXPECT_FALSE(solution.convergence.converged);
    EXPECT_EQ(solution.convergence.outer_iterations, options.outer_iteration_limit);
    EXPECT_EQ(solution.convergence.boron_steps, static_cast<std::int64_t>(tests_seen.size()));
    EXPECT_TRUE(std::ranges::any_of(tests_seen, [](bool held) { return held; }));
    EXPECT_FALSE(solution.convergence.boron_step.converged);
}

} // namespace
} // namespace nts::couple
