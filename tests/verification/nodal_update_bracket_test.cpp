// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Milestone 1 plan §3 1.10, against a dense oracle: after each nodal update the eigenvalue bracket
// of the rebuilt matrix, evaluated at the current flux, contains that matrix's dominant eigenvalue
// when a bound vector proves it (TM Eq. (4.11)), and the next outer iteration is shifted by it
// (TM Eq. (4.12)).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/eigenvalue.hpp"

#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iostream>
#include <span>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// The dominant eigenvalue k0 of the pair (M, F): the largest real eigenvalue of M⁻¹F, since
// F φ = k M φ ⇔ M⁻¹F φ = k φ, real by the Perron-Frobenius theorem.
[[nodiscard]] double dominant_eigenvalue(const CmfdSystem& system) {
    const Eigen::MatrixXd m = system.migration.toDense();
    const Eigen::MatrixXd f = system.production.toDense();
    const Eigen::MatrixXd q = m.partialPivLu().solve(f);
    const Eigen::EigenSolver<Eigen::MatrixXd> solver(q);
    Eigen::Index dominant = 0;
    for (Eigen::Index i = 1; i < q.rows(); ++i) {
        if (solver.eigenvalues()[i].real() > solver.eigenvalues()[dominant].real()) {
            dominant = i;
        }
    }
    EXPECT_EQ(solver.eigenvalues()[dominant].imag(), 0.0);
    return solver.eigenvalues()[dominant].real();
}

} // namespace

// TM Eqs. (4.11)-(4.12), 1.10: the hybrid kernel with the default nodal update period, as the
// adjoint verification runs it. Each nodal report's bracket, taken on the rebuilt matrix, contains
// that matrix's dominant eigenvalue wherever the bound vector proves it, and the report's shift is
// what the next ordinary iteration uses.
TEST(NodalUpdateBracket, HybridBracketOnTheRebuiltMatrixContainsItsDominantEigenvalue) {
    std::int64_t proven_total = 0;
    for (const HeterogeneousGrid& grid : heterogeneous_grids()) {
        SCOPED_TRACE(grid.name);
        SolverOptions options = verification_options();
        options.kernel = KernelChoice::hybrid;
        options.wielandt_shift_rule = WielandtShiftRule::safeguarded;
        const Parallelism serial = Parallelism::serial();
        CmfdCoupling coupling = make_cmfd_coupling(grid.reactor, grid.xs);
        const CmfdSystem system = assemble_cmfd_system(grid.reactor, coupling, grid.xs, serial);

        std::vector<CmfdSystem> rebuilt;
        const NodalUpdateHook hook = [&grid, &options, &coupling, &serial,
                                      &rebuilt](std::span<const double> flux, double k_eff) {
            NodalUpdate update;
            update.record = update_coupling_corrections(grid.reactor, grid.xs, options, flux, k_eff,
                                                        coupling, serial);
            update.system = assemble_cmfd_system(grid.reactor, coupling, grid.xs, serial);
            rebuilt.push_back(update.system);
            return update;
        };
        std::vector<OuterIterationReport> reports;
        const EigenvalueSolution solution = solve_eigenvalue(
            system, options, serial, hook,
            [&reports](const OuterIterationReport& report) { reports.push_back(report); });
        EXPECT_TRUE(solution.convergence.converged);
        ASSERT_EQ(static_cast<std::int64_t>(rebuilt.size()), solution.convergence.nodal_updates);

        std::int64_t proven = 0;
        std::size_t call = 0;
        for (std::size_t j = 0; j < reports.size(); ++j) {
            const OuterIterationReport& report = reports[j];
            if (!report.nodal_update) {
                continue;
            }
            ASSERT_LT(call, rebuilt.size());
            const CmfdSystem& matrix = rebuilt[call++];
            ASSERT_LT(j + 1, reports.size());
            const OuterIterationReport& next = reports[j + 1];
            EXPECT_FALSE(next.nodal_update);
            EXPECT_EQ(report.shifted_eigenvalue,
                      std::max(report.upper_bound, report.k_eff) + options.wielandt_shift);
            EXPECT_EQ(next.shifted_eigenvalue, report.shifted_eigenvalue);
            if (!report.bracket_proven) {
                continue;
            }
            ++proven;
            // The dense eigenvalue of a matrix of a few hundred rows is accurate to about 1e-14
            // relative; Eq. (4.11) is a bound in exact arithmetic, evaluated to round-off.
            const double k0 = dominant_eigenvalue(matrix);
            const double tolerance = 1.0e-12 * k0;
            EXPECT_LE(report.lower_bound, k0 + tolerance) << "nodal update " << call;
            EXPECT_GE(report.upper_bound + tolerance, k0) << "nodal update " << call;
        }
        EXPECT_EQ(static_cast<std::int64_t>(call), solution.convergence.nodal_updates);
        proven_total += proven;
        const ConvergenceState& conv = solution.convergence;
        std::cout << std::format("[nodal bracket {} hybrid] nodal updates = {}, proven = {}, "
                                 "k = {:.15f}, outer = {}, inner = {}, dk = {:.2e}, L2 = {:.2e}, "
                                 "Linf = {:.2e}, residual = {:.2e}\n",
                                 grid.name, call, proven, solution.k_eff, conv.outer_iterations,
                                 conv.inner_iterations, conv.eigenvalue_change,
                                 conv.fission_source_l2_change, conv.fission_source_linf_change,
                                 conv.residual);
    }
    EXPECT_GE(proven_total, 1);
}

} // namespace nts::test
