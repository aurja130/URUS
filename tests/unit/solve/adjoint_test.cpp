// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

struct Box {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

// A box with vacuum on x+ and y+, reflective on the other faces (k below k∞ by leakage). The
// nodes of the last x column take `reflector`, the others `fuel`.
[[nodiscard]] Box make_box(std::vector<double> width_x_cm, std::vector<double> width_y_cm,
                           std::vector<double> width_z_cm, const NodeCrossSections& fuel,
                           const NodeCrossSections& reflector) {
    const std::array<BoundaryCondition, face_count> faces{
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    Box box{.reactor = make_reactor(std::move(width_x_cm), std::move(width_y_cm),
                                    std::move(width_z_cm), faces),
            .xs = {}};
    const std::size_t nx = box.reactor.nx();
    for (std::size_t node = 0; node < box.reactor.node_count(); ++node) {
        const std::size_t i = box.reactor.node_positions[node] % nx;
        box.xs.push_back(i + 1 == nx ? reflector : fuel);
    }
    return box;
}

[[nodiscard]] std::vector<double> node_volumes(const ReactorDescription& reactor) {
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    std::vector<double> volume_cm3(reactor.node_count());
    for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        const std::size_t i = position % nx;
        const std::size_t j = (position / nx) % ny;
        const std::size_t k = position / (nx * ny);
        volume_cm3[node] = reactor.width_x_cm[i] * reactor.width_y_cm[j] * reactor.width_z_cm[k];
    }
    return volume_cm3;
}

// The forward solve as solve_steady_state runs it (nodal updates for a nodal kernel), with the
// system the residual is taken on.
struct Forward {
    EigenvalueSolution eigen;
    CmfdSystem final_system;
};

[[nodiscard]] Forward solve_forward(const Box& box, const SolverOptions& options) {
    const Parallelism serial = Parallelism::serial();
    CmfdCoupling coupling = make_cmfd_coupling(box.reactor, box.xs);
    const CmfdSystem system = assemble_cmfd_system(box.reactor, coupling, box.xs, serial);
    NodalUpdateHook hook;
    if (options.kernel != KernelChoice::finite_difference) {
        hook = [&box, &options, &coupling, &serial](std::span<const double> flux, double k_eff,
                                                    bool /*tests_held*/) {
            NodalUpdate update;
            update.record = update_coupling_corrections(box.reactor, box.xs, options, flux, k_eff,
                                                        coupling, serial);
            update.system = assemble_cmfd_system(box.reactor, coupling, box.xs, serial);
            return update;
        };
    }
    EigenvalueSolution eigen = solve_eigenvalue(system, options, serial, hook);
    CmfdSystem final_system = eigen.final_system ? *eigen.final_system : system;
    return Forward{.eigen = std::move(eigen), .final_system = std::move(final_system)};
}

} // namespace

// TM Eq. (9.1): w = Vφ* solves Mᵀw = λFᵀw with the eigenvalue of the forward problem; the
// adjoint normalization makes Σ_n V_n φ*_{n,0} S_n = Σ_n V_n S_n with S = (Fφ)_0 of the forward
// flux.
TEST(AdjointSolve, SatisfiesTheTransposedEigenproblemAndNormalization) {
    const Box box = make_box({4.0, 8.0}, {5.0, 10.0}, {6.0}, example_fuel(), example_reflector());
    const SolverOptions options = verification_options();
    const Forward forward = solve_forward(box, options);
    ASSERT_TRUE(forward.eigen.convergence.converged);
    const std::vector<double> volume_cm3 = node_volumes(box.reactor);
    const AdjointSolution adjoint = solve_adjoint(forward.final_system, forward.eigen.flux,
                                                  volume_cm3, options, Parallelism::serial());
    ASSERT_TRUE(adjoint.convergence.converged);
    EXPECT_NEAR(adjoint.k_eff, forward.eigen.k_eff, 1e-10);

    const CmfdSystem& final_system = forward.final_system;
    Eigen::VectorXd w(static_cast<Eigen::Index>(adjoint.flux.size()));
    for (std::size_t index = 0; index < adjoint.flux.size(); ++index) {
        w[static_cast<Eigen::Index>(index)] =
            volume_cm3[index / energy_group_count] * adjoint.flux[index];
    }
    const double lambda = 1.0 / adjoint.k_eff;
    const Eigen::VectorXd lhs = final_system.migration.transpose() * w;
    const Eigen::VectorXd rhs = lambda * (final_system.production.transpose() * w);
    const double residual = (lhs - rhs).norm() / rhs.norm();
    EXPECT_LT(residual, 1e-9);
    EXPECT_NEAR(residual, adjoint.convergence.residual, 1e-12);

    for (const double value : adjoint.flux) {
        EXPECT_GT(value, 0.0);
    }

    const auto rows = static_cast<Eigen::Index>(forward.eigen.flux.size());
    const Eigen::VectorXd phi = Eigen::Map<const Eigen::VectorXd>(forward.eigen.flux.data(), rows);
    const Eigen::VectorXd f_phi = final_system.production * phi;
    double target = 0.0;
    double weighted = 0.0;
    for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
        const auto row = static_cast<Eigen::Index>(unknown_index(node, 0));
        target += volume_cm3[node] * f_phi[row];
        weighted += volume_cm3[node] * adjoint.flux[unknown_index(node, 0)] * f_phi[row];
    }
    EXPECT_NEAR(weighted, target, 1e-12 * std::abs(target));
}

// A coupling correction that exceeds the diffusion coupling gives one entry of M the wrong sign,
// and the thermal adjoint of the node beyond it turns negative (milestone 3 plan §3 3.3). In the
// reflector it is counted, but not among the entries in nodes with fission.
TEST(AdjointSolve, NegativeEntriesInNodesWithFissionAreCountedApart) {
    const Box box =
        make_box({10.0, 10.0, 20.0}, {10.0}, {10.0}, example_fuel(), example_reflector());
    const SolverOptions options = verification_options();
    const Forward forward = solve_forward(box, options);
    ASSERT_TRUE(forward.eigen.convergence.converged);
    const auto with_wrong_sign = [&](std::size_t from, std::size_t to) {
        CmfdSystem system = forward.final_system;
        const auto row = static_cast<Eigen::Index>(unknown_index(from, 1));
        const auto column = static_cast<Eigen::Index>(unknown_index(to, 1));
        EXPECT_LT(system.migration.coeff(row, column), 0.0);
        system.migration.coeffRef(row, column) *= -0.5;
        return solve_adjoint(system, forward.eigen.flux, node_volumes(box.reactor), options,
                             Parallelism::serial());
    };
    const AdjointSolution reflector = with_wrong_sign(1, 2);
    EXPECT_TRUE(reflector.convergence.converged);
    EXPECT_LT(reflector.flux[unknown_index(2, 1)], 0.0);
    EXPECT_EQ(reflector.convergence.non_positive_flux_entries, 1);
    EXPECT_EQ(reflector.convergence.non_positive_fission_entries, 0);
    EXPECT_EQ(reflector.convergence.smallest_flux_ratio,
              std::ranges::min(reflector.flux) / std::ranges::max(reflector.flux));
    EXPECT_LT(reflector.convergence.smallest_flux_ratio, 0.0);

    // The same sign fault between the two fuel nodes, large enough to turn a fuel entry negative.
    CmfdSystem system = forward.final_system;
    const auto row = static_cast<Eigen::Index>(unknown_index(0, 1));
    const auto column = static_cast<Eigen::Index>(unknown_index(1, 1));
    system.migration.coeffRef(row, column) *= -30.0;
    const AdjointSolution fuel = solve_adjoint(
        system, forward.eigen.flux, node_volumes(box.reactor), options, Parallelism::serial());
    EXPECT_LE(fuel.flux[unknown_index(1, 1)], 0.0);
    EXPECT_GE(fuel.convergence.non_positive_fission_entries, 1);
}

// Fᵀw has row (n,1) = νΣ_f2 w_{n,0} when νΣ_f1 = 0, so the adjoint δ_L∞ is non-zero there (TM
// Eq. (4.10) over both group rows).
TEST(AdjointSolve, FissileChangeCountsTheThermalRowOfTheTransposedSource) {
    const NodeCrossSections fuel = make_cross_sections(1.4, 0.4, 0.010, 0.08, 0.017, 0.0, 0.11);
    const Box box = make_box({10.0, 10.0}, {10.0}, {10.0}, fuel, fuel);
    const SolverOptions options = verification_options();
    const Forward forward = solve_forward(box, options);
    ASSERT_TRUE(forward.eigen.convergence.converged);
    SolverOptions limited = options;
    limited.outer_iteration_limit = 2;
    const AdjointSolution adjoint =
        solve_adjoint(forward.final_system, forward.eigen.flux, node_volumes(box.reactor), limited,
                      Parallelism::serial());
    EXPECT_FALSE(adjoint.convergence.converged);
    EXPECT_GT(adjoint.convergence.fission_source_linf_change, 0.0);
}

// The nodal kernels return the system of their last update; the adjoint is solved on it.
TEST(AdjointSolve, FinalSystemIsPresentExactlyForNodalKernels) {
    const NodeCrossSections fuel = example_fuel();
    const Box box = make_box({4.0, 8.0}, {5.0, 10.0}, {6.0}, fuel, example_reflector());
    SolverOptions options = verification_options();

    options.kernel = KernelChoice::finite_difference;
    EXPECT_FALSE(solve_forward(box, options).eigen.final_system.has_value());

    options.kernel = KernelChoice::hybrid;
    const Forward nodal = solve_forward(box, options);
    ASSERT_TRUE(nodal.eigen.convergence.converged);
    ASSERT_TRUE(nodal.eigen.final_system.has_value());
    // The forward residual ‖Mφ − λFφ‖₂/‖λFφ‖₂ (TM §4.6) recomputed on final_system (copied into
    // nodal.final_system) is the reported one, which the solver takes on the last update's system.
    const auto rows = static_cast<Eigen::Index>(nodal.eigen.flux.size());
    const Eigen::VectorXd phi = Eigen::Map<const Eigen::VectorXd>(nodal.eigen.flux.data(), rows);
    const Eigen::VectorXd lambda_f_phi =
        (1.0 / nodal.eigen.k_eff) * (nodal.final_system.production * phi);
    const double residual =
        (nodal.final_system.migration * phi - lambda_f_phi).norm() / lambda_f_phi.norm();
    EXPECT_NEAR(residual, nodal.eigen.convergence.residual, 1e-13);
    const AdjointSolution adjoint =
        solve_adjoint(nodal.final_system, nodal.eigen.flux, node_volumes(box.reactor), options,
                      Parallelism::serial());
    EXPECT_TRUE(adjoint.convergence.converged);
}

// SteadyState::adjoint is present exactly when the adjoint was requested and the forward solve
// converged; the forward results do not depend on the request.
TEST(SteadyStateAdjoint, PresentExactlyWhenRequestedAndConverged) {
    const Box box = make_box({4.0, 8.0}, {5.0, 10.0}, {6.0}, example_fuel(), example_reflector());
    SolverOptions options = verification_options();
    const SteadyState forward_only =
        solve_steady_state(box.reactor, box.xs, options, 1.0e6, Parallelism::serial());
    EXPECT_FALSE(forward_only.adjoint.has_value());

    options.adjoint = true;
    const SteadyState with_adjoint =
        solve_steady_state(box.reactor, box.xs, options, 1.0e6, Parallelism::serial());
    ASSERT_TRUE(with_adjoint.convergence.converged);
    ASSERT_TRUE(with_adjoint.adjoint.has_value());
    EXPECT_TRUE(with_adjoint.adjoint.has_value() && with_adjoint.adjoint->convergence.converged);
    EXPECT_EQ(with_adjoint.k_eff, forward_only.k_eff);
    EXPECT_EQ(with_adjoint.flux, forward_only.flux);

    options.outer_iteration_limit = 1;
    const SteadyState limited =
        solve_steady_state(box.reactor, box.xs, options, 1.0e6, Parallelism::serial());
    EXPECT_FALSE(limited.convergence.converged);
    EXPECT_FALSE(limited.adjoint.has_value());
}

} // namespace nts::test
