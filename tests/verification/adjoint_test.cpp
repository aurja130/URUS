// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Milestone 1 plan §5, "Forward and adjoint eigenvalues" and "Adjoint volume weighting": the
// adjoint of TM Eq. (9.1) (PARCS §9.4) at the verification tolerances, against a dense oracle of
// the transposed volume-integrated eigenproblem and against the forward flux of a self-adjoint
// problem.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <iostream>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

struct Grid {
    std::string name;
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

// Fuel everywhere except the last x column, which is reflector.
[[nodiscard]] Grid make_grid(std::string name, ReactorDescription reactor) {
    Grid grid{.name = std::move(name), .reactor = std::move(reactor), .xs = {}};
    const std::size_t nx = grid.reactor.nx();
    for (std::size_t node = 0; node < grid.reactor.node_count(); ++node) {
        const std::size_t i = grid.reactor.node_positions[node] % nx;
        grid.xs.push_back(i + 1 == nx ? example_reflector() : example_fuel());
    }
    return grid;
}

// Three small heterogeneous problems on non-uniform meshes with excluded positions. Each
// bounding-face kind (reflective, vacuum, zero flux, albedo) appears in every problem, and the
// exterior faces of the excluded positions are zero flux, vacuum and albedo in turn. Face order:
// x-, x+, y-, y+, z-, z+.
[[nodiscard]] std::vector<Grid> grids() {
    std::vector<Grid> result;
    // Position 11 = (x 2, y 1, z 1) excluded: an edge notch.
    result.push_back(make_grid(
        "zero_flux_exterior",
        make_reactor({4.0, 8.0, 12.0}, {10.0, 14.0}, {10.0, 14.0},
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::albedo, {0.3, 0.6}),
                      boundary(BoundaryKind::vacuum), boundary(BoundaryKind::reflective)},
                     boundary(BoundaryKind::zero_flux), {11})));
    // Position 0 = (x 0, y 0, z 0) excluded: a corner.
    result.push_back(make_grid(
        "vacuum_exterior",
        make_reactor({6.0, 3.0, 9.0}, {12.0, 5.0}, {7.0, 15.0},
                     {boundary(BoundaryKind::vacuum), boundary(BoundaryKind::albedo, {0.5, 0.2}),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::zero_flux),
                      boundary(BoundaryKind::albedo, {0.1, 0.4}), boundary(BoundaryKind::vacuum)},
                     boundary(BoundaryKind::vacuum), {0})));
    // Position 4 = (x 1, y 1, z 0) excluded: a hole with exterior faces on four sides and above.
    result.push_back(make_grid(
        "albedo_exterior",
        make_reactor({5.0, 10.0, 7.0}, {4.0, 9.0, 6.0}, {8.0, 16.0},
                     {boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.2, 0.7}), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.6, 0.3})},
                     boundary(BoundaryKind::albedo, {0.4, 0.7}), {4})));
    return result;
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

// The forward solve as solve_steady_state runs it (a nodal update and rebuild per outer
// iteration for a nodal kernel), with the system its residual is taken on.
struct Forward {
    EigenvalueSolution eigen;
    CmfdSystem final_system;
};

[[nodiscard]] Forward solve_forward(const Grid& grid, const SolverOptions& options) {
    const Parallelism serial = Parallelism::serial();
    CmfdCoupling coupling = make_cmfd_coupling(grid.reactor, grid.xs);
    const CmfdSystem system = assemble_cmfd_system(grid.reactor, coupling, grid.xs, serial);
    NodalUpdateHook hook;
    if (options.kernel != KernelChoice::finite_difference) {
        hook = [&grid, &options, &coupling, &serial](std::span<const double> flux, double k_eff) {
            NodalUpdate update;
            update.record = update_coupling_corrections(grid.reactor, grid.xs, options, flux, k_eff,
                                                        coupling, serial);
            update.system = assemble_cmfd_system(grid.reactor, coupling, grid.xs, serial);
            return update;
        };
    }
    EigenvalueSolution eigen = solve_eigenvalue(system, options, serial, hook);
    CmfdSystem final_system = eigen.final_system ? *eigen.final_system : system;
    return Forward{.eigen = std::move(eigen), .final_system = std::move(final_system)};
}

// Dense oracle of TM Eq. (9.1): (VM)ᵀφ* = λ(VF)ᵀφ* ⇔ (VM)^{-T}(VF)ᵀφ* = kφ*, k = 1/λ. The
// fundamental mode is the eigenvalue of largest real part, real by the Perron-Frobenius theorem;
// its eigenvector is φ* itself (V on both sides). Scaled by the adjoint normalization
// Σ_n V_n φ*_{n,0} S_n = Σ_n V_n S_n, S = (Fφ)_{n,0} of the forward flux.
struct Oracle {
    double k_eff = 0.0;
    std::vector<double> flux;
};

[[nodiscard]] Oracle dense_adjoint(const CmfdSystem& system, std::span<const double> forward_flux,
                                   std::span<const double> volume_cm3) {
    const Eigen::Index rows = system.migration.rows();
    Eigen::MatrixXd vm = system.migration.toDense();
    Eigen::MatrixXd vf = system.production.toDense();
    for (Eigen::Index row = 0; row < rows; ++row) {
        const double v = volume_cm3[static_cast<std::size_t>(row) / energy_group_count];
        vm.row(row) *= v;
        vf.row(row) *= v;
    }
    const Eigen::MatrixXd q = vm.transpose().partialPivLu().solve(vf.transpose());
    const Eigen::EigenSolver<Eigen::MatrixXd> solver(q);

    Eigen::Index dominant = 0;
    for (Eigen::Index i = 1; i < rows; ++i) {
        if (solver.eigenvalues()[i].real() > solver.eigenvalues()[dominant].real()) {
            dominant = i;
        }
    }
    const std::complex<double> k = solver.eigenvalues()[dominant];
    EXPECT_EQ(k.imag(), 0.0);

    const Eigen::VectorXd phi_star = solver.eigenvectors().col(dominant).real();
    const Eigen::VectorXd phi = Eigen::Map<const Eigen::VectorXd>(forward_flux.data(), rows);
    const Eigen::VectorXd f_phi = system.production * phi;
    double target = 0.0;
    double weighted = 0.0;
    for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
        const auto row = static_cast<Eigen::Index>(unknown_index(node, 0));
        target += volume_cm3[node] * f_phi[row];
        weighted += volume_cm3[node] * phi_star[row] * f_phi[row];
    }
    const double scale = target / weighted;

    Oracle oracle{.k_eff = k.real(), .flux = std::vector<double>(static_cast<std::size_t>(rows))};
    for (Eigen::Index row = 0; row < rows; ++row) {
        oracle.flux[static_cast<std::size_t>(row)] = scale * phi_star[row];
    }
    return oracle;
}

// Plan §5 "Forward and adjoint eigenvalues": the adjoint k equals the forward k within 1e-10
// (eigenvalues of transposed matrices; the iteration converges k to 1e-12); both agree with the
// dense oracle within 1e-10; every adjoint unknown is positive and matches the oracle within 1e-9
// relative (fission source converged to 1e-10 in L∞).
void expect_adjoint_matches_oracle(const Grid& grid, KernelChoice kernel, WielandtShiftRule rule) {
    SCOPED_TRACE(grid.name);
    SolverOptions options = verification_options();
    options.kernel = kernel;
    options.wielandt_shift_rule = rule;
    const Forward forward = solve_forward(grid, options);
    ASSERT_TRUE(forward.eigen.convergence.converged);
    ASSERT_EQ(forward.eigen.final_system.has_value(), kernel != KernelChoice::finite_difference);
    const std::vector<double> volume_cm3 = node_volumes(grid.reactor);

    const AdjointSolution adjoint = solve_adjoint(forward.final_system, forward.eigen.flux,
                                                  volume_cm3, options, Parallelism::serial());
    ASSERT_TRUE(adjoint.convergence.converged);
    const Oracle oracle = dense_adjoint(forward.final_system, forward.eigen.flux, volume_cm3);

    EXPECT_NEAR(adjoint.k_eff, forward.eigen.k_eff, 1e-10);
    EXPECT_NEAR(forward.eigen.k_eff, oracle.k_eff, 1e-10);
    EXPECT_NEAR(adjoint.k_eff, oracle.k_eff, 1e-10);
    ASSERT_EQ(adjoint.flux.size(), oracle.flux.size());
    double largest_relative = 0.0;
    for (std::size_t index = 0; index < oracle.flux.size(); ++index) {
        EXPECT_TRUE(std::isfinite(adjoint.flux[index])) << "unknown " << index;
        EXPECT_GT(adjoint.flux[index], 0.0) << "unknown " << index;
        EXPECT_NEAR(adjoint.flux[index], oracle.flux[index], 1e-9 * std::abs(oracle.flux[index]))
            << "unknown " << index;
        largest_relative =
            std::max(largest_relative, std::abs((adjoint.flux[index] / oracle.flux[index]) - 1.0));
    }

    const ConvergenceState& f = forward.eigen.convergence;
    const ConvergenceState& a = adjoint.convergence;
    std::cout << std::format(
        "[adjoint {} {}] k = {:.15f}, adjoint - forward = {:.3e}, oracle - forward = {:.3e}, "
        "largest relative flux difference = {:.3e}\n"
        "[adjoint {} {}] forward: outer = {}, inner = {}, nodal updates = {}, dk = {:.2e}, "
        "L2 = {:.2e}, Linf = {:.2e}, residual = {:.2e}; adjoint: outer = {}, inner = {}, "
        "dk = {:.2e}, L2 = {:.2e}, Linf = {:.2e}, residual = {:.2e}\n",
        grid.name, kernel_choice_name(kernel), forward.eigen.k_eff,
        adjoint.k_eff - forward.eigen.k_eff, oracle.k_eff - forward.eigen.k_eff, largest_relative,
        grid.name, kernel_choice_name(kernel), f.outer_iterations, f.inner_iterations,
        f.nodal_updates, f.eigenvalue_change, f.fission_source_l2_change,
        f.fission_source_linf_change, f.residual, a.outer_iterations, a.inner_iterations,
        a.eigenvalue_change, a.fission_source_l2_change, a.fission_source_linf_change, a.residual);
}

[[nodiscard]] std::string
shift_rule_test_name(const testing::TestParamInfo<WielandtShiftRule>& info) {
    return std::string(wielandt_shift_rule_name(info.param));
}

class AdjointVerification : public testing::TestWithParam<WielandtShiftRule> {};

} // namespace

// Finite differences (D̂ = 0).
TEST_P(AdjointVerification, FiniteDifferenceMatchesForwardEigenvalueAndDenseOracle) {
    for (const Grid& grid : grids()) {
        expect_adjoint_matches_oracle(grid, KernelChoice::finite_difference, GetParam());
    }
}

// The hybrid kernel, on the system of its last nodal update (D̂ frozen); M is not symmetric.
TEST_P(AdjointVerification, HybridMatchesForwardEigenvalueAndDenseOracleOnTheFinalSystem) {
    for (const Grid& grid : grids()) {
        expect_adjoint_matches_oracle(grid, KernelChoice::hybrid, GetParam());
    }
}

// Plan §5 "Adjoint volume weighting": with Σ_12 = 0 and νΣ_f2 = 0 the fast group decouples and its
// finite-difference operator VM is symmetric, so the fast adjoint is proportional to the fast
// forward flux. The widths differ by up to a factor 4, so weighting the volume twice or not at all
// makes φ*_1/φ_1 follow V^{±1}. Within 1e-9 relative per node.
TEST_P(AdjointVerification, FastAdjointIsProportionalToFastForwardFluxOnANonUniformMesh) {
    const NodeCrossSections fuel = make_cross_sections(1.4, 0.4, 0.010, 0.08, 0.0, 0.006, 0.0);
    Grid grid = make_grid(
        "self_adjoint",
        make_reactor({3.0, 12.0, 6.0}, {4.0, 9.0}, {5.0, 20.0},
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::albedo, {0.3, 0.6}), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::reflective)},
                     boundary(BoundaryKind::vacuum), {11}));
    for (NodeCrossSections& xs : grid.xs) {
        xs = fuel;
    }
    SolverOptions options = verification_options();
    options.wielandt_shift_rule = GetParam();
    const Forward forward = solve_forward(grid, options);
    ASSERT_TRUE(forward.eigen.convergence.converged);
    const AdjointSolution adjoint =
        solve_adjoint(forward.final_system, forward.eigen.flux, node_volumes(grid.reactor), options,
                      Parallelism::serial());
    ASSERT_TRUE(adjoint.convergence.converged);
    EXPECT_NEAR(adjoint.k_eff, forward.eigen.k_eff, 1e-10);

    std::vector<double> ratio(grid.reactor.node_count());
    double mean = 0.0;
    for (std::size_t node = 0; node < ratio.size(); ++node) {
        ratio[node] =
            adjoint.flux[unknown_index(node, 0)] / forward.eigen.flux[unknown_index(node, 0)];
        mean += ratio[node] / static_cast<double>(ratio.size());
    }
    double largest_relative = 0.0;
    for (std::size_t node = 0; node < ratio.size(); ++node) {
        EXPECT_NEAR(ratio[node], mean, 1e-9 * mean) << "node " << node;
        largest_relative = std::max(largest_relative, std::abs((ratio[node] / mean) - 1.0));
    }
    const ConvergenceState& f = forward.eigen.convergence;
    const ConvergenceState& a = adjoint.convergence;
    std::cout << std::format(
        "[adjoint volume weighting] k = {:.15f}, adjoint - forward = {:.3e}, largest relative "
        "deviation of the fast ratio = {:.3e}; forward: outer = {}, dk = {:.2e}, Linf = {:.2e}, "
        "residual = {:.2e}; adjoint: outer = {}, dk = {:.2e}, Linf = {:.2e}, residual = {:.2e}\n",
        forward.eigen.k_eff, adjoint.k_eff - forward.eigen.k_eff, largest_relative,
        f.outer_iterations, f.eigenvalue_change, f.fission_source_linf_change, f.residual,
        a.outer_iterations, a.eigenvalue_change, a.fission_source_linf_change, a.residual);
}

INSTANTIATE_TEST_SUITE_P(, AdjointVerification,
                         testing::Values(WielandtShiftRule::safeguarded, WielandtShiftRule::parcs),
                         shift_rule_test_name);

} // namespace nts::test
