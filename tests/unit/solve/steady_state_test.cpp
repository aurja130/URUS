// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// Slab of four nodes along x (fuel, fuel, reflector, reflector), vacuum on the x faces and
// reflective on y and z; every node 15 x 10 x 10 cm^3.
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

[[nodiscard]] std::array<BoundaryCondition, face_count> reflective_faces() {
    std::array<BoundaryCondition, face_count> faces{};
    for (BoundaryCondition& face : faces) {
        face = boundary(BoundaryKind::reflective);
    }
    return faces;
}

// A reactor with `nx` x `ny` x `nz` equal nodes of 10 cm and `xs` of example fuel per node.
struct Grid {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

[[nodiscard]] Grid make_grid(std::size_t nx, std::size_t ny, std::size_t nz) {
    Grid grid{.reactor = make_reactor(uniform_widths(10.0 * static_cast<double>(nx), nx),
                                      uniform_widths(10.0 * static_cast<double>(ny), ny),
                                      uniform_widths(10.0 * static_cast<double>(nz), nz),
                                      reflective_faces()),
              .xs = {}};
    grid.xs.assign(grid.reactor.node_count(), example_fuel());
    return grid;
}

} // namespace

TEST(EigenvalueSolve, PowerSumsToTheThermalPowerAndFollowsVkappaPhi) {
    const Slab slab = make_slab();
    const double thermal_power_w = 2.5e6;
    const SteadyState state = solve_steady_state(slab.reactor, slab.xs, verification_options(),
                                                 thermal_power_w, Parallelism::serial());

    ASSERT_EQ(state.power_w.size(), slab.reactor.node_count());
    ASSERT_EQ(state.volume_cm3.size(), slab.reactor.node_count());
    double total_w = 0.0;
    for (double const power : state.power_w) {
        total_w += power;
    }
    EXPECT_NEAR(total_w, thermal_power_w, 1.0e-12 * thermal_power_w);

    // TM Eq. (3.10): P^m = V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2), with the scaled flux.
    for (std::size_t node = 0; node < slab.reactor.node_count(); ++node) {
        const double want =
            state.volume_cm3[node] *
            ((slab.xs[node].kappa_fission_j_per_cm[0] * state.flux[2 * node]) +
             (slab.xs[node].kappa_fission_j_per_cm[1] * state.flux[(2 * node) + 1]));
        EXPECT_NEAR(state.power_w[node], want, 1.0e-12 * thermal_power_w);
        EXPECT_NEAR(state.volume_cm3[node], 1500.0, 1.0e-12 * 1500.0); // 15 x 10 x 10 cm
    }
    EXPECT_TRUE(state.convergence.converged);
}

TEST(EigenvalueSolve, PowerWeightsNodesByTheirVolumes) {
    // Two identical nodes of volumes 70 and 105 cm^3 in a reflective box: the flux is flat,
    // so the power per node is proportional to the volume (ratio 1.5).
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    const ReactorDescription reactor = make_reactor({7.0, 10.5}, {10.0}, {1.0}, faces);
    const std::vector<NodeCrossSections> xs(reactor.node_count(), example_fuel());

    const SteadyState state =
        solve_steady_state(reactor, xs, verification_options(), 1.0e5, Parallelism::serial());
    EXPECT_NEAR(state.volume_cm3[0], 70.0, 1.0e-12 * 70.0);
    EXPECT_NEAR(state.volume_cm3[1], 105.0, 1.0e-12 * 105.0);
    EXPECT_NEAR(state.power_w[1] / state.power_w[0], 1.5, 1.0e-9);
    EXPECT_NEAR(state.power_w[0] + state.power_w[1], 1.0e5, 1.0e-12 * 1.0e5);
}

TEST(EigenvalueSolve, NonConvergedResultIsStillScaledToThePower) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.outer_iteration_limit = 2;
    const double thermal_power_w = 1.0e6;
    const SteadyState state =
        solve_steady_state(slab.reactor, slab.xs, options, thermal_power_w, Parallelism::serial());

    EXPECT_FALSE(state.convergence.converged);
    double total_w = 0.0;
    for (double const power : state.power_w) {
        total_w += power;
    }
    EXPECT_NEAR(total_w, thermal_power_w, 1.0e-12 * thermal_power_w);
}

TEST(EigenvalueSolve, FiniteDifferenceSolveHasNoNodalUpdates) {
    const Slab slab = make_slab();
    const SteadyState state = solve_steady_state(slab.reactor, slab.xs, verification_options(),
                                                 1.0e6, Parallelism::serial());
    EXPECT_TRUE(state.convergence.converged);
    EXPECT_EQ(state.convergence.nodal_updates, 0);
    EXPECT_EQ(state.convergence.skipped_face_updates, 0);
    EXPECT_EQ(state.convergence.dominance_loss_faces, 0);
}

// TM §6.1: with a nodal kernel the coupling corrections are updated in the outer loop; the
// solution is still scaled to the power.
TEST(EigenvalueSolve, NodalSolveConvergesAndScalesToThePower) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.kernel = KernelChoice::anm;
    const double thermal_power_w = 2.5e6;
    const SteadyState state =
        solve_steady_state(slab.reactor, slab.xs, options, thermal_power_w, Parallelism::serial());

    EXPECT_TRUE(state.convergence.converged);
    EXPECT_GE(state.convergence.nodal_updates, 1);
    double total_w = 0.0;
    for (double const power : state.power_w) {
        total_w += power;
    }
    EXPECT_NEAR(total_w, thermal_power_w, 1.0e-12 * thermal_power_w);
}

// TM §5.8: fuel nodes whose |1 − k∞/k_eff| lies on opposite sides of the switch threshold for the
// two kernels. Each update reverses the choice, so the solve ends only because NEM is kept.
TEST(EigenvalueSolve, NodesOnTheKernelSwitchLimitSettleOnNem) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.outer_iteration_limit = 1000;
    const auto solve = [&](KernelChoice kernel, double threshold) {
        options.kernel = kernel;
        options.kernel_switch_threshold = threshold;
        return solve_steady_state(slab.reactor, slab.xs, options, 1.0e6, Parallelism::serial());
    };
    const auto distance = [&](const SteadyState& state) {
        return std::abs(1.0 - (k_infinity(slab.xs[0]) / state.k_eff));
    };
    const SteadyState with_anm = solve(KernelChoice::anm, 0.01);
    // The reflector (k∞ = 0) is at distance 1 and keeps ANM; the fuel lies well below 0.9.
    const SteadyState fuel_on_nem = solve(KernelChoice::hybrid, 0.9);
    ASSERT_TRUE(with_anm.convergence.converged);
    ASSERT_TRUE(fuel_on_nem.convergence.converged);
    // On ANM the fuel is below the threshold set here and moves to NEM, on NEM above it.
    ASSERT_LT(distance(with_anm), distance(fuel_on_nem));

    const SteadyState state =
        solve(KernelChoice::hybrid, 0.5 * (distance(with_anm) + distance(fuel_on_nem)));
    EXPECT_TRUE(state.convergence.converged);
    EXPECT_NEAR(state.k_eff, fuel_on_nem.k_eff, 1.0e-10);
}

namespace {

// The problem input of `reactor`; every settings document is in place.
ProblemInput in_place_input(const ReactorDescription& reactor) {
    ProblemInput input;
    input.file = "problem.toml";
    input.reactor = reactor;
    return input;
}

// The settings document is a linked file; the other documents are in place.
ProblemInput linked_settings_input(const ReactorDescription& reactor) {
    ProblemInput input = in_place_input(reactor);
    input.document_files[static_cast<std::size_t>(InputDocument::settings)] = "settings.toml";
    return input;
}

} // namespace

TEST(EigenvalueSolve, CheckSolvableAcceptsTheFiniteDifferenceEigenvalueProblem) {
    const Slab slab = make_slab();
    const Diagnostics diagnostics =
        check_solvable(in_place_input(slab.reactor), verification_options(), slab.xs);
    EXPECT_TRUE(diagnostics.empty());
}

// A nodal kernel is accepted on a reactor of any dimension: transverse leakage (TM §5.2) is part of
// every nodal response, so one-, two- and three-dimensional problems all get a nodal solve.
TEST(EigenvalueSolve, CheckSolvableAcceptsNodalKernelsOnAnyDimension) {
    const Slab slab = make_slab();
    const Grid along_y = make_grid(1, 3, 1);
    const Grid along_z = make_grid(1, 1, 3);
    const Grid single = make_grid(1, 1, 1);
    const Grid two_dimensional = make_grid(2, 2, 1);
    const Grid three_dimensional = make_grid(2, 2, 2);
    for (const KernelChoice kernel : {KernelChoice::hybrid, KernelChoice::nem, KernelChoice::anm}) {
        SolverOptions options = verification_options();
        options.kernel = kernel;
        EXPECT_TRUE(check_solvable(in_place_input(slab.reactor), options, slab.xs).empty());
        EXPECT_TRUE(check_solvable(in_place_input(along_y.reactor), options, along_y.xs).empty());
        EXPECT_TRUE(check_solvable(in_place_input(along_z.reactor), options, along_z.xs).empty());
        EXPECT_TRUE(check_solvable(in_place_input(single.reactor), options, single.xs).empty());
        EXPECT_TRUE(
            check_solvable(in_place_input(two_dimensional.reactor), options, two_dimensional.xs)
                .empty());
        EXPECT_TRUE(
            check_solvable(in_place_input(three_dimensional.reactor), options, three_dimensional.xs)
                .empty());
    }
}

TEST(EigenvalueSolve, CheckSolvableAcceptsTheAdjointProblem) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.adjoint = true;
    EXPECT_TRUE(check_solvable(in_place_input(slab.reactor), options, slab.xs).empty());
}

TEST(EigenvalueSolve, CheckSolvableNamesTheLinkedSettingsFile) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.wielandt_shift = 0.0;
    const Diagnostics diagnostics =
        check_solvable(linked_settings_input(slab.reactor), options, slab.xs);
    ASSERT_EQ(diagnostics.size(), 1U);
    EXPECT_EQ(diagnostics[0].file, "settings.toml");
    EXPECT_EQ(diagnostics[0].location, "/wielandt_shift");
}

TEST(EigenvalueSolve, CheckSolvableRejectsAWielandtShiftThatCannotMoveK) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.wielandt_shift = 0.5 * minimum_wielandt_shift;
    const Diagnostics diagnostics = check_solvable(in_place_input(slab.reactor), options, slab.xs);
    ASSERT_EQ(diagnostics.size(), 1U);
    EXPECT_EQ(diagnostics[0].file, "problem.toml");
    EXPECT_EQ(diagnostics[0].location, "/settings/wielandt_shift");
}

TEST(EigenvalueSolve, CheckSolvableAcceptsTheWielandtShiftAtTheFloor) {
    const Slab slab = make_slab();
    SolverOptions options = verification_options();
    options.wielandt_shift = minimum_wielandt_shift;
    EXPECT_TRUE(check_solvable(in_place_input(slab.reactor), options, slab.xs).empty());
}

TEST(EigenvalueSolve, CheckSolvableReportsEachFailedCheck) {
    Grid grid = make_grid(2, 2, 1);
    for (NodeCrossSections& node : grid.xs) {
        node.kappa_fission_j_per_cm = {0.0, 0.0};
    }
    SolverOptions options = verification_options();
    options.wielandt_shift = 0.5 * minimum_wielandt_shift;
    const Diagnostics diagnostics = check_solvable(in_place_input(grid.reactor), options, grid.xs);
    ASSERT_EQ(diagnostics.size(), 2U);
    EXPECT_EQ(diagnostics[0].location, "/settings/wielandt_shift");
    EXPECT_EQ(diagnostics[1].location, "cross sections");
    EXPECT_NE(diagnostics[1].message.find("fission energy"), std::string::npos);
}

TEST(EigenvalueSolve, CheckSolvableRejectsDataWithoutFissionProduction) {
    Slab slab = make_slab();
    for (NodeCrossSections& node : slab.xs) {
        node.nu_fission_per_cm = {0.0, 0.0};
    }
    const Diagnostics diagnostics =
        check_solvable(in_place_input(slab.reactor), verification_options(), slab.xs);
    ASSERT_EQ(diagnostics.size(), 1U);
    EXPECT_EQ(diagnostics[0].file, "problem.toml");
    EXPECT_EQ(diagnostics[0].location, "cross sections");
}

TEST(EigenvalueSolve, CheckSolvableRejectsDataWithoutFissionEnergy) {
    Slab slab = make_slab();
    for (NodeCrossSections& node : slab.xs) {
        node.kappa_fission_j_per_cm = {0.0, 0.0};
    }
    const Diagnostics diagnostics =
        check_solvable(in_place_input(slab.reactor), verification_options(), slab.xs);
    ASSERT_EQ(diagnostics.size(), 1U);
    EXPECT_EQ(diagnostics[0].file, "problem.toml");
    EXPECT_EQ(diagnostics[0].location, "cross sections");
}

} // namespace nts::test
