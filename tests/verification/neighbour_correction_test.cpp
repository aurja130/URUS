// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/stated_steady_state.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/nodal_mesh.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>

#include "transient_fixture.hpp"

// The neighbour correction (TM §7.6; milestone 2 plan §3 2.8) with invented coefficients on the
// small core of the transient tests: two fuels, a reflector and a partly inserted rod bank.

namespace nts::verification {
namespace {

using Table = std::array<double, 2 * corrected_count>;

// Rows Σ_a1, Σ_a2, Σ_12, νΣ_f1, νΣ_f2. Of the size of BEAVRS's, the last with a flux slope term.
constexpr Table first_leakage{-3.5, -0.2, 0.1, -1.0, -5.5, -1.2, -1.0, -0.8, 0.0, -1.6};
constexpr Table second_leakage{-3.0, -0.4, 0.0, -1.3, -5.0, -1.1, -1.2, -0.7, 0.1, -1.7};
constexpr Table rodded_leakage{-3.5, -1.2, 0.6, 0.9, -7.6, -4.8, -0.1, -4.0, 0.0, -1.4};
constexpr Table no_slope{};
constexpr Table second_slope{0.01, 0.0, 0.02, -0.01, -0.01, 0.0, 0.0, 0.0, 0.001, 0.0};

void add_table(CompositionSet& set, Quantity quantity, const Table& entry) {
    QuantityTable table;
    table.extra = {corrected_count, 2};
    table.components = entry.size();
    for (std::size_t state = 0; state < set.state_count; ++state) {
        table.value.insert(table.value.end(), entry.begin(), entry.end());
    }
    table.std_dev.assign(table.value.size(), 0.0);
    set.quantities[static_cast<std::size_t>(quantity)] = table;
}

Problem corrected_core(std::size_t nodes_per_assembly = 2) {
    Problem problem = small_core();
    problem.input.transient.reset();
    problem.input.reactor.nodes_per_assembly = nodes_per_assembly;
    std::vector<CompositionSet>& sets = problem.library.composition_sets;
    add_table(sets[0], Quantity::leakage_coefficient, first_leakage);
    add_table(sets[0], Quantity::flux_slope_coefficient, no_slope);
    add_table(sets[1], Quantity::leakage_coefficient, second_leakage);
    add_table(sets[1], Quantity::flux_slope_coefficient, second_slope);
    add_table(sets[3], Quantity::leakage_coefficient, rodded_leakage);
    problem.input.solver_options.neighbour_correction = true;
    problem.input.solver_options.neighbour_correction_tolerance = 1.0e-9;
    return problem;
}

couple::StatedSteadyState solve(const Problem& problem) {
    couple::StatedSteadyState result =
        couple::solve_stated_with_updates(problem, Parallelism::serial());
    EXPECT_TRUE(result.steady.convergence.converged);
    return result;
}

double volume_of(const ReactorDescription& reactor, std::size_t node) {
    const std::size_t position = reactor.node_positions[node];
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    return reactor.width_x_cm[position % nx] * reactor.width_y_cm[(position / nx) % ny] *
           reactor.width_z_cm[position / (nx * ny)];
}

double relative_change(double value, double reference) {
    return std::abs((value / reference) - 1.0);
}

double largest_power_difference(const SteadyState& a, const SteadyState& b) {
    double largest = 0.0;
    for (std::size_t node = 0; node < b.power_w.size(); ++node) {
        if (b.power_w[node] > 0.0) {
            largest = std::max(largest, std::abs((a.power_w[node] / b.power_w[node]) - 1.0));
        }
    }
    return largest;
}

// The rows of (7.6) worked out from the returned fluxes and k alone, with the leakage taken from
// the currents of the final coarse-mesh system rather than from the node's balance.
TEST(NeighbourCorrection, TheReturnedStateSatisfiesItsEquation) {
    const Problem problem = corrected_core();
    const couple::StatedSteadyState result = solve(problem);
    const CrossSectionField lattice =
        evaluate_cross_sections(problem, problem.input.operating_state.node_states);
    const NodalMesh mesh(problem.input.reactor);
    std::vector<NodeCrossSections> storage;
    const auto solve_nodes = mesh.expand(result.cross_sections.nodes, storage);
    CmfdCoupling coupling = make_cmfd_coupling(mesh.solve(), solve_nodes);
    coupling.d_hat = result.steady.coupling_corrections;
    const CmfdSystem system =
        assemble_cmfd_system(mesh.solve(), coupling, solve_nodes, Parallelism::serial());
    const std::vector<double>& flux = result.steady.nodal_flux;
    const Eigen::VectorXd loss =
        system.migration *
        Eigen::Map<const Eigen::VectorXd>(flux.data(), static_cast<Eigen::Index>(flux.size()));
    // Leakage of a solve node: its rows of Mφ (per unit volume) less removal and down-scatter.
    std::vector<double> removal(flux.size());
    for (std::size_t n = 0; n < solve_nodes.size(); ++n) {
        const NodeCrossSections& xs = solve_nodes[n];
        removal[2 * n] = xs.removal_per_cm[0] * flux[2 * n];
        removal[(2 * n) + 1] =
            ((xs.removal_per_cm[1] * flux[(2 * n) + 1]) - (xs.down_scatter_per_cm * flux[2 * n]));
    }
    double largest_leakage = 0.0;
    double largest_change = 0.0;
    std::vector<std::array<double, 2>> leakage(lattice.nodes.size());
    for (std::size_t g = 0; g < 2; ++g) {
        std::vector<double> net(solve_nodes.size());
        for (std::size_t n = 0; n < net.size(); ++n) {
            const std::size_t row = (2 * n) + g;
            net[n] =
                volume_of(mesh.solve(), n) * (loss(static_cast<Eigen::Index>(row)) - removal[row]);
        }
        const std::vector<double> coarse = mesh.sum_parts(std::move(net));
        for (std::size_t m = 0; m < coarse.size(); ++m) {
            leakage[m][g] =
                coarse[m] / (volume_of(problem.input.reactor, m) * result.steady.flux[(2 * m) + g]);
        }
    }
    const std::vector<NodalMesh::FluxRise> rise = mesh.flux_rise(flux, result.steady.flux);
    for (std::size_t m = 0; m < lattice.nodes.size(); ++m) {
        const NodeCrossSections& before = lattice.nodes[m];
        const NodeCrossSections& after = result.cross_sections.nodes[m];
        if (!before.neighbour) {
            EXPECT_EQ(after.absorption_per_cm, before.absorption_per_cm);
            continue;
        }
        const Table values{before.absorption_per_cm[0], after.absorption_per_cm[0],
                           before.absorption_per_cm[1], after.absorption_per_cm[1],
                           before.down_scatter_per_cm,  after.down_scatter_per_cm,
                           before.nu_fission_per_cm[0], after.nu_fission_per_cm[0],
                           before.nu_fission_per_cm[1], after.nu_fission_per_cm[1]};
        for (std::size_t x = 0; x < corrected_count; ++x) {
            const std::size_t group = (x == 1 || x == 4) ? 1 : 0;
            double expected = values[2 * x];
            for (std::size_t c = 0; c < 2; ++c) {
                expected += (before.neighbour->per_leakage[x][c] * leakage[m][c]) +
                            (before.neighbour->per_flux_slope[x][c] * rise[m][c][group]);
            }
            EXPECT_NEAR(values[(2 * x) + 1], expected, 1.0e-8 * expected) << m << ", " << x;
            largest_change =
                std::max(largest_change, relative_change(values[(2 * x) + 1], values[2 * x]));
        }
        largest_leakage = std::max(largest_leakage, std::abs(leakage[m][0]));
        EXPECT_NEAR(after.removal_per_cm[0], after.absorption_per_cm[0] + after.down_scatter_per_cm,
                    1.0e-15);
        EXPECT_NEAR(after.kappa_fission_j_per_cm[1] / before.kappa_fission_j_per_cm[1],
                    after.nu_fission_per_cm[1] / before.nu_fission_per_cm[1], 1.0e-14);
    }
    std::cout << "largest fast leakage over flux " << largest_leakage
              << " per cm, largest change of a cross section " << largest_change << "\n";
    EXPECT_GT(largest_change, 0.01);
}

// Like among like: no leakage and an even flux, so the coefficients have nothing to act on.
TEST(NeighbourCorrection, AnInfiniteUniformCoreIsUnchanged) {
    Problem problem = corrected_core();
    problem.input.rod_banks.clear();
    problem.input.control_signals.rod_bank_position.clear();
    ReactorDescription reactor = test::make_reactor({20.0, 15.0}, {20.0, 18.0}, {20.0, 25.0},
                                                    all_faces(BoundaryKind::reflective),
                                                    test::boundary(BoundaryKind::reflective), {});
    std::ranges::fill(reactor.composition_map, 1);
    reactor.nodes_per_assembly = 2;
    problem.input.operating_state.node_states.resize(reactor.node_count());
    problem.input.reactor = reactor;
    const SteadyState with = solve(problem).steady;
    problem.input.solver_options.neighbour_correction = false;
    const CrossSectionField field =
        evaluate_cross_sections(problem, problem.input.operating_state.node_states);
    const SteadyState without =
        solve_steady_state(problem.input.reactor, field.nodes, problem.input.solver_options,
                           thermal_power_w, Parallelism::serial());
    EXPECT_NEAR(with.k_eff, without.k_eff, 1.0e-9);
    EXPECT_LE(largest_power_difference(with, without), 1.0e-8);
}

TEST(NeighbourCorrection, TheResultDoesNotDependOnTheUpdatePeriod) {
    Problem problem = corrected_core();
    const SteadyState usual = solve(problem).steady;
    for (const std::int64_t period : {1, 2, 11}) {
        problem.input.solver_options.nodal_update_period = period;
        const SteadyState other = solve(problem).steady;
        EXPECT_NEAR(other.k_eff, usual.k_eff, 1.0e-8) << period;
        EXPECT_LE(largest_power_difference(other, usual), 1.0e-7) << period;
    }
}

// The null transient keeps the corrected steady state, and the boron search meets the correction.
TEST(NeighbourCorrection, ANullTransientHoldsTheCorrectedCore) {
    Problem problem = corrected_core();
    const couple::StatedSteadyState start = solve(problem);
    TransientOptions options;
    options.step_residual_tolerance = step_tolerance;
    options.step_end_time_s = {1.0};
    options.step_size_s = {0.1};
    problem.input.transient = options;
    const Transient transient =
        kinetics::solve_transient(problem, start.steady, problem.input.operating_state.node_states,
                                  std::nullopt, Parallelism::serial());
    ASSERT_TRUE(transient.converged);
    EXPECT_NEAR(transient.history.back().power_w / transient.history.front().power_w, 1.0, 1.0e-8);
}

} // namespace
} // namespace nts::verification
