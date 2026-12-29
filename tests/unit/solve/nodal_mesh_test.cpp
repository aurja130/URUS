// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The nodal mesh (docs/contracts/problem_input.md §3, nodes_per_assembly): what each part of a
// coarse node carries, and that solving on it gives the results per coarse node.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

constexpr double thermal_power_w = 1.0e6;

[[nodiscard]] double& factor(NodeCrossSections& xs, Face face, std::size_t group) {
    return xs.discontinuity_factor[(static_cast<std::size_t>(face) * energy_group_count) + group];
}

// A value of its own for every face and group.
[[nodiscard]] double tagged_factor(std::size_t face, std::size_t group) {
    return 1.1 + (0.01 * static_cast<double>(face)) + (0.1 * static_cast<double>(group));
}

[[nodiscard]] NodeCrossSections tagged_fuel() {
    NodeCrossSections xs = example_fuel();
    for (std::size_t face = 0; face < face_count; ++face) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            xs.discontinuity_factor[(face * energy_group_count) + group] =
                tagged_factor(face, group);
        }
        xs.thermal_factor_from_fast[face] = -0.1 - (0.01 * static_cast<double>(face));
    }
    return xs;
}

[[nodiscard]] std::array<BoundaryCondition, face_count> faces_along_x_and_y() {
    return {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
            boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
            boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
}

[[nodiscard]] SteadyState solve(ReactorDescription reactor,
                                const std::vector<NodeCrossSections>& xs,
                                const SolverOptions& options, std::size_t nodes_per_assembly,
                                const Parallelism& parallelism = Parallelism::serial()) {
    reactor.nodes_per_assembly = nodes_per_assembly;
    SteadyState state = solve_steady_state(reactor, xs, options, thermal_power_w, parallelism);
    EXPECT_TRUE(state.convergence.converged);
    return state;
}

[[nodiscard]] SolverOptions analytic_options() {
    SolverOptions options = verification_options();
    options.kernel = KernelChoice::anm;
    return options;
}

} // namespace

TEST(NodalMesh, UndividedMeshUsesTheReactorAndTheCrossSectionsThemselves) {
    const ReactorDescription reactor =
        make_reactor({10.0, 20.0}, {10.0}, {10.0}, faces_along_x_and_y());
    const std::vector<NodeCrossSections> xs{tagged_fuel(), example_reflector()};
    const NodalMesh mesh(reactor);
    std::vector<NodeCrossSections> storage;
    EXPECT_EQ(&mesh.solve(), &reactor);
    EXPECT_EQ(mesh.expand(xs, storage).data(), xs.data());
    EXPECT_TRUE(storage.empty());
}

// The factors act on the parts of a face on the outline of the coarse node, in both groups; a face
// between two parts has none, and the z faces keep theirs. Position (1, 0) is excluded.
TEST(NodalMesh, FactorsActOnTheOutlineOnly) {
    for (const std::size_t m : {2U, 3U}) {
        ReactorDescription reactor =
            make_reactor({12.0, 24.0}, {18.0, 6.0}, {5.0, 7.0}, faces_along_x_and_y(), {}, {1, 5});
        reactor.nodes_per_assembly = m;
        const std::vector<NodeCrossSections> xs(reactor.node_count(), tagged_fuel());
        const NodalMesh mesh(reactor);
        std::vector<NodeCrossSections> storage;
        const auto fine = mesh.expand(xs, storage);
        const ReactorDescription& refined = mesh.solve();
        ASSERT_EQ(refined.nx(), 2 * m);
        ASSERT_EQ(refined.ny(), 2 * m);
        ASSERT_EQ(refined.nz(), 2U);
        ASSERT_EQ(fine.size(), reactor.node_count() * m * m);
        EXPECT_DOUBLE_EQ(refined.width_x_cm[m], 24.0 / static_cast<double>(m));
        EXPECT_DOUBLE_EQ(refined.width_y_cm[0], 18.0 / static_cast<double>(m));
        for (std::size_t node = 0; node < fine.size(); ++node) {
            const std::size_t position = refined.node_positions[node];
            const std::size_t i = (position % refined.nx()) % m;
            const std::size_t j = ((position / refined.nx()) % refined.ny()) % m;
            const std::array<bool, face_count> outline = {i == 0,     i == m - 1, j == 0,
                                                          j == m - 1, true,       true};
            for (std::size_t face = 0; face < face_count; ++face) {
                for (std::size_t group = 0; group < energy_group_count; ++group) {
                    EXPECT_EQ(fine[node].discontinuity_factor[(face * energy_group_count) + group],
                              outline[face] ? tagged_factor(face, group) : 1.0);
                }
                EXPECT_EQ(fine[node].thermal_factor_from_fast[face],
                          outline[face] ? xs[0].thermal_factor_from_fast[face] : 0.0);
            }
            EXPECT_EQ(fine[node].absorption_per_cm, xs[0].absorption_per_cm);
        }
    }
}

TEST(NodalMesh, PowersAreSummedAndFluxesAveragedOverTheParts) {
    ReactorDescription reactor = make_reactor({10.0, 20.0}, {10.0}, {4.0}, faces_along_x_and_y());
    reactor.nodes_per_assembly = 2;
    const NodalMesh mesh(reactor);
    // Position order: the row y = 0 (nodes 0 0 1 1), then y = 1.
    const std::vector<double> values{1.0, 2.0, 10.0, 20.0, 4.0, 8.0, 40.0, 80.0};
    EXPECT_EQ(mesh.sum_parts(values), (std::vector<double>{15.0, 150.0}));
    std::vector<double> flux;
    for (const double value : values) {
        flux.push_back(value);
        flux.push_back(3.0 * value);
    }
    const std::vector<double> averaged = mesh.average_flux(flux);
    ASSERT_EQ(averaged.size(), 4U);
    EXPECT_DOUBLE_EQ(averaged[0], 3.75);
    EXPECT_DOUBLE_EQ(averaged[1], 11.25);
    EXPECT_DOUBLE_EQ(averaged[2], 37.5);
    EXPECT_DOUBLE_EQ(averaged[3], 112.5);
}

// Without factors a divided node is so many smaller nodes: the results, the adjoint flux averaged
// over the parts included, equal those of the same core written with the divided widths and map.
TEST(NodalMesh, EqualsTheSameCoreDividedByHand) {
    for (const HeterogeneousGrid& grid : heterogeneous_grids()) {
        SCOPED_TRACE(grid.name);
        const std::size_t m = 2;
        const auto halves = [](const std::vector<double>& widths) {
            std::vector<double> half;
            for (const double width : widths) {
                half.insert(half.end(), 2, 0.5 * width);
            }
            return half;
        };
        const std::size_t nx = grid.reactor.nx();
        const std::size_t ny = grid.reactor.ny();
        std::vector<std::size_t> excluded;
        std::vector<NodeCrossSections> xs;
        std::vector<std::size_t> parent;
        for (std::size_t position = 0; position < grid.reactor.position_count() * m * m;
             ++position) {
            const std::size_t i = (position % (m * nx)) / m;
            const std::size_t j = ((position / (m * nx)) % (m * ny)) / m;
            const std::size_t k = position / (m * m * nx * ny);
            const std::int64_t node = grid.reactor.position_nodes[(((k * ny) + j) * nx) + i];
            if (node < 0) {
                excluded.push_back(position);
                continue;
            }
            parent.push_back(static_cast<std::size_t>(node));
            xs.push_back(grid.xs[parent.back()]);
        }
        const ReactorDescription by_hand = make_reactor(
            halves(grid.reactor.width_x_cm), halves(grid.reactor.width_y_cm),
            grid.reactor.width_z_cm, grid.reactor.bounding_faces, grid.reactor.exterior, excluded);
        SolverOptions options = verification_options();
        options.adjoint = true;
        const SteadyState divided = solve(grid.reactor, grid.xs, options, m);
        const SteadyState expected = solve(by_hand, xs, options, 1);
        EXPECT_NEAR(divided.k_eff, expected.k_eff, 1.0e-10);
        std::vector<double> power_w(grid.reactor.node_count(), 0.0);
        for (std::size_t node = 0; node < parent.size(); ++node) {
            power_w[parent[node]] += expected.power_w[node];
        }
        ASSERT_EQ(divided.power_w.size(), power_w.size());
        for (std::size_t node = 0; node < power_w.size(); ++node) {
            EXPECT_NEAR(divided.power_w[node], power_w[node], 1.0e-7 * thermal_power_w);
        }
        if (!divided.adjoint || !expected.adjoint) {
            FAIL() << "a solve gave no adjoint";
        }
        std::vector<double> adjoint(divided.adjoint->flux.size(), 0.0);
        for (std::size_t part = 0; part < parent.size(); ++part) {
            const double share = expected.volume_cm3[part] / divided.volume_cm3[parent[part]];
            for (std::size_t group = 0; group < energy_group_count; ++group) {
                adjoint[(parent[part] * energy_group_count) + group] +=
                    share * expected.adjoint->flux[(part * energy_group_count) + group];
            }
        }
        for (std::size_t index = 0; index < adjoint.size(); ++index) {
            EXPECT_NEAR(divided.adjoint->flux[index], adjoint[index], 1.0e-7 * adjoint[index]);
        }
    }
}

// The analytic kernel is exact in one dimension on any mesh, so dividing the nodes must not change
// a slab, with factors that differ from face to face and a factor matrix (TM Eq. (5.29)). A factor
// that acted between the parts of a node would change it. Along x and along y.
TEST(NodalMesh, SlabWithFactorsDoesNotDependOnTheDivision) {
    NodeCrossSections fuel = example_fuel();
    for (const Face face : {Face::x_minus, Face::y_minus}) {
        factor(fuel, face, 0) = 0.97;
        factor(fuel, face, 1) = 1.08;
    }
    for (const Face face : {Face::x_plus, Face::y_plus}) {
        factor(fuel, face, 0) = 1.02;
        factor(fuel, face, 1) = 0.93;
    }
    NodeCrossSections reflector = example_reflector();
    for (const Face face : {Face::x_minus, Face::y_minus}) {
        factor(reflector, face, 0) = 0.95;
        factor(reflector, face, 1) = 0.55;
        reflector.thermal_factor_from_fast[static_cast<std::size_t>(face)] = -0.15;
    }
    const std::vector<NodeCrossSections> xs{fuel, fuel, fuel, reflector};
    const std::vector<double> along{20.0, 20.0, 20.0, 20.0};
    for (const bool along_x : {true, false}) {
        const BoundaryCondition closed = boundary(BoundaryKind::reflective);
        const BoundaryCondition open = boundary(BoundaryKind::vacuum);
        const ReactorDescription reactor =
            along_x ? make_reactor(along, {20.0}, {10.0},
                                   {closed, open, closed, closed, closed, closed})
                    : make_reactor({20.0}, along, {10.0},
                                   {closed, closed, closed, open, closed, closed});
        const SteadyState whole = solve(reactor, xs, analytic_options(), 1);
        for (const std::size_t m : {2U, 3U, 4U}) {
            const SteadyState divided = solve(reactor, xs, analytic_options(), m);
            EXPECT_NEAR(divided.k_eff, whole.k_eff, 1.0e-9) << "m = " << m;
            for (std::size_t index = 0; index < whole.flux.size(); ++index) {
                EXPECT_NEAR(divided.flux[index], whole.flux[index], 1.0e-7 * whole.flux[index]);
            }
        }
    }
}

TEST(NodalMesh, DividedCoreWithFactorsConvergesAndKeepsThePower) {
    const NodeCrossSections fuel = tagged_fuel();
    NodeCrossSections reflector = example_reflector();
    factor(reflector, Face::x_minus, 1) = 0.6;
    factor(reflector, Face::y_minus, 1) = 0.6;
    const ReactorDescription reactor =
        make_reactor(uniform_widths(60.0, 3), uniform_widths(60.0, 3), {20.0},
                     faces_along_x_and_y(), boundary(BoundaryKind::vacuum), {8});
    const std::vector<NodeCrossSections> xs{fuel, fuel,      reflector, fuel,
                                            fuel, reflector, reflector, reflector};
    SolverOptions options = analytic_options();
    options.adjoint = true;
    const SteadyState two = solve(reactor, xs, options, 2);
    const SteadyState four = solve(reactor, xs, options, 4);
    EXPECT_NEAR(two.k_eff, four.k_eff, 2.0e-4);
    double total_w = 0.0;
    for (std::size_t node = 0; node < xs.size(); ++node) {
        total_w += two.power_w[node];
        EXPECT_NEAR(two.power_w[node], four.power_w[node], 0.005 * thermal_power_w);
        EXPECT_DOUBLE_EQ(two.volume_cm3[node], 8000.0);
    }
    EXPECT_NEAR(total_w, thermal_power_w, 1.0e-12 * thermal_power_w);
    if (!two.adjoint) {
        FAIL() << "no adjoint";
    }
    EXPECT_EQ(two.adjoint->flux.size(), energy_group_count * xs.size());
    EXPECT_NEAR(two.adjoint->k_eff, two.k_eff, 1.0e-9);
}

TEST(NodalMesh, ThreadCountDoesNotChangeTheDividedCore) {
    const HeterogeneousGrid grid = heterogeneous_grids().front();
    SolverOptions options = verification_options();
    options.kernel = KernelChoice::hybrid;
    options.outer_iteration_limit = 30;
    ReactorDescription reactor = grid.reactor;
    reactor.nodes_per_assembly = 2;
    const SteadyState serial =
        solve_steady_state(reactor, grid.xs, options, thermal_power_w, Parallelism::serial());
    const SteadyState parallel =
        solve_steady_state(reactor, grid.xs, options, thermal_power_w, Parallelism(4));
    EXPECT_EQ(serial.k_eff, parallel.k_eff);
    EXPECT_EQ(serial.flux, parallel.flux);
    EXPECT_EQ(serial.power_w, parallel.power_w);
}

} // namespace nts::test
