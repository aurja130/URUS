// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The boundary condition `library` (TM §4.2, problem input contract §4), at the verification
// tolerances. The reference is the condition `albedo` with the same numbers stated in the input:
// the two differ only in where the albedo comes from.
//
// The core is 4 x 3 x 2 fuel nodes with the last x column reflector and one reflector position
// excluded, so that reflector nodes have the condition on the bounding face x_plus and on exterior
// faces. The library's reflector albedo is a + b ρ_m + c C_B, which the tables hold exactly.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <format>
#include <optional>
#include <ranges>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace {

using nts::BoundaryKind;
using nts::CompositionSet;
using nts::KernelChoice;
using nts::NodeState;
using nts::Parallelism;
using nts::Problem;
using nts::Quantity;
using nts::QuantityTable;
using nts::StateAxis;
using nts::SteadyState;
using nts::test::boundary;

using Albedo = std::array<double, nts::energy_group_count>;

constexpr double k_tolerance = 1.0e-10;   // 100 ε_k (milestone 2 plan §5)
constexpr double flux_tolerance = 1.0e-8; // relative, 100 ε_L∞
constexpr double density_kg_m3 = 730.0;   // inside the axis [600, 800]
constexpr double boron_ppm = 700.0;       // inside the axis [0, 2000]
constexpr std::array<KernelChoice, 4> kernels{KernelChoice::finite_difference, KernelChoice::nem,
                                              KernelChoice::anm, KernelChoice::hybrid};

// The reflector albedo of the library, per group.
struct AlbedoLaw {
    Albedo constant{};
    Albedo per_density{}; // per kg m^-3
    Albedo per_boron{};   // per ppm

    [[nodiscard]] Albedo at(double density, double boron) const {
        Albedo value{};
        for (std::size_t g = 0; g < value.size(); ++g) {
            value[g] = constant[g] + (per_density[g] * density) + (per_boron[g] * boron);
        }
        return value;
    }
};

constexpr AlbedoLaw constant_law{.constant = {0.3, 0.15}};
constexpr AlbedoLaw state_law{
    .constant = {0.5, 0.05}, .per_density = {-3.0e-4, 1.0e-4}, .per_boron = {1.0e-5, 4.0e-5}};

// Two compositions, fuel (0) and reflector (1), on the axes moderator density and boron; only the
// fuel's Σ_a2 (with the boron) and the reflector's albedo depend on the state.
CompositionSet make_set(const AlbedoLaw& law) {
    const std::vector<double> densities{600.0, 800.0};
    const std::vector<double> borons{0.0, 2000.0};
    CompositionSet set;
    set.name = "set";
    set.axes = {{.axis = StateAxis::moderator_density, .points = densities},
                {.axis = StateAxis::boron, .points = borons}};
    set.state_count = densities.size() * borons.size();
    set.composition_names = {"fuel", "reflector"};
    set.valid.assign(2 * set.state_count, 1);

    const std::array<nts::NodeCrossSections, 2> data{nts::test::example_fuel(),
                                                     nts::test::example_reflector()};
    const auto add = [&](Quantity quantity, std::size_t components, auto value) {
        QuantityTable table;
        table.components = components;
        for (std::size_t c = 0; c < data.size(); ++c) {
            for (const double density : densities) {
                for (const double boron : borons) {
                    for (std::size_t n = 0; n < components; ++n) {
                        table.value.push_back(value(c, density, boron, n));
                    }
                }
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    };
    const auto scalar = [&](Quantity quantity, auto member) {
        add(quantity, 1,
            [&, member](std::size_t c, double, double, std::size_t) { return member(data.at(c)); });
    };
    using Xs = nts::NodeCrossSections;
    scalar(Quantity::d1, [](const Xs& x) { return x.diffusion_cm[0]; });
    scalar(Quantity::d2, [](const Xs& x) { return x.diffusion_cm[1]; });
    scalar(Quantity::sigma_a1, [](const Xs& x) { return x.absorption_per_cm[0]; });
    add(Quantity::sigma_a2, 1, [&](std::size_t c, double, double boron, std::size_t) {
        return data.at(c).absorption_per_cm[1] * (c == 0 ? 1.0 + (1.0e-4 * (boron - 700.0)) : 1.0);
    });
    scalar(Quantity::sigma_s12, [](const Xs& x) { return x.down_scatter_per_cm; });
    scalar(Quantity::nu_sigma_f1, [](const Xs& x) { return x.nu_fission_per_cm[0]; });
    scalar(Quantity::nu_sigma_f2, [](const Xs& x) { return x.nu_fission_per_cm[1]; });
    scalar(Quantity::kappa_sigma_f1, [](const Xs& x) { return x.kappa_fission_j_per_cm[0]; });
    scalar(Quantity::kappa_sigma_f2, [](const Xs& x) { return x.kappa_fission_j_per_cm[1]; });
    scalar(Quantity::inv_v1, [](const Xs&) { return 1.0e-7; });
    scalar(Quantity::inv_v2, [](const Xs&) { return 4.0e-6; });
    const auto zero = [](std::size_t, double, double, std::size_t) { return 0.0; };
    add(Quantity::beta, nts::delayed_group_count, zero);
    add(Quantity::lambda, nts::delayed_group_count, zero);
    add(Quantity::albedo, nts::energy_group_count,
        [&](std::size_t c, double density, double boron, std::size_t g) {
            return c == 0 ? 0.0 : law.at(density, boron).at(g);
        });
    return set;
}

// The core of the file comment with the outer faces of the reflector under `outer`; the other
// bounding faces are vacuum and reflective.
Problem make_problem(const AlbedoLaw& law, const nts::BoundaryCondition& outer,
                     KernelChoice kernel) {
    const std::array<nts::BoundaryCondition, nts::face_count> faces{
        boundary(BoundaryKind::reflective), outer,
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::reflective)};
    // Position (3, 2, 0) of the lower layer is excluded: (3, 1, 0), (2, 2, 0) and (3, 2, 1) have an
    // exterior face; (2, 2, 0) is made reflector so that no fuel node has one.
    Problem problem;
    problem.input.reactor = nts::test::make_reactor({15.0, 20.0, 15.0, 20.0}, {15.0, 20.0, 15.0},
                                                    {30.0, 20.0}, faces, outer, {11});
    for (std::size_t p = 0; p < problem.input.reactor.composition_map.size(); ++p) {
        std::int64_t& value = problem.input.reactor.composition_map[p];
        if (value == 0 && (p % 4 == 3 || p == 10)) {
            value = 1;
        }
    }
    problem.input.solver_options = nts::test::verification_options();
    problem.input.solver_options.kernel = kernel;
    problem.input.solver_options.adjoint = true;
    problem.input.operating_state.thermal_power_w = 1.0e6;
    problem.input.operating_state.node_states.assign(
        problem.input.reactor.node_count(), NodeState{.doppler_temperature_k = 900.0,
                                                      .moderator_density_kg_m3 = density_kg_m3,
                                                      .moderator_temperature_k = 580.0,
                                                      .boron_ppm = boron_ppm});
    problem.library.composition_sets = {make_set(law)};
    problem.compositions = {{.set = 0, .composition = 0}, {.set = 0, .composition = 1}};
    return problem;
}

SteadyState solve(const Problem& problem, const Parallelism& parallelism = Parallelism(4)) {
    const nts::CrossSectionField xs = nts::evaluate_cross_sections(problem);
    return nts::solve_steady_state(problem.input.reactor, xs.nodes, problem.input.solver_options,
                                   problem.input.operating_state.thermal_power_w, parallelism);
}

void expect_same_flux(const std::vector<double>& actual, const std::vector<double>& expected) {
    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t n = 0; n < actual.size(); ++n) {
        EXPECT_NEAR(actual[n], expected[n], flux_tolerance * std::abs(expected[n])) << n;
    }
}

TEST(LibraryAlbedo, AConstantLibraryAlbedoIsTheInputAlbedoBitForBit) {
    for (const KernelChoice kernel : kernels) {
        SCOPED_TRACE(nts::kernel_choice_name(kernel));
        const SteadyState library =
            solve(make_problem(constant_law, boundary(BoundaryKind::library), kernel));
        const SteadyState stated = solve(make_problem(
            constant_law, boundary(BoundaryKind::albedo, constant_law.constant), kernel));
        ASSERT_TRUE(library.convergence.converged);
        if (!library.adjoint || !stated.adjoint) {
            FAIL() << "a solve gave no adjoint";
        }
        EXPECT_EQ(library.k_eff, stated.k_eff);
        EXPECT_EQ(library.flux, stated.flux);
        EXPECT_EQ(library.adjoint->k_eff, stated.adjoint->k_eff);
        EXPECT_EQ(library.adjoint->flux, stated.adjoint->flux);
        // The condition matters here: vacuum gives another eigenvalue.
        const SteadyState vacuum =
            solve(make_problem(constant_law, boundary(BoundaryKind::vacuum), kernel));
        EXPECT_GT(std::abs(library.k_eff - vacuum.k_eff), 1.0e-5);
    }
}

// The same identity on the nodal mesh of two parts per coarse node (problem input §3): the
// library albedo of a node reaches its outer faces unchanged, so the solves agree bit for bit.
TEST(LibraryAlbedo, AConstantLibraryAlbedoIsTheInputAlbedoBitForBitOnTheDividedMesh) {
    for (const KernelChoice kernel : kernels) {
        SCOPED_TRACE(nts::kernel_choice_name(kernel));
        Problem library_problem =
            make_problem(constant_law, boundary(BoundaryKind::library), kernel);
        Problem stated_problem = make_problem(
            constant_law, boundary(BoundaryKind::albedo, constant_law.constant), kernel);
        library_problem.input.reactor.nodes_per_assembly = 2;
        stated_problem.input.reactor.nodes_per_assembly = 2;
        const SteadyState library = solve(library_problem);
        const SteadyState stated = solve(stated_problem);
        ASSERT_TRUE(library.convergence.converged);
        if (!library.adjoint || !stated.adjoint) {
            FAIL() << "a solve gave no adjoint";
        }
        EXPECT_EQ(library.k_eff, stated.k_eff);
        EXPECT_EQ(library.flux, stated.flux);
        EXPECT_EQ(library.adjoint->k_eff, stated.adjoint->k_eff);
        EXPECT_EQ(library.adjoint->flux, stated.adjoint->flux);
    }
}

TEST(LibraryAlbedo, AStateDependentAlbedoIsTheInputAlbedoAtTheNodeState) {
    const Albedo expected = state_law.at(density_kg_m3, boron_ppm);
    for (const KernelChoice kernel : kernels) {
        SCOPED_TRACE(nts::kernel_choice_name(kernel));
        const SteadyState library =
            solve(make_problem(state_law, boundary(BoundaryKind::library), kernel));
        const SteadyState stated =
            solve(make_problem(state_law, boundary(BoundaryKind::albedo, expected), kernel));
        ASSERT_TRUE(library.convergence.converged);
        ASSERT_TRUE(stated.convergence.converged);
        EXPECT_NEAR(library.k_eff, stated.k_eff, k_tolerance);
        expect_same_flux(library.flux, stated.flux);
    }
}

// The search moves the boron, and the albedo with it: at the found boron, the input albedo of that
// boron gives the target.
TEST(LibraryAlbedo, TheAlbedoFollowsTheBoronOfTheCriticalBoronSearch) {
    for (const KernelChoice kernel : kernels) {
        SCOPED_TRACE(nts::kernel_choice_name(kernel));
        Problem problem = make_problem(state_law, boundary(BoundaryKind::library), kernel);
        problem.input.solver_options.adjoint = false;
        problem.input.critical_boron.search = true;
        // A target 500 pcm below the k of the starting boron moves the search off its start.
        problem.input.critical_boron.target_eigenvalue = solve(problem).k_eff - 5.0e-3;
        problem.input.critical_boron.tolerance_ppm = 1.0e-8;
        const nts::couple::StatedSteadyState found =
            nts::couple::solve_stated_with_updates(problem, Parallelism(4));
        if (!found.search) {
            FAIL() << "the search did not run";
        }
        ASSERT_TRUE(found.steady.convergence.converged);
        EXPECT_GT(std::abs(found.search->boron_ppm - boron_ppm), 10.0);

        const Albedo albedo = state_law.at(density_kg_m3, found.search->boron_ppm);
        Problem stated = make_problem(state_law, boundary(BoundaryKind::albedo, albedo), kernel);
        for (NodeState& state : stated.input.operating_state.node_states) {
            state.boron_ppm = found.search->boron_ppm;
        }
        EXPECT_NEAR(solve(stated).k_eff, problem.input.critical_boron.target_eigenvalue,
                    k_tolerance);
    }
}

TEST(LibraryAlbedo, ThreadCountDoesNotChangeTheResult) {
    const Problem problem =
        make_problem(state_law, boundary(BoundaryKind::library), KernelChoice::hybrid);
    const SteadyState serial = solve(problem, Parallelism::serial());
    const SteadyState threaded = solve(problem, Parallelism(4));
    EXPECT_EQ(serial.k_eff, threaded.k_eff);
    EXPECT_EQ(serial.flux, threaded.flux);
}

// The verification core of the second-core library with an albedo added to its reflector: with
// feedback, the final albedo is that of the final node states, and the stated-state solve at those
// states gives the same eigenvalue and fluxes.
TEST(LibraryAlbedo, WithFeedbackTheAlbedoBelongsToTheFinalNodeStates) {
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() / std::format("nts_library_albedo_{}", ::getpid());
    std::filesystem::create_directories(dir);
    const std::string command = std::format(
        "cd '{}' && '{}' -m tools.inputs.second_core verification_core '{}' --library '{}' > "
        "'{}/log' 2>&1",
        NTS_SOURCE_DIR, NTS_PYTHON_EXECUTABLE, dir.string(), NTS_SECOND_CORE_LIBRARY, dir.string());
    // NOLINTNEXTLINE(bugprone-command-processor): every word is a path of this test.
    ASSERT_EQ(std::system(command.c_str()), 0) << command;
    std::expected<Problem, nts::Diagnostics> loaded = nts::load_problem(dir / "problem.h5");
    std::filesystem::remove_all(dir);
    ASSERT_TRUE(loaded.has_value());
    Problem problem = std::move(*loaded);

    // The albedo of every composition: linear in the moderator density, 0.1 to 0.4 over its axis.
    CompositionSet& set = problem.library.composition_sets.at(problem.compositions.at(0).set);
    std::size_t stride = 1; // of the density axis; the last axis is fastest
    std::vector<double> densities;
    for (const nts::AxisPoints& axis : std::views::reverse(set.axes)) {
        if (axis.axis == StateAxis::moderator_density) {
            densities = axis.points;
            break;
        }
        stride *= axis.points.size();
    }
    ASSERT_GE(densities.size(), 2U);
    QuantityTable table;
    table.components = nts::energy_group_count;
    for (std::size_t entry = 0; entry < set.composition_names.size() * set.state_count; ++entry) {
        const double density = densities[(entry / stride) % densities.size()];
        const double part = (density - densities.front()) / (densities.back() - densities.front());
        table.value.push_back(0.1 + (0.3 * part));
        table.value.push_back(0.4 - (0.3 * part));
    }
    table.std_dev.assign(table.value.size(), 0.0);
    set.quantities[static_cast<std::size_t>(Quantity::albedo)] = std::move(table);
    problem.input.reactor.bounding_faces.fill(boundary(BoundaryKind::library));

    const Parallelism parallelism(4);
    auto start = nts::couple::start_coupled_steady_state(problem, parallelism);
    ASSERT_TRUE(start.has_value());
    const auto coupled =
        nts::couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    ASSERT_TRUE(coupled.has_value());
    ASSERT_TRUE(coupled->steady.convergence.converged);

    Problem fixed = problem;
    fixed.input.coupling_options.feedback = false;
    fixed.input.operating_state.core_conditions.reset();
    fixed.input.operating_state.node_states = coupled->thermal_hydraulics.node_states;
    const nts::CrossSectionField xs = nts::evaluate_cross_sections(fixed);
    std::size_t outer_nodes = 0;
    double lowest = 1.0;
    double highest = 0.0;
    for (std::size_t n = 0; n < xs.nodes.size(); ++n) {
        const std::optional<Albedo>& albedo = xs.nodes[n].library_albedo;
        EXPECT_EQ(coupled->cross_sections.nodes[n].library_albedo, albedo) << n;
        if (albedo.has_value()) {
            ++outer_nodes;
            lowest = std::min(lowest, (*albedo)[0]);
            highest = std::max(highest, (*albedo)[0]);
        }
    }
    EXPECT_EQ(outer_nodes, 114U);        // 5 x 5 x 6 nodes, 3 x 3 x 4 of them inside
    EXPECT_GT(highest - lowest, 1.0e-3); // the bottom and top reflectors differ in density
    const SteadyState stated =
        nts::solve_steady_state(fixed.input.reactor, xs.nodes, fixed.input.solver_options,
                                fixed.input.operating_state.thermal_power_w, parallelism);
    EXPECT_NEAR(stated.k_eff, coupled->steady.k_eff, k_tolerance);
    expect_same_flux(stated.flux, coupled->steady.flux);
}

} // namespace
