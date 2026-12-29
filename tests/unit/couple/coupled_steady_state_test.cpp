// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/common/units.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <functional>
#include <print>
#include <string>
#include <utility>
#include <vector>

#include "../common/test_directory.hpp"
#include "../io/problem_fixture.hpp"
#include "core_fixture.hpp"
#include "couple_fixture.hpp"

namespace nts::test {
namespace {

// A four-node slab along x: two fuel nodes (heated) followed by two reflector nodes.
struct Slab {
    Problem problem;
    nts::couple::CoreLayout layout;
    std::vector<NodeCrossSections> xs;
};

[[nodiscard]] Slab make_slab() {
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    Slab slab;
    slab.problem.input.file = "problem.toml";
    slab.problem.input.reactor = make_reactor(uniform_widths(60.0, 4), uniform_widths(10.0, 1),
                                              uniform_widths(10.0, 1), faces);
    slab.layout.nodes = {
        nts::couple::NodePlace{.role = nts::couple::NodeRole::heated},
        nts::couple::NodePlace{.role = nts::couple::NodeRole::heated},
        nts::couple::NodePlace{.role = nts::couple::NodeRole::below_channel},
        nts::couple::NodePlace{.role = nts::couple::NodeRole::below_channel},
    };
    slab.xs = {example_fuel(), example_fuel(), example_reflector(), example_reflector()};
    // The reflector nodes carry no fission in this slab.
    slab.xs[2].kappa_fission_j_per_cm = {};
    slab.xs[3].kappa_fission_j_per_cm = {};
    return slab;
}

// The value of a result that the test has already checked to hold one.
template <class T, class E> const T& checked(const std::expected<T, E>& result) {
    if (!result.has_value()) {
        std::abort();
    }
    return *result;
}

// A settings number (no units attribute, docs/contracts/problem_input.md §8).
FixtureDataset number(double value) {
    return FixtureDataset{.type = FixtureType::float64,
                          .shape = {},
                          .numbers = {value},
                          .strings = {},
                          .attributes = {}};
}

// The thermal power of the coupled core, W.
constexpr double thermal_power_w = couple_thermal_power_w;

// Sets one option of the settings document of the coupled core.
void set_option(FixtureGroup& root, const std::string& name, FixtureDataset value) {
    root.groups["settings"].datasets[name] = std::move(value);
}

// The finite-difference kernel with tight outer, field and rod tolerances, so that two converged
// solves agree far below the differences the tests look for. (The coupled core's four 10 to
// 21.5 cm fuel nodes in reflector keep the nodal kernels' D̂ from settling even with the cross
// sections held, so the convergence tests use D̂ = 0; the nodal coupled pass is exercised by the
// thread test and by the verification core.)
void tighten(FixtureGroup& root) {
    set_option(root, "kernel", string_scalar("finite_difference"));
    set_option(root, "eigenvalue_tolerance", number(1e-10));
    set_option(root, "fission_source_l2_tolerance", number(1e-9));
    set_option(root, "fission_source_linf_tolerance", number(1e-8));
    set_option(root, "field_tolerance", number(1e-9));
    set_option(root, "fuel_rod_tolerance", number(1e-9));
}

// Prints a failure and aborts: the tests that use solve_core need its result.
[[noreturn]] void fail(const std::string& what) {
    std::println(stderr, "solve_core: {}", what);
    std::abort();
}

// The coupled solve of the coupled core with `edit` applied; aborts with the reason printed when
// the start or the solve fails or the start is rejected.
nts::couple::CoupledSteadyState solve_core(const std::filesystem::path& dir,
                                           const std::function<void(FixtureGroup&)>& edit,
                                           const Parallelism& parallelism) {
    const Problem problem = make_coupled_problem(dir, edit);
    auto start = nts::couple::start_coupled_steady_state(problem, parallelism);
    if (!start.has_value()) {
        fail(start.error().message);
    }
    Diagnostics rejected =
        check_solvable(problem.input, problem.input.solver_options, start->cross_sections.nodes);
    const Diagnostics fission =
        nts::couple::check_reflector_fission(problem, start->layout, start->cross_sections.nodes);
    rejected.insert(rejected.end(), fission.begin(), fission.end());
    if (!rejected.empty()) {
        fail(rejected.front().entry + ": " + rejected.front().message);
    }
    auto coupled = nts::couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    if (!coupled.has_value()) {
        fail(coupled.error().message);
    }
    return std::move(*coupled);
}

// max_i |a_i − b_i| / max_i |b_i| of two equally long vectors (node powers hold zeros).
double largest_relative_difference(const std::vector<double>& a, const std::vector<double>& b) {
    double largest_difference = 0.0;
    double largest_value = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        largest_difference = std::max(largest_difference, std::abs(a[i] - b[i]));
        largest_value = std::max(largest_value, std::abs(b[i]));
    }
    return largest_difference / largest_value;
}

class CoupledSteadyStateTest : public ::testing::Test {
protected:
    TestDirectory directory_;
};

} // namespace

// TM §18.2: the solve converges with the field test met at the pass before the last outer
// iteration, and its result is a fixed point: the thermal hydraulics
// at the final node powers reproduce the returned node states within the field tolerance (the
// powers the last pass used differ from the final ones by one outer iteration).
TEST_F(CoupledSteadyStateTest, ConvergesToAFixedPointOfPowersAndStates) {
    const auto coupled = solve_core(directory_.path(), tighten, Parallelism(4));
    const ConvergenceState& convergence = coupled.steady.convergence;
    ASSERT_TRUE(convergence.converged);
    EXPECT_TRUE(convergence.fields_converged);
    EXPECT_GE(convergence.coupled_passes, 2);
    EXPECT_LE(convergence.moderator_density_change, 1e-9);
    EXPECT_LE(convergence.doppler_temperature_change, 1e-9);
    EXPECT_EQ(convergence.nodal_updates, 0);

    const Problem problem = make_coupled_problem(directory_.path(), tighten);
    const nts::couple::CoreLayout layout = nts::couple::make_core_layout(problem);
    const auto again = nts::couple::solve_thermal_hydraulics(
        problem, layout, nts::couple::imposed_core_boundary(problem), coupled.steady.power_w,
        &coupled.thermal_hydraulics, Parallelism(4));
    ASSERT_TRUE(again.has_value());
    const nts::couple::ThermalHydraulicState& state = checked(again);
    for (std::size_t node = 0; node < state.node_states.size(); ++node) {
        const NodeState& expected = state.node_states[node];
        const NodeState& actual = coupled.thermal_hydraulics.node_states[node];
        EXPECT_NEAR(actual.moderator_density_kg_m3, expected.moderator_density_kg_m3,
                    1e-8 * expected.moderator_density_kg_m3);
        EXPECT_NEAR(actual.doppler_temperature_k, expected.doppler_temperature_k,
                    1e-8 * expected.doppler_temperature_k);
    }
    // Plan §5 energy balance: the coolant carries the node power of the last pass.
    EXPECT_NEAR(coupled.thermal_hydraulics.coolant_heat_w, thermal_power_w, 1e-9 * thermal_power_w);
}

// Plan §3 2.4: the coupled result is bit-for-bit the same for one and four threads.
TEST_F(CoupledSteadyStateTest, ThreadCountDoesNotChangeTheResult) {
    const auto serial = solve_core(directory_.path(), {}, Parallelism::serial());
    const auto parallel = solve_core(directory_.path(), {}, Parallelism(4));
    EXPECT_EQ(serial.steady.k_eff, parallel.steady.k_eff);
    EXPECT_EQ(serial.steady.flux, parallel.steady.flux);
    EXPECT_EQ(serial.steady.convergence.coupled_passes, parallel.steady.convergence.coupled_passes);
    for (std::size_t node = 0; node < serial.thermal_hydraulics.node_states.size(); ++node) {
        const NodeState& a = serial.thermal_hydraulics.node_states[node];
        const NodeState& b = parallel.thermal_hydraulics.node_states[node];
        EXPECT_EQ(a.doppler_temperature_k, b.doppler_temperature_k);
        EXPECT_EQ(a.moderator_density_kg_m3, b.moderator_density_kg_m3);
        EXPECT_EQ(a.moderator_temperature_k, b.moderator_temperature_k);
    }
}

// Problem input contract §3, nodes_per_assembly: channels, rods and results stay per coarse node.
// The coolant carries the whole power, and the states are a fixed point of the summed powers.
TEST_F(CoupledSteadyStateTest, DividedNodesShareTheirChannelAndRod) {
    const auto divide = [](FixtureGroup& root) {
        tighten(root);
        root.groups["reactor"].groups["geometry"].datasets["nodes_per_assembly"] =
            integer_scalar(2);
    };
    const auto coupled = solve_core(directory_.path(), divide, Parallelism(4));
    ASSERT_TRUE(coupled.steady.convergence.converged);
    const Problem problem = make_coupled_problem(directory_.path(), divide);
    const std::size_t nodes = problem.input.reactor.node_count();
    ASSERT_EQ(problem.input.reactor.nodes_per_assembly, 2U);
    ASSERT_EQ(coupled.steady.power_w.size(), nodes);
    ASSERT_EQ(coupled.steady.flux.size(), nodes * energy_group_count);
    double total_w = 0.0;
    for (const double power : coupled.steady.power_w) {
        total_w += power;
    }
    EXPECT_NEAR(total_w, thermal_power_w, 1e-12 * thermal_power_w);
    EXPECT_NEAR(coupled.thermal_hydraulics.coolant_heat_w, thermal_power_w, 1e-9 * thermal_power_w);
    const auto again = nts::couple::solve_thermal_hydraulics(
        problem, nts::couple::make_core_layout(problem),
        nts::couple::imposed_core_boundary(problem), coupled.steady.power_w,
        &coupled.thermal_hydraulics, Parallelism(4));
    const nts::couple::ThermalHydraulicState& state = checked(again);
    for (std::size_t node = 0; node < nodes; ++node) {
        EXPECT_NEAR(coupled.thermal_hydraulics.node_states[node].doppler_temperature_k,
                    state.node_states[node].doppler_temperature_k, 1e-5);
    }
    // The finite-difference kernel is coarse, so the division must be felt.
    const auto whole = solve_core(directory_.path(), tighten, Parallelism(4));
    EXPECT_GT(std::abs(coupled.steady.k_eff - whole.steady.k_eff), 1e-4);
}

// The neighbour correction (TM §7.6) in the coupled pass: the same core from either start, with the
// correction felt and its cross sections those of the returned node states.
TEST_F(CoupledSteadyStateTest, TheNeighbourCorrectionDoesNotDependOnTheStart) {
    const auto solve = [&](const char* shape, bool corrected) {
        Problem problem = make_coupled_problem(directory_.path(), [&](FixtureGroup& root) {
            tighten(root);
            set_option(root, "initial_power_shape", string_scalar(shape));
            root.groups["reactor"].groups["geometry"].datasets["nodes_per_assembly"] =
                integer_scalar(2);
        });
        for (CompositionSet& set : problem.library.composition_sets) {
            QuantityTable table;
            table.extra = {corrected_count, 2};
            table.components = 2 * corrected_count;
            for (std::size_t c = 0; c < set.composition_count(); ++c) {
                for (std::size_t s = 0; s < set.state_count; ++s) {
                    table.value.insert(table.value.end(),
                                       {-1.0, 0.0, 0.0, -0.3, -2.0, -0.4, -0.3, -0.2, 0.0, -0.5});
                }
            }
            table.std_dev.assign(table.value.size(), 0.0);
            set.quantities[static_cast<std::size_t>(Quantity::leakage_coefficient)] = table;
        }
        problem.input.solver_options.neighbour_correction = corrected;
        problem.input.solver_options.neighbour_correction_tolerance = 1.0e-8;
        auto start = nts::couple::start_coupled_steady_state(problem, Parallelism::serial());
        if (!start.has_value()) {
            fail(start.error().message);
        }
        auto coupled = nts::couple::solve_coupled_steady_state(problem, std::move(*start),
                                                               Parallelism::serial());
        if (!coupled.has_value()) {
            fail(coupled.error().message);
        }
        return std::move(*coupled);
    };
    const auto cosine = solve("cosine", true);
    const auto flat = solve("flat", true);
    const auto plain = solve("cosine", false);
    ASSERT_TRUE(cosine.steady.convergence.converged && flat.steady.convergence.converged);
    EXPECT_NEAR(cosine.steady.k_eff, flat.steady.k_eff, 1.0e-8);
    EXPECT_LE(largest_relative_difference(flat.steady.power_w, cosine.steady.power_w), 1.0e-6);
    EXPECT_GT(std::abs(cosine.steady.k_eff - plain.steady.k_eff), 1.0e-4);
}

// Both feedbacks of the library lower k as the power rises (hotter fuel absorbs more, less
// dense water moderates less): four times the power gives a lower k and hotter fuel.
TEST_F(CoupledSteadyStateTest, HigherPowerLowersTheEigenvalue) {
    const auto low = solve_core(directory_.path(), tighten, Parallelism(4));
    const auto high = solve_core(
        directory_.path(),
        [](FixtureGroup& root) {
            tighten(root);
            root.groups["operating_state"].datasets["thermal_power"] =
                float64_scalar(4.0 * thermal_power_w, "W");
        },
        Parallelism(4));
    ASSERT_TRUE(low.steady.convergence.converged);
    ASSERT_TRUE(high.steady.convergence.converged);
    EXPECT_LT(high.steady.k_eff, low.steady.k_eff);
    const auto hottest = [](const nts::couple::ThermalHydraulicState& state) {
        double hottest_k = 0.0;
        for (const NodeState& node : state.node_states) {
            hottest_k = std::max(hottest_k, node.doppler_temperature_k);
        }
        return hottest_k;
    };
    EXPECT_GT(hottest(high.thermal_hydraulics), hottest(low.thermal_hydraulics));
}

// Dem Eq. (6.26): under-relaxing the node powers changes the path, not the converged solution.
TEST_F(CoupledSteadyStateTest, PowerRelaxationKeepsTheSolution) {
    const auto full = solve_core(directory_.path(), tighten, Parallelism(4));
    const auto relaxed = solve_core(
        directory_.path(),
        [](FixtureGroup& root) {
            tighten(root);
            set_option(root, "power_relaxation", number(0.5));
        },
        Parallelism(4));
    ASSERT_TRUE(full.steady.convergence.converged);
    ASSERT_TRUE(relaxed.steady.convergence.converged);
    EXPECT_NEAR(relaxed.steady.k_eff, full.steady.k_eff, 1e-8);
    EXPECT_LT(largest_relative_difference(relaxed.steady.power_w, full.steady.power_w), 1e-6);
}

// TM §18.2 with the finite-difference kernel: the coupled pass runs at each nodal-update point
// without a D̂ update, so the solve converges with passes and no nodal updates.
TEST_F(CoupledSteadyStateTest, FiniteDifferenceKernelCouplesWithoutNodalUpdates) {
    const auto coupled = solve_core(
        directory_.path(),
        [](FixtureGroup& root) { set_option(root, "kernel", string_scalar("finite_difference")); },
        Parallelism(4));
    const ConvergenceState& convergence = coupled.steady.convergence;
    EXPECT_TRUE(convergence.converged);
    EXPECT_TRUE(convergence.fields_converged);
    EXPECT_GE(convergence.coupled_passes, 2);
    EXPECT_EQ(convergence.nodal_updates, 0);
}

namespace {

// Whether a thermal-hydraulic failure message names one of the coupled core's channels.
[[nodiscard]] bool names_a_channel(const std::string& message) {
    return message.contains("position (2, 0)") || message.contains("position (1, 1)");
}

} // namespace

// Output contract §2 status 5: a thermal-hydraulic failure at the start is returned with the
// position it names, here the dryout of a channel at 4e10 W.
TEST_F(CoupledSteadyStateTest, ThermalHydraulicFailureAtTheStartIsReturned) {
    const Problem problem = make_coupled_problem(directory_.path(), [](FixtureGroup& root) {
        root.groups["operating_state"].datasets["thermal_power"] = float64_scalar(4e10, "W");
    });
    const auto start = nts::couple::start_coupled_steady_state(problem, Parallelism(4));
    ASSERT_FALSE(start.has_value());
    EXPECT_TRUE(start.error().message.starts_with("thermal hydraulics: ")) << start.error().message;
    EXPECT_TRUE(names_a_channel(start.error().message)) << start.error().message;
}

// A failure inside a pass stops the eigenvalue solve and is returned: the start made at the core's
// power serves the same core at 4e10 W, whose first pass fails.
TEST_F(CoupledSteadyStateTest, ThermalHydraulicFailureInAPassIsReturned) {
    const Problem low = make_coupled_problem(directory_.path(), {});
    auto start = nts::couple::start_coupled_steady_state(low, Parallelism(4));
    ASSERT_TRUE(start.has_value());
    const Problem high = make_coupled_problem(directory_.path(), [](FixtureGroup& root) {
        root.groups["operating_state"].datasets["thermal_power"] = float64_scalar(4e10, "W");
    });
    auto start_value = std::move(*start);
    const auto coupled =
        nts::couple::solve_coupled_steady_state(high, std::move(start_value), Parallelism(4));
    ASSERT_FALSE(coupled.has_value());
    EXPECT_TRUE(coupled.error().message.starts_with("thermal hydraulics: "))
        << coupled.error().message;
    EXPECT_TRUE(names_a_channel(coupled.error().message)) << coupled.error().message;
}

// Problem input contract §6: z_t is z_b plus each heated layer's height in metres added in layer
// order, the channel's own top edge. With layers 10, 25, 30 and 15 cm and layers 1 and 2 heated
// that sum is 0.6499999999999999 m, while 65 cm converted once is 0.65 m. A grid at the first
// lies in the channel and the core starts; a grid at the second is refused at validation, where
// before the channel refused it after the reader had accepted it (exit status 5 on valid input).
TEST_F(CoupledSteadyStateTest, GridAtTheTopOfTheHeatedLengthLiesInTheChannel) {
    const double z_bottom_m = units::metres_from_centimetres(10.0);
    const double z_top_m =
        z_bottom_m + units::metres_from_centimetres(25.0) + units::metres_from_centimetres(30.0);
    const double converted_once_m = units::metres_from_centimetres(65.0);
    ASSERT_LT(z_top_m, converted_once_m); // the case separates the two sums
    const auto with_grid_at = [](double z_m) {
        return [z_m](FixtureGroup& root) {
            FixtureGroup& reactor = root.groups["reactor"];
            reactor.groups["geometry"].datasets["width_z"] =
                float64_array({10.0, 25.0, 30.0, 15.0}, {couple_nz}, "cm");
            for (const std::string& type : {std::string{"0"}, std::string{"1"}}) {
                reactor.groups["thermal_hydraulics"]
                    .groups["assembly_types"]
                    .groups[type]
                    .datasets["grid_elevation"] = float64_array({0.25, z_m}, {2}, "m");
            }
        };
    };

    const Problem at_top = make_coupled_problem(directory_.path(), with_grid_at(z_top_m));
    const auto start = nts::couple::start_coupled_steady_state(at_top, Parallelism(4));
    EXPECT_TRUE(start.has_value()) << (start.has_value() ? "" : start.error().message);

    const auto refused =
        load_problem(write_coupled_problem(directory_.path(), with_grid_at(converted_once_m)));
    ASSERT_FALSE(refused.has_value());
    const bool names_the_grid =
        std::ranges::any_of(refused.error(), [](const Diagnostic& diagnostic) {
            return diagnostic.location.ends_with("grid_elevation") &&
                   diagnostic.message.contains("is not finite and within");
        });
    EXPECT_TRUE(names_the_grid);
}

// TM §18.1: a reflector node with κΣ_f = 0 at its initial state gives no power to any channel,
// so the check accepts the problem.
TEST_F(CoupledSteadyStateTest, ReflectorWithoutFissionIsAccepted) {
    const Slab slab = make_slab();
    const Diagnostics diagnostics =
        nts::couple::check_reflector_fission(slab.problem, slab.layout, slab.xs);
    EXPECT_TRUE(diagnostics.empty());
}

// TM §18.1: a reflector node with κΣ_f > 0 is rejected; the diagnostic names the first such node
// by its position, the fourth node of the slab at (3, 0, 0).
TEST_F(CoupledSteadyStateTest, ReflectorWithFissionNamesTheFirstSuchNode) {
    Slab slab = make_slab();
    slab.xs[3].kappa_fission_j_per_cm[0] = 1.0;
    const Diagnostics diagnostics =
        nts::couple::check_reflector_fission(slab.problem, slab.layout, slab.xs);
    ASSERT_EQ(diagnostics.size(), 1U);
    EXPECT_EQ(diagnostics.front().location, "cross sections");
    EXPECT_NE(diagnostics.front().message.find("(3, 0, 0)"), std::string::npos);
}

} // namespace nts::test
