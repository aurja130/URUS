// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The stated steady state (feedback 0) on the nodal mesh of nodes_per_assembly 2: the critical
// boron search and the equilibrium xenon and samarium (problem input §3 and §8).

#include "nts/common/parallel.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace {

using nts::AxisPoints;
using nts::BoundComposition;
using nts::CompositionSet;
using nts::CriticalBoronOptions;
using nts::KernelChoice;
using nts::NodeState;
using nts::Parallelism;
using nts::Problem;
using nts::Quantity;
using nts::QuantityTable;
using nts::StateAxis;
using nts::couple::solve_stated_with_updates;
using nts::couple::StatedSteadyState;

constexpr std::size_t delayed_count = nts::delayed_group_count;
constexpr std::size_t face_components = nts::face_count * nts::energy_group_count;

constexpr double start_ppm = 100.0;       // away from the critical boron of the first composition
constexpr double worth_estimate = 1.0e-4; // ppm^-1, the worth of the verification cases

// The cross sections of one composition: a row of the verification constants and the
// boron-dependent sigma_a2 of the state axis.
struct Parameters {
    double d1 = 0.0;
    double d2 = 0.0;
    double sigma_a1 = 0.0;
    double sigma_s12 = 0.0;
    double nu_sigma_f1 = 0.0;
    double nu_sigma_f2 = 0.0;
    double kappa_sigma_f1 = 0.0;
    double kappa_sigma_f2 = 0.0;
    double sigma_a2_at_zero = 0.0;
    double sigma_a2_slope = 0.0;
    double boron_axis_high = 0.0;
};

// The table value of `quantity` at boron `boron` (ppm) and component `component`; for the
// xenon and samarium absorptions the component is the energy group.
double value_of(Quantity quantity, const Parameters& p, double boron, std::size_t component) {
    switch (quantity) {
    case Quantity::d1:
        return p.d1;
    case Quantity::d2:
        return p.d2;
    case Quantity::sigma_a1:
        return p.sigma_a1;
    case Quantity::sigma_a2:
        return p.sigma_a2_at_zero + (p.sigma_a2_slope * boron);
    case Quantity::sigma_s12:
        return p.sigma_s12;
    case Quantity::nu_sigma_f1:
        return p.nu_sigma_f1;
    case Quantity::nu_sigma_f2:
        return p.nu_sigma_f2;
    case Quantity::kappa_sigma_f1:
        return p.kappa_sigma_f1;
    case Quantity::kappa_sigma_f2:
        return p.kappa_sigma_f2;
    case Quantity::sigma_f1:
        return p.nu_sigma_f1 / 2.5;
    case Quantity::sigma_f2:
        return p.nu_sigma_f2 / 2.5;
    case Quantity::inv_v1:
        return 1.0e-7;
    case Quantity::inv_v2:
        return 4.0e-6;
    case Quantity::beta:
        return 8.0e-4 * (1.0 + (0.1 * static_cast<double>(component)));
    case Quantity::lambda:
        return 0.05 * (1.0 + (0.1 * static_cast<double>(component)));
    case Quantity::discontinuity_factor:
        return 0.85 + (0.01 * static_cast<double>(component));
    case Quantity::sigma_a_Xe135:
        return component == 0 ? 1.0e-22 : 2.6e-18;
    case Quantity::sigma_a_Sm149:
        return component == 0 ? 2.0e-21 : 4.0e-20;
    case Quantity::fission_yield:
        return std::array<double, 3>{0.0639, 0.0025, 0.0113}[component];
    default:
        return 0.0;
    }
}

std::size_t components_of(Quantity quantity) {
    switch (quantity) {
    case Quantity::beta:
    case Quantity::lambda:
        return delayed_count;
    case Quantity::discontinuity_factor:
        return face_components;
    case Quantity::fission_yield:
        return 3;
    default:
        return 1;
    }
}

// A composition set with the boron axis [0, high/2, high] ppm; with `poisons`, it also holds the
// xenon and samarium absorptions and the fission yields.
CompositionSet make_set(const std::string& name, const Parameters& p, bool poisons) {
    const std::vector<double> points{0.0, 0.5 * p.boron_axis_high, p.boron_axis_high};
    CompositionSet set;
    set.name = name;
    set.axes = {AxisPoints{.axis = StateAxis::boron, .points = points}};
    set.state_count = points.size();
    set.composition_names = {name};
    set.valid.assign(set.state_count, 1);
    std::vector<Quantity> quantities{
        Quantity::d1,
        Quantity::d2,
        Quantity::sigma_a1,
        Quantity::sigma_a2,
        Quantity::sigma_s12,
        Quantity::nu_sigma_f1,
        Quantity::nu_sigma_f2,
        Quantity::kappa_sigma_f1,
        Quantity::kappa_sigma_f2,
        Quantity::sigma_f1,
        Quantity::sigma_f2,
        Quantity::inv_v1,
        Quantity::inv_v2,
        Quantity::beta,
        Quantity::lambda,
        Quantity::discontinuity_factor,
    };
    if (poisons) {
        quantities.push_back(Quantity::sigma_a_Xe135);
        quantities.push_back(Quantity::sigma_a_Sm149);
        quantities.push_back(Quantity::fission_yield);
    }
    for (const Quantity quantity : quantities) {
        // The xenon and samarium absorptions hold one value per energy group at each state.
        const bool per_group =
            quantity == Quantity::sigma_a_Xe135 || quantity == Quantity::sigma_a_Sm149;
        const std::size_t components = components_of(quantity);
        const std::size_t per_state = per_group ? nts::energy_group_count : components;
        QuantityTable table;
        table.components = components;
        for (const double boron : points) {
            for (std::size_t c = 0; c < per_state; ++c) {
                table.value.push_back(value_of(quantity, p, boron, c));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

// A reflective 2 x 2 x 2 core of 2 cm coarse nodes, each divided into 2 x 2 parts in x and y.
// Position p takes the composition `composition_map[p]`; every node starts at `start`.
Problem make_problem(std::vector<CompositionSet> sets, std::vector<BoundComposition> compositions,
                     std::vector<std::int64_t> composition_map, double start,
                     const CriticalBoronOptions& search) {
    nts::ReactorDescription reactor;
    reactor.width_x_cm = {2.0, 2.0};
    reactor.width_y_cm = {2.0, 2.0};
    reactor.width_z_cm = {2.0, 2.0};
    reactor.composition_map = std::move(composition_map);
    reactor.node_positions = {0, 1, 2, 3, 4, 5, 6, 7};
    reactor.position_nodes = {0, 1, 2, 3, 4, 5, 6, 7};
    reactor.nodes_per_assembly = 2;
    for (auto& face : reactor.bounding_faces) {
        face = ::nts::test::boundary(nts::BoundaryKind::reflective);
    }

    Problem problem;
    problem.input.reactor = reactor;
    problem.input.solver_options = ::nts::test::verification_options();
    problem.input.solver_options.kernel = KernelChoice::anm;
    problem.input.operating_state.thermal_power_w = 1.0e6;
    problem.input.operating_state.node_states.assign(reactor.node_count(),
                                                     NodeState{.doppler_temperature_k = 900.0,
                                                               .moderator_density_kg_m3 = 700.0,
                                                               .moderator_temperature_k = 580.0,
                                                               .boron_ppm = start});
    problem.input.critical_boron = search;
    problem.library.composition_sets = std::move(sets);
    problem.compositions = std::move(compositions);
    return problem;
}

// Two compositions of different sigma_a2 (the second has its critical boron lower), the first in
// the lower half of the core and the second in the upper half: a heterogeneous feedback-0 core.
Problem heterogeneous_problem(double start, bool poisons, const CriticalBoronOptions& search) {
    const Parameters first{.d1 = 1.4,
                           .d2 = 0.4,
                           .sigma_a1 = 0.01,
                           .sigma_s12 = 0.017,
                           .nu_sigma_f1 = 0.006,
                           .nu_sigma_f2 = 0.11,
                           .kappa_sigma_f1 = 7.9e-14,
                           .kappa_sigma_f2 = 1.45e-12,
                           .sigma_a2_at_zero = 0.045,
                           .sigma_a2_slope = 0.0015,
                           .boron_axis_high = 200.0};
    Parameters second = first;
    second.sigma_a2_at_zero = 0.06;
    second.d1 = 1.3;
    const std::vector<BoundComposition> compositions{
        BoundComposition{.set = 0, .composition = 0},
        BoundComposition{.set = 1, .composition = 0},
    };
    std::vector<std::int64_t> composition_map(8, 0);
    for (std::size_t p = 4; p < 8; ++p) {
        composition_map[p] = 1;
    }
    return make_problem({make_set("first", first, poisons), make_set("second", second, poisons)},
                        compositions, composition_map, start, search);
}

// The critical boron search of `target` with the verification tolerances.
CriticalBoronOptions search_options(double target, double worth) {
    return CriticalBoronOptions{
        .search = true,
        .target_eigenvalue = target,
        .worth_estimate = worth,
        .step_limit_ppm = 500.0,
        .tolerance_ppm = 1.0e-8,
    };
}

// The eigenvalue of the core at the node states `states`, with feedback and the search off.
double fixed_state_eigenvalue(const Problem& problem, const std::vector<NodeState>& states) {
    Problem fixed = problem;
    fixed.input.critical_boron.search = false;
    fixed.input.coupling_options.feedback = false;
    fixed.input.operating_state.core_conditions.reset();
    fixed.input.operating_state.node_states = states;
    const nts::CrossSectionField xs = nts::evaluate_cross_sections(fixed);
    return nts::solve_steady_state(fixed.input.reactor, xs.nodes, fixed.input.solver_options,
                                   fixed.input.operating_state.thermal_power_w,
                                   Parallelism::serial())
        .k_eff;
}

// The search finds the boron of the target on the divided mesh. The stated solve re-expands the
// cross sections after each boron step: without that, its eigenvalue stays at the start boron and
// differs from the fixed-boron eigenvalue at the found boron. Each solve's eigenvalue tolerance is
// 1e-12 (verification_options); the sum of the two bounds the comparison, and the boron residual of
// the search (1e-8 ppm at a worth of 1e-4 per ppm) is ~1e-12 in k, within that sum.
TEST(StatedSteadyStateDividedMesh, CriticalBoronIsTheBoronOfTheTargetOnTheDividedMesh) {
    const double tolerance = 2.0 * ::nts::test::verification_options().eigenvalue_tolerance;
    const Problem problem =
        heterogeneous_problem(start_ppm, false, search_options(1.0, worth_estimate));
    const StatedSteadyState stated = solve_stated_with_updates(problem, Parallelism::serial());
    ASSERT_TRUE(stated.steady.convergence.converged);
    ASSERT_EQ(stated.node_states.size(), problem.input.reactor.node_count());
    // The found boron must lie away from the start, or a stale expansion would not show.
    const double found = stated.node_states.front().boron_ppm;
    EXPECT_GT(std::abs(found - start_ppm), 20.0);
    const double fixed = fixed_state_eigenvalue(problem, stated.node_states);
    EXPECT_LE(std::abs(fixed - 1.0), tolerance);
    EXPECT_LE(std::abs(stated.steady.k_eff - fixed), tolerance);
}

// With equilibrium poisons on the divided mesh, the xenon and samarium densities of the stated
// solve are the equilibrium of TM Eq. (10.3) at the returned flux and the final cross sections, at
// every node (all nodes of this core are fissile). The tolerance is 1e-8 relative, the repo's value
// for the equilibrium fixed point (xenon_equilibrium_test): the poison update sees the flux of the
// last nodal solve, which the returned flux reproduces to the eigenvalue tolerance.
TEST(StatedSteadyStateDividedMesh, EquilibriumPoisonsAreTheFixedPointOnTheDividedMesh) {
    Problem problem = heterogeneous_problem(start_ppm, true, CriticalBoronOptions{});
    problem.input.xenon_samarium = nts::PoisonOption::equilibrium;
    problem.library.decay_chains = nts::DecayChains{
        .decay_constant = {2.93e-5, 2.11e-5, 3.63e-6},
        .source = "test",
    };
    const StatedSteadyState stated = solve_stated_with_updates(problem, Parallelism::serial());
    ASSERT_TRUE(stated.steady.convergence.converged);
    if (!stated.poisons) {
        FAIL() << "no poison densities";
    }
    const nts::PoisonDensities& poisons = *stated.poisons;
    const std::size_t nodes = problem.input.reactor.node_count();
    ASSERT_EQ(poisons.xenon_per_cm3.size(), nodes);
    nts::PoisonDensities equilibrium = poisons;
    const nts::PoisonUpdateRecord record =
        nts::equilibrium_poison_update(stated.cross_sections.nodes, stated.steady.flux,
                                       *problem.library.decay_chains, equilibrium);
    EXPECT_EQ(record.skipped_nodes, 0);
    for (std::size_t n = 0; n < nodes; ++n) {
        EXPECT_NEAR(poisons.xenon_per_cm3[n], equilibrium.xenon_per_cm3[n],
                    1.0e-8 * std::abs(equilibrium.xenon_per_cm3[n]))
            << n;
        EXPECT_NEAR(poisons.samarium_per_cm3[n], equilibrium.samarium_per_cm3[n],
                    1.0e-8 * std::abs(equilibrium.samarium_per_cm3[n]))
            << n;
    }
}

} // namespace
