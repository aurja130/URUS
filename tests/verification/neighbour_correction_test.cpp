// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "core_fixture.hpp"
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
    problem.input.control_signals.rod_bank_position = {55.0};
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

// Coefficients of a node of the core by position and the weight of its rodded part: worked out here
// from the bank, not taken from the cross-section model. Position 0, 0 holds the bank with its tip
// 55 cm up, between the layers' edges at 45 and 70 cm.
struct Blend {
    std::array<Table, 2> leakage{}; // unrodded, rodded
    Table slope{};
    double rodded_share = 0.0;
};

Blend blend_at(std::size_t position) {
    const std::size_t i = position % 3;
    const std::size_t j = (position / 3) % 2;
    const std::size_t k = position / 6;
    Blend blend{.leakage = {i == 0 ? first_leakage : second_leakage, rodded_leakage},
                .slope = i == 0 ? no_slope : second_slope};
    if (i == 0 && j == 0) {
        blend.rodded_share = std::array{0.0, 0.0, 15.0 / 25.0, 1.0}.at(k);
    }
    return blend;
}

// The five corrected cross sections and κΣ_f of both groups.
std::array<double, 7> values_of(const NodeCrossSections& xs) {
    return {xs.absorption_per_cm[0],     xs.absorption_per_cm[1], xs.down_scatter_per_cm,
            xs.nu_fission_per_cm[0],     xs.nu_fission_per_cm[1], xs.kappa_fission_j_per_cm[0],
            xs.kappa_fission_j_per_cm[1]};
}

// The rise over the mean of the straight line fitted to the parts of an assembly by least squares.
double fitted_rise(const std::vector<double>& centre, const std::vector<double>& flux) {
    double sxx = 0.0;
    double sxy = 0.0;
    double sum = 0.0;
    for (std::size_t n = 0; n < centre.size(); ++n) {
        sxx += centre[n] * centre[n];
        sxy += centre[n] * flux[n];
        sum += flux[n];
    }
    return (sxy / sxx) / (sum / static_cast<double>(flux.size()));
}

// (7.6) worked out from the returned solve flux alone: the leakage from the currents of the final
// coarse-mesh system rather than from the balance, the rise from a fitted line, the coefficients
// and rodded shares from the tables above.
void expect_equation_holds(std::size_t parts, KernelChoice kernel) {
    SCOPED_TRACE(kernel_choice_name(kernel));
    Problem problem = corrected_core(parts);
    problem.input.solver_options.kernel = kernel;
    const couple::StatedSteadyState result = solve(problem);
    Problem plain = problem;
    plain.input.solver_options.neighbour_correction = false;
    const std::vector<NodeState>& states = problem.input.operating_state.node_states;
    // The lattice data of the unrodded and of the fully rodded core.
    plain.input.control_signals.rod_bank_position = {90.0};
    const std::vector<NodeCrossSections> out = evaluate_cross_sections(plain, states).nodes;
    plain.input.control_signals.rod_bank_position = {0.0};
    const std::vector<NodeCrossSections> in = evaluate_cross_sections(plain, states).nodes;

    const ReactorDescription& reactor = problem.input.reactor;
    const NodalMesh mesh(reactor);
    const ReactorDescription& fine = mesh.solve();
    std::vector<NodeCrossSections> storage;
    const auto solve_nodes = mesh.expand(result.cross_sections.nodes, storage);
    CmfdCoupling coupling = make_cmfd_coupling(fine, solve_nodes);
    if (kernel != KernelChoice::finite_difference) { // else D̂ is 0 and not returned
        coupling.d_hat = result.steady.coupling_corrections;
    }
    const CmfdSystem system =
        assemble_cmfd_system(fine, coupling, solve_nodes, Parallelism::serial());
    const std::vector<double>& flux = result.steady.nodal_flux;
    const Eigen::VectorXd loss =
        system.migration *
        Eigen::Map<const Eigen::VectorXd>(flux.data(), static_cast<Eigen::Index>(flux.size()));

    double largest_change = 0.0;
    for (std::size_t m = 0; m < reactor.node_count(); ++m) {
        const std::size_t position = reactor.node_positions[m];
        if (position % 3 == 2) {
            EXPECT_EQ(values_of(result.cross_sections.nodes[m]), values_of(out[m]));
            continue;
        }
        // The parts of the assembly in this layer.
        std::array<std::array<double, 2>, 2> rise{}; // [direction][group]
        std::array<double, 2> leakage{};
        std::array<double, 2> total{};
        std::array<std::vector<double>, 2> centre;
        std::array<std::vector<double>, 2> part_flux;
        for (std::size_t n = 0; n < fine.node_count(); ++n) {
            const std::size_t at = fine.node_positions[n];
            const std::size_t x = at % fine.nx();
            const std::size_t y = (at / fine.nx()) % fine.ny();
            const std::size_t z = at / (fine.nx() * fine.ny());
            if ((((z * 2) + (y / parts)) * 3) + (x / parts) != position) {
                continue;
            }
            const auto within = [parts](std::size_t index) {
                return ((static_cast<double>(index % parts) + 0.5) / static_cast<double>(parts)) -
                       0.5;
            };
            centre[0].push_back(within(x));
            centre[1].push_back(within(y));
            const NodeCrossSections& xs = solve_nodes[n];
            const double fast = flux[2 * n];
            const double thermal = flux[(2 * n) + 1];
            leakage[0] += loss(static_cast<Eigen::Index>(2 * n)) - (xs.removal_per_cm[0] * fast);
            leakage[1] += loss(static_cast<Eigen::Index>((2 * n) + 1)) -
                          (xs.removal_per_cm[1] * thermal) + (xs.down_scatter_per_cm * fast);
            total[0] += fast;
            total[1] += thermal;
            part_flux[0].push_back(fast);
            part_flux[1].push_back(thermal);
        }
        ASSERT_EQ(centre[0].size(), parts * parts);
        for (std::size_t g = 0; g < 2; ++g) {
            leakage[g] /= total[g];
            for (std::size_t u = 0; u < 2; ++u) {
                rise[u][g] = fitted_rise(centre[u], part_flux[g]);
            }
        }
        const Blend blend = blend_at(position);
        const std::array<double, 7> unrodded = values_of(out[m]);
        const std::array<double, 7> rodded = values_of(in[m]);
        const std::array<double, 7> found = values_of(result.cross_sections.nodes[m]);
        for (std::size_t x = 0; x < found.size(); ++x) {
            const std::size_t row = x < 5 ? x : x - 2; // κΣ_f as νΣ_f
            const std::size_t group = (row == 1 || row == 4) ? 1 : 0;
            const auto bracket = [&](const Table& a, const Table& c) {
                return 1.0 + (a.at(2 * row) * leakage[0]) + (a.at((2 * row) + 1) * leakage[1]) +
                       (c.at(2 * row) * rise[0][group]) + (c.at((2 * row) + 1) * rise[1][group]);
            };
            const double expected =
                ((1.0 - blend.rodded_share) * unrodded.at(x) *
                 bracket(blend.leakage[0], blend.slope)) +
                (blend.rodded_share * rodded.at(x) * bracket(blend.leakage[1], no_slope));
            EXPECT_NEAR(found.at(x), expected, 1.0e-8 * expected) << m << ", " << x;
            const double lattice =
                ((1.0 - blend.rodded_share) * unrodded.at(x)) + (blend.rodded_share * rodded.at(x));
            largest_change = std::max(largest_change, relative_change(found.at(x), lattice));
        }
    }
    std::cout << parts << " parts: largest change of a cross section " << largest_change << "\n";
    EXPECT_GT(largest_change, 0.01);
}

TEST(NeighbourCorrection, TheReturnedStateSatisfiesItsEquation) {
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::hybrid}) {
        expect_equation_holds(2, kernel);
        expect_equation_holds(3, kernel);
    }
}

// The search finds one boron and one core from any start, also from the end of its range, where the
// uncorrected core would need more boron than the library has and the corrected one does not.
TEST(NeighbourCorrection, TheBoronSearchDoesNotDependOnTheStart) {
    Problem problem = corrected_core();
    problem.input.critical_boron.tolerance_ppm = 1.0e-6;
    const auto with_boron = [](Problem at, double boron) {
        for (NodeState& state : at.input.operating_state.node_states) {
            state.boron_ppm = boron;
        }
        return at;
    };
    const Problem at_end = with_boron(problem, boron_high_ppm);
    const double corrected = solve(at_end).steady.k_eff;
    Problem plain = at_end;
    plain.input.solver_options.neighbour_correction = false;
    const CrossSectionField field =
        evaluate_cross_sections(plain, plain.input.operating_state.node_states);
    const double uncorrected =
        solve_steady_state(plain.input.reactor, field.nodes, plain.input.solver_options,
                           thermal_power_w, Parallelism::serial())
            .k_eff;
    ASSERT_GT(uncorrected, corrected + 1.0e-3);
    problem.input.critical_boron.search = true;
    problem.input.critical_boron.target_eigenvalue = 0.5 * (corrected + uncorrected);
    const couple::StatedSteadyState from_end = solve(with_boron(problem, boron_high_ppm));
    const couple::StatedSteadyState from_middle = solve(with_boron(problem, 1000.0));
    if (!from_end.search || !from_middle.search) {
        FAIL() << "a search has no result";
    }
    EXPECT_FALSE(from_end.search->stopped_at_range_end);
    EXPECT_LT(from_end.search->boron_ppm, boron_high_ppm - 1.0);
    EXPECT_NEAR(from_end.search->boron_ppm, from_middle.search->boron_ppm, 1.0e-4);
    EXPECT_LE(largest_power_difference(from_end.steady, from_middle.steady), 1.0e-7);

    // With loose tests, which hold at the first update, where the correction has hardly acted: the
    // search must wait for it at the range end.
    Problem loose = with_boron(problem, boron_high_ppm);
    loose.input.solver_options.eigenvalue_tolerance = 1.0e-3;
    loose.input.solver_options.fission_source_l2_tolerance = 1.0;
    loose.input.solver_options.fission_source_linf_tolerance = 1.0;
    loose.input.solver_options.neighbour_correction_tolerance = 1.0e-5;
    const couple::StatedSteadyState waited = solve(loose);
    EXPECT_FALSE(waited.steady.convergence.boron_range_end_stop);
}

// A state that would leave a cross section negative is not taken, and the solve is not converged.
TEST(NeighbourCorrection, ANegativeCrossSectionIsRefused) {
    Problem problem = corrected_core();
    Table strong{};
    strong[0] = -5000.0;
    add_table(problem.library.composition_sets[1], Quantity::leakage_coefficient, strong);
    problem.input.solver_options.outer_iteration_limit = 60;
    const couple::StatedSteadyState result =
        couple::solve_stated_with_updates(problem, Parallelism::serial());
    EXPECT_FALSE(result.steady.convergence.converged);
    EXPECT_GT(result.steady.convergence.neighbour_update.skipped_nodes, 0);
    for (const NodeCrossSections& node : result.cross_sections.nodes) {
        EXPECT_GT(node.absorption_per_cm[0], 0.0);
    }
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

// The null transient keeps the corrected steady state.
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

// The factors at the reflector (TM §7.7) as the cross-section evaluation puts them on, on the small
// core with three changes: (1, 1) is reflector in the top layer, so that the fuel below has a
// reflector above; a mirror at y-; open at y+. Column (2, 1) is excluded, (2, 0) the reflector.
using Pair = std::array<double, 2>;
constexpr Pair corner_factor{1.06, 1.13};
constexpr Pair other_factor{1.02, 1.05};
constexpr Pair no_factor{1.0, 1.0};

// By hand: the factor of a face of the node at a position of the 3 x 2 x 4 map.
Pair factor_by_hand(std::size_t position, Face face) {
    const std::size_t column = position % 6;
    if (position / 6 < 3) {
        // (1, 0) right: straight on behind the mirror and beside (1, 1). (1, 1) right: no node.
        return column == 1 && face == Face::x_plus ? other_factor : no_factor;
    }
    if (column == 1 && face == Face::x_plus) {
        return corner_factor; // straight on behind the mirror, outward above
    }
    // (1, 0) top and (0, 1) right: the step around (1, 1) turns inward at one end.
    const bool step =
        (column == 1 && face == Face::y_plus) || (column == 3 && face == Face::x_plus);
    return step ? other_factor : no_factor;
}

void expect_factors(const NodeCrossSections& found, const NodeCrossSections& plain, Face face,
                    const Pair& factor) {
    for (std::size_t g = 0; g < 2; ++g) {
        const std::size_t entry = (static_cast<std::size_t>(face) * 2) + g;
        EXPECT_EQ(found.discontinuity_factor[entry], plain.discontinuity_factor[entry] * factor[g])
            << "face " << static_cast<int>(face) << ", group " << g;
    }
}

TEST(NeighbourCorrection, TheFactorsAtTheReflectorReachTheFacesOfTheOutline) {
    Problem problem = corrected_core(2);
    ReactorDescription& reactor = problem.input.reactor;
    reactor.composition_map[(3 * 6) + 3 + 1] = reactor.composition_map[2];
    reactor.bounding_faces[static_cast<std::size_t>(Face::y_minus)].kind = BoundaryKind::reflective;
    const std::vector<NodeState>& states = problem.input.operating_state.node_states;
    const std::vector<NodeCrossSections> plain = evaluate_cross_sections(problem, states).nodes;
    for (const std::size_t set : {0U, 1U}) {
        problem.library.composition_sets[set].reflector_face_factor = {
            {corner_factor, other_factor}};
    }
    const std::vector<NodeCrossSections> found = evaluate_cross_sections(problem, states).nodes;
    ASSERT_EQ(found.size(), 20U);
    for (std::size_t node = 0; node < found.size(); ++node) {
        SCOPED_TRACE("position " + std::to_string(reactor.node_positions[node]));
        for (std::size_t face = 0; face < face_count; ++face) {
            const auto side = static_cast<Face>(face);
            expect_factors(found[node], plain[node], side,
                           factor_by_hand(reactor.node_positions[node], side));
        }
    }

    // In 2 x 2 solve nodes: the assembly's factors on its outline, 1 between the parts.
    const NodalMesh mesh(reactor);
    std::vector<NodeCrossSections> storage;
    const auto parts = mesh.expand(found, storage);
    ASSERT_EQ(parts.size(), 4 * found.size());
    NodeCrossSections inside;
    inside.discontinuity_factor.fill(1.0);
    for (std::size_t part = 0; part < parts.size(); ++part) {
        const std::size_t at = mesh.solve().node_positions[part];
        const std::size_t x = at % 6;
        const std::size_t y = (at / 6) % 4;
        const std::size_t position = ((at / 24) * 6) + ((y / 2) * 3) + (x / 2);
        const auto node = static_cast<std::size_t>(reactor.position_nodes[position]);
        SCOPED_TRACE("solve position " + std::to_string(at));
        const Face outer_x = x % 2 == 0 ? Face::x_minus : Face::x_plus;
        const Face inner_x = x % 2 == 0 ? Face::x_plus : Face::x_minus;
        const Face outer_y = y % 2 == 0 ? Face::y_minus : Face::y_plus;
        const Face inner_y = y % 2 == 0 ? Face::y_plus : Face::y_minus;
        expect_factors(parts[part], plain[node], outer_x, factor_by_hand(position, outer_x));
        expect_factors(parts[part], plain[node], outer_y, factor_by_hand(position, outer_y));
        expect_factors(parts[part], inside, inner_x, no_factor);
        expect_factors(parts[part], inside, inner_y, no_factor);
    }

    // The setting switches them off.
    problem.input.solver_options.neighbour_correction = false;
    const std::vector<NodeCrossSections> off = evaluate_cross_sections(problem, states).nodes;
    for (std::size_t node = 0; node < off.size(); ++node) {
        EXPECT_EQ(off[node].discontinuity_factor, plain[node].discontinuity_factor);
    }
}

} // namespace
} // namespace nts::verification
