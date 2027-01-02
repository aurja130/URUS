// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The cusping correction (TM §8.3; milestone 5 plan §3 5.6). The three-node problem alone against
// tools/references/three_node.py; then k and the power of cores whose rod tip stands inside a node
// against the same cores with the node split at the tip.

#include "nts/common/parallel.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/three_node.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "transient_fixture.hpp"

namespace nts::verification {
namespace {

// ----- The three-node problem ----------------------------------------------------------------

class ThreeNodeReference : public testing::TestWithParam<const char*> {
protected:
    ThreeNodeReference() {
        std::ifstream file(NTS_THREE_NODE_REFERENCE);
        std::string line;
        std::getline(file, line);
        while (std::getline(file, line)) {
            std::istringstream fields(line);
            std::array<std::string, 5> field;
            for (std::string& text : field) {
                std::getline(fields, text, ',');
            }
            if (field[0] != GetParam()) {
                continue;
            }
            double value = 0.0;
            std::from_chars(field[4].data(), field[4].data() + field[4].size(), value);
            values_[field[1]][field[2]].push_back(value);
        }
    }

    [[nodiscard]] const std::vector<double>& of(const std::string& object,
                                                const std::string& member) const {
        return values_.at(object).at(member);
    }

    [[nodiscard]] ThreeNodeProblem problem(std::size_t meshes) {
        ThreeNodeProblem result;
        result.inverse_eigenvalue = 1.0 / of("problem", "eigenvalue").front();
        result.meshes = meshes;
        result.tip = node("tip");
        if (values_.contains("below")) {
            result.below = node("below");
        }
        if (values_.contains("above")) {
            result.above = node("above");
        }
        std::ranges::copy(of("problem", "albedo_below"), result.albedo_below.begin());
        std::ranges::copy(of("problem", "albedo_above"), result.albedo_above.begin());
        return result;
    }

    // Both currents, then the fluxes of the materials, of `kind`: fine or exact.
    [[nodiscard]] std::vector<double> expected(const std::string& kind) const {
        std::vector<double> all = of(kind, "current_below");
        all.append_range(of(kind, "current_above"));
        all.append_range(of(kind, "flux"));
        return all;
    }

    static std::vector<double> flat(const ThreeNodeSolution& solution) {
        std::vector<double> all{solution.current_below[0], solution.current_below[1],
                                solution.current_above[0], solution.current_above[1]};
        for (const Eigen::Vector2d& flux : solution.material_flux) {
            all.push_back(flux[0]);
            all.push_back(flux[1]);
        }
        return all;
    }

    // Of the differences over the largest flux.
    static double largest_miss(const std::vector<double>& actual,
                               const std::vector<double>& exact) {
        EXPECT_EQ(actual.size(), exact.size());
        double miss = 0.0;
        for (std::size_t n = 0; n < exact.size(); ++n) {
            miss = std::max(miss, std::abs(actual[n] - exact[n]));
        }
        return miss / std::ranges::max(exact);
    }

private:
    ColumnNode node(const std::string& place) {
        const std::vector<double>& flux = of(place, "flux");
        const std::vector<double>& leakage = of(place, "leakage");
        ColumnNode result{.height_cm = of(place, "height").front(),
                          .average_flux = {flux[0], flux[1]},
                          .leakage_average = {leakage[0], leakage[1]},
                          .leakage_linear = {leakage[2], leakage[3]},
                          .leakage_quadratic = {leakage[4], leakage[5]},
                          .materials = {}};
        double bottom = 0.0;
        const std::vector<double>& tops = of(place, "top");
        for (std::size_t m = 0; m < tops.size(); ++m) {
            const std::vector<double>& data = of(place, std::format("material_{}", m));
            NodeCrossSections xs;
            xs.diffusion_cm = {data[0], data[1]};
            xs.removal_per_cm = {data[2], data[3]};
            xs.down_scatter_per_cm = data[4];
            xs.nu_fission_per_cm = {data[5], data[6]};
            xs.discontinuity_factor.fill(1.0);
            const auto set = [&xs, &data](Face face, std::size_t at) {
                const auto f = static_cast<std::size_t>(face);
                xs.discontinuity_factor[f * energy_group_count] = data[at];
                xs.discontinuity_factor[(f * energy_group_count) + 1] = data[at + 1];
                xs.thermal_factor_from_fast[f] = data[at + 2];
            };
            set(Face::z_minus, 7);
            set(Face::z_plus, 10);
            materials_.push_back(xs);
            result.materials.push_back(
                {.bottom = bottom, .top = tops[m], .cross_sections = &materials_.back()});
            bottom = tops[m];
        }
        return result;
    }

    std::map<std::string, std::map<std::string, std::vector<double>>> values_;
    std::deque<NodeCrossSections> materials_; // whose addresses stay
};

TEST_P(ThreeNodeReference, TheFineEquationsAreSolved) {
    const auto solution = solve_three_nodes(problem(10));
    ASSERT_TRUE(solution.has_value());
    if (solution) {
        EXPECT_LT(largest_miss(flat(*solution), expected("fine")), 1.0e-9);
    }
}

TEST_P(ThreeNodeReference, TheyApproachTheExactSolutionAtSecondOrder) {
    std::vector<double> miss;
    for (const std::size_t meshes : {20U, 40U, 80U}) {
        const auto solution = solve_three_nodes(problem(meshes));
        ASSERT_TRUE(solution.has_value());
        if (solution) {
            miss.push_back(largest_miss(flat(*solution), expected("exact")));
        }
    }
    EXPECT_NEAR(std::log2(miss[0] / miss[1]), 2.0, 0.2);
    EXPECT_NEAR(std::log2(miss[1] / miss[2]), 2.0, 0.2);
    EXPECT_LT(miss[2], 2.0e-3);
}

INSTANTIATE_TEST_SUITE_P(Cases, ThreeNodeReference,
                         testing::Values("half_rodded", "three_materials_and_factors",
                                         "bottom_of_the_core", "top_of_the_core"),
                         [](const auto& tested) { return std::string(tested.param); });

// A node whose flux could only be negative is refused.
TEST(ThreeNode, ANegativeFluxIsRefused) {
    NodeCrossSections xs;
    xs.diffusion_cm = {1.4, 0.4};
    xs.removal_per_cm = {0.03, 0.1};
    xs.down_scatter_per_cm = 0.02;
    xs.discontinuity_factor.fill(1.0);
    const ColumnNode node{.height_cm = 20.0,
                          .average_flux = {1.0, 0.2},
                          .leakage_average = {1.0, 1.0}, // takes far more than there is
                          .materials = {{.bottom = 0.0, .top = 1.0, .cross_sections = &xs}}};
    EXPECT_FALSE(
        solve_three_nodes(
            {.below = node, .tip = node, .above = node, .inverse_eigenvalue = 1.0, .meshes = 20})
            .has_value());
}

// ----- Cores with a tip inside a node --------------------------------------------------------

constexpr std::int64_t rodded = 1;
constexpr std::int64_t rodded_strongly = 2;
constexpr std::int64_t reflector = 3;

// Fuel, fuel with two strengths of absorber, water.
std::vector<Medium> media() {
    const Medium fuel;
    Medium weak;
    weak.sigma_a1 = 0.0112;
    weak.sigma_a2_at_zero = 0.1000;
    Medium strong;
    strong.sigma_a1 = 0.0125;
    strong.sigma_a2_at_zero = 0.1200;
    Medium water;
    water.sigma_a1 = 0.002;
    water.sigma_s12 = 0.03;
    water.sigma_a2_at_zero = 0.02;
    water.nu_sigma_f1 = water.nu_sigma_f2 = 0.0;
    water.kappa_sigma_f1 = water.kappa_sigma_f2 = 0.0;
    water.fraction = {};
    water.decay = {};
    return {fuel, weak, strong, water};
}

struct RodCase {
    double tip_cm = 0.0;
    bool corrected = true;
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<double> split_at_cm = {}; // additional borders of layers
    std::vector<double> border_cm = {0.0, 20.0, 45.0, 80.0, 110.0, 140.0, 160.0};
    std::vector<double> zone_cm = {200.0};
    bool column = true; // one assembly among its like; else every ninth of a wide core
    std::size_t nodes_per_assembly = 1;
};

Problem rod_core(const RodCase& given) {
    std::vector<double> border = given.border_cm;
    for (const double z : given.split_at_cm) {
        if (!std::ranges::contains(border, z)) {
            border.push_back(z);
        }
    }
    std::ranges::sort(border);
    std::vector<double> heights;
    for (std::size_t k = 0; k + 1 < border.size(); ++k) {
        heights.push_back(border[k + 1] - border[k]);
    }
    const std::size_t side = given.column ? 1 : 3;
    std::array<BoundaryCondition, face_count> faces = all_faces(BoundaryKind::vacuum);
    for (const Face face : {Face::x_minus, Face::x_plus, Face::y_minus, Face::y_plus}) {
        faces[static_cast<std::size_t>(face)] = test::boundary(BoundaryKind::reflective);
    }
    ReactorDescription reactor =
        test::make_reactor(std::vector(side, 20.0), std::vector(side, 20.0), heights, faces,
                           test::boundary(BoundaryKind::vacuum), {});
    for (std::size_t position = 0; position < reactor.position_count(); ++position) {
        const std::size_t layer = position / (side * side);
        const bool water = border[layer] < 20.0 || border[layer] >= 140.0;
        reactor.composition_map[position] = water ? reflector : 0;
    }
    reactor.nodes_per_assembly = given.nodes_per_assembly;
    Problem problem = make_problem(std::move(reactor), media());
    RodBank bank;
    bank.name = "A";
    bank.assembly_positions = {{side / 2, side / 2}};
    bank.step_length_cm = 1.0;
    bank.tip_elevation_at_step_zero_cm = 20.0;
    bank.maximum_step = 120.0;
    bank.zone_length_cm = given.zone_cm;
    for (std::size_t a = 0; a < given.zone_cm.size(); ++a) {
        const std::int64_t own = a == 0 ? rodded : rodded_strongly;
        bank.rodded_composition.push_back({own, -1, -1, -1});
        bank.flux_weighting_factor.push_back({1.0, 1.0});
    }
    problem.input.rod_banks = {bank};
    problem.input.control_signals.rod_bank_position = {given.tip_cm - 20.0};
    problem.input.solver_options.kernel = KernelChoice::hybrid;
    problem.input.solver_options.cusping_correction = given.corrected;
    return problem;
}

couple::StatedSteadyState solved(const Problem& problem) {
    couple::StatedSteadyState result =
        couple::solve_stated_with_updates(problem, Parallelism::serial());
    EXPECT_TRUE(result.steady.convergence.converged);
    return result;
}

double eigenvalue(const RodCase& given) {
    const Problem problem = rod_core(given);
    if (given.corrected) {
        return solved(problem).steady.k_eff;
    }
    const CrossSectionField field =
        evaluate_cross_sections(problem, problem.input.operating_state.node_states);
    const SteadyState steady =
        solve_steady_state(problem.input.reactor, field.nodes, problem.input.solver_options,
                           thermal_power_w, Parallelism::serial());
    EXPECT_TRUE(steady.convergence.converged);
    return steady.k_eff;
}

constexpr double pcm = 1.0e-5;

// Over one node, in a column without leakage to the side: as with the node split at the tip.
TEST(RodCusping, AColumnAgreesWithTheSplitNode) {
    double largest_without = 0.0;
    for (const double tip : {47.5, 50.0, 55.0, 62.5, 70.0, 75.0, 77.5}) {
        const double split = eigenvalue({.tip_cm = tip, .corrected = false, .split_at_cm = {tip}});
        const double with = eigenvalue({.tip_cm = tip});
        const double without = eigenvalue({.tip_cm = tip, .corrected = false});
        EXPECT_NEAR(with, split, 5.0 * pcm) << tip;
        std::cout << std::format("tip at {} cm: {:+.2f} pcm\n", tip, (with - split) / pcm);
        largest_without = std::max(largest_without, std::abs(without - split));
    }
    std::cout << std::format("largest miss without {:.0f} pcm\n", largest_without / pcm);
    EXPECT_GT(largest_without, 500.0 * pcm); // what there is to correct
}

// Two strengths of absorber with both borders in neighbouring nodes, and both in one node.
TEST(RodCusping, SeveralTipsAgreeWithSplitNodes) {
    for (const double length : {30.0, 8.0}) {
        const double tip = 65.0;
        const double split = eigenvalue({.tip_cm = tip,
                                         .corrected = false,
                                         .split_at_cm = {tip, tip + length},
                                         .zone_cm = {length, 150.0}});
        const double with = eigenvalue({.tip_cm = tip, .zone_cm = {length, 150.0}});
        std::cout << std::format("absorber {} cm: {:+.2f} pcm\n", length, (with - split) / pcm);
        EXPECT_NEAR(with, split, 5.0 * pcm) << length;
    }
}

// A tip on a border of layers leaves nothing to correct: the same bits with and without.
TEST(RodCusping, ATipOnABorderChangesNothing) {
    EXPECT_EQ(eigenvalue({.tip_cm = 80.0}), eigenvalue({.tip_cm = 80.0, .corrected = false}));
}

// The adjoint belongs to the corrected system: the same k.
TEST(RodCusping, TheAdjointHasTheSameEigenvalue) {
    Problem problem = rod_core({.tip_cm = 65.0, .column = false});
    problem.input.solver_options.adjoint = true;
    const couple::StatedSteadyState state = solved(problem);
    const std::optional<AdjointSolution>& adjoint = state.steady.adjoint;
    if (!adjoint) {
        FAIL() << "no adjoint";
    }
    EXPECT_TRUE(adjoint->convergence.converged);
    EXPECT_NEAR(adjoint->k_eff, state.steady.k_eff, 1.0e-7);
}

// The fine solution has the mean flux of the node once all has converged, and the weights are those
// of its materials; parts of an assembly among their like have the same.
TEST(RodCusping, TheFineSolutionBelongsToTheNode) {
    const Problem whole = rod_core({.tip_cm = 60.0});
    const couple::StatedSteadyState one = solved(whole);
    const CuspingUpdateRecord& last = one.steady.convergence.cusping_update;
    EXPECT_GT(one.steady.convergence.cusping_updates, 1);
    EXPECT_EQ(last.refused_nodes, 0);
    EXPECT_LE(last.largest_change, cusping_tolerance);
    EXPECT_LT(last.flux_miss, 1.0e-7);

    ASSERT_EQ(one.steady.tip_shapes.size(), 1U);
    const TipShape& shape = one.steady.tip_shapes.front();
    const RodWeights weights =
        rod_weights(whole.input.reactor, whole.input.rod_banks,
                    whole.input.control_signals.rod_bank_position, one.steady.tip_shapes);
    const auto tip = std::ranges::find(weights.nodes, shape.node, &NodeRods::node);
    ASSERT_NE(tip, weights.nodes.end());
    const double fraction = 20.0 / 35.0;
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        const double in = fraction * shape.zones[0][g];
        const double out = (1.0 - fraction) * shape.unrodded[g];
        EXPECT_NEAR(in + out, 1.0, 1.0e-12); // the mean over the node
        EXPECT_NEAR(tip->zones[0].flux_weight[g], in, 1.0e-12);
        EXPECT_LT(tip->zones[0].flux_weight[g], fraction); // the absorber stands in less flux
    }

    const Problem parted = rod_core({.tip_cm = 60.0, .nodes_per_assembly = 2});
    EXPECT_NEAR(solved(parted).steady.k_eff, one.steady.k_eff, 1.0e-9);
}

std::vector<double> layers_of(double height_cm) {
    std::vector<double> border;
    for (int k = 0; k * height_cm <= 160.0; ++k) {
        border.push_back(k * height_cm);
    }
    return border;
}

// Among assemblies without a rod the leakage to the side jumps at the tip, which the quadratic of
// (5.4) does not follow: what it leaves falls with the height of the layers.
TEST(RodCusping, OneAssemblyInNineApproachesTheSplitNode) {
    const auto largest_miss = [](double height_cm, bool corrected) {
        double largest = 0.0;
        for (const double tip : {62.5, 65.0, 72.5, 75.0, 77.5}) {
            const auto of = [&](bool with, const std::vector<double>& split) {
                return eigenvalue({.tip_cm = tip,
                                   .corrected = with,
                                   .split_at_cm = split,
                                   .border_cm = layers_of(height_cm),
                                   .column = false});
            };
            largest = std::max(largest, std::abs(of(corrected, {}) - of(false, {tip})) / pcm);
        }
        return largest;
    };
    const double high = largest_miss(20.0, true);
    const double low = largest_miss(10.0, true);
    std::cout << std::format("largest miss, pcm: 20 cm {:.1f}, without {:.1f}; 10 cm {:.1f}, "
                             "without {:.1f}\n",
                             high, largest_miss(20.0, false), low, largest_miss(10.0, false));
    EXPECT_LT(high, 8.0);
    EXPECT_LT(low, 3.0);
    EXPECT_GT(largest_miss(20.0, false), 20.0);
}

// ----- In time -------------------------------------------------------------------------------

Transient transient_of(const Problem& problem) {
    const std::vector<NodeState>& states = problem.input.operating_state.node_states;
    const SteadyState steady =
        problem.input.solver_options.cusping_correction
            ? solved(problem).steady
            : solve_steady_state(
                  problem.input.reactor, evaluate_cross_sections(problem, states).nodes,
                  problem.input.solver_options, thermal_power_w, Parallelism::serial());
    return kinetics::solve_transient(problem, steady, states, std::nullopt, Parallelism::serial());
}

// A tip that stands inside a node leaves the steady state as it is.
TEST(RodCusping, AStandingTipKeepsTheSteadyState) {
    Problem problem = rod_core({.tip_cm = 60.0});
    options_of(problem).step_end_time_s = {100.0};
    options_of(problem).step_size_s = {1.0};
    const Transient transient = transient_of(problem);
    ASSERT_TRUE(transient.converged);
    for (const kinetics::TransientLevel& level : transient.history) {
        EXPECT_NEAR(level.power_w, thermal_power_w, 1.0e-8 * thermal_power_w) << level.time_s;
    }
}

// The bends of k over the position of the tip are those of the split node; without the correction
// every border of a node adds a cusp.
TEST(RodCusping, KBendsWithTheTipAsInTheSplitNode) {
    const auto bends = [](bool corrected, bool split) {
        std::vector<double> k;
        for (int i = 0; i <= 28; ++i) {
            const double tip = 35.0 + (2.5 * i);
            k.push_back(eigenvalue({.tip_cm = tip,
                                    .corrected = corrected,
                                    .split_at_cm = split ? std::vector{tip} : std::vector<double>{},
                                    .border_cm = layers_of(20.0)}));
        }
        std::vector<double> bend;
        for (std::size_t i = 1; i + 1 < k.size(); ++i) {
            bend.push_back((k[i + 1] - (2.0 * k[i]) + k[i - 1]) / pcm);
        }
        return bend;
    };
    const std::vector<double> reference = bends(false, true);
    const std::vector<double> without = bends(false, false);
    const std::vector<double> with = bends(true, false);
    double cusp = 0.0;
    for (std::size_t i = 0; i < reference.size(); ++i) {
        EXPECT_NEAR(with[i], reference[i], 1.0) << i;
        cusp = std::max(cusp, std::abs(without[i] - reference[i]));
    }
    EXPECT_GT(cusp, 500.0);
}

// A rod drawn from 65 to 70 cm among assemblies without one, against layers of 2.5 cm, where the
// tip crosses whole layers. The sideways leakage (TM §8.3, "What it leaves") keeps a third of the
// error on layers of 20 cm and a fifth on 10 cm, more than the tenth milestone 5 plan §3 5.6 asked.
TEST(RodCusping, AMovingTipApproachesThePowerOfThinLayers) {
    const auto drawn = [](double height_cm, bool corrected) {
        constexpr double from = 65.0;
        constexpr double to = 70.0;
        Problem problem = rod_core({.tip_cm = from,
                                    .corrected = corrected,
                                    .border_cm = layers_of(height_cm),
                                    .column = false});
        options_of(problem).step_end_time_s = {4.0};
        options_of(problem).step_size_s = {0.1};
        problem.input.control_signals.schedules.rod_banks = {
            KnobTable{.time_s = {0.0, 2.0}, .value = {from - 20.0, to - 20.0}}};
        const Transient transient = transient_of(problem);
        EXPECT_TRUE(transient.converged);
        return transient.history.back().power_w / thermal_power_w;
    };
    const double reference = drawn(2.5, false);
    EXPECT_GT(reference, 1.5); // the rod is felt
    EXPECT_NEAR(drawn(2.5, true), reference, 0.002);
    EXPECT_NEAR(drawn(20.0, true), reference, 0.02);
    EXPECT_GT(std::abs(drawn(20.0, false) - reference), 0.05);
    EXPECT_NEAR(drawn(10.0, true), reference, 0.01);
    EXPECT_GT(std::abs(drawn(10.0, false) - reference), 0.04);
}

} // namespace
} // namespace nts::verification
