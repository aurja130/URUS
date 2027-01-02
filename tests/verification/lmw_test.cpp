// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The LMW transient benchmark (Langenbuch, Maurer and Werner 1977). Data: B. Christensen,
// Risø-R-496 (1985), Appendix B.7 (pp. 142-144, Figs. B.6 and B.7). Solutions: B. R. Bandini, PhD
// thesis, Pennsylvania State University (1990): his nodal expansion solutions on layers of 20, 10
// and 5 cm (Tables 5.9 and 5.10), the reference in them, a CUBBOX solution on a fine mesh in space
// and time run by K. S. Smith, and Smith's static eigenvalue with four nodes per assembly (Table
// 4.14). The reflectors of the last solutions of both have layers of 10 cm, here as the fuel.
// Tolerances in milestone 3 plan §5.
//
// One quadrant of a core of 200 cm height with reflective symmetry planes through the centres of
// assemblies, so that the first assembly of each direction is half as wide. Rod group 1 leaves
// from 100 cm to the top of the fuel at 180 cm from 0 to 26.67 s; rod group 2 goes from 180 to 60
// cm from 7.5 to 47.5 s (Risø-R-496 prints "7.5 < t < 7.5"; its Fig. B.7 and Bandini give the end).
// The cusping of a node with a rod tip is not corrected in Bandini's solutions, nor in the runs
// beside them; layers of 2.5 cm make it small.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iostream>
#include <string_view>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "transient_fixture.hpp"

namespace nts::verification {
namespace {

// The regions 1 to 4 of the report are the compositions 0 to 3.
constexpr std::int64_t rodded_1 = 1;
constexpr std::int64_t reflector = 3;

constexpr std::size_t side = 6;
constexpr std::array<double, side> width_cm{10.0, 20.0, 20.0, 20.0, 20.0, 20.0};
// The fuel zone, rows in y and columns in x (Fig. B.6; the core is symmetric in x and y): 0 fuel of
// region 1, 2 fuel of region 3, 3 reflector, -1 outside.
constexpr std::array<std::array<std::int64_t, side>, side> loading{{{0, 0, 0, 0, 2, 3},
                                                                    {0, 0, 0, 0, 2, 3},
                                                                    {0, 0, 0, 0, 2, 3},
                                                                    {0, 0, 0, 2, 2, 3},
                                                                    {2, 2, 2, 2, 3, 3},
                                                                    {3, 3, 3, 3, 3, -1}}};
using Assembly = std::array<std::size_t, 2>;
constexpr std::array<Assembly, 2> group_1{{{3, 0}, {0, 3}}};
constexpr std::array<Assembly, 2> group_2{{{0, 0}, {2, 2}}};

Medium region(std::array<double, 2> diffusion, std::array<double, 2> absorption,
              std::array<double, 2> production, double down_scatter) {
    Medium medium;
    medium.d1 = diffusion[0];
    medium.d2 = diffusion[1];
    medium.sigma_a1 = absorption[0];
    medium.sigma_a2_at_zero = absorption[1];
    medium.sigma_a2_slope = 0.0;
    medium.sigma_s12 = down_scatter;
    medium.nu_sigma_f1 = production[0];
    medium.nu_sigma_f2 = production[1];
    medium.kappa_sigma_f1 = 1.0e-11 * production[0]; // ν is the same everywhere
    medium.kappa_sigma_f2 = 1.0e-11 * production[1];
    medium.inverse_velocity1 = 1.0 / 1.25e7;
    medium.inverse_velocity2 = 1.0 / 2.5e5;
    if (production[1] > 0.0) {
        medium.fraction = {0.000247, 0.0013845, 0.001222, 0.0026455, 0.000832, 0.000169, 0.0, 0.0};
        medium.decay = {0.0127, 0.0317, 0.115, 0.311, 1.40, 3.87, 0.0, 0.0};
    } else {
        medium.fraction = {};
        medium.decay = {};
    }
    return medium;
}

RodBank rod_bank(const char* name, const std::array<Assembly, 2>& assemblies) {
    RodBank bank;
    bank.name = name;
    bank.assembly_positions.assign(assemblies.begin(), assemblies.end());
    bank.step_length_cm = 1.0;
    bank.tip_elevation_at_step_zero_cm = 20.0; // the bottom of the fuel
    bank.maximum_step = 160.0;                 // the top of the fuel
    bank.zone_length_cm = {160.0};
    bank.rodded_composition = {{rodded_1, -1, -1, -1}};
    bank.flux_weighting_factor = {{1.0, 1.0}};
    return bank;
}

// Fuel layers of 20 cm / `axial`, steps of `step_s`.
Problem lmw(std::size_t axial, double step_s, std::size_t nodes_per_assembly = 1) {
    const std::vector<double> widths(width_cm.begin(), width_cm.end());
    std::array<BoundaryCondition, face_count> faces = all_faces(BoundaryKind::zero_flux);
    faces[static_cast<std::size_t>(Face::x_minus)] = test::boundary(BoundaryKind::reflective);
    faces[static_cast<std::size_t>(Face::y_minus)] = test::boundary(BoundaryKind::reflective);
    const std::size_t layers = 10 * axial;
    std::vector<std::size_t> excluded;
    excluded.reserve(layers);
    for (std::size_t k = 0; k < layers; ++k) {
        excluded.push_back((((k * side) + (side - 1)) * side) + (side - 1));
    }
    ReactorDescription reactor =
        test::make_reactor(widths, widths, test::uniform_widths(200.0, layers), faces,
                           test::boundary(BoundaryKind::zero_flux), excluded);
    for (std::size_t position = 0; position < reactor.position_count(); ++position) {
        std::int64_t& composition = reactor.composition_map[position];
        if (composition < 0) {
            continue;
        }
        const std::size_t i = position % side;
        const std::size_t j = (position / side) % side;
        const std::size_t layer = position / (side * side) / axial; // of 20 cm
        composition = loading[j][i];
        if (layer == 0 || layer == 9) {
            composition = reflector;
        }
        // The rods pass through the upper reflector. The figures of both sources give region 2
        // there. A later report (FEMFFUSION, 2022) gives reflector with absorber, with which this
        // engine's k falls by 16 pcm; that report quotes 0.99965 from PARCS for it, so that the
        // eigenvalue does not decide between them.
        const Assembly here{i, j};
        if (layer == 9 &&
            (std::ranges::contains(group_1, here) || std::ranges::contains(group_2, here))) {
            composition = rodded_1;
        }
    }
    Problem problem = make_problem(
        std::move(reactor),
        {region({1.423913, 0.356306}, {0.01040206, 0.08766217}, {0.006477691, 0.1127328},
                0.0175555),
         region({1.423913, 0.356306}, {0.01095206, 0.09146217}, {0.00647769, 0.1127328}, 0.0175555),
         region({1.425611, 0.350574}, {0.01099263, 0.09925634}, {0.007503284, 0.1378004},
                0.01717768),
         region({1.634227, 0.264002}, {0.002660573, 0.04936351}, {0.0, 0.0}, 0.02759693)});
    problem.input.reactor.nodes_per_assembly = nodes_per_assembly;
    problem.input.solver_options.kernel = KernelChoice::hybrid;
    problem.input.rod_banks = {rod_bank("1", group_1), rod_bank("2", group_2)};
    problem.input.control_signals.rod_bank_position = {80.0, 160.0};
    problem.input.control_signals.schedules.rod_banks = {
        KnobTable{.time_s = {0.0, 80.0 / 3.0}, .value = {80.0, 160.0}},
        KnobTable{.time_s = {0.0, 7.5, 47.5}, .value = {160.0, 160.0, 40.0}}};
    options_of(problem).step_end_time_s = {60.0};
    options_of(problem).step_size_s = {step_s};
    options_of(problem).step_residual_tolerance = 1.0e-9;
    options_of(problem).nodal_update_tolerance = TransientOptions{}.nodal_update_tolerance;
    options_of(problem).field_time_s = {5.0, 10.0, 20.0, 30.0, 40.0, 50.0};
    return problem;
}

using Powers = std::array<double, 7>;
constexpr Powers times_s{5.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
// QUANDRY in Risø-R-496, Table 5.17, W/cm³ over 150: the reference frozen first, printed only. It
// is a solution on layers of 20 cm (milestone 3 plan §5).
constexpr Powers quandry{167.1 / 150.0, 196.9 / 150.0, 250.3 / 150.0, 201.0 / 150.0,
                         119.0 / 150.0, 74.1 / 150.0,  56.9 / 150.0};
// Power over that at time 0.
constexpr Powers cubbox_fine{1.129, 1.347, 1.737, 1.399, 0.8260, 0.5100, 0.3907};
struct NodalSolution {
    std::size_t axial = 1; // layers per 20 cm
    Powers power{};
};
constexpr std::array<NodalSolution, 3> bandini{
    NodalSolution{.axial = 1, .power = {1.121, 1.316, 1.661, 1.322, 0.7864, 0.4904, 0.3767}},
    NodalSolution{.axial = 2, .power = {1.125, 1.336, 1.694, 1.356, 0.8014, 0.4983, 0.3826}},
    NodalSolution{.axial = 4, .power = {1.127, 1.339, 1.705, 1.366, 0.8059, 0.5008, 0.3844}}};

Powers powers(std::size_t axial, double step_s, bool corrected = false) {
    Problem problem = lmw(axial, step_s);
    problem.input.solver_options.cusping_correction = corrected;
    const Transient transient = run(problem, Parallelism(NTS_TEST_THREADS));
    EXPECT_TRUE(transient.converged);
    Powers result{};
    for (std::size_t n = 0; n < result.size(); ++n) {
        const auto level =
            std::ranges::find(transient.history, times_s[n], &kinetics::TransientLevel::time_s);
        if (level == transient.history.end()) {
            ADD_FAILURE() << "no level at " << times_s[n];
            continue;
        }
        result[n] = level->power_w / transient.history.front().power_w;
    }
    return result;
}

void print_difference(const Powers& actual, const Powers& expected, std::string_view name) {
    std::cout << "LMW " << name << ", difference in %:";
    for (std::size_t n = 0; n < actual.size(); ++n) {
        std::cout << std::format(" {:+.2f}", 100.0 * ((actual[n] / expected[n]) - 1.0));
    }
    std::cout << '\n';
}

void expect_powers(const Powers& actual, const Powers& expected, double tolerance,
                   std::string_view name) {
    print_difference(actual, expected, name);
    for (std::size_t n = 0; n < actual.size(); ++n) {
        EXPECT_NEAR(actual[n], expected[n], tolerance * expected[n])
            << name << " at " << times_s[n] << " s";
    }
}

} // namespace

TEST(LmwBenchmark, StaticEigenvalue) {
    const auto eigenvalue = [](std::size_t axial, std::size_t nodes_per_assembly) {
        const Problem problem = lmw(axial, 1.0, nodes_per_assembly);
        const CrossSectionField field =
            evaluate_cross_sections(problem, problem.input.operating_state.node_states);
        const SteadyState steady =
            solve_steady_state(problem.input.reactor, field.nodes, problem.input.solver_options,
                               thermal_power_w, Parallelism(NTS_TEST_THREADS));
        EXPECT_TRUE(steady.convergence.converged);
        std::cout << std::format("LMW static k = {:.6f}, residual {:.1e}\n", steady.k_eff,
                                 steady.convergence.residual);
        return steady.k_eff;
    };
    // Smith's solution with four nodes per assembly, and that of Risø-R-496 on 20 cm.
    EXPECT_NEAR(eigenvalue(2, 2), 0.99966, 1.0e-4);
    EXPECT_NEAR(eigenvalue(1, 1), 0.99954, 5.0e-4);
}

TEST(LmwBenchmark, PowerAgreesWithANodalSolutionOnTheSameLayers) {
    for (const NodalSolution& solution : bandini) {
        const Powers result = powers(solution.axial, 0.5);
        expect_powers(result, solution.power, 0.01,
                      std::format("on {} layers per 20 cm", solution.axial));
        if (solution.axial == 1) {
            print_difference(result, quandry, "on 1 layer per 20 cm against QUANDRY");
        }
    }
}

TEST(LmwBenchmark, PowerFollowsTheFineMeshReference) {
    const Powers result = powers(8, 0.5);
    expect_powers(result, cubbox_fine, 0.02, "against the fine mesh");
    print_difference(result, quandry, "converged, against QUANDRY");
    expect_powers(powers(16, 0.5), result, 0.005, "layers halved");
    expect_powers(powers(8, 0.25), result, 0.005, "steps halved");
}

// TM §8.3: with the correction layers of 20 cm give the power of layers of 2.5 cm.
TEST(LmwBenchmark, TheCuspingCorrectionGivesThePowerOfThinLayers) {
    const Powers thin = powers(8, 0.5);
    const auto largest = [&](std::size_t axial, bool corrected) {
        const Powers result = powers(axial, 0.5, corrected);
        print_difference(result, thin,
                         std::format("on {} layers per 20 cm, correction {}", axial, corrected));
        double miss = 0.0;
        for (std::size_t n = 0; n < thin.size(); ++n) {
            miss = std::max(miss, std::abs((result[n] / thin[n]) - 1.0));
        }
        return miss;
    };
    for (const std::size_t axial : {std::size_t{1}, std::size_t{2}}) {
        const double without = largest(axial, false);
        const double with = largest(axial, true);
        std::cout << std::format("largest miss {:.3e} without, {:.3e} with\n", without, with);
        EXPECT_LT(with, 0.1 * without) << axial;
    }
}

} // namespace nts::verification
