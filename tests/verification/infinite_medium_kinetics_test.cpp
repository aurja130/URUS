// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification of the transient without feedback (TM §11.1–§11.5; milestone 3 plan §5). The
// reference is infinite_medium_kinetics_reference.csv, written by
// tools/references/infinite_medium_kinetics.py, whose constants this file repeats.
//
// InfiniteMediumTransient (physics): a uniform reflective node under boron ramps and jumps, the
// power against a stiff integration: orders of convergence, the gain of the exponential transform,
// the null transient and one very long step. PrecursorWeightsVerification: the weights of TM
// Eq. (11.5) against their integrals. Transient: properties of the solve on a small heterogeneous
// core with a rod bank: the null transient, divided nodes, empty delayed groups, the delayed-
// fraction ratio, thread count, field times, clamps, and a step that is not accepted.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/time_integration.hpp"
#include "nts/kinetics/transient.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "transient_fixture.hpp"

namespace nts::verification {
namespace {

Problem infinite_medium(const Medium& medium = {}) {
    return make_problem(
        test::make_reactor({4.0}, {4.0}, {4.0}, all_faces(BoundaryKind::reflective)), {medium});
}

using Row = std::map<std::string, std::string>;

std::vector<Row> reference_rows(const std::string& table) {
    std::ifstream file(NTS_INFINITE_MEDIUM_KINETICS_REFERENCE);
    std::string line;
    std::getline(file, line);
    const auto split = [](const std::string& text) {
        std::vector<std::string> cells;
        std::istringstream stream(text);
        for (std::string cell; std::getline(stream, cell, ',');) {
            cells.push_back(cell);
        }
        return cells;
    };
    const std::vector<std::string> columns = split(line);
    std::vector<Row> rows;
    while (std::getline(file, line)) {
        const std::vector<std::string> cells = split(line);
        Row row;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            row[columns[c]] = cells[c];
        }
        if (row["table"] == table) {
            rows.push_back(std::move(row));
        }
    }
    if (rows.empty()) {
        throw std::runtime_error("the reference has no rows of table " + table);
    }
    return rows;
}

struct Case {
    double change_ppm = 0.0;
    double ramp_s = 0.0;
    double end_s = 0.0;
    double power_ratio = 0.0;
};

Case reference_case(const std::string& name) {
    for (const Row& row : reference_rows("transient")) {
        if (row.at("case") == name) {
            return {.change_ppm = std::stod(row.at("boron_change_ppm")),
                    .ramp_s = std::stod(row.at("ramp_s")),
                    .end_s = std::stod(row.at("end_s")),
                    .power_ratio = std::stod(row.at("power_ratio"))};
        }
    }
    throw std::runtime_error("no reference case " + name);
}

// The relative error of the final power of `reference` in `steps` steps of about equal size.
double final_error(const Case& reference, double theta, bool transform, int steps) {
    Problem problem = infinite_medium();
    TransientOptions& options = options_of(problem);
    options.theta = theta;
    options.exponential_transform = transform;
    options.step_end_time_s = {reference.end_s};
    options.step_size_s = {reference.end_s / static_cast<double>(steps)};
    problem.input.control_signals.schedules.boron_change_ppm =
        KnobTable{.time_s = {0.0, reference.ramp_s}, .value = {0.0, reference.change_ppm}};
    const Transient transient = run(problem);
    if (!transient.converged) {
        throw std::runtime_error("the transient did not converge");
    }
    return std::abs((transient.history.back().power_w / thermal_power_w / reference.power_ratio) -
                    1.0);
}

double order(double coarse, double fine) {
    return std::log2(coarse / fine);
}

} // namespace

// Plan §5, infinite-medium ramps: second order with θ = ½, with and without the transform.
TEST(InfiniteMediumTransient, RampsConvergeAtSecondOrder) {
    for (const std::string name : {"ramp_slow", "ramp_prompt"}) {
        const Case reference = reference_case(name);
        for (const bool transform : {false, true}) {
            SCOPED_TRACE(name + (transform ? ", transform" : ""));
            const double e160 = final_error(reference, 0.5, transform, 160);
            const double e320 = final_error(reference, 0.5, transform, 320);
            const double e640 = final_error(reference, 0.5, transform, 640);
            EXPECT_NEAR(order(e160, e320), 2.0, 0.15);
            EXPECT_NEAR(order(e320, e640), 2.0, 0.15);
        }
    }
}

TEST(InfiniteMediumTransient, ImplicitStepsConvergeAtFirstOrderAbovePromptCritical) {
    const Case reference = reference_case("ramp_prompt");
    EXPECT_NEAR(order(final_error(reference, 1.0, false, 320), //
                      final_error(reference, 1.0, false, 640)),
                1.0, 0.1);
}

TEST(InfiniteMediumTransient, TheTransformGainsAccuracyAbovePromptCritical) {
    const Case reference = reference_case("ramp_prompt");
    EXPECT_LT(4.0 * final_error(reference, 0.5, true, 320),
              final_error(reference, 0.5, false, 320));
}

// Plan §5, a step with a jump: at least first order while the steps do not resolve the prompt
// response (TM §11.4). θ = 1 with the transform tends to first order more slowly (0.79 here, 0.95
// from 1,280 to 5,120 steps), so only its error is judged.
TEST(InfiniteMediumTransient, JumpsConverge) {
    for (const std::string name : {"jump_up", "jump_down"}) {
        const Case reference = reference_case(name);
        for (const double theta : {0.5, 1.0}) {
            for (const bool transform : {false, true}) {
                SCOPED_TRACE(std::format("{}, theta {}, transform {}", name, theta, transform));
                const double e160 = final_error(reference, theta, transform, 160);
                const double e640 = final_error(reference, theta, transform, 640);
                EXPECT_LE(e640, 1.0e-3);
                if (theta == 0.5 || !transform) {
                    EXPECT_GE(0.5 * order(e160, e640), 0.9);
                }
            }
        }
    }
}

// Plan §5, limits of a step: over a step far longer than every precursor's life the transient
// equations become the steady ones (TM §11.4). The source is then about 1e5 times smaller than the
// terms that cancel in the balance, so round-off keeps the relative residual above some 1e-11.
TEST(InfiniteMediumTransient, OneVeryLongStepKeepsTheSteadyState) {
    Problem problem = infinite_medium();
    options_of(problem).theta = 1.0;
    options_of(problem).step_residual_tolerance = 1.0e-10;
    options_of(problem).step_end_time_s = {1.0e5};
    options_of(problem).step_size_s = {1.0e5};
    const Transient transient = run(problem);
    ASSERT_TRUE(transient.converged);
    ASSERT_EQ(transient.history.size(), 2U);
    EXPECT_GT(transient.history.back().linear_iterations, 0); // the start is not simply kept
    EXPECT_NEAR(transient.history.back().power_w, thermal_power_w, 1.0e-7 * thermal_power_w);
}

TEST(PrecursorWeightsVerification, EqualTheirIntegrals) {
    for (const Row& row : reference_rows("weights")) {
        const double x = std::stod(row.at("x"));
        const double ratio = std::stod(row.at("ratio"));
        SCOPED_TRACE(row.at("x") + ", ratio " + row.at("ratio"));
        const kinetics::PrecursorWeights weights = kinetics::precursor_weights(x, ratio);
        const std::array<std::pair<double, std::string>, 3> pairs{
            std::pair{weights.before_previous, "before_previous"},
            std::pair{weights.previous, "previous"}, std::pair{weights.current, "current"}};
        for (const auto& [value, column] : pairs) {
            const double expected = std::stod(row.at(column));
            EXPECT_NEAR(value, expected, 1.0e-11 * std::abs(expected)) << column;
        }
    }
}

namespace {

// Two fuels and a reflector on a non-uniform 3 x 2 x 4 mesh with an excluded corner column and one
// rod bank, whose rodded composition is the first fuel with more absorption.
Problem small_core(double fraction_scale = 1.0) {
    const Medium first;
    Medium second;
    second.sigma_a2_at_zero = 0.075;
    second.fraction = {2.0e-4, 1.1e-3, 1.0e-3, 2.5e-3, 1.1e-3, 4.0e-4, 0.0, 0.0};
    Medium reflector;
    reflector.sigma_a1 = 0.002;
    reflector.sigma_s12 = 0.03;
    reflector.sigma_a2_at_zero = 0.02;
    reflector.nu_sigma_f1 = reflector.nu_sigma_f2 = 0.0;
    reflector.kappa_sigma_f1 = reflector.kappa_sigma_f2 = 0.0;
    reflector.fraction = {};
    reflector.decay = {};
    Medium rodded;
    rodded.sigma_a1 = 0.0115;
    rodded.sigma_a2_at_zero = 0.105;
    ReactorDescription reactor = test::make_reactor(
        {20.0, 15.0, 20.0}, {20.0, 18.0}, {20.0, 25.0, 25.0, 20.0}, all_faces(BoundaryKind::vacuum),
        test::boundary(BoundaryKind::vacuum), {5, 11, 17, 23});
    for (std::size_t position = 0; position < reactor.position_count(); ++position) {
        std::int64_t& composition = reactor.composition_map[position];
        if (composition >= 0) {
            const std::size_t i = position % 3;
            composition = i == 2 ? 2 : static_cast<std::int64_t>(i);
        }
    }
    std::vector<Medium> media{first, second, reflector, rodded};
    for (Medium& medium : media) {
        for (double& fraction : medium.fraction) {
            fraction *= fraction_scale;
        }
    }
    Problem problem = make_problem(std::move(reactor), media);
    RodBank bank;
    bank.name = "A";
    bank.assembly_positions = {{0, 0}};
    bank.step_length_cm = 1.0;
    bank.tip_elevation_at_step_zero_cm = 0.0;
    bank.maximum_step = 90.0;
    bank.zone_length_cm = {90.0};
    bank.rodded_composition = {{3, -1, -1, -1}};
    bank.flux_weighting_factor = {{1.0, 1.0}};
    problem.input.rod_banks = {bank};
    problem.input.control_signals.rod_bank_position = {45.0};
    return problem;
}

// A withdrawal of the bank with a boron jump during it.
Problem moving_core(double fraction_scale = 1.0) {
    Problem problem = small_core(fraction_scale);
    options_of(problem).step_end_time_s = {0.5, 2.0};
    options_of(problem).step_size_s = {0.05, 0.25};
    problem.input.control_signals.schedules = KnobSchedules{
        .rod_banks = {KnobTable{.time_s = {0.0, 1.0}, .value = {45.0, 55.0}}},
        .boron_change_ppm = KnobTable{.time_s = {0.0, 0.7, 0.7}, .value = {0.0, 0.0, 60.0}}};
    return problem;
}

void expect_identical(const Transient& a, const Transient& b) {
    ASSERT_EQ(a.history.size(), b.history.size());
    for (std::size_t n = 0; n < a.history.size(); ++n) {
        EXPECT_EQ(a.history[n].power_w, b.history[n].power_w) << n;
        EXPECT_EQ(a.history[n].residual, b.history[n].residual) << n;
        EXPECT_EQ(a.history[n].linear_iterations, b.history[n].linear_iterations) << n;
    }
    ASSERT_EQ(a.fields.size(), b.fields.size());
    for (std::size_t m = 0; m < a.fields.size(); ++m) {
        EXPECT_EQ(a.fields[m].flux, b.fields[m].flux);
        EXPECT_EQ(a.fields[m].power_w, b.fields[m].power_w);
    }
}

} // namespace

// Plan §5, null transient, with every kernel, on undivided and divided nodes, with step sizes that
// change and nodal updates in every step.
TEST(Transient, NullTransientHoldsTheSteadyState) {
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::nem,
                                      KernelChoice::anm, KernelChoice::hybrid}) {
        for (const std::size_t m : {1U, 2U}) {
            SCOPED_TRACE(std::format("{}, m = {}", kernel_choice_name(kernel), m));
            Problem problem = small_core();
            problem.input.solver_options.kernel = kernel;
            problem.input.reactor.nodes_per_assembly = m;
            options_of(problem).step_end_time_s = {0.5, 100.0};
            options_of(problem).step_size_s = {1.0e-3, 0.199};
            options_of(problem).nodal_update_threshold = 0.0;
            const Transient transient = run(problem);
            ASSERT_TRUE(transient.converged);
            ASSERT_GE(transient.history.size(), 1000U);
            for (const kinetics::TransientLevel& level : transient.history) {
                ASSERT_NEAR(level.power_w, thermal_power_w, 1.0e-8 * thermal_power_w)
                    << level.time_s;
            }
            EXPECT_EQ(transient.non_positive_flux_steps, 0);
            EXPECT_EQ(transient.history.back().nodal_updates > 0,
                      kernel != KernelChoice::finite_difference);
        }
    }
}

TEST(Transient, ThreadCountChangesNothing) {
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::hybrid}) {
        Problem problem = moving_core();
        problem.input.solver_options.kernel = kernel;
        problem.input.reactor.nodes_per_assembly = 4;
        // Seven steps, with the rods moving, the jump at 0.7 s and the restart after it. Bit for
        // bit at any tolerance; few steps and the default one keep the sanitizer runs short.
        options_of(problem).step_end_time_s = {0.5, 1.0};
        options_of(problem).step_size_s = {0.125, 0.25};
        options_of(problem).field_time_s = {0.5, 1.0};
        options_of(problem).nodal_update_tolerance = TransientOptions{}.nodal_update_tolerance;
        const Transient serial = run(problem);
        ASSERT_TRUE(serial.converged);
        for (const std::size_t threads : {2U, 4U, 8U}) {
            SCOPED_TRACE(std::format("{}, {} threads", kernel_choice_name(kernel), threads));
            expect_identical(serial, run(problem, Parallelism(threads)));
        }
    }
}

// TM §11.7: at the default tolerance the coupling corrections have settled in every step, also
// after a jump and when later steps do not update them. One update alone leaves the power up to
// 2.2 % off here.
// The limit, ten times the tolerance, was set before the result (2026-12-27).
TEST(Transient, NodalUpdatesSettleAtTheDefaultTolerance) {
    const auto history = [](double tolerance) {
        Problem problem = moving_core();
        problem.input.solver_options.kernel = KernelChoice::hybrid;
        options_of(problem).nodal_update_tolerance = tolerance;
        const Transient transient = run(problem);
        EXPECT_TRUE(transient.converged);
        EXPECT_LE(transient.largest_nodal_power_change, tolerance);
        EXPECT_GT(transient.largest_nodal_power_change, 0.0);
        return transient.history;
    };
    const std::vector<kinetics::TransientLevel> settled = history(1.0e-10);
    const std::vector<kinetics::TransientLevel> usual =
        history(TransientOptions{}.nodal_update_tolerance);
    ASSERT_EQ(usual.size(), settled.size());
    for (std::size_t n = 0; n < usual.size(); ++n) {
        EXPECT_NEAR(usual[n].power_w, settled[n].power_w, 1.0e-4 * settled[n].power_w) << n;
    }
}

TEST(Transient, AStepWhosePowersDoNotSettleEndsIt) {
    Problem problem = moving_core();
    problem.input.solver_options.kernel = KernelChoice::hybrid;
    options_of(problem).nodal_update_limit = 5;
    const Transient transient = run(problem);
    EXPECT_FALSE(transient.converged);
    EXPECT_EQ(static_cast<std::size_t>(transient.failed_step), transient.history.size());
}

// TM §11.4: an output time just before the end of a step cuts off a step of almost no length. At
// the default tolerance its linear system holds as it is given, and the balance handed to the next
// step must be that of the flux: (11.8) alone would hand on the solver's error divided by the step.
// The limit was set after the result (2026-12-27): 1.8 % before the correction, below 0.1 % after.
// A nodal kernel with updates in every step takes the same balance into its transverse leakage.
TEST(Transient, AnOutputTimeNextToAStepLeavesNoTrace) {
    const auto powers_from_1_s = [](KernelChoice kernel, double gap_s) {
        Problem problem = moving_core();
        problem.input.solver_options.kernel = kernel;
        options_of(problem).step_end_time_s = {2.0};
        options_of(problem).step_size_s = {0.05};
        options_of(problem).step_residual_tolerance = TransientOptions{}.step_residual_tolerance;
        options_of(problem).nodal_update_threshold = 0.0;
        if (gap_s > 0.0) {
            options_of(problem).field_time_s = {1.0 - gap_s};
        }
        const Transient transient = run(problem);
        EXPECT_TRUE(transient.converged);
        std::vector<double> powers;
        for (const kinetics::TransientLevel& level : transient.history) {
            if (level.time_s >= 1.0) {
                powers.push_back(level.power_w);
            }
        }
        return powers;
    };
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::hybrid}) {
        const std::vector<double> expected = powers_from_1_s(kernel, 0.0);
        for (const double gap_s : {1.0e-9, 1.0e-7}) {
            SCOPED_TRACE(std::format("{}, {} s", kernel_choice_name(kernel), gap_s));
            const std::vector<double> actual = powers_from_1_s(kernel, gap_s);
            ASSERT_EQ(actual.size(), expected.size());
            for (std::size_t n = 0; n < actual.size(); ++n) {
                EXPECT_NEAR(actual[n], expected[n], 1.0e-3 * expected[n]) << n;
            }
        }
    }
}

// TM §11.3: a step much longer than the one before takes the fission source linear. After a sharp
// kink the parabola through the short step before it would miss the final power by 1.1 %.
// The limit was set after the result (2026-12-27), 0.26 %.
TEST(Transient, TheSourceIsLinearAfterAMuchShorterStep) {
    const auto final_power = [](double step_s, bool short_step) {
        Problem problem = small_core();
        options_of(problem).step_end_time_s = {1.0, 2.0};
        options_of(problem).step_size_s = {step_s, step_s};
        if (short_step) {
            options_of(problem).field_time_s = {1.0 - 1.0e-5};
        }
        problem.input.control_signals.schedules.boron_change_ppm =
            KnobTable{.time_s = {0.0, 0.9, 1.0, 1.1}, .value = {0.0, 0.0, -60.0, 0.0}};
        const Transient transient = run(problem);
        EXPECT_TRUE(transient.converged);
        return transient.history.back().power_w;
    };
    const double reference = final_power(0.0005, false);
    EXPECT_NEAR(final_power(0.05, true), reference, 5.0e-3 * reference);
}

// Milestone 3 plan §1.1, P7: six groups in eight places; where the empty two stand does not matter.
TEST(Transient, EmptyDelayedGroupsChangeNothing) {
    const Medium last;
    Medium first;
    first.fraction = {0.0, 0.0, 2.3e-4, 1.22e-3, 1.19e-3, 2.78e-3, 1.25e-3, 5.2e-4};
    first.decay = {0.0, 0.0, 0.01336, 0.03259, 0.1211, 0.3062, 0.8630, 2.899};
    std::vector<Transient> transients;
    for (const Medium& medium : {last, first}) {
        Problem problem = infinite_medium(medium);
        options_of(problem).step_end_time_s = {1.0};
        options_of(problem).step_size_s = {0.05};
        problem.input.control_signals.schedules.boron_change_ppm =
            KnobTable{.time_s = {0.0, 0.5}, .value = {0.0, -20.0}};
        transients.push_back(run(problem));
    }
    EXPECT_GT(transients[0].history.back().power_w, 1.1 * thermal_power_w);
    expect_identical(transients[0], transients[1]);
}

// TM §9.3: a ratio r acts as a library whose β_k are r times as large.
TEST(Transient, TheDelayedFractionRatioScalesTheFractions) {
    Medium scaled;
    for (double& fraction : scaled.fraction) {
        fraction *= 0.5;
    }
    Problem with_ratio = infinite_medium();
    with_ratio.delayed_fraction_ratio = {0.5};
    std::vector<Transient> transients;
    for (Problem problem : {with_ratio, infinite_medium(scaled), infinite_medium()}) {
        options_of(problem).step_end_time_s = {1.0};
        options_of(problem).step_size_s = {0.05};
        problem.input.control_signals.schedules.boron_change_ppm =
            KnobTable{.time_s = {0.0, 0.5}, .value = {0.0, -10.0}};
        transients.push_back(run(problem));
    }
    expect_identical(transients[0], transients[1]);
    EXPECT_GT(transients[0].history.back().power_w, 1.05 * transients[2].history.back().power_w);
}

// The same in partly rodded nodes, which mix the data of two compositions.
TEST(Transient, TheDelayedFractionRatioScalesTheFractionsOfRoddedNodes) {
    Problem with_ratio = moving_core();
    with_ratio.delayed_fraction_ratio.assign(4, 0.5);
    const Transient scaled = run(moving_core(0.5));
    ASSERT_TRUE(scaled.converged);
    expect_identical(run(with_ratio), scaled);
    EXPECT_GT(std::abs((run(moving_core()).history[5].power_w / scaled.history[5].power_w) - 1.0),
              1.0e-3);
}

// While nothing moves the state stays that of the start, so a jump, of the rods and the boron,
// gives the same powers whenever it happens: θ, α and the source of the restart are those of the
// start, which InfiniteMediumTransient.JumpsConverge compares with the reference.
TEST(Transient, AJumpDuringTheTransientActsAsOneAtItsStart) {
    std::vector<Transient> transients;
    for (const double at_s : {0.0, 0.5}) {
        Problem problem = small_core();
        options_of(problem).step_end_time_s = {at_s + 0.5};
        options_of(problem).step_size_s = {0.05};
        problem.input.control_signals.schedules = KnobSchedules{
            .rod_banks = {KnobTable{.time_s = {0.0, at_s, at_s}, .value = {45.0, 45.0, 52.0}}},
            .boron_change_ppm = KnobTable{.time_s = {0.0, at_s, at_s}, .value = {0.0, 0.0, 10.0}}};
        if (at_s == 0.0) { // the first of three equal times would be one too many
            problem.input.control_signals.schedules.rod_banks = {
                KnobTable{.time_s = {0.0, 0.0}, .value = {45.0, 52.0}}};
            problem.input.control_signals.schedules.boron_change_ppm =
                KnobTable{.time_s = {0.0, 0.0}, .value = {0.0, 10.0}};
        }
        transients.push_back(run(problem));
        ASSERT_TRUE(transients.back().converged);
    }
    const auto& early = transients[0].history;
    const auto& late = transients[1].history;
    ASSERT_EQ(early.size(), 11U);
    ASSERT_EQ(late.size(), 21U);
    EXPECT_GT(std::abs((early[1].power_w / thermal_power_w) - 1.0), 0.05);
    for (std::size_t n = 0; n < early.size(); ++n) {
        EXPECT_NEAR(late[n + 10].power_w, early[n].power_w, 1.0e-8 * early[n].power_w) << n;
    }
}

// TM §11.2, problem input contract §8.1: the transform is off on a step whose size differs from
// the last by more than the limit, and only there.
TEST(Transient, TheTransformIsOffWhereTheStepSizeJumps) {
    std::vector<std::vector<kinetics::TransientLevel>> histories;
    for (const auto& [transform, limit] : {std::pair{true, 2.0}, {true, 10.0}, {false, 2.0}}) {
        Problem problem = infinite_medium();
        options_of(problem).step_end_time_s = {0.5, 1.0};
        options_of(problem).step_size_s = {0.02, 0.1}; // a ratio of 5 at step 26
        options_of(problem).exponential_transform = transform;
        options_of(problem).transform_step_ratio_limit = limit;
        problem.input.control_signals.schedules.boron_change_ppm =
            KnobTable{.time_s = {0.0, 1.0}, .value = {0.0, -20.0}};
        const Transient transient = run(problem);
        ASSERT_TRUE(transient.converged);
        histories.push_back(transient.history);
    }
    const auto same = [&](std::size_t a, std::size_t b, std::size_t n) {
        return histories[a][n].power_w == histories[b][n].power_w;
    };
    ASSERT_EQ(histories[0].size(), 31U);
    EXPECT_TRUE(same(0, 1, 25));
    EXPECT_FALSE(same(0, 1, 26));
    EXPECT_FALSE(same(0, 2, 2));
}

TEST(Transient, RecordsKnobsAndTakesTheStepAfterAJumpImplicitly) {
    const Transient transient = run(moving_core());
    ASSERT_TRUE(transient.converged);
    const std::vector<kinetics::TransientLevel>& history = transient.history;
    // 0.05 s to 0.5; then 0.7, 1.0 (two steps of 0.15) and 2.0 (four of 0.25).
    ASSERT_EQ(history.size(), 1U + 10U + 1U + 2U + 4U);
    EXPECT_EQ(history.front().theta, 0.0);
    EXPECT_EQ(history.front().step_s, 0.0);
    EXPECT_NEAR(history.front().power_w, thermal_power_w, 1.0e-9 * thermal_power_w);
    const kinetics::TransientLevel& jump = history[11];
    EXPECT_EQ(jump.time_s, 0.7);
    EXPECT_EQ(jump.boron_change_ppm, 0.0);
    EXPECT_EQ(jump.theta, 0.5);
    EXPECT_EQ(history[12].theta, 1.0);
    EXPECT_EQ(history[12].boron_change_ppm, 60.0);
    EXPECT_EQ(history[13].theta, 0.5);
    EXPECT_NEAR(jump.rod_bank_position.at(0), 52.0, 1.0e-12);
    EXPECT_EQ(history.back().rod_bank_position.at(0), 55.0);
    EXPECT_LT(history[12].power_w, jump.power_w); // the boron goes in
    for (std::size_t n = 1; n < history.size(); ++n) {
        EXPECT_LE(history[n].residual, step_tolerance) << n;
        EXPECT_GT(history[n].step_s, 0.0) << n;
    }
}

// The fields of a level belong to the history's power and do not disturb the solve.
TEST(Transient, FieldsAreThoseOfTheirTime) {
    Problem problem = moving_core();
    problem.input.reactor.nodes_per_assembly = 2;
    options_of(problem).field_time_s = {0.7, 2.0};
    const Transient transient = run(problem);
    ASSERT_TRUE(transient.converged);
    ASSERT_EQ(transient.fields.size(), 2U);
    for (const kinetics::TransientFields& fields : transient.fields) {
        const auto level =
            std::ranges::find(transient.history, fields.time_s, &kinetics::TransientLevel::time_s);
        ASSERT_NE(level, transient.history.end());
        const std::size_t nodes = problem.input.reactor.node_count();
        ASSERT_EQ(fields.power_w.size(), nodes);
        ASSERT_EQ(fields.flux.size(), nodes * energy_group_count);
        double total = 0.0;
        for (const double power : fields.power_w) {
            total += power;
        }
        EXPECT_NEAR(total, level->power_w, 1.0e-12 * total);
    }
}

TEST(Transient, CountsTheNodesOutsideTheirTables) {
    Problem problem = infinite_medium();
    options_of(problem).step_end_time_s = {1.0};
    options_of(problem).step_size_s = {0.25};
    // 1000 + 1500 ppm at the end, above the axis from 2000 ppm on.
    problem.input.control_signals.schedules.boron_change_ppm =
        KnobTable{.time_s = {0.0, 1.0}, .value = {0.0, 1500.0}};
    const Transient transient = run(problem);
    ASSERT_TRUE(transient.converged);
    std::vector<std::int64_t> clamped;
    clamped.reserve(transient.history.size());
    for (const kinetics::TransientLevel& level : transient.history) {
        clamped.push_back(level.clamped_nodes);
    }
    EXPECT_EQ(clamped, (std::vector<std::int64_t>{0, 0, 0, 1, 1}));
}

TEST(Transient, AStepThatDoesNotConvergeEndsItWithTheStepsBefore) {
    Problem problem = moving_core();
    problem.input.control_signals.schedules.rod_banks = {
        KnobTable{.time_s = {0.0, 0.5, 1.0}, .value = {45.0, 45.0, 55.0}}};
    problem.input.control_signals.schedules.boron_change_ppm.reset();
    // Nothing moves until 0.5 s: with a loose tolerance the start holds without any iteration, and
    // the first step that needs more than one fails.
    options_of(problem).step_iteration_limit = 1;
    options_of(problem).step_residual_tolerance = 1.0e-9;
    const Transient transient = run(problem);
    EXPECT_FALSE(transient.converged);
    EXPECT_EQ(static_cast<std::size_t>(transient.failed_step), transient.history.size());
    EXPECT_GT(transient.failed_time_s, transient.history.back().time_s);
    EXPECT_EQ(transient.failed_step, 11);
    EXPECT_EQ(transient.failed_time_s, 0.75);
}

} // namespace nts::verification
