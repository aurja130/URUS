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
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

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

namespace nts::verification {
namespace {

using kinetics::Transient;
using Groups = std::array<double, delayed_group_count>;

constexpr double thermal_power_w = 1.0e6;
constexpr double start_boron_ppm = 1000.0;
constexpr double boron_high_ppm = 2000.0;
constexpr double step_tolerance = 1.0e-12; // plan §2.1, verification

// The constants of tools/references/infinite_medium_kinetics.py, with D (which it does not use).
struct Medium {
    double d1 = 1.4;
    double d2 = 0.4;
    double sigma_a1 = 0.0095;
    double sigma_s12 = 0.0170;
    double sigma_a2_at_zero = 0.0800;
    double sigma_a2_slope = 1.0e-5;
    double nu_sigma_f1 = 0.0070;
    double nu_sigma_f2 = 0.1100;
    double kappa_sigma_f1 = 9.0e-14;
    double kappa_sigma_f2 = 1.5e-12;
    double inverse_velocity1 = 5.5e-8;
    double inverse_velocity2 = 2.4e-6;
    Groups fraction{2.3e-4, 1.22e-3, 1.19e-3, 2.78e-3, 1.25e-3, 5.2e-4, 0.0, 0.0};
    Groups decay{0.01336, 0.03259, 0.1211, 0.3062, 0.8630, 2.899, 0.0, 0.0};
};

double value_of(Quantity quantity, const Medium& m, double boron, std::size_t component) {
    switch (quantity) {
    case Quantity::d1:
        return m.d1;
    case Quantity::d2:
        return m.d2;
    case Quantity::sigma_a1:
        return m.sigma_a1;
    case Quantity::sigma_a2:
        return m.sigma_a2_at_zero + (m.sigma_a2_slope * boron);
    case Quantity::sigma_s12:
        return m.sigma_s12;
    case Quantity::nu_sigma_f1:
        return m.nu_sigma_f1;
    case Quantity::nu_sigma_f2:
        return m.nu_sigma_f2;
    case Quantity::kappa_sigma_f1:
        return m.kappa_sigma_f1;
    case Quantity::kappa_sigma_f2:
        return m.kappa_sigma_f2;
    case Quantity::inv_v1:
        return m.inverse_velocity1;
    case Quantity::inv_v2:
        return m.inverse_velocity2;
    case Quantity::beta:
        return m.fraction[component];
    case Quantity::lambda:
        return m.decay[component];
    default:
        return 0.0;
    }
}

// A composition set of one composition on the boron axis [0, high], in which Σ_a2 is linear, so
// that the tables are exact.
CompositionSet make_set(const std::string& name, const Medium& medium) {
    const std::vector<double> points{0.0, boron_high_ppm};
    CompositionSet set;
    set.name = name;
    set.axes = {AxisPoints{.axis = StateAxis::boron, .points = points}};
    set.state_count = points.size();
    set.composition_names = {name};
    set.valid.assign(set.state_count, 1);
    for (const Quantity quantity :
         {Quantity::d1, Quantity::d2, Quantity::sigma_a1, Quantity::sigma_a2, Quantity::sigma_s12,
          Quantity::nu_sigma_f1, Quantity::nu_sigma_f2, Quantity::kappa_sigma_f1,
          Quantity::kappa_sigma_f2, Quantity::inv_v1, Quantity::inv_v2, Quantity::beta,
          Quantity::lambda}) {
        const bool delayed = quantity == Quantity::beta || quantity == Quantity::lambda;
        QuantityTable table;
        table.components = delayed ? delayed_group_count : 1;
        for (const double boron : points) {
            for (std::size_t c = 0; c < table.components; ++c) {
                table.value.push_back(value_of(quantity, medium, boron, c));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

Problem make_problem(ReactorDescription reactor, const std::vector<Medium>& media) {
    Problem problem;
    problem.input.operating_state.thermal_power_w = thermal_power_w;
    problem.input.operating_state.node_states.assign(reactor.node_count(),
                                                     NodeState{.doppler_temperature_k = 900.0,
                                                               .moderator_density_kg_m3 = 700.0,
                                                               .moderator_temperature_k = 580.0,
                                                               .boron_ppm = start_boron_ppm});
    problem.input.reactor = std::move(reactor);
    problem.input.solver_options = test::verification_options();
    for (std::size_t c = 0; c < media.size(); ++c) {
        problem.library.composition_sets.push_back(make_set(std::to_string(c), media[c]));
        problem.compositions.push_back(BoundComposition{.set = c, .composition = 0});
        problem.delayed_fraction_ratio.push_back(1.0);
    }
    TransientOptions options;
    options.step_residual_tolerance = step_tolerance;
    problem.input.transient = options;
    return problem;
}

std::array<BoundaryCondition, face_count> all_faces(BoundaryKind kind) {
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(test::boundary(kind));
    return faces;
}

Problem infinite_medium(const Medium& medium = {}) {
    return make_problem(
        test::make_reactor({4.0}, {4.0}, {4.0}, all_faces(BoundaryKind::reflective)), {medium});
}

TransientOptions& options_of(Problem& problem) {
    if (!problem.input.transient) {
        throw std::logic_error("the problem has no transient");
    }
    return *problem.input.transient;
}

Transient run(const Problem& problem, const Parallelism& parallelism = Parallelism::serial()) {
    const std::vector<NodeState>& states = problem.input.operating_state.node_states;
    const CrossSectionField field = evaluate_cross_sections(problem, states);
    const SteadyState steady =
        solve_steady_state(problem.input.reactor, field.nodes, problem.input.solver_options,
                           thermal_power_w, parallelism);
    if (!steady.convergence.converged) {
        throw std::runtime_error("the steady state did not converge");
    }
    return kinetics::solve_transient(problem, steady, states, std::nullopt, parallelism);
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

// Plan §5, null transient, on undivided and divided nodes, with step sizes that change.
TEST(Transient, NullTransientHoldsTheSteadyState) {
    for (const std::size_t m : {1U, 2U}) {
        SCOPED_TRACE(m);
        Problem problem = small_core();
        problem.input.reactor.nodes_per_assembly = m;
        options_of(problem).step_end_time_s = {0.5, 100.0};
        options_of(problem).step_size_s = {1.0e-3, 0.199};
        options_of(problem).field_time_s = {100.0};
        const Transient transient = run(problem);
        ASSERT_TRUE(transient.converged);
        ASSERT_GE(transient.history.size(), 1000U);
        for (const kinetics::TransientLevel& level : transient.history) {
            ASSERT_NEAR(level.power_w, thermal_power_w, 1.0e-8 * thermal_power_w) << level.time_s;
        }
        EXPECT_EQ(transient.non_positive_flux_steps, 0);
    }
}

TEST(Transient, ThreadCountChangesNothing) {
    Problem problem = moving_core();
    problem.input.reactor.nodes_per_assembly = 4;
    options_of(problem).field_time_s = {0.3, 2.0};
    const Transient serial = run(problem);
    ASSERT_TRUE(serial.converged);
    for (const std::size_t threads : {2U, 4U, 8U}) {
        SCOPED_TRACE(threads);
        expect_identical(serial, run(problem, Parallelism(threads)));
    }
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
