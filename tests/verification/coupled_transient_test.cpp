// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Coupled transients (milestone 3 plan §5; TM §18.3, §18.5) on the verification core and the second
// core: the null transient, the order of the step, the energy of every step, the PARCS sequence,
// a step taken again, the thread count, a scram with decay heat and steps that fail; the same with
// a primary loop around the core (milestone 4 plan §5).

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/coupled_step.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/power_held.hpp"
#include "nts/couple/primary_loop.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/pressurized_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/xs/poisons.hpp"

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
#include <iostream>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

namespace nts::verification {
namespace {

constexpr std::size_t worker_threads = 4;

// Stops the test with a message; gtest reports the exception as a failure of the running test.
[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

// Single-quotes a shell word, as urus_test.cpp does.
std::string shell_quote(const std::string& text) {
    std::string quoted{"'"};
    for (const char c : text) {
        if (c == '\'') {
            quoted += R"('\'')";
        } else {
            quoted += c;
        }
    }
    quoted += "'";
    return quoted;
}

std::string describe(const Diagnostics& diagnostics) {
    std::string text;
    for (const Diagnostic& diagnostic : diagnostics) {
        text += std::format("{}: {}\n", diagnostic.entry, diagnostic.message);
    }
    return text;
}

Problem load_or_fail(const std::filesystem::path& file) {
    std::expected<Problem, Diagnostics> loaded = load_problem(file);
    if (!loaded.has_value()) {
        fail(describe(loaded.error()));
    }
    return std::move(*loaded);
}

// Runs the case writer for `case_name` with `options` into `dir`; its output goes to a log beside
// the case directory, which the failure names.
void write_case(std::string_view case_name, std::string_view options,
                const std::filesystem::path& dir) {
    std::filesystem::create_directories(dir);
    const std::filesystem::path log(dir.string() + ".log");
    const std::string command =
        std::format("cd {} && {} -m tools.inputs.second_core {} {} --library {} {} > {} 2>&1",
                    shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE), case_name,
                    shell_quote(dir.string()), shell_quote(NTS_SECOND_CORE_LIBRARY), options,
                    shell_quote(log.string()));
    // NOLINTNEXTLINE(bugprone-command-processor)
    if (std::system(command.c_str()) != 0) {
        fail("the case writer failed, see " + log.string());
    }
}

// Three decay-heat groups of invented size and speed. The fractions differ between the compositions
// of a set, so that it shows which composition a node takes them from.
constexpr std::array<double, 3> decay_fraction{0.03, 0.02, 0.01};
constexpr std::array<double, 3> decay_constant{0.5, 1.0e-2, 1.0e-6}; // s^-1

double fraction_of(std::size_t group, std::size_t composition) {
    return decay_fraction.at(group) * (1.0 + (0.2 * static_cast<double>(composition)));
}

void add_decay_heat(NodalLibrary& library) {
    library.decay_heat =
        DecayHeatGroups{.decay_constant = {decay_constant.begin(), decay_constant.end()},
                        .amplitude = std::vector<double>(3, 1.0),
                        .nuclide = std::vector<std::string>(3, "invented"),
                        .source = "invented"};
    for (CompositionSet& set : library.composition_sets) {
        QuantityTable table;
        table.extra = {decay_fraction.size()};
        table.components = decay_fraction.size();
        for (std::size_t entry = 0; entry < set.valid.size(); ++entry) {
            for (std::size_t group = 0; group < decay_fraction.size(); ++group) {
                table.value.push_back(fraction_of(group, entry / set.state_count));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(Quantity::decay_heat_fraction)] = table;
    }
}

// A problem with its coupled steady state.
struct Case {
    Problem problem;
    couple::CoreLayout layout;
    couple::CoupledSteadyState steady;
    std::optional<plant::SteadyLoop> loop; // with a plant
};

TransientOptions& options_of(Problem& problem) {
    if (!problem.input.transient) {
        fail("the problem has no transient");
    }
    return *problem.input.transient;
}

void set_steps(Problem& problem, double end_s, double step_s) {
    options_of(problem).step_end_time_s = {end_s};
    options_of(problem).step_size_s = {step_s};
}

void set_boron(Problem& problem, KnobTable change) {
    problem.input.control_signals.schedules.boron_change_ppm = std::move(change);
}

// The case the writer knows by this name, without what the test adds to it.
std::string_view written_name(std::string_view name) {
    return name.substr(0, name.find(' '));
}

// A bank of each core that has one, part of the way in, and the poisons.
std::string_view case_options(std::string_view name) {
    if (name == "verification_core xenon") {
        return "--xenon-samarium equilibrium";
    }
    if (name == "verification_core_rod_bank") {
        return "--bank-position CTR=60";
    }
    if (name == "verification_core plant") {
        return "--plant";
    }
    if (name == "verification_core one pump at rest") {
        return "--plant --pump-at-rest pump_a";
    }
    if (name == "verification_core sectors and metal") {
        return "--plant --plant-sectors --plant-metal";
    }
    if (name == "verification_core sectors and a pump at rest") {
        return "--plant --plant-sectors --plant-metal --pump-at-rest pump_a";
    }
    if (name == "second_core_verification sectors and metal") {
        return "--bank-position AIC=100 --plant --plant-sectors --plant-metal";
    }
    if (name == "second_core_verification plant") {
        return "--bank-position AIC=100 --plant";
    }
    if (name == "verification_core charging") {
        return "--plant --plant-sectors --plant-metal --plant-pressurizer --plant-charging";
    }
    if (name == "verification_core pressurizer") {
        return "--plant --plant-pressurizer";
    }
    if (name == "second_core_verification pressurizer") {
        return "--bank-position AIC=100 --plant --plant-sectors --plant-metal --plant-pressurizer";
    }
    return name == "second_core_verification" ? "--bank-position AIC=100" : "";
}

class CoupledTransient : public ::testing::Test {
public:
    static void SetUpTestSuite() {
        case_root = std::filesystem::temp_directory_path() /
                    std::format("nts_coupled_transient_{}", ::getpid());
        std::filesystem::remove_all(case_root);
        std::filesystem::create_directories(case_root);
    }
    static void TearDownTestSuite() {
        cases.clear();
        std::filesystem::remove_all(case_root);
    }

    // The case `name` with invented decay heat and a transient of 1 s in steps of 0.1 s.
    static const Case& case_of(std::string_view name) {
        if (const auto found = cases.find(std::string(name)); found != cases.end()) {
            return found->second;
        }
        const std::filesystem::path dir = case_root / std::to_string(cases.size());
        // The bank stands inside a layer, so that its tip crosses no node edge when it moves.
        write_case(written_name(name), case_options(name), dir);
        Problem problem = load_or_fail(dir / "problem.h5");
        add_decay_heat(problem.library);
        problem.delayed_fraction_ratio.assign(problem.compositions.size(), 1.0);
        TransientOptions options;
        options.decay_heat = true;
        options.coupled_tolerance = 1.0e-9;
        options.step_residual_tolerance = 1.0e-10;
        options.nodal_update_tolerance = 1.0e-9;
        options.nodal_update_limit = 500;
        problem.input.transient = options;
        set_steps(problem, 1.0, 0.1);
        const Parallelism parallelism(worker_threads);
        auto start = couple::start_coupled_steady_state(problem, parallelism);
        if (!start) {
            fail(start.error().message);
        }
        couple::CoreLayout layout = start->layout;
        auto steady = couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
        if (!steady) {
            fail(steady.error().message);
        }
        if (!steady->steady.convergence.converged) {
            fail("the steady state did not converge");
        }
        std::optional<plant::SteadyLoop> loop;
        if (problem.input.loop_network) {
            auto solved = couple::initialize_loop(problem, layout, steady->thermal_hydraulics);
            if (!solved) {
                fail(solved.error().message);
            }
            loop = std::move(*solved);
        }
        return cases
            .emplace(std::string(name), Case{.problem = std::move(problem),
                                             .layout = std::move(layout),
                                             .steady = std::move(*steady),
                                             .loop = std::move(loop)})
            .first->second;
    }

    static inline std::filesystem::path case_root;
    static inline std::map<std::string, Case> cases;
};

// `problem`: that of `from` with other options and knobs.
kinetics::Transient run(const Problem& problem, const Case& from,
                        std::size_t threads = worker_threads) {
    const Parallelism parallelism(threads);
    couple::ThermalFeedback feedback(problem, from.layout, from.steady.thermal_hydraulics,
                                     from.steady.steady.power_w, parallelism,
                                     from.loop ? &*from.loop : nullptr);
    return kinetics::solve_transient(problem, from.steady.steady,
                                     from.steady.thermal_hydraulics.node_states,
                                     from.steady.poisons, parallelism, &feedback);
}

double relative(double value, double reference) {
    return std::abs((value / reference) - 1.0);
}

double end_power(const kinetics::Transient& transient) {
    EXPECT_TRUE(transient.converged) << transient.failure;
    return transient.history.back().power_w;
}

const kinetics::ThermalLevel& thermal_of(const kinetics::TransientLevel& level) {
    if (!level.thermal) {
        fail("the level has no thermal side");
    }
    return *level.thermal;
}

const kinetics::LoopLevel& loop_of(const kinetics::TransientLevel& level) {
    const std::optional<kinetics::LoopLevel>& loop = thermal_of(level).loop;
    if (!loop) {
        fail("the level has no loop");
    }
    return *loop;
}

const kinetics::PoisonMeans& poisons_of(const kinetics::TransientLevel& level) {
    if (!level.poisons) {
        fail("the level has no poisons");
    }
    return *level.poisons;
}

double largest_energy_defect(const kinetics::Transient& transient) {
    double largest = 0.0;
    for (const kinetics::TransientLevel& level : transient.history) {
        largest = std::max(largest, std::abs(thermal_of(level).energy_defect));
    }
    return largest;
}

void expect_null(const Case& from) {
    Problem problem = from.problem;
    set_steps(problem, 50.0, 0.05);
    options_of(problem).field_time_s = {50.0};
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    ASSERT_EQ(transient.history.size(), 1001U);
    ASSERT_EQ(transient.fields.size(), 1U);
    double power = 0.0;
    double state = 0.0;
    for (std::size_t node = 0; node < from.steady.steady.power_w.size(); ++node) {
        if (from.steady.steady.power_w[node] > 0.0) {
            power = std::max(power, relative(transient.fields[0].power_w[node],
                                             from.steady.steady.power_w[node]));
        }
        const NodeState& now = transient.fields[0].node_states[node];
        const NodeState& then = from.steady.thermal_hydraulics.node_states[node];
        state = std::max({state, relative(now.doppler_temperature_k, then.doppler_temperature_k),
                          relative(now.moderator_density_kg_m3, then.moderator_density_kg_m3)});
    }
    if (from.loop) {
        const kinetics::LoopLevel& now = loop_of(transient.history.back());
        const kinetics::LoopLevel& then = loop_of(transient.history.front());
        const double loop =
            std::max({relative(now.inlet_enthalpy_j_per_kg, then.inlet_enthalpy_j_per_kg),
                      relative(now.core_flow_kg_per_s, then.core_flow_kg_per_s),
                      std::abs(now.relative_pump_speed.at(0) - then.relative_pump_speed.at(0)),
                      relative(now.secondary_temperature_k, then.secondary_temperature_k),
                      relative(now.system_pressure_pa, then.system_pressure_pa)});
        std::cout << "loop " << loop << "; ";
        EXPECT_LE(loop, 1.0e-9);
    }
    std::cout << "largest change after 1,000 steps: node power " << power << ", T_D and rho_m "
              << state << "\n";
    EXPECT_LE(power, 1.0e-9);
    EXPECT_LE(state, 1.0e-9);
}

TEST_F(CoupledTransient, TheSteadyStateStaysVerificationCore) {
    expect_null(case_of("verification_core"));
}

TEST_F(CoupledTransient, TheSteadyStateStaysSecondCore) {
    expect_null(case_of("second_core_verification"));
}

// A boron ramp in the first half of a second, at power.
Problem boron_ramp(const Case& from, double step_s) {
    Problem problem = from.problem;
    set_steps(problem, 1.6, step_s);
    set_boron(problem, {.time_s = {0.0, 0.8, 1.6}, .value = {0.0, 20.0, 20.0}});
    return problem;
}

// The orders seen between runs whose step halves: log2 of the ratio of successive differences.
std::vector<double> orders(const std::vector<double>& values) {
    std::vector<double> found;
    for (std::size_t n = 2; n < values.size(); ++n) {
        found.push_back(
            std::log2(std::abs((values[n - 1] - values[n - 2]) / (values[n] - values[n - 1]))));
    }
    return found;
}

// The powers at 1.6 s for steps that halve four times, from `coarsest_s`.
template <typename Knobs>
std::vector<double> refined_powers(const Case& from, double coarsest_s, const Knobs& knobs) {
    std::vector<double> values;
    std::cout << "power at the end over the start's:";
    for (int halving = 0; halving <= 4; ++halving) {
        Problem problem = from.problem;
        set_steps(problem, 1.6, coarsest_s / std::pow(2.0, halving));
        // With a threshold the steps that renew the nodal corrections change with the step size,
        // which moves the power by about 1e-4 and hides the order.
        options_of(problem).nodal_update_threshold = 0.0;
        knobs(problem);
        values.push_back(end_power(run(problem, from)));
        std::cout << std::format(" {:.8f}",
                                 values.back() / problem.input.operating_state.thermal_power_w);
    }
    std::cout << "\n";
    return values;
}

void expect_first_order(const std::vector<double>& values) {
    const std::vector<double> found = orders(values);
    std::cout << "orders " << found.at(0) << " " << found.at(1) << " " << found.at(2) << "\n";
    for (const double order : found) {
        EXPECT_NEAR(order, 1.0, 0.2);
    }
}

TEST_F(CoupledTransient, TheStepIsOfFirstOrderWithRodsOnTheSecondCore) {
    const Case& from = case_of("second_core_verification");
    const double start = from.problem.input.control_signals.rod_bank_position.at(0);
    expect_first_order(refined_powers(from, 0.05, [&](Problem& problem) {
        problem.input.control_signals.schedules.rod_banks = {
            KnobTable{.time_s = {0.0, 0.8, 1.6}, .value = {start, start + 4.0, start + 4.0}}};
    }));
}

TEST_F(CoupledTransient, TheStepIsOfFirstOrderWithBoron) {
    expect_first_order(refined_powers(case_of("verification_core"), 0.05, [](Problem& problem) {
        set_boron(problem, {.time_s = {0.0, 0.8, 1.6}, .value = {0.0, 20.0, 20.0}});
    }));
}

// Fission energy = heat carried out + changes of the stored energies, in every step and in sum.
void expect_energy_balance(const std::string& name) {
    const Case& from = CoupledTransient::case_of(name);
    for (const CouplingSequence sequence : {CouplingSequence::converged, CouplingSequence::parcs}) {
        Problem problem = boron_ramp(from, 0.1);
        problem.input.coupling_options.fuel_rod_tolerance_k = 1.0e-7;
        options_of(problem).coupling_sequence = sequence;
        options_of(problem).coupled_tolerance = 1.0e-4; // the balance does not rest on it
        const kinetics::Transient transient = run(problem, from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        double fission = 0.0;
        double out = 0.0;
        for (std::size_t n = 1; n < transient.history.size(); ++n) {
            const kinetics::TransientLevel& level = transient.history[n];
            fission += 0.5 * (level.power_w + transient.history[n - 1].power_w) * level.step_s;
            out += thermal_of(level).coolant_outflow_w * level.step_s;
        }
        const kinetics::ThermalLevel& end = thermal_of(transient.history.back());
        const double stored = end.fuel_energy_j + end.coolant_energy_j + end.decay_energy_j;
        std::cout << name << ": largest defect " << largest_energy_defect(transient)
                  << ", over the run " << ((fission - out - stored) / fission) << "\n";
        EXPECT_LE(largest_energy_defect(transient), 1.0e-9);
        EXPECT_NEAR((out + stored) / fission, 1.0, 1.0e-9);
        // Less power: every store gives heat up.
        EXPECT_LT(end.fuel_energy_j, 0.0);
        EXPECT_LT(end.decay_energy_j, 0.0);
    }
}

TEST_F(CoupledTransient, EveryStepBalancesItsEnergyVerificationCore) {
    expect_energy_balance("verification_core");
}

TEST_F(CoupledTransient, EveryStepBalancesItsEnergySecondCore) {
    expect_energy_balance("second_core_verification");
}

// The PARCS sequence lags the coolant by one step: the two sequences meet at first order.
TEST_F(CoupledTransient, TheParcsSequenceApproachesTheConvergedOne) {
    const Case& from = case_of("verification_core");
    std::vector<double> difference;
    for (const double step_s : {0.1, 0.05, 0.025, 0.0125}) {
        Problem problem = boron_ramp(from, step_s);
        options_of(problem).nodal_update_threshold = 0.0; // as in the test of the order
        const double converged = end_power(run(problem, from));
        options_of(problem).coupling_sequence = CouplingSequence::parcs;
        difference.push_back((end_power(run(problem, from)) / converged) - 1.0);
        std::cout << "step " << step_s << " s: parcs less converged " << difference.back() << "\n";
    }
    EXPECT_GT(std::abs(difference.back()), 1.0e-8); // not the same scheme
    const double order = std::log2(std::abs(difference[difference.size() - 2] / difference.back()));
    std::cout << "order " << order << "\n";
    EXPECT_NEAR(order, 1.0, 0.2);
}

void expect_same(const kinetics::Transient& a, const kinetics::Transient& b) {
    ASSERT_TRUE(a.converged) << a.failure;
    ASSERT_EQ(a.history.size(), b.history.size());
    for (std::size_t n = 0; n < a.history.size(); ++n) {
        SCOPED_TRACE(n);
        EXPECT_EQ(a.history[n].time_s, b.history[n].time_s);
        EXPECT_EQ(a.history[n].step_s, b.history[n].step_s);
        EXPECT_EQ(a.history[n].power_w, b.history[n].power_w);
        EXPECT_EQ(a.history[n].coupled_passes, b.history[n].coupled_passes);
        EXPECT_EQ(a.history[n].nodal_updates, b.history[n].nodal_updates);
        EXPECT_EQ(thermal_of(a.history[n]).thermal_power_w,
                  thermal_of(b.history[n]).thermal_power_w);
        EXPECT_EQ(thermal_of(a.history[n]).coolant_outflow_w,
                  thermal_of(b.history[n]).coolant_outflow_w);
        EXPECT_EQ(thermal_of(a.history[n]).doppler_temperature_k,
                  thermal_of(b.history[n]).doppler_temperature_k);
        if (thermal_of(a.history[n]).loop) {
            const kinetics::LoopLevel& x = loop_of(a.history[n]);
            const kinetics::LoopLevel& y = loop_of(b.history[n]);
            EXPECT_EQ(x.inlet_enthalpy_j_per_kg, y.inlet_enthalpy_j_per_kg);
            EXPECT_EQ(x.relative_pump_speed, y.relative_pump_speed);
            EXPECT_EQ(x.secondary_temperature_k, y.secondary_temperature_k);
            EXPECT_EQ(x.pump_flow_kg_per_s, y.pump_flow_kg_per_s);
            EXPECT_EQ(x.surge_flow_kg_per_s, y.surge_flow_kg_per_s);
            EXPECT_EQ(x.core_solves, y.core_solves);
            ASSERT_EQ(x.boron.has_value(), y.boron.has_value());
            const kinetics::BoronLevel own = x.boron.value_or(kinetics::BoronLevel{});
            const kinetics::BoronLevel other = y.boron.value_or(kinetics::BoronLevel{});
            EXPECT_EQ(own.core_ppm, other.core_ppm);
            EXPECT_EQ(own.loop_ppm, other.loop_ppm);
            EXPECT_EQ(own.highest_inlet_ppm, other.highest_inlet_ppm);
            EXPECT_EQ(own.pressurizer_ppm, other.pressurizer_ppm);
        }
    }
}

// Steps cut by the step control against a schedule that asks for the steps it ended up with: a
// rejected step must leave no trace. Halves of 0.5 s are exact in binary.
void expect_no_trace_of_rejected_steps(Problem problem, const Case& from) {
    options_of(problem).step_control = true;
    const kinetics::Transient controlled = run(problem, from);
    ASSERT_TRUE(controlled.converged) << controlled.failure;
    ASSERT_GT(controlled.rejected_steps, 1);
    TransientOptions& options = options_of(problem);
    options.step_control = false;
    options.step_end_time_s.clear();
    options.step_size_s.clear();
    double largest_change = 0.0;
    double smallest = controlled.history[1].step_s;
    double largest = 0.0;
    for (std::size_t n = 1; n < controlled.history.size(); ++n) {
        const kinetics::TransientLevel& level = controlled.history[n];
        options.step_end_time_s.push_back(level.time_s);
        options.step_size_s.push_back(level.step_s);
        largest_change =
            std::max(largest_change, std::abs(level.power_w - controlled.history[n - 1].power_w) /
                                         controlled.history[n - 1].power_w);
        smallest = std::min(smallest, level.step_s);
        largest = std::max(largest, level.step_s);
    }
    std::cout << controlled.rejected_steps << " steps rejected, " << controlled.history.size() - 1
              << " taken, from " << smallest << " to " << largest << " s\n";
    EXPECT_LE(largest_change, options.step_power_change_limit);
    EXPECT_LT(smallest, largest); // doubled again when the ramp was over
    expect_same(controlled, run(problem, from));
}

TEST_F(CoupledTransient, ARejectedStepLeavesNoTrace) {
    const Case& from = case_of("verification_core_rod_bank");
    Problem problem = from.problem;
    set_steps(problem, 2.0, 0.5);
    set_boron(problem, {.time_s = {0.0, 1.0, 2.0}, .value = {0.0, 40.0, 40.0}});
    options_of(problem).nodal_update_threshold = 0.0; // nodal updates in rejected steps too
    options_of(problem).step_power_change_limit = 0.03;
    expect_no_trace_of_rejected_steps(problem, from);
}

// The same in steps of an hour with moving xenon.
TEST_F(CoupledTransient, ARejectedLongStepLeavesNoTrace) {
    const Case& from = case_of("verification_core xenon");
    Problem problem = from.problem;
    set_steps(problem, 4.0 * 3600.0, 3600.0);
    set_boron(problem, {.time_s = {0.0, 3600.0, 4.0 * 3600.0}, .value = {0.0, 0.5, 0.5}});
    options_of(problem).theta = {1.0};
    options_of(problem).moving_poisons = true;
    options_of(problem).coupled_tolerance = 1.0e-7;
    options_of(problem).step_power_change_limit = 0.003;
    expect_no_trace_of_rejected_steps(problem, from);
}

TEST_F(CoupledTransient, TheThreadCountDoesNotChangeTheResult) {
    const Case& from = case_of("verification_core");
    const Problem problem = boron_ramp(from, 0.2);
    const kinetics::Transient one = run(problem, from, 1);
    for (const std::size_t threads : {2U, 4U, 8U}) {
        SCOPED_TRACE(threads);
        expect_same(one, run(problem, from, threads));
    }
}

// The heat load falls over `ramp_s`, and the flow and the pressure with it.
Problem load_drop(const Case& from, double step_s, double ramp_s = 0.8) {
    Problem problem = from.problem;
    const std::vector<double> times{0.0, ramp_s, 2.0 * ramp_s};
    set_steps(problem, times.back(), step_s);
    KnobSchedules& schedules = problem.input.control_signals.schedules;
    schedules.heat_load_fraction = {.time_s = times, .value = {1.0, 0.8, 0.8}};
    schedules.flow_fraction = {.time_s = times, .value = {1.0, 0.95, 0.95}};
    schedules.pressure_change_pa = {.time_s = {0.0, times.back()}, .value = {0.0, -1.0e5}};
    return problem;
}

TEST_F(CoupledTransient, WithAPlantTheSteadyStateStaysVerificationCore) {
    expect_null(case_of("verification_core plant"));
}

TEST_F(CoupledTransient, WithAPlantTheSteadyStateStaysSecondCore) {
    expect_null(case_of("second_core_verification plant"));
}

TEST_F(CoupledTransient, WithSectorsAndMetalTheSteadyStateStaysVerificationCore) {
    expect_null(case_of("verification_core sectors and metal"));
}

TEST_F(CoupledTransient, WithSectorsAndMetalTheSteadyStateStaysSecondCore) {
    expect_null(case_of("second_core_verification sectors and metal"));
}

TEST_F(CoupledTransient, WithSectorsAndAPumpAtRestTheSteadyStateStays) {
    expect_null(case_of("verification_core sectors and a pump at rest"));
}

TEST_F(CoupledTransient, WithAPumpAtRestTheSteadyStateStays) {
    const Case& from = case_of("verification_core one pump at rest");
    expect_null(from);
    // An imposed flow is the running pump's work.
    const kinetics::Transient transient = run(load_drop(from, 0.2), from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    const kinetics::LoopLevel& start = loop_of(transient.history.front());
    const kinetics::LoopLevel& end = loop_of(transient.history.back());
    EXPECT_NEAR(end.core_flow_kg_per_s / start.core_flow_kg_per_s, 0.95, 1.0e-9);
    EXPECT_EQ(end.relative_pump_speed.at(0), 0.0);
    EXPECT_LT(end.relative_pump_speed.at(1), start.relative_pump_speed.at(1));
    EXPECT_LT(start.pump_flow_kg_per_s.at(0), 0.0);
}

// The core and the loop each balance in every step, whichever sequence.
void expect_plant_balances(const std::string& name) {
    const Case& from = CoupledTransient::case_of(name);
    for (const CouplingSequence sequence : {CouplingSequence::converged, CouplingSequence::parcs}) {
        Problem problem = load_drop(from, 0.1);
        problem.input.coupling_options.fuel_rod_tolerance_k = 1.0e-7;
        options_of(problem).coupling_sequence = sequence;
        options_of(problem).coupled_tolerance = 1.0e-4;
        const kinetics::Transient transient = run(problem, from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        double energy = 0.0;
        double mass = 0.0;
        double loop_heat = 0.0; // heat scale of the loop's change
        double loop_gain = 0.0;
        for (std::size_t n = 1; n < transient.history.size(); ++n) {
            const kinetics::TransientLevel& level = transient.history[n];
            const kinetics::LoopLevel& loop = loop_of(level);
            energy = std::max(energy, std::abs(loop.energy_defect));
            mass = std::max(mass, std::abs(loop.mass_defect));
            loop_heat += loop.heat_load_w * level.step_s;
            loop_gain +=
                (thermal_of(level).coolant_outflow_w + loop.pump_power_w - loop.heat_load_w) *
                level.step_s;
        }
        const kinetics::LoopLevel& end = loop_of(transient.history.back());
        std::cout << name << ": largest defects: core " << largest_energy_defect(transient)
                  << ", loop energy " << energy << ", loop mass " << mass << "\n";
        EXPECT_LE(largest_energy_defect(transient), 1.0e-9);
        EXPECT_LE(energy, 1.0e-9);
        EXPECT_LE(mass, 1.0e-9);
        // The loop warms up and pushes water out.
        EXPECT_GT(loop_gain / loop_heat, 0.0);
        EXPECT_LT(end.loop_mass_kg, 0.0);
        EXPECT_GT(end.secondary_temperature_k,
                  loop_of(transient.history.front()).secondary_temperature_k);
    }
}

TEST_F(CoupledTransient, WithAPlantEveryStepBalancesVerificationCore) {
    expect_plant_balances("verification_core plant");
}

TEST_F(CoupledTransient, WithAPlantEveryStepBalancesSecondCore) {
    expect_plant_balances("second_core_verification plant");
}

TEST_F(CoupledTransient, WithSectorsAndMetalEveryStepBalancesVerificationCore) {
    expect_plant_balances("verification_core sectors and metal");
}

TEST_F(CoupledTransient, WithSectorsAndMetalEveryStepBalancesSecondCore) {
    expect_plant_balances("second_core_verification sectors and metal");
}

TEST_F(CoupledTransient, WithAPlantTheStepIsOfFirstOrderOnTheSecondCore) {
    const Case& from = case_of("second_core_verification plant");
    expect_first_order(refined_powers(from, 0.05, [&](Problem& problem) {
        problem.input.control_signals.schedules =
            load_drop(from, 0.05).input.control_signals.schedules;
    }));
}

TEST_F(CoupledTransient, WithAPlantTheThreadCountDoesNotChangeTheResult) {
    const Case& from = case_of("verification_core plant");
    const Problem problem = load_drop(from, 0.2);
    const kinetics::Transient one = run(problem, from, 1);
    for (const std::size_t threads : {2U, 4U, 8U}) {
        SCOPED_TRACE(threads);
        expect_same(one, run(problem, from, threads));
    }
}

// One pump of two trips and the core shuts down: its rotor runs down, the other pump takes over,
// the water of its loop turns round, and every balance holds.
Problem one_pump_trips(const Case& from, double end_s, double step_s) {
    Problem problem = from.problem;
    set_steps(problem, end_s, step_s);
    KnobSchedules& schedules = problem.input.control_signals.schedules;
    schedules.heat_load_fraction = {.time_s = {0.0, 1.0, 5.0}, .value = {1.0, 1.0, 0.2}};
    set_boron(problem, {.time_s = {0.0, 1.0, 2.0}, .value = {0.0, 0.0, 1000.0}});
    if (!problem.input.loop_network) {
        fail("the problem has no plant");
    }
    const std::vector<plant::Component>& components = problem.input.loop_network->components;
    const auto pump = std::ranges::find(components, "pump_a", &plant::Component::name);
    schedules.pumps = {
        {.component = static_cast<std::size_t>(pump - components.begin()), .trip_time_s = 1.0}};
    return problem;
}

TEST_F(CoupledTransient, WithSectorsAndMetalTheThreadCountDoesNotChangeTheResult) {
    const Case& from = case_of("verification_core sectors and metal");
    const Problem problem = one_pump_trips(from, 2.0, 0.25);
    const kinetics::Transient one = run(problem, from, 1);
    for (const std::size_t threads : {2U, 4U, 8U}) {
        SCOPED_TRACE(threads);
        expect_same(one, run(problem, from, threads));
    }
}

TEST_F(CoupledTransient, WithSectorsAndMetalARejectedStepLeavesNoTrace) {
    const Case& from = case_of("verification_core sectors and metal");
    Problem problem = one_pump_trips(from, 3.0, 0.5);
    options_of(problem).step_power_change_limit = 0.3;
    options_of(problem).nodal_update_threshold = 0.0;
    expect_no_trace_of_rejected_steps(problem, from);
}

TEST_F(CoupledTransient, WithAPlantARejectedStepLeavesNoTrace) {
    const Case& from = case_of("verification_core plant");
    Problem problem = load_drop(from, 0.5, 1.0);
    set_boron(problem, {.time_s = {0.0, 1.0, 2.0}, .value = {0.0, 40.0, 40.0}});
    options_of(problem).step_power_change_limit = 0.03;
    expect_no_trace_of_rejected_steps(problem, from);
}

// Of a plant whose pump tripped: the balances of every step, and the water that turns round.
void expect_loop_turns_round(const Case& from) {
    Problem problem = one_pump_trips(from, 121.0, 1.0);
    options_of(problem).coupled_tolerance = 1.0e-6;
    problem.input.coupling_options.fuel_rod_tolerance_k = 1.0e-7;
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    double before = loop_of(transient.history.front()).relative_pump_speed.at(0);
    for (const kinetics::TransientLevel& level : transient.history) {
        const kinetics::LoopLevel& loop = loop_of(level);
        EXPECT_LE(std::abs(loop.energy_defect), 1.0e-9) << level.time_s;
        EXPECT_LE(std::abs(loop.mass_defect), 1.0e-9) << level.time_s;
        EXPECT_GE(loop.relative_pump_speed.at(0), 0.0);
        EXPECT_LE(loop.relative_pump_speed.at(0), before) << level.time_s;
        EXPECT_NEAR(loop.relative_pump_speed.at(1),
                    loop_of(transient.history.front()).relative_pump_speed.at(1), 1.0e-9);
        before = loop.relative_pump_speed.at(0);
    }
    const kinetics::LoopLevel& start = loop_of(transient.history.front());
    const kinetics::LoopLevel& end = loop_of(transient.history.back());
    std::cout << "flows at the end over the start's: "
              << end.pump_flow_kg_per_s.at(0) / start.pump_flow_kg_per_s.at(0) << " and "
              << end.pump_flow_kg_per_s.at(1) / start.pump_flow_kg_per_s.at(1) << ", core "
              << end.core_flow_kg_per_s / start.core_flow_kg_per_s << ", speed "
              << end.relative_pump_speed.at(0) / start.relative_pump_speed.at(0) << "\n";
    EXPECT_LT(end.pump_flow_kg_per_s.at(0), 0.0);
    EXPECT_GT(end.pump_flow_kg_per_s.at(1), start.pump_flow_kg_per_s.at(1));
    EXPECT_LE(largest_energy_defect(transient), 1.0e-9);
}

TEST_F(CoupledTransient, WithAPlantTheLoopOfATrippedPumpTurnsRound) {
    expect_loop_turns_round(case_of("verification_core plant"));
}

TEST_F(CoupledTransient, WithSectorsAndMetalTheLoopOfATrippedPumpTurnsRound) {
    expect_loop_turns_round(case_of("verification_core sectors and metal"));
}

TEST_F(CoupledTransient, WithAPlantATrippedPumpIsTheSameOnEveryThreadCountAndAfterARejectedStep) {
    const Case& from = case_of("verification_core plant");
    const Problem problem = one_pump_trips(from, 2.0, 0.25);
    const kinetics::Transient one = run(problem, from, 1);
    expect_same(one, run(problem, from, 8));
    Problem cut = one_pump_trips(from, 3.0, 0.5);
    options_of(cut).step_power_change_limit = 0.3;
    options_of(cut).nodal_update_threshold = 0.0;
    expect_no_trace_of_rejected_steps(cut, from);
}

const kinetics::PressurizerLevel& vessel_of(const kinetics::TransientLevel& level) {
    const std::optional<kinetics::PressurizerLevel>& vessel = loop_of(level).pressurizer;
    if (!vessel) {
        fail("the level has no pressurizer");
    }
    return *vessel;
}

TEST_F(CoupledTransient, WithAPressurizerTheSteadyStateStaysVerificationCore) {
    expect_null(case_of("verification_core pressurizer"));
}

TEST_F(CoupledTransient, WithAPressurizerTheSteadyStateStaysSecondCore) {
    expect_null(case_of("second_core_verification pressurizer"));
}

// The heat load moves, and with it the pressure.
Problem load_change(const Case& from, double load, double end_s, double step_s) {
    Problem problem = from.problem;
    set_steps(problem, end_s, step_s);
    problem.input.control_signals.schedules.heat_load_fraction = {.time_s = {0.0, 0.5 * end_s},
                                                                  .value = {1.0, load}};
    return problem;
}

// Core, loop and pressurizer together, in every step and for either sequence: the mass is that of
// the start, the relief valves being shut, and the energy changes by what the fuel gives, the pumps
// and the heaters, less heat load and heat loss.
void expect_pressurized_balances(const std::string& name) {
    const Case& from = CoupledTransient::case_of(name);
    for (const CouplingSequence sequence : {CouplingSequence::converged, CouplingSequence::parcs}) {
        Problem problem = load_change(from, 0.95, 4.0, 0.2);
        problem.input.coupling_options.fuel_rod_tolerance_k = 1.0e-7;
        options_of(problem).coupling_sequence = sequence;
        options_of(problem).coupled_tolerance = 1.0e-4;
        const kinetics::Transient transient = run(problem, from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        const plant::SteadyLoop loop = from.loop.value_or(plant::SteadyLoop{});
        const double loss_w = loop.pressurizer.value_or(plant::PressurizerState{}).heat_loss_w;
        const plant::LoopNetwork network =
            problem.input.loop_network.value_or(plant::LoopNetwork{});
        const double vessel_m3 = plant::pressurizer_of(network)->volume_m3;
        const double loop_m3 = plant::loop_volume_m3(plant::make_loop_mesh(network).value());
        const auto energy_of = [&](const kinetics::TransientLevel& level) {
            const kinetics::PressurizerLevel& vessel = vessel_of(level);
            const kinetics::LoopLevel& at = loop_of(level);
            return at.loop_energy_j + (vessel.water_mass_kg * vessel.water_enthalpy_j_per_kg) +
                   (vessel.steam_mass_kg * vessel.steam_enthalpy_j_per_kg) -
                   ((loop_m3 + vessel_m3) * at.system_pressure_pa);
        };
        double together = 0.0; // the largest miss of loop and vessel
        double parts = 0.0;    // of core and loop by themselves
        double volume = 0.0;
        for (std::size_t n = 1; n < transient.history.size(); ++n) {
            const kinetics::TransientLevel& level = transient.history[n];
            const kinetics::TransientLevel& before = transient.history[n - 1];
            const kinetics::LoopLevel& at = loop_of(level);
            const kinetics::PressurizerLevel& vessel = vessel_of(level);
            // The core gives loop and bypass metal its outflow; its own storage is in its defect.
            const double in_w = thermal_of(level).coolant_outflow_w + at.pump_power_w -
                                at.heat_load_w + vessel.heater_power_w - loss_w;
            const double change = energy_of(level) - energy_of(before);
            const double miss = std::abs(change - (in_w * level.step_s)) /
                                (loop.state.circuits.front().heat_scale_w * level.step_s);
            if (!at.metal_energy_j) { // the output does not divide it between loop and bypass
                together = std::max(together, miss);
            }
            parts = std::max({parts, std::abs(at.energy_defect), std::abs(at.mass_defect),
                              std::abs(thermal_of(level).energy_defect)});
            volume = std::max(volume, std::abs(vessel.volume_defect));
        }
        const kinetics::TransientLevel& start = transient.history.front();
        const kinetics::TransientLevel& end = transient.history.back();
        std::cout << name << ": loop and vessel "
                  << (loop_of(end).metal_energy_j ? "not told apart" : std::format("{}", together))
                  << ", core and loop " << parts << ", volume " << volume << ", pressure "
                  << loop_of(start).system_pressure_pa << " to " << loop_of(end).system_pressure_pa
                  << " Pa\n";
        EXPECT_LE(together, 1.0e-9);
        EXPECT_LE(parts, 1.0e-9);
        EXPECT_LE(volume, 1.0e-9);
        // Less heat leaves: the water swells into the vessel.
        EXPECT_GT(loop_of(end).system_pressure_pa, loop_of(start).system_pressure_pa + 1.0e4);
        EXPECT_GT(vessel_of(end).water_volume_m3, vessel_of(start).water_volume_m3);
        EXPECT_LT(vessel_of(end).heater_power_w, vessel_of(start).heater_power_w);
    }
}

TEST_F(CoupledTransient, WithAPressurizerEveryStepBalancesVerificationCore) {
    expect_pressurized_balances("verification_core pressurizer");
}

TEST_F(CoupledTransient, WithAPressurizerEveryStepBalancesSecondCore) {
    expect_pressurized_balances("second_core_verification pressurizer");
}

TEST_F(CoupledTransient, WithAPressurizerTheThreadCountDoesNotChangeTheResult) {
    const Case& from = case_of("verification_core pressurizer");
    const Problem problem = load_change(from, 0.9, 2.0, 0.2);
    const kinetics::Transient one = run(problem, from, 1);
    for (const std::size_t threads : {2U, 4U, 8U}) {
        SCOPED_TRACE(threads);
        expect_same(one, run(problem, from, threads));
    }
}

TEST_F(CoupledTransient, WithAPressurizerARejectedStepLeavesNoTrace) {
    const Case& from = case_of("verification_core pressurizer");
    Problem problem = load_change(from, 0.8, 2.0, 0.5);
    set_boron(problem, {.time_s = {0.0, 1.0, 2.0}, .value = {0.0, 40.0, 40.0}});
    options_of(problem).step_power_change_limit = 0.03;
    expect_no_trace_of_rejected_steps(problem, from);
}

// Charged water of `ppm` from `time_s` on, while the heat load falls.
Problem charged_with(const Case& from, double ppm, double time_s, double end_s, double step_s) {
    Problem problem = load_change(from, 0.95, end_s, step_s);
    problem.input.control_signals.schedules.charged_boron_ppm =
        KnobTable{.time_s = {time_s}, .value = {ppm}};
    options_of(problem).coupled_tolerance = 1.0e-4;
    return problem;
}

// Charging alone, the water with the loop's own boron: steady state and boron stay.
TEST_F(CoupledTransient, WithChargingTheSteadyStateStays) {
    const Case& from = case_of("verification_core charging");
    expect_null(from);
    Problem problem = from.problem;
    set_steps(problem, 20.0, 0.5);
    problem.input.control_signals.schedules.charged_boron_ppm =
        KnobTable{.time_s = {100.0}, .value = {0.0}}; // after the end
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    const kinetics::TransientLevel& first = transient.history.front();
    for (const kinetics::TransientLevel& level : transient.history) {
        EXPECT_NEAR(level.power_w, first.power_w, 1.0e-8 * first.power_w);
        const kinetics::BoronLevel boron = loop_of(level).boron.value_or(kinetics::BoronLevel{});
        EXPECT_NEAR(boron.core_ppm, boron.charged_ppm, 1.0e-9 * boron.charged_ppm);
        EXPECT_NEAR(boron.loop_ppm, boron.charged_ppm, 1.0e-9 * boron.charged_ppm);
    }
}

// Clean and borated water into a plant with sectors, metal and a pressurizer whose load falls:
// boron, mass and energy balance in every step, the charged loop's sector sees it first, and the
// core's power goes the way of its boron.
TEST_F(CoupledTransient, WithChargedBoronEveryStepBalances) {
    const Case& from = case_of("verification_core charging");
    std::vector<double> power;
    for (const double ppm : {0.0, 2.0e4}) {
        const kinetics::Transient transient = run(charged_with(from, ppm, 1.0, 20.0, 0.5), from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        const double start_ppm =
            loop_of(transient.history.front()).boron.value_or(kinetics::BoronLevel{}).core_ppm;
        const double sign = ppm > start_ppm ? 1.0 : -1.0;
        double defect = 0.0;
        double loop_defect = 0.0;
        for (const kinetics::TransientLevel& level : transient.history) {
            const kinetics::LoopLevel& loop = loop_of(level);
            const kinetics::BoronLevel boron = loop.boron.value_or(kinetics::BoronLevel{});
            defect = std::max(defect, std::abs(boron.defect));
            loop_defect =
                std::max({loop_defect, std::abs(loop.energy_defect), std::abs(loop.mass_defect)});
            EXPECT_NEAR(boron.charged_ppm, level.time_s > 1.0 ? ppm : start_ppm, 1.0e-9);
        }
        const kinetics::BoronLevel end =
            loop_of(transient.history.back()).boron.value_or(kinetics::BoronLevel{});
        std::cout << "charged with " << ppm << " ppm: inlets " << end.lowest_inlet_ppm << " to "
                  << end.highest_inlet_ppm << " ppm, largest defects: boron " << defect << ", loop "
                  << loop_defect << "\n";
        EXPECT_LE(defect, 1.0e-10);
        EXPECT_LE(loop_defect, 1.0e-9);
        EXPECT_GT(sign * (end.core_ppm - start_ppm), 0.0);
        EXPECT_GT(end.highest_inlet_ppm - end.lowest_inlet_ppm,
                  0.3 * std::abs(end.core_inlet_ppm - start_ppm));
        power.push_back(transient.history.back().power_w);
    }
    EXPECT_GT(power[0], 1.02 * power[1]);
}

TEST_F(CoupledTransient, WithChargedBoronTheThreadCountDoesNotChangeTheResult) {
    const Case& from = case_of("verification_core charging");
    const Problem problem = charged_with(from, 2.0e4, 0.5, 4.0, 0.25);
    const kinetics::Transient one = run(problem, from, 1);
    for (const std::size_t threads : {2U, 8U}) {
        SCOPED_TRACE(threads);
        expect_same(one, run(problem, from, threads));
    }
}

TEST_F(CoupledTransient, WithChargedBoronARejectedStepLeavesNoTrace) {
    const Case& from = case_of("verification_core charging");
    Problem problem = charged_with(from, 2.0e4, 0.0, 2.0, 0.5);
    problem.input.control_signals.schedules.heat_load_fraction =
        KnobTable{.time_s = {0.0, 1.0, 2.0}, .value = {1.0, 0.5, 0.5}};
    options_of(problem).step_power_change_limit = 1.0e-4;
    expect_no_trace_of_rejected_steps(problem, from);
}

// Steps far longer than a turn of the loop: the power goes to the heat load and the water stays
// liquid, wherever the predicted power would have boiled it. Steps of an hour end where those of
// five minutes do, but for what the two sizes make of the way there, less than 0.2 K.
TEST_F(CoupledTransient, WithAPlantStepsOfAnHourFollowTheHeatLoad) {
    const Case& from = case_of("verification_core plant");
    std::vector<double> power;
    std::vector<double> inlet;
    for (const double step_s : {3600.0, 300.0}) {
        Problem problem = from.problem;
        set_steps(problem, 4.0 * 3600.0, step_s);
        problem.input.control_signals.schedules.heat_load_fraction = {.time_s = {0.0, 3600.0},
                                                                      .value = {1.0, 0.95}};
        options_of(problem).theta = {1.0};
        options_of(problem).decay_heat = false; // whose slow groups never settle
        options_of(problem).coupled_tolerance = 1.0e-6;
        options_of(problem).coupled_pass_limit = 100;
        const kinetics::Transient transient = run(problem, from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        const kinetics::LoopLevel& end = loop_of(transient.history.back());
        power.push_back(transient.history.back().power_w);
        inlet.push_back(end.inlet_enthalpy_j_per_kg);
        std::int64_t passes = 0;
        for (const kinetics::TransientLevel& level : transient.history) {
            passes = std::max(passes, level.coupled_passes);
        }
        std::cout << "steps of " << step_s << " s: at most " << passes << " passes, power "
                  << power.back() / transient.history.front().power_w << ", inlet enthalpy "
                  << inlet.back() << " J/kg\n";
        EXPECT_NEAR(power.back(), end.heat_load_w - end.pump_power_w, 1.0e-5 * power.back());
    }
    EXPECT_NEAR(power[0], power[1], 1.0e-5 * power[1]);
    EXPECT_NEAR(inlet[0], inlet[1], 1.0e3); // J/kg
}

// A shutdown at falling flow with the heat load held: the power leaves the heat load far behind,
// and short steps take it as it comes: from the predicted power, not from that of the heat load.
TEST_F(CoupledTransient, WithAPlantAShutdownIsNotHeldAtTheHeatLoad) {
    const Case& from = case_of("verification_core plant");
    Problem problem = from.problem;
    set_steps(problem, 3.0, 0.1);
    set_boron(problem, {.time_s = {0.0, 1.0}, .value = {0.0, 1000.0}});
    problem.input.control_signals.schedules.flow_fraction = {.time_s = {0.0, 2.0},
                                                             .value = {1.0, 0.5}};
    options_of(problem).coupled_tolerance = 1.0e-6;
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    std::int64_t passes = 0;
    for (const kinetics::TransientLevel& level : transient.history) {
        if (level.time_s > 0.45) {
            passes = std::max(passes, level.coupled_passes);
        }
    }
    std::cout << "power at the end "
              << transient.history.back().power_w / transient.history.front().power_w
              << " of the start's, at most " << passes << " passes behind the drop\n";
    EXPECT_LT(transient.history.back().power_w, 0.1 * transient.history.front().power_w);
    EXPECT_LE(passes, 4);

    // At a third of the flow the weight of the cold side alone drives more past pumps at rest.
    problem.input.control_signals.schedules.flow_fraction = {.time_s = {0.0, 2.0},
                                                             .value = {1.0, 0.2}};
    const kinetics::Transient impossible = run(problem, from);
    EXPECT_FALSE(impossible.converged);
    EXPECT_TRUE(impossible.failure.contains("the pumps stand still")) << impossible.failure;
}

// Boron that shuts the core down in 1 s; after 1,000 s only decay heat is left. The precursors are
// gone too, and the groups that stood in equilibrium at P_0 release Σ α_i P_0 e^{-ζ_i t}.
void expect_decay_heat_after_a_scram(const Case& from) {
    Problem problem = from.problem;
    set_boron(problem, {.time_s = {0.0, 1.0}, .value = {0.0, 1000.0}});
    options_of(problem).step_end_time_s = {1.0, 10.0, 100.0, 1000.0};
    options_of(problem).step_size_s = {0.05, 0.25, 2.0, 20.0};
    options_of(problem).coupled_tolerance = 1.0e-6;
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure;
    const kinetics::TransientLevel& end = transient.history.back();
    const double start_w = transient.history.front().power_w;
    double left = 0.0; // each node with the fractions of its own composition
    for (std::size_t node = 0; node < from.steady.steady.power_w.size(); ++node) {
        const ReactorDescription& reactor = problem.input.reactor;
        const auto input =
            static_cast<std::size_t>(reactor.composition_map[reactor.node_positions[node]]);
        for (std::size_t i = 0; i < decay_fraction.size(); ++i) {
            left += from.steady.steady.power_w[node] / start_w *
                    fraction_of(i, problem.compositions[input].composition) *
                    std::exp(-decay_constant.at(i) * end.time_s);
        }
    }
    std::cout << "at " << end.time_s << " s: fission " << end.power_w / start_w << ", thermal "
              << thermal_of(end).thermal_power_w / start_w << ", decay heat of the start " << left
              << "\n";
    EXPECT_LT(end.power_w / start_w, 1.0e-7);
    // The little fission after the start adds to the slow groups.
    EXPECT_GT(thermal_of(end).thermal_power_w / start_w, left);
    EXPECT_LT(thermal_of(end).thermal_power_w / start_w, (1.0 + 1.0e-4) * left);
    EXPECT_LE(largest_energy_defect(transient), 1.0e-9);

    // Without decay heat the thermal power is the fission power.
    options_of(problem).decay_heat = false;
    const kinetics::Transient without = run(problem, from);
    ASSERT_TRUE(without.converged) << without.failure;
    EXPECT_NEAR(thermal_of(without.history.back()).thermal_power_w / without.history.back().power_w,
                1.0, 1.0e-12);
}

TEST_F(CoupledTransient, AScramLeavesTheDecayHeat) {
    expect_decay_heat_after_a_scram(case_of("verification_core"));
}

// With a bank in the core at the start: the energy fractions are those of the composition the map
// holds, not of the rodded one, which has others here.
TEST_F(CoupledTransient, AScramLeavesTheDecayHeatWithRodsInTheCore) {
    expect_decay_heat_after_a_scram(case_of("verification_core_rod_bank"));
}

// The steady state of `from` at another power and boron.
couple::CoupledSteadyState steady_at(const Case& from, double power_w, double boron_change_ppm) {
    Problem problem = from.problem;
    problem.input.operating_state.thermal_power_w = power_w;
    if (!problem.input.operating_state.core_conditions) {
        fail("the case has no core conditions");
    }
    problem.input.operating_state.core_conditions->boron_ppm += boron_change_ppm;
    const Parallelism parallelism(worker_threads);
    auto start = couple::start_coupled_steady_state(problem, parallelism);
    if (!start) {
        fail(start.error().message);
    }
    auto steady = couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    if (!steady || !steady->steady.convergence.converged) {
        fail("the steady state at the new power did not converge");
    }
    return std::move(*steady);
}

// Hours after a small boron change the core stands at the power where the steady state has the
// eigenvalue of the start again: two solvers, one state. `step_s` far beyond the precursors.
void expect_new_steady_state(const Case& from, double step_s, double end_s) {
    Problem problem = from.problem;
    set_steps(problem, end_s, step_s);
    set_boron(problem, {.time_s = {0.0, step_s}, .value = {0.0, 2.0}});
    options_of(problem).theta = {1.0};
    options_of(problem).coupled_tolerance = 1.0e-7;
    options_of(problem).nodal_update_threshold = 0.0; // as the steady state
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;
    const kinetics::TransientLevel& end = transient.history.back();
    const double before_w = transient.history[transient.history.size() - 2].power_w;
    const couple::CoupledSteadyState expected = steady_at(from, end.power_w, 2.0);
    std::int64_t passes = 0;
    for (const kinetics::TransientLevel& level : transient.history) {
        passes = std::max(passes, level.coupled_passes);
    }
    std::cout << "power " << end.power_w / transient.history.front().power_w
              << " of the start, change of the last step " << relative(before_w, end.power_w)
              << ", k less that of the start " << expected.steady.k_eff - from.steady.steady.k_eff
              << ", most passes " << passes << "\n";
    EXPECT_LT(end.power_w, 0.999 * transient.history.front().power_w);
    EXPECT_LE(relative(before_w, end.power_w), 1.0e-6);
    EXPECT_LE(std::abs(expected.steady.k_eff - from.steady.steady.k_eff), 1.0e-7);
    EXPECT_LE(largest_energy_defect(transient), 1.0e-9);
}

TEST_F(CoupledTransient, HourLongStepsReachTheSteadyStateOfTheNewPower) {
    Case from = case_of("verification_core");
    options_of(from.problem).decay_heat = false; // slow groups take months
    expect_new_steady_state(from, 3600.0, 40.0 * 3600.0);
}

TEST_F(CoupledTransient, MovingPoisonsKeepTheSteadyState) {
    const Case& from = case_of("verification_core xenon");
    Problem problem = from.problem;
    options_of(problem).moving_poisons = true;
    options_of(problem).theta = {0.5, 1.0};
    options_of(problem).step_end_time_s = {10.0, 10.0 + (10.0 * 3600.0)};
    options_of(problem).step_size_s = {0.1, 3600.0};
    options_of(problem).coupled_tolerance = 1.0e-7;
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;
    double power = 0.0;
    double xenon = 0.0;
    const kinetics::TransientLevel& first = transient.history.front();
    for (const kinetics::TransientLevel& level : transient.history) {
        power = std::max(power, relative(level.power_w, first.power_w));
        xenon = std::max(
            xenon, relative(poisons_of(level).xenon_per_cm3, poisons_of(first).xenon_per_cm3));
    }
    std::cout << "largest change: power " << power << ", xenon " << xenon << "\n";
    EXPECT_EQ(transient.history[1].theta, 0.5);
    EXPECT_EQ(transient.history.back().theta, 1.0);
    EXPECT_LE(power, 1.0e-5);
    EXPECT_LE(xenon, 1.0e-5);
}

// A shutdown followed for three days. Without fission the poisons follow their decay alone, which
// the reference solves node by node; the core stays at the source level.
TEST_F(CoupledTransient, ShutdownXenonDecaysAndTheCoreStaysAtItsSourceLevel) {
    const Case& from = case_of("verification_core xenon");
    Problem problem = from.problem;
    options_of(problem).moving_poisons = true;
    options_of(problem).decay_heat = false;
    options_of(problem).coupled_tolerance = 1.0e-6;
    options_of(problem).step_end_time_s = {5.0, 600.0, 72.0 * 3600.0};
    options_of(problem).step_size_s = {0.1, 10.0, 3600.0};
    options_of(problem).theta = {0.5, 1.0, 1.0};
    set_boron(problem, {.time_s = {0.0, 5.0}, .value = {0.0, 1000.0}});
    const kinetics::Transient transient = run(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;
    EXPECT_GT(transient.source_level_steps, 0);
    const double start_w = transient.history.front().power_w;
    EXPECT_NEAR(transient.history.back().power_w / start_w, 1.0e-12, 1.0e-15);

    // From the level at 600 s on, by the chain at zero flux: its mean obeys the same equations.
    const auto start =
        std::ranges::find_if(transient.history, [](const kinetics::TransientLevel& level) {
            return level.time_s >= 600.0;
        });
    if (start == transient.history.end()) {
        fail("no level at 600 s");
    }
    const kinetics::PoisonMeans& given = poisons_of(*start);
    const std::optional<DecayChains>& library_chains = problem.library.decay_chains;
    if (!library_chains) {
        fail("no decay chains");
    }
    const DecayChains& chains = *library_chains;
    const PoisonDensities at_start{.iodine_per_cm3 = {given.iodine_per_cm3},
                                   .xenon_per_cm3 = {given.xenon_per_cm3},
                                   .promethium_per_cm3 = {given.promethium_per_cm3},
                                   .samarium_per_cm3 = {given.samarium_per_cm3}};
    const std::vector<PoisonRates> none(1);
    double largest = 0.0;
    double peak = 0.0;
    double peak_s = 0.0;
    for (auto level = start; level != transient.history.end(); ++level) {
        const kinetics::PoisonMeans& means = poisons_of(*level);
        const PoisonDensities expected =
            advance_poisons(at_start, none, none, 1.0, level->time_s - start->time_s, chains);
        largest = std::max({largest, relative(means.xenon_per_cm3, expected.xenon_per_cm3[0]),
                            relative(means.samarium_per_cm3, expected.samarium_per_cm3[0])});
        if (means.xenon_per_cm3 > peak) {
            peak = means.xenon_per_cm3;
            peak_s = level->time_s;
        }
    }
    std::cout << "xenon peak " << peak / poisons_of(transient.history.front()).xenon_per_cm3
              << " of the start after " << peak_s / 3600.0 << " h; largest difference to the chain "
              << largest << "\n";
    // The fission left at 600 s, 1e-5 of full power and falling, is all that differs.
    EXPECT_LE(largest, 1.0e-6);
}

// A step that does not hold ends the transient with the steps before it.
TEST_F(CoupledTransient, AStepThatFailsEndsTheTransient) {
    const Case& from = case_of("verification_core");
    Problem problem = boron_ramp(from, 0.1);
    options_of(problem).coupled_pass_limit = 2; // too few for a tolerance of 1e-9
    const kinetics::Transient passes = run(problem, from);
    EXPECT_FALSE(passes.converged);
    EXPECT_EQ(passes.failed_step, 1);
    EXPECT_EQ(passes.history.size(), 1U);
    EXPECT_TRUE(passes.failure.empty());

    // Less boron at full power in one long step: the power that would hold the core critical is
    // beyond what the rods or the channels can solve. Their message comes back.
    problem = from.problem;
    set_steps(problem, 1000.0, 1000.0);
    options_of(problem).theta = {1.0};
    set_boron(problem, {.time_s = {0.0, 1000.0}, .value = {0.0, -300.0}});
    const kinetics::Transient excursion = run(problem, from);
    EXPECT_FALSE(excursion.converged);
    EXPECT_FALSE(excursion.failure.empty());
    EXPECT_EQ(static_cast<std::size_t>(excursion.failed_step), excursion.history.size());
    std::cout << "step " << excursion.failed_step << ": " << excursion.failure << "\n";
}

// ----- Power held by boron (TM §18.7) --------------------------------------------------------

// `from` with moving xenon and its power held in steps of `step_s`, tight.
Problem held_problem(const Case& from, double end_s, double step_s) {
    Problem problem = from.problem;
    set_steps(problem, end_s, step_s);
    options_of(problem).moving_poisons = true;
    options_of(problem).power_held = true;
    options_of(problem).theta = {0.5};
    options_of(problem).field_time_s = {end_s};
    problem.input.critical_boron.tolerance_ppm = 1.0e-3;
    return problem;
}

void set_power(Problem& problem, KnobTable fraction) {
    problem.input.control_signals.schedules.power_fraction = std::move(fraction);
}

kinetics::Transient run_held(const Problem& problem, const Case& from,
                             std::size_t threads = worker_threads) {
    if (!from.steady.poisons) {
        fail("the start has no poisons");
    }
    return couple::solve_power_held(
        problem,
        couple::HeldStart{.steady = &from.steady.steady,
                          .poisons = &*from.steady.poisons,
                          .node_states = from.steady.thermal_hydraulics.node_states,
                          .thermal = &from.steady.thermal_hydraulics},
        Parallelism(threads));
}

double largest_relative(std::span<const double> values, std::span<const double> reference) {
    double scale = 0.0;
    double largest = 0.0;
    for (std::size_t node = 0; node < values.size(); ++node) {
        scale = std::max(scale, std::abs(reference[node]));
        largest = std::max(largest, std::abs(values[node] - reference[node]));
    }
    return largest / scale;
}

void expect_steady(const kinetics::Transient& transient, std::span<const double> start_power_w) {
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;
    double boron = 0.0;
    for (const kinetics::TransientLevel& level : transient.history) {
        boron = std::max(boron, std::abs(level.boron_change_ppm));
    }
    const double shape = largest_relative(transient.fields.back().power_w, start_power_w);
    std::cout << "largest boron change " << boron << " ppm, power distribution " << shape << "\n";
    EXPECT_LE(boron, 0.01);
    EXPECT_LE(shape, 1.0e-6);
}

TEST_F(CoupledTransient, AHeldPowerKeepsTheSteadyState) {
    const Case& from = case_of("verification_core xenon");
    const Problem problem = held_problem(from, 36000.0, 3600.0);
    const kinetics::Transient transient = run_held(problem, from);
    expect_steady(transient, from.steady.steady.power_w);
    EXPECT_FALSE(transient.history.front().edits.has_value());

    // At the stated node states, without feedback.
    Problem stated = problem;
    stated.input.coupling_options.feedback = false;
    stated.input.operating_state.node_states = from.steady.thermal_hydraulics.node_states;
    const couple::StatedSteadyState start =
        couple::solve_stated_with_updates(stated, Parallelism(worker_threads));
    ASSERT_TRUE(start.steady.convergence.converged);
    if (!start.poisons) {
        fail("the stated start has no poisons");
    }
    expect_steady(couple::solve_power_held(stated,
                                           couple::HeldStart{.steady = &start.steady,
                                                             .poisons = &*start.poisons,
                                                             .node_states = start.node_states,
                                                             .thermal = nullptr},
                                           Parallelism(worker_threads)),
                  start.steady.power_w);
}

// Months after a change to half power (samarium has a time constant of 16 days) the core stands at
// the steady state of that power.
TEST_F(CoupledTransient, AHeldPowerReachesTheEquilibriumOfTheNewPower) {
    const Case& from = case_of("verification_core xenon");
    constexpr double day_s = 86400.0;
    Problem problem = held_problem(from, 160.0 * day_s, day_s);
    set_power(problem, {.time_s = {0.0, 0.0}, .value = {1.0, 0.5}});
    const kinetics::Transient transient = run_held(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;

    problem.input.critical_boron.search = true;
    problem.input.critical_boron.target_eigenvalue = from.steady.steady.k_eff;
    problem.input.operating_state.thermal_power_w *= 0.5;
    const Parallelism parallelism(worker_threads);
    auto start = couple::start_coupled_steady_state(problem, parallelism);
    ASSERT_TRUE(start.has_value());
    const auto expected =
        couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    ASSERT_TRUE(expected.has_value() && expected->steady.convergence.converged);
    if (!expected->boron_search || !expected->poisons) {
        fail("the steady state has no boron search or no poisons");
    }
    const kinetics::PoisonMeans means = kinetics::poison_means(
        problem.input.reactor, expected->cross_sections.nodes, *expected->poisons);
    const kinetics::TransientLevel& end = transient.history.back();
    const double boron = end.boron_change_ppm +
                         from.steady.thermal_hydraulics.node_states.front().boron_ppm -
                         expected->boron_search->boron_ppm;
    std::cout << "boron change " << end.boron_change_ppm << " ppm, off the steady state " << boron
              << " ppm, xenon " << relative(poisons_of(end).xenon_per_cm3, means.xenon_per_cm3)
              << ", samarium " << relative(poisons_of(end).samarium_per_cm3, means.samarium_per_cm3)
              << "\n";
    EXPECT_LE(std::abs(boron), 0.05);
    EXPECT_LE(relative(poisons_of(end).xenon_per_cm3, means.xenon_per_cm3), 1.0e-5);
    EXPECT_LE(relative(poisons_of(end).samarium_per_cm3, means.samarium_per_cm3), 1.0e-4);
}

// Six hours after the return to full power. (Near 20 h the error passes through zero.)
TEST_F(CoupledTransient, AHeldPowerIsSecondOrderInTheStep) {
    const Case& from = case_of("verification_core xenon");
    std::vector<double> xenon;
    for (const double step_h : {1.0, 0.5, 0.25, 0.125}) {
        Problem problem = held_problem(from, 57600.0, step_h * 3600.0);
        set_power(problem, {.time_s = {0.0, 0.0, 36000.0, 36000.0}, .value = {1.0, 0.5, 0.5, 1.0}});
        const kinetics::Transient transient = run_held(problem, from);
        ASSERT_TRUE(transient.converged) << transient.failure;
        xenon.push_back(poisons_of(transient.history.back()).xenon_per_cm3);
    }
    for (std::size_t n = 0; n + 2 < xenon.size(); ++n) {
        const double order =
            std::log2(std::abs((xenon[n] - xenon[n + 1]) / (xenon[n + 1] - xenon[n + 2])));
        std::cout << "order " << order << ", change " << relative(xenon[n + 1], xenon[n]) << "\n";
        EXPECT_NEAR(order, 2.0, 0.3);
    }
}

// The boron found with the power held, given to the free core, keeps its power on the schedule.
TEST_F(CoupledTransient, AFreeCoreWithTheBoronOfAHeldOneFollowsItsPower) {
    Case from = case_of("verification_core xenon");
    options_of(from.problem).decay_heat = false; // the held power has none
    Problem problem = held_problem(from, 18000.0, 600.0);
    set_power(problem, {.time_s = {0.0, 3600.0}, .value = {1.0, 0.9}});
    options_of(problem).theta = {1.0};
    const kinetics::Transient held = run_held(problem, from);
    ASSERT_TRUE(held.converged) << held.failure;
    KnobTable boron;
    for (const kinetics::TransientLevel& level : held.history) {
        boron.time_s.push_back(level.time_s);
        boron.value.push_back(level.boron_change_ppm);
    }
    options_of(problem).power_held = false;
    options_of(problem).nodal_update_threshold = 0.0;
    problem.input.control_signals.schedules = {};
    set_boron(problem, boron);
    const kinetics::Transient free = run(problem, from);
    ASSERT_TRUE(free.converged) << free.failure << " step " << free.failed_step;
    ASSERT_EQ(free.history.size(), held.history.size());
    double largest = 0.0;
    for (std::size_t n = 0; n < free.history.size(); ++n) {
        largest = std::max(largest, relative(free.history[n].power_w, held.history[n].power_w));
    }
    std::cout << "boron change " << boron.value.back() << " ppm, largest power difference "
              << largest << "\n";
    EXPECT_LE(largest, 1.0e-3);
}

// At power 0 xenon follows its decay alone. A level that does not converge ends the transient, and
// the threads change nothing.
TEST_F(CoupledTransient, AHeldPowerOfZeroLeavesTheDecayOfXenon) {
    const Case& from = case_of("verification_core xenon");
    Problem problem = held_problem(from, 36000.0, 7200.0);
    set_power(problem, {.time_s = {0.0, 0.0}, .value = {1.0, 0.0}});
    const kinetics::Transient transient = run_held(problem, from);
    ASSERT_TRUE(transient.converged) << transient.failure << " step " << transient.failed_step;
    const std::optional<DecayChains>& chains = problem.library.decay_chains;
    if (!chains) {
        fail("no decay chains");
    }
    const kinetics::PoisonMeans& first = poisons_of(transient.history.front());
    const std::vector<PoisonRates> none(1);
    const PoisonDensities expected =
        advance_poisons({.iodine_per_cm3 = {first.iodine_per_cm3},
                         .xenon_per_cm3 = {first.xenon_per_cm3},
                         .promethium_per_cm3 = {first.promethium_per_cm3},
                         .samarium_per_cm3 = {first.samarium_per_cm3}},
                        none, none, 1.0, 36000.0, *chains);
    EXPECT_LE(
        relative(poisons_of(transient.history.back()).xenon_per_cm3, expected.xenon_per_cm3[0]),
        1.0e-9);

    const kinetics::Transient serial = run_held(problem, from, 1);
    EXPECT_EQ(serial.fields.back().power_w, transient.fields.back().power_w);
    EXPECT_EQ(serial.history.back().boron_change_ppm, transient.history.back().boron_change_ppm);

    problem.input.solver_options.outer_iteration_limit = 1;
    const kinetics::Transient failed = run_held(problem, from);
    EXPECT_FALSE(failed.converged);
    EXPECT_EQ(failed.failed_step, 1);
    EXPECT_EQ(failed.history.size(), 1U);
    EXPECT_NE(failed.failure.find("did not converge in 1 outer"), std::string::npos)
        << failed.failure;
}

} // namespace
} // namespace nts::verification
