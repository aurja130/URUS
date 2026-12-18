// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification of the critical boron search (TM §6.3, §18.2; milestone 2 plan §3 2.6 and §5,
// verification tolerances ε_k 1e-12 and ε_B 1e-8 ppm).
//
// Reference. A homogeneous reflective core is an infinite medium, whose eigenvalue with one fast
// group that downscatters into a thermal group is
//   k∞(C) = (νΣf1 + νΣf2 Σ12 / Σa2(C)) / (Σa1 + Σ12),
// with Σa2(C) = a0 + b C linear in the boron C (ppm). The critical boron of a target k_target is
// C* = ((νΣf2 Σ12 / (k_target (Σa1 + Σ12) − νΣf1)) − a0) / b. The rows of
// critical_boron_reference.csv (written by tools/references/critical_boron.py) carry C* and the
// constants; the boron axis of each row is [0, high/2, high] ppm, on which Σa2 is linear, so the
// interpolated tables are exact.
//
// Tests. (1) Every row, every kernel but pure ANM: the search finds C*, or stops at the range end
// when C* is below the range. (2) A heterogeneous feedback-0 core of two compositions with
// boron-dependent Σa2, solved with ANM: the found boron is the target at fixed boron, is
// independent of the start and the worth estimate, and is bit-identical at one and four threads.
// (3) The feedback-1 coupled solve of the verification core with the search on: at its found
// boron the fixed-state solve has k = 1.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <string>
#include <system_error>
#include <unistd.h>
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

constexpr double boron_tolerance = 1.0e-8;         // ε_B of the verification tolerances, ppm
constexpr double reference_tolerance_ppm = 1.0e-9; // |C − C*| against the analytic boron
constexpr double fixed_k_tolerance = 1.0e-10;      // |k − k_target| at the found boron
constexpr double worth_estimate = 1.0e-4;          // ppm⁻¹ of the reference cases

// The cross sections of one composition: the constants of a row of the reference, and the
// boron-dependent Σa2 of the state axis.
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

// The table value of `quantity` at boron `boron` (ppm) and component `component`.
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
    default:
        return 1;
    }
}

// A composition set with the boron axis [0, high/2, high] ppm; every state holds its own values.
CompositionSet make_set(const std::string& name, const Parameters& p) {
    const std::vector<double> points{0.0, 0.5 * p.boron_axis_high, p.boron_axis_high};
    CompositionSet set;
    set.name = name;
    set.axes = {AxisPoints{.axis = StateAxis::boron, .points = points}};
    set.state_count = points.size();
    set.composition_names = {name};
    set.valid.assign(set.state_count, 1);
    const std::vector<Quantity> quantities{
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
    for (const Quantity quantity : quantities) {
        const std::size_t components = components_of(quantity);
        QuantityTable table;
        table.components = components;
        for (const double boron : points) {
            for (std::size_t c = 0; c < components; ++c) {
                table.value.push_back(value_of(quantity, p, boron, c));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

// A reflective 2 x 2 x 2 core of 2 cm nodes. Position p takes the composition
// `composition_map[p]`, an index into `compositions`; every node starts at `start_ppm`.
Problem make_problem(std::vector<CompositionSet> sets, std::vector<BoundComposition> compositions,
                     std::vector<std::int64_t> composition_map, double start_ppm,
                     const CriticalBoronOptions& search, KernelChoice kernel) {
    nts::ReactorDescription reactor;
    reactor.width_x_cm = {2.0, 2.0};
    reactor.width_y_cm = {2.0, 2.0};
    reactor.width_z_cm = {2.0, 2.0};
    reactor.composition_map = std::move(composition_map);
    reactor.node_positions = {0, 1, 2, 3, 4, 5, 6, 7};
    reactor.position_nodes = {0, 1, 2, 3, 4, 5, 6, 7};
    for (auto& face : reactor.bounding_faces) {
        face = ::nts::test::boundary(nts::BoundaryKind::reflective);
    }

    Problem problem;
    problem.input.reactor = reactor;
    problem.input.solver_options = ::nts::test::verification_options();
    problem.input.solver_options.kernel = kernel;
    problem.input.operating_state.thermal_power_w = 1.0e6;
    problem.input.operating_state.node_states.assign(reactor.node_count(),
                                                     NodeState{.doppler_temperature_k = 900.0,
                                                               .moderator_density_kg_m3 = 700.0,
                                                               .moderator_temperature_k = 580.0,
                                                               .boron_ppm = start_ppm});
    problem.input.critical_boron = search;
    problem.library.composition_sets = std::move(sets);
    problem.compositions = std::move(compositions);
    return problem;
}

// The search of `target` with the verification tolerances.
CriticalBoronOptions search_options(double target, double worth) {
    return CriticalBoronOptions{
        .search = true,
        .target_eigenvalue = target,
        .worth_estimate = worth,
        .step_limit_ppm = 500.0,
        .tolerance_ppm = boron_tolerance,
    };
}

// The eigenvalue of the core at the node states of `states`, with feedback and the search off.
double fixed_state_eigenvalue(const Problem& problem, const std::vector<NodeState>& states,
                              const Parallelism& parallelism) {
    Problem fixed = problem;
    fixed.input.critical_boron.search = false;
    fixed.input.coupling_options.feedback = false;
    fixed.input.operating_state.core_conditions.reset();
    fixed.input.operating_state.node_states = states;
    const nts::CrossSectionField xs = nts::evaluate_cross_sections(fixed);
    return nts::solve_steady_state(fixed.input.reactor, xs.nodes, fixed.input.solver_options,
                                   fixed.input.operating_state.thermal_power_w, parallelism)
        .k_eff;
}

// The fixed-boron eigenvalue at the found boron of a search (feedback 0, nodes at the boron).
double fixed_boron_eigenvalue(const Problem& problem, const StatedSteadyState& stated) {
    return fixed_state_eigenvalue(problem, stated.node_states, Parallelism::serial());
}

// One row of critical_boron_reference.csv: its parameters and the boron the search must find.
struct ReferenceRow {
    std::string name;
    double target = 0.0;
    double start_ppm = 0.0;
    double critical_boron_ppm = 0.0;
    Parameters parameters;
};

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t begin = 0;
    while (begin <= line.size()) {
        const std::size_t end = line.find(',', begin);
        fields.push_back(line.substr(begin, end - begin));
        if (end == std::string::npos) {
            break;
        }
        begin = end + 1;
    }
    return fields;
}

double parse_double(const std::string& text) {
    double value = 0.0;
    const char* last = text.data() + text.size();
    const auto [end, error] = std::from_chars(text.data(), last, value);
    if (error != std::errc{} || end != last) {
        ADD_FAILURE() << "not a number: " << text;
        return 0.0;
    }
    return value;
}

// The rows of the reference, with the columns found by their names in the header.
std::vector<ReferenceRow> load_reference_rows() {
    std::ifstream file{NTS_CRITICAL_BORON_REFERENCE};
    std::string line;
    if (!std::getline(file, line)) {
        ADD_FAILURE() << "empty reference file";
        return {};
    }
    const std::vector<std::string> header = split(line);
    const auto column = [&header](const std::string& name) {
        for (std::size_t c = 0; c < header.size(); ++c) {
            if (header[c] == name) {
                return c;
            }
        }
        ADD_FAILURE() << "no column " << name;
        return std::size_t{0};
    };
    const std::size_t name_column = column("case");
    const std::size_t target_column = column("target_eigenvalue");
    const std::size_t d1_column = column("d1_cm");
    const std::size_t d2_column = column("d2_cm");
    const std::size_t a1_column = column("sigma_a1_per_cm");
    const std::size_t s12_column = column("sigma_s12_per_cm");
    const std::size_t nf1_column = column("nu_sigma_f1_per_cm");
    const std::size_t nf2_column = column("nu_sigma_f2_per_cm");
    const std::size_t kf1_column = column("kappa_sigma_f1_j_per_cm");
    const std::size_t kf2_column = column("kappa_sigma_f2_j_per_cm");
    const std::size_t a2_zero_column = column("sigma_a2_at_zero_per_cm");
    const std::size_t a2_slope_column = column("sigma_a2_slope_per_cm_ppm");
    const std::size_t high_column = column("boron_axis_high_ppm");
    const std::size_t start_column = column("start_ppm");
    const std::size_t critical_column = column("critical_boron_ppm");

    std::vector<ReferenceRow> rows;
    while (std::getline(file, line)) {
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> fields = split(line);
        if (fields.size() != header.size()) {
            ADD_FAILURE() << "malformed row: " << line;
            continue;
        }
        ReferenceRow row;
        row.name = fields[name_column];
        row.target = parse_double(fields[target_column]);
        row.start_ppm = parse_double(fields[start_column]);
        row.critical_boron_ppm = parse_double(fields[critical_column]);
        row.parameters.d1 = parse_double(fields[d1_column]);
        row.parameters.d2 = parse_double(fields[d2_column]);
        row.parameters.sigma_a1 = parse_double(fields[a1_column]);
        row.parameters.sigma_s12 = parse_double(fields[s12_column]);
        row.parameters.nu_sigma_f1 = parse_double(fields[nf1_column]);
        row.parameters.nu_sigma_f2 = parse_double(fields[nf2_column]);
        row.parameters.kappa_sigma_f1 = parse_double(fields[kf1_column]);
        row.parameters.kappa_sigma_f2 = parse_double(fields[kf2_column]);
        row.parameters.sigma_a2_at_zero = parse_double(fields[a2_zero_column]);
        row.parameters.sigma_a2_slope = parse_double(fields[a2_slope_column]);
        row.parameters.boron_axis_high = parse_double(fields[high_column]);
        rows.push_back(std::move(row));
    }
    return rows;
}

// Pure ANM is left out of the infinite medium: there every node is exactly critical at
// convergence (λk∞ = 1), where the ANM response is singular (TM §5.8), and a nodal update at that
// point amplifies round-off into D̂. The hybrid kernel, which takes NEM for near-critical nodes,
// is the production treatment and is covered; ANM runs in the heterogeneous core below.
constexpr std::array<KernelChoice, 3> kernels{KernelChoice::finite_difference, KernelChoice::nem,
                                              KernelChoice::hybrid};

TEST(CriticalBoronReference, EveryRowAndKernelFindsTheAnalyticBoronOrStopsAtTheRangeEnd) {
    const std::vector<ReferenceRow> rows = load_reference_rows();
    ASSERT_GE(rows.size(), 1U);
    const bool has_low_end_row = std::ranges::any_of(
        rows, [](const ReferenceRow& row) { return row.critical_boron_ppm < 0.0; });
    const bool has_high_end_row = std::ranges::any_of(rows, [](const ReferenceRow& row) {
        return row.critical_boron_ppm > row.parameters.boron_axis_high;
    });
    EXPECT_TRUE(has_low_end_row);
    EXPECT_TRUE(has_high_end_row);

    const std::vector<BoundComposition> compositions{BoundComposition{.set = 0, .composition = 0}};
    for (const ReferenceRow& row : rows) {
        for (const KernelChoice kernel : kernels) {
            const std::string where =
                std::format("{} kernel {}", row.name, static_cast<int>(kernel));
            const Problem problem = make_problem(
                {make_set(row.name, row.parameters)}, compositions, std::vector<std::int64_t>(8, 0),
                row.start_ppm, search_options(row.target, worth_estimate), kernel);
            const StatedSteadyState stated =
                solve_stated_with_updates(problem, Parallelism::serial());
            const nts::couple::CriticalBoronResult& search = *stated.search;

            const bool below = row.critical_boron_ppm < 0.0;
            const bool above = row.critical_boron_ppm > row.parameters.boron_axis_high;
            if (below || above) {
                // C* outside the axis: the search stops at the end of the axis it is pushed to.
                const double end = below ? 0.0 : row.parameters.boron_axis_high;
                EXPECT_TRUE(search.stopped_at_range_end) << where;
                EXPECT_TRUE(stated.steady.convergence.boron_range_end_stop) << where;
                EXPECT_EQ(search.boron_ppm, end) << where;
                EXPECT_FALSE(stated.steady.convergence.converged) << where;
                continue;
            }
            EXPECT_FALSE(search.stopped_at_range_end) << where;
            EXPECT_TRUE(search.boron_converged) << where;
            EXPECT_TRUE(stated.steady.convergence.converged) << where;
            EXPECT_NEAR(search.boron_ppm, row.critical_boron_ppm, reference_tolerance_ppm) << where;
            EXPECT_LE(std::abs(fixed_boron_eigenvalue(problem, stated) - row.target),
                      fixed_k_tolerance)
                << where;
        }
    }
}

// Two compositions of different Σa2 (the second has its critical boron lower), the first in the
// lower half of the core, the second in the upper half: a heterogeneous feedback-0 core.
Problem heterogeneous_problem(double start_ppm, double worth) {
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
    return make_problem({make_set("first", first), make_set("second", second)}, compositions,
                        composition_map, start_ppm, search_options(1.0, worth), KernelChoice::anm);
}

TEST(CriticalBoronHeterogeneous, FixedBoronAtTheFoundBoronGivesTheTarget) {
    const Problem problem = heterogeneous_problem(100.0, worth_estimate);
    const StatedSteadyState stated = solve_stated_with_updates(problem, Parallelism::serial());
    if (!stated.search) {
        FAIL() << "the search did not run";
    }
    ASSERT_TRUE(stated.search->boron_converged);
    ASSERT_FALSE(stated.search->stopped_at_range_end);
    EXPECT_TRUE(stated.steady.convergence.converged);
    EXPECT_LE(std::abs(fixed_boron_eigenvalue(problem, stated) - 1.0), fixed_k_tolerance);
}

TEST(CriticalBoronHeterogeneous, TheFoundBoronDoesNotDependOnTheStartOrTheWorthEstimate) {
    constexpr std::array<double, 3> starts{10.0, 100.0, 150.0};
    constexpr std::array<double, 2> worths{1.0e-4, 3.0e-4};
    double first_boron = 0.0;
    bool first = true;
    for (const double start : starts) {
        for (const double worth : worths) {
            const std::string where = std::format("start {} worth {}", start, worth);
            const StatedSteadyState stated = solve_stated_with_updates(
                heterogeneous_problem(start, worth), Parallelism::serial());
            if (!stated.search) {
                FAIL() << where << ": the search did not run";
            }
            EXPECT_TRUE(stated.search->boron_converged) << where;
            EXPECT_FALSE(stated.search->stopped_at_range_end) << where;
            if (first) {
                first_boron = stated.search->boron_ppm;
                first = false;
            }
            EXPECT_NEAR(stated.search->boron_ppm, first_boron, 1.0e-6) << where;
        }
    }
}

TEST(CriticalBoronHeterogeneous, TheFoundBoronIsBitIdenticalAtOneAndFourThreads) {
    const Problem problem = heterogeneous_problem(100.0, worth_estimate);
    const StatedSteadyState serial = solve_stated_with_updates(problem, Parallelism::serial());
    const StatedSteadyState threaded = solve_stated_with_updates(problem, Parallelism(4));
    if (!serial.search || !threaded.search) {
        FAIL() << "a search did not run";
    }
    EXPECT_EQ(serial.search->boron_ppm, threaded.search->boron_ppm);
    ASSERT_EQ(serial.search->history.size(), threaded.search->history.size());
    for (std::size_t n = 0; n < serial.search->history.size(); ++n) {
        EXPECT_EQ(serial.search->history[n].k_eff, threaded.search->history[n].k_eff) << n;
        EXPECT_EQ(serial.search->history[n].next_boron_ppm,
                  threaded.search->history[n].next_boron_ppm)
            << n;
    }
}

// Writes the case `case_name` of tools/inputs/second_core.py with `options` into `dir`.
void write_case(const std::string& case_name, const std::string& options,
                const std::filesystem::path& dir) {
    std::filesystem::create_directories(dir);
    const std::string command = std::format(
        "cd '{}' && '{}' -m tools.inputs.second_core {} '{}' --library '{}' {} > '{}.log' 2>&1",
        NTS_SOURCE_DIR, NTS_PYTHON_EXECUTABLE, case_name, dir.string(), NTS_SECOND_CORE_LIBRARY,
        options, dir.string());
    // NOLINTNEXTLINE(bugprone-command-processor): every word is a path of this test.
    ASSERT_EQ(std::system(command.c_str()), 0) << "the case writer failed: " << command;
}

// The coupled solve of `problem` (feedback 1 with the search), or nullopt after a recorded failure.
std::optional<nts::couple::CoupledSteadyState> coupled_solve(const Problem& problem,
                                                             const Parallelism& parallelism) {
    auto start = nts::couple::start_coupled_steady_state(problem, parallelism);
    if (!start.has_value()) {
        ADD_FAILURE() << "the coupled start failed";
        return std::nullopt;
    }
    auto coupled = nts::couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    if (!coupled.has_value()) {
        ADD_FAILURE() << "the coupled solve failed";
        return std::nullopt;
    }
    return std::move(*coupled);
}

// Plan §5 and §6.3: the verification core written with the critical boron search. Each test
// writes the case into the fixture's directory, which is removed before and after the test.
class CriticalBoronFeedback : public testing::Test {
protected:
    void SetUp() override { std::filesystem::remove_all(dir_); }
    void TearDown() override { std::filesystem::remove_all(dir_); }

    void write_core() const { write_case("verification_core", "--critical-boron", dir_ / "case"); }
    [[nodiscard]] std::filesystem::path case_file() const { return dir_ / "case" / "problem.h5"; }

private:
    std::filesystem::path dir_ = std::filesystem::temp_directory_path() /
                                 std::format("nts_critical_boron_feedback_{}", ::getpid());
};

// Feedback 1: at the found boron the fixed-state solve at the coupled node states has
// k_eff = k_target = 1.
TEST_F(CriticalBoronFeedback, FixedStateAtTheFoundBoronGivesTheTarget) {
    write_core();
    const std::expected<Problem, nts::Diagnostics> loaded = nts::load_problem(case_file());
    ASSERT_TRUE(loaded.has_value());
    const Problem& problem = *loaded;

    const Parallelism parallelism(4);
    const std::optional<nts::couple::CoupledSteadyState> coupled =
        coupled_solve(problem, parallelism);
    if (!coupled) {
        FAIL() << "the coupled solve failed";
    }
    const std::optional<nts::couple::CriticalBoronResult>& search = coupled->boron_search;
    if (!search) {
        FAIL() << "the coupled solve ran no boron search";
    }
    EXPECT_TRUE(search->boron_converged);
    EXPECT_FALSE(search->stopped_at_range_end);
    EXPECT_TRUE(coupled->steady.convergence.converged);
    const double k =
        fixed_state_eigenvalue(problem, coupled->thermal_hydraulics.node_states, parallelism);
    EXPECT_LE(std::abs(k - 1.0), fixed_k_tolerance);
}

// F8: the found boron of the feedback-1 coupled solve does not depend on the worth estimate.
TEST_F(CriticalBoronFeedback, FoundBoronDoesNotDependOnTheWorthEstimate) {
    write_core();
    const std::expected<Problem, nts::Diagnostics> loaded = nts::load_problem(case_file());
    ASSERT_TRUE(loaded.has_value());

    constexpr std::array<double, 2> worths{1.0e-4, 5.0e-4};
    double first_boron = 0.0;
    for (std::size_t n = 0; n < worths.size(); ++n) {
        Problem problem = *loaded;
        problem.input.critical_boron.worth_estimate = worths[n];
        const std::string where = std::format("worth {}", worths[n]);
        const std::optional<nts::couple::CoupledSteadyState> coupled =
            coupled_solve(problem, Parallelism(4));
        if (!coupled) {
            FAIL() << where;
        }
        const std::optional<nts::couple::CriticalBoronResult>& search = coupled->boron_search;
        if (!search) {
            FAIL() << where;
        }
        EXPECT_TRUE(search->boron_converged) << where;
        EXPECT_FALSE(search->stopped_at_range_end) << where;
        EXPECT_TRUE(coupled->steady.convergence.converged) << where;
        if (n == 0) {
            first_boron = search->boron_ppm;
        } else {
            EXPECT_NEAR(search->boron_ppm, first_boron, 1.0e-6) << where;
        }
    }
}

// F1: feedback 0 with the stated thermal state of the coupled solve and the boron reset to a start
// of 100 ppm: the search finds the target's boron, and k_eff at it is 1 within the fixed-k
// tolerance.
TEST_F(CriticalBoronFeedback, StatedStatesWithoutFeedbackFindTheBoronOfTheTarget) {
    write_core();
    const std::expected<Problem, nts::Diagnostics> loaded = nts::load_problem(case_file());
    ASSERT_TRUE(loaded.has_value());
    const Parallelism parallelism(4);
    const std::optional<nts::couple::CoupledSteadyState> coupled =
        coupled_solve(*loaded, parallelism);
    if (!coupled) {
        FAIL() << "the coupled solve failed";
    }

    constexpr double start_ppm = 100.0;
    Problem without_feedback = *loaded;
    without_feedback.input.coupling_options.feedback = false;
    without_feedback.input.operating_state.core_conditions.reset();
    without_feedback.input.operating_state.node_states = coupled->thermal_hydraulics.node_states;
    for (NodeState& state : without_feedback.input.operating_state.node_states) {
        state.boron_ppm = start_ppm;
    }
    const StatedSteadyState found = solve_stated_with_updates(without_feedback, parallelism);
    if (!found.search) {
        FAIL() << "the search did not run";
    }
    EXPECT_TRUE(found.search->boron_converged);
    EXPECT_FALSE(found.search->stopped_at_range_end);
    EXPECT_TRUE(found.steady.convergence.converged);
    EXPECT_LE(std::abs(fixed_boron_eigenvalue(without_feedback, found) - 1.0), fixed_k_tolerance);
}

} // namespace
