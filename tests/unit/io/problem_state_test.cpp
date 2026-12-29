// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Checks 8 and 10 of the problem input (docs/contracts/problem_input.md §7 and §8), and the
// table-clamp rule of check 12 (§10) as it applies to the operating state.

#include "nts/common/diagnostic.hpp"
#include "nts/io/problem.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "library_fixture.hpp"
#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace {

using nts::Diagnostics;
using nts::KernelChoice;
using nts::NodeState;
using nts::OperatingState;
using nts::Problem;
using nts::SolverOptions;
using nts::TransverseLeakage;
using nts::WielandtShiftRule;
using nts::test::all_text;
using nts::test::expect_one;
using nts::test::FixtureAxis;
using nts::test::FixtureDataset;
using nts::test::FixtureGroup;
using nts::test::FixtureSet;
using nts::test::FixtureType;
using nts::test::float64_array;
using nts::test::float64_scalar;
using nts::test::has_diagnostic;
using nts::test::has_entry_diagnostic;
using nts::test::integer_scalar;
using nts::test::make_valid_fixture;
using nts::test::make_valid_fixture_on_axes;
using nts::test::ProblemTest;
using nts::test::string_array;
using nts::test::string_scalar;

constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity_value = std::numeric_limits<double>::infinity();

// The grid of the valid problem, [nz][ny][nx] = [2][2][3]: position p = i + 3 j + 6 k. The excluded
// positions (map value -1) are 0 = (0, 0, 0) and 6 = (0, 0, 1); the nodes are the other ten
// positions, in position order.
constexpr std::size_t position_count = 12;
constexpr std::array<std::size_t, 2> excluded_positions{0, 6};
constexpr std::array<std::size_t, 10> node_positions{1, 2, 3, 4, 5, 7, 8, 9, 10, 11};

// The fuel-temperature and boron axes of the valid library end at 900 K and 1000 ppm (§10).
constexpr double last_fuel_temperature_k = 900.0;
constexpr double last_boron_ppm = 1000.0;

// A node-state field of /operating_state (§7): its units, the rule its values hold (completing
// "is not <rule>" in a diagnostic), the NodeState member it fills, the base of an array (the value
// at position p is base + p) and a scalar that breaks the rule.
struct NodeField {
    std::string_view name;
    std::string_view units;
    std::string_view rule;
    double NodeState::* member;
    double base;
    double breaking;
};

constexpr std::array node_fields{
    NodeField{.name = "doppler_temperature",
              .units = "K",
              .rule = "finite and positive",
              .member = &NodeState::doppler_temperature_k,
              .base = 600.0,
              .breaking = 0.0},
    NodeField{.name = "moderator_density",
              .units = "kg m^-3",
              .rule = "finite and positive",
              .member = &NodeState::moderator_density_kg_m3,
              .base = 700.0,
              .breaking = 0.0},
    NodeField{.name = "moderator_temperature",
              .units = "K",
              .rule = "finite and positive",
              .member = &NodeState::moderator_temperature_k,
              .base = 560.0,
              .breaking = 0.0},
    NodeField{.name = "boron",
              .units = "ppm",
              .rule = "finite and non-negative",
              .member = &NodeState::boron_ppm,
              .base = 500.0,
              .breaking = -1.0},
};

// A float64 solver option (§8) and the rule its value holds.
struct FloatOption {
    std::string_view name;
    std::string_view rule;
};

constexpr std::array float_options{
    FloatOption{.name = "kernel_switch_threshold", .rule = "finite and non-negative"},
    FloatOption{.name = "wielandt_shift", .rule = "finite and positive"},
    FloatOption{.name = "eigenvalue_tolerance", .rule = "finite and positive"},
    FloatOption{.name = "fission_source_l2_tolerance", .rule = "finite and positive"},
    FloatOption{.name = "fission_source_linf_tolerance", .rule = "finite and positive"},
    FloatOption{.name = "inner_reduction", .rule = "in (0, 1)"},
    FloatOption{.name = "coupling_relaxation", .rule = "in (0, 1]"},
};

constexpr std::array<std::string_view, 3> tolerance_options{
    "eigenvalue_tolerance", "fission_source_l2_tolerance", "fission_source_linf_tolerance"};
constexpr std::array<std::string_view, 3> iteration_limit_options{
    "inner_iteration_limit", "outer_iteration_limit", "nodal_update_period"};
constexpr std::array<std::string_view, 4> integer_options{
    "inner_iteration_limit", "outer_iteration_limit", "nodal_update_period", "adjoint"};

struct KernelName {
    std::string_view name;
    KernelChoice choice;
};

constexpr std::array kernel_names{
    KernelName{.name = "finite_difference", .choice = KernelChoice::finite_difference},
    KernelName{.name = "nem", .choice = KernelChoice::nem},
    KernelName{.name = "anm", .choice = KernelChoice::anm},
    KernelName{.name = "hybrid", .choice = KernelChoice::hybrid},
};

// The location of a node-state field.
std::string state_location(const NodeField& field) {
    return std::format("/operating_state/{}", field.name);
}

// The location of a solver option, in place in the settings document.
std::string option_location(std::string_view name) {
    return std::format("/settings/{}", name);
}

// The values of a [2][2][3] array: position p holds base + p; NaN at the excluded positions when
// `nan_at_excluded`.
std::vector<double> position_values(double base, bool nan_at_excluded = false) {
    std::vector<double> values;
    values.reserve(position_count);
    for (std::size_t p = 0; p < position_count; ++p) {
        values.push_back(base + static_cast<double>(p));
    }
    if (nan_at_excluded) {
        for (const std::size_t p : excluded_positions) {
            values[p] = not_a_number;
        }
    }
    return values;
}

// A [nz][ny][nx] = [2][2][3] array of `values` in `units`.
FixtureDataset position_array(std::vector<double> values, std::string_view units) {
    return float64_array(std::move(values), {2, 2, 3}, std::string(units));
}

// A solver option holding a float64 value. Solver options carry no units (§1).
FixtureDataset number(double value) {
    return FixtureDataset{.type = FixtureType::float64,
                          .shape = {},
                          .numbers = {value},
                          .strings = {},
                          .attributes = {}};
}

// Node n of an array state holds the base of the field plus the position index of node n.
void expect_array_states(const OperatingState& state, const NodeField& field) {
    ASSERT_EQ(state.node_states.size(), node_positions.size());
    for (std::size_t n = 0; n < node_positions.size(); ++n) {
        EXPECT_DOUBLE_EQ(state.node_states[n].*field.member,
                         field.base + static_cast<double>(node_positions[n]));
    }
}

// The defaults of contract §8, restated.
void expect_defaults(const SolverOptions& options) {
    EXPECT_EQ(options.kernel, KernelChoice::hybrid);
    EXPECT_EQ(options.transverse_leakage, TransverseLeakage::quadratic);
    EXPECT_EQ(options.wielandt_shift_rule, WielandtShiftRule::safeguarded);
    EXPECT_DOUBLE_EQ(options.kernel_switch_threshold, 0.01);
    EXPECT_DOUBLE_EQ(options.wielandt_shift, 0.04);
    EXPECT_DOUBLE_EQ(options.eigenvalue_tolerance, 5e-6);
    EXPECT_DOUBLE_EQ(options.fission_source_l2_tolerance, 5e-5);
    EXPECT_DOUBLE_EQ(options.fission_source_linf_tolerance, 5e-4);
    EXPECT_DOUBLE_EQ(options.inner_reduction, 0.01);
    EXPECT_EQ(options.inner_iteration_limit, 5);
    EXPECT_EQ(options.outer_iteration_limit, 1000);
    EXPECT_EQ(options.nodal_update_period, 5);
    EXPECT_DOUBLE_EQ(options.coupling_relaxation, 1.0);
    EXPECT_FALSE(options.adjoint);
}

// The state tests use the documents and option helpers of ProblemTest.
using StateTest = ProblemTest;

// ----- Check 10: /operating_state (§7) ---------------------------------------------------------

TEST_F(StateTest, ReadsScalarStatesAtEveryNode) {
    const Problem loaded = accepted();
    const OperatingState& state = loaded.input.operating_state;
    EXPECT_DOUBLE_EQ(state.thermal_power_w, 1.0e6);
    ASSERT_EQ(state.node_states.size(), node_positions.size());
    for (const NodeState& node : state.node_states) {
        EXPECT_DOUBLE_EQ(node.doppler_temperature_k, 700.0);
        EXPECT_DOUBLE_EQ(node.moderator_density_kg_m3, 700.0);
        EXPECT_DOUBLE_EQ(node.moderator_temperature_k, 560.0);
        EXPECT_DOUBLE_EQ(node.boron_ppm, 500.0);
    }
}

TEST_F(StateTest, RejectsAMissingThermalPower) {
    operating_state().datasets.erase("thermal_power");
    expect_one(rejected(), "/operating_state/thermal_power", "dataset is missing");
}

TEST_F(StateTest, RejectsAThermalPowerThatIsNotAScalar) {
    operating_state().datasets["thermal_power"] = float64_array({1.0e6}, {1}, "W");
    expect_one(rejected(), "/operating_state/thermal_power", "is not a scalar");
}

TEST_F(StateTest, RejectsAThermalPowerInTheWrongUnits) {
    operating_state().datasets["thermal_power"] = float64_scalar(1.0e6, "MW");
    expect_one(rejected(), "/operating_state/thermal_power@units", "are not the accepted 'W'");
}

TEST_F(StateTest, RejectsAThermalPowerThatIsNotFloat64) {
    FixtureDataset power = float64_scalar(1.0e6, "W");
    power.type = FixtureType::float32;
    operating_state().datasets["thermal_power"] = power;
    expect_one(rejected(), "/operating_state/thermal_power", "not a float64 dataset");
}

TEST_F(StateTest, RejectsAThermalPowerThatIsNotFiniteAndPositive) {
    for (const double value : {0.0, -1.0, not_a_number, infinity_value}) {
        SCOPED_TRACE(value);
        operating_state().datasets["thermal_power"] = float64_scalar(value, "W");
        expect_one(rejected(), "/operating_state/thermal_power", "is not finite and positive");
    }
}

// Thermal power is in W and finite and positive: a wrong unit and a non-positive value are both
// reported, each once (§7).
TEST_F(StateTest, ReportsTheThermalPowerUnitsAndValueTogether) {
    operating_state().datasets["thermal_power"] = float64_scalar(-1.0, "MW");
    const auto diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/thermal_power@units",
                               "are not the accepted 'W'"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/thermal_power",
                               "-1 W is not finite and positive"))
        << all_text(diagnostics);
}

// The node-state fields: each is checked on its own, so each runs as its own parameter.
class NodeStateField : public StateTest, public testing::WithParamInterface<NodeField> {};

TEST_P(NodeStateField, RejectsAMissingState) {
    const NodeField& field = GetParam();
    operating_state().datasets.erase(std::string(field.name));
    expect_one(rejected(), state_location(field), "dataset is missing");
}

TEST_P(NodeStateField, RejectsAStateInTheWrongUnits) {
    const NodeField& field = GetParam();
    operating_state().datasets[std::string(field.name)] = float64_scalar(field.base, "1");
    expect_one(rejected(), state_location(field) + "@units",
               std::format("are not the accepted '{}'", field.units));
}

TEST_P(NodeStateField, RejectsAStateThatIsNotFloat64) {
    const NodeField& field = GetParam();
    FixtureDataset value = float64_scalar(field.base, std::string(field.units));
    value.type = FixtureType::float32;
    operating_state().datasets[std::string(field.name)] = value;
    expect_one(rejected(), state_location(field), "not a float64 dataset");
}

TEST_P(NodeStateField, RejectsAScalarThatBreaksItsRule) {
    const NodeField& field = GetParam();
    for (const double value : {not_a_number, field.breaking}) {
        SCOPED_TRACE(value);
        operating_state().datasets[std::string(field.name)] =
            float64_scalar(value, std::string(field.units));
        expect_one(rejected(), state_location(field), std::format("is not {}", field.rule));
    }
}

TEST_P(NodeStateField, RejectsAnArrayValueThatBreaksItsRuleAtANode) {
    const NodeField& field = GetParam();
    std::vector<double> values = position_values(field.base);
    values[4] = field.breaking; // position (1, 1, 0) = 1 + 3 * 1 + 6 * 0, a node
    operating_state().datasets[std::string(field.name)] =
        position_array(std::move(values), field.units);
    const auto diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, state_location(field), "position (1, 1, 0)",
                                     std::format("is not {}", field.rule)))
        << all_text(diagnostics);
}

TEST_P(NodeStateField, RejectsAnArrayOfTheWrongShape) {
    const NodeField& field = GetParam();
    for (const std::vector<std::size_t>& shape :
         {std::vector<std::size_t>{2, 3, 2}, std::vector<std::size_t>{12}}) {
        SCOPED_TRACE(shape.size());
        operating_state().datasets[std::string(field.name)] =
            float64_array(position_values(field.base), shape, std::string(field.units));
        expect_one(rejected(), state_location(field),
                   "is not a scalar or [nz][ny][nx] = [2, 2, 3]");
    }
}

// The units are checked even when the geometry is unusable; the shape is not, and the values are
// not read (§9).
TEST_P(NodeStateField, ChecksArrayUnitsWhileTheGeometryIsUnusable) {
    const NodeField& field = GetParam();
    geometry().datasets["width_x"] = float64_array({10.0, -1.0, 10.0}, {3}, "cm");
    operating_state().datasets[std::string(field.name)] =
        position_array(position_values(field.base), "1");
    const auto diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/geometry/width_x", "index 1",
                                     "width -1 cm is not finite and positive"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, state_location(field) + "@units",
                               std::format("are not the accepted '{}'", field.units)))
        << all_text(diagnostics);
}

// The map's values are checked only when the widths are usable; a bad map value makes the map
// unusable, yet the array's shape is still checked against the widths (§9).
TEST_P(NodeStateField, ChecksAnArrayShapeWhileOnlyTheMapIsUnusable) {
    const NodeField& field = GetParam();
    geometry().datasets["composition_map"].numbers[0] = -2.0;
    operating_state().datasets[std::string(field.name)] =
        float64_array(position_values(field.base), {3, 2, 2}, std::string(field.units));
    const auto diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/geometry/composition_map",
                                     "position (0, 0, 0)", "value -2 is below -1"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, state_location(field),
                               "shape [3, 2, 2] is not a scalar or [nz][ny][nx] = [2, 2, 3]"))
        << all_text(diagnostics);
}

TEST_P(NodeStateField, ReadsAnArrayInNodeOrder) {
    const NodeField& field = GetParam();
    operating_state().datasets[std::string(field.name)] =
        position_array(position_values(field.base), field.units);
    const Problem loaded = accepted();
    expect_array_states(loaded.input.operating_state, field);
}

// Values at excluded positions are never read, so NaN there is accepted (§7).
TEST_P(NodeStateField, AcceptsAnArrayWhoseExcludedValuesAreNotRead) {
    const NodeField& field = GetParam();
    operating_state().datasets[std::string(field.name)] =
        position_array(position_values(field.base, true), field.units);
    const Problem loaded = accepted();
    expect_array_states(loaded.input.operating_state, field);
}

INSTANTIATE_TEST_SUITE_P(InitialState, NodeStateField, testing::ValuesIn(node_fields),
                         [](const testing::TestParamInfo<NodeField>& param_info) {
                             return std::string(param_info.param.name);
                         });

// A node state outside the library's table is an input error unless table clamps are allowed
// (§10): the cross-section model would otherwise clamp and count it.
TEST_F(StateTest, AcceptsNodeStatesOutsideTheLibraryTableWhenClampsAreAllowed) {
    operating_state().datasets["doppler_temperature"] = float64_scalar(2000.0, "K");
    operating_state().datasets["boron"] = float64_scalar(3000.0, "ppm");
    set_option("allow_table_clamps", integer_scalar(1));
    const Problem loaded = accepted();
    EXPECT_TRUE(loaded.input.allow_table_clamps);
    ASSERT_EQ(loaded.input.operating_state.node_states.size(), node_positions.size());
    for (const NodeState& node : loaded.input.operating_state.node_states) {
        EXPECT_DOUBLE_EQ(node.doppler_temperature_k, 2000.0);
        EXPECT_DOUBLE_EQ(node.boron_ppm, 3000.0);
    }
}

TEST_F(StateTest, RejectsNodeStatesOutsideTheLibraryTableWhenClampsAreNotAllowed) {
    operating_state().datasets["doppler_temperature"] = float64_scalar(2000.0, "K");
    operating_state().datasets["boron"] = float64_scalar(3000.0, "ppm");
    const auto diagnostics = rejected();
    EXPECT_TRUE(
        has_diagnostic(diagnostics, "/operating_state/doppler_temperature",
                       std::format("is above the last point {} K", last_fuel_temperature_k)))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/boron",
                               std::format("is above the last point {} ppm", last_boron_ppm)))
        << all_text(diagnostics);
    EXPECT_TRUE(
        has_diagnostic(diagnostics, "/operating_state/boron", "table clamps are not allowed"))
        << all_text(diagnostics);
}

// Boron is finite and non-negative: zero is the lower bound and is accepted.
TEST_F(StateTest, AcceptsBoronAtZero) {
    operating_state().datasets["boron"] = float64_scalar(0.0, "ppm");
    const Problem loaded = accepted();
    for (const NodeState& node : loaded.input.operating_state.node_states) {
        EXPECT_DOUBLE_EQ(node.boron_ppm, 0.0);
    }
}

// Without usable widths the map's dimensions are unknown: the array's shape and values are not
// checked (its units still are, §9), so only the width is reported here.
TEST_F(StateTest, RejectsNoArrayStateWhileTheGeometryIsUnusable) {
    geometry().datasets["width_x"] = float64_array({10.0, -1.0, 10.0}, {3}, "cm");
    operating_state().datasets["doppler_temperature"] =
        position_array(std::vector<double>(position_count, -1.0), "K");
    expect_one(rejected(), "/reactor/geometry/width_x", "is not finite and positive");
}

TEST_F(StateTest, RejectsAnUnknownOperatingStateMember) {
    operating_state().datasets["extra"] = float64_scalar(1.0, "K");
    expect_one(rejected(), "/operating_state/extra", "not a member of the problem input contract");
}

// ----- Check 8: /settings (§8) --------------------------------------------------------------

class SolverOptionsTest : public StateTest {};

TEST_F(SolverOptionsTest, AcceptsAnAbsentSettingsDocumentWithTheDefaults) {
    const Problem loaded = accepted();
    expect_defaults(loaded.input.solver_options);
    EXPECT_FALSE(loaded.input.allow_table_clamps);
}

TEST_F(SolverOptionsTest, AcceptsAnEmptySettingsDocumentWithTheDefaults) {
    settings();
    const Problem loaded = accepted();
    expect_defaults(loaded.input.solver_options);
    EXPECT_FALSE(loaded.input.allow_table_clamps);
}

TEST_F(SolverOptionsTest, ReadsEveryOptionSetToAValidValue) {
    set_option("kernel", string_scalar("nem"));
    set_option("transverse_leakage", string_scalar("flat"));
    set_option("wielandt_shift_rule", string_scalar("parcs"));
    set_option("kernel_switch_threshold", number(0.0));
    set_option("wielandt_shift", number(0.1));
    set_option("eigenvalue_tolerance", number(1e-7));
    set_option("fission_source_l2_tolerance", number(1e-6));
    set_option("fission_source_linf_tolerance", number(1e-5));
    set_option("inner_reduction", number(0.5));
    set_option("inner_iteration_limit", integer_scalar(3));
    set_option("outer_iteration_limit", integer_scalar(50));
    set_option("nodal_update_period", integer_scalar(1));
    set_option("coupling_relaxation", number(1.0));
    set_option("adjoint", integer_scalar(1));

    const Problem loaded = accepted();
    const SolverOptions& options = loaded.input.solver_options;
    EXPECT_EQ(options.kernel, KernelChoice::nem);
    EXPECT_EQ(options.transverse_leakage, TransverseLeakage::flat);
    EXPECT_EQ(options.wielandt_shift_rule, WielandtShiftRule::parcs);
    EXPECT_DOUBLE_EQ(options.kernel_switch_threshold, 0.0);
    EXPECT_DOUBLE_EQ(options.wielandt_shift, 0.1);
    EXPECT_DOUBLE_EQ(options.eigenvalue_tolerance, 1e-7);
    EXPECT_DOUBLE_EQ(options.fission_source_l2_tolerance, 1e-6);
    EXPECT_DOUBLE_EQ(options.fission_source_linf_tolerance, 1e-5);
    EXPECT_DOUBLE_EQ(options.inner_reduction, 0.5);
    EXPECT_EQ(options.inner_iteration_limit, 3);
    EXPECT_EQ(options.outer_iteration_limit, 50);
    EXPECT_EQ(options.nodal_update_period, 1);
    EXPECT_DOUBLE_EQ(options.coupling_relaxation, 1.0);
    EXPECT_TRUE(options.adjoint);
}

TEST_F(SolverOptionsTest, ReadsEachKernelName) {
    for (const KernelName& kernel : kernel_names) {
        SCOPED_TRACE(kernel.name);
        set_option("kernel", string_scalar(std::string(kernel.name)));
        const Problem loaded = accepted();
        EXPECT_EQ(loaded.input.solver_options.kernel, kernel.choice);
    }
}

TEST_F(SolverOptionsTest, ReadsEachTransverseLeakageName) {
    set_option("transverse_leakage", string_scalar("quadratic"));
    EXPECT_EQ(accepted().input.solver_options.transverse_leakage, TransverseLeakage::quadratic);
    set_option("transverse_leakage", string_scalar("flat"));
    EXPECT_EQ(accepted().input.solver_options.transverse_leakage, TransverseLeakage::flat);
}

TEST_F(SolverOptionsTest, ReadsEachWielandtShiftRuleName) {
    set_option("wielandt_shift_rule", string_scalar("safeguarded"));
    EXPECT_EQ(accepted().input.solver_options.wielandt_shift_rule, WielandtShiftRule::safeguarded);
    set_option("wielandt_shift_rule", string_scalar("parcs"));
    EXPECT_EQ(accepted().input.solver_options.wielandt_shift_rule, WielandtShiftRule::parcs);
}

// Solver options carry no units (§1), so a float option without a `units` attribute is accepted.
TEST_F(SolverOptionsTest, AcceptsAFloatOptionWithoutAUnitsAttribute) {
    set_option("wielandt_shift", number(0.1));
    const Problem loaded = accepted();
    EXPECT_DOUBLE_EQ(loaded.input.solver_options.wielandt_shift, 0.1);
}

TEST_F(SolverOptionsTest, RejectsAnUnknownKernel) {
    set_option("kernel", string_scalar("magic"));
    expect_one(rejected(), "/settings/kernel",
               "unknown kernel 'magic'; expected finite_difference, nem, anm or hybrid");
}

TEST_F(SolverOptionsTest, RejectsAnArrayTransverseLeakage) {
    set_option("transverse_leakage", string_array({"flat", "flat"}));
    expect_one(rejected(), "/settings/transverse_leakage", "is not a scalar");
}

TEST_F(SolverOptionsTest, RejectsAnUnknownTransverseLeakage) {
    set_option("transverse_leakage", string_scalar("magic"));
    expect_one(rejected(), "/settings/transverse_leakage", "unknown transverse_leakage");
}

TEST_F(SolverOptionsTest, RejectsANonStringTransverseLeakage) {
    set_option("transverse_leakage", number(1.0));
    expect_one(rejected(), "/settings/transverse_leakage", "not a string dataset");
}

TEST_F(SolverOptionsTest, RejectsAnUnknownWielandtShiftRule) {
    set_option("wielandt_shift_rule", string_scalar("magic"));
    expect_one(rejected(), "/settings/wielandt_shift_rule", "unknown wielandt_shift_rule");
}

TEST_F(SolverOptionsTest, RejectsANonStringWielandtShiftRule) {
    set_option("wielandt_shift_rule", number(1.0));
    expect_one(rejected(), "/settings/wielandt_shift_rule", "not a string dataset");
}

TEST_F(SolverOptionsTest, RejectsANegativeKernelSwitchThreshold) {
    set_option("kernel_switch_threshold", number(-1e-9));
    expect_one(rejected(), "/settings/kernel_switch_threshold", "is not finite and non-negative");
}

TEST_F(SolverOptionsTest, RejectsAZeroWielandtShift) {
    set_option("wielandt_shift", number(0.0));
    expect_one(rejected(), "/settings/wielandt_shift", "is not finite and positive");
}

TEST_F(SolverOptionsTest, RejectsANonPositiveTolerance) {
    for (const std::string_view name : tolerance_options) {
        SCOPED_TRACE(name);
        set_option(name, number(0.0));
        expect_one(rejected(), option_location(name), "is not finite and positive");
        clear_option(name);
    }
}

// inner_reduction is an open interval: both ends are rejected.
TEST_F(SolverOptionsTest, RejectsAnInnerReductionOutsideTheOpenInterval) {
    for (const double value : {0.0, 1.0}) {
        SCOPED_TRACE(value);
        set_option("inner_reduction", number(value));
        expect_one(rejected(), "/settings/inner_reduction", "is not in (0, 1)");
        clear_option("inner_reduction");
    }
}

// coupling_relaxation is half-open: 1 is accepted, 0 and anything above 1 are rejected.
TEST_F(SolverOptionsTest, RejectsACouplingRelaxationOutsideTheHalfOpenInterval) {
    for (const double value : {0.0, 1.0000001}) {
        SCOPED_TRACE(value);
        set_option("coupling_relaxation", number(value));
        expect_one(rejected(), "/settings/coupling_relaxation", "is not in (0, 1]");
        clear_option("coupling_relaxation");
    }
}

TEST_F(SolverOptionsTest, RejectsANonFiniteFloatOption) {
    for (const FloatOption& option : float_options) {
        SCOPED_TRACE(option.name);
        set_option(option.name, number(not_a_number));
        expect_one(rejected(), option_location(option.name), std::format("is not {}", option.rule));
        clear_option(option.name);
    }
}

TEST_F(SolverOptionsTest, RejectsAnIterationLimitOrPeriodBelowOne) {
    for (const std::string_view name : iteration_limit_options) {
        SCOPED_TRACE(name);
        set_option(name, integer_scalar(0));
        expect_one(rejected(), option_location(name), "is not at least 1");
        clear_option(name);
    }
}

TEST_F(SolverOptionsTest, RejectsAnAdjointOtherThanZeroOrOne) {
    set_option("adjoint", integer_scalar(2));
    expect_one(rejected(), "/settings/adjoint", "is not 0 or 1");
}

TEST_F(SolverOptionsTest, RejectsAFloatOptionThatIsNotFloat64) {
    for (const FloatOption& option : float_options) {
        SCOPED_TRACE(option.name);
        set_option(option.name, integer_scalar(1));
        expect_one(rejected(), option_location(option.name), "not a float64 dataset");
        clear_option(option.name);
    }
}

TEST_F(SolverOptionsTest, RejectsAnIntegerOptionThatIsNotAnInteger) {
    for (const std::string_view name : integer_options) {
        SCOPED_TRACE(name);
        set_option(name, number(1.0));
        expect_one(rejected(), option_location(name), "not an integer dataset");
        clear_option(name);
    }
}

// The integer range is signed 64-bit: 2^63 is rejected, not wrapped (§1, §8).
TEST_F(SolverOptionsTest, RejectsAnIntegerOptionBeyondTheSignedRange) {
    set_option("outer_iteration_limit", FixtureDataset{.type = FixtureType::uint64,
                                                       .shape = {},
                                                       .numbers = {9223372036854775808.0},
                                                       .strings = {},
                                                       .attributes = {}});
    expect_one(rejected(), "/settings/outer_iteration_limit",
               "a value exceeds the signed 64-bit range");
}

TEST_F(SolverOptionsTest, RejectsAnOptionThatIsAOneElementArray) {
    for (const FloatOption& option : float_options) {
        SCOPED_TRACE(option.name);
        set_option(option.name, FixtureDataset{.type = FixtureType::float64,
                                               .shape = {1},
                                               .numbers = {1.0},
                                               .strings = {},
                                               .attributes = {}});
        expect_one(rejected(), option_location(option.name), "is not a scalar");
        clear_option(option.name);
    }
    for (const std::string_view name : integer_options) {
        SCOPED_TRACE(name);
        set_option(name, FixtureDataset{.type = FixtureType::int64,
                                        .shape = {1},
                                        .numbers = {1.0},
                                        .strings = {},
                                        .attributes = {}});
        expect_one(rejected(), option_location(name), "is not a scalar");
        clear_option(name);
    }
}

TEST_F(SolverOptionsTest, RejectsAKernelThatIsANumber) {
    set_option("kernel", number(1.0));
    expect_one(rejected(), "/settings/kernel", "not a string dataset");
}

TEST_F(SolverOptionsTest, RejectsAnUnknownSolverOption) {
    set_option("tolerance", number(1e-6));
    expect_one(rejected(), "/settings/tolerance", "not a member of the problem input contract");
}

// allow_table_clamps is an integer scalar 0 or 1; its default is 0 (§8).
TEST_F(SolverOptionsTest, RejectsAllowTableClampsOtherThanZeroOrOne) {
    set_option("allow_table_clamps", integer_scalar(2));
    expect_one(rejected(), "/settings/allow_table_clamps", "value 2 is not 0 or 1");
}

TEST_F(SolverOptionsTest, ReadsAllowTableClampsZeroAsDisallowed) {
    set_option("allow_table_clamps", integer_scalar(0));
    const Problem loaded = accepted();
    EXPECT_FALSE(loaded.input.allow_table_clamps);
}

// ----- Critical boron search: settings (§8), item 13 and item 14 (§10) -------------------------

constexpr std::array<std::string_view, 4> search_float_options{
    "target_eigenvalue", "boron_worth_estimate", "boron_step_limit", "boron_tolerance"};

// A set of make_valid_fixture on the given boron points, under `name`.
FixtureSet named_set(std::string name, std::vector<double> boron_points) {
    FixtureSet set = make_valid_fixture(2, std::move(boron_points)).sets.front();
    set.name = std::move(name);
    return set;
}

// A set of make_valid_fixture without a boron axis, under `name`.
FixtureSet set_without_boron(std::string name) {
    const FixtureAxis fuel{.name = "fuel_temperature", .units = "K", .points = {600.0, 900.0}};
    FixtureSet set = make_valid_fixture_on_axes({fuel}).sets.front();
    set.name = std::move(name);
    return set;
}

class BoronSearchTest : public StateTest {
protected:
    // Makes the library hold `sets` and binds composition c to set `set_names[c]`, "fuel".
    void bind_compositions(std::vector<FixtureSet> sets, std::vector<std::string> set_names) {
        library().sets = std::move(sets);
        FixtureGroup& compositions = reactor().groups["compositions"];
        compositions.datasets["library_set"] = string_array(std::move(set_names));
        compositions.datasets["library_composition"] = string_array({"fuel", "fuel"});
    }

    void enable_search() { set_option("critical_boron_search", integer_scalar(1)); }

    // The feedback 1 problem: the feedback switch, the thermal-hydraulic description and the
    // coupled operating state.
    void make_feedback() {
        set_option("feedback", integer_scalar(1));
        nts::test::add_thermal_hydraulics(reactor());
        nts::test::make_feedback_operating_state(operating_state());
    }
};

TEST_F(BoronSearchTest, AcceptsTheDefaultsOfTheCriticalBoronSettings) {
    const Problem loaded = accepted();
    const auto& options = loaded.input.critical_boron;
    EXPECT_FALSE(options.search);
    EXPECT_DOUBLE_EQ(options.target_eigenvalue, 1.0);
    EXPECT_DOUBLE_EQ(options.worth_estimate, 1e-4);
    EXPECT_DOUBLE_EQ(options.step_limit_ppm, 500.0);
    EXPECT_DOUBLE_EQ(options.tolerance_ppm, 0.05);
}

TEST_F(BoronSearchTest, RejectsANonPositiveOrNonFiniteSearchFloat) {
    for (const std::string_view name : search_float_options) {
        for (const double value : {0.0, -1.0, not_a_number, infinity_value}) {
            SCOPED_TRACE(name);
            SCOPED_TRACE(value);
            set_option(name, number(value));
            expect_one(rejected(), option_location(name), "is not finite and positive");
            clear_option(name);
        }
    }
}

TEST_F(BoronSearchTest, RejectsACriticalBoronSearchOtherThanZeroOrOne) {
    for (const std::int64_t value : {-1, 2}) {
        SCOPED_TRACE(value);
        set_option("critical_boron_search", integer_scalar(value));
        expect_one(rejected(), "/settings/critical_boron_search", "is not 0 or 1");
        clear_option("critical_boron_search");
    }
}

// Item 13 checks boron against each composition set's axis only while the search is off.
TEST_F(BoronSearchTest, BoronBelowTheAxisIsCheckedOnlyWhileTheSearchIsOff) {
    bind_compositions({named_set("wide", {0.0, 2500.0}), named_set("narrow", {100.0, 2000.0})},
                      {"wide", "narrow"});
    operating_state().datasets["boron"] = float64_scalar(50.0, "ppm");
    EXPECT_TRUE(all_text(rejected()).contains("below the first point"));

    enable_search();
    const Diagnostics diagnostics = rejected();
    EXPECT_FALSE(all_text(diagnostics).contains("below the first point"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/boron",
                               "is below the lower end C_lo = 100 ppm"));
}

TEST_F(BoronSearchTest, RequiresABoronAxisAmongTheBoundCompositionSets) {
    bind_compositions({set_without_boron("first"), set_without_boron("second")},
                      {"first", "second"});
    enable_search();
    expect_one(rejected(), "/settings/critical_boron_search",
               "no boron axis among the composition sets the input compositions bind; the "
               "critical boron search needs one");
}

// A transient whose power boron holds searches too, without the setting.
TEST_F(BoronSearchTest, APowerHeldByBoronNeedsTheBoronAxisToo) {
    bind_compositions({set_without_boron("first"), set_without_boron("second")},
                      {"first", "second"});
    FixtureGroup& transient = settings().groups["transient"];
    transient.datasets["xenon_samarium"] = string_scalar("transient");
    EXPECT_TRUE(has_diagnostic(rejected(), "/settings/transient/power_control",
                               "no boron axis among the composition sets"));
    transient.datasets["power_control"] = string_scalar("none");
    EXPECT_FALSE(all_text(rejected()).contains("no boron axis"));
}

TEST_F(BoronSearchTest, RejectsAnEmptyBoronRangeAcrossDisjointSets) {
    bind_compositions({named_set("low", {0.0, 500.0}), named_set("high", {1000.0, 2000.0})},
                      {"low", "high"});
    enable_search();
    EXPECT_TRUE(has_diagnostic(rejected(), "/settings/critical_boron_search",
                               "C_lo 1000 ppm is above C_hi 500 ppm: the boron axes of the "
                               "composition sets leave no range"));
}

TEST_F(BoronSearchTest, RejectsAStartingBoronOutsideTheSearchRange) {
    bind_compositions({named_set("only", {100.0, 2000.0})}, {"only", "only"});
    enable_search();
    operating_state().datasets["boron"] = float64_scalar(50.0, "ppm");
    expect_one(rejected(), "/operating_state/boron",
               "50 ppm is below the lower end C_lo = 100 ppm of the boron search range "
               "[100, 2000] ppm");
    operating_state().datasets["boron"] = float64_scalar(2500.0, "ppm");
    expect_one(rejected(), "/operating_state/boron",
               "2500 ppm is above the upper end C_hi = 2000 ppm of the boron search range "
               "[100, 2000] ppm");
}

TEST_F(BoronSearchTest, RequiresAScalarStartingBoronWhileTheSearchIsOn) {
    bind_compositions({named_set("only", {0.0, 1000.0})}, {"only", "only"});
    enable_search();
    operating_state().datasets["boron"] = position_array(position_values(500.0), "ppm");
    EXPECT_TRUE(has_diagnostic(rejected(), "/operating_state/boron", "is not a scalar"));
}

TEST_F(BoronSearchTest, BoronSearchRangeIsTheIntersectionOfTheBoronAxes) {
    bind_compositions({named_set("wide", {0.0, 2500.0}), named_set("narrow", {100.0, 2000.0})},
                      {"wide", "narrow"});
    const Problem loaded = accepted();
    const std::optional<std::array<double, 2>> range =
        nts::boron_search_range(loaded.library, loaded.compositions);
    if (!range) {
        FAIL() << "no boron search range";
    }
    EXPECT_DOUBLE_EQ((*range)[0], 100.0);
    EXPECT_DOUBLE_EQ((*range)[1], 2000.0);
}

// The start boron is checked although the composition map is unusable: the map error and the
// item 14 error are both reported.
TEST_F(BoronSearchTest, ChecksTheStartingBoronWhileTheMapIsUnusable) {
    bind_compositions({named_set("only", {100.0, 2000.0})}, {"only", "only"});
    enable_search();
    geometry().datasets["composition_map"].numbers[0] = -2.0;
    operating_state().datasets["boron"] = float64_scalar(2500.0, "ppm");
    const Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/geometry/composition_map",
                                     "position (0, 0, 0)", "value -2 is below -1"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/boron",
                               "2500 ppm is above the upper end C_hi = 2000 ppm of the boron "
                               "search range [100, 2000] ppm"))
        << all_text(diagnostics);
}

// With feedback 1 the inlet boron is the start boron: below the range it is reported at its
// location, and the item 13 check of the first point does not apply while the search is on.
TEST_F(BoronSearchTest, ChecksTheInletBoronOfAFeedbackProblemAgainstTheRange) {
    make_feedback();
    bind_compositions({named_set("wide", {0.0, 2500.0}), named_set("narrow", {100.0, 2000.0})},
                      {"wide", "narrow"});
    enable_search();
    operating_state().datasets["boron"] = float64_scalar(50.0, "ppm");
    expect_one(rejected(), "/operating_state/boron",
               "50 ppm is below the lower end C_lo = 100 ppm of the boron search range "
               "[100, 2000] ppm");
}

// Table clamps may be allowed, yet the start boron is still checked against the range (§10 item
// 14).
TEST_F(BoronSearchTest, ChecksTheStartingBoronWhileTableClampsAreAllowed) {
    bind_compositions({named_set("only", {100.0, 2000.0})}, {"only", "only"});
    enable_search();
    set_option("allow_table_clamps", integer_scalar(1));
    operating_state().datasets["boron"] = float64_scalar(50.0, "ppm");
    expect_one(rejected(), "/operating_state/boron",
               "50 ppm is below the lower end C_lo = 100 ppm of the boron search range "
               "[100, 2000] ppm");
}

// The range is the intersection of the boron axes of the bound sets; a set without a boron axis
// does not take part.
TEST_F(BoronSearchTest, TakesTheRangeFromTheSetsThatHaveABoronAxis) {
    bind_compositions({set_without_boron("first"), named_set("second", {100.0, 2000.0})},
                      {"first", "second"});
    enable_search();
    const Problem loaded = accepted();
    EXPECT_TRUE(loaded.input.critical_boron.search);
    const std::optional<std::array<double, 2>> range =
        nts::boron_search_range(loaded.library, loaded.compositions);
    if (!range) {
        FAIL() << "no boron search range";
    }
    EXPECT_DOUBLE_EQ((*range)[0], 100.0);
    EXPECT_DOUBLE_EQ((*range)[1], 2000.0);
}

TEST_F(BoronSearchTest, ReadsTheCriticalBoronSearchMembers) {
    set_option("target_eigenvalue", number(0.99));
    set_option("boron_worth_estimate", number(2e-4));
    set_option("boron_step_limit", number(300.0));
    set_option("boron_tolerance", number(0.01));
    const Problem loaded = accepted();
    const auto& options = loaded.input.critical_boron;
    EXPECT_DOUBLE_EQ(options.target_eigenvalue, 0.99);
    EXPECT_DOUBLE_EQ(options.worth_estimate, 2e-4);
    EXPECT_DOUBLE_EQ(options.step_limit_ppm, 300.0);
    EXPECT_DOUBLE_EQ(options.tolerance_ppm, 0.01);
}

// With no boron axis among the bound sets the item 14 range error is reported, and an unusable
// start boron is still reported by item 11 at its location: the start check is skipped, so the
// two errors are the only ones.
TEST_F(BoronSearchTest, ReportsAMissingBoronAxisWhileTheStartingBoronIsUnusable) {
    bind_compositions({set_without_boron("first"), set_without_boron("second")},
                      {"first", "second"});
    enable_search();
    operating_state().datasets["boron"] = float64_scalar(-1.0, "ppm");
    const Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(
        has_diagnostic(diagnostics, "/operating_state/boron", "is not finite and non-negative"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/critical_boron_search",
                               "no boron axis among the composition sets the input compositions "
                               "bind; the critical boron search needs one"))
        << all_text(diagnostics);
}

// ----- Poison option and input densities: settings (§8), operating state (§7), item 11 ---------

// The valid problem on the version 2 library, which holds the poison quantities (§3.3, §3.6).
class PoisonStateTest : public StateTest {
protected:
    void SetUp() override { library() = nts::test::make_valid_v2_fixture(); }

    void set_poison(std::string_view option) {
        set_option("xenon_samarium", string_scalar(std::string(option)));
    }

    // Both input densities as scalars.
    void set_densities(double xenon, double samarium) {
        operating_state().datasets["xenon_density"] = float64_scalar(xenon, "cm^-3");
        operating_state().datasets["samarium_density"] = float64_scalar(samarium, "cm^-3");
    }

    // Makes the problem feedback 1: the thermal-hydraulic description and the coupled state.
    void make_feedback() {
        set_option("feedback", integer_scalar(1));
        nts::test::add_thermal_hydraulics(reactor());
        nts::test::make_feedback_operating_state(operating_state());
    }
};

// The version 2 library with the neighbour correction's coefficients (§8, §10 item 19).
class NeighbourOptionTest : public PoisonStateTest {
protected:
    void SetUp() override {
        PoisonStateTest::SetUp();
        auto& quantities = library().sets.front().quantities;
        nts::test::FixtureQuantity coefficients = quantities.at("discontinuity_factor");
        const std::size_t entries = coefficients.value.size() / coefficients.components;
        coefficients.units = "cm";
        coefficients.components = 10;
        coefficients.shape[coefficients.shape.size() - 2] = 5;
        coefficients.value.assign(entries * 10, -1.0);
        coefficients.std_dev.assign(entries * 10, 0.0);
        quantities.emplace("leakage_coefficient", coefficients);
    }

    void set_nodes_per_assembly(int count) {
        reactor().groups["geometry"].datasets["nodes_per_assembly"] = integer_scalar(count);
    }
};

TEST_F(NeighbourOptionTest, IsOnWhenTheLibraryHoldsItsData) {
    set_nodes_per_assembly(2);
    const Problem loaded = accepted();
    EXPECT_TRUE(loaded.input.solver_options.neighbour_correction);
    EXPECT_EQ(loaded.input.solver_options.neighbour_correction_tolerance, 1.0e-5);
}

TEST_F(NeighbourOptionTest, NeedsTwoNodesOnASideUnlessSwitchedOff) {
    set_option("adjoint", integer_scalar(0)); // the settings exist and leave the default
    const Diagnostics diagnostics = rejected();
    ASSERT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(
        diagnostics, "/settings/neighbour_correction",
        "the library's correction needs /geometry/nodes_per_assembly of at least 2; set "
        "neighbour_correction to 0 to solve without it"));
    set_option("neighbour_correction", integer_scalar(0));
    EXPECT_FALSE(accepted().input.solver_options.neighbour_correction);
}

TEST_F(PoisonStateTest, TheNeighbourCorrectionNeedsItsData) {
    EXPECT_FALSE(accepted().input.solver_options.neighbour_correction);
    set_option("neighbour_correction", integer_scalar(1));
    EXPECT_TRUE(has_diagnostic(rejected(), "/settings/neighbour_correction",
                               "no composition set of the map holds leakage_coefficient"));
}

TEST_F(PoisonStateTest, ReadsNoPoisonOptionAndNoDensitiesByDefault) {
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.xenon_samarium, nts::PoisonOption::none);
    EXPECT_TRUE(loaded.input.operating_state.xenon_density_per_cm3.empty());
    EXPECT_TRUE(loaded.input.operating_state.samarium_density_per_cm3.empty());
}

TEST_F(PoisonStateTest, ReadsEquilibriumAsThePoisonOptionWithoutDensities) {
    set_poison("equilibrium");
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.xenon_samarium, nts::PoisonOption::equilibrium);
    EXPECT_TRUE(loaded.input.operating_state.xenon_density_per_cm3.empty());
}

TEST_F(PoisonStateTest, ReadsScalarDensitiesAtEveryNodeWithTheInputOption) {
    set_poison("input");
    set_densities(1.0e15, 2.0e14);
    const Problem loaded = accepted();
    const OperatingState& state = loaded.input.operating_state;
    EXPECT_EQ(loaded.input.xenon_samarium, nts::PoisonOption::input);
    ASSERT_EQ(state.xenon_density_per_cm3.size(), node_positions.size());
    ASSERT_EQ(state.samarium_density_per_cm3.size(), node_positions.size());
    for (std::size_t n = 0; n < node_positions.size(); ++n) {
        EXPECT_DOUBLE_EQ(state.xenon_density_per_cm3[n], 1.0e15);
        EXPECT_DOUBLE_EQ(state.samarium_density_per_cm3[n], 2.0e14);
    }
}

TEST_F(PoisonStateTest, ReadsArrayDensitiesAtTheNodesInNodeOrder) {
    set_poison("input");
    operating_state().datasets["xenon_density"] =
        float64_array(position_values(1.0e14, true), {2, 2, 3}, "cm^-3");
    operating_state().datasets["samarium_density"] =
        float64_array(position_values(2.0e13, true), {2, 2, 3}, "cm^-3");
    const OperatingState& state = accepted().input.operating_state;
    ASSERT_EQ(state.xenon_density_per_cm3.size(), node_positions.size());
    for (std::size_t n = 0; n < node_positions.size(); ++n) {
        const auto position = static_cast<double>(node_positions[n]);
        EXPECT_DOUBLE_EQ(state.xenon_density_per_cm3[n], 1.0e14 + position);
        EXPECT_DOUBLE_EQ(state.samarium_density_per_cm3[n], 2.0e13 + position);
    }
}

TEST_F(PoisonStateTest, ReadsTheInputDensitiesWithFeedbackOne) {
    set_poison("input");
    make_feedback();
    set_densities(1.0e15, 2.0e14);
    const OperatingState& state = accepted().input.operating_state;
    EXPECT_EQ(state.xenon_density_per_cm3.size(), node_positions.size());
    EXPECT_EQ(state.samarium_density_per_cm3.size(), node_positions.size());
}

TEST_F(PoisonStateTest, RequiresBothInputDensitiesWithTheInputOption) {
    set_poison("input");
    operating_state().datasets["xenon_density"] = float64_scalar(1.0e15, "cm^-3");
    expect_one(rejected(), "/operating_state/samarium_density", "dataset is missing");
}

// Each input density is required on its own: a missing xenon density is named as missing too.
TEST_F(PoisonStateTest, RequiresEachInputDensityWithTheInputOption) {
    set_poison("input");
    for (const std::string_view missing : {"xenon_density", "samarium_density"}) {
        SCOPED_TRACE(missing);
        set_densities(1.0e15, 2.0e14);
        operating_state().datasets.erase(std::string(missing));
        expect_one(rejected(), std::format("/operating_state/{}", missing), "dataset is missing");
    }
}

TEST_F(PoisonStateTest, RejectsInputDensitiesWithoutTheInputOption) {
    for (const std::string_view option : {"none", "equilibrium"}) {
        SCOPED_TRACE(option);
        set_poison(option);
        set_densities(1.0e15, 2.0e14);
        const Diagnostics diagnostics = rejected();
        EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
        const std::string message = std::format("rejected with xenon_samarium {}", option);
        EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/xenon_density", message))
            << all_text(diagnostics);
        EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/samarium_density", message))
            << all_text(diagnostics);
    }
}

TEST_F(PoisonStateTest, RejectsInputDensitiesWithoutTheInputOptionWithFeedbackOne) {
    make_feedback();
    for (const std::string_view option : {"none", "equilibrium"}) {
        SCOPED_TRACE(option);
        set_poison(option);
        set_densities(1.0e15, 2.0e14);
        const Diagnostics diagnostics = rejected();
        EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
        const std::string message = std::format("rejected with xenon_samarium {}", option);
        EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/xenon_density", message))
            << all_text(diagnostics);
        EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/samarium_density", message))
            << all_text(diagnostics);
    }
}

TEST_F(PoisonStateTest, RejectsAnUnknownPoisonOptionAsNoneAndItsDensities) {
    set_poison("magic");
    set_densities(1.0e15, 2.0e14);
    const Diagnostics diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 3U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/xenon_samarium",
                               "unknown xenon_samarium 'magic'; expected none, equilibrium or "
                               "input"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/xenon_density",
                               "rejected with xenon_samarium none"))
        << all_text(diagnostics);
}

TEST_F(PoisonStateTest, RejectsDensitiesInTheWrongUnits) {
    set_poison("input");
    set_densities(1.0e15, 2.0e14);
    operating_state().datasets["xenon_density"] = float64_scalar(1.0e15, "1");
    expect_one(rejected(), "/operating_state/xenon_density@units", "are not the accepted 'cm^-3'");
}

TEST_F(PoisonStateTest, RejectsANegativeOrNonFiniteDensity) {
    set_poison("input");
    for (const double value : {-1.0, not_a_number, infinity_value}) {
        SCOPED_TRACE(value);
        set_densities(value, 2.0e14);
        expect_one(rejected(), "/operating_state/xenon_density", "is not finite and non-negative");
    }
}

TEST_F(PoisonStateTest, RejectsADensityThatIsNotFloat64) {
    set_poison("input");
    set_densities(1.0e15, 2.0e14);
    FixtureDataset density = float64_scalar(1.0e15, "cm^-3");
    density.type = FixtureType::float32;
    operating_state().datasets["xenon_density"] = density;
    expect_one(rejected(), "/operating_state/xenon_density", "not a float64 dataset");
}

TEST_F(PoisonStateTest, RejectsAnArrayDensityOfTheWrongShape) {
    set_poison("input");
    set_densities(1.0e15, 2.0e14);
    operating_state().datasets["xenon_density"] =
        float64_array(std::vector<double>(8, 1.0e14), {2, 2, 2}, "cm^-3");
    expect_one(rejected(), "/operating_state/xenon_density", "is not a scalar or [nz][ny][nx]");
}

TEST_F(PoisonStateTest, RejectsANodeDensityThatIsNegative) {
    set_poison("input");
    set_densities(1.0e15, 2.0e14);
    std::vector<double> values = position_values(1.0e14, true);
    values[3] = -1.0; // position (0, 1, 0), a node
    operating_state().datasets["xenon_density"] = float64_array(values, {2, 2, 3}, "cm^-3");
    const Diagnostics diagnostics = rejected();
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/operating_state/xenon_density",
                                     "position (0, 1, 0)", "is not finite and non-negative"))
        << all_text(diagnostics);
}
} // namespace
