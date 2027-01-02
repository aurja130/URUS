// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The thermal-hydraulic description (docs/contracts/problem_input.md §6), the feedback 1
// operating state (§7) and the settings rules of the coupled solve (§8, §10 items 8, 9 and 11).

#include "nts/common/diagnostic.hpp"
#include "nts/io/problem.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace nts::test {
namespace {

constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();

// One invalid member of the problem input: `edit` makes it invalid, and the load must report
// `message` at `location`, and at `entry` when the diagnostic has one.
struct Rejection {
    std::string_view name;
    std::function<void()> edit;
    std::string_view location;
    std::string_view message;
    // Empty when the diagnostic has no entry. The default lets a case omit `.entry`, which
    // -Wmissing-designated-field-initializers otherwise rejects.
    std::string_view entry = {}; // NOLINT(readability-redundant-member-init)
};

bool reports(const Diagnostics& diagnostics, const Rejection& rejection) {
    return rejection.entry.empty()
               ? has_diagnostic(diagnostics, rejection.location, rejection.message)
               : has_entry_diagnostic(diagnostics, rejection.location, rejection.entry,
                                      rejection.message);
}

class ThermalHydraulicsTest : public ProblemTest {
protected:
    // The feedback 1 problem: the feedback switch, the thermal-hydraulic description and the
    // coupled operating state.
    void make_feedback() {
        set_option("feedback", integer_scalar(1));
        add_thermal_hydraulics(reactor());
        make_feedback_operating_state(operating_state());
    }

    FixtureGroup& thermal_hydraulics() { return reactor().groups["thermal_hydraulics"]; }
    FixtureGroup& assembly_type(const std::string& index) {
        return thermal_hydraulics().groups["assembly_types"].groups[index];
    }
    std::vector<double>& field(const std::string& index, const std::string& name) {
        return assembly_type(index).datasets[name].numbers;
    }

    // Renames assembly type group "1" to `name` and returns the diagnostics of the load.
    Diagnostics rejected_with_type_name(const std::string& name) {
        FixtureGroup& types = thermal_hydraulics().groups["assembly_types"];
        FixtureGroup renamed = std::move(types.groups.at("1"));
        types.groups.erase("1");
        types.groups.emplace(name, std::move(renamed));
        return rejected();
    }

    // Makes assembly type 0 a gas gap (§6) with the mole fractions `fractions`.
    void use_gas_gap(const FixtureDataset& fractions) {
        FixtureGroup& type = assembly_type("0");
        type.datasets["gap_model"] = string_scalar("gas");
        type.datasets.erase("gap_conductance");
        type.datasets["gap_width"] = float64_scalar(8e-5, "m");
        type.datasets["gap_gas_mole_fractions"] = fractions;
        type.datasets["fuel_emissivity"] = float64_scalar(0.8, "1");
        type.datasets["clad_emissivity"] = float64_scalar(0.8, "1");
    }

    // Runs each case on a fresh feedback 1 problem: the problem is rebuilt from the valid fixture
    // before each edit, so no case sees another's changes. The load must reject it with the
    // case's diagnostic.
    void expect_each_rejected(const std::vector<Rejection>& cases) {
        for (const Rejection& rejection : cases) {
            SCOPED_TRACE(rejection.name);
            problem() = make_valid_problem("library.h5");
            make_feedback();
            rejection.edit();
            const Diagnostics diagnostics = rejected();
            EXPECT_TRUE(reports(diagnostics, rejection)) << all_text(diagnostics);
        }
    }
};

bool has_message(const Diagnostics& diagnostics, std::string_view text) {
    return std::ranges::any_of(diagnostics,
                               [&](const Diagnostic& d) { return d.message.contains(text); });
}

// The index of the first diagnostic whose location starts with `prefix`; its size when none does.
std::ptrdiff_t first_at(const Diagnostics& diagnostics, std::string_view prefix) {
    return std::ranges::find_if(
               diagnostics, [&](const Diagnostic& d) { return d.location.starts_with(prefix); }) -
           diagnostics.begin();
}

// The value of an optional an ASSERT_TRUE has checked. The explicit check keeps clang-tidy's
// unchecked-optional-access rule satisfied; abort is unreachable.
template <class T> [[nodiscard]] const T& checked(const std::optional<T>& opt) {
    if (!opt.has_value()) {
        std::abort();
    }
    return *opt;
}

TEST_F(ThermalHydraulicsTest, ReadsTheFeedbackOneProblemField) {
    make_feedback();
    const Problem problem = accepted();
    const ProblemInput& input = problem.input;
    EXPECT_TRUE(input.coupling_options.feedback);

    ASSERT_TRUE(input.thermal_hydraulics.has_value());
    const ThermalHydraulicDescription& th = checked(input.thermal_hydraulics);
    EXPECT_EQ(th.channel_map, (std::vector<std::int64_t>{-1, -1, 0, -1, 1, -1}));
    EXPECT_EQ(th.first_heated_layer, 0U);
    EXPECT_EQ(th.last_heated_layer, 1U);
    EXPECT_DOUBLE_EQ(th.bypass_fraction, 0.02);
    EXPECT_DOUBLE_EQ(th.bypass_flow_area_m2, 0.004);
    EXPECT_DOUBLE_EQ(th.bypass_wetted_perimeter_m, 0.25);

    ASSERT_EQ(th.assembly_types.size(), 2U);
    const AssemblyType& type0 = th.assembly_types[0];
    EXPECT_EQ(type0.fuel_rod_count, 1U);
    EXPECT_EQ(type0.guide_tube_count, 0U);
    EXPECT_DOUBLE_EQ(type0.guide_tube_outer_radius_m, 0.006);
    EXPECT_DOUBLE_EQ(type0.fuel_rod.pellet_radius_m, 0.0041);
    EXPECT_DOUBLE_EQ(type0.fuel_rod.clad_inner_radius_m, 0.0042);
    EXPECT_DOUBLE_EQ(type0.fuel_rod.clad_outer_radius_m, 0.0048);
    ASSERT_EQ(type0.grid_losses.size(), 2U);
    EXPECT_DOUBLE_EQ(type0.grid_losses[0].elevation_m, 0.1);
    EXPECT_DOUBLE_EQ(type0.grid_losses[1].elevation_m, 0.3);
    EXPECT_DOUBLE_EQ(type0.grid_losses[1].loss_coefficient, 0.5);
    EXPECT_DOUBLE_EQ(type0.inlet_loss_coefficient, 0.5);
    EXPECT_DOUBLE_EQ(type0.outlet_loss_coefficient, 1.0);
    EXPECT_EQ(type0.fuel_rod.fuel_model, th::FuelConductivityModel::fink);
    EXPECT_DOUBLE_EQ(type0.fuel_rod.porosity,
                     1.0 - (10422.583 / th::uo2_theoretical_density_kg_per_m3()));
    EXPECT_EQ(type0.fuel_rod.clad_model, th::CladConductivityModel::matpro);
    EXPECT_DOUBLE_EQ(type0.fuel_rod.gap_conductance_w_per_m2_k, 5000.0);

    const AssemblyType& type1 = th.assembly_types[1];
    EXPECT_EQ(type1.fuel_rod_count, 2U);
    EXPECT_EQ(type1.guide_tube_count, 1U);

    const OperatingState& state = input.operating_state;
    EXPECT_DOUBLE_EQ(state.thermal_power_w, 1.0e6);
    EXPECT_TRUE(state.node_states.empty());
    ASSERT_TRUE(state.core_conditions.has_value());
    const CoreConditions& core = checked(state.core_conditions);
    EXPECT_DOUBLE_EQ(core.system_pressure_pa, 15.5e6);
    EXPECT_DOUBLE_EQ(core.inlet_temperature_k, 565.0);
    EXPECT_DOUBLE_EQ(core.core_flow_kg_per_s, 1200.0);
    EXPECT_DOUBLE_EQ(core.boron_ppm, 500.0);
}

TEST_F(ThermalHydraulicsTest, RequiresTheGroupWithFeedbackOne) {
    make_feedback();
    reactor().groups.erase("thermal_hydraulics");
    expect_one(rejected(), "/reactor/thermal_hydraulics", "group is required with feedback = 1");
}

TEST_F(ThermalHydraulicsTest, RejectsAStatedNodeStateWithFeedbackOne) {
    make_feedback();
    operating_state().datasets["doppler_temperature"] = float64_scalar(700.0, "K");
    EXPECT_TRUE(has_diagnostic(rejected(), "/operating_state/doppler_temperature",
                               "rejected with feedback 1"));
}

TEST_F(ThermalHydraulicsTest, RejectsACoupledFieldWithFeedbackZero) {
    operating_state().datasets["system_pressure"] = float64_scalar(15.5e6, "Pa");
    EXPECT_TRUE(
        has_diagnostic(rejected(), "/operating_state/system_pressure", "rejected with feedback 0"));
}

TEST_F(ThermalHydraulicsTest, RejectsANonSquareChannelNode) {
    make_feedback();
    // Position (1, 0) is 21.5 cm by 10 cm: not square.
    thermal_hydraulics().datasets["channel_map"].numbers = {-1.0, 0.0, 0.0, -1.0, 1.0, -1.0};
    const Diagnostics diagnostics = rejected();
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/thermal_hydraulics/channel_map",
                                     "position (1, 0)", "the channel node is not square"));
}

TEST_F(ThermalHydraulicsTest, RejectsAnExcludedHeatedNodeOfAChannel) {
    make_feedback();
    // Position (0, 0) is excluded from the map in both heated layers.
    thermal_hydraulics().datasets["channel_map"].numbers = {0.0, -1.0, 0.0, -1.0, 1.0, -1.0};
    const Diagnostics diagnostics = rejected();
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/thermal_hydraulics/channel_map",
                                     "position (0, 0, 0)",
                                     "a heated layer of the channel is excluded"));
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/thermal_hydraulics/channel_map",
                                     "position (0, 0, 1)",
                                     "a heated layer of the channel is excluded"));
}

TEST_F(ThermalHydraulicsTest, RejectsANonPositiveFlowArea) {
    make_feedback();
    // Rods of clad outer radius 6 cm fill the 10 cm pitch of type 0 at position (2, 0).
    assembly_type("0").datasets["clad_outer_radius"] = float64_scalar(0.06, "m");
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/reactor/thermal_hydraulics/assembly_types/0",
                                     "assembly type 0",
                                     "the flow area at position (2, 0) is not positive"));
}

TEST_F(ThermalHydraulicsTest, RejectsAGridElevationOutsideTheHeatedLength) {
    make_feedback();
    // The heated length is 0 to 0.5 m.
    field("0", "grid_elevation") = {0.1, 0.6};
    EXPECT_TRUE(has_entry_diagnostic(rejected(),
                                     "/reactor/thermal_hydraulics/assembly_types/0/grid_elevation",
                                     "assembly type 0 index 1", "is not finite and within"));
}

// The heat transfer in slow flow holds for 1.25 to 1.50 (TM §16.3).
TEST_F(ThermalHydraulicsTest, TheRodPitchIsOptionalAndHasARange) {
    make_feedback();
    FixtureDataset& pitch = assembly_type("0").datasets["rod_pitch"];
    pitch = float64_scalar(1.3 * 0.0096, "m");
    const Problem problem = accepted();
    const auto& types = checked(problem.input.thermal_hydraulics).assembly_types;
    EXPECT_DOUBLE_EQ(types[0].rod_pitch_m.value_or(0.0), 1.3 * 0.0096);
    EXPECT_FALSE(types[1].rod_pitch_m.has_value());
    pitch = float64_scalar(1.6 * 0.0096, "m");
    EXPECT_TRUE(has_diagnostic(rejected(), "/reactor/thermal_hydraulics/assembly_types/0/rod_pitch",
                               "times the diameter of the rods"));
}

TEST_F(ThermalHydraulicsTest, RejectsAnAssemblyTypeNoChannelUses) {
    make_feedback();
    // A type group holds datasets only; copying them avoids copying the recursive group type.
    thermal_hydraulics().groups["assembly_types"].groups["2"].datasets =
        assembly_type("0").datasets;
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/reactor/thermal_hydraulics/assembly_types/2",
                                     "assembly type 2",
                                     "no channel position uses the assembly type"));
}

TEST_F(ThermalHydraulicsTest, RejectsAnAssemblyTypeNameThatIsNotAZeroPaddedIndex) {
    make_feedback();
    expect_one(rejected_with_type_name("01"), "/reactor/thermal_hydraulics/assembly_types/01",
               "not an assembly type index 0 to 1");
}

TEST_F(ThermalHydraulicsTest, RejectsANonNumericAssemblyTypeName) {
    make_feedback();
    expect_one(rejected_with_type_name("x"), "/reactor/thermal_hydraulics/assembly_types/x",
               "not an assembly type index 0 to 1");
}

TEST_F(ThermalHydraulicsTest, RejectsAnAssemblyTypeNameOutsideTheCount) {
    make_feedback();
    expect_one(rejected_with_type_name("2"), "/reactor/thermal_hydraulics/assembly_types/2",
               "not an assembly type index 0 to 1");
}

TEST_F(ThermalHydraulicsTest, RequiresTheBypassAreaWhenBypassed) {
    make_feedback();
    thermal_hydraulics().datasets.erase("bypass_flow_area");
    EXPECT_TRUE(has_diagnostic(rejected(), "/reactor/thermal_hydraulics/bypass_flow_area",
                               "required when bypass_fraction > 0"));
}

TEST_F(ThermalHydraulicsTest, RejectsTheBypassAreaWithoutBypass) {
    make_feedback();
    thermal_hydraulics().datasets["bypass_fraction"] = float64_scalar(0.0, "1");
    EXPECT_TRUE(has_diagnostic(rejected(), "/reactor/thermal_hydraulics/bypass_flow_area",
                               "rejected unless bypass_fraction > 0"));
}

TEST_F(ThermalHydraulicsTest, RejectsModelDependentMembersOfTheWrongModel) {
    make_feedback();
    assembly_type("0").datasets["fuel_conductivity_model"] = string_scalar("constant");
    const Diagnostics diagnostics = rejected();
    EXPECT_TRUE(has_diagnostic(diagnostics,
                               "/reactor/thermal_hydraulics/assembly_types/0/fuel_density",
                               "rejected unless fuel_conductivity_model = fink or neacrp"));
    EXPECT_TRUE(has_diagnostic(diagnostics,
                               "/reactor/thermal_hydraulics/assembly_types/0/fuel_conductivity",
                               "required when fuel_conductivity_model = constant"));
}

TEST_F(ThermalHydraulicsTest, RejectsAnInletTemperatureAtOrAboveSaturation) {
    make_feedback();
    // The saturation temperature at 15.5 MPa is about 618 K.
    operating_state().datasets["inlet_temperature"] = float64_scalar(630.0, "K");
    EXPECT_TRUE(has_message(rejected(), "is not below the saturation temperature"));
}

TEST_F(ThermalHydraulicsTest, RejectsASystemPressureOutOfRange) {
    make_feedback();
    operating_state().datasets["system_pressure"] = float64_scalar(20.5e6, "Pa");
    EXPECT_TRUE(has_location(rejected(), "/operating_state/system_pressure"));
}

TEST_F(ThermalHydraulicsTest, TreatsAnInvalidFeedbackAsZero) {
    set_option("feedback", integer_scalar(2));
    expect_one(rejected(), "/settings/feedback", "value 2 is not 0 or 1");
}

TEST_F(ThermalHydraulicsTest, ReportsSettingsBeforeThermalHydraulicsBeforeOperatingState) {
    set_option("feedback", integer_scalar(1));
    set_option("allow_table_clamps", integer_scalar(5));
    const Diagnostics diagnostics = rejected();
    const std::ptrdiff_t settings = first_at(diagnostics, "/settings");
    const std::ptrdiff_t group = first_at(diagnostics, "/reactor/thermal_hydraulics");
    const std::ptrdiff_t state = first_at(diagnostics, "/operating_state");
    EXPECT_LT(settings, group) << all_text(diagnostics);
    EXPECT_LT(group, state) << all_text(diagnostics);
}

// A coupling option holding a float64 value; settings carry no units (§1).
FixtureDataset option_number(double value) {
    return FixtureDataset{.type = FixtureType::float64,
                          .shape = {},
                          .numbers = {value},
                          .strings = {},
                          .attributes = {}};
}

TEST_F(ThermalHydraulicsTest, CouplingOptionsTakeTheContractDefaults) {
    const CouplingOptions options = accepted().input.coupling_options;
    EXPECT_FALSE(options.feedback);
    EXPECT_EQ(options.field_tolerance, 5e-4);
    EXPECT_EQ(options.fuel_rod_tolerance_k, 1e-3);
    EXPECT_EQ(options.channel_tolerance, 1e-10);
    EXPECT_EQ(options.initial_power_shape, InitialPowerShape::cosine);
    EXPECT_EQ(options.power_relaxation, 1.0);
    EXPECT_EQ(options.inlet_flow_split, th::InletFlowSplit::equal_pressure_drop);
    EXPECT_EQ(options.friction_coefficient, 0.184);
    EXPECT_EQ(options.friction_exponent, 0.2);
    EXPECT_EQ(options.direct_heating_fraction, 0.038);
    EXPECT_EQ(options.doppler_weight, 0.42);
    EXPECT_EQ(options.pellet_rings, 20);
    EXPECT_EQ(options.clad_rings, 4);
}

TEST_F(ThermalHydraulicsTest, ReadsEveryCouplingOptionSetToAValidValue) {
    make_feedback();
    set_option("field_tolerance", option_number(1e-10));
    set_option("fuel_rod_tolerance", option_number(1e-9));
    set_option("channel_tolerance", option_number(1e-12));
    set_option("initial_power_shape", string_scalar("flat"));
    set_option("power_relaxation", option_number(0.5));
    set_option("inlet_flow_split", string_scalar("uniform_mass_flux"));
    set_option("friction_coefficient", option_number(0.204));
    set_option("friction_exponent", option_number(0.0));
    set_option("direct_heating_fraction", option_number(0.0));
    set_option("doppler_weight", option_number(1.0));
    set_option("pellet_rings", integer_scalar(5));
    set_option("clad_rings", integer_scalar(1));

    const CouplingOptions options = accepted().input.coupling_options;
    EXPECT_TRUE(options.feedback);
    EXPECT_EQ(options.field_tolerance, 1e-10);
    EXPECT_EQ(options.fuel_rod_tolerance_k, 1e-9);
    EXPECT_EQ(options.channel_tolerance, 1e-12);
    EXPECT_EQ(options.initial_power_shape, InitialPowerShape::flat);
    EXPECT_EQ(options.power_relaxation, 0.5);
    EXPECT_EQ(options.inlet_flow_split, th::InletFlowSplit::uniform_mass_flux);
    EXPECT_EQ(options.friction_coefficient, 0.204);
    EXPECT_EQ(options.friction_exponent, 0.0);
    EXPECT_EQ(options.direct_heating_fraction, 0.0);
    EXPECT_EQ(options.doppler_weight, 1.0);
    EXPECT_EQ(options.pellet_rings, 5);
    EXPECT_EQ(options.clad_rings, 1);
}

// One value just outside each coupling option's rule (§8); each is one diagnostic at the option.
TEST_F(ThermalHydraulicsTest, RejectsEachCouplingOptionOutsideItsRule) {
    make_feedback();
    const auto expect_rejected = [&](std::string_view name, FixtureDataset value,
                                     std::string_view message) {
        SCOPED_TRACE(name);
        set_option(name, std::move(value));
        expect_one(rejected(), "/settings/" + std::string(name), message);
        clear_option(name);
    };
    expect_rejected("field_tolerance", option_number(0.0), "is not finite and positive");
    expect_rejected("fuel_rod_tolerance", option_number(-1.0), "is not finite and positive");
    expect_rejected("channel_tolerance", option_number(not_a_number), "is not finite and positive");
    expect_rejected("power_relaxation", option_number(0.0), "is not in (0, 1]");
    expect_rejected("power_relaxation", option_number(1.5), "is not in (0, 1]");
    expect_rejected("friction_coefficient", option_number(0.0), "is not finite and positive");
    expect_rejected("friction_exponent", option_number(-0.1), "is not finite and non-negative");
    expect_rejected("direct_heating_fraction", option_number(1.0), "is not in [0, 1)");
    expect_rejected("doppler_weight", option_number(1.1), "is not in [0, 1]");
    expect_rejected("pellet_rings", integer_scalar(0), "is not at least 1");
    expect_rejected("clad_rings", integer_scalar(0), "is not at least 1");
    expect_rejected("initial_power_shape", string_scalar("linear"), "expected cosine or flat");
    expect_rejected("inlet_flow_split", string_scalar("magic"),
                    "expected equal_pressure_drop or uniform_mass_flux");
}

TEST_F(ThermalHydraulicsTest, RequiresTheGasGapMembersWithTheGasModel) {
    make_feedback();
    FixtureGroup& type = assembly_type("0");
    type.datasets["gap_model"] = string_scalar("gas");
    type.datasets.erase("gap_conductance");
    type.datasets["gap_gas_mole_fractions"] = float64_array({1.0, 0.0, 0.0, 0.0, 0.0}, {5}, "1");
    type.datasets["fuel_emissivity"] = float64_scalar(0.8, "1");
    type.datasets["clad_emissivity"] = float64_scalar(0.8, "1");
    expect_one(rejected(), "/reactor/thermal_hydraulics/assembly_types/0/gap_width",
               "dataset is required when gap_model = gas");
}

TEST_F(ThermalHydraulicsTest, RejectsGasMoleFractionsThatDoNotSumToOne) {
    make_feedback();
    FixtureGroup& type = assembly_type("0");
    type.datasets["gap_model"] = string_scalar("gas");
    type.datasets.erase("gap_conductance");
    type.datasets["gap_width"] = float64_scalar(8e-5, "m");
    type.datasets["gap_gas_mole_fractions"] = float64_array({0.9, 0.0, 0.0, 0.0, 0.0}, {5}, "1");
    type.datasets["fuel_emissivity"] = float64_scalar(0.8, "1");
    type.datasets["clad_emissivity"] = float64_scalar(0.8, "1");
    expect_one(rejected(), "/reactor/thermal_hydraulics/assembly_types/0/gap_gas_mole_fractions",
               "the mole fractions sum to 0.9, not 1");
}

TEST_F(ThermalHydraulicsTest, RejectsEachInvalidThermalHydraulicMember) {
    expect_each_rejected({
        {.name = "FirstLayerAboveLast",
         .edit =
             [this] {
                 thermal_hydraulics().datasets["first_heated_layer"] = integer_scalar(1);
                 thermal_hydraulics().datasets["last_heated_layer"] = integer_scalar(0);
             },
         .location = "/reactor/thermal_hydraulics/last_heated_layer",
         .message = "layers 1 and 0 are not 0 <= first <= last < 2"},
        {.name = "NegativeFirstLayer",
         .edit =
             [this] { thermal_hydraulics().datasets["first_heated_layer"] = integer_scalar(-1); },
         .location = "/reactor/thermal_hydraulics/last_heated_layer",
         .message = "layers -1 and 1 are not 0 <= first <= last < 2"},
        {.name = "LastLayerAboveTheReactor",
         .edit = [this] { thermal_hydraulics().datasets["last_heated_layer"] = integer_scalar(2); },
         .location = "/reactor/thermal_hydraulics/last_heated_layer",
         .message = "layers 0 and 2 are not 0 <= first <= last < 2"},
        {.name = "NoAssemblyType",
         .edit = [this] { thermal_hydraulics().groups["assembly_types"].groups.clear(); },
         .location = "/reactor/thermal_hydraulics/assembly_types",
         .message = "no assembly type; at least one is required"},
        {.name = "ChannelEntryAboveTheTypeCount",
         .edit = [this] { thermal_hydraulics().datasets["channel_map"].numbers[0] = 7.0; },
         .location = "/reactor/thermal_hydraulics/channel_map",
         .message = "7 is not -1 or an assembly type index 0 to 1",
         .entry = "position (0, 0)"},
        {.name = "ChannelEntryBelowMinusOne",
         .edit = [this] { thermal_hydraulics().datasets["channel_map"].numbers[1] = -2.0; },
         .location = "/reactor/thermal_hydraulics/channel_map",
         .message = "-2 is not -1 or an assembly type index 0 to 1",
         .entry = "position (1, 0)"},
        {.name = "NoChannel",
         .edit =
             [this] {
                 thermal_hydraulics().datasets["channel_map"].numbers = {-1.0, -1.0, -1.0,
                                                                         -1.0, -1.0, -1.0};
             },
         .location = "/reactor/thermal_hydraulics/channel_map",
         .message = "no channel; at least one value is an assembly type index"},
        {.name = "WettedPerimeterRequiredWhenBypassed",
         .edit = [this] { thermal_hydraulics().datasets.erase("bypass_wetted_perimeter"); },
         .location = "/reactor/thermal_hydraulics/bypass_wetted_perimeter",
         .message = "dataset is required when bypass_fraction > 0"},
        {.name = "BypassFractionAboveTheRange",
         .edit =
             [this] {
                 thermal_hydraulics().datasets["bypass_fraction"] = float64_scalar(1.0, "1");
             },
         .location = "/reactor/thermal_hydraulics/bypass_fraction",
         .message = "is not in [0, 1)"},
        {.name = "GridLossLengthDiffersFromElevation",
         .edit =
             [this] {
                 assembly_type("0").datasets["grid_loss_coefficient"] =
                     float64_array({0.5}, {1}, "1");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/grid_loss_coefficient",
         .message = "length 1 is not the length 2 of grid_elevation"},
        {.name = "GridElevationLengthDiffersFromLoss",
         .edit =
             [this] {
                 assembly_type("0").datasets["grid_elevation"] = float64_array({0.1}, {1}, "m");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/grid_loss_coefficient",
         .message = "length 2 is not the length 1 of grid_elevation"},
        {.name = "GridElevationTwoDimensional",
         .edit =
             [this] {
                 assembly_type("0").datasets["grid_elevation"] =
                     float64_array({0.1, 0.3}, {1, 2}, "m");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/grid_elevation",
         .message = "shape [1, 2] is not one-dimensional"},
        {.name = "NegativeGridLoss",
         .edit = [this] { field("0", "grid_loss_coefficient") = {0.5, -0.5}; },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/grid_loss_coefficient",
         .message = "-0.5 is not finite and non-negative",
         .entry = "assembly type 0 index 1"},
        {.name = "NegativeInletLoss",
         .edit =
             [this] {
                 assembly_type("0").datasets["inlet_loss_coefficient"] = float64_scalar(-0.1, "1");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/inlet_loss_coefficient",
         .message = "is not finite and non-negative"},
        {.name = "FuelRodCountZero",
         .edit = [this] { assembly_type("0").datasets["fuel_rod_count"] = integer_scalar(0); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_rod_count",
         .message = "value 0 is not at least 1"},
        {.name = "GuideTubeCountNegative",
         .edit = [this] { assembly_type("0").datasets["guide_tube_count"] = integer_scalar(-1); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/guide_tube_count",
         .message = "value -1 is not at least 0"},
        {.name = "PelletRadiusAboveTheClad",
         .edit =
             [this] { assembly_type("0").datasets["pellet_radius"] = float64_scalar(0.0043, "m"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/clad_outer_radius",
         .message = "are not pellet <= clad inner < clad outer"},
        {.name = "CladInnerRadiusNotBelowTheOuter",
         .edit =
             [this] {
                 assembly_type("0").datasets["clad_inner_radius"] = float64_scalar(0.0048, "m");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/clad_outer_radius",
         .message = "are not pellet <= clad inner < clad outer"},
        {.name = "UnknownFuelConductivityModel",
         .edit =
             [this] {
                 assembly_type("0").datasets["fuel_conductivity_model"] = string_scalar("finkk");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_conductivity_model",
         .message = "unknown fuel conductivity model 'finkk'; expected fink, neacrp or constant"},
        {.name = "UnknownCladConductivityModel",
         .edit =
             [this] {
                 assembly_type("0").datasets["clad_conductivity_model"] = string_scalar("matpr0");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/clad_conductivity_model",
         .message = "unknown clad conductivity model 'matpr0'; expected matpro or constant"},
        {.name = "UnknownGapModel",
         .edit = [this] { assembly_type("0").datasets["gap_model"] = string_scalar("gas0"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_model",
         .message = "unknown gap model 'gas0'; expected constant or gas"},
        {.name = "FuelDensityBelowTheRange",
         .edit =
             [this] {
                 assembly_type("0").datasets["fuel_density"] =
                     float64_scalar(0.5 * th::uo2_theoretical_density_kg_per_m3(), "kg m^-3");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_density",
         .message = "is not in (0.6 rho_TD, rho_TD]"},
        {.name = "FuelDensityAboveTheRange",
         .edit =
             [this] {
                 assembly_type("0").datasets["fuel_density"] =
                     float64_scalar(1.01 * th::uo2_theoretical_density_kg_per_m3(), "kg m^-3");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_density",
         .message = "is not in (0.6 rho_TD, rho_TD]"},
        {.name = "FuelDensityRequiredWithFink",
         .edit = [this] { assembly_type("0").datasets.erase("fuel_density"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_density",
         .message = "dataset is required when fuel_conductivity_model = fink or neacrp"},
        {.name = "FuelConductivityRejectedWithFink",
         .edit =
             [this] {
                 assembly_type("0").datasets["fuel_conductivity"] =
                     float64_scalar(3.0, "W m^-1 K^-1");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_conductivity",
         .message = "dataset is rejected unless fuel_conductivity_model = constant"},
        {.name = "CladConductivityRequiredWithConstant",
         .edit =
             [this] {
                 assembly_type("0").datasets["clad_conductivity_model"] = string_scalar("constant");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/clad_conductivity",
         .message = "dataset is required when clad_conductivity_model = constant"},
        {.name = "CladConductivityRejectedWithMatpro",
         .edit =
             [this] {
                 assembly_type("0").datasets["clad_conductivity"] =
                     float64_scalar(20.0, "W m^-1 K^-1");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/clad_conductivity",
         .message = "dataset is rejected unless clad_conductivity_model = constant"},
        {.name = "GapConductanceRequiredWithConstant",
         .edit = [this] { assembly_type("0").datasets.erase("gap_conductance"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_conductance",
         .message = "dataset is required when gap_model = constant"},
        {.name = "GapConductanceRejectedWithGas",
         .edit =
             [this] {
                 use_gas_gap(float64_array({1.0, 0.0, 0.0, 0.0, 0.0}, {5}, "1"));
                 assembly_type("0").datasets["gap_conductance"] =
                     float64_scalar(5000.0, "W m^-2 K^-1");
             },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_conductance",
         .message = "dataset is rejected unless gap_model = constant"},
        {.name = "GapWidthRejectedWithConstant",
         .edit = [this] { assembly_type("0").datasets["gap_width"] = float64_scalar(8e-5, "m"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_width",
         .message = "dataset is rejected unless gap_model = gas"},
        {.name = "FuelEmissivityRejectedWithConstant",
         .edit =
             [this] { assembly_type("0").datasets["fuel_emissivity"] = float64_scalar(0.8, "1"); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/fuel_emissivity",
         .message = "dataset is rejected unless gap_model = gas"},
        {.name = "GasMoleFractionNotFinite",
         .edit =
             [this] { use_gas_gap(float64_array({not_a_number, 0.0, 0.0, 0.0, 0.0}, {5}, "1")); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_gas_mole_fractions",
         .message = "a mole fraction is not finite and non-negative"},
        {.name = "GasMoleFractionNegative",
         .edit = [this] { use_gas_gap(float64_array({-0.5, 1.5, 0.0, 0.0, 0.0}, {5}, "1")); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_gas_mole_fractions",
         .message = "a mole fraction is not finite and non-negative"},
        {.name = "GasMoleFractionCountWrong",
         .edit = [this] { use_gas_gap(float64_array({0.25, 0.25, 0.25, 0.25}, {4}, "1")); },
         .location = "/reactor/thermal_hydraulics/assembly_types/0/gap_gas_mole_fractions",
         .message = "shape [4] is not [5]"},
    });
}

TEST_F(ThermalHydraulicsTest, RejectsEachInvalidOperatingStateMember) {
    expect_each_rejected({
        {.name = "InletTemperatureBelowTheMinimum",
         .edit =
             [this] {
                 operating_state().datasets["inlet_temperature"] = float64_scalar(200.0, "K");
             },
         .location = "/operating_state/inlet_temperature",
         .message = "is not finite and at least 273.15 K"},
        {.name = "InletTemperatureNotANumber",
         .edit =
             [this] {
                 operating_state().datasets["inlet_temperature"] =
                     float64_scalar(not_a_number, "K");
             },
         .location = "/operating_state/inlet_temperature",
         .message = "is not finite and at least 273.15 K"},
        {.name = "CoreFlowZero",
         .edit =
             [this] { operating_state().datasets["core_flow"] = float64_scalar(0.0, "kg s^-1"); },
         .location = "/operating_state/core_flow",
         .message = "is not finite and positive"},
        {.name = "CoreFlowNegative",
         .edit =
             [this] { operating_state().datasets["core_flow"] = float64_scalar(-1.0, "kg s^-1"); },
         .location = "/operating_state/core_flow",
         .message = "is not finite and positive"},
        {.name = "CoreFlowNotANumber",
         .edit =
             [this] {
                 operating_state().datasets["core_flow"] = float64_scalar(not_a_number, "kg s^-1");
             },
         .location = "/operating_state/core_flow",
         .message = "is not finite and positive"},
    });
}

} // namespace
} // namespace nts::test
