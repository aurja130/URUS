// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The rod banks of the problem input (docs/contracts/problem_input.md §6a, §9 and §10 items 10,
// 12 and 13): how a bank and the rod bank positions are read, the diagnostics of their defects,
// the library coverage of rodded compositions, and their use in §5.

#include "nts/io/problem.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "library_fixture.hpp"
#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace {

using nts::Problem;
using nts::RodBank;
using nts::test::all_text;
using nts::test::FixtureAxis;
using nts::test::FixtureDataset;
using nts::test::FixtureExternalLink;
using nts::test::FixtureGroup;
using nts::test::FixtureSet;
using nts::test::FixtureType;
using nts::test::float64_array;
using nts::test::float64_scalar;
using nts::test::has_diagnostic;
using nts::test::has_entry_diagnostic;
using nts::test::has_location;
using nts::test::integer_scalar;
using nts::test::make_valid_v2_fixture;
using nts::test::ProblemTest;
using nts::test::string_array;
using nts::test::string_scalar;

constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();

// The rod bank "AIC" at assembly position (1, 0), the fuel column of the valid problem: one zone of
// 30 cm, rodded into input composition 1 (composition 0 is fuel), with the default flux weighting
// factor. Its tip is at 20 cm at step zero, one step is 1.5 cm, and it has 200 steps.
FixtureGroup aic_bank() {
    FixtureGroup bank;
    bank.datasets["name"] = string_scalar("AIC");
    FixtureDataset positions;
    positions.type = FixtureType::int64;
    positions.shape = {1, 2};
    positions.numbers = {1.0, 0.0};
    bank.datasets["assembly_positions"] = positions;
    bank.datasets["step_length"] = float64_scalar(1.5, "cm");
    bank.datasets["tip_elevation_at_step_zero"] = float64_scalar(20.0, "cm");
    bank.datasets["maximum_step"] = float64_scalar(200.0, "1");
    bank.datasets["zone_length"] = float64_array({30.0}, {1}, "cm");
    FixtureDataset rodded;
    rodded.type = FixtureType::int64;
    rodded.shape = {1, 2};
    rodded.numbers = {1.0, -1.0};
    bank.datasets["rodded_composition"] = rodded;
    return bank;
}

// The node states of the valid grid [nz][ny][nx] = [2][2][3]: `inside` at each position, NaN at
// the excluded positions 0 and 6, and `overrides` (position -> value) elsewhere.
std::vector<double> node_array(double inside, std::size_t position, double value) {
    std::vector<double> values(12, inside);
    values[0] = not_a_number;
    values[6] = not_a_number;
    values.at(position) = value;
    return values;
}

// The node position of (i, j, k) on the valid grid, as the index of the state arrays.
constexpr std::size_t partly_rodded_node = 7; // (1, 0, 1): the upper layer of the bank column

template <typename Diagnostics>
void expect_at(const Diagnostics& diagnostics, std::string_view location,
               std::string_view message) {
    EXPECT_TRUE(has_diagnostic(diagnostics, location, message))
        << "expected '" << message << "' at " << location << "\n"
        << all_text(diagnostics);
}

template <typename Diagnostics>
void expect_entry(const Diagnostics& diagnostics, std::string_view location, std::string_view entry,
                  std::string_view message) {
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, location, entry, message))
        << "expected '" << message << "' at " << location << " entry " << entry << "\n"
        << all_text(diagnostics);
}

class RodTest : public ProblemTest {
protected:
    // Bank 0 is the AIC bank of `aic_bank`, and the rod bank position is `steps`.
    void rod_bank_at(double steps) {
        reactor().groups["rod_banks"].groups["0"] = aic_bank();
        control_signals().datasets["rod_bank_position"] = float64_array({steps}, {1}, "1");
    }

    // Input composition 1 (the reflector) is bound to a copy of test_set whose fuel_temperature
    // axis ends at 650 K, so that 700 K is in test_set and out of rod_set. When `invalid`, the
    // reflector of rod_set is invalid in every state.
    void bind_rod_set(bool invalid = false) {
        FixtureSet rod = library().sets.front();
        rod.name = "rod_set";
        for (FixtureAxis& axis : rod.axes) {
            if (axis.name == "fuel_temperature") {
                axis.points = {600.0, 650.0};
            }
        }
        const std::size_t states = rod.state_count();
        if (invalid) {
            for (std::size_t s = 0; s < states; ++s) {
                rod.valid[states + s] = 0; // composition 1 is the reflector
            }
        }
        library().sets.push_back(rod);
        reactor().groups["compositions"].datasets["library_set"] =
            string_array({"test_set", "rod_set"});
    }

    // The Doppler temperature of every node is 620 K, inside the fuel_temperature axes of
    // test_set and rod_set, except the node `position` which is `value`.
    void fuel_temperature(std::size_t position, double value) {
        operating_state().datasets["doppler_temperature"] =
            float64_array(node_array(620.0, position, value), {2, 2, 3}, "K");
    }
};

// ----- Reading a bank -----------------------------------------------------------------------

// A position of 10 steps puts the tip at 35 cm, so the zone covers 35 to 65 cm and the upper layer
// (20 to 50 cm) is partly rodded; the bank's maximum step of 200 bounds the position from above.
TEST_F(RodTest, ReadsTheRodBankAsUsed) {
    rod_bank_at(10.0);

    const Problem loaded = accepted();
    ASSERT_EQ(loaded.input.rod_banks.size(), 1U);
    const RodBank& bank = loaded.input.rod_banks[0];
    EXPECT_EQ(bank.name, "AIC");
    EXPECT_EQ(bank.assembly_positions, (std::vector<std::array<std::size_t, 2>>{{1, 0}}));
    EXPECT_EQ(bank.step_length_cm, 1.5);
    EXPECT_EQ(bank.tip_elevation_at_step_zero_cm, 20.0);
    EXPECT_EQ(bank.maximum_step, 200.0);
    EXPECT_EQ(bank.zone_length_cm, (std::vector<double>{30.0}));
    EXPECT_EQ(bank.rodded_composition, (std::vector<std::vector<std::int64_t>>{{1, -1}}));
    EXPECT_EQ(bank.flux_weighting_factor, (std::vector<std::array<double, 2>>{{1.0, 1.0}}));
    EXPECT_EQ(loaded.input.control_signals.rod_bank_position, (std::vector<double>{10.0}));
}

TEST_F(RodTest, ReadsNoRodBanksWhenTheReactorHasNone) {
    const Problem loaded = accepted();
    EXPECT_TRUE(loaded.input.rod_banks.empty());
    EXPECT_TRUE(loaded.input.control_signals.rod_bank_position.empty());
}

// ----- Item 10: the rod banks ---------------------------------------------------------------

TEST_F(RodTest, RejectsAGapInTheBankGroupNames) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    reactor().groups["rod_banks"].groups["2"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_at(rejected(), "/reactor/rod_banks",
              "the rod bank groups are not named 0 to B-1 without gaps");
}

TEST_F(RodTest, RejectsANonNumericBankGroupName) {
    reactor().groups["rod_banks"].groups["x"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/x",
              "not a rod bank group; the groups are named 0 to B-1");
}

TEST_F(RodTest, RejectsAnEmptyRodBanksGroup) {
    reactor().groups["rod_banks"];
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks", "no rod bank group; B >= 1 groups are required");
}

TEST_F(RodTest, RejectsAnUnknownMemberOfABank) {
    FixtureGroup bank = aic_bank();
    bank.datasets["extra"] = float64_scalar(1.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/extra",
              "not a member of the problem input contract");
}

TEST_F(RodTest, RejectsAnEmptyBankName) {
    FixtureGroup bank = aic_bank();
    bank.datasets["name"] = string_scalar("");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/name", "the name is empty");
}

TEST_F(RodTest, RejectsADuplicateBankName) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    FixtureGroup second = aic_bank();
    second.datasets["assembly_positions"].numbers = {2.0, 1.0};
    reactor().groups["rod_banks"].groups["1"] = std::move(second);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_at(rejected(), "/reactor/rod_banks/1/name", "name 'AIC' is already used by rod bank 0");
}

TEST_F(RodTest, RejectsAnAssemblyPositionOutsideTheReactor) {
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].numbers = {3.0, 0.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/assembly_positions", "rod bank 0 index 0",
                 "position (3, 0) is outside the 3 by 2 reactor");
}

TEST_F(RodTest, RejectsAnAssemblyPositionThatHoldsNoNode) {
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].numbers = {0.0, 0.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/assembly_positions", "rod bank 0 index 0",
                 "position (0, 0) holds no node");
}

TEST_F(RodTest, RejectsAnAssemblyPositionSharedByTwoBanks) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    FixtureGroup second = aic_bank();
    second.datasets["name"] = string_scalar("B4C");
    reactor().groups["rod_banks"].groups["1"] = std::move(second);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/1/assembly_positions", "rod bank 1 index 0",
                 "position (1, 0) is already in rod bank 0");
}

TEST_F(RodTest, RejectsAZoneLengthOfTheWrongShape) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({30.0}, {1, 1}, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/zone_length",
              "shape [1, 1] is not [Z] with Z >= 1");
}

TEST_F(RodTest, RejectsANonPositiveZoneLength) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({0.0}, {1}, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/zone_length", "rod bank 0 zone 0",
                 "0 cm is not finite and positive");
}

TEST_F(RodTest, RejectsARoddedCompositionOfTheWrongShape) {
    FixtureGroup bank = aic_bank();
    bank.datasets["rodded_composition"].shape = {1, 3};
    bank.datasets["rodded_composition"].numbers = {1.0, -1.0, -1.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/rodded_composition", "shape [1, 3] is not [1][2]");
}

TEST_F(RodTest, RejectsARoddedCompositionOutsideTheInputCompositions) {
    FixtureGroup bank = aic_bank();
    bank.datasets["rodded_composition"].numbers = {1.0, -2.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/rodded_composition",
                 "rod bank 0 zone 0 input composition 1",
                 "-2 is not -1 or an input composition index in [0, 2)");
}

TEST_F(RodTest, RejectsAFluxWeightingFactorOfTheWrongShape) {
    FixtureGroup bank = aic_bank();
    bank.datasets["flux_weighting_factor"] = float64_array({1.0}, {1, 1}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/flux_weighting_factor",
              "shape [1, 1] is not [1][2]");
}

// The cusping correction (contract §8): on by itself with banks, a nodal kernel and no factors.
TEST_F(RodTest, TheCuspingCorrectionIsOnWhereItCanBe) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");
    settings().datasets["kernel"] = string_scalar("hybrid");
    EXPECT_TRUE(accepted().input.solver_options.cusping_correction);
    settings().datasets["cusping_correction"] = integer_scalar(0);
    EXPECT_FALSE(accepted().input.solver_options.cusping_correction);

    const std::string at = "/settings/cusping_correction";
    settings().datasets["cusping_correction"] = integer_scalar(1);
    settings().datasets["cusping_meshes"] = integer_scalar(20);
    EXPECT_EQ(accepted().input.solver_options.cusping_meshes, 20);
    settings().datasets["cusping_meshes"] = integer_scalar(0);
    EXPECT_FALSE(rejected().empty());
    settings().datasets.erase("cusping_meshes");
    settings().datasets["kernel"] = string_scalar("finite_difference");
    expect_at(rejected(), at, "needs a nodal kernel");
    settings().datasets["kernel"] = string_scalar("hybrid");
    FixtureDataset& factor =
        reactor().groups["rod_banks"].groups["0"].datasets["flux_weighting_factor"];
    factor = float64_array({1.0, 1.0}, {1, 2}, "1");
    expect_at(rejected(), at, "a correction by hand");
    settings().datasets.erase("cusping_correction");
    EXPECT_FALSE(accepted().input.solver_options.cusping_correction);
    reactor().groups.erase("rod_banks");
    control_signals().datasets.erase("rod_bank_position");
    settings().datasets["cusping_correction"] = integer_scalar(1);
    expect_at(rejected(), at, "needs rod banks");
}

TEST_F(RodTest, RejectsFluxWeightingFactorsOutsideZeroToOne) {
    FixtureGroup bank = aic_bank();
    bank.datasets["flux_weighting_factor"] = float64_array({0.0, 1.5}, {1, 2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    const auto diagnostics = rejected();
    expect_entry(diagnostics, "/reactor/rod_banks/0/flux_weighting_factor",
                 "rod bank 0 zone 0 group 1", "0 1 is not in (0, 1]");
    expect_entry(diagnostics, "/reactor/rod_banks/0/flux_weighting_factor",
                 "rod bank 0 zone 0 group 2", "1.5 1 is not in (0, 1]");
}

TEST_F(RodTest, RejectsANotANumberFluxWeightingFactor) {
    FixtureGroup bank = aic_bank();
    bank.datasets["flux_weighting_factor"] = float64_array({not_a_number, 1.0}, {1, 2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/flux_weighting_factor",
                 "rod bank 0 zone 0 group 1", "nan 1 is not in (0, 1]");
}

TEST_F(RodTest, RejectsANonPositiveStepLength) {
    FixtureGroup bank = aic_bank();
    bank.datasets["step_length"] = float64_scalar(-1.5, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/step_length", "-1.5 cm is not finite and positive");
}

TEST_F(RodTest, RejectsANonPositiveMaximumStep) {
    FixtureGroup bank = aic_bank();
    bank.datasets["maximum_step"] = float64_scalar(0.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/maximum_step", "0 1 is not finite and positive");
}

TEST_F(RodTest, RejectsANonFiniteTipElevation) {
    FixtureGroup bank = aic_bank();
    bank.datasets["tip_elevation_at_step_zero"] = float64_scalar(not_a_number, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/tip_elevation_at_step_zero",
              "nan cm is not finite");
}

// ----- Item 12: the rod bank positions ------------------------------------------------------

TEST_F(RodTest, RejectsMissingRodBankPositionsWithBanks) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    control_signals();

    expect_at(rejected(), "/control_signals/rod_bank_position",
              "dataset is missing; required with rod banks");
}

TEST_F(RodTest, RejectsRodBankPositionsOfTheWrongShape) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_at(rejected(), "/control_signals/rod_bank_position", "shape [2] is not [1]");
}

TEST_F(RodTest, RejectsANotANumberBankPosition) {
    rod_bank_at(not_a_number);

    expect_entry(rejected(), "/control_signals/rod_bank_position", "rod bank 0",
                 "nan 1 is not finite");
}

TEST_F(RodTest, RejectsABankPositionBeyondTheMaximumStep) {
    rod_bank_at(201.0);

    expect_entry(rejected(), "/control_signals/rod_bank_position", "rod bank 0",
                 "201 steps is not in [0, 200]");
}

TEST_F(RodTest, RejectsANegativeBankPosition) {
    rod_bank_at(-1.0);

    expect_entry(rejected(), "/control_signals/rod_bank_position", "rod bank 0",
                 "-1 steps is not in [0, 200]");
}

TEST_F(RodTest, SkipsTheBoundsOfABankWhoseMaximumStepIsUnusable) {
    FixtureGroup bank = aic_bank();
    bank.datasets["maximum_step"] = float64_scalar(-1.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({300.0}, {1}, "1");

    const auto diagnostics = rejected();
    EXPECT_TRUE(has_diagnostic(diagnostics, "/reactor/rod_banks/0/maximum_step",
                               "-1 1 is not finite and positive"))
        << all_text(diagnostics);
    EXPECT_FALSE(has_location(diagnostics, "/control_signals/rod_bank_position"))
        << all_text(diagnostics);
}

TEST_F(RodTest, RejectsRodBankPositionsWithoutRodBanks) {
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/control_signals/rod_bank_position",
              "dataset is rejected without rod banks");
}

TEST_F(RodTest, RejectsRodBanksWithoutTheControlSignalsDocument) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/control_signals/rod_bank_position",
              "dataset is missing; required with rod banks");
    const std::string file = problem_file().string();
    EXPECT_TRUE(std::ranges::all_of(diagnostics, [&file](const auto& d) { return d.file == file; }))
        << all_text(diagnostics);
}

// ----- Item 13: library coverage of the rodded compositions and §5 ---------------------------

// A bank position of 10 steps rods the upper layer partly (ζ = 1/2), so the rodded composition 1
// takes part at node (1, 0, 1) and rod_set, whose fuel axis ends at 650 K, rejects 700 K there.
// The node's own composition, fuel of test_set, accepts 700 K.
TEST_F(RodTest, ChecksARoddedCompositionAtANodeWhereItTakesPart) {
    bind_rod_set();
    rod_bank_at(10.0);
    fuel_temperature(partly_rodded_node, 700.0);

    expect_entry(rejected(), "/operating_state/doppler_temperature", "position (1, 0, 1)",
                 "700 K is above the last point 650 K of axis fuel_temperature of composition set "
                 "'rod_set' for rodded input composition 1; table clamps are not allowed");
}

// Withdrawn to the maximum step, the tip is above the core and the zone takes part nowhere.
TEST_F(RodTest, DoesNotCheckARoddedCompositionWhileTheBankIsWithdrawn) {
    bind_rod_set();
    rod_bank_at(200.0);
    fuel_temperature(partly_rodded_node, 700.0);

    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.rod_banks.size(), 1U);
}

// Fully inserted, the zone covers the whole upper layer, so the own fuel composition of the node
// takes no part (u_g = 0 in every group) and its 950 K is not checked against test_set.
TEST_F(RodTest, DoesNotCheckAFullyInsertedNodesOwnCompositionAgainstTheLibrary) {
    bind_rod_set();
    rod_bank_at(0.0);
    fuel_temperature(partly_rodded_node, 950.0);

    const auto diagnostics = rejected();
    expect_entry(diagnostics, "/operating_state/doppler_temperature", "position (1, 0, 1)",
                 "950 K is above the last point 650 K of axis fuel_temperature of composition set "
                 "'rod_set' for rodded input composition 1; table clamps are not allowed");
    EXPECT_FALSE(has_entry_diagnostic(diagnostics, "/operating_state/doppler_temperature",
                                      "position (1, 0, 1)", "composition set 'test_set'"))
        << all_text(diagnostics);
}

// The same node under the library's condition on z_plus: its own composition gives the albedo of
// that face although it takes no part in the cross sections, so test_set is checked too (§4).
TEST_F(RodTest, ChecksTheOwnCompositionOfAFullyInsertedNodeOnALibraryFace) {
    library() = make_valid_v2_fixture();
    bind_rod_set();
    rod_bank_at(0.0);
    fuel_temperature(partly_rodded_node, 950.0);
    reactor().groups["boundary_conditions"].groups["z_plus"].attributes["kind"] =
        std::string{"library"};

    expect_entry(rejected(), "/operating_state/doppler_temperature", "position (1, 0, 1)",
                 "950 K is above the last point 900 K of axis fuel_temperature of composition set "
                 "'test_set'");
}

// Input composition 1 is used by no node once node (2, 1, 1) is fuel: then only the rodded
// composition uses the reflector of rod_set, and its invalid states are diagnosed as used (§5).
TEST_F(RodTest, DiagnosesAnInvalidRoddedCompositionAsUsed) {
    bind_rod_set(true);
    geometry().datasets["composition_map"].numbers[11] = 0.0;
    rod_bank_at(10.0);

    const auto diagnostics = rejected();
    EXPECT_TRUE(has_location(diagnostics, "/composition_sets/rod_set/valid"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_entry_diagnostic(
        diagnostics, "/composition_sets/rod_set/valid",
        "composition 1 'reflector', fuel_temperature[0] = 600 K, boron[0] = 0 ppm",
        "entry is invalid (valid = 0) in a composition the problem uses; rules broken: none"))
        << all_text(diagnostics);
}

// ----- Review fixes: prefixes, units, links and the failure paths of the readers ------------

TEST_F(RodTest, RejectsAnAssemblyPositionsArrayOfTheWrongShape) {
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].shape = {1, 3};
    bank.datasets["assembly_positions"].numbers = {1.0, 0.0, 2.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/assembly_positions",
              "shape [1, 3] is not [n][2] with n >= 1");
}

TEST_F(RodTest, RejectsAssemblyPositionsThatAreNotIntegers) {
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].type = FixtureType::float64;
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/assembly_positions", "not an integer dataset");
}

TEST_F(RodTest, RejectsAnAssemblyPositionRepeatedWithinOneBank) {
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].shape = {2, 2};
    bank.datasets["assembly_positions"].numbers = {1.0, 0.0, 1.0, 0.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/assembly_positions", "rod bank 0 index 1",
                 "position (1, 0) is already in rod bank 0");
}

TEST_F(RodTest, RejectsARoddedCompositionAtTheInputCompositionCount) {
    FixtureGroup bank = aic_bank();
    bank.datasets["rodded_composition"].numbers = {2.0, -1.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/rodded_composition",
                 "rod bank 0 zone 0 input composition 0",
                 "2 is not -1 or an input composition index in [0, 2)");
}

TEST_F(RodTest, RejectsANonPositiveZoneLengthOfABankOtherThanTheFirst) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    FixtureGroup second = aic_bank();
    second.datasets["name"] = string_scalar("B4C");
    second.datasets["assembly_positions"].numbers = {2.0, 1.0};
    second.datasets["zone_length"] = float64_array({0.0}, {1}, "cm");
    reactor().groups["rod_banks"].groups["1"] = std::move(second);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/1/zone_length", "rod bank 1 zone 0",
                 "0 cm is not finite and positive");
}

TEST_F(RodTest, RejectsAStepLengthOfTheWrongUnits) {
    FixtureGroup bank = aic_bank();
    bank.datasets["step_length"] = float64_scalar(1.5, "mm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/step_length@units",
              "units 'mm' are not the accepted 'cm'");
}

TEST_F(RodTest, RejectsAZoneLengthOfTheWrongUnits) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({30.0}, {1}, "m");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/zone_length@units",
              "units 'm' are not the accepted 'cm'");
}

TEST_F(RodTest, RejectsAFluxWeightingFactorOfTheWrongUnits) {
    FixtureGroup bank = aic_bank();
    bank.datasets["flux_weighting_factor"] = float64_array({1.0, 1.0}, {1, 2}, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/flux_weighting_factor@units",
              "units 'cm' are not the accepted '1'");
}

TEST_F(RodTest, RejectsATipElevationOfTheWrongUnits) {
    FixtureGroup bank = aic_bank();
    bank.datasets["tip_elevation_at_step_zero"] = float64_scalar(20.0, "m");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/tip_elevation_at_step_zero@units",
              "units 'm' are not the accepted 'cm'");
}

TEST_F(RodTest, RejectsAMaximumStepOfTheWrongUnits) {
    FixtureGroup bank = aic_bank();
    bank.datasets["maximum_step"] = float64_scalar(200.0, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/maximum_step@units",
              "units 'cm' are not the accepted '1'");
}

TEST_F(RodTest, RejectsARodBankPositionOfTheWrongUnits) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "cm");

    expect_at(rejected(), "/control_signals/rod_bank_position@units",
              "units 'cm' are not the accepted '1'");
}

TEST_F(RodTest, RejectsABankNameThatIsNotAStringDataset) {
    FixtureGroup bank = aic_bank();
    bank.datasets["name"] = float64_scalar(1.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/name", "not a string dataset");
}

TEST_F(RodTest, RejectsABankNameThatIsNotAScalar) {
    FixtureGroup bank = aic_bank();
    bank.datasets["name"] = string_array({"AIC", "B4C"});
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/name", "shape [2] is not a scalar");
}

TEST_F(RodTest, RejectsABankGroupNameWithALeadingZero) {
    reactor().groups["rod_banks"].groups["01"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/01",
              "not a rod bank group; the groups are named 0 to B-1");
}

TEST_F(RodTest, RejectsAnExternalLinkAsABankMember) {
    FixtureGroup bank = aic_bank();
    bank.external_links["extra"] = FixtureExternalLink{.file = "other.h5", .object = "/"};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/extra",
              "an external link; only the documents of the problem input may be linked");
}

TEST_F(RodTest, RejectsRodBankPositionsThatAreNotFloat64BeforeTheirShape) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    FixtureDataset positions;
    positions.type = FixtureType::int64;
    positions.shape = {2};
    positions.numbers = {10.0, 10.0};
    control_signals().datasets["rod_bank_position"] = positions;

    expect_at(rejected(), "/control_signals/rod_bank_position", "not a float64 dataset");
}

TEST_F(RodTest, ChecksTheFluxWeightingWhileTheZoneLengthIsUnusable) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({30.0}, {1, 1}, "cm");
    bank.datasets["flux_weighting_factor"] = float64_array({1.5, 1.0}, {1, 2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/reactor/rod_banks/0/zone_length",
              "shape [1, 1] is not [Z] with Z >= 1");
    expect_entry(diagnostics, "/reactor/rod_banks/0/flux_weighting_factor",
                 "rod bank 0 zone 0 group 1", "1.5 1 is not in (0, 1]");
}

TEST_F(RodTest, ChecksTheBankWhenTheWidthsAreUnusable) {
    geometry().datasets["width_x"] = float64_array({-1.0, 1.0, 1.0}, {3}, "cm");
    FixtureGroup bank = aic_bank();
    bank.datasets["step_length"] = float64_scalar(-1.5, "cm");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals();

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/reactor/rod_banks/0/step_length",
              "-1.5 cm is not finite and positive");
    expect_at(diagnostics, "/control_signals/rod_bank_position",
              "dataset is missing; required with rod banks");
}

TEST_F(RodTest, RequiresThePositionsOfBanksWithGapsInTheirNames) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    reactor().groups["rod_banks"].groups["2"] = aic_bank();
    control_signals();

    expect_at(rejected(), "/control_signals/rod_bank_position",
              "dataset is missing; required with rod banks");
}

TEST_F(RodTest, DoesNotCheckARoddedCompositionWithoutTheInputCompositionCount) {
    reactor().groups["compositions"].datasets.erase("library_set");
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].numbers = {2.0, 1.0};
    bank.datasets["rodded_composition"].shape = {1, 1};
    bank.datasets["rodded_composition"].numbers = {-1.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");
    fuel_temperature(partly_rodded_node, 950.0);

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/reactor/compositions/library_set", "dataset is missing");
    EXPECT_FALSE(has_location(diagnostics, "/operating_state/doppler_temperature"))
        << all_text(diagnostics);
}

TEST_F(RodTest, ReportsANotANumberPositionOfABankWithoutAUsableMaximum) {
    FixtureGroup bank = aic_bank();
    bank.datasets["maximum_step"] = float64_scalar(-1.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({not_a_number}, {1}, "1");

    expect_entry(rejected(), "/control_signals/rod_bank_position", "rod bank 0",
                 "nan 1 is not finite");
}

TEST_F(RodTest, DoesNotBoundANegativePositionOfABankWithoutAUsableMaximum) {
    FixtureGroup bank = aic_bank();
    bank.datasets["maximum_step"] = float64_scalar(-1.0, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({-1.0}, {1}, "1");

    const auto diagnostics = rejected();
    EXPECT_FALSE(has_location(diagnostics, "/control_signals/rod_bank_position"))
        << all_text(diagnostics);
}

// ----- Review round 2: indices and repeats without the widths, shapes without counts --------

TEST_F(RodTest, RejectsANegativeAssemblyIndexWithoutTheWidths) {
    geometry().datasets["width_x"] = float64_array({-1.0, 1.0, 1.0}, {3}, "cm");
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].numbers = {-1.0, 0.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/assembly_positions", "rod bank 0 index 0",
                 "position (-1, 0) has a negative index");
}

TEST_F(RodTest, RejectsAPositionRepeatedWithinABankWithoutTheWidths) {
    geometry().datasets["width_x"] = float64_array({-1.0, 1.0, 1.0}, {3}, "cm");
    FixtureGroup bank = aic_bank();
    bank.datasets["assembly_positions"].shape = {2, 2};
    bank.datasets["assembly_positions"].numbers = {1.0, 0.0, 1.0, 0.0};
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/0/assembly_positions", "rod bank 0 index 1",
                 "position (1, 0) is already in rod bank 0");
}

TEST_F(RodTest, RejectsAPositionSharedByTwoBanksWithoutTheWidths) {
    geometry().datasets["width_x"] = float64_array({-1.0, 1.0, 1.0}, {3}, "cm");
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    reactor().groups["rod_banks"].groups["1"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "1");

    expect_entry(rejected(), "/reactor/rod_banks/1/assembly_positions", "rod bank 1 index 0",
                 "position (1, 0) is already in rod bank 0");
}

TEST_F(RodTest, RejectsAFluxWeightingFactorOfTheWrongShapeWithoutZones) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({30.0}, {1, 1}, "cm");
    bank.datasets["flux_weighting_factor"] = float64_array({1.0, 1.0}, {2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/reactor/rod_banks/0/zone_length",
              "shape [1, 1] is not [Z] with Z >= 1");
    expect_at(diagnostics, "/reactor/rod_banks/0/flux_weighting_factor",
              "shape [2] is not [n][2] with n >= 1");
}

TEST_F(RodTest, RejectsRodBankPositionsOfTheWrongRankWithoutTheBankCount) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    reactor().groups["rod_banks"].groups["2"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1, 1}, "1");

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/reactor/rod_banks",
              "the rod bank groups are not named 0 to B-1 without gaps");
    expect_at(diagnostics, "/control_signals/rod_bank_position",
              "shape [1, 1] is not [n] with n >= 1");
}

TEST_F(RodTest, RejectsAnEmptyFluxWeightingFactorWithoutZones) {
    FixtureGroup bank = aic_bank();
    bank.datasets["zone_length"] = float64_array({30.0}, {1, 1}, "cm");
    bank.datasets["flux_weighting_factor"] = float64_array(std::vector<double>{}, {0, 2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/flux_weighting_factor",
              "shape [0, 2] is not [n][2] with n >= 1");
}

TEST_F(RodTest, RejectsEmptyRodBankPositionsWithoutTheBankCount) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    reactor().groups["rod_banks"].groups["2"] = aic_bank();
    control_signals().datasets["rod_bank_position"] =
        float64_array(std::vector<double>{}, {0}, "1");

    expect_at(rejected(), "/control_signals/rod_bank_position", "shape [0] is not [n] with n >= 1");
}

TEST_F(RodTest, ReportsTheUnitsAndTheShapeOfRodBankPositions) {
    reactor().groups["rod_banks"].groups["0"] = aic_bank();
    control_signals().datasets["rod_bank_position"] = float64_array({10.0, 10.0}, {2}, "cm");

    const auto diagnostics = rejected();
    expect_at(diagnostics, "/control_signals/rod_bank_position", "shape [2] is not [1]");
    expect_at(diagnostics, "/control_signals/rod_bank_position@units",
              "units 'cm' are not the accepted '1'");
}

// ----- Review round 2: the members of the rod banks group ------------------------------------

TEST_F(RodTest, RejectsARodBankGroupThatIsAnExternalLink) {
    reactor().groups["rod_banks"].external_links["0"] =
        FixtureExternalLink{.file = "other.h5", .object = "/"};
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0",
              "an external link; only the documents of the problem input may be linked");
}

TEST_F(RodTest, RejectsADatasetNamedAsABankGroup) {
    reactor().groups["rod_banks"].datasets["0"] = float64_scalar(1.0, "1");
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0",
              "not a rod bank group; the groups are named 0 to B-1");
}

TEST_F(RodTest, RejectsABankWithoutItsStepLength) {
    FixtureGroup bank = aic_bank();
    bank.datasets.erase("step_length");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/step_length", "dataset is missing");
}

TEST_F(RodTest, RejectsARoddedCompositionThatIsNotAnIntegerDataset) {
    FixtureGroup bank = aic_bank();
    bank.datasets["rodded_composition"] = float64_array({1.0, -1.0}, {1, 2}, "1");
    reactor().groups["rod_banks"].groups["0"] = std::move(bank);
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks/0/rodded_composition", "not an integer dataset");
}

TEST_F(RodTest, RejectsRodBanksThatAreADataset) {
    reactor().datasets["rod_banks"] = float64_scalar(1.0, "1");
    control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");

    expect_at(rejected(), "/reactor/rod_banks", "not a group");
}

} // namespace
