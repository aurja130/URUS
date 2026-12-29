// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The transient of the problem input (docs/contracts/problem_input.md §8.1, §9 and §10 items 17
// and 18): how the transient options and the schedules are read, and the diagnostics of their
// defects.

#include "nts/common/diagnostic.hpp"
#include "nts/io/problem.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "library_fixture.hpp"
#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace {

using nts::DelayedFractions;
using nts::KnobSchedules;
using nts::KnobTable;
using nts::Problem;
using nts::TransientOptions;
using nts::test::FixtureDataset;
using nts::test::FixtureGroup;
using nts::test::FixtureType;
using nts::test::float64_array;
using nts::test::float64_scalar;
using nts::test::has_entry_diagnostic;
using nts::test::has_location;
using nts::test::integer_scalar;
using nts::test::ProblemTest;
using nts::test::string_scalar;

// The rod bank "AIC" at assembly position (1, 0) of the valid problem, as in the rod bank tests:
// one zone of 30 cm, rodded into input composition 1, with 200 steps.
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

// A setting holds no units.
FixtureDataset setting(const std::vector<double>& values) {
    FixtureDataset dataset = float64_array(values, {values.size()}, "");
    dataset.attributes.clear();
    return dataset;
}
FixtureDataset setting(double value) {
    FixtureDataset dataset = float64_scalar(value, "");
    dataset.attributes.clear();
    return dataset;
}

// The library is of format version 2, which has the effective delayed fractions.
class TransientTest : public ProblemTest {
protected:
    void SetUp() override { library() = nts::test::make_valid_v2_fixture(); }

    // Sets one member of the transient group.
    void set(const std::string& name, FixtureDataset value) {
        settings().groups["transient"].datasets[name] = std::move(value);
    }

    // The transient: the end times in s, and the largest step size in s of each interval.
    void transient(const std::vector<double>& end_times, const std::vector<double>& step_sizes) {
        settings().datasets["kernel"] = string_scalar("finite_difference");
        set("step_end_time", setting(end_times));
        set("step_size", setting(step_sizes));
    }

    // The feedback 1 problem of the thermal-hydraulic tests.
    void with_feedback() {
        settings().datasets["feedback"] = integer_scalar(1);
        nts::test::add_thermal_hydraulics(reactor());
        nts::test::make_feedback_operating_state(operating_state());
    }

    // Bank 0 is the AIC bank, and the rod bank position is `steps`.
    void rod_bank_at(double steps) {
        reactor().groups["rod_banks"].groups["0"] = aic_bank();
        control_signals().datasets["rod_bank_position"] = float64_array({steps}, {1}, "1");
    }

    void rod_schedule(const std::vector<double>& times, const std::vector<double>& steps,
                      const std::string& name = "0") {
        FixtureGroup& bank = control_signals().groups["schedules"].groups["rod_banks"].groups[name];
        bank.datasets["time"] = float64_array(times, {times.size()}, "s");
        bank.datasets["position"] = float64_array(steps, {steps.size()}, "1");
    }

    void boron_schedule(const std::vector<double>& times, const std::vector<double>& ppm) {
        FixtureGroup& boron = control_signals().groups["schedules"].groups["boron"];
        boron.datasets["time"] = float64_array(times, {times.size()}, "s");
        boron.datasets["change"] = float64_array(ppm, {ppm.size()}, "ppm");
    }
};

// ----- Reading -------------------------------------------------------------------------------

TEST_F(TransientTest, ReadsTheTransientWithItsDefaults) {
    transient({1.0, 10.0}, {0.1, 1.0});

    const Problem loaded = accepted();
    const std::optional<TransientOptions>& read = loaded.input.transient;
    if (!read) {
        FAIL() << "the transient was not read";
    }
    EXPECT_EQ(read->step_end_time_s, (std::vector<double>{1.0, 10.0}));
    EXPECT_EQ(read->step_size_s, (std::vector<double>{0.1, 1.0}));
    EXPECT_TRUE(read->field_time_s.empty());
    EXPECT_EQ(read->theta, std::vector<double>{0.5});
    EXPECT_TRUE(read->exponential_transform);
    EXPECT_EQ(read->transform_exponent_limit, 1.0);
    EXPECT_EQ(read->transform_step_ratio_limit, 2.0);
    EXPECT_EQ(read->step_residual_tolerance, 1.0e-6);
    EXPECT_EQ(read->step_iteration_limit, 500);
    EXPECT_EQ(read->nodal_update_threshold, 1.0e-3);
    EXPECT_EQ(read->nodal_update_tolerance, 1.0e-5);
    EXPECT_EQ(read->nodal_update_limit, 50);
    EXPECT_EQ(read->delayed_fractions, DelayedFractions::effective);
    EXPECT_EQ(read->coupled_tolerance, 1.0e-4);
    EXPECT_EQ(read->coupled_pass_limit, 50);
    EXPECT_EQ(read->coupling_sequence, nts::CouplingSequence::converged);
    EXPECT_FALSE(read->decay_heat); // feedback 0
    EXPECT_FALSE(read->step_control);
    EXPECT_EQ(read->step_power_change_limit, 0.1);
    EXPECT_EQ(read->step_halving_limit, 10);
    EXPECT_EQ(read->step_easy_count, 3);
}

TEST_F(TransientTest, ReadsNoTransientAndNoSchedulesWhenTheSettingsHaveNone) {
    const Problem loaded = accepted();
    EXPECT_FALSE(loaded.input.transient.has_value());
    EXPECT_TRUE(loaded.input.control_signals.schedules.rod_banks.empty());
    EXPECT_FALSE(loaded.input.control_signals.schedules.boron_change_ppm.has_value());
}

TEST_F(TransientTest, ReadsTheSchedules) {
    rod_bank_at(10.0);
    transient({10.0}, {1.0});
    rod_schedule({0.0, 2.0, 6.0}, {10.0, 50.0, 50.0});
    boron_schedule({0.0, 4.0}, {0.0, -50.0});

    const Problem loaded = accepted();
    const KnobSchedules& schedules = loaded.input.control_signals.schedules;
    ASSERT_EQ(schedules.rod_banks.size(), 1U);
    const std::optional<KnobTable>& bank = schedules.rod_banks[0];
    if (!bank) {
        FAIL() << "the rod bank schedule was not read";
    }
    EXPECT_EQ(bank->time_s, (std::vector<double>{0.0, 2.0, 6.0}));
    EXPECT_EQ(bank->value, (std::vector<double>{10.0, 50.0, 50.0}));
    if (!schedules.boron_change_ppm) {
        FAIL() << "the boron schedule was not read";
    }
    EXPECT_EQ(schedules.boron_change_ppm->time_s, (std::vector<double>{0.0, 4.0}));
    EXPECT_EQ(schedules.boron_change_ppm->value, (std::vector<double>{0.0, -50.0}));
}

TEST_F(TransientTest, ReadsEveryOption) {
    transient({1.0, 10.0}, {0.1, 1.0});
    set("field_time", setting({0.5, 10.0})); // the end time is allowed
    set("theta", setting(1.0));
    set("exponential_transform", integer_scalar(0));
    set("transform_exponent_limit", setting(0.25));
    set("transform_step_ratio_limit", setting(1.0));
    set("step_residual_tolerance", setting(1.0e-9));
    set("step_iteration_limit", integer_scalar(1));
    set("nodal_update_threshold", setting(0.0));
    set("nodal_update_tolerance", setting(1.0e-7));
    set("nodal_update_limit", integer_scalar(3));
    set("delayed_fractions", string_scalar("physical"));
    set("coupled_tolerance", setting(1.0e-8));
    set("coupled_pass_limit", integer_scalar(7));
    set("coupling_sequence", string_scalar("parcs"));
    set("decay_heat", integer_scalar(1));
    set("step_control", integer_scalar(1));
    set("step_power_change_limit", setting(0.02));
    set("step_halving_limit", integer_scalar(0));
    set("step_easy_count", integer_scalar(1));

    const Problem loaded = accepted();
    if (!loaded.input.transient) {
        FAIL() << "the transient was not read";
    }
    const TransientOptions& read = *loaded.input.transient;
    EXPECT_EQ(read.field_time_s, (std::vector<double>{0.5, 10.0}));
    EXPECT_EQ(read.theta, std::vector<double>{1.0});
    EXPECT_FALSE(read.exponential_transform);
    EXPECT_EQ(read.transform_exponent_limit, 0.25);
    EXPECT_EQ(read.transform_step_ratio_limit, 1.0);
    EXPECT_EQ(read.step_residual_tolerance, 1.0e-9);
    EXPECT_EQ(read.step_iteration_limit, 1);
    EXPECT_EQ(read.nodal_update_threshold, 0.0);
    EXPECT_EQ(read.nodal_update_tolerance, 1.0e-7);
    EXPECT_EQ(read.nodal_update_limit, 3);
    EXPECT_EQ(read.delayed_fractions, DelayedFractions::physical);
    EXPECT_EQ(read.coupled_tolerance, 1.0e-8);
    EXPECT_EQ(read.coupled_pass_limit, 7);
    EXPECT_EQ(read.coupling_sequence, nts::CouplingSequence::parcs);
    EXPECT_TRUE(read.decay_heat);
    EXPECT_TRUE(read.step_control);
    EXPECT_EQ(read.step_power_change_limit, 0.02);
    EXPECT_EQ(read.step_halving_limit, 0);
    EXPECT_EQ(read.step_easy_count, 1);
}

// ----- The delayed-fraction ratio (§8.1) -----------------------------------------------------

// Composition 0 has Σβ_eff / Σβ = 0.9, 1.0, 1.1 and 1.4 at its four states. Composition 1, without
// delayed neutrons, keeps 1. Composition 2 is bound but used by no node, so that its last state may
// be invalid and hold anything: it does not count.
TEST_F(TransientTest, ReadsOneThetaPerInterval) {
    transient({1.0, 10.0}, {0.1, 1.0});
    set("theta", setting({0.5, 1.0}));
    const Problem loaded = accepted();
    if (!loaded.input.transient) {
        FAIL() << "the transient was not read";
    }
    EXPECT_EQ(loaded.input.transient->theta, (std::vector<double>{0.5, 1.0}));

    set("theta", setting({0.5, 1.0, 1.0}));
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/theta"));
    set("theta", setting({0.5, 0.4}));
    EXPECT_TRUE(
        has_entry_diagnostic(rejected(), "/settings/transient/theta", "index 1", "in [0.5, 1]"));
}

TEST_F(TransientTest, MovingPoisonsNeedDensitiesToStartFrom) {
    transient({1.0}, {0.1});
    const auto moving = [this] {
        const Problem loaded = accepted();
        return loaded.input.transient.has_value() && loaded.input.transient->moving_poisons;
    };
    EXPECT_FALSE(moving());
    set("xenon_samarium", string_scalar("frozen"));
    EXPECT_FALSE(moving());
    set("xenon_samarium", string_scalar("transient"));
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/xenon_samarium"));

    settings().datasets["xenon_samarium"] = string_scalar("equilibrium");
    EXPECT_TRUE(moving());

    // With stated densities all four are needed; without moving poisons only two are allowed.
    settings().datasets["xenon_samarium"] = string_scalar("input");
    operating_state().datasets["xenon_density"] = float64_scalar(1.0e15, "cm^-3");
    operating_state().datasets["samarium_density"] = float64_scalar(2.0e15, "cm^-3");
    EXPECT_TRUE(has_location(rejected(), "/operating_state/iodine_density"));
    EXPECT_TRUE(has_location(rejected(), "/operating_state/promethium_density"));
    operating_state().datasets["iodine_density"] = float64_scalar(3.0e15, "cm^-3");
    operating_state().datasets["promethium_density"] = float64_scalar(4.0e15, "cm^-3");
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.operating_state.iodine_density_per_cm3.front(), 3.0e15);
    EXPECT_EQ(loaded.input.operating_state.promethium_density_per_cm3.front(), 4.0e15);
    set("xenon_samarium", string_scalar("frozen"));
    EXPECT_TRUE(has_location(rejected(), "/operating_state/iodine_density"));
}

TEST_F(TransientTest, ThePowerIsHeldByDefaultWithMovingXenonOnly) {
    const auto power_schedule = [this](const std::vector<double>& times,
                                       const std::vector<double>& fraction) {
        FixtureGroup& power = control_signals().groups["schedules"].groups["power"];
        power.datasets["time"] = float64_array(times, {times.size()}, "s");
        power.datasets["fraction"] = float64_array(fraction, {fraction.size()}, "1");
    };
    transient({10.0}, {0.1});
    const auto held = [this] {
        const Problem loaded = accepted();
        return loaded.input.transient.has_value() && loaded.input.transient->power_held;
    };
    EXPECT_FALSE(held());
    set("power_control", string_scalar("boron"));
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/power_control"));

    settings().datasets["xenon_samarium"] = string_scalar("equilibrium");
    set("xenon_samarium", string_scalar("transient"));
    EXPECT_TRUE(held());
    set("power_control", string_scalar("none"));
    EXPECT_FALSE(held());

    // Each of the two knobs belongs to one of the two kinds.
    power_schedule({0.0, 4.0}, {1.0, 0.0});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules/power"));
    set("power_control", string_scalar("boron"));
    const Problem loaded = accepted();
    const std::optional<KnobTable>& power = loaded.input.control_signals.schedules.power_fraction;
    if (!power) {
        FAIL() << "the power schedule was not read";
    }
    EXPECT_EQ(power->value, (std::vector<double>{1.0, 0.0}));
    boron_schedule({0.0, 4.0}, {0.0, -50.0});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules/boron"));
    control_signals().groups["schedules"].groups.erase("boron");
    power_schedule({0.0, 4.0}, {0.9, 1.0});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules/power/fraction"));
    power_schedule({0.0, 4.0}, {1.0, -0.1});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules/power/fraction"));

    // Another error of the transient says nothing false about the schedule.
    power_schedule({0.0, 4.0}, {1.0, 0.0});
    set("theta", setting(0.4));
    EXPECT_FALSE(has_location(rejected(), "/control_signals/schedules/power"));
}

// What the search for the critical boron needs is checked before the solve.
TEST_F(TransientTest, APowerHeldByBoronNeedsWhatTheSearchNeeds) {
    transient({10.0}, {0.1});
    settings().datasets["xenon_samarium"] = string_scalar("equilibrium");
    set("xenon_samarium", string_scalar("transient"));
    set("step_control", integer_scalar(1));
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/step_control"));
    set("step_control", integer_scalar(0));
    const Problem loaded = accepted();
    ASSERT_TRUE(loaded.input.transient.has_value());
    EXPECT_FALSE(loaded.input.transient.has_value() && loaded.input.transient->decay_heat);
    set("decay_heat", integer_scalar(1));
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/decay_heat"));
    set("decay_heat", integer_scalar(0));

    const FixtureDataset boron = operating_state().datasets["boron"];
    operating_state().datasets["boron"] = float64_scalar(1.0e5, "ppm");
    settings().datasets["allow_table_clamps"] = integer_scalar(1);
    EXPECT_TRUE(has_location(rejected(), "/operating_state/boron"));
    set("power_control", string_scalar("none"));
    static_cast<void>(accepted());
    set("power_control", string_scalar("boron"));
    const std::size_t nodes =
        loaded.input.reactor.nx() * loaded.input.reactor.ny() * loaded.input.reactor.nz();
    operating_state().datasets["boron"] = float64_array(
        std::vector<double>(nodes, 1.0),
        {loaded.input.reactor.nz(), loaded.input.reactor.ny(), loaded.input.reactor.nx()}, "ppm");
    EXPECT_TRUE(has_location(rejected(), "/operating_state/boron"));
}

TEST_F(TransientTest, TheDelayedFractionRatioIsTheMeanOverTheValidStates) {
    library() = nts::test::make_valid_v2_fixture(3);
    nts::test::FixtureSet& tables = library().sets[0];
    const std::vector<double> ratio{0.9, 1.0, 1.1, 1.4};
    for (const std::size_t composition : {0U, 2U}) {
        for (std::size_t state = 0; state < ratio.size(); ++state) {
            for (std::size_t group = 0; group < 8; ++group) {
                nts::test::entry_value(tables, "beta", composition, state, group) = 1.0e-3;
                nts::test::entry_value(tables, "beta_effective", composition, state, group) =
                    1.0e-3 * ratio[state];
            }
        }
    }
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    nts::test::entry_value(tables, "beta", 2, 3) = nan;
    nts::test::entry_value(tables, "beta_effective", 2, 3) = nan;
    tables.valid[(2 * ratio.size()) + 3] = 0;
    FixtureGroup& bound = reactor().groups["compositions"];
    bound.datasets["library_set"].strings.emplace_back("test_set");
    bound.datasets["library_set"].shape = {3};
    bound.datasets["library_composition"].strings.push_back(tables.names[2]);
    bound.datasets["library_composition"].shape = {3};

    transient({10.0}, {1.0});
    const Problem effective = accepted();
    ASSERT_EQ(effective.delayed_fraction_ratio.size(), 3U);
    EXPECT_NEAR(effective.delayed_fraction_ratio[0], 1.1, 1.0e-14);
    EXPECT_EQ(effective.delayed_fraction_ratio[1], 1.0);
    EXPECT_NEAR(effective.delayed_fraction_ratio[2], 1.0, 1.0e-14);

    set("delayed_fractions", string_scalar("physical"));
    EXPECT_EQ(accepted().delayed_fraction_ratio, (std::vector<double>{1.0, 1.0, 1.0}));
}

TEST_F(TransientTest, ALibraryWithoutEffectiveFractionsNeedsThePhysicalOnes) {
    library() = nts::test::make_valid_fixture(); // format version 1
    transient({10.0}, {1.0});
    EXPECT_TRUE(nts::test::has_diagnostic(rejected(), "/settings/transient/delayed_fractions",
                                          "composition set 'test_set' lacks beta_effective"));
    set("delayed_fractions", string_scalar("physical"));
    static_cast<void>(accepted());
}

// Composition 1 is in a second set without decay-heat fractions. Only the sets of the compositions
// the map holds at heated nodes need them: not one at an unheated node, nor one that a rod brings
// into a heated node; but any at a heated node, whether it releases power or not.
TEST_F(TransientTest, DecayHeatNeedsTheDataOfTheHeatedNodes) {
    nts::test::FixtureSet bare = library().sets[0];
    bare.name = "bare_set";
    bare.quantities.erase("decay_heat_fraction");
    for (const std::string name : {"kappa_Sigma_f1", "kappa_Sigma_f2"}) {
        std::ranges::fill(bare.quantities.at(name).value, 0.0);
    }
    library().sets.push_back(bare);
    reactor().groups["compositions"].datasets["library_set"].strings[1] = "bare_set";
    with_feedback();
    rod_bank_at(10.0); // composition 1 at the heated position (1, 0) or (2, 0)
    transient({10.0}, {1.0});
    const auto decay_heat = [this] {
        const Problem loaded = accepted();
        return loaded.input.transient.has_value() && loaded.input.transient->decay_heat;
    };
    EXPECT_TRUE(decay_heat()); // the default, with the data and feedback
    set("decay_heat", integer_scalar(1));
    EXPECT_TRUE(decay_heat());
    set("decay_heat", integer_scalar(0));
    EXPECT_FALSE(decay_heat());

    // Composition 1 at the heated position 10.
    reactor().groups["geometry"].datasets["composition_map"].numbers[10] = 1.0;
    settings().groups["transient"].datasets.erase("decay_heat");
    EXPECT_FALSE(decay_heat());
    set("decay_heat", integer_scalar(1));
    EXPECT_TRUE(nts::test::has_diagnostic(rejected(), "/settings/transient/decay_heat",
                                          "composition set 'bare_set' lacks decay_heat_fraction"));

    for (nts::test::FixtureSet& tables : library().sets) {
        tables.quantities.erase("decay_heat_fraction");
    }
    library().decay_heat.reset();
    EXPECT_TRUE(nts::test::has_diagnostic(rejected(), "/settings/transient/decay_heat",
                                          "the library lacks /decay_heat"));
}

// ----- Item 17: the transient ----------------------------------------------------------------

TEST_F(TransientTest, RejectsAStepSizeOfAnotherLength) {
    transient({1.0, 10.0}, {0.1});
    EXPECT_TRUE(has_location(rejected(), "/settings/transient/step_size"));
}

TEST_F(TransientTest, RejectsAnEndTimeThatIsNotIncreasing) {
    transient({1.0, 1.0}, {0.1, 0.1});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/settings/transient/step_end_time", "index 1",
                                     "is not greater than 1"));
}

TEST_F(TransientTest, AcceptsEveryKernel) {
    transient({10.0}, {1.0});
    for (const std::string kernel : {"nem", "anm", "hybrid", "finite_difference"}) {
        SCOPED_TRACE(kernel);
        settings().datasets["kernel"] = string_scalar(kernel);
        EXPECT_TRUE(accepted().input.transient.has_value());
    }
}

TEST_F(TransientTest, RejectsEachOptionOutsideItsRange) {
    const std::vector<std::pair<std::string, FixtureDataset>> defects{
        {"theta", setting(0.49)},
        {"theta", setting(1.01)},
        {"exponential_transform", integer_scalar(2)},
        {"transform_exponent_limit", setting(0.0)},
        {"transform_step_ratio_limit", setting(0.99)},
        {"step_residual_tolerance", setting(0.0)},
        {"step_residual_tolerance", setting(1.0)},
        {"step_iteration_limit", integer_scalar(0)},
        {"nodal_update_threshold", setting(-1.0e-3)},
        {"nodal_update_tolerance", setting(0.0)},
        {"nodal_update_limit", integer_scalar(0)},
        {"delayed_fractions", string_scalar("Effective")},
        {"coupled_tolerance", setting(0.0)},
        {"coupled_tolerance", setting(1.0)},
        {"coupled_pass_limit", integer_scalar(1)}, // a first pass has none to compare with
        {"coupling_sequence", string_scalar("PARCS")},
        {"decay_heat", integer_scalar(2)},
        {"step_control", integer_scalar(-1)},
        {"step_power_change_limit", setting(0.0)},
        {"step_halving_limit", integer_scalar(-1)},
        {"step_halving_limit", integer_scalar(31)},
        {"step_easy_count", integer_scalar(0)},
        {"field_time", setting({0.0, 1.0})},
        {"field_time", setting({2.0, 1.0})},
        {"field_time", setting({5.0, 10.5})},
        {"step_end_time", setting(std::vector{0.0})},
        {"step_size", setting(std::vector{0.0})},
        {"step_size", setting(std::vector{0.9e-6})}, // more than 1e7 steps
        {"steps", setting(1.0)},                     // no such member
    };
    for (const auto& [name, value] : defects) {
        SCOPED_TRACE(name);
        settings().groups.erase("transient");
        transient({10.0}, {1.0});
        set(name, value);
        EXPECT_TRUE(has_location(rejected(), "/settings/transient/" + name));
    }
}

// ----- Item 18: the schedules ----------------------------------------------------------------

TEST_F(TransientTest, RejectsSchedulesWithoutATransient) {
    boron_schedule({0.0, 4.0}, {0.0, -50.0});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules"));
}

TEST_F(TransientTest, RejectsThreeEqualSchedulePoints) {
    transient({10.0}, {1.0});
    boron_schedule({0.0, 4.0, 4.0, 4.0}, {0.0, 1.0, 2.0, 3.0});
    EXPECT_TRUE(has_location(rejected(), "/control_signals/schedules/boron/time"));
}

TEST_F(TransientTest, RejectsABoronChangeThatDoesNotStartAtZero) {
    transient({10.0}, {1.0});
    boron_schedule({0.0, 4.0}, {5.0, -50.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/control_signals/schedules/boron/change",
                                     "index 0", "is not 0 ppm"));
}

TEST_F(TransientTest, RejectsARodScheduleThatDoesNotStartAtTheRodBankPosition) {
    rod_bank_at(10.0);
    transient({10.0}, {1.0});
    rod_schedule({0.0, 2.0}, {5.0, 50.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/control_signals/schedules/rod_banks/0/position",
                                     "index 0", "is not rod_bank_position 10"));
}

TEST_F(TransientTest, RejectsRodPositionsAndTimesOutsideTheirRange) {
    rod_bank_at(10.0);
    transient({10.0}, {1.0});
    const std::string bank = "/control_signals/schedules/rod_banks/0/";
    rod_schedule({0.0, 2.0}, {10.0, 201.0}); // the bank has 200 steps
    EXPECT_TRUE(has_entry_diagnostic(rejected(), bank + "position", "index 1", "not in [0, 200]"));
    rod_schedule({0.0, 2.0}, {10.0, -1.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), bank + "position", "index 1", "not in [0, 200]"));
    rod_schedule({1.0, 2.0}, {10.0, 11.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), bank + "time", "index 0", "is not 0"));
    rod_schedule({0.0, 2.0, 1.0}, {10.0, 11.0, 12.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), bank + "time", "index 2", "is less than 2"));
    rod_schedule({0.0, 2.0}, {10.0, 11.0, 12.0});
    EXPECT_TRUE(has_location(rejected(), bank + "position"));
}

TEST_F(TransientTest, RejectsAScheduleOfABankThatDoesNotExist) {
    rod_bank_at(10.0);
    transient({10.0}, {1.0});
    // The last one is beyond any table that could be allocated.
    const std::vector<std::string> names{"1", "A", "00", "18446744073709551615"};
    for (const std::string& name : names) {
        rod_schedule({0.0, 2.0}, {10.0, 11.0}, name);
    }
    const nts::Diagnostics diagnostics = rejected();
    for (const std::string& name : names) {
        EXPECT_TRUE(has_location(diagnostics, "/control_signals/schedules/rod_banks/" + name));
    }
    // Nor is a table made when the banks themselves are unusable.
    reactor().groups["rod_banks"].groups["7"] = aic_bank();
    static_cast<void>(rejected());
}

// The nodes hold 500 ppm, and the boron axis ends at 1000 ppm.
TEST_F(TransientTest, RejectsABoronOutsideTheTables) {
    transient({10.0}, {1.0});
    const std::string change = "/control_signals/schedules/boron/change";
    boron_schedule({0.0, 4.0, 5.0}, {0.0, 500.0, -500.0}); // both ends are allowed
    static_cast<void>(accepted());
    boron_schedule({0.0, 4.0}, {0.0, 501.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), change, "index 1", "reaches 1001 ppm, above"));
    boron_schedule({0.0, 4.0}, {0.0, -501.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), change, "index 1", "reaches -1 ppm, below 0"));
    allow_table_clamps(1);
    static_cast<void>(accepted());
}

// The stated boron is outside already: the library coverage says so, once.
TEST_F(TransientTest, ReportsAStatedBoronOutsideTheTablesOnce) {
    operating_state().datasets["boron"] = float64_scalar(1200.0, "ppm");
    transient({10.0}, {1.0});
    boron_schedule({0.0, 4.0}, {0.0, -300.0});
    EXPECT_FALSE(has_location(rejected(), "/control_signals/schedules/boron/change"));
}

TEST_F(TransientTest, RejectsABoronBelowAnAxisThatDoesNotStartAtZero) {
    library() = nts::test::make_valid_v2_fixture(2, {400.0, 1000.0});
    transient({10.0}, {1.0});
    boron_schedule({0.0, 4.0}, {0.0, -101.0});
    EXPECT_TRUE(has_entry_diagnostic(rejected(), "/control_signals/schedules/boron/change",
                                     "index 1", "reaches 399 ppm, below the boron axis"));
}

TEST_F(TransientTest, DoesNotFollowLinksInTheSchedules) {
    rod_bank_at(10.0);
    transient({10.0}, {1.0});
    boron_schedule({0.0}, {0.0});
    const nts::test::FixtureExternalLink link{.file = "other.h5", .object = "/"};
    FixtureGroup& schedules = control_signals().groups["schedules"];
    schedules.groups["rod_banks"].external_links["0"] = link;
    schedules.groups["boron"].external_links["extra"] = link;
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_TRUE(nts::test::has_diagnostic(diagnostics, "/control_signals/schedules/rod_banks/0",
                                          "an external link"));
    EXPECT_TRUE(has_location(diagnostics, "/control_signals/schedules/boron/extra"));
}

TEST_F(TransientTest, RejectsScheduleValuesThatAreNotFiniteAndEmptyOnes) {
    transient({10.0}, {1.0});
    const std::string boron = "/control_signals/schedules/boron/";
    for (const double bad :
         {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        boron_schedule({0.0, bad}, {0.0, 1.0});
        EXPECT_TRUE(has_entry_diagnostic(rejected(), boron + "time", "index 1", "finite"));
        boron_schedule({0.0, 1.0}, {0.0, bad});
        EXPECT_TRUE(has_entry_diagnostic(rejected(), boron + "change", "index 1", "finite"));
    }
    boron_schedule({}, {});
    EXPECT_TRUE(has_location(rejected(), boron + "time"));
}

// Bank 0's position is out of range; bank 1's schedule is still checked against its own.
TEST_F(TransientTest, AnUnusablePositionHidesNoOtherBanksDefect) {
    rod_bank_at(10.0);
    FixtureGroup second = aic_bank();
    second.datasets["name"] = string_scalar("SECOND");
    second.datasets["assembly_positions"].numbers = {1.0, 1.0};
    reactor().groups["rod_banks"].groups["1"] = std::move(second);
    control_signals().datasets["rod_bank_position"] = float64_array({250.0, 100.0}, {2}, "1");
    transient({10.0}, {1.0});
    rod_schedule({0.0}, {250.0});
    rod_schedule({0.0}, {50.0}, "1");
    const nts::Diagnostics diagnostics = rejected();
    EXPECT_TRUE(has_location(diagnostics, "/control_signals/rod_bank_position"));
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/control_signals/schedules/rod_banks/1/position",
                                     "index 0", "is not rod_bank_position 100"));
}

} // namespace
