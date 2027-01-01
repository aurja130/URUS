// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Knob values and time levels (problem input contract §8.1, §9).

#include "nts/io/problem.hpp"
#include "nts/kinetics/knob_schedule.hpp"
#include "nts/kinetics/transient.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <optional>
#include <vector>

namespace nts::kinetics {
namespace {

std::vector<double> times_of(const TimeGrid& grid) {
    std::vector<double> times;
    times.reserve(grid.levels.size());
    for (const TimeLevel& level : grid.levels) {
        times.push_back(level.time_s);
    }
    return times;
}

TransientOptions one_interval(double end_s, double step_s) {
    TransientOptions options;
    options.step_end_time_s = {end_s};
    options.step_size_s = {step_s};
    return options;
}

} // namespace

TEST(KnobValue, IsLinearBetweenPointsAndConstantAfterTheLast) {
    const KnobTable table{.time_s = {0.0, 2.0, 4.0}, .value = {10.0, 20.0, 0.0}};
    EXPECT_EQ(knob_value(table, 0.0), 10.0);
    EXPECT_EQ(knob_value(table, 0.5), 12.5);
    EXPECT_EQ(knob_value(table, 2.0), 20.0);
    EXPECT_EQ(knob_value(table, 3.0), 10.0);
    EXPECT_EQ(knob_value(table, 4.0), 0.0);
    EXPECT_EQ(knob_value(table, 1.0e9), 0.0);
}

TEST(KnobValue, HoldsTheValueBeforeAJumpAtItsTime) {
    const KnobTable table{.time_s = {0.0, 0.0, 1.0, 1.0}, .value = {5.0, 7.0, 7.0, 3.0}};
    EXPECT_EQ(knob_value(table, 0.0), 5.0);
    EXPECT_EQ(knob_value(table, 0.5), 7.0);
    EXPECT_EQ(knob_value(table, 1.0), 7.0);
    EXPECT_EQ(knob_value(table, 1.5), 3.0);
}

TEST(TimeGrid, DividesIntoTheFewestEqualSteps) {
    EXPECT_EQ(times_of(time_grid(one_interval(1.0, 0.25), {})),
              (std::vector<double>{0.0, 0.25, 0.5, 0.75, 1.0}));
    // 0.3 does not divide 1: four steps of 0.25, not three of 0.3 and a rest.
    EXPECT_EQ(times_of(time_grid(one_interval(1.0, 0.3), {})),
              (std::vector<double>{0.0, 0.25, 0.5, 0.75, 1.0}));
    // 0.3 / 0.1 rounds above 3: still three steps.
    EXPECT_EQ(time_grid(one_interval(0.3, 0.1), {}).levels.size(), 4U);
    EXPECT_EQ(times_of(time_grid(one_interval(1.0, 5.0), {})), (std::vector<double>{0.0, 1.0}));
}

TEST(TimeGrid, UsesTheStepSizeOfEachInterval) {
    TransientOptions options;
    options.step_end_time_s = {1.0, 3.0};
    options.step_size_s = {0.5, 1.0};
    EXPECT_EQ(times_of(time_grid(options, {})), (std::vector<double>{0.0, 0.5, 1.0, 2.0, 3.0}));
}

TEST(TimeGrid, LandsOnEveryScheduleAndFieldTimeUpToTheEnd) {
    TransientOptions options = one_interval(4.0, 10.0);
    options.field_time_s = {0.5, 4.0};
    KnobSchedules schedules;
    schedules.boron_change_ppm = KnobTable{.time_s = {0.0, 1.0, 9.0}, .value = {0.0, 1.0, 2.0}};
    schedules.rod_banks = {std::nullopt,
                           KnobTable{.time_s = {0.0, 2.0, 2.0}, .value = {8.0, 8.0, 0.0}}};
    const TimeGrid grid = time_grid(options, schedules);
    EXPECT_EQ(times_of(grid), (std::vector<double>{0.0, 0.5, 1.0, 2.0, 4.0}));
    std::vector<std::ptrdiff_t> fields;
    std::vector<int> jumps;
    for (const TimeLevel& level : grid.levels) {
        fields.push_back(level.field);
        jumps.push_back(level.jump ? 1 : 0);
    }
    EXPECT_EQ(fields, (std::vector<std::ptrdiff_t>{-1, 0, -1, -1, 1}));
    EXPECT_EQ(jumps, (std::vector<int>{0, 0, 0, 1, 0}));
}

// A trip between two steps, one at the start and one after the end. The speed is continuous there.
TEST(TimeGrid, ATripIsALevelButNoJump) {
    KnobSchedules schedules;
    for (const double trip : {0.0, 1.3, 7.0}) {
        PumpSchedule pump;
        pump.trip_time_s = trip;
        schedules.pumps.push_back(pump);
    }
    const TimeGrid grid = time_grid(one_interval(2.0, 1.0), schedules);
    EXPECT_EQ(times_of(grid), (std::vector<double>{0.0, 0.65, 1.3, 2.0}));
    for (const TimeLevel& level : grid.levels) {
        EXPECT_FALSE(level.jump) << level.time_s;
    }
    EXPECT_EQ(grid.schedules.pumps.at(1).trip_time_s, 1.3);
}

TEST(TimeGrid, AJumpAtTheStartMarksLevelZeroAndEqualValuesAreNoJump) {
    KnobSchedules schedules;
    schedules.boron_change_ppm = KnobTable{.time_s = {0.0, 0.0}, .value = {0.0, -50.0}};
    EXPECT_TRUE(time_grid(one_interval(1.0, 1.0), schedules).levels.front().jump);
    schedules.boron_change_ppm = KnobTable{.time_s = {0.0, 0.0}, .value = {0.0, 0.0}};
    EXPECT_FALSE(time_grid(one_interval(1.0, 1.0), schedules).levels.front().jump);
}

TEST(TimeGrid, TheSteamDemandLeavesItsSteadyValueAtALevel) {
    KnobSchedules schedules;
    schedules.steam_demand = nts::SteamDemandSchedule{
        .hold_until_s = 1.5, .fraction = {.time_s = {2.5, 3.5, 3.5}, .value = {0.5, 0.5, 0.7}}};
    schedules.steam_valves = {{.valve = 0, .opening = {.time_s = {0.5}, .value = {1.0}}}};
    TimeGrid grid = time_grid(one_interval(4.0, 10.0), schedules);
    EXPECT_EQ(times_of(grid), (std::vector<double>{0.0, 0.5, 1.5, 2.5, 3.5, 4.0}));
    EXPECT_FALSE(grid.levels[2].jump);
    EXPECT_TRUE(grid.levels[4].jump);
    // Without a ramp from the steady value the demand jumps there.
    schedules.steam_demand->hold_until_s = 2.5;
    grid = time_grid(one_interval(4.0, 10.0), schedules);
    EXPECT_EQ(times_of(grid), (std::vector<double>{0.0, 0.5, 2.5, 3.5, 4.0}));
    EXPECT_TRUE(grid.levels[2].jump);
}

// 0.1 + 0.2 is not 0.3 in binary. The two must be one level: a step of 5e-17 s would drown the
// balance in round-off, and the jump must belong to that level.
TEST(TimeGrid, TimesThatAgreeUpToRoundOffAreOneLevel) {
    constexpr double sum = 0.1 + 0.2;
    ASSERT_NE(sum, 0.3);
    TransientOptions options = one_interval(1.0, 10.0);
    options.field_time_s = {0.3};
    KnobSchedules schedules;
    schedules.boron_change_ppm = KnobTable{.time_s = {0.0, sum, sum}, .value = {0.0, 0.0, 9.0}};
    const TimeGrid grid = time_grid(options, schedules);
    EXPECT_EQ(times_of(grid), (std::vector<double>{0.0, 0.3, 1.0}));
    EXPECT_TRUE(grid.levels[1].jump);
    EXPECT_EQ(grid.levels[1].field, 0);
    if (!grid.schedules.boron_change_ppm) {
        FAIL() << "the schedule is lost";
    }
    EXPECT_EQ(knob_value(*grid.schedules.boron_change_ppm, 0.3), 0.0);
    EXPECT_EQ(knob_value(*grid.schedules.boron_change_ppm, 1.0), 9.0);
}

// The letdown follows the table that began last, whatever its kind; each begins after its first
// time.
TEST(PlantKnobsAt, TheLetdownFollowsTheTableThatBeganLast) {
    KnobSchedules schedules;
    schedules.letdown_water_volume_m3 = {.time_s = {1.0}, .value = {7.0}};
    schedules.letdown_pressure_pa = {.time_s = {2.0, 4.0}, .value = {2.0e6, 4.0e6}};
    schedules.letdown_flow_kg_per_s = {.time_s = {5.0, 7.0, 7.0}, .value = {1.0, 3.0, 6.0}};
    schedules.auxiliary_spray_part = {.time_s = {3.0}, .value = {0.5}};
    const auto at = [&schedules](double time_s) { return plant_knobs_at(schedules, time_s); };
    const auto expect = [&at](double time_s, std::optional<double> flow,
                              std::optional<double> pressure, std::optional<double> volume) {
        const PlantKnobs::Letdown letdown = at(time_s).letdown;
        EXPECT_EQ(letdown.flow_kg_per_s, flow) << time_s;
        EXPECT_EQ(letdown.pressure_pa, pressure) << time_s;
        EXPECT_EQ(letdown.water_volume_m3, volume) << time_s;
    };
    expect(1.0, {}, {}, {});
    expect(2.0, {}, {}, 7.0);
    expect(3.0, {}, 3.0e6, {});
    expect(5.0, {}, 4.0e6, {});
    expect(6.0, 2.0, {}, {});
    expect(7.0, 3.0, {}, {});
    expect(8.0, 6.0, {}, {});
    EXPECT_EQ(at(3.0).auxiliary_spray_part, 0.0);
    EXPECT_EQ(at(4.0).auxiliary_spray_part, 0.5);
}

} // namespace nts::kinetics
