// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Knob schedules in time and the time levels of a transient (problem input contract §8.1, §9).

#include "nts/io/problem.hpp"

#include <cstddef>
#include <vector>

namespace nts::kinetics {

// The value of `table` at time `time_s` >= 0: linear between points, constant after the last. At a
// jump (two points at one time) the value before it, which holds up to and at that time.
[[nodiscard]] double knob_value(const KnobTable& table, double time_s);

// One time level: the end of a step.
struct TimeLevel {
    double time_s = 0.0;
    // A knob jumps at this time, so the step that starts here is the first after a jump (TM §11.4).
    bool jump = false;
    // The index into TransientOptions::field_time_s when the fields of this level are asked for,
    // else -1.
    std::ptrdiff_t field = -1;
    // The interval of TransientOptions::step_end_time_s the step ending here lies in.
    std::size_t interval = 0;
};

// The time levels of a transient and the schedules its knobs follow.
struct TimeGrid {
    std::vector<TimeLevel> levels;
    // The input schedules with every time that is a level moved onto it: input times that agree
    // within 1e-12 of the end time are one level, at the earliest of them.
    KnobSchedules schedules;
};

// The levels (contract §8.1): level 0 at time 0, then every step end time, field time and schedule
// time up to the end, and between two neighbours of these the fewest equal steps none of which is
// longer than the step size in force (by more than 1e-9 of it). The last level is the end of the
// transient; the levels are strictly increasing.
// Preconditions: options and schedules satisfy problem input contract §8.1 and §9.
[[nodiscard]] TimeGrid time_grid(const TransientOptions& options, const KnobSchedules& schedules);

} // namespace nts::kinetics
