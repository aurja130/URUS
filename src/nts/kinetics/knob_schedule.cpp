// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/kinetics/knob_schedule.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/problem.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <vector>

namespace nts::kinetics {
namespace {

// Input times closer than this fraction of the end time are one level.
constexpr double coincidence = 1.0e-12;
// A step may exceed the step size by this fraction, so that round-off adds no step.
constexpr double step_excess = 1.0e-9;

// Calls `visit` with every table of `schedules`.
template <typename Schedules, typename Visit>
void for_each_table(Schedules& schedules, const Visit& visit) {
    for (auto& bank : schedules.rod_banks) {
        if (bank) {
            visit(*bank);
        }
    }
    for (auto* table :
         {&schedules.boron_change_ppm, &schedules.power_fraction, &schedules.heat_load_fraction,
          &schedules.flow_fraction, &schedules.pressure_change_pa, &schedules.pressurizer_heaters,
          &schedules.pressurizer_spray, &schedules.pressurizer_relief_valves,
          &schedules.charging_flow_kg_per_s, &schedules.charged_boron_ppm,
          &schedules.letdown_flow_kg_per_s, &schedules.letdown_pressure_pa,
          &schedules.letdown_water_volume_m3, &schedules.auxiliary_spray_part,
          &schedules.feedwater_temperature_k}) {
        if (*table) {
            visit(**table);
        }
    }
    for (auto& pump : schedules.pumps) {
        if (pump.speed_fraction) {
            visit(*pump.speed_fraction);
        }
    }
    for (auto& part : schedules.parts) {
        visit(part.value);
    }
    if (schedules.steam_demand) {
        visit(schedules.steam_demand->fraction);
    }
    for (auto& valve : schedules.steam_valves) {
        visit(valve.opening);
    }
}

// Whether `table` has two different values at `time_s`, one of its times.
bool jumps_at(const KnobTable& table, double time_s) {
    const auto [first, last] = std::ranges::equal_range(table.time_s, time_s);
    if (std::distance(first, last) < 2) {
        return false;
    }
    const auto index = static_cast<std::size_t>(std::distance(table.time_s.begin(), first));
    return table.value[index] != table.value[index + 1];
}

// The required times in (0, end], strictly increasing by more than `tolerance`.
std::vector<double> required_times(const TransientOptions& options, const KnobSchedules& schedules,
                                   double end, double tolerance) {
    std::vector<double> times = options.step_end_time_s;
    times.insert(times.end(), options.field_time_s.begin(), options.field_time_s.end());
    for_each_table(schedules, [&](const KnobTable& table) {
        std::ranges::copy_if(table.time_s, std::back_inserter(times),
                             [end](double time) { return time <= end; });
    });
    for (const PumpSchedule& pump : schedules.pumps) {
        if (pump.trip_time_s && *pump.trip_time_s <= end) {
            times.push_back(*pump.trip_time_s);
        }
    }
    if (schedules.steam_demand && schedules.steam_demand->hold_until_s <= end) {
        times.push_back(schedules.steam_demand->hold_until_s);
    }
    std::ranges::sort(times);
    std::vector<double> distinct;
    double before = 0.0;
    for (const double time : times) {
        if (time > before + tolerance) {
            distinct.push_back(time);
            before = time;
        }
    }
    return distinct;
}

// `time` moved onto the required time (or 0) it coincides with.
double on_level(double time, const std::vector<double>& required, double tolerance) {
    const auto after = std::ranges::upper_bound(required, time);
    const double level = after == required.begin() ? 0.0 : *std::prev(after);
    return time - level <= tolerance ? level : time;
}

} // namespace

double knob_value(const KnobTable& table, double time_s) {
    NTS_ASSERT(!table.time_s.empty() && table.time_s.size() == table.value.size(),
               "a knob table holds one value per time");
    const auto at = std::ranges::lower_bound(table.time_s, time_s);
    if (at == table.time_s.end()) {
        return table.value.back();
    }
    const auto index = static_cast<std::size_t>(std::distance(table.time_s.begin(), at));
    if (*at == time_s || index == 0) {
        return table.value[index];
    }
    const double start = table.time_s[index - 1];
    const double fraction = (time_s - start) / (table.time_s[index] - start);
    return table.value[index - 1] + (fraction * (table.value[index] - table.value[index - 1]));
}

TimeGrid time_grid(const TransientOptions& options, const KnobSchedules& schedules) {
    NTS_ASSERT(!options.step_end_time_s.empty() &&
                   options.step_end_time_s.size() == options.step_size_s.size(),
               "a transient has one step size per interval");
    const double tolerance = coincidence * options.step_end_time_s.back();
    const std::vector<double> required =
        required_times(options, schedules, options.step_end_time_s.back(), tolerance);
    TimeGrid grid{.levels = {}, .schedules = schedules};
    for_each_table(grid.schedules, [&](KnobTable& table) {
        for (double& time : table.time_s) {
            time = on_level(time, required, tolerance);
        }
    });
    for (PumpSchedule& pump : grid.schedules.pumps) {
        if (pump.trip_time_s) {
            pump.trip_time_s = on_level(*pump.trip_time_s, required, tolerance);
        }
    }
    std::optional<SteamDemandSchedule>& demand = grid.schedules.steam_demand;
    if (demand) {
        demand->hold_until_s = on_level(demand->hold_until_s, required, tolerance);
    }
    const auto level_at = [&](double time) {
        TimeLevel level{.time_s = time};
        for_each_table(grid.schedules, [&](const KnobTable& table) {
            level.jump = level.jump || jumps_at(table, time);
        });
        // From the demand of the steady state to the first one asked for.
        level.jump = level.jump || (demand && demand->hold_until_s == time &&
                                    demand->fraction.time_s.front() == time);
        for (std::size_t field = 0; field < options.field_time_s.size(); ++field) {
            if (on_level(options.field_time_s[field], required, tolerance) == time) {
                level.field = static_cast<std::ptrdiff_t>(field);
            }
        }
        return level;
    };

    grid.levels.push_back(level_at(0.0));
    std::size_t interval = 0;
    for (const double end : required) {
        const double start = grid.levels.back().time_s;
        // The step size in force: that of the first interval ending after `start`.
        while (interval + 1 < options.step_end_time_s.size() &&
               on_level(options.step_end_time_s[interval], required, tolerance) <= start) {
            ++interval;
        }
        const double exact = (end - start) / options.step_size_s[interval];
        const auto steps =
            static_cast<std::size_t>(std::max(1.0, std::ceil(exact * (1.0 - step_excess))));
        for (std::size_t step = 1; step < steps; ++step) {
            const double fraction = static_cast<double>(step) / static_cast<double>(steps);
            grid.levels.push_back(
                TimeLevel{.time_s = start + (fraction * (end - start)), .interval = interval});
        }
        grid.levels.push_back(level_at(end));
        grid.levels.back().interval = interval;
    }
    return grid;
}

} // namespace nts::kinetics
