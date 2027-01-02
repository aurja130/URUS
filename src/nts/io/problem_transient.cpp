// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/hdf5_reading.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/io/problem_reading.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/water_properties.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <initializer_list>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace nts::problem_detail {
namespace {

constexpr std::array<std::string_view, 23> transient_members{"step_end_time",
                                                             "step_size",
                                                             "field_time",
                                                             "theta",
                                                             "exponential_transform",
                                                             "transform_exponent_limit",
                                                             "transform_step_ratio_limit",
                                                             "step_residual_tolerance",
                                                             "step_iteration_limit",
                                                             "nodal_update_threshold",
                                                             "nodal_update_tolerance",
                                                             "nodal_update_limit",
                                                             "delayed_fractions",
                                                             "coupled_tolerance",
                                                             "coupled_pass_limit",
                                                             "coupling_sequence",
                                                             "decay_heat",
                                                             "step_control",
                                                             "step_power_change_limit",
                                                             "step_halving_limit",
                                                             "step_easy_count",
                                                             "xenon_samarium",
                                                             "power_control"};
constexpr std::array<std::string_view, 16> schedules_members{
    "letdown",       "pumps",        "rod_banks",    "boron",
    "power",         "heat_load",    "flow",         "pressure",
    "pressurizer",   "charging",     "valves",       "heaters",
    "water_sources", "steam_demand", "steam_valves", "feedwater_temperature"};
constexpr std::array<std::string_view, 13> plant_schedules{"letdown",
                                                           "heat_load",
                                                           "flow",
                                                           "pressure",
                                                           "pumps",
                                                           "pressurizer",
                                                           "charging",
                                                           "valves",
                                                           "heaters",
                                                           "water_sources",
                                                           "steam_demand",
                                                           "steam_valves",
                                                           "feedwater_temperature"};
constexpr std::array<std::string_view, 3> steam_demand_members{"time", "fraction", "hold_until"};
constexpr std::array<std::string_view, 3> charging_schedules{"flow", "boron", "auxiliary_spray"};
constexpr std::array<std::string_view, 3> pressurizer_schedules{"heaters", "spray",
                                                                "relief_valves"};
constexpr std::array<std::string_view, 2> bank_schedule_members{"time", "position"};
constexpr std::array<std::string_view, 2> boron_schedule_members{"time", "change"};
constexpr std::array<DelayedFractions, 2> delayed_fraction_choices{DelayedFractions::effective,
                                                                   DelayedFractions::physical};
constexpr std::array<CouplingSequence, 2> coupling_sequence_choices{CouplingSequence::converged,
                                                                    CouplingSequence::parcs};
constexpr std::int64_t largest_halving_limit = 30; // §8.1
constexpr std::string_view unit_second = "s";
constexpr double maximum_interval_steps = 1.0e7; // §8.1

bool is_theta(double value) {
    return std::isfinite(value) && value >= 0.5 && value <= 1.0;
}

bool is_at_least_one(double value) {
    return std::isfinite(value) && value >= 1.0;
}

constexpr FloatRule theta_rule{.text = "in [0.5, 1]", .holds = is_theta};
constexpr FloatRule at_least_one_rule{.text = "finite and at least 1", .holds = is_at_least_one};

// The float64 array `name` of `group` (at `path`), rank 1, in `units` when given (a setting has
// none): of `length` elements when given, else of n >= 1. nullopt when unusable (diagnosed). A
// wrong unit is reported, not fatal.
std::optional<std::vector<double>> read_series(Reporter& reporter, const H5::Group& group,
                                               const std::string& path, const std::string& name,
                                               std::optional<std::string_view> units,
                                               std::optional<std::size_t> length) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return std::nullopt;
    }
    if (units) {
        static_cast<void>(check_units(reporter, *dataset, location, *units));
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    const bool shape_ok = shape.size() == 1 && (length ? shape[0] == *length : shape[0] >= 1);
    if (!shape_ok) {
        reporter.add(location, length
                                   ? std::format("shape {} is not [{}]", join(shape), *length)
                                   : std::format("shape {} is not [n] with n >= 1", join(shape)));
        return std::nullopt;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    return values;
}

// Reports each element of `values` that breaks `rule`, at entry "index i". True when none does.
bool check_elements(Reporter& reporter, const std::string& location, std::span<const double> values,
                    const FloatRule& rule) {
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (!rule.holds(values[i])) {
            ok = false;
            entries.add([i] { return std::format("index {}", i); },
                        std::format("value {} is not {}", values[i], rule.text));
        }
    }
    entries.finish();
    return ok;
}

// Reports each element that does not exceed its predecessor (or does not exceed it strictly when
// `strict`). Only called once every value is finite, since the ordered compares need that.
bool check_order(Reporter& reporter, const std::string& location, std::span<const double> values,
                 bool strict) {
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 1; i < values.size(); ++i) {
        const bool in_order = strict ? std::isgreater(values[i], values[i - 1])
                                     : !std::isless(values[i], values[i - 1]);
        if (!in_order) {
            ok = false;
            entries.add([i] { return std::format("index {}", i); },
                        std::format("value {} is {} {}", values[i],
                                    strict ? "not greater than" : "less than", values[i - 1]));
        }
    }
    entries.finish();
    return ok;
}

// Reports each value after `limit`. True when none is.
bool check_not_after(Reporter& reporter, const std::string& location,
                     std::span<const double> values, double limit) {
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (std::isgreater(values[i], limit)) {
            ok = false;
            entries.add([i] { return std::format("index {}", i); },
                        std::format("value {} is after the transient end {}", values[i], limit));
        }
    }
    entries.finish();
    return ok;
}

// Reports each value that repeats three times in a row. Only called on finite values.
bool check_triples(Reporter& reporter, const std::string& location, std::span<const double> times) {
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 2; i < times.size(); ++i) {
        if (times[i] == times[i - 1] && times[i - 1] == times[i - 2]) {
            ok = false;
            entries.add([i] { return std::format("index {}", i); },
                        std::format("time {} repeats three times in a row", times[i]));
        }
    }
    entries.finish();
    return ok;
}

// The schedule times (§9): each finite, the first 0, non-decreasing, and no value three times in a
// row. The ordered checks run only once every value is finite.
bool check_schedule_times(Reporter& reporter, const std::string& location,
                          std::span<const double> times, bool may_start_later = false) {
    if (!check_elements(reporter, location, times, finite_rule)) {
        return false;
    }
    if (may_start_later ? times.front() < 0.0 : times.front() != 0.0) {
        reporter.add(location, "index 0",
                     std::format("first time {} is {}", times.front(),
                                 may_start_later ? "negative" : "not 0"));
        return false;
    }
    if (!check_order(reporter, location, times, false)) {
        return false;
    }
    return check_triples(reporter, location, times);
}

// The rod position values (§9): each finite and within [0, maximum] steps when `maximum` is known.
bool check_positions(Reporter& reporter, const std::string& location,
                     std::span<const double> positions, std::optional<double> maximum) {
    if (!check_elements(reporter, location, positions, finite_rule)) {
        return false;
    }
    if (!maximum) {
        return true;
    }
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < positions.size(); ++i) {
        if (std::isless(positions[i], 0.0) || std::isgreater(positions[i], *maximum)) {
            ok = false;
            entries.add([i] { return std::format("index {}", i); },
                        std::format("value {} is not in [0, {}] steps", positions[i], *maximum));
        }
    }
    entries.finish();
    return ok;
}

// The boron change values (§9): each finite and the first 0 ppm.
bool check_changes(Reporter& reporter, const std::string& location,
                   std::span<const double> change) {
    if (!check_elements(reporter, location, change, finite_rule)) {
        return false;
    }
    if (change.front() != 0.0) {
        reporter.add(location, "index 0",
                     std::format("first value {} is not 0 ppm", change.front()));
        return false;
    }
    return true;
}

// Sets `target` from the float64 scalar `name` of the transient group when present; `rule` must
// hold for it (§8.1). False when present and unusable (diagnosed).
bool read_setting_float(Reporter& reporter, const H5::Group& group, const std::string& path,
                        const std::string& name, const FloatRule& rule, double& target) {
    if (!group.nameExists(name)) {
        return true;
    }
    const std::optional<double> value =
        read_float_scalar(reporter, group, path, name, std::nullopt);
    if (!value) {
        return false;
    }
    if (!rule.holds(*value)) {
        reporter.add(child_location(path, name),
                     std::format("value {} is not {}", *value, rule.text));
        return false;
    }
    target = *value;
    return true;
}

// Sets `target` from the integer `name` of the transient group (§8.1) when present; at least 1.
// False when unusable (diagnosed).
bool read_count(Reporter& reporter, const H5::Group& group, const std::string& path,
                const std::string& name, std::int64_t& target, std::int64_t least = 1) {
    if (!group.nameExists(name)) {
        return true;
    }
    const std::optional<std::int64_t> value = read_integer_scalar(reporter, group, path, name);
    if (!value) {
        return false;
    }
    if (*value < least) {
        reporter.add(child_location(path, name),
                     std::format("value {} is not at least {}", *value, least));
        return false;
    }
    target = *value;
    return true;
}

// step_end_time (§8.1): finite, positive and strictly increasing; the last one ends the transient.
bool read_end_times(Reporter& reporter, const H5::Group& group, const std::string& path,
                    TransientOptions& options) {
    const std::optional<std::vector<double>> values =
        read_series(reporter, group, path, "step_end_time", std::nullopt, std::nullopt);
    if (!values) {
        return false;
    }
    const std::string location = child_location(path, "step_end_time");
    if (!check_elements(reporter, location, *values, positive_rule)) {
        return false;
    }
    if (!check_order(reporter, location, *values, true)) {
        return false;
    }
    options.step_end_time_s = *values;
    return true;
}

// Reports each interval that `sizes` divides into more than maximum_interval_steps steps.
bool check_step_counts(Reporter& reporter, const std::string& location,
                       std::span<const double> sizes, std::span<const double> ends) {
    bool ok = true;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        const double length = ends[i] - (i == 0 ? 0.0 : ends[i - 1]);
        if (length > maximum_interval_steps * sizes[i]) {
            ok = false;
            entries.add(
                [i] { return std::format("index {}", i); },
                std::format("value {} divides an interval of {} s into more than {:g} steps",
                            sizes[i], length, maximum_interval_steps));
        }
    }
    entries.finish();
    return ok;
}

// step_size (§8.1): finite and positive, one per step_end_time interval. The length is that of
// step_end_time when that was read.
bool read_step_sizes(Reporter& reporter, const H5::Group& group, const std::string& path,
                     TransientOptions& options) {
    const std::optional<std::size_t> length =
        options.step_end_time_s.empty()
            ? std::nullopt
            : std::optional<std::size_t>(options.step_end_time_s.size());
    const std::optional<std::vector<double>> values =
        read_series(reporter, group, path, "step_size", std::nullopt, length);
    if (!values) {
        return false;
    }
    if (!check_elements(reporter, child_location(path, "step_size"), *values, positive_rule)) {
        return false;
    }
    if (!options.step_end_time_s.empty() &&
        !check_step_counts(reporter, child_location(path, "step_size"), *values,
                           options.step_end_time_s)) {
        return false;
    }
    options.step_size_s = *values;
    return true;
}

// field_time (§8.1), optional: finite, positive, strictly increasing, and not after the transient
// end when that is known.
bool read_field_times(Reporter& reporter, const H5::Group& group, const std::string& path,
                      TransientOptions& options) {
    if (!group.nameExists("field_time")) {
        return true;
    }
    const std::optional<std::vector<double>> values =
        read_series(reporter, group, path, "field_time", std::nullopt, std::nullopt);
    if (!values) {
        return false;
    }
    const std::string location = child_location(path, "field_time");
    if (!check_elements(reporter, location, *values, positive_rule)) {
        return false;
    }
    if (!check_order(reporter, location, *values, true)) {
        return false;
    }
    if (!options.step_end_time_s.empty() &&
        !check_not_after(reporter, location, *values, options.step_end_time_s.back())) {
        return false;
    }
    options.field_time_s = *values;
    return true;
}

// Whether the library marks (composition, state) valid; an invalid entry may hold anything.
bool is_valid(const CompositionSet& set, std::size_t composition, std::size_t state) {
    return set.valid[(composition * set.state_count) + state] != 0;
}

// The sum of the delayed-group components of `table` at (composition, state) (§3.3).
double precursor_sum(const QuantityTable& table, std::size_t composition, std::size_t state,
                     std::size_t state_count) {
    const std::size_t first = ((composition * state_count) + state) * table.components;
    double sum = 0.0;
    for (std::size_t group = 0; group < table.components; ++group) {
        sum += table.value[first + group];
    }
    return sum;
}

// True when Σβ > 0 in some state of `composition` of `set`.
bool has_positive_beta(const CompositionSet& set, std::size_t composition) {
    const QuantityTable* beta = set.find(Quantity::beta);
    if (beta == nullptr) {
        return false;
    }
    for (std::size_t state = 0; state < set.state_count; ++state) {
        if (is_valid(set, composition, state) &&
            precursor_sum(*beta, composition, state, set.state_count) > 0.0) {
            return true;
        }
    }
    return false;
}

// Check 17 (§8.1, §10 item 17): with effective delayed fractions, each composition set bound by an
// input composition with a positive beta lacks beta_effective; reported once per set.
bool check_effective_fractions(Reporter& reporter, const std::string& location,
                               const NodalLibrary& library,
                               const std::vector<BoundComposition>& compositions) {
    const std::string_view required = quantity_spec(Quantity::beta_effective).name;
    std::vector<bool> reported(library.composition_sets.size(), false);
    bool ok = true;
    for (const BoundComposition& bound : compositions) {
        const CompositionSet& set = library.composition_sets[bound.set];
        if (set.find(Quantity::beta_effective) != nullptr || reported[bound.set] ||
            !has_positive_beta(set, bound.composition)) {
            continue;
        }
        reported[bound.set] = true;
        ok = false;
        reporter.add(location, std::format("composition set '{}' lacks {}", set.name, required));
    }
    return ok;
}

// Σβ_eff/Σβ averaged over the valid states of `composition` with Σβ > 0 (§8.1); 1 when there is
// none.
double composition_ratio(const CompositionSet& set, std::size_t composition) {
    const QuantityTable* beta = set.find(Quantity::beta);
    const QuantityTable* effective = set.find(Quantity::beta_effective);
    if (beta == nullptr || effective == nullptr) {
        return 1.0;
    }
    double sum = 0.0;
    std::size_t count = 0;
    for (std::size_t state = 0; state < set.state_count; ++state) {
        if (!is_valid(set, composition, state)) {
            continue;
        }
        const double total = precursor_sum(*beta, composition, state, set.state_count);
        if (total > 0.0) {
            sum += precursor_sum(*effective, composition, state, set.state_count) / total;
            ++count;
        }
    }
    return count == 0 ? 1.0 : sum / static_cast<double>(count);
}

std::string_view poison_motion_name(bool moving) {
    return moving ? "transient" : "frozen";
}

std::string_view power_control_name(bool held) {
    return held ? "boron" : "none";
}

// θ (§8.1): one for all steps, or one per interval.
bool read_theta(Reporter& reporter, const H5::Group& group, const std::string& path,
                TransientOptions& options) {
    const std::string name = "theta";
    if (is_child(group, name, H5O_TYPE_DATASET) && !dimensions(group.openDataSet(name)).empty()) {
        std::optional<std::vector<double>> values =
            read_series(reporter, group, path, name, std::nullopt, options.step_end_time_s.size());
        if (!values || !check_elements(reporter, child_location(path, name), *values, theta_rule)) {
            return false;
        }
        options.theta = std::move(*values);
        return true;
    }
    return read_setting_float(reporter, group, path, name, theta_rule, options.theta.front());
}

// The coupled passes of a step (§8.1).
bool read_feedback_settings(Reporter& reporter, const H5::Group& group, const std::string& path,
                            TransientOptions& options) {
    bool ok = read_setting_float(reporter, group, path, "coupled_tolerance", open_unit_rule,
                                 options.coupled_tolerance);
    ok = read_count(reporter, group, path, "coupled_pass_limit", options.coupled_pass_limit, 2) &&
         ok;
    read_named_choice(reporter, group, path, "coupling_sequence", coupling_sequence_choices,
                      coupling_sequence_name, "'converged' or 'parcs'", options.coupling_sequence);
    return ok;
}

// The input compositions of the map at the heated nodes: those whose decay heat a transient follows
// (TM §18.3), a rodded one only where the map holds it.
std::set<std::size_t> heated_compositions(const ProblemInput& input) {
    std::set<std::size_t> heated;
    if (!input.thermal_hydraulics) {
        return heated;
    }
    const ThermalHydraulicDescription& hydraulics = *input.thermal_hydraulics;
    const ReactorDescription& reactor = input.reactor;
    const std::size_t plane = reactor.nx() * reactor.ny();
    for (const std::size_t position : reactor.node_positions) {
        const std::size_t layer = position / plane;
        if (hydraulics.channel_map[position % plane] >= 0 &&
            layer >= hydraulics.first_heated_layer && layer <= hydraulics.last_heated_layer) {
            heated.insert(static_cast<std::size_t>(reactor.composition_map[position]));
        }
    }
    return heated;
}

// The first set of a heated node without decay-heat fractions; nullptr when there is none.
const CompositionSet* set_without_decay_heat(const ProblemInput& input, const NodalLibrary& library,
                                             const std::vector<BoundComposition>& compositions) {
    for (const std::size_t composition : heated_compositions(input)) {
        const CompositionSet& set = library.composition_sets[compositions[composition].set];
        if (set.find(Quantity::decay_heat_fraction) == nullptr) {
            return &set;
        }
    }
    return nullptr;
}

// decay_heat (§8.1): 1 needs the library's data; absent, it is 1 when the library has them and the
// run has feedback.
bool read_decay_heat(Reporter& reporter, const H5::Group& group, const std::string& path,
                     const ProblemInput& input, const std::optional<NodalLibrary>& library,
                     const std::optional<std::vector<BoundComposition>>& compositions,
                     TransientOptions& options) {
    const std::string name = "decay_heat";
    const bool given = group.nameExists(name);
    read_flag(reporter, group, path, name, options.decay_heat);
    if (!library || !compositions) {
        return true;
    }
    if (!given) {
        options.decay_heat = input.coupling_options.feedback && !options.power_held &&
                             library->decay_heat &&
                             set_without_decay_heat(input, *library, *compositions) == nullptr;
        return true;
    }
    if (!options.decay_heat) {
        return true;
    }
    if (!library->decay_heat) {
        reporter.add(child_location(path, name), "the library lacks /decay_heat");
        return false;
    }
    if (const CompositionSet* lacking = set_without_decay_heat(input, *library, *compositions)) {
        reporter.add(child_location(path, name),
                     std::format("composition set '{}' lacks decay_heat_fraction", lacking->name));
        return false;
    }
    return true;
}

// The step control (§8.1, TM §18.5).
bool read_step_control(Reporter& reporter, const H5::Group& group, const std::string& path,
                       TransientOptions& options) {
    read_flag(reporter, group, path, "step_control", options.step_control);
    bool ok = read_setting_float(reporter, group, path, "step_power_change_limit", positive_rule,
                                 options.step_power_change_limit);
    ok = read_count(reporter, group, path, "step_easy_count", options.step_easy_count) && ok;
    const std::string name = "step_halving_limit";
    if (group.nameExists(name)) {
        const std::optional<std::int64_t> value = read_integer_scalar(reporter, group, path, name);
        if (value && (*value < 0 || *value > largest_halving_limit)) {
            reporter.add(child_location(path, name),
                         std::format("value {} is not in 0 to {}", *value, largest_halving_limit));
            return false;
        }
        options.step_halving_limit = value.value_or(options.step_halving_limit);
        ok = ok && value.has_value();
    }
    return ok;
}

// The boron schedule of `schedules` (§9): time and change, the first change 0 ppm.
void read_boron_schedule(Reporter& reporter, const H5::Group& schedules, const std::string& path,
                         std::optional<KnobTable>& boron) {
    if (!schedules.nameExists("boron")) {
        return;
    }
    const std::string boron_path = child_location(path, "boron");
    const std::optional<H5::Group> group = open_group(reporter, schedules, path, "boron");
    if (!group) {
        return;
    }
    check_members(reporter, *group, boron_path, boron_schedule_members);
    const std::optional<std::vector<double>> times =
        read_series(reporter, *group, boron_path, "time", unit_second, std::nullopt);
    if (!times) {
        return;
    }
    const std::optional<std::vector<double>> change =
        read_series(reporter, *group, boron_path, "change", unit_ppm,
                    std::optional<std::size_t>(times->size()));
    if (!change) {
        return;
    }
    bool ok = check_schedule_times(reporter, child_location(boron_path, "time"), *times);
    ok = check_changes(reporter, child_location(boron_path, "change"), *change) && ok;
    if (ok) {
        boron = KnobTable{.time_s = *times, .value = *change};
    }
}

// The schedule `name` of `schedules` (§9) as time and a series `values_name`, whose values keep to
// `rule` and start at `first`, or anywhere without it; the times start at 0 or, with
// `may_start_later`, after it.
void read_knob_schedule(Reporter& reporter, const H5::Group& schedules, const std::string& path,
                        const std::string& name, const std::string& values_name,
                        std::string_view units, const FloatRule& rule, std::optional<double> first,
                        std::optional<KnobTable>& knob, bool may_start_later = false) {
    if (!schedules.nameExists(name)) {
        return;
    }
    const std::string knob_path = child_location(path, name);
    const std::optional<H5::Group> group = open_group(reporter, schedules, path, name);
    if (!group) {
        return;
    }
    const std::array<std::string_view, 2> members{"time", values_name};
    check_members(reporter, *group, knob_path, members);
    const std::optional<std::vector<double>> times =
        read_series(reporter, *group, knob_path, "time", unit_second, std::nullopt);
    if (!times) {
        return;
    }
    const std::optional<std::vector<double>> values = read_series(
        reporter, *group, knob_path, values_name, units, std::optional<std::size_t>(times->size()));
    if (!values) {
        return;
    }
    const std::string location = child_location(knob_path, values_name);
    bool ok =
        check_schedule_times(reporter, child_location(knob_path, "time"), *times, may_start_later);
    ok = check_elements(reporter, location, *values, rule) && ok;
    if (ok && first && values->front() != *first) {
        reporter.add(location,
                     std::format("the first value {} is not {}", values->front(), *first));
        ok = false;
    }
    if (ok) {
        knob = KnobTable{.time_s = *times, .value = *values};
    }
}

// The maximum_step of `bank` when it is usable (check 10), else nullopt.
std::optional<double> maximum_of(const ScheduleBanks& banks, std::size_t bank) {
    if (bank >= banks.maximum_step.size()) {
        return std::nullopt;
    }
    return banks.maximum_step[bank];
}

// One rod bank's group (§9): time and position of the bank `bank`. The first position equals the
// bank's rod_bank_position and the positions lie within its maximum_step. nullopt when unusable.
std::optional<KnobTable> read_bank_schedule(Reporter& reporter, const H5::Group& group,
                                            const std::string& path, std::size_t bank,
                                            const ScheduleBanks& banks,
                                            std::span<const std::optional<double>> rod_positions) {
    check_members(reporter, group, path, bank_schedule_members);
    const std::optional<std::vector<double>> times =
        read_series(reporter, group, path, "time", unit_second, std::nullopt);
    if (!times) {
        return std::nullopt;
    }
    const std::optional<std::vector<double>> positions =
        read_series(reporter, group, path, "position", unit_dimensionless,
                    std::optional<std::size_t>(times->size()));
    if (!positions) {
        return std::nullopt;
    }
    const std::string position_path = child_location(path, "position");
    bool ok = check_schedule_times(reporter, child_location(path, "time"), *times);
    ok = check_positions(reporter, position_path, *positions, maximum_of(banks, bank)) && ok;
    const std::optional<double> initial =
        bank < rod_positions.size() ? rod_positions[bank] : std::nullopt;
    if (ok && initial && (*positions).front() != *initial) {
        reporter.add(position_path, "index 0",
                     std::format("first position {} is not rod_bank_position {}",
                                 positions->front(), *initial));
        ok = false;
    }
    if (!ok) {
        return std::nullopt;
    }
    return KnobTable{.time_s = *times, .value = *positions};
}

// The bank group `name` of the rod_banks group (§9): its index must name an existing bank.
void store_bank_schedule(Reporter& reporter, const H5::Group& rod_group,
                         const std::string& rod_path, const std::string& name,
                         const ScheduleBanks& banks,
                         std::span<const std::optional<double>> rod_positions,
                         std::vector<std::optional<KnobTable>>& tables) {
    const std::string location = child_location(rod_path, name);
    if (detail::is_external_link(rod_group, name)) {
        reporter.add(location, std::string(external_link_message));
        return;
    }
    const std::optional<std::size_t> index = bank_index_of(name);
    if (!index) {
        reporter.add(location, "group name is not a bank index (decimal, no leading zero)");
        return;
    }
    if (banks.count && *index >= *banks.count) {
        reporter.add(location, "rod bank does not exist");
        return;
    }
    const std::optional<H5::Group> group = open_group(reporter, rod_group, rod_path, name);
    if (!group) {
        return;
    }
    std::optional<KnobTable> table =
        read_bank_schedule(reporter, *group, location, *index, banks, rod_positions);
    if (table && *index < tables.size()) {
        tables[*index] = std::move(*table);
    }
}

// The rod bank schedules of `schedules` (§9): one group per bank, named by its index. Entries
// stay empty for banks without a schedule; the vector is empty when no bank has one.
void read_rod_schedules(Reporter& reporter, const H5::Group& schedules, const std::string& path,
                        const ScheduleBanks& banks,
                        std::span<const std::optional<double>> rod_positions,
                        std::vector<std::optional<KnobTable>>& tables) {
    if (!schedules.nameExists("rod_banks")) {
        return;
    }
    const std::string rod_path = child_location(path, "rod_banks");
    const std::optional<H5::Group> rod_group = open_group(reporter, schedules, path, "rod_banks");
    if (!rod_group) {
        return;
    }
    std::vector<std::string> names;
    if (!guarded_read(reporter, rod_path, [&] { names = member_names(*rod_group); })) {
        return;
    }
    // With an unknown count the banks are diagnosed already and no table is kept.
    tables.resize(banks.count.value_or(0));
    for (const std::string& name : names) {
        store_bank_schedule(reporter, *rod_group, rod_path, name, banks, rod_positions, tables);
    }
    if (std::ranges::none_of(
            tables, [](const std::optional<KnobTable>& table) { return table.has_value(); })) {
        tables.clear();
    }
}

// A node whose boron at a change point breaks a bound: how far (> 0), the boron and the bound.
struct BoronExcess {
    std::size_t node = 0;
    double excess_ppm = 0.0;
    double boron_ppm = 0.0;
    double bound_ppm = 0.0;
    const CompositionSet* set = nullptr;
};

void keep_largest(std::optional<BoronExcess>& worst, const BoronExcess& candidate) {
    if (candidate.excess_ppm > 0.0 && (!worst || candidate.excess_ppm > worst->excess_ppm)) {
        worst = candidate;
    }
}

const AxisPoints* boron_axis(const CompositionSet& set) {
    const auto axis = std::ranges::find(set.axes, StateAxis::boron, &AxisPoints::axis);
    return axis == set.axes.end() ? nullptr : &*axis;
}

// What moving poisons and a power held by boron (§8.1) need and exclude.
bool check_poison_motion(Reporter& reporter, const std::string& path, const ProblemInput& input,
                         const TransientOptions& options) {
    bool ok = true;
    for (const auto& [name, on] : {std::pair{"decay_heat", options.decay_heat},
                                   std::pair{"step_control", options.step_control}}) {
        if (options.power_held && on) {
            reporter.add(child_location(path, name),
                         "1 is rejected with power_control boron, which has neither");
            ok = false;
        }
    }
    if (options.moving_poisons && input.xenon_samarium == PoisonOption::none) {
        reporter.add(child_location(path, "xenon_samarium"),
                     "transient needs the setting xenon_samarium equilibrium or input");
        ok = false;
    }
    if (options.power_held && !options.moving_poisons) {
        reporter.add(child_location(path, "power_control"),
                     "boron needs the transient's xenon_samarium transient");
        ok = false;
    }
    return ok;
}

// The component of `network` that is the pump `name`.
std::optional<std::size_t> find_pump(const plant::LoopNetwork& network, const std::string& name) {
    const auto found = std::ranges::find(network.components, name, &plant::Component::name);
    if (found == network.components.end() || !std::holds_alternative<plant::Pump>(found->data)) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(found - network.components.begin());
}

// One pump's group (§9): `time` and `speed`, or `trip_time`. nullopt when unusable.
std::optional<PumpSchedule> read_pump_schedule(Reporter& reporter, const H5::Group& pumps,
                                               const std::string& path, const std::string& name,
                                               bool at_rest) {
    const std::string location = child_location(path, name);
    const std::optional<H5::Group> group = open_group(reporter, pumps, path, name);
    if (!group) {
        return std::nullopt;
    }
    PumpSchedule schedule;
    if (!group->nameExists("trip_time")) {
        read_knob_schedule(reporter, pumps, path, name, "speed", "1", non_negative_rule,
                           at_rest ? 0.0 : 1.0, schedule.speed_fraction);
        return schedule.speed_fraction ? std::optional(schedule) : std::nullopt;
    }
    if (group->nameExists("time") || group->nameExists("speed")) {
        reporter.add(location, "has a trip_time and a speed; a pump has one of the two");
        return std::nullopt;
    }
    if (at_rest) {
        reporter.add(child_location(location, "trip_time"), "a pump at rest has nothing to trip");
        return std::nullopt;
    }
    constexpr std::array<std::string_view, 1> trip_members{"trip_time"};
    check_members(reporter, *group, location, trip_members);
    const std::optional<double> trip =
        read_float_scalar(reporter, *group, location, "trip_time", unit_second);
    if (!trip) {
        return std::nullopt;
    }
    if (!std::isfinite(*trip) || *trip < 0.0) {
        reporter.add(child_location(location, "trip_time"),
                     std::format("value {} is not finite and non-negative", *trip));
        return std::nullopt;
    }
    schedule.trip_time_s = trip;
    return schedule;
}

} // namespace

std::vector<std::size_t> read_pumps_at_rest(Reporter& reporter, const Document& control,
                                            bool plant_present,
                                            const std::optional<plant::LoopNetwork>& network) {
    const std::string name = "pumps_at_rest";
    if (!control.root || !control.root->nameExists(name)) {
        return {};
    }
    const std::string location = child_location(control.root_path, name);
    if (!plant_present) {
        reporter.add(location, "needs a plant");
        return {};
    }
    const std::optional<std::vector<std::string>> texts =
        read_text_list(reporter, *control.root, control.root_path, name);
    if (!texts || !network) {
        return {};
    }
    std::vector<std::size_t> at_rest;
    for (auto text = texts->begin(); text != texts->end(); ++text) {
        if (std::find(texts->begin(), text, *text) != text) {
            reporter.add(location, std::format("{} is named twice", *text));
        } else if (const std::optional<std::size_t> pump = find_pump(*network, *text)) {
            at_rest.push_back(*pump);
        } else {
            reporter.add(location, std::format("{} is not a pump of the plant", *text));
        }
    }
    // The first circuit is that of the core, which only a plant by itself does not have.
    const std::vector<std::size_t> circuit = plant::circuits_of(*network);
    bool core = false;
    bool one_runs = false;
    for (std::size_t c = 0; c < network->components.size(); ++c) {
        const plant::ComponentData& data = network->components[c].data;
        core = core || std::holds_alternative<plant::Core>(data);
        one_runs = one_runs || (circuit[c] == 0 && std::holds_alternative<plant::Pump>(data) &&
                                !std::ranges::contains(at_rest, c));
    }
    if (core && !one_runs) {
        reporter.add(location, "names every pump; one must run to give the core its flow");
    }
    return at_rest;
}

void read_moving_poisons(Reporter& reporter, const H5::Group& group, const std::string& path,
                         bool& moving) {
    read_named_choice(reporter, group, path, "xenon_samarium", std::array{false, true},
                      poison_motion_name, "'frozen' or 'transient'", moving);
}

void read_power_control(Reporter& reporter, const H5::Group& group, const std::string& path,
                        bool& held) {
    read_named_choice(reporter, group, path, "power_control", std::array{false, true},
                      power_control_name, "'boron' or 'none'", held);
}

std::optional<TransientOptions>
read_transient(Reporter& reporter, const Document& settings, const ProblemInput& input,
               const std::optional<NodalLibrary>& library,
               const std::optional<std::vector<BoundComposition>>& compositions) {
    if (!settings.root || !settings.root->nameExists("transient")) {
        return std::nullopt;
    }
    const std::string path = child_location(settings.root_path, "transient");
    const std::optional<H5::Group> group =
        open_group(reporter, *settings.root, settings.root_path, "transient");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, path, transient_members);
    bool ok = true;
    TransientOptions options;
    ok = read_end_times(reporter, *group, path, options) && ok;
    ok = read_step_sizes(reporter, *group, path, options) && ok;
    ok = read_field_times(reporter, *group, path, options) && ok;
    ok = read_theta(reporter, *group, path, options) && ok;
    read_flag(reporter, *group, path, "exponential_transform", options.exponential_transform);
    ok = read_setting_float(reporter, *group, path, "transform_exponent_limit", positive_rule,
                            options.transform_exponent_limit) &&
         ok;
    ok = read_setting_float(reporter, *group, path, "transform_step_ratio_limit", at_least_one_rule,
                            options.transform_step_ratio_limit) &&
         ok;
    ok = read_setting_float(reporter, *group, path, "step_residual_tolerance", open_unit_rule,
                            options.step_residual_tolerance) &&
         ok;
    ok = read_count(reporter, *group, path, "step_iteration_limit", options.step_iteration_limit) &&
         ok;
    ok = read_setting_float(reporter, *group, path, "nodal_update_threshold", non_negative_rule,
                            options.nodal_update_threshold) &&
         ok;
    ok = read_setting_float(reporter, *group, path, "nodal_update_tolerance", open_unit_rule,
                            options.nodal_update_tolerance) &&
         ok;
    ok = read_count(reporter, *group, path, "nodal_update_limit", options.nodal_update_limit) && ok;
    read_named_choice(reporter, *group, path, "delayed_fractions", delayed_fraction_choices,
                      delayed_fractions_name, "'effective' or 'physical'",
                      options.delayed_fractions);
    if (options.delayed_fractions == DelayedFractions::effective && library && compositions) {
        ok = check_effective_fractions(reporter, child_location(path, "delayed_fractions"),
                                       *library, *compositions) &&
             ok;
    }
    ok = read_feedback_settings(reporter, *group, path, options) && ok;
    read_moving_poisons(reporter, *group, path, options.moving_poisons);
    options.power_held = options.moving_poisons;
    read_power_control(reporter, *group, path, options.power_held);
    ok = read_decay_heat(reporter, *group, path, input, library, compositions, options) && ok;
    ok = read_step_control(reporter, *group, path, options) && ok;
    ok = check_poison_motion(reporter, path, input, options) && ok;
    if (!ok) {
        return std::nullopt;
    }
    return options;
}

KnobSchedules read_schedules(Reporter& reporter, const Document& control, bool transient_present,
                             bool power_held, bool plant_present, const ScheduleBanks& banks,
                             std::span<const std::optional<double>> rod_positions) {
    KnobSchedules schedules;
    if (!control.root || !control.root->nameExists("schedules")) {
        return schedules;
    }
    const std::string path = child_location(control.root_path, "schedules");
    // The schedules need the transient (§9): without it nothing else is read.
    if (!transient_present) {
        reporter.add(path, "schedules need the transient group of the settings");
        return schedules;
    }
    const std::optional<H5::Group> group =
        open_group(reporter, *control.root, control.root_path, "schedules");
    if (!group) {
        return schedules;
    }
    check_members(reporter, *group, path, schedules_members);
    read_rod_schedules(reporter, *group, path, banks, rod_positions, schedules.rod_banks);
    read_boron_schedule(reporter, *group, path, schedules.boron_change_ppm);
    read_knob_schedule(reporter, *group, path, "power", "fraction", "1", non_negative_rule, 1.0,
                       schedules.power_fraction);
    read_knob_schedule(reporter, *group, path, "heat_load", "fraction", "1", non_negative_rule, 1.0,
                       schedules.heat_load_fraction);
    read_knob_schedule(reporter, *group, path, "flow", "fraction", "1", positive_rule, 1.0,
                       schedules.flow_fraction);
    read_knob_schedule(reporter, *group, path, "pressure", "change", unit_pascal, finite_rule, 0.0,
                       schedules.pressure_change_pa);
    for (const std::string_view name : plant_schedules) {
        if (!plant_present && group->nameExists(std::string(name))) {
            reporter.add(child_location(path, name), "needs a plant");
        }
    }
    if (power_held && group->nameExists("boron")) {
        reporter.add(child_location(path, "boron"),
                     "rejected with the transient's power_control boron, which finds the boron");
    }
    if (!power_held && group->nameExists("power")) {
        reporter.add(child_location(path, "power"), "needs the transient's power_control boron");
    }
    return schedules;
}

void read_pump_schedules(Reporter& reporter, const Document& control, bool transient_present,
                         const std::optional<plant::LoopNetwork>& network,
                         std::span<const std::size_t> at_rest, std::vector<PumpSchedule>& pumps) {
    // The first speed of a pump depends on whether it stands still.
    const bool at_rest_unusable = reporter.count() > 0;
    if (!transient_present || !network || at_rest_unusable || !control.root ||
        !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> schedules =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!schedules) {
        return;
    }
    const std::vector<std::size_t> circuit = plant::circuits_of(*network);
    const auto coolant_pump = [&](std::size_t component) {
        const auto* pump = std::get_if<plant::Pump>(&network->components[component].data);
        return pump != nullptr && circuit[component] == 0 && pump->drives_core_flow;
    };
    if (schedules->nameExists("flow") &&
        std::ranges::none_of(
            std::views::iota(std::size_t{0}, network->components.size()),
            [&](std::size_t c) { return coolant_pump(c) && !std::ranges::contains(at_rest, c); })) {
        reporter.add(child_location(path, "flow"), "needs a coolant pump that runs at the start");
    }
    if (!schedules->nameExists("pumps")) {
        return;
    }
    const std::string pumps_path = child_location(path, "pumps");
    const std::optional<H5::Group> group = open_group(reporter, *schedules, path, "pumps");
    std::vector<std::string> names;
    if (!group || !guarded_read(reporter, pumps_path, [&] { names = member_names(*group); })) {
        return;
    }
    const auto imposed = [&](const std::string& name) {
        const std::optional<std::size_t> pump = find_pump(*network, name);
        return pump && coolant_pump(*pump);
    };
    if (std::ranges::any_of(names, imposed) && schedules->nameExists("flow")) {
        reporter.add(pumps_path, "rejected with schedules/flow, which imposes the core flow");
    }
    for (const std::string& name : names) {
        const std::optional<std::size_t> component = find_pump(*network, name);
        if (!component) {
            reporter.add(child_location(pumps_path, name), "is not a pump of the plant");
            continue;
        }
        if (std::optional<PumpSchedule> pump = read_pump_schedule(
                reporter, *group, pumps_path, name, std::ranges::contains(at_rest, *component))) {
            pump->component = *component;
            pumps.push_back(std::move(*pump));
        }
    }
}

namespace {

// The schedules of one kind of part: their group, the name of their values, and the part.
struct PartKind {
    std::string group;
    std::string value;
    std::string what;
};

// The first value of a schedule of `kind` for the component: that of the steady state, or nullopt
// when it is no such part.
std::optional<double> first_value(const PartKind& kind, const plant::Component& component) {
    if (const auto* valve = std::get_if<plant::Valve>(&component.data)) {
        const double first = valve->holds_temperature ? 1.0 : valve->opening;
        return kind.group == "valves" ? std::optional(first) : std::nullopt;
    }
    const auto* pipe = std::get_if<plant::Pipe>(&component.data);
    const bool heated = kind.group == "heaters" && pipe != nullptr && pipe->heat_w > 0.0;
    const bool source =
        kind.group == "water_sources" && std::holds_alternative<plant::WaterSource>(component.data);
    return heated || source ? std::optional(1.0) : std::nullopt;
}

void read_schedules_of(Reporter& reporter, const H5::Group& schedules, const std::string& path,
                       const PartKind& kind, const plant::LoopNetwork& network,
                       std::vector<PartSchedule>& parts) {
    const std::string own_path = child_location(path, kind.group);
    const std::optional<H5::Group> group = open_group(reporter, schedules, path, kind.group);
    std::vector<std::string> names;
    if (!group || !guarded_read(reporter, own_path, [&] { names = member_names(*group); })) {
        return;
    }
    for (const std::string& name : names) {
        const auto found = std::ranges::find(network.components, name, &plant::Component::name);
        const std::optional<double> first =
            found == network.components.end() ? std::nullopt : first_value(kind, *found);
        if (!first) {
            reporter.add(child_location(own_path, name),
                         std::format("is not {} of the plant", kind.what));
            continue;
        }
        const auto* valve = std::get_if<plant::Valve>(&found->data);
        const bool opening = valve != nullptr && !valve->holds_temperature;
        std::optional<KnobTable> table;
        read_knob_schedule(reporter, *group, own_path, name, kind.value, "1",
                           opening ? zero_to_one_closed_rule : non_negative_rule, first, table);
        if (table) {
            parts.push_back(
                {.component = static_cast<std::size_t>(found - network.components.begin()),
                 .value = std::move(*table)});
        }
    }
}

} // namespace

void read_part_schedules(Reporter& reporter, const Document& control, bool transient_present,
                         const std::optional<plant::LoopNetwork>& network,
                         std::vector<PartSchedule>& parts) {
    if (!transient_present || !network || !control.root || !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> schedules =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!schedules) {
        return;
    }
    for (const PartKind& kind :
         {PartKind{.group = "valves", .value = "opening", .what = "a valve"},
          PartKind{.group = "heaters", .value = "fraction", .what = "a pipe with heat"},
          PartKind{.group = "water_sources", .value = "fraction", .what = "a water source"}}) {
        if (schedules->nameExists(kind.group)) {
            read_schedules_of(reporter, *schedules, path, kind, *network, parts);
        }
    }
}

std::optional<TransientOptions> read_plant_transient(Reporter& reporter, const Document& settings) {
    if (!settings.root || !settings.root->nameExists("transient")) {
        return std::nullopt;
    }
    const std::string path = child_location(settings.root_path, "transient");
    const std::optional<H5::Group> group =
        open_group(reporter, *settings.root, settings.root_path, "transient");
    if (!group) {
        return std::nullopt;
    }
    constexpr std::array<std::string_view, 2> members{"step_end_time", "step_size"};
    check_members(reporter, *group, path, members);
    TransientOptions options;
    const bool times = read_end_times(reporter, *group, path, options);
    const bool sizes = read_step_sizes(reporter, *group, path, options);
    return times && sizes ? std::optional(options) : std::nullopt;
}

void read_pressurizer_schedules(Reporter& reporter, const Document& control, bool transient_present,
                                const std::optional<plant::LoopNetwork>& network,
                                KnobSchedules& schedules) {
    if (!transient_present || !network || !control.root || !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> group =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!group) {
        return;
    }
    const plant::Pressurizer* vessel = plant::pressurizer_of(*network);
    if (vessel != nullptr && group->nameExists("pressure")) {
        reporter.add(child_location(path, "pressure"),
                     "rejected with a pressurizer, which decides the system pressure");
    }
    const std::string own_path = child_location(path, "pressurizer");
    if (!group->nameExists("pressurizer")) {
        return;
    }
    if (vessel == nullptr) {
        reporter.add(own_path, "needs a plant with a pressurizer");
        return;
    }
    const std::optional<H5::Group> own = open_group(reporter, *group, path, "pressurizer");
    if (!own) {
        return;
    }
    check_members(reporter, *own, own_path, pressurizer_schedules);
    // The heaters start where their steady state is; nothing is sprayed or let off there.
    const auto read = [&](const std::string& name, double capacity, std::optional<double> first,
                          std::optional<KnobTable>& knob) {
        if (own->nameExists(name) && capacity == 0.0) {
            reporter.add(child_location(own_path, name),
                         std::format("the pressurizer has no {}", name));
            return;
        }
        read_knob_schedule(reporter, *own, own_path, name, "fraction", "1", zero_to_one_closed_rule,
                           first, knob);
    };
    read("heaters", vessel->proportional_heaters.capacity + vessel->backup_heaters.capacity,
         std::nullopt, schedules.pressurizer_heaters);
    read("spray", vessel->spray.capacity, 0.0, schedules.pressurizer_spray);
    read("relief_valves", vessel->relief_valves.capacity, 0.0, schedules.pressurizer_relief_valves);
}

namespace {

// Every value of a schedule at most the `largest`, which the plant calls `name`.
void check_largest(Reporter& reporter, const std::string& location, const KnobTable& table,
                   double largest, std::string_view name) {
    const double most = std::ranges::max(table.value);
    if (most > largest) {
        reporter.add(location, std::format("{} is above the {}, {}", most, name, largest));
    }
}

} // namespace

void read_charging_schedules(Reporter& reporter, const Document& control, bool transient_present,
                             const std::optional<plant::LoopNetwork>& network,
                             KnobSchedules& schedules) {
    if (!transient_present || !network || !control.root || !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> group =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!group || !group->nameExists("charging")) {
        return;
    }
    const std::string own_path = child_location(path, "charging");
    if (!network->charging) {
        reporter.add(own_path, "needs a plant with charging");
        return;
    }
    const std::optional<H5::Group> own = open_group(reporter, *group, path, "charging");
    if (!own) {
        return;
    }
    check_members(reporter, *own, own_path, charging_schedules);
    read_knob_schedule(reporter, *own, own_path, "flow", "flow", unit_kg_per_s, non_negative_rule,
                       network->charging->flow_kg_per_s, schedules.charging_flow_kg_per_s);
    if (const std::optional<double>& largest = network->charging->largest_flow_kg_per_s;
        largest && schedules.charging_flow_kg_per_s) {
        check_largest(reporter, child_location(own_path, "flow/flow"),
                      *schedules.charging_flow_kg_per_s, *largest, "largest_flow of the charging");
    }
    read_knob_schedule(reporter, *own, own_path, "auxiliary_spray", "fraction", "1",
                       zero_to_one_closed_rule, std::nullopt, schedules.auxiliary_spray_part,
                       /*may_start_later=*/true);
    if (own->nameExists("auxiliary_spray") && (!network->charging->spray_enthalpy_j_per_kg ||
                                               plant::pressurizer_of(*network) == nullptr)) {
        reporter.add(child_location(own_path, "auxiliary_spray"),
                     "needs a pressurizer and an auxiliary_spray_temperature of the charging");
    }
    read_knob_schedule(reporter, *own, own_path, "boron", "boron", unit_ppm, non_negative_rule,
                       std::nullopt, schedules.charged_boron_ppm, /*may_start_later=*/true);
    if (own->nameExists("boron") && group->nameExists("boron")) {
        reporter.add(child_location(own_path, "boron"),
                     "rejected with schedules/boron: the boron moves with the water or changes "
                     "everywhere at once, not both");
    }
}

namespace {

// Whether the heaters have a schedule, or something in the place of a group above it, which its
// own reader names.
bool heaters_are_spoken_for(const H5::Group& root) {
    Reporter silent("");
    if (!root.nameExists("schedules")) {
        return false;
    }
    const std::optional<H5::Group> schedules = open_group(silent, root, "", "schedules");
    if (!schedules) {
        return true;
    }
    if (!schedules->nameExists("pressurizer")) {
        return false;
    }
    const std::optional<H5::Group> devices = open_group(silent, *schedules, "", "pressurizer");
    return !devices || devices->nameExists("heaters");
}

} // namespace

void check_heaters_of_full_vessel(Reporter& reporter, const Document& control,
                                  bool transient_present,
                                  const std::optional<plant::LoopNetwork>& network) {
    if (!transient_present || !network) {
        return;
    }
    const plant::Pressurizer* vessel = plant::pressurizer_of(*network);
    if (vessel != nullptr && vessel->water_temperature_k &&
        vessel->proportional_heaters.capacity + vessel->backup_heaters.capacity > 0.0 &&
        !(control.root && heaters_are_spoken_for(*control.root))) {
        reporter.add(
            "/control_signals/schedules/pressurizer/heaters",
            "missing: the pressurizer starts full of water; its heaters would be on at low "
            "pressure, so a schedule must say what they do");
    }
}

void read_letdown_schedules(Reporter& reporter, const Document& control, bool transient_present,
                            const std::optional<plant::LoopNetwork>& network,
                            KnobSchedules& schedules) {
    if (!transient_present || !network || !control.root || !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> group =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!group || !group->nameExists("letdown")) {
        return;
    }
    const std::string own_path = child_location(path, "letdown");
    if (!network->charging) {
        reporter.add(own_path, "needs a plant with charging");
        return;
    }
    const std::optional<H5::Group> own = open_group(reporter, *group, path, "letdown");
    if (!own) {
        return;
    }
    constexpr std::array<std::string_view, 3> members{"flow", "pressure", "water_volume"};
    check_members(reporter, *own, own_path, members);
    const std::optional<double>& largest = network->charging->largest_letdown_kg_per_s;
    const plant::Pressurizer* vessel = plant::pressurizer_of(*network);
    read_knob_schedule(reporter, *own, own_path, "flow", "flow", unit_kg_per_s, non_negative_rule,
                       std::nullopt, schedules.letdown_flow_kg_per_s, /*may_start_later=*/true);
    if (largest && schedules.letdown_flow_kg_per_s) {
        check_largest(reporter, child_location(own_path, "flow/flow"),
                      *schedules.letdown_flow_kg_per_s, *largest,
                      "largest_letdown of the charging");
    }
    const auto read_held = [&](const std::string& name, std::string_view units, double least,
                               double most, std::optional<KnobTable>& table) {
        if (!own->nameExists(name)) {
            return;
        }
        if (vessel == nullptr || !largest) {
            reporter.add(child_location(own_path, name),
                         "needs a pressurizer and a largest_letdown of the charging");
            return;
        }
        read_knob_schedule(reporter, *own, own_path, name, name, units, positive_rule, std::nullopt,
                           table, /*may_start_later=*/true);
        if (table && std::ranges::max(table->value) >= most) {
            reporter.add(child_location(own_path, name + "/" + name),
                         std::format("{} is not below {}", std::ranges::max(table->value), most));
        }
        if (table && std::ranges::min(table->value) < least) {
            reporter.add(child_location(own_path, name + "/" + name),
                         std::format("{} is below {}, down to which the properties of water are "
                                     "known",
                                     std::ranges::min(table->value), least));
        }
    };
    read_held("pressure", unit_pascal, th::envelope_min_pressure_pa(), th::envelope_max_pressure_pa,
              schedules.letdown_pressure_pa);
    read_held("water_volume", unit_cubic_metre, 0.0, vessel != nullptr ? vessel->volume_m3 : 0.0,
              schedules.letdown_water_volume_m3);
    std::vector<double> begins;
    for (const auto* table : {&schedules.letdown_flow_kg_per_s, &schedules.letdown_pressure_pa,
                              &schedules.letdown_water_volume_m3}) {
        if (*table) {
            begins.push_back((*table)->time_s.front());
        }
    }
    std::ranges::sort(begins);
    if (std::ranges::adjacent_find(begins) != begins.end()) {
        reporter.add(own_path, "two of its schedules begin at the same time");
    }
}

namespace {

bool is_steam_temperature(double value) {
    return std::isfinite(value) && value >= plant::coldest_steam_k &&
           value <= plant::hottest_steam_k;
}
constexpr FloatRule steam_temperature_rule{.text = "in [273.16, 638]",
                                           .holds = is_steam_temperature};

// schedules/steam_demand (§9): a series that the steady demand leads up to.
std::optional<SteamDemandSchedule> read_steam_demand(Reporter& reporter, const H5::Group& schedules,
                                                     const std::string& path) {
    const std::string own_path = child_location(path, "steam_demand");
    const std::optional<H5::Group> group = open_group(reporter, schedules, path, "steam_demand");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, own_path, steam_demand_members);
    const std::optional<std::vector<double>> times =
        read_series(reporter, *group, own_path, "time", unit_second, std::nullopt);
    const std::optional<std::vector<double>> values =
        times ? read_series(reporter, *group, own_path, "fraction", "1",
                            std::optional<std::size_t>(times->size()))
              : std::nullopt;
    const std::optional<double> hold =
        group->nameExists("hold_until")
            ? read_ruled_scalar(reporter, *group, own_path, "hold_until", unit_second,
                                non_negative_rule)
            : std::optional(0.0);
    if (!times || !values || !hold) {
        return std::nullopt;
    }
    bool ok = check_schedule_times(reporter, child_location(own_path, "time"), *times,
                                   /*may_start_later=*/true);
    ok = check_elements(reporter, child_location(own_path, "fraction"), *values,
                        non_negative_rule) &&
         ok;
    if (ok && times->front() < *hold) {
        reporter.add(
            child_location(own_path, "time"),
            std::format("the first time {} is before hold_until {}", times->front(), *hold));
        ok = false;
    }
    return ok ? std::optional(
                    SteamDemandSchedule{.hold_until_s = *hold,
                                        .fraction = KnobTable{.time_s = *times, .value = *values}})
              : std::nullopt;
}

} // namespace

void read_steam_schedules(Reporter& reporter, const Document& control, bool transient_present,
                          const std::optional<plant::LoopNetwork>& network,
                          KnobSchedules& schedules) {
    if (!transient_present || !network || !control.root || !control.root->nameExists("schedules")) {
        return;
    }
    const std::string path = child_location(control.root_path, "schedules");
    Reporter silent(""); // read_schedules has diagnosed the group itself
    const std::optional<H5::Group> group =
        open_group(silent, *control.root, control.root_path, "schedules");
    if (!group) {
        return;
    }
    if (!network->steam_side) {
        for (const char* name : {"steam_demand", "steam_valves", "feedwater_temperature"}) {
            if (group->nameExists(name)) {
                reporter.add(child_location(path, name),
                             "needs steam generators with a secondary side");
            }
        }
        return;
    }
    if (group->nameExists("heat_load")) {
        reporter.add(child_location(path, "heat_load"),
                     "rejected with a secondary side, whose steam_demand decides the heat");
    }
    if (group->nameExists("steam_demand")) {
        schedules.steam_demand = read_steam_demand(reporter, *group, path);
    }
    read_knob_schedule(reporter, *group, path, "feedwater_temperature", "temperature", unit_kelvin,
                       steam_temperature_rule, std::nullopt, schedules.feedwater_temperature_k,
                       /*may_start_later=*/true);
    if (!group->nameExists("steam_valves")) {
        return;
    }
    const std::string own_path = child_location(path, "steam_valves");
    const std::optional<H5::Group> own = open_group(reporter, *group, path, "steam_valves");
    std::vector<std::string> names;
    if (!own || !guarded_read(reporter, own_path, [&] { names = member_names(*own); })) {
        return;
    }
    const std::vector<plant::SteamValve>& valves = network->steam_side->valves;
    for (const std::string& name : names) {
        const auto found = std::ranges::find(valves, name, &plant::SteamValve::name);
        if (found == valves.end()) {
            reporter.add(child_location(own_path, name), "is not a steam valve of the plant");
            continue;
        }
        std::optional<KnobTable> table;
        read_knob_schedule(reporter, *own, own_path, name, "opening", "1", zero_to_one_closed_rule,
                           std::nullopt, table, /*may_start_later=*/true);
        if (table) {
            schedules.steam_valves.push_back(
                {.valve = static_cast<std::size_t>(found - valves.begin()),
                 .opening = std::move(*table)});
        }
    }
}

void check_boron_schedule(Reporter& reporter, const Document& control, const ProblemInput& input,
                          const std::optional<NodalLibrary>& library,
                          const std::optional<std::vector<BoundComposition>>& compositions) {
    const std::optional<KnobTable>& boron = input.control_signals.schedules.boron_change_ppm;
    const std::vector<NodeState>& states = input.operating_state.node_states;
    const ReactorDescription& reactor = input.reactor;
    if (!boron || !library || !compositions || input.critical_boron.search ||
        input.allow_table_clamps || states.size() != reactor.node_count()) {
        return;
    }
    const std::string location = child_location(
        child_location(child_location(control.root_path, "schedules"), "boron"), "change");
    for (std::size_t point = 0; point < boron->value.size(); ++point) {
        if (boron->value[point] == 0.0) {
            continue; // the stated boron itself is that of the library coverage (§10 item 13)
        }
        std::optional<BoronExcess> below_zero;
        std::optional<BoronExcess> below_axis;
        std::optional<BoronExcess> above_axis;
        for (std::size_t node = 0; node < states.size(); ++node) {
            const auto composition =
                static_cast<std::size_t>(reactor.composition_map[reactor.node_positions[node]]);
            const CompositionSet& set = library->composition_sets[(*compositions)[composition].set];
            const double ppm = states[node].boron_ppm + boron->value[point];
            BoronExcess excess{.node = node, .excess_ppm = -ppm, .boron_ppm = ppm, .set = &set};
            keep_largest(below_zero, excess);
            if (const AxisPoints* axis = boron_axis(set)) {
                excess.bound_ppm = axis->points.front();
                excess.excess_ppm = excess.bound_ppm - ppm;
                keep_largest(below_axis, excess);
                excess.bound_ppm = axis->points.back();
                excess.excess_ppm = ppm - excess.bound_ppm;
                keep_largest(above_axis, excess);
            }
        }
        const std::string entry = std::format("index {}", point);
        const auto where = [&reactor](const BoronExcess& worst) {
            return position_entry(reactor, reactor.node_positions[worst.node]);
        };
        if (below_zero) {
            reporter.add(location, entry,
                         std::format("{} reaches {} ppm, below 0 ppm", where(*below_zero),
                                     below_zero->boron_ppm));
        } else if (below_axis) {
            reporter.add(location, entry,
                         std::format("{} reaches {} ppm, below the boron axis of composition set "
                                     "'{}' starting at {} ppm",
                                     where(*below_axis), below_axis->boron_ppm,
                                     below_axis->set->name, below_axis->bound_ppm));
        }
        if (above_axis) {
            reporter.add(location, entry,
                         std::format("{} reaches {} ppm, above the boron axis of composition set "
                                     "'{}' ending at {} ppm",
                                     where(*above_axis), above_axis->boron_ppm,
                                     above_axis->set->name, above_axis->bound_ppm));
        }
    }
}

std::vector<double> delayed_fraction_ratios(const NodalLibrary& library,
                                            const std::vector<BoundComposition>& compositions,
                                            DelayedFractions fractions) {
    std::vector<double> ratios(compositions.size(), 1.0);
    if (fractions == DelayedFractions::physical) {
        return ratios;
    }
    for (std::size_t c = 0; c < compositions.size(); ++c) {
        ratios[c] = composition_ratio(library.composition_sets[compositions[c].set],
                                      compositions[c].composition);
    }
    return ratios;
}

} // namespace nts::problem_detail
