// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Helpers shared by the problem input readers (problem.cpp, problem_thermal_hydraulics.cpp and
// problem_transient.cpp): the location and member checks of the HDF5 tree, the scalar readers with
// their rules, the unit names of docs/contracts/problem_input.md, and the bank, position and flag
// helpers. Internal to the reader; not part of the API.

#include "nts/common/units.hpp"
#include "nts/io/hdf5_reading.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/loop_network.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace nts::problem_detail {

using detail::check_units;
using detail::dimensions;
using detail::guarded_read;
using detail::is_child;
using detail::is_float64;
using detail::join;
using detail::member_names;
using detail::read_doubles;
using detail::read_integers;
using detail::read_strings;
using detail::Reporter;

// The location of member `name` of the group at `path`; the root's path is empty.
inline std::string child_location(const std::string& path, std::string_view name) {
    return std::format("{}/{}", path, name);
}

// The object an attribute of a document root belongs to: "/" for the root of a document file.
inline std::string root_object_path(const std::string& root_path) {
    return root_path.empty() ? "/" : root_path;
}

inline constexpr std::string_view external_link_message =
    "an external link; only the documents of the problem input may be linked";

// Reports every member of `group` that `allowed` does not name. An external link is reported
// unless `documents_may_link` holds and it names one of `allowed` (§2: only the documents of the
// problem input may be linked).
inline void check_members(Reporter& reporter, const H5::Group& group, const std::string& path,
                          std::span<const std::string_view> allowed,
                          bool documents_may_link = false) {
    std::vector<std::string> names;
    if (!guarded_read(reporter, path.empty() ? "/" : path, [&] { names = member_names(group); })) {
        return;
    }
    for (const std::string& name : names) {
        const std::string location = child_location(path, name);
        const bool allowed_name = std::ranges::find(allowed, name) != allowed.end();
        if (detail::is_external_link(group, name)) {
            if (!documents_may_link || !allowed_name) {
                reporter.add(location, std::string(external_link_message));
            }
            continue;
        }
        if (!allowed_name) {
            reporter.add(location, "not a member of the problem input contract");
        }
    }
}

// The group `name` of `parent` (at `path`), or a diagnostic when it is missing or not a group. An
// external link is not followed and not reported here: check_members of the parent reports it.
inline std::optional<H5::Group> open_group(Reporter& reporter, const H5::Group& parent,
                                           const std::string& path, const std::string& name) {
    const std::string location = child_location(path, name);
    std::optional<H5::Group> group;
    guarded_read(reporter, location, [&] {
        if (!parent.nameExists(name)) {
            reporter.add(location, "group is missing");
            return;
        }
        if (detail::is_external_link(parent, name)) {
            return;
        }
        if (!is_child(parent, name, H5O_TYPE_GROUP)) {
            reporter.add(location, "not a group");
            return;
        }
        group.emplace(parent.openGroup(name));
    });
    return group;
}

// The dataset `name` of `group` (at `path`), or a diagnostic when it is missing or not a dataset.
// An external link is not followed and not reported here: check_members of the group reports it.
inline std::optional<H5::DataSet> open_dataset(Reporter& reporter, const H5::Group& group,
                                               const std::string& path, const std::string& name) {
    const std::string location = child_location(path, name);
    std::optional<H5::DataSet> dataset;
    guarded_read(reporter, location, [&] {
        if (!group.nameExists(name)) {
            reporter.add(location, "dataset is missing");
            return;
        }
        if (detail::is_external_link(group, name)) {
            return;
        }
        if (!is_child(group, name, H5O_TYPE_DATASET)) {
            reporter.add(location, "not a dataset");
            return;
        }
        dataset.emplace(group.openDataSet(name));
    });
    return dataset;
}

// A document of the problem input (§2) as found: its root group, the location of that root in
// the problem input ("/<name>" in place, empty for the root of a document file), and the file
// holding it. `root` is nullopt when the document is absent or is not read further.
struct Document {
    std::optional<H5::Group> root;
    std::string root_path;
    std::filesystem::path file;
};

struct GeometryUsability {
    bool widths = false;
    bool map = false;
};

// The one element of `values`, the value of a scalar dataset; a diagnostic and nullopt otherwise.
template <typename T>
inline std::optional<T> single_element(Reporter& reporter, const std::string& location,
                                       const std::vector<T>& values) {
    if (values.size() != 1) {
        reporter.add(location, "not a scalar");
        return std::nullopt;
    }
    return values.front();
}

// The scalar dataset `name` of `group` (at `path`), or a diagnostic when it is missing, not a
// dataset, or not of the shape of a scalar.
inline std::optional<H5::DataSet> open_scalar(Reporter& reporter, const H5::Group& group,
                                              const std::string& path, const std::string& name) {
    auto dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (!shape.empty()) {
        reporter.add(child_location(path, name),
                     std::format("shape {} is not a scalar", join(shape)));
        return std::nullopt;
    }
    return dataset;
}

// The value of the float64 scalar `name` of `group` (at `path`), in `units` when given; nullopt
// when it is unreadable (diagnosed). A wrong unit is reported, but does not hide the value. The
// value is not checked against a rule.
inline std::optional<double> read_float_scalar(Reporter& reporter, const H5::Group& group,
                                               const std::string& path, const std::string& name,
                                               std::optional<std::string_view> units) {
    const std::string location = child_location(path, name);
    const auto dataset = open_scalar(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return std::nullopt;
    }
    if (units) {
        // The mismatch is reported here; the value is still read and returned.
        static_cast<void>(check_units(reporter, *dataset, location, *units));
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    return single_element(reporter, location, values);
}

// The value of the integer scalar `name` of `group` (at `path`); nullopt when it is unusable
// (diagnosed).
inline std::optional<std::int64_t> read_integer_scalar(Reporter& reporter, const H5::Group& group,
                                                       const std::string& path,
                                                       const std::string& name) {
    const std::string location = child_location(path, name);
    const auto dataset = open_scalar(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (dataset->getTypeClass() != H5T_INTEGER) {
        reporter.add(location, "not an integer dataset");
        return std::nullopt;
    }
    std::optional<std::vector<std::int64_t>> values;
    if (!guarded_read(reporter, location, [&] { values = read_integers(*dataset); })) {
        return std::nullopt;
    }
    if (!values) {
        reporter.add(location, "a value exceeds the signed 64-bit range");
        return std::nullopt;
    }
    return single_element(reporter, location, *values);
}

// A rule on a float64 value (§6, §7). `holds` is false for a non-finite value: the ordered
// comparisons run only after isfinite, since a NaN compare may trap.
struct FloatRule {
    std::string_view text; // completes "value ... is not <text>"
    bool (*holds)(double value);
};

inline bool is_finite_non_negative(double value) {
    return std::isfinite(value) && value >= 0.0;
}

inline bool is_finite_value(double value) {
    return std::isfinite(value);
}

inline bool is_finite_positive(double value) {
    return std::isfinite(value) && value > 0.0;
}

inline bool is_open_unit(double value) {
    return std::isfinite(value) && value > 0.0 && value < 1.0;
}

inline bool is_half_open_unit(double value) {
    return std::isfinite(value) && value > 0.0 && value <= 1.0;
}

constexpr FloatRule non_negative_rule{.text = "finite and non-negative",
                                      .holds = is_finite_non_negative};
constexpr FloatRule positive_rule{.text = "finite and positive", .holds = is_finite_positive};
constexpr FloatRule finite_rule{.text = "finite", .holds = is_finite_value};
constexpr FloatRule open_unit_rule{.text = "in (0, 1)", .holds = is_open_unit};
constexpr FloatRule half_open_unit_rule{.text = "in (0, 1]", .holds = is_half_open_unit};

inline bool is_zero_to_one_open(double value) {
    return std::isfinite(value) && value >= 0.0 && value < 1.0;
}

inline bool is_zero_to_one_closed(double value) {
    return std::isfinite(value) && value >= 0.0 && value <= 1.0;
}

constexpr FloatRule zero_to_one_open_rule{.text = "in [0, 1)", .holds = is_zero_to_one_open};
constexpr FloatRule zero_to_one_closed_rule{.text = "in [0, 1]", .holds = is_zero_to_one_closed};

// The float64 scalar `name` in `units`, which `rule` must hold for; nullopt when it is unusable
// (diagnosed).
inline std::optional<double> read_ruled_scalar(Reporter& reporter, const H5::Group& group,
                                               const std::string& path, const std::string& name,
                                               std::string_view units, const FloatRule& rule) {
    const std::optional<double> value = read_float_scalar(reporter, group, path, name, units);
    if (!value) {
        return std::nullopt;
    }
    if (!rule.holds(*value)) {
        reporter.add(child_location(path, name),
                     std::format("{} {} is not {}", *value, units, rule.text));
        return std::nullopt;
    }
    return value;
}

// The string scalar `name` of `group`; nullopt when unusable (diagnosed).
inline std::optional<std::string> read_text(Reporter& reporter, const H5::Group& group,
                                            const std::string& path, const std::string& name) {
    const std::string location = child_location(path, name);
    const auto dataset = open_scalar(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (dataset->getTypeClass() != H5T_STRING) {
        reporter.add(location, "not a string dataset");
        return std::nullopt;
    }
    std::vector<std::string> texts;
    if (!guarded_read(reporter, location, [&] { texts = read_strings(*dataset); })) {
        return std::nullopt;
    }
    return single_element(reporter, location, texts);
}

template <typename Choice, std::size_t Count>
inline void read_named_choice(Reporter& reporter, const H5::Group& group, const std::string& path,
                              const std::string& name, const std::array<Choice, Count>& choices,
                              std::string_view (*choice_name)(Choice), std::string_view expected,
                              Choice& choice) {
    if (!group.nameExists(name)) {
        return;
    }
    const std::string location = child_location(path, name);
    const std::optional<std::string> text = read_text(reporter, group, path, name);
    if (!text) {
        return;
    }
    for (const Choice candidate : choices) {
        if (choice_name(candidate) == *text) {
            choice = candidate;
            return;
        }
    }
    reporter.add(location, std::format("unknown {} '{}'; expected {}", name, *text, expected));
}

inline constexpr std::string_view unit_cm = "cm";
inline constexpr std::string_view unit_cubic_metre = "m^3";
inline constexpr std::string_view unit_dimensionless = "1";
inline constexpr std::string_view unit_watt = "W";
inline constexpr std::string_view unit_kelvin = "K";
inline constexpr std::string_view unit_kg_per_m3 = "kg m^-3";
inline constexpr std::string_view unit_ppm = "ppm";

inline constexpr std::string_view unit_pascal = "Pa";
inline constexpr std::string_view unit_kg_per_s = "kg s^-1";
inline constexpr std::string_view unit_metre = "m";
inline constexpr std::string_view unit_square_metre = "m^2";
inline constexpr std::string_view unit_w_per_m_k = "W m^-1 K^-1";
inline constexpr std::string_view unit_w_per_m2_k = "W m^-2 K^-1";

// The bank index that the group name `name` spells (§6a): decimal, with no leading zero.
inline std::optional<std::size_t> bank_index_of(const std::string& name) {
    if (name.empty() || (name.size() > 1 && name.front() == '0')) {
        return std::nullopt;
    }
    std::size_t index = 0;
    const char* const last = name.data() + name.size();
    const auto [end, error] = std::from_chars(name.data(), last, index);
    if (error != std::errc{} || end != last) {
        return std::nullopt;
    }
    return index;
}

// "position (i, j, k)" of a row-major position (§3): the location of a node in a diagnostic.
inline std::string position_entry(const ReactorDescription& reactor, std::size_t position) {
    const std::size_t i = position % reactor.nx();
    const std::size_t j = (position / reactor.nx()) % reactor.ny();
    const std::size_t k = position / (reactor.nx() * reactor.ny());
    return std::format("position ({}, {}, {})", i, j, k);
}

// A 0 or 1 integer scalar `name` of the group at `path` (§8) into `flag`. Any other value is
// reported and leaves `flag` unchanged.
inline void read_flag(Reporter& reporter, const H5::Group& group, const std::string& path,
                      const std::string& name, bool& flag) {
    if (!group.nameExists(name)) {
        return;
    }
    const std::optional<std::int64_t> value = read_integer_scalar(reporter, group, path, name);
    if (!value) {
        return;
    }
    if (*value != 0 && *value != 1) {
        reporter.add(child_location(path, name), std::format("value {} is not 0 or 1", *value));
        return;
    }
    flag = *value == 1;
}

// Check 9 (§6), in problem_thermal_hydraulics.cpp: the thermal-hydraulic description of the
// reactor document, or nullopt when it is absent or unusable (diagnosed). With `feedback` 1 the
// description is required (§6, §8).
std::optional<ThermalHydraulicDescription>
read_thermal_hydraulics(Reporter& reporter, const Document& reactor,
                        const GeometryUsability& geometry, const ReactorDescription& description,
                        bool feedback);

// The rod banks as the schedules (§9, check 18) need them: their count (nullopt when the bank
// groups are unusable, diagnosed at check 10) and, per bank, its maximum_step (nullopt when
// unusable).
struct ScheduleBanks {
    std::optional<std::size_t> count;
    std::vector<std::optional<double>> maximum_step;
};

// The setting `xenon_samarium` of the transient group (§8.1): whether the poisons move in time.
void read_moving_poisons(Reporter& reporter, const H5::Group& group, const std::string& path,
                         bool& moving);

// The setting power_control (§8.1): whether boron holds the power. `held` keeps its value without
// the setting.
void read_power_control(Reporter& reporter, const H5::Group& group, const std::string& path,
                        bool& held);

// Check 17 (§8.1, §10 items 17 and 18), in problem_transient.cpp: the transient group of the
// settings document, or nullopt when it is absent or unusable (diagnosed). A feedback 1 is
// rejected at /settings/transient. With effective delayed
// fractions, each composition set with delayed neutrons needs beta_effective; `library` and
// `compositions` are nullopt when unusable, and that check is then skipped.
std::optional<TransientOptions>
read_transient(Reporter& reporter, const Document& settings, const ProblemInput& input,
               const std::optional<NodalLibrary>& library,
               const std::optional<std::vector<BoundComposition>>& compositions);

// Check 18 (§9, §10 item 18), in problem_transient.cpp: the schedules of the control signals
// document, empty when absent or unusable (diagnosed). `transient_present` tells whether the
// settings carry the transient group, which the schedules need, `plant_present` whether there is a
// plant, which some of them need. `rod_positions` are the values of
// rod_bank_position (check 12), each nullopt when unusable; they give the first position of each
// bank.
KnobSchedules read_schedules(Reporter& reporter, const Document& control, bool transient_present,
                             bool power_held, bool plant_present, const ScheduleBanks& banks,
                             std::span<const std::optional<double>> rod_positions);

// Check 18 (§9), in problem_transient.cpp: the pumps at rest at the steady state, components of
// `network`; without a usable network only the need of a plant and the list's form are checked.
std::vector<std::size_t> read_pumps_at_rest(Reporter& reporter, const Document& control,
                                            bool plant_present,
                                            const std::optional<plant::LoopNetwork>& network);

// Check 18 (§9), in problem_transient.cpp: the schedules and trips of the pumps of `network`, added
// to `pumps`; `at_rest` are those that stand still at the start, and `reporter` holds nothing but
// what is wrong with their list. After a fault there, without a usable network or without a
// transient nothing is read.
void read_pump_schedules(Reporter& reporter, const Document& control, bool transient_present,
                         const std::optional<plant::LoopNetwork>& network,
                         std::span<const std::size_t> at_rest, std::vector<PumpSchedule>& pumps);

// Check 18 (§9), in problem_transient.cpp: the schedules of the pressurizer of `network`, and that
// none imposes its pressure. Without a usable network or without a transient nothing is read.
void read_pressurizer_schedules(Reporter& reporter, const Document& control, bool transient_present,
                                const std::optional<plant::LoopNetwork>& network,
                                KnobSchedules& schedules);

// Check 18 (§9), in problem_transient.cpp: the schedules of the charging of `network`, not beside a
// change of the boron everywhere. Without a usable network or a transient nothing is read.
void read_charging_schedules(Reporter& reporter, const Document& control, bool transient_present,
                             const std::optional<plant::LoopNetwork>& network,
                             KnobSchedules& schedules);

// Check 18 (§9), in problem_transient.cpp: the schedules of the letdown, for a plant with charging.
void read_letdown_schedules(Reporter& reporter, const Document& control, bool transient_present,
                            const std::optional<plant::LoopNetwork>& network,
                            KnobSchedules& schedules);

// The same: a pressurizer that starts full of water has heaters only by a schedule, for at low
// pressure they would be on.
void check_heaters_of_full_vessel(Reporter& reporter, const Document& control,
                                  bool transient_present,
                                  const std::optional<plant::LoopNetwork>& network);

// Check 18 (§9), in problem_transient.cpp: the schedules of the valves, heated pipes and water
// sources of `network`, added to `parts`. Without a usable network or a transient nothing is read.
void read_part_schedules(Reporter& reporter, const Document& control, bool transient_present,
                         const std::optional<plant::LoopNetwork>& network,
                         std::vector<PartSchedule>& parts);

// Check 18 (§9), in problem_transient.cpp: the schedules of the secondary side of `network`, and
// that the heat load is no knob beside one. Without a usable network or a transient nothing is
// read.
void read_steam_schedules(Reporter& reporter, const Document& control, bool transient_present,
                          const std::optional<plant::LoopNetwork>& network,
                          KnobSchedules& schedules);

// In problem_plant.cpp: the texts of the string list `name` of `group`; nullopt when unusable
// (diagnosed).
std::optional<std::vector<std::string>> read_text_list(Reporter& reporter, const H5::Group& group,
                                                       const std::string& path,
                                                       const std::string& name);

// Check 18 (§10 item 18), in problem_transient.cpp: the boron schedule of `input`, checked when
// the critical boron search is off and table clamps are not allowed. Each change adds to the stated
// boron of every node (there are none with feedback 1) and must keep it within the boron axis of
// the set of the node's own composition and not below 0 ppm.
void check_boron_schedule(Reporter& reporter, const Document& control, const ProblemInput& input,
                          const std::optional<NodalLibrary>& library,
                          const std::optional<std::vector<BoundComposition>>& compositions);

// Check 20 (§9a, §10 item 20), in problem_plant.cpp: the loop network of the plant document, or
// nullopt when it is absent or unusable (diagnosed). `power_held` tells whether the run is a
// transient with its power held by the boron; `heated_length_m` is the core's, nullopt when its
// description is unusable; `has_bypass` whether it has a bypass, likewise; `system_pressure_pa`
// that of the operating state, when usable.
std::optional<plant::LoopNetwork> read_plant(Reporter& reporter, const Document& plant,
                                             bool feedback, bool power_held,
                                             std::optional<double> heated_length_m,
                                             std::optional<bool> has_bypass,
                                             std::optional<double> system_pressure_pa);

// The same of a plant without a reactor (§9b).
std::optional<plant::LoopNetwork> read_plant_alone(Reporter& reporter, const Document& plant);
// Its transient group (§9b), in problem_transient.cpp: the step ends and sizes alone; nullopt when
// absent or unusable (diagnosed).
std::optional<TransientOptions> read_plant_transient(Reporter& reporter, const Document& settings);

// The delayed-fraction ratio of each input composition (§8.1, delayed_fractions): the mean over its
// valid states with a positive beta sum of sum(beta_effective) / sum(beta), or 1 when there is none
// or the fractions are physical. Implemented in problem_transient.cpp.
std::vector<double> delayed_fraction_ratios(const NodalLibrary& library,
                                            const std::vector<BoundComposition>& compositions,
                                            DelayedFractions fractions);

} // namespace nts::problem_detail
