// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/nodal_library.hpp"

#include "nts/common/diagnostic.hpp"
#include "nts/common/invariant.hpp"
#include "nts/io/hdf5_reading.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <iterator>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace nts {
namespace {

// The counts of contract §3.3 added by version 2: corner factors and decay chains.
constexpr std::size_t corner_count = 4;
constexpr std::size_t decay_chain_count = 3;
constexpr std::array<std::string_view, corner_count> corner_names{"x-y-", "x+y-", "x-y+", "x+y+"};
constexpr std::array<std::string_view, decay_chain_count> chain_nuclides{"I-135", "Xe-135",
                                                                         "Pm-149"};

// Version 2 quantities have min_format_version 2 and are not read from a version 1 file.
constexpr QuantitySpec make_spec(Quantity quantity, std::string_view name, std::string_view units,
                                 std::size_t components, bool required, EntryRule rule,
                                 std::int64_t min_format_version = 1,
                                 ExtraShape extra = ExtraShape::fixed) {
    return {.quantity = quantity,
            .name = name,
            .units = units,
            .components = components,
            .required = required,
            .rule = rule,
            .min_format_version = min_format_version,
            .extra = extra};
}

// Contract §3.3, in Quantity order.
constexpr std::array<QuantitySpec, quantity_count> specs{
    make_spec(Quantity::d1, "D1", "cm", 1, true, EntryRule::positive),
    make_spec(Quantity::d2, "D2", "cm", 1, true, EntryRule::positive),
    make_spec(Quantity::sigma_a1, "Sigma_a1", "cm^-1", 1, true, EntryRule::positive),
    make_spec(Quantity::sigma_a2, "Sigma_a2", "cm^-1", 1, true, EntryRule::positive),
    make_spec(Quantity::sigma_s12, "Sigma_s12", "cm^-1", 1, true, EntryRule::positive),
    make_spec(Quantity::sigma_s21, "Sigma_s21", "cm^-1", 1, true, EntryRule::non_negative),
    make_spec(Quantity::nu_sigma_f1, "nu_Sigma_f1", "cm^-1", 1, true, EntryRule::non_negative),
    make_spec(Quantity::nu_sigma_f2, "nu_Sigma_f2", "cm^-1", 1, true, EntryRule::non_negative),
    make_spec(Quantity::kappa_sigma_f1, "kappa_Sigma_f1", "J cm^-1", 1, true,
              EntryRule::non_negative),
    make_spec(Quantity::kappa_sigma_f2, "kappa_Sigma_f2", "J cm^-1", 1, true,
              EntryRule::non_negative),
    make_spec(Quantity::inv_v1, "inv_v1", "s cm^-1", 1, true, EntryRule::positive),
    make_spec(Quantity::inv_v2, "inv_v2", "s cm^-1", 1, true, EntryRule::positive),
    make_spec(Quantity::beta, "beta", "1", delayed_group_count, true, EntryRule::delayed_fraction),
    make_spec(Quantity::lambda, "lambda", "s^-1", delayed_group_count, true,
              EntryRule::decay_constant),
    make_spec(Quantity::sigma_f1, "Sigma_f1", "cm^-1", 1, false, EntryRule::non_negative),
    make_spec(Quantity::sigma_f2, "Sigma_f2", "cm^-1", 1, false, EntryRule::non_negative),
    make_spec(Quantity::discontinuity_factor, "discontinuity_factor", "1",
              face_count* energy_group_count, false, EntryRule::positive),
    make_spec(Quantity::beta_effective, "beta_effective", "1", delayed_group_count, false,
              EntryRule::delayed_fraction, 2),
    make_spec(Quantity::corner_discontinuity_factor, "corner_discontinuity_factor", "1",
              corner_count* energy_group_count, false, EntryRule::positive, 2),
    make_spec(Quantity::form_function, "form_function", "1", 0, false, EntryRule::non_negative, 2,
              ExtraShape::pin_grid),
    make_spec(Quantity::detector_cross_section, "detector_cross_section", "cm^2",
              energy_group_count, false, EntryRule::positive, 2),
    make_spec(Quantity::detector_form_function, "detector_form_function", "1", energy_group_count,
              false, EntryRule::positive, 2),
    make_spec(Quantity::sigma_a_Xe135, "sigma_a_Xe135", "cm^2", energy_group_count, false,
              EntryRule::non_negative, 2),
    make_spec(Quantity::sigma_a_Sm149, "sigma_a_Sm149", "cm^2", energy_group_count, false,
              EntryRule::non_negative, 2),
    make_spec(Quantity::fission_yield, "fission_yield", "1", decay_chain_count, false,
              EntryRule::non_negative, 2),
    make_spec(Quantity::decay_heat_fraction, "decay_heat_fraction", "1", 0, false,
              EntryRule::delayed_fraction, 2, ExtraShape::decay_heat),
    make_spec(Quantity::albedo, "albedo", "1", energy_group_count, false, EntryRule::non_negative,
              2),
    make_spec(Quantity::discontinuity_matrix, "discontinuity_matrix", "1",
              face_count * energy_group_count * energy_group_count, false, EntryRule::factor_matrix,
              2),
    make_spec(Quantity::leakage_coefficient, "leakage_coefficient", "cm",
              corrected_count* energy_group_count, false, EntryRule::finite, 2),
    make_spec(Quantity::flux_slope_coefficient, "flux_slope_coefficient", "1", corrected_count * 2,
              false, EntryRule::finite, 2),
};

constexpr std::array<StateAxis, state_axis_count> axis_vocabulary{
    StateAxis::fuel_temperature, StateAxis::moderator_density, StateAxis::moderator_temperature,
    StateAxis::boron};

constexpr std::array<std::string_view, corrected_count> corrected_names{
    "Sigma_a1", "Sigma_a2", "Sigma_s12", "nu_Sigma_f1", "nu_Sigma_f2"};
constexpr std::array<std::string_view, face_count> face_names{"x-", "x+", "y-", "y+", "z-", "z+"};

// Versions 1 and 2 are read (contract §2); version 2 adds quantities and two groups.
constexpr bool supported_format_version(std::int64_t version) {
    return version == 1 || version == 2;
}
constexpr std::int64_t supported_energy_groups = 2;
constexpr std::int64_t supported_delayed_groups = 8;

using detail::check_units;
using detail::dimensions;
using detail::EntryReporter;
using detail::guarded_read;
using detail::is_child;
using detail::is_float64;
using detail::join;
using detail::read_doubles;
using detail::read_float_attribute;
using detail::read_integer_attribute;
using detail::read_string_attribute;
using detail::read_strings;
using detail::Reporter;

// ----- Root ---------------------------------------------------------------------------------

// Reads the root attributes (contract §2). True when the version and group counts allow the
// sets to be read.
bool read_root_attributes(Reporter& reporter, const H5::H5File& file, NodalLibrary& library) {
    const std::string root = "/";
    const auto version = read_integer_attribute(reporter, file, root, "format_version");
    if (version && !supported_format_version(*version)) {
        reporter.add("/@format_version",
                     std::format("format version {} is not supported; this engine reads versions 1 "
                                 "and 2",
                                 *version));
    }
    const auto energy_groups = read_integer_attribute(reporter, file, root, "energy_groups");
    if (energy_groups && *energy_groups != supported_energy_groups) {
        reporter.add("/@energy_groups",
                     std::format("{} energy groups; only 2 energy groups and 8 delayed groups "
                                 "are supported",
                                 *energy_groups));
    }
    const auto delayed_groups = read_integer_attribute(reporter, file, root, "delayed_groups");
    if (delayed_groups && *delayed_groups != supported_delayed_groups) {
        reporter.add("/@delayed_groups",
                     std::format("{} delayed groups; only 2 energy groups and 8 delayed groups "
                                 "are supported",
                                 *delayed_groups));
    }
    const auto boundary = read_float_attribute(reporter, file, root, "group_boundary_eV");
    if (boundary && (!std::isfinite(*boundary) || *boundary <= 0.0)) {
        reporter.add("/@group_boundary_eV",
                     std::format("group boundary {} eV is not finite and positive", *boundary));
    }
    for (const char* name : {"generator", "generator_commit"}) {
        const auto text = read_string_attribute(reporter, file, root, name);
        if (text && text->empty()) {
            reporter.add(std::format("/@{}", name), "attribute is empty");
        }
        std::string& field =
            std::string_view(name) == "generator" ? library.generator : library.generator_commit;
        field = text.value_or("");
    }
    library.format_version = version.value_or(0);
    library.group_boundary_ev = boundary.value_or(0.0);
    return version && supported_format_version(*version) &&
           energy_groups == supported_energy_groups && delayed_groups == supported_delayed_groups;
}

// ----- Axes ---------------------------------------------------------------------------------

bool axis_point_in_bounds(StateAxis axis, double point) {
    return axis == StateAxis::boron ? point >= 0.0 : point > 0.0;
}

// Points: finite, within bounds, strictly ascending (contract §3.1).
bool check_axis_points(Reporter& reporter, const std::string& location, StateAxis axis,
                       std::span<const double> points) {
    bool ok = true;
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!std::isfinite(points[i])) {
            reporter.add(location, std::format("point [{}] = {} is not finite", i, points[i]));
            ok = false;
        } else if (!axis_point_in_bounds(axis, points[i])) {
            reporter.add(location, std::format("point [{}] = {} {} is outside the bound {} 0", i,
                                               points[i], state_axis_units(axis),
                                               axis == StateAxis::boron ? ">=" : ">"));
            ok = false;
        }
    }
    if (!ok) {
        return false;
    }
    for (std::size_t i = 1; i < points.size(); ++i) {
        if (!(points[i - 1] < points[i])) {
            reporter.add(location,
                         std::format("points are not strictly ascending: [{}] = {} then [{}] = {}",
                                     i - 1, points[i - 1], i, points[i]));
            return false;
        }
    }
    return true;
}

std::optional<AxisPoints> read_axis(Reporter& reporter, const H5::Group& axes,
                                    const std::string& axes_path, StateAxis axis) {
    const std::string name{state_axis_name(axis)};
    const std::string location = axes_path + "/" + name;
    if (axes.childObjType(name) != H5O_TYPE_DATASET) {
        reporter.add(location, "axis is not a dataset");
        return std::nullopt;
    }
    const H5::DataSet dataset = axes.openDataSet(name);
    const bool units_ok = check_units(reporter, dataset, location, state_axis_units(axis));
    const auto dims = dimensions(dataset);
    if (dims.size() != 1 || !is_float64(dataset)) {
        reporter.add(location,
                     std::format("axis must be a 1-D float64 dataset; found shape {}", join(dims)));
        return std::nullopt;
    }
    if (dims[0] == 0) {
        reporter.add(location, "axis has no points; it needs at least one");
        return std::nullopt;
    }
    AxisPoints result{.axis = axis, .points = {}};
    if (!guarded_read(reporter, location, [&] { result.points = read_doubles(dataset); })) {
        return std::nullopt;
    }
    if (!check_axis_points(reporter, location, axis, result.points) || !units_ok) {
        return std::nullopt;
    }
    return result;
}

// Reads the axes of a set in vocabulary order. False on any problem.
bool read_axes(Reporter& reporter, const H5::Group& set_group, const std::string& set_path,
               CompositionSet& set) {
    if (!set_group.nameExists("axes")) {
        return true; // a set without axes has one branch state
    }
    const std::string axes_path = set_path + "/axes";
    if (set_group.childObjType("axes") != H5O_TYPE_GROUP) {
        reporter.add(axes_path, "'axes' is not a group");
        return false;
    }
    const H5::Group axes = set_group.openGroup("axes");
    bool ok = true;
    for (hsize_t i = 0; i < axes.getNumObjs(); ++i) {
        const std::string member = axes.getObjnameByIdx(i);
        const bool known = std::ranges::any_of(
            axis_vocabulary, [&](StateAxis axis) { return state_axis_name(axis) == member; });
        if (!known) {
            reporter.add(std::format("{}/{}", axes_path, member),
                         std::format("unknown state axis '{}'; the vocabulary is "
                                     "fuel_temperature, moderator_density, "
                                     "moderator_temperature, boron",
                                     member));
            ok = false;
        }
    }
    for (const StateAxis axis : axis_vocabulary) {
        if (!axes.nameExists(std::string(state_axis_name(axis)))) {
            continue;
        }
        auto points = read_axis(reporter, axes, axes_path, axis);
        if (!points) {
            ok = false;
            continue;
        }
        set.state_count *= points->points.size();
        set.axes.push_back(std::move(*points));
    }
    return ok;
}

// ----- Names --------------------------------------------------------------------------------

bool read_names(Reporter& reporter, const H5::Group& set_group, const std::string& set_path,
                CompositionSet& set) {
    const std::string location = set_path + "/names";
    if (!is_child(set_group, "names", H5O_TYPE_DATASET)) {
        reporter.add(location, "the composition names dataset is missing");
        return false;
    }
    const H5::DataSet dataset = set_group.openDataSet("names");
    const auto dims = dimensions(dataset);
    if (dataset.getTypeClass() != H5T_STRING || dims.size() != 1) {
        reporter.add(location, "composition names must be a 1-D string dataset");
        return false;
    }
    if (dims[0] == 0) {
        reporter.add(location, "the set holds no composition");
        return false;
    }
    if (!guarded_read(reporter, location, [&] { set.composition_names = read_strings(dataset); })) {
        return false;
    }
    bool ok = true;
    std::map<std::string_view, std::size_t> first_index;
    for (std::size_t c = 0; c < set.composition_names.size(); ++c) {
        const std::string& name = set.composition_names[c];
        if (name.empty()) {
            reporter.add(location, std::format("composition {} has an empty name", c));
            ok = false;
            continue;
        }
        const auto [it, inserted] = first_index.emplace(name, c);
        if (!inserted) {
            reporter.add(location, std::format("composition name '{}' is used by compositions "
                                               "{} and {}",
                                               name, it->second, c));
            ok = false;
        }
    }
    return ok;
}

// ----- Quantities and validity flags --------------------------------------------------------

// The extra dimensions of a quantity with a fixed shape (contract §3.3). The shape-read
// quantities (ExtraShape::pin_grid, ExtraShape::decay_heat) are handled by table_extra.
std::vector<std::size_t> extra_extents(Quantity quantity) {
    switch (quantity) {
    case Quantity::beta:
    case Quantity::lambda:
    case Quantity::beta_effective:
        return {delayed_group_count};
    case Quantity::discontinuity_factor:
        return {face_count, energy_group_count};
    case Quantity::discontinuity_matrix:
        return {face_count, energy_group_count, energy_group_count};
    case Quantity::leakage_coefficient:
        return {corrected_count, energy_group_count};
    case Quantity::flux_slope_coefficient:
        return {corrected_count, 2};
    case Quantity::corner_discontinuity_factor:
        return {corner_count, energy_group_count};
    case Quantity::detector_cross_section:
    case Quantity::detector_form_function:
    case Quantity::sigma_a_Xe135:
    case Quantity::sigma_a_Sm149:
    case Quantity::albedo:
        return {energy_group_count};
    case Quantity::fission_yield:
        return {decay_chain_count};
    default:
        return {};
    }
}

// [N, axis lengths...], or nullopt when the names or axes could not be read.
using Shape = std::optional<std::vector<std::size_t>>;

std::optional<H5::DataSet> open_float_table(Reporter& reporter, const H5::Group& group,
                                            const std::string& group_path,
                                            const std::string& name) {
    const std::string location = group_path + "/" + name;
    if (!is_child(group, name, H5O_TYPE_DATASET)) {
        reporter.add(location, "dataset is missing");
        return std::nullopt;
    }
    H5::DataSet dataset = group.openDataSet(name);
    if (!is_float64(dataset)) {
        reporter.add(location, "dataset is not float64");
        return std::nullopt;
    }
    return dataset;
}

// True when the dimensions are the expected ones; reports the shape otherwise.
bool check_shape(Reporter& reporter, const std::string& location,
                 const std::vector<std::size_t>& dims, const std::vector<std::size_t>& expected) {
    if (dims == expected) {
        return true;
    }
    reporter.add(location,
                 std::format("shape {} is not the expected {}", join(dims), join(expected)));
    return false;
}

// The extra dimensions of a quantity's tables (contract §3.3) from the value dataset's
// dimensions, of which the first `leading_rank` are [composition, axes...]. Nullopt, with a
// diagnostic, when they do not fit the quantity's form.
std::optional<std::vector<std::size_t>> table_extra(Reporter& reporter, const std::string& location,
                                                    const QuantitySpec& spec,
                                                    const std::vector<std::size_t>& dims,
                                                    std::size_t leading_rank,
                                                    std::optional<std::size_t> decay_heat_groups) {
    switch (spec.extra) {
    case ExtraShape::fixed:
        return extra_extents(spec.quantity);
    case ExtraShape::pin_grid: {
        // [P, P, 2]: P pin rows (from y-) and P pin columns (from x-), two energy groups.
        const bool pin_grid =
            dims.size() == leading_rank + 3 && dims.back() == energy_group_count &&
            dims[leading_rank] == dims[leading_rank + 1] && dims[leading_rank] >= 1;
        if (!pin_grid) {
            reporter.add(location, std::format("shape {} is not [composition, axes..., P, P, 2] "
                                               "with P >= 1",
                                               join(dims)));
            return std::nullopt;
        }
        return std::vector<std::size_t>{dims[leading_rank], dims[leading_rank], energy_group_count};
    }
    case ExtraShape::decay_heat: {
        // [G]: one entry per decay-heat group, G from /decay_heat when that group was read.
        if (decay_heat_groups) {
            return std::vector<std::size_t>{*decay_heat_groups};
        }
        if (dims.size() != leading_rank + 1 || dims.back() == 0) {
            reporter.add(location, std::format("shape {} is not [composition, axes..., G] with "
                                               "G >= 1",
                                               join(dims)));
            return std::nullopt;
        }
        return std::vector<std::size_t>{dims.back()};
    }
    }
    NTS_ASSERT(false, "unknown extra shape");
}

// Reads one quantity group. True when it is present and well formed, or absent and optional.
bool read_quantity(Reporter& reporter, const H5::Group& set_group, const std::string& set_path,
                   const QuantitySpec& spec, const Shape& leading,
                   std::optional<std::size_t> decay_heat_groups, CompositionSet& set) {
    const std::string name{spec.name};
    const std::string location = set_path + "/" + name;
    if (!set_group.nameExists(name)) {
        if (spec.required) {
            reporter.add(location, std::format("required quantity {} is missing", name));
        }
        return !spec.required;
    }
    if (set_group.childObjType(name) != H5O_TYPE_GROUP) {
        reporter.add(location, "quantity is not a group");
        return false;
    }
    const H5::Group group = set_group.openGroup(name);
    const bool units_ok = check_units(reporter, group, location, spec.units);
    const auto value = open_float_table(reporter, group, location, "value");
    const auto std_dev = open_float_table(reporter, group, location, "std_dev");
    if (!leading) {
        return false;
    }
    // Each table that opened is checked on its own, so that a problem in each is reported.
    const auto extra_of = [&](const H5::DataSet& data,
                              const std::string& where) -> std::optional<std::vector<std::size_t>> {
        const std::vector<std::size_t> dims = dimensions(data);
        auto extra = table_extra(reporter, where, spec, dims, leading->size(), decay_heat_groups);
        if (!extra) {
            return std::nullopt;
        }
        std::vector<std::size_t> expected = *leading;
        std::ranges::copy(*extra, std::back_inserter(expected));
        if (!check_shape(reporter, where, dims, expected)) {
            return std::nullopt;
        }
        return extra;
    };
    std::optional<std::vector<std::size_t>> value_extra;
    std::optional<std::vector<std::size_t>> std_dev_extra;
    if (value) {
        value_extra = extra_of(*value, location + "/value");
    }
    if (std_dev) {
        std_dev_extra = extra_of(*std_dev, location + "/std_dev");
    }
    // The standard deviation has the shape of the value.
    bool same_shape = true;
    if (value && std_dev && value_extra && std_dev_extra) {
        same_shape =
            check_shape(reporter, location + "/std_dev", dimensions(*std_dev), dimensions(*value));
    }
    if (!units_ok || !value || !std_dev || !value_extra || !std_dev_extra || !same_shape) {
        return false;
    }
    QuantityTable table;
    table.extra = *value_extra;
    for (const std::size_t e : table.extra) {
        table.components *= e;
    }
    const bool value_read =
        guarded_read(reporter, location + "/value", [&] { table.value = read_doubles(*value); });
    const bool std_dev_read = guarded_read(reporter, location + "/std_dev",
                                           [&] { table.std_dev = read_doubles(*std_dev); });
    if (!value_read || !std_dev_read) {
        return false;
    }
    set.quantities.at(static_cast<std::size_t>(spec.quantity)) = std::move(table);
    return true;
}

// Reads the flags and reports any other than 0 and 1; returns whether the flags were read.
bool read_valid(Reporter& reporter, const H5::Group& set_group, const std::string& set_path,
                const Shape& leading, CompositionSet& set) {
    const std::string location = set_path + "/valid";
    if (!is_child(set_group, "valid", H5O_TYPE_DATASET)) {
        reporter.add(location, "the validity flags are missing");
        return false;
    }
    const H5::DataSet dataset = set_group.openDataSet("valid");
    if (dataset.getTypeClass() != H5T_INTEGER || dataset.getIntType().getSize() != 1 ||
        dataset.getIntType().getSign() != H5T_SGN_NONE) {
        reporter.add(location, "validity flags are not uint8");
        return false;
    }
    const auto dims = dimensions(dataset);
    if (leading && dims != *leading) {
        reporter.add(location,
                     std::format("shape {} is not the expected {}", join(dims), join(*leading)));
        return false;
    }
    if (!leading) {
        return false;
    }
    set.valid.resize(static_cast<std::size_t>(dataset.getSpace().getSimpleExtentNpoints()));
    if (!guarded_read(reporter, location,
                      [&] { dataset.read(set.valid.data(), H5::PredType::NATIVE_UINT8); })) {
        set.valid.clear();
        return false;
    }
    EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < set.valid.size(); ++i) {
        if (set.valid[i] > 1) {
            entries.add(
                [&] { return describe_entry(set, i / set.state_count, i % set.state_count); },
                std::format("validity flag {} is neither 0 nor 1", set.valid[i]));
        }
    }
    entries.finish();
    return true;
}

// The factors at the reflector (contract §3.3), optional.
void read_reflector_face_factor(Reporter& reporter, const H5::Group& set_group,
                                const std::string& set_path, CompositionSet& set) {
    const std::string name = "reflector_face_factor";
    if (!set_group.nameExists(name)) {
        return;
    }
    const std::string location = set_path + "/" + name;
    if (!is_child(set_group, name, H5O_TYPE_DATASET)) {
        reporter.add(location, "is not a dataset");
        return;
    }
    const H5::DataSet dataset = set_group.openDataSet(name);
    if (!is_float64(dataset) || dimensions(dataset) != std::vector<std::size_t>{2, 2}) {
        reporter.add(location, "is not a float64 dataset of shape [2, 2]");
        return;
    }
    std::vector<double> values;
    if (!check_units(reporter, dataset, location, "1") ||
        !guarded_read(reporter, location, [&] { values = read_doubles(dataset); })) {
        return;
    }
    if (!std::ranges::all_of(values, [](double x) { return std::isfinite(x) && x > 0.0; })) {
        reporter.add(location, "holds a value that is not finite and > 0");
        return;
    }
    if (set.find(Quantity::leakage_coefficient) == nullptr) {
        reporter.add(location, "the set lacks leakage_coefficient, which must accompany it");
        return;
    }
    set.reflector_face_factor = {{{values[0], values[1]}, {values[2], values[3]}}};
}

// ----- Entry rules --------------------------------------------------------------------------

std::span<const double> entry_span(const std::vector<double>& data, std::size_t components,
                                   std::size_t entry) {
    return std::span<const double>(data).subspan(entry * components, components);
}

// The delayed fractions of an entry: beta, and beta_effective when the file has it (version 2).
// An empty span is absent.
struct DelayedFractions {
    std::span<const double> beta;
    std::span<const double> effective;
};

DelayedFractions entry_delayed(const CompositionSet& set, std::size_t entry) {
    DelayedFractions fractions;
    if (const QuantityTable* beta = set.find(Quantity::beta)) {
        fractions.beta = entry_span(beta->value, beta->components, entry);
    }
    if (const QuantityTable* effective = set.find(Quantity::beta_effective)) {
        fractions.effective = entry_span(effective->value, effective->components, entry);
    }
    return fractions;
}

// True when the delayed fraction of group k is present, finite and positive.
bool positive_at(std::span<const double> fractions, std::size_t k) {
    return !fractions.empty() && std::isfinite(fractions[k]) && fractions[k] > 0.0;
}

// The broken rule of one component's value, or nullopt.
std::optional<std::string> component_rule_message(const QuantitySpec& spec,
                                                  std::span<const double> values,
                                                  const DelayedFractions& delayed,
                                                  std::size_t component) {
    const double x = values[component];
    if (!std::isfinite(x)) {
        return std::format("value {} is not finite", x);
    }
    if (spec.rule == EntryRule::finite) {
        return std::nullopt;
    }
    if (spec.rule == EntryRule::positive) {
        return x > 0.0 ? std::nullopt
                       : std::optional(std::format("value {} breaks the rule > 0", x));
    }
    if (spec.rule == EntryRule::factor_matrix) {
        const std::size_t row = (component / energy_group_count) % energy_group_count;
        const std::size_t column = component % energy_group_count;
        if (row == column) {
            return x > 0.0 ? std::nullopt
                           : std::optional(std::format("value {} breaks the rule > 0", x));
        }
        return row == 0 && x != 0.0 ? std::optional(std::format("value {} breaks the rule = 0", x))
                                    : std::nullopt;
    }
    if (x < 0.0) {
        return std::format("value {} breaks the rule >= 0", x);
    }
    if (spec.rule == EntryRule::decay_constant && x == 0.0) {
        if (positive_at(delayed.beta, component)) {
            return std::format("lambda 0 where beta = {} (rule: lambda > 0 where beta > 0)",
                               delayed.beta[component]);
        }
        if (positive_at(delayed.effective, component)) {
            return std::format(
                "lambda 0 where beta_effective = {} (rule: lambda > 0 where beta_effective > 0)",
                delayed.effective[component]);
        }
    }
    return std::nullopt;
}

// The name of a delayed-fraction quantity's fractions in its diagnostics.
std::string_view fraction_name(Quantity quantity) {
    return quantity == Quantity::decay_heat_fraction ? "decay-heat energy fractions"
                                                     : "delayed fractions";
}

// The broken sum rule of the delayed fractions, or nullopt (also when a component is not
// finite or negative: that component breaks its own rule). The sum stops once it reaches 1,
// so it cannot overflow (any partial sum < 1 plus a finite component is at most DBL_MAX).
std::optional<std::string> delayed_sum_message(std::span<const double> fractions,
                                               std::string_view name) {
    if (!std::ranges::all_of(fractions, [](double b) { return std::isfinite(b) && b >= 0.0; })) {
        return std::nullopt;
    }
    double sum = 0.0;
    for (const double b : fractions) {
        sum += b;
        if (sum >= 1.0) {
            return std::format("{} sum to {} or more (rule: sum < 1)", name, sum);
        }
    }
    return std::nullopt;
}

std::optional<std::string> std_dev_message(double sigma) {
    if (!std::isfinite(sigma)) {
        return std::format("std_dev {} is not finite", sigma);
    }
    if (sigma < 0.0) {
        return std::format("std_dev {} is negative", sigma);
    }
    return std::nullopt;
}

// The entry and component text of contract §5.
std::string entry_text(const CompositionSet& set, const QuantitySpec& spec,
                       const QuantityTable& table, std::size_t entry, std::size_t component) {
    std::string text = describe_entry(set, entry / set.state_count, entry % set.state_count);
    const std::size_t pins = spec.extra == ExtraShape::pin_grid ? table.extra.front() : 0;
    const std::string component_text = describe_component(spec.quantity, component, pins);
    if (!component_text.empty()) {
        text += ", " + component_text;
    }
    return text;
}

void check_entry_values(const CompositionSet& set, const QuantitySpec& spec,
                        const QuantityTable& table, std::size_t entry, EntryReporter& values) {
    const auto value = entry_span(table.value, table.components, entry);
    const auto delayed = entry_delayed(set, entry);
    for (std::size_t k = 0; k < table.components; ++k) {
        if (auto message = component_rule_message(spec, value, delayed, k)) {
            values.add([&] { return entry_text(set, spec, table, entry, k); },
                       *message + " in an entry marked valid");
        }
    }
    if (spec.rule == EntryRule::delayed_fraction) {
        if (auto message = delayed_sum_message(value, fraction_name(spec.quantity))) {
            values.add(
                [&] {
                    return describe_entry(set, entry / set.state_count, entry % set.state_count);
                },
                *message + " in an entry marked valid");
        }
    }
}

void check_entry_std_devs(const CompositionSet& set, const QuantitySpec& spec,
                          const QuantityTable& table, std::size_t entry, EntryReporter& std_devs) {
    const auto sigma = entry_span(table.std_dev, table.components, entry);
    for (std::size_t k = 0; k < table.components; ++k) {
        if (auto message = std_dev_message(sigma[k])) {
            std_devs.add([&] { return entry_text(set, spec, table, entry, k); },
                         *message + " in an entry marked valid");
        }
    }
}

// Contract §4 item 5: every entry marked valid satisfies §3.4.
void check_valid_entries(Reporter& reporter, const std::string& set_path,
                         const CompositionSet& set) {
    for (const QuantitySpec& spec : specs) {
        const QuantityTable* table = set.find(spec.quantity);
        if (table == nullptr) {
            continue;
        }
        const std::string location = set_path + "/" + std::string(spec.name);
        EntryReporter values(reporter, location + "/value");
        EntryReporter std_devs(reporter, location + "/std_dev");
        for (std::size_t entry = 0; entry < set.valid.size(); ++entry) {
            if (set.valid[entry] == 1) {
                check_entry_values(set, spec, *table, entry, values);
                check_entry_std_devs(set, spec, *table, entry, std_devs);
            }
        }
        values.finish();
        std_devs.finish();
    }
}

// ----- Sets ---------------------------------------------------------------------------------

std::optional<CompositionSet> read_set(Reporter& reporter, const H5::Group& sets,
                                       const std::string& name, const NodalLibrary& library,
                                       std::optional<std::size_t> decay_heat_groups) {
    const std::string set_path = "/composition_sets/" + name;
    const H5::Group set_group = sets.openGroup(name);
    CompositionSet set;
    set.name = name;
    const std::size_t problems_before = reporter.count();
    const bool axes_ok = read_axes(reporter, set_group, set_path, set);
    const bool names_ok = read_names(reporter, set_group, set_path, set);
    Shape leading;
    if (axes_ok && names_ok) {
        leading = std::vector<std::size_t>{set.composition_count()};
        for (const AxisPoints& axis : set.axes) {
            leading->push_back(axis.points.size());
        }
    }
    for (const QuantitySpec& spec : specs) {
        if (spec.min_format_version > library.format_version) {
            continue; // a version 2 quantity in a version 1 file is ignored (contract §2)
        }
        static_cast<void>(
            read_quantity(reporter, set_group, set_path, spec, leading, decay_heat_groups, set));
    }
    if (set.find(Quantity::discontinuity_factor) != nullptr &&
        set.find(Quantity::discontinuity_matrix) != nullptr) {
        reporter.add(set_path + "/discontinuity_matrix",
                     "the set holds discontinuity_factor too; it may hold one of them");
    }
    if (set.find(Quantity::flux_slope_coefficient) != nullptr &&
        set.find(Quantity::leakage_coefficient) == nullptr) {
        reporter.add(set_path + "/flux_slope_coefficient",
                     "the set lacks leakage_coefficient, which must accompany it");
    }
    if (library.format_version >= 2) {
        read_reflector_face_factor(reporter, set_group, set_path, set);
    }
    const bool flags_read = read_valid(reporter, set_group, set_path, leading, set);
    // Item 5 runs whenever the flags were read, flags other than 0 and 1 included, so a
    // structural problem elsewhere in the set does not hide the entry-rule diagnostics; it
    // reads only the tables that were read whole and the entries whose flag is 1.
    if (flags_read) {
        check_valid_entries(reporter, set_path, set);
    }
    if (reporter.count() != problems_before) {
        return std::nullopt;
    }
    return set;
}

void read_sets(Reporter& reporter, const H5::H5File& file, NodalLibrary& library,
               std::optional<std::size_t> decay_heat_groups) {
    if (!is_child(file, "composition_sets", H5O_TYPE_GROUP)) {
        reporter.add("/composition_sets", "the group of composition sets is missing");
        return;
    }
    const H5::Group sets = file.openGroup("composition_sets");
    std::vector<std::string> names;
    for (hsize_t i = 0; i < sets.getNumObjs(); ++i) {
        std::string member = sets.getObjnameByIdx(i);
        if (sets.childObjType(member) == H5O_TYPE_GROUP) {
            names.push_back(std::move(member));
        }
    }
    if (names.empty()) {
        reporter.add("/composition_sets", "holds no composition set");
        return;
    }
    std::ranges::sort(names);
    for (const std::string& name : names) {
        if (auto set = read_set(reporter, sets, name, library, decay_heat_groups)) {
            library.composition_sets.push_back(std::move(*set));
        }
    }
}

// ----- Version 2 groups ---------------------------------------------------------------------

// The first composition set (by name) that holds `quantity`, described for a diagnostic; nullopt
// when none does.
std::optional<std::string> holder_of(const H5::H5File& file, std::string_view quantity) {
    if (!is_child(file, "composition_sets", H5O_TYPE_GROUP)) {
        return std::nullopt;
    }
    const H5::Group sets = file.openGroup("composition_sets");
    std::vector<std::string> names;
    for (hsize_t i = 0; i < sets.getNumObjs(); ++i) {
        std::string member = sets.getObjnameByIdx(i);
        if (sets.childObjType(member) == H5O_TYPE_GROUP) {
            names.push_back(std::move(member));
        }
    }
    std::ranges::sort(names);
    for (const std::string& name : names) {
        if (sets.openGroup(name).nameExists(std::string(quantity))) {
            return std::format("composition set '{}' holds {}", name, quantity);
        }
    }
    return std::nullopt;
}

// A float64 dataset of a version 2 group: 1-D, of `length` entries when given, with the accepted
// units. The units are reported, not fatal: the values are still returned. Nullopt, with a
// diagnostic, when the type or the shape does not hold.
std::optional<std::vector<double>> read_group_vector(Reporter& reporter, const H5::Group& group,
                                                     const std::string& group_path,
                                                     const std::string& name,
                                                     std::string_view units,
                                                     std::optional<std::size_t> length) {
    const std::string location = group_path + "/" + name;
    if (!is_child(group, name, H5O_TYPE_DATASET)) {
        reporter.add(location, "dataset is missing");
        return std::nullopt;
    }
    const H5::DataSet dataset = group.openDataSet(name);
    // The units are reported here; the values are still read, so that every problem is reported.
    static_cast<void>(check_units(reporter, dataset, location, units));
    if (!is_float64(dataset)) {
        reporter.add(location, "dataset is not float64");
        return std::nullopt;
    }
    const auto dims = dimensions(dataset);
    if (dims.size() != 1 || dims[0] == 0) {
        reporter.add(location,
                     std::format("shape {} is not 1-D with at least one entry", join(dims)));
        return std::nullopt;
    }
    if (length && dims[0] != *length) {
        reporter.add(location, std::format("shape {} is not the expected {}", join(dims),
                                           join(std::vector<std::size_t>{*length})));
        return std::nullopt;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(dataset); })) {
        return std::nullopt;
    }
    return values;
}

// A string dataset of `length` entries of a version 2 group (the nuclide names).
std::optional<std::vector<std::string>>
read_group_strings(Reporter& reporter, const H5::Group& group, const std::string& group_path,
                   const std::string& name, std::size_t length) {
    const std::string location = group_path + "/" + name;
    if (!is_child(group, name, H5O_TYPE_DATASET)) {
        reporter.add(location, "dataset is missing");
        return std::nullopt;
    }
    const H5::DataSet dataset = group.openDataSet(name);
    if (dataset.getTypeClass() != H5T_STRING ||
        dimensions(dataset) != std::vector<std::size_t>{length}) {
        reporter.add(location, std::format("must be a string dataset of shape {}",
                                           join(std::vector<std::size_t>{length})));
        return std::nullopt;
    }
    std::vector<std::string> names;
    if (!guarded_read(reporter, location, [&] { names = read_strings(dataset); })) {
        return std::nullopt;
    }
    return names;
}

// The /decay_heat group (contract §3.5). `reason` says why it is required, when it is.
std::optional<DecayHeatGroups> read_decay_heat(Reporter& reporter, const H5::H5File& file,
                                               const std::optional<std::string>& reason,
                                               std::optional<std::size_t>& decay_heat_groups) {
    const std::string location = "/decay_heat";
    if (!is_child(file, "decay_heat", H5O_TYPE_GROUP)) {
        if (reason) {
            reporter.add(location, "the group is required: " + *reason);
        }
        return std::nullopt;
    }
    const H5::Group group = file.openGroup("decay_heat");
    const std::size_t problems_before = reporter.count();
    const auto decay_constant =
        read_group_vector(reporter, group, location, "decay_constant", "s^-1", std::nullopt);
    std::optional<std::size_t> groups;
    if (decay_constant) {
        groups = decay_constant->size();
        decay_heat_groups = groups;
        for (std::size_t i = 0; i < decay_constant->size(); ++i) {
            const double rate = (*decay_constant)[i];
            if (!std::isfinite(rate) || rate <= 0.0) {
                reporter.add(location + "/decay_constant", std::format("decay-heat group {}", i),
                             std::format("decay constant {} is not finite and positive", rate));
            }
        }
    }
    const auto amplitude =
        read_group_vector(reporter, group, location, "amplitude", "MeV s^-1", groups);
    std::optional<std::vector<std::string>> nuclide;
    if (groups) {
        nuclide = read_group_strings(reporter, group, location, "nuclide", *groups);
    }
    const auto source = read_string_attribute(reporter, group, location, "source");
    if (reporter.count() != problems_before || !decay_constant || !amplitude || !nuclide ||
        !source) {
        return std::nullopt;
    }
    return DecayHeatGroups{.decay_constant = *decay_constant,
                           .amplitude = *amplitude,
                           .nuclide = *nuclide,
                           .source = *source};
}

// The /decay_chains group (contract §3.6). `reason` says why it is required, when it is.
std::optional<DecayChains> read_decay_chains(Reporter& reporter, const H5::H5File& file,
                                             const std::optional<std::string>& reason) {
    const std::string location = "/decay_chains";
    if (!is_child(file, "decay_chains", H5O_TYPE_GROUP)) {
        if (reason) {
            reporter.add(location, "the group is required: " + *reason);
        }
        return std::nullopt;
    }
    const H5::Group group = file.openGroup("decay_chains");
    const std::size_t problems_before = reporter.count();
    const auto decay_constant =
        read_group_vector(reporter, group, location, "decay_constant", "s^-1", decay_chain_count);
    if (decay_constant) {
        for (std::size_t i = 0; i < decay_chain_count; ++i) {
            const double rate = (*decay_constant)[i];
            if (!std::isfinite(rate) || rate <= 0.0) {
                reporter.add(location + "/decay_constant",
                             std::format("nuclide {}", chain_nuclides[i]),
                             std::format("decay constant {} is not finite and positive", rate));
            }
        }
    }
    const auto source = read_string_attribute(reporter, group, location, "source");
    if (reporter.count() != problems_before || !decay_constant || !source) {
        return std::nullopt;
    }
    DecayChains result{.decay_constant = {}, .source = *source};
    std::ranges::copy(*decay_constant, result.decay_constant.begin());
    return result;
}

// Contract §3.5 and §3.6: the groups are required when a composition set holds a quantity that
// needs them, and checked whenever they are present in a version 2 file.
std::optional<std::size_t> read_version2_groups(Reporter& reporter, const H5::H5File& file,
                                                NodalLibrary& library) {
    std::optional<std::size_t> decay_heat_groups;
    library.decay_heat =
        read_decay_heat(reporter, file, holder_of(file, "decay_heat_fraction"), decay_heat_groups);
    const auto chains_reason = holder_of(file, "fission_yield")
                                   .or_else([&] { return holder_of(file, "sigma_a_Xe135"); })
                                   .or_else([&] { return holder_of(file, "sigma_a_Sm149"); });
    library.decay_chains = read_decay_chains(reporter, file, chains_reason);
    return decay_heat_groups;
}

bool breaks_std_dev_rule(const CompositionSet& set, const QuantitySpec& spec, std::size_t entry) {
    const QuantityTable* table = set.find(spec.quantity);
    if (table == nullptr) {
        return false;
    }
    return std::ranges::any_of(entry_span(table->std_dev, table->components, entry),
                               [](double sigma) { return std_dev_message(sigma).has_value(); });
}

// Names each quantity whose value breaks its rule in the entry, then each whose standard
// deviation does ("Sigma_a2 std_dev"); "none" for an entry marked invalid that breaks no rule.
std::string invalid_entry_message(const CompositionSet& set, std::size_t composition,
                                  std::size_t state) {
    const std::size_t entry = (composition * set.state_count) + state;
    std::string broken;
    for (const QuantitySpec& spec : specs) {
        if (breaks_entry_rule(set, spec.quantity, composition, state)) {
            broken += (broken.empty() ? "" : ", ") + std::string(spec.name);
        }
    }
    for (const QuantitySpec& spec : specs) {
        if (breaks_std_dev_rule(set, spec, entry)) {
            broken += (broken.empty() ? "" : ", ") + std::string(spec.name) + " std_dev";
        }
    }
    return "entry is invalid (valid = 0) in a composition the problem uses; rules broken: " +
           (broken.empty() ? std::string("none") : broken);
}

} // namespace

std::string_view state_axis_name(StateAxis axis) {
    switch (axis) {
    case StateAxis::fuel_temperature:
        return "fuel_temperature";
    case StateAxis::moderator_density:
        return "moderator_density";
    case StateAxis::moderator_temperature:
        return "moderator_temperature";
    case StateAxis::boron:
        return "boron";
    }
    NTS_ASSERT(false, "unknown state axis");
}

std::string_view state_axis_units(StateAxis axis) {
    switch (axis) {
    case StateAxis::fuel_temperature:
    case StateAxis::moderator_temperature:
        return "K";
    case StateAxis::moderator_density:
        return "kg m^-3";
    case StateAxis::boron:
        return "ppm";
    }
    NTS_ASSERT(false, "unknown state axis");
}

std::span<const QuantitySpec, quantity_count> quantity_specs() {
    return specs;
}

const QuantitySpec& quantity_spec(Quantity quantity) {
    return specs.at(static_cast<std::size_t>(quantity));
}

std::size_t CompositionSet::composition_count() const {
    return composition_names.size();
}

const QuantityTable* CompositionSet::find(Quantity quantity) const {
    const auto& table = quantities.at(static_cast<std::size_t>(quantity));
    return table ? &*table : nullptr;
}

std::expected<NodalLibrary, Diagnostics> read_nodal_library(const std::filesystem::path& file) {
    Reporter reporter(file.string());
    H5::Exception::dontPrint();
    try {
        std::error_code error;
        if (!std::filesystem::is_regular_file(file, error)) {
            reporter.add("/", "the file does not exist or is not a regular file");
            return std::unexpected(reporter.take());
        }
        if (!H5::H5File::isHdf5(file.string())) {
            reporter.add("/", "the file is not an HDF5 file");
            return std::unexpected(reporter.take());
        }
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        NodalLibrary library;
        library.file = file;
        if (read_root_attributes(reporter, h5, library)) {
            std::optional<std::size_t> decay_heat_groups;
            if (library.format_version == 2) {
                decay_heat_groups = read_version2_groups(reporter, h5, library);
            }
            read_sets(reporter, h5, library, decay_heat_groups);
        }
        if (reporter.count() > 0) {
            return std::unexpected(reporter.take());
        }
        return library;
    } catch (const H5::Exception& exception) {
        reporter.add("/", std::format("HDF5 error in {}: {}", exception.getFuncName(),
                                      exception.getDetailMsg()));
        return std::unexpected(reporter.take());
    }
}

std::string describe_entry(const CompositionSet& set, std::size_t composition, std::size_t state) {
    NTS_ASSERT(composition < set.composition_count() && state < set.state_count,
               "entry outside the composition set");
    std::string text =
        std::format("composition {} '{}'", composition, set.composition_names[composition]);
    std::vector<std::size_t> index(set.axes.size());
    std::size_t rest = state;
    for (std::size_t a = set.axes.size(); a-- > 0;) {
        index[a] = rest % set.axes[a].points.size();
        rest /= set.axes[a].points.size();
    }
    for (std::size_t a = 0; a < set.axes.size(); ++a) {
        const AxisPoints& axis = set.axes[a];
        text += std::format(", {}[{}] = {} {}", state_axis_name(axis.axis), index[a],
                            axis.points[index[a]], state_axis_units(axis.axis));
    }
    return text;
}

std::string describe_component(Quantity quantity, std::size_t component,
                               std::size_t pins_per_side) {
    const QuantitySpec& spec = quantity_spec(quantity);
    if (spec.extra == ExtraShape::fixed) {
        NTS_ASSERT(component < spec.components, "component outside the quantity");
    }
    switch (quantity) {
    case Quantity::beta:
    case Quantity::lambda:
    case Quantity::beta_effective:
        return std::format("delayed group {}", component);
    case Quantity::discontinuity_factor:
        return std::format("face {}, group {}", face_names.at(component / energy_group_count),
                           (component % energy_group_count) + 1);
    case Quantity::discontinuity_matrix: {
        const std::size_t face = component / (energy_group_count * energy_group_count);
        const std::size_t row = (component / energy_group_count) % energy_group_count;
        return std::format("face {}, group {} from group {}", face_names.at(face), row + 1,
                           (component % energy_group_count) + 1);
    }
    case Quantity::leakage_coefficient:
        return std::format("{}, leakage of group {}",
                           corrected_names.at(component / energy_group_count),
                           (component % energy_group_count) + 1);
    case Quantity::flux_slope_coefficient:
        return std::format("{}, direction {}", corrected_names.at(component / 2),
                           component % 2 == 0 ? 'x' : 'y');
    case Quantity::corner_discontinuity_factor:
        return std::format("corner {}, group {}", corner_names.at(component / energy_group_count),
                           (component % energy_group_count) + 1);
    case Quantity::form_function: {
        NTS_ASSERT(pins_per_side >= 1 &&
                       component < pins_per_side * pins_per_side * energy_group_count,
                   "component outside the pin grid");
        const std::size_t pin = component / energy_group_count;
        return std::format("pin row {}, column {}, group {}", pin / pins_per_side,
                           pin % pins_per_side, (component % energy_group_count) + 1);
    }
    case Quantity::detector_cross_section:
    case Quantity::detector_form_function:
    case Quantity::sigma_a_Xe135:
    case Quantity::sigma_a_Sm149:
    case Quantity::albedo:
        return std::format("group {}", component + 1);
    case Quantity::fission_yield:
        return std::format("nuclide {}", chain_nuclides.at(component));
    case Quantity::decay_heat_fraction:
        return std::format("decay-heat group {}", component);
    default:
        return {};
    }
}

bool breaks_entry_rule(const CompositionSet& set, Quantity quantity, std::size_t composition,
                       std::size_t state) {
    NTS_ASSERT(composition < set.composition_count() && state < set.state_count,
               "entry outside the composition set");
    const QuantityTable* table = set.find(quantity);
    if (table == nullptr) {
        return false;
    }
    const QuantitySpec& spec = quantity_spec(quantity);
    const std::size_t entry = (composition * set.state_count) + state;
    const auto value = entry_span(table->value, table->components, entry);
    const auto delayed = entry_delayed(set, entry);
    for (std::size_t k = 0; k < table->components; ++k) {
        if (component_rule_message(spec, value, delayed, k)) {
            return true;
        }
    }
    return spec.rule == EntryRule::delayed_fraction &&
           delayed_sum_message(value, fraction_name(spec.quantity)).has_value();
}

std::array<std::size_t, quantity_count> count_rule_violations(const CompositionSet& set) {
    std::array<std::size_t, quantity_count> counts{};
    for (const QuantitySpec& spec : specs) {
        for (std::size_t c = 0; c < set.composition_count(); ++c) {
            for (std::size_t s = 0; s < set.state_count; ++s) {
                if (breaks_entry_rule(set, spec.quantity, c, s)) {
                    ++counts.at(static_cast<std::size_t>(spec.quantity));
                }
            }
        }
    }
    return counts;
}

Diagnostics check_compositions_usable(const NodalLibrary& library, const CompositionSet& set,
                                      std::span<const std::size_t> compositions) {
    Reporter reporter(library.file.string());
    const std::string set_path = "/composition_sets/" + set.name;
    EntryReporter entries(reporter, set_path + "/valid");
    for (const std::size_t c : compositions) {
        if (c >= set.composition_count()) {
            reporter.add(set_path + "/names",
                         std::format("composition index {} is outside the set of {} compositions",
                                     c, set.composition_count()));
            continue;
        }
        for (std::size_t s = 0; s < set.state_count; ++s) {
            if (set.valid[(c * set.state_count) + s] == 0) {
                entries.add([&] { return describe_entry(set, c, s); },
                            [&] { return invalid_entry_message(set, c, s); });
            }
        }
    }
    entries.finish();
    return reporter.take();
}

} // namespace nts
