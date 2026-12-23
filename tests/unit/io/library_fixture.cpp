// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "library_fixture.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <iterator>
#include <map>
#include <optional>
#include <ranges>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

namespace nts::test {
namespace {

struct BaseQuantity {
    std::string name;
    std::string units;
    std::vector<double> fuel;
    std::vector<double> reflector;
};

constexpr std::size_t delayed_groups = 8;
constexpr std::size_t factor_components = 12;
constexpr double relative_std_dev = 0.01;
constexpr double state_step = 0.01;
// Relative rise of Sigma_a2 per ppm of boron in the boron-absorption variant (10% over 1000 ppm).
constexpr double absorption_per_ppm = 1.0e-4;

BaseQuantity base(std::string name, std::string units, std::vector<double> fuel,
                  std::vector<double> reflector) {
    return {.name = std::move(name),
            .units = std::move(units),
            .fuel = std::move(fuel),
            .reflector = std::move(reflector)};
}

// Representative two-group values (LWR-like magnitudes); the reflector does not fission.
std::vector<BaseQuantity> base_values() {
    const std::vector<double> beta{0.00021, 0.00105, 0.00063, 0.00133,
                                   0.00227, 0.00076, 0.00063, 0.00018};
    const std::vector<double> lambda{0.0125, 0.0283, 0.0425, 0.133, 0.292, 0.666, 1.635, 3.555};
    const std::vector<double> factors(factor_components, 1.0);
    return {
        base("D1", "cm", {1.4}, {1.2}),
        base("D2", "cm", {0.4}, {0.25}),
        base("Sigma_a1", "cm^-1", {0.009}, {0.001}),
        base("Sigma_a2", "cm^-1", {0.08}, {0.03}),
        base("Sigma_s12", "cm^-1", {0.017}, {0.03}),
        base("Sigma_s21", "cm^-1", {0.0015}, {0.002}),
        base("nu_Sigma_f1", "cm^-1", {0.0065}, {0.0}),
        base("nu_Sigma_f2", "cm^-1", {0.12}, {0.0}),
        base("kappa_Sigma_f1", "J cm^-1", {8.5e-14}, {0.0}),
        base("kappa_Sigma_f2", "J cm^-1", {1.6e-12}, {0.0}),
        base("inv_v1", "s cm^-1", {5.0e-8}, {5.0e-8}),
        base("inv_v2", "s cm^-1", {2.5e-6}, {2.5e-6}),
        base("beta", "1", beta, std::vector<double>(delayed_groups, 0.0)),
        base("lambda", "s^-1", lambda, lambda),
        base("Sigma_f1", "cm^-1", {0.0026}, {0.0}),
        base("Sigma_f2", "cm^-1", {0.05}, {0.0}),
        base("discontinuity_factor", "1", factors, factors),
    };
}

std::vector<std::size_t> leading_shape(const FixtureSet& set) {
    std::vector<std::size_t> shape{set.names.size()};
    for (const FixtureAxis& axis : set.axes) {
        shape.push_back(axis.points.size());
    }
    return shape;
}

// The extra dimensions of a quantity's tables after [composition, axes...] (contract §3.3).
std::vector<std::size_t> extra_shape(const std::string& name) {
    if (name == "beta" || name == "lambda" || name == "beta_effective") {
        return {delayed_groups};
    }
    if (name == "discontinuity_factor") {
        return {6, 2};
    }
    if (name == "corner_discontinuity_factor") {
        return {4, 2};
    }
    if (name == "form_function") {
        return {v2_pins, v2_pins, 2};
    }
    if (name == "fission_yield") {
        return {3};
    }
    if (name == "decay_heat_fraction") {
        return {v2_decay_groups};
    }
    if (name == "detector_cross_section" || name == "detector_form_function" ||
        name == "sigma_a_Xe135" || name == "sigma_a_Sm149" || name == "albedo") {
        return {2};
    }
    return {};
}

// `count` values from `start`, each `step` above the last.
std::vector<double> ramp(std::size_t count, double start, double step) {
    std::vector<double> values(count);
    for (std::size_t i = 0; i < count; ++i) {
        values[i] = start + (step * static_cast<double>(i));
    }
    return values;
}

// The version 2 quantities (contract §3.3, §3.5, §3.6). The fuel holds the values; the reflector
// copies them where a positive rule applies, and is zero otherwise.
std::vector<BaseQuantity> base_v2_values() {
    const std::vector<double> corner = ramp(8, 1.0, 0.01); // 4 corners x 2 groups
    const std::vector<double> form = ramp(2 * v2_pins * v2_pins, 0.5, 0.1);
    const std::vector<double> detector{2.5e-24, 7.5e-24};
    return {
        base("beta_effective", "1",
             {0.00020, 0.00100, 0.00060, 0.00130, 0.00220, 0.00075, 0.00060, 0.00018},
             std::vector<double>(delayed_groups, 0.0)),
        base("corner_discontinuity_factor", "1", corner, corner),
        base("form_function", "1", form, form),
        base("detector_cross_section", "cm^2", detector, detector),
        base("detector_form_function", "1", {0.95, 1.05}, {0.95, 1.05}),
        base("sigma_a_Xe135", "cm^2", {1.0e-22, 2.6e-18}, {0.0, 0.0}),
        base("sigma_a_Sm149", "cm^2", {2.0e-21, 4.0e-20}, {0.0, 0.0}),
        base("fission_yield", "1", {0.0639, 0.0025, 0.0113}, {0.0, 0.0, 0.0}),
        base("decay_heat_fraction", "1", {0.065, 0.02, 0.005, 0.002}, {0.0, 0.0, 0.0, 0.0}),
        // The reflector's own albedo; zero in the fuel (contract §3.3).
        base("albedo", "1", {0.0, 0.0}, {0.30, 0.20}),
    };
}

// The boron (ppm) of flattened state `state`, the last axis fastest; 0 without a boron axis.
double boron_at(const FixtureSet& set, std::size_t state) {
    std::size_t index = state;
    for (const FixtureAxis& axis : std::ranges::reverse_view(set.axes)) {
        const std::size_t position = index % axis.points.size();
        index /= axis.points.size();
        if (axis.name == "boron") {
            return axis.points[position];
        }
    }
    return 0.0;
}

// The scale of quantity `name` at flattened state `state` in the boron-absorption variant: only
// Sigma_a2 depends on the state, rising linearly with its boron; the others are unscaled.
double boron_absorption_scale(const FixtureSet& set, const std::string& name, std::size_t state) {
    if (name != "Sigma_a2") {
        return 1.0;
    }
    return 1.0 + (absorption_per_ppm * boron_at(set, state));
}

// Adds the quantities of `bases` to the set, shaped by their names (contract §3.3).
void add_quantities(FixtureSet& set, const std::vector<BaseQuantity>& bases,
                    bool boron_absorption = false) {
    const std::size_t states = set.state_count();
    const auto leading = leading_shape(set);
    for (const BaseQuantity& values : bases) {
        const std::string& name = values.name;
        FixtureQuantity quantity;
        quantity.units = values.units;
        quantity.components = values.fuel.size();
        quantity.shape = leading;
        const auto extra = extra_shape(name);
        quantity.shape.insert(quantity.shape.end(), extra.begin(), extra.end());
        for (std::size_t c = 0; c < set.names.size(); ++c) {
            const auto& composition_values = c == 1 ? values.reflector : values.fuel;
            for (std::size_t s = 0; s < states; ++s) {
                const double scale = boron_absorption ? boron_absorption_scale(set, name, s)
                                                      : 1.0 + (state_step * static_cast<double>(s));
                for (const double v : composition_values) {
                    quantity.value.push_back(v * scale);
                    quantity.std_dev.push_back(v * scale * relative_std_dev);
                }
            }
        }
        set.quantities.emplace(name, std::move(quantity));
    }
}

std::vector<hsize_t> to_hsize(const std::vector<std::size_t>& shape) {
    return {shape.begin(), shape.end()};
}

void write_string_attribute(const H5::H5Object& object, const std::string& name,
                            const std::string& text) {
    const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    object.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, text);
}

void write_doubles(const H5::Group& group, const std::string& name,
                   const std::vector<std::size_t>& shape, const std::vector<double>& data) {
    const auto dims = to_hsize(shape);
    const H5::DataSpace space(static_cast<int>(dims.size()), dims.data());
    group.createDataSet(name, H5::PredType::IEEE_F64LE, space)
        .write(data.data(), H5::PredType::NATIVE_DOUBLE);
}

void write_names(const H5::Group& group, const FixtureSet& set) {
    const std::array<hsize_t, 1> dims{set.names.size()};
    const H5::DataSpace space(1, dims.data());
    if (!set.fixed_length_names) {
        const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
        std::vector<const char*> pointers;
        std::ranges::transform(set.names, std::back_inserter(pointers),
                               [](const std::string& name) { return name.c_str(); });
        group.createDataSet("names", type, space)
            .write(static_cast<const void*>(pointers.data()), type);
        return;
    }
    std::size_t width = 1;
    for (const std::string& name : set.names) {
        width = std::max(width, name.size());
    }
    const H5::StrType type(H5::PredType::C_S1, width);
    type.setStrpad(set.space_padded_names ? H5T_STR_SPACEPAD : H5T_STR_NULLPAD);
    std::vector<char> buffer(set.names.size() * width, set.space_padded_names ? ' ' : '\0');
    for (std::size_t i = 0; i < set.names.size(); ++i) {
        std::ranges::copy(set.names[i], buffer.begin() + static_cast<std::ptrdiff_t>(i * width));
    }
    group.createDataSet("names", type, space).write(buffer.data(), type);
}

void write_set(const H5::Group& sets, const FixtureSet& set) {
    const H5::Group group = sets.createGroup(set.name);
    if (!set.axes.empty()) {
        const H5::Group axes = group.createGroup("axes");
        for (const FixtureAxis& axis : set.axes) {
            write_doubles(axes, axis.name, {axis.points.size()}, axis.points);
            write_string_attribute(axes.openDataSet(axis.name), "units", axis.units);
        }
    }
    write_names(group, set);
    for (const auto& [name, quantity] : set.quantities) {
        const H5::Group quantity_group = group.createGroup(name);
        write_string_attribute(quantity_group, "units", quantity.units);
        write_doubles(quantity_group, "value", quantity.shape, quantity.value);
        write_doubles(quantity_group, "std_dev", quantity.shape, quantity.std_dev);
    }
    const auto dims = to_hsize(set.valid_shape);
    const H5::DataSpace space(static_cast<int>(dims.size()), dims.data());
    group.createDataSet("valid", H5::PredType::STD_U8LE, space)
        .write(set.valid.data(), H5::PredType::NATIVE_UINT8);
    for (const std::string& extra : set.extra_groups) {
        static_cast<void>(group.createGroup(extra));
    }
}

void write_strings(const H5::Group& group, const std::string& name,
                   const std::vector<std::string>& strings) {
    const std::array<hsize_t, 1> dims{strings.size()};
    const H5::DataSpace space(1, dims.data());
    const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    std::vector<const char*> pointers;
    std::ranges::transform(strings, std::back_inserter(pointers),
                           [](const std::string& text) { return text.c_str(); });
    group.createDataSet(name, type, space).write(static_cast<const void*>(pointers.data()), type);
}

// A float64 dataset with its units attribute.
void write_unit_doubles(const H5::Group& group, const std::string& name,
                        const std::vector<double>& values, const std::string& units) {
    write_doubles(group, name, {values.size()}, values);
    write_string_attribute(group.openDataSet(name), "units", units);
}

void write_decay_heat(const H5::H5File& file, const FixtureDecayHeat& heat) {
    const H5::Group group = file.createGroup("decay_heat");
    write_unit_doubles(group, "decay_constant", heat.decay_constant, "s^-1");
    write_unit_doubles(group, "amplitude", heat.amplitude, "MeV s^-1");
    write_strings(group, "nuclide", heat.nuclide);
    write_string_attribute(group, "source", heat.source);
}

void write_decay_chains(const H5::H5File& file, const FixtureDecayChains& chains) {
    const H5::Group group = file.createGroup("decay_chains");
    write_unit_doubles(group, "decay_constant", chains.decay_constant, "s^-1");
    write_string_attribute(group, "source", chains.source);
}

// One set "test_set" on `axes` with the base values; `boron_absorption` selects the variant.
FixtureLibrary single_set_library(std::vector<FixtureAxis> axes, std::size_t compositions,
                                  bool boron_absorption) {
    FixtureSet set;
    set.name = "test_set";
    set.axes = std::move(axes);
    set.names = {"fuel", "reflector"};
    for (std::size_t c = set.names.size(); c < compositions; ++c) {
        set.names.push_back(std::format("filler_{}", c));
    }
    const std::size_t states = set.state_count();
    add_quantities(set, base_values(), boron_absorption);
    set.valid.assign(set.names.size() * states, 1);
    set.valid_shape = leading_shape(set);
    FixtureLibrary library;
    library.sets.push_back(std::move(set));
    return library;
}

} // namespace

std::size_t FixtureSet::state_count() const {
    std::size_t count = 1;
    for (const FixtureAxis& axis : axes) {
        count *= axis.points.size();
    }
    return count;
}

FixtureLibrary make_valid_fixture(std::size_t compositions, std::vector<double> boron_points) {
    return make_valid_fixture_on_axes(
        {FixtureAxis{.name = "fuel_temperature", .units = "K", .points = {600.0, 900.0}},
         FixtureAxis{.name = "boron", .units = "ppm", .points = std::move(boron_points)}},
        compositions);
}

FixtureLibrary make_valid_fixture_on_axes(std::vector<FixtureAxis> axes, std::size_t compositions) {
    return single_set_library(std::move(axes), compositions, false);
}

FixtureLibrary make_boron_absorption_fixture(std::size_t compositions,
                                             std::vector<double> boron_points) {
    return single_set_library(
        {FixtureAxis{.name = "fuel_temperature", .units = "K", .points = {600.0, 900.0}},
         FixtureAxis{.name = "boron", .units = "ppm", .points = std::move(boron_points)}},
        compositions, true);
}

FixtureLibrary make_valid_v2_fixture(std::size_t compositions, std::vector<double> boron_points) {
    FixtureLibrary library = make_valid_fixture(compositions, std::move(boron_points));
    library.format_version = 2;
    add_quantities(library.sets.front(), base_v2_values());
    library.decay_heat = FixtureDecayHeat{.decay_constant = {0.5, 0.05, 0.005, 0.0005},
                                          .amplitude = {1.0, 2.0, 3.0, 4.0},
                                          .nuclide = {"U-235", "U-238", "Pu-239", "Pu-241"},
                                          .source = "fixture"};
    library.decay_chains =
        FixtureDecayChains{.decay_constant = {2.93e-5, 2.11e-5, 3.63e-6}, .source = "fixture"};
    return library;
}

double& entry_value(FixtureSet& set, const std::string& quantity, std::size_t composition,
                    std::size_t state, std::size_t component, bool std_dev) {
    FixtureQuantity& table = set.quantities.at(quantity);
    const std::size_t index =
        (((composition * set.state_count()) + state) * table.components) + component;
    return std_dev ? table.std_dev.at(index) : table.value.at(index);
}

void write_fixture(const FixtureLibrary& library, const std::filesystem::path& file) {
    const H5::H5File h5(file.string(), H5F_ACC_TRUNC);
    const H5::DataSpace scalar(H5S_SCALAR);
    const std::vector<std::pair<const char*, std::optional<std::int64_t>>> integers{
        {"format_version", library.format_version},
        {"energy_groups", library.energy_groups},
        {"delayed_groups", library.delayed_groups}};
    for (const auto& [name, value] : integers) {
        if (value) {
            h5.createAttribute(name, H5::PredType::STD_I64LE, scalar)
                .write(H5::PredType::NATIVE_INT64, &*value);
        }
    }
    if (library.group_boundary_ev) {
        h5.createAttribute("group_boundary_eV", H5::PredType::IEEE_F64LE, scalar)
            .write(H5::PredType::NATIVE_DOUBLE, &*library.group_boundary_ev);
    }
    if (library.generator) {
        write_string_attribute(h5, "generator", *library.generator);
    }
    if (library.generator_commit) {
        write_string_attribute(h5, "generator_commit", *library.generator_commit);
    }
    const H5::Group sets = h5.createGroup("composition_sets");
    for (const FixtureSet& set : library.sets) {
        write_set(sets, set);
    }
    for (const std::string& extra : library.extra_root_groups) {
        static_cast<void>(h5.createGroup(extra));
    }
    if (library.decay_heat) {
        write_decay_heat(h5, *library.decay_heat);
    }
    if (library.decay_chains) {
        write_decay_chains(h5, *library.decay_chains);
    }
}

std::filesystem::path fixture_path(std::string_view test_name) {
    std::string file_name = std::format("nts_library_fixture_{}_{}.h5", test_name, getpid());
    std::ranges::replace(file_name, '/', '_'); // parameterized test names hold '/'
    return std::filesystem::temp_directory_path() / file_name;
}

} // namespace nts::test
