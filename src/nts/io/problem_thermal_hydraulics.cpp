// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The thermal-hydraulic description of the problem input (docs/contracts/problem_input.md §6):
// the channel map, the heated layers, the bypass and the assembly types, read and validated
// against the reactor's geometry. Internal to the reader.

#include "nts/common/units.hpp"
#include "nts/io/hdf5_reading.hpp"
#include "nts/io/problem.hpp"
#include "nts/io/problem_reading.hpp"
#include "nts/th/closures.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace nts::problem_detail {
namespace {

constexpr std::array<std::string_view, 7> thermal_hydraulics_members{
    "channel_map",      "first_heated_layer",      "last_heated_layer", "bypass_fraction",
    "bypass_flow_area", "bypass_wetted_perimeter", "assembly_types"};

constexpr std::array<std::string_view, 22> assembly_type_members{"fuel_rod_count",
                                                                 "guide_tube_count",
                                                                 "guide_tube_outer_radius",
                                                                 "rod_pitch",
                                                                 "pellet_radius",
                                                                 "clad_inner_radius",
                                                                 "clad_outer_radius",
                                                                 "grid_elevation",
                                                                 "grid_loss_coefficient",
                                                                 "inlet_loss_coefficient",
                                                                 "outlet_loss_coefficient",
                                                                 "fuel_conductivity_model",
                                                                 "fuel_conductivity",
                                                                 "fuel_density",
                                                                 "clad_conductivity_model",
                                                                 "clad_conductivity",
                                                                 "gap_model",
                                                                 "gap_conductance",
                                                                 "gap_width",
                                                                 "gap_gas_mole_fractions",
                                                                 "fuel_emissivity",
                                                                 "clad_emissivity"};

// The heated layers and the heated length from z_bottom_m to z_top_m (m). z_b is the width below
// the first heated layer, summed in cm and converted once; z_t adds each heated layer's height
// in metres in layer order, the sum the coolant channel forms its edges by, so a grid accepted
// here lies in the channel.
struct HeatedLayers {
    std::size_t first;
    std::size_t last;
    double z_bottom_m;
    double z_top_m;
};

// The bypass: its fraction, and its area and wetted perimeter (m², m); zero when f_b = 0.
struct Bypass {
    double fraction;
    double flow_area_m2;
    double wetted_perimeter_m;
};

// Whether the dataset `name` of `group` is read: it is required when `required` and rejected
// otherwise. `when` is the condition of the contract's table. A violation is reported.
bool expect_dataset(Reporter& reporter, const H5::Group& group, const std::string& path,
                    std::string_view name, bool required, std::string_view when) {
    const bool present = group.nameExists(std::string(name));
    if (required == present) {
        return required;
    }
    reporter.add(child_location(path, name),
                 required ? std::format("dataset is required when {}", when)
                          : std::format("dataset is rejected unless {}", when));
    return false;
}

// The one-dimensional float64 dataset `name` of `group` as values; nullopt when unusable
// (diagnosed).
std::optional<std::vector<double>> read_float_vector(Reporter& reporter, const H5::Group& group,
                                                     const std::string& path,
                                                     std::string_view name) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset =
        open_dataset(reporter, group, path, std::string(name));
    if (!dataset) {
        return std::nullopt;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (shape.size() != 1) {
        reporter.add(location, std::format("shape {} is not one-dimensional", join(shape)));
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return std::nullopt;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    return values;
}

// The string scalar `name` of `group`; nullopt when unusable (diagnosed).
std::optional<std::string> read_string_scalar(Reporter& reporter, const H5::Group& group,
                                              const std::string& path, std::string_view name) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset =
        open_scalar(reporter, group, path, std::string(name));
    if (!dataset) {
        return std::nullopt;
    }
    if (dataset->getTypeClass() != H5T_STRING) {
        reporter.add(location, "not a string dataset");
        return std::nullopt;
    }
    std::vector<std::string> values;
    if (!guarded_read(reporter, location, [&] { values = read_strings(*dataset); })) {
        return std::nullopt;
    }
    return single_element(reporter, location, values);
}

// The gas mole fractions (§6): five values, finite and non-negative, summing to 1 within 1e-12.
void read_gas_fractions(Reporter& reporter, const H5::Group& group, const std::string& path,
                        th::GasMixture& fractions) {
    const std::string location = child_location(path, "gap_gas_mole_fractions");
    const std::optional<std::vector<double>> values =
        read_float_vector(reporter, group, path, "gap_gas_mole_fractions");
    if (!values) {
        return;
    }
    if (values->size() != fractions.size()) {
        reporter.add(location,
                     std::format("shape [{}] is not [{}]", values->size(), fractions.size()));
        return;
    }
    if (!std::ranges::all_of(*values, [](double x) { return std::isfinite(x) && x >= 0.0; })) {
        reporter.add(location, "a mole fraction is not finite and non-negative");
        return;
    }
    double sum = 0.0;
    for (const double x : *values) {
        sum += x;
    }
    if (std::abs(sum - 1.0) > 1e-12) {
        reporter.add(location, std::format("the mole fractions sum to {}, not 1", sum));
        return;
    }
    std::ranges::copy(*values, fractions.begin());
}

// The fuel rod counts (§6): at least one fuel rod and no negative guide tube count.
void read_counts(Reporter& reporter, const H5::Group& group, const std::string& path,
                 AssemblyType& type) {
    if (const std::optional<std::int64_t> rods =
            read_integer_scalar(reporter, group, path, "fuel_rod_count")) {
        if (*rods < 1) {
            reporter.add(child_location(path, "fuel_rod_count"),
                         std::format("value {} is not at least 1", *rods));
        } else {
            type.fuel_rod_count = static_cast<std::size_t>(*rods);
        }
    }
    if (const std::optional<std::int64_t> guides =
            read_integer_scalar(reporter, group, path, "guide_tube_count")) {
        if (*guides < 0) {
            reporter.add(child_location(path, "guide_tube_count"),
                         std::format("value {} is not at least 0", *guides));
        } else {
            type.guide_tube_count = static_cast<std::size_t>(*guides);
        }
    }
}

// The fuel, clad and guide tube radii (§6, m): 0 < pellet <= clad inner < clad outer.
void read_radii(Reporter& reporter, const H5::Group& group, const std::string& path,
                AssemblyType& type) {
    type.guide_tube_outer_radius_m =
        read_ruled_scalar(reporter, group, path, "guide_tube_outer_radius", unit_metre,
                          positive_rule)
            .value_or(0.0);
    const std::optional<double> pellet =
        read_ruled_scalar(reporter, group, path, "pellet_radius", unit_metre, positive_rule);
    const std::optional<double> clad_inner =
        read_ruled_scalar(reporter, group, path, "clad_inner_radius", unit_metre, positive_rule);
    const std::optional<double> clad_outer =
        read_ruled_scalar(reporter, group, path, "clad_outer_radius", unit_metre, positive_rule);
    if (pellet && clad_inner && clad_outer &&
        (*pellet > *clad_inner || *clad_inner >= *clad_outer)) {
        reporter.add(child_location(path, "clad_outer_radius"),
                     std::format("radii {} m, {} m and {} m are not pellet <= clad inner < clad "
                                 "outer",
                                 *pellet, *clad_inner, *clad_outer));
    }
    type.fuel_rod.pellet_radius_m = pellet.value_or(0.0);
    type.fuel_rod.clad_inner_radius_m = clad_inner.value_or(0.0);
    type.fuel_rod.clad_outer_radius_m = clad_outer.value_or(0.0);
    if (group.nameExists("rod_pitch")) {
        type.rod_pitch_m =
            read_ruled_scalar(reporter, group, path, "rod_pitch", unit_metre, positive_rule);
        const double ratio = type.rod_pitch_m.value_or(0.0) / (2.0 * clad_outer.value_or(1.0));
        if (type.rod_pitch_m && clad_outer &&
            (ratio < th::rod_bundle_min_pitch_ratio || ratio > th::rod_bundle_max_pitch_ratio)) {
            reporter.add(child_location(path, "rod_pitch"),
                         std::format("is {} times the diameter of the rods; the heat transfer in "
                                     "slow flow holds for {} to {}",
                                     ratio, th::rod_bundle_min_pitch_ratio,
                                     th::rod_bundle_max_pitch_ratio));
        }
    }
}

// The grid spacers (§6) of assembly type `type`: elevations within the heated length of `layers`
// (m) when it is usable, non-negative loss coefficients, equal lengths. The entries are
// "assembly type <t> index <g>". The losses are appended only when the lists are usable.
void read_grid(Reporter& reporter, const H5::Group& group, const std::string& path,
               std::size_t type, const std::optional<HeatedLayers>& layers,
               std::vector<th::FormLoss>& losses) {
    const std::optional<std::vector<double>> elevations =
        read_float_vector(reporter, group, path, "grid_elevation");
    const std::optional<std::vector<double>> loss_values =
        read_float_vector(reporter, group, path, "grid_loss_coefficient");
    if (!elevations || !loss_values) {
        return;
    }
    const std::string elevation_path = child_location(path, "grid_elevation");
    const std::string loss_path = child_location(path, "grid_loss_coefficient");
    if (elevations->size() != loss_values->size()) {
        reporter.add(loss_path, std::format("length {} is not the length {} of grid_elevation",
                                            loss_values->size(), elevations->size()));
        return;
    }
    if (layers) {
        detail::EntryReporter elevation_entries(reporter, elevation_path);
        for (std::size_t g = 0; g < elevations->size(); ++g) {
            const double z = (*elevations)[g];
            if (!std::isfinite(z) || z < layers->z_bottom_m || z > layers->z_top_m) {
                elevation_entries.add(
                    [&] { return std::format("assembly type {} index {}", type, g); },
                    std::format("{} m is not finite and within [{}, {}] m", z, layers->z_bottom_m,
                                layers->z_top_m));
            }
        }
        elevation_entries.finish();
    }
    detail::EntryReporter loss_entries(reporter, loss_path);
    for (std::size_t g = 0; g < loss_values->size(); ++g) {
        const double loss = (*loss_values)[g];
        if (!std::isfinite(loss) || loss < 0.0) {
            loss_entries.add([&] { return std::format("assembly type {} index {}", type, g); },
                             std::format("{} is not finite and non-negative", loss));
        }
    }
    loss_entries.finish();
    for (std::size_t g = 0; g < elevations->size(); ++g) {
        losses.push_back(th::FormLoss{
            .elevation_m = (*elevations)[g],
            .loss_coefficient = (*loss_values)[g],
        });
    }
}

// The fuel conductivity model (§6): fink and neacrp take the fuel density, constant the
// conductivity.
void read_fuel_model(Reporter& reporter, const H5::Group& group, const std::string& path,
                     th::FuelRodDescription& fuel_rod) {
    const std::optional<std::string> model =
        read_string_scalar(reporter, group, path, "fuel_conductivity_model");
    if (!model) {
        return;
    }
    if (*model != "fink" && *model != "neacrp" && *model != "constant") {
        reporter.add(
            child_location(path, "fuel_conductivity_model"),
            std::format("unknown fuel conductivity model '{}'; expected fink, neacrp or constant",
                        *model));
        return;
    }
    const bool constant = *model == "constant";
    if (expect_dataset(reporter, group, path, "fuel_conductivity", constant,
                       "fuel_conductivity_model = constant")) {
        fuel_rod.fuel_conductivity_w_per_m_k =
            read_ruled_scalar(reporter, group, path, "fuel_conductivity", unit_w_per_m_k,
                              positive_rule)
                .value_or(0.0);
    }
    if (expect_dataset(reporter, group, path, "fuel_density", !constant,
                       "fuel_conductivity_model = fink or neacrp")) {
        const std::optional<double> density =
            read_float_scalar(reporter, group, path, "fuel_density", unit_kg_per_m3);
        if (density) {
            const auto porosity = th::porosity_from_density(*density);
            if (porosity) {
                fuel_rod.porosity = *porosity;
            } else {
                reporter.add(
                    child_location(path, "fuel_density"),
                    std::format("{} {} is not in (0.6 rho_TD, rho_TD]", *density, unit_kg_per_m3));
            }
        }
    }
    if (constant) {
        fuel_rod.fuel_model = th::FuelConductivityModel::constant;
    } else {
        fuel_rod.fuel_model =
            *model == "fink" ? th::FuelConductivityModel::fink : th::FuelConductivityModel::neacrp;
    }
}

// The clad conductivity model (§6): matpro, or constant with the conductivity.
void read_clad_model(Reporter& reporter, const H5::Group& group, const std::string& path,
                     th::FuelRodDescription& fuel_rod) {
    const std::optional<std::string> model =
        read_string_scalar(reporter, group, path, "clad_conductivity_model");
    if (!model) {
        return;
    }
    if (*model != "matpro" && *model != "constant") {
        reporter.add(
            child_location(path, "clad_conductivity_model"),
            std::format("unknown clad conductivity model '{}'; expected matpro or constant",
                        *model));
        return;
    }
    const bool constant = *model == "constant";
    if (expect_dataset(reporter, group, path, "clad_conductivity", constant,
                       "clad_conductivity_model = constant")) {
        fuel_rod.clad_conductivity_w_per_m_k =
            read_ruled_scalar(reporter, group, path, "clad_conductivity", unit_w_per_m_k,
                              positive_rule)
                .value_or(0.0);
    }
    fuel_rod.clad_model =
        constant ? th::CladConductivityModel::constant : th::CladConductivityModel::matpro;
}

// The gas gap members of a gap model `gas` (§6); each is rejected otherwise.
void read_gas_gap(Reporter& reporter, const H5::Group& group, const std::string& path, bool gas,
                  th::GasGap& gap) {
    if (expect_dataset(reporter, group, path, "gap_width", gas, "gap_model = gas")) {
        gap.gap_width_m =
            read_ruled_scalar(reporter, group, path, "gap_width", unit_metre, positive_rule)
                .value_or(0.0);
    }
    if (expect_dataset(reporter, group, path, "gap_gas_mole_fractions", gas, "gap_model = gas")) {
        read_gas_fractions(reporter, group, path, gap.mole_fraction);
    }
    if (expect_dataset(reporter, group, path, "fuel_emissivity", gas, "gap_model = gas")) {
        gap.fuel_emissivity = read_ruled_scalar(reporter, group, path, "fuel_emissivity",
                                                unit_dimensionless, half_open_unit_rule)
                                  .value_or(0.0);
    }
    if (expect_dataset(reporter, group, path, "clad_emissivity", gas, "gap_model = gas")) {
        gap.clad_emissivity = read_ruled_scalar(reporter, group, path, "clad_emissivity",
                                                unit_dimensionless, half_open_unit_rule)
                                  .value_or(0.0);
    }
}

// The gap model (§6): constant with the gap conductance, or gas with the gas gap members.
void read_gap_model(Reporter& reporter, const H5::Group& group, const std::string& path,
                    th::FuelRodDescription& fuel_rod) {
    const std::optional<std::string> model = read_string_scalar(reporter, group, path, "gap_model");
    if (!model) {
        return;
    }
    if (*model != "constant" && *model != "gas") {
        reporter.add(child_location(path, "gap_model"),
                     std::format("unknown gap model '{}'; expected constant or gas", *model));
        return;
    }
    const bool gas = *model == "gas";
    if (expect_dataset(reporter, group, path, "gap_conductance", !gas, "gap_model = constant")) {
        fuel_rod.gap_conductance_w_per_m2_k =
            read_ruled_scalar(reporter, group, path, "gap_conductance", unit_w_per_m2_k,
                              positive_rule)
                .value_or(0.0);
    }
    read_gas_gap(reporter, group, path, gas, fuel_rod.gas);
    fuel_rod.gap_model = gas ? th::GapModel::gas : th::GapModel::constant;
}

// The assembly type group `group` at `path` (§6), of index `type_index`, with the heated length of
// `layers` (m) when usable. Its diagnostics are reported; the type is usable only when none is.
AssemblyType read_assembly_type(Reporter& reporter, const H5::Group& group, const std::string& path,
                                std::size_t type_index, const std::optional<HeatedLayers>& layers) {
    check_members(reporter, group, path, assembly_type_members);
    AssemblyType type;
    read_counts(reporter, group, path, type);
    read_radii(reporter, group, path, type);
    read_grid(reporter, group, path, type_index, layers, type.grid_losses);
    type.inlet_loss_coefficient = read_ruled_scalar(reporter, group, path, "inlet_loss_coefficient",
                                                    unit_dimensionless, non_negative_rule)
                                      .value_or(0.0);
    type.outlet_loss_coefficient =
        read_ruled_scalar(reporter, group, path, "outlet_loss_coefficient", unit_dimensionless,
                          non_negative_rule)
            .value_or(0.0);
    read_fuel_model(reporter, group, path, type.fuel_rod);
    read_clad_model(reporter, group, path, type.fuel_rod);
    read_gap_model(reporter, group, path, type.fuel_rod);
    return type;
}

// The assembly type names (§6): the decimal indices 0 to T−1 and no other name. Returns T, or
// nullopt when a name is invalid or there is none (diagnosed).
std::optional<std::size_t> check_type_names(Reporter& reporter, const H5::Group& group,
                                            const std::string& path) {
    const std::string types_path = child_location(path, "assembly_types");
    const std::optional<H5::Group> types_group =
        open_group(reporter, group, path, "assembly_types");
    if (!types_group) {
        return std::nullopt;
    }
    std::vector<std::string> names;
    if (!guarded_read(reporter, types_path, [&] { names = member_names(*types_group); })) {
        return std::nullopt;
    }
    const std::size_t count = names.size();
    if (count == 0) {
        reporter.add(types_path, "no assembly type; at least one is required");
        return std::nullopt;
    }
    bool valid = true;
    for (const std::string& name : names) {
        std::size_t index = 0;
        const char* const end = name.data() + name.size();
        const auto [stop, error] = std::from_chars(name.data(), end, index);
        if (error != std::errc{} || stop != end || std::to_string(index) != name ||
            index >= count) {
            reporter.add(child_location(types_path, name),
                         std::format("not an assembly type index 0 to {}", count - 1));
            valid = false;
        }
    }
    return valid ? std::optional<std::size_t>{count} : std::nullopt;
}

// The heated layers (§6): 0 <= first <= last < nz, and the heated length (cm to m) from the
// bottom of the first heated layer.
std::optional<HeatedLayers> read_heated_layers(Reporter& reporter, const H5::Group& group,
                                               const std::string& path,
                                               const ReactorDescription& description) {
    const std::optional<std::int64_t> first =
        read_integer_scalar(reporter, group, path, "first_heated_layer");
    const std::optional<std::int64_t> last =
        read_integer_scalar(reporter, group, path, "last_heated_layer");
    if (!first || !last) {
        return std::nullopt;
    }
    const std::size_t nz = description.nz();
    if (*first < 0 || *first > *last || std::cmp_greater_equal(*last, nz)) {
        reporter.add(
            child_location(path, "last_heated_layer"),
            std::format("layers {} and {} are not 0 <= first <= last < {}", *first, *last, nz));
        return std::nullopt;
    }
    HeatedLayers layers{
        .first = static_cast<std::size_t>(*first),
        .last = static_cast<std::size_t>(*last),
        .z_bottom_m = 0.0,
        .z_top_m = 0.0,
    };
    double bottom_cm = 0.0;
    for (std::size_t k = 0; k < layers.first; ++k) {
        bottom_cm += description.width_z_cm[k];
    }
    layers.z_bottom_m = units::metres_from_centimetres(bottom_cm);
    layers.z_top_m = layers.z_bottom_m;
    for (std::size_t k = layers.first; k <= layers.last; ++k) {
        layers.z_top_m += units::metres_from_centimetres(description.width_z_cm[k]);
    }
    return layers;
}

// The bypass (§6): its fraction in [0, 1); its area and wetted perimeter are required exactly
// when f_b > 0 and rejected otherwise.
std::optional<Bypass> read_bypass(Reporter& reporter, const H5::Group& group,
                                  const std::string& path) {
    const std::optional<double> fraction = read_ruled_scalar(
        reporter, group, path, "bypass_fraction", unit_dimensionless, zero_to_one_open_rule);
    if (!fraction) {
        return std::nullopt;
    }
    const bool bypassed = *fraction > 0.0;
    std::optional<double> area;
    std::optional<double> perimeter;
    if (expect_dataset(reporter, group, path, "bypass_flow_area", bypassed,
                       "bypass_fraction > 0")) {
        area = read_ruled_scalar(reporter, group, path, "bypass_flow_area", unit_square_metre,
                                 positive_rule);
    }
    if (expect_dataset(reporter, group, path, "bypass_wetted_perimeter", bypassed,
                       "bypass_fraction > 0")) {
        perimeter = read_ruled_scalar(reporter, group, path, "bypass_wetted_perimeter", unit_metre,
                                      positive_rule);
    }
    return Bypass{
        .fraction = *fraction,
        .flow_area_m2 = area.value_or(0.0),
        .wetted_perimeter_m = perimeter.value_or(0.0),
    };
}

// The assembly types 0 to count−1 (§6), each read as its own group. A type whose group is unusable
// keeps its defaults, so there is always one entry per type; its diagnostics are reported.
std::vector<AssemblyType> read_assembly_types(Reporter& reporter, const H5::Group& group,
                                              const std::string& path, std::size_t count,
                                              const std::optional<HeatedLayers>& layers) {
    const std::string types_path = child_location(path, "assembly_types");
    std::vector<AssemblyType> types(count);
    const std::optional<H5::Group> types_group =
        open_group(reporter, group, path, "assembly_types");
    if (!types_group) {
        return types;
    }
    for (std::size_t t = 0; t < count; ++t) {
        const std::string name = std::to_string(t);
        const std::optional<H5::Group> type_group =
            open_group(reporter, *types_group, types_path, name);
        if (type_group) {
            types[t] = read_assembly_type(reporter, *type_group, child_location(types_path, name),
                                          t, layers);
        }
    }
    return types;
}

// The channel map (§6): [ny][nx] integers, each -1 or an assembly type index below `count`, with
// at least one channel. Returns the row-major values, nullopt when unusable (diagnosed).
std::optional<std::vector<std::int64_t>>
read_channel_map(Reporter& reporter, const H5::Group& group, const std::string& path,
                 const ReactorDescription& description, std::size_t count) {
    const std::size_t nx = description.nx();
    const std::size_t ny = description.ny();
    const std::string map_path = child_location(path, "channel_map");
    const std::optional<H5::DataSet> dataset = open_dataset(reporter, group, path, "channel_map");
    if (!dataset) {
        return std::nullopt;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (shape != std::vector<std::size_t>{ny, nx}) {
        reporter.add(map_path, std::format("shape {} is not [{}][{}]", join(shape), ny, nx));
        return std::nullopt;
    }
    if (dataset->getTypeClass() != H5T_INTEGER) {
        reporter.add(map_path, "not an integer dataset");
        return std::nullopt;
    }
    std::optional<std::vector<std::int64_t>> values;
    if (!guarded_read(reporter, map_path, [&] { values = read_integers(*dataset); })) {
        return std::nullopt;
    }
    if (!values) {
        reporter.add(map_path, "a value exceeds the signed 64-bit range");
        return std::nullopt;
    }
    bool any_channel = false;
    detail::EntryReporter entries(reporter, map_path);
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const std::int64_t value = (*values)[(j * nx) + i];
            any_channel = any_channel || value >= 0;
            if (value < -1 || std::cmp_greater_equal(value, count)) {
                entries.add([&] { return std::format("position ({}, {})", i, j); },
                            std::format("{} is not -1 or an assembly type index 0 to {}", value,
                                        count - 1));
            }
        }
    }
    entries.finish();
    if (!any_channel) {
        reporter.add(map_path, "no channel; at least one value is an assembly type index");
    }
    return values;
}

// The flow area A = p² − N_fr π R_co² − N_gt π R_gt² (TM §15.2) of an assembly type at the pitch
// `pitch_m`, in m².
double flow_area_m2(const AssemblyType& type, double pitch_m) {
    const double rod_radius = type.fuel_rod.clad_outer_radius_m;
    const double guide_radius = type.guide_tube_outer_radius_m;
    const double rods =
        static_cast<double>(type.fuel_rod_count) * std::numbers::pi * rod_radius * rod_radius;
    const double guides =
        static_cast<double>(type.guide_tube_count) * std::numbers::pi * guide_radius * guide_radius;
    return (pitch_m * pitch_m) - rods - guides;
}

void check_position(Reporter& reporter, detail::EntryReporter& map_entries,
                    const ReactorDescription& description, const std::string& types_path,
                    const std::vector<AssemblyType>& types,
                    const std::optional<HeatedLayers>& layers, std::size_t i, std::size_t j,
                    std::size_t type, std::vector<bool>& area_reported);

// The channel map checks (§6, §10 item 9): every channel position is checked, and every assembly
// type is used by some position.
void check_channel_map(Reporter& reporter, const ReactorDescription& description,
                       const std::string& path, const std::optional<HeatedLayers>& layers,
                       const std::vector<std::int64_t>& channel_map,
                       const std::vector<AssemblyType>& types) {
    const std::string map_path = child_location(path, "channel_map");
    const std::string types_path = child_location(path, "assembly_types");
    std::vector<bool> used(types.size(), false);
    std::vector<bool> area_reported(types.size(), false);
    detail::EntryReporter map_entries(reporter, map_path);
    for (std::size_t j = 0; j < description.ny(); ++j) {
        for (std::size_t i = 0; i < description.nx(); ++i) {
            const std::int64_t value = channel_map[(j * description.nx()) + i];
            if (value < 0 || static_cast<std::size_t>(value) >= types.size()) {
                continue; // no channel, or an invalid index (reported by read_channel_map)
            }
            const auto type = static_cast<std::size_t>(value);
            used[type] = true;
            check_position(reporter, map_entries, description, types_path, types, layers, i, j,
                           type, area_reported);
        }
    }
    map_entries.finish();
    for (std::size_t t = 0; t < types.size(); ++t) {
        if (!used[t]) {
            reporter.add(child_location(types_path, std::to_string(t)),
                         std::format("assembly type {}", t),
                         "no channel position uses the assembly type");
        }
    }
}

// The checks of the channel position (i, j) of assembly type `type`: a square node (every
// position) and, in each heated layer, a node not excluded from the map (when the layers are
// usable), both as entries of the channel map; a positive flow area, once per assembly type.
void check_position(Reporter& reporter, detail::EntryReporter& map_entries,
                    const ReactorDescription& description, const std::string& types_path,
                    const std::vector<AssemblyType>& types,
                    const std::optional<HeatedLayers>& layers, std::size_t i, std::size_t j,
                    std::size_t type, std::vector<bool>& area_reported) {
    const std::size_t nx = description.nx();
    const std::size_t ny = description.ny();
    const double width_x = description.width_x_cm[i];
    if (std::abs(width_x - description.width_y_cm[j]) > 1e-12 * width_x) {
        map_entries.add([&] { return std::format("position ({}, {})", i, j); },
                        "the channel node is not square");
    }
    if (layers) {
        for (std::size_t k = layers->first; k <= layers->last; ++k) {
            if (description.position_nodes[(((k * ny) + j) * nx) + i] < 0) {
                map_entries.add([&] { return std::format("position ({}, {}, {})", i, j, k); },
                                "a heated layer of the channel is excluded");
            }
        }
    }
    const double pitch_m = units::metres_from_centimetres(width_x);
    if (!area_reported[type] && flow_area_m2(types[type], pitch_m) <= 0.0) {
        area_reported[type] = true;
        reporter.add(child_location(types_path, std::to_string(type)),
                     std::format("assembly type {}", type),
                     std::format("the flow area at position ({}, {}) is not positive", i, j));
    }
}

} // namespace

std::optional<ThermalHydraulicDescription>
read_thermal_hydraulics(Reporter& reporter, const Document& reactor,
                        const GeometryUsability& geometry, const ReactorDescription& description,
                        bool feedback) {
    if (!reactor.root) {
        return std::nullopt;
    }
    const std::string path = child_location(reactor.root_path, "thermal_hydraulics");
    if (!reactor.root->nameExists("thermal_hydraulics")) {
        if (feedback) {
            reporter.add(path, "group is required with feedback = 1");
        }
        return std::nullopt;
    }
    const std::size_t before = reporter.count();
    const std::optional<H5::Group> group =
        open_group(reporter, *reactor.root, reactor.root_path, "thermal_hydraulics");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, path, thermal_hydraulics_members);

    // The checks that need the widths or the map are skipped when those are unusable (the geometry
    // is diagnosed at check 4); the others run regardless (§10 item 9).
    const std::optional<std::size_t> type_count = check_type_names(reporter, *group, path);
    std::optional<HeatedLayers> layers;
    if (geometry.widths) {
        layers = read_heated_layers(reporter, *group, path, description);
    }
    const std::optional<Bypass> bypass = read_bypass(reporter, *group, path);
    std::vector<AssemblyType> types;
    std::optional<std::vector<std::int64_t>> channel_map;
    if (type_count) {
        types = read_assembly_types(reporter, *group, path, *type_count, layers);
        if (geometry.widths && geometry.map) {
            channel_map = read_channel_map(reporter, *group, path, description, *type_count);
        }
    }
    if (channel_map) {
        check_channel_map(reporter, description, path, layers, *channel_map, types);
    }
    if (reporter.count() > before || !layers || !bypass || !channel_map) {
        return std::nullopt;
    }

    return ThermalHydraulicDescription{
        .channel_map = *channel_map,
        .first_heated_layer = layers->first,
        .last_heated_layer = layers->last,
        .bypass_fraction = bypass->fraction,
        .bypass_flow_area_m2 = bypass->flow_area_m2,
        .bypass_wetted_perimeter_m = bypass->wetted_perimeter_m,
        .assembly_types = std::move(types),
    };
}

} // namespace nts::problem_detail
