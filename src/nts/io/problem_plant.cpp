// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The plant document of the problem input (docs/contracts/problem_input.md §9a, §10 item 20): the
// components of the primary loop and their connections, read into a loop network and checked.

#include "nts/common/invariant.hpp"
#include "nts/io/hdf5_reading.hpp"
#include "nts/io/problem_reading.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace nts::problem_detail {

namespace {

using plant::Component;
using plant::ComponentData;
using plant::ComponentEnd;
using plant::Connection;
using plant::CurvePoint;
using plant::HomologousCurve;
using plant::LoopNetwork;

constexpr std::string_view unit_m3_per_s = "m^3 s^-1";
constexpr std::string_view unit_rad_per_s = "rad s^-1";
constexpr std::string_view unit_newton_metre = "N m";
constexpr std::string_view unit_kg_m2 = "kg m^2";
constexpr std::string_view unit_w_per_k = "W K^-1";
constexpr std::string_view unit_j_per_kg = "J kg^-1";
constexpr std::string_view unit_degree = "degree";
constexpr std::string_view unit_w_per_m2_k = "W m^-2 K^-1";

constexpr std::array<std::string_view, 10> pipe_members{"heat",
                                                        "walls",
                                                        "count",
                                                        "length",
                                                        "flow_area",
                                                        "loss_coefficient",
                                                        "inlet_elevation",
                                                        "outlet_elevation",
                                                        "cells",
                                                        "side_position"};
constexpr std::array<std::string_view, 6> plenum_members{
    "walls", "sectors", "count", "volume", "bottom_elevation", "top_elevation"};
constexpr std::array<std::string_view, 3> sector_members{"component", "direction", "mixing_width"};
constexpr std::array<std::string_view, 5> wall_members{"area", "thickness", "material", "layers",
                                                       "heat_transfer_coefficient"};
constexpr std::array<std::string_view, 14> steam_generator_members{"walls",
                                                                   "shell",
                                                                   "count",
                                                                   "tube_count",
                                                                   "tube_inner_diameter",
                                                                   "tube_length",
                                                                   "tube_cells",
                                                                   "inlet_plenum_volume",
                                                                   "outlet_plenum_volume",
                                                                   "loss_coefficient",
                                                                   "conductance",
                                                                   "nozzle_elevation",
                                                                   "tube_sheet_elevation",
                                                                   "tube_top_elevation"};
constexpr std::array<std::string_view, 5> shell_members{"walls", "volume", "full_load_water_volume",
                                                        "no_load_water_volume", "full_steam_flow"};
constexpr std::array<std::string_view, 2> steam_side_members{"feedwater", "valves"};
constexpr std::array<std::string_view, 4> feedwater_members{"steam_demand", "temperature",
                                                            "control_time", "largest_flow"};
constexpr std::array<std::string_view, 6> steam_valve_members{
    "at", "count", "capacity", "capacity_pressure", "shut_at", "open_at"};
constexpr std::array<std::string_view, 13> pump_members{
    "walls",      "count",        "elevation",       "volume",        "rated_head",
    "rated_flow", "rated_speed",  "rated_torque",    "rated_density", "inertia",
    "head_curve", "torque_curve", "drives_core_flow"};
constexpr std::array<std::string_view, 3> curve_members{"by_speed", "by_forward_flow",
                                                        "by_reversed_flow"};
constexpr std::array<std::string_view, 3> core_members{"walls", "inlet_loss_coefficient",
                                                       "inlet_flow_area"};
constexpr std::array<std::string_view, 2> pressure_boundary_members{"insurge_enthalpy", "pressure"};
constexpr std::array<std::string_view, 8> valve_members{"walls",     "count",
                                                        "elevation", "volume",
                                                        "flow_area", "loss_coefficient",
                                                        "opening",   "holds_temperature"};
constexpr std::array<std::string_view, 3> water_source_members{"count", "flow", "temperature"};
constexpr std::array<std::string_view, 7> heat_connection_members{
    "from", "to", "arrangement", "conductance", "reference_flow", "flow_exponent", "wall"};
constexpr std::array<std::string_view, 6> dividing_wall_members{"area",
                                                                "thickness",
                                                                "material",
                                                                "layers",
                                                                "heat_transfer_coefficient_from",
                                                                "heat_transfer_coefficient_to"};
constexpr std::array<std::string_view, 9> pressurizer_members{
    "water_temperature",    "volume",         "water_volume",
    "proportional_heaters", "backup_heaters", "spray",
    "relief_valves",        "safety_valves",  "relief_tank"};
constexpr std::array<std::string_view, 3> device_members{"capacity", "none_at", "full_at"};
constexpr std::array<std::string_view, 4> spray_members{"capacity", "none_at", "full_at", "from"};
constexpr std::array<std::string_view, 5> relief_tank_members{
    "volume", "water_volume", "temperature", "pressure", "rupture_pressure"};
constexpr std::array<std::string_view, 2> connection_members{"from", "to"};
constexpr std::array<std::string_view, 9> charging_members{
    "into",         "letdown_from",    "flow",
    "temperature",  "seal_flow",       "seal_temperature",
    "largest_flow", "largest_letdown", "auxiliary_spray_temperature"};

// The members of one component group, each read into a value of its type. An unusable member is
// diagnosed and gives a default, which no one uses since the problem is then rejected.
class ComponentReader {
public:
    ComponentReader(Reporter& reporter, const H5::Group& group, const std::string& path)
        : reporter_(reporter), group_(group), path_(path) {}

    [[nodiscard]] double number(const std::string& name, std::string_view units,
                                const FloatRule& rule) const {
        return read_ruled_scalar(reporter_, group_, path_, name, units, rule).value_or(0.0);
    }

    // An integer of at least `least`.
    [[nodiscard]] std::size_t integer(const std::string& name, std::int64_t least) const {
        const std::optional<std::int64_t> value =
            read_integer_scalar(reporter_, group_, path_, name);
        if (value && *value < least) {
            reporter_.add(child_location(path_, name),
                          std::format("value {} is not at least {}", *value, least));
            return static_cast<std::size_t>(least);
        }
        return static_cast<std::size_t>(value.value_or(least));
    }

    // The number of identical components in parallel, 1 when absent.
    [[nodiscard]] std::size_t parallel_count() const {
        return group_.nameExists("count") ? integer("count", 1) : 1;
    }

    [[nodiscard]] std::optional<double>
    optional_number(const std::string& name, std::string_view units, const FloatRule& rule) const {
        if (!group_.nameExists(name)) {
            return std::nullopt;
        }
        return number(name, units, rule);
    }

    [[nodiscard]] bool flag(const std::string& name, bool unset) const {
        bool value = unset;
        read_flag(reporter_, group_, path_, name, value);
        return value;
    }

    [[nodiscard]] HomologousCurve curve(const std::string& name) const;

    // The walls of the component, none without the group.
    [[nodiscard]] std::vector<th::MetalWall> walls() const;

    [[nodiscard]] std::optional<plant::Sectors> sectors() const;

private:
    // The branch `name` of the curve `group` at `path`: points with the first argument `first`, the
    // last `last` and rising arguments between.
    [[nodiscard]] std::vector<CurvePoint> branch(const H5::Group& group, const std::string& path,
                                                 const std::string& name, double first,
                                                 double last) const;

    Reporter& reporter_;
    const H5::Group& group_;
    const std::string& path_;
};

std::vector<CurvePoint> ComponentReader::branch(const H5::Group& group, const std::string& path,
                                                const std::string& name, double first,
                                                double last) const {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset = open_dataset(reporter_, group, path, name);
    if (!dataset) {
        return {};
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (shape.size() != 2 || shape[0] < 2 || shape[1] != 2) {
        reporter_.add(location, std::format("shape {} is not [n, 2] with n >= 2", join(shape)));
        return {};
    }
    if (!is_float64(*dataset)) {
        reporter_.add(location, "not a float64 dataset");
        return {};
    }
    std::vector<double> values;
    if (!check_units(reporter_, *dataset, location, unit_dimensionless) ||
        !guarded_read(reporter_, location, [&] { values = read_doubles(*dataset); })) {
        return {};
    }
    if (!std::ranges::all_of(values, is_finite_value)) {
        reporter_.add(location, "a value is not finite");
        return {};
    }
    std::vector<CurvePoint> points(shape[0]);
    for (std::size_t n = 0; n < points.size(); ++n) {
        points[n] = {values[2 * n], values[(2 * n) + 1]};
    }
    const auto argument = [](const CurvePoint& point) { return point[0]; };
    if (points.front()[0] != first || points.back()[0] != last ||
        std::ranges::adjacent_find(points, std::ranges::greater_equal{}, argument) !=
            points.end()) {
        reporter_.add(location,
                      std::format("the arguments do not rise from {} to {}", first, last));
        return {};
    }
    return points;
}

// The three branches, which meet where one ends and the next begins; 1 at the rated point.
HomologousCurve ComponentReader::curve(const std::string& name) const {
    const std::string path = child_location(path_, name);
    const std::optional<H5::Group> group = open_group(reporter_, group_, path_, name);
    if (!group) {
        return {};
    }
    check_members(reporter_, *group, path, curve_members);
    HomologousCurve curve{.by_speed = branch(*group, path, "by_speed", -1.0, 1.0),
                          .by_forward_flow = branch(*group, path, "by_forward_flow", 0.0, 1.0),
                          .by_reversed_flow = branch(*group, path, "by_reversed_flow", -1.0, 0.0)};
    if (curve.by_speed.empty() || curve.by_forward_flow.empty() || curve.by_reversed_flow.empty()) {
        return curve;
    }
    const double rated = curve.by_speed.back()[1];
    if (rated != 1.0) {
        reporter_.add(child_location(path, "by_speed"),
                      std::format("the value at the rated point, argument 1, is {}, not 1", rated));
    } else if (curve.by_forward_flow.back()[1] != rated) {
        reporter_.add(child_location(path, "by_forward_flow"),
                      std::format("the value at argument 1 is {}, that of by_speed is {}",
                                  curve.by_forward_flow.back()[1], rated));
    }
    if (curve.by_reversed_flow.front()[1] != curve.by_speed.front()[1]) {
        reporter_.add(child_location(path, "by_reversed_flow"),
                      std::format("the value at argument -1 is {}, that of by_speed is {}",
                                  curve.by_reversed_flow.front()[1], curve.by_speed.front()[1]));
    }
    return curve;
}

std::string_view material_name(th::WallMaterial material) {
    return material == th::WallMaterial::inconel ? "inconel" : "stainless_steel";
}

std::string_view arrangement_name(bool counterflow) {
    return counterflow ? "counterflow" : "parallel";
}

// The wall of `group` at `path`, whose heat transfer coefficient has the name `coefficient`.
th::MetalWall read_wall(Reporter& reporter, const H5::Group& group, const std::string& path,
                        const std::string& coefficient) {
    const ComponentReader read(reporter, group, path);
    th::MetalWall wall{.area_m2 = read.number("area", unit_square_metre, positive_rule),
                       .thickness_m = read.number("thickness", unit_metre, positive_rule),
                       .material = th::WallMaterial::stainless_steel,
                       .layers = read.integer("layers", 1),
                       .heat_transfer_coefficient_w_per_m2_k =
                           read.number(coefficient, unit_w_per_m2_k, positive_rule)};
    if (!group.nameExists("material")) {
        reporter.add(child_location(path, "material"), "dataset is missing");
    }
    read_named_choice(reporter, group, path, "material",
                      std::array{th::WallMaterial::stainless_steel, th::WallMaterial::inconel},
                      material_name, "stainless_steel or inconel", wall.material);
    return wall;
}

// The wall between the two waters of the heat connection `connection` at `path`.
std::optional<th::DividingWall> read_dividing_wall(Reporter& reporter, const H5::Group& connection,
                                                   const std::string& path) {
    const std::string location = child_location(path, "wall");
    const std::optional<H5::Group> group = open_group(reporter, connection, path, "wall");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, location, dividing_wall_members);
    return th::DividingWall{
        .metal = read_wall(reporter, *group, location, "heat_transfer_coefficient_from"),
        .far_heat_transfer_coefficient_w_per_m2_k =
            ComponentReader(reporter, *group, location)
                .number("heat_transfer_coefficient_to", unit_w_per_m2_k, positive_rule)};
}

std::vector<th::MetalWall> ComponentReader::walls() const {
    if (!group_.nameExists("walls")) {
        return {};
    }
    const std::string path = child_location(path_, "walls");
    const std::optional<H5::Group> group = open_group(reporter_, group_, path_, "walls");
    std::vector<std::string> names;
    if (!group || !guarded_read(reporter_, path, [&] { names = member_names(*group); })) {
        return {};
    }
    std::vector<th::MetalWall> walls;
    for (const std::string& name : names) {
        const std::string location = child_location(path, name);
        if (detail::is_external_link(*group, name)) {
            reporter_.add(location, std::string(external_link_message));
            continue;
        }
        const std::optional<H5::Group> own = open_group(reporter_, *group, path, name);
        if (!own) {
            continue;
        }
        check_members(reporter_, *own, location, wall_members);
        walls.push_back(read_wall(reporter_, *own, location, "heat_transfer_coefficient"));
    }
    return walls;
}

std::optional<plant::Sectors> ComponentReader::sectors() const {
    if (!group_.nameExists("sectors")) {
        return std::nullopt;
    }
    const std::string path = child_location(path_, "sectors");
    const std::optional<H5::Group> group = open_group(reporter_, group_, path_, "sectors");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter_, *group, path, sector_members);
    const ComponentReader read(reporter_, *group, path);
    plant::Sectors sectors;
    sectors.mixing_width = read.number("mixing_width", unit_dimensionless, positive_rule);
    std::optional<std::vector<std::string>> names =
        read_text_list(reporter_, *group, path, "component");
    const std::string direction = child_location(path, "direction");
    const std::optional<H5::DataSet> dataset = open_dataset(reporter_, *group, path, "direction");
    if (names && names->empty()) {
        reporter_.add(child_location(path, "component"), "names no component");
    }
    if (!names || names->empty() || !dataset) {
        return std::nullopt;
    }
    if (const std::vector<std::size_t> shape = dimensions(*dataset);
        shape != std::vector<std::size_t>{names->size()}) {
        reporter_.add(direction, std::format("shape {} is not [{}], one per component", join(shape),
                                             names->size()));
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter_.add(direction, "not a float64 dataset");
        return std::nullopt;
    }
    if (!check_units(reporter_, *dataset, direction, unit_degree) ||
        !guarded_read(reporter_, direction,
                      [&] { sectors.direction_degree = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    if (!std::ranges::all_of(sectors.direction_degree, is_finite_value)) {
        reporter_.add(direction, "a value is not finite");
        return std::nullopt;
    }
    sectors.component = std::move(*names);
    return sectors;
}

ComponentData read_pipe(const ComponentReader& read) {
    return plant::Pipe{
        .length_m = read.number("length", unit_metre, positive_rule),
        .flow_area_m2 = read.number("flow_area", unit_square_metre, positive_rule),
        .loss_coefficient = read.number("loss_coefficient", unit_dimensionless, non_negative_rule),
        .heat_w = read.optional_number("heat", unit_watt, non_negative_rule).value_or(0.0),
        .inlet_elevation_m = read.number("inlet_elevation", unit_metre, finite_rule),
        .outlet_elevation_m = read.number("outlet_elevation", unit_metre, finite_rule),
        .cells = read.integer("cells", 1),
        .side_position =
            read.optional_number("side_position", unit_dimensionless, zero_to_one_closed_rule)};
}

plant::Valve read_valve(const ComponentReader& read) {
    return plant::Valve{
        .elevation_m = read.number("elevation", unit_metre, finite_rule),
        .volume_m3 = read.number("volume", unit_cubic_metre, positive_rule),
        .flow_area_m2 = read.number("flow_area", unit_square_metre, positive_rule),
        .loss_coefficient = read.number("loss_coefficient", unit_dimensionless, positive_rule),
        .opening = read.optional_number("opening", unit_dimensionless, zero_to_one_closed_rule)
                       .value_or(1.0),
        .holds_temperature = read.flag("holds_temperature", false)};
}

ComponentData read_plenum(const ComponentReader& read) {
    return plant::Plenum{.volume_m3 = read.number("volume", unit_cubic_metre, positive_rule),
                         .bottom_elevation_m =
                             read.number("bottom_elevation", unit_metre, finite_rule),
                         .top_elevation_m = read.number("top_elevation", unit_metre, finite_rule),
                         .sectors = read.sectors()};
}

// The loss at the core's inlet comes with the area it is on.
ComponentData read_core(Reporter& reporter, const H5::Group& group, const std::string& path,
                        const ComponentReader& read, std::optional<double> heated_length_m) {
    plant::Core core{.outlet_elevation_m = heated_length_m};
    const bool loss = group.nameExists("inlet_loss_coefficient");
    if (loss != group.nameExists("inlet_flow_area")) {
        reporter.add(path, "inlet_loss_coefficient and inlet_flow_area are given together");
    } else if (loss) {
        core.inlet_loss_coefficient =
            read.number("inlet_loss_coefficient", unit_dimensionless, non_negative_rule);
        core.inlet_flow_area_m2 = read.number("inlet_flow_area", unit_square_metre, positive_rule);
    }
    return core;
}

std::optional<plant::Shell> read_shell(Reporter& reporter, const H5::Group& generator,
                                       const std::string& path) {
    if (!generator.nameExists("shell")) {
        return std::nullopt;
    }
    const std::string location = child_location(path, "shell");
    const std::optional<H5::Group> group = open_group(reporter, generator, path, "shell");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, location, shell_members);
    const ComponentReader read(reporter, *group, location);
    return plant::Shell{.volume_m3 = read.number("volume", unit_cubic_metre, positive_rule),
                        .full_load_water_volume_m3 =
                            read.number("full_load_water_volume", unit_cubic_metre, positive_rule),
                        .no_load_water_volume_m3 =
                            read.number("no_load_water_volume", unit_cubic_metre, positive_rule),
                        .full_steam_flow_kg_per_s =
                            read.number("full_steam_flow", unit_kg_per_s, positive_rule),
                        .walls = read.walls()};
}

ComponentData read_steam_generator(Reporter& reporter, const H5::Group& group,
                                   const std::string& path, const ComponentReader& read) {
    plant::SteamGenerator generator{
        .tube_count = read.integer("tube_count", 1),
        .tube_inner_diameter_m = read.number("tube_inner_diameter", unit_metre, positive_rule),
        .tube_length_m = read.number("tube_length", unit_metre, positive_rule),
        .tube_cells = read.integer("tube_cells", 2),
        .inlet_plenum_volume_m3 =
            read.number("inlet_plenum_volume", unit_cubic_metre, positive_rule),
        .outlet_plenum_volume_m3 =
            read.number("outlet_plenum_volume", unit_cubic_metre, positive_rule),
        .loss_coefficient = read.number("loss_coefficient", unit_dimensionless, non_negative_rule),
        .conductance_w_per_k = read.number("conductance", unit_w_per_k, positive_rule),
        .nozzle_elevation_m = read.number("nozzle_elevation", unit_metre, finite_rule),
        .tube_sheet_elevation_m = read.number("tube_sheet_elevation", unit_metre, finite_rule),
        .tube_top_elevation_m = read.number("tube_top_elevation", unit_metre, finite_rule),
        .shell = read_shell(reporter, group, path)};
    if (generator.tube_cells % 2 != 0) {
        reporter.add(child_location(path, "tube_cells"),
                     std::format("value {} is not even", generator.tube_cells));
    }
    return generator;
}

plant::Pump read_pump(const ComponentReader& read) {
    return plant::Pump{
        .elevation_m = read.number("elevation", unit_metre, finite_rule),
        .volume_m3 = read.number("volume", unit_cubic_metre, positive_rule),
        .rated_head_m = read.number("rated_head", unit_metre, positive_rule),
        .rated_flow_m3_per_s = read.number("rated_flow", unit_m3_per_s, positive_rule),
        .rated_speed_rad_per_s = read.number("rated_speed", unit_rad_per_s, positive_rule),
        .rated_torque_n_m = read.number("rated_torque", unit_newton_metre, positive_rule),
        .rated_density_kg_per_m3 = read.number("rated_density", unit_kg_per_m3, positive_rule),
        .inertia_kg_m2 = read.number("inertia", unit_kg_m2, positive_rule),
        .head = read.curve("head_curve"),
        .torque = read.curve("torque_curve"),
        .drives_core_flow = read.flag("drives_core_flow", true)};
}

// The device `name` of the pressurizer `group` at `path` with its capacity in `units`; `unset`
// without the group.
plant::PressureRamp read_device(Reporter& reporter, const H5::Group& group, const std::string& path,
                                const std::string& name, std::string_view units,
                                std::span<const std::string_view> members,
                                const plant::PressureRamp& unset) {
    if (!group.nameExists(name)) {
        return unset;
    }
    const std::string location = child_location(path, name);
    const std::optional<H5::Group> own = open_group(reporter, group, path, name);
    if (!own) {
        return unset;
    }
    check_members(reporter, *own, location, members);
    const ComponentReader read(reporter, *own, location);
    return plant::PressureRamp{.capacity = read.number("capacity", units, positive_rule),
                               .none_at_pa = read.number("none_at", unit_pascal, positive_rule),
                               .full_at_pa = read.number("full_at", unit_pascal, positive_rule)};
}

// The spray's `from`: at least one name.
std::vector<std::string> read_spray_legs(Reporter& reporter, const H5::Group& group,
                                         const std::string& path) {
    if (!group.nameExists("spray")) {
        return {};
    }
    const std::string location = child_location(path, "spray");
    Reporter silent(""); // read_device has diagnosed the group itself
    const std::optional<H5::Group> spray = open_group(silent, group, path, "spray");
    if (!spray) {
        return {};
    }
    std::optional<std::vector<std::string>> names =
        read_text_list(reporter, *spray, location, "from");
    if (names && names->empty()) {
        reporter.add(child_location(location, "from"), "names no pipe");
    }
    return std::move(names).value_or(std::vector<std::string>{});
}

std::optional<plant::ReliefTank> read_relief_tank(Reporter& reporter, const H5::Group& group,
                                                  const std::string& path) {
    if (!group.nameExists("relief_tank")) {
        return std::nullopt;
    }
    const std::string location = child_location(path, "relief_tank");
    const std::optional<H5::Group> own = open_group(reporter, group, path, "relief_tank");
    if (!own) {
        return std::nullopt;
    }
    check_members(reporter, *own, location, relief_tank_members);
    const ComponentReader read(reporter, *own, location);
    return plant::ReliefTank{
        .volume_m3 = read.number("volume", unit_cubic_metre, positive_rule),
        .water_volume_m3 = read.number("water_volume", unit_cubic_metre, positive_rule),
        .temperature_k = read.number("temperature", unit_kelvin, positive_rule),
        .pressure_pa = read.number("pressure", unit_pascal, positive_rule),
        .rupture_pressure_pa = read.number("rupture_pressure", unit_pascal, positive_rule)};
}

ComponentData read_pressurizer(Reporter& reporter, const H5::Group& group, const std::string& path,
                               const ComponentReader& read) {
    plant::Pressurizer vessel;
    vessel.volume_m3 = read.number("volume", unit_cubic_metre, positive_rule);
    vessel.water_volume_m3 = read.number("water_volume", unit_cubic_metre, positive_rule);
    if (group.nameExists("water_temperature")) {
        vessel.water_temperature_k = read.number("water_temperature", unit_kelvin, positive_rule);
    }
    const auto device = [&](const char* name, std::string_view units, plant::PressureRamp& ramp,
                            std::span<const std::string_view> members) {
        ramp = read_device(reporter, group, path, name, units, members, ramp);
    };
    device("proportional_heaters", unit_watt, vessel.proportional_heaters, device_members);
    device("backup_heaters", unit_watt, vessel.backup_heaters, device_members);
    device("spray", unit_kg_per_s, vessel.spray, spray_members);
    vessel.spray_from = read_spray_legs(reporter, group, path);
    device("relief_valves", unit_kg_per_s, vessel.relief_valves, device_members);
    device("safety_valves", unit_kg_per_s, vessel.safety_valves, device_members);
    vessel.relief_tank = read_relief_tank(reporter, group, path);
    return vessel;
}

// The component `name` at `path`, or nullopt when its kind is unknown (diagnosed).
std::optional<Component> read_component(Reporter& reporter, const H5::Group& group,
                                        const std::string& path, const std::string& name,
                                        std::optional<double> heated_length_m,
                                        std::optional<bool> has_bypass) {
    const std::optional<std::string> kind =
        detail::read_string_attribute(reporter, group, path, "kind");
    if (!kind) {
        return std::nullopt;
    }
    const ComponentReader read(reporter, group, path);
    if (*kind == "pipe") {
        check_members(reporter, group, path, pipe_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = read_pipe(read),
                         .walls = read.walls()};
    }
    if (*kind == "plenum") {
        check_members(reporter, group, path, plenum_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = read_plenum(read),
                         .walls = read.walls()};
    }
    if (*kind == "steam_generator") {
        check_members(reporter, group, path, steam_generator_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = read_steam_generator(reporter, group, path, read),
                         .walls = read.walls()};
    }
    if (*kind == "pump") {
        check_members(reporter, group, path, pump_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = read_pump(read),
                         .walls = read.walls()};
    }
    if (*kind == "core") {
        check_members(reporter, group, path, core_members);
        if (group.nameExists("walls") && !has_bypass.value_or(true)) {
            reporter.add(child_location(path, "walls"),
                         "the walls of the core touch the water of the bypass, and it has none");
        }
        return Component{.name = name,
                         .count = 1,
                         .data = read_core(reporter, group, path, read, heated_length_m),
                         .walls = read.walls()};
    }
    if (*kind == "pressure_boundary") {
        check_members(reporter, group, path, pressure_boundary_members);
        return Component{
            .name = name,
            .count = 1,
            .data = plant::PressureBoundary{
                .insurge_enthalpy_j_per_kg =
                    read.number("insurge_enthalpy", unit_j_per_kg, positive_rule),
                .pressure_pa = read.optional_number("pressure", unit_pascal, positive_rule)}};
    }
    if (*kind == "pressurizer") {
        check_members(reporter, group, path, pressurizer_members);
        return Component{
            .name = name, .count = 1, .data = read_pressurizer(reporter, group, path, read)};
    }
    if (*kind == "valve") {
        check_members(reporter, group, path, valve_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = read_valve(read),
                         .walls = read.walls()};
    }
    if (*kind == "water_source") { // its temperature: read_source_temperatures
        check_members(reporter, group, path, water_source_members);
        return Component{.name = name,
                         .count = read.parallel_count(),
                         .data = plant::WaterSource{
                             .flow_kg_per_s = read.number("flow", unit_kg_per_s, positive_rule)}};
    }
    reporter.add(path + "@kind", std::format("unknown component kind '{}'; expected pipe, plenum, "
                                             "steam_generator, pump, core, pressure_boundary, "
                                             "pressurizer, valve or water_source",
                                             *kind));
    return std::nullopt;
}

// The components of the document, or nullopt when the kind of one is unknown, so that its ends are
// not known either (diagnosed).
std::optional<std::vector<Component>> read_components(Reporter& reporter, const H5::Group& root,
                                                      const std::string& root_path,
                                                      std::optional<double> heated_length_m,
                                                      std::optional<bool> has_bypass) {
    const std::string path = child_location(root_path, "components");
    const std::optional<H5::Group> group = open_group(reporter, root, root_path, "components");
    std::vector<std::string> names;
    if (!group || !guarded_read(reporter, path, [&] { names = member_names(*group); })) {
        return std::nullopt;
    }
    std::vector<Component> components;
    bool all_known = true;
    for (const std::string& name : names) {
        const std::string location = child_location(path, name);
        std::optional<Component> component;
        if (detail::is_external_link(*group, name)) {
            reporter.add(location, std::string(external_link_message));
        } else if (name.contains('.')) {
            reporter.add(location, "a component name holds no '.'");
        } else if (const std::optional<H5::Group> member =
                       open_group(reporter, *group, path, name)) {
            component =
                read_component(reporter, *member, location, name, heated_length_m, has_bypass);
        }
        if (component) {
            components.push_back(std::move(*component));
        } else {
            all_known = false;
        }
    }
    return all_known ? std::optional(std::move(components)) : std::nullopt;
}

std::string connection_entry(std::size_t connection) {
    return std::format("index {}", connection);
}

// The ends that `texts`, the dataset at `location`, names; those that name none are diagnosed.
std::vector<ComponentEnd> resolve_ends(Reporter& reporter, const std::string& location,
                                       const std::vector<std::string>& texts,
                                       const std::vector<Component>& components) {
    std::vector<ComponentEnd> ends;
    detail::EntryReporter entries(reporter, location);
    for (std::size_t n = 0; n < texts.size(); ++n) {
        const std::expected<ComponentEnd, std::string> end = plant::find_end(components, texts[n]);
        if (end) {
            ends.push_back(*end);
        } else {
            entries.add([n] { return connection_entry(n); }, end.error());
        }
    }
    entries.finish();
    return ends;
}

// The connections of the document, those of `components`. Unusable ones are diagnosed; without
// `components` only the lists themselves are checked.
std::vector<Connection> read_connections(Reporter& reporter, const H5::Group& root,
                                         const std::string& root_path,
                                         const std::optional<std::vector<Component>>& components) {
    const std::string path = child_location(root_path, "connections");
    const std::optional<H5::Group> group = open_group(reporter, root, root_path, "connections");
    if (!group) {
        return {};
    }
    check_members(reporter, *group, path, connection_members);
    const std::optional<std::vector<std::string>> from =
        read_text_list(reporter, *group, path, "from");
    const std::optional<std::vector<std::string>> to = read_text_list(reporter, *group, path, "to");
    if (!from || !to) {
        return {};
    }
    if (from->size() != to->size()) {
        reporter.add(
            child_location(path, "to"),
            std::format("{} entries do not match the {} of from", to->size(), from->size()));
        return {};
    }
    if (!components) {
        return {};
    }
    const std::vector<ComponentEnd> starts =
        resolve_ends(reporter, child_location(path, "from"), *from, *components);
    const std::vector<ComponentEnd> stops =
        resolve_ends(reporter, child_location(path, "to"), *to, *components);
    if (starts.size() != from->size() || stops.size() != to->size()) {
        return {};
    }
    std::vector<Connection> connections;
    connections.reserve(starts.size());
    for (std::size_t n = 0; n < starts.size(); ++n) {
        connections.push_back(Connection{.from = starts[n], .to = stops[n]});
    }
    return connections;
}

// The pipe of `components` that the dataset `end` of the heat connection at `path` names; 0 when it
// names none (diagnosed) or the components are unusable.
std::size_t read_pipe_of(Reporter& reporter, const H5::Group& group, const std::string& path,
                         const std::string& end,
                         const std::optional<std::vector<Component>>& components) {
    const std::string text = read_text(reporter, group, path, end).value_or("");
    if (text.empty() || !components) {
        return 0;
    }
    const auto found = std::ranges::find(*components, text, &Component::name);
    if (found == components->end() || !std::holds_alternative<plant::Pipe>(found->data)) {
        reporter.add(child_location(path, end), std::format("{} is not a pipe of the plant", text));
        return 0;
    }
    return static_cast<std::size_t>(found - components->begin());
}

plant::HeatConnection
read_heat_connection(Reporter& reporter, const H5::Group& group, const std::string& path,
                     const std::string& name,
                     const std::optional<std::vector<Component>>& components) {
    check_members(reporter, group, path, heat_connection_members);
    const ComponentReader read(reporter, group, path);
    plant::HeatConnection connection{.name = name,
                                     .from =
                                         read_pipe_of(reporter, group, path, "from", components),
                                     .to = read_pipe_of(reporter, group, path, "to", components)};
    if (!group.nameExists("arrangement")) {
        reporter.add(child_location(path, "arrangement"), "dataset is missing");
    }
    read_named_choice(reporter, group, path, "arrangement", std::array{true, false},
                      arrangement_name, "counterflow or parallel", connection.counterflow);
    const bool wall = group.nameExists("wall");
    if (wall == group.nameExists("conductance")) {
        reporter.add(path, "has either a conductance or a wall");
    } else if (wall) {
        connection.wall = read_dividing_wall(reporter, group, path);
    } else {
        connection.conductance_w_per_k = read.number("conductance", unit_w_per_k, positive_rule);
    }
    const bool law = group.nameExists("reference_flow");
    if (law != group.nameExists("flow_exponent") || (law && wall)) {
        reporter.add(path, "reference_flow and flow_exponent are given together, and only beside a "
                           "conductance");
    } else if (law) {
        connection.law = plant::ConductanceLaw{
            .reference_flow_kg_per_s = read.number("reference_flow", unit_kg_per_s, positive_rule),
            .exponent = read.number("flow_exponent", unit_dimensionless, positive_rule)};
    }
    return connection;
}

// The heat connections of the document (§9a), between pipes of `components`. Unusable ones are
// diagnosed.
std::vector<plant::HeatConnection>
read_heat_connections(Reporter& reporter, const H5::Group& root, const std::string& root_path,
                      const std::optional<std::vector<Component>>& components) {
    if (!root.nameExists("heat_connections")) {
        return {};
    }
    const std::string path = child_location(root_path, "heat_connections");
    const std::optional<H5::Group> group =
        open_group(reporter, root, root_path, "heat_connections");
    std::vector<std::string> names;
    if (!group || !guarded_read(reporter, path, [&] { names = member_names(*group); })) {
        return {};
    }
    std::vector<plant::HeatConnection> connections;
    for (const std::string& name : names) {
        const std::string location = child_location(path, name);
        if (detail::is_external_link(*group, name)) {
            reporter.add(location, std::string(external_link_message));
            continue;
        }
        if (const std::optional<H5::Group> own = open_group(reporter, *group, path, name)) {
            connections.push_back(read_heat_connection(reporter, *own, location, name, components));
        }
    }
    return connections;
}

// A temperature that water to be fed to a steam generator may have.
bool is_feedwater_temperature(double value) {
    return std::isfinite(value) && value >= plant::coldest_steam_k &&
           value <= plant::hottest_steam_k;
}
constexpr FloatRule feedwater_temperature_rule{.text = "in [273.16, 638]",
                                               .holds = is_feedwater_temperature};

// The values `name` of the feedwater, one per steam demand or any number without `length`.
std::vector<double> read_feedwater_series(Reporter& reporter, const H5::Group& group,
                                          const std::string& path, const std::string& name,
                                          std::string_view units, const FloatRule& rule,
                                          std::optional<std::size_t> length) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return {};
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (shape.size() != 1 || shape[0] == 0 || (length && shape[0] != *length)) {
        reporter.add(location, length
                                   ? std::format("shape {} is not [{}], one per steam_demand",
                                                 join(shape), *length)
                                   : std::format("shape {} is not [n] with n >= 1", join(shape)));
        return {};
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return {};
    }
    std::vector<double> values;
    if (!check_units(reporter, *dataset, location, units) ||
        !guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return {};
    }
    detail::EntryReporter entries(reporter, location);
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (!rule.holds(values[i])) {
            entries.add([i] { return std::format("index {}", i); },
                        std::format("value {} is not {}", values[i], rule.text));
        }
    }
    entries.finish();
    return values;
}

plant::Feedwater read_feedwater(Reporter& reporter, const H5::Group& steam_side,
                                const std::string& side_path) {
    const std::string path = child_location(side_path, "feedwater");
    const std::optional<H5::Group> group = open_group(reporter, steam_side, side_path, "feedwater");
    if (!group) {
        return {};
    }
    check_members(reporter, *group, path, feedwater_members);
    const ComponentReader read(reporter, *group, path);
    plant::Feedwater feedwater{.temperature_k = {},
                               .control_time_s = read.number("control_time", "s", positive_rule),
                               .largest_flow =
                                   read.number("largest_flow", unit_dimensionless, positive_rule)};
    const std::vector<double> demand = read_feedwater_series(
        reporter, *group, path, "steam_demand", unit_dimensionless, non_negative_rule, {});
    if (demand.empty()) {
        return feedwater;
    }
    if (std::ranges::adjacent_find(demand, std::ranges::greater_equal{}) != demand.end()) {
        reporter.add(child_location(path, "steam_demand"), "the values do not rise");
    }
    const std::vector<double> temperature =
        read_feedwater_series(reporter, *group, path, "temperature", unit_kelvin,
                              feedwater_temperature_rule, demand.size());
    for (std::size_t i = 0; i < temperature.size(); ++i) {
        feedwater.temperature_k.push_back({demand[i], temperature[i]});
    }
    return feedwater;
}

plant::SteamValve read_steam_valve(Reporter& reporter, const H5::Group& group,
                                   const std::string& path, const std::string& name,
                                   const std::optional<std::vector<Component>>& components) {
    check_members(reporter, group, path, steam_valve_members);
    const ComponentReader read(reporter, group, path);
    plant::SteamValve valve{
        .name = name,
        .at = {},
        .count = read.parallel_count(),
        .capacity_kg_per_s = read.number("capacity", unit_kg_per_s, positive_rule),
        .capacity_pressure_pa = read.number("capacity_pressure", unit_pascal, positive_rule),
        .shut_at_pa = read.number("shut_at", unit_pascal, positive_rule),
        .open_at_pa = read.number("open_at", unit_pascal, positive_rule)};
    if (valve.shut_at_pa > 0.0 && valve.open_at_pa > 0.0 && valve.open_at_pa <= valve.shut_at_pa) {
        reporter.add(
            child_location(path, "open_at"),
            std::format("{} Pa is not above shut_at {} Pa", valve.open_at_pa, valve.shut_at_pa));
    }
    if (!group.nameExists("at")) {
        return valve;
    }
    const std::string location = child_location(path, "at");
    const std::optional<std::vector<std::string>> names =
        read_text_list(reporter, group, path, "at");
    if (!names || !components) {
        return valve;
    }
    if (names->empty()) {
        reporter.add(location, "names no steam generator");
    }
    for (const std::string& text : *names) {
        const auto found = std::ranges::find(*components, text, &Component::name);
        const auto index = static_cast<std::size_t>(found - components->begin());
        if (found == components->end() ||
            !std::holds_alternative<plant::SteamGenerator>(found->data)) {
            reporter.add(location, std::format("{} is not a steam generator of the plant", text));
        } else if (std::ranges::contains(valve.at, index)) {
            reporter.add(location, std::format("{} is named twice", text));
        } else {
            valve.at.push_back(index);
        }
    }
    return valve;
}

// What the steam generators with shells have together (§9a). Unusable parts are diagnosed.
std::optional<plant::SteamSideData>
read_steam_side(Reporter& reporter, const H5::Group& root, const std::string& root_path,
                const std::optional<std::vector<Component>>& components) {
    if (!root.nameExists("steam_side")) {
        return std::nullopt;
    }
    const std::string path = child_location(root_path, "steam_side");
    const std::optional<H5::Group> group = open_group(reporter, root, root_path, "steam_side");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, path, steam_side_members);
    plant::SteamSideData data{.feedwater = read_feedwater(reporter, *group, path), .valves = {}};
    if (!group->nameExists("valves")) {
        return data;
    }
    const std::string valves_path = child_location(path, "valves");
    const std::optional<H5::Group> valves = open_group(reporter, *group, path, "valves");
    std::vector<std::string> names;
    if (!valves || !guarded_read(reporter, valves_path, [&] { names = member_names(*valves); })) {
        return data;
    }
    for (const std::string& name : names) {
        const std::string location = child_location(valves_path, name);
        if (detail::is_external_link(*valves, name)) {
            reporter.add(location, std::string(external_link_message));
        } else if (const std::optional<H5::Group> own =
                       open_group(reporter, *valves, valves_path, name)) {
            data.valves.push_back(read_steam_valve(reporter, *own, location, name, components));
        }
    }
    return data;
}

// The water sources give water of their temperature at the pressure of their circuit, which only a
// network without a fault has.
void read_source_temperatures(Reporter& reporter, const H5::Group& root,
                              const std::string& root_path, LoopNetwork& network) {
    const std::vector<std::size_t> circuit = plant::circuits_of(network);
    const std::string path = child_location(root_path, "components");
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        auto* source = std::get_if<plant::WaterSource>(&network.components[c].data);
        if (source == nullptr) {
            continue;
        }
        const std::string& name = network.components[c].name;
        const std::string location = child_location(path, name);
        const std::optional<H5::Group> group =
            open_group(reporter, root.openGroup("components"), path, name);
        if (!group) {
            continue;
        }
        const double temperature_k = ComponentReader(reporter, *group, location)
                                         .number("temperature", unit_kelvin, positive_rule);
        std::optional<double> pressure_pa;
        for (std::size_t other = 0; other < network.components.size(); ++other) {
            const auto* boundary =
                std::get_if<plant::PressureBoundary>(&network.components[other].data);
            if (circuit[other] == circuit[c] && boundary != nullptr) {
                pressure_pa = boundary->pressure_pa;
            }
        }
        NTS_ASSERT(pressure_pa.has_value(), "the circuit of a water source has a pressure");
        if (temperature_k == 0.0) {
            continue;
        }
        const auto water = th::water_state_pt(*pressure_pa, temperature_k);
        if (!water || water->phase != th::WaterPhase::liquid) {
            reporter.add(child_location(location, "temperature"),
                         water ? std::format("{} K is above saturation at the pressure of its "
                                             "circuit",
                                             temperature_k)
                               : water.error().message);
            continue;
        }
        source->enthalpy_j_per_kg = water->properties.enthalpy_j_per_kg;
    }
}

void report_faults(Reporter& reporter, const std::string& root_path, const LoopNetwork& network,
                   plant::PlantKind kind) {
    const std::string components_path = child_location(root_path, "components");
    detail::EntryReporter connection_entries(reporter, child_location(root_path, "connections"));
    for (plant::NetworkFault& fault : plant::check_network(network, kind)) {
        if (fault.connection) {
            connection_entries.add([&fault] { return connection_entry(*fault.connection); },
                                   std::move(fault.message));
        } else if (fault.heat_connection) {
            reporter.add(child_location(child_location(root_path, "heat_connections"),
                                        network.heat_connections[*fault.heat_connection].name),
                         std::move(fault.message));
        } else if (fault.component) {
            reporter.add(child_location(components_path, network.components[*fault.component].name),
                         std::move(fault.message));
        } else {
            reporter.add(components_path, std::move(fault.message));
        }
    }
    connection_entries.finish();
}

// The steady state has no spray and no open valve.
void check_operating_pressure(Reporter& reporter, const std::string& root_path,
                              const LoopNetwork& network, double system_pressure_pa) {
    for (const Component& component : network.components) {
        const auto* vessel = std::get_if<plant::Pressurizer>(&component.data);
        if (vessel == nullptr) {
            continue;
        }
        const std::string path =
            child_location(child_location(root_path, "components"), component.name);
        for (const auto& [name, ramp] : {std::pair{"spray", &vessel->spray},
                                         std::pair{"relief_valves", &vessel->relief_valves},
                                         std::pair{"safety_valves", &vessel->safety_valves}}) {
            if (ramp->at(system_pressure_pa) > 0.0) {
                reporter.add(child_location(path, name),
                             std::format("none_at {} Pa is below the system_pressure of the "
                                         "operating state, {} Pa: it would be open from the start",
                                         ramp->none_at_pa, system_pressure_pa));
            }
        }
        if (vessel->water_temperature_k) {
            const auto water = th::water_state_pt(system_pressure_pa, *vessel->water_temperature_k);
            if (!water || water->phase != th::WaterPhase::liquid) {
                reporter.add(child_location(path, "water_temperature"),
                             water ? std::format("{} K is above saturation at the system pressure",
                                                 *vessel->water_temperature_k)
                                   : water.error().message);
            }
        }
    }
}

// The charging of the document (§9a), whose pipes are those of `components`.
std::optional<plant::Charging> read_charging(Reporter& reporter, const H5::Group& root,
                                             const std::string& root_path,
                                             const std::vector<Component>& components,
                                             std::optional<double> system_pressure_pa) {
    if (!root.nameExists("charging")) {
        return std::nullopt;
    }
    const std::string path = child_location(root_path, "charging");
    const std::optional<H5::Group> group = open_group(reporter, root, root_path, "charging");
    if (!group) {
        return std::nullopt;
    }
    check_members(reporter, *group, path, charging_members);
    const auto pipe = [&](const std::string& name) {
        const std::string text = read_text(reporter, *group, path, name).value_or(std::string());
        const auto found = std::ranges::find(components, text, &Component::name);
        if (!text.empty() &&
            (found == components.end() || !std::holds_alternative<plant::Pipe>(found->data))) {
            reporter.add(child_location(path, name),
                         std::format("{} is not a pipe of the plant", text));
        }
        return text;
    };
    const ComponentReader read(reporter, *group, path);
    // Water of the temperature `name` at the system pressure.
    const auto enthalpy = [&](const std::string& name) {
        const double temperature = read.number(name, unit_kelvin, positive_rule);
        if (!system_pressure_pa || temperature == 0.0) {
            return 0.0;
        }
        const auto water = th::water_state_pt(*system_pressure_pa, temperature);
        if (!water || water->phase != th::WaterPhase::liquid) {
            reporter.add(
                child_location(path, name),
                water ? std::format("{} K is above saturation at the system pressure", temperature)
                      : water.error().message);
            return 0.0;
        }
        return water->properties.enthalpy_j_per_kg;
    };
    plant::Charging charging{.into = pipe("into"),
                             .letdown_from = pipe("letdown_from"),
                             .flow_kg_per_s = read.number("flow", unit_kg_per_s, non_negative_rule),
                             .enthalpy_j_per_kg = enthalpy("temperature")};
    if (group->nameExists("seal_flow") != group->nameExists("seal_temperature")) {
        reporter.add(path, "seal_flow and seal_temperature must be given together");
    } else if (group->nameExists("seal_flow")) {
        charging.seal_flow_kg_per_s = read.number("seal_flow", unit_kg_per_s, non_negative_rule);
        charging.seal_enthalpy_j_per_kg = enthalpy("seal_temperature");
    }
    if (group->nameExists("largest_flow")) {
        charging.largest_flow_kg_per_s = read.number("largest_flow", unit_kg_per_s, positive_rule);
        if (*charging.largest_flow_kg_per_s > 0.0 &&
            charging.flow_kg_per_s > *charging.largest_flow_kg_per_s) {
            reporter.add(child_location(path, "flow"),
                         std::format("{} kg/s is above largest_flow {} kg/s",
                                     charging.flow_kg_per_s, *charging.largest_flow_kg_per_s));
        }
    }
    if (group->nameExists("largest_letdown")) {
        charging.largest_letdown_kg_per_s =
            read.number("largest_letdown", unit_kg_per_s, positive_rule);
    }
    if (group->nameExists("auxiliary_spray_temperature")) {
        charging.spray_enthalpy_j_per_kg = enthalpy("auxiliary_spray_temperature");
    }
    return charging;
}

} // namespace

std::optional<std::vector<std::string>> read_text_list(Reporter& reporter, const H5::Group& group,
                                                       const std::string& path,
                                                       const std::string& name) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (dataset->getTypeClass() != H5T_STRING) {
        reporter.add(location, "not a string dataset");
        return std::nullopt;
    }
    if (const std::vector<std::size_t> shape = dimensions(*dataset); shape.size() != 1) {
        reporter.add(location, std::format("shape {} is not [M]", join(shape)));
        return std::nullopt;
    }
    std::vector<std::string> texts;
    if (!guarded_read(reporter, location, [&] { texts = read_strings(*dataset); })) {
        return std::nullopt;
    }
    return texts;
}

namespace {

// The network of the document at `root_path` with every rule of §9a that needs no more than it, or
// nullopt with what is wrong.
std::optional<LoopNetwork> read_network(Reporter& reporter, const H5::Group& root,
                                        const std::string& root_path, plant::PlantKind kind,
                                        std::optional<double> heated_length_m,
                                        std::optional<bool> has_bypass,
                                        std::optional<double> system_pressure_pa) {
    const std::size_t before = reporter.count();
    std::optional<std::vector<Component>> components =
        read_components(reporter, root, root_path, heated_length_m, has_bypass);
    std::vector<Connection> connections = read_connections(reporter, root, root_path, components);
    std::vector<plant::HeatConnection> heat_connections =
        read_heat_connections(reporter, root, root_path, components);
    std::optional<plant::SteamSideData> steam_side =
        read_steam_side(reporter, root, root_path, components);
    if (!components || reporter.count() > before) {
        return std::nullopt;
    }
    std::optional<plant::Charging> charging =
        read_charging(reporter, root, root_path, *components, system_pressure_pa);
    LoopNetwork network{.components = std::move(*components),
                        .connections = std::move(connections),
                        .charging = std::move(charging),
                        .heat_connections = std::move(heat_connections),
                        .steam_side = std::move(steam_side)};
    report_faults(reporter, root_path, network, kind);
    if (reporter.count() == before) {
        read_source_temperatures(reporter, root, root_path, network);
    }
    if (system_pressure_pa && reporter.count() == before) {
        check_operating_pressure(reporter, root_path, network, *system_pressure_pa);
    }
    return reporter.count() == before ? std::optional(std::move(network)) : std::nullopt;
}

} // namespace

std::optional<LoopNetwork> read_plant(Reporter& reporter, const Document& plant, bool feedback,
                                      bool power_held, std::optional<double> heated_length_m,
                                      std::optional<bool> has_bypass,
                                      std::optional<double> system_pressure_pa) {
    if (!plant.root) {
        return std::nullopt;
    }
    const std::size_t before = reporter.count();
    if (!feedback) {
        reporter.add(root_object_path(plant.root_path),
                     "a plant needs feedback = 1; without it the core has no coolant");
    }
    if (power_held) {
        reporter.add(root_object_path(plant.root_path),
                     "a transient whose boron holds the power (power_control boron) cannot have a "
                     "plant: the power and the heat load would both be imposed");
    }
    std::optional<LoopNetwork> network =
        read_network(reporter, *plant.root, plant.root_path, plant::PlantKind::with_core,
                     heated_length_m, has_bypass, system_pressure_pa);
    return reporter.count() == before ? std::move(network) : std::nullopt;
}

std::optional<LoopNetwork> read_plant_alone(Reporter& reporter, const Document& plant) {
    if (!plant.root) {
        return std::nullopt;
    }
    return read_network(reporter, *plant.root, plant.root_path, plant::PlantKind::alone,
                        std::nullopt, std::nullopt, std::nullopt);
}

} // namespace nts::problem_detail
