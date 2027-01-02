// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/problem.hpp"

#include "nts/common/diagnostic.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/units.hpp"
#include "nts/io/hdf5_reading.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/plant_problem.hpp"
#include "nts/io/problem_reading.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/water_properties.hpp"
#include "nts/xs/control_rods.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <functional>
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

std::string_view face_name(Face face) {
    switch (face) {
    case Face::x_minus:
        return "x_minus";
    case Face::x_plus:
        return "x_plus";
    case Face::y_minus:
        return "y_minus";
    case Face::y_plus:
        return "y_plus";
    case Face::z_minus:
        return "z_minus";
    case Face::z_plus:
        return "z_plus";
    }
    std::unreachable();
}

std::string_view boundary_kind_name(BoundaryKind kind) {
    switch (kind) {
    case BoundaryKind::reflective:
        return "reflective";
    case BoundaryKind::vacuum:
        return "vacuum";
    case BoundaryKind::zero_flux:
        return "zero_flux";
    case BoundaryKind::albedo:
        return "albedo";
    case BoundaryKind::library:
        return "library";
    }
    std::unreachable();
}

const BoundaryCondition* face_condition(const ReactorDescription& reactor, std::size_t node,
                                        Face face) {
    const std::size_t position = reactor.node_positions[node];
    const auto face_index = static_cast<std::size_t>(face);
    const std::size_t axis = face_index / 2;
    const bool plus = (face_index % 2) == 1;
    const std::array<std::size_t, 3> count{reactor.nx(), reactor.ny(), reactor.nz()};
    const std::array<std::size_t, 3> stride{1, count[0], count[0] * count[1]};
    const std::size_t index = (position / stride[axis]) % count[axis];
    if (index == (plus ? count[axis] - 1 : 0)) {
        return &reactor.bounding_faces[face_index];
    }
    const std::size_t across = plus ? position + stride[axis] : position - stride[axis];
    return reactor.position_nodes[across] < 0 ? &reactor.exterior : nullptr;
}

bool has_library_face(const ReactorDescription& reactor, std::size_t node) {
    for (std::size_t f = 0; f < face_count; ++f) {
        const BoundaryCondition* condition = face_condition(reactor, node, static_cast<Face>(f));
        if (condition != nullptr && condition->kind == BoundaryKind::library) {
            return true;
        }
    }
    return false;
}

std::string_view kernel_choice_name(KernelChoice kernel) {
    switch (kernel) {
    case KernelChoice::finite_difference:
        return "finite_difference";
    case KernelChoice::nem:
        return "nem";
    case KernelChoice::anm:
        return "anm";
    case KernelChoice::hybrid:
        return "hybrid";
    }
    std::unreachable();
}

std::string_view coupling_sequence_name(CouplingSequence sequence) {
    switch (sequence) {
    case CouplingSequence::converged:
        return "converged";
    case CouplingSequence::parcs:
        return "parcs";
    }
    std::unreachable();
}

std::string_view delayed_fractions_name(DelayedFractions fractions) {
    switch (fractions) {
    case DelayedFractions::effective:
        return "effective";
    case DelayedFractions::physical:
        return "physical";
    }
    std::unreachable();
}

std::string_view transverse_leakage_name(TransverseLeakage shape) {
    switch (shape) {
    case TransverseLeakage::quadratic:
        return "quadratic";
    case TransverseLeakage::flat:
        return "flat";
    }
    std::unreachable();
}

std::string_view wielandt_shift_rule_name(WielandtShiftRule rule) {
    switch (rule) {
    case WielandtShiftRule::safeguarded:
        return "safeguarded";
    case WielandtShiftRule::parcs:
        return "parcs";
    }
    std::unreachable();
}

std::string_view initial_power_shape_name(InitialPowerShape shape) {
    switch (shape) {
    case InitialPowerShape::cosine:
        return "cosine";
    case InitialPowerShape::flat:
        return "flat";
    }
    std::unreachable();
}

std::string_view inlet_flow_split_name(th::InletFlowSplit split) {
    switch (split) {
    case th::InletFlowSplit::equal_pressure_drop:
        return "equal_pressure_drop";
    case th::InletFlowSplit::uniform_mass_flux:
        return "uniform_mass_flux";
    }
    std::unreachable();
}

std::string_view poison_option_name(PoisonOption option) {
    switch (option) {
    case PoisonOption::none:
        return "none";
    case PoisonOption::equilibrium:
        return "equilibrium";
    case PoisonOption::input:
        return "input";
    }
    std::unreachable();
}

namespace {
using namespace problem_detail;

using detail::check_units;
using detail::dimensions;
using detail::EntryReporter;
using detail::guarded_read;
using detail::is_child;
using detail::is_float64;
using detail::join;
using detail::read_doubles;
using detail::read_integer_attribute;
using detail::read_integers;
using detail::read_string_attribute;
using detail::read_strings;
using detail::Reporter;

constexpr std::int64_t supported_format_version = 3;
constexpr std::int64_t excluded_position = -1;     // a composition_map value: no node there
constexpr std::int64_t max_nodes_per_assembly = 8; // m of §3: an integer 1 to 8
constexpr std::size_t node_field_count = 4;        // doppler, density, temperature, boron

constexpr std::array<std::string_view, input_document_count> document_names{
    "reactor", "operating_state", "control_signals", "settings", "plant"};
constexpr std::array<bool, input_document_count> document_required{true, true, false, false, false};
constexpr std::array<std::string_view, 6> reactor_members{
    "geometry",     "boundary_conditions", "library",
    "compositions", "thermal_hydraulics",  "rod_banks"};
constexpr std::array<std::string_view, 5> geometry_members{"width_x", "width_y", "width_z",
                                                           "composition_map", "nodes_per_assembly"};
constexpr std::array<std::string_view, face_count + 1> boundary_members{
    "x_minus", "x_plus", "y_minus", "y_plus", "z_minus", "z_plus", "exterior"};
constexpr std::array<std::string_view, 1> albedo_members{"albedo"};
constexpr std::array<std::string_view, 2> composition_members{"library_set", "library_composition"};
constexpr std::array<std::string_view, 12> operating_state_members{
    "thermal_power", "doppler_temperature", "moderator_density", "moderator_temperature",
    "boron",         "system_pressure",     "inlet_temperature", "core_flow",
    "xenon_density", "samarium_density",    "iodine_density",    "promethium_density"};
constexpr std::array<std::string_view, 39> settings_members{"kernel",
                                                            "kernel_switch_threshold",
                                                            "transverse_leakage",
                                                            "wielandt_shift_rule",
                                                            "wielandt_shift",
                                                            "eigenvalue_tolerance",
                                                            "fission_source_l2_tolerance",
                                                            "fission_source_linf_tolerance",
                                                            "inner_reduction",
                                                            "inner_iteration_limit",
                                                            "outer_iteration_limit",
                                                            "nodal_update_period",
                                                            "coupling_relaxation",
                                                            "adjoint",
                                                            "allow_table_clamps",
                                                            "feedback",
                                                            "field_tolerance",
                                                            "fuel_rod_tolerance",
                                                            "channel_tolerance",
                                                            "initial_power_shape",
                                                            "power_relaxation",
                                                            "inlet_flow_split",
                                                            "friction_coefficient",
                                                            "friction_exponent",
                                                            "direct_heating_fraction",
                                                            "doppler_weight",
                                                            "pellet_rings",
                                                            "clad_rings",
                                                            "critical_boron_search",
                                                            "target_eigenvalue",
                                                            "boron_worth_estimate",
                                                            "boron_step_limit",
                                                            "boron_tolerance",
                                                            "xenon_samarium",
                                                            "neighbour_correction",
                                                            "neighbour_correction_tolerance",
                                                            "cusping_correction",
                                                            "cusping_meshes",
                                                            "transient"};
// The members of the control signals document (§9) and of a rod bank group (§6a).
constexpr std::array<std::string_view, 3> control_signals_members{"rod_bank_position",
                                                                  "pumps_at_rest", "schedules"};
constexpr std::array<std::string_view, 8> rod_bank_members{
    "name",         "assembly_positions", "step_length",        "tip_elevation_at_step_zero",
    "maximum_step", "zone_length",        "rodded_composition", "flux_weighting_factor"};
constexpr std::array<std::string_view, 5> plant_members{"components", "connections", "charging",
                                                        "heat_connections", "steam_side"};
// The members each document may hold (§2).
constexpr std::array<std::span<const std::string_view>, input_document_count> document_members{
    reactor_members, operating_state_members, control_signals_members, settings_members,
    plant_members};
constexpr std::int64_t minimum_iteration_count = 1;

constexpr std::size_t index_of(InputDocument document) {
    return static_cast<std::size_t>(document);
}

// The root group of the document file that `link` names (§2). A relative file name resolves
// against the directory of the problem input; an absolute one is used as written. The opened file
// is kept in `linked_file` so that the root stays valid.
Document open_linked_document(Reporter& reporter, const std::filesystem::path& input_file,
                              const std::string& location, const detail::ExternalLinkTarget& link,
                              std::optional<H5::H5File>& linked_file) {
    Document document;
    if (link.object != "/") {
        reporter.add(location, "the external link must name the root group '/' of a document file");
        return document;
    }
    const std::filesystem::path linked_path(link.file);
    const std::filesystem::path resolved =
        linked_path.is_absolute() ? linked_path : input_file.parent_path() / linked_path;
    const std::string resolved_text = resolved.string();
    std::error_code error;
    if (!std::filesystem::is_regular_file(resolved, error)) {
        reporter.add(location, std::format("the linked document file '{}' does not exist or is "
                                           "not a regular file",
                                           resolved_text));
        return document;
    }
    bool hdf5 = false;
    try {
        hdf5 = H5::H5File::isHdf5(resolved_text);
    } catch (const H5::Exception&) {
        reporter.add(location,
                     std::format("the linked document file '{}' cannot be read", resolved_text));
        return document;
    }
    if (!hdf5) {
        reporter.add(location, std::format("the linked document file '{}' is not an HDF5 file",
                                           resolved_text));
        return document;
    }
    document.file = resolved;
    guarded_read(reporter, location, [&] {
        linked_file.emplace(resolved_text, H5F_ACC_RDONLY);
        document.root.emplace(linked_file->openGroup("/"));
    });
    return document;
}

// The root of document `kind` in the problem input's root (§2): a group in place, or the root of
// the document file that its external link names. An absent required document is reported; an
// absent optional document is not.
Document find_document(Reporter& reporter, const H5::Group& root,
                       const std::filesystem::path& input_file, InputDocument kind,
                       std::optional<H5::H5File>& linked_file) {
    const std::string member(input_document_name(kind));
    const std::string location = child_location("", member);
    Document document;
    bool exists = false;
    std::optional<detail::ExternalLinkTarget> link;
    if (!guarded_read(reporter, location, [&] {
            exists = root.nameExists(member);
            link = detail::external_link_target(root, member);
        })) {
        return document;
    }
    if (!exists) {
        if (document_required[index_of(kind)]) {
            reporter.add(location, "document is missing");
        }
        return document;
    }
    if (link) {
        return open_linked_document(reporter, input_file, location, *link, linked_file);
    }
    bool group = false;
    if (!guarded_read(reporter, location,
                      [&] { group = is_child(root, member, H5O_TYPE_GROUP); })) {
        return document;
    }
    if (!group) {
        reporter.add(location, "not a group or an external link");
        return document;
    }
    guarded_read(reporter, location, [&] { document.root.emplace(root.openGroup(member)); });
    document.root_path = location;
    document.file = input_file;
    return document;
}

// The `document` and `format_version` attributes of a document root (§2); true when both hold.
bool check_document_attributes(Reporter& reporter, const H5::Group& group,
                               const std::string& root_path, InputDocument kind) {
    const std::string object = root_object_path(root_path);
    const std::string_view name = input_document_name(kind);
    const auto kind_text = read_string_attribute(reporter, group, object, "document");
    const bool kind_ok = kind_text && *kind_text == name;
    if (kind_text && !kind_ok) {
        reporter.add(object + "@document",
                     std::format("document kind '{}' is not '{}'", *kind_text, name));
    }
    const auto version = read_integer_attribute(reporter, group, object, "format_version");
    const bool version_ok = version && *version == supported_format_version;
    if (version && !version_ok) {
        reporter.add(object + "@format_version",
                     std::format("format version {} is not supported; this engine reads version {}",
                                 *version, supported_format_version));
    }
    return kind_ok && version_ok;
}

// Check 3, one document (§2): its root, its attributes, and its members. A document whose
// attributes fail is not read further, so its root is nullopt on return.
Document open_document(Reporter& reporter, const H5::Group& root,
                       const std::filesystem::path& input_file, InputDocument kind,
                       std::array<std::optional<H5::H5File>, input_document_count>& linked_files) {
    Document document =
        find_document(reporter, root, input_file, kind, linked_files[index_of(kind)]);
    if (!document.root) {
        return document;
    }
    Reporter attributes(document.file.string());
    if (check_document_attributes(attributes, *document.root, document.root_path, kind)) {
        check_members(attributes, *document.root, document.root_path,
                      document_members[index_of(kind)]);
    } else {
        document.root.reset();
    }
    reporter.append(attributes.take());
    return document;
}

// The groups of the reactor document that sections 3 to 5 and 7 read (§3–§5). Each is opened once,
// here, so a missing or not-a-group member is reported once; nullopt when diagnosed here, or when
// the reactor document is not read.
struct ReactorGroups {
    std::optional<H5::Group> geometry;
    std::optional<H5::Group> boundary_conditions;
    std::optional<H5::Group> library;
    std::optional<H5::Group> compositions;
};

// Check 3: the reactor document's required groups.
ReactorGroups open_reactor_groups(Reporter& reporter, const Document& reactor) {
    if (!reactor.root) {
        return {};
    }
    return ReactorGroups{
        .geometry = open_group(reporter, *reactor.root, reactor.root_path, "geometry"),
        .boundary_conditions =
            open_group(reporter, *reactor.root, reactor.root_path, "boundary_conditions"),
        .library = open_group(reporter, *reactor.root, reactor.root_path, "library"),
        .compositions = open_group(reporter, *reactor.root, reactor.root_path, "compositions"),
    };
}

// K, the number of input compositions: the length of library_set when that is a rank-1 dataset of
// at least one element. Its diagnostics are the business of check 7, so none are reported here; an
// unknown K leaves the map's upper bound unchecked rather than reporting every node against a bound
// of zero.
std::optional<std::size_t> input_composition_count(const std::optional<H5::Group>& compositions) {
    if (!compositions) {
        return std::nullopt;
    }
    try {
        if (detail::is_external_link(*compositions, "library_set") ||
            !is_child(*compositions, "library_set", H5O_TYPE_DATASET)) {
            return std::nullopt;
        }
        const H5::DataSet set = compositions->openDataSet("library_set");
        const std::vector<std::size_t> shape = dimensions(set);
        if (shape.size() != 1 || shape[0] == 0) {
            return std::nullopt;
        }
        return shape[0];
    } catch (const H5::Exception&) {
        return std::nullopt;
    }
}

// One width dataset `name` of the geometry group at `path`: float64 [n] with n >= 1, in cm,
// every width finite and positive. `widths` is filled only when usable; true when it is.
bool read_width(Reporter& reporter, const H5::Group& geometry, const std::string& path,
                const std::string& name, std::vector<double>& widths) {
    const std::string location = child_location(path, name);
    const auto dataset = open_dataset(reporter, geometry, path, name);
    if (!dataset) {
        return false;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return false;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    const bool shape_ok = shape.size() == 1 && shape[0] > 0;
    if (!shape_ok) {
        reporter.add(location, std::format("shape {} is not [n] with n >= 1", join(shape)));
    }
    const bool units_ok = check_units(reporter, *dataset, location, unit_cm);
    if (!shape_ok) {
        return false;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return false;
    }
    bool usable = units_ok;
    EntryReporter entries(reporter, location);
    for (std::size_t n = 0; n < values.size(); ++n) {
        const double width = values[n];
        if (!std::isfinite(width) || width <= 0.0) {
            usable = false;
            entries.add(
                [n] { return std::format("index {}", n); },
                [width] { return std::format("width {} cm is not finite and positive", width); });
        }
    }
    entries.finish();
    if (usable) {
        widths = std::move(values);
    }
    return usable;
}

// True when `value` is -1, or an input composition index below K. Without K only the lower
// bound -1 is checked.
bool is_map_value_valid(std::int64_t value, std::optional<std::size_t> composition_count) {
    if (value < excluded_position) {
        return false;
    }
    return !composition_count || std::cmp_less(value, *composition_count);
}

std::string map_value_message(std::int64_t value, std::optional<std::size_t> composition_count) {
    if (!composition_count || value < excluded_position) {
        return std::format("value {} is below -1", value);
    }
    return std::format("value {} is not -1 or an input composition index below {}", value,
                       *composition_count);
}

// The values of the map in the dimensions of `reactor`, row-major; each -1 or an input
// composition index. Reports each invalid position (at most the listed limit), true when all
// are valid.
bool check_map_values(Reporter& reporter, const std::string& location,
                      const std::vector<std::int64_t>& values,
                      std::optional<std::size_t> composition_count,
                      const ReactorDescription& reactor) {
    bool valid = true;
    EntryReporter entries(reporter, location);
    for (std::size_t k = 0; k < reactor.nz(); ++k) {
        for (std::size_t j = 0; j < reactor.ny(); ++j) {
            for (std::size_t i = 0; i < reactor.nx(); ++i) {
                const std::size_t position = (((k * reactor.ny()) + j) * reactor.nx()) + i;
                const std::int64_t value = values[position];
                if (!is_map_value_valid(value, composition_count)) {
                    valid = false;
                    entries.add([i, j, k] { return std::format("position ({}, {}, {})", i, j, k); },
                                [value, composition_count] {
                                    return map_value_message(value, composition_count);
                                });
                }
            }
        }
    }
    entries.finish();
    return valid;
}

// Fills the nodes of the reactor from its composition map.
void fill_nodes(ReactorDescription& reactor) {
    reactor.position_nodes.assign(reactor.position_count(), excluded_position);
    for (std::size_t position = 0; position < reactor.composition_map.size(); ++position) {
        if (reactor.composition_map[position] != excluded_position) {
            reactor.position_nodes[position] =
                static_cast<std::int64_t>(reactor.node_positions.size());
            reactor.node_positions.push_back(position);
        }
    }
}

// The composition map (row-major [nz][ny][nx]) of the geometry group at `path`. Its values are
// checked only when the widths are usable, since a position's index needs the dimensions. The
// reactor's positions and nodes are filled only when the map is usable; true when it is.
bool read_composition_map(Reporter& reporter, const H5::Group& geometry, const std::string& path,
                          std::optional<std::size_t> composition_count, bool widths_usable,
                          ReactorDescription& reactor) {
    const std::string location = child_location(path, "composition_map");
    const auto dataset = open_dataset(reporter, geometry, path, "composition_map");
    if (!dataset) {
        return false;
    }
    if (dataset->getTypeClass() != H5T_INTEGER) {
        reporter.add(location, "not an integer dataset");
        return false;
    }
    if (!widths_usable) {
        return false;
    }
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    const std::size_t nz = reactor.nz();
    const std::vector<std::size_t> shape = dimensions(*dataset);
    const std::vector<std::size_t> expected{nz, ny, nx};
    if (shape != expected) {
        reporter.add(location, std::format("shape {} does not match [nz][ny][nx] = {}", join(shape),
                                           join(expected)));
        return false;
    }
    std::optional<std::vector<std::int64_t>> values;
    if (!guarded_read(reporter, location, [&] { values = read_integers(*dataset); })) {
        return false;
    }
    if (!values) {
        reporter.add(location, "a value exceeds the signed 64-bit range");
        return false;
    }
    const bool valid = check_map_values(reporter, location, *values, composition_count, reactor);
    const bool any_node =
        std::ranges::any_of(*values, [](std::int64_t value) { return value != excluded_position; });
    if (!any_node) {
        reporter.add(location, "no position is a node");
    }
    if (!valid || !any_node) {
        return false;
    }
    reactor.composition_map = std::move(*values);
    fill_nodes(reactor);
    return true;
}

// §3: /geometry/nodes_per_assembly, an integer m from 1 to 8 (1 when absent). An invalid value is
// reported and leaves m at 1; the load then fails with that diagnostic.
void read_nodes_per_assembly(Reporter& reporter, const H5::Group& geometry, const std::string& path,
                             ReactorDescription& reactor) {
    if (!geometry.nameExists("nodes_per_assembly")) {
        return;
    }
    const std::optional<std::int64_t> value =
        read_integer_scalar(reporter, geometry, path, "nodes_per_assembly");
    if (!value) {
        return;
    }
    if (*value < 1 || *value > max_nodes_per_assembly) {
        reporter.add(
            child_location(path, "nodes_per_assembly"),
            std::format("value {} is not an integer from 1 to {}", *value, max_nodes_per_assembly));
        return;
    }
    reactor.nodes_per_assembly = static_cast<std::size_t>(*value);
}

// Which parts of the geometry are usable: the widths make the dimensions known, the map (given the
// widths) makes the nodes known. A check is skipped only when the part it needs is unusable.

// Check 4: the geometry group at `path`. `composition_count` is K (see input_composition_count).
GeometryUsability read_geometry(Reporter& reporter, const std::optional<H5::Group>& geometry,
                                const std::string& path,
                                std::optional<std::size_t> composition_count,
                                ReactorDescription& reactor) {
    if (!geometry) {
        return {};
    }
    check_members(reporter, *geometry, path, geometry_members);
    const bool width_x_ok = read_width(reporter, *geometry, path, "width_x", reactor.width_x_cm);
    const bool width_y_ok = read_width(reporter, *geometry, path, "width_y", reactor.width_y_cm);
    const bool width_z_ok = read_width(reporter, *geometry, path, "width_z", reactor.width_z_cm);
    const bool widths_usable = width_x_ok && width_y_ok && width_z_ok;
    const bool map_usable =
        read_composition_map(reporter, *geometry, path, composition_count, widths_usable, reactor);
    read_nodes_per_assembly(reporter, *geometry, path, reactor);
    return {.widths = widths_usable, .map = map_usable};
}

std::optional<BoundaryKind> parse_boundary_kind(std::string_view text) {
    for (const BoundaryKind kind :
         std::array{BoundaryKind::reflective, BoundaryKind::vacuum, BoundaryKind::zero_flux,
                    BoundaryKind::albedo, BoundaryKind::library}) {
        if (boundary_kind_name(kind) == text) {
            return kind;
        }
    }
    return std::nullopt;
}

// α_b of a kind with a fixed albedo (contract §4, TM Eq. (4.4)).
double fixed_albedo(BoundaryKind kind) {
    switch (kind) {
    case BoundaryKind::reflective:
        return reflective_albedo;
    case BoundaryKind::vacuum:
        return vacuum_albedo;
    case BoundaryKind::zero_flux:
        return zero_flux_albedo;
    case BoundaryKind::albedo:
    case BoundaryKind::library:
        break;
    }
    std::unreachable();
}

// The `albedo` dataset of a face group at `path`: float64 [2], in units "1", each finite and
// non-negative. `albedo` is filled only when usable.
void read_albedo(Reporter& reporter, const H5::Group& group, const std::string& path,
                 std::array<double, energy_group_count>& albedo) {
    const std::string location = child_location(path, "albedo");
    const auto dataset = open_dataset(reporter, group, path, "albedo");
    if (!dataset) {
        return;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    const std::vector<std::size_t> expected{energy_group_count};
    const bool shape_ok = shape == expected;
    if (!shape_ok) {
        reporter.add(location,
                     std::format("shape {} does not match [{}]", join(shape), energy_group_count));
    }
    const bool units_ok = check_units(reporter, *dataset, location, unit_dimensionless);
    if (!shape_ok) {
        return;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return;
    }
    bool usable = units_ok;
    EntryReporter entries(reporter, location);
    for (std::size_t n = 0; n < values.size(); ++n) {
        const double value = values[n];
        if (!std::isfinite(value) || value < 0.0) {
            usable = false;
            entries.add(
                [n] { return std::format("index {} group {}", n, n + 1); },
                [value] { return std::format("albedo {} is not finite and non-negative", value); });
        }
    }
    entries.finish();
    if (usable) {
        std::ranges::copy(values, albedo.begin());
    }
}

// One face group `name` of the boundary conditions group at `parent`: its `kind`, and the `albedo`
// of kind albedo. A group whose kind is missing or unknown still has its members checked, against
// the albedo kind's members, so a misspelt member is reported too.
void read_face(Reporter& reporter, const H5::Group& boundary, const std::string& parent,
               const std::string& name, BoundaryCondition& condition) {
    const auto group = open_group(reporter, boundary, parent, name);
    if (!group) {
        return;
    }
    const std::string path = child_location(parent, name);
    const auto kind_text = read_string_attribute(reporter, *group, path, "kind");
    const std::optional<BoundaryKind> kind =
        kind_text ? parse_boundary_kind(*kind_text) : std::nullopt;
    if (!kind) {
        if (kind_text) {
            reporter.add(path + "@kind",
                         std::format("unknown kind '{}'; expected reflective, vacuum, zero_flux, "
                                     "albedo or library",
                                     *kind_text));
        }
        check_members(reporter, *group, path, albedo_members);
        return;
    }
    condition.kind = *kind;
    if (*kind == BoundaryKind::albedo) {
        check_members(reporter, *group, path, albedo_members);
        read_albedo(reporter, *group, path, condition.albedo);
    } else {
        check_members(reporter, *group, path, std::span<const std::string_view>{});
        if (*kind != BoundaryKind::library) {
            condition.albedo.fill(fixed_albedo(*kind));
        }
    }
}

// Check 5: the boundary conditions group at `path`. The exterior face is read when required, or
// when present.
void read_boundary_conditions(Reporter& reporter, const std::optional<H5::Group>& boundary,
                              const std::string& path, bool exterior_required,
                              ReactorDescription& reactor) {
    if (!boundary) {
        return;
    }
    check_members(reporter, *boundary, path, boundary_members);
    for (std::size_t f = 0; f < face_count; ++f) {
        read_face(reporter, *boundary, path, std::string(face_name(static_cast<Face>(f))),
                  reactor.bounding_faces[f]);
    }
    if (exterior_required || boundary->nameExists("exterior")) {
        read_face(reporter, *boundary, path, "exterior", reactor.exterior);
    }
}

// Check 6: the library group at `path`, and the nodal library it names. A relative library path
// resolves against the directory of the reactor document's file, `reactor_file`.
// `binding.library_file` is the resolved path; `library` is filled when the library is read and
// passes its checks.
void read_library(Reporter& reporter, const std::optional<H5::Group>& group,
                  const std::string& path, const std::filesystem::path& reactor_file,
                  LibraryBinding& binding, std::optional<NodalLibrary>& library) {
    if (!group) {
        return;
    }
    check_members(reporter, *group, path, std::span<const std::string_view>{});
    const auto text = read_string_attribute(reporter, *group, path, "path");
    if (!text) {
        return;
    }
    if (text->empty()) {
        reporter.add(path + "@path", "the library path is empty");
        return;
    }
    const std::filesystem::path library_path(*text);
    binding.library_file =
        library_path.is_absolute() ? library_path : reactor_file.parent_path() / library_path;
    std::expected<NodalLibrary, Diagnostics> loaded = read_nodal_library(binding.library_file);
    if (!loaded) {
        // The library's diagnostics already name the library file.
        reporter.append(std::move(loaded.error()));
        return;
    }
    library = std::move(*loaded);
}

// The index of the first element of `range` whose projection equals `name`.
template <typename Range, typename Projection>
std::optional<std::size_t> find_index(const Range& range, const std::string& name,
                                      Projection projection) {
    const auto found = std::ranges::find(range, name, projection);
    if (found == std::ranges::end(range)) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(std::ranges::distance(std::ranges::begin(range), found));
}

// A string dataset `name` of `group` (at `path`) of rank 1; when `length` is given, its length
// must be that. `names` is filled when usable; true when it is.
bool read_names(Reporter& reporter, const H5::Group& group, const std::string& path,
                const std::string& name, std::optional<std::size_t> length,
                std::vector<std::string>& names) {
    const std::string location = child_location(path, name);
    const auto dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return false;
    }
    if (dataset->getTypeClass() != H5T_STRING) {
        reporter.add(location, "not a string dataset");
        return false;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    if (shape.size() != 1) {
        reporter.add(location, std::format("shape {} is not [K]", join(shape)));
        return false;
    }
    if (length && shape[0] != *length) {
        reporter.add(location, std::format("shape {} does not match library_set's [{}]",
                                           join(shape), *length));
        return false;
    }
    return guarded_read(reporter, location, [&] { names = read_strings(*dataset); });
}

// The compositions group at `path`: `library_set` and `library_composition`, each a string [K]
// with K >= 1. The binding's input compositions are filled only when both are usable; true when
// they are.
bool read_input_compositions(Reporter& reporter, const std::optional<H5::Group>& group,
                             const std::string& path, LibraryBinding& binding) {
    if (!group) {
        return false;
    }
    check_members(reporter, *group, path, composition_members);
    std::vector<std::string> sets;
    bool sets_ok = read_names(reporter, *group, path, "library_set", std::nullopt, sets);
    if (sets_ok && sets.empty()) {
        reporter.add(child_location(path, "library_set"), "no input composition is listed");
        sets_ok = false;
    }
    std::optional<std::size_t> expected_length;
    if (sets_ok) {
        expected_length = sets.size();
    }
    std::vector<std::string> compositions;
    const bool compositions_ok =
        read_names(reporter, *group, path, "library_composition", expected_length, compositions);
    if (!sets_ok || !compositions_ok) {
        return false;
    }
    for (std::size_t c = 0; c < sets.size(); ++c) {
        binding.compositions.push_back(InputComposition{
            .library_set = std::move(sets[c]), .library_composition = std::move(compositions[c])});
    }
    return true;
}

// Each input composition's library composition (§5). Each one is resolved on its own: an entry is
// nullopt when it does not resolve, and a diagnostic says why. Entries are reported at the
// compositions group at `path`.
std::vector<std::optional<BoundComposition>>
resolve_compositions(Reporter& reporter, const NodalLibrary& library, const std::string& path,
                     const std::vector<InputComposition>& inputs) {
    std::vector<std::optional<BoundComposition>> bound;
    EntryReporter entries(reporter, path);
    for (std::size_t c = 0; c < inputs.size(); ++c) {
        const InputComposition& input = inputs[c];
        const auto entry = [c, &input] {
            return std::format("input composition {} ('{}', '{}')", c, input.library_set,
                               input.library_composition);
        };
        const std::optional<std::size_t> set =
            find_index(library.composition_sets, input.library_set, &CompositionSet::name);
        std::optional<std::size_t> composition;
        if (set) {
            composition = find_index(library.composition_sets[*set].composition_names,
                                     input.library_composition, std::identity{});
        }
        std::optional<BoundComposition> resolved;
        if (!set) {
            entries.add(entry,
                        std::format("the library has no composition set '{}'", input.library_set));
        } else if (!composition) {
            entries.add(entry, std::format("composition set '{}' has no composition '{}'",
                                           input.library_set, input.library_composition));
        } else {
            resolved = BoundComposition{.set = *set, .composition = *composition};
        }
        bound.push_back(resolved);
    }
    entries.finish();
    return bound;
}

// ----- Rod banks (§6a, check 10) and control signals (§9, check 12) ---------------------------

// An array dataset: its shape, and its values in row-major order.
template <typename T> struct ArrayData {
    std::vector<std::size_t> shape;
    std::vector<T> values;
};

// The float64 dataset `name` of `group`, its values in `units`; nullopt when unusable (diagnosed).
// The shape is checked by the caller.
std::optional<ArrayData<double>> read_float_array(Reporter& reporter, const H5::Group& group,
                                                  const std::string& path, std::string_view name,
                                                  std::string_view units) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset =
        open_dataset(reporter, group, path, std::string(name));
    if (!dataset) {
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return std::nullopt;
    }
    static_cast<void>(check_units(reporter, *dataset, location, units));
    ArrayData<double> array{.shape = dimensions(*dataset), .values = {}};
    if (!guarded_read(reporter, location, [&] { array.values = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    return array;
}

// The integer dataset `name` of `group`; nullopt when unusable (diagnosed). The shape is checked
// by the caller.
std::optional<ArrayData<std::int64_t>> read_integer_array(Reporter& reporter,
                                                          const H5::Group& group,
                                                          const std::string& path,
                                                          std::string_view name) {
    const std::string location = child_location(path, name);
    const std::optional<H5::DataSet> dataset =
        open_dataset(reporter, group, path, std::string(name));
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
    return ArrayData<std::int64_t>{.shape = dimensions(*dataset), .values = std::move(*values)};
}

// The name of a rod bank: a non-empty string scalar; nullopt when unusable (diagnosed).
std::optional<std::string> read_bank_name(Reporter& reporter, const H5::Group& group,
                                          const std::string& path) {
    const std::string location = child_location(path, "name");
    const std::optional<H5::DataSet> dataset = open_scalar(reporter, group, path, "name");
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
    std::optional<std::string> name = single_element(reporter, location, texts);
    if (name && name->empty()) {
        reporter.add(location, "the name is empty");
        return std::nullopt;
    }
    return name;
}

// Whether the position (i, j) holds a node in some layer of the map. Precondition: the widths and
// the map are usable.
bool holds_node(const ReactorDescription& reactor, std::size_t i, std::size_t j) {
    for (std::size_t k = 0; k < reactor.nz(); ++k) {
        if (reactor.composition_map[(((k * reactor.ny()) + j) * reactor.nx()) + i] !=
            excluded_position) {
            return true;
        }
    }
    return false;
}

// The assembly positions of bank `bank` (§6a): each row (i, j) non-negative, inside the reactor,
// holding a node in some layer, and in no other bank; `holders` maps each position read so far to
// its bank. The negative indices and the repeats need neither the widths nor the map; the bounds
// need the widths, and the holding of a node the widths and the map. Without the widths the
// positions are unusable (nullopt) after those checks. nullopt when unusable (diagnosed).
std::optional<std::vector<std::array<std::size_t, 2>>>
read_assembly_positions(Reporter& reporter, const H5::Group& group, const std::string& path,
                        std::size_t bank, const GeometryUsability& geometry,
                        const ReactorDescription& reactor,
                        std::map<std::array<std::size_t, 2>, std::size_t>& holders) {
    const std::string location = child_location(path, "assembly_positions");
    const std::optional<ArrayData<std::int64_t>> array =
        read_integer_array(reporter, group, path, "assembly_positions");
    if (!array) {
        return std::nullopt;
    }
    const std::vector<std::size_t>& shape = array->shape;
    if (shape.size() != 2 || shape[0] == 0 || shape[1] != 2) {
        reporter.add(location, std::format("shape {} is not [n][2] with n >= 1", join(shape)));
        return std::nullopt;
    }
    std::vector<std::array<std::size_t, 2>> positions;
    EntryReporter entries(reporter, location);
    for (std::size_t n = 0; n < shape[0]; ++n) {
        const std::int64_t i = array->values[2 * n];
        const std::int64_t j = array->values[(2 * n) + 1];
        const auto entry = [bank, n] { return std::format("rod bank {} index {}", bank, n); };
        if (i < 0 || j < 0) {
            entries.add(entry, [i, j] {
                return std::format("position ({}, {}) has a negative index", i, j);
            });
            continue;
        }
        const auto ii = static_cast<std::size_t>(i);
        const auto jj = static_cast<std::size_t>(j);
        if (geometry.widths && (std::cmp_greater_equal(ii, reactor.nx()) ||
                                std::cmp_greater_equal(jj, reactor.ny()))) {
            entries.add(entry, [i, j, &reactor] {
                return std::format("position ({}, {}) is outside the {} by {} reactor", i, j,
                                   reactor.nx(), reactor.ny());
            });
            continue;
        }
        if (geometry.widths && geometry.map && !holds_node(reactor, ii, jj)) {
            entries.add(
                entry, [ii, jj] { return std::format("position ({}, {}) holds no node", ii, jj); });
            continue;
        }
        const auto [holder, inserted] = holders.try_emplace({ii, jj}, bank);
        if (!inserted) {
            entries.add(entry, [ii, jj, owner = holder->second] {
                return std::format("position ({}, {}) is already in rod bank {}", ii, jj, owner);
            });
            continue;
        }
        positions.push_back({ii, jj});
    }
    entries.finish();
    if (!geometry.widths) {
        return std::nullopt;
    }
    return positions;
}

// The zone lengths of bank `bank`, Z >= 1 values, each finite and positive (§6a); nullopt when
// unusable (diagnosed).
std::optional<std::vector<double>> read_zone_lengths(Reporter& reporter, const H5::Group& group,
                                                     const std::string& path, std::size_t bank) {
    const std::string location = child_location(path, "zone_length");
    const std::optional<ArrayData<double>> array =
        read_float_array(reporter, group, path, "zone_length", unit_cm);
    if (!array) {
        return std::nullopt;
    }
    if (array->shape.size() != 1 || array->shape[0] == 0) {
        reporter.add(location, std::format("shape {} is not [Z] with Z >= 1", join(array->shape)));
        return std::nullopt;
    }
    EntryReporter entries(reporter, location);
    for (std::size_t a = 0; a < array->values.size(); ++a) {
        const double length = array->values[a];
        if (!is_finite_positive(length)) {
            entries.add([bank, a] { return std::format("rod bank {} zone {}", bank, a); },
                        [length] {
                            return std::format("{} {} is not {}", length, unit_cm,
                                               positive_rule.text);
                        });
        }
    }
    entries.finish();
    return array->values;
}

// Reports the rodded composition entry `value` of bank `bank`, zone `zone`, input composition
// `input`, unless it is -1 or an input composition index below K (§6a).
void check_rodded_entry(EntryReporter& entries, std::size_t bank, std::size_t zone,
                        std::size_t input, std::int64_t value,
                        std::optional<std::size_t> composition_count) {
    const bool usable =
        value == excluded_position ||
        (value >= 0 && (!composition_count || std::cmp_less(value, *composition_count)));
    if (usable) {
        return;
    }
    entries.add(
        [bank, zone, input] {
            return std::format("rod bank {} zone {} input composition {}", bank, zone, input);
        },
        [value, composition_count] {
            return composition_count
                       ? std::format("{} is not -1 or an input composition index in [0, {})", value,
                                     *composition_count)
                       : std::format("{} is not -1 or an input composition index", value);
        });
}

// The rodded compositions of bank `bank`, [Z][K] (§6a): each entry -1 or an input composition
// index below K. The shape is checked against Z and K when they are known; nullopt when unusable.
std::optional<std::vector<std::vector<std::int64_t>>>
read_rodded_composition(Reporter& reporter, const H5::Group& group, const std::string& path,
                        std::size_t bank, std::optional<std::size_t> zones,
                        std::optional<std::size_t> composition_count) {
    const std::string location = child_location(path, "rodded_composition");
    const std::optional<ArrayData<std::int64_t>> array =
        read_integer_array(reporter, group, path, "rodded_composition");
    if (!array) {
        return std::nullopt;
    }
    const std::vector<std::size_t>& shape = array->shape;
    const bool rank_ok = shape.size() == 2 && shape[1] != 0;
    const bool zones_ok = !zones || (rank_ok && shape[0] == *zones);
    const bool inputs_ok = !composition_count || (rank_ok && shape[1] == *composition_count);
    if (!rank_ok || !zones_ok || !inputs_ok) {
        reporter.add(location, std::format("shape {} is not [{}][{}]", join(shape),
                                           zones ? std::to_string(*zones) : std::string{"Z"},
                                           composition_count ? std::to_string(*composition_count)
                                                             : std::string{"K"}));
        return std::nullopt;
    }
    const std::size_t columns = shape[1];
    std::vector<std::vector<std::int64_t>> rows(
        shape[0], std::vector<std::int64_t>(columns, excluded_position));
    EntryReporter entries(reporter, location);
    for (std::size_t a = 0; a < rows.size(); ++a) {
        for (std::size_t c = 0; c < columns; ++c) {
            rows[a][c] = array->values[(a * columns) + c];
            check_rodded_entry(entries, bank, a, c, rows[a][c], composition_count);
        }
    }
    entries.finish();
    return rows;
}

// The flux-weighting factors of bank `bank`, [Z][2] (§6a): absent means 1 everywhere; each present
// one in (0, 1]. The shape is checked against [Z][2] when Z is known. Without Z the factors are
// checked only when the shape is [n][2], and the bank is then unusable (nullopt). nullopt when
// unusable (diagnosed).
std::optional<std::vector<std::array<double, energy_group_count>>>
read_flux_weighting(Reporter& reporter, const H5::Group& group, const std::string& path,
                    std::size_t bank, std::optional<std::size_t> zones) {
    std::vector<std::array<double, energy_group_count>> factors(zones.value_or(0));
    for (std::array<double, energy_group_count>& factor : factors) {
        factor.fill(1.0);
    }
    if (!group.nameExists("flux_weighting_factor")) {
        if (!zones) {
            return std::nullopt;
        }
        return factors;
    }
    const std::string location = child_location(path, "flux_weighting_factor");
    const std::optional<ArrayData<double>> array =
        read_float_array(reporter, group, path, "flux_weighting_factor", unit_dimensionless);
    if (!array) {
        return std::nullopt;
    }
    const std::vector<std::size_t>& shape = array->shape;
    const bool rank_ok = shape.size() == 2 && shape[0] != 0 && shape[1] == energy_group_count;
    if (!rank_ok || (zones && shape[0] != *zones)) {
        reporter.add(location, zones ? std::format("shape {} is not [{}][{}]", join(shape), *zones,
                                                   energy_group_count)
                                     : std::format("shape {} is not [n][{}] with n >= 1",
                                                   join(shape), energy_group_count));
        return std::nullopt;
    }
    std::vector<std::array<double, energy_group_count>> values(shape[0]);
    EntryReporter entries(reporter, location);
    for (std::size_t a = 0; a < shape[0]; ++a) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            const double value = array->values[(a * energy_group_count) + g];
            if (!half_open_unit_rule.holds(value)) {
                entries.add(
                    [bank, a, g] {
                        return std::format("rod bank {} zone {} group {}", bank, a, g + 1);
                    },
                    [value] {
                        return std::format("{} {} is not {}", value, unit_dimensionless,
                                           half_open_unit_rule.text);
                    });
            } else {
                values[a][g] = value;
            }
        }
    }
    entries.finish();
    if (!zones) {
        return std::nullopt;
    }
    return values;
}

// One rod bank as read (§6a): its fields, each as far as it was readable. `usable` holds when no
// diagnostic concerns the bank and every field was read; `maximum_known` when maximum_step is
// usable, which the bounds of the positions (§9) need.
struct RodBankRead {
    RodBank bank;
    bool usable = false;
    bool maximum_known = false;
};

// The rod banks of the reactor document as read (§6a): B, the number of bank groups (0 when
// unknown), and the banks in order.
struct RodBankReading {
    std::size_t count = 0;
    std::vector<RodBankRead> banks;
};

// Rod bank `bank`, the group `group` at `path` (§6a, check 10): its members, name, positions, step
// and tip, maximum step, zones, rodded compositions and flux-weighting factors. Each field is set
// when it was readable; `usable` says whether the whole bank is.
RodBankRead read_rod_bank(Reporter& reporter, const H5::Group& group, const std::string& path,
                          std::size_t bank, const GeometryUsability& geometry,
                          const ReactorDescription& reactor,
                          std::optional<std::size_t> composition_count,
                          std::map<std::array<std::size_t, 2>, std::size_t>& holders) {
    const std::size_t before = reporter.count();
    check_members(reporter, group, path, rod_bank_members);
    const std::optional<std::string> name = read_bank_name(reporter, group, path);
    const std::optional<std::vector<std::array<std::size_t, 2>>> positions =
        read_assembly_positions(reporter, group, path, bank, geometry, reactor, holders);
    const std::optional<double> step =
        read_ruled_scalar(reporter, group, path, "step_length", unit_cm, positive_rule);
    const std::optional<double> tip = read_ruled_scalar(
        reporter, group, path, "tip_elevation_at_step_zero", unit_cm, finite_rule);
    const std::optional<double> maximum =
        read_ruled_scalar(reporter, group, path, "maximum_step", unit_dimensionless, positive_rule);
    const std::optional<std::vector<double>> zone_length =
        read_zone_lengths(reporter, group, path, bank);
    std::optional<std::size_t> zones;
    if (zone_length) {
        zones = zone_length->size();
    }
    const std::optional<std::vector<std::vector<std::int64_t>>> rodded =
        read_rodded_composition(reporter, group, path, bank, zones, composition_count);
    const std::optional<std::vector<std::array<double, energy_group_count>>> flux =
        read_flux_weighting(reporter, group, path, bank, zones);
    RodBankRead result;
    RodBank& out = result.bank;
    if (name) {
        out.name = *name;
    }
    if (positions) {
        out.assembly_positions = *positions;
    }
    if (step) {
        out.step_length_cm = *step;
    }
    if (tip) {
        out.tip_elevation_at_step_zero_cm = *tip;
    }
    if (maximum) {
        out.maximum_step = *maximum;
        result.maximum_known = true;
    }
    if (zone_length) {
        out.zone_length_cm = *zone_length;
    }
    if (rodded) {
        out.rodded_composition = *rodded;
    }
    if (flux) {
        out.flux_weighting_factor = *flux;
        out.factor_given = group.nameExists("flux_weighting_factor");
    }
    result.usable = reporter.count() == before && name && positions && step && tip && maximum &&
                    zone_length && rodded && flux;
    return result;
}

// The bank indices that the group names `names` of the rod banks group `groups` at `path` spell,
// sorted (§6a). Names that are no bank group are diagnosed. Empty when unusable or no bank group.
std::vector<std::size_t> bank_group_indices(Reporter& reporter, const H5::Group& groups,
                                            const std::string& path,
                                            const std::vector<std::string>& names) {
    std::vector<std::size_t> indices;
    for (const std::string& name : names) {
        const std::string location = child_location(path, name);
        if (detail::is_external_link(groups, name)) {
            reporter.add(location, std::string(external_link_message));
            continue;
        }
        const std::optional<std::size_t> index = bank_index_of(name);
        if (!index || !is_child(groups, name, H5O_TYPE_GROUP)) {
            reporter.add(location, "not a rod bank group; the groups are named 0 to B-1");
            continue;
        }
        indices.push_back(*index);
    }
    std::ranges::sort(indices);
    if (indices.empty()) {
        reporter.add(path, "no rod bank group; B >= 1 groups are required");
    }
    return indices;
}

// The names of the rod banks `banks` are unique (§6a); a repeated name is diagnosed at the later
// bank's name. An empty name is diagnosed at check 10 already and is not compared.
void check_unique_bank_names(Reporter& reporter, const std::string& path,
                             const std::vector<RodBankRead>& banks) {
    for (std::size_t b = 0; b < banks.size(); ++b) {
        const std::string& name = banks[b].bank.name;
        for (std::size_t c = 0; c < b; ++c) {
            if (!name.empty() && name == banks[c].bank.name) {
                reporter.add(child_location(child_location(path, std::to_string(b)), "name"),
                             std::format("name '{}' is already used by rod bank {}", name, c));
                break;
            }
        }
    }
}

// Check 10 (§6a): the rod banks of the reactor document, in order 0 to B-1. Without the group the
// reading has no banks. The count is 0 when the groups are unusable (diagnosed), and the banks
// are then not read; the checks that need the widths are skipped when those are unusable, the
// diagnosis being at check 4. Positions must be distinct across the banks.
RodBankReading read_rod_banks(Reporter& reporter, const Document& reactor,
                              const GeometryUsability& geometry,
                              const ReactorDescription& description,
                              std::optional<std::size_t> composition_count) {
    RodBankReading reading;
    if (!reactor.root || !reactor.root->nameExists("rod_banks")) {
        return reading;
    }
    const std::string path = child_location(reactor.root_path, "rod_banks");
    const std::optional<H5::Group> groups =
        open_group(reporter, *reactor.root, reactor.root_path, "rod_banks");
    if (!groups) {
        return reading;
    }
    std::vector<std::string> names;
    if (!guarded_read(reporter, path, [&] { names = member_names(*groups); })) {
        return reading;
    }
    const std::vector<std::size_t> indices = bank_group_indices(reporter, *groups, path, names);
    if (indices.empty()) {
        return reading;
    }
    for (std::size_t b = 0; b < indices.size(); ++b) {
        if (indices[b] != b) {
            reporter.add(path, "the rod bank groups are not named 0 to B-1 without gaps");
            return reading;
        }
    }
    reading.count = indices.size();

    std::map<std::array<std::size_t, 2>, std::size_t> holders;
    for (std::size_t b = 0; b < reading.count; ++b) {
        const std::string bank_name = std::to_string(b);
        const std::optional<H5::Group> bank_group = open_group(reporter, *groups, path, bank_name);
        if (bank_group) {
            reading.banks.push_back(read_rod_bank(reporter, *bank_group,
                                                  child_location(path, bank_name), b, geometry,
                                                  description, composition_count, holders));
        } else {
            reading.banks.emplace_back();
        }
    }
    check_unique_bank_names(reporter, path, reading.banks);
    return reading;
}

// Check 12 (§9): the rod_bank_position dataset of the control signals document. Without rod banks
// it is rejected; with them it is required: a float64 dataset in units '1', of shape [B] when B is
// known. Each value is finite; when B is known, each value is also at least 0 and at most the
// maximum_step of its bank when that is usable (check 10). A value that is not is diagnosed and
// nullopt; the vector is empty without banks and when the dataset is unusable (diagnosed). The
// values are checked for finiteness only when B is unknown, which is diagnosed at check 10.
std::vector<std::optional<double>>
read_rod_bank_positions(Reporter& reporter, const H5::Group& root, const Document& control,
                        bool rod_banks_present, const RodBankReading& banks) {
    if (!rod_banks_present) {
        if (control.root && control.root->nameExists("rod_bank_position")) {
            reporter.add(child_location(control.root_path, "rod_bank_position"),
                         "dataset is rejected without rod banks");
        }
        return {};
    }
    if (!control.root) {
        if (!root.nameExists("control_signals")) {
            reporter.add("/control_signals/rod_bank_position",
                         "dataset is missing; required with rod banks");
        }
        return {};
    }
    const std::string location = child_location(control.root_path, "rod_bank_position");
    if (!control.root->nameExists("rod_bank_position")) {
        reporter.add(location, "dataset is missing; required with rod banks");
        return {};
    }
    const std::optional<H5::DataSet> dataset =
        open_dataset(reporter, *control.root, control.root_path, "rod_bank_position");
    if (!dataset) {
        return {};
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return {};
    }
    const bool count_known = banks.count > 0;
    const std::vector<std::size_t> shape = dimensions(*dataset);
    static_cast<void>(check_units(reporter, *dataset, location, unit_dimensionless));
    const bool shape_ok = count_known ? shape.size() == 1 && shape[0] == banks.count
                                      : shape.size() == 1 && shape[0] != 0;
    if (!shape_ok) {
        reporter.add(location, count_known
                                   ? std::format("shape {} is not [{}]", join(shape), banks.count)
                                   : std::format("shape {} is not [n] with n >= 1", join(shape)));
        return {};
    }
    std::vector<double> positions;
    if (!guarded_read(reporter, location, [&] { positions = read_doubles(*dataset); })) {
        return {};
    }
    std::vector<std::optional<double>> usable(positions.begin(), positions.end());
    EntryReporter entries(reporter, location);
    for (std::size_t b = 0; b < positions.size(); ++b) {
        const double position = positions[b];
        if (!std::isfinite(position)) {
            entries.add([b] { return std::format("rod bank {}", b); },
                        [position] {
                            return std::format("{} {} is not finite", position, unit_dimensionless);
                        });
            usable[b].reset();
        } else if (count_known && banks.banks[b].maximum_known &&
                   (position < 0.0 || position > banks.banks[b].bank.maximum_step)) {
            entries.add([b] { return std::format("rod bank {}", b); },
                        [position, maximum = banks.banks[b].bank.maximum_step] {
                            return std::format("{} steps is not in [0, {}]", position, maximum);
                        });
            usable[b].reset();
        }
    }
    entries.finish();
    return usable;
}

// Check 5 (§5): each used input composition that resolved is valid (§4). The compositions some
// node is made of, and those some rod bank names as rodded, are grouped by library set, each set's
// list unique and ascending. An input composition that did not resolve is not checked.
void check_used_compositions(Reporter& reporter, const NodalLibrary& library,
                             const ReactorDescription& reactor,
                             const std::vector<std::optional<BoundComposition>>& bound,
                             const std::vector<RodBank>& rod_banks) {
    std::vector<std::vector<std::size_t>> used(library.composition_sets.size());
    for (const std::size_t position : reactor.node_positions) {
        const auto input = static_cast<std::size_t>(reactor.composition_map[position]);
        if (const std::optional<BoundComposition>& entry = bound[input]; entry) {
            used[entry->set].push_back(entry->composition);
        }
    }
    for (const RodBank& bank : rod_banks) {
        for (const std::vector<std::int64_t>& row : bank.rodded_composition) {
            for (const std::int64_t value : row) {
                if (value < 0) {
                    continue;
                }
                const auto input = static_cast<std::size_t>(value);
                if (input >= bound.size()) {
                    continue;
                }
                if (const std::optional<BoundComposition>& composition = bound[input]) {
                    used[composition->set].push_back(composition->composition);
                }
            }
        }
    }
    for (std::size_t set = 0; set < used.size(); ++set) {
        std::vector<std::size_t>& compositions = used[set];
        if (compositions.empty()) {
            continue;
        }
        std::ranges::sort(compositions);
        compositions.erase(std::ranges::unique(compositions).begin(), compositions.end());
        reporter.append(
            check_compositions_usable(library, library.composition_sets[set], compositions));
    }
}

// Check 7: the compositions group at `path`. The input compositions resolve when the library is
// read and their names are usable. Every input composition is resolved and reported, however many
// fail; the used ones are checked when the map is usable (the nodes are known). Each entry is
// nullopt when it does not resolve, or when the names or the library are unusable (no entries).
std::vector<std::optional<BoundComposition>>
read_compositions(Reporter& reporter, const std::optional<H5::Group>& group,
                  const std::string& path, const std::optional<NodalLibrary>& library,
                  const GeometryUsability& geometry, const ReactorDescription& reactor,
                  LibraryBinding& binding, const std::vector<RodBank>& rod_banks) {
    const bool names_ok = read_input_compositions(reporter, group, path, binding);
    if (!names_ok || !library) {
        return {};
    }
    std::vector<std::optional<BoundComposition>> bound =
        resolve_compositions(reporter, *library, path, binding.compositions);
    if (geometry.map) {
        check_used_compositions(reporter, *library, reactor, bound, rod_banks);
    }
    return bound;
}

// Check 10, thermal_power (§7): a float64 scalar in W, finite and positive.
std::optional<double> read_thermal_power(Reporter& reporter, const H5::Group& group,
                                         const std::string& path) {
    const std::optional<double> power =
        read_float_scalar(reporter, group, path, "thermal_power", unit_watt);
    if (power && !positive_rule.holds(*power)) {
        reporter.add(child_location(path, "thermal_power"),
                     std::format("{} {} is not {}", *power, unit_watt, positive_rule.text));
        return std::nullopt;
    }
    return power;
}

// A float64 field of the operating state (§7): its dataset name, its units and its rule.
struct ValueField {
    std::string_view name;
    std::string_view units;
    FloatRule rule;
};

// A node-state field of the operating state (§7): its units, its rule, and the state axis of its
// composition sets (§7, check 12).
struct NodeField {
    std::string_view name;
    std::string_view units;
    FloatRule rule;
    StateAxis axis;
};

constexpr ValueField value_of(const NodeField& field) {
    return {.name = field.name, .units = field.units, .rule = field.rule};
}

constexpr NodeField doppler_field{.name = "doppler_temperature",
                                  .units = unit_kelvin,
                                  .rule = positive_rule,
                                  .axis = StateAxis::fuel_temperature};
constexpr NodeField density_field{.name = "moderator_density",
                                  .units = unit_kg_per_m3,
                                  .rule = positive_rule,
                                  .axis = StateAxis::moderator_density};
constexpr NodeField moderator_temperature_field{.name = "moderator_temperature",
                                                .units = unit_kelvin,
                                                .rule = positive_rule,
                                                .axis = StateAxis::moderator_temperature};
constexpr NodeField boron_field{
    .name = "boron", .units = unit_ppm, .rule = non_negative_rule, .axis = StateAxis::boron};

// The units of the input densities (§7): atoms per cm^3.
constexpr std::string_view unit_per_cm3 = "cm^-3";
// The input densities of the poison option `input` (§7), read as float64 fields.
constexpr ValueField xenon_field{
    .name = "xenon_density", .units = unit_per_cm3, .rule = non_negative_rule};
constexpr ValueField samarium_field{
    .name = "samarium_density", .units = unit_per_cm3, .rule = non_negative_rule};
constexpr ValueField iodine_field{
    .name = "iodine_density", .units = unit_per_cm3, .rule = non_negative_rule};
constexpr ValueField promethium_field{
    .name = "promethium_density", .units = unit_per_cm3, .rule = non_negative_rule};

// The node-state fields, in the order of their values in NodeValues.
constexpr std::array<NodeField, node_field_count> node_fields{
    doppler_field, density_field, moderator_temperature_field, boron_field};
// The index of the boron field in node_fields and in NodeValues.
constexpr std::size_t boron_index = 3;

// The values of the node-state fields, in node order; each is filled only when its field is usable.
using NodeValues = std::array<std::optional<std::vector<double>>, node_field_count>;

std::string field_message(const ValueField& field, double value) {
    return std::format("{} {} is not {}", value, field.units, field.rule.text);
}

// The values at the node positions of an array field, in node order. Each invalid one is
// reported and clears `usable`; values at excluded positions are never read.
std::vector<double> node_values_of_array(Reporter& reporter, const std::string& location,
                                         const ValueField& field, const std::vector<double>& values,
                                         const ReactorDescription& reactor, bool& usable) {
    std::vector<double> per_node;
    EntryReporter entries(reporter, location);
    for (const std::size_t position : reactor.node_positions) {
        const double value = values[position];
        if (!field.rule.holds(value)) {
            usable = false;
            entries.add([&reactor, position] { return position_entry(reactor, position); },
                        [&field, value] { return field_message(field, value); });
        }
        per_node.push_back(value);
    }
    entries.finish();
    return per_node;
}

// A node-state field (§7): a float64 scalar, or an array [nz][ny][nx]. The type and the units are
// checked always; an array's shape when the widths are usable (the dimensions are known); its
// values at the node positions when the map is usable too (the nodes are known). The value of
// each node, in node order, when the field and the map are usable and every value is valid;
// nullopt otherwise. A usable scalar's value is set in `scalar_value` whether or not the map is.
std::optional<std::vector<double>> read_node_field(Reporter& reporter, const H5::Group& group,
                                                   const std::string& path, const ValueField& field,
                                                   const GeometryUsability& geometry,
                                                   const ReactorDescription& reactor,
                                                   bool scalar_only,
                                                   std::optional<double>& scalar_value) {
    const std::string name(field.name);
    const std::string location = child_location(path, name);
    const auto dataset = open_dataset(reporter, group, path, name);
    if (!dataset) {
        return std::nullopt;
    }
    if (!is_float64(*dataset)) {
        reporter.add(location, "not a float64 dataset");
        return std::nullopt;
    }
    const std::vector<std::size_t> shape = dimensions(*dataset);
    const bool scalar = shape.empty();
    if (scalar_only && !scalar) {
        reporter.add(location, std::format("shape {} is not a scalar", join(shape)));
        return std::nullopt;
    }
    const bool shape_checked = !scalar && geometry.widths;
    bool shape_ok = true;
    if (shape_checked) {
        const std::vector<std::size_t> expected{reactor.nz(), reactor.ny(), reactor.nx()};
        shape_ok = shape == expected;
        if (!shape_ok) {
            reporter.add(location, std::format("shape {} is not a scalar or [nz][ny][nx] = {}",
                                               join(shape), join(expected)));
        }
    }
    const bool units_ok = check_units(reporter, *dataset, location, field.units);
    // The values are read only when they are checked: a scalar's always, an array's only when
    // its shape is known to match and the map is usable.
    if (!scalar && !(geometry.map && shape_ok)) {
        return std::nullopt;
    }
    std::vector<double> values;
    if (!guarded_read(reporter, location, [&] { values = read_doubles(*dataset); })) {
        return std::nullopt;
    }
    bool usable = units_ok && shape_ok;
    std::vector<double> per_node;
    if (scalar) {
        const std::optional<double> value = single_element(reporter, location, values);
        if (!value) {
            return std::nullopt;
        }
        if (!field.rule.holds(*value)) {
            reporter.add(location, field_message(field, *value));
            usable = false;
        }
        if (usable) {
            scalar_value = value;
        }
        per_node.assign(reactor.node_count(), *value);
    } else {
        per_node = node_values_of_array(reporter, location, field, values, reactor, usable);
    }
    if (!usable || !geometry.map) {
        return std::nullopt;
    }
    return per_node;
}

// An input density (§7, §10 item 11): required with the poison option `input`, where its values at
// the nodes are set in `per_node` when the field is usable; rejected with any other option.
void read_input_density(Reporter& reporter, const H5::Group& group, const std::string& path,
                        const ValueField& field, const GeometryUsability& geometry,
                        const ReactorDescription& reactor, PoisonOption option,
                        std::vector<double>& per_node) {
    const std::string name(field.name);
    if (option != PoisonOption::input) {
        if (group.nameExists(name)) {
            reporter.add(child_location(path, name), std::format("rejected with xenon_samarium {}",
                                                                 poison_option_name(option)));
        }
        return;
    }
    std::optional<double> scalar;
    std::optional<std::vector<double>> values =
        read_node_field(reporter, group, path, field, geometry, reactor, false, scalar);
    if (values) {
        per_node = std::move(*values);
    }
}

// The members of the operating state that `feedback` rejects (§7): with feedback 0 the coupled
// fields, with feedback 1 the stated node-state fields.
constexpr std::array<std::string_view, 3> coupled_fields{"system_pressure", "inlet_temperature",
                                                         "core_flow"};
constexpr std::array<std::string_view, 3> stated_node_fields{
    "doppler_temperature", "moderator_density", "moderator_temperature"};

// Each member of `names` that `group` holds is an error naming the setting `feedback` (§7, §8).
void reject_members(Reporter& reporter, const H5::Group& group, const std::string& path,
                    std::span<const std::string_view> names, bool feedback) {
    for (const std::string_view name : names) {
        if (group.nameExists(std::string(name))) {
            reporter.add(child_location(path, name),
                         std::format("rejected with feedback {}", feedback ? 1 : 0));
        }
    }
}

// The system pressure (§7, feedback 1): finite, from p_sat(273.15 K) to 20 MPa (TM §16.1).
std::optional<double> read_system_pressure(Reporter& reporter, const H5::Group& group,
                                           const std::string& path) {
    const std::string location = child_location(path, "system_pressure");
    const std::optional<double> pressure =
        read_float_scalar(reporter, group, path, "system_pressure", unit_pascal);
    if (!pressure) {
        return std::nullopt;
    }
    const double lowest = th::envelope_min_pressure_pa();
    if (!std::isfinite(*pressure) || *pressure < lowest ||
        *pressure > th::envelope_max_pressure_pa) {
        reporter.add(location,
                     std::format("{} {} is not finite and within [{}, {}] {}", *pressure,
                                 unit_pascal, lowest, th::envelope_max_pressure_pa, unit_pascal));
        return std::nullopt;
    }
    return pressure;
}

// The inlet temperature (§7, feedback 1): finite, at least 273.15 K and below T_sat(p). The
// saturation check runs only when the pressure is usable; a usable pressure lies in the envelope,
// where the saturation state exists.
std::optional<double> read_inlet_temperature(Reporter& reporter, const H5::Group& group,
                                             const std::string& path,
                                             std::optional<double> pressure) {
    const std::string location = child_location(path, "inlet_temperature");
    const std::optional<double> inlet =
        read_float_scalar(reporter, group, path, "inlet_temperature", unit_kelvin);
    if (!inlet) {
        return std::nullopt;
    }
    if (!std::isfinite(*inlet) || *inlet < th::envelope_min_temperature_k) {
        reporter.add(location,
                     std::format("{} {} is not finite and at least {} {}", *inlet, unit_kelvin,
                                 th::envelope_min_temperature_k, unit_kelvin));
        return std::nullopt;
    }
    if (!pressure) {
        return inlet;
    }
    const auto saturation = th::saturation_at(*pressure);
    NTS_ASSERT(saturation.has_value(), "a usable system pressure has a saturation state");
    if (*inlet >= saturation->temperature_k) {
        reporter.add(location,
                     std::format("{} {} is not below the saturation temperature {} {} at the "
                                 "system pressure",
                                 *inlet, unit_kelvin, saturation->temperature_k, unit_kelvin));
        return std::nullopt;
    }
    return inlet;
}

// Check 10 (§7, feedback 1): the core conditions and the inlet boron. The core conditions are set
// when all four are usable. The boron, a scalar, is returned at every node when it is usable and
// the map is usable, for the library coverage check; it is the start boron when it is usable.
NodeValues read_coupled_state(Reporter& reporter, const H5::Group& group, const std::string& path,
                              const GeometryUsability& geometry, const ReactorDescription& reactor,
                              OperatingState& operating, std::optional<double>& start_boron) {
    const std::optional<double> pressure = read_system_pressure(reporter, group, path);
    const std::optional<double> inlet = read_inlet_temperature(reporter, group, path, pressure);
    const std::optional<double> flow =
        read_ruled_scalar(reporter, group, path, "core_flow", unit_kg_per_s, positive_rule);
    const std::optional<double> boron =
        read_ruled_scalar(reporter, group, path, "boron", unit_ppm, non_negative_rule);
    start_boron = boron;
    if (pressure && inlet && flow && boron) {
        operating.core_conditions = CoreConditions{
            .system_pressure_pa = *pressure,
            .inlet_temperature_k = *inlet,
            .core_flow_kg_per_s = *flow,
            .boron_ppm = *boron,
        };
    }
    NodeValues values;
    if (boron && geometry.map) {
        values[boron_index] = std::vector<double>(reactor.node_count(), *boron);
    }
    return values;
}

// Whether the settings hold a transient that moves the poisons (§8.1); its own reader reports what
// is wrong with it.
bool asks_moving_poisons(const Document& settings) {
    if (!settings.root || !settings.root->nameExists("transient")) {
        return false;
    }
    Reporter silent("");
    const std::optional<H5::Group> group =
        open_group(silent, *settings.root, settings.root_path, "transient");
    bool moving = false;
    if (group) {
        read_moving_poisons(silent, *group, "", moving);
    }
    return moving;
}

// Whether the settings hold a transient whose power is held by boron (§8.1), which searches for it
// at every time level; its own reader reports what is wrong with it.
bool asks_held_power(const Document& settings) {
    if (!settings.root || !settings.root->nameExists("transient")) {
        return false;
    }
    Reporter silent("");
    const std::optional<H5::Group> group =
        open_group(silent, *settings.root, settings.root_path, "transient");
    if (!group) {
        return false;
    }
    bool held = false;
    read_moving_poisons(silent, *group, "", held);
    read_power_control(silent, *group, "", held);
    return held;
}

// Check 10 (§7): the operating state document. Its `source` and its thermal power are read here.
// With feedback 0 the node-state fields are returned in node order, each nullopt when it is
// unusable; the node states are filled when all four are usable. With feedback 1 the core
// conditions are read instead and no node state is stated.
NodeValues read_operating_state(Reporter& reporter, const Document& state,
                                const GeometryUsability& geometry,
                                const ReactorDescription& reactor, bool feedback, bool boron_search,
                                PoisonOption poison, bool moving_poisons, OperatingState& operating,
                                std::optional<double>& start_boron) {
    if (!state.root) {
        return {};
    }
    const H5::Group& group = *state.root;
    const std::string object = root_object_path(state.root_path);
    const auto source = read_string_attribute(reporter, group, object, "source");
    if (source && *source != "stated") {
        reporter.add(object + "@source",
                     std::format("unknown source '{}'; expected stated", *source));
    }
    const std::optional<double> power = read_thermal_power(reporter, group, state.root_path);
    if (power) {
        operating.thermal_power_w = *power;
    }
    read_input_density(reporter, group, state.root_path, xenon_field, geometry, reactor, poison,
                       operating.xenon_density_per_cm3);
    read_input_density(reporter, group, state.root_path, samarium_field, geometry, reactor, poison,
                       operating.samarium_density_per_cm3);
    if (poison == PoisonOption::input && !moving_poisons) {
        for (const ValueField& field : {iodine_field, promethium_field}) {
            const std::string name(field.name);
            if (group.nameExists(name)) {
                reporter.add(child_location(state.root_path, name),
                             "rejected without a transient that moves xenon and samarium");
            }
        }
    } else {
        read_input_density(reporter, group, state.root_path, iodine_field, geometry, reactor,
                           poison, operating.iodine_density_per_cm3);
        read_input_density(reporter, group, state.root_path, promethium_field, geometry, reactor,
                           poison, operating.promethium_density_per_cm3);
    }
    if (feedback) {
        reject_members(reporter, group, state.root_path, stated_node_fields, true);
        return read_coupled_state(reporter, group, state.root_path, geometry, reactor, operating,
                                  start_boron);
    }
    reject_members(reporter, group, state.root_path, coupled_fields, false);
    NodeValues values;
    for (std::size_t f = 0; f < node_field_count; ++f) {
        std::optional<double> scalar;
        values[f] = read_node_field(reporter, group, state.root_path, value_of(node_fields[f]),
                                    geometry, reactor, boron_search && f == boron_index, scalar);
        if (f == boron_index) {
            start_boron = scalar;
        }
    }
    std::array<const std::vector<double>*, node_field_count> filled{};
    for (std::size_t f = 0; f < node_field_count; ++f) {
        const std::optional<std::vector<double>>& field_values = values[f];
        if (!field_values) {
            return values;
        }
        filled[f] = &*field_values;
    }
    for (std::size_t n = 0; n < filled[0]->size(); ++n) {
        operating.node_states.push_back(NodeState{
            .doppler_temperature_k = (*filled[0])[n],
            .moderator_density_kg_m3 = (*filled[1])[n],
            .moderator_temperature_k = (*filled[2])[n],
            .boron_ppm = (*filled[3])[n],
        });
    }
    return values;
}

// Checks `value` of `field` against the axis of the composition set `set`, at the position
// `position`; `rodded` names the rodded input composition checked, empty for the node's own.
void check_axis(EntryReporter& entries, const NodeField& field, double value,
                const CompositionSet& set, std::size_t position, const ReactorDescription& reactor,
                const std::string& rodded) {
    const auto axis = std::ranges::find(set.axes, field.axis, &AxisPoints::axis);
    if (axis == set.axes.end() || axis->points.empty()) {
        return;
    }
    const bool below = std::isless(value, axis->points.front());
    const bool above = std::isgreater(value, axis->points.back());
    if (!below && !above) {
        return;
    }
    const double limit = below ? axis->points.front() : axis->points.back();
    const std::string_view relation = below ? "below the first point" : "above the last point";
    entries.add([&reactor, position] { return position_entry(reactor, position); },
                [&field, &set, value, limit, relation, &rodded] {
                    return std::format(
                        "{} {} is {} {} {} of axis {} of composition set '{}'{}; table "
                        "clamps are not allowed",
                        value, field.units, relation, limit, field.units,
                        state_axis_name(field.axis), set.name, rodded);
                });
}

// Whether the node's own composition takes part (§6a): its unrodded weight is positive in some
// group. `node_rods` is the node's rods, nullptr at a node no bank acts at.
bool own_composition_takes_part(const NodeRods* node_rods) {
    if (node_rods == nullptr) {
        return true;
    }
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        if (unrodded_weight(*node_rods, g) > 0.0) {
            return true;
        }
    }
    return false;
}

// Check 13 (§7 library coverage): the node-state field `field` lies within the axis of each
// composition taking part at a node: the node's own composition, and at a node a rod bank acts on,
// each rodded composition taking part (`rods`, §6a). The node's own composition is also checked
// where it gives the library albedo of a face (§4). A composition that does not resolve, or whose
// set has no such axis, is not checked. Reported at `location`, at most the listed limit of
// entries.
void check_field_coverage(Reporter& reporter, const std::string& location, const NodeField& field,
                          const std::vector<double>& values, const NodalLibrary& library,
                          const std::vector<std::optional<BoundComposition>>& bound,
                          const ReactorDescription& reactor,
                          const std::optional<RodWeights>& rods) {
    EntryReporter entries(reporter, location);
    std::size_t rod = 0;
    for (std::size_t node = 0; node < values.size(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        const auto input = static_cast<std::size_t>(reactor.composition_map[position]);
        const NodeRods* node_rods = nullptr;
        if (rods && rod < rods->nodes.size() && rods->nodes[rod].node == node) {
            node_rods = &rods->nodes[rod];
            ++rod;
        }
        const std::optional<BoundComposition>& own = bound[input];
        if (own && (own_composition_takes_part(node_rods) || has_library_face(reactor, node))) {
            check_axis(entries, field, values[node], library.composition_sets[own->set], position,
                       reactor, "");
        }
        if (node_rods == nullptr) {
            continue;
        }
        for (const ZoneWeight& zone : node_rods->zones) {
            const bool taking_part =
                std::ranges::any_of(zone.flux_weight, [](double w) { return w > 0.0; });
            if (zone.rodded_composition < 0 || !taking_part) {
                continue;
            }
            const auto composition = static_cast<std::size_t>(zone.rodded_composition);
            if (bound[composition]) {
                check_axis(entries, field, values[node],
                           library.composition_sets[bound[composition]->set], position, reactor,
                           std::format(" for rodded input composition {}", composition));
            }
        }
    }
    entries.finish();
}

// Check 13 (§7 library coverage): unless table clamps are allowed, each node-state field that was
// within the axes of the compositions taking part at the nodes it is at. The boron of the critical
// boron search is left to check 14. Nothing is checked when the library, the compositions or the
// node states are unusable.
void check_library_coverage(Reporter& reporter, const Document& state, const NodeValues& values,
                            bool allow_table_clamps, bool boron_search,
                            const std::optional<NodalLibrary>& library,
                            const std::vector<std::optional<BoundComposition>>& bound,
                            const ReactorDescription& reactor,
                            const std::optional<RodWeights>& rods) {
    if (allow_table_clamps || !library || bound.empty()) {
        return;
    }
    for (std::size_t f = 0; f < node_field_count; ++f) {
        const std::optional<std::vector<double>>& field_values = values[f];
        if (field_values && (!boron_search || f != boron_index)) {
            check_field_coverage(reporter, child_location(state.root_path, node_fields[f].name),
                                 node_fields[f], *field_values, *library, bound, reactor, rods);
        }
    }
}

// The compositions of the problem when every input composition resolves; nullopt otherwise.
std::optional<std::vector<BoundComposition>>
resolved_compositions(const std::vector<std::optional<BoundComposition>>& bound) {
    std::vector<BoundComposition> resolved;
    resolved.reserve(bound.size());
    for (const std::optional<BoundComposition>& entry : bound) {
        if (!entry) {
            return std::nullopt;
        }
        resolved.push_back(*entry);
    }
    if (resolved.empty()) {
        return std::nullopt;
    }
    return resolved;
}

// Check 15 (§8, §10 item 15), when a poison option is set: each composition set the input
// compositions bind holds the quantities of the option. Both options need sigma_a_Xe135 and
// sigma_a_Sm149; equilibrium also needs Sigma_f1, Sigma_f2 and fission_yield. Rodded compositions
// are input compositions (§6a), so their sets are among those checked. Nothing is checked when the
// library or an input composition does not resolve.
void check_poison_data(Reporter& reporter, const Document& settings, PoisonOption option,
                       bool moving_poisons, const std::optional<NodalLibrary>& library,
                       const std::optional<std::vector<BoundComposition>>& compositions) {
    if (option == PoisonOption::none || !library || !compositions) {
        return;
    }
    std::vector<std::size_t> sets;
    for (const BoundComposition& composition : *compositions) {
        sets.push_back(composition.set);
    }
    std::ranges::sort(sets);
    const auto duplicates = std::ranges::unique(sets);
    sets.erase(duplicates.begin(), duplicates.end());
    std::vector<Quantity> needed{Quantity::sigma_a_Xe135, Quantity::sigma_a_Sm149};
    if (option == PoisonOption::equilibrium || moving_poisons) {
        needed.insert(needed.end(),
                      {Quantity::sigma_f1, Quantity::sigma_f2, Quantity::fission_yield});
    }
    const std::string location = child_location(settings.root_path, "xenon_samarium");
    for (const std::size_t index : sets) {
        const CompositionSet& set = library->composition_sets[index];
        for (const Quantity quantity : needed) {
            if (set.find(quantity) == nullptr) {
                reporter.add(
                    location,
                    std::format("composition set '{}' lacks {}, needed with xenon_samarium {}",
                                set.name, quantity_spec(quantity).name,
                                poison_option_name(option)));
            }
        }
    }
}

// Check 19 (§8, §10 item 19): the neighbour correction, on by default when a set bound by the map
// holds its data; on, it needs that data and two nodes on a side of each assembly.
void check_neighbour_correction(Reporter& reporter, const Document& settings, bool map_usable,
                                const std::optional<NodalLibrary>& library,
                                const std::optional<std::vector<BoundComposition>>& compositions,
                                const ReactorDescription& reactor, SolverOptions& options) {
    if (!map_usable || !library || !compositions) {
        return;
    }
    const bool available = std::ranges::any_of(*compositions, [&](const BoundComposition& bound) {
        return library->composition_sets[bound.set].find(Quantity::leakage_coefficient) != nullptr;
    });
    const std::string_view name = "neighbour_correction";
    if (!settings.root || !settings.root->nameExists(std::string(name))) {
        options.neighbour_correction = available;
    }
    if (!options.neighbour_correction) {
        return;
    }
    const std::string location = child_location(settings.root_path, name);
    if (!available) {
        reporter.add(location, "no composition set of the map holds leakage_coefficient");
    } else if (reactor.nodes_per_assembly < 2) {
        reporter.add(location,
                     "the library's correction needs /geometry/nodes_per_assembly of at least 2; "
                     "set neighbour_correction to 0 to solve without it");
    }
}

// The cusping correction (§8): on by itself where the input allows it.
void check_cusping_correction(Reporter& reporter, const Document& settings,
                              std::span<const RodBank> banks, SolverOptions& options) {
    const auto factor_given = [](const RodBank& bank) { return bank.factor_given; };
    const bool nodal = options.kernel != KernelChoice::finite_difference;
    const bool by_hand = std::ranges::any_of(banks, factor_given);
    const std::string name = "cusping_correction";
    if (!settings.root || !settings.root->nameExists(name)) {
        options.cusping_correction = nodal && !banks.empty() && !by_hand;
    }
    if (!options.cusping_correction) {
        return;
    }
    const std::string location = child_location(settings.root_path, name);
    if (banks.empty()) {
        reporter.add(location, "needs rod banks");
    } else if (!nodal) {
        reporter.add(location, "needs a nodal kernel");
    } else if (by_hand) {
        reporter.add(location, "a bank has flux_weighting_factor, a correction by hand");
    }
}

// Check 16 (§4, §10 item 16): each composition set bound by a node with a face of kind library
// holds the albedo, reported once per face group and set. Nothing is checked when the library or an
// input composition does not resolve, or the map is unusable.
void check_library_albedo(Reporter& reporter, const Document& document, bool map_usable,
                          const ReactorDescription& reactor,
                          const std::optional<NodalLibrary>& library,
                          const std::optional<std::vector<BoundComposition>>& compositions) {
    if (!map_usable || !library || !compositions) {
        return;
    }
    // Per face group, the bounding faces in Face order and then the exterior: the sets bound there.
    std::array<std::vector<std::size_t>, face_count + 1> sets;
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const auto input =
            static_cast<std::size_t>(reactor.composition_map[reactor.node_positions[node]]);
        for (std::size_t f = 0; f < face_count; ++f) {
            const BoundaryCondition* condition =
                face_condition(reactor, node, static_cast<Face>(f));
            if (condition != nullptr && condition->kind == BoundaryKind::library) {
                const std::size_t group = condition == &reactor.exterior ? face_count : f;
                sets[group].push_back((*compositions)[input].set);
            }
        }
    }
    const std::string parent = child_location(document.root_path, "boundary_conditions");
    for (std::size_t group = 0; group < sets.size(); ++group) {
        std::ranges::sort(sets[group]);
        const auto duplicates = std::ranges::unique(sets[group]);
        sets[group].erase(duplicates.begin(), duplicates.end());
        const std::string name =
            group == face_count ? "exterior" : std::string(face_name(static_cast<Face>(group)));
        for (const std::size_t index : sets[group]) {
            const CompositionSet& set = library->composition_sets[index];
            if (set.find(Quantity::albedo) == nullptr) {
                reporter.add(child_location(parent, name) + "@kind",
                             std::format("composition set '{}' lacks {}, needed with kind library",
                                         set.name, quantity_spec(Quantity::albedo).name));
            }
        }
    }
}

// Check 14 (§7, §10 item 14), when the critical boron search is on, or a transient holds its power
// by boron; `setting` is the one that asks for the search: the search range (§7) needs a
// boron axis among the composition sets the input compositions bind, and C_lo <= C_hi; a scalar
// start boron lies within it. Nothing is checked when the library or an input composition does not
// resolve; the start is checked only when the boron is usable.
void check_critical_boron_search(Reporter& settings_reporter, const std::string& setting,
                                 Reporter& state_reporter, const Document& state,
                                 std::optional<double> start_boron,
                                 const std::optional<NodalLibrary>& library,
                                 const std::optional<std::vector<BoundComposition>>& compositions) {
    if (!library || !compositions) {
        return;
    }
    const std::optional<std::array<double, 2>> range = boron_search_range(*library, *compositions);
    if (!range) {
        settings_reporter.add(setting,
                              "no boron axis among the composition sets the input compositions "
                              "bind; the critical boron search needs one");
        return;
    }
    const auto [lower, upper] = *range;
    if (lower > upper) {
        settings_reporter.add(
            setting,
            std::format("C_lo {} {} is above C_hi {} {}: the boron axes of the composition sets "
                        "leave no range",
                        lower, unit_ppm, upper, unit_ppm));
    }
    if (!start_boron) {
        return;
    }
    const double start = *start_boron;
    const std::string boron_location = child_location(state.root_path, "boron");
    if (start < lower) {
        state_reporter.add(boron_location,
                           std::format("{} {} is below the lower end C_lo = {} {} of the boron "
                                       "search range [{}, {}] {}",
                                       start, unit_ppm, lower, unit_ppm, lower, upper, unit_ppm));
    } else if (start > upper) {
        state_reporter.add(boron_location,
                           std::format("{} {} is above the upper end C_hi = {} {} of the boron "
                                       "search range [{}, {}] {}",
                                       start, unit_ppm, upper, unit_ppm, lower, upper, unit_ppm));
    }
}

// A float64 option of the settings document (§8): its rule and its member of `Options`.
template <typename Options> struct FloatOption {
    std::string_view name;
    FloatRule rule;
    double Options::* member;
};

// An integer option of the settings document (§8): its member of `Options`; at least 1.
template <typename Options> struct IntegerOption {
    std::string_view name;
    std::int64_t Options::* member;
};

constexpr std::array solver_float_options{
    FloatOption<SolverOptions>{.name = "kernel_switch_threshold",
                               .rule = non_negative_rule,
                               .member = &SolverOptions::kernel_switch_threshold},
    FloatOption<SolverOptions>{
        .name = "wielandt_shift", .rule = positive_rule, .member = &SolverOptions::wielandt_shift},
    FloatOption<SolverOptions>{.name = "eigenvalue_tolerance",
                               .rule = positive_rule,
                               .member = &SolverOptions::eigenvalue_tolerance},
    FloatOption<SolverOptions>{.name = "fission_source_l2_tolerance",
                               .rule = positive_rule,
                               .member = &SolverOptions::fission_source_l2_tolerance},
    FloatOption<SolverOptions>{.name = "fission_source_linf_tolerance",
                               .rule = positive_rule,
                               .member = &SolverOptions::fission_source_linf_tolerance},
    FloatOption<SolverOptions>{.name = "inner_reduction",
                               .rule = open_unit_rule,
                               .member = &SolverOptions::inner_reduction},
    FloatOption<SolverOptions>{.name = "coupling_relaxation",
                               .rule = half_open_unit_rule,
                               .member = &SolverOptions::coupling_relaxation},
    FloatOption<SolverOptions>{.name = "neighbour_correction_tolerance",
                               .rule = open_unit_rule,
                               .member = &SolverOptions::neighbour_correction_tolerance},
};

constexpr std::array solver_integer_options{
    IntegerOption<SolverOptions>{.name = "inner_iteration_limit",
                                 .member = &SolverOptions::inner_iteration_limit},
    IntegerOption<SolverOptions>{.name = "outer_iteration_limit",
                                 .member = &SolverOptions::outer_iteration_limit},
    IntegerOption<SolverOptions>{.name = "nodal_update_period",
                                 .member = &SolverOptions::nodal_update_period},
    IntegerOption<SolverOptions>{.name = "cusping_meshes",
                                 .member = &SolverOptions::cusping_meshes},
};

constexpr std::array coupling_float_options{
    FloatOption<CouplingOptions>{.name = "field_tolerance",
                                 .rule = positive_rule,
                                 .member = &CouplingOptions::field_tolerance},
    FloatOption<CouplingOptions>{.name = "fuel_rod_tolerance",
                                 .rule = positive_rule,
                                 .member = &CouplingOptions::fuel_rod_tolerance_k},
    FloatOption<CouplingOptions>{.name = "channel_tolerance",
                                 .rule = positive_rule,
                                 .member = &CouplingOptions::channel_tolerance},
    FloatOption<CouplingOptions>{.name = "power_relaxation",
                                 .rule = half_open_unit_rule,
                                 .member = &CouplingOptions::power_relaxation},
    FloatOption<CouplingOptions>{.name = "friction_coefficient",
                                 .rule = positive_rule,
                                 .member = &CouplingOptions::friction_coefficient},
    FloatOption<CouplingOptions>{.name = "friction_exponent",
                                 .rule = non_negative_rule,
                                 .member = &CouplingOptions::friction_exponent},
    FloatOption<CouplingOptions>{.name = "direct_heating_fraction",
                                 .rule = zero_to_one_open_rule,
                                 .member = &CouplingOptions::direct_heating_fraction},
    FloatOption<CouplingOptions>{.name = "doppler_weight",
                                 .rule = zero_to_one_closed_rule,
                                 .member = &CouplingOptions::doppler_weight},
};

// The float64 options of the critical boron search (§8): their rules and members.
constexpr std::array critical_boron_float_options{
    FloatOption<CriticalBoronOptions>{.name = "target_eigenvalue",
                                      .rule = positive_rule,
                                      .member = &CriticalBoronOptions::target_eigenvalue},
    FloatOption<CriticalBoronOptions>{.name = "boron_worth_estimate",
                                      .rule = positive_rule,
                                      .member = &CriticalBoronOptions::worth_estimate},
    FloatOption<CriticalBoronOptions>{.name = "boron_step_limit",
                                      .rule = positive_rule,
                                      .member = &CriticalBoronOptions::step_limit_ppm},
    FloatOption<CriticalBoronOptions>{.name = "boron_tolerance",
                                      .rule = positive_rule,
                                      .member = &CriticalBoronOptions::tolerance_ppm},
};

constexpr std::array coupling_integer_options{
    IntegerOption<CouplingOptions>{.name = "pellet_rings",
                                   .member = &CouplingOptions::pellet_rings},
    IntegerOption<CouplingOptions>{.name = "clad_rings", .member = &CouplingOptions::clad_rings},
};

// Each float64 option of `table` present in `group` (§8): a finite value its rule holds for is
// stored in its member; any other is reported and leaves the member unchanged.
template <typename Options, std::size_t Count>
void read_float_options(Reporter& reporter, const H5::Group& group, const std::string& path,
                        const std::array<FloatOption<Options>, Count>& table, Options& options) {
    for (const FloatOption<Options>& option : table) {
        const std::string name(option.name);
        if (!group.nameExists(name)) {
            continue;
        }
        const std::optional<double> value =
            read_float_scalar(reporter, group, path, name, std::nullopt);
        if (!value) {
            continue;
        }
        if (!option.rule.holds(*value)) {
            reporter.add(child_location(path, name),
                         std::format("value {} is not {}", *value, option.rule.text));
            continue;
        }
        options.*(option.member) = *value;
    }
}

// Each integer option of `table` present in `group` (§8): an integer at least 1 is stored in its
// member; any other is reported and leaves the member unchanged.
template <typename Options, std::size_t Count>
void read_integer_options(Reporter& reporter, const H5::Group& group, const std::string& path,
                          const std::array<IntegerOption<Options>, Count>& table,
                          Options& options) {
    for (const IntegerOption<Options>& option : table) {
        const std::string name(option.name);
        if (!group.nameExists(name)) {
            continue;
        }
        const std::optional<std::int64_t> value = read_integer_scalar(reporter, group, path, name);
        if (!value) {
            continue;
        }
        if (*value < minimum_iteration_count) {
            reporter.add(child_location(path, name), std::format("value {} is not at least {}",
                                                                 *value, minimum_iteration_count));
            continue;
        }
        options.*(option.member) = *value;
    }
}

// Check 8 (§8): the settings document. An absent member takes its default. The document's
// members are checked at check 3.
void read_settings(Reporter& reporter, const Document& settings, SolverOptions& options,
                   CouplingOptions& coupling, bool& allow_table_clamps,
                   CriticalBoronOptions& critical, PoisonOption& poison) {
    if (!settings.root) {
        return;
    }
    const H5::Group& group = *settings.root;
    read_named_choice(reporter, group, settings.root_path, "kernel",
                      std::array{KernelChoice::finite_difference, KernelChoice::nem,
                                 KernelChoice::anm, KernelChoice::hybrid},
                      kernel_choice_name, "finite_difference, nem, anm or hybrid", options.kernel);
    read_named_choice(reporter, group, settings.root_path, "transverse_leakage",
                      std::array{TransverseLeakage::quadratic, TransverseLeakage::flat},
                      transverse_leakage_name, "quadratic or flat", options.transverse_leakage);
    read_named_choice(reporter, group, settings.root_path, "wielandt_shift_rule",
                      std::array{WielandtShiftRule::safeguarded, WielandtShiftRule::parcs},
                      wielandt_shift_rule_name, "safeguarded or parcs",
                      options.wielandt_shift_rule);
    read_float_options(reporter, group, settings.root_path, solver_float_options, options);
    read_integer_options(reporter, group, settings.root_path, solver_integer_options, options);
    read_flag(reporter, group, settings.root_path, "adjoint", options.adjoint);
    read_flag(reporter, group, settings.root_path, "neighbour_correction",
              options.neighbour_correction);
    read_flag(reporter, group, settings.root_path, "cusping_correction",
              options.cusping_correction);
    read_flag(reporter, group, settings.root_path, "allow_table_clamps", allow_table_clamps);
    read_flag(reporter, group, settings.root_path, "feedback", coupling.feedback);
    read_named_choice(reporter, group, settings.root_path, "initial_power_shape",
                      std::array{InitialPowerShape::cosine, InitialPowerShape::flat},
                      initial_power_shape_name, "cosine or flat", coupling.initial_power_shape);
    read_named_choice(
        reporter, group, settings.root_path, "inlet_flow_split",
        std::array{th::InletFlowSplit::equal_pressure_drop, th::InletFlowSplit::uniform_mass_flux},
        inlet_flow_split_name, "equal_pressure_drop or uniform_mass_flux",
        coupling.inlet_flow_split);
    read_float_options(reporter, group, settings.root_path, coupling_float_options, coupling);
    read_integer_options(reporter, group, settings.root_path, coupling_integer_options, coupling);
    read_flag(reporter, group, settings.root_path, "critical_boron_search", critical.search);
    read_float_options(reporter, group, settings.root_path, critical_boron_float_options, critical);
    read_named_choice(
        reporter, group, settings.root_path, "xenon_samarium",
        std::array{PoisonOption::none, PoisonOption::equilibrium, PoisonOption::input},
        poison_option_name, "none, equilibrium or input", poison);
}

// The heated length of the core, from the same sum as its channels; nullopt without a usable
// description.
std::optional<double>
heated_length_m(const ReactorDescription& reactor,
                const std::optional<ThermalHydraulicDescription>& hydraulics) {
    if (!hydraulics) {
        return std::nullopt;
    }
    double length = 0.0;
    for (std::size_t k = hydraulics->first_heated_layer; k <= hydraulics->last_heated_layer; ++k) {
        length += units::metres_from_centimetres(reactor.width_z_cm[k]);
    }
    return length;
}

// The positions of the `count` rod banks, or nullopt when one is unusable or the count unknown (0).
std::optional<std::vector<double>>
all_positions(const std::vector<std::optional<double>>& bank_positions, std::size_t count) {
    std::vector<double> positions;
    positions.reserve(bank_positions.size());
    for (const std::optional<double>& position : bank_positions) {
        if (position) {
            positions.push_back(*position);
        }
    }
    if (count == 0 || positions.size() != count) {
        return std::nullopt;
    }
    return positions;
}

// The rod banks as the schedules need them (§9): none without bank groups, and an unknown count
// when the groups are unusable.
ScheduleBanks schedule_banks(bool rod_banks_present, const RodBankReading& reading) {
    ScheduleBanks banks;
    if (!rod_banks_present) {
        banks.count = 0;
    } else if (reading.count > 0) {
        banks.count = reading.count;
    }
    banks.maximum_step.reserve(reading.banks.size());
    for (const RodBankRead& bank : reading.banks) {
        banks.maximum_step.push_back(
            bank.maximum_known ? std::optional<double>(bank.bank.maximum_step) : std::nullopt);
    }
    return banks;
}

// nullopt without a usable description.
std::optional<bool> has_bypass(const std::optional<ThermalHydraulicDescription>& hydraulics) {
    if (!hydraulics) {
        return std::nullopt;
    }
    return hydraulics->bypass_fraction > 0.0;
}

} // namespace

// The search range of the critical boron search (§7): the largest first point and the smallest
// last point of the boron axes of the composition sets the compositions bind. Sets without a boron
// axis are not counted; nullopt when none has one.
std::optional<std::array<double, 2>>
boron_search_range(const NodalLibrary& library, std::span<const BoundComposition> compositions) {
    std::optional<std::array<double, 2>> range;
    for (const BoundComposition& composition : compositions) {
        const CompositionSet& set = library.composition_sets[composition.set];
        const auto boron = std::ranges::find(set.axes, StateAxis::boron, &AxisPoints::axis);
        if (boron == set.axes.end()) {
            continue;
        }
        const std::array<double, 2> ends{boron->points.front(), boron->points.back()};
        if (!range) {
            range = ends;
        } else {
            (*range)[0] = std::max((*range)[0], ends[0]);
            (*range)[1] = std::min((*range)[1], ends[1]);
        }
    }
    return range;
}

std::string_view input_document_name(InputDocument document) {
    return document_names[index_of(document)];
}

namespace {

bool is_problem_file(Reporter& reporter, const std::filesystem::path& file) {
    std::error_code error;
    if (!std::filesystem::is_regular_file(file, error)) {
        reporter.add("/", "the file does not exist or is not a regular file");
        return false;
    }
    if (!H5::H5File::isHdf5(file.string())) {
        reporter.add("/", "the file is not an HDF5 file");
        return false;
    }
    return true;
}

bool has_known_version(Reporter& reporter, const H5::H5File& h5) {
    const auto version = read_integer_attribute(reporter, h5, "/", "format_version");
    if (version && *version != supported_format_version) {
        reporter.add("/@format_version",
                     std::format("format version {} is not supported; this engine reads version {}",
                                 *version, supported_format_version));
    }
    return version && *version == supported_format_version;
}

} // namespace

std::expected<Problem, Diagnostics> load_problem(const std::filesystem::path& file) {
    Reporter reporter(file.string());
    H5::Exception::dontPrint();
    try {
        if (!is_problem_file(reporter, file)) {
            return std::unexpected(reporter.take());
        }
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        const H5::Group root = h5.openGroup("/");
        ProblemInput input;
        input.file = file;

        if (!has_known_version(reporter, h5)) {
            return std::unexpected(reporter.take());
        }

        // Check 3: the root members, then the documents (§2).
        check_members(reporter, root, "", document_names, true);
        std::array<std::optional<H5::H5File>, input_document_count> linked_files;
        const Document reactor =
            open_document(reporter, root, file, InputDocument::reactor, linked_files);
        const Document operating =
            open_document(reporter, root, file, InputDocument::operating_state, linked_files);
        const Document control_signals =
            open_document(reporter, root, file, InputDocument::control_signals, linked_files);
        const Document settings =
            open_document(reporter, root, file, InputDocument::settings, linked_files);
        const Document plant =
            open_document(reporter, root, file, InputDocument::plant, linked_files);

        // Checks 3 to 7: the reactor document, reported in its own file.
        Reporter reactor_reporter(reactor.file.string());
        const ReactorGroups groups = open_reactor_groups(reactor_reporter, reactor);
        const std::optional<std::size_t> composition_count =
            input_composition_count(groups.compositions);
        const GeometryUsability geometry = read_geometry(
            reactor_reporter, groups.geometry, child_location(reactor.root_path, "geometry"),
            composition_count, input.reactor);
        const bool exterior_required =
            geometry.map && input.reactor.node_count() < input.reactor.position_count();
        read_boundary_conditions(reactor_reporter, groups.boundary_conditions,
                                 child_location(reactor.root_path, "boundary_conditions"),
                                 exterior_required, input.reactor);
        std::optional<NodalLibrary> library;
        read_library(reactor_reporter, groups.library, child_location(reactor.root_path, "library"),
                     reactor.file, input.binding, library);
        // The rod banks are read before the compositions: the rodded compositions they name are
        // used compositions (§5, §6a). Their diagnostics are reported at check 10.
        const bool rod_banks_present = reactor.root && reactor.root->nameExists("rod_banks");
        Reporter rod_reporter(reactor.file.string());
        const RodBankReading rod_reading =
            read_rod_banks(rod_reporter, reactor, geometry, input.reactor, composition_count);
        std::vector<RodBank> rod_bank_values;
        rod_bank_values.reserve(rod_reading.banks.size());
        for (const RodBankRead& bank : rod_reading.banks) {
            rod_bank_values.push_back(bank.bank);
        }
        const std::vector<std::optional<BoundComposition>> bound =
            read_compositions(reactor_reporter, groups.compositions,
                              child_location(reactor.root_path, "compositions"), library, geometry,
                              input.reactor, input.binding, rod_bank_values);
        reporter.append(reactor_reporter.take());

        // Check 8 (§8): the settings document, read first since `feedback` selects the document
        // members that follow.
        Reporter settings_reporter(settings.file.string());
        read_settings(settings_reporter, settings, input.solver_options, input.coupling_options,
                      input.allow_table_clamps, input.critical_boron, input.xenon_samarium);
        reporter.append(settings_reporter.take());

        // Check 9 (§6): the thermal-hydraulic description, in the reactor document's file.
        Reporter th_reporter(reactor.file.string());
        input.thermal_hydraulics = read_thermal_hydraulics(
            th_reporter, reactor, geometry, input.reactor, input.coupling_options.feedback);
        reporter.append(th_reporter.take());

        // Check 10 (§6a): the rod banks, reported in the reactor document's file. They are set
        // when every bank is usable, which holds whenever the problem has no diagnostics.
        const bool rod_banks_usable =
            !rod_reading.banks.empty() &&
            std::ranges::all_of(rod_reading.banks,
                                [](const RodBankRead& bank) { return bank.usable; });
        reporter.append(rod_reporter.take());
        if (rod_banks_usable) {
            input.rod_banks = rod_bank_values;
        }

        // Check 11 (§7): the operating state document.
        Reporter state_reporter(operating.file.string());
        std::optional<double> start_boron;
        const bool power_held = asks_held_power(settings);
        const bool boron_searched = input.critical_boron.search || power_held;
        const NodeValues node_values = read_operating_state(
            state_reporter, operating, geometry, input.reactor, input.coupling_options.feedback,
            boron_searched, input.xenon_samarium, asks_moving_poisons(settings),
            input.operating_state, start_boron);
        reporter.append(state_reporter.take());

        // Check 12 (§9): the control signals document. Its positions are checked against the
        // bounds of the banks (check 10); the positions are used only when all of them are usable.
        const std::filesystem::path& control_file =
            control_signals.file.empty() ? file : control_signals.file;
        Reporter control_reporter(control_file.string());
        const std::vector<std::optional<double>> bank_positions = read_rod_bank_positions(
            control_reporter, root, control_signals, rod_banks_present, rod_reading);
        reporter.append(control_reporter.take());
        const std::optional<std::vector<double>> rod_positions =
            all_positions(bank_positions, rod_reading.count);
        if (rod_positions) {
            input.control_signals.rod_bank_position = *rod_positions;
        }

        // Check 13 (§7 library coverage): the rodded compositions are checked at the nodes they
        // take part at (§6a), when the banks, their positions and the geometry are usable.
        std::optional<RodWeights> rods;
        if (rod_banks_usable && rod_positions && geometry.widths && geometry.map &&
            composition_count) {
            rods = rod_weights(input.reactor, input.rod_banks, *rod_positions);
        }
        Reporter coverage_reporter(operating.file.string());
        check_library_coverage(coverage_reporter, operating, node_values, input.allow_table_clamps,
                               boron_searched, library, bound, input.reactor, rods);
        reporter.append(coverage_reporter.take());

        // Check 14 (§7, §10 item 14): the critical boron search, reported in the settings and the
        // operating state documents.
        std::optional<std::vector<BoundComposition>> compositions = resolved_compositions(bound);
        Reporter range_reporter(settings.file.string());
        Reporter start_reporter(operating.file.string());
        if (boron_searched) {
            const std::string setting = child_location(
                settings.root_path,
                input.critical_boron.search ? "critical_boron_search" : "transient/power_control");
            check_critical_boron_search(range_reporter, setting, start_reporter, operating,
                                        start_boron, library, compositions);
        }
        reporter.append(range_reporter.take());
        reporter.append(start_reporter.take());

        // Check 15 (§8, §10 item 15): the poison data of the composition sets, when a poison option
        // is set; reported in the settings document.
        Reporter poison_reporter(settings.file.string());
        check_poison_data(poison_reporter, settings, input.xenon_samarium,
                          asks_moving_poisons(settings), library, compositions);
        reporter.append(poison_reporter.take());

        // Check 16 (§4, §10 item 16): the library albedo, reported in the reactor document.
        Reporter albedo_reporter(reactor.file.string());
        check_library_albedo(albedo_reporter, reactor, geometry.map, input.reactor, library,
                             compositions);
        reporter.append(albedo_reporter.take());

        // Check 19 (§8, §10 item 19): the neighbour correction, reported in the settings document.
        Reporter neighbour_reporter(settings.file.string());
        check_neighbour_correction(neighbour_reporter, settings, geometry.map, library,
                                   compositions, input.reactor, input.solver_options);
        reporter.append(neighbour_reporter.take());

        if (rod_banks_usable || !rod_banks_present) {
            Reporter cusping_reporter(settings.file.string());
            check_cusping_correction(cusping_reporter, settings, input.rod_banks,
                                     input.solver_options);
            reporter.append(cusping_reporter.take());
        }

        // Check 17 (§8.1, §10 item 17): the transient group, reported in the settings document.
        Reporter transient_reporter(settings.file.string());
        input.transient =
            read_transient(transient_reporter, settings, input, library, compositions);
        reporter.append(transient_reporter.take());

        // Check 18 (§9, §10 item 18): the schedules, reported in the control signals document.
        Reporter schedule_reporter(control_file.string());
        const bool transient_present = settings.root && settings.root->nameExists("transient");
        input.control_signals.schedules = read_schedules(
            schedule_reporter, control_signals, transient_present, power_held,
            plant.root.has_value(), schedule_banks(rod_banks_present, rod_reading), bank_positions);
        if (geometry.widths && geometry.map) {
            check_boron_schedule(schedule_reporter, control_signals, input, library, compositions);
        }
        reporter.append(schedule_reporter.take());

        // Check 20 (§9a, §10 item 20): the plant document.
        Reporter plant_reporter(plant.file.string());
        input.loop_network =
            read_plant(plant_reporter, plant, input.coupling_options.feedback, power_held,
                       heated_length_m(input.reactor, input.thermal_hydraulics),
                       has_bypass(input.thermal_hydraulics),
                       input.operating_state.core_conditions.transform(
                           [](const CoreConditions& core) { return core.system_pressure_pa; }));
        reporter.append(plant_reporter.take());
        Reporter pump_reporter(control_file.string());
        input.control_signals.pumps_at_rest = read_pumps_at_rest(
            pump_reporter, control_signals, plant.root.has_value(), input.loop_network);
        read_pump_schedules(pump_reporter, control_signals, transient_present, input.loop_network,
                            input.control_signals.pumps_at_rest,
                            input.control_signals.schedules.pumps);
        read_pressurizer_schedules(pump_reporter, control_signals, transient_present,
                                   input.loop_network, input.control_signals.schedules);
        read_charging_schedules(pump_reporter, control_signals, transient_present,
                                input.loop_network, input.control_signals.schedules);
        check_heaters_of_full_vessel(pump_reporter, control_signals, transient_present,
                                     input.loop_network);
        read_letdown_schedules(pump_reporter, control_signals, transient_present,
                               input.loop_network, input.control_signals.schedules);

        read_part_schedules(pump_reporter, control_signals, transient_present, input.loop_network,
                            input.control_signals.schedules.parts);
        read_steam_schedules(pump_reporter, control_signals, transient_present, input.loop_network,
                             input.control_signals.schedules);
        reporter.append(pump_reporter.take());

        if (reporter.count() > 0) {
            return std::unexpected(reporter.take());
        }
        input.document_files = {reactor.file, operating.file, control_signals.file, settings.file,
                                plant.file};
        NTS_ASSERT(library && compositions,
                   "a problem without diagnostics lacks its library or compositions");
        std::vector<double> ratios;
        if (input.transient) {
            ratios = delayed_fraction_ratios(*library, *compositions,
                                             input.transient->delayed_fractions);
        }
        return Problem{.input = std::move(input),
                       .library = std::move(*library),
                       .compositions = std::move(*compositions),
                       .delayed_fraction_ratio = std::move(ratios)};
    } catch (const H5::Exception& exception) {
        reporter.add("/", std::format("HDF5 error in {}: {}", exception.getFuncName(),
                                      exception.getDetailMsg()));
        return std::unexpected(reporter.take());
    }
}

bool is_plant_problem(const std::filesystem::path& file) {
    H5::Exception::dontPrint();
    try {
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        return h5.nameExists("plant") && !h5.nameExists("reactor");
    } catch (const H5::Exception&) {
        return false;
    }
}

std::expected<PlantProblem, Diagnostics> load_plant_problem(const std::filesystem::path& file) {
    Reporter reporter(file.string());
    H5::Exception::dontPrint();
    try {
        if (!is_problem_file(reporter, file)) {
            return std::unexpected(reporter.take());
        }
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        const H5::Group root = h5.openGroup("/");
        if (!has_known_version(reporter, h5)) {
            return std::unexpected(reporter.take());
        }
        check_members(reporter, root, "", document_names, true);
        std::array<std::optional<H5::H5File>, input_document_count> linked_files;
        const Document control =
            open_document(reporter, root, file, InputDocument::control_signals, linked_files);
        const Document settings =
            open_document(reporter, root, file, InputDocument::settings, linked_files);
        const Document plant =
            open_document(reporter, root, file, InputDocument::plant, linked_files);
        if (root.nameExists("operating_state")) {
            reporter.add("/operating_state", "a plant without a reactor has no operating state");
        }
        constexpr std::array<std::string_view, 2> control_members{"pumps_at_rest", "schedules"};
        constexpr std::array<std::string_view, 1> own_settings{"transient"};
        constexpr std::array<std::string_view, 4> own_schedules{"pumps", "valves", "heaters",
                                                                "water_sources"};
        const auto refuse_others = [&](const std::filesystem::path& where, const H5::Group& group,
                                       const std::string& path,
                                       std::span<const std::string_view> allowed) {
            Reporter own(where.string());
            for (const std::string& name : member_names(group)) {
                if (!std::ranges::contains(allowed, name)) {
                    own.add(child_location(path, name), "needs a reactor");
                }
            }
            reporter.append(own.take());
        };
        if (control.root) {
            refuse_others(control.file, *control.root, control.root_path, control_members);
            if (is_child(*control.root, "schedules", H5O_TYPE_GROUP)) {
                refuse_others(control.file, control.root->openGroup("schedules"),
                              child_location(control.root_path, "schedules"), own_schedules);
            }
        }
        if (settings.root) {
            refuse_others(settings.file, *settings.root, settings.root_path, own_settings);
        }

        Reporter plant_reporter(plant.file.string());
        std::optional<plant::LoopNetwork> network = read_plant_alone(plant_reporter, plant);
        reporter.append(plant_reporter.take());
        Reporter settings_reporter(settings.file.string());
        PlantProblem problem;
        problem.file = file;
        problem.transient = read_plant_transient(settings_reporter, settings);
        reporter.append(settings_reporter.take());
        Reporter control_reporter(control.file.string());
        const bool transient_present = settings.root && settings.root->nameExists("transient");
        if (control.root && control.root->nameExists("schedules") && !transient_present) {
            control_reporter.add(child_location(control.root_path, "schedules"),
                                 "schedules need the transient group of the settings");
        }
        problem.pumps_at_rest = read_pumps_at_rest(control_reporter, control, true, network);
        read_pump_schedules(control_reporter, control, transient_present, network,
                            problem.pumps_at_rest, problem.schedules.pumps);
        read_part_schedules(control_reporter, control, transient_present, network,
                            problem.schedules.parts);
        reporter.append(control_reporter.take());
        if (reporter.count() > 0) {
            return std::unexpected(reporter.take());
        }
        NTS_ASSERT(network.has_value(), "a plant problem without diagnostics has its network");
        problem.network = std::move(*network);
        problem.document_files[index_of(InputDocument::control_signals)] = control.file;
        problem.document_files[index_of(InputDocument::settings)] = settings.file;
        problem.document_files[index_of(InputDocument::plant)] = plant.file;
        return problem;
    } catch (const H5::Exception& exception) {
        reporter.add("/", std::format("HDF5 error in {}: {}", exception.getFuncName(),
                                      exception.getDetailMsg()));
        return std::unexpected(reporter.take());
    }
}

} // namespace nts
