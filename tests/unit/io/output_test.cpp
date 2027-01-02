// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/build_info.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/output.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <gtest/gtest.h>

#include <H5Cpp.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "test_directory.hpp"

namespace {

// Test reactor: 3 x 2 x 2 positions, position 11 = [z=1][y=1][x=2] excluded, 11 nodes.
constexpr std::size_t excluded_position = 11;
constexpr std::size_t position_count = 12;
// The documents before the plant share two arrays in the output.
constexpr auto plant_document = static_cast<std::size_t>(nts::InputDocument::plant);

using nts::test::TestDirectory;

nts::ReactorDescription test_reactor() {
    std::array<nts::BoundaryCondition, nts::face_count> faces{};
    faces.fill(nts::test::boundary(nts::BoundaryKind::reflective));
    return nts::test::make_reactor({1.0, 1.0, 1.0}, {1.0, 1.0}, {1.0, 1.0}, faces, {},
                                   {excluded_position});
}

nts::ConvergenceState converged_state() {
    nts::ConvergenceState convergence;
    convergence.converged = true;
    convergence.outer_iterations = 12;
    convergence.inner_iterations = 34;
    convergence.nodal_updates = 2;
    convergence.skipped_face_updates = 7;
    convergence.dominance_loss_faces = 3;
    convergence.eigenvalue_change = 2.5e-7;
    convergence.fission_source_l2_change = 3.0e-6;
    convergence.fission_source_linf_change = 4.0e-5;
    convergence.residual = 5.0e-9;
    convergence.coupling_correction_change = 0.0;
    return convergence;
}

nts::SteadyState test_state(const nts::ReactorDescription& reactor) {
    nts::SteadyState state;
    state.k_eff = 1.2345678901;
    const std::size_t nodes = reactor.node_count();
    state.flux.assign(nts::energy_group_count * nodes, 0.0);
    state.power_w.assign(nodes, 0.0);
    state.volume_cm3.assign(nodes, 0.0);
    for (std::size_t node = 0; node < nodes; ++node) {
        const auto index = static_cast<double>(node);
        state.power_w[node] = 10.0 + index;
        state.volume_cm3[node] = 2.0 + index;
        for (std::size_t group = 0; group < nts::energy_group_count; ++group) {
            state.flux[nts::unknown_index(node, group)] =
                (100.0 * static_cast<double>(group + 1)) + index;
        }
    }
    state.convergence = converged_state();
    return state;
}

// An adjoint solve of the test state: k_eff 1.1, the convergence of converged_state() with 7 outer
// iterations, and the flux of unknown u equal to 0.5 + u.
nts::AdjointSolution test_adjoint(const nts::ReactorDescription& reactor) {
    nts::AdjointSolution adjoint;
    adjoint.k_eff = 1.1;
    adjoint.convergence = converged_state();
    adjoint.convergence.outer_iterations = 7;
    adjoint.convergence.residual = 6.0e-9;
    adjoint.convergence.non_positive_flux_entries = 5;
    adjoint.convergence.smallest_flux_ratio = -2.5e-3;
    adjoint.flux.resize(nts::energy_group_count * reactor.node_count());
    for (std::size_t index = 0; index < adjoint.flux.size(); ++index) {
        adjoint.flux[index] = 0.5 + static_cast<double>(index);
    }
    return adjoint;
}

nts::SteadyState test_state_with_adjoint(const nts::ReactorDescription& reactor) {
    nts::SteadyState state = test_state(reactor);
    state.adjoint = test_adjoint(reactor);
    return state;
}

nts::RunRecord test_record(const nts::SteadyState& state, const nts::ClampCounts& clamp_counts) {
    nts::RunRecord record;
    record.options = nts::test::verification_options();
    record.allow_table_clamps = false;
    record.convergence = state.convergence;
    if (state.adjoint) {
        record.adjoint_convergence = state.adjoint->convergence;
    }
    record.clamp_counts = clamp_counts;
    record.classification = nts::classify_run(state.convergence, record.adjoint_convergence,
                                              record.options.outer_iteration_limit, clamp_counts);
    record.problem_input = {.file = "/cases/problem.yaml", .sha256 = std::string(64, 'b')};
    for (std::size_t document = 0; document < plant_document; ++document) {
        record.documents[document] = {.file =
                                          "/cases/document_" + std::to_string(document) + ".yaml",
                                      .sha256 = std::string(64, static_cast<char>('c' + document))};
    }
    record.library = {.file = "/cases/library.h5", .sha256 = std::string(64, 'd')};
    record.build = nts::build_info();
    record.wall_time_s = 1.5;
    record.solve_wall_time_s = 0.75;
    record.threads = 3;
    return record;
}

// The node states of the test reactor, one per node, each value distinct so that scattering is
// checked.
std::vector<nts::NodeState> test_node_states(const nts::ReactorDescription& reactor) {
    std::vector<nts::NodeState> states(reactor.node_count());
    for (std::size_t node = 0; node < states.size(); ++node) {
        const auto index = static_cast<double>(node);
        states[node] = {.doppler_temperature_k = 900.0 + index,
                        .moderator_density_kg_m3 = 700.0 + index,
                        .moderator_temperature_k = 560.0 + index,
                        .boron_ppm = 1000.0 + index};
    }
    return states;
}

// The layout of a two-channel core on the test reactor: channels at positions 0 and 4, that is
// at (i, j) = (0, 0) and (1, 1).
nts::couple::CoreLayout test_layout() {
    nts::couple::CoreLayout layout;
    layout.channel_positions = {0, 4};
    return layout;
}

// Thermal-hydraulic results of the test layout with the values the output tests check. The
// bypass holds counts that the channel sums and maxima must include.
nts::couple::ThermalHydraulicState test_thermal(const nts::ReactorDescription& reactor) {
    nts::couple::ThermalHydraulicState thermal;
    const std::size_t nodes = reactor.node_count();
    thermal.node_states = test_node_states(reactor);
    thermal.centreline_temperature_k.resize(nodes);
    thermal.fuel_surface_temperature_k.resize(nodes);
    thermal.clad_surface_temperature_k.resize(nodes);
    for (std::size_t node = 0; node < nodes; ++node) {
        const auto index = static_cast<double>(node);
        thermal.centreline_temperature_k[node] = 1000.0 + index;
        thermal.fuel_surface_temperature_k[node] = 900.0 + index;
        thermal.clad_surface_temperature_k[node] = 600.0 + index;
    }
    nts::th::FlowDistributionSolution& flow = thermal.flow;
    flow.mass_flow_kg_per_s = {2.0, 3.0};
    flow.channels.resize(2);
    flow.channels[0].edge_enthalpy_j_per_kg = {1.0e6, 1.6e6};
    flow.channels[0].pressure_drop_pa = 1.0e4;
    flow.channels[0].sweeps = 3;
    flow.channels[0].last_pressure_change_pa = 0.5;
    flow.channels[0].out_of_range.friction = 1;
    flow.channels[0].two_phase_cells = 3;
    flow.channels[0].nucleate_boiling_cells = 2;
    flow.channels[1].edge_enthalpy_j_per_kg = {1.0e6, 1.7e6};
    flow.channels[1].pressure_drop_pa = 1.1e4;
    flow.channels[1].sweeps = 3;
    flow.channels[1].last_pressure_change_pa = -0.25;
    flow.channels[1].out_of_range.friction = 1;
    flow.channels[1].out_of_range.dittus_boelter = 2;
    flow.bypass_mass_flow_kg_per_s = 0.25;
    nts::th::ChannelSolution& bypass = flow.bypass.emplace();
    bypass.edge_enthalpy_j_per_kg = {1.0e6, 1.0e6};
    bypass.sweeps = 4;
    bypass.last_pressure_change_pa = -3.0;
    bypass.out_of_range.friction = 2;
    bypass.out_of_range.thom = 1;
    bypass.two_phase_cells = 5;
    bypass.nucleate_boiling_cells = 1;
    flow.core_pressure_drop_pa = 4.0e4;
    flow.iterations = 6;
    flow.last_relative_flow_change = 2.0e-7;
    flow.pressure_drop_spread = 1.5e-3;
    thermal.fuel_rod_iterations = 4;
    thermal.fuel_rod_temperature_change_k = 0.02;
    thermal.uo2_clamped_rings = 1;
    thermal.zircaloy_clamped_rings = 2;
    thermal.inlet_enthalpy_j_per_kg = 1.0e6;
    thermal.node_power_w = 2.0e7;
    thermal.coolant_heat_w = 2.02e7;
    return thermal;
}

// Writes the output of a feedback 0 run, with the stated node states of the test reactor.
std::expected<void, std::string> write_test(const std::filesystem::path& file,
                                            const nts::ReactorDescription& reactor,
                                            const nts::SteadyState& state,
                                            const nts::RunRecord& record) {
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    return nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                             std::nullopt, std::nullopt);
}

// Writes the output of a feedback 1 run with the given layout and thermal-hydraulic results.
std::expected<void, std::string> write_coupled(const std::filesystem::path& file,
                                               const nts::ReactorDescription& reactor,
                                               const nts::SteadyState& state,
                                               const nts::RunRecord& record,
                                               const nts::couple::CoreLayout& layout,
                                               const nts::couple::ThermalHydraulicState& thermal) {
    const nts::ThermalHydraulicOutput output{.layout = layout, .state = thermal};
    return nts::write_output(file, reactor, state, thermal.node_states, record, output,
                             std::nullopt, std::nullopt, std::nullopt);
}

// Poison densities of the test reactor, one distinct value per node. Iodine and promethium are
// filled only with `equilibrium` (output contract §5).
nts::PoisonDensities test_poisons(const nts::ReactorDescription& reactor,
                                  nts::PoisonOption option) {
    nts::PoisonDensities poisons;
    const std::size_t nodes = reactor.node_count();
    poisons.xenon_per_cm3.resize(nodes);
    poisons.samarium_per_cm3.resize(nodes);
    for (std::size_t node = 0; node < nodes; ++node) {
        const auto index = static_cast<double>(node + 1);
        poisons.xenon_per_cm3[node] = 1.0e-7 * index;
        poisons.samarium_per_cm3[node] = 2.0e-7 * index;
    }
    if (option == nts::PoisonOption::equilibrium) {
        poisons.iodine_per_cm3.resize(nodes);
        poisons.promethium_per_cm3.resize(nodes);
        for (std::size_t node = 0; node < nodes; ++node) {
            const auto index = static_cast<double>(node + 1);
            poisons.iodine_per_cm3[node] = 3.0e-8 * index;
            poisons.promethium_per_cm3[node] = 4.0e-8 * index;
        }
    }
    return poisons;
}

// The record of a run with the poison option `option`: one poison update ran, skipped one node
// and changed the xenon density by 2.5e-6.
nts::RunRecord poisoned_record(const nts::SteadyState& state, nts::PoisonOption option) {
    nts::RunRecord record = test_record(state, {});
    record.xenon_samarium = option;
    record.convergence.poison_updates = 4;
    record.convergence.poison_update = {.skipped_nodes = 1, .xenon_density_change = 2.5e-6};
    return record;
}

// Writes the output of a feedback 0 run with the poison densities `poisons`, stated node states.
std::expected<void, std::string> write_poisoned(const std::filesystem::path& file,
                                                const nts::ReactorDescription& reactor,
                                                const nts::SteadyState& state,
                                                const nts::RunRecord& record,
                                                const nts::PoisonDensities& poisons) {
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    return nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                             std::nullopt, poisons);
}

std::int64_t int_attribute(const H5::H5Object& object, const char* name) {
    std::int64_t value = 0;
    object.openAttribute(name).read(H5::PredType::NATIVE_INT64, &value);
    return value;
}

std::string string_attribute(const H5::H5Object& object, const char* name) {
    const H5::Attribute attribute = object.openAttribute(name);
    H5std_string value;
    attribute.read(attribute.getDataType(), value);
    return value;
}

std::int64_t int_dataset(const H5::Group& group, const char* name) {
    std::int64_t value = 0;
    group.openDataSet(name).read(&value, H5::PredType::NATIVE_INT64);
    return value;
}

double double_dataset(const H5::Group& group, const char* name) {
    double value = 0.0;
    group.openDataSet(name).read(&value, H5::PredType::NATIVE_DOUBLE);
    return value;
}

std::string string_dataset(const H5::Group& group, const char* name) {
    const H5::DataSet dataset = group.openDataSet(name);
    H5std_string value;
    dataset.read(value, dataset.getDataType());
    return value;
}

std::vector<std::string> string_array(const H5::Group& group, const char* name, std::size_t count) {
    const H5::DataSet dataset = group.openDataSet(name);
    const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    type.setCset(H5T_CSET_UTF8); // the contract's character set; HDF5 will not convert ASCII
    std::vector<char*> pointers(count, nullptr);
    dataset.read(static_cast<void*>(pointers.data()), type);
    std::vector<std::string> values;
    values.reserve(count);
    for (const char* pointer : pointers) {
        values.emplace_back(pointer);
    }
    H5Dvlen_reclaim(type.getId(), dataset.getSpace().getId(), H5P_DEFAULT,
                    static_cast<void*>(pointers.data()));
    return values;
}

std::vector<double> double_array(const H5::Group& group, const char* name, std::size_t count) {
    std::vector<double> values(count, 0.0);
    group.openDataSet(name).read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::vector<std::int64_t> int_array(const H5::Group& group, const char* name, std::size_t count) {
    std::vector<std::int64_t> values(count, 0);
    group.openDataSet(name).read(values.data(), H5::PredType::NATIVE_INT64);
    return values;
}

std::vector<hsize_t> dims_of_space(const H5::DataSpace& space) {
    const int rank = space.getSimpleExtentNdims();
    std::vector<hsize_t> dims(static_cast<std::size_t>(rank));
    if (rank > 0) {
        space.getSimpleExtentDims(dims.data());
    }
    return dims;
}

std::vector<hsize_t> dims_of(const H5::DataSet& dataset) {
    return dims_of_space(dataset.getSpace());
}

// One member of the file: a group, a dataset or an attribute. A `units` attribute is not a
// member of its own; it is the `units` of the object it belongs to.
struct Member {
    std::string kind;
    std::string type; // "int64", "float64", "utf8", "other"; empty for a group
    std::vector<hsize_t> dims;
    std::optional<std::string> units;
};
using Members = std::map<std::string, Member>;

std::string child_path(const std::string& parent, const std::string& name) {
    return parent == "/" ? "/" + name : parent + "/" + name;
}

std::string type_label(const H5::DataType& type) {
    const H5T_class_t klass = type.getClass();
    if (klass == H5T_INTEGER && type.getSize() == 8 && H5Tget_sign(type.getId()) == H5T_SGN_2) {
        return "int64";
    }
    if (klass == H5T_FLOAT && type.getSize() == 8) {
        return "float64";
    }
    if (klass == H5T_STRING && H5Tis_variable_str(type.getId()) > 0 &&
        H5Tget_cset(type.getId()) == H5T_CSET_UTF8) {
        return "utf8";
    }
    return "other";
}

// Records the attributes of `object` (path `path`): `units` into `owner`, others as members.
void add_attributes(const H5::H5Object& object, const std::string& path, Member& owner,
                    Members& members) {
    const int count = object.getNumAttrs();
    for (int index = 0; index < count; ++index) {
        const H5::Attribute attribute = object.openAttribute(static_cast<unsigned int>(index));
        const std::string name = attribute.getName();
        if (name == "units") {
            owner.units = string_attribute(object, "units");
            continue;
        }
        Member member;
        member.kind = "attribute";
        member.type = type_label(attribute.getDataType());
        member.dims = dims_of_space(attribute.getSpace());
        members.emplace(std::format("{}@{}", path, name), std::move(member));
    }
}

void walk_group(const H5::Group& group, const std::string& path, Members& members);

void walk_dataset(const H5::DataSet& dataset, const std::string& path, Members& members) {
    Member member;
    member.kind = "dataset";
    member.type = type_label(dataset.getDataType());
    member.dims = dims_of(dataset);
    add_attributes(dataset, path, member, members);
    members.emplace(path, std::move(member));
}

// NOLINTNEXTLINE(misc-no-recursion): the HDF5 group tree is walked by recursion; its depth is 2.
void walk_group(const H5::Group& group, const std::string& path, Members& members) {
    Member member;
    member.kind = "group";
    add_attributes(group, path, member, members);
    if (path != "/") {
        members.emplace(path, std::move(member));
    }
    for (hsize_t index = 0; index < group.getNumObjs(); ++index) {
        const std::string name = group.getObjnameByIdx(index);
        const std::string child = child_path(path, name);
        const H5G_obj_t type = group.getObjTypeByIdx(index);
        if (type == H5G_GROUP) {
            walk_group(group.openGroup(name), child, members);
        } else if (type == H5G_DATASET) {
            walk_dataset(group.openDataSet(name), child, members);
        } else {
            Member other;
            other.kind = "other";
            members.emplace(child, std::move(other));
        }
    }
}

void add_member(Members& table, std::string path, std::string kind, std::string type,
                std::vector<hsize_t> dims = {}, std::optional<std::string> units = std::nullopt) {
    table.emplace(std::move(path), Member{.kind = std::move(kind),
                                          .type = std::move(type),
                                          .dims = std::move(dims),
                                          .units = std::move(units)});
}

// Output contract §6: the datasets of convergence/ (or adjoint_convergence/) under `group`.
void add_convergence_members(Members& table, const std::string& group) {
    add_member(table, group, "group", "");
    add_member(table, group + "/converged", "dataset", "int64");
    add_member(table, group + "/outer_iterations", "dataset", "int64");
    add_member(table, group + "/inner_iterations", "dataset", "int64");
    add_member(table, group + "/nodal_updates", "dataset", "int64");
    add_member(table, group + "/skipped_face_updates", "dataset", "int64");
    add_member(table, group + "/dominance_loss_faces", "dataset", "int64");
    add_member(table, group + "/eigenvalue_change", "dataset", "float64", {}, "1");
    add_member(table, group + "/fission_source_l2_change", "dataset", "float64", {}, "1");
    add_member(table, group + "/fission_source_linf_change", "dataset", "float64", {}, "1");
    add_member(table, group + "/residual", "dataset", "float64", {}, "1");
    add_member(table, group + "/coupling_correction_change", "dataset", "float64", {}, "1");
    add_member(table, group + "/largest_coupling_correction_ratio", "dataset", "float64", {}, "1");
    add_member(table, group + "/eigenvalue_lower_bound", "dataset", "float64", {}, "1");
    add_member(table, group + "/eigenvalue_upper_bound", "dataset", "float64", {}, "1");
    add_member(table, group + "/eigenvalue_bracket_proven", "dataset", "int64");
    add_member(table, group + "/non_positive_flux_entries", "dataset", "int64");
}

// Output contract §3-§6, format version 3: every member, both ways. `feedback` selects the
// coupled members. Written for the test reactor (nz = 2, ny = 2, nx = 3).
Members contract_members(bool with_adjoint, bool feedback,
                         nts::PoisonOption poisons = nts::PoisonOption::none) {
    Members table;
    add_member(table, "/@format_version", "attribute", "int64");

    add_member(table, "/eigenvalue", "group", "");
    add_member(table, "/eigenvalue/k_eff", "dataset", "float64", {}, "1");
    if (with_adjoint) {
        add_member(table, "/eigenvalue/adjoint_k_eff", "dataset", "float64", {}, "1");
        add_member(table, "/eigenvalue/adjoint_eigenvalue_difference", "dataset", "float64", {},
                   "1");
    }

    add_member(table, "/fields", "group", "");
    add_member(table, "/fields/flux", "dataset", "float64", {2, 2, 2, 3}, "cm^-2 s^-1");
    add_member(table, "/fields/power", "dataset", "float64", {2, 2, 3}, "W");
    add_member(table, "/fields/power_density", "dataset", "float64", {2, 2, 3}, "W cm^-3");
    if (with_adjoint) {
        add_member(table, "/fields/adjoint_flux", "dataset", "float64", {2, 2, 2, 3}, "1");
    }
    add_member(table, "/fields/doppler_temperature", "dataset", "float64", {2, 2, 3}, "K");
    add_member(table, "/fields/moderator_temperature", "dataset", "float64", {2, 2, 3}, "K");
    add_member(table, "/fields/moderator_density", "dataset", "float64", {2, 2, 3}, "kg m^-3");
    add_member(table, "/fields/boron", "dataset", "float64", {2, 2, 3}, "ppm");
    if (poisons != nts::PoisonOption::none) {
        add_member(table, "/fields/xenon_density", "dataset", "float64", {2, 2, 3}, "cm^-3");
        add_member(table, "/fields/samarium_density", "dataset", "float64", {2, 2, 3}, "cm^-3");
    }
    if (poisons == nts::PoisonOption::equilibrium) {
        add_member(table, "/fields/iodine_density", "dataset", "float64", {2, 2, 3}, "cm^-3");
        add_member(table, "/fields/promethium_density", "dataset", "float64", {2, 2, 3}, "cm^-3");
    }
    if (feedback) {
        add_member(table, "/fields/fuel_centreline_temperature", "dataset", "float64", {2, 2, 3},
                   "K");
        add_member(table, "/fields/fuel_surface_temperature", "dataset", "float64", {2, 2, 3}, "K");
        add_member(table, "/fields/clad_surface_temperature", "dataset", "float64", {2, 2, 3}, "K");
        const std::string thermal = "/thermal_hydraulics";
        add_member(table, thermal, "group", "");
        add_member(table, thermal + "/channel_position", "dataset", "int64", {2, 2});
        add_member(table, thermal + "/channel_inlet_flow", "dataset", "float64", {2}, "kg s^-1");
        add_member(table, thermal + "/channel_outlet_enthalpy", "dataset", "float64", {2},
                   "J kg^-1");
        add_member(table, thermal + "/channel_pressure_drop", "dataset", "float64", {2}, "Pa");
        add_member(table, thermal + "/core_pressure_drop", "dataset", "float64", {}, "Pa");
        add_member(table, thermal + "/bypass_flow", "dataset", "float64", {}, "kg s^-1");
        add_member(table, thermal + "/inlet_enthalpy", "dataset", "float64", {}, "J kg^-1");
        add_member(table, thermal + "/energy_balance", "group", "");
        add_member(table, thermal + "/energy_balance/node_power", "dataset", "float64", {}, "W");
        add_member(table, thermal + "/energy_balance/coolant_heat", "dataset", "float64", {}, "W");
        add_member(table, thermal + "/energy_balance/relative_imbalance", "dataset", "float64", {},
                   "1");
        const std::string coupled = "/run_record/coupled_convergence";
        add_member(table, coupled, "group", "");
        add_member(table, coupled + "/coupled_passes", "dataset", "int64");
        add_member(table, coupled + "/moderator_density_change", "dataset", "float64", {}, "1");
        add_member(table, coupled + "/doppler_temperature_change", "dataset", "float64", {}, "1");
        add_member(table, coupled + "/fields_converged", "dataset", "int64");
        add_member(table, coupled + "/flow_iterations", "dataset", "int64");
        add_member(table, coupled + "/flow_change", "dataset", "float64", {}, "1");
        add_member(table, coupled + "/pressure_drop_spread", "dataset", "float64", {}, "1");
        add_member(table, coupled + "/channel_sweeps", "dataset", "int64");
        add_member(table, coupled + "/channel_pressure_change", "dataset", "float64", {}, "Pa");
        add_member(table, coupled + "/fuel_rod_iterations", "dataset", "int64");
        add_member(table, coupled + "/fuel_rod_temperature_change", "dataset", "float64", {}, "K");
        add_member(table, coupled + "/uo2_clamped_rings", "dataset", "int64");
        add_member(table, coupled + "/zircaloy_clamped_rings", "dataset", "int64");
        add_member(table, coupled + "/friction_out_of_range", "dataset", "int64");
        add_member(table, coupled + "/dittus_boelter_out_of_range", "dataset", "int64");
        add_member(table, coupled + "/rod_bundle_out_of_range", "dataset", "int64");
        add_member(table, coupled + "/thom_out_of_range", "dataset", "int64");
        add_member(table, coupled + "/two_phase_cells", "dataset", "int64");
        add_member(table, coupled + "/nucleate_boiling_cells", "dataset", "int64");
    }

    add_member(table, "/run_record", "group", "");
    add_member(table, "/run_record@valid", "attribute", "int64");
    add_member(table, "/run_record@exit_status", "attribute", "int64");
    add_member(table, "/run_record@reason", "attribute", "utf8");

    add_convergence_members(table, "/run_record/convergence");
    if (poisons == nts::PoisonOption::equilibrium) {
        const std::string convergence = "/run_record/convergence/";
        add_member(table, convergence + "poison_updates", "dataset", "int64");
        add_member(table, convergence + "poison_skipped_nodes", "dataset", "int64");
        add_member(table, convergence + "xenon_density_change", "dataset", "float64", {}, "1");
    }
    if (with_adjoint) {
        add_convergence_members(table, "/run_record/adjoint_convergence");
        add_member(table, "/run_record/adjoint_convergence/non_positive_fission_entries", "dataset",
                   "int64");
        add_member(table, "/run_record/adjoint_convergence/smallest_flux_ratio", "dataset",
                   "float64", {}, "1");
    }

    add_member(table, "/run_record/table_clamps", "group", "");
    add_member(table, "/run_record/table_clamps/counts", "dataset", "int64", {4, 2});

    // Settings: no units.
    add_member(table, "/run_record/options", "group", "");
    add_member(table, "/run_record/options/kernel", "dataset", "utf8");
    add_member(table, "/run_record/options/kernel_switch_threshold", "dataset", "float64");
    add_member(table, "/run_record/options/transverse_leakage", "dataset", "utf8");
    add_member(table, "/run_record/options/wielandt_shift_rule", "dataset", "utf8");
    add_member(table, "/run_record/options/wielandt_shift", "dataset", "float64");
    add_member(table, "/run_record/options/eigenvalue_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/fission_source_l2_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/fission_source_linf_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/inner_reduction", "dataset", "float64");
    add_member(table, "/run_record/options/inner_iteration_limit", "dataset", "int64");
    add_member(table, "/run_record/options/outer_iteration_limit", "dataset", "int64");
    add_member(table, "/run_record/options/nodal_update_period", "dataset", "int64");
    add_member(table, "/run_record/options/coupling_relaxation", "dataset", "float64");
    add_member(table, "/run_record/options/adjoint", "dataset", "int64");
    add_member(table, "/run_record/options/neighbour_correction", "dataset", "int64");
    add_member(table, "/run_record/options/neighbour_correction_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/cusping_correction", "dataset", "int64");
    add_member(table, "/run_record/options/cusping_meshes", "dataset", "int64");
    add_member(table, "/run_record/options/allow_table_clamps", "dataset", "int64");
    add_member(table, "/run_record/options/feedback", "dataset", "int64");
    add_member(table, "/run_record/options/field_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/fuel_rod_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/channel_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/initial_power_shape", "dataset", "utf8");
    add_member(table, "/run_record/options/power_relaxation", "dataset", "float64");
    add_member(table, "/run_record/options/inlet_flow_split", "dataset", "utf8");
    add_member(table, "/run_record/options/friction_coefficient", "dataset", "float64");
    add_member(table, "/run_record/options/friction_exponent", "dataset", "float64");
    add_member(table, "/run_record/options/direct_heating_fraction", "dataset", "float64");
    add_member(table, "/run_record/options/doppler_weight", "dataset", "float64");
    add_member(table, "/run_record/options/pellet_rings", "dataset", "int64");
    add_member(table, "/run_record/options/clad_rings", "dataset", "int64");
    add_member(table, "/run_record/options/critical_boron_search", "dataset", "int64");
    add_member(table, "/run_record/options/target_eigenvalue", "dataset", "float64");
    add_member(table, "/run_record/options/boron_worth_estimate", "dataset", "float64");
    add_member(table, "/run_record/options/boron_step_limit", "dataset", "float64");
    add_member(table, "/run_record/options/boron_tolerance", "dataset", "float64");
    add_member(table, "/run_record/options/xenon_samarium", "dataset", "utf8");

    add_member(table, "/run_record/methods", "group", "");
    add_member(table, "/run_record/methods/kernel", "dataset", "utf8");
    add_member(table, "/run_record/methods/transverse_leakage", "dataset", "utf8");
    add_member(table, "/run_record/methods/eigenvalue_iteration", "dataset", "utf8");
    add_member(table, "/run_record/methods/linear_solver", "dataset", "utf8");
    add_member(table, "/run_record/methods/preconditioner", "dataset", "utf8");
    if (with_adjoint) {
        add_member(table, "/run_record/methods/adjoint_iteration", "dataset", "utf8");
    }
    add_member(table, "/run_record/methods/coupling", "dataset", "utf8");
    add_member(table, "/run_record/methods/poisons", "dataset", "utf8");
    add_member(table, "/run_record/methods/nodes_per_assembly", "dataset", "int64");
    if (feedback) {
        add_member(table, "/run_record/methods/inlet_flow_split", "dataset", "utf8");
    }

    add_member(table, "/run_record/provenance", "group", "");
    add_member(table, "/run_record/provenance/problem_input", "dataset", "utf8");
    add_member(table, "/run_record/provenance/problem_input_sha256", "dataset", "utf8");
    add_member(table, "/run_record/provenance/document_files", "dataset", "utf8", {4});
    add_member(table, "/run_record/provenance/document_sha256", "dataset", "utf8", {4});
    add_member(table, "/run_record/provenance/library", "dataset", "utf8");
    add_member(table, "/run_record/provenance/library_sha256", "dataset", "utf8");
    add_member(table, "/run_record/provenance/engine_version", "dataset", "utf8");
    add_member(table, "/run_record/provenance/engine_commit", "dataset", "utf8");
    add_member(table, "/run_record/provenance/build_preset", "dataset", "utf8");
    add_member(table, "/run_record/provenance/build_type", "dataset", "utf8");
    add_member(table, "/run_record/provenance/wall_time", "dataset", "float64", {}, "s");
    add_member(table, "/run_record/provenance/threads", "dataset", "int64");
    add_member(table, "/run_record/provenance/solve_wall_time", "dataset", "float64", {}, "s");
    return table;
}

// Compares the members of `file` with `expected`, both ways (output contract §3-§6).
void expect_members(const std::filesystem::path& file, const Members& expected) {
    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    Members actual;
    walk_group(h5.openGroup("/"), "/", actual);
    for (const auto& [path, want] : expected) {
        const auto found = actual.find(path);
        if (found == actual.end()) {
            ADD_FAILURE() << "missing member " << path;
            continue;
        }
        const Member& got = found->second;
        EXPECT_EQ(got.kind, want.kind) << path;
        EXPECT_EQ(got.type, want.type) << path;
        EXPECT_EQ(got.dims, want.dims) << path;
        EXPECT_EQ(got.units, want.units) << path;
    }
    for (const auto& [path, got] : actual) {
        if (!expected.contains(path)) {
            ADD_FAILURE() << "unexpected member " << path << " (" << got.kind << ")";
        }
    }
}

} // namespace

TEST(FieldOutput, ScattersNodeValuesToPositionsAndLeavesExcludedNaN) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> flux =
        double_array(fields, "flux", nts::energy_group_count * position_count);
    const std::vector<double> power = double_array(fields, "power", position_count);
    const std::vector<double> density = double_array(fields, "power_density", position_count);

    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        for (std::size_t group = 0; group < nts::energy_group_count; ++group) {
            EXPECT_EQ(flux[(group * position_count) + position],
                      state.flux[nts::unknown_index(node, group)]);
        }
        EXPECT_EQ(power[position], state.power_w[node]);
        EXPECT_DOUBLE_EQ(density[position], state.power_w[node] / state.volume_cm3[node]);
    }

    EXPECT_TRUE(std::isnan(flux[excluded_position]));
    EXPECT_TRUE(std::isnan(flux[position_count + excluded_position]));
    EXPECT_TRUE(std::isnan(power[excluded_position]));
    EXPECT_TRUE(std::isnan(density[excluded_position]));
}

TEST(FieldOutput, WritesFieldDimensionsAndUnits) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const H5::DataSet flux = fields.openDataSet("flux");
    const std::vector<hsize_t> flux_dims = dims_of(flux);
    const std::vector<hsize_t> expected_flux_dims{2, 2, 2, 3};
    EXPECT_EQ(flux_dims, expected_flux_dims);
    EXPECT_EQ(string_attribute(flux, "units"), "cm^-2 s^-1");
    EXPECT_EQ(string_attribute(fields.openDataSet("power"), "units"), "W");
    EXPECT_EQ(string_attribute(fields.openDataSet("power_density"), "units"), "W cm^-3");
}

TEST(FieldOutput, WritesEigenvalueAndFormatVersion) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    EXPECT_EQ(int_attribute(h5.openGroup("/"), "format_version"), 3);
    const H5::Group eigenvalue = h5.openGroup("eigenvalue");
    EXPECT_EQ(double_dataset(eigenvalue, "k_eff"), state.k_eff);
    EXPECT_EQ(string_attribute(eigenvalue.openDataSet("k_eff"), "units"), "1");
}

TEST(FieldOutput, ScattersAdjointFluxWithNaNAtExcludedPositions) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    if (!state.adjoint.has_value()) {
        FAIL() << "test_state_with_adjoint returned no adjoint";
    }
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const H5::DataSet dataset = fields.openDataSet("adjoint_flux");
    const std::vector<hsize_t> expected_dims{2, 2, 2, 3};
    EXPECT_EQ(dims_of(dataset), expected_dims);
    EXPECT_EQ(string_attribute(dataset, "units"), "1");
    const std::vector<double> adjoint =
        double_array(fields, "adjoint_flux", nts::energy_group_count * position_count);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        for (std::size_t group = 0; group < nts::energy_group_count; ++group) {
            EXPECT_EQ(adjoint[(group * position_count) + position],
                      state.adjoint->flux[nts::unknown_index(node, group)]);
        }
    }
    EXPECT_TRUE(std::isnan(adjoint[excluded_position]));
    EXPECT_TRUE(std::isnan(adjoint[position_count + excluded_position]));
}

TEST(RunRecord, WritesAdjointEigenvalueDifferenceConvergenceAndMethod) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    if (!state.adjoint.has_value()) {
        FAIL() << "test_state_with_adjoint returned no adjoint";
    }
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group eigenvalue = h5.openGroup("eigenvalue");
    EXPECT_EQ(double_dataset(eigenvalue, "adjoint_k_eff"), state.adjoint->k_eff);
    EXPECT_EQ(double_dataset(eigenvalue, "adjoint_eigenvalue_difference"),
              state.adjoint->k_eff - state.k_eff);
    EXPECT_EQ(string_attribute(eigenvalue.openDataSet("adjoint_eigenvalue_difference"), "units"),
              "1");

    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(int_attribute(run_record, "valid"), 1);
    const H5::Group adjoint_convergence = run_record.openGroup("adjoint_convergence");
    EXPECT_EQ(int_dataset(adjoint_convergence, "converged"), 1);
    EXPECT_EQ(int_dataset(adjoint_convergence, "outer_iterations"), 7);
    EXPECT_EQ(double_dataset(adjoint_convergence, "residual"), 6.0e-9);
    EXPECT_EQ(int_dataset(adjoint_convergence, "non_positive_flux_entries"), 5);
    EXPECT_EQ(int_dataset(adjoint_convergence, "non_positive_fission_entries"), 0);
    EXPECT_EQ(double_dataset(adjoint_convergence, "smallest_flux_ratio"), -2.5e-3);
    EXPECT_EQ(string_attribute(adjoint_convergence.openDataSet("residual"), "units"), "1");
    EXPECT_EQ(
        string_dataset(run_record.openGroup("methods"), "adjoint_iteration"),
        "Wielandt-shifted inverse iteration with the safeguarded shift on the transposed final "
        "CMFD system (TM Eqs. (4.12), (9.1), PARCS §9.4)");
}

TEST(RunRecord, FileMembersMatchOutputContract) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());
    expect_members(file, contract_members(false, false));
}

TEST(RunRecord, FileMembersMatchOutputContractWithAdjoint) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());
    expect_members(file, contract_members(true, false));
}

TEST(RunRecord, WritesConvergenceOptionsMethodsAndProvenance) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const nts::RunRecord record = test_record(state, {});
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(int_attribute(run_record, "valid"), 1);
    EXPECT_EQ(int_attribute(run_record, "exit_status"), 0);
    EXPECT_EQ(string_attribute(run_record, "reason"), "converged");

    const H5::Group convergence = run_record.openGroup("convergence");
    EXPECT_EQ(int_dataset(convergence, "converged"), 1);
    EXPECT_EQ(int_dataset(convergence, "outer_iterations"), 12);
    EXPECT_EQ(int_dataset(convergence, "inner_iterations"), 34);
    EXPECT_EQ(int_dataset(convergence, "skipped_face_updates"), 7);
    EXPECT_EQ(int_dataset(convergence, "dominance_loss_faces"), 3);
    EXPECT_EQ(double_dataset(convergence, "eigenvalue_change"), 2.5e-7);
    EXPECT_EQ(double_dataset(convergence, "residual"), 5.0e-9);

    const H5::Group clamps = run_record.openGroup("table_clamps");
    const std::vector<hsize_t> clamp_dims = dims_of(clamps.openDataSet("counts"));
    const std::vector<hsize_t> expected_clamp_dims{4, 2};
    EXPECT_EQ(clamp_dims, expected_clamp_dims);
    EXPECT_EQ(int_array(clamps, "counts", 8), std::vector<std::int64_t>(8, 0));

    const H5::Group options = run_record.openGroup("options");
    const std::string kernel(nts::kernel_choice_name(record.options.kernel));
    EXPECT_EQ(string_dataset(options, "kernel"), kernel);
    const std::string transverse(nts::transverse_leakage_name(record.options.transverse_leakage));
    EXPECT_EQ(string_dataset(options, "transverse_leakage"), transverse);
    const std::string shift_rule(nts::wielandt_shift_rule_name(record.options.wielandt_shift_rule));
    EXPECT_EQ(string_dataset(options, "wielandt_shift_rule"), shift_rule);
    EXPECT_EQ(double_dataset(options, "eigenvalue_tolerance"), record.options.eigenvalue_tolerance);
    EXPECT_EQ(int_dataset(options, "outer_iteration_limit"), record.options.outer_iteration_limit);
    EXPECT_EQ(int_dataset(options, "allow_table_clamps"), 0);

    const H5::Group methods = run_record.openGroup("methods");
    EXPECT_EQ(string_dataset(methods, "kernel"), kernel);
    EXPECT_EQ(string_dataset(methods, "transverse_leakage"), transverse);
    EXPECT_EQ(
        string_dataset(methods, "eigenvalue_iteration"),
        "Wielandt-shifted inverse iteration with the safeguarded shift (TM Eqs. (4.8)-(4.12))");
    EXPECT_EQ(string_dataset(methods, "linear_solver"), "BiCGSTAB (PARCS §3.2.1)");
    EXPECT_EQ(string_dataset(methods, "preconditioner"), "BILU3D (PARCS §3.2.3-3.2.6)");

    const H5::Group provenance = run_record.openGroup("provenance");
    EXPECT_EQ(string_dataset(provenance, "problem_input"), "/cases/problem.yaml");
    EXPECT_EQ(string_dataset(provenance, "problem_input_sha256"), std::string(64, 'b'));
    EXPECT_EQ(string_dataset(provenance, "library"), "/cases/library.h5");
    EXPECT_EQ(string_dataset(provenance, "library_sha256"), std::string(64, 'd'));
    EXPECT_EQ(string_dataset(provenance, "engine_version"),
              std::string(record.build.engine_version));
    EXPECT_EQ(string_dataset(provenance, "build_preset"), std::string(record.build.build_preset));
    EXPECT_EQ(double_dataset(provenance, "wall_time"), 1.5);
    EXPECT_EQ(double_dataset(provenance, "solve_wall_time"), 0.75);
    EXPECT_EQ(int_dataset(provenance, "threads"), 3);

    const std::vector<std::string> document_files =
        string_array(provenance, "document_files", plant_document);
    const std::vector<std::string> document_hashes =
        string_array(provenance, "document_sha256", plant_document);
    for (std::size_t document = 0; document < plant_document; ++document) {
        EXPECT_EQ(document_files[document], record.documents[document].file.string());
        EXPECT_EQ(document_hashes[document], record.documents[document].sha256);
    }
}

// The plant has members of its own, absent without a plant (output contract §6).
TEST(RunRecord, NamesThePlantDocumentOnlyWhenThereIsOne) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    const TestDirectory scratch;
    const auto provenance_of = [&](const std::string& name) {
        const std::filesystem::path path = scratch.path() / name;
        EXPECT_TRUE(write_test(path, reactor, state, record).has_value());
        return H5::H5File(path.string(), H5F_ACC_RDONLY).openGroup("/run_record/provenance");
    };
    EXPECT_FALSE(provenance_of("without.h5").nameExists("plant_file"));
    EXPECT_FALSE(provenance_of("without.h5").nameExists("plant_sha256"));
    record.documents[plant_document] = {.file = "/cases/plant.h5", .sha256 = std::string(64, 'p')};
    const H5::Group with = provenance_of("with.h5");
    EXPECT_EQ(string_dataset(with, "plant_file"), "/cases/plant.h5");
    EXPECT_EQ(string_dataset(with, "plant_sha256"), std::string(64, 'p'));
}

TEST(RunRecord, WritesFlatTransverseLeakageToOptionsAndMethods) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.options.transverse_leakage = nts::TransverseLeakage::flat;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(string_dataset(run_record.openGroup("options"), "transverse_leakage"), "flat");
    EXPECT_EQ(string_dataset(run_record.openGroup("methods"), "transverse_leakage"), "flat");
}

// The fields have the same shape on every nodal mesh, so only this dataset tells which was solved.
TEST(RunRecord, WritesTheNodesPerAssembly) {
    nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const nts::RunRecord record = test_record(state, {});
    const TestDirectory scratch;
    for (const std::size_t m : {1U, 3U}) {
        reactor.nodes_per_assembly = m;
        const std::filesystem::path file = scratch.path() / "output.h5";
        ASSERT_TRUE(write_test(file, reactor, state, record).has_value());
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        EXPECT_EQ(
            int_dataset(h5.openGroup("run_record").openGroup("methods"), "nodes_per_assembly"),
            static_cast<std::int64_t>(m));
    }
}

TEST(RunRecord, WritesParcsShiftRuleToOptionsAndMethods) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    nts::RunRecord record = test_record(state, {});
    record.options.wielandt_shift_rule = nts::WielandtShiftRule::parcs;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(string_dataset(run_record.openGroup("options"), "wielandt_shift_rule"), "parcs");
    const H5::Group methods = run_record.openGroup("methods");
    EXPECT_EQ(string_dataset(methods, "eigenvalue_iteration"),
              "Wielandt-shifted inverse iteration (TM Eqs. (4.8)-(4.9))");
    EXPECT_EQ(string_dataset(methods, "adjoint_iteration"),
              "Wielandt-shifted inverse iteration on the transposed final CMFD system "
              "(TM Eq. (9.1), PARCS §9.4)");
}

TEST(RunRecord, WritesBracketProofAndNonPositiveCounts) {
    const nts::ReactorDescription reactor = test_reactor();
    nts::SteadyState state = test_state(reactor);
    state.convergence.eigenvalue_lower_bound = 1.1;
    state.convergence.eigenvalue_upper_bound = 1.2;
    state.convergence.eigenvalue_bracket_proven = true;
    state.convergence.non_positive_flux_entries = 0;
    const nts::RunRecord record = test_record(state, {});
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group convergence = h5.openGroup("run_record").openGroup("convergence");
    EXPECT_EQ(double_dataset(convergence, "eigenvalue_lower_bound"), 1.1);
    EXPECT_EQ(double_dataset(convergence, "eigenvalue_upper_bound"), 1.2);
    EXPECT_EQ(string_attribute(convergence.openDataSet("eigenvalue_upper_bound"), "units"), "1");
    EXPECT_EQ(int_dataset(convergence, "eigenvalue_bracket_proven"), 1);
    EXPECT_EQ(int_dataset(convergence, "non_positive_flux_entries"), 0);
}

TEST(RunRecord, ClampedRunWritesStatusFourAndClampCounts) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::ClampCounts clamps{};
    clamps[1][0] = 3;
    nts::RunRecord record = test_record(state, clamps);
    record.allow_table_clamps = true;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(int_attribute(run_record, "valid"), 0);
    EXPECT_EQ(int_attribute(run_record, "exit_status"), 4);
    EXPECT_EQ(string_attribute(run_record, "reason"),
              "converged with table clamps: 3 node-axis clamps");

    const std::vector<std::int64_t> counts =
        int_array(run_record.openGroup("table_clamps"), "counts", 8);
    std::vector<std::int64_t> expected(8, 0);
    expected[2] = 3; // row 1 (moderator_density), column 0 (low side)
    EXPECT_EQ(counts, expected);
    EXPECT_EQ(int_dataset(run_record.openGroup("options"), "allow_table_clamps"), 1);
}

TEST(RunRecord, ClassifiesConvergedCleanRunAsValid) {
    const nts::ConvergenceState convergence = converged_state();
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 10000, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::valid);
    EXPECT_TRUE(result.valid);
    EXPECT_EQ(result.reason, "converged");
}

TEST(RunRecord, ClassifiesClampedRunAsStatusFour) {
    nts::ClampCounts clamps{};
    clamps[0][1] = 2;
    clamps[3][0] = 1;
    const nts::RunClassification result =
        nts::classify_run(converged_state(), std::nullopt, 10000, clamps);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::clamped);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "converged with table clamps: 3 node-axis clamps");
}

TEST(RunRecord, ClassifiesUnconvergedRunAsStatusThreeEvenWithClamps) {
    nts::ConvergenceState convergence = converged_state();
    convergence.converged = false;
    nts::ClampCounts clamps{};
    clamps[2][1] = 5;
    const nts::RunClassification result = nts::classify_run(convergence, std::nullopt, 500, clamps);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: outer iteration limit 500 reached");
}

TEST(RunRecord, ClassifiesBoronRangeEndStopAsStatusThreeWithItsOwnReason) {
    nts::ConvergenceState convergence = converged_state();
    convergence.converged = false;
    convergence.boron_range_end_stop = true;
    convergence.boron_step.boron_ppm = 1500.0;
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 10000, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason,
              "not converged: critical boron outside the library boron range, stopped at 1500 ppm");
}

TEST(RunRecord, ClassifiesUnconvergedAdjointAsStatusThreeWithItsOwnReason) {
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->converged = false;
    nts::ClampCounts clamps{};
    clamps[2][1] = 5;
    const nts::RunClassification result =
        nts::classify_run(converged_state(), adjoint, 500, clamps);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: adjoint outer iteration limit 500 reached");
}

TEST(RunRecord, ForwardNotConvergedWinsOverAdjointNotConverged) {
    nts::ConvergenceState convergence = converged_state();
    convergence.converged = false;
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->converged = false;
    const nts::RunClassification result =
        nts::classify_run(convergence, adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_EQ(result.reason, "not converged: outer iteration limit 500 reached");
}

TEST(RunRecord, ConvergedAdjointWithClampsIsStatusFour) {
    const std::optional<nts::ConvergenceState> adjoint = converged_state();
    nts::ClampCounts clamps{};
    clamps[0][1] = 2;
    clamps[3][0] = 1;
    const nts::RunClassification result =
        nts::classify_run(converged_state(), adjoint, 10000, clamps);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::clamped);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "converged with table clamps: 3 node-axis clamps");
}

TEST(RunRecord, ForwardPositivityStopIsNotAnOuterLimitStop) {
    nts::ConvergenceState convergence = converged_state();
    convergence.converged = false;
    convergence.fission_source_not_positive = true;
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: fission source not positive at outer iteration 12");
}

TEST(RunRecord, NonPositiveForwardFluxIsNotTheFundamentalModeWithMMatrix) {
    nts::ConvergenceState convergence = converged_state();
    convergence.m_matrix = true;
    convergence.non_positive_flux_entries = 1116;
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not the fundamental mode: 1116 non-positive flux entries");
}

TEST(RunRecord, NonPositiveForwardFluxUnderCouplingWithoutMMatrix) {
    nts::ConvergenceState convergence = converged_state();
    convergence.m_matrix = false;
    convergence.non_positive_flux_entries = 4;
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason,
              "non-positive flux under coupling corrections: 4 non-positive flux entries");
}

TEST(RunRecord, ForwardEigenvalueStopIsNotAnOuterLimitStop) {
    nts::ConvergenceState convergence = converged_state();
    convergence.converged = false;
    convergence.eigenvalue_not_positive = true;
    const nts::RunClassification result =
        nts::classify_run(convergence, std::nullopt, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: eigenvalue not positive at outer iteration 12");
}

TEST(RunRecord, AdjointEigenvalueStopIsNamedWithItsIteration) {
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->converged = false;
    adjoint->eigenvalue_not_positive = true;
    adjoint->outer_iterations = 7;
    const nts::RunClassification result =
        nts::classify_run(converged_state(), adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: adjoint eigenvalue not positive at outer iteration 7");
}

TEST(RunRecord, AdjointPositivityStopIsNamedWithItsIteration) {
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->converged = false;
    adjoint->fission_source_not_positive = true;
    adjoint->outer_iterations = 7;
    const nts::RunClassification result =
        nts::classify_run(converged_state(), adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason,
              "not converged: adjoint fission source not positive at outer iteration 7");
}

TEST(RunRecord, NonPositiveAdjointFluxReasonFollowsTheMMatrixTest) {
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->m_matrix = true;
    adjoint->non_positive_flux_entries = 1344;
    nts::RunClassification result =
        nts::classify_run(converged_state(), adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::valid); // none in a node with fission
    adjoint->non_positive_fission_entries = 3;
    result = nts::classify_run(converged_state(), adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_EQ(result.reason, "not the fundamental mode: 3 non-positive adjoint flux entries");

    adjoint->m_matrix = false;
    result = nts::classify_run(converged_state(), adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_EQ(result.reason, "non-positive nodal adjoint: 3 non-positive adjoint flux entries");
}

TEST(RunRecord, ForwardNonPositiveFluxWinsOverAdjointOuterLimit) {
    nts::ConvergenceState convergence = converged_state();
    convergence.m_matrix = true;
    convergence.non_positive_flux_entries = 2;
    std::optional<nts::ConvergenceState> adjoint = converged_state();
    adjoint->converged = false;
    const nts::RunClassification result =
        nts::classify_run(convergence, adjoint, 500, nts::ClampCounts{});
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_EQ(result.reason, "not the fundamental mode: 2 non-positive flux entries");
}

TEST(RunRecord, MissingDirectoryIsAnErrorAndCreatesNothing) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path directory = scratch.path() / "absent";
    const std::expected<void, std::string> result =
        write_test(directory / "output.h5", reactor, state, test_record(state, {}));
    ASSERT_FALSE(result.has_value());
    EXPECT_NE(result.error().find("output.h5"), std::string::npos) << result.error();
    EXPECT_FALSE(std::filesystem::exists(directory));
}

TEST(RunRecord, FailedRenameLeavesTheExistingDirectoryAndNoTemporary) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path& directory = scratch.path();
    // The target is a non-empty directory: the rename of the complete temporary onto it fails.
    const std::filesystem::path target = directory / "output.h5";
    std::filesystem::create_directories(target);
    {
        std::ofstream marker(target / "keep.txt");
        marker << "keep";
    }

    const std::expected<void, std::string> result =
        write_test(target, reactor, state, test_record(state, {}));
    ASSERT_FALSE(result.has_value());
    EXPECT_NE(result.error().find("output.h5"), std::string::npos) << result.error();
    EXPECT_TRUE(std::filesystem::is_directory(target));
    std::string text;
    std::ifstream(target / "keep.txt") >> text;
    EXPECT_EQ(text, "keep");

    std::size_t entries = 0;
    for (const std::filesystem::directory_entry& entry :
         std::filesystem::directory_iterator(directory)) {
        static_cast<void>(entry);
        ++entries;
    }
    EXPECT_EQ(entries, 1U);
}

TEST(RunRecord, OverwriteReplacesTheFileAndLeavesNoTemporary) {
    const nts::ReactorDescription reactor = test_reactor();
    nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path& directory = scratch.path();
    const std::filesystem::path file = directory / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    state.k_eff = 0.9876543210;
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    EXPECT_EQ(double_dataset(h5.openGroup("eigenvalue"), "k_eff"), 0.9876543210);

    std::size_t entries = 0;
    for (const std::filesystem::directory_entry& entry :
         std::filesystem::directory_iterator(directory)) {
        static_cast<void>(entry);
        ++entries;
    }
    EXPECT_EQ(entries, 1U);
}

TEST(FieldOutput, ScattersNodeStatesWithUnitsAndNaNAtExcluded) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> doppler = double_array(fields, "doppler_temperature", position_count);
    const std::vector<double> moderator =
        double_array(fields, "moderator_temperature", position_count);
    const std::vector<double> density = double_array(fields, "moderator_density", position_count);
    const std::vector<double> boron = double_array(fields, "boron", position_count);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        EXPECT_EQ(doppler[position], nodes[node].doppler_temperature_k);
        EXPECT_EQ(moderator[position], nodes[node].moderator_temperature_k);
        EXPECT_EQ(density[position], nodes[node].moderator_density_kg_m3);
        EXPECT_EQ(boron[position], nodes[node].boron_ppm);
    }
    EXPECT_TRUE(std::isnan(doppler[excluded_position]));
    EXPECT_TRUE(std::isnan(moderator[excluded_position]));
    EXPECT_TRUE(std::isnan(density[excluded_position]));
    EXPECT_TRUE(std::isnan(boron[excluded_position]));
    EXPECT_EQ(string_attribute(fields.openDataSet("doppler_temperature"), "units"), "K");
    EXPECT_EQ(string_attribute(fields.openDataSet("moderator_density"), "units"), "kg m^-3");
    EXPECT_EQ(string_attribute(fields.openDataSet("boron"), "units"), "ppm");
}

TEST(RunRecord, WritesEveryCouplingOptionAndTheStatedCouplingMethod) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.coupling_options.field_tolerance = 1.25e-4;
    record.coupling_options.fuel_rod_tolerance_k = 0.5;
    record.coupling_options.channel_tolerance = 2.0e-3;
    record.coupling_options.power_relaxation = 0.6;
    record.coupling_options.doppler_weight = 0.75;
    record.coupling_options.pellet_rings = 5;
    record.coupling_options.clad_rings = 2;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, record).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    const H5::Group options = run_record.openGroup("options");
    EXPECT_EQ(int_dataset(options, "feedback"), 0);
    EXPECT_EQ(double_dataset(options, "field_tolerance"), 1.25e-4);
    EXPECT_EQ(double_dataset(options, "fuel_rod_tolerance"), 0.5);
    EXPECT_EQ(double_dataset(options, "channel_tolerance"), 2.0e-3);
    EXPECT_EQ(double_dataset(options, "power_relaxation"), 0.6);
    EXPECT_EQ(double_dataset(options, "doppler_weight"), 0.75);
    EXPECT_EQ(int_dataset(options, "pellet_rings"), 5);
    EXPECT_EQ(int_dataset(options, "clad_rings"), 2);
    EXPECT_EQ(
        string_dataset(options, "initial_power_shape"),
        std::string(nts::initial_power_shape_name(record.coupling_options.initial_power_shape)));
    EXPECT_EQ(string_dataset(run_record.openGroup("methods"), "coupling"), "stated node states");
}

// Output contract §5b and §6: the critical boron group, its history, the options and the method.
TEST(RunRecord, WritesTheCriticalBoronGroupHistoryOptionsAndMethod) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.critical_boron.search = true;
    record.critical_boron.target_eigenvalue = 0.99;
    record.critical_boron.worth_estimate = 2.0e-4;
    record.critical_boron.step_limit_ppm = 300.0;
    record.critical_boron.tolerance_ppm = 0.01;
    nts::couple::CriticalBoronResult search;
    search.target_eigenvalue = 0.99;
    search.range_ppm = {0.0, 2500.0};
    search.history = {
        nts::couple::BoronSearchStep{.boron_ppm = 1000.0,
                                     .k_eff = 1.05,
                                     .next_boron_ppm = 1300.0,
                                     .rule = nts::couple::BoronStepRule::worth_estimate,
                                     .step_limited = true,
                                     .range_clamp = 0},
        nts::couple::BoronSearchStep{.boron_ppm = 1300.0,
                                     .k_eff = 1.02,
                                     .next_boron_ppm = 1600.0,
                                     .rule = nts::couple::BoronStepRule::secant,
                                     .step_limited = false,
                                     .range_clamp = 0},
    };
    search.boron_ppm = 1600.0;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, test_node_states(reactor), record,
                                  std::nullopt, std::nullopt, search, std::nullopt)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group boron = h5.openGroup("critical_boron");
    EXPECT_EQ(double_dataset(boron, "boron"), 1600.0);
    EXPECT_EQ(double_dataset(boron, "target_eigenvalue"), 0.99);
    EXPECT_DOUBLE_EQ(double_dataset(boron, "eigenvalue_deviation"), 1.02 - 0.99);
    EXPECT_EQ(double_dataset(boron, "boron_change"), 300.0);
    EXPECT_EQ(int_dataset(boron, "boron_converged"), 0);
    EXPECT_EQ(double_array(boron, "search_range", 2), (std::vector<double>{0.0, 2500.0}));
    EXPECT_EQ(int_dataset(boron, "search_steps"), 2);
    EXPECT_EQ(int_dataset(boron, "stopped_at_range_end"), 0);
    const H5::Group history = boron.openGroup("history");
    EXPECT_EQ(double_array(history, "boron", 2), (std::vector<double>{1000.0, 1300.0}));
    EXPECT_EQ(double_array(history, "k_eff", 2), (std::vector<double>{1.05, 1.02}));
    EXPECT_EQ(double_array(history, "next_boron", 2), (std::vector<double>{1300.0, 1600.0}));
    EXPECT_EQ(string_array(history, "rule", 2),
              (std::vector<std::string>{"worth estimate", "secant"}));
    EXPECT_EQ(int_array(history, "step_limited", 2), (std::vector<std::int64_t>{1, 0}));
    EXPECT_EQ(int_array(history, "range_clamp", 2), (std::vector<std::int64_t>{0, 0}));

    const H5::Group run_record = h5.openGroup("run_record");
    const H5::Group options = run_record.openGroup("options");
    EXPECT_EQ(int_dataset(options, "critical_boron_search"), 1);
    EXPECT_EQ(double_dataset(options, "target_eigenvalue"), 0.99);
    EXPECT_EQ(double_dataset(options, "boron_worth_estimate"), 2.0e-4);
    EXPECT_EQ(double_dataset(options, "boron_step_limit"), 300.0);
    EXPECT_EQ(double_dataset(options, "boron_tolerance"), 0.01);
    EXPECT_TRUE(string_dataset(run_record.openGroup("methods"), "boron_search")
                    .starts_with("critical boron by the secant step"));
}

// Output contract §5b: a search that ran no step writes the stated start, NaN deviation and
// change, and empty history arrays.
TEST(RunRecord, WritesACriticalBoronGroupWithoutSteps) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.critical_boron.search = true;
    nts::couple::CriticalBoronResult search;
    search.boron_ppm = 975.0;
    search.target_eigenvalue = 1.0;
    search.range_ppm = {0.0, 2500.0};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, test_node_states(reactor), record,
                                  std::nullopt, std::nullopt, search, std::nullopt)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group boron = h5.openGroup("critical_boron");
    EXPECT_EQ(double_dataset(boron, "boron"), 975.0);
    EXPECT_TRUE(std::isnan(double_dataset(boron, "eigenvalue_deviation")));
    EXPECT_TRUE(std::isnan(double_dataset(boron, "boron_change")));
    EXPECT_EQ(int_dataset(boron, "search_steps"), 0);
    const H5::Group history = boron.openGroup("history");
    EXPECT_EQ(dims_of(history.openDataSet("boron")), (std::vector<hsize_t>{0}));
    EXPECT_EQ(dims_of(history.openDataSet("rule")), (std::vector<hsize_t>{0}));
}

TEST(CoupledOutput, WritesThermalHydraulicsRodFieldsAndCoupledConvergence) {
    const nts::ReactorDescription reactor = test_reactor();
    nts::SteadyState state = test_state(reactor);
    state.convergence.coupled_passes = 3;
    state.convergence.moderator_density_change = 2.5e-4;
    state.convergence.doppler_temperature_change = 1.5e-3;
    state.convergence.fields_converged = true;
    state.convergence.largest_coupling_correction_ratio = 0.02;
    nts::RunRecord record = test_record(state, {});
    record.coupling_options.feedback = true;
    const nts::couple::CoreLayout layout = test_layout();
    const nts::couple::ThermalHydraulicState thermal = test_thermal(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_coupled(file, reactor, state, record, layout, thermal).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group channels = h5.openGroup("thermal_hydraulics");
    EXPECT_EQ(int_array(channels, "channel_position", 4), (std::vector<std::int64_t>{0, 0, 1, 1}));
    EXPECT_EQ(double_array(channels, "channel_inlet_flow", 2), (std::vector<double>{2.0, 3.0}));
    EXPECT_EQ(double_array(channels, "channel_outlet_enthalpy", 2),
              (std::vector<double>{1.6e6, 1.7e6}));
    EXPECT_EQ(double_array(channels, "channel_pressure_drop", 2),
              (std::vector<double>{1.0e4, 1.1e4}));
    EXPECT_EQ(double_dataset(channels, "core_pressure_drop"), 4.0e4);
    EXPECT_EQ(double_dataset(channels, "bypass_flow"), 0.25);
    EXPECT_EQ(double_dataset(channels, "inlet_enthalpy"), 1.0e6);
    const H5::Group balance = channels.openGroup("energy_balance");
    EXPECT_EQ(double_dataset(balance, "node_power"), 2.0e7);
    EXPECT_EQ(double_dataset(balance, "coolant_heat"), 2.02e7);
    EXPECT_NEAR(double_dataset(balance, "relative_imbalance"), 0.01, 1.0e-12);

    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> centreline =
        double_array(fields, "fuel_centreline_temperature", position_count);
    EXPECT_EQ(centreline[reactor.node_positions[3]], thermal.centreline_temperature_k[3]);
    EXPECT_TRUE(std::isnan(centreline[excluded_position]));

    const H5::Group run_record = h5.openGroup("run_record");
    const H5::Group coupled = run_record.openGroup("coupled_convergence");
    EXPECT_EQ(int_dataset(coupled, "coupled_passes"), 3);
    EXPECT_EQ(double_dataset(coupled, "moderator_density_change"), 2.5e-4);
    EXPECT_EQ(double_dataset(coupled, "doppler_temperature_change"), 1.5e-3);
    EXPECT_EQ(int_dataset(coupled, "fields_converged"), 1);
    EXPECT_EQ(int_dataset(coupled, "flow_iterations"), 6);
    EXPECT_EQ(double_dataset(coupled, "flow_change"), 2.0e-7);
    EXPECT_EQ(double_dataset(coupled, "pressure_drop_spread"), 1.5e-3);
    EXPECT_EQ(int_dataset(coupled, "channel_sweeps"), 4);
    EXPECT_EQ(double_dataset(coupled, "channel_pressure_change"), 3.0);
    EXPECT_EQ(int_dataset(coupled, "fuel_rod_iterations"), 4);
    EXPECT_EQ(double_dataset(coupled, "fuel_rod_temperature_change"), 0.02);
    EXPECT_EQ(int_dataset(coupled, "uo2_clamped_rings"), 1);
    EXPECT_EQ(int_dataset(coupled, "zircaloy_clamped_rings"), 2);
    EXPECT_EQ(int_dataset(coupled, "friction_out_of_range"), 4);
    EXPECT_EQ(int_dataset(coupled, "dittus_boelter_out_of_range"), 2);
    EXPECT_EQ(int_dataset(coupled, "thom_out_of_range"), 1);
    EXPECT_EQ(int_dataset(coupled, "two_phase_cells"), 8);
    EXPECT_EQ(int_dataset(coupled, "nucleate_boiling_cells"), 3);
    EXPECT_EQ(
        double_dataset(run_record.openGroup("convergence"), "largest_coupling_correction_ratio"),
        0.02);
    EXPECT_EQ(string_dataset(run_record.openGroup("methods"), "coupling"),
              "Picard iteration of node powers and node states (TM §18.2)");
    EXPECT_EQ(string_dataset(run_record.openGroup("methods"), "inlet_flow_split"),
              std::string(nts::inlet_flow_split_name(record.coupling_options.inlet_flow_split)));
}

TEST(CoupledOutput, FileMembersMatchOutputContractWithFeedback) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.coupling_options.feedback = true;
    const nts::couple::CoreLayout layout = test_layout();
    const nts::couple::ThermalHydraulicState thermal = test_thermal(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_coupled(file, reactor, state, record, layout, thermal).has_value());
    expect_members(file, contract_members(false, true));
}

TEST(RunRecord, ConvergenceRatioIsTheForwardValueAndZeroForTheAdjoint) {
    const nts::ReactorDescription reactor = test_reactor();
    nts::SteadyState state = test_state_with_adjoint(reactor);
    state.convergence.largest_coupling_correction_ratio = 0.02;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(
        double_dataset(run_record.openGroup("convergence"), "largest_coupling_correction_ratio"),
        0.02);
    EXPECT_EQ(double_dataset(run_record.openGroup("adjoint_convergence"),
                             "largest_coupling_correction_ratio"),
              0.0);
}

namespace {

// Two rod banks of the test reactor (three by two by two nodes of 1 cm): "A" in one zone at
// assembly (0, 0) and "B" in two zones at (1, 0), the upper zone of B acting on no composition.
// Position (2, 0) holds no bank. At the positions {0.5, 1.0} the tips lie at 0.5 cm and 1.0 cm:
// A covers [0.5, 1.5] (ζ = 1/2 in both layers, w = ζ); B's zone 0 covers [1.0, 1.5] (ζ = 1/2 in
// layer 1, w = 0.5 ζ = 1/4) and its zone 1 covers [1.5, 2.5] (ζ = 1/2 in layer 1, w = 0).
std::vector<nts::RodBank> rod_test_banks() {
    const nts::RodBank a{.name = "A",
                         .assembly_positions = {{0, 0}},
                         .step_length_cm = 1.0,
                         .tip_elevation_at_step_zero_cm = 0.0,
                         .maximum_step = 10.0,
                         .zone_length_cm = {1.0},
                         .rodded_composition = {{0}},
                         .flux_weighting_factor = {{1.0, 1.0}}};
    const nts::RodBank b{.name = "B",
                         .assembly_positions = {{1, 0}},
                         .step_length_cm = 1.0,
                         .tip_elevation_at_step_zero_cm = 0.0,
                         .maximum_step = 10.0,
                         .zone_length_cm = {0.5, 1.0},
                         .rodded_composition = {{0}, {-1}},
                         .flux_weighting_factor = {{0.5, 0.5}, {1.0, 1.0}}};
    return {a, b};
}

} // namespace

TEST(RodOutput, WritesBanksFractionsAndWeightsOfEveryNode) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::RodBank> banks = rod_test_banks();
    const std::vector<double> positions{0.5, 1.0};
    const nts::RodWeights weights = nts::rod_weights(reactor, banks, positions);
    const nts::RodOutput rods{.banks = banks, .positions = positions, .weights = weights};
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, test_record(state, {}), std::nullopt,
                                  rods, std::nullopt, std::nullopt)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group group = h5.openGroup("rods");
    EXPECT_EQ(string_array(group, "bank_name", 2), (std::vector<std::string>{"A", "B"}));
    EXPECT_EQ(double_array(group, "bank_position", 2), positions);
    EXPECT_EQ(string_attribute(group.openDataSet("bank_position"), "units"), "1");
    EXPECT_EQ(double_array(group, "tip_elevation", 2), (std::vector<double>{0.5, 1.0}));
    EXPECT_EQ(string_attribute(group.openDataSet("tip_elevation"), "units"), "cm");

    constexpr std::size_t zone_max = 2;
    EXPECT_EQ(dims_of(group.openDataSet("rodded_fraction")),
              (std::vector<hsize_t>{zone_max, 2, 2, 3}));
    EXPECT_EQ(dims_of(group.openDataSet("flux_weight")),
              (std::vector<hsize_t>{zone_max, nts::energy_group_count, 2, 2, 3}));
    EXPECT_EQ(string_attribute(group.openDataSet("rodded_fraction"), "units"), "1");
    EXPECT_EQ(string_attribute(group.openDataSet("flux_weight"), "units"), "1");

    // Positions (k * 2 + j) * 3 + i: A at 0 and 6, B at 1 and 7, no bank at 2, 3, 4, 5, 8, 9, 10;
    // 11 excluded. Zone 1 of A does not exist and is 0.
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> expected_fraction{
        0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.0, 0.0, 0.0, nan, // zone 0
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, nan, // zone 1
    };
    const std::vector<double> zone_0_weight{0.5, 0.0,  0.0, 0.0, 0.0, 0.0,
                                            0.5, 0.25, 0.0, 0.0, 0.0, nan};
    const std::vector<double> zone_1_weight{0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                                            0.0, 0.0, 0.0, 0.0, 0.0, nan};
    std::vector<double> expected_weight;
    for (const std::vector<double>* zone : {&zone_0_weight, &zone_1_weight}) {
        for (std::size_t g = 0; g < nts::energy_group_count; ++g) {
            expected_weight.insert(expected_weight.end(), zone->begin(), zone->end());
        }
    }
    const auto expect_same = [](const std::vector<double>& actual,
                                const std::vector<double>& expected) {
        ASSERT_EQ(actual.size(), expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i) {
            if (std::isnan(expected[i])) {
                EXPECT_TRUE(std::isnan(actual[i])) << "entry " << i;
            } else {
                EXPECT_EQ(actual[i], expected[i]) << "entry " << i;
            }
        }
    };
    expect_same(double_array(group, "rodded_fraction", zone_max * position_count),
                expected_fraction);
    expect_same(
        double_array(group, "flux_weight", zone_max * nts::energy_group_count * position_count),
        expected_weight);

    // A's two nodes and B's upper node hold an acting zone of 0 < ζ < 1.
    EXPECT_EQ(int_dataset(group, "partly_rodded_nodes"), 3);
    EXPECT_EQ(string_dataset(group, "cusping_note"),
              "rod cusping uncorrected: 3 partly rodded nodes mixed with w = alpha zeta and input "
              "alpha (TM §8.2); the cusping correction (TM §8.3) is off");

    const H5::Group methods = h5.openGroup("run_record").openGroup("methods");
    EXPECT_EQ(string_dataset(methods, "rod_mixing"),
              "rodded and unrodded data mixed per absorber zone with w = alpha zeta and constant "
              "input alpha (TM Eqs. (8.1)-(8.2), PARCS Eq. (9.4)); no cusping correction");
}

TEST(RodOutput, WritesNoCuspingNoteWithoutPartlyRoddedNodes) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::RodBank> banks = rod_test_banks();
    // Both tips at the top face: no node is rodded.
    const std::vector<double> positions{2.0, 2.0};
    const nts::RodWeights weights = nts::rod_weights(reactor, banks, positions);
    const nts::RodOutput rods{.banks = banks, .positions = positions, .weights = weights};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, test_node_states(reactor),
                                  test_record(state, {}), std::nullopt, rods, std::nullopt,
                                  std::nullopt)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group group = h5.openGroup("rods");
    EXPECT_EQ(int_dataset(group, "partly_rodded_nodes"), 0);
    EXPECT_FALSE(group.nameExists("cusping_note"));
    EXPECT_TRUE(h5.openGroup("run_record").openGroup("methods").nameExists("rod_mixing"));
}

// A zone whose rodded composition is -1 for the node's input composition does not act there, so
// its partly inserted tip makes no partly rodded node and no cusping note.
TEST(RodOutput, CountsNoPartlyRoddedNodeOfANonActingZone) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::RodBank> banks{nts::RodBank{.name = "B",
                                                       .assembly_positions = {{1, 0}},
                                                       .step_length_cm = 1.0,
                                                       .tip_elevation_at_step_zero_cm = 0.0,
                                                       .maximum_step = 10.0,
                                                       .zone_length_cm = {1.0},
                                                       .rodded_composition = {{-1}},
                                                       .flux_weighting_factor = {{1.0, 1.0}}}};
    const std::vector<double> positions{0.5};
    const nts::RodWeights weights = nts::rod_weights(reactor, banks, positions);
    const nts::RodOutput rods{.banks = banks, .positions = positions, .weights = weights};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, test_node_states(reactor),
                                  test_record(state, {}), std::nullopt, rods, std::nullopt,
                                  std::nullopt)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group group = h5.openGroup("rods");
    EXPECT_EQ(int_dataset(group, "partly_rodded_nodes"), 0);
    EXPECT_FALSE(group.nameExists("cusping_note"));
}

TEST(RodOutput, WritesNoRodsGroupAndNoMixingMethodWithoutRods) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    EXPECT_FALSE(h5.nameExists("rods"));
    EXPECT_FALSE(h5.openGroup("run_record").openGroup("methods").nameExists("rod_mixing"));
}

// Output contract §5: the poison densities of the equilibrium option, scattered to the positions
// with NaN at excluded positions, in cm^-3.
TEST(PoisonOutput, WritesEquilibriumDensitiesOfEveryNodeWithUnits) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const nts::PoisonDensities poisons = test_poisons(reactor, nts::PoisonOption::equilibrium);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state,
                               poisoned_record(state, nts::PoisonOption::equilibrium), poisons)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> xenon = double_array(fields, "xenon_density", position_count);
    const std::vector<double> samarium = double_array(fields, "samarium_density", position_count);
    const std::vector<double> iodine = double_array(fields, "iodine_density", position_count);
    const std::vector<double> promethium =
        double_array(fields, "promethium_density", position_count);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        EXPECT_EQ(xenon[position], poisons.xenon_per_cm3[node]);
        EXPECT_EQ(samarium[position], poisons.samarium_per_cm3[node]);
        EXPECT_EQ(iodine[position], poisons.iodine_per_cm3[node]);
        EXPECT_EQ(promethium[position], poisons.promethium_per_cm3[node]);
    }
    EXPECT_TRUE(std::isnan(xenon[excluded_position]));
    EXPECT_TRUE(std::isnan(samarium[excluded_position]));
    EXPECT_TRUE(std::isnan(iodine[excluded_position]));
    EXPECT_TRUE(std::isnan(promethium[excluded_position]));
    for (const char* name :
         {"xenon_density", "samarium_density", "iodine_density", "promethium_density"}) {
        EXPECT_EQ(dims_of(fields.openDataSet(name)), (std::vector<hsize_t>{2, 2, 3})) << name;
        EXPECT_EQ(string_attribute(fields.openDataSet(name), "units"), "cm^-3") << name;
    }
}

// Output contract §5: with `input` only xenon and samarium are written, from the stated densities.
TEST(PoisonOutput, InputWritesXenonAndSamariumOnly) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const nts::PoisonDensities poisons = test_poisons(reactor, nts::PoisonOption::input);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state,
                               poisoned_record(state, nts::PoisonOption::input), poisons)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> xenon = double_array(fields, "xenon_density", position_count);
    const std::vector<double> samarium = double_array(fields, "samarium_density", position_count);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        EXPECT_EQ(xenon[position], poisons.xenon_per_cm3[node]);
        EXPECT_EQ(samarium[position], poisons.samarium_per_cm3[node]);
    }
    EXPECT_TRUE(std::isnan(xenon[excluded_position]));
    EXPECT_TRUE(std::isnan(samarium[excluded_position]));
    EXPECT_EQ(string_attribute(fields.openDataSet("xenon_density"), "units"), "cm^-3");
    EXPECT_FALSE(fields.nameExists("iodine_density"));
    EXPECT_FALSE(fields.nameExists("promethium_density"));
}

// Output contract §5: with `input` the stated density is written as stated at a node without
// fission, where it need not be zero: the writer holds it and does not derive it from fission.
TEST(PoisonOutput, InputHoldsTheStatedDensityAtANodeWithoutFission) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::PoisonDensities poisons = test_poisons(reactor, nts::PoisonOption::input);
    constexpr std::size_t reflector_node = 0;
    constexpr double stated_xenon = 1.0e15;
    constexpr double stated_samarium = 2.0e14;
    poisons.xenon_per_cm3[reflector_node] = stated_xenon;
    poisons.samarium_per_cm3[reflector_node] = stated_samarium;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state,
                               poisoned_record(state, nts::PoisonOption::input), poisons)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    const std::vector<double> xenon = double_array(fields, "xenon_density", position_count);
    const std::vector<double> samarium = double_array(fields, "samarium_density", position_count);
    const std::size_t position = reactor.node_positions[reflector_node];
    EXPECT_EQ(xenon[position], stated_xenon);
    EXPECT_EQ(samarium[position], stated_samarium);
}

// Output contract §5, §6: without poisons no poison density, poison update or poison convergence
// dataset is written.
TEST(PoisonOutput, NoneWritesNoPoisonFieldsOrPoisonUpdates) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_test(file, reactor, state, test_record(state, {})).has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group fields = h5.openGroup("fields");
    for (const char* name :
         {"xenon_density", "samarium_density", "iodine_density", "promethium_density"}) {
        EXPECT_FALSE(fields.nameExists(name)) << name;
    }
    const H5::Group convergence = h5.openGroup("run_record").openGroup("convergence");
    EXPECT_FALSE(convergence.nameExists("poison_updates"));
    EXPECT_FALSE(convergence.nameExists("poison_skipped_nodes"));
    EXPECT_FALSE(convergence.nameExists("xenon_density_change"));
}

// Output contract §6, convergence/: the poison update counts and the density change of the last
// update, the change with its units.
TEST(PoisonOutput, EquilibriumWritesThePoisonUpdateConvergence) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    const nts::PoisonOption option = nts::PoisonOption::equilibrium;
    ASSERT_TRUE(write_poisoned(file, reactor, state, poisoned_record(state, option),
                               test_poisons(reactor, option))
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group convergence = h5.openGroup("run_record").openGroup("convergence");
    EXPECT_EQ(int_dataset(convergence, "poison_updates"), 4);
    EXPECT_EQ(int_dataset(convergence, "poison_skipped_nodes"), 1);
    EXPECT_EQ(double_dataset(convergence, "xenon_density_change"), 2.5e-6);
    EXPECT_EQ(string_attribute(convergence.openDataSet("xenon_density_change"), "units"), "1");
}

// Output contract §6: with no poison update the density change is +inf and the counts are 0.
TEST(PoisonOutput, XenonDensityChangeIsPositiveInfinityWhenNoPoisonUpdateRan) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = test_record(state, {});
    record.xenon_samarium = nts::PoisonOption::equilibrium;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state, record,
                               test_poisons(reactor, nts::PoisonOption::equilibrium))
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group convergence = h5.openGroup("run_record").openGroup("convergence");
    EXPECT_EQ(int_dataset(convergence, "poison_updates"), 0);
    EXPECT_EQ(int_dataset(convergence, "poison_skipped_nodes"), 0);
    const double change = double_dataset(convergence, "xenon_density_change");
    EXPECT_TRUE(std::isinf(change));
    EXPECT_GT(change, 0.0);
}

// Output contract §6: the poison update datasets are not repeated in adjoint_convergence/.
TEST(PoisonOutput, PoisonUpdateDatasetsAreNotRepeatedInTheAdjointConvergence) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    const nts::PoisonOption option = nts::PoisonOption::equilibrium;
    ASSERT_TRUE(write_poisoned(file, reactor, state, poisoned_record(state, option),
                               test_poisons(reactor, option))
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_TRUE(run_record.openGroup("convergence").nameExists("poison_updates"));
    const H5::Group adjoint = run_record.openGroup("adjoint_convergence");
    EXPECT_FALSE(adjoint.nameExists("poison_updates"));
    EXPECT_FALSE(adjoint.nameExists("poison_skipped_nodes"));
    EXPECT_FALSE(adjoint.nameExists("xenon_density_change"));
}

// Output contract §6: the poison update datasets are not repeated in coupled_convergence/.
TEST(PoisonOutput, PoisonUpdateDatasetsAreNotRepeatedInTheCoupledConvergence) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    nts::RunRecord record = poisoned_record(state, nts::PoisonOption::equilibrium);
    record.coupling_options.feedback = true;
    const nts::couple::CoreLayout layout = test_layout();
    const nts::couple::ThermalHydraulicState thermal = test_thermal(reactor);
    const nts::ThermalHydraulicOutput output{.layout = layout, .state = thermal};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, thermal.node_states, record, output,
                                  std::nullopt, std::nullopt,
                                  test_poisons(reactor, nts::PoisonOption::equilibrium))
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_TRUE(run_record.openGroup("convergence").nameExists("poison_updates"));
    const H5::Group coupled = run_record.openGroup("coupled_convergence");
    EXPECT_FALSE(coupled.nameExists("poison_updates"));
    EXPECT_FALSE(coupled.nameExists("poison_skipped_nodes"));
    EXPECT_FALSE(coupled.nameExists("xenon_density_change"));
}

// Output contract §6, options/ and methods/: the setting and the method name each poison option.
TEST(PoisonOutput, WritesTheSettingAndTheMethodOfEachPoisonOption) {
    struct Case {
        nts::PoisonOption option;
        const char* setting;
        const char* method;
    };
    const std::array<Case, 3> cases{{
        {.option = nts::PoisonOption::none, .setting = "none", .method = "none"},
        {.option = nts::PoisonOption::equilibrium,
         .setting = "equilibrium",
         .method = "equilibrium xenon and samarium (TM Eq. (10.3)) at every nodal-update point, "
                   "absorption by TM Eq. (10.9)"},
        {.option = nts::PoisonOption::input,
         .setting = "input",
         .method = "input xenon and samarium densities, absorption by TM Eq. (10.9)"},
    }};
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    for (const Case& test : cases) {
        const nts::RunRecord record = poisoned_record(state, test.option);
        std::optional<nts::PoisonDensities> poisons;
        if (test.option != nts::PoisonOption::none) {
            poisons = test_poisons(reactor, test.option);
        }
        const std::vector<nts::NodeState> nodes = test_node_states(reactor);
        ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, record, std::nullopt,
                                      std::nullopt, std::nullopt, poisons)
                        .has_value());

        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        const H5::Group run_record = h5.openGroup("run_record");
        EXPECT_EQ(string_dataset(run_record.openGroup("options"), "xenon_samarium"), test.setting);
        EXPECT_EQ(string_dataset(run_record.openGroup("methods"), "poisons"), test.method);
    }
}

TEST(RunRecord, FileMembersMatchOutputContractWithEquilibriumPoisons) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state_with_adjoint(reactor);
    const nts::PoisonOption option = nts::PoisonOption::equilibrium;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state, poisoned_record(state, option),
                               test_poisons(reactor, option))
                    .has_value());
    expect_members(file, contract_members(true, false, option));
}

TEST(RunRecord, FileMembersMatchOutputContractWithInputPoisons) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const nts::PoisonOption option = nts::PoisonOption::input;
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(write_poisoned(file, reactor, state, poisoned_record(state, option),
                               test_poisons(reactor, option))
                    .has_value());
    expect_members(file, contract_members(false, false, option));
}

TEST(TransientOutput, WritesHistoryFieldsAndConvergenceOfAConvergedRun) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    record.transient = nts::TransientOptions{
        .step_end_time_s = {1.0}, .step_size_s = {0.5}, .field_time_s = {0.75}};
    nts::kinetics::Transient transient;
    transient.converged = true;
    transient.skipped_face_updates = 4;
    transient.largest_nodal_power_change = 2.0e-8;
    record.transient->nodal_update_threshold = 0.0;
    record.transient->nodal_update_tolerance = 1.0e-7;
    record.transient->nodal_update_limit = 3;
    transient.largest_coupling_correction_ratio = 0.25;
    transient.history.resize(3);
    transient.history[0].power_w = 1.0e6;
    transient.history[1] = {.time_s = 0.5,
                            .power_w = 1.1e6,
                            .step_s = 0.5,
                            .theta = 1.0,
                            .residual = 1.0e-7,
                            .linear_iterations = 12,
                            .nodal_updates = 2,
                            .rod_bank_position = {},
                            .thermal = std::nullopt,
                            .poisons = std::nullopt,
                            .edits = std::nullopt};
    transient.history[2] = {.time_s = 0.75,
                            .power_w = 1.2e6,
                            .step_s = 0.25,
                            .theta = 0.5,
                            .residual = 3.0e-7,
                            .linear_iterations = 10,
                            .nodal_updates = 1,
                            .rod_bank_position = {},
                            .thermal = std::nullopt,
                            .poisons = std::nullopt,
                            .edits = std::nullopt};
    transient.fields.push_back(
        nts::kinetics::TransientFields{.time_s = 0.75,
                                       .power_w = std::vector<double>(reactor.node_count(), 2.0e6),
                                       .flux = std::vector<double>(2 * reactor.node_count(), 1.5),
                                       .node_states = {},
                                       .poisons = std::nullopt});
    const std::vector<double> ratios{1.0, 1.0};
    const nts::TransientOutput output{
        .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
    record.classification = nts::classify_run_with_transient(record.classification, transient);
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                  std::nullopt, std::nullopt, output)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group transient_group = h5.openGroup("transient");
    const H5::Group history = transient_group.openGroup("history");
    EXPECT_EQ(double_array(history, "time", 3), (std::vector<double>{0.0, 0.5, 0.75}));
    EXPECT_EQ(int_array(history, "linear_iterations", 3), (std::vector<std::int64_t>{0, 12, 10}));
    EXPECT_EQ(double_array(history, "power", 3), (std::vector<double>{1.0e6, 1.1e6, 1.2e6}));
    EXPECT_EQ(double_array(history, "step_size", 3), (std::vector<double>{0.0, 0.5, 0.25}));
    EXPECT_EQ(double_array(history, "theta", 3), (std::vector<double>{0.0, 1.0, 0.5}));
    EXPECT_EQ(double_array(history, "residual", 3), (std::vector<double>{0.0, 1.0e-7, 3.0e-7}));
    EXPECT_EQ(int_array(history, "nodal_updates", 3), (std::vector<std::int64_t>{0, 2, 1}));
    EXPECT_FALSE(history.nameExists("rod_bank_position"));
    EXPECT_FALSE(history.nameExists("reactivity"));
    EXPECT_FALSE(history.nameExists("point_kinetics"));
    const H5::Group fields = transient_group.openGroup("fields");
    EXPECT_EQ(double_array(fields, "time", 1), (std::vector<double>{0.75}));
    EXPECT_EQ(dims_of(fields.openDataSet("flux")),
              (std::vector<hsize_t>{1, 2, static_cast<hsize_t>(reactor.nz()),
                                    static_cast<hsize_t>(reactor.ny()),
                                    static_cast<hsize_t>(reactor.nx())}));

    const H5::Group run_record = h5.openGroup("run_record");
    const H5::Group convergence = run_record.openGroup("transient_convergence");
    EXPECT_EQ(int_dataset(convergence, "converged"), 1);
    EXPECT_EQ(int_dataset(convergence, "steps"), 2);
    EXPECT_EQ(int_dataset(convergence, "linear_iterations"), 22);
    EXPECT_EQ(int_dataset(convergence, "nodal_updates"), 3);
    EXPECT_EQ(int_dataset(convergence, "skipped_face_updates"), 4);
    EXPECT_DOUBLE_EQ(double_dataset(convergence, "largest_coupling_correction_ratio"), 0.25);
    EXPECT_DOUBLE_EQ(double_dataset(convergence, "largest_nodal_power_change"), 2.0e-8);
    EXPECT_DOUBLE_EQ(double_dataset(convergence, "largest_residual"), 3.0e-7);
    EXPECT_DOUBLE_EQ(double_dataset(convergence, "smallest_step"), 0.25);
    EXPECT_DOUBLE_EQ(double_dataset(convergence, "largest_step"), 0.5);
    EXPECT_EQ(double_array(convergence, "delayed_fraction_ratio", 2), ratios);
    const H5::Group settings = run_record.openGroup("options").openGroup("transient");
    EXPECT_EQ(int_dataset(settings, "exponential_transform"), 1);
    EXPECT_DOUBLE_EQ(double_dataset(settings, "nodal_update_threshold"), 0.0);
    EXPECT_DOUBLE_EQ(double_dataset(settings, "nodal_update_tolerance"), 1.0e-7);
    EXPECT_EQ(int_dataset(settings, "nodal_update_limit"), 3);
}

// Output contract §5c: moving poisons in the history, the fields and the options.
TEST(TransientOutput, WritesTheMovingPoisons) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    nts::TransientOptions options;
    options.step_end_time_s = {1.0, 2.0};
    options.step_size_s = {1.0, 1.0};
    options.field_time_s = {1.0};
    options.theta = {0.5, 1.0};
    options.moving_poisons = true;
    record.transient = options;
    nts::kinetics::Transient transient;
    transient.converged = true;
    transient.source_level_steps = 6;
    transient.history.resize(2);
    for (std::size_t n = 0; n < 2; ++n) {
        const double shift = 10.0 * static_cast<double>(n);
        nts::kinetics::TransientLevel& level = transient.history[n];
        level.time_s = static_cast<double>(n);
        level.coupled_passes = 3;
        level.poisons = nts::kinetics::PoisonMeans{.iodine_per_cm3 = 1.0 + shift,
                                                   .xenon_per_cm3 = 2.0 + shift,
                                                   .promethium_per_cm3 = 3.0 + shift,
                                                   .samarium_per_cm3 = 4.0 + shift};
    }
    const std::size_t count = reactor.node_count();
    transient.fields.push_back(nts::kinetics::TransientFields{
        .time_s = 1.0,
        .power_w = std::vector<double>(count, 1.0),
        .flux = std::vector<double>(2 * count, 1.0),
        .node_states = {},
        .poisons = nts::PoisonDensities{.iodine_per_cm3 = std::vector<double>(count, 5.0),
                                        .xenon_per_cm3 = std::vector<double>(count, 6.0),
                                        .promethium_per_cm3 = std::vector<double>(count, 7.0),
                                        .samarium_per_cm3 = std::vector<double>(count, 8.0)}});
    const std::vector<double> ratios{1.0, 1.0};
    const nts::TransientOutput output{
        .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                  std::nullopt, std::nullopt, output)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group history = h5.openGroup("transient").openGroup("history");
    EXPECT_EQ(double_array(history, "iodine_density", 2), (std::vector<double>{1.0, 11.0}));
    EXPECT_EQ(double_array(history, "xenon_density", 2), (std::vector<double>{2.0, 12.0}));
    EXPECT_EQ(double_array(history, "promethium_density", 2), (std::vector<double>{3.0, 13.0}));
    EXPECT_EQ(double_array(history, "samarium_density", 2), (std::vector<double>{4.0, 14.0}));
    EXPECT_EQ(int_array(history, "coupled_passes", 2), (std::vector<std::int64_t>{3, 3}));
    EXPECT_FALSE(history.nameExists("thermal_power"));
    const H5::Group fields = h5.openGroup("transient").openGroup("fields");
    const std::vector<hsize_t> dims{1, static_cast<hsize_t>(reactor.nz()),
                                    static_cast<hsize_t>(reactor.ny()),
                                    static_cast<hsize_t>(reactor.nx())};
    for (const std::string name :
         {"iodine_density", "xenon_density", "promethium_density", "samarium_density"}) {
        EXPECT_EQ(dims_of(fields.openDataSet(name)), dims) << name;
    }
    const H5::Group run_record = h5.openGroup("run_record");
    EXPECT_EQ(int_dataset(run_record.openGroup("transient_convergence"), "source_level_steps"), 6);
    const H5::Group settings = run_record.openGroup("options").openGroup("transient");
    EXPECT_EQ(double_array(settings, "theta", 2), (std::vector<double>{0.5, 1.0}));
}

// Output contract §5c: the adjoint-weighted edits, present when the levels hold them, each value in
// its own dataset.
TEST(TransientOutput, WritesTheAdjointWeightedEditsOfEveryLevel) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    record.transient =
        nts::TransientOptions{.step_end_time_s = {1.0}, .step_size_s = {1.0}, .field_time_s = {}};
    nts::kinetics::Transient transient;
    transient.converged = true;
    transient.history.resize(2);
    transient.history[0].edits.emplace();
    nts::kinetics::AdjointEdits& edits = transient.history[1].edits.emplace();
    edits.reactivity = {.total = 1.0e-3,
                        .rods = 2.0e-3,
                        .boron = -4.0e-3,
                        .coupling_corrections = 5.0e-4,
                        .initial_operator = 6.0e-9,
                        .remainder = 7.0e-6};
    edits.point_kinetics.generation_time_s = 2.0e-5;
    edits.point_kinetics.delayed_fraction = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    edits.amplitude = 1.25;
    const std::vector<double> ratios{1.0, 1.0};
    const nts::TransientOutput output{
        .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                  std::nullopt, std::nullopt, output)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group history = h5.openGroup("transient").openGroup("history");
    const H5::Group reactivity = history.openGroup("reactivity");
    const auto last = [](const H5::Group& group, const char* name) {
        return double_array(group, name, 2).back();
    };
    EXPECT_EQ(last(reactivity, "total"), 1.0e-3);
    EXPECT_EQ(last(reactivity, "rods"), 2.0e-3);
    EXPECT_EQ(last(reactivity, "boron"), -4.0e-3);
    EXPECT_EQ(last(reactivity, "coupling_corrections"), 5.0e-4);
    EXPECT_EQ(last(reactivity, "initial_operator"), 6.0e-9);
    EXPECT_EQ(last(reactivity, "remainder"), 7.0e-6);
    const H5::Group point_kinetics = history.openGroup("point_kinetics");
    EXPECT_EQ(last(point_kinetics, "generation_time"), 2.0e-5);
    EXPECT_EQ(last(point_kinetics, "amplitude"), 1.25);
    EXPECT_EQ(dims_of(point_kinetics.openDataSet("effective_delayed_fraction")),
              (std::vector<hsize_t>{2, 8}));
    EXPECT_EQ(double_array(point_kinetics, "effective_delayed_fraction", 16).at(10), 3.0);
}

// Output contract §5c with feedback: each thermal quantity in its own dataset, the node states at
// the field times, and the parts of the reactivity from the fuel and the moderator.
TEST(TransientOutput, WritesTheThermalSideOfEveryLevel) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    record.transient = nts::TransientOptions{
        .step_end_time_s = {1.0}, .step_size_s = {1.0}, .field_time_s = {1.0}};
    record.transient->coupling_sequence = nts::CouplingSequence::parcs;
    record.transient->decay_heat = true;
    nts::kinetics::Transient transient;
    transient.failed_step = 2;
    transient.failed_time_s = 2.0;
    transient.failure = "a rod gave up";
    transient.rejected_steps = 3;
    transient.history.resize(2);
    for (nts::kinetics::TransientLevel& level : transient.history) {
        level.thermal.emplace();
        level.edits.emplace();
    }
    nts::kinetics::TransientLevel& last_level = transient.history[1];
    last_level.coupled_passes = 4;
    last_level.pass_power_change = 1.0e-5;
    last_level.pass_state_change = 2.0e-5;
    last_level.thermal = nts::kinetics::ThermalLevel{.thermal_power_w = 1.0,
                                                     .coolant_heat_w = 2.0,
                                                     .coolant_outflow_w = 3.0,
                                                     .fuel_energy_j = 4.0,
                                                     .coolant_energy_j = 5.0,
                                                     .decay_energy_j = 6.0,
                                                     .energy_defect = 7.0,
                                                     .doppler_temperature_k = 8.0,
                                                     .fuel_centre_temperature_k = 9.0};
    nts::kinetics::Reactivity& reactivity = last_level.edits.emplace().reactivity;
    reactivity.doppler = -1.0e-3;
    reactivity.moderator = -2.0e-3;
    transient.fields.push_back(
        nts::kinetics::TransientFields{.time_s = 1.0,
                                       .power_w = std::vector<double>(reactor.node_count(), 1.0),
                                       .flux = std::vector<double>(2 * reactor.node_count(), 1.0),
                                       .node_states = nodes,
                                       .poisons = std::nullopt});
    const std::vector<double> ratios{1.0, 1.0};
    const nts::TransientOutput output{
        .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    ASSERT_TRUE(nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                  std::nullopt, std::nullopt, output)
                    .has_value());

    const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
    const H5::Group group = h5.openGroup("transient");
    const H5::Group history = group.openGroup("history");
    const std::vector<std::pair<const char*, double>> expected{
        {"pass_power_change", 1.0e-5},
        {"pass_state_change", 2.0e-5},
        {"thermal_power", 1.0},
        {"coolant_heat", 2.0},
        {"coolant_outflow", 3.0},
        {"fuel_energy", 4.0},
        {"coolant_energy", 5.0},
        {"decay_energy", 6.0},
        {"energy_defect", 7.0},
        {"doppler_temperature", 8.0},
        {"fuel_centre_temperature", 9.0},
        {"reactivity/doppler", -1.0e-3},
        {"reactivity/moderator", -2.0e-3},
    };
    for (const auto& [name, value] : expected) {
        EXPECT_EQ(double_array(history, name, 2), (std::vector<double>{0.0, value})) << name;
    }
    EXPECT_EQ(int_array(history, "coupled_passes", 2), (std::vector<std::int64_t>{0, 4}));
    const H5::Group fields = group.openGroup("fields");
    const std::vector<double> density =
        double_array(fields, "moderator_density", reactor.position_count());
    const std::vector<double> doppler =
        double_array(fields, "doppler_temperature", reactor.position_count());
    const std::vector<double> moderator =
        double_array(fields, "moderator_temperature", reactor.position_count());
    for (std::size_t node = 0; node < nodes.size(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        EXPECT_EQ(density.at(position), nodes[node].moderator_density_kg_m3);
        EXPECT_EQ(doppler.at(position), nodes[node].doppler_temperature_k);
        EXPECT_EQ(moderator.at(position), nodes[node].moderator_temperature_k);
    }
    const H5::Group run_record = h5.openGroup("run_record");
    const H5::Group convergence = run_record.openGroup("transient_convergence");
    EXPECT_EQ(int_dataset(convergence, "rejected_steps"), 3);
    EXPECT_EQ(int_dataset(convergence, "decay_heat"), 1);
    EXPECT_EQ(string_dataset(convergence, "failure"), "a rod gave up");
    const H5::Group settings = run_record.openGroup("options").openGroup("transient");
    EXPECT_EQ(string_dataset(settings, "coupling_sequence"), "parcs");
    EXPECT_EQ(int_dataset(settings, "decay_heat"), 1);
}

// Every value of the pressurizer and its relief tank under its name.
TEST(TransientOutput, WritesThePressurizerOfEveryLevel) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    record.transient =
        nts::TransientOptions{.step_end_time_s = {1.0}, .step_size_s = {1.0}, .field_time_s = {}};
    nts::kinetics::Transient transient;
    transient.history.resize(2);
    using Level = nts::kinetics::PressurizerLevel;
    const auto set = [&transient](const std::optional<Level>& first,
                                  const std::optional<Level>& last) {
        transient.history[0].thermal.emplace().loop.emplace().pressurizer = first;
        transient.history[1].thermal.emplace().loop.emplace().pressurizer = last;
    };
    set(Level{.relief_tank = Level::ReliefTank{}},
        Level{.water_volume_m3 = 1.0,
              .water_mass_kg = 2.0,
              .steam_mass_kg = 3.0,
              .water_enthalpy_j_per_kg = 4.0,
              .steam_enthalpy_j_per_kg = 5.0,
              .heater_power_w = 6.0,
              .spray_flow_kg_per_s = 7.0,
              .relief_flow_kg_per_s = 8.0,
              .safety_flow_kg_per_s = 9.0,
              .volume_defect = 10.0,
              .relief_tank =
                  Level::ReliefTank{.temperature_k = 11.0, .pressure_pa = 12.0, .broken = true}});
    const std::vector<double> ratios{1.0, 1.0};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    const auto write = [&] {
        const nts::TransientOutput output{
            .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
        return nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                 std::nullopt, std::nullopt, output)
            .has_value();
    };
    ASSERT_TRUE(write());
    {
        const H5::H5File h5(file.string(), H5F_ACC_RDONLY);
        const H5::Group group = h5.openGroup("transient/history/pressurizer");
        const std::vector<std::pair<const char*, double>> expected{
            {"water_volume", 1.0},
            {"water_mass", 2.0},
            {"steam_mass", 3.0},
            {"water_enthalpy", 4.0},
            {"steam_enthalpy", 5.0},
            {"heater_power", 6.0},
            {"spray_flow", 7.0},
            {"relief_valve_flow", 8.0},
            {"safety_valve_flow", 9.0},
            {"volume_defect", 10.0},
            {"relief_tank/temperature", 11.0},
            {"relief_tank/pressure", 12.0}};
        for (const auto& [name, value] : expected) {
            EXPECT_EQ(double_array(group, name, 2), (std::vector<double>{0.0, value})) << name;
        }
        EXPECT_EQ(int_array(group.openGroup("relief_tank"), "broken", 2),
                  (std::vector<std::int64_t>{0, 1}));
    }
    // Without a tank no group of it, without a pressurizer none at all.
    set(Level{}, Level{});
    ASSERT_TRUE(write());
    EXPECT_FALSE(H5::H5File(file.string(), H5F_ACC_RDONLY)
                     .openGroup("transient/history/pressurizer")
                     .nameExists("relief_tank"));
    set(std::nullopt, std::nullopt);
    ASSERT_TRUE(write());
    EXPECT_FALSE(H5::H5File(file.string(), H5F_ACC_RDONLY)
                     .openGroup("transient/history")
                     .nameExists("pressurizer"));
}

// The charging and the moving boron of every level under their names.
TEST(TransientOutput, WritesChargingAndBoronOfEveryLevel) {
    const nts::ReactorDescription reactor = test_reactor();
    const nts::SteadyState state = test_state(reactor);
    const std::vector<nts::NodeState> nodes = test_node_states(reactor);
    nts::RunRecord record = test_record(state, nts::ClampCounts{});
    record.transient =
        nts::TransientOptions{.step_end_time_s = {1.0}, .step_size_s = {1.0}, .field_time_s = {}};
    nts::kinetics::Transient transient;
    transient.history.resize(2);
    using Charging = nts::kinetics::ChargingLevel;
    using Boron = nts::kinetics::BoronLevel;
    const auto set = [&transient](std::size_t level, const std::optional<Charging>& charging,
                                  const std::optional<Boron>& boron) {
        nts::kinetics::LoopLevel& loop = transient.history[level].thermal.emplace().loop.emplace();
        loop.charging = charging;
        loop.boron = boron;
    };
    set(0, Charging{}, Boron{.pressurizer_ppm = 0.0});
    set(1, Charging{.flow_kg_per_s = 1.0, .seal_flow_kg_per_s = 2.0, .heat_loss_w = 3.0},
        Boron{.charged_ppm = 4.0,
              .core_inlet_ppm = 5.0,
              .lowest_inlet_ppm = 6.0,
              .highest_inlet_ppm = 7.0,
              .core_ppm = 8.0,
              .loop_ppm = 9.0,
              .pressurizer_ppm = 10.0,
              .mass_kg = 11.0,
              .defect = 12.0});
    const std::vector<double> ratios{1.0, 1.0};
    const TestDirectory scratch;
    const std::filesystem::path file = scratch.path() / "output.h5";
    const auto write = [&] {
        const nts::TransientOutput output{
            .transient = transient, .delayed_fraction_ratio = ratios, .pump_names = {}};
        return nts::write_output(file, reactor, state, nodes, record, std::nullopt, std::nullopt,
                                 std::nullopt, std::nullopt, output)
            .has_value();
    };
    ASSERT_TRUE(write());
    {
        const H5::Group group =
            H5::H5File(file.string(), H5F_ACC_RDONLY).openGroup("transient/history");
        const std::vector<std::pair<const char*, double>> expected{
            {"charging/flow", 1.0},       {"charging/seal_flow", 2.0}, {"charging/heat_loss", 3.0},
            {"boron/charged", 4.0},       {"boron/core_inlet", 5.0},   {"boron/lowest_inlet", 6.0},
            {"boron/highest_inlet", 7.0}, {"boron/core", 8.0},         {"boron/loop", 9.0},
            {"boron/pressurizer", 10.0},  {"boron/mass", 11.0},        {"boron/defect", 12.0}};
        for (const auto& [name, value] : expected) {
            EXPECT_EQ(double_array(group, name, 2), (std::vector<double>{0.0, value})) << name;
        }
    }
    set(0, std::nullopt, std::nullopt);
    set(1, std::nullopt, std::nullopt);
    ASSERT_TRUE(write());
    const H5::Group group =
        H5::H5File(file.string(), H5F_ACC_RDONLY).openGroup("transient/history");
    EXPECT_FALSE(group.nameExists("charging"));
    EXPECT_FALSE(group.nameExists("boron"));
}

TEST(RunRecord, ClassifiesFailedTransientAsStatusThreeWithItsTimeStep) {
    nts::kinetics::Transient transient;
    transient.failed_step = 4;
    transient.failed_time_s = 2.5;
    const nts::RunClassification steady =
        nts::classify_run(converged_state(), std::nullopt, 10000, nts::ClampCounts{});
    const nts::RunClassification result = nts::classify_run_with_transient(steady, transient);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::not_converged);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "not converged: time step 4 at 2.5 s");
    transient.failure = "flow reversal";
    EXPECT_EQ(nts::classify_run_with_transient(steady, transient).reason,
              "not converged: time step 4 at 2.5 s: flow reversal");
}

TEST(RunRecord, ClassifiesTransientClampsAsStatusFourWithTheLargestStep) {
    nts::kinetics::Transient transient;
    transient.converged = true;
    transient.history.resize(4);
    transient.history[2].clamped_nodes = 5;
    transient.history[3].clamped_nodes = 1;
    const nts::RunClassification steady =
        nts::classify_run(converged_state(), std::nullopt, 10000, nts::ClampCounts{});
    const nts::RunClassification result = nts::classify_run_with_transient(steady, transient);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::clamped);
    EXPECT_FALSE(result.valid);
    EXPECT_EQ(result.reason, "converged with table clamps: 5 node-axis clamps in a time step");
}

TEST(RunRecord, AFailedTransientOutranksSteadyClampsAndASteadyFailureOutranksIt) {
    nts::ClampCounts clamps{};
    clamps[0][1] = 2;
    nts::kinetics::Transient transient;
    transient.failed_step = 1;
    transient.failed_time_s = 0.5;
    const nts::RunClassification clamped =
        nts::classify_run(converged_state(), std::nullopt, 10000, clamps);
    EXPECT_EQ(nts::classify_run_with_transient(clamped, transient).reason,
              "not converged: time step 1 at 0.5 s");
    const nts::RunClassification failed{
        .exit_status = nts::ExitStatus::not_converged, .valid = false, .reason = "steady"};
    EXPECT_EQ(nts::classify_run_with_transient(failed, transient).reason, "steady");
}

TEST(RunRecord, SteadyClampsKeepTheirReasonOverTransientClamps) {
    nts::ClampCounts clamps{};
    clamps[0][1] = 2;
    const nts::RunClassification steady =
        nts::classify_run(converged_state(), std::nullopt, 10000, clamps);
    nts::kinetics::Transient transient;
    transient.converged = true;
    transient.history.resize(2);
    transient.history[1].clamped_nodes = 4;
    const nts::RunClassification result = nts::classify_run_with_transient(steady, transient);
    EXPECT_EQ(result.exit_status, nts::ExitStatus::clamped);
    EXPECT_EQ(result.reason, "converged with table clamps: 2 node-axis clamps");
}
