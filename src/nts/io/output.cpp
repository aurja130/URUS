// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/output.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/plant_parts.hpp"
#include "nts/couple/plant_run.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/reactivity.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <H5Cpp.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <variant>
#include <vector>

namespace nts {
namespace {

// Output contract §1, §5, §6: the units, exactly as tabled.
constexpr std::string_view flux_units = "cm^-2 s^-1";
constexpr std::string_view power_units = "W";
constexpr std::string_view energy_units = "J";
constexpr std::string_view power_density_units = "W cm^-3";
constexpr std::string_view dimensionless_units = "1";
constexpr std::string_view time_units = "s";
constexpr std::string_view temperature_units = "K";
constexpr std::string_view density_units = "kg m^-3";
constexpr std::string_view boron_units = "ppm";
constexpr std::string_view mass_flow_units = "kg s^-1";
constexpr std::string_view enthalpy_units = "J kg^-1";
constexpr std::string_view pressure_units = "Pa";
constexpr std::string_view mass_units = "kg";
constexpr std::string_view volume_units = "m^3";
constexpr std::string_view speed_units = "rad s^-1";
constexpr std::string_view length_units = "cm";
constexpr std::string_view number_density_units = "cm^-3";
constexpr std::string_view rod_mixing_method =
    "rodded and unrodded data mixed per absorber zone with w = alpha zeta and constant input alpha "
    "(TM Eqs. (8.1)-(8.2), PARCS Eq. (9.4)); no cusping correction";
constexpr std::string_view corrected_rod_mixing_method =
    "rodded and unrodded data mixed per absorber zone with the fluxes of the three-node problem "
    "around the tip (TM §8.3, PARCS §9.3)";

// Output contract §6, methods/.
// TM Eqs. (4.8)-(4.12) with the safeguarded rule; (4.8)-(4.9) with the parcs rule.
std::string_view eigenvalue_iteration_method(WielandtShiftRule rule) {
    switch (rule) {
    case WielandtShiftRule::safeguarded:
        return "Wielandt-shifted inverse iteration with the safeguarded shift "
               "(TM Eqs. (4.8)-(4.12))";
    case WielandtShiftRule::parcs:
        return "Wielandt-shifted inverse iteration (TM Eqs. (4.8)-(4.9))";
    }
    std::unreachable();
}
constexpr std::string_view linear_solver_method = "BiCGSTAB (PARCS §3.2.1)";
constexpr std::string_view preconditioner_method = "BILU3D (PARCS §3.2.3-3.2.6)";
// Output contract §6, methods/boron_search.
constexpr std::string_view boron_search_method =
    "critical boron by the secant step on the latest two (boron, k_eff) pairs, the first step "
    "from the worth estimate, limited and kept in the library boron range (TM Eq. (6.1), §6.3)";
// Output contract §6, methods/coupling.
constexpr std::string_view stated_coupling_method = "stated node states";
constexpr std::string_view picard_coupling_method =
    "Picard iteration of node powers and node states (TM §18.2)";
// TM Eq. (9.1) and §4.7 (D6): the transposed system is solved with the forward rule's shift; the
// parcs rule keeps the present string.
std::string_view adjoint_iteration_method(WielandtShiftRule rule) {
    switch (rule) {
    case WielandtShiftRule::safeguarded:
        return "Wielandt-shifted inverse iteration with the safeguarded shift on the transposed "
               "final CMFD system (TM Eqs. (4.12), (9.1), PARCS §9.4)";
    case WielandtShiftRule::parcs:
        return "Wielandt-shifted inverse iteration on the transposed final CMFD system "
               "(TM Eq. (9.1), PARCS §9.4)";
    }
    std::unreachable();
}

// Output contract §6, methods/poisons: the poison option as used.
std::string_view poisons_method(PoisonOption option) {
    switch (option) {
    case PoisonOption::none:
        return "none";
    case PoisonOption::equilibrium:
        return "equilibrium xenon and samarium (TM Eq. (10.3)) at every nodal-update point, "
               "absorption by TM Eq. (10.9)";
    case PoisonOption::input:
        return "input xenon and samarium densities, absorption by TM Eq. (10.9)";
    }
    std::unreachable();
}

H5::StrType utf8_string_type() {
    H5::StrType const type(H5::PredType::C_S1, H5T_VARIABLE);
    type.setCset(H5T_CSET_UTF8);
    return type;
}

// `Location` is H5::H5File or a group or dataset (anything that creates attributes).
template <typename Location>
void write_int_attribute(const Location& location, const std::string& name, std::int64_t value) {
    location.createAttribute(name, H5::PredType::STD_I64LE, H5::DataSpace(H5S_SCALAR))
        .write(H5::PredType::NATIVE_INT64, &value);
}

template <typename Location>
void write_string_attribute(const Location& location, const std::string& name,
                            std::string_view value) {
    const H5::StrType type = utf8_string_type();
    const std::string text(value);
    const char* pointer = text.c_str();
    location.createAttribute(name, type, H5::DataSpace(H5S_SCALAR))
        .write(type, static_cast<const void*>(&pointer));
}

void write_scalar_int(const H5::Group& group, const std::string& name, std::int64_t value) {
    group.createDataSet(name, H5::PredType::STD_I64LE, H5::DataSpace(H5S_SCALAR))
        .write(&value, H5::PredType::NATIVE_INT64);
}

// A float64 scalar; the `units` attribute is written only when `units` is not empty.
void write_scalar_double(const H5::Group& group, const std::string& name, double value,
                         std::string_view units = {}) {
    const H5::DataSet dataset =
        group.createDataSet(name, H5::PredType::IEEE_F64LE, H5::DataSpace(H5S_SCALAR));
    dataset.write(&value, H5::PredType::NATIVE_DOUBLE);
    if (!units.empty()) {
        write_string_attribute(dataset, "units", units);
    }
}

void write_scalar_string(const H5::Group& group, const std::string& name, std::string_view value) {
    const H5::StrType type = utf8_string_type();
    const std::string text(value);
    const char* pointer = text.c_str();
    group.createDataSet(name, type, H5::DataSpace(H5S_SCALAR))
        .write(static_cast<const void*>(&pointer), type);
}

H5::DataSet create_array(const H5::Group& group, const std::string& name, const H5::DataType& type,
                         const std::vector<hsize_t>& dims) {
    const H5::DataSpace space(static_cast<int>(dims.size()), dims.data());
    return group.createDataSet(name, type, space);
}

void write_double_array(const H5::Group& group, const std::string& name,
                        std::span<const double> values, const std::vector<hsize_t>& dims,
                        std::string_view units) {
    const H5::DataSet dataset = create_array(group, name, H5::PredType::IEEE_F64LE, dims);
    if (!values.empty()) {
        dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
    write_string_attribute(dataset, "units", units);
}

// Output contract §6, options/: a float64 setting array, without units; an empty array holds no
// data.
void write_setting_array(const H5::Group& group, const std::string& name,
                         std::span<const double> values) {
    const H5::DataSet dataset =
        create_array(group, name, H5::PredType::IEEE_F64LE, {static_cast<hsize_t>(values.size())});
    if (!values.empty()) {
        dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
}

void write_int_array(const H5::Group& group, const std::string& name,
                     std::span<const std::int64_t> values, const std::vector<hsize_t>& dims) {
    create_array(group, name, H5::PredType::STD_I64LE, dims)
        .write(values.data(), H5::PredType::NATIVE_INT64);
}

void write_string_array(const H5::Group& group, const std::string& name,
                        const std::vector<std::string>& values) {
    const H5::StrType type = utf8_string_type();
    const std::vector<hsize_t> dims{static_cast<hsize_t>(values.size())};
    std::vector<const char*> pointers;
    pointers.reserve(values.size());
    for (const std::string& value : values) {
        pointers.push_back(value.c_str());
    }
    create_array(group, name, type, dims).write(static_cast<const void*>(pointers.data()), type);
}

// Dimensions [nz][ny][nx] of an array over positions (output contract §1).
std::vector<hsize_t> position_dims(const ReactorDescription& reactor) {
    return {static_cast<hsize_t>(reactor.nz()), static_cast<hsize_t>(reactor.ny()),
            static_cast<hsize_t>(reactor.nx())};
}

// Output contract §4: the forward eigenvalue, and the adjoint one with its difference when an
// adjoint was solved (TM Eq. (9.1)).
void write_eigenvalue(const H5::H5File& file, const SteadyState& state) {
    const H5::Group group = file.createGroup("eigenvalue");
    write_scalar_double(group, "k_eff", state.k_eff, dimensionless_units);
    if (state.adjoint) {
        write_scalar_double(group, "adjoint_k_eff", state.adjoint->k_eff, dimensionless_units);
        write_scalar_double(group, "adjoint_eigenvalue_difference",
                            state.adjoint->k_eff - state.k_eff, dimensionless_units);
    }
}

// Output contract §5: a node-averaged flux (unknown_index layout) scattered to the positions of the
// reactor, excluded positions NaN.
std::vector<double> scatter_flux(const ReactorDescription& reactor, std::span<const double> flux) {
    constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
    const std::size_t positions = reactor.position_count();
    const std::size_t nodes = reactor.node_count();
    NTS_ASSERT(flux.size() == energy_group_count * nodes,
               "scatter_flux: flux is not in unknown_index layout");
    std::vector<double> scattered(energy_group_count * positions, not_a_number);
    for (std::size_t node = 0; node < nodes; ++node) {
        const std::size_t position = reactor.node_positions[node];
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            scattered[(group * positions) + position] = flux[unknown_index(node, group)];
        }
    }
    return scattered;
}

// Output contract §5: one value per node scattered to the positions of the reactor, excluded
// positions NaN.
std::vector<double> scatter_node_values(const ReactorDescription& reactor,
                                        std::span<const double> values) {
    constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
    NTS_ASSERT(values.size() == reactor.node_count(),
               "scatter_node_values: values do not match the reactor's nodes");
    std::vector<double> scattered(reactor.position_count(), not_a_number);
    for (std::size_t node = 0; node < values.size(); ++node) {
        scattered[reactor.node_positions[node]] = values[node];
    }
    return scattered;
}

// Output contract §5: the node states the final cross sections were evaluated at.
void write_node_states(const H5::Group& group, const ReactorDescription& reactor,
                       std::span<const NodeState> node_states) {
    std::vector<double> doppler;
    std::vector<double> density;
    std::vector<double> moderator;
    std::vector<double> boron;
    for (const NodeState& node : node_states) {
        doppler.push_back(node.doppler_temperature_k);
        density.push_back(node.moderator_density_kg_m3);
        moderator.push_back(node.moderator_temperature_k);
        boron.push_back(node.boron_ppm);
    }
    const std::vector<hsize_t> dims = position_dims(reactor);
    write_double_array(group, "doppler_temperature", scatter_node_values(reactor, doppler), dims,
                       temperature_units);
    write_double_array(group, "moderator_temperature", scatter_node_values(reactor, moderator),
                       dims, temperature_units);
    write_double_array(group, "moderator_density", scatter_node_values(reactor, density), dims,
                       density_units);
    write_double_array(group, "boron", scatter_node_values(reactor, boron), dims, boron_units);
}

// Output contract §5: node values scattered to positions, excluded positions NaN; the adjoint flux
// when an adjoint was solved.
void write_fields(const H5::H5File& file, const ReactorDescription& reactor,
                  const SteadyState& state, std::span<const NodeState> node_states,
                  const std::optional<ThermalHydraulicOutput>& thermal_hydraulics) {
    constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
    const std::size_t positions = reactor.position_count();
    const std::size_t nodes = reactor.node_count();
    NTS_ASSERT(state.power_w.size() == nodes && state.volume_cm3.size() == nodes,
               "write_fields: node arrays do not match the reactor");

    std::vector<double> power(positions, not_a_number);
    std::vector<double> density(positions, not_a_number);
    for (std::size_t node = 0; node < nodes; ++node) {
        const std::size_t position = reactor.node_positions[node];
        // TM Eq. (3.10) gives the node power; the density is P^m / V^m (output contract §5).
        power[position] = state.power_w[node];
        density[position] = state.power_w[node] / state.volume_cm3[node];
    }

    std::vector<hsize_t> flux_dims = position_dims(reactor);
    flux_dims.insert(flux_dims.begin(), static_cast<hsize_t>(energy_group_count));
    const H5::Group group = file.createGroup("fields");
    write_double_array(group, "flux", scatter_flux(reactor, state.flux), flux_dims, flux_units);
    write_double_array(group, "power", power, position_dims(reactor), power_units);
    write_double_array(group, "power_density", density, position_dims(reactor),
                       power_density_units);
    if (state.adjoint) {
        write_double_array(group, "adjoint_flux", scatter_flux(reactor, state.adjoint->flux),
                           flux_dims, dimensionless_units);
    }
    write_node_states(group, reactor, node_states);
    if (thermal_hydraulics) {
        const couple::ThermalHydraulicState& rods = thermal_hydraulics->state;
        write_double_array(group, "fuel_centreline_temperature",
                           scatter_node_values(reactor, rods.centreline_temperature_k),
                           position_dims(reactor), temperature_units);
        write_double_array(group, "fuel_surface_temperature",
                           scatter_node_values(reactor, rods.fuel_surface_temperature_k),
                           position_dims(reactor), temperature_units);
        write_double_array(group, "clad_surface_temperature",
                           scatter_node_values(reactor, rods.clad_surface_temperature_k),
                           position_dims(reactor), temperature_units);
    }
}

// Output contract §5, the poison densities: xenon and samarium with every poison option, iodine
// and promethium with `equilibrium` only; NaN at excluded positions.
void write_poison_densities(const H5::H5File& file, const ReactorDescription& reactor,
                            PoisonOption option, const PoisonDensities& densities) {
    const H5::Group group = file.openGroup("fields");
    const std::vector<hsize_t> dims = position_dims(reactor);
    write_double_array(group, "xenon_density",
                       scatter_node_values(reactor, densities.xenon_per_cm3), dims,
                       number_density_units);
    write_double_array(group, "samarium_density",
                       scatter_node_values(reactor, densities.samarium_per_cm3), dims,
                       number_density_units);
    if (option == PoisonOption::equilibrium) {
        write_double_array(group, "iodine_density",
                           scatter_node_values(reactor, densities.iodine_per_cm3), dims,
                           number_density_units);
        write_double_array(group, "promethium_density",
                           scatter_node_values(reactor, densities.promethium_per_cm3), dims,
                           number_density_units);
    }
}

// Output contract §5a: the rod banks as used, their positions and tip elevations, and the rodded
// fraction and flux weight of every zone at every position; NaN at excluded positions, 0 where no
// bank or zone acts.
void write_rods(const H5::H5File& file, const ReactorDescription& reactor, const RodOutput& rods) {
    constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
    const H5::Group group = file.createGroup("rods");
    const std::size_t bank_count = rods.banks.size();
    const std::size_t positions = reactor.position_count();
    std::size_t zone_max = 0;
    std::vector<std::string> names;
    names.reserve(bank_count);
    for (const RodBank& bank : rods.banks) {
        zone_max = std::max(zone_max, bank.zone_length_cm.size());
        names.push_back(bank.name);
    }
    const std::vector<hsize_t> bank_dims{static_cast<hsize_t>(bank_count)};
    write_string_array(group, "bank_name", names);
    write_double_array(group, "bank_position", rods.positions, bank_dims, dimensionless_units);
    write_double_array(group, "tip_elevation", rods.weights.tip_elevation_cm, bank_dims,
                       length_units);

    std::vector<double> fraction(zone_max * positions, not_a_number);
    std::vector<double> weight(zone_max * energy_group_count * positions, not_a_number);
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        for (std::size_t zone = 0; zone < zone_max; ++zone) {
            fraction[(zone * positions) + position] = 0.0;
            for (std::size_t group_index = 0; group_index < energy_group_count; ++group_index) {
                weight[(((zone * energy_group_count) + group_index) * positions) + position] = 0.0;
            }
        }
    }
    for (const NodeRods& node : rods.weights.nodes) {
        const std::size_t position = reactor.node_positions[node.node];
        for (std::size_t zone = 0; zone < node.zones.size(); ++zone) {
            const ZoneWeight& applied = node.zones[zone];
            fraction[(zone * positions) + position] = applied.rodded_fraction;
            for (std::size_t group_index = 0; group_index < energy_group_count; ++group_index) {
                weight[(((zone * energy_group_count) + group_index) * positions) + position] =
                    applied.flux_weight[group_index];
            }
        }
    }
    std::vector<hsize_t> fraction_dims = position_dims(reactor);
    fraction_dims.insert(fraction_dims.begin(), static_cast<hsize_t>(zone_max));
    std::vector<hsize_t> weight_dims = position_dims(reactor);
    weight_dims.insert(weight_dims.begin(), static_cast<hsize_t>(energy_group_count));
    weight_dims.insert(weight_dims.begin(), static_cast<hsize_t>(zone_max));
    write_double_array(group, "rodded_fraction", fraction, fraction_dims, dimensionless_units);
    write_double_array(group, "flux_weight", weight, weight_dims, dimensionless_units);
    const std::size_t partly = rods.weights.partly_rodded_node_count;
    write_scalar_int(group, "partly_rodded_nodes", static_cast<std::int64_t>(partly));
    if (partly > 0 && !rods.cusping_corrected) {
        write_scalar_string(group, "cusping_note", rod_cusping_note(partly));
    }
}

// Output contract §6, convergence/ and adjoint_convergence/: `name` is the name of the group.
void write_convergence(const H5::Group& run_record, const std::string& name,
                       const ConvergenceState& convergence,
                       double largest_coupling_correction_ratio) {
    const H5::Group group = run_record.createGroup(name);
    write_scalar_int(group, "converged", convergence.converged ? 1 : 0);
    write_scalar_int(group, "outer_iterations", convergence.outer_iterations);
    write_scalar_int(group, "inner_iterations", convergence.inner_iterations);
    write_scalar_int(group, "nodal_updates", convergence.nodal_updates);
    write_scalar_int(group, "skipped_face_updates", convergence.skipped_face_updates);
    write_scalar_int(group, "dominance_loss_faces", convergence.dominance_loss_faces);
    write_scalar_double(group, "eigenvalue_change", convergence.eigenvalue_change,
                        dimensionless_units);
    write_scalar_double(group, "fission_source_l2_change", convergence.fission_source_l2_change,
                        dimensionless_units);
    write_scalar_double(group, "fission_source_linf_change", convergence.fission_source_linf_change,
                        dimensionless_units);
    write_scalar_double(group, "residual", convergence.residual, dimensionless_units);
    write_scalar_double(group, "coupling_correction_change", convergence.coupling_correction_change,
                        dimensionless_units);
    write_scalar_double(group, "largest_coupling_correction_ratio",
                        largest_coupling_correction_ratio, dimensionless_units);
    write_scalar_double(group, "eigenvalue_lower_bound", convergence.eigenvalue_lower_bound,
                        dimensionless_units);
    write_scalar_double(group, "eigenvalue_upper_bound", convergence.eigenvalue_upper_bound,
                        dimensionless_units);
    write_scalar_int(group, "eigenvalue_bracket_proven",
                     convergence.eigenvalue_bracket_proven ? 1 : 0);
    write_scalar_int(group, "non_positive_flux_entries", convergence.non_positive_flux_entries);
}

// Output contract §6, convergence/ with `equilibrium`: the poison updates of the forward solve.
void write_poison_convergence(const H5::Group& group, const ConvergenceState& convergence) {
    write_scalar_int(group, "poison_updates", convergence.poison_updates);
    write_scalar_int(group, "poison_skipped_nodes", convergence.poison_update.skipped_nodes);
    write_scalar_double(group, "xenon_density_change",
                        convergence.poison_update.xenon_density_change, dimensionless_units);
}

// Output contract §6, convergence/ with the cusping correction: its updates in the forward solve.
void write_cusping_convergence(const H5::Group& group, const ConvergenceState& convergence) {
    write_scalar_int(group, "cusping_updates", convergence.cusping_updates);
    write_scalar_int(group, "cusping_refused_nodes", convergence.cusping_update.refused_nodes);
    write_scalar_double(group, "cusping_weight_change", convergence.cusping_update.largest_change,
                        dimensionless_units);
    write_scalar_double(group, "cusping_flux_miss", convergence.cusping_update.flux_miss,
                        dimensionless_units);
}

// Output contract §6, convergence/ with the neighbour correction: its updates in the forward solve.
void write_neighbour_convergence(const H5::Group& group, const ConvergenceState& convergence) {
    write_scalar_int(group, "neighbour_correction_updates", convergence.neighbour_updates);
    write_scalar_double(group, "neighbour_correction_change",
                        convergence.neighbour_update.largest_change, dimensionless_units);
    write_scalar_int(group, "neighbour_correction_skipped_nodes",
                     convergence.neighbour_update.skipped_nodes);
}

// Output contract §6, table_clamps/: rows in the state axis order of the library contract.
void write_table_clamps(const H5::Group& run_record, const ClampCounts& clamp_counts) {
    const H5::Group group = run_record.createGroup("table_clamps");
    std::vector<std::int64_t> counts;
    counts.reserve(state_axis_count * 2);
    for (const auto& axis : clamp_counts) {
        for (const std::size_t count : axis) {
            counts.push_back(static_cast<std::int64_t>(count));
        }
    }
    const std::vector<hsize_t> dims{static_cast<hsize_t>(state_axis_count), 2};
    write_int_array(group, "counts", counts, dims);
}

// Output contract §6, options/: every setting as used, names of problem input contract §8.
void write_options(const H5::Group& run_record, const RunRecord& record) {
    const H5::Group group = run_record.createGroup("options");
    const SolverOptions& options = record.options;
    write_scalar_string(group, "kernel", kernel_choice_name(options.kernel));
    write_scalar_double(group, "kernel_switch_threshold", options.kernel_switch_threshold);
    write_scalar_string(group, "transverse_leakage",
                        transverse_leakage_name(options.transverse_leakage));
    write_scalar_string(group, "wielandt_shift_rule",
                        wielandt_shift_rule_name(options.wielandt_shift_rule));
    write_scalar_double(group, "wielandt_shift", options.wielandt_shift);
    write_scalar_double(group, "eigenvalue_tolerance", options.eigenvalue_tolerance);
    write_scalar_double(group, "fission_source_l2_tolerance", options.fission_source_l2_tolerance);
    write_scalar_double(group, "fission_source_linf_tolerance",
                        options.fission_source_linf_tolerance);
    write_scalar_double(group, "inner_reduction", options.inner_reduction);
    write_scalar_int(group, "inner_iteration_limit", options.inner_iteration_limit);
    write_scalar_int(group, "outer_iteration_limit", options.outer_iteration_limit);
    write_scalar_int(group, "nodal_update_period", options.nodal_update_period);
    write_scalar_double(group, "coupling_relaxation", options.coupling_relaxation);
    write_scalar_int(group, "adjoint", options.adjoint ? 1 : 0);
    write_scalar_int(group, "neighbour_correction", options.neighbour_correction ? 1 : 0);
    write_scalar_int(group, "cusping_correction", options.cusping_correction ? 1 : 0);
    write_scalar_int(group, "cusping_meshes", options.cusping_meshes);
    write_scalar_double(group, "neighbour_correction_tolerance",
                        options.neighbour_correction_tolerance);
    write_scalar_int(group, "allow_table_clamps", record.allow_table_clamps ? 1 : 0);
    const CouplingOptions& coupling = record.coupling_options;
    write_scalar_int(group, "feedback", coupling.feedback ? 1 : 0);
    write_scalar_double(group, "field_tolerance", coupling.field_tolerance);
    write_scalar_double(group, "fuel_rod_tolerance", coupling.fuel_rod_tolerance_k);
    write_scalar_double(group, "channel_tolerance", coupling.channel_tolerance);
    write_scalar_string(group, "initial_power_shape",
                        initial_power_shape_name(coupling.initial_power_shape));
    write_scalar_double(group, "power_relaxation", coupling.power_relaxation);
    write_scalar_string(group, "inlet_flow_split",
                        inlet_flow_split_name(coupling.inlet_flow_split));
    write_scalar_double(group, "friction_coefficient", coupling.friction_coefficient);
    write_scalar_double(group, "friction_exponent", coupling.friction_exponent);
    write_scalar_double(group, "direct_heating_fraction", coupling.direct_heating_fraction);
    write_scalar_double(group, "doppler_weight", coupling.doppler_weight);
    write_scalar_int(group, "pellet_rings", coupling.pellet_rings);
    write_scalar_int(group, "clad_rings", coupling.clad_rings);
    write_scalar_string(group, "xenon_samarium", poison_option_name(record.xenon_samarium));
    const CriticalBoronOptions& critical = record.critical_boron;
    write_scalar_int(group, "critical_boron_search", critical.search ? 1 : 0);
    write_scalar_double(group, "target_eigenvalue", critical.target_eigenvalue);
    write_scalar_double(group, "boron_worth_estimate", critical.worth_estimate);
    write_scalar_double(group, "boron_step_limit", critical.step_limit_ppm);
    write_scalar_double(group, "boron_tolerance", critical.tolerance_ppm);
}

// Output contract §6, methods/; adjoint_iteration is present exactly when an adjoint was solved.
void write_methods(const H5::Group& run_record, const RunRecord& record,
                   std::size_t nodes_per_assembly) {
    const SolverOptions& options = record.options;
    const WielandtShiftRule rule = options.wielandt_shift_rule;
    const H5::Group group = run_record.createGroup("methods");
    write_scalar_string(group, "kernel", kernel_choice_name(options.kernel));
    write_scalar_string(group, "transverse_leakage",
                        transverse_leakage_name(options.transverse_leakage));
    write_scalar_int(group, "nodes_per_assembly", static_cast<std::int64_t>(nodes_per_assembly));
    write_scalar_string(group, "eigenvalue_iteration", eigenvalue_iteration_method(rule));
    write_scalar_string(group, "linear_solver", linear_solver_method);
    write_scalar_string(group, "preconditioner", preconditioner_method);
    write_scalar_string(group, "coupling",
                        record.coupling_options.feedback ? picard_coupling_method
                                                         : stated_coupling_method);
    if (record.coupling_options.feedback) {
        write_scalar_string(group, "inlet_flow_split",
                            inlet_flow_split_name(record.coupling_options.inlet_flow_split));
    }
    if (record.adjoint_convergence) {
        write_scalar_string(group, "adjoint_iteration", adjoint_iteration_method(rule));
    }
    write_scalar_string(group, "poisons", poisons_method(record.xenon_samarium));
    if (record.critical_boron.search) {
        write_scalar_string(group, "boron_search", boron_search_method);
    }
}

// Output contract §6, provenance/.
void write_provenance(const H5::Group& run_record, const RunRecord& record) {
    const H5::Group group = run_record.createGroup("provenance");
    write_scalar_string(group, "problem_input", record.problem_input.file.string());
    write_scalar_string(group, "problem_input_sha256", record.problem_input.sha256);
    std::vector<std::string> document_files;
    std::vector<std::string> document_hashes;
    const auto plant = static_cast<std::size_t>(InputDocument::plant);
    for (std::size_t document = 0; document < plant; ++document) {
        document_files.push_back(record.documents[document].file.string());
        document_hashes.push_back(record.documents[document].sha256);
    }
    write_string_array(group, "document_files", document_files);
    write_string_array(group, "document_sha256", document_hashes);
    if (!record.documents[plant].file.empty()) {
        write_scalar_string(group, "plant_file", record.documents[plant].file.string());
        write_scalar_string(group, "plant_sha256", record.documents[plant].sha256);
    }
    write_scalar_string(group, "library", record.library.file.string());
    write_scalar_string(group, "library_sha256", record.library.sha256);
    write_scalar_string(group, "engine_version", record.build.engine_version);
    write_scalar_string(group, "engine_commit", record.build.engine_commit);
    write_scalar_string(group, "build_preset", record.build.build_preset);
    write_scalar_string(group, "build_type", record.build.build_type);
    write_scalar_double(group, "wall_time", record.wall_time_s, time_units);
    write_scalar_double(group, "solve_wall_time", record.solve_wall_time_s, time_units);
    write_scalar_int(group, "threads", static_cast<std::int64_t>(record.threads));
}

// Output contract §5, thermal_hydraulics/: the channel results of the last coupled pass, the
// channels in position order.
void write_thermal_hydraulics(const H5::H5File& file, const ReactorDescription& reactor,
                              const ThermalHydraulicOutput& output) {
    const couple::CoreLayout& layout = output.layout;
    const couple::ThermalHydraulicState& state = output.state;
    const th::FlowDistributionSolution& flow = state.flow;
    const std::size_t channels = layout.channel_positions.size();
    NTS_ASSERT(flow.channels.size() == channels && flow.mass_flow_kg_per_s.size() == channels,
               "write_thermal_hydraulics: channel results do not match the layout");

    std::vector<std::int64_t> positions;
    std::vector<double> inlet_flow;
    std::vector<double> outlet_enthalpy;
    std::vector<double> pressure_drop;
    for (std::size_t channel = 0; channel < channels; ++channel) {
        const std::size_t position = layout.channel_positions[channel];
        positions.push_back(static_cast<std::int64_t>(position % reactor.nx()));
        positions.push_back(static_cast<std::int64_t>(position / reactor.nx()));
        inlet_flow.push_back(flow.mass_flow_kg_per_s[channel]);
        outlet_enthalpy.push_back(flow.channels[channel].edge_enthalpy_j_per_kg.back());
        pressure_drop.push_back(flow.channels[channel].pressure_drop_pa);
    }
    const std::vector<hsize_t> channel_dims{static_cast<hsize_t>(channels)};
    const H5::Group group = file.createGroup("thermal_hydraulics");
    write_int_array(group, "channel_position", positions, {static_cast<hsize_t>(channels), 2});
    write_double_array(group, "channel_inlet_flow", inlet_flow, channel_dims, mass_flow_units);
    write_double_array(group, "channel_outlet_enthalpy", outlet_enthalpy, channel_dims,
                       enthalpy_units);
    write_double_array(group, "channel_pressure_drop", pressure_drop, channel_dims, pressure_units);
    if (const std::vector<double>& inlet = state.stream_inlet_enthalpy_j_per_kg; !inlet.empty()) {
        write_double_array(group, "channel_inlet_enthalpy", std::span(inlet).first(channels),
                           channel_dims, enthalpy_units);
    }
    write_scalar_double(group, "core_pressure_drop", flow.core_pressure_drop_pa, pressure_units);
    write_scalar_double(group, "bypass_flow", flow.bypass_mass_flow_kg_per_s, mass_flow_units);
    write_scalar_double(group, "inlet_enthalpy", state.inlet_enthalpy_j_per_kg, enthalpy_units);
    const H5::Group balance = group.createGroup("energy_balance");
    write_scalar_double(balance, "node_power", state.node_power_w, power_units);
    write_scalar_double(balance, "coolant_heat", state.coolant_heat_w, power_units);
    write_scalar_double(balance, "relative_imbalance",
                        (state.coolant_heat_w - state.node_power_w) / state.node_power_w,
                        dimensionless_units);
}

// Output contract §5d, primary_loop/sectors/: the shares of the loops in every channel, for each
// plenum with sectors.
void write_sectors(const H5::Group& loop_group, const plant::LoopNetwork& network,
                   const plant::SteadyLoop& loop, std::size_t channels) {
    std::optional<H5::Group> group;
    for (const plant::Connection& connection : network.connections) {
        const plant::Component& from = network.components[connection.from.component];
        const plant::Component& to = network.components[connection.to.component];
        const bool below = std::holds_alternative<plant::Core>(to.data);
        if (!below && !std::holds_alternative<plant::Core>(from.data)) {
            continue;
        }
        const plant::Component& beside = below ? from : to;
        const auto* plenum = std::get_if<plant::Plenum>(&beside.data);
        if (plenum == nullptr || !plenum->sectors) {
            continue;
        }
        const std::size_t loops = plenum->sectors->component.size();
        const std::vector<double>& share = below ? loop.lower_share : loop.upper_share;
        if (!group) {
            group = loop_group.createGroup("sectors");
        }
        // The bypass, the last stream, is no channel.
        write_double_array(
            group->createGroup(beside.name), "share", std::span(share).first(channels * loops),
            {static_cast<hsize_t>(channels), static_cast<hsize_t>(loops)}, dimensionless_units);
    }
}

// Per heat connection the heat into the water of its pipe `to`.
std::vector<double> heat_of_connections(const plant::LoopNetwork& network,
                                        const plant::SteadyLoop& loop) {
    std::vector<double> heat_w;
    std::size_t link = 0; // one per cell of the pipes, connection by connection
    for (const plant::HeatConnection& connection : network.heat_connections) {
        const auto& pipe = std::get<plant::Pipe>(network.components[connection.from].data);
        double sum = 0.0;
        for (std::size_t cell = 0; cell < pipe.cells; ++cell) {
            sum += loop.link_to_w[link++];
        }
        heat_w.push_back(sum);
    }
    return heat_w;
}

// Output contract §5d: the cells of every component, the flows of the connections and the heat of
// the heat connections.
void write_parts(const H5::Group& group, const LoopOutput& output) {
    const plant::LoopNetwork& network = output.network;
    const plant::SteadyLoop& loop = output.loop;
    const std::vector<std::size_t> circuit = plant::circuits_of(network);
    const std::vector<std::string> pumps = plant::pump_names(network);
    const H5::Group components = group.createGroup("components");
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const plant::Component& component = network.components[c];
        const std::vector<plant::LoopCellState>& cells = loop.cells[c];
        if (cells.empty()) {
            continue;
        }
        const H5::Group own = components.createGroup(component.name);
        const std::vector<hsize_t> dims{static_cast<hsize_t>(cells.size())};
        const auto write = [&](const std::string& name, double plant::LoopCellState::* member,
                               std::string_view units) {
            std::vector<double> values;
            values.reserve(cells.size());
            for (const plant::LoopCellState& cell : cells) {
                values.push_back(cell.*member);
            }
            write_double_array(own, name, values, dims, units);
        };
        write("enthalpy", &plant::LoopCellState::enthalpy_j_per_kg, enthalpy_units);
        write("temperature", &plant::LoopCellState::temperature_k, temperature_units);
        write("density", &plant::LoopCellState::density_kg_per_m3, density_units);
        write("pressure", &plant::LoopCellState::pressure_pa, pressure_units);
        write("quality", &plant::LoopCellState::quality, dimensionless_units);
        const double boron_ppm = circuit[c] == 0 ? output.boron_ppm : 0.0;
        write_double_array(own, "boron", std::vector<double>(cells.size(), boron_ppm), dims,
                           boron_units);
        if (const auto* pump = std::get_if<plant::Pump>(&component.data)) {
            const auto index = std::ranges::find(pumps, component.name) - pumps.begin();
            write_scalar_double(own, "speed",
                                loop.state.x.relative_speed.at(static_cast<std::size_t>(index)) *
                                    pump->rated_speed_rad_per_s,
                                speed_units);
        }
        if (const auto* valve = std::get_if<plant::Valve>(&component.data)) {
            write_scalar_double(own, "opening",
                                valve->holds_temperature
                                    ? loop.holding_opening.value_or(valve->opening)
                                    : valve->opening,
                                dimensionless_units);
        }
    }
    for (const plant::Component& component : network.components) {
        if (std::holds_alternative<plant::Pressurizer>(component.data) && loop.pressurizer) {
            const plant::PressurizerState& state = *loop.pressurizer;
            const H5::Group own = components.createGroup(component.name);
            write_scalar_double(own, "pressure", state.pressure_pa, pressure_units);
            write_scalar_double(own, "water_mass", state.water_mass_kg, mass_units);
            write_scalar_double(own, "steam_mass", state.steam_mass_kg, mass_units);
            write_scalar_double(own, "water_enthalpy", state.water_enthalpy_j_per_kg,
                                enthalpy_units);
            write_scalar_double(own, "steam_enthalpy", state.steam_enthalpy_j_per_kg,
                                enthalpy_units);
            write_scalar_double(own, "heat_loss", state.heat_loss_w, power_units);
        }
    }

    const H5::Group connections = group.createGroup("connections");
    std::vector<std::string> from;
    std::vector<std::string> to;
    for (const plant::Connection& connection : network.connections) {
        from.push_back(plant::to_text(network, connection.from));
        to.push_back(plant::to_text(network, connection.to));
    }
    write_string_array(connections, "from", from);
    write_string_array(connections, "to", to);
    write_double_array(connections, "flow", loop.connection_flow_kg_per_s,
                       {static_cast<hsize_t>(loop.connection_flow_kg_per_s.size())},
                       mass_flow_units);

    if (network.heat_connections.empty()) {
        return;
    }
    const H5::Group heat = group.createGroup("heat_connections");
    const std::vector<double> heat_w = heat_of_connections(network, loop);
    for (std::size_t h = 0; h < network.heat_connections.size(); ++h) {
        const plant::HeatConnection& connection = network.heat_connections[h];
        const H5::Group own = heat.createGroup(connection.name);
        write_scalar_string(own, "from", network.components[connection.from].name);
        write_scalar_string(own, "to", network.components[connection.to].name);
        write_scalar_double(own, "heat", heat_w[h], power_units);
    }
}

// Output contract §5c and §5d: the secondary sides at some levels, one value each in datasets of
// `dims`; no dimensions for the steady state alone.
void write_steam(const H5::Group& parent, const plant::LoopNetwork& network,
                 std::span<const kinetics::SteamLevel> levels, bool as_history) {
    using Level = kinetics::SteamLevel;
    using Volume = Level::Volume;
    const H5::Group group = parent.createGroup("steam");
    const auto write = [&](const H5::Group& own, const std::string& name, std::string_view units,
                           const auto& value) {
        if (!as_history) {
            write_scalar_double(own, name, value(levels.front()), units);
            return;
        }
        std::vector<double> values;
        values.reserve(levels.size());
        for (const Level& level : levels) {
            values.push_back(value(level));
        }
        write_double_array(own, name, values, {static_cast<hsize_t>(levels.size())}, units);
    };
    const auto member = [](double Level::* which) {
        return [which](const Level& level) { return level.*which; };
    };
    write(group, "demand", mass_flow_units, member(&Level::demand_kg_per_s));
    write(group, "demand_fraction", dimensionless_units, member(&Level::demand_fraction));
    write(group, "line_pressure", pressure_units, member(&Level::line_pressure_pa));
    write(group, "feedwater_temperature", temperature_units,
          member(&Level::feedwater_temperature_k));
    if (as_history) {
        write(group, "mass_defect", dimensionless_units, member(&Level::mass_defect));
        write(group, "energy_defect", dimensionless_units, member(&Level::energy_defect));
    }
    const H5::Group generators = group.createGroup("steam_generators");
    std::size_t index = 0;
    for (const plant::Component& component : network.components) {
        if (!std::holds_alternative<plant::SteamGenerator>(component.data)) {
            continue;
        }
        const H5::Group own = generators.createGroup(component.name);
        const auto write_own = [&](const std::string& name, std::string_view units,
                                   double Volume::* which) {
            write(own, name, units,
                  [index, which](const Level& level) { return level.volumes.at(index).*which; });
        };
        write_own("temperature", temperature_units, &Volume::temperature_k);
        write_own("pressure", pressure_units, &Volume::pressure_pa);
        write_own("water_volume", volume_units, &Volume::water_volume_m3);
        write_own("mass", mass_units, &Volume::mass_kg);
        write_own("heat", power_units, &Volume::heat_w);
        write_own("steam_flow", mass_flow_units, &Volume::steam_flow_kg_per_s);
        write_own("valve_flow", mass_flow_units, &Volume::valve_flow_kg_per_s);
        write_own("feedwater_flow", mass_flow_units, &Volume::feedwater_flow_kg_per_s);
        ++index;
    }
    NTS_ASSERT(network.steam_side.has_value(), "a secondary side has its data");
    const std::vector<plant::SteamValve>& valves = network.steam_side->valves;
    const H5::Group valve_group = group.createGroup("valves");
    for (std::size_t v = 0; v < valves.size(); ++v) {
        write(valve_group.createGroup(valves[v].name), "flow", mass_flow_units,
              [v](const Level& level) { return level.valve_flow_kg_per_s.at(v); });
    }
}

void write_steam_history(const H5::Group& group, const plant::LoopNetwork& network,
                         std::span<const kinetics::TransientLevel> history) {
    std::vector<kinetics::SteamLevel> levels;
    for (const kinetics::TransientLevel& level : history) {
        if (!level.thermal || !level.thermal->loop || !level.thermal->loop->steam) {
            return; // the plant has none, at any level
        }
        levels.push_back(*level.thermal->loop->steam);
    }
    write_steam(group, network, levels, /*as_history=*/true);
}

// Output contract §5d, primary_loop/: what the loop as a whole needs, and its parts.
void write_loop(const H5::H5File& file, const LoopOutput& output) {
    const plant::SteadyLoop& loop = output.loop;
    const H5::Group group = file.createGroup("primary_loop");
    write_scalar_double(group, "heat_load", loop.heat_load_w, power_units);
    write_scalar_double(group, "pump_power", loop.pump_power_w, power_units);
    write_scalar_double(group, "relative_pump_speed", loop.relative_speed, dimensionless_units);
    write_scalar_double(group, "secondary_temperature", loop.secondary_temperature_k,
                        temperature_units);
    if (!loop.charged.enters.empty()) {
        const double flow = loop.charged.enters.front().flow_kg_per_s; // then the seal water
        const H5::Group charging = group.createGroup("charging");
        write_scalar_double(charging, "flow", flow, mass_flow_units);
        write_scalar_double(charging, "seal_flow", loop.charged.entering_kg_per_s - flow,
                            mass_flow_units);
        write_scalar_double(charging, "heat_loss", -loop.charging_w, power_units);
    }
    write_parts(group, output);
    if (loop.steam_side) {
        const kinetics::SteamLevel steam = couple::steam_level(output.network, *loop.steam_side);
        write_steam(group, output.network, std::span(&steam, 1), /*as_history=*/false);
    }
    write_sectors(group, output.network, loop, output.channels);
}

// Output contract §6, loop_convergence/, present as primary_loop/.
void write_loop_convergence(const H5::Group& run_record, const plant::SteadyLoop& loop,
                            double tolerance) {
    const H5::Group group = run_record.createGroup("loop_convergence");
    write_scalar_int(group, "iterations", static_cast<std::int64_t>(loop.iterations));
    write_scalar_double(group, "mass_residual", loop.mass_residual, dimensionless_units);
    write_scalar_double(group, "energy_residual", loop.energy_residual, dimensionless_units);
    write_scalar_double(group, "momentum_residual", loop.momentum_residual, dimensionless_units);
    write_scalar_double(group, "tolerance", tolerance, dimensionless_units);
}

// Output contract §6: the attributes of run_record/.
void write_classification(const H5::Group& group, const RunClassification& classification) {
    write_int_attribute(group, "valid", classification.valid ? 1 : 0);
    write_int_attribute(group, "exit_status",
                        static_cast<std::int64_t>(classification.exit_status));
    write_string_attribute(group, "reason", classification.reason);
}

// Output contract §6, coupled_convergence/ (feedback 1): the coupled fields of the forward
// convergence state, and the last pass's aggregates over the channels and the bypass.
void write_coupled_convergence(const H5::Group& run_record, const ConvergenceState& convergence,
                               const couple::ThermalHydraulicState& state) {
    const H5::Group group = run_record.createGroup("coupled_convergence");
    const th::FlowDistributionSolution& flow = state.flow;
    std::int64_t sweeps = 0;
    double pressure_change = 0.0;
    std::int64_t friction = 0;
    std::int64_t dittus_boelter = 0;
    std::int64_t rod_bundle = 0;
    std::int64_t thom = 0;
    std::int64_t two_phase = 0;
    std::int64_t nucleate_boiling = 0;
    const auto tally = [&](const th::ChannelSolution& channel) {
        sweeps = std::max(sweeps, static_cast<std::int64_t>(channel.sweeps));
        pressure_change = std::max(pressure_change, std::abs(channel.last_pressure_change_pa));
        friction += channel.out_of_range.friction;
        dittus_boelter += channel.out_of_range.dittus_boelter;
        rod_bundle += channel.out_of_range.rod_bundle;
        thom += channel.out_of_range.thom;
        two_phase += channel.two_phase_cells;
        nucleate_boiling += channel.nucleate_boiling_cells;
    };
    for (const th::ChannelSolution& channel : flow.channels) {
        tally(channel);
    }
    if (flow.bypass) {
        tally(*flow.bypass);
    }
    write_scalar_int(group, "coupled_passes", convergence.coupled_passes);
    write_scalar_double(group, "moderator_density_change", convergence.moderator_density_change,
                        dimensionless_units);
    write_scalar_double(group, "doppler_temperature_change", convergence.doppler_temperature_change,
                        dimensionless_units);
    write_scalar_int(group, "fields_converged", convergence.fields_converged ? 1 : 0);
    write_scalar_int(group, "flow_iterations", flow.iterations);
    write_scalar_double(group, "flow_change", flow.last_relative_flow_change, dimensionless_units);
    write_scalar_double(group, "pressure_drop_spread", flow.pressure_drop_spread,
                        dimensionless_units);
    write_scalar_int(group, "channel_sweeps", sweeps);
    write_scalar_double(group, "channel_pressure_change", pressure_change, pressure_units);
    write_scalar_int(group, "fuel_rod_iterations",
                     static_cast<std::int64_t>(state.fuel_rod_iterations));
    write_scalar_double(group, "fuel_rod_temperature_change", state.fuel_rod_temperature_change_k,
                        temperature_units);
    write_scalar_int(group, "uo2_clamped_rings",
                     static_cast<std::int64_t>(state.uo2_clamped_rings));
    write_scalar_int(group, "zircaloy_clamped_rings",
                     static_cast<std::int64_t>(state.zircaloy_clamped_rings));
    write_scalar_int(group, "friction_out_of_range", friction);
    write_scalar_int(group, "dittus_boelter_out_of_range", dittus_boelter);
    write_scalar_int(group, "rod_bundle_out_of_range", rod_bundle);
    write_scalar_int(group, "thom_out_of_range", thom);
    write_scalar_int(group, "two_phase_cells", two_phase);
    write_scalar_int(group, "nucleate_boiling_cells", nucleate_boiling);
}

// Output contract §5b, critical_boron/: the search result, then its history with one entry per
// step (step n at the n-th nodal-update point).
void write_critical_boron(const H5::H5File& file, const couple::CriticalBoronResult& search) {
    const H5::Group group = file.createGroup("critical_boron");
    const std::vector<couple::BoronSearchStep>& history = search.history;
    const auto steps = static_cast<std::int64_t>(history.size());
    double eigenvalue_deviation = std::numeric_limits<double>::quiet_NaN();
    double boron_change = std::numeric_limits<double>::quiet_NaN();
    if (!history.empty()) {
        const couple::BoronSearchStep& last = history.back();
        eigenvalue_deviation = last.k_eff - search.target_eigenvalue;
        boron_change = last.next_boron_ppm - last.boron_ppm;
    }
    write_scalar_double(group, "boron", search.boron_ppm, boron_units);
    write_scalar_double(group, "target_eigenvalue", search.target_eigenvalue, dimensionless_units);
    write_scalar_double(group, "eigenvalue_deviation", eigenvalue_deviation, dimensionless_units);
    write_scalar_double(group, "boron_change", boron_change, boron_units);
    write_scalar_int(group, "boron_converged", search.boron_converged ? 1 : 0);
    const std::vector<hsize_t> range_dims{2};
    write_double_array(group, "search_range", search.range_ppm, range_dims, boron_units);
    write_scalar_int(group, "search_steps", steps);
    write_scalar_int(group, "stopped_at_range_end", search.stopped_at_range_end ? 1 : 0);
    std::vector<double> boron;
    std::vector<double> k_eff;
    std::vector<double> next_boron;
    std::vector<std::string> rules;
    std::vector<std::int64_t> step_limited;
    std::vector<std::int64_t> range_clamp;
    for (const couple::BoronSearchStep& step : history) {
        boron.push_back(step.boron_ppm);
        k_eff.push_back(step.k_eff);
        next_boron.push_back(step.next_boron_ppm);
        rules.emplace_back(couple::boron_step_rule_name(step.rule));
        step_limited.push_back(step.step_limited ? 1 : 0);
        range_clamp.push_back(step.range_clamp);
    }
    const H5::Group history_group = group.createGroup("history");
    const std::vector<hsize_t> dims{static_cast<hsize_t>(steps)};
    write_double_array(history_group, "boron", boron, dims, boron_units);
    write_double_array(history_group, "k_eff", k_eff, dims, dimensionless_units);
    write_double_array(history_group, "next_boron", next_boron, dims, boron_units);
    write_string_array(history_group, "rule", rules);
    write_int_array(history_group, "step_limited", step_limited, dims);
    write_int_array(history_group, "range_clamp", range_clamp, dims);
}

// Output contract §5c, history/reactivity/ and history/point_kinetics/: the adjoint-weighted edits,
// one entry per level.
void write_adjoint_edits(const H5::Group& history_group,
                         std::span<const kinetics::TransientLevel> history) {
    std::vector<double> total;
    std::vector<double> rods;
    std::vector<double> boron;
    std::vector<double> corrections;
    std::vector<double> initial;
    std::vector<double> remainder;
    std::vector<double> doppler;
    std::vector<double> moderator;
    std::vector<double> poisons;
    std::vector<double> delayed;
    std::vector<double> generation;
    std::vector<double> amplitude;
    for (const kinetics::TransientLevel& level : history) {
        NTS_ASSERT(level.edits.has_value(), "write_adjoint_edits: a level has no edits");
        const kinetics::Reactivity& rho = level.edits->reactivity;
        total.push_back(rho.total);
        rods.push_back(rho.rods);
        boron.push_back(rho.boron);
        corrections.push_back(rho.coupling_corrections);
        initial.push_back(rho.initial_operator);
        remainder.push_back(rho.remainder);
        doppler.push_back(rho.doppler);
        moderator.push_back(rho.moderator);
        poisons.push_back(rho.poisons);
        const kinetics::PointKineticsParameters& parameters = level.edits->point_kinetics;
        delayed.insert(delayed.end(), parameters.delayed_fraction.begin(),
                       parameters.delayed_fraction.end());
        generation.push_back(parameters.generation_time_s);
        amplitude.push_back(level.edits->amplitude);
    }
    const auto levels = static_cast<hsize_t>(history.size());
    const std::vector<hsize_t> dims{levels};
    const H5::Group reactivity = history_group.createGroup("reactivity");
    write_double_array(reactivity, "total", total, dims, dimensionless_units);
    write_double_array(reactivity, "rods", rods, dims, dimensionless_units);
    write_double_array(reactivity, "boron", boron, dims, dimensionless_units);
    write_double_array(reactivity, "coupling_corrections", corrections, dims, dimensionless_units);
    write_double_array(reactivity, "initial_operator", initial, dims, dimensionless_units);
    write_double_array(reactivity, "remainder", remainder, dims, dimensionless_units);
    if (history.front().thermal) {
        write_double_array(reactivity, "doppler", doppler, dims, dimensionless_units);
        write_double_array(reactivity, "moderator", moderator, dims, dimensionless_units);
    }
    if (history.front().poisons) {
        write_double_array(reactivity, "xenon_samarium", poisons, dims, dimensionless_units);
    }
    const H5::Group point_kinetics = history_group.createGroup("point_kinetics");
    write_double_array(point_kinetics, "effective_delayed_fraction", delayed,
                       {levels, static_cast<hsize_t>(delayed_group_count)}, dimensionless_units);
    write_double_array(point_kinetics, "generation_time", generation, dims, time_units);
    write_double_array(point_kinetics, "amplitude", amplitude, dims, dimensionless_units);
}

// Output contract §5c: the passes of every level, with feedback or moving poisons.
void write_pass_history(const H5::Group& group, std::span<const kinetics::TransientLevel> history) {
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    std::vector<std::int64_t> passes;
    std::vector<double> power_change;
    std::vector<double> state_change;
    for (const kinetics::TransientLevel& level : history) {
        passes.push_back(level.coupled_passes);
        power_change.push_back(level.pass_power_change);
        state_change.push_back(level.pass_state_change);
    }
    write_int_array(group, "coupled_passes", passes, dims);
    write_double_array(group, "pass_power_change", power_change, dims, dimensionless_units);
    write_double_array(group, "pass_state_change", state_change, dims, dimensionless_units);
}

// Output contract §5c: the mean poison densities of every level, with moving poisons.
void write_poison_history(const H5::Group& group,
                          std::span<const kinetics::TransientLevel> history) {
    const auto write = [&](const std::string& name, double kinetics::PoisonMeans::* member) {
        std::vector<double> values;
        values.reserve(history.size());
        for (const kinetics::TransientLevel& level : history) {
            NTS_ASSERT(level.poisons.has_value(), "write_poison_history: a level has no densities");
            values.push_back((*level.poisons).*member);
        }
        write_double_array(group, name, values, {static_cast<hsize_t>(values.size())},
                           number_density_units);
    };
    write("iodine_density", &kinetics::PoisonMeans::iodine_per_cm3);
    write("xenon_density", &kinetics::PoisonMeans::xenon_per_cm3);
    write("promethium_density", &kinetics::PoisonMeans::promethium_per_cm3);
    write("samarium_density", &kinetics::PoisonMeans::samarium_per_cm3);
}

// Output contract §5c: the thermal side of every level, with feedback.
void write_thermal_history(const H5::Group& group,
                           std::span<const kinetics::TransientLevel> history) {
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    const auto write = [&](const std::string& name, double kinetics::ThermalLevel::* member,
                           std::string_view units) {
        std::vector<double> values;
        values.reserve(history.size());
        for (const kinetics::TransientLevel& level : history) {
            NTS_ASSERT(level.thermal.has_value(),
                       "write_thermal_history: a level has no thermal side");
            values.push_back((*level.thermal).*member);
        }
        write_double_array(group, name, values, dims, units);
    };
    using Level = kinetics::ThermalLevel;
    write("thermal_power", &Level::thermal_power_w, power_units);
    write("coolant_heat", &Level::coolant_heat_w, power_units);
    write("coolant_outflow", &Level::coolant_outflow_w, power_units);
    write("fuel_energy", &Level::fuel_energy_j, energy_units);
    write("coolant_energy", &Level::coolant_energy_j, energy_units);
    write("decay_energy", &Level::decay_energy_j, energy_units);
    write("energy_defect", &Level::energy_defect, dimensionless_units);
    write("doppler_temperature", &Level::doppler_temperature_k, temperature_units);
    write("fuel_centre_temperature", &Level::fuel_centre_temperature_k, temperature_units);
}

// Output contract §5c: the pressurizer at every level, for a plant that has one, and its relief
// tank.
void write_pressurizer_history(const H5::Group& group,
                               std::span<const kinetics::TransientLevel> history) {
    using Level = kinetics::PressurizerLevel;
    using Tank = Level::ReliefTank;
    std::vector<Level> levels;
    levels.reserve(history.size());
    for (const kinetics::TransientLevel& level : history) {
        NTS_ASSERT(level.thermal && level.thermal->loop,
                   "write_pressurizer_history: a level has no loop");
        const std::optional<Level>& vessel = level.thermal->loop->pressurizer;
        if (!vessel) {
            return; // the plant has none, at any level
        }
        levels.push_back(*vessel);
    }
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    const H5::Group own = group.createGroup("pressurizer");
    const auto write = [&](const H5::Group& where, const std::string& name, std::string_view units,
                           const auto& value) {
        std::vector<double> values;
        values.reserve(levels.size());
        for (const Level& level : levels) {
            values.push_back(value(level));
        }
        write_double_array(where, name, values, dims, units);
    };
    const auto member = [](double Level::* which) {
        return [which](const Level& level) { return level.*which; };
    };
    write(own, "water_volume", volume_units, member(&Level::water_volume_m3));
    write(own, "water_mass", mass_units, member(&Level::water_mass_kg));
    write(own, "steam_mass", mass_units, member(&Level::steam_mass_kg));
    write(own, "water_enthalpy", enthalpy_units, member(&Level::water_enthalpy_j_per_kg));
    write(own, "steam_enthalpy", enthalpy_units, member(&Level::steam_enthalpy_j_per_kg));
    write(own, "heater_power", power_units, member(&Level::heater_power_w));
    write(own, "spray_flow", mass_flow_units, member(&Level::spray_flow_kg_per_s));
    write(own, "relief_valve_flow", mass_flow_units, member(&Level::relief_flow_kg_per_s));
    write(own, "safety_valve_flow", mass_flow_units, member(&Level::safety_flow_kg_per_s));
    write(own, "volume_defect", dimensionless_units, member(&Level::volume_defect));
    if (!levels.front().relief_tank) {
        return;
    }
    const H5::Group tank = own.createGroup("relief_tank");
    write(tank, "temperature", temperature_units,
          [](const Level& level) { return level.relief_tank.value_or(Tank{}).temperature_k; });
    write(tank, "pressure", pressure_units,
          [](const Level& level) { return level.relief_tank.value_or(Tank{}).pressure_pa; });
    std::vector<std::int64_t> broken;
    broken.reserve(levels.size());
    for (const Level& level : levels) {
        broken.push_back(level.relief_tank.value_or(Tank{}).broken ? 1 : 0);
    }
    write_int_array(tank, "broken", broken, dims);
}

// Output contract §5c: the charging at every level, for a plant that has it, and the boron where it
// moves with the water.
void write_charging_history(const H5::Group& group,
                            std::span<const kinetics::TransientLevel> history) {
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    // Of the member `which` of every level's loop, set at all levels or at none.
    const auto of_loop = [&]<typename Value>(std::optional<Value> kinetics::LoopLevel::* which) {
        std::vector<Value> values;
        for (const kinetics::TransientLevel& level : history) {
            NTS_ASSERT(level.thermal && level.thermal->loop,
                       "write_charging_history: a level has no loop");
            if (const std::optional<Value>& own = (*level.thermal->loop).*which; own) {
                values.push_back(*own);
            }
        }
        return values;
    };
    const auto write = [&](const H5::Group& own, const std::string& name, std::string_view units,
                           const auto& levels, const auto& value) {
        std::vector<double> values;
        values.reserve(levels.size());
        for (const auto& level : levels) {
            values.push_back(std::invoke(value, level));
        }
        write_double_array(own, name, values, dims, units);
    };
    if (const auto levels = of_loop(&kinetics::LoopLevel::charging); !levels.empty()) {
        using Level = kinetics::ChargingLevel;
        const H5::Group own = group.createGroup("charging");
        write(own, "flow", mass_flow_units, levels, &Level::flow_kg_per_s);
        write(own, "seal_flow", mass_flow_units, levels, &Level::seal_flow_kg_per_s);
        write(own, "letdown_flow", mass_flow_units, levels, &Level::letdown_kg_per_s);
        write(own, "auxiliary_spray_flow", mass_flow_units, levels,
              &Level::auxiliary_spray_kg_per_s);
        write(own, "heat_loss", power_units, levels, &Level::heat_loss_w);
    }
    if (const auto levels = of_loop(&kinetics::LoopLevel::boron); !levels.empty()) {
        using Level = kinetics::BoronLevel;
        const H5::Group own = group.createGroup("boron");
        write(own, "charged", boron_units, levels, &Level::charged_ppm);
        write(own, "core_inlet", boron_units, levels, &Level::core_inlet_ppm);
        write(own, "lowest_inlet", boron_units, levels, &Level::lowest_inlet_ppm);
        write(own, "highest_inlet", boron_units, levels, &Level::highest_inlet_ppm);
        write(own, "core", boron_units, levels, &Level::core_ppm);
        write(own, "loop", boron_units, levels, &Level::loop_ppm);
        write(own, "mass", mass_units, levels, &Level::mass_kg);
        write(own, "defect", dimensionless_units, levels, &Level::defect);
        if (levels.front().pressurizer_ppm) {
            write(own, "pressurizer", boron_units, levels,
                  [](const Level& level) { return level.pressurizer_ppm.value_or(0.0); });
        }
    }
}

// Output contract §5c: the primary loop at every level, with a plant.
void write_loop_history(const H5::Group& group, std::span<const kinetics::TransientLevel> history,
                        std::span<const std::string> pump_names) {
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    using Level = kinetics::LoopLevel;
    const auto of_all = [&]<typename Value>(Value Level::* member) {
        std::vector<Value> values;
        values.reserve(history.size());
        for (const kinetics::TransientLevel& level : history) {
            NTS_ASSERT(level.thermal && level.thermal->loop,
                       "write_loop_history: a level has no loop");
            values.push_back((*level.thermal->loop).*member);
        }
        return values;
    };
    const auto write = [&](const std::string& name, double Level::* member,
                           std::string_view units) {
        write_double_array(group, name, of_all(member), dims, units);
    };
    write("heat_load", &Level::heat_load_w, power_units);
    write("pump_power", &Level::pump_power_w, power_units);
    write("core_flow", &Level::core_flow_kg_per_s, mass_flow_units);
    write("core_inlet_enthalpy", &Level::inlet_enthalpy_j_per_kg, enthalpy_units);
    write("core_outlet_enthalpy", &Level::outlet_enthalpy_j_per_kg, enthalpy_units);
    write("system_pressure", &Level::system_pressure_pa, pressure_units);
    write("secondary_temperature", &Level::secondary_temperature_k, temperature_units);
    write("surge_flow", &Level::surge_flow_kg_per_s, mass_flow_units);
    write("loop_energy", &Level::loop_energy_j, energy_units);
    write("loop_mass", &Level::loop_mass_kg, mass_units);
    write("loop_energy_defect", &Level::energy_defect, dimensionless_units);
    write("loop_mass_defect", &Level::mass_defect, dimensionless_units);
    write("loop_residual", &Level::residual, dimensionless_units);
    const auto write_optional = [&](const std::string& name, std::optional<double> Level::* member,
                                    std::string_view units) {
        std::vector<double> values;
        for (const std::optional<double>& value : of_all(member)) {
            if (!value) {
                return; // the plant has none, at any level
            }
            values.push_back(*value);
        }
        write_double_array(group, name, values, dims, units);
    };
    write_optional("lowest_inlet_enthalpy", &Level::lowest_inlet_enthalpy_j_per_kg, enthalpy_units);
    write_optional("highest_inlet_enthalpy", &Level::highest_inlet_enthalpy_j_per_kg,
                   enthalpy_units);
    write_optional("metal_energy", &Level::metal_energy_j, energy_units);
    const H5::Group pumps = group.createGroup("pumps");
    for (std::size_t pump = 0; pump < pump_names.size(); ++pump) {
        const H5::Group own = pumps.createGroup(pump_names[pump]);
        const auto write_own = [&](const std::string& name, std::vector<double> Level::* member,
                                   std::string_view units) {
            std::vector<double> values;
            values.reserve(history.size());
            for (const std::vector<double>& of_level : of_all(member)) {
                values.push_back(of_level[pump]);
            }
            write_double_array(own, name, values, dims, units);
        };
        write_own("relative_speed", &Level::relative_pump_speed, dimensionless_units);
        write_own("flow", &Level::pump_flow_kg_per_s, mass_flow_units);
    }
    write("loop_steam_quality", &Level::steam_quality, dimensionless_units);
    write_int_array(group, "loop_steam_cells", of_all(&Level::steam_cells), dims);
    std::vector<std::string> steam_component;
    for (const std::optional<std::string>& name : of_all(&Level::steam_component)) {
        steam_component.push_back(name.value_or(""));
    }
    write_string_array(group, "loop_steam_component", steam_component);
    write_int_array(group, "loop_iterations", of_all(&Level::iterations), dims);
    write_int_array(group, "loop_core_solves", of_all(&Level::core_solves), dims);
}

// Output contract §5c, history/: the parts of a plant that a plain primary loop does not have, one
// entry of `levels` per level; nothing without them.
void write_parts_history(const H5::Group& group, const plant::LoopNetwork& network,
                         std::span<const kinetics::PartsLevel* const> levels) {
    if (levels.empty() || levels.front() == nullptr) {
        return;
    }
    const std::vector<hsize_t> dims{static_cast<hsize_t>(levels.size())};
    const auto write = [&](const H5::Group& own, const std::string& name,
                           std::vector<double> kinetics::PartsLevel::* member, std::size_t index,
                           std::string_view units) {
        std::vector<double> values;
        values.reserve(levels.size());
        for (const kinetics::PartsLevel* level : levels) {
            values.push_back((level->*member)[index]);
        }
        write_double_array(own, name, values, dims, units);
    };
    const H5::Group components = group.createGroup("components");
    std::size_t valve = 0;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const H5::Group own = components.createGroup(network.components[c].name);
        write(own, "temperature", &kinetics::PartsLevel::temperature_k, c, temperature_units);
        if (std::holds_alternative<plant::Valve>(network.components[c].data)) {
            write(own, "opening", &kinetics::PartsLevel::valve_opening, valve++,
                  dimensionless_units);
        }
    }
    const std::size_t count = network.connections.size();
    std::vector<double> flow;
    flow.reserve(levels.size() * count);
    std::vector<double> heaters;
    for (const kinetics::PartsLevel* level : levels) {
        flow.insert(flow.end(), level->connection_flow_kg_per_s.begin(),
                    level->connection_flow_kg_per_s.end());
        heaters.push_back(level->heater_power_w);
    }
    write_double_array(group, "connection_flow", flow,
                       {static_cast<hsize_t>(levels.size()), static_cast<hsize_t>(count)},
                       mass_flow_units);
    write_double_array(group, "heater_power", heaters, dims, power_units);
    const H5::Group heat = group.createGroup("heat_connections");
    for (std::size_t h = 0; h < network.heat_connections.size(); ++h) {
        write(heat.createGroup(network.heat_connections[h].name), "heat",
              &kinetics::PartsLevel::heat_connection_heat_w, h, power_units);
    }
}

std::vector<const kinetics::PartsLevel*>
parts_of(std::span<const kinetics::TransientLevel> history) {
    std::vector<const kinetics::PartsLevel*> parts;
    for (const kinetics::TransientLevel& level : history) {
        NTS_ASSERT(level.thermal && level.thermal->loop, "a level with a plant has a loop");
        const std::optional<kinetics::PartsLevel>& own = level.thermal->loop->parts;
        parts.push_back(own ? &*own : nullptr);
    }
    return parts;
}

// Output contract §5e, transient/history/: a plant without a reactor at every level.
void write_plant_history(const H5::Group& group, const plant::LoopNetwork& network,
                         const std::vector<couple::PlantLevel>& history) {
    using Level = couple::PlantLevel;
    const std::vector<hsize_t> dims{static_cast<hsize_t>(history.size())};
    const auto write = [&](const H5::Group& own, const std::string& name, std::string_view units,
                           const auto& value) {
        std::vector<double> values;
        values.reserve(history.size());
        for (const Level& level : history) {
            values.push_back(value(level));
        }
        write_double_array(own, name, values, dims, units);
    };
    write(group, "time", time_units, [](const Level& level) { return level.time_s; });
    write(group, "pump_power", power_units, [](const Level& level) { return level.pump_power_w; });
    write(group, "mass_defect", dimensionless_units,
          [](const Level& level) { return level.mass_defect; });
    write(group, "energy_defect", dimensionless_units,
          [](const Level& level) { return level.energy_defect; });
    write(group, "residual", dimensionless_units,
          [](const Level& level) { return level.residual; });
    std::vector<std::int64_t> iterations;
    std::vector<const kinetics::PartsLevel*> parts;
    for (const Level& level : history) {
        iterations.push_back(level.iterations);
        parts.push_back(&level.parts);
    }
    write_int_array(group, "iterations", iterations, dims);
    const std::vector<std::string> names = plant::pump_names(network);
    const H5::Group pumps = group.createGroup("pumps");
    for (std::size_t pump = 0; pump < names.size(); ++pump) {
        const H5::Group own = pumps.createGroup(names[pump]);
        write(own, "relative_speed", dimensionless_units,
              [pump](const Level& level) { return level.relative_pump_speed[pump]; });
        write(own, "flow", mass_flow_units,
              [pump](const Level& level) { return level.pump_flow_kg_per_s[pump]; });
    }
    write_parts_history(group, network, parts);
}

// Output contract §5c, history/: one entry per accepted level, entry 0 the steady state; the rod
// bank positions only with rod banks.
void write_transient_history(const H5::Group& group,
                             std::span<const kinetics::TransientLevel> history,
                             std::span<const std::string> pump_names) {
    NTS_ASSERT(!history.empty(), "write_transient_history: the history has no steady state");
    const std::size_t levels = history.size();
    const std::size_t banks = history.front().rod_bank_position.size();
    std::vector<double> time;
    std::vector<double> power;
    std::vector<double> step;
    std::vector<double> theta;
    std::vector<double> residual;
    std::vector<double> offset;
    std::vector<double> boron;
    std::vector<double> bank_positions;
    std::vector<std::int64_t> linear_iterations;
    std::vector<std::int64_t> nodal_updates;
    std::vector<std::int64_t> clamped_nodes;
    bank_positions.reserve(levels * banks);
    for (const kinetics::TransientLevel& level : history) {
        NTS_ASSERT(level.rod_bank_position.size() == banks,
                   "write_transient_history: rod bank positions do not match the banks");
        time.push_back(level.time_s);
        power.push_back(level.power_w);
        step.push_back(level.step_s);
        theta.push_back(level.theta);
        residual.push_back(level.residual);
        offset.push_back(level.axial_offset);
        boron.push_back(level.boron_change_ppm);
        linear_iterations.push_back(level.linear_iterations);
        nodal_updates.push_back(level.nodal_updates);
        clamped_nodes.push_back(level.clamped_nodes);
        bank_positions.insert(bank_positions.end(), level.rod_bank_position.begin(),
                              level.rod_bank_position.end());
    }
    const std::vector<hsize_t> dims{static_cast<hsize_t>(levels)};
    write_double_array(group, "time", time, dims, time_units);
    write_double_array(group, "power", power, dims, power_units);
    write_double_array(group, "step_size", step, dims, time_units);
    write_double_array(group, "theta", theta, dims, dimensionless_units);
    write_double_array(group, "residual", residual, dims, dimensionless_units);
    write_int_array(group, "linear_iterations", linear_iterations, dims);
    write_int_array(group, "nodal_updates", nodal_updates, dims);
    write_int_array(group, "clamped_nodes", clamped_nodes, dims);
    write_double_array(group, "axial_offset", offset, dims, dimensionless_units);
    write_double_array(group, "boron_change", boron, dims, boron_units);
    if (banks > 0) {
        write_double_array(group, "rod_bank_position", bank_positions,
                           {static_cast<hsize_t>(levels), static_cast<hsize_t>(banks)},
                           dimensionless_units);
    }
    if (history.front().thermal || history.front().poisons) {
        write_pass_history(group, history);
    }
    if (history.front().thermal) {
        write_thermal_history(group, history);
        if (history.front().thermal->loop) {
            write_loop_history(group, history, pump_names);
            write_pressurizer_history(group, history);
            write_charging_history(group, history);
        }
    }
    if (history.front().poisons) {
        write_poison_history(group, history);
    }
    if (history.front().edits) {
        write_adjoint_edits(group, history);
    }
}

// Output contract §5c, fields/: node fission power and node-average flux at the field times
// reached, scattered to the positions of the reactor (excluded positions NaN).
// `moving_boron`: it moves with the water, so that every node has its own.
void write_transient_fields(const H5::Group& group, const ReactorDescription& reactor,
                            std::span<const kinetics::TransientFields> fields, bool moving_boron) {
    std::vector<double> times;
    std::vector<double> power;
    std::vector<double> flux;
    for (const kinetics::TransientFields& frame : fields) {
        times.push_back(frame.time_s);
        const std::vector<double> frame_power = scatter_node_values(reactor, frame.power_w);
        power.insert(power.end(), frame_power.begin(), frame_power.end());
        const std::vector<double> frame_flux = scatter_flux(reactor, frame.flux);
        flux.insert(flux.end(), frame_flux.begin(), frame_flux.end());
    }
    const auto frames = static_cast<hsize_t>(fields.size());
    std::vector<hsize_t> power_dims{frames};
    std::vector<hsize_t> flux_dims{frames, static_cast<hsize_t>(energy_group_count)};
    for (const hsize_t extent : position_dims(reactor)) {
        power_dims.push_back(extent);
        flux_dims.push_back(extent);
    }
    write_double_array(group, "time", times, {frames}, time_units);
    write_double_array(group, "power", power, power_dims, power_units);
    write_double_array(group, "flux", flux, flux_dims, flux_units);
    if (!fields.empty() && fields.front().poisons) {
        const auto write_density = [&](const std::string& name,
                                       std::vector<double> PoisonDensities::* member) {
            std::vector<double> values;
            for (const kinetics::TransientFields& frame : fields) {
                NTS_ASSERT(frame.poisons.has_value(),
                           "write_transient_fields: a time has no densities");
                const std::vector<double> scattered =
                    scatter_node_values(reactor, (*frame.poisons).*member);
                values.insert(values.end(), scattered.begin(), scattered.end());
            }
            write_double_array(group, name, values, power_dims, number_density_units);
        };
        write_density("iodine_density", &PoisonDensities::iodine_per_cm3);
        write_density("xenon_density", &PoisonDensities::xenon_per_cm3);
        write_density("promethium_density", &PoisonDensities::promethium_per_cm3);
        write_density("samarium_density", &PoisonDensities::samarium_per_cm3);
    }
    if (fields.empty() || fields.front().node_states.empty()) {
        return;
    }
    const auto write_state = [&](const std::string& name, double NodeState::* member,
                                 std::string_view units) {
        std::vector<double> values;
        for (const kinetics::TransientFields& frame : fields) {
            std::vector<double> of_node;
            of_node.reserve(frame.node_states.size());
            for (const NodeState& state : frame.node_states) {
                of_node.push_back(state.*member);
            }
            const std::vector<double> scattered = scatter_node_values(reactor, of_node);
            values.insert(values.end(), scattered.begin(), scattered.end());
        }
        write_double_array(group, name, values, power_dims, units);
    };
    write_state("doppler_temperature", &NodeState::doppler_temperature_k, temperature_units);
    write_state("moderator_temperature", &NodeState::moderator_temperature_k, temperature_units);
    write_state("moderator_density", &NodeState::moderator_density_kg_m3, density_units);
    if (moving_boron) {
        write_state("boron", &NodeState::boron_ppm, boron_units);
    }
}

// Output contract §5c: `/transient/`, the history and, when the input asks for field times, the
// fields group.
void write_transient(const H5::H5File& file, const ReactorDescription& reactor,
                     const kinetics::Transient& transient, const TransientOptions& options,
                     std::span<const std::string> pump_names) {
    const H5::Group group = file.createGroup("transient");
    write_transient_history(group.createGroup("history"), transient.history, pump_names);
    if (!options.field_time_s.empty()) {
        const std::optional<kinetics::ThermalLevel>& thermal = transient.history.front().thermal;
        write_transient_fields(group.createGroup("fields"), reactor, transient.fields,
                               thermal && thermal->loop && thermal->loop->boron);
    }
}

// Output contract §6, transient_convergence/: the summary over the accepted steps, entry 0
// excluded; the step sizes are 0 without any accepted step.
void write_transient_convergence(const H5::Group& run_record, const TransientOutput& output,
                                 bool decay_heat) {
    const kinetics::Transient& transient = output.transient;
    NTS_ASSERT(!transient.history.empty(),
               "write_transient_convergence: the history has no steady state");
    const std::span<const kinetics::TransientLevel> accepted =
        std::span(transient.history).subspan(1);
    std::int64_t linear_iterations = 0;
    std::int64_t nodal_updates = 0;
    double largest_residual = 0.0;
    for (const kinetics::TransientLevel& level : accepted) {
        linear_iterations += level.linear_iterations;
        nodal_updates += level.nodal_updates;
        largest_residual = std::max(largest_residual, level.residual);
    }
    double smallest_step = 0.0;
    double largest_step = 0.0;
    if (!accepted.empty()) {
        const auto extremes =
            std::ranges::minmax_element(accepted, {}, &kinetics::TransientLevel::step_s);
        smallest_step = extremes.min->step_s;
        largest_step = extremes.max->step_s;
    }
    const H5::Group group = run_record.createGroup("transient_convergence");
    write_scalar_int(group, "converged", transient.converged ? 1 : 0);
    write_scalar_int(group, "steps", static_cast<std::int64_t>(accepted.size()));
    write_scalar_int(group, "linear_iterations", linear_iterations);
    write_scalar_double(group, "largest_residual", largest_residual, dimensionless_units);
    write_scalar_double(group, "smallest_step", smallest_step, time_units);
    write_scalar_double(group, "largest_step", largest_step, time_units);
    write_scalar_int(group, "nodal_updates", nodal_updates);
    write_scalar_int(group, "skipped_face_updates", transient.skipped_face_updates);
    write_scalar_double(group, "largest_coupling_correction_ratio",
                        transient.largest_coupling_correction_ratio, dimensionless_units);
    write_scalar_double(group, "largest_nodal_power_change", transient.largest_nodal_power_change,
                        dimensionless_units);
    write_scalar_int(group, "non_positive_flux_steps", transient.non_positive_flux_steps);
    write_scalar_int(group, "rejected_steps", transient.rejected_steps);
    write_scalar_int(group, "source_level_steps", transient.source_level_steps);
    if (transient.history.front().thermal) {
        write_scalar_int(group, "decay_heat", decay_heat ? 1 : 0);
    }
    if (!transient.failure.empty()) {
        write_scalar_string(group, "failure", transient.failure);
    }
    write_double_array(group, "delayed_fraction_ratio", output.delayed_fraction_ratio,
                       {static_cast<hsize_t>(output.delayed_fraction_ratio.size())},
                       dimensionless_units);
}

// Output contract §6, options/transient/: the members of problem input contract §8.1 as used,
// defaults included.
void write_transient_options(const H5::Group& options, const TransientOptions& transient) {
    const H5::Group group = options.createGroup("transient");
    write_setting_array(group, "step_end_time", transient.step_end_time_s);
    write_setting_array(group, "step_size", transient.step_size_s);
    write_setting_array(group, "field_time", transient.field_time_s);
    if (transient.theta.size() == 1) {
        write_scalar_double(group, "theta", transient.theta.front());
    } else {
        write_setting_array(group, "theta", transient.theta);
    }
    write_scalar_string(group, "xenon_samarium", transient.moving_poisons ? "transient" : "frozen");
    write_scalar_string(group, "power_control", transient.power_held ? "boron" : "none");
    write_scalar_int(group, "exponential_transform", transient.exponential_transform ? 1 : 0);
    write_scalar_double(group, "transform_exponent_limit", transient.transform_exponent_limit);
    write_scalar_double(group, "transform_step_ratio_limit", transient.transform_step_ratio_limit);
    write_scalar_double(group, "step_residual_tolerance", transient.step_residual_tolerance);
    write_scalar_int(group, "step_iteration_limit", transient.step_iteration_limit);
    write_scalar_double(group, "nodal_update_threshold", transient.nodal_update_threshold);
    write_scalar_double(group, "nodal_update_tolerance", transient.nodal_update_tolerance);
    write_scalar_int(group, "nodal_update_limit", transient.nodal_update_limit);
    write_scalar_string(group, "delayed_fractions",
                        delayed_fractions_name(transient.delayed_fractions));
    write_scalar_double(group, "coupled_tolerance", transient.coupled_tolerance);
    write_scalar_int(group, "coupled_pass_limit", transient.coupled_pass_limit);
    write_scalar_string(group, "coupling_sequence",
                        coupling_sequence_name(transient.coupling_sequence));
    write_scalar_int(group, "decay_heat", transient.decay_heat ? 1 : 0);
    write_scalar_int(group, "step_control", transient.step_control ? 1 : 0);
    write_scalar_double(group, "step_power_change_limit", transient.step_power_change_limit);
    write_scalar_int(group, "step_halving_limit", transient.step_halving_limit);
    write_scalar_int(group, "step_easy_count", transient.step_easy_count);
}

// Output contract §6.
void write_run_record(const H5::H5File& file, const RunRecord& record,
                      std::size_t nodes_per_assembly,
                      const std::optional<ThermalHydraulicOutput>& thermal_hydraulics,
                      const std::optional<RodOutput>& rods,
                      const std::optional<TransientOutput>& transient) {
    const H5::Group group = file.createGroup("run_record");
    write_classification(group, record.classification);
    write_convergence(group, "convergence", record.convergence,
                      record.convergence.largest_coupling_correction_ratio);
    if (record.xenon_samarium == PoisonOption::equilibrium) {
        write_poison_convergence(group.openGroup("convergence"), record.convergence);
    }
    if (record.options.cusping_correction) {
        write_cusping_convergence(group.openGroup("convergence"), record.convergence);
    }
    if (record.options.neighbour_correction) {
        write_neighbour_convergence(group.openGroup("convergence"), record.convergence);
    }
    if (record.adjoint_convergence) {
        // The adjoint solve does no nodal update: its coupling corrections are frozen (§6).
        write_convergence(group, "adjoint_convergence", *record.adjoint_convergence, 0.0);
        const H5::Group adjoint = group.openGroup("adjoint_convergence");
        write_scalar_int(adjoint, "non_positive_fission_entries",
                         record.adjoint_convergence->non_positive_fission_entries);
        write_scalar_double(adjoint, "smallest_flux_ratio",
                            record.adjoint_convergence->smallest_flux_ratio, dimensionless_units);
    }
    if (thermal_hydraulics) {
        write_coupled_convergence(group, record.convergence, thermal_hydraulics->state);
    }
    write_table_clamps(group, record.clamp_counts);
    write_options(group, record);
    if (record.transient) {
        write_transient_options(group.openGroup("options"), *record.transient);
    }
    write_methods(group, record, nodes_per_assembly);
    if (rods) {
        write_scalar_string(group.openGroup("methods"), "rod_mixing",
                            rods->cusping_corrected ? corrected_rod_mixing_method
                                                    : rod_mixing_method);
    }
    if (transient) {
        write_transient_convergence(group, *transient,
                                    record.transient && record.transient->decay_heat);
    }
    write_provenance(group, record);
}

// Removes a temporary file left by a failed write; a file that is already gone is not an error.
void remove_temporary(const std::filesystem::path& temporary) {
    std::error_code error;
    std::filesystem::remove(temporary, error);
}

} // namespace

RunClassification classify_run(const ConvergenceState& convergence,
                               const std::optional<ConvergenceState>& adjoint_convergence,
                               std::int64_t outer_iteration_limit,
                               const ClampCounts& clamp_counts) {
    if (convergence.boron_range_end_stop) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason = std::format("not converged: critical boron outside the library boron "
                                      "range, stopped at {} ppm",
                                      convergence.boron_step.boron_ppm)};
    }

    // Output contract §2, §6, first match wins. A positivity or eigenvalue stop is not an
    // outer-limit stop.
    if (!convergence.converged && !convergence.fission_source_not_positive &&
        !convergence.eigenvalue_not_positive) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason = std::format("not converged: outer iteration limit {} reached",
                                      outer_iteration_limit)};
    }
    if (convergence.fission_source_not_positive) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason = std::format("not converged: fission source not positive at outer "
                                      "iteration {}",
                                      convergence.outer_iterations)};
    }
    if (convergence.eigenvalue_not_positive) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason =
                    std::format("not converged: eigenvalue not positive at outer iteration {}",
                                convergence.outer_iterations)};
    }
    if (convergence.non_positive_flux_entries > 0) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason = convergence.m_matrix
                              ? std::format("not the fundamental mode: {} non-positive flux "
                                            "entries",
                                            convergence.non_positive_flux_entries)
                              : std::format("non-positive flux under coupling corrections: {} "
                                            "non-positive flux entries",
                                            convergence.non_positive_flux_entries)};
    }
    if (adjoint_convergence) {
        const ConvergenceState& adjoint = *adjoint_convergence;
        if (!adjoint.converged && !adjoint.fission_source_not_positive &&
            !adjoint.eigenvalue_not_positive) {
            return {.exit_status = ExitStatus::not_converged,
                    .valid = false,
                    .reason = std::format("not converged: adjoint outer iteration limit {} "
                                          "reached",
                                          outer_iteration_limit)};
        }
        if (adjoint.fission_source_not_positive) {
            return {.exit_status = ExitStatus::not_converged,
                    .valid = false,
                    .reason = std::format("not converged: adjoint fission source not positive at "
                                          "outer iteration {}",
                                          adjoint.outer_iterations)};
        }
        if (adjoint.eigenvalue_not_positive) {
            return {.exit_status = ExitStatus::not_converged,
                    .valid = false,
                    .reason = std::format("not converged: adjoint eigenvalue not positive at "
                                          "outer iteration {}",
                                          adjoint.outer_iterations)};
        }
        if (adjoint.non_positive_fission_entries > 0) {
            return {.exit_status = ExitStatus::not_converged,
                    .valid = false,
                    .reason = adjoint.m_matrix
                                  ? std::format("not the fundamental mode: {} non-positive "
                                                "adjoint flux entries",
                                                adjoint.non_positive_fission_entries)
                                  : std::format("non-positive nodal adjoint: {} non-positive "
                                                "adjoint flux entries",
                                                adjoint.non_positive_fission_entries)};
        }
    }
    std::size_t clamps = 0;
    for (const auto& axis : clamp_counts) {
        for (const std::size_t count : axis) {
            clamps += count;
        }
    }
    if (clamps > 0) {
        return {.exit_status = ExitStatus::clamped,
                .valid = false,
                .reason = std::format("converged with table clamps: {} node-axis clamps", clamps)};
    }
    return {.exit_status = ExitStatus::valid, .valid = true, .reason = "converged"};
}

RunClassification classify_run_with_transient(const RunClassification& steady,
                                              const std::optional<kinetics::Transient>& transient) {
    if (!transient || steady.exit_status == ExitStatus::not_converged) {
        return steady;
    }
    // Output contract §6: a transient not converged gives status 3 whatever the steady state's
    // clamps; a clamp in a time step then gives status 4 unless the steady state clamps already.
    if (!transient->converged) {
        return {.exit_status = ExitStatus::not_converged,
                .valid = false,
                .reason = std::format("not converged: time step {} at {} s{}{}",
                                      transient->failed_step, transient->failed_time_s,
                                      transient->failure.empty() ? "" : ": ", transient->failure)};
    }
    if (steady.exit_status == ExitStatus::clamped) {
        return steady;
    }
    NTS_ASSERT(!transient->history.empty(),
               "classify_run_with_transient: the history has no steady state");
    std::int64_t clamped_nodes = 0;
    for (const kinetics::TransientLevel& level : std::span(transient->history).subspan(1)) {
        clamped_nodes = std::max(clamped_nodes, level.clamped_nodes);
    }
    if (clamped_nodes > 0) {
        return {.exit_status = ExitStatus::clamped,
                .valid = false,
                .reason = std::format("converged with table clamps: {} node-axis clamps in a time "
                                      "step",
                                      clamped_nodes)};
    }
    return steady;
}

std::optional<std::string> loop_steam_note(const LoopOutput& loop,
                                           const kinetics::Transient* transient) {
    std::size_t with_steam = 0;
    std::string first;
    double largest = 0.0;
    std::string place;
    const auto see = [&](double time_s, double quality, const std::string& component) {
        if (component.empty()) {
            return;
        }
        if (with_steam++ == 0) {
            first = std::format("first at {:.6g} s in {}", time_s, component);
        }
        if (quality > largest) {
            largest = quality;
            place = component;
        }
    };
    std::size_t levels = 1;
    if (transient != nullptr) {
        levels = transient->history.size();
        for (const kinetics::TransientLevel& level : transient->history) {
            NTS_ASSERT(level.thermal && level.thermal->loop, "a level with a plant has a loop");
            see(level.time_s, level.thermal->loop->steam_quality,
                level.thermal->loop->steam_component.value_or(""));
        }
    } else if (const plant::LoopSteam& steam = loop.loop.steam; steam.component) {
        see(0.0, steam.quality, loop.network.components[*steam.component].name);
    }
    if (with_steam == 0) {
        return std::nullopt;
    }
    return std::format(
        "steam in the primary loop at {} of {} time levels, {}, at most {:.3g} of "
        "the mass, in {}: water and steam in equilibrium at one speed (TM §17.3); "
        "no bubble collects, no pump loses head and no steam rises through the water",
        with_steam, levels, first, largest, place);
}

namespace {

// Lets `write` fill the new file: first a temporary one in the same directory, renamed onto `file`
// when complete. An error names the file; `file` is then untouched.
std::expected<void, std::string>
write_through_temporary(const std::filesystem::path& file,
                        const std::function<void(const H5::H5File&)>& write) {
    const std::filesystem::path directory =
        file.has_parent_path() ? file.parent_path() : std::filesystem::path(".");
    std::error_code error;
    if (!std::filesystem::is_directory(directory, error)) {
        return std::unexpected(std::format("cannot write '{}': directory '{}' does not exist",
                                           file.string(), directory.string()));
    }

    const std::filesystem::path temporary =
        directory / std::format(".{}.tmp-{}", file.filename().string(), ::getpid());
    try {
        // Closed explicitly before the rename, inside the try: a failure while HDF5 flushes the
        // file (ENOSPC, EIO, quota) must fail the write. The destructor would only report it.
        H5::H5File output(temporary.string(), H5F_ACC_TRUNC);
        write_int_attribute(output, "format_version", output_format_version);
        write(output);
        output.close();
        std::filesystem::rename(temporary, file);
    } catch (const H5::Exception& exception) {
        remove_temporary(temporary);
        return std::unexpected(std::format("cannot write '{}': HDF5 {} failed: {}", file.string(),
                                           exception.getFuncName(), exception.getDetailMsg()));
    } catch (const std::filesystem::filesystem_error& failure) {
        remove_temporary(temporary);
        return std::unexpected(std::format("cannot write '{}': {}", file.string(), failure.what()));
    }
    return {};
}

} // namespace

std::expected<void, std::string> write_output(
    const std::filesystem::path& file, const ReactorDescription& reactor, const SteadyState& state,
    std::span<const NodeState> node_states, const RunRecord& record,
    const std::optional<ThermalHydraulicOutput>& thermal_hydraulics,
    const std::optional<RodOutput>& rods,
    const std::optional<couple::CriticalBoronResult>& boron_search,
    const std::optional<PoisonDensities>& poisons, const std::optional<TransientOutput>& transient,
    const std::optional<LoopOutput>& loop) {
    NTS_ASSERT(!rods || !rods->banks.empty(), "write_output: rod output present without rod banks");
    NTS_ASSERT(state.flux.size() == energy_group_count * reactor.node_count(),
               "write_output: flux is not in unknown_index layout");
    NTS_ASSERT(state.power_w.size() == reactor.node_count() &&
                   state.volume_cm3.size() == reactor.node_count(),
               "write_output: node arrays do not match the reactor");
    NTS_ASSERT(state.adjoint.has_value() == record.adjoint_convergence.has_value(),
               "write_output: the adjoint solve and the record's adjoint convergence disagree");
    NTS_ASSERT(node_states.size() == reactor.node_count(),
               "write_output: node states do not match the reactor");
    NTS_ASSERT(thermal_hydraulics.has_value() == record.coupling_options.feedback,
               "write_output: the thermal-hydraulic results and the feedback setting disagree");
    const ExitStatus status = record.classification.exit_status;
    NTS_ASSERT(status == ExitStatus::valid || status == ExitStatus::not_converged ||
                   status == ExitStatus::clamped,
               "write_output: the run has no output to write");
    NTS_ASSERT(record.classification.valid == (status == ExitStatus::valid),
               "write_output: classification valid flag disagrees with the exit status");
    NTS_ASSERT(boron_search.has_value() == record.critical_boron.search,
               "write_output: the boron search result and the record's critical boron setting "
               "disagree");
    NTS_ASSERT(poisons.has_value() == (record.xenon_samarium != PoisonOption::none),
               "write_output: the poison densities and the record's xenon_samarium disagree");
    if (poisons) {
        const std::size_t nodes = reactor.node_count();
        const bool equilibrium = record.xenon_samarium == PoisonOption::equilibrium;
        NTS_ASSERT(poisons->xenon_per_cm3.size() == nodes &&
                       poisons->samarium_per_cm3.size() == nodes,
                   "write_output: xenon and samarium densities do not match the reactor");
        NTS_ASSERT(equilibrium
                       ? (poisons->iodine_per_cm3.size() == nodes &&
                          poisons->promethium_per_cm3.size() == nodes)
                       : (poisons->iodine_per_cm3.empty() && poisons->promethium_per_cm3.empty()),
                   "write_output: iodine and promethium densities do not match the poison option");
    }
    NTS_ASSERT(transient.has_value() ==
                   (record.transient.has_value() && state.convergence.converged),
               "write_output: the transient and the record's transient settings disagree, or the "
               "steady state did not converge");

    NTS_ASSERT(!loop || state.convergence.converged,
               "write_output: a primary loop around a steady state that did not converge");

    return write_through_temporary(file, [&](const H5::H5File& output) {
        write_eigenvalue(output, state);
        write_fields(output, reactor, state, node_states, thermal_hydraulics);
        if (rods) {
            write_rods(output, reactor, *rods);
        }
        if (thermal_hydraulics) {
            write_thermal_hydraulics(output, reactor, *thermal_hydraulics);
        }
        if (boron_search) {
            write_critical_boron(output, *boron_search);
        }
        if (poisons) {
            write_poison_densities(output, reactor, record.xenon_samarium, *poisons);
        }
        if (transient) {
            write_transient(output, reactor, transient->transient, *record.transient,
                            transient->pump_names);
        }
        write_run_record(output, record, reactor.nodes_per_assembly, thermal_hydraulics, rods,
                         transient);
        if (loop) {
            write_loop(output, *loop);
            write_loop_convergence(output.openGroup("run_record"), loop->loop,
                                   plant::network_tolerance);
            if (transient) {
                write_parts_history(output.openGroup("transient/history"), loop->network,
                                    parts_of(transient->transient.history));
                write_steam_history(output.openGroup("transient/history"), loop->network,
                                    transient->transient.history);
            }
            if (const std::optional<std::string> note =
                    loop_steam_note(*loop, transient ? &transient->transient : nullptr)) {
                write_scalar_string(output.openGroup("run_record/methods"), "loop_steam", *note);
            }
        }
    });
}

std::expected<void, std::string> write_plant_output(const std::filesystem::path& file,
                                                    const plant::LoopNetwork& network,
                                                    const couple::PlantRun& run,
                                                    const RunRecord& record) {
    return write_through_temporary(file, [&](const H5::H5File& output) {
        const H5::Group group = output.createGroup("plant");
        write_scalar_double(group, "pump_power", run.steady.pump_power_w, power_units);
        write_parts(group, LoopOutput{.network = network, .loop = run.steady});
        if (!run.history.empty()) {
            write_plant_history(output.createGroup("transient").createGroup("history"), network,
                                run.history);
        }
        const H5::Group run_record = output.createGroup("run_record");
        write_classification(run_record, record.classification);
        write_loop_convergence(run_record, run.steady, plant::loop_step_tolerance);
        write_provenance(run_record, record);
    });
}

} // namespace nts
