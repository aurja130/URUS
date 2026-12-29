// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Coupled steady-state verification (MILESTONE_2_PLAN.md §5; TM §18; output contract §5): the
// zero-power limit, consistency with the fixed-state solve at power, independence of the solution
// from the iteration settings for each kernel, the core energy balance of every coupled run, the
// mirror symmetry of the second core, the thread-count independence, and the reflector states and
// initial power shapes.

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/water_properties.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <format>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <print>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

namespace nts::verification {
namespace {

// The worker threads of the solves that do not sweep the thread count.
constexpr std::size_t worker_threads = 4;

// The iteration settings that must leave the coupled solution unchanged (plan §5), applied on top
// of each kernel's base run, which takes the defaults: nodal update period 5 (problem input
// contract §8), no power relaxation and the cosine start of the case writer. Each variant moves one
// of them; the flat start is the plan's second start.
constexpr std::array<std::string_view, 4> iteration_variants{
    "--nodal-update-period 2",
    "--nodal-update-period 10",
    "--power-relaxation 0.5",
    "--initial-power-shape flat",
};

// Stops the test with a message; gtest reports the exception as a failure of the running test.
[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

// Single-quotes a shell word, as urus_test.cpp does.
std::string shell_quote(const std::string& text) {
    std::string quoted{"'"};
    for (const char c : text) {
        if (c == '\'') {
            quoted += R"('\'')";
        } else {
            quoted += c;
        }
    }
    quoted += "'";
    return quoted;
}

std::string describe(const Diagnostics& diagnostics) {
    std::string text;
    for (const Diagnostic& diagnostic : diagnostics) {
        text += std::format("{}: {}\n", diagnostic.entry, diagnostic.message);
    }
    return text;
}

void require_clean(const Diagnostics& diagnostics) {
    if (!diagnostics.empty()) {
        fail(describe(diagnostics));
    }
}

// The value of a result that failed with a message, or the stop of the test.
template <class T> T take_or_fail(std::expected<T, nts::couple::ThermalHydraulicFailure> result) {
    if (!result.has_value()) {
        fail(result.error().message);
    }
    return std::move(*result);
}

Problem load_or_fail(const std::filesystem::path& file) {
    std::expected<Problem, Diagnostics> loaded = load_problem(file);
    if (!loaded.has_value()) {
        fail(describe(loaded.error()));
    }
    return std::move(*loaded);
}

// Runs the case writer for `case_name` with `options` into `dir`; its output goes to a log beside
// the case directory, which the failure names.
void write_case(std::string_view case_name, std::string_view options,
                const std::filesystem::path& dir) {
    std::filesystem::create_directories(dir);
    const std::filesystem::path log(dir.string() + ".log");
    const std::string command =
        std::format("cd {} && {} -m tools.inputs.second_core {} {} --library {} {} > {} 2>&1",
                    shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE), case_name,
                    shell_quote(dir.string()), shell_quote(NTS_SECOND_CORE_LIBRARY), options,
                    shell_quote(log.string()));
    // NOLINTNEXTLINE(bugprone-command-processor)
    if (std::system(command.c_str()) != 0) {
        fail("the case writer failed, see " + log.string());
    }
}

// The coupled solve of TM §18.2 from the start, with the feasibility checks of the start.
couple::CoupledSteadyState solve_coupled(const Problem& problem, std::size_t threads) {
    const Parallelism parallelism(threads);
    couple::CoupledStart start =
        take_or_fail(couple::start_coupled_steady_state(problem, parallelism));
    require_clean(
        check_solvable(problem.input, problem.input.solver_options, start.cross_sections.nodes));
    require_clean(
        couple::check_reflector_fission(problem, start.layout, start.cross_sections.nodes));
    return take_or_fail(couple::solve_coupled_steady_state(problem, std::move(start), parallelism));
}

// The fixed-state solve at the coupled run's node states (TM §18.1 consistency): a copy of the
// problem with feedback off, the node states set, and the cross sections evaluated at them.
SteadyState fixed_state_solve(const Problem& problem, const std::vector<NodeState>& states,
                              const Parallelism& parallelism) {
    Problem fixed = problem;
    fixed.input.coupling_options.feedback = false;
    fixed.input.operating_state.core_conditions.reset();
    fixed.input.operating_state.node_states = states;
    const CrossSectionField xs = evaluate_cross_sections(fixed);
    require_clean(check_solvable(fixed.input, fixed.input.solver_options, xs.nodes));
    return solve_steady_state(fixed.input.reactor, xs.nodes, fixed.input.solver_options,
                              fixed.input.operating_state.thermal_power_w, parallelism);
}

// |actual − expected| ≤ relative · max(|actual|, |expected|), so two exact zeros agree.
void expect_relative(double actual, double expected, double relative, const std::string& where) {
    const double scale = std::max(std::abs(actual), std::abs(expected));
    EXPECT_LE(std::abs(actual - expected), relative * scale)
        << where << ": " << actual << " vs " << expected;
}

// Bit-for-bit equality, which also holds for NaN.
void expect_same_bits(double actual, double expected, const std::string& where) {
    EXPECT_EQ(std::bit_cast<std::uint64_t>(actual), std::bit_cast<std::uint64_t>(expected))
        << where << ": " << actual << " vs " << expected;
}

// A rod temperature: NaN at reflector nodes, which must agree in being NaN.
void expect_rod_temperature(double actual, double expected, const std::string& where) {
    if (std::isnan(actual) || std::isnan(expected)) {
        EXPECT_TRUE(std::isnan(actual) && std::isnan(expected)) << where;
        return;
    }
    expect_relative(actual, expected, 1e-10, where);
}

// The core energy balance (output contract §5): Σ P_T over the heated nodes against the coolant
// enthalpy rise of the channels and the bypass, as the solve's last thermal-hydraulic pass reports.
void expect_energy_balance(const couple::ThermalHydraulicState& hydraulics,
                           const std::string& where) {
    expect_relative(hydraulics.coolant_heat_w, hydraulics.node_power_w, 1e-12,
                    where + " energy balance");
}

// Converged, fields converged, and the core energy balance (plan §5) when `with_balance`.
void expect_converged(const couple::CoupledSteadyState& coupled, const std::string& where,
                      bool with_balance = true) {
    EXPECT_TRUE(coupled.steady.convergence.converged) << where;
    EXPECT_TRUE(coupled.steady.convergence.fields_converged) << where;
    if (with_balance) {
        expect_energy_balance(coupled.thermal_hydraulics, where);
    }
}

void print_state(std::string_view label, const couple::CoupledSteadyState& coupled) {
    const ConvergenceState& state = coupled.steady.convergence;
    std::println("{}: k_eff {:.12f}, outer iterations {}, nodal updates {}, coupled passes {}, "
                 "moderator density change {:.3e}, Doppler temperature change {:.3e}, "
                 "residual {:.3e}",
                 label, coupled.steady.k_eff, state.outer_iterations, state.nodal_updates,
                 state.coupled_passes, state.moderator_density_change,
                 state.doppler_temperature_change, state.residual);
}

// The fixed-state solve at the coupled run's node states matches the coupled run: k_eff within
// k_tolerance, every flux unknown (both groups of every node) within flux_tolerance relative.
void expect_fixed_state(const Problem& problem, const couple::CoupledSteadyState& coupled,
                        double k_tolerance, double flux_tolerance, const std::string& where) {
    const SteadyState fixed = fixed_state_solve(problem, coupled.thermal_hydraulics.node_states,
                                                Parallelism(worker_threads));
    EXPECT_TRUE(fixed.convergence.converged) << where;
    EXPECT_LE(std::abs(coupled.steady.k_eff - fixed.k_eff), k_tolerance) << where;
    ASSERT_EQ(coupled.steady.flux.size(), fixed.flux.size()) << where;
    for (std::size_t u = 0; u < fixed.flux.size(); ++u) {
        expect_relative(coupled.steady.flux[u], fixed.flux[u], flux_tolerance,
                        std::format("{} flux unknown {}", where, u));
    }
}

// The solution is independent of the iteration settings: k_eff within 1e-10, and node power,
// T_D and ρ_m within 1e-8 relative at every node.
void expect_iteration_invariant(const couple::CoupledSteadyState& base,
                                const couple::CoupledSteadyState& run, const std::string& where) {
    EXPECT_LE(std::abs(base.steady.k_eff - run.steady.k_eff), 1e-10) << where;
    ASSERT_EQ(base.steady.power_w.size(), run.steady.power_w.size()) << where;
    for (std::size_t n = 0; n < run.steady.power_w.size(); ++n) {
        const std::string node = std::format("{} node {}", where, n);
        const NodeState& a = base.thermal_hydraulics.node_states[n];
        const NodeState& b = run.thermal_hydraulics.node_states[n];
        expect_relative(base.steady.power_w[n], run.steady.power_w[n], 1e-8, node + " power");
        expect_relative(a.doppler_temperature_k, b.doppler_temperature_k, 1e-8, node + " T_D");
        expect_relative(a.moderator_density_kg_m3, b.moderator_density_kg_m3, 1e-8,
                        node + " rho_m");
    }
}

// Per-node mirror agreement at 1e-10 relative: power, T_D, T_m, ρ_m and the rod temperatures.
void expect_mirror_node(const couple::CoupledSteadyState& coupled, std::size_t a, std::size_t b,
                        const std::string& where) {
    const NodeState& sa = coupled.thermal_hydraulics.node_states[a];
    const NodeState& sb = coupled.thermal_hydraulics.node_states[b];
    expect_relative(coupled.steady.power_w[a], coupled.steady.power_w[b], 1e-10, where + " power");
    expect_relative(sa.doppler_temperature_k, sb.doppler_temperature_k, 1e-10, where + " T_D");
    expect_relative(sa.moderator_temperature_k, sb.moderator_temperature_k, 1e-10, where + " T_m");
    expect_relative(sa.moderator_density_kg_m3, sb.moderator_density_kg_m3, 1e-10,
                    where + " rho_m");
    const couple::ThermalHydraulicState& h = coupled.thermal_hydraulics;
    expect_rod_temperature(h.centreline_temperature_k[a], h.centreline_temperature_k[b],
                           where + " centreline");
    expect_rod_temperature(h.fuel_surface_temperature_k[a], h.fuel_surface_temperature_k[b],
                           where + " fuel surface");
    expect_rod_temperature(h.clad_surface_temperature_k[a], h.clad_surface_temperature_k[b],
                           where + " clad surface");
}

// The position of the mirror image of `position`: x-mirror i → nx−1−i, y-mirror j → ny−1−j.
std::size_t mirror_position(const ReactorDescription& reactor, std::size_t position, bool x_axis) {
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    const std::size_t k = position / plane;
    const std::size_t in_plane = position % plane;
    const std::size_t i = in_plane % nx;
    const std::size_t j = in_plane / nx;
    const std::size_t mirror_i = x_axis ? nx - 1 - i : i;
    const std::size_t mirror_j = x_axis ? j : reactor.ny() - 1 - j;
    return (k * plane) + (mirror_j * nx) + mirror_i;
}

std::optional<std::size_t> channel_at(const couple::CoreLayout& layout, std::size_t position) {
    const auto found = std::ranges::find(layout.channel_positions, position);
    if (found == layout.channel_positions.end()) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(found - layout.channel_positions.begin());
}

void expect_same_vector(const std::vector<double>& a, const std::vector<double>& b,
                        const std::string& where) {
    ASSERT_EQ(a.size(), b.size()) << where;
    for (std::size_t i = 0; i < a.size(); ++i) {
        expect_same_bits(a[i], b[i], std::format("{} [{}]", where, i));
    }
}

void expect_same_channel(const th::ChannelSolution& a, const th::ChannelSolution& b,
                         const std::string& where) {
    expect_same_vector(a.edge_enthalpy_j_per_kg, b.edge_enthalpy_j_per_kg, where + " edge h");
    expect_same_vector(a.edge_pressure_pa, b.edge_pressure_pa, where + " edge p");
    ASSERT_EQ(a.cells.size(), b.cells.size()) << where;
    for (std::size_t k = 0; k < a.cells.size(); ++k) {
        const std::string cell = std::format("{} cell {}", where, k);
        expect_same_bits(a.cells[k].pressure_pa, b.cells[k].pressure_pa, cell + " p");
        expect_same_bits(a.cells[k].mean_enthalpy_j_per_kg, b.cells[k].mean_enthalpy_j_per_kg,
                         cell + " h");
        expect_same_bits(a.cells[k].temperature_k, b.cells[k].temperature_k, cell + " T");
        expect_same_bits(a.cells[k].density_kg_per_m3, b.cells[k].density_kg_per_m3, cell + " rho");
    }
}

void expect_same_thermal(const couple::ThermalHydraulicState& a,
                         const couple::ThermalHydraulicState& b, const std::string& where) {
    ASSERT_EQ(a.node_states.size(), b.node_states.size()) << where;
    for (std::size_t n = 0; n < a.node_states.size(); ++n) {
        const std::string node = std::format("{} node {}", where, n);
        expect_same_bits(a.node_states[n].doppler_temperature_k,
                         b.node_states[n].doppler_temperature_k, node + " T_D");
        expect_same_bits(a.node_states[n].moderator_temperature_k,
                         b.node_states[n].moderator_temperature_k, node + " T_m");
        expect_same_bits(a.node_states[n].moderator_density_kg_m3,
                         b.node_states[n].moderator_density_kg_m3, node + " rho_m");
        expect_same_bits(a.centreline_temperature_k[n], b.centreline_temperature_k[n],
                         node + " centreline");
        expect_same_bits(a.fuel_surface_temperature_k[n], b.fuel_surface_temperature_k[n],
                         node + " fuel surface");
        expect_same_bits(a.clad_surface_temperature_k[n], b.clad_surface_temperature_k[n],
                         node + " clad surface");
        ASSERT_EQ(a.ring_temperatures_k[n].size(), b.ring_temperatures_k[n].size()) << node;
        expect_same_vector(a.ring_temperatures_k[n], b.ring_temperatures_k[n], node + " rings");
    }
    expect_same_vector(a.flow.mass_flow_kg_per_s, b.flow.mass_flow_kg_per_s, where + " flow");
    ASSERT_EQ(a.flow.channels.size(), b.flow.channels.size()) << where;
    for (std::size_t c = 0; c < a.flow.channels.size(); ++c) {
        expect_same_channel(a.flow.channels[c], b.flow.channels[c],
                            std::format("{} channel {}", where, c));
    }
    ASSERT_EQ(a.flow.bypass.has_value(), b.flow.bypass.has_value()) << where;
    if (a.flow.bypass.has_value() && b.flow.bypass.has_value()) {
        expect_same_channel(*a.flow.bypass, *b.flow.bypass, where + " bypass");
    }
    expect_same_bits(a.inlet_enthalpy_j_per_kg, b.inlet_enthalpy_j_per_kg, where + " h_in");
    expect_same_bits(a.node_power_w, b.node_power_w, where + " node power");
    expect_same_bits(a.coolant_heat_w, b.coolant_heat_w, where + " coolant heat");
}

// Every member of the convergence state, the eigenvalue, the fields and the thermal-hydraulic
// state bit for bit (TM §18.6: the result does not depend on the thread count).
void expect_identical(const couple::CoupledSteadyState& a, const couple::CoupledSteadyState& b,
                      const std::string& where) {
    const ConvergenceState& ca = a.steady.convergence;
    const ConvergenceState& cb = b.steady.convergence;
    EXPECT_EQ(ca.converged, cb.converged) << where;
    EXPECT_EQ(ca.outer_iterations, cb.outer_iterations) << where;
    EXPECT_EQ(ca.inner_iterations, cb.inner_iterations) << where;
    EXPECT_EQ(ca.nodal_updates, cb.nodal_updates) << where;
    EXPECT_EQ(ca.skipped_face_updates, cb.skipped_face_updates) << where;
    EXPECT_EQ(ca.dominance_loss_faces, cb.dominance_loss_faces) << where;
    EXPECT_EQ(ca.coupled_passes, cb.coupled_passes) << where;
    EXPECT_EQ(ca.fields_converged, cb.fields_converged) << where;
    expect_same_bits(ca.eigenvalue_change, cb.eigenvalue_change, where + " eigenvalue change");
    expect_same_bits(ca.fission_source_l2_change, cb.fission_source_l2_change,
                     where + " L2 change");
    expect_same_bits(ca.fission_source_linf_change, cb.fission_source_linf_change,
                     where + " Linf change");
    expect_same_bits(ca.residual, cb.residual, where + " residual");
    expect_same_bits(ca.coupling_correction_change, cb.coupling_correction_change,
                     where + " coupling correction change");
    expect_same_bits(ca.largest_coupling_correction_ratio, cb.largest_coupling_correction_ratio,
                     where + " coupling correction ratio");
    expect_same_bits(ca.moderator_density_change, cb.moderator_density_change,
                     where + " moderator density change");
    expect_same_bits(ca.doppler_temperature_change, cb.doppler_temperature_change,
                     where + " Doppler temperature change");
    expect_same_bits(a.steady.k_eff, b.steady.k_eff, where + " k_eff");
    expect_same_vector(a.steady.flux, b.steady.flux, where + " flux");
    expect_same_vector(a.steady.power_w, b.steady.power_w, where + " power");
    expect_same_thermal(a.thermal_hydraulics, b.thermal_hydraulics, where);
}

// The closed forms of TM §18.2 step 1 with the heated nodes of the channels in the heated layers.
// flat: P_n = P_th V_n / Σ V. cosine: P_n = P_th w_n / Σ w with w_n = V_n (1 / h_k) ∫ cos(π (z −
// z_mid) / H) dz over the node's layer, z in cm from the bottom of the reactor, H the heated
// length, z_mid its centre. Both are evaluated here from the geometry alone.
std::vector<double> closed_form_power(const Problem& problem, bool cosine) {
    const ReactorDescription& reactor = problem.input.reactor;
    if (!problem.input.thermal_hydraulics.has_value()) {
        fail("the problem has no thermal-hydraulic description");
    }
    const ThermalHydraulicDescription& hydraulics = *problem.input.thermal_hydraulics;
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    std::vector<double> bottom(reactor.nz() + 1, 0.0);
    for (std::size_t k = 0; k < reactor.nz(); ++k) {
        bottom[k + 1] = bottom[k] + reactor.width_z_cm[k];
    }
    const std::size_t first = hydraulics.first_heated_layer;
    const std::size_t last = hydraulics.last_heated_layer;
    const double heated_length = bottom[last + 1] - bottom[first];
    const double mid = (bottom[first] + bottom[last + 1]) / 2.0;
    const double thermal_power = problem.input.operating_state.thermal_power_w;

    std::vector<double> power(reactor.node_count(), 0.0);
    double total = 0.0;
    for (std::size_t n = 0; n < reactor.node_count(); ++n) {
        const std::size_t position = reactor.node_positions[n];
        const std::size_t k = position / plane;
        const std::size_t in_plane = position % plane;
        const std::size_t i = in_plane % nx;
        const std::size_t j = in_plane / nx;
        if (k < first || k > last || hydraulics.channel_map[in_plane] < 0) {
            continue;
        }
        const double height = reactor.width_z_cm[k];
        const double volume = reactor.width_x_cm[i] * reactor.width_y_cm[j] * height;
        double weight = volume;
        if (cosine) {
            const double integral =
                (heated_length / std::numbers::pi) *
                (std::sin(std::numbers::pi * (bottom[k + 1] - mid) / heated_length) -
                 std::sin(std::numbers::pi * (bottom[k] - mid) / heated_length));
            weight = volume * integral / height;
        }
        power[n] = weight;
        total += weight;
    }
    for (double& p : power) {
        p *= thermal_power / total;
    }
    return power;
}

void expect_initial_shapes(const Problem& problem, const couple::CoreLayout& layout,
                           const std::string& label) {
    const double thermal_power = problem.input.operating_state.thermal_power_w;
    for (const InitialPowerShape shape : {InitialPowerShape::flat, InitialPowerShape::cosine}) {
        const bool cosine = shape == InitialPowerShape::cosine;
        const std::string where = std::format("{} {}", label, cosine ? "cosine" : "flat");
        const std::vector<double> actual = couple::initial_node_power(problem, layout, shape);
        const std::vector<double> expected = closed_form_power(problem, cosine);
        ASSERT_EQ(actual.size(), expected.size()) << where;
        for (std::size_t n = 0; n < actual.size(); ++n) {
            expect_relative(actual[n], expected[n], 1e-14, std::format("{} node {}", where, n));
        }
        expect_relative(std::accumulate(actual.begin(), actual.end(), 0.0), thermal_power, 1e-14,
                        where + " sum");
    }
}

// The coolant state at (p, h) by the thermal hydraulics' own state function, compared bit-for-bit
// with a node's moderator temperature and density, its T_D being T_m.
void expect_coolant(const NodeState& node, double pressure_pa, double enthalpy_j_per_kg,
                    const std::string& where) {
    const auto state = th::coolant_state(pressure_pa, enthalpy_j_per_kg);
    if (!state.has_value()) {
        ADD_FAILURE() << where << ": " << state.error().message;
        return;
    }
    EXPECT_EQ(node.moderator_temperature_k, state->temperature_k) << where;
    EXPECT_EQ(node.moderator_density_kg_m3, state->density_kg_per_m3) << where;
}

// A bypass cell's temperature and density, bit-for-bit.
void expect_cell(const NodeState& node, const th::ChannelCell& cell, const std::string& where) {
    EXPECT_EQ(node.moderator_temperature_k, cell.temperature_k) << where;
    EXPECT_EQ(node.moderator_density_kg_m3, cell.density_kg_per_m3) << where;
}

// The states of every non-heated node, from the role's edge, bypass cell or system state.
// Returns the number of such nodes checked.
std::size_t expect_reflector_states(const couple::ThermalHydraulicState& hydraulics,
                                    const couple::CoreLayout& layout, double system_pressure_pa,
                                    const std::string& label) {
    const th::ChannelSolution* bypass =
        hydraulics.flow.bypass.has_value() ? &*hydraulics.flow.bypass : nullptr;
    std::size_t checked = 0;
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        const couple::NodePlace& place = layout.nodes[n];
        if (place.role == couple::NodeRole::heated) {
            continue;
        }
        ++checked;
        const NodeState& node = hydraulics.node_states[n];
        const std::string where = std::format("{} node {}", label, n);
        EXPECT_EQ(node.doppler_temperature_k, node.moderator_temperature_k) << where;
        switch (place.role) {
        case couple::NodeRole::below_channel: {
            const th::ChannelSolution& channel = hydraulics.flow.channels[place.channel];
            expect_coolant(node, channel.edge_pressure_pa.front(),
                           channel.edge_enthalpy_j_per_kg.front(), where);
            break;
        }
        case couple::NodeRole::above_channel: {
            const th::ChannelSolution& channel = hydraulics.flow.channels[place.channel];
            expect_coolant(node, channel.edge_pressure_pa.back(),
                           channel.edge_enthalpy_j_per_kg.back(), where);
            break;
        }
        case couple::NodeRole::radial_heated_layer:
            if (bypass == nullptr) {
                expect_coolant(node, system_pressure_pa, hydraulics.inlet_enthalpy_j_per_kg, where);
            } else {
                expect_cell(node, bypass->cells[place.cell], where);
            }
            break;
        case couple::NodeRole::radial_below:
            if (bypass == nullptr) {
                expect_coolant(node, system_pressure_pa, hydraulics.inlet_enthalpy_j_per_kg, where);
            } else {
                expect_coolant(node, bypass->edge_pressure_pa.front(),
                               bypass->edge_enthalpy_j_per_kg.front(), where);
            }
            break;
        case couple::NodeRole::radial_above:
            if (bypass == nullptr) {
                expect_coolant(node, system_pressure_pa, hydraulics.inlet_enthalpy_j_per_kg, where);
            } else {
                expect_coolant(node, bypass->edge_pressure_pa.back(),
                               bypass->edge_enthalpy_j_per_kg.back(), where);
            }
            break;
        case couple::NodeRole::heated:
            break;
        }
    }
    return checked;
}

double system_pressure(const Problem& problem) {
    const auto& conditions = problem.input.operating_state.core_conditions;
    if (!conditions.has_value()) {
        fail("the problem has no core conditions");
    }
    return conditions->system_pressure_pa;
}

class CoupledSteadyStateVerification : public ::testing::Test {
public:
    // The directory of the cases of this suite, created here and removed after the suite. Each
    // case is written by the case writer the first time a test asks for it, and loaded once.
    static void SetUpTestSuite() {
        case_root = std::filesystem::temp_directory_path() /
                    std::format("nts_coupled_steady_state_{}", ::getpid());
        std::filesystem::remove_all(case_root);
        std::filesystem::create_directories(case_root);
    }

    static void TearDownTestSuite() {
        loaded_cases.clear();
        std::filesystem::remove_all(case_root);
    }

    // The problem of the case `case_name` written with `options`; references stay valid.
    static const Problem& case_problem(std::string_view case_name, std::string_view options) {
        const std::string key = std::format("{} {}", case_name, options);
        if (const auto found = loaded_cases.find(key); found != loaded_cases.end()) {
            return found->second;
        }
        const std::filesystem::path dir = case_root / std::format("case_{}", loaded_cases.size());
        write_case(case_name, options, dir);
        return loaded_cases.emplace(key, load_or_fail(dir / "problem.h5")).first->second;
    }

    static inline std::filesystem::path case_root;
    static inline std::map<std::string, Problem> loaded_cases;
};

// Plan §5, zero-power limit: as P → 0 the coolant stays at the inlet state, so T_D = T_m at every
// node and every heated cell's T_m equals T(p_cell, h_in) (TM §18, IAPWS-IF97 region 1).
TEST_F(CoupledSteadyStateVerification, ZeroPowerLimit) {
    const Problem& problem = case_problem("verification_core", "--thermal-power-w 1e-6");
    const couple::CoupledSteadyState coupled = solve_coupled(problem, worker_threads);
    print_state("zero power", coupled);
    // No energy balance at 1e-6 W: the coolant heat Σ W (h_out − h_in) carries the round-off of
    // h ≈ 1.2e6 J/kg times W ≈ 70 kg/s per channel, about 1e-7 W, so the relative imbalance
    // measures round-off, not the solve. Plan §5 states the balance for the cores at power.
    expect_converged(coupled, "zero power", false);

    const couple::ThermalHydraulicState& hydraulics = coupled.thermal_hydraulics;
    for (std::size_t n = 0; n < hydraulics.node_states.size(); ++n) {
        const NodeState& node = hydraulics.node_states[n];
        EXPECT_LE(std::abs(node.doppler_temperature_k - node.moderator_temperature_k), 1e-9)
            << "node " << n;
    }
    for (std::size_t c = 0; c < hydraulics.flow.channels.size(); ++c) {
        const th::ChannelSolution& channel = hydraulics.flow.channels[c];
        for (std::size_t k = 0; k < channel.cells.size(); ++k) {
            const th::ChannelCell& cell = channel.cells[k];
            // T(p, h) as the channel evaluates it: the backward equation, then Newton steps on
            // h(p, T) (the backward equation alone is consistent to only about 25 mK).
            const auto inlet =
                th::water_state_ph(cell.pressure_pa, hydraulics.inlet_enthalpy_j_per_kg);
            if (!inlet) {
                ADD_FAILURE() << "channel " << c << " cell " << k << ": " << inlet.error().message;
                continue;
            }
            EXPECT_LE(std::abs(cell.temperature_k - inlet->properties.temperature_k), 1e-9)
                << "channel " << c << " cell " << k;
        }
    }
    expect_fixed_state(problem, coupled, 1e-10, 1e-9, "zero power");
}

// Plan §5, consistency at power: the coupled solution is a fixed point of the fixed-state solve
// at its own node states (TM §18.1): k_eff within 1e-10, every flux unknown within 1e-8 relative.
TEST_F(CoupledSteadyStateVerification, ConsistencyAtPower) {
    const Problem& problem = case_problem("verification_core", "");
    const couple::CoupledSteadyState coupled = solve_coupled(problem, worker_threads);
    print_state("consistency", coupled);
    expect_converged(coupled, "consistency");
    expect_fixed_state(problem, coupled, 1e-10, 1e-8, "consistency");
}

// Plan §5, independence of the iteration: each kernel's base run and the same run with the
// nodal-update period, the power relaxation and the initial shape varied (TM §18.2).
void expect_state_independent_of_iteration(std::string_view base_options, std::string_view kernel) {
    const Problem& base_problem =
        CoupledSteadyStateVerification::case_problem("verification_core", base_options);
    const couple::CoupledSteadyState base = solve_coupled(base_problem, worker_threads);
    print_state(std::format("{} base", kernel), base);
    expect_converged(base, std::format("{} base", kernel));
    for (const std::string_view variant : iteration_variants) {
        const std::string options = std::format("{} {}", base_options, variant);
        const Problem& problem =
            CoupledSteadyStateVerification::case_problem("verification_core", options);
        const couple::CoupledSteadyState run = solve_coupled(problem, worker_threads);
        print_state(std::format("{} {}", kernel, variant), run);
        expect_converged(run, std::format("{} {}", kernel, variant));
        expect_iteration_invariant(base, run, std::format("{} {}", kernel, variant));
    }
}

TEST_F(CoupledSteadyStateVerification, StateIndependentOfIterationHybrid) {
    expect_state_independent_of_iteration("", "hybrid");
}

TEST_F(CoupledSteadyStateVerification, StateIndependentOfIterationFiniteDifference) {
    expect_state_independent_of_iteration("--kernel finite_difference", "finite difference");
}

// Plan §5, mirror symmetry of the second core: the x-mirror (i → nx−1−i) and the y-mirror
// (j → ny−1−j) map every node and every channel onto an equal one within 1e-10 relative.
TEST_F(CoupledSteadyStateVerification, SecondCoreMirrorSymmetry) {
    const Problem& problem =
        CoupledSteadyStateVerification::case_problem("second_core_verification", "");
    const couple::CoupledSteadyState coupled = solve_coupled(problem, worker_threads);
    print_state("second core", coupled);
    expect_converged(coupled, "second core");

    const couple::CoreLayout layout = couple::make_core_layout(problem);
    const ReactorDescription& reactor = problem.input.reactor;
    for (std::size_t n = 0; n < reactor.node_count(); ++n) {
        for (const bool x_axis : {true, false}) {
            const std::string where = std::format("{} mirror node {}", x_axis ? "x" : "y", n);
            const std::int64_t image =
                reactor.position_nodes[mirror_position(reactor, reactor.node_positions[n], x_axis)];
            if (image < 0) {
                ADD_FAILURE() << where << ": the mirror position has no node";
                continue;
            }
            expect_mirror_node(coupled, n, static_cast<std::size_t>(image), where);
        }
    }
    for (std::size_t c = 0; c < layout.channel_positions.size(); ++c) {
        for (const bool x_axis : {true, false}) {
            const std::string where = std::format("{} mirror channel {}", x_axis ? "x" : "y", c);
            const std::optional<std::size_t> image =
                channel_at(layout, mirror_position(reactor, layout.channel_positions[c], x_axis));
            if (!image.has_value()) {
                ADD_FAILURE() << where << ": the mirror position has no channel";
                continue;
            }
            expect_relative(coupled.thermal_hydraulics.flow.mass_flow_kg_per_s[c],
                            coupled.thermal_hydraulics.flow.mass_flow_kg_per_s[*image], 1e-10,
                            where + " flow");
        }
    }
}

// Plan §5, thread count: the verification core solved on 1, 2, 4 and 8 threads gives bit-for-bit
// the same result (output contract: the result does not depend on the thread count).
TEST_F(CoupledSteadyStateVerification, ThreadCountDoesNotChangeTheResult) {
    const Problem& problem = CoupledSteadyStateVerification::case_problem("verification_core", "");
    const couple::CoupledSteadyState reference = solve_coupled(problem, 1);
    print_state("threads 1", reference);
    expect_converged(reference, "threads 1");
    for (const std::size_t threads : {2UZ, 4UZ, 8UZ}) {
        const couple::CoupledSteadyState run = solve_coupled(problem, threads);
        expect_identical(reference, run, std::format("threads {}", threads));
    }
}

// Plan §5, reflector states and initial shapes (TM §18.2 step 1, §15.8): the states of the
// reflector nodes from their edge, bypass cell or system state, with and without the bypass, and
// the flat and cosine initial powers against their closed forms.
TEST_F(CoupledSteadyStateVerification, ReflectorStatesAndInitialShapes) {
    for (const bool bypass : {true, false}) {
        const std::string label = bypass ? "bypass" : "no bypass";
        const Problem& problem = CoupledSteadyStateVerification::case_problem(
            "verification_core", bypass ? "" : "--no-bypass");
        const couple::CoupledStart start =
            take_or_fail(couple::start_coupled_steady_state(problem, Parallelism(worker_threads)));
        EXPECT_EQ(start.thermal_hydraulics.flow.bypass.has_value(), bypass) << label;
        const std::size_t checked = expect_reflector_states(start.thermal_hydraulics, start.layout,
                                                            system_pressure(problem), label);
        EXPECT_GT(checked, 0U) << label;
        expect_initial_shapes(problem, start.layout, label);
    }
}

} // namespace
} // namespace nts::verification
