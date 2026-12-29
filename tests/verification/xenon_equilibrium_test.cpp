// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification of the xenon and samarium equilibrium (TM §10.2, Eq. (10.3), Eq. (10.9); milestone 2
// plan §3 2.7 and §5). The reference is xenon_equilibrium_reference.csv, written by
// tools/references/xenon_equilibrium.py, whose constants this file repeats.
//
// Tests. (1) The closed form of Eq. (10.3) per node, including the zero of a node without fission
// and the kept priors of a node with σ^Sm = 0 (undefined). (2) A uniform reflective infinite medium
// (one node), fixed boron, for each kernel but ANM: k, the fluxes at the power and the four
// densities. (3) The critical boron of that medium, with the search on: the found boron, and k at
// it. (4) Input densities held fixed: on the medium against the closed form, and on the
// verification core against a library with the poison absorption already in Σ_a. (5) The
// verification core with xenon_samarium equilibrium: the fixed point of Eq. (10.3) at the solution
// with feedback 0 and 1, the fixed-state consistency of both and the input-option run at the
// solution's densities. (6) The thread count changes nothing of the result, bit for bit. (7) A
// range-end stop of the critical boron search keeps the densities whose absorption is in the
// returned cross sections, with feedback 0 (medium) and 1 (core).

#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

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
#include <fstream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::verification {
namespace {

using couple::solve_stated_with_updates;
using couple::StatedSteadyState;

static_assert(energy_group_count == 2, "the tables of this test are two-group");

constexpr std::size_t worker_threads = 4;
constexpr std::size_t node_count = 1;
constexpr double boron_high_ppm = 5000.0;
constexpr double fixed_boron_ppm = 1000.0;
constexpr double search_tolerance_ppm = 1.0e-10; // below the 1e-9 ppm of the reference comparison
constexpr double search_worth_estimate = 1.0e-4; // ppm^-1, the worth estimate of the search
constexpr double closed_form_tolerance = 1.0e-12;
constexpr double infinite_k_tolerance = 1.0e-10;
constexpr double infinite_density_tolerance = 1.0e-9;
constexpr double input_flux_tolerance = 1.0e-8;
constexpr double consistency_k_tolerance = 1.0e-10;
constexpr double consistency_flux_tolerance = 1.0e-8;
constexpr double unreachable_target_eigenvalue = 2.0; // above k at the lower end of the boron range

// The constants of the uniform medium: the values of tools/references/xenon_equilibrium.py.
struct Medium {
    double d1;
    double d2;
    double sigma_a1;
    double sigma_s12;
    double nu_sigma_f1;
    double nu_sigma_f2;
    double sigma_f1;
    double sigma_f2;
    double kappa_sigma_f1;
    double kappa_sigma_f2;
    double sigma_a2_at_zero;
    double sigma_a2_slope;
    std::array<double, 2> sigma_xe;
    std::array<double, 2> sigma_sm;
    std::array<double, 3> gamma;
    std::array<double, 3> decay;
};

constexpr Medium medium{
    .d1 = 1.4,
    .d2 = 0.4,
    .sigma_a1 = 0.009,
    .sigma_s12 = 0.017,
    .nu_sigma_f1 = 0.0065,
    .nu_sigma_f2 = 0.12,
    .sigma_f1 = 0.0026,
    .sigma_f2 = 0.05,
    .kappa_sigma_f1 = 8.5e-14,
    .kappa_sigma_f2 = 1.6e-12,
    .sigma_a2_at_zero = 0.08,
    .sigma_a2_slope = 8.0e-6,
    .sigma_xe = {1.0e-22, 2.6e-18},
    .sigma_sm = {2.0e-21, 4.0e-20},
    .gamma = {0.0639, 0.0025, 0.0113},
    .decay = {2.93e-5, 2.11e-5, 3.63e-6},
};

// The table value of `quantity` at boron `boron` (ppm) and component `component`.
double value_of(Quantity quantity, double boron, std::size_t component) {
    switch (quantity) {
    case Quantity::d1:
        return medium.d1;
    case Quantity::d2:
        return medium.d2;
    case Quantity::sigma_a1:
        return medium.sigma_a1;
    case Quantity::sigma_a2:
        return medium.sigma_a2_at_zero + (medium.sigma_a2_slope * boron);
    case Quantity::sigma_s12:
        return medium.sigma_s12;
    case Quantity::nu_sigma_f1:
        return medium.nu_sigma_f1;
    case Quantity::nu_sigma_f2:
        return medium.nu_sigma_f2;
    case Quantity::kappa_sigma_f1:
        return medium.kappa_sigma_f1;
    case Quantity::kappa_sigma_f2:
        return medium.kappa_sigma_f2;
    case Quantity::sigma_f1:
        return medium.sigma_f1;
    case Quantity::sigma_f2:
        return medium.sigma_f2;
    case Quantity::inv_v1:
        return 1.0e-7;
    case Quantity::inv_v2:
        return 4.0e-6;
    case Quantity::beta:
        return 8.0e-4 * (1.0 + (0.1 * static_cast<double>(component)));
    case Quantity::lambda:
        return 0.05 * (1.0 + (0.1 * static_cast<double>(component)));
    case Quantity::discontinuity_factor:
        return 0.85 + (0.01 * static_cast<double>(component));
    case Quantity::sigma_a_Xe135:
        return medium.sigma_xe[component];
    case Quantity::sigma_a_Sm149:
        return medium.sigma_sm[component];
    case Quantity::fission_yield:
        return medium.gamma[component];
    default:
        return 0.0;
    }
}

std::size_t components_of(Quantity quantity) {
    switch (quantity) {
    case Quantity::beta:
    case Quantity::lambda:
        return nts::delayed_group_count;
    case Quantity::discontinuity_factor:
        return nts::face_count * nts::energy_group_count;
    case Quantity::sigma_a_Xe135:
    case Quantity::sigma_a_Sm149:
        return energy_group_count;
    case Quantity::fission_yield:
        return 3;
    default:
        return 1;
    }
}

// The one composition of the medium: the boron axis [0, high/2, high] ppm, on which Σa2 is linear
// so that the interpolated tables are exact.
CompositionSet make_medium_set() {
    const std::vector<double> points{0.0, 0.5 * boron_high_ppm, boron_high_ppm};
    CompositionSet set;
    set.name = "medium";
    set.axes = {AxisPoints{.axis = StateAxis::boron, .points = points}};
    set.state_count = points.size();
    set.composition_names = {"medium"};
    set.valid.assign(set.state_count, 1);
    const std::vector<Quantity> quantities{
        Quantity::d1,
        Quantity::d2,
        Quantity::sigma_a1,
        Quantity::sigma_a2,
        Quantity::sigma_s12,
        Quantity::nu_sigma_f1,
        Quantity::nu_sigma_f2,
        Quantity::kappa_sigma_f1,
        Quantity::kappa_sigma_f2,
        Quantity::sigma_f1,
        Quantity::sigma_f2,
        Quantity::inv_v1,
        Quantity::inv_v2,
        Quantity::beta,
        Quantity::lambda,
        Quantity::discontinuity_factor,
        Quantity::sigma_a_Xe135,
        Quantity::sigma_a_Sm149,
        Quantity::fission_yield,
    };
    for (const Quantity quantity : quantities) {
        const std::size_t components = components_of(quantity);
        QuantityTable table;
        table.components = components;
        for (const double boron : points) {
            for (std::size_t c = 0; c < components; ++c) {
                table.value.push_back(value_of(quantity, boron, c));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

// The reflective core of one 4 cm node of the medium (volume 64 cm^3, as the reference script). One
// node, not several: at convergence every node of an infinite medium is exactly critical, where the
// two-node problem of the nodal kernels has a neutral tilt mode (TM §5.8), so the node fluxes of a
// multi-node infinite medium are not fixed by the data (measured 2026-12-18: a 2 x 2 x 2 core gave
// a reproducible 3 % tilt with NEM and the hybrid, k unchanged). The search is on when `search`,
// with the target and the start boron; the poison option and the density inputs as given.
Problem medium_problem(KernelChoice kernel, PoisonOption poison, double start_ppm, bool search,
                       double target) {
    nts::ReactorDescription reactor;
    reactor.width_x_cm = {4.0};
    reactor.width_y_cm = {4.0};
    reactor.width_z_cm = {4.0};
    reactor.composition_map.assign(node_count, 0);
    reactor.node_positions = {0};
    reactor.position_nodes = {0};
    for (auto& face : reactor.bounding_faces) {
        face = ::nts::test::boundary(nts::BoundaryKind::reflective);
    }

    Problem problem;
    problem.input.reactor = reactor;
    problem.input.solver_options = ::nts::test::verification_options();
    problem.input.solver_options.kernel = kernel;
    problem.input.operating_state.thermal_power_w = 1.0e6;
    problem.input.operating_state.node_states.assign(node_count,
                                                     NodeState{.doppler_temperature_k = 900.0,
                                                               .moderator_density_kg_m3 = 700.0,
                                                               .moderator_temperature_k = 580.0,
                                                               .boron_ppm = start_ppm});
    problem.input.critical_boron = CriticalBoronOptions{
        .search = search,
        .target_eigenvalue = target,
        .worth_estimate = search_worth_estimate,
        .step_limit_ppm = 500.0,
        .tolerance_ppm = search_tolerance_ppm,
    };
    problem.input.coupling_options.feedback = false;
    problem.input.xenon_samarium = poison;
    problem.library.composition_sets = {make_medium_set()};
    problem.library.decay_chains =
        DecayChains{.decay_constant = medium.decay, .source = "xenon_equilibrium_test"};
    problem.compositions = {BoundComposition{.set = 0, .composition = 0}};
    return problem;
}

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

// The fixed-state solve at `states` with the poison densities `poisons` (TM §18.1 consistency):
// feedback off, the cross sections evaluated at the states, the poison absorption of Eq. (10.9)
// unless `poisons` is empty (option none).
SteadyState fixed_state_with_poisons(const Problem& problem, const std::vector<NodeState>& states,
                                     const std::optional<PoisonDensities>& poisons,
                                     const Parallelism& parallelism) {
    Problem fixed = problem;
    fixed.input.critical_boron.search = false;
    fixed.input.coupling_options.feedback = false;
    fixed.input.operating_state.core_conditions.reset();
    fixed.input.operating_state.node_states = states;
    CrossSectionField xs = evaluate_cross_sections(fixed);
    if (poisons.has_value()) {
        apply_poison_absorption(xs.nodes, *poisons);
    }
    return solve_steady_state(fixed.input.reactor, xs.nodes, fixed.input.solver_options,
                              fixed.input.operating_state.thermal_power_w, parallelism);
}

// The problem with feedback 0 at stated node states: those of the coupled start (TM §18.2), which
// the case writer does not state, the core conditions dropped.
Problem stated_at_start(const Problem& problem) {
    Problem stated = problem;
    stated.input.operating_state.node_states =
        take_or_fail(couple::start_coupled_steady_state(problem, Parallelism(worker_threads)))
            .thermal_hydraulics.node_states;
    stated.input.operating_state.core_conditions.reset();
    stated.input.coupling_options.feedback = false;
    return stated;
}

// |actual − expected| ≤ relative · max(|actual|, |expected|), so two exact zeros agree.
void expect_relative(double actual, double expected, double relative, const std::string& where) {
    const double scale = std::max(std::abs(actual), std::abs(expected));
    EXPECT_LE(std::abs(actual - expected), relative * scale)
        << where << ": " << actual << " vs " << expected;
}

// Bit-for-bit equality of two doubles.
void expect_same_bits(double actual, double expected, const std::string& where) {
    EXPECT_EQ(std::bit_cast<std::uint64_t>(actual), std::bit_cast<std::uint64_t>(expected))
        << where << ": " << actual << " vs " << expected;
}

void expect_same_vector(const std::vector<double>& actual, const std::vector<double>& expected,
                        const std::string& where) {
    ASSERT_EQ(actual.size(), expected.size()) << where;
    for (std::size_t i = 0; i < actual.size(); ++i) {
        expect_same_bits(actual[i], expected[i], std::format("{} entry {}", where, i));
    }
}

// Bit-for-bit equality of the absorption cross sections of two solves, per node and group.
void expect_same_absorption(const std::vector<NodeCrossSections>& actual,
                            const std::vector<NodeCrossSections>& expected,
                            const std::string& where) {
    ASSERT_EQ(actual.size(), expected.size()) << where;
    for (std::size_t n = 0; n < actual.size(); ++n) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            expect_same_bits(actual[n].absorption_per_cm[g], expected[n].absorption_per_cm[g],
                             std::format("{} node {} group {} absorption", where, n, g));
        }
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

// Every member of the convergence state, the eigenvalue, the fields, the thermal-hydraulic state,
// the boron search, the poison densities and the absorption cross sections, bit for bit.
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
    EXPECT_EQ(ca.eigenvalue_bracket_proven, cb.eigenvalue_bracket_proven) << where;
    EXPECT_EQ(ca.m_matrix, cb.m_matrix) << where;
    EXPECT_EQ(ca.non_positive_flux_entries, cb.non_positive_flux_entries) << where;
    EXPECT_EQ(ca.boron_steps, cb.boron_steps) << where;
    EXPECT_EQ(ca.boron_step.converged, cb.boron_step.converged) << where;
    EXPECT_EQ(ca.fission_source_not_positive, cb.fission_source_not_positive) << where;
    EXPECT_EQ(ca.eigenvalue_not_positive, cb.eigenvalue_not_positive) << where;
    EXPECT_EQ(ca.boron_range_end_stop, cb.boron_range_end_stop) << where;
    EXPECT_EQ(ca.poison_updates, cb.poison_updates) << where;
    EXPECT_EQ(ca.poison_update.skipped_nodes, cb.poison_update.skipped_nodes) << where;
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
    expect_same_bits(ca.eigenvalue_lower_bound, cb.eigenvalue_lower_bound, where + " lower bound");
    expect_same_bits(ca.eigenvalue_upper_bound, cb.eigenvalue_upper_bound, where + " upper bound");
    expect_same_bits(ca.boron_step.boron_ppm, cb.boron_step.boron_ppm, where + " boron step ppm");
    expect_same_bits(ca.boron_step.boron_change_ppm, cb.boron_step.boron_change_ppm,
                     where + " boron change");
    expect_same_bits(ca.boron_step.eigenvalue_deviation, cb.boron_step.eigenvalue_deviation,
                     where + " boron deviation");
    expect_same_bits(ca.poison_update.xenon_density_change, cb.poison_update.xenon_density_change,
                     where + " xenon density change");
    expect_same_bits(a.steady.k_eff, b.steady.k_eff, where + " k_eff");
    expect_same_vector(a.steady.flux, b.steady.flux, where + " flux");
    expect_same_vector(a.steady.power_w, b.steady.power_w, where + " power");
    expect_same_thermal(a.thermal_hydraulics, b.thermal_hydraulics, where);
    expect_same_absorption(a.cross_sections.nodes, b.cross_sections.nodes, where + " absorption");
    ASSERT_EQ(a.boron_search.has_value(), b.boron_search.has_value()) << where;
    if (a.boron_search.has_value() && b.boron_search.has_value()) {
        expect_same_bits(a.boron_search->boron_ppm, b.boron_search->boron_ppm, where + " boron");
        EXPECT_EQ(a.boron_search->stopped_at_range_end, b.boron_search->stopped_at_range_end)
            << where;
    }
    ASSERT_EQ(a.poisons.has_value(), b.poisons.has_value()) << where;
    if (a.poisons.has_value() && b.poisons.has_value()) {
        expect_same_vector(a.poisons->iodine_per_cm3, b.poisons->iodine_per_cm3, where + " N_I");
        expect_same_vector(a.poisons->xenon_per_cm3, b.poisons->xenon_per_cm3, where + " N_Xe");
        expect_same_vector(a.poisons->promethium_per_cm3, b.poisons->promethium_per_cm3,
                           where + " N_Pm");
        expect_same_vector(a.poisons->samarium_per_cm3, b.poisons->samarium_per_cm3,
                           where + " N_Sm");
    }
}

// The four densities of every node against the reference row's values (for the uniform medium).
void expect_uniform_densities(const PoisonDensities& poisons,
                              const std::map<std::string, std::string>& row, double relative,
                              const std::string& where) {
    ASSERT_EQ(poisons.iodine_per_cm3.size(), node_count) << where;
    ASSERT_EQ(poisons.xenon_per_cm3.size(), node_count) << where;
    ASSERT_EQ(poisons.promethium_per_cm3.size(), node_count) << where;
    ASSERT_EQ(poisons.samarium_per_cm3.size(), node_count) << where;
    for (std::size_t n = 0; n < node_count; ++n) {
        const std::string node = std::format("{} node {}", where, n);
        expect_relative(poisons.iodine_per_cm3[n], std::stod(row.at("N_I")), relative,
                        node + " N_I");
        expect_relative(poisons.xenon_per_cm3[n], std::stod(row.at("N_Xe")), relative,
                        node + " N_Xe");
        expect_relative(poisons.promethium_per_cm3[n], std::stod(row.at("N_Pm")), relative,
                        node + " N_Pm");
        expect_relative(poisons.samarium_per_cm3[n], std::stod(row.at("N_Sm")), relative,
                        node + " N_Sm");
    }
}

// Splits one CSV line on commas; a trailing empty cell is kept.
std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> cells;
    std::size_t start = 0;
    while (true) {
        const std::size_t comma = line.find(',', start);
        if (comma == std::string::npos) {
            cells.push_back(line.substr(start));
            return cells;
        }
        cells.push_back(line.substr(start, comma - start));
        start = comma + 1;
    }
}

using Row = std::map<std::string, std::string>;

// The rows of xenon_equilibrium_reference.csv, keyed by the header.
std::vector<Row> reference_rows() {
    std::ifstream in(NTS_XENON_EQUILIBRIUM_REFERENCE);
    if (!in) {
        fail(std::format("cannot read {}", NTS_XENON_EQUILIBRIUM_REFERENCE));
    }
    std::string line;
    std::getline(in, line);
    const std::vector<std::string> header = split(line);
    std::vector<Row> rows;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> cells = split(line);
        if (cells.size() != header.size()) {
            fail("the reference row width differs from the header: " + line);
        }
        Row row;
        for (std::size_t i = 0; i < header.size(); ++i) {
            row[header[i]] = cells[i];
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

// The row of `table` and `kernel` (or the first row of `table` when `kernel` is empty).
const Row& find_row(const std::vector<Row>& rows, std::string_view table, std::string_view kernel) {
    for (const Row& row : rows) {
        if (row.at("table") == table && (kernel.empty() || row.at("kernel") == kernel)) {
            return row;
        }
    }
    fail(std::format("no reference row for {} {}", table, kernel));
}

KernelChoice kernel_of(const std::string& name) {
    if (name == "finite_difference") {
        return KernelChoice::finite_difference;
    }
    if (name == "nem") {
        return KernelChoice::nem;
    }
    if (name == "hybrid") {
        return KernelChoice::hybrid;
    }
    fail("unknown kernel " + name);
}

constexpr std::array<std::string_view, 3> kernels{"finite_difference", "nem", "hybrid"};

// Plan §5, closed form: Eq. (10.3) of one node, through equilibrium_poison_update.
TEST(XenonEquilibriumVerification, ClosedFormNodesMatchTheEquation) {
    const std::vector<Row> rows = reference_rows();
    std::size_t checked = 0;
    for (const Row& row : rows) {
        if (row.at("table") != "closed_form") {
            continue;
        }
        ++checked;
        const std::string where = row.at("case");
        NodeCrossSections node;
        node.fission_per_cm = std::array<double, energy_group_count>{
            std::stod(row.at("sigma_f1_per_cm")), std::stod(row.at("sigma_f2_per_cm"))};
        PoisonData poison;
        poison.xenon_absorption_cm2 = {std::stod(row.at("sigma_xe1_cm2")),
                                       std::stod(row.at("sigma_xe2_cm2"))};
        poison.samarium_absorption_cm2 = {std::stod(row.at("sigma_sm1_cm2")),
                                          std::stod(row.at("sigma_sm2_cm2"))};
        poison.fission_yield = medium.gamma;
        node.poison = poison;
        const std::vector<NodeCrossSections> nodes{node};
        const std::vector<double> flux{std::stod(row.at("flux1_per_cm2_s")),
                                       std::stod(row.at("flux2_per_cm2_s"))};
        const DecayChains chains{.decay_constant = medium.decay, .source = "closed_form"};

        PoisonDensities poisons = zero_poison_densities(1);
        poisons.iodine_per_cm3[0] = std::stod(row.at("prior_N_I"));
        poisons.xenon_per_cm3[0] = std::stod(row.at("prior_N_Xe"));
        poisons.promethium_per_cm3[0] = std::stod(row.at("prior_N_Pm"));
        poisons.samarium_per_cm3[0] = std::stod(row.at("prior_N_Sm"));
        const PoisonUpdateRecord record = equilibrium_poison_update(nodes, flux, chains, poisons);

        EXPECT_EQ(record.skipped_nodes, std::stoll(row.at("skipped_nodes"))) << where;
        expect_relative(poisons.iodine_per_cm3[0], std::stod(row.at("N_I")), closed_form_tolerance,
                        where + " N_I");
        expect_relative(poisons.xenon_per_cm3[0], std::stod(row.at("N_Xe")), closed_form_tolerance,
                        where + " N_Xe");
        expect_relative(poisons.promethium_per_cm3[0], std::stod(row.at("N_Pm")),
                        closed_form_tolerance, where + " N_Pm");
        expect_relative(poisons.samarium_per_cm3[0], std::stod(row.at("N_Sm")),
                        closed_form_tolerance, where + " N_Sm");
    }
    EXPECT_EQ(checked, 5U);
}

// Plan §5, infinite medium: the fixed-boron solve of the uniform reflective core gives the k of the
// closed form, and the fluxes and densities of Eq. (10.3), for each kernel but ANM.
TEST(XenonEquilibriumVerification, InfiniteMediumMatchesTheEquilibriumReference) {
    const std::vector<Row> rows = reference_rows();
    for (const std::string_view kernel : kernels) {
        const std::string name{kernel};
        SCOPED_TRACE(name);
        const Row& row = find_row(rows, "infinite", name);
        const Problem problem =
            medium_problem(kernel_of(name), PoisonOption::equilibrium, fixed_boron_ppm, false, 1.0);
        const StatedSteadyState stated =
            solve_stated_with_updates(problem, Parallelism(worker_threads));
        EXPECT_TRUE(stated.steady.convergence.converged);
        EXPECT_GT(stated.steady.convergence.poison_updates, 0);
        EXPECT_EQ(stated.steady.convergence.poison_update.skipped_nodes, 0);
        EXPECT_LE(std::abs(stated.steady.k_eff - std::stod(row.at("k_eff"))), infinite_k_tolerance);
        ASSERT_TRUE(stated.poisons.has_value());
        const double phi1 = std::stod(row.at("flux1_per_cm2_s"));
        const double phi2 = std::stod(row.at("flux2_per_cm2_s"));
        ASSERT_EQ(stated.steady.flux.size(), node_count * energy_group_count);
        for (std::size_t n = 0; n < node_count; ++n) {
            expect_relative(stated.steady.flux[(n * energy_group_count)], phi1,
                            infinite_density_tolerance, std::format("node {} phi1", n));
            expect_relative(stated.steady.flux[(n * energy_group_count) + 1], phi2,
                            infinite_density_tolerance, std::format("node {} phi2", n));
        }
        expect_uniform_densities(*stated.poisons, row, infinite_density_tolerance, name);
    }
}

// Plan §5, critical boron of the same medium: the search finds the boron of the closed form, and k
// is the target at the found boron, for each kernel but ANM.
TEST(XenonEquilibriumVerification, CriticalBoronOfTheEquilibriumMedium) {
    const std::vector<Row> rows = reference_rows();
    for (const std::string_view kernel : kernels) {
        const std::string name{kernel};
        SCOPED_TRACE(name);
        const Row& row = find_row(rows, "search", name);
        const Problem problem =
            medium_problem(kernel_of(name), PoisonOption::equilibrium, fixed_boron_ppm, true, 1.0);
        const StatedSteadyState stated =
            solve_stated_with_updates(problem, Parallelism(worker_threads));
        EXPECT_TRUE(stated.steady.convergence.converged);
        const double found = stated.node_states.front().boron_ppm;
        EXPECT_LE(std::abs(found - std::stod(row.at("boron_ppm"))), 1.0e-9) << name;
        EXPECT_LE(std::abs(stated.steady.k_eff - 1.0), infinite_k_tolerance) << name;
    }
}

// Plan §5, input densities, on the medium: with the densities held fixed the run (urus's path:
// Eq. (10.9) with the stated densities, then the fixed-state solve) gives the closed form of the
// uniform medium for each kernel but ANM.
TEST(XenonEquilibriumVerification, InputDensitiesAreHeldFixed) {
    const std::vector<Row> rows = reference_rows();
    for (const std::string_view kernel : kernels) {
        const std::string name{kernel};
        SCOPED_TRACE(name);
        const Row& row = find_row(rows, "input", name);
        Problem problem =
            medium_problem(kernel_of(name), PoisonOption::input, fixed_boron_ppm, false, 1.0);
        problem.input.operating_state.xenon_density_per_cm3.assign(
            node_count, std::stod(row.at("xe_input_per_cm3")));
        problem.input.operating_state.samarium_density_per_cm3.assign(
            node_count, std::stod(row.at("sm_input_per_cm3")));
        const PoisonDensities poisons = input_poison_densities(problem.input.operating_state);
        EXPECT_TRUE(poisons.iodine_per_cm3.empty());
        const SteadyState steady =
            fixed_state_with_poisons(problem, problem.input.operating_state.node_states, poisons,
                                     Parallelism(worker_threads));
        EXPECT_TRUE(steady.convergence.converged);
        EXPECT_LE(std::abs(steady.k_eff - std::stod(row.at("k_eff"))), infinite_k_tolerance);
        ASSERT_EQ(steady.flux.size(), node_count * energy_group_count);
        for (std::size_t n = 0; n < node_count; ++n) {
            expect_relative(steady.flux[(n * energy_group_count)],
                            std::stod(row.at("flux1_per_cm2_s")), input_flux_tolerance,
                            std::format("node {} phi1", n));
            expect_relative(steady.flux[(n * energy_group_count) + 1],
                            std::stod(row.at("flux2_per_cm2_s")), input_flux_tolerance,
                            std::format("node {} phi2", n));
        }
    }
}

// The verification core of the coupled suite, with xenon_samarium equilibrium. The fixture caches
// the case the writer produces, as coupled_steady_state_test.cpp does.
class XenonEquilibriumCore : public ::testing::Test {
public:
    static void SetUpTestSuite() {
        case_root = std::filesystem::temp_directory_path() /
                    std::format("nts_xenon_equilibrium_{}", ::getpid());
        std::filesystem::remove_all(case_root);
        std::filesystem::create_directories(case_root);
    }

    static void TearDownTestSuite() {
        loaded_cases.clear();
        std::filesystem::remove_all(case_root);
    }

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

// TM §10.2 at the solution: the poison densities are the fixed point of Eq. (10.3) at the
// solution's fluxes and cross sections, with no skipped node and no change of N_Xe.
void expect_equilibrium_fixed_point(const Problem& problem,
                                    const std::vector<NodeCrossSections>& nodes,
                                    const std::vector<double>& flux, const PoisonDensities& poisons,
                                    const std::string& where) {
    PoisonDensities recomputed = poisons;
    if (!problem.library.decay_chains) {
        FAIL() << where << ": the library has no decay chains";
    }
    const PoisonUpdateRecord record =
        equilibrium_poison_update(nodes, flux, *problem.library.decay_chains, recomputed);
    EXPECT_EQ(record.skipped_nodes, 0) << where;
    EXPECT_LE(record.xenon_density_change, 1.0e-8) << where;
    ASSERT_EQ(recomputed.iodine_per_cm3.size(), poisons.iodine_per_cm3.size()) << where;
    for (std::size_t n = 0; n < poisons.xenon_per_cm3.size(); ++n) {
        const std::string node = std::format("{} node {}", where, n);
        expect_relative(recomputed.iodine_per_cm3[n], poisons.iodine_per_cm3[n], 1.0e-8,
                        node + " N_I");
        expect_relative(recomputed.xenon_per_cm3[n], poisons.xenon_per_cm3[n], 1.0e-8,
                        node + " N_Xe");
        expect_relative(recomputed.promethium_per_cm3[n], poisons.promethium_per_cm3[n], 1.0e-8,
                        node + " N_Pm");
        expect_relative(recomputed.samarium_per_cm3[n], poisons.samarium_per_cm3[n], 1.0e-8,
                        node + " N_Sm");
    }
}

// Plan §5, input densities, on the verification core with feedback 0: the stated N_Xe and N_Sm
// (uniform) against a library whose Σ_ag holds σ^Xe_ag N_Xe + σ^Sm_ag N_Sm already, at every table
// point. The tables are multilinear, so both orders give the same absorption up to round-off.
TEST_F(XenonEquilibriumCore, InputDensitiesMatchAPrePoisonedLibrary) {
    constexpr double xenon_per_cm3 = 2.0e15;
    constexpr double samarium_per_cm3 = 1.5e16;
    Problem stated = stated_at_start(case_problem("verification_core", ""));
    Problem poisoned_library = stated;
    stated.input.xenon_samarium = PoisonOption::input;
    const std::size_t nodes = stated.input.reactor.node_count();
    stated.input.operating_state.xenon_density_per_cm3.assign(nodes, xenon_per_cm3);
    stated.input.operating_state.samarium_density_per_cm3.assign(nodes, samarium_per_cm3);

    std::size_t poisoned_sets = 0;
    for (CompositionSet& set : poisoned_library.library.composition_sets) {
        const QuantityTable* xenon = set.find(Quantity::sigma_a_Xe135);
        const QuantityTable* samarium = set.find(Quantity::sigma_a_Sm149);
        if (xenon == nullptr || samarium == nullptr) {
            continue;
        }
        ++poisoned_sets;
        const std::array<Quantity, 2> absorption{Quantity::sigma_a1, Quantity::sigma_a2};
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            std::optional<QuantityTable>& slot =
                set.quantities.at(static_cast<std::size_t>(absorption.at(g)));
            if (!slot) {
                FAIL() << "the poisoned set lacks an absorption table";
            }
            QuantityTable& table = *slot;
            ASSERT_EQ(table.components, 1U);
            for (std::size_t point = 0; point < table.value.size(); ++point) {
                table.value[point] +=
                    (xenon->value[(point * energy_group_count) + g] * xenon_per_cm3) +
                    (samarium->value[(point * energy_group_count) + g] * samarium_per_cm3);
            }
        }
    }
    ASSERT_GT(poisoned_sets, 0U);

    const SteadyState with_input = fixed_state_with_poisons(
        stated, stated.input.operating_state.node_states,
        input_poison_densities(stated.input.operating_state), Parallelism(worker_threads));
    const SteadyState with_library = fixed_state_with_poisons(
        poisoned_library, poisoned_library.input.operating_state.node_states, std::nullopt,
        Parallelism(worker_threads));
    EXPECT_TRUE(with_input.convergence.converged);
    EXPECT_TRUE(with_library.convergence.converged);
    EXPECT_LE(std::abs(with_input.k_eff - with_library.k_eff), consistency_k_tolerance);
    ASSERT_EQ(with_input.flux.size(), with_library.flux.size());
    for (std::size_t u = 0; u < with_input.flux.size(); ++u) {
        expect_relative(with_input.flux[u], with_library.flux[u], input_flux_tolerance,
                        std::format("flux unknown {}", u));
    }
}

// Plan §5, consistency with equilibrium poisons, feedback 0: the stated solve at its boron and
// densities is a fixed point of the fixed-state solve with Eq. (10.9) applied.
TEST_F(XenonEquilibriumCore, ConsistencyWithFeedbackOff) {
    const Problem problem =
        stated_at_start(case_problem("verification_core", "--xenon-samarium equilibrium"));
    const StatedSteadyState stated =
        solve_stated_with_updates(problem, Parallelism(worker_threads));
    EXPECT_TRUE(stated.steady.convergence.converged);
    if (!stated.poisons) {
        FAIL() << "the stated solve has no equilibrium poisons";
    }
    expect_equilibrium_fixed_point(problem, stated.cross_sections.nodes, stated.steady.flux,
                                   *stated.poisons, "feedback 0");
    const SteadyState fixed = fixed_state_with_poisons(problem, stated.node_states, stated.poisons,
                                                       Parallelism(worker_threads));
    EXPECT_TRUE(fixed.convergence.converged);
    EXPECT_LE(std::abs(stated.steady.k_eff - fixed.k_eff), consistency_k_tolerance);
    ASSERT_EQ(stated.steady.flux.size(), fixed.flux.size());
    for (std::size_t u = 0; u < fixed.flux.size(); ++u) {
        expect_relative(stated.steady.flux[u], fixed.flux[u], consistency_flux_tolerance,
                        std::format("feedback 0 flux unknown {}", u));
    }
}

// Plan §5, consistency with equilibrium poisons, feedback 1: the coupled solution is the fixed
// point of Eq. (10.3) and of the fixed-state solve with the coupled poisons at its node states.
TEST_F(XenonEquilibriumCore, ConsistencyWithFeedbackOn) {
    const Problem& problem = case_problem("verification_core", "--xenon-samarium equilibrium");
    const couple::CoupledSteadyState coupled = solve_coupled(problem, worker_threads);
    EXPECT_TRUE(coupled.steady.convergence.converged);
    if (!coupled.poisons) {
        FAIL() << "the coupled solve has no equilibrium poisons";
    }
    expect_equilibrium_fixed_point(problem, coupled.cross_sections.nodes, coupled.steady.flux,
                                   *coupled.poisons, "feedback 1");
    const SteadyState fixed =
        fixed_state_with_poisons(problem, coupled.thermal_hydraulics.node_states, coupled.poisons,
                                 Parallelism(worker_threads));
    EXPECT_TRUE(fixed.convergence.converged);
    EXPECT_LE(std::abs(coupled.steady.k_eff - fixed.k_eff), consistency_k_tolerance);
    ASSERT_EQ(coupled.steady.flux.size(), fixed.flux.size());
    for (std::size_t u = 0; u < fixed.flux.size(); ++u) {
        expect_relative(coupled.steady.flux[u], fixed.flux[u], consistency_flux_tolerance,
                        std::format("feedback 1 flux unknown {}", u));
    }
    // The same state as an input run: the equilibrium densities held fixed at every node reproduce
    // the coupled k and fluxes (TM §10.2, the input option of the poison densities).
    Problem held = problem;
    held.input.xenon_samarium = PoisonOption::input;
    held.input.operating_state.xenon_density_per_cm3 = coupled.poisons->xenon_per_cm3;
    held.input.operating_state.samarium_density_per_cm3 = coupled.poisons->samarium_per_cm3;
    const couple::CoupledSteadyState input_run = solve_coupled(held, worker_threads);
    EXPECT_TRUE(input_run.steady.convergence.converged);
    EXPECT_LE(std::abs(input_run.steady.k_eff - coupled.steady.k_eff), consistency_k_tolerance);
    ASSERT_EQ(input_run.steady.flux.size(), coupled.steady.flux.size());
    for (std::size_t u = 0; u < coupled.steady.flux.size(); ++u) {
        expect_relative(input_run.steady.flux[u], coupled.steady.flux[u],
                        consistency_flux_tolerance, std::format("input run flux unknown {}", u));
    }
}

// Plan §5, thread count: the coupled solve with equilibrium poisons gives the same result bit for
// bit at 1, 2, 4 and 8 threads (TM §18.6): every member of the convergence state, k, the fluxes,
// the power, the thermal-hydraulic state, the densities and the absorption cross sections.
TEST_F(XenonEquilibriumCore, ThreadCountDoesNotChangeTheResult) {
    const Problem& problem = case_problem("verification_core", "--xenon-samarium equilibrium");
    const couple::CoupledSteadyState reference = solve_coupled(problem, 1);
    for (const std::size_t threads : {2UZ, 4UZ, 8UZ}) {
        expect_identical(solve_coupled(problem, threads), reference,
                         std::format("threads {}", threads));
    }
}

// TM §6.3 range-end stop with equilibrium poisons (TM §10.2, output contract §5): the stop is
// provoked by a target eigenvalue above k at the lower end of the boron range. The poison update of
// the stopping point is recorded and not applied, so the returned densities are those whose
// absorption is in the returned cross sections: the poison-free data at the returned node states
// with Eq. (10.9) applied to the returned densities.
TEST(XenonEquilibriumVerification, RangeEndStopAbsorptionIsThatOfTheReturnedDensities) {
    const Problem problem = medium_problem(KernelChoice::nem, PoisonOption::equilibrium,
                                           fixed_boron_ppm, true, unreachable_target_eigenvalue);
    const StatedSteadyState stated =
        solve_stated_with_updates(problem, Parallelism(worker_threads));
    if (!stated.search) {
        FAIL() << "the stated solve has no boron search";
    }
    EXPECT_TRUE(stated.search->stopped_at_range_end);
    EXPECT_TRUE(stated.steady.convergence.boron_range_end_stop);
    EXPECT_GT(stated.steady.convergence.poison_updates, 0);
    if (!stated.poisons) {
        FAIL() << "the stated solve has no equilibrium poisons";
    }
    CrossSectionField expected = evaluate_cross_sections(problem, stated.node_states);
    apply_poison_absorption(expected.nodes, *stated.poisons);
    expect_same_absorption(stated.cross_sections.nodes, expected.nodes, "stated");
}

TEST_F(XenonEquilibriumCore, RangeEndStopAbsorptionIsThatOfTheReturnedDensities) {
    const Problem& problem = case_problem(
        "verification_core",
        std::format("--xenon-samarium equilibrium --critical-boron --target-eigenvalue {}",
                    unreachable_target_eigenvalue));
    const couple::CoupledSteadyState coupled = solve_coupled(problem, worker_threads);
    if (!coupled.boron_search) {
        FAIL() << "the coupled solve has no boron search";
    }
    EXPECT_TRUE(coupled.boron_search->stopped_at_range_end);
    EXPECT_TRUE(coupled.steady.convergence.boron_range_end_stop);
    EXPECT_GT(coupled.steady.convergence.poison_updates, 0);
    if (!coupled.poisons) {
        FAIL() << "the coupled solve has no equilibrium poisons";
    }
    CrossSectionField expected =
        evaluate_cross_sections(problem, coupled.thermal_hydraulics.node_states);
    apply_poison_absorption(expected.nodes, *coupled.poisons);
    expect_same_absorption(coupled.cross_sections.nodes, expected.nodes, "coupled");
}

} // namespace
} // namespace nts::verification
