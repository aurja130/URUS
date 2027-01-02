// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Transients built in memory for the verification tests: compositions whose thermal absorption is
// linear in the boron, a problem on them at the verification tolerances, and its run.

#include "nts/common/parallel.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::verification {

using kinetics::Transient;
using Groups = std::array<double, delayed_group_count>;

inline constexpr double thermal_power_w = 1.0e6;
inline constexpr double start_boron_ppm = 1000.0;
inline constexpr double boron_high_ppm = 2000.0;
inline constexpr double step_tolerance = 1.0e-12; // milestone 3 plan §2.1, verification

// One composition: its data, with Σ_a2 linear in the boron. The defaults are the constants of
// tools/references/infinite_medium_kinetics.py, with D (which it does not use).
struct Medium {
    double d1 = 1.4;
    double d2 = 0.4;
    double sigma_a1 = 0.0095;
    double sigma_s12 = 0.0170;
    double sigma_a2_at_zero = 0.0800;
    double sigma_a2_slope = 1.0e-5;
    double nu_sigma_f1 = 0.0070;
    double nu_sigma_f2 = 0.1100;
    double kappa_sigma_f1 = 9.0e-14;
    double kappa_sigma_f2 = 1.5e-12;
    double inverse_velocity1 = 5.5e-8;
    double inverse_velocity2 = 2.4e-6;
    Groups fraction{2.3e-4, 1.22e-3, 1.19e-3, 2.78e-3, 1.25e-3, 5.2e-4, 0.0, 0.0};
    Groups decay{0.01336, 0.03259, 0.1211, 0.3062, 0.8630, 2.899, 0.0, 0.0};
};

inline double value_of(Quantity quantity, const Medium& m, double boron, std::size_t component) {
    switch (quantity) {
    case Quantity::d1:
        return m.d1;
    case Quantity::d2:
        return m.d2;
    case Quantity::sigma_a1:
        return m.sigma_a1;
    case Quantity::sigma_a2:
        return m.sigma_a2_at_zero + (m.sigma_a2_slope * boron);
    case Quantity::sigma_s12:
        return m.sigma_s12;
    case Quantity::nu_sigma_f1:
        return m.nu_sigma_f1;
    case Quantity::nu_sigma_f2:
        return m.nu_sigma_f2;
    case Quantity::kappa_sigma_f1:
        return m.kappa_sigma_f1;
    case Quantity::kappa_sigma_f2:
        return m.kappa_sigma_f2;
    case Quantity::inv_v1:
        return m.inverse_velocity1;
    case Quantity::inv_v2:
        return m.inverse_velocity2;
    case Quantity::beta:
        return m.fraction[component];
    case Quantity::lambda:
        return m.decay[component];
    default:
        return 0.0;
    }
}

// A composition set of one composition on the boron axis [0, high], in which Σ_a2 is linear, so
// that the tables are exact.
inline CompositionSet make_set(const std::string& name, const Medium& medium) {
    const std::vector<double> points{0.0, boron_high_ppm};
    CompositionSet set;
    set.name = name;
    set.axes = {AxisPoints{.axis = StateAxis::boron, .points = points}};
    set.state_count = points.size();
    set.composition_names = {name};
    set.valid.assign(set.state_count, 1);
    for (const Quantity quantity :
         {Quantity::d1, Quantity::d2, Quantity::sigma_a1, Quantity::sigma_a2, Quantity::sigma_s12,
          Quantity::nu_sigma_f1, Quantity::nu_sigma_f2, Quantity::kappa_sigma_f1,
          Quantity::kappa_sigma_f2, Quantity::inv_v1, Quantity::inv_v2, Quantity::beta,
          Quantity::lambda}) {
        const bool delayed = quantity == Quantity::beta || quantity == Quantity::lambda;
        QuantityTable table;
        table.components = delayed ? delayed_group_count : 1;
        for (const double boron : points) {
            for (std::size_t c = 0; c < table.components; ++c) {
                table.value.push_back(value_of(quantity, medium, boron, c));
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

inline Problem make_problem(ReactorDescription reactor, const std::vector<Medium>& media) {
    Problem problem;
    problem.input.operating_state.thermal_power_w = thermal_power_w;
    problem.input.operating_state.node_states.assign(reactor.node_count(),
                                                     NodeState{.doppler_temperature_k = 900.0,
                                                               .moderator_density_kg_m3 = 700.0,
                                                               .moderator_temperature_k = 580.0,
                                                               .boron_ppm = start_boron_ppm});
    problem.input.reactor = std::move(reactor);
    problem.input.solver_options = test::verification_options();
    for (std::size_t c = 0; c < media.size(); ++c) {
        problem.library.composition_sets.push_back(make_set(std::to_string(c), media[c]));
        problem.compositions.push_back(BoundComposition{.set = c, .composition = 0});
        problem.delayed_fraction_ratio.push_back(1.0);
    }
    TransientOptions options;
    options.step_residual_tolerance = step_tolerance;
    options.nodal_update_tolerance = 1.0e-10; // milestone 3 plan §2.1, verification
    options.nodal_update_limit = 500;         // each update takes off 20 to 40 % in a small core
    problem.input.transient = options;
    return problem;
}

inline std::array<BoundaryCondition, face_count> all_faces(BoundaryKind kind) {
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(test::boundary(kind));
    return faces;
}

inline TransientOptions& options_of(Problem& problem) {
    if (!problem.input.transient) {
        throw std::logic_error("the problem has no transient");
    }
    return *problem.input.transient;
}

inline Transient run(const Problem& problem,
                     const Parallelism& parallelism = Parallelism::serial()) {
    const std::vector<NodeState>& states = problem.input.operating_state.node_states;
    const SteadyState steady =
        problem.input.solver_options.cusping_correction
            ? couple::solve_stated_with_updates(problem, parallelism).steady
            : solve_steady_state(problem.input.reactor,
                                 evaluate_cross_sections(problem, states).nodes,
                                 problem.input.solver_options, thermal_power_w, parallelism);
    if (!steady.convergence.converged) {
        throw std::runtime_error("the steady state did not converge");
    }
    return kinetics::solve_transient(problem, steady, states, std::nullopt, parallelism);
}

// Two fuels and a reflector on a non-uniform 3 x 2 x 4 mesh with an excluded corner column and one
// rod bank, whose rodded composition is the first fuel with more absorption.
inline Problem small_core(double fraction_scale = 1.0) {
    const Medium first;
    Medium second;
    second.sigma_a2_at_zero = 0.075;
    second.fraction = {2.0e-4, 1.1e-3, 1.0e-3, 2.5e-3, 1.1e-3, 4.0e-4, 0.0, 0.0};
    Medium reflector;
    reflector.sigma_a1 = 0.002;
    reflector.sigma_s12 = 0.03;
    reflector.sigma_a2_at_zero = 0.02;
    reflector.nu_sigma_f1 = reflector.nu_sigma_f2 = 0.0;
    reflector.kappa_sigma_f1 = reflector.kappa_sigma_f2 = 0.0;
    reflector.fraction = {};
    reflector.decay = {};
    Medium rodded;
    rodded.sigma_a1 = 0.0115;
    rodded.sigma_a2_at_zero = 0.105;
    ReactorDescription reactor = test::make_reactor(
        {20.0, 15.0, 20.0}, {20.0, 18.0}, {20.0, 25.0, 25.0, 20.0}, all_faces(BoundaryKind::vacuum),
        test::boundary(BoundaryKind::vacuum), {5, 11, 17, 23});
    for (std::size_t position = 0; position < reactor.position_count(); ++position) {
        std::int64_t& composition = reactor.composition_map[position];
        if (composition >= 0) {
            const std::size_t i = position % 3;
            composition = i == 2 ? 2 : static_cast<std::int64_t>(i);
        }
    }
    std::vector<Medium> media{first, second, reflector, rodded};
    for (Medium& medium : media) {
        for (double& fraction : medium.fraction) {
            fraction *= fraction_scale;
        }
    }
    Problem problem = make_problem(std::move(reactor), media);
    RodBank bank;
    bank.name = "A";
    bank.assembly_positions = {{0, 0}};
    bank.step_length_cm = 1.0;
    bank.tip_elevation_at_step_zero_cm = 0.0;
    bank.maximum_step = 90.0;
    bank.zone_length_cm = {90.0};
    bank.rodded_composition = {{3, -1, -1, -1}};
    bank.flux_weighting_factor = {{1.0, 1.0}};
    problem.input.rod_banks = {bank};
    problem.input.control_signals.rod_bank_position = {45.0};
    return problem;
}

// A withdrawal of the bank with a boron jump during it.
inline Problem moving_core(double fraction_scale = 1.0) {
    Problem problem = small_core(fraction_scale);
    options_of(problem).step_end_time_s = {0.5, 2.0};
    options_of(problem).step_size_s = {0.05, 0.25};
    problem.input.control_signals.schedules = KnobSchedules{
        .rod_banks = {KnobTable{.time_s = {0.0, 1.0}, .value = {45.0, 55.0}}},
        .boron_change_ppm = KnobTable{.time_s = {0.0, 0.7, 0.7}, .value = {0.0, 0.0, 60.0}},
        .power_fraction = std::nullopt,
        .pumps = {}};
    return problem;
}

} // namespace nts::verification
