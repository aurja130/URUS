// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification of the nodal kernels in time (TM §11.6, §11.7; milestone 3 plan §5, spatial kinetics
// and conditional nodal update): the slab of tools/references/slab_kinetics.py, whose constants
// this file repeats. The thermal absorption of one half falls, which the boron does here through a
// composition of its own.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "transient_fixture.hpp"

namespace nts::verification {
namespace {

constexpr double region_cm = 100.0;
constexpr double ramp_ppm = -100.0;
constexpr double ramp_s = 0.5;
constexpr double end_s = 2.0;
constexpr int steps = 160;

struct ReferenceRow {
    double time_s = 0.0;
    double power_ratio = 0.0;
    double region2_share = 0.0;
};

std::vector<ReferenceRow> reference() {
    std::ifstream file(NTS_SLAB_KINETICS_REFERENCE);
    std::string line;
    std::getline(file, line); // the header: time_s,power_ratio,region2_share
    std::vector<ReferenceRow> rows;
    while (std::getline(file, line)) {
        std::istringstream stream(line);
        ReferenceRow row;
        char comma = ',';
        stream >> row.time_s >> comma >> row.power_ratio >> comma >> row.region2_share;
        rows.push_back(row);
    }
    if (rows.size() != 4) {
        throw std::runtime_error("the slab reference does not have its four rows");
    }
    return rows;
}

// The fuel of region 1 of the LMW benchmark; Σ_a2 changes by `slope` per ppm from start_boron_ppm.
Medium slab_fuel(double slope) {
    Medium fuel;
    fuel.d1 = 1.423913;
    fuel.d2 = 0.356306;
    fuel.sigma_a1 = 0.01040206;
    fuel.sigma_s12 = 0.0175555;
    fuel.sigma_a2_at_zero = 0.08766217 - (slope * start_boron_ppm);
    fuel.sigma_a2_slope = slope;
    fuel.nu_sigma_f1 = 0.006477691;
    fuel.nu_sigma_f2 = 0.1127328;
    fuel.kappa_sigma_f1 = 1.0e-11 * fuel.nu_sigma_f1; // the power follows νΣ_f
    fuel.kappa_sigma_f2 = 1.0e-11 * fuel.nu_sigma_f2;
    fuel.inverse_velocity1 = 1.0 / 1.25e7;
    fuel.inverse_velocity2 = 1.0 / 2.5e5;
    fuel.fraction = {0.000247, 0.0013845, 0.001222, 0.0026455, 0.000832, 0.000169, 0.0, 0.0};
    fuel.decay = {0.0127, 0.0317, 0.115, 0.311, 1.40, 3.87, 0.0, 0.0};
    return fuel;
}

Problem slab(KernelChoice kernel, std::size_t nodes_per_region, double threshold) {
    std::array<BoundaryCondition, face_count> faces = all_faces(BoundaryKind::reflective);
    faces[static_cast<std::size_t>(Face::z_minus)] = test::boundary(BoundaryKind::zero_flux);
    faces[static_cast<std::size_t>(Face::z_plus)] = test::boundary(BoundaryKind::zero_flux);
    ReactorDescription reactor = test::make_reactor(
        {20.0}, {20.0}, test::uniform_widths(2.0 * region_cm, 2 * nodes_per_region), faces);
    for (std::size_t k = nodes_per_region; k < 2 * nodes_per_region; ++k) {
        reactor.composition_map[k] = 1;
    }
    Problem problem = make_problem(std::move(reactor), {slab_fuel(0.0), slab_fuel(6.0e-6)});
    problem.input.solver_options.kernel = kernel;
    TransientOptions& options = options_of(problem);
    options.step_end_time_s = {end_s};
    options.step_size_s = {end_s / steps};
    options.nodal_update_threshold = threshold;
    for (const ReferenceRow& row : reference()) {
        options.field_time_s.push_back(row.time_s);
    }
    problem.input.control_signals.schedules.boron_change_ppm =
        KnobTable{.time_s = {0.0, ramp_s}, .value = {0.0, ramp_ppm}};
    return problem;
}

struct SlabErrors {
    double power = 0.0; // the largest over the times, relative
    double share = 0.0;
    double final_power = 0.0;
};

SlabErrors errors(KernelChoice kernel, std::size_t nodes_per_region) {
    const Transient transient = run(slab(kernel, nodes_per_region, 0.0));
    if (!transient.converged || transient.fields.size() != reference().size()) {
        throw std::runtime_error("the slab transient did not converge");
    }
    SlabErrors result;
    for (std::size_t n = 0; n < transient.fields.size(); ++n) {
        const ReferenceRow row = reference()[n];
        const std::vector<double>& power = transient.fields[n].power_w;
        const double total = std::accumulate(power.begin(), power.end(), 0.0);
        const double second = std::accumulate(
            power.begin() + static_cast<std::ptrdiff_t>(nodes_per_region), power.end(), 0.0);
        result.final_power = std::abs((total / thermal_power_w / row.power_ratio) - 1.0);
        result.power = std::max(result.power, result.final_power);
        result.share = std::max(result.share, std::abs((second / total / row.region2_share) - 1.0));
    }
    return result;
}

} // namespace

TEST(NodalKinetics, SlabMatchesTheFineMeshReference) {
    for (const KernelChoice kernel : {KernelChoice::nem, KernelChoice::anm, KernelChoice::hybrid}) {
        SCOPED_TRACE(kernel_choice_name(kernel));
        const SlabErrors wide = errors(kernel, 5);
        const SlabErrors narrow = errors(kernel, 10);
        EXPECT_LE(wide.power, 3.0e-3);
        EXPECT_LE(wide.share, 1.0e-4);
        EXPECT_LE(narrow.power, 5.0e-4);
        EXPECT_LE(narrow.share, 2.0e-5);
        EXPECT_LE(4.0 * narrow.final_power, wide.final_power);
        std::cout << std::format("{}: 20 cm {:.2e} {:.2e}, 10 cm {:.2e} {:.2e}\n",
                                 kernel_choice_name(kernel), wide.power, wide.share, narrow.power,
                                 narrow.share);
    }
}

TEST(NodalKinetics, ConditionalUpdatesKeepThePower) {
    const auto updates = [](const Transient& transient) {
        std::int64_t count = 0;
        for (const kinetics::TransientLevel& level : transient.history) {
            count += level.nodal_updates;
        }
        return count;
    };
    const Transient every = run(slab(KernelChoice::nem, 5, 0.0));
    const Transient some =
        run(slab(KernelChoice::nem, 5, TransientOptions{}.nodal_update_threshold));
    ASSERT_TRUE(every.converged && some.converged);
    for (std::size_t n = 1; n < every.history.size(); ++n) {
        EXPECT_GT(every.history[n].nodal_updates, 0) << n;
    }
    EXPECT_GT(updates(some), 0);
    EXPECT_LT(4 * updates(some), updates(every));
    ASSERT_EQ(some.history.size(), every.history.size());
    double largest = 0.0;
    for (std::size_t n = 0; n < some.history.size(); ++n) {
        largest =
            std::max(largest, std::abs((some.history[n].power_w / every.history[n].power_w) - 1.0));
        if (some.history[n].time_s > ramp_s) { // nothing changes any more
            EXPECT_EQ(some.history[n].nodal_updates, 0) << n;
        }
    }
    EXPECT_LE(largest, 1.0e-3);
}

// TM §5.8, §18.6: the fuel lies on opposite sides of the kernel switch threshold for the two
// kernels, and the steady state keeps it on NEM. Updates in every step of a null transient must
// keep it there too: the change to ANM would move the power.
TEST(NodalKinetics, NullTransientKeepsTheKernelsOfTheSteadyState) {
    Problem problem = slab(KernelChoice::hybrid, 5, 0.0);
    problem.input.control_signals.schedules.boron_change_ppm.reset();
    options_of(problem).step_size_s = {end_s / 10};
    options_of(problem).field_time_s.clear();
    const CrossSectionField field =
        evaluate_cross_sections(problem, problem.input.operating_state.node_states);
    const auto distance = [&](KernelChoice kernel) {
        SolverOptions options = problem.input.solver_options;
        options.kernel = kernel;
        const SteadyState steady = solve_steady_state(problem.input.reactor, field.nodes, options,
                                                      thermal_power_w, Parallelism::serial());
        return std::abs(1.0 - (k_infinity(field.nodes[0]) / steady.k_eff));
    };
    const double on_anm = distance(KernelChoice::anm);
    const double on_nem = distance(KernelChoice::nem);
    ASSERT_LT(on_anm, on_nem);
    problem.input.solver_options.kernel_switch_threshold = 0.5 * (on_anm + on_nem);

    const Transient transient = run(problem);
    ASSERT_TRUE(transient.converged);
    ASSERT_EQ(transient.history.size(), 11U);
    for (std::size_t n = 1; n < transient.history.size(); ++n) {
        EXPECT_GT(transient.history[n].nodal_updates, 0) << n;
        EXPECT_NEAR(transient.history[n].power_w / thermal_power_w, 1.0, 1.0e-9) << n;
    }
}

} // namespace nts::verification
