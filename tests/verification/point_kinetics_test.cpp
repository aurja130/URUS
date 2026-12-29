// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification of the adjoint-weighted edits of a transient (TM §9.2, §9.3; milestone 3 plan
// §3 3.3, §5): the point-kinetics equations (9.5) with the reactivity and the parameters of every
// level give the amplitude of the core; the reactivity of a small change is that of the eigenvalue;
// the parts by cause add up.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/reactivity.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "transient_fixture.hpp"

namespace nts::verification {
namespace {

using kinetics::AdjointEdits;
using kinetics::TransientLevel;

// The moving core with the adjoint, without the exponential transform, whose rate differs from node
// to node and has no point form.
Problem edited_core(KernelChoice kernel, std::size_t nodes_per_assembly) {
    Problem problem = moving_core();
    problem.input.solver_options.kernel = kernel;
    problem.input.solver_options.adjoint = true;
    problem.input.reactor.nodes_per_assembly = nodes_per_assembly;
    options_of(problem).exponential_transform = false;
    options_of(problem).nodal_update_threshold = 0.0;
    return problem;
}

const AdjointEdits& edits_of(const TransientLevel& level) {
    if (!level.edits) {
        throw std::logic_error("the level has no edits");
    }
    return *level.edits;
}

// ∫ over the step of λ e^{-λ(t_n - t)} s(t) dt for a source through s2 at t_{n-1} - h2, s1 at
// t_{n-1} and s0 at t_n, or linear from s1 to s0 when h2 = 0, by Gauss-Legendre quadrature with
// five points on 40 parts: independent of the engine's closed forms.
double decayed_source(double lambda, double h, double h2, double s2, double s1, double s0) {
    constexpr std::array<double, 5> point{-0.9061798459386640, -0.5384693101056831, 0.0,
                                          0.5384693101056831, 0.9061798459386640};
    constexpr std::array<double, 5> weight{0.2369268850561891, 0.4786286704993665,
                                           0.5688888888888889, 0.4786286704993665,
                                           0.2369268850561891};
    constexpr int parts = 40;
    const double width = h / parts;
    double sum = 0.0;
    for (int part = 0; part < parts; ++part) {
        for (std::size_t p = 0; p < point.size(); ++p) {
            const double t = width * (part + (0.5 * (1.0 + point[p]))); // from t_{n-1}
            double source = s1 + ((s0 - s1) * t / h);
            if (h2 > 0.0) {
                source = (s2 * t * (t - h) / (h2 * (h2 + h))) -
                         (s1 * (t + h2) * (t - h) / (h2 * h)) +
                         (s0 * t * (t + h2) / (h * (h + h2)));
            }
            sum += 0.5 * width * weight[p] * lambda * std::exp(-lambda * (h - t)) * source;
        }
    }
    return sum;
}

// TM Eq. (9.5) by the theta method over the levels of `history`, with ρ, β_k and Λ of each; the
// largest relative deviation from the amplitude of the history.
double point_kinetics_error(const std::vector<TransientLevel>& history, const Groups& decay,
                            double longest_ratio) {
    double source = 1.0;        // F^{n-1}
    double source_before = 1.0; // F^{n-2}
    double step_before = 0.0;
    double balance = 0.0; // d(ΛF)/dt at t_{n-1}
    const AdjointEdits& start = edits_of(history.front());
    Groups emission{}; // λ_k C_k
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        emission[k] = start.point_kinetics.delayed_fraction[k];
    }
    double largest = 0.0;
    for (std::size_t n = 1; n < history.size(); ++n) {
        const AdjointEdits& before = edits_of(history[n - 1]);
        const AdjointEdits& now = edits_of(history[n]);
        const double h = history[n].step_s;
        const double theta = history[n].theta;
        // The engine's rule for the parabola (TM §11.3): not in the first step, after a jump, or
        // after a step that is so much shorter.
        const bool jumped = theta == 1.0;
        const double h2 =
            jumped || step_before == 0.0 || h > longest_ratio * (1.0 + 1.0e-9) * step_before
                ? 0.0
                : step_before;
        const auto fraction = [](const AdjointEdits& level, std::size_t k) {
            return level.point_kinetics.delayed_fraction[k];
        };
        // The delayed emission is linear in F^n: known + slope F^n.
        double known = 0.0;
        double slope = 0.0;
        double total = 0.0;
        const AdjointEdits& earlier = n > 1 ? edits_of(history[n - 2]) : before;
        std::array<std::array<double, 2>, delayed_group_count> parts{};
        for (std::size_t k = 0; k < delayed_group_count; ++k) {
            total += fraction(now, k);
            if (decay[k] == 0.0) {
                continue;
            }
            parts[k][0] = (std::exp(-decay[k] * h) * emission[k]) +
                          decayed_source(decay[k], h, h2, fraction(earlier, k) * source_before,
                                         fraction(before, k) * source, 0.0);
            parts[k][1] = decayed_source(decay[k], h, h2, 0.0, 0.0, fraction(now, k));
            known += parts[k][0];
            slope += parts[k][1];
        }
        // Λ^n F^n = Λ^{n-1} F^{n-1} + h (θ [(ρ^n - β^n) F^n + S_d^n] + (1 - θ) balance).
        const double old_neutrons = before.point_kinetics.generation_time_s * source;
        const double now_source =
            (old_neutrons + (h * ((theta * known) + ((1.0 - theta) * balance)))) /
            (now.point_kinetics.generation_time_s -
             (h * theta * (now.reactivity.total - total + slope)));
        for (std::size_t k = 0; k < delayed_group_count; ++k) {
            emission[k] = parts[k][0] + (parts[k][1] * now_source);
        }
        balance = ((now.reactivity.total - total) * now_source) + known + (slope * now_source);
        source_before = std::exchange(source, now_source);
        step_before = h;
        largest = std::max(largest, std::abs((source / now.amplitude) - 1.0));
    }
    return largest;
}

double largest_amplitude_change(const Transient& transient) {
    double largest = 0.0;
    for (const TransientLevel& level : transient.history) {
        largest = std::max(largest, std::abs(edits_of(level).amplitude - 1.0));
    }
    return largest;
}

} // namespace

TEST(PointKinetics, FollowsTheAmplitudeOfAMovingCore) {
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::nem,
                                      KernelChoice::anm, KernelChoice::hybrid}) {
        for (const std::size_t m : {1U, 2U}) {
            SCOPED_TRACE(std::format("{}, m = {}", kernel_choice_name(kernel), m));
            Problem problem = edited_core(kernel, m);
            const Transient transient = run(problem);
            ASSERT_TRUE(transient.converged);
            EXPECT_GT(largest_amplitude_change(transient), 0.02); // something happens
            const double error = point_kinetics_error(
                transient.history, Medium{}.decay, options_of(problem).transform_step_ratio_limit);
            EXPECT_LE(error, 1.0e-8);
            // (9.5) holds for any weight; ρ_NULL vanishes at every flux only for the adjoint.
            for (const TransientLevel& level : transient.history) {
                EXPECT_LE(std::abs(edits_of(level).reactivity.initial_operator), 1.0e-9);
            }
            std::cout << std::format("{}, m = {}: {:.1e} over {} steps\n",
                                     kernel_choice_name(kernel), m, error,
                                     transient.history.size() - 1);
        }
    }
}

TEST(PointKinetics, EditsChangeNothingInTheTransient) {
    Problem problem = edited_core(KernelChoice::hybrid, 2);
    const Transient with = run(problem);
    problem.input.solver_options.adjoint = false;
    const Transient without = run(problem);
    ASSERT_EQ(with.history.size(), without.history.size());
    for (std::size_t n = 0; n < with.history.size(); ++n) {
        EXPECT_EQ(with.history[n].power_w, without.history[n].power_w) << n;
        EXPECT_FALSE(without.history[n].edits.has_value());
    }
}

TEST(PointKinetics, ThreadCountChangesNoEdit) {
    const Problem problem = edited_core(KernelChoice::hybrid, 2);
    const Transient serial = run(problem);
    for (const std::size_t threads : {2U, 8U}) {
        const Transient parallel = run(problem, Parallelism(threads));
        ASSERT_EQ(parallel.history.size(), serial.history.size());
        for (std::size_t n = 0; n < serial.history.size(); ++n) {
            const AdjointEdits& a = edits_of(serial.history[n]);
            const AdjointEdits& b = edits_of(parallel.history[n]);
            EXPECT_EQ(a.reactivity.total, b.reactivity.total) << n;
            EXPECT_EQ(a.reactivity.rods, b.reactivity.rods) << n;
            EXPECT_EQ(a.reactivity.boron, b.reactivity.boron) << n;
            EXPECT_EQ(a.reactivity.coupling_corrections, b.reactivity.coupling_corrections) << n;
            EXPECT_EQ(a.reactivity.remainder, b.reactivity.remainder) << n;
            EXPECT_EQ(a.point_kinetics.delayed_fraction, b.point_kinetics.delayed_fraction) << n;
            EXPECT_EQ(a.amplitude, b.amplitude) << n;
            EXPECT_EQ(a.point_kinetics.generation_time_s, b.point_kinetics.generation_time_s) << n;
        }
    }
}

// (9.2) at the start's flux for a change of Σ_a2 of the first fuel, against 1 - k_0/k of the
// changed core: equal but for the second order of the change.
TEST(DynamicReactivity, OfASmallChangeIsThatOfTheEigenvalue) {
    const auto errors = [](double change) {
        Problem problem = small_core();
        problem.input.solver_options.adjoint = true;
        const std::vector<NodeState>& states = problem.input.operating_state.node_states;
        std::vector<NodeCrossSections> nodes = evaluate_cross_sections(problem, states).nodes;
        const auto solve = [&] {
            return solve_steady_state(problem.input.reactor, nodes, problem.input.solver_options,
                                      thermal_power_w, Parallelism::serial());
        };
        const SteadyState start = solve();
        if (!start.adjoint) {
            throw std::runtime_error("no adjoint");
        }
        for (std::size_t node = 0; node < nodes.size(); ++node) {
            const std::size_t position = problem.input.reactor.node_positions[node];
            if (problem.input.reactor.composition_map[position] == 0) {
                nodes[node].absorption_per_cm[1] += change;
                nodes[node].removal_per_cm[1] += change;
            }
        }
        const SteadyState changed = solve();
        const Eigen::VectorXd flux = Eigen::Map<const Eigen::VectorXd>(
            start.flux.data(), static_cast<Eigen::Index>(start.flux.size()));
        const Eigen::VectorXd weight =
            kinetics::adjoint_weight(start.adjoint->flux, start.volume_cm3);
        const double inverse_k = 1.0 / start.k_eff;
        const CmfdSystem system = assemble_cmfd_system(
            problem.input.reactor, make_cmfd_coupling(problem.input.reactor, nodes), nodes,
            Parallelism::serial());
        const double source = kinetics::point_kinetics_parameters(weight, nodes, inverse_k, flux,
                                                                  Parallelism::serial())
                                  .weighted_fission_source;
        const double dynamic = kinetics::weighted_net_production(weight, system, inverse_k, flux,
                                                                 Parallelism::serial()) /
                               source;
        const double fixed = 1.0 - (start.k_eff / changed.k_eff);
        return std::array{fixed, std::abs((dynamic / fixed) - 1.0)};
    };
    const std::array ten = errors(2.0e-5);
    const std::array one = errors(2.0e-6);
    std::cout << std::format("{:.2f} pcm: {:.1e}; {:.2f} pcm: {:.1e}\n", 1.0e5 * ten[0], ten[1],
                             1.0e5 * one[0], one[1]);
    EXPECT_NEAR(-1.0e5 * ten[0], 10.0, 5.0);
    EXPECT_LE(ten[1], 1.0e-3);
    EXPECT_LE(5.0 * one[1], ten[1]);
}

// The edits of a flux that an unstable transient has left: a negative one keeps the ratios of the
// positive one, and none at all has no edits.
TEST(PointKinetics, EditsSurviveAFluxThatIsNotPositive) {
    const Problem problem = small_core();
    const std::vector<NodeCrossSections> nodes =
        evaluate_cross_sections(problem, problem.input.operating_state.node_states).nodes;
    const CmfdSystem system = assemble_cmfd_system(problem.input.reactor,
                                                   make_cmfd_coupling(problem.input.reactor, nodes),
                                                   nodes, Parallelism::serial());
    const auto size = static_cast<Eigen::Index>(2 * nodes.size());
    const Eigen::VectorXd weight = Eigen::VectorXd::Ones(size);
    const auto edits = [&](double level) {
        const Eigen::VectorXd flux = Eigen::VectorXd::Constant(size, level);
        const kinetics::PointKineticsParameters parameters =
            kinetics::point_kinetics_parameters(weight, nodes, 1.0, flux, Parallelism::serial());
        const kinetics::Reactivity part = kinetics::reactivity(
            weight, kinetics::ReactivityOperators{.current = &system, .initial = &system}, 1.0,
            flux, parameters.weighted_fission_source, Parallelism::serial());
        return std::pair{parameters.generation_time_s, part.total};
    };
    EXPECT_EQ(edits(-1.0), edits(1.0));
    EXPECT_TRUE(std::isnan(edits(0.0).first));
    EXPECT_TRUE(std::isnan(edits(0.0).second));
}

// (9.3): one cause alone, with the coupling corrections beside it, leaves no remainder; the parts
// that do not move are exactly 0; two causes together leave their cross term.
TEST(DynamicReactivity, PartsAddUpToTheTotal) {
    for (const KernelChoice kernel : {KernelChoice::finite_difference, KernelChoice::hybrid}) {
        SCOPED_TRACE(kernel_choice_name(kernel));
        // The rodded composition answers to boron by a slope of its own, or the causes would not
        // interact.
        Problem both = edited_core(kernel, 2);
        std::optional<QuantityTable>& rodded =
            both.library.composition_sets[3]
                .quantities[static_cast<std::size_t>(Quantity::sigma_a2)];
        ASSERT_TRUE(rodded.has_value());
        rodded->value.back() -= 5.0e-3;
        // Both causes add reactivity, so that the total is a measure of the cross term.
        both.input.control_signals.schedules.boron_change_ppm =
            KnobTable{.time_s = {0.0, 0.7, 0.7}, .value = {0.0, 0.0, -20.0}};
        Problem rods = both;
        rods.input.control_signals.schedules.boron_change_ppm.reset();
        Problem boron = both;
        boron.input.control_signals.schedules.rod_banks.front().reset();
        const auto last = [](const Problem& problem) {
            return edits_of(run(problem).history.back()).reactivity;
        };
        for (const TransientLevel& level : run(rods).history) {
            const kinetics::Reactivity& part = edits_of(level).reactivity;
            EXPECT_EQ(part.boron, 0.0);
            EXPECT_LE(std::abs(part.remainder), 1.0e-12);
        }
        for (const TransientLevel& level : run(boron).history) {
            const kinetics::Reactivity& part = edits_of(level).reactivity;
            EXPECT_EQ(part.rods, 0.0);
            EXPECT_LE(std::abs(part.remainder), 1.0e-12);
        }
        const kinetics::Reactivity end = last(both);
        EXPECT_GT(last(rods).rods, 1.0e-4);
        EXPECT_GT(last(boron).boron, 1.0e-4);
        EXPECT_GT(end.rods, 0.0);
        EXPECT_GT(end.boron, 0.0);
        EXPECT_GT(std::abs(end.remainder), 1.0e-9);
        EXPECT_LE(std::abs(end.remainder), 0.01 * std::abs(end.total));
        EXPECT_EQ(end.coupling_corrections == 0.0, kernel == KernelChoice::finite_difference);
        std::cout << std::format("{}: total {:+.3e} rods {:+.3e} boron {:+.3e} corrections {:+.3e} "
                                 "initial {:+.1e} remainder {:+.1e}\n",
                                 kernel_choice_name(kernel), end.total, end.rods, end.boron,
                                 end.coupling_corrections, end.initial_operator, end.remainder);
    }
}

} // namespace nts::verification
