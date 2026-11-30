// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// Bit pattern of a double: equal patterns are equal values, including the sign of zero.
[[nodiscard]] std::uint64_t bits_of(double value) {
    return std::bit_cast<std::uint64_t>(value);
}

void expect_same_bits(const std::vector<double>& got, const std::vector<double>& want,
                      std::size_t threads) {
    ASSERT_EQ(got.size(), want.size());
    for (std::size_t i = 0; i < want.size(); ++i) {
        EXPECT_EQ(bits_of(got[i]), bits_of(want[i])) << "entry " << i << " threads " << threads;
    }
}

// The adjoint solve (TM Eq. (9.1)): k, flux and every convergence field, bit for bit.
void expect_same_adjoint(const AdjointSolution& got, const AdjointSolution& want,
                         std::size_t threads) {
    EXPECT_EQ(bits_of(got.k_eff), bits_of(want.k_eff)) << "threads " << threads;
    expect_same_bits(got.flux, want.flux, threads);
    EXPECT_EQ(got.convergence.converged, want.convergence.converged) << "threads " << threads;
    EXPECT_EQ(got.convergence.outer_iterations, want.convergence.outer_iterations)
        << "threads " << threads;
    EXPECT_EQ(got.convergence.inner_iterations, want.convergence.inner_iterations)
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.convergence.eigenvalue_change),
              bits_of(want.convergence.eigenvalue_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.convergence.fission_source_l2_change),
              bits_of(want.convergence.fission_source_l2_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.convergence.fission_source_linf_change),
              bits_of(want.convergence.fission_source_linf_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.convergence.residual), bits_of(want.convergence.residual))
        << "threads " << threads;
}

// Every convergence field of a solve, bit for bit: the TM §4.7 bracket, proof flags and checks
// included.
void expect_same_convergence(const ConvergenceState& got, const ConvergenceState& want,
                             std::size_t threads) {
    EXPECT_EQ(got.converged, want.converged) << "threads " << threads;
    EXPECT_EQ(got.outer_iterations, want.outer_iterations) << "threads " << threads;
    EXPECT_EQ(got.inner_iterations, want.inner_iterations) << "threads " << threads;
    EXPECT_EQ(got.nodal_updates, want.nodal_updates) << "threads " << threads;
    EXPECT_EQ(got.skipped_face_updates, want.skipped_face_updates) << "threads " << threads;
    EXPECT_EQ(got.dominance_loss_faces, want.dominance_loss_faces) << "threads " << threads;
    EXPECT_EQ(bits_of(got.eigenvalue_change), bits_of(want.eigenvalue_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.fission_source_l2_change), bits_of(want.fission_source_l2_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.fission_source_linf_change), bits_of(want.fission_source_linf_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.residual), bits_of(want.residual)) << "threads " << threads;
    EXPECT_EQ(bits_of(got.coupling_correction_change), bits_of(want.coupling_correction_change))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.eigenvalue_lower_bound), bits_of(want.eigenvalue_lower_bound))
        << "threads " << threads;
    EXPECT_EQ(bits_of(got.eigenvalue_upper_bound), bits_of(want.eigenvalue_upper_bound))
        << "threads " << threads;
    EXPECT_EQ(got.eigenvalue_bracket_proven, want.eigenvalue_bracket_proven)
        << "threads " << threads;
    EXPECT_EQ(got.m_matrix, want.m_matrix) << "threads " << threads;
    EXPECT_EQ(got.non_positive_flux_entries, want.non_positive_flux_entries)
        << "threads " << threads;
    EXPECT_EQ(got.fission_source_not_positive, want.fission_source_not_positive)
        << "threads " << threads;
}

// A 10 × 10 × 11 core with the four corner columns excluded: 1056 nodes, 2112 unknowns, 17 node
// blocks. Widths of 8, 10 and 12 cm alternate along each axis. Faces: x- reflective, y- albedo
// {0.3, 0.6}, z- reflective, the rest vacuum; the exterior of the excluded columns is albedo
// {0.0, 0.5}, so one group takes the mirror image and the other the ghost. Fuel fills the central
// 6 × 6 columns; the rest is reflector.
struct Core {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

[[nodiscard]] Core make_core() {
    constexpr std::size_t n = 10;
    constexpr std::size_t nz = 11;
    std::vector<std::size_t> excluded;
    for (std::size_t z = 0; z < nz; ++z) {
        for (const std::size_t y : {std::size_t{0}, n - 1}) {
            for (const std::size_t x : {std::size_t{0}, n - 1}) {
                excluded.push_back((((z * n) + y) * n) + x);
            }
        }
    }
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(boundary(BoundaryKind::vacuum));
    faces[static_cast<std::size_t>(Face::x_minus)] = boundary(BoundaryKind::reflective);
    faces[static_cast<std::size_t>(Face::y_minus)] = boundary(BoundaryKind::albedo, {0.3, 0.6});
    faces[static_cast<std::size_t>(Face::z_minus)] = boundary(BoundaryKind::reflective);
    const std::vector<double> width_xy = {8.0, 10.0, 12.0, 8.0, 10.0, 12.0, 8.0, 10.0, 12.0, 8.0};
    const std::vector<double> width_z = {8.0, 10.0, 12.0, 8.0, 10.0, 12.0,
                                         8.0, 10.0, 12.0, 8.0, 10.0};
    Core core{.reactor = make_reactor(width_xy, width_xy, width_z, faces,
                                      boundary(BoundaryKind::albedo, {0.0, 0.5}), excluded),
              .xs = {}};
    core.xs.reserve(core.reactor.node_count());
    for (std::size_t node = 0; node < core.reactor.node_count(); ++node) {
        const auto position = static_cast<std::size_t>(core.reactor.node_positions[node]);
        const std::size_t x = position % n;
        const std::size_t y = (position / n) % n;
        const bool fuel = x >= 2 && x <= 7 && y >= 2 && y <= 7;
        core.xs.push_back(fuel ? example_fuel() : example_reflector());
    }
    return core;
}

// What the invariance test compares: the solve_steady_state pipeline (steady_state.cpp) run
// with the final coupling kept, so that every D̂ can be compared, and its power and volume.
struct Solution {
    double k_eff = 0.0;
    std::vector<double> flux;    // scaled as solve_steady_state scales it
    std::vector<double> power_w; // per node
    std::vector<double> volume_cm3;
    std::vector<double> d_hat; // the coupling corrections of the final coupling
    ConvergenceState convergence;
    std::optional<AdjointSolution> adjoint; // present when options.adjoint and converged
};

[[nodiscard]] Solution solve(const Core& core, const SolverOptions& options,
                             const Parallelism& parallelism) {
    constexpr double thermal_power_w = 3.0e6;
    CmfdCoupling coupling = make_cmfd_coupling(core.reactor, core.xs);
    const CmfdSystem system = assemble_cmfd_system(core.reactor, coupling, core.xs, parallelism);
    NodalUpdateHook hook;
    if (options.kernel != KernelChoice::finite_difference) {
        hook = [&core, &options, &coupling, &parallelism](std::span<const double> flux,
                                                          double k_eff) {
            NodalUpdate update;
            update.record = update_coupling_corrections(core.reactor, core.xs, options, flux, k_eff,
                                                        coupling, parallelism);
            update.system = assemble_cmfd_system(core.reactor, coupling, core.xs, parallelism);
            return update;
        };
    }
    EigenvalueSolution eigen = solve_eigenvalue(system, options, parallelism, hook);

    Solution result;
    result.k_eff = eigen.k_eff;
    result.convergence = eigen.convergence;
    result.flux = std::move(eigen.flux);
    result.d_hat = std::move(coupling.d_hat);

    // TM Eq. (3.10), as solve_steady_state computes it: P^m = V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2), summed
    // in block order, and the flux scaled so that Σ P^m = thermal_power_w.
    const std::size_t node_count = core.reactor.node_count();
    const std::size_t nx = core.reactor.nx();
    const std::size_t ny = core.reactor.ny();
    result.volume_cm3.resize(node_count);
    result.power_w.resize(node_count);
    for_each_range(parallelism, node_count, node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            const std::size_t position = core.reactor.node_positions[node];
            const std::size_t i = position % nx;
            const std::size_t j = (position / nx) % ny;
            const std::size_t k = position / (nx * ny);
            result.volume_cm3[node] = core.reactor.width_x_cm[i] * core.reactor.width_y_cm[j] *
                                      core.reactor.width_z_cm[k];
            const NodeCrossSections& xs = core.xs[node];
            const double fission_energy_per_volume =
                (xs.kappa_fission_j_per_cm[0] * result.flux[unknown_index(node, 0)]) +
                (xs.kappa_fission_j_per_cm[1] * result.flux[unknown_index(node, 1)]);
            result.power_w[node] = result.volume_cm3[node] * fission_energy_per_volume;
        }
    });
    const double total_w =
        deterministic_sum(parallelism, node_count, node_block_size,
                          [&result](std::size_t node) { return result.power_w[node]; });
    const double scale = thermal_power_w / total_w;
    for_each_range(parallelism, node_count, node_block_size, [&result, scale](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            result.power_w[node] *= scale;
        }
    });
    for_each_range(parallelism, result.flux.size(), vector_block_size,
                   [&result, scale](BlockRange range) {
                       for (std::size_t index = range.begin; index < range.end; ++index) {
                           result.flux[index] *= scale;
                       }
                   });
    if (options.adjoint && result.convergence.converged) {
        const CmfdSystem& final_system = eigen.final_system ? *eigen.final_system : system;
        result.adjoint =
            solve_adjoint(final_system, result.flux, result.volume_cm3, options, parallelism);
    }
    return result;
}

// One case of the invariance test: the kernel and the Wielandt shift rule (TM §4.7).
struct ThreadCase {
    KernelChoice kernel;
    WielandtShiftRule rule;
};

class ThreadInvariance : public testing::TestWithParam<ThreadCase> {};

[[nodiscard]] std::string case_name(const testing::TestParamInfo<ThreadCase>& info) {
    const std::string kernel =
        info.param.kernel == KernelChoice::hybrid ? "Hybrid" : "FiniteDifference";
    const std::string rule = info.param.rule == WielandtShiftRule::parcs ? "Parcs" : "Safeguarded";
    return kernel + rule;
}

} // namespace

// The steady state is bit-for-bit the same for every thread count (TM §6, PostM1.6-x1) for the
// finite-difference kernel and for the hybrid kernel, which selects ANM or NEM per node (TM
// Eq. (5.27)): the eigenvalue, the flux, the node powers and volumes, every coupling correction
// D̂ of the final coupling, and every convergence counter and change. 1056 nodes span 17 node
// blocks, so every parallel loop runs with several blocks per thread.
TEST_P(ThreadInvariance, SteadyStateIsBitIdenticalForEveryThreadCount) {
    const Core core = make_core();
    ASSERT_EQ(core.reactor.node_count(), 1056U);
    SolverOptions options = verification_options();
    options.kernel = GetParam().kernel;
    options.wielandt_shift_rule = GetParam().rule;
    options.adjoint = true;

    const Solution reference = solve(core, options, Parallelism::serial());
    ASSERT_TRUE(reference.convergence.converged);
    ASSERT_GT(reference.flux.size(), 2048U);

    // The test's pipeline is solve_steady_state's: the serial reference equals it bit for bit, so
    // the comparisons below are about the engine's own steady state.
    const SteadyState engine =
        solve_steady_state(core.reactor, core.xs, options, 3.0e6, Parallelism::serial());
    EXPECT_EQ(bits_of(engine.k_eff), bits_of(reference.k_eff));
    expect_same_bits(engine.flux, reference.flux, 1);
    expect_same_bits(engine.power_w, reference.power_w, 1);
    expect_same_bits(engine.volume_cm3, reference.volume_cm3, 1);
    EXPECT_EQ(engine.convergence.outer_iterations, reference.convergence.outer_iterations);
    EXPECT_EQ(engine.convergence.nodal_updates, reference.convergence.nodal_updates);
    if (!engine.adjoint || !reference.adjoint) {
        FAIL() << "no adjoint solution";
    }
    expect_same_adjoint(*engine.adjoint, *reference.adjoint, 1);

    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        const Solution state = solve(core, options, Parallelism(threads));
        EXPECT_EQ(bits_of(state.k_eff), bits_of(reference.k_eff)) << "threads " << threads;
        expect_same_bits(state.flux, reference.flux, threads);
        expect_same_bits(state.power_w, reference.power_w, threads);
        expect_same_bits(state.volume_cm3, reference.volume_cm3, threads);
        expect_same_bits(state.d_hat, reference.d_hat, threads);
        if (!state.adjoint) {
            FAIL() << "no adjoint solution at threads " << threads;
        }
        expect_same_adjoint(*state.adjoint, *reference.adjoint, threads);

        expect_same_convergence(state.convergence, reference.convergence, threads);
    }
}

INSTANTIATE_TEST_SUITE_P(
    Kernels, ThreadInvariance,
    testing::Values(ThreadCase{KernelChoice::finite_difference, WielandtShiftRule::safeguarded},
                    ThreadCase{KernelChoice::finite_difference, WielandtShiftRule::parcs},
                    ThreadCase{KernelChoice::hybrid, WielandtShiftRule::safeguarded},
                    ThreadCase{KernelChoice::hybrid, WielandtShiftRule::parcs}),
    case_name);

} // namespace nts::test
