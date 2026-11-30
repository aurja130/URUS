// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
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

// A 12 × 12 × 10 core of 10 cm nodes with the four corner columns excluded: 1400 nodes, 2800
// unknowns, 22 node blocks. Fuel fills the central 6 × 6 columns; the rest is reflector.
struct Core {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

[[nodiscard]] Core make_core() {
    constexpr std::size_t n = 12;
    constexpr std::size_t nz = 10;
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
    Core core{.reactor = make_reactor(uniform_widths(10.0 * n, n), uniform_widths(10.0 * n, n),
                                      uniform_widths(10.0 * nz, nz), faces,
                                      boundary(BoundaryKind::vacuum), excluded),
              .xs = {}};
    core.xs.reserve(core.reactor.node_count());
    for (std::size_t node = 0; node < core.reactor.node_count(); ++node) {
        const auto position = static_cast<std::size_t>(core.reactor.node_positions[node]);
        const std::size_t x = position % n;
        const std::size_t y = (position / n) % n;
        const bool fuel = x >= 3 && x <= 8 && y >= 3 && y <= 8;
        core.xs.push_back(fuel ? example_fuel() : example_reflector());
    }
    return core;
}

} // namespace

// The steady state is bit-for-bit the same for every thread count (TM §6, PostM1.6-x1): the
// eigenvalue, the flux, the node powers and volumes, and every convergence counter and change.
// 1400 nodes span 22 node blocks, so every parallel loop runs with several blocks per thread.
TEST(ThreadInvariance, SteadyStateIsBitIdenticalForEveryThreadCount) {
    const Core core = make_core();
    ASSERT_EQ(core.reactor.node_count(), 1400U);
    SolverOptions options = verification_options();
    options.kernel = KernelChoice::anm;

    const SteadyState reference =
        solve_steady_state(core.reactor, core.xs, options, 3.0e6, Parallelism::serial());
    ASSERT_TRUE(reference.convergence.converged);
    ASSERT_GT(reference.flux.size(), 2048U);

    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        const SteadyState state =
            solve_steady_state(core.reactor, core.xs, options, 3.0e6, Parallelism(threads));
        EXPECT_EQ(bits_of(state.k_eff), bits_of(reference.k_eff)) << "threads " << threads;
        expect_same_bits(state.flux, reference.flux, threads);
        expect_same_bits(state.power_w, reference.power_w, threads);
        expect_same_bits(state.volume_cm3, reference.volume_cm3, threads);

        const ConvergenceState& got = state.convergence;
        const ConvergenceState& want = reference.convergence;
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
    }
}

} // namespace nts::test
