// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/inner_solve.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// Deterministic uniform values (splitmix64).
class ValueStream {
public:
    explicit ValueStream(std::uint64_t seed) : state_(seed) {}

    // Uniform in [lo, hi).
    [[nodiscard]] double uniform(double lo, double hi) {
        state_ += 0x9E3779B97F4A7C15ULL;
        std::uint64_t z = state_;
        z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
        z ^= z >> 31U;
        const double unit = static_cast<double>(z >> 11U) * 0x1.0p-53;
        return lo + ((hi - lo) * unit);
    }

private:
    std::uint64_t state_;
};

[[nodiscard]] Eigen::VectorXd random_vector(std::size_t n, ValueStream& rng) {
    Eigen::VectorXd v(static_cast<Eigen::Index>(n));
    for (double& i : v) {
        i = rng.uniform(-1.0, 1.0);
    }
    return v;
}

[[nodiscard]] std::array<BoundaryCondition, face_count> vacuum_faces() {
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(boundary(BoundaryKind::vacuum));
    return faces;
}

// Two-group node data with values in the range of a light-water fuel.
[[nodiscard]] NodeCrossSections random_node(ValueStream& rng) {
    const double d1 = rng.uniform(1.2, 1.5);
    const double d2 = rng.uniform(0.3, 0.5);
    const double a1 = rng.uniform(0.008, 0.012);
    const double a2 = rng.uniform(0.06, 0.10);
    const double s12 = rng.uniform(0.012, 0.02);
    const double f1 = rng.uniform(0.004, 0.008);
    const double f2 = rng.uniform(0.08, 0.14);
    return make_cross_sections(d1, d2, a1, a2, s12, f1, f2);
}

// A vacuum box of nx × ny × nz nodes, 10 cm each, and its CMFD operator M − F / k_s (TM §4.4)
// with k_s = 1.04, on the CMFD pattern of its layout.
struct Problem {
    CmfdLayout layout;
    SparseMatrix a;
};

[[nodiscard]] Problem make_problem(std::size_t nx, std::size_t ny, std::size_t nz,
                                   ValueStream& rng) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(10.0 * static_cast<double>(nx), nx),
                     uniform_widths(10.0 * static_cast<double>(ny), ny),
                     uniform_widths(10.0 * static_cast<double>(nz), nz), vacuum_faces());
    std::vector<NodeCrossSections> xs;
    xs.reserve(reactor.node_count());
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        xs.push_back(random_node(rng));
    }
    const Parallelism serial = Parallelism::serial();
    const CmfdSystem system =
        assemble_cmfd_system(reactor, make_cmfd_coupling(reactor, xs), xs, serial);
    SparseMatrix a = system.migration - ((1.0 / 1.04) * system.production);
    a.makeCompressed();
    return Problem{.layout = system.layout, .a = std::move(a)};
}

// ‖b − A x‖₂ with the same kernels and reduction order as solve_inner.
[[nodiscard]] double residual_norm(const SparseMatrix& a, const Eigen::VectorXd& b,
                                   const Eigen::VectorXd& x) {
    const Parallelism serial = Parallelism::serial();
    Eigen::VectorXd ax;
    parallel_multiply(a, x, ax, serial);
    const Eigen::VectorXd r = b - ax;
    return std::sqrt(parallel_dot(r, r, serial));
}

void expect_same_bits(double a, double b) {
    EXPECT_EQ(std::bit_cast<std::uint64_t>(a), std::bit_cast<std::uint64_t>(b));
}

void expect_bitwise_equal(const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
    ASSERT_EQ(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i) {
        expect_same_bits(a(i), b(i));
    }
}

} // namespace

TEST(InnerSolve, ReducesResidualToTheRequestedFraction) {
    ValueStream rng(0xA11CE001ULL);
    const Problem problem = make_problem(5, 5, 6, rng);
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd b = random_vector(n, rng);
    Eigen::VectorXd x = random_vector(n, rng);
    const Eigen::VectorXd x0 = x;

    const InnerSolveResult result =
        solve_inner(problem.layout, problem.a, b, x, 1.0e-3, 1000, Parallelism::serial());
    EXPECT_DOUBLE_EQ(result.initial_residual, residual_norm(problem.a, b, x0));
    EXPECT_DOUBLE_EQ(result.final_residual, residual_norm(problem.a, b, x));
    EXPECT_LE(result.final_residual, 1.01 * 1.0e-3 * result.initial_residual);
    EXPECT_GE(result.iterations, 1);
    EXPECT_LT(result.iterations, 1000);
}

TEST(InnerSolve, TighterReductionNeedsMoreIterations) {
    ValueStream rng(0xA11CE002ULL);
    const Problem problem = make_problem(5, 5, 6, rng);
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd b = random_vector(n, rng);
    const Eigen::VectorXd x0 = random_vector(n, rng);

    Eigen::VectorXd x_loose = x0;
    const InnerSolveResult loose =
        solve_inner(problem.layout, problem.a, b, x_loose, 1.0e-3, 1000, Parallelism::serial());
    Eigen::VectorXd x_tight = x0;
    const InnerSolveResult tight =
        solve_inner(problem.layout, problem.a, b, x_tight, 1.0e-9, 1000, Parallelism::serial());
    EXPECT_LE(tight.final_residual, 1.01 * 1.0e-9 * tight.initial_residual);
    EXPECT_GT(tight.iterations, loose.iterations);
}

TEST(InnerSolve, StopsAtTheIterationLimit) {
    ValueStream rng(0xA11CE003ULL);
    const Problem problem = make_problem(5, 5, 6, rng);
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd b = random_vector(n, rng);
    Eigen::VectorXd x = random_vector(n, rng);

    const InnerSolveResult result =
        solve_inner(problem.layout, problem.a, b, x, 1.0e-12, 2, Parallelism::serial());
    EXPECT_EQ(result.iterations, 2);
    EXPECT_GT(result.final_residual, 1.0e-12 * result.initial_residual);
}

TEST(InnerSolve, WithZeroStartingResidualReturnsAtOnce) {
    ValueStream rng(0xA11CE004ULL);
    const Problem problem = make_problem(5, 5, 6, rng);
    const Parallelism serial = Parallelism::serial();
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd x_star = random_vector(n, rng);
    Eigen::VectorXd b;
    parallel_multiply(problem.a, x_star, b, serial);
    Eigen::VectorXd x = x_star;

    const InnerSolveResult result = solve_inner(problem.layout, problem.a, b, x, 0.01, 10, serial);
    EXPECT_EQ(result.iterations, 0);
    EXPECT_EQ(result.initial_residual, 0.0);
    EXPECT_EQ(result.final_residual, 0.0);
    EXPECT_EQ(x, x_star);
}

TEST(InnerSolve, WithZeroRightHandSideGivesZero) {
    ValueStream rng(0xA11CE005ULL);
    const Problem problem = make_problem(5, 5, 6, rng);
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd b = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(n));
    Eigen::VectorXd x = random_vector(n, rng);

    const InnerSolveResult result =
        solve_inner(problem.layout, problem.a, b, x, 0.01, 10, Parallelism::serial());
    EXPECT_EQ(result.iterations, 0);
    EXPECT_EQ(result.final_residual, 0.0);
    EXPECT_EQ(x, Eigen::VectorXd::Zero(static_cast<Eigen::Index>(n)));
}

// parallel_multiply is y = A x (TM §4.5 matrix-vector product) with row sums in block order:
// it matches Eigen's product and is bit-identical for every thread count (2304 unknowns, three
// vector blocks).
TEST(InnerSolve, ParallelMultiplyMatchesTheProductForEveryThreadCount) {
    ValueStream rng(0xA11CE006ULL);
    const Problem problem = make_problem(12, 12, 8, rng);
    const Eigen::VectorXd x = random_vector(static_cast<std::size_t>(problem.a.cols()), rng);

    Eigen::VectorXd reference;
    parallel_multiply(problem.a, x, reference, Parallelism::serial());
    const Eigen::VectorXd want = problem.a * x;
    EXPECT_LE((reference - want).norm(), 1.0e-13 * want.norm());
    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        Eigen::VectorXd y;
        parallel_multiply(problem.a, x, y, Parallelism(threads));
        expect_bitwise_equal(reference, y);
    }
}

// parallel_dot is Σ x_i y_i folded in block order (DeterministicReduction): it matches the
// Eigen dot product and is bit-identical for every thread count (2500 entries, three blocks).
TEST(InnerSolve, ParallelDotMatchesTheSumForEveryThreadCount) {
    ValueStream rng(0xA11CE007ULL);
    const Eigen::VectorXd x = random_vector(2500, rng);
    const Eigen::VectorXd y = random_vector(2500, rng);

    const double reference = parallel_dot(x, y, Parallelism::serial());
    EXPECT_LE(std::abs(reference - x.dot(y)), 1.0e-13 * x.norm() * y.norm());
    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        expect_same_bits(reference, parallel_dot(x, y, Parallelism(threads)));
    }
}

// A diagonal system with powers-of-two blocks: the first BiCGSTAB step is exact (P = A, all
// products are exact in binary), so s = b − A y vanishes and the solve ends after one iteration
// with x = x* exactly (TM §4.5, the s = 0 exit).
TEST(InnerSolve, DiagonalPowerOfTwoSystemIsSolvedInOneStep) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(30.0, 3), {10.0}, {10.0}, vacuum_faces());
    const CmfdLayout layout = make_cmfd_layout(reactor);
    const std::array<std::array<double, 2>, 3> diagonal = {{{2.0, 4.0}, {4.0, 2.0}, {2.0, 4.0}}};
    std::vector<Eigen::Triplet<double>> triplets;
    for (std::size_t node = 0; node < diagonal.size(); ++node) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            const auto i = static_cast<int>((2 * node) + g);
            triplets.emplace_back(i, i, diagonal[node][g]);
        }
    }
    SparseMatrix a(6, 6);
    a.setFromTriplets(triplets.begin(), triplets.end());
    a.makeCompressed();

    const Parallelism serial = Parallelism::serial();
    const Eigen::VectorXd x_star =
        (Eigen::VectorXd(6) << 1.0, -2.0, 3.0, 4.0, -5.0, 6.0).finished();
    Eigen::VectorXd b;
    parallel_multiply(a, x_star, b, serial);
    Eigen::VectorXd x = Eigen::VectorXd::Zero(6);

    const InnerSolveResult result = solve_inner(layout, a, b, x, 1.0e-6, 10, serial);
    EXPECT_EQ(result.iterations, 1);
    EXPECT_EQ(result.final_residual, 0.0);
    EXPECT_FALSE(result.breakdown);
    EXPECT_EQ(x, x_star);
}

// solve_inner is bit-identical for every thread count (WorkBlocks, DeterministicReduction,
// ThreadInvariance): 2304 unknowns in three vector blocks and eight planes for the BILU3D solve.
TEST(InnerSolve, SolveIsBitwiseIdenticalAcrossThreadCounts) {
    ValueStream rng(0xA11CE008ULL);
    const Problem problem = make_problem(12, 12, 8, rng);
    const auto n = static_cast<std::size_t>(problem.a.rows());
    const Eigen::VectorXd b = random_vector(n, rng);
    const Eigen::VectorXd x0 = random_vector(n, rng);

    Eigen::VectorXd reference = x0;
    const InnerSolveResult want =
        solve_inner(problem.layout, problem.a, b, reference, 1.0e-3, 500, Parallelism::serial());
    EXPECT_GE(want.iterations, 1);
    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        Eigen::VectorXd x = x0;
        const InnerSolveResult got =
            solve_inner(problem.layout, problem.a, b, x, 1.0e-3, 500, Parallelism(threads));
        expect_bitwise_equal(reference, x);
        EXPECT_EQ(got.iterations, want.iterations);
        EXPECT_EQ(got.breakdown, want.breakdown);
        expect_same_bits(got.initial_residual, want.initial_residual);
        expect_same_bits(got.final_residual, want.final_residual);
    }
}

} // namespace nts::test
