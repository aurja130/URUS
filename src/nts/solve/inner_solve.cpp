// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/inner_solve.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/solve/bilu3d.hpp"

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace nts {
namespace {

// Calls body(i) for every unknown i in [0, count), in vector_block_size blocks.
template <class Body>
void for_each_entry(const Parallelism& parallelism, Eigen::Index count, Body&& body) {
    for_each_range(parallelism, static_cast<std::size_t>(count), vector_block_size,
                   [&body](BlockRange range) {
                       for (std::size_t i = range.begin; i < range.end; ++i) {
                           body(static_cast<Eigen::Index>(i));
                       }
                   });
}

[[nodiscard]] double dot(const Eigen::VectorXd& x, const Eigen::VectorXd& y,
                         const Parallelism& parallelism) {
    return parallel_dot(x, y, parallelism);
}

// ‖b − A x‖₂ with the same arithmetic as the residual the solver starts from.
[[nodiscard]] double residual_norm(const SparseMatrix& a, const Eigen::VectorXd& b,
                                   const Eigen::VectorXd& x, const Parallelism& parallelism) {
    Eigen::VectorXd ax(a.rows());
    parallel_multiply(a, x, ax, parallelism);
    Eigen::VectorXd r(a.rows());
    for_each_entry(parallelism, a.rows(), [&](Eigen::Index i) { r(i) = b(i) - ax(i); });
    return std::sqrt(dot(r, r, parallelism));
}

} // namespace

void parallel_multiply(const SparseMatrix& a, const Eigen::VectorXd& x, Eigen::VectorXd& y,
                       const Parallelism& parallelism) {
    NTS_ASSERT(a.isCompressed(), "the matrix must be compressed");
    NTS_ASSERT(x.size() == a.cols(), "x must have one entry per column");
    NTS_ASSERT(&x != &y, "x and y must be distinct vectors");
    y.resize(a.rows());
    const auto* outer = a.outerIndexPtr();
    const auto* inner = a.innerIndexPtr();
    const double* values = a.valuePtr();
    const double* in = x.data();
    double* out = y.data();
    // Row-wise sums in stored order: each row is one thread's private accumulation.
    for_each_range(parallelism, static_cast<std::size_t>(a.rows()), vector_block_size,
                   [=](BlockRange range) {
                       for (std::size_t row = range.begin; row < range.end; ++row) {
                           double sum = 0.0;
                           for (auto k = outer[row]; k < outer[row + 1]; ++k) {
                               sum += values[k] * in[inner[k]];
                           }
                           out[row] = sum;
                       }
                   });
}

double parallel_dot(const Eigen::VectorXd& x, const Eigen::VectorXd& y,
                    const Parallelism& parallelism) {
    NTS_ASSERT(x.size() == y.size(), "dot product operands must have equal sizes");
    const double* xd = x.data();
    const double* yd = y.data();
    return deterministic_sum(parallelism, static_cast<std::size_t>(x.size()), vector_block_size,
                             [xd, yd](std::size_t i) { return xd[i] * yd[i]; });
}

// BiCGSTAB preconditioned by BILU3D (PARCS §3.2.1): the
// preconditioner is built once per call from `a`; every product, dot and vector update is
// elementwise or folded in block order, so the iterates are bit-for-bit thread invariant.
InnerSolveResult solve_inner(const CmfdLayout& layout, const SparseMatrix& a,
                             const Eigen::VectorXd& b, Eigen::VectorXd& x, double reduction,
                             std::int64_t iteration_limit, const Parallelism& parallelism) {
    NTS_ASSERT(a.rows() == a.cols(), "the inner matrix must be square");
    NTS_ASSERT(!layout.row_begin.empty() &&
                   a.rows() == static_cast<Eigen::Index>(2 * layout.row_begin.back()),
               "the matrix must have two unknowns per node of the layout");
    NTS_ASSERT(b.size() == a.rows() && x.size() == a.rows(), "b and x must match the matrix");
    NTS_ASSERT(reduction > 0.0 && reduction < 1.0, "the reduction must lie in (0, 1)");
    NTS_ASSERT(iteration_limit >= 1, "the iteration limit must be at least one");

    const Eigen::Index n = a.rows();
    InnerSolveResult result;
    result.initial_residual = residual_norm(a, b, x, parallelism);
    if (result.initial_residual == 0.0) {
        return result;
    }
    if ((b.array() == 0.0).all()) {
        // b = 0 with x ≠ 0 leaves the residual ‖x‖ ≠ 0 for A non-singular: the solution is 0.
        // Tested entry by entry: b · b underflows to 0 for a tiny non-zero b.
        x.setZero();
        result.final_residual = 0.0;
        return result;
    }

    // r₀ = b − A x₀ (the residual of x), r̂₀ = r₀, ρ₀ = α = ω₀ = 1, v₀ = p₀ = 0 (PARCS §3.2.1).
    Eigen::VectorXd r(n);
    Eigen::VectorXd ax(n);
    parallel_multiply(a, x, ax, parallelism);
    for_each_entry(parallelism, n, [&](Eigen::Index i) { r(i) = b(i) - ax(i); });
    const Eigen::VectorXd r_hat = r;
    Eigen::VectorXd p = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd v = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd y(n);
    Eigen::VectorXd s(n);
    Eigen::VectorXd z(n);
    Eigen::VectorXd t(n);
    const Bilu3d preconditioner(layout, a, parallelism);

    // Stop once the residual norm is at or below reduction × the initial residual (TM §4.5).
    const double target = reduction * result.initial_residual;
    double rho_prev = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    std::int64_t completed = 0;
    while (completed < iteration_limit) {
        const std::int64_t iteration = completed + 1;
        const double rho = dot(r_hat, r, parallelism);
        if (rho == 0.0 || omega == 0.0) {
            result.breakdown = true;
            break;
        }
        const double beta = (rho / rho_prev) * (alpha / omega);
        // p_i = r_{i−1} + β (p_{i−1} − ω v_{i−1}).
        for_each_entry(parallelism, n,
                       [&](Eigen::Index i) { p(i) = r(i) + (beta * (p(i) - (omega * v(i)))); });
        // y = P^{-1} p, v = A y.
        preconditioner.solve(p, y);
        parallel_multiply(a, y, v, parallelism);
        const double r_hat_v = dot(r_hat, v, parallelism);
        if (r_hat_v == 0.0) {
            result.breakdown = true;
            break;
        }
        alpha = rho / r_hat_v;
        // s = r − α v.
        for_each_entry(parallelism, n, [&](Eigen::Index i) { s(i) = r(i) - (alpha * v(i)); });
        if (dot(s, s, parallelism) == 0.0) {
            // s = 0 exactly: x + α y is the solution, no second half step.
            for_each_entry(parallelism, n, [&](Eigen::Index i) { x(i) += alpha * y(i); });
            completed = iteration;
            break;
        }
        // z = P^{-1} s, t = A z, ω = (t, s)/(t, t).
        preconditioner.solve(s, z);
        parallel_multiply(a, z, t, parallelism);
        const double t_t = dot(t, t, parallelism);
        if (t_t == 0.0) {
            result.breakdown = true;
            break;
        }
        omega = dot(t, s, parallelism) / t_t;
        // x_i = x_{i−1} + α y + ω z; r_i = s − ω t.
        for_each_entry(parallelism, n, [&](Eigen::Index i) {
            x(i) = (x(i) + (alpha * y(i))) + (omega * z(i));
            r(i) = s(i) - (omega * t(i));
        });
        completed = iteration;
        rho_prev = rho;
        if (std::sqrt(dot(r, r, parallelism)) <= target) {
            break;
        }
    }

    result.iterations = completed;
    result.final_residual = residual_norm(a, b, x, parallelism);
    return result;
}

} // namespace nts
