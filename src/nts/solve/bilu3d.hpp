// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The BILU3D preconditioner of the CMFD system (PARCS §3.2.3–3.2.6): a symmetric Gauss–Seidel
// sweep over the planes of blockwise incomplete factors of the planes, each factored row by row
// with an approximate block inverse, down to 2 × 2 node blocks. It is the preconditioner of the
// inner BiCGSTAB of TM §4.5 (inner_solve.hpp).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <vector>

namespace nts {

class Bilu3d {
public:
    // Factorises the planes of `a`, the CMFD matrix on `layout`. The planes factor in parallel,
    // one work block per plane, each writing only its own nodes; the factors do not depend on the
    // thread count. The object keeps a reference to `layout`, which must outlive it (a temporary
    // layout is rejected at compile time). Preconditions (asserted): `a` is square with
    // 2 · node count rows and compressed; every stored entry is a node's own 2 × 2 block or a
    // same-group entry to one of the node's neighbours in `layout`.
    Bilu3d(const CmfdLayout& layout, const SparseMatrix& a, const Parallelism& parallelism);
    Bilu3d(const CmfdLayout&& layout, const SparseMatrix& a,
           const Parallelism& parallelism) = delete;

    // z = P^{-1} r, the preconditioned solve of PARCS Eqs. (3.28)–(3.33). Serial; uses no state
    // of the object beyond its factors, so concurrent calls on one object are safe.
    // Precondition (asserted): r.size() == 2 · node count.
    void solve(const Eigen::VectorXd& r, Eigen::VectorXd& z) const;

private:
    // The factors of one node. Within its row Δ_j (PARCS Eq. 3.19, block tridiagonal in x):
    // `h` = Δ(n, n−1) and `f` = Δ(n, n+1), and `diagonal` is Δ(n, n) during factorisation and
    // Γ_n after it (Eq. 3.20), with `gamma_inv` = Γ_n^{-1}. `omega_d`, `omega_xm` and `omega_xp`
    // are the blocks E(n, n), E(n, n−1) and E(n, n+1) of Δ_j^{-1} that Ω keeps (Eqs. 3.24–3.25);
    // the next row of the plane uses them in Eq. (3.19).
    struct NodeFactor {
        Eigen::Matrix2d diagonal = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d gamma_inv = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d h = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d f = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d omega_d = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d omega_xm = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d omega_xp = Eigen::Matrix2d::Zero();
    };

    void factor_plane(std::size_t plane);
    void subtract_previous_row(std::size_t row);
    void subtract_product(std::size_t m, std::size_t m_other, const Eigen::Matrix2d& omega);
    void factor_row(std::size_t begin, std::size_t end);

    // Δ_j^{-1} v on the nodes [begin, end) of one row, in place: forward Eq. (3.32), whose
    // right-hand side is s̃ of Eq. (3.33); then back substitution of the (I + Γ^{-1}F) factor of Eq.
    // (3.20).
    void solve_row(std::size_t begin, std::size_t end, Eigen::VectorXd& v) const;
    // P_k^{-1} v on plane `plane`, in place: forward Eq. (3.30) with ŝ of Eq. (3.31), then back
    // substitution of the (I + Δ^{-1}U) factor of Eq. (3.26); `scratch` is used internally.
    void solve_plane(std::size_t plane, Eigen::VectorXd& v, Eigen::VectorXd& scratch) const;

    const CmfdLayout& layout_;
    // Per node, per face (Face order): the same-group coupling A[(n,g),(m,g)] to the neighbour m
    // across that face, as a per-group pair; zero when there is no stored entry.
    std::vector<std::array<Eigen::Vector2d, face_count>> coupling_;
    std::vector<NodeFactor> nodes_;
};

} // namespace nts
