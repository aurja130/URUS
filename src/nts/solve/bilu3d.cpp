// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/bilu3d.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"

#include <Eigen/Core>
#include <Eigen/LU>
#include <Eigen/SparseCore>

#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace nts {
namespace {

[[nodiscard]] constexpr std::size_t slot(Face face) noexcept {
    return static_cast<std::size_t>(face);
}

// The neighbour of `node` across `face`, or -1 when there is none.
[[nodiscard]] std::int64_t neighbour(const CmfdLayout& layout, std::size_t node, Face face) {
    return layout.neighbours[node][slot(face)];
}

// The face of `node` whose neighbour is `other`, or face_count when `other` is not a neighbour.
[[nodiscard]] std::size_t face_to(const CmfdLayout& layout, std::size_t node, std::size_t other) {
    for (std::size_t f = 0; f < face_count; ++f) {
        if (std::cmp_equal(layout.neighbours[node][f], other)) {
            return f;
        }
    }
    return face_count;
}

// The unknowns (group 1, group 2) of `node` in v; two entries per node.
[[nodiscard]] Eigen::Vector2d load(const Eigen::VectorXd& v, std::size_t node) {
    const auto i = static_cast<Eigen::Index>(2 * node);
    return {v(i), v(i + 1)};
}

void store(Eigen::VectorXd& v, std::size_t node, Eigen::Vector2d value) {
    const auto i = static_cast<Eigen::Index>(2 * node);
    v(i) = value(0);
    v(i + 1) = value(1);
}

// The contribution coupling·v(other) of one neighbour, zero when there is no neighbour.
[[nodiscard]] Eigen::Vector2d coupled_neighbour(const Eigen::Vector2d& coupling,
                                                const Eigen::VectorXd& v, std::int64_t other) {
    if (other < 0) {
        return Eigen::Vector2d::Zero();
    }
    return coupling.cwiseProduct(load(v, static_cast<std::size_t>(other)));
}

} // namespace

Bilu3d::Bilu3d(const CmfdLayout& layout, const SparseMatrix& a, const Parallelism& parallelism)
    : layout_(layout) {
    NTS_ASSERT(layout_.planes >= 1 && layout_.rows_per_plane >= 1,
               "the layout needs at least one plane and one row per plane");
    NTS_ASSERT(layout_.row_begin.size() == (layout_.planes * layout_.rows_per_plane) + 1,
               "row_begin needs one entry per row, plus one");
    NTS_ASSERT(layout_.row_begin.front() == 0, "row_begin must start at node 0");
    const std::size_t node_count = layout_.row_begin.back();
    NTS_ASSERT(layout_.neighbours.size() == node_count, "one neighbour record per node");
    NTS_ASSERT(a.rows() == a.cols() && a.rows() == static_cast<Eigen::Index>(2 * node_count),
               "the CMFD matrix must be square with two unknowns per node");
    NTS_ASSERT(a.isCompressed(), "the CMFD matrix must be compressed");

    std::array<Eigen::Vector2d, face_count> zero_couplings{};
    zero_couplings.fill(Eigen::Vector2d::Zero());
    coupling_.assign(node_count, zero_couplings);
    nodes_.assign(node_count, NodeFactor{});

    // Own blocks go to the node; same-group neighbour entries to their face slot (PARCS Eq. 3.19
    // needs only these, the CMFD pattern of TM §4.3).
    for (Eigen::Index row = 0; row < a.outerSize(); ++row) {
        for (SparseMatrix::InnerIterator it(a, row); it; ++it) {
            const auto r = static_cast<std::size_t>(it.row());
            const auto c = static_cast<std::size_t>(it.col());
            const std::size_t n = r / energy_group_count;
            const std::size_t g = r % energy_group_count;
            const std::size_t m = c / energy_group_count;
            const std::size_t h = c % energy_group_count;
            if (m == n) {
                nodes_[n].diagonal(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(h)) =
                    it.value();
                continue;
            }
            NTS_ASSERT(h == g, "a neighbour entry must couple the same energy group");
            const std::size_t f = face_to(layout_, n, m);
            NTS_ASSERT(f < face_count, "entry outside the CMFD pattern: not a neighbour");
            coupling_[n][f](static_cast<Eigen::Index>(g)) = it.value();
        }
    }

    // Planes are independent: a plane's factorisation reads and writes only its own nodes.
    for_each_block(parallelism, layout_.planes, [this](std::size_t plane) { factor_plane(plane); });
}

void Bilu3d::factor_plane(std::size_t plane) {
    const std::size_t rows = layout_.rows_per_plane;
    for (std::size_t j = 0; j < rows; ++j) {
        const std::size_t row = (plane * rows) + j;
        const std::size_t begin = layout_.row_begin[row];
        const std::size_t end = layout_.row_begin[row + 1];
        // Δ_j starts as the diagonal blocks of A (set in the constructor) and the x-couplings.
        for (std::size_t n = begin; n < end; ++n) {
            nodes_[n].h = Eigen::Matrix2d(coupling_[n][slot(Face::x_minus)].asDiagonal());
            nodes_[n].f = Eigen::Matrix2d(coupling_[n][slot(Face::x_plus)].asDiagonal());
        }
        if (j > 0) {
            subtract_previous_row(row);
        }
        factor_row(begin, end);
    }
}

// Δ_j −= L_j Ω(Δ_{j−1}^{-1}) U_{j−1} (PARCS Eq. 3.19). Ω is tridiagonal in x, so for a node m of
// row j−1 the products pair m with itself and with its x-neighbours m′ ∈ {m−1, m, m+1}.
void Bilu3d::subtract_previous_row(std::size_t row) {
    const std::size_t previous = row - 1;
    const std::size_t begin = layout_.row_begin[previous];
    const std::size_t end = layout_.row_begin[previous + 1];
    for (std::size_t m = begin; m < end; ++m) {
        if (neighbour(layout_, m, Face::y_plus) < 0) {
            continue;
        }
        subtract_product(m, m, nodes_[m].omega_d);
        const std::int64_t west = neighbour(layout_, m, Face::x_minus);
        if (west >= 0) {
            subtract_product(m, static_cast<std::size_t>(west), nodes_[m].omega_xm);
        }
        const std::int64_t east = neighbour(layout_, m, Face::x_plus);
        if (east >= 0) {
            subtract_product(m, static_cast<std::size_t>(east), nodes_[m].omega_xp);
        }
    }
}

// The product L(n←m) Ω(m, m′) U(m′→n′) of Eq. (3.19), with n = yplus(m) and n′ = yplus(m′).
// Geometry puts n′ at n or at an x-neighbour of n; the product is subtracted there.
void Bilu3d::subtract_product(std::size_t m, std::size_t m_other, const Eigen::Matrix2d& omega) {
    const std::int64_t above = neighbour(layout_, m, Face::y_plus);
    const std::int64_t above_other = neighbour(layout_, m_other, Face::y_plus);
    if (above < 0 || above_other < 0) {
        return;
    }
    const auto n = static_cast<std::size_t>(above);
    const Eigen::Matrix2d product = coupling_[n][slot(Face::y_minus)].asDiagonal() * omega *
                                    coupling_[m_other][slot(Face::y_plus)].asDiagonal();
    const auto here = static_cast<std::int64_t>(n);
    const std::int64_t east = neighbour(layout_, n, Face::x_plus);
    const std::int64_t west = neighbour(layout_, n, Face::x_minus);
    NTS_ASSERT(above_other == here || above_other == east || above_other == west,
               "product outside the row pattern");
    if (above_other == here) {
        nodes_[n].diagonal -= product;
    } else if (above_other == east) {
        nodes_[n].f -= product;
    } else {
        nodes_[n].h -= product;
    }
}

// Block LU of the row Δ_j (PARCS Eqs. 3.20–3.21) and its approximate inverse Ω (Eqs. 3.24–3.25).
void Bilu3d::factor_row(std::size_t begin, std::size_t end) {
    // Γ_i = Δ_ii − H_i Γ_{i−1}^{-1} F_{i−1}, stored with Γ_i^{-1}.
    for (std::size_t n = begin; n < end; ++n) {
        Eigen::Matrix2d gamma = nodes_[n].diagonal;
        if (n > begin) {
            gamma -= nodes_[n].h * nodes_[n - 1].gamma_inv * nodes_[n - 1].f;
        }
        nodes_[n].diagonal = gamma;
        nodes_[n].gamma_inv = gamma.inverse();
    }
    if (begin == end) {
        return;
    }
    // Ω: the tridiagonal blocks of Δ_j^{-1}, from the last node back (Eq. 3.25).
    const Eigen::Matrix2d identity = Eigen::Matrix2d::Identity();
    nodes_[end - 1].omega_d = nodes_[end - 1].gamma_inv;
    for (std::size_t i = end - 1; i > begin; --i) {
        const std::size_t p = i - 1;
        const Eigen::Matrix2d e_ii = nodes_[i].omega_d;
        const Eigen::Matrix2d gamma_inv = nodes_[p].gamma_inv;
        nodes_[p].omega_xp = -(gamma_inv * nodes_[p].f * e_ii);
        nodes_[i].omega_xm = -(e_ii * nodes_[i].h * gamma_inv);
        nodes_[p].omega_d = gamma_inv * (identity - nodes_[p].f * nodes_[i].omega_xm);
    }
}

void Bilu3d::solve_row(std::size_t begin, std::size_t end, Eigen::VectorXd& v) const {
    // Forward (Eq. 3.32; v_i is s̃_i of Eq. 3.33): u′_i = Γ_i^{-1}(v_i − H_i u′_{i−1}).
    for (std::size_t n = begin; n < end; ++n) {
        Eigen::Vector2d rhs = load(v, n);
        if (n > begin) {
            rhs -= nodes_[n].h * load(v, n - 1);
        }
        store(v, n, nodes_[n].gamma_inv * rhs);
    }
    // Backward: u_i = u′_i − Γ_i^{-1} F_i u_{i+1}, the back substitution of the (I + Γ^{-1}F)
    // factor of Eq. (3.20).
    for (std::size_t n = end; n-- > begin;) {
        if (n + 1 < end) {
            store(v, n, load(v, n) - (nodes_[n].gamma_inv * (nodes_[n].f * load(v, n + 1))));
        }
    }
}

void Bilu3d::solve_plane(std::size_t plane, Eigen::VectorXd& v, Eigen::VectorXd& scratch) const {
    const std::size_t rows = layout_.rows_per_plane;
    // Forward (Eq. 3.30; t_j = ŝ_j of Eq. 3.31): Δ_j w′_j = t_j − L_j w′_{j−1}, L_j acting
    // through the y-minus couplings.
    for (std::size_t j = 0; j < rows; ++j) {
        const std::size_t row = (plane * rows) + j;
        const std::size_t begin = layout_.row_begin[row];
        const std::size_t end = layout_.row_begin[row + 1];
        if (j > 0) {
            for (std::size_t n = begin; n < end; ++n) {
                const std::int64_t below = neighbour(layout_, n, Face::y_minus);
                if (below >= 0) {
                    store(v, n,
                          load(v, n) - coupling_[n][slot(Face::y_minus)].cwiseProduct(
                                           load(v, static_cast<std::size_t>(below))));
                }
            }
        }
        solve_row(begin, end, v);
    }
    // Backward: w_j = w′_j − Δ_j^{-1}(U_j w_{j+1}), the back substitution of the (I + Δ^{-1}U)
    // factor of Eq. (3.26), U_j through the y-plus couplings.
    for (std::size_t j = rows - 1; j-- > 0;) {
        const std::size_t row = (plane * rows) + j;
        const std::size_t begin = layout_.row_begin[row];
        const std::size_t end = layout_.row_begin[row + 1];
        for (std::size_t n = begin; n < end; ++n) {
            const Eigen::Vector2d coupled = coupled_neighbour(coupling_[n][slot(Face::y_plus)], v,
                                                              neighbour(layout_, n, Face::y_plus));
            store(scratch, n, coupled);
        }
        solve_row(begin, end, scratch);
        for (std::size_t n = begin; n < end; ++n) {
            store(v, n, load(v, n) - load(scratch, n));
        }
    }
}

void Bilu3d::solve(const Eigen::VectorXd& r, Eigen::VectorXd& z) const {
    const std::size_t node_count = layout_.row_begin.back();
    NTS_ASSERT(r.size() == static_cast<Eigen::Index>(2 * node_count),
               "the residual must have two unknowns per node");
    const std::size_t planes = layout_.planes;
    const std::size_t rows = layout_.rows_per_plane;
    z = r;
    Eigen::VectorXd work = Eigen::VectorXd::Zero(r.size());
    Eigen::VectorXd scratch = Eigen::VectorXd::Zero(r.size());

    // Forward over planes (Eq. 3.28): P_k y_k = s_k − L^{(3)}_k y_{k−1}.
    for (std::size_t k = 0; k < planes; ++k) {
        const std::size_t begin = layout_.row_begin[k * rows];
        const std::size_t end = layout_.row_begin[(k + 1) * rows];
        if (k > 0) {
            for (std::size_t n = begin; n < end; ++n) {
                const std::int64_t below = neighbour(layout_, n, Face::z_minus);
                if (below >= 0) {
                    store(z, n,
                          load(z, n) - coupling_[n][slot(Face::z_minus)].cwiseProduct(
                                           load(z, static_cast<std::size_t>(below))));
                }
            }
        }
        solve_plane(k, z, scratch);
    }

    // Backward over planes (Eq. 3.29): P_k ζ_k = U^{(3)}_k z_{k+1}, z_k = y_k − ζ_k.
    for (std::size_t k = planes - 1; k-- > 0;) {
        const std::size_t begin = layout_.row_begin[k * rows];
        const std::size_t end = layout_.row_begin[(k + 1) * rows];
        for (std::size_t n = begin; n < end; ++n) {
            const Eigen::Vector2d coupled = coupled_neighbour(coupling_[n][slot(Face::z_plus)], z,
                                                              neighbour(layout_, n, Face::z_plus));
            store(work, n, coupled);
        }
        solve_plane(k, work, scratch);
        for (std::size_t n = begin; n < end; ++n) {
            store(z, n, load(z, n) - load(work, n));
        }
    }
}

} // namespace nts
