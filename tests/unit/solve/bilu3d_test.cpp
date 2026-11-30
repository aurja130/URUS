// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/bilu3d.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/SparseCore>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <type_traits>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// splitmix64 stream: deterministic, seedable values in [lo, hi).
class ValueStream {
public:
    explicit ValueStream(std::uint64_t seed) : state_(seed) {}

    [[nodiscard]] double uniform(double lo, double hi) {
        const double unit = static_cast<double>(next() >> 11) * 0x1.0p-53;
        return lo + ((hi - lo) * unit);
    }

private:
    std::uint64_t next() {
        state_ += 0x9E3779B97F4A7C15ULL;
        std::uint64_t z = state_;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    std::uint64_t state_;
};

using Triplet = Eigen::Triplet<double>;

[[nodiscard]] std::array<BoundaryCondition, face_count> all_faces(BoundaryKind kind) {
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(boundary(kind));
    return faces;
}

[[nodiscard]] bool in_plane_direction(std::size_t face) {
    return face == static_cast<std::size_t>(Face::y_minus) ||
           face == static_cast<std::size_t>(Face::y_plus);
}

[[nodiscard]] bool in_axial_direction(std::size_t face) {
    return face == static_cast<std::size_t>(Face::z_minus) ||
           face == static_cast<std::size_t>(Face::z_plus);
}

// Diagonally dominant matrix on the CMFD pattern of `layout`: own 2 × 2 blocks, and same-group
// couplings to the neighbours. y and z couplings are included only when asked for.
[[nodiscard]] SparseMatrix pattern_matrix(const CmfdLayout& layout, ValueStream& rng, bool couple_y,
                                          bool couple_z) {
    const std::size_t nodes = layout.row_begin.back();
    std::vector<Triplet> triplets;
    triplets.reserve(nodes * energy_group_count * (energy_group_count + face_count));
    for (std::size_t n = 0; n < nodes; ++n) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            for (std::size_t h = 0; h < energy_group_count; ++h) {
                const double value = (g == h) ? rng.uniform(8.0, 9.0) : rng.uniform(-0.5, 0.5);
                triplets.emplace_back(static_cast<int>((2 * n) + g), static_cast<int>((2 * n) + h),
                                      value);
            }
            for (std::size_t f = 0; f < face_count; ++f) {
                const std::int64_t m = layout.neighbours[n][f];
                if (m < 0 || (in_plane_direction(f) && !couple_y) ||
                    (in_axial_direction(f) && !couple_z)) {
                    continue;
                }
                triplets.emplace_back(static_cast<int>((2 * n) + g),
                                      static_cast<int>((2 * static_cast<std::size_t>(m)) + g),
                                      rng.uniform(-1.0, -0.1));
            }
        }
    }
    SparseMatrix a(static_cast<Eigen::Index>(2 * nodes), static_cast<Eigen::Index>(2 * nodes));
    a.setFromTriplets(triplets.begin(), triplets.end());
    a.makeCompressed();
    return a;
}

[[nodiscard]] Eigen::VectorXd random_vector(std::size_t size, ValueStream& rng) {
    Eigen::VectorXd v(static_cast<Eigen::Index>(size));
    for (Eigen::Index i = 0; i < v.size(); ++i) {
        v(i) = rng.uniform(-1.0, 1.0);
    }
    return v;
}

// Splits a dense CMFD-pattern matrix into its block diagonal D and block lower/upper parts
// L (node block row above column) and U, for a layout whose planes are one node each (z-line).
void split_blocks(const Eigen::MatrixXd& a, Eigen::MatrixXd& d, Eigen::MatrixXd& lower,
                  Eigen::MatrixXd& upper) {
    d = Eigen::MatrixXd::Zero(a.rows(), a.cols());
    lower = Eigen::MatrixXd::Zero(a.rows(), a.cols());
    upper = Eigen::MatrixXd::Zero(a.rows(), a.cols());
    for (Eigen::Index i = 0; i < a.rows(); ++i) {
        for (Eigen::Index j = 0; j < a.cols(); ++j) {
            const Eigen::Index bi = i / 2;
            const Eigen::Index bj = j / 2;
            if (bi == bj) {
                d(i, j) = a(i, j);
            } else if (bi == bj + 1) {
                lower(i, j) = a(i, j);
            } else if (bj == bi + 1) {
                upper(i, j) = a(i, j);
            }
        }
    }
}

void expect_bitwise_equal(const Eigen::VectorXd& a, const Eigen::VectorXd& b) {
    ASSERT_EQ(a.size(), b.size());
    for (Eigen::Index i = 0; i < a.size(); ++i) {
        EXPECT_EQ(std::bit_cast<std::uint64_t>(a(i)), std::bit_cast<std::uint64_t>(b(i)))
            << "entry " << i;
    }
}

// Whether Ω keeps the block (n, m) of Δ_j^{-1}: n and m are one node or x-neighbours (PARCS
// Eq. 3.25). Geometry only, read from the layout.
[[nodiscard]] bool x_tridiagonal(const CmfdLayout& layout, std::size_t n, std::size_t m) {
    const auto other = static_cast<std::int64_t>(m);
    return n == m || layout.neighbours[n][static_cast<std::size_t>(Face::x_minus)] == other ||
           layout.neighbours[n][static_cast<std::size_t>(Face::x_plus)] == other;
}

// Dense oracle of PARCS Eqs. (3.19), (3.26), (3.27), built from the entries of the dense matrix and
// the layout only (no Bilu3d internals). Nodes index 2 × 2 blocks; a node list gives the global
// ids of the blocks of a dense sub-matrix, in order.
using NodeList = std::vector<std::size_t>;

[[nodiscard]] Eigen::Index index_of(std::size_t i) {
    return static_cast<Eigen::Index>(i);
}

[[nodiscard]] NodeList nodes_in(std::size_t begin, std::size_t end) {
    NodeList nodes;
    nodes.reserve(end - begin);
    for (std::size_t n = begin; n < end; ++n) {
        nodes.push_back(n);
    }
    return nodes;
}

// The row of every node of the layout.
[[nodiscard]] std::vector<std::size_t> row_of_nodes(const CmfdLayout& layout) {
    std::vector<std::size_t> row_of(layout.row_begin.back());
    for (std::size_t r = 0; r + 1 < layout.row_begin.size(); ++r) {
        for (std::size_t n = layout.row_begin[r]; n < layout.row_begin[r + 1]; ++n) {
            row_of[n] = r;
        }
    }
    return row_of;
}

// The 2 × 2 blocks (rows[i], cols[j]) of `a`, as a dense matrix indexed by list position.
[[nodiscard]] Eigen::MatrixXd sub_blocks(const Eigen::MatrixXd& a, const NodeList& rows,
                                         const NodeList& cols) {
    Eigen::MatrixXd out =
        Eigen::MatrixXd::Zero(2 * index_of(rows.size()), 2 * index_of(cols.size()));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (std::size_t j = 0; j < cols.size(); ++j) {
            out.block<2, 2>(2 * index_of(i), 2 * index_of(j)) =
                a.block<2, 2>(2 * index_of(rows[i]), 2 * index_of(cols[j]));
        }
    }
    return out;
}

// `m` (indexed as sub_blocks of rows × cols) with every block (rows[i], cols[j]) zeroed unless
// keep(rows[i], cols[j]) holds.
template <class Keep>
[[nodiscard]] Eigen::MatrixXd keep_blocks(Eigen::MatrixXd m, const NodeList& rows,
                                          const NodeList& cols, Keep keep) {
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (std::size_t j = 0; j < cols.size(); ++j) {
            if (!keep(rows[i], cols[j])) {
                m.block<2, 2>(2 * index_of(i), 2 * index_of(j)).setZero();
            }
        }
    }
    return m;
}

// P_k of PARCS Eq. (3.26) for plane `plane`, over its nodes in row order. Δ_1 = A_1 and
// Δ_j = A_j − L_j Ω(Δ_{j−1}^{-1}) U_{j−1} (Eq. 3.19), where Ω keeps the x-tridiagonal blocks.
[[nodiscard]] Eigen::MatrixXd dense_plane_factor(const Eigen::MatrixXd& a, const CmfdLayout& layout,
                                                 const std::vector<std::size_t>& row_of,
                                                 std::size_t plane) {
    const std::size_t rows = layout.rows_per_plane;
    std::vector<NodeList> row(rows);
    NodeList nodes;
    for (std::size_t j = 0; j < rows; ++j) {
        const std::size_t r = (plane * rows) + j;
        row[j] = nodes_in(layout.row_begin[r], layout.row_begin[r + 1]);
        nodes.insert(nodes.end(), row[j].begin(), row[j].end());
    }
    std::vector<Eigen::MatrixXd> delta(rows);
    for (std::size_t j = 0; j < rows; ++j) {
        delta[j] = sub_blocks(a, row[j], row[j]);
        if (j > 0 && !row[j].empty() && !row[j - 1].empty()) {
            const Eigen::MatrixXd inverse = delta[j - 1].inverse();
            const Eigen::MatrixXd omega = keep_blocks(
                inverse, row[j - 1], row[j - 1],
                [&layout](std::size_t n, std::size_t m) { return x_tridiagonal(layout, n, m); });
            delta[j] -=
                sub_blocks(a, row[j], row[j - 1]) * omega * sub_blocks(a, row[j - 1], row[j]);
        }
    }
    // Δ of the plane: the row factors on the diagonal, the y-couplings L_2 below and U_2 above.
    const Eigen::Index size = 2 * index_of(nodes.size());
    Eigen::MatrixXd diagonal = Eigen::MatrixXd::Zero(size, size);
    Eigen::Index offset = 0;
    for (std::size_t j = 0; j < rows; ++j) {
        const Eigen::Index block = delta[j].rows();
        diagonal.block(offset, offset, block, block) = delta[j];
        offset += block;
    }
    const Eigen::MatrixXd plane_a = sub_blocks(a, nodes, nodes);
    const Eigen::MatrixXd lower =
        keep_blocks(plane_a, nodes, nodes,
                    [&row_of](std::size_t n, std::size_t m) { return row_of[n] == row_of[m] + 1; });
    const Eigen::MatrixXd upper =
        keep_blocks(plane_a, nodes, nodes,
                    [&row_of](std::size_t n, std::size_t m) { return row_of[m] == row_of[n] + 1; });
    return (lower + diagonal) *
           (Eigen::MatrixXd::Identity(size, size) + diagonal.inverse() * upper);
}

// P of PARCS Eq. (3.27): the block diagonal of the plane factors P_k, with the axial couplings
// L_3 below and U_3 above, P = (L_3 + diag P_k)(I + diag(P_k)^{-1} U_3).
[[nodiscard]] Eigen::MatrixXd dense_eq327(const Eigen::MatrixXd& a, const CmfdLayout& layout) {
    const std::size_t node_count = layout.row_begin.back();
    const std::size_t rows = layout.rows_per_plane;
    const std::vector<std::size_t> row_of = row_of_nodes(layout);
    const auto plane_of = [&row_of, rows](std::size_t n) { return row_of[n] / rows; };
    const NodeList all = nodes_in(0, node_count);
    const Eigen::Index dim = 2 * index_of(node_count);
    Eigen::MatrixXd diagonal = Eigen::MatrixXd::Zero(dim, dim);
    for (std::size_t k = 0; k < layout.planes; ++k) {
        const std::size_t begin = layout.row_begin[k * rows];
        const Eigen::MatrixXd pk = dense_plane_factor(a, layout, row_of, k);
        diagonal.block(2 * index_of(begin), 2 * index_of(begin), pk.rows(), pk.cols()) = pk;
    }
    const Eigen::MatrixXd lower =
        keep_blocks(a, all, all, [&plane_of](std::size_t n, std::size_t m) {
            return plane_of(n) == plane_of(m) + 1;
        });
    const Eigen::MatrixXd upper =
        keep_blocks(a, all, all, [&plane_of](std::size_t n, std::size_t m) {
            return plane_of(m) == plane_of(n) + 1;
        });
    return (lower + diagonal) * (Eigen::MatrixXd::Identity(dim, dim) + diagonal.inverse() * upper);
}

// Checks Bilu3d::solve against the dense Eq. (3.27) on a 3 × 3 × 3 reactor with `excluded`
// positions, with random non-symmetric couplings in y and z and both groups.
void expect_matches_dense_eq327(const std::vector<std::size_t>& excluded, std::uint64_t seed) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(3.0, 3), uniform_widths(3.0, 3), uniform_widths(3.0, 3),
                     all_faces(BoundaryKind::vacuum), {}, excluded);
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(seed);
    const SparseMatrix a = pattern_matrix(layout, rng, true, true);
    const Bilu3d preconditioner(layout, a, Parallelism::serial());
    const Eigen::MatrixXd p = dense_eq327(Eigen::MatrixXd(a), layout);

    const Eigen::VectorXd r = random_vector(static_cast<std::size_t>(a.rows()), rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    const Eigen::VectorXd want = p.partialPivLu().solve(r);
    EXPECT_LE((z - want).norm(), 1.0e-12 * want.norm());
}

} // namespace

// The layout must outlive the preconditioner, so the constructor takes it by lvalue reference only:
// a temporary, const or not, is rejected at compile time.
static_assert(
    std::is_constructible_v<Bilu3d, const CmfdLayout&, const SparseMatrix&, const Parallelism&>);
static_assert(
    !std::is_constructible_v<Bilu3d, CmfdLayout&&, const SparseMatrix&, const Parallelism&>);
static_assert(
    !std::is_constructible_v<Bilu3d, const CmfdLayout&&, const SparseMatrix&, const Parallelism&>);

// One x-line: a single row has no y or z coupling, so the row factorisation is the exact block LU
// and P = A (PARCS Eqs. 3.19–3.21 with Ω unused).
TEST(Bilu3d, SingleRowIsExactBlockFactorisation) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(4.0, 4), {1.0}, {1.0}, all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0001);
    const SparseMatrix a = pattern_matrix(layout, rng, false, false);
    const Bilu3d preconditioner(layout, a, Parallelism::serial());
    const Eigen::VectorXd r = random_vector(static_cast<std::size_t>(a.rows()), rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    const Eigen::VectorXd want = Eigen::MatrixXd(a).partialPivLu().solve(r);
    EXPECT_LE((z - want).norm(), 1.0e-13 * want.norm());
}

// Several rows without y coupling: each row is its own block and P = A again.
TEST(Bilu3d, DecoupledRowsAreExact) {
    const ReactorDescription reactor = make_reactor(uniform_widths(4.0, 4), uniform_widths(3.0, 3),
                                                    {1.0}, all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0002);
    const SparseMatrix a = pattern_matrix(layout, rng, false, false);
    const Bilu3d preconditioner(layout, a, Parallelism::serial());
    const Eigen::VectorXd r = random_vector(static_cast<std::size_t>(a.rows()), rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    const Eigen::VectorXd want = Eigen::MatrixXd(a).partialPivLu().solve(r);
    EXPECT_LE((z - want).norm(), 1.0e-13 * want.norm());
}

// A z-line of one node per plane: P = (L + D) D^{-1} (U + D) (PARCS Eqs. 3.16–3.18, 3.28–3.29).
TEST(Bilu3d, AxialLineMatchesBlockSymmetricGaussSeidel) {
    const ReactorDescription reactor =
        make_reactor({1.0}, {1.0}, uniform_widths(5.0, 5), all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0003);
    const SparseMatrix a = pattern_matrix(layout, rng, false, true);
    const Bilu3d preconditioner(layout, a, Parallelism::serial());

    const Eigen::MatrixXd dense = Eigen::MatrixXd(a);
    Eigen::MatrixXd d;
    Eigen::MatrixXd lower;
    Eigen::MatrixXd upper;
    split_blocks(dense, d, lower, upper);
    const Eigen::MatrixXd p = (lower + d) * d.inverse() * (upper + d);

    const Eigen::VectorXd r = random_vector(static_cast<std::size_t>(a.rows()), rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    const Eigen::VectorXd want = p.partialPivLu().solve(r);
    EXPECT_LE((z - want).norm(), 1.0e-12 * want.norm());
}

// Two rows of three nodes in one plane, coupled in y: the second row's Δ uses the tridiagonal
// part of the exact inverse of Δ_1 (PARCS Eqs. 3.19, 3.24–3.25). The dense oracle masks the
// exact inverse to |i − j| ≤ 1 in x, so the (node 0, node 2) block is dropped exactly as Ω does.
TEST(Bilu3d, TwoRowPlaneMatchesTruncatedRowFactorisation) {
    const ReactorDescription reactor = make_reactor(uniform_widths(3.0, 3), uniform_widths(2.0, 2),
                                                    {1.0}, all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0004);
    const SparseMatrix a = pattern_matrix(layout, rng, true, false);
    const Bilu3d preconditioner(layout, a, Parallelism::serial());

    const Eigen::MatrixXd dense = Eigen::MatrixXd(a);
    const Eigen::MatrixXd a1 = dense.block(0, 0, 6, 6);
    const Eigen::MatrixXd a2 = dense.block(6, 6, 6, 6);
    const Eigen::MatrixXd u1 = dense.block(0, 6, 6, 6);
    const Eigen::MatrixXd l2 = dense.block(6, 0, 6, 6);

    Eigen::MatrixXd omega = a1.inverse();
    for (Eigen::Index i = 0; i < 3; ++i) {
        for (Eigen::Index j = 0; j < 3; ++j) {
            if (std::abs(i - j) > 1) {
                omega.block(2 * i, 2 * j, 2, 2).setZero();
            }
        }
    }
    const Eigen::MatrixXd delta2 = a2 - (l2 * omega * u1);
    Eigen::MatrixXd delta = Eigen::MatrixXd::Zero(12, 12);
    delta.block(0, 0, 6, 6) = a1;
    delta.block(6, 6, 6, 6) = delta2;
    Eigen::MatrixXd lower = Eigen::MatrixXd::Zero(12, 12);
    lower.block(6, 0, 6, 6) = l2;
    Eigen::MatrixXd upper = Eigen::MatrixXd::Zero(12, 12);
    upper.block(0, 6, 6, 6) = u1;
    const Eigen::MatrixXd p =
        (lower + delta) * (Eigen::MatrixXd::Identity(12, 12) + (delta.inverse() * upper));

    const Eigen::VectorXd r = random_vector(12, rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    const Eigen::VectorXd want = p.partialPivLu().solve(r);
    EXPECT_LE((z - want).norm(), 1.0e-12 * want.norm());
}

// Excluded positions {0, 4} on the 3 × 3 × 3 reactor: plane 0 has the split row y = 1 (gap at x =
// 1) coupled in y to the row y = 0, and every plane couples in z (PARCS Eqs. 3.26–3.27).
TEST(Bilu3d, ThreeDimensionalWithExclusionsMatchesDenseEq327) {
    expect_matches_dense_eq327({0, 4}, 0xB17D0009);
}

// Excluded positions {3, 4, 5, 10}: row y = 1 of plane 0 is empty, which cuts the y-chain of that
// plane, and row y = 0 of plane 1 is split into two segments by the gap at x = 1 (PARCS Eqs.
// 3.19, 3.26–3.27).
TEST(Bilu3d, EmptyAndSplitRowsMatchDenseEq327) {
    expect_matches_dense_eq327({3, 4, 5, 10}, 0xB17D000A);
}

// A real CMFD matrix M − F/k_s on a 3 × 3 × 3 reactor with two excluded positions: the
// preconditioned Richardson iteration I − A P^{-1} must contract (spectral radius < 1), which is
// the property the BiCGSTAB preconditioning relies on. Built dense, test-only.
TEST(Bilu3d, CmfdPreconditionerContractsTheCmfdOperator) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(3.0, 3), uniform_widths(3.0, 3), uniform_widths(3.0, 3),
                     all_faces(BoundaryKind::vacuum), {}, {0, 4});
    const std::vector<NodeCrossSections> xs(reactor.node_count(), example_fuel());
    const CmfdCoupling coupling = make_cmfd_coupling(reactor, xs);
    const Parallelism serial = Parallelism::serial();
    const CmfdSystem system = assemble_cmfd_system(reactor, coupling, xs, serial);
    SparseMatrix a = system.migration - ((1.0 / 1.04) * system.production);
    a.makeCompressed();
    const Bilu3d preconditioner(system.layout, a, serial);

    const auto dim = static_cast<std::size_t>(a.rows());
    ValueStream rng(0xB17D0005);
    const Eigen::VectorXd r = random_vector(dim, rng);
    Eigen::VectorXd z;
    preconditioner.solve(r, z);
    EXPECT_TRUE(z.allFinite());

    Eigen::MatrixXd p_inverse(static_cast<Eigen::Index>(dim), static_cast<Eigen::Index>(dim));
    for (std::size_t i = 0; i < dim; ++i) {
        Eigen::VectorXd e = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(dim));
        e(static_cast<Eigen::Index>(i)) = 1.0;
        Eigen::VectorXd column;
        preconditioner.solve(e, column);
        p_inverse.col(static_cast<Eigen::Index>(i)) = column;
    }
    const Eigen::MatrixXd operator_matrix = Eigen::MatrixXd(a) * p_inverse;
    const Eigen::MatrixXd iteration =
        Eigen::MatrixXd::Identity(static_cast<Eigen::Index>(dim), static_cast<Eigen::Index>(dim)) -
        operator_matrix;
    const Eigen::EigenSolver<Eigen::MatrixXd> solver(iteration);
    EXPECT_LT(solver.eigenvalues().cwiseAbs().maxCoeff(), 1.0);
}

// The factors and the solve are bit-for-bit identical for every thread count (WorkBlocks: one
// plane per block; each plane writes only its own nodes).
TEST(Bilu3d, SolveIsBitwiseIdenticalAcrossThreadCounts) {
    const ReactorDescription reactor =
        make_reactor(uniform_widths(3.0, 3), uniform_widths(3.0, 3), uniform_widths(3.0, 3),
                     all_faces(BoundaryKind::vacuum), {}, {0, 4});
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0006);
    const SparseMatrix a = pattern_matrix(layout, rng, true, true);
    const Eigen::VectorXd r = random_vector(static_cast<std::size_t>(a.rows()), rng);

    Eigen::VectorXd reference;
    Bilu3d(layout, a, Parallelism::serial()).solve(r, reference);
    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        const Parallelism parallelism(threads);
        Eigen::VectorXd z;
        Bilu3d(layout, a, parallelism).solve(r, z);
        expect_bitwise_equal(reference, z);
    }
}

TEST(Bilu3d, RejectsAnEntryOutsideTheCmfdPattern) {
    const ReactorDescription reactor =
        make_reactor({1.0}, {1.0}, uniform_widths(3.0, 3), all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0007);
    std::vector<Triplet> triplets;
    const SparseMatrix base = pattern_matrix(layout, rng, false, true);
    triplets.reserve(static_cast<std::size_t>(base.nonZeros()) + 1);
    for (Eigen::Index k = 0; k < base.outerSize(); ++k) {
        for (SparseMatrix::InnerIterator it(base, k); it; ++it) {
            triplets.emplace_back(static_cast<int>(it.row()), static_cast<int>(it.col()),
                                  it.value());
        }
    }
    // Node 0 is not a neighbour of node 2 in the axial line.
    triplets.emplace_back(0, 4, -0.1);
    SparseMatrix bad(base.rows(), base.cols());
    bad.setFromTriplets(triplets.begin(), triplets.end());
    bad.makeCompressed();
    EXPECT_DEATH(static_cast<void>(Bilu3d(layout, bad, Parallelism::serial())), "");
}

TEST(Bilu3d, RejectsANeighbourEntryInAnotherEnergyGroup) {
    const ReactorDescription reactor =
        make_reactor({1.0}, {1.0}, uniform_widths(3.0, 3), all_faces(BoundaryKind::vacuum));
    const CmfdLayout layout = make_cmfd_layout(reactor);
    ValueStream rng(0xB17D0008);
    std::vector<Triplet> triplets;
    const SparseMatrix base = pattern_matrix(layout, rng, false, true);
    triplets.reserve(static_cast<std::size_t>(base.nonZeros()) + 1);
    for (Eigen::Index k = 0; k < base.outerSize(); ++k) {
        for (SparseMatrix::InnerIterator it(base, k); it; ++it) {
            triplets.emplace_back(static_cast<int>(it.row()), static_cast<int>(it.col()),
                                  it.value());
        }
    }
    // Group 1 of node 0 coupled to group 2 of node 1 (a neighbour across the axial face).
    triplets.emplace_back(0, 3, -0.1);
    SparseMatrix bad(base.rows(), base.cols());
    bad.setFromTriplets(triplets.begin(), triplets.end());
    bad.makeCompressed();
    EXPECT_DEATH(static_cast<void>(Bilu3d(layout, bad, Parallelism::serial())), "");
}

} // namespace nts::test
