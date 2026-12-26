// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/nodal/interface_solve.hpp"

#include "nts/common/invariant.hpp"
#include "nts/nodal/node_response.hpp"

#include <Eigen/LU>

#include <array>
#include <cstddef>
#include <optional>

namespace nts {
namespace {

using Vector2 = Eigen::Vector2d;
using Matrix2 = Eigen::Matrix2d;
using Vector4 = Eigen::Vector4d;
using Matrix4 = Eigen::Matrix4d;

// The precondition on a factor matrix (TM Eq. (5.29)).
[[nodiscard]] bool usable(const Matrix2& factor) {
    return (factor.diagonal().array() > 0.0).all() && factor(0, 1) == 0.0;
}

} // namespace

// TM Eqs. (5.23)–(5.24): continuity of the factored flux F φ and of the current J across the
// interface, for the unknowns x_l (left) and x_r (right) of TM Eq. (5.7).
std::optional<Vector2> interface_current(const NodeResponse& left, const NodeResponse& right,
                                         const Matrix2& left_factor, const Matrix2& right_factor) {
    NTS_ASSERT(usable(left_factor) && usable(right_factor),
               "a factor matrix has a positive diagonal and F_12 = 0");
    const std::size_t plus = face_index(FaceSide::plus);
    const std::size_t minus = face_index(FaceSide::minus);

    // Rows: J_l(+) = J_r(−) and F_l φ_l(+) = F_r φ_r(−), in the unknowns (x_l, x_r).
    Matrix4 system;
    system.topLeftCorner<2, 2>() = left.current_slope[plus];
    system.topRightCorner<2, 2>() = -right.current_slope[minus];
    system.bottomLeftCorner<2, 2>() = left_factor * left.flux_slope[plus];
    system.bottomRightCorner<2, 2>() = -(right_factor * right.flux_slope[minus]);

    Vector4 rhs;
    rhs.head<2>() = right.current_offset[minus] - left.current_offset[plus];
    rhs.tail<2>() =
        (right_factor * right.flux_offset[minus]) - (left_factor * left.flux_offset[plus]);

    const Eigen::FullPivLU<Matrix4> lu(system);
    if (!lu.isInvertible()) {
        return std::nullopt;
    }
    const Vector4 x = lu.solve(rhs);
    const Vector2 current = left.current_offset[plus] + (left.current_slope[plus] * x.head<2>());
    if (!current.allFinite()) {
        return std::nullopt;
    }
    return current;
}

// TM Eq. (5.25): with s = ±1 for the plus and minus face, the albedo condition s J = α F φ
// at the face, written in the unknowns x as (s Q − α F P) x = α F p − s j. For α_g > 1 row g is
// divided by α_g, giving (s/α Q − F P) x = F p − (s/α) j, so the product α F never forms:
// albedo accepts any finite positive value and the zero-flux limit is a regular row.
std::optional<Vector2> boundary_current(const NodeResponse& response, FaceSide side,
                                        const std::array<double, 2>& albedo,
                                        const Matrix2& factor) {
    NTS_ASSERT(usable(factor), "a factor matrix has a positive diagonal and F_12 = 0");
    const std::size_t index = face_index(side);
    const double sign = side == FaceSide::plus ? 1.0 : -1.0;

    // Row g reads (q_g Q − W_g P) x = W_g p − q_g j with q_g = s c_g and W_g = c_g α_g F_g the row
    // of the weighted factor matrix, where c_g = 1 for α_g ≤ 1 and c_g = 1/α_g for α_g > 1.
    Vector2 q_weight;
    Matrix2 p_weight;
    for (Eigen::Index g = 0; g < 2; ++g) {
        const auto group = static_cast<std::size_t>(g);
        const bool large = albedo[group] > 1.0;
        const double row_scale = large ? 1.0 / albedo[group] : 1.0;
        q_weight(g) = sign * row_scale;
        for (Eigen::Index column = 0; column < 2; ++column) {
            p_weight(g, column) = large ? factor(g, column) : albedo[group] * factor(g, column);
        }
    }

    const Matrix2 system = (q_weight.asDiagonal() * response.current_slope[index]) -
                           (p_weight * response.flux_slope[index]);
    const Vector2 rhs = (p_weight * response.flux_offset[index]) -
                        q_weight.cwiseProduct(response.current_offset[index]);
    const Eigen::FullPivLU<Matrix2> lu(system);
    if (!lu.isInvertible()) {
        return std::nullopt;
    }
    const Vector2 x = lu.solve(rhs);
    const Vector2 current = response.current_offset[index] + (response.current_slope[index] * x);
    if (!current.allFinite()) {
        return std::nullopt;
    }
    return current;
}

// TM Eq. (4.3).
double interior_coupling_correction(double nodal_current, double d_tilde, double left_flux,
                                    double right_flux) {
    NTS_ASSERT(left_flux + right_flux > 0.0, "interface fluxes must sum to a positive value");
    return -(nodal_current + (d_tilde * (right_flux - left_flux))) / (right_flux + left_flux);
}

// TM Eq. (5.26), from (4.5).
double boundary_coupling_correction(double nodal_current, double d_tilde, double flux,
                                    FaceSide side) {
    NTS_ASSERT(flux > 0.0, "boundary flux must be positive");
    if (side == FaceSide::plus) {
        return d_tilde - (nodal_current / flux);
    }
    return -(nodal_current / flux) - d_tilde;
}

} // namespace nts
