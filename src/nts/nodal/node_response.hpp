// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Nodal response of one node along one direction (TM §5): the flux and net current on both faces
// as affine functions of the node's free coefficients, for the nodal expansion method (NEM,
// TM §5.4) and the analytic nodal method (ANM, TM §5.5), and the kernel switch of TM Eq. (5.27).

#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace nts {

// ξ = −½ (minus) and ξ = +½ (plus) of TM Eq. (5.7).
enum class FaceSide : std::uint8_t { minus, plus };
enum class NodeKernel : std::uint8_t { nem, anm };

[[nodiscard]] constexpr std::size_t face_index(FaceSide side) noexcept {
    return static_cast<std::size_t>(side);
}

// TM Eq. (5.7): φ(±½) = p± + P± x and J(±½) = j± + Q± x, with x the node's free coefficients.
// Arrays are indexed by face_index(FaceSide). Fluxes are in cm^-2 s^-1 and J is the net current
// along +u.
struct NodeResponse {
    std::array<Eigen::Vector2d, 2> flux_offset;    // p^− (minus), p^+ (plus)
    std::array<Eigen::Matrix2d, 2> flux_slope;     // P^− (minus), P^+ (plus)
    std::array<Eigen::Vector2d, 2> current_offset; // j^− (minus), j^+ (plus)
    std::array<Eigen::Matrix2d, 2> current_slope;  // Q^− (minus), Q^+ (plus)
};

// The one-dimensional problem of one node along one direction (TM Eqs. (5.1), (5.2), (5.4)).
struct NodeProblem {
    double width_cm = 0.0;                                       // h > 0
    double inverse_eigenvalue = 0.0;                             // λ = 1/k_eff > 0
    Eigen::Vector2d average_flux = Eigen::Vector2d::Zero();      // φ̄, cm^-2 s^-1
    Eigen::Vector2d leakage_average = Eigen::Vector2d::Zero();   // ℓ̄ of TM Eq. (5.4), cm^-3 s^-1
    Eigen::Vector2d leakage_linear = Eigen::Vector2d::Zero();    // ρ1
    Eigen::Vector2d leakage_quadratic = Eigen::Vector2d::Zero(); // ρ2
};

// TM Eq. (5.3); 0 when νΣf1 = νΣf2 = 0.
[[nodiscard]] double k_infinity(const NodeCrossSections& xs);

// TM Eq. (5.27): nem → nem, anm → anm, hybrid → nem iff |1 − k∞/k_eff| < threshold.
// Precondition: choice != finite_difference, k_eff > 0, threshold >= 0.
[[nodiscard]] NodeKernel select_kernel(KernelChoice choice, const NodeCrossSections& xs,
                                       double k_eff, double threshold);

// What the hybrid choice remembers of one node over the nodal updates of an eigenvalue solve.
struct NodeKernelHistory {
    NodeKernel last = NodeKernel::anm;
    std::uint8_t nem_entries = 0; // times the choice has gone from ANM to NEM
};

// A node that enters NEM this many times in one solve keeps it until the solve ends (TM §5.8).
inline constexpr std::uint8_t kept_nem_entry = 3;

// The kernel used, from the one TM Eq. (5.27) selects now: `selected`, or NEM once the node has
// entered it kept_nem_entry times. `history` starts default-constructed and is advanced.
[[nodiscard]] NodeKernel settle_kernel(NodeKernel selected, NodeKernelHistory& history);

// TM Eqs. (5.8)–(5.15). nullopt when a matrix to invert is exactly singular.
[[nodiscard]] std::optional<NodeResponse> nem_response(const NodeCrossSections& xs,
                                                       const NodeProblem& problem);

// TM Eqs. (5.16)–(5.22). nullopt when det A == 0 exactly and (ℓ̄, ρ1, ρ2) is not all zero; when
// the eigenvectors of D⁻¹A do not span R² (a defective coupled node, or a decoupled node with
// coincident eigenvalues and Σ12 = 0 and a12 ≠ 0); or when the 2×2 even-coefficient system (5.21)
// is exactly singular.
[[nodiscard]] std::optional<NodeResponse> anm_response(const NodeCrossSections& xs,
                                                       const NodeProblem& problem);

[[nodiscard]] std::optional<NodeResponse>
node_response(NodeKernel kernel, const NodeCrossSections& xs, const NodeProblem& problem);

} // namespace nts
