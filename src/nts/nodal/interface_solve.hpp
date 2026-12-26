// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Interface and boundary currents from the nodal responses (TM §5.6–5.7) and the
// coupling-correction relations that turn them into the CMFD surface coefficients (TM §4.1–4.2:
// (4.3), (4.5); §6.1).

#include "nts/nodal/node_response.hpp"

#include <Eigen/Core>

#include <array>
#include <optional>

namespace nts {

// TM Eqs. (5.23)–(5.24): the net current (+u) at the interface between the + face of `left` and the
// − face of `right`, with factor matrices F_l+ and F_r− (diag(f_1, f_2) for plain discontinuity
// factors). nullopt when the 4×4 system is singular or the result is not finite. Precondition: a
// positive diagonal and F_12 = 0.
[[nodiscard]] std::optional<Eigen::Vector2d> interface_current(const NodeResponse& left,
                                                               const NodeResponse& right,
                                                               const Eigen::Matrix2d& left_factor,
                                                               const Eigen::Matrix2d& right_factor);

// TM Eq. (5.25): the net current (+u) at face `side` of a node without neighbour there, with the
// albedo α_g per group (1e30 for zero flux) and the node's factor matrix on that face. nullopt when
// singular or not finite.
[[nodiscard]] std::optional<Eigen::Vector2d> boundary_current(const NodeResponse& response,
                                                              FaceSide side,
                                                              const std::array<double, 2>& albedo,
                                                              const Eigen::Matrix2d& factor);

// TM Eq. (4.3): the interior coupling correction D̂ from the nodal current J of TM Eq. (4.1), the
// CMFD diffusion coefficient D̃ and the average fluxes on both sides of the face.
// Precondition: left_flux + right_flux > 0.
[[nodiscard]] double interior_coupling_correction(double nodal_current, double d_tilde,
                                                  double left_flux, double right_flux);

// TM Eq. (5.26): plus: D̃ − J/φ̄; minus: −J/φ̄ − D̃. Precondition: flux > 0.
[[nodiscard]] double boundary_coupling_correction(double nodal_current, double d_tilde, double flux,
                                                  FaceSide side);

} // namespace nts
