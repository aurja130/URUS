// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The nodal update of the coupling corrections D̂ (TM §6.1 step 4.1–4.2 and §6.2): the nodal
// responses of every node and direction give the interface and boundary currents, from which
// D̂ is recomputed with TM Eqs. (4.3) and (5.26).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace nts {

// A solve node with a rod tip, one of the parts of the input's node `tip`.
struct SolveTip {
    std::size_t node = 0;
    const TipNode* tip = nullptr;
};

struct CuspingUpdateRecord {
    std::int64_t refused_nodes = 0; // nodes of the input whose shape was kept
    double largest_change = std::numeric_limits<double>::infinity(); // of a weight w_{a,g}
    double flux_miss = 0.0; // the largest |fine mean flux / node flux − 1| of a solve node
};

// A change of a weight above this bars convergence (TM §8.3).
inline constexpr double cusping_tolerance = 1.0e-5;

// The cusping correction of one solve (TM §8.3): the nodes with a tip, and how high the flux stands
// in their materials by the last update.
struct CuspingState {
    std::vector<SolveTip> tips;   // the parts of a node of the input together
    std::vector<TipShape> shapes; // of the nodes of the input, in their order
    CuspingUpdateRecord last;
};

struct NodalUpdateRecord {
    std::int64_t skipped_face_updates = 0; // face-group updates skipped in this update, interior
                                           // face once
    std::int64_t dominance_loss_faces = 0; // face-group pairs with |D̂_g| > D̃_g after this update,
                                           // interior face once
    double largest_change = 0.0;           // max |D̂_applied − D̂_old| over all face-groups
    double largest_coupling_correction_ratio = 0.0; // max |D̂_g| / D̃_g after this update over the
                                                    // face-group pairs of the dominance count with
                                                    // D̃_g > 0 (TM §18.4, output contract
                                                    // convergence/)
};

// The neighbour of a node along one direction on one side, as TM Eq. (5.5) uses it: ℓ̄± per
// group (cm^-3 s^-1, TM Eq. (5.4)) and r± = h±/h, the ratio of the widths along that direction.
struct NeighbourLeakage {
    Eigen::Vector2d average = Eigen::Vector2d::Zero();
    double width_ratio = 1.0;
};

// The transverse leakage of a node along one direction, per group, in cm^-3 s^-1: ρ1 (the
// coefficient of ξ) and ρ2 (the coefficient of 3ξ² − ¼) of TM Eq. (5.4), ξ ∈ [−½, ½].
struct TransverseShape {
    Eigen::Vector2d linear = Eigen::Vector2d::Zero();    // ρ1
    Eigen::Vector2d quadratic = Eigen::Vector2d::Zero(); // ρ2
};

// TM §5.2 with the ghost node of O7, per group, for a face without neighbour (bounding face or
// face toward an excluded position). Where the face's albedo is zero in group g the mirror image
// is taken (ℓ̄±_g = ℓ̄_g, r± = 1); otherwise the zero-leakage ghost (ℓ̄±_g = 0, r± = 1).
// `self_average` is the node's own ℓ̄ along the direction (cm^-3 s^-1).
[[nodiscard]] NeighbourLeakage
missing_neighbour_leakage(const Eigen::Vector2d& self_average,
                          const std::array<double, energy_group_count>& albedo);

// TM Eqs. (5.5)–(5.6): ρ1 and ρ2 of a node from its own ℓ̄ and its two neighbours along the
// direction, `minus` and `plus`. For uniform widths (r± = 1) ρ1 = ½(ℓ̄+ − ℓ̄−) and
// ρ2 = (ℓ̄+ + ℓ̄− − 2ℓ̄)/6.
[[nodiscard]] TransverseShape transverse_shape(const Eigen::Vector2d& self_average,
                                               const NeighbourLeakage& minus,
                                               const NeighbourLeakage& plus);

// TM §6.1 step 4.1–4.2 and §6.2, with the transverse leakage of `options.transverse_leakage`
// (TM §5.2: quadratic, or flat with ρ1 = ρ2 = 0). Every current is
// computed from the D̂ of `coupling` before any change; the new D̂ are then applied with the
// relaxation ω_D of `options`. The per-node steps run in work blocks of node_block_size nodes on
// `parallelism`'s threads, and the record's counts and largest change are deterministic
// reductions; `coupling` and the record are bit-for-bit the same for every thread count.
// `added_leakage`, empty in a steady state, is what a time step adds to the transverse leakage of
// every direction (TM Eq. (11.10)), per node and group in the unknown_index layout, cm^-3 s^-1.
// `kernel_history` holds what the hybrid choice remembers over the updates of one eigenvalue solve,
// one entry per node, fresh at the start of the solve; the update reads and advances it
// (settle_kernel, TM §5.8). A time step passes that of its steady state. Empty: the choice is made
// by TM Eq. (5.27) alone.
// `cusping`, if given and with tips, gets new shapes, and the faces of its nodes along z take the
// currents of the three-node problem in the place of the two-node ones (TM §8.3).
// Preconditions: options.kernel != finite_difference; every discontinuity factor finite and
// > 0; k_eff > 0; sizes consistent with `reactor`; added_leakage empty or of the flux's size;
// kernel_history empty or one entry per node.
[[nodiscard]] NodalUpdateRecord update_coupling_corrections(
    const ReactorDescription& reactor, std::span<const NodeCrossSections> cross_sections,
    const SolverOptions& options, std::span<const double> flux, double k_eff,
    CmfdCoupling& coupling, const Parallelism& parallelism,
    std::span<const double> added_leakage = {}, std::span<NodeKernelHistory> kernel_history = {},
    CuspingState* cusping = nullptr);

} // namespace nts
