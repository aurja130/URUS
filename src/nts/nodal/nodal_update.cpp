// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/nodal/nodal_update.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/interface_solve.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/nodal/three_node.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// Three axes, two faces per axis (minus, plus), in Face order: face = 2 * axis + plus.
inline constexpr std::size_t axis_count = 3;
inline constexpr std::size_t faces_per_axis = 2;

using AxisLeakage = std::array<Eigen::Vector2d, axis_count>;    // L_u per axis, per group
using AxisTransverse = std::array<Eigen::Vector2d, axis_count>; // ℓ̄_u per axis, per group
using AxisShapes = std::array<TransverseShape, axis_count>;     // ρ1, ρ2 per axis, per group
using AxisResponses = std::array<std::optional<NodeResponse>, axis_count>;

// Candidate D̂ of the face-groups solved in this update; `set` marks the slots with a candidate
// (one byte per slot: blocks write neighbouring slots, and packed bits would share words).
// `skipped` is the count of face-groups left out, folded from the blocks in block order.
struct Candidates {
    std::vector<double> value;
    std::vector<std::uint8_t> set;
    std::int64_t skipped = 0;
};

// Cell indices (i, j, k) of a position of the row-major map [z][y][x], x fastest.
[[nodiscard]] std::array<std::size_t, 3> cell_of(const ReactorDescription& reactor,
                                                 std::size_t position) {
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    return {position % nx, (position / nx) % ny, position / (nx * ny)};
}

// Widths along axis 0 (x), 1 (y) or 2 (z).
[[nodiscard]] const std::vector<double>& widths_along(const ReactorDescription& reactor,
                                                      std::size_t axis) {
    if (axis == 0) {
        return reactor.width_x_cm;
    }
    if (axis == 1) {
        return reactor.width_y_cm;
    }
    return reactor.width_z_cm;
}

// Width h_u of node `node` along `axis` (cm).
[[nodiscard]] double node_width_cm(const ReactorDescription& reactor, std::size_t node,
                                   std::size_t axis) {
    const std::array<std::size_t, 3> cell = cell_of(reactor, reactor.node_positions[node]);
    return widths_along(reactor, axis)[cell[axis]];
}

[[nodiscard]] Face face_of(std::size_t axis, bool plus) {
    const std::size_t index = (axis * faces_per_axis) + (plus ? 1U : 0U);
    return static_cast<Face>(index);
}

// Index of group `group` of face `face` in NodeCrossSections::discontinuity_factor.
[[nodiscard]] std::size_t factor_index(Face face, std::size_t group) {
    return (static_cast<std::size_t>(face) * energy_group_count) + group;
}

// The factor matrix of face `face` (TM Eq. (5.29)).
[[nodiscard]] Eigen::Matrix2d factor_of(const NodeCrossSections& xs, Face face) {
    Eigen::Matrix2d factor = Eigen::Matrix2d::Zero();
    factor(0, 0) = xs.discontinuity_factor[factor_index(face, 0)];
    factor(1, 1) = xs.discontinuity_factor[factor_index(face, 1)];
    factor(1, 0) = xs.thermal_factor_from_fast[static_cast<std::size_t>(face)];
    return factor;
}

// Node-averaged flux φ̄ of node `node` (cm^-2 s^-1), one entry per group.
[[nodiscard]] Eigen::Vector2d average_flux_of(std::span<const double> flux, std::size_t node) {
    return {flux[unknown_index(node, 0)], flux[unknown_index(node, 1)]};
}

// Step 4.1: L_u = (J_u+ − J_u−) / h_u (TM Eq. (3.9)) of node `node` per axis and group, on the
// D̂ of `coupling` as it stands; nothing is changed here.
[[nodiscard]] AxisLeakage leakage_of_node(const ReactorDescription& reactor,
                                          const CmfdCoupling& coupling,
                                          std::span<const double> flux, std::size_t node) {
    AxisLeakage leakage{};
    for (std::size_t axis = 0; axis < axis_count; ++axis) {
        const double h_cm = node_width_cm(reactor, node, axis);
        NTS_ASSERT(h_cm > 0.0, "node widths must be positive");
        Eigen::Vector2d leak = Eigen::Vector2d::Zero();
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            const double current_plus =
                face_current(coupling, flux, node, face_of(axis, true), group);
            const double current_minus =
                face_current(coupling, flux, node, face_of(axis, false), group);
            leak[static_cast<Eigen::Index>(group)] = (current_plus - current_minus) / h_cm;
        }
        leakage[axis] = leak;
    }
    return leakage;
}

// TM Eq. (5.4): ℓ̄_u of a node is the sum of L over the directions other than u.
[[nodiscard]] AxisTransverse transverse_of(const AxisLeakage& leakage) {
    AxisTransverse transverse{Eigen::Vector2d::Zero(), Eigen::Vector2d::Zero(),
                              Eigen::Vector2d::Zero()};
    for (std::size_t axis = 0; axis < axis_count; ++axis) {
        for (std::size_t other = 0; other < axis_count; ++other) {
            if (other != axis) {
                transverse[axis] += leakage[other];
            }
        }
    }
    return transverse;
}

// The neighbour of `node` along `axis` on the minus or plus side (TM Eq. (5.5)): its ℓ̄ along the
// same direction and r± = h±/h. A face without neighbour is a missing neighbour (O7).
[[nodiscard]] NeighbourLeakage neighbour_leakage(const ReactorDescription& reactor,
                                                 const CmfdCoupling& coupling,
                                                 const std::vector<AxisTransverse>& transverse,
                                                 std::size_t node, std::size_t axis, bool plus) {
    const NodeFace& face = coupling.faces[node][static_cast<std::size_t>(face_of(axis, plus))];
    if (face.neighbour < 0) {
        return missing_neighbour_leakage(transverse[node][axis], face.albedo);
    }
    const auto other = static_cast<std::size_t>(face.neighbour);
    return NeighbourLeakage{.average = transverse[other][axis],
                            .width_ratio = node_width_cm(reactor, other, axis) /
                                           node_width_cm(reactor, node, axis)};
}

// TM Eqs. (5.4)–(5.6) for every direction of `node`. The flat option keeps ρ1 = ρ2 = 0.
[[nodiscard]] AxisShapes shapes_of(const ReactorDescription& reactor, const CmfdCoupling& coupling,
                                   const SolverOptions& options,
                                   const std::vector<AxisTransverse>& transverse,
                                   std::size_t node) {
    AxisShapes shapes{};
    if (options.transverse_leakage == TransverseLeakage::flat) {
        return shapes;
    }
    for (std::size_t axis = 0; axis < axis_count; ++axis) {
        shapes[axis] =
            transverse_shape(transverse[node][axis],
                             neighbour_leakage(reactor, coupling, transverse, node, axis, false),
                             neighbour_leakage(reactor, coupling, transverse, node, axis, true));
    }
    return shapes;
}

// The kernel of node `node` for this update: TM Eq. (5.27), with the node's history of the solve
// when `history` is not empty.
[[nodiscard]] NodeKernel kernel_of_node(const SolverOptions& options, const NodeCrossSections& xs,
                                        double k_eff, std::span<NodeKernelHistory> history,
                                        std::size_t node) {
    const NodeKernel selected =
        select_kernel(options.kernel, xs, k_eff, options.kernel_switch_threshold);
    return history.empty() ? selected : settle_kernel(selected, history[node]);
}

// Step 4.2: the nodal response of node `node` along every direction by `kernel`, with the
// transverse leakage `transverse` (ℓ̄) and the ρ1, ρ2 of `shapes`.
[[nodiscard]] AxisResponses responses_of_node(const ReactorDescription& reactor, std::size_t node,
                                              const NodeCrossSections& xs, NodeKernel kernel,
                                              double k_eff, const Eigen::Vector2d& average_flux,
                                              const AxisTransverse& transverse,
                                              const AxisShapes& shapes) {
    AxisResponses responses;
    for (std::size_t axis = 0; axis < axis_count; ++axis) {
        NodeProblem problem;
        problem.width_cm = node_width_cm(reactor, node, axis);
        problem.inverse_eigenvalue = 1.0 / k_eff; // λ = 1/k_eff
        problem.average_flux = average_flux;
        problem.leakage_average = transverse[axis];
        problem.leakage_linear = shapes[axis].linear;
        problem.leakage_quadratic = shapes[axis].quadratic;
        responses[axis] = node_response(kernel, xs, problem);
    }
    return responses;
}

// Step 4.3 for one interior face, solved from the plus side of node `left` (TM Eqs. (5.23)-(5.24)
// and (4.3)). Both slots of the face receive the same candidate. Writes only the two slots of
// this face, which no other visit writes.
void add_interior_candidates(std::span<const NodeCrossSections> cross_sections,
                             std::span<const double> flux, std::size_t left, Face left_face,
                             std::size_t right, const AxisResponses& left_responses,
                             const AxisResponses& right_responses, const CmfdCoupling& coupling,
                             Candidates& candidates, std::int64_t& skipped) {
    const std::size_t axis = static_cast<std::size_t>(left_face) / faces_per_axis;
    const Face right_face = face_of(axis, false);
    const std::optional<NodeResponse>& response_left = left_responses[axis];
    const std::optional<NodeResponse>& response_right = right_responses[axis];
    constexpr auto both_groups = static_cast<std::int64_t>(energy_group_count);
    if (!response_left || !response_right) {
        skipped += both_groups;
        return;
    }
    const std::optional<Eigen::Vector2d> current = interface_current(
        *response_left, *response_right, factor_of(cross_sections[left], left_face),
        factor_of(cross_sections[right], right_face));
    if (!current) {
        skipped += both_groups;
        return;
    }
    const Eigen::Vector2d phi_left = average_flux_of(flux, left);
    const Eigen::Vector2d phi_right = average_flux_of(flux, right);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        if (phi_left[g] + phi_right[g] <= 0.0) {
            ++skipped;
            continue;
        }
        const std::size_t slot_left = face_slot(left, left_face, group);
        const std::size_t slot_right = face_slot(right, right_face, group);
        // TM Eq. (4.3).
        const double value = interior_coupling_correction(
            (*current)[g], coupling.d_tilde[slot_left], phi_left[g], phi_right[g]);
        candidates.value[slot_left] = value;
        candidates.value[slot_right] = value;
        candidates.set[slot_left] = 1;
        candidates.set[slot_right] = 1;
    }
}

// Step 4.4 for one face without neighbour (TM Eqs. (5.25)-(5.26)).
void add_boundary_candidates(std::span<const NodeCrossSections> cross_sections,
                             std::span<const double> flux, std::size_t node, Face face,
                             const AxisResponses& responses, const CmfdCoupling& coupling,
                             Candidates& candidates, std::int64_t& skipped) {
    const NodeFace& node_face = coupling.faces[node][static_cast<std::size_t>(face)];
    constexpr auto both_groups = static_cast<std::int64_t>(energy_group_count);
    // Zero albedo in both groups is reflective: no solve, not counted, and D̂ goes to 0 (TM §4.2),
    // relaxed as every update. D̂ is zero there already unless the face takes the library's albedo
    // and that has just become zero.
    if (node_face.albedo[0] == 0.0 && node_face.albedo[1] == 0.0) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            const std::size_t slot = face_slot(node, face, group);
            if (coupling.d_hat[slot] != 0.0) {
                candidates.value[slot] = 0.0;
                candidates.set[slot] = 1;
            }
        }
        return;
    }
    const auto face_index = static_cast<std::size_t>(face);
    const std::size_t axis = face_index / faces_per_axis;
    const bool plus = (face_index % faces_per_axis) == 1;
    const FaceSide side = plus ? FaceSide::plus : FaceSide::minus;
    const std::optional<NodeResponse>& response = responses[axis];
    if (!response) {
        skipped += both_groups;
        return;
    }
    const std::optional<Eigen::Vector2d> current =
        boundary_current(*response, side, node_face.albedo, factor_of(cross_sections[node], face));
    if (!current) {
        skipped += both_groups;
        return;
    }
    const Eigen::Vector2d average_flux = average_flux_of(flux, node);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        if (average_flux[g] <= 0.0) {
            ++skipped;
            continue;
        }
        const std::size_t slot = face_slot(node, face, group);
        // TM Eq. (5.26).
        candidates.value[slot] = boundary_coupling_correction((*current)[g], coupling.d_tilde[slot],
                                                              average_flux[g], side);
        candidates.set[slot] = 1;
    }
}

// Step 4.3–4.4 for every node and face. An interior face is visited from its plus side only.
// Work blocks of node_block_size nodes: a visit writes the slots of its own face only (each slot
// is written by one visit), so the blocks write disjoint memory; each block counts its skipped
// face-groups separately and the counts are folded in block order.
[[nodiscard]] Candidates form_candidates(const ReactorDescription& reactor,
                                         std::span<const NodeCrossSections> cross_sections,
                                         std::span<const double> flux,
                                         const std::vector<AxisResponses>& responses,
                                         const CmfdCoupling& coupling,
                                         const Parallelism& parallelism) {
    Candidates candidates;
    candidates.value.assign(coupling.d_hat.size(), 0.0);
    candidates.set.assign(coupling.d_hat.size(), 0);
    const std::size_t node_count = reactor.node_count();
    std::vector<std::int64_t> skipped_by_block(block_count(node_count, node_block_size), 0);
    for_each_block(parallelism, skipped_by_block.size(), [&](std::size_t block) {
        const BlockRange range = block_range(block, node_count, node_block_size);
        std::int64_t& skipped = skipped_by_block[block];
        for (std::size_t node = range.begin; node < range.end; ++node) {
            for (std::size_t face_index = 0; face_index < face_count; ++face_index) {
                const Face face = static_cast<Face>(face_index);
                const bool plus = (face_index % faces_per_axis) == 1;
                const std::int64_t neighbour = coupling.faces[node][face_index].neighbour;
                if (neighbour >= 0) {
                    if (plus) {
                        add_interior_candidates(
                            cross_sections, flux, node, face, static_cast<std::size_t>(neighbour),
                            responses[node], responses[static_cast<std::size_t>(neighbour)],
                            coupling, candidates, skipped);
                    }
                    continue;
                }
                add_boundary_candidates(cross_sections, flux, node, face, responses[node], coupling,
                                        candidates, skipped);
            }
        }
    });
    for (const std::int64_t count : skipped_by_block) {
        candidates.skipped += count;
    }
    return candidates;
}

// Step 5: D̂ ← ω_D D̂_new + (1 − ω_D) D̂_old, never clipped, only in the slots with a candidate.
// Returns the largest change |D̂_applied − D̂_old|. A node's slots are the contiguous range
// [node·F·G, (node+1)·F·G) (face_slot), so a block of nodes writes only its own slots.
[[nodiscard]] double apply_candidates(const Candidates& candidates, double relaxation,
                                      CmfdCoupling& coupling, const Parallelism& parallelism) {
    constexpr std::size_t slots_per_node = face_count * energy_group_count;
    double* const d_hat = coupling.d_hat.data();
    return reduce_blocks(
        parallelism, coupling.node_count, node_block_size, 0.0,
        [&candidates, d_hat, relaxation](BlockRange range) {
            double largest_change = 0.0;
            for (std::size_t slot = range.begin * slots_per_node; slot < range.end * slots_per_node;
                 ++slot) {
                if (!candidates.set[slot]) {
                    continue;
                }
                const double old_value = d_hat[slot];
                const double applied =
                    (relaxation * candidates.value[slot]) + ((1.0 - relaxation) * old_value);
                largest_change = std::max(largest_change, std::abs(applied - old_value));
                d_hat[slot] = applied;
            }
            return largest_change;
        },
        [](double a, double b) { return std::max(a, b); });
}

// The dominance summary after an update (TM §18.4): the face-group pairs with |D̂_g| > D̃_g
// (loss_faces) and the largest |D̂_g| / D̃_g over the pairs with D̃_g > 0 (largest_ratio). An
// interior face is visited from its plus side only and counts once per group; a boundary face
// counts once per group from its own side. A pair with D̃_g = 0 has no ratio and is not counted
// in largest_ratio.
struct DominanceSummary {
    std::int64_t loss_faces = 0;
    double largest_ratio = 0.0;
};

[[nodiscard]] DominanceSummary summarize_dominance(const CmfdCoupling& coupling,
                                                   const Parallelism& parallelism) {
    return reduce_blocks(
        parallelism, coupling.node_count, node_block_size, DominanceSummary{},
        [&coupling](BlockRange range) {
            DominanceSummary summary;
            for (std::size_t node = range.begin; node < range.end; ++node) {
                for (std::size_t face_index = 0; face_index < face_count; ++face_index) {
                    const bool plus = (face_index % faces_per_axis) == 1;
                    if (coupling.faces[node][face_index].neighbour >= 0 && !plus) {
                        continue;
                    }
                    for (std::size_t group = 0; group < energy_group_count; ++group) {
                        const std::size_t slot =
                            face_slot(node, static_cast<Face>(face_index), group);
                        const double d_hat_abs = std::abs(coupling.d_hat[slot]);
                        const double d_tilde = coupling.d_tilde[slot];
                        if (d_hat_abs > d_tilde) {
                            ++summary.loss_faces;
                        }
                        if (d_tilde > 0.0) {
                            summary.largest_ratio =
                                std::max(summary.largest_ratio, d_hat_abs / d_tilde);
                        }
                    }
                }
            }
            return summary;
        },
        [](DominanceSummary a, const DominanceSummary& b) {
            return DominanceSummary{.loss_faces = a.loss_faces + b.loss_faces,
                                    .largest_ratio = std::max(a.largest_ratio, b.largest_ratio)};
        });
}

// The three-node problems of TM §8.3 of one nodal update.
class TipProblems {
public:
    TipProblems(const ReactorDescription& reactor,
                std::span<const NodeCrossSections> cross_sections, const SolverOptions& options,
                std::span<const double> flux, double k_eff, const CmfdCoupling& coupling,
                const std::vector<AxisTransverse>& transverse, CuspingState& cusping)
        : reactor_(reactor), cross_sections_(cross_sections), options_(options), flux_(flux),
          inverse_k_(1.0 / k_eff), coupling_(coupling), transverse_(transverse), cusping_(cusping) {
        for (std::size_t t = 0; t < cusping.tips.size(); ++t) {
            tip_at_.emplace(cusping.tips[t].node, t);
        }
    }

    void solve(const Parallelism& parallelism) {
        solutions_.resize(cusping_.tips.size());
        for_each_block(parallelism, solutions_.size(), [&](std::size_t t) {
            const ThreeNodeProblem problem = problem_of(cusping_.tips[t].node);
            const auto positive = [](const std::optional<ColumnNode>& node) {
                return !node || node->average_flux.minCoeff() > 0.0;
            };
            if (positive(problem.below) && positive(problem.tip) && positive(problem.above)) {
                solutions_[t] = solve_three_nodes(problem);
            }
        });
    }

    // D̂ of the two faces along z of every solved node.
    void replace(Candidates& candidates) const {
        for (std::size_t t = 0; t < solutions_.size(); ++t) {
            if (const ThreeNodeSolution* solved = solution_of(t)) {
                set(candidates, t, *solved, false);
                set(candidates, t, *solved, true);
            }
        }
    }

    // The new shapes of the nodes of the input, and the record.
    void update_shapes() {
        CuspingUpdateRecord record{.refused_nodes = 0, .largest_change = 0.0, .flux_miss = 0.0};
        std::vector<TipShape> next;
        for (std::size_t t = 0; t < cusping_.tips.size();) {
            const TipNode& tip = *cusping_.tips[t].tip;
            std::size_t end = t;
            while (end < cusping_.tips.size() && cusping_.tips[end].tip == &tip) {
                ++end;
            }
            TipShape old;
            old.node = tip.node;
            old.zones.assign(tip.zone_count, {1.0, 1.0});
            const auto kept =
                std::ranges::lower_bound(cusping_.shapes, tip.node, {}, &TipShape::node);
            if (kept != cusping_.shapes.end() && kept->node == tip.node) {
                old = *kept;
            }
            std::optional<TipShape> shape = shape_of(tip, t, end, record.flux_miss);
            if (shape) {
                record.largest_change =
                    std::max(record.largest_change, weight_change(tip, old, *shape));
            } else {
                ++record.refused_nodes;
            }
            next.push_back(shape ? std::move(*shape) : std::move(old));
            t = end;
        }
        cusping_.shapes = std::move(next);
        cusping_.last = record;
    }

private:
    [[nodiscard]] ColumnNode column_node(std::size_t node) const {
        constexpr std::size_t axis = 2;
        const TransverseShape shape =
            shapes_of(reactor_, coupling_, options_, transverse_, node)[axis];
        ColumnNode own{.height_cm = node_width_cm(reactor_, node, axis),
                       .average_flux = average_flux_of(flux_, node),
                       .leakage_average = transverse_[node][axis],
                       .leakage_linear = shape.linear,
                       .leakage_quadratic = shape.quadratic,
                       .materials = {}};
        const auto tip = tip_at_.find(node);
        if (tip == tip_at_.end()) {
            own.materials.push_back(
                {.bottom = 0.0, .top = 1.0, .cross_sections = &cross_sections_[node]});
            return own;
        }
        const TipNode& parts = *cusping_.tips[tip->second].tip;
        for (std::size_t m = 0; m < parts.segments.size(); ++m) {
            own.materials.push_back({.bottom = parts.segments[m].bottom,
                                     .top = parts.segments[m].top,
                                     .cross_sections = &parts.materials[m]});
        }
        return own;
    }

    [[nodiscard]] ThreeNodeProblem problem_of(std::size_t node) const {
        const auto across = [&](Face face) -> const NodeFace& {
            return coupling_.faces[node][static_cast<std::size_t>(face)];
        };
        ThreeNodeProblem problem{.below = std::nullopt,
                                 .tip = column_node(node),
                                 .above = std::nullopt,
                                 .albedo_below = across(Face::z_minus).albedo,
                                 .albedo_above = across(Face::z_plus).albedo,
                                 .inverse_eigenvalue = inverse_k_,
                                 .meshes = static_cast<std::size_t>(options_.cusping_meshes)};
        if (const std::int64_t below = across(Face::z_minus).neighbour; below >= 0) {
            problem.below = column_node(static_cast<std::size_t>(below));
        }
        if (const std::int64_t above = across(Face::z_plus).neighbour; above >= 0) {
            problem.above = column_node(static_cast<std::size_t>(above));
        }
        return problem;
    }

    // Null where the tip has none.
    [[nodiscard]] const ThreeNodeSolution* solution_of(std::size_t t) const {
        const std::optional<ThreeNodeSolution>& solution = solutions_[t];
        return solution ? &*solution : nullptr;
    }

    // D̂ of one face from the solution of its tip, TM Eqs. (4.3) and (5.26), with the fine mean flux
    // of its node: that belongs to the currents before the solve has converged, and is the node's
    // after.
    [[nodiscard]] double correction(const ThreeNodeSolution& solved, bool plus, std::size_t slot,
                                    std::int64_t neighbour, Eigen::Index group) const {
        const double current = (plus ? solved.current_above : solved.current_below)[group];
        const double own = solved.average_flux[group];
        if (neighbour < 0) {
            return boundary_coupling_correction(current, coupling_.d_tilde[slot], own,
                                                plus ? FaceSide::plus : FaceSide::minus);
        }
        const double far = average_flux_of(flux_, static_cast<std::size_t>(neighbour))[group];
        return interior_coupling_correction(current, coupling_.d_tilde[slot], plus ? own : far,
                                            plus ? far : own);
    }

    // The candidates of one face of tip `t`; between two nodes with tips the mean of both.
    void set(Candidates& candidates, std::size_t t, const ThreeNodeSolution& own, bool plus) const {
        const std::size_t node = cusping_.tips[t].node;
        const Face face = plus ? Face::z_plus : Face::z_minus;
        const Face opposite = plus ? Face::z_minus : Face::z_plus;
        const std::int64_t neighbour =
            coupling_.faces[node][static_cast<std::size_t>(face)].neighbour;
        const auto beside =
            neighbour < 0 ? tip_at_.end() : tip_at_.find(static_cast<std::size_t>(neighbour));
        const ThreeNodeSolution* other =
            beside == tip_at_.end() ? nullptr : solution_of(beside->second);
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            const auto i = static_cast<Eigen::Index>(g);
            const std::size_t slot = face_slot(node, face, g);
            double value = correction(own, plus, slot, neighbour, i);
            if (other != nullptr) {
                value = 0.5 * (value +
                               correction(*other, !plus, slot, static_cast<std::int64_t>(node), i));
            }
            candidates.value[slot] = value;
            candidates.set[slot] = 1;
            if (neighbour >= 0) {
                const std::size_t beyond =
                    face_slot(static_cast<std::size_t>(neighbour), opposite, g);
                candidates.value[beyond] = value;
                candidates.set[beyond] = 1;
            }
        }
    }

    // The shape of `tip` from its parts [begin, end), which have equal volumes; nullopt when one
    // of them has no solution.
    [[nodiscard]] std::optional<TipShape> shape_of(const TipNode& tip, std::size_t begin,
                                                   std::size_t end, double& flux_miss) const {
        std::vector<Eigen::Vector2d> zone(tip.zone_count + 1, Eigen::Vector2d::Zero());
        std::vector<double> height(tip.zone_count + 1, 0.0); // the last: outside the zones
        Eigen::Vector2d whole = Eigen::Vector2d::Zero();
        for (std::size_t t = begin; t < end; ++t) {
            const ThreeNodeSolution* found = solution_of(t);
            if (found == nullptr) {
                return std::nullopt;
            }
            const ThreeNodeSolution& solved = *found;
            whole += solved.average_flux;
            const Eigen::Vector2d node = average_flux_of(flux_, cusping_.tips[t].node);
            flux_miss = std::max(
                flux_miss, (solved.average_flux - node).cwiseQuotient(node).cwiseAbs().maxCoeff());
            for (std::size_t m = 0; m < tip.segments.size(); ++m) {
                const std::size_t z = place(tip, m);
                const double part = tip.segments[m].top - tip.segments[m].bottom;
                zone[z] += part * solved.material_flux[m];
                height[z] += part;
            }
        }
        whole /= static_cast<double>(end - begin);
        const auto ratio = [&](std::size_t z) -> std::array<double, energy_group_count> {
            if (height[z] == 0.0) {
                return {1.0, 1.0};
            }
            const Eigen::Vector2d mean = zone[z] / height[z];
            return {mean[0] / whole[0], mean[1] / whole[1]};
        };
        TipShape shape{.node = tip.node, .unrodded = ratio(tip.zone_count), .zones = {}};
        for (std::size_t z = 0; z < tip.zone_count; ++z) {
            shape.zones.push_back(ratio(z));
        }
        return shape;
    }

    // Where segment m counts: its zone, or behind the last one.
    [[nodiscard]] static std::size_t place(const TipNode& tip, std::size_t m) {
        return tip.segments[m].zone < 0 ? tip.zone_count
                                        : static_cast<std::size_t>(tip.segments[m].zone);
    }

    // The largest change of a material's weight between two shapes.
    [[nodiscard]] static double weight_change(const TipNode& tip, const TipShape& old,
                                              const TipShape& next) {
        const auto of = [&](const TipShape& shape, std::size_t m, std::size_t g) {
            const std::size_t z = place(tip, m);
            const double ratio = z == tip.zone_count ? shape.unrodded[g] : shape.zones[z][g];
            return (tip.segments[m].top - tip.segments[m].bottom) * ratio;
        };
        double largest = 0.0;
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            double old_sum = 0.0;
            double next_sum = 0.0;
            for (std::size_t m = 0; m < tip.segments.size(); ++m) {
                old_sum += of(old, m, g);
                next_sum += of(next, m, g);
            }
            for (std::size_t m = 0; m < tip.segments.size(); ++m) {
                largest = std::max(
                    largest, std::abs((of(next, m, g) / next_sum) - (of(old, m, g) / old_sum)));
            }
        }
        return largest;
    }

    const ReactorDescription& reactor_;
    std::span<const NodeCrossSections> cross_sections_;
    const SolverOptions& options_;
    std::span<const double> flux_;
    double inverse_k_;
    const CmfdCoupling& coupling_;
    const std::vector<AxisTransverse>& transverse_;
    CuspingState& cusping_;
    std::map<std::size_t, std::size_t> tip_at_; // by solve node: its index in the tips
    std::vector<std::optional<ThreeNodeSolution>> solutions_; // per tip
};

} // namespace

NeighbourLeakage missing_neighbour_leakage(const Eigen::Vector2d& self_average,
                                           const std::array<double, energy_group_count>& albedo) {
    NeighbourLeakage neighbour;
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        // O7: zero albedo in group g is a mirror image; otherwise the zero-leakage ghost.
        neighbour.average[g] = (albedo[group] == 0.0) ? self_average[g] : 0.0;
    }
    return neighbour;
}

TransverseShape transverse_shape(const Eigen::Vector2d& self_average, const NeighbourLeakage& minus,
                                 const NeighbourLeakage& plus) {
    // TM Eq. (5.5)
    const Eigen::Vector2d d_plus = (2.0 / (1.0 + plus.width_ratio)) * (plus.average - self_average);
    const Eigen::Vector2d d_minus =
        (2.0 / (1.0 + minus.width_ratio)) * (minus.average - self_average);
    // TM Eq. (5.6)
    const double denominator = 2.0 * (1.0 + plus.width_ratio + minus.width_ratio);
    TransverseShape shape;
    shape.linear =
        ((1.0 + (2.0 * minus.width_ratio)) * d_plus - (1.0 + (2.0 * plus.width_ratio)) * d_minus) /
        denominator;
    shape.quadratic = (d_plus + d_minus) / denominator;
    return shape;
}

NodalUpdateRecord update_coupling_corrections(
    const ReactorDescription& reactor, std::span<const NodeCrossSections> cross_sections,
    const SolverOptions& options, std::span<const double> flux, double k_eff,
    CmfdCoupling& coupling, const Parallelism& parallelism, std::span<const double> added_leakage,
    std::span<NodeKernelHistory> kernel_history, CuspingState* cusping) {
    const std::size_t node_count = reactor.node_count();
    NTS_ASSERT(options.kernel != KernelChoice::finite_difference,
               "the nodal update requires a nodal kernel");
    NTS_ASSERT(k_eff > 0.0, "k_eff must be positive for the nodal update");
    NTS_ASSERT(cross_sections.size() == node_count, "one cross-section set per node");
    NTS_ASSERT(coupling.node_count == node_count && coupling.faces.size() == node_count,
               "the coupling must be made for this reactor");
    NTS_ASSERT(flux.size() == node_count * energy_group_count, "flux size mismatch");
    NTS_ASSERT(added_leakage.empty() || added_leakage.size() == flux.size(),
               "added leakage size mismatch");
    NTS_ASSERT(kernel_history.empty() || kernel_history.size() == node_count,
               "one kernel history per node");
    for (const NodeCrossSections& xs : cross_sections) {
        for (const double factor : xs.discontinuity_factor) {
            NTS_ASSERT(std::isfinite(factor) && factor > 0.0,
                       "discontinuity factors must be finite and positive");
        }
    }

    // Steps 4.1 and 4.2: all currents on the old D̂ first, then the nodal responses. Each node
    // reads only its own faces and their neighbours' fixed values, so the nodes run in blocks.
    std::vector<AxisTransverse> transverse(node_count);
    for_each_range(parallelism, node_count, node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            transverse[node] = transverse_of(leakage_of_node(reactor, coupling, flux, node));
            if (!added_leakage.empty()) {
                for (Eigen::Vector2d& leakage : transverse[node]) {
                    leakage += average_flux_of(added_leakage, node);
                }
            }
        }
    });
    std::vector<AxisResponses> responses(node_count);
    for_each_range(parallelism, node_count, node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            const NodeKernel kernel =
                kernel_of_node(options, cross_sections[node], k_eff, kernel_history, node);
            responses[node] = responses_of_node(
                reactor, node, cross_sections[node], kernel, k_eff, average_flux_of(flux, node),
                transverse[node], shapes_of(reactor, coupling, options, transverse, node));
        }
    });

    // Steps 4.3–5: new D̂ from the responses, then the relaxed application and the dominance
    // count of the applied D̂.
    Candidates candidates =
        form_candidates(reactor, cross_sections, flux, responses, coupling, parallelism);
    if (cusping != nullptr && !cusping->tips.empty()) {
        TipProblems tips(reactor, cross_sections, options, flux, k_eff, coupling, transverse,
                         *cusping);
        tips.solve(parallelism);
        tips.replace(candidates);
        tips.update_shapes();
    }
    NodalUpdateRecord record;
    record.skipped_face_updates = candidates.skipped;
    record.largest_change =
        apply_candidates(candidates, options.coupling_relaxation, coupling, parallelism);
    const DominanceSummary dominance = summarize_dominance(coupling, parallelism);
    record.dominance_loss_faces = dominance.loss_faces;
    record.largest_coupling_correction_ratio = dominance.largest_ratio;
    return record;
}

} // namespace nts
