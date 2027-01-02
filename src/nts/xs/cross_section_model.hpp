// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The cross-section model: node data interpolated from the library at the node state
// (TM §7.1, §7.2, §7.4 steps 1 and 4), mixed at the rodded nodes (TM §8.2), with the poison data
// of TM §10 when the poison option is not none. The evaluated Σ_a is poison-free; the poison
// absorption (TM Eq. (10.9)) is added by apply_poison_absorption (nts/xs/poisons.hpp), and before
// it the neighbour correction (TM §7.6) by apply_neighbour_correction
// (nts/solve/neighbour_correction.hpp).

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/control_rods.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace nts {

// The xenon and samarium data of one node (TM §10.1, §10.4; library data L7): microscopic
// absorption cross sections per energy group (group index 0 fast) and the effective fission
// yields of I-135, Xe-135 and Pm-149 (library `fission_yield`), when the node's sets hold them.
struct PoisonData {
    std::array<double, energy_group_count> xenon_absorption_cm2{};    // σ^Xe_ag, cm^2
    std::array<double, energy_group_count> samarium_absorption_cm2{}; // σ^Sm_ag, cm^2
    std::optional<std::array<double, 3>> fission_yield;               // γ_I, γ_Xe, γ_Pm
};

// The rows of the neighbour correction's data: the corrected cross sections in the order of the
// library's coefficients, then κΣ_f1, κΣ_f2, Σ_f1 and Σ_f2, which take the coefficients of νΣ_fg.
inline constexpr std::size_t neighbour_rows = corrected_count + (2 * energy_group_count);
// g(x) of TM Eq. (7.6): the energy group whose flux each of them multiplies.
inline constexpr std::array<std::size_t, neighbour_rows> corrected_group{0, 1, 0, 0, 1, 0, 1, 0, 1};

// The data of the neighbour correction of one node (TM Eq. (7.6)), before it is applied; per row in
// the unit of its cross section.
struct NeighbourData {
    std::array<double, corrected_count> lattice_per_cm{}; // x^lat of the corrected cross sections
    // x^lat a_{x,g}: the change of x per ℓ_g.
    std::array<std::array<double, energy_group_count>, neighbour_rows> per_leakage{};
    // x^lat c_{x,u}: the change of x per s_{u,g(x)}.
    std::array<std::array<double, 2>, neighbour_rows> per_flux_slope{};
};

// The macroscopic data of one node. Group index 0 is fast. Units are cm, s and J.
struct NodeCrossSections {
    std::array<double, energy_group_count> diffusion_cm{};      // D_g, from interpolated 1/(3D_g)
    std::array<double, energy_group_count> absorption_per_cm{}; // Σ_ag
    double down_scatter_per_cm = 0.0;                           // Σ_12, effective (TM Eq. (3.5))
    std::array<double, energy_group_count> removal_per_cm{};    // Σ_r1 = Σ_a1 + Σ_12, Σ_r2 = Σ_a2
    std::array<double, energy_group_count> nu_fission_per_cm{}; // νΣ_fg
    std::array<double, energy_group_count> kappa_fission_j_per_cm{};      // κΣ_fg
    std::optional<std::array<double, energy_group_count>> fission_per_cm; // Σ_fg, when present
    std::array<double, energy_group_count> inverse_velocity_s_per_cm{};   // 1/v_g
    std::array<double, delayed_group_count> delayed_fraction{};           // β_k
    std::array<double, delayed_group_count> decay_constant_per_s{};       // λ_k
    // f_{g,face} at [face * energy_group_count + g], faces in Face order; 1 when absent.
    // From the library's `discontinuity_matrix` it is that matrix's diagonal.
    std::array<double, face_count * energy_group_count> discontinuity_factor{};
    // F_21 per face (TM Eq. (5.29)): the thermal surface flux per homogeneous fast flux; 0 unless
    // the library holds `discontinuity_matrix`.
    std::array<double, face_count> thermal_factor_from_fast{};
    // Present when the problem's poison option is not none (TM §10.5); interpolated at the node
    // state and mixed in a rodded node, σ^X_ag with w_{a,g} and the yields with w_{a,2} (TM §8.2).
    std::optional<PoisonData> poison;
    // Present with the neighbour correction when a composition taking part in the node has its
    // coefficients; in a rodded node each brings its own (TM §7.6).
    std::optional<NeighbourData> neighbour;
    // α_g of the node's own composition (library `albedo`), present when a face of the node takes
    // the boundary condition `library` (TM §4.2). A rod in the node leaves it unchanged.
    std::optional<std::array<double, energy_group_count>> library_albedo;
};

// Where a node state lies on one state axis: inside the axis range, or clamped to its first
// (below) or last (above) point (TM §7.2).
enum class ClampSide : std::uint8_t { none, below, above };

// Indexed by StateAxis; `none` for an axis the composition set does not have.
using StateClamps = std::array<ClampSide, state_axis_count>;

struct InterpolatedComposition {
    NodeCrossSections cross_sections;
    std::array<double, energy_group_count> inverse_three_diffusion_per_cm{}; // 1/(3D_g) (TM §7.1)
    StateClamps clamps{};
};

// TM Eq. (7.2): composition `composition` of `set` at `state`, multilinear over the axes of
// the set in the coordinates √T_D, ρ_m, T_m and C_B; a coordinate outside an axis is clamped
// to its nearest end point. Without poisons (`poisons` none, or the three-argument form) the
// result has no poison data. Otherwise it has: σ^Xe_ag and σ^Sm_ag interpolated like every
// quantity, and the yields when the set holds `fission_yield`. Preconditions: every entry of the
// composition is valid; no state value is NaN; with poisons, the set holds `sigma_a_Xe135` and
// `sigma_a_Sm149`.
[[nodiscard]] InterpolatedComposition
interpolate_composition(const CompositionSet& set, std::size_t composition, const NodeState& state);
[[nodiscard]] InterpolatedComposition interpolate_composition(const CompositionSet& set,
                                                              std::size_t composition,
                                                              const NodeState& state,
                                                              PoisonOption poisons);

// TM Eq. (7.2) for a quantity with any number of components, one value per component; none when the
// set lacks it.
[[nodiscard]] std::vector<double> interpolate_quantity(const CompositionSet& set, Quantity quantity,
                                                       std::size_t composition,
                                                       const NodeState& state);

// Clamp totals: [StateAxis][0] below, [StateAxis][1] above, counted over nodes.
using ClampCounts = std::array<std::array<std::size_t, 2>, state_axis_count>;

// A partly rodded node with its materials apart (TM §8.3), from the bottom up.
struct TipNode {
    std::size_t node = 0;
    std::size_t zone_count = 0; // of its bank
    std::vector<RodSegment> segments;
    std::vector<NodeCrossSections> materials; // per segment, at the node's state
};

struct CrossSectionField {
    std::vector<NodeCrossSections> nodes; // per node
    std::vector<TipNode> tips;            // with the cusping correction, in node order
    std::vector<StateClamps> clamps;      // per node
    ClampCounts clamp_counts{};
};

// The data of every node of `problem` at its node state (TM §7.4 steps 1 and 4). Every node
// carries poison data exactly when problem.input.xenon_samarium is not none; Σ_a is poison-free.
// A node with a face of kind library carries the albedo of its composition in the map at its state.
[[nodiscard]] CrossSectionField evaluate_cross_sections(const Problem& problem);

// The data of every node of `problem` at the given node states, one per node (TM §7.4 steps 1 and
// 4; the states of a coupled pass, TM §18.2 step 6). Poison data as above.
[[nodiscard]] CrossSectionField evaluate_cross_sections(const Problem& problem,
                                                        std::span<const NodeState> node_states);

// The same with the rod banks at `rod_bank_position` (steps, one per bank; ignored without banks):
// a time level of a transient. With Problem::delayed_fraction_ratio set, β_k of every input
// composition taking part is multiplied by its ratio before the mixing of a rodded node (TM §9.3).
// `shapes` are those of rod_weights.
[[nodiscard]] CrossSectionField evaluate_cross_sections(const Problem& problem,
                                                        std::span<const NodeState> node_states,
                                                        std::span<const double> rod_bank_position,
                                                        std::span<const TipShape> shapes = {});

} // namespace nts
