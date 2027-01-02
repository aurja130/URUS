// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The neighbour correction (TM §7.6): the state of a node among its neighbours, its leakage and the
// rise of the flux across it, and the cross sections changed for it.

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <vector>

namespace nts {

// ℓ_g and s_{u,g} of TM Eq. (7.6) of one coarse node; 0 is a node among its like.
struct NeighbourState {
    std::array<double, energy_group_count> leakage_per_cm{};
    NodalMesh::FluxRise flux_rise{};
};

// The record of one update (output contract §6, `convergence/`).
struct NeighbourUpdateRecord {
    // Corrected nodes that kept their state: a flux entry not positive and finite, or a new state
    // that would leave a cross section negative or zero.
    std::int64_t skipped_nodes = 0;
    // The largest change of a bracket of (7.6); +inf when no update ran.
    double largest_change = std::numeric_limits<double>::infinity();
};

// ω of TM §7.6.
inline constexpr double neighbour_relaxation = 0.6;

// The correction of one steady solve: at every nodal-update point a new state of the neighbours is
// proposed, and accepted unless the point ends the solve, so that the states stay those of the last
// cross sections. Without the option nothing is proposed and nothing changes.
class NeighbourCorrection {
public:
    NeighbourCorrection(const SolverOptions& options, std::size_t node_count);

    // The next states from the solve flux and k. `cross_sections` are those the flux was solved
    // with, per coarse node, correction and poisons included. Preconditions: mesh.refined() and
    // k_eff > 0 with the option on. nullopt without it.
    std::optional<NeighbourUpdateRecord> propose(const NodalMesh& mesh,
                                                 std::span<const NodeCrossSections> cross_sections,
                                                 std::span<const double> solve_flux, double k_eff);
    // The last proposal skipped no node and changed no bracket by more than the tolerance; always
    // without the option.
    [[nodiscard]] bool settled() const { return settled_; }
    void accept() { states_ = proposed_; }
    // TM Eq. (7.6) with the accepted states: apply_neighbour_correction.
    void apply(CrossSectionField& field) const;
    // One per coarse node; empty without the option.
    [[nodiscard]] const std::vector<NeighbourState>& states() const { return states_; }

private:
    double tolerance_;
    std::vector<NeighbourState> states_;
    std::vector<NeighbourState> proposed_;
    bool settled_;
};

// TM Eq. (7.6), in place, on lattice data without poisons; the removal is formed again. Call once,
// before apply_poison_absorption. No states: no correction.
void apply_neighbour_correction(std::span<NodeCrossSections> cross_sections,
                                std::span<const NeighbourState> states);
// The same for the nodes of a field and the materials of its tips, each by its own data.
void apply_neighbour_correction(CrossSectionField& field, std::span<const NeighbourState> states);

} // namespace nts
