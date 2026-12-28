// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The neighbour correction (TM §7.6): the state of a node among its neighbours, its leakage and the
// rise of the flux across it, and the cross sections changed for it.

#include "nts/solve/nodal_mesh.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstdint>
#include <limits>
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
    std::int64_t skipped_nodes = 0; // corrected nodes with a flux entry not positive and finite
    // The largest change of a bracket of (7.6); +inf when no update ran.
    double largest_change = std::numeric_limits<double>::infinity();
};

// ω of TM §7.6.
inline constexpr double neighbour_relaxation = 0.6;

// One update of the states of the nodes with correction data from the solve flux and k.
// `cross_sections` are those the flux was solved with, per coarse node, correction and poisons
// included. Preconditions: mesh.refined(); one state per coarse node; k_eff > 0.
[[nodiscard]] NeighbourUpdateRecord
update_neighbour_states(const NodalMesh& mesh, std::span<const NodeCrossSections> cross_sections,
                        std::span<const double> solve_flux, double k_eff,
                        std::span<NeighbourState> states);

// TM Eq. (7.6), in place, on lattice data without poisons; the removal is formed again. Call once,
// before apply_poison_absorption. No states: no correction.
void apply_neighbour_correction(std::span<NodeCrossSections> cross_sections,
                                std::span<const NeighbourState> states);

} // namespace nts
