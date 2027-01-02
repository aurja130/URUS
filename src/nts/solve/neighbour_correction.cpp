// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/neighbour_correction.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace nts {
namespace {

// The change of row x of the correction data in a state: x − x^lat.
double change_of(const NeighbourData& data, const NeighbourState& state, std::size_t x) {
    double change = 0.0;
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        change += data.per_leakage[x][g] * state.leakage_per_cm[g];
    }
    for (std::size_t u = 0; u < 2; ++u) {
        change += data.per_flux_slope[x][u] * state.flux_rise[u][corrected_group[x]];
    }
    return change;
}

// (1 − ω) old + ω next.
double relaxed(double old, double next) {
    return old + (neighbour_relaxation * (next - old));
}

// The relaxed state of a node with the average fluxes `fast` and `thermal` (TM §7.6): the leakage
// from its balance.
NeighbourState next_state(const NodeCrossSections& xs, double fast, double thermal, double k_eff,
                          const NodalMesh::FluxRise& rise, const NeighbourState& old) {
    const double production =
        ((xs.nu_fission_per_cm[0] * fast) + (xs.nu_fission_per_cm[1] * thermal)) / k_eff;
    NeighbourState next;
    next.leakage_per_cm = {
        relaxed(old.leakage_per_cm[0], (production / fast) - xs.removal_per_cm[0]),
        relaxed(old.leakage_per_cm[1],
                ((xs.down_scatter_per_cm * fast) / thermal) - xs.removal_per_cm[1])};
    for (std::size_t u = 0; u < 2; ++u) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            next.flux_rise[u][g] = relaxed(old.flux_rise[u][g], rise[u][g]);
        }
    }
    return next;
}

// The largest change of a bracket of (7.6) between two states, or nullopt when the new one leaves a
// cross section that is not positive.
std::optional<double> bracket_change(const NeighbourData& data, const NeighbourState& old,
                                     const NeighbourState& next) {
    double largest = 0.0;
    for (std::size_t x = 0; x < corrected_count; ++x) {
        const double lattice = data.lattice_per_cm[x];
        if (lattice <= 0.0) {
            continue;
        }
        const double change = change_of(data, next, x);
        if (lattice + change <= 0.0) {
            return std::nullopt;
        }
        largest = std::max(largest, std::abs(change - change_of(data, old, x)) / lattice);
    }
    return largest;
}

bool usable(double flux) {
    return std::isfinite(flux) && flux > 0.0;
}

} // namespace

NeighbourCorrection::NeighbourCorrection(const SolverOptions& options, std::size_t node_count)
    : tolerance_(options.neighbour_correction_tolerance),
      states_(options.neighbour_correction ? node_count : 0), proposed_(states_),
      settled_(!options.neighbour_correction) {}

std::optional<NeighbourUpdateRecord>
NeighbourCorrection::propose(const NodalMesh& mesh,
                             std::span<const NodeCrossSections> cross_sections,
                             std::span<const double> solve_flux, double k_eff) {
    if (states_.empty()) {
        return std::nullopt;
    }
    NTS_ASSERT(states_.size() == cross_sections.size(), "one state per coarse node is needed");
    NTS_ASSERT(k_eff > 0.0, "the eigenvalue must be positive");
    const std::vector<double> flux = mesh.average_flux(solve_flux);
    const std::vector<NodalMesh::FluxRise> rise = mesh.flux_rise(solve_flux, flux);
    NeighbourUpdateRecord record{.skipped_nodes = 0, .largest_change = 0.0};
    proposed_ = states_;
    for (std::size_t node = 0; node < states_.size(); ++node) {
        const NodeCrossSections& xs = cross_sections[node];
        if (!xs.neighbour) {
            continue;
        }
        const double fast = flux[node * energy_group_count];
        const double thermal = flux[(node * energy_group_count) + 1];
        if (!usable(fast) || !usable(thermal)) {
            ++record.skipped_nodes;
            continue;
        }
        const NeighbourState next = next_state(xs, fast, thermal, k_eff, rise[node], states_[node]);
        const std::optional<double> change = bracket_change(*xs.neighbour, states_[node], next);
        if (!change) {
            ++record.skipped_nodes;
            continue;
        }
        proposed_[node] = next;
        record.largest_change = std::max(record.largest_change, *change);
    }
    settled_ = record.skipped_nodes == 0 && record.largest_change <= tolerance_;
    return record;
}

void NeighbourCorrection::apply(CrossSectionField& field) const {
    apply_neighbour_correction(field, states_);
}

namespace {

void correct(NodeCrossSections& xs, const NeighbourState& state) {
    if (!xs.neighbour) {
        return;
    }
    const auto change = [&](std::size_t x) { return change_of(*xs.neighbour, state, x); };
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        xs.absorption_per_cm[g] += change(g);
        xs.nu_fission_per_cm[g] += change(3 + g);
        xs.kappa_fission_j_per_cm[g] += change(corrected_count + g);
        if (xs.fission_per_cm) {
            (*xs.fission_per_cm)[g] += change(corrected_count + energy_group_count + g);
        }
    }
    xs.down_scatter_per_cm += change(2);
    xs.removal_per_cm[0] = xs.absorption_per_cm[0] + xs.down_scatter_per_cm;
    xs.removal_per_cm[1] = xs.absorption_per_cm[1];
}

} // namespace

void apply_neighbour_correction(std::span<NodeCrossSections> cross_sections,
                                std::span<const NeighbourState> states) {
    if (states.empty()) {
        return;
    }
    NTS_ASSERT(states.size() == cross_sections.size(), "one state per coarse node is needed");
    for (std::size_t node = 0; node < states.size(); ++node) {
        correct(cross_sections[node], states[node]);
    }
}

void apply_neighbour_correction(CrossSectionField& field, std::span<const NeighbourState> states) {
    apply_neighbour_correction(std::span(field.nodes), states);
    if (states.empty()) {
        return;
    }
    for (TipNode& tip : field.tips) {
        for (NodeCrossSections& material : tip.materials) {
            correct(material, states[tip.node]);
        }
    }
}

} // namespace nts
