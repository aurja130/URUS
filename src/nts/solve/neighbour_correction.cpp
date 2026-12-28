// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/neighbour_correction.hpp"

#include "nts/common/invariant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

namespace nts {
namespace {

// x^lat (bracket − 1) of the corrected cross section x.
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

// (1 − ω) old + ω next, in old.
void relax(double& old, double next) {
    old += neighbour_relaxation * (next - old);
}

} // namespace

NeighbourUpdateRecord update_neighbour_states(const NodalMesh& mesh,
                                              std::span<const NodeCrossSections> cross_sections,
                                              std::span<const double> solve_flux, double k_eff,
                                              std::span<NeighbourState> states) {
    NTS_ASSERT(states.size() == cross_sections.size(), "one state per coarse node is needed");
    NTS_ASSERT(k_eff > 0.0, "the eigenvalue must be positive");
    const std::vector<double> flux = mesh.average_flux(solve_flux);
    const std::vector<NodalMesh::FluxRise> rise = mesh.flux_rise(solve_flux, flux);
    NeighbourUpdateRecord record{.skipped_nodes = 0, .largest_change = 0.0};
    for (std::size_t node = 0; node < states.size(); ++node) {
        const NodeCrossSections& xs = cross_sections[node];
        if (!xs.neighbour) {
            continue;
        }
        const double fast = flux[node * energy_group_count];
        const double thermal = flux[(node * energy_group_count) + 1];
        if (!std::isfinite(fast) || !std::isfinite(thermal) || fast <= 0.0 || thermal <= 0.0) {
            ++record.skipped_nodes;
            continue;
        }
        const NeighbourState before = states[node];
        NeighbourState& state = states[node];
        const double production =
            ((xs.nu_fission_per_cm[0] * fast) + (xs.nu_fission_per_cm[1] * thermal)) / k_eff;
        relax(state.leakage_per_cm[0], (production / fast) - xs.removal_per_cm[0]);
        relax(state.leakage_per_cm[1],
              ((xs.down_scatter_per_cm * fast) / thermal) - xs.removal_per_cm[1]);
        for (std::size_t u = 0; u < 2; ++u) {
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                relax(state.flux_rise[u][g], rise[node][u][g]);
            }
        }
        for (std::size_t x = 0; x < corrected_count; ++x) {
            const double lattice = xs.neighbour->lattice_per_cm[x];
            if (lattice > 0.0) {
                record.largest_change =
                    std::max(record.largest_change, std::abs(change_of(*xs.neighbour, state, x) -
                                                             change_of(*xs.neighbour, before, x)) /
                                                        lattice);
            }
        }
    }
    return record;
}

void apply_neighbour_correction(std::span<NodeCrossSections> cross_sections,
                                std::span<const NeighbourState> states) {
    if (states.empty()) {
        return;
    }
    NTS_ASSERT(states.size() == cross_sections.size(), "one state per coarse node is needed");
    for (std::size_t node = 0; node < states.size(); ++node) {
        NodeCrossSections& xs = cross_sections[node];
        if (!xs.neighbour) {
            continue;
        }
        const auto corrected = [&](std::size_t x) {
            return xs.neighbour->lattice_per_cm[x] + change_of(*xs.neighbour, states[node], x);
        };
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            xs.absorption_per_cm[g] = corrected(g);
            const double lattice = xs.nu_fission_per_cm[g];
            xs.nu_fission_per_cm[g] = corrected(3 + g);
            // κΣ_f and Σ_f follow νΣ_f.
            const double ratio = lattice > 0.0 ? xs.nu_fission_per_cm[g] / lattice : 1.0;
            xs.kappa_fission_j_per_cm[g] *= ratio;
            if (xs.fission_per_cm) {
                (*xs.fission_per_cm)[g] *= ratio;
            }
        }
        xs.down_scatter_per_cm = corrected(2);
        xs.removal_per_cm[0] = xs.absorption_per_cm[0] + xs.down_scatter_per_cm;
        xs.removal_per_cm[1] = xs.absorption_per_cm[1];
    }
}

} // namespace nts
