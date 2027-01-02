// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Xenon and samarium in the steady state (TM §10.2, §10.4): the poison densities, the poison
// update of TM Eq. (10.3) and the poison absorption of TM Eq. (10.9).

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace nts {

// The poison densities, per node, atoms cm^-3 (TM §10.1). With the poison option `equilibrium`
// all four hold one entry per node; with `input` iodine and promethium are empty unless a transient
// moves the poisons (problem input contract §7: the steady state does not use them).
struct PoisonDensities {
    std::vector<double> iodine_per_cm3;     // N_I, I-135
    std::vector<double> xenon_per_cm3;      // N_Xe, Xe-135
    std::vector<double> promethium_per_cm3; // N_Pm, Pm-149
    std::vector<double> samarium_per_cm3;   // N_Sm, Sm-149
};

// The record of one poison update (TM §10.2; output contract §6 `convergence/`).
struct PoisonUpdateRecord {
    // Nodes with fission whose densities the update kept because (10.3) was undefined there.
    std::int64_t skipped_nodes = 0;
    // max over nodes with fission of |ΔN_Xe| / N_Xe,new, nodes with N_Xe,new = 0 left out (0 when
    // every one is left out); +inf when no update ran.
    double xenon_density_change = std::numeric_limits<double>::infinity();
};

// The densities at the start of an equilibrium solve: all four zero at every node (TM §10.2).
[[nodiscard]] PoisonDensities zero_poison_densities(std::size_t node_count);

// The input densities of `state` (problem input contract §7); iodine and promethium empty where the
// input has none. Precondition: xenon and samarium hold one entry per node.
[[nodiscard]] PoisonDensities input_poison_densities(const OperatingState& state);

// TM Eq. (10.3) under the rules of TM §10.2, in place, node by node. F = Σ_f1 φ_1 + Σ_f2 φ_2,
// a_X = σ^X_a1 φ_1 + σ^X_a2 φ_2, with φ the absolute flux (cm^-2 s^-1, unknown_index layout) and
// the node's Σ_f and poison data; λ from `decay_chains` (I-135, Xe-135, Pm-149, s^-1):
// N_I = γ_I F / λ_I, N_Xe = (γ_I + γ_Xe) F / (λ_Xe + a_Xe), N_Pm = γ_Pm F / λ_Pm,
// N_Sm = γ_Pm F / a_Sm. A node with Σ_f1 = Σ_f2 = 0 gets 0 in all four. A node with fission whose
// flux entries are not both positive and finite, or whose a_Sm is not positive and finite, keeps
// its densities and is counted in skipped_nodes. Returns the record of the update.
// Preconditions: every node has Σ_f and poison data with yields; absolute_flux.size() ==
// 2 * cross_sections.size(); all four density vectors hold cross_sections.size() entries.
[[nodiscard]] PoisonUpdateRecord
equilibrium_poison_update(std::span<const NodeCrossSections> cross_sections,
                          std::span<const double> absolute_flux, const DecayChains& decay_chains,
                          PoisonDensities& densities);

// The rates of a node that TM Eqs. (10.5)-(10.8) hold constant over a step: the sources γ F of
// iodine, xenon and promethium in cm^-3 s^-1 and the absorption rates a_Xe, a_Sm in s^-1.
struct PoisonRates {
    double iodine_source = 0.0;
    double xenon_source = 0.0;
    double promethium_source = 0.0;
    double xenon_absorption_per_s = 0.0;
    double samarium_absorption_per_s = 0.0;
};

// The rates of every node at the absolute flux (cm^-2 s^-1, unknown_index layout), all 0 in a node
// without fission or absorption by poisons. Preconditions: as equilibrium_poison_update.
[[nodiscard]] std::vector<PoisonRates>
poison_rates(std::span<const NodeCrossSections> cross_sections,
             std::span<const double> absolute_flux);

// The densities after `step_s` from `start`: the exact solution (10.5)-(10.8) of TM Eqs. (10.1),
// (10.2) with the rates (1 - theta) before + theta after of each node. Its limits, no absorption
// and equal decay constants, are finite. Preconditions: `start` holds all four densities, one entry
// per node like `before` and `after`; the rates are finite; step_s >= 0; 0 <= theta <= 1.
[[nodiscard]] PoisonDensities advance_poisons(const PoisonDensities& start,
                                              std::span<const PoisonRates> before,
                                              std::span<const PoisonRates> after, double theta,
                                              double step_s, const DecayChains& decay_chains);

// A time step of the poisons inside a steady solve (TM §18.7): from the densities and rates at its
// start.
struct PoisonStep {
    PoisonDensities start;
    std::vector<PoisonRates> rates_start;
    double theta = 1.0;
    double step_s = 0.0;
};

// The poison update of a steady solve: with `step` the densities after it with the rates of
// `absolute_flux` at its end, else the equilibrium of equilibrium_poison_update. A node with
// fission whose flux entries are not both positive and finite keeps its densities and is counted.
[[nodiscard]] PoisonUpdateRecord poison_update(std::span<const NodeCrossSections> cross_sections,
                                               std::span<const double> absolute_flux,
                                               const DecayChains& decay_chains,
                                               const PoisonStep* step, PoisonDensities& densities);

// TM Eq. (10.9), in place: Σ_ag ← Σ_ag + σ^Xe_ag N_Xe + σ^Sm_ag N_Sm, summed left to right, then
// the removal formed again from the new Σ_a as the cross-section model forms it (Σ_r1 = Σ_a1 +
// Σ_12, Σ_r2 = Σ_a2; TM §7.4 step 3). Call once on poison-free cross sections.
// Preconditions: every node has poison data; densities.xenon_per_cm3 and samarium_per_cm3 hold
// cross_sections.size() entries.
void apply_poison_absorption(std::span<NodeCrossSections> cross_sections,
                             const PoisonDensities& densities);
// The same for the nodes of a field and the materials of its tips.
void apply_poison_absorption(CrossSectionField& field, const PoisonDensities& densities);

} // namespace nts
