// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The time integration of the two-group kinetics equations for one node and step (TM §11.1–§11.3,
// Appendix B). No mesh, no leakage: transient.hpp assembles the core's problem from these.

#include "nts/io/nodal_library.hpp"

#include <array>

namespace nts::kinetics {

// E_0, E_1, E_2 of TM Eq. (B.1) at x >= 0: the series (B.2) below x = 0.5, the recurrences above.
[[nodiscard]] std::array<double, 3> decay_moments(double x);

// The weights Ω of TM Eq. (11.5) for one delayed group and κ = e^-x, x = λ Δt.
struct PrecursorWeights {
    double decay = 1.0;           // κ
    double before_previous = 0.0; // Ω^{n-2}
    double previous = 0.0;        // Ω^{n-1}
    double current = 0.0;         // Ω^n
};

// TM Eq. (11.5) with x = λ Δt_n and step_ratio γ = Δt_n / Δt_{n-1}. γ = 0 is the linear source of a
// first step or of a step after a jump: before_previous = 0. x = 0 (λ = 0, an empty group) gives
// κ = 1 and zero weights.
[[nodiscard]] PrecursorWeights precursor_weights(double x, double step_ratio);

// The precursor densities C_k of one node, cm^-3. An empty group (β = λ = 0) stays at 0.
using PrecursorDensities = std::array<double, delayed_group_count>;

// The equilibrium densities β_k ψ / λ_k (TM §11.4, initial conditions), 0 for an empty group.
[[nodiscard]] PrecursorDensities
equilibrium_precursors(const std::array<double, delayed_group_count>& fraction,
                       const std::array<double, delayed_group_count>& decay, double fission_source);

// The fission sources ψ = λ_0 (νΣ_f1 φ_1 + νΣ_f2 φ_2) of the two levels before the new one.
struct PastFissionSource {
    double before_previous = 0.0; // ψ^{n-2}; unused with step_ratio 0
    double previous = 0.0;        // ψ^{n-1}
};

// TM Eq. (11.6): S_d^n = known + weight ψ^n.
struct DelayedSource {
    double known = 0.0;          // S̃_d, cm^-3 s^-1
    double weight = 0.0;         // ω
    double total_fraction = 0.0; // β = Σ β_k
};

// `fraction` β_k and `decay` λ_k are those of the new level; `densities` C_k^{n-1}. The weights
// hold one entry per group, from precursor_weights with the same λ_k.
using GroupWeights = std::array<PrecursorWeights, delayed_group_count>;
[[nodiscard]] GroupWeights group_weights(const std::array<double, delayed_group_count>& decay,
                                         double step_s, double step_ratio);

[[nodiscard]] DelayedSource delayed_source(const std::array<double, delayed_group_count>& fraction,
                                           const std::array<double, delayed_group_count>& decay,
                                           const GroupWeights& weights,
                                           const PrecursorDensities& densities,
                                           const PastFissionSource& past);

// TM Eq. (11.4): C_k^n with ψ^n = `fission_source`.
[[nodiscard]] PrecursorDensities
advance_precursors(const std::array<double, delayed_group_count>& fraction,
                   const std::array<double, delayed_group_count>& decay,
                   const GroupWeights& weights, const PrecursorDensities& densities,
                   const PastFissionSource& past, double fission_source);

// The terms of TM Eq. (11.2) for one node and group.
struct ThetaTerms {
    double removal = 0.0; // 1/(θ v Δt) + α/v, added to Σ_r, cm^-1
    double source = 0.0;  // S^n, cm^-3 s^-1
};

// `flux` φ^{n-1}, `residual` R^{n-1} (TM Eq. (11.8)), `inverse_period` α (0 without the transform).
// Preconditions: 0 < theta <= 1, step_s > 0.
[[nodiscard]] ThetaTerms theta_terms(double theta, double inverse_period, double inverse_velocity,
                                     double step_s, double flux, double residual);

// α of TM Eq. (11.3) from the two previous fluxes and the step between them, limited so that
// |α| step_s <= exponent_limit; 0 when either flux is not positive or not finite (TM §11.2).
[[nodiscard]] double inverse_period(double flux, double flux_before, double step_before_s,
                                    double step_s, double exponent_limit);

} // namespace nts::kinetics
