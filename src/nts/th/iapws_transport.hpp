// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/th/if97.hpp"

// The IAPWS transport properties in their recommended industrial form (TM §16.1): viscosity,
// IAPWS R12-08, and thermal conductivity, IAPWS R15-11, both with thermodynamic input from
// IF97. Units: K, kg m⁻³, Pa s, W m⁻¹ K⁻¹. No range is checked here; engine code calls
// "nts/th/water_properties.hpp".

namespace nts::th {

// R12-08 Eq. (10) with μ₂ = 1 (R12-08 §3, industrial use): μ = μ* μ̄₀(T̄) μ̄₁(T̄, ρ̄), Eqs. (11)
// and (12) with Tables 1 and 2.
[[nodiscard]] double viscosity_pa_s(double temperature_k, double density_kg_per_m3);

// R15-11 Eq. (15) without the critical enhancement: λ* λ̄₀(T̄) λ̄₁(T̄, ρ̄), Eqs. (16) and (17)
// with Tables 1 and 2.
[[nodiscard]] double thermal_conductivity_background_w_per_m_k(double temperature_k,
                                                               double density_kg_per_m3);

// The terms of R15-11 Eq. (15) at one IF97 state, with the critical enhancement λ₂ of R15-11
// §3.1 (industrial use): the rows of R15-11 Tables 7 and 8.
struct ThermalConductivityTerms {
    double lambda0 = 0.0;                        // λ̄₀, dimensionless, Eq. (16)
    double lambda1 = 0.0;                        // λ̄₁, dimensionless, Eq. (17)
    double lambda2_w_per_m_k = 0.0;              // λ₂ = λ* λ̄₂, Eq. (18)
    double drho_dp_reference_kg_per_m3_pa = 0.0; // (∂ρ/∂p)_T at (T_R, ρ): ζ(T̄_R, ρ̄) ρ*/p*, Eq. (25)
    double correlation_length_m = 0.0;           // ξ, Eq. (22)
    double z_function = 0.0;                     // Z(y), Eqs. (19) and (21)
    double viscosity_pa_s = 0.0;                 // μ, industrial, R12-08 §3
    double thermal_conductivity_w_per_m_k = 0.0; // λ = λ* (λ̄₀ λ̄₁ + λ̄₂)
};

[[nodiscard]] ThermalConductivityTerms
thermal_conductivity_terms(const if97::ThermodynamicState& state);

// thermal_conductivity_terms(state).thermal_conductivity_w_per_m_k.
[[nodiscard]] double thermal_conductivity_w_per_m_k(const if97::ThermodynamicState& state);

} // namespace nts::th
