// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include <cstdint>

// The IAPWS Industrial Formulation 1997 for the thermodynamic properties of water and steam
// (IAPWS R7-97(2012), "IF97"): regions 1, 2 and 3, their backward equations T(p, h), and region 4
// (TM §16.1). Units: Pa, K, J kg⁻¹, kg m⁻³, m s⁻¹.
//
// These functions evaluate their equations wherever they are called and check no range, so
// that the release's verification tables can be reproduced at their own states, some of which
// lie outside the water property envelope. The envelope and its errors are in
// "nts/th/water_properties.hpp"; engine code calls that header, not this one.

namespace nts::th::if97 {

// IF97 Eq. (1): the specific gas constant of the formulation.
inline constexpr double specific_gas_constant_j_per_kg_k = 461.526;
// IF97 Eqs. (2) to (4): the critical point.
inline constexpr double critical_temperature_k = 647.096;
inline constexpr double critical_pressure_pa = 22.064e6;
inline constexpr double critical_density_kg_per_m3 = 322.0;

// The properties of one (p, T) state from a basic equation (IF97 Tables 3 and 12).
struct ThermodynamicState {
    double pressure_pa = 0.0;
    double temperature_k = 0.0;
    double specific_volume_m3_per_kg = 0.0;
    double density_kg_per_m3 = 0.0; // 1 / v
    double enthalpy_j_per_kg = 0.0;
    double internal_energy_j_per_kg = 0.0;
    double entropy_j_per_kg_k = 0.0;
    double cp_j_per_kg_k = 0.0; // isobaric heat capacity
    double cv_j_per_kg_k = 0.0; // isochoric heat capacity
    double speed_of_sound_m_per_s = 0.0;
    // (∂ρ/∂p)_T = −γ_ππ / (R T γ_π²), with γ_π and γ_ππ the full derivatives of the region's
    // dimensionless Gibbs free energy.
    double drho_dp_kg_per_m3_pa = 0.0;
};

// Region 1 (liquid), IF97 Eq. (7) with Table 2 and the relations of Table 3.
[[nodiscard]] ThermodynamicState region1(double pressure_pa, double temperature_k);

// Region 2 (vapour), IF97 Eq. (15): ideal-gas part Eq. (16) with Table 10, residual part
// Eq. (17) with Table 11, the relations of Table 12.
[[nodiscard]] ThermodynamicState region2(double pressure_pa, double temperature_k);

// Region 1 backward equation T(p, h), IF97 Eq. (11) with Table 6.
[[nodiscard]] double region1_temperature_k(double pressure_pa, double enthalpy_j_per_kg);

// Region 2 backward equations T(p, h), IF97 §6.3: subregion 2a (Eq. (22), Table 20) for
// p ≤ 4 MPa; 2b (Eq. (23), Table 21) for 4 MPa < p < 6.5467 MPa, where the B2bc line has not
// begun; from 6.5467 MPa, 2b for h ≥ b2bc_enthalpy_j_per_kg(p) and 2c (Eq. (24), Table 22)
// below it.
[[nodiscard]] double region2_temperature_k(double pressure_pa, double enthalpy_j_per_kg);

// The boundary between subregions 2b and 2c, IF97 Eq. (20) (p from h) and Eq. (21) (h from p),
// with Table 19. The line runs from 6.5467 MPa (554.485 K on the saturation line) to 100 MPa;
// Eq. (21) takes the square root of (π − n₅)/n₃ and is undefined below n₅ = 4.5258 MPa.
[[nodiscard]] double b2bc_pressure_pa(double enthalpy_j_per_kg);
[[nodiscard]] double b2bc_enthalpy_j_per_kg(double pressure_pa);

// Region 4: the saturation pressure, IF97 Eq. (30), and the saturation temperature, Eq. (31),
// with Table 34.
[[nodiscard]] double saturation_pressure_pa(double temperature_k);
[[nodiscard]] double saturation_temperature_k(double pressure_pa);

// Region 3 (dense liquid and near-critical fluid), IF97 Eq. (28) with Table 30: the dimensionless
// Helmholtz energy f(ρ, T) / (R T) in δ = ρ / ρ* and τ = T* / T, ρ* = 322 kg m⁻³, T* = 647.096 K.
// Valid for 623.15 K ≤ T ≤ 863.15 K and 16.5 MPa ≤ p ≤ 100 MPa (the release's region 3 range);
// the envelope in "nts/th/water_properties.hpp" restricts it further.
enum class Region3Branch : std::uint8_t { liquid, vapour };

// Density of the (p, T) state of region 3 on one branch: the root of p(ρ, T) = p that lies on
// the stable side of the spinodal. Below the critical temperature the liquid root lies above
// the liquid spinodal and the vapour root below the vapour spinodal, each found by bisection on
// (∂p/∂ρ)_T = 0. Above the critical temperature both branches use the single monotone root.
[[nodiscard]] double region3_density_kg_per_m3(double pressure_pa, double temperature_k,
                                               Region3Branch branch);
// Region 3 properties at (ρ, T), IF97 Eq. (28) with Table 30 and the relations of Table 3.
[[nodiscard]] ThermodynamicState region3(double density_kg_per_m3, double temperature_k);
// Region 3 properties at (p, T): the density from region3_density_kg_per_m3, then region3.
[[nodiscard]] ThermodynamicState region3_pt(double pressure_pa, double temperature_k,
                                            Region3Branch branch);

// The boundary between regions 2 and 3, IF97 Eq. (5) (p from T) and Eq. (6) (T from p) with
// Table 1. It runs from 16.5291643 MPa at 623.15 K to 100 MPa at 863.15 K.
[[nodiscard]] double b23_pressure_pa(double temperature_k);
[[nodiscard]] double b23_temperature_k(double pressure_pa);

} // namespace nts::th::if97
