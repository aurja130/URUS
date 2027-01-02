// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Closure correlations of the channel (TM §16.2, §16.3; milestone 2 plan §3 2.2): wall
// friction, the homogeneous two-phase multiplier, Dittus–Boelter, Thom, the wall temperature
// and the onset of nucleate boiling. A flow correlation outside its stated range is evaluated
// as written and flagged (TM §16.3, "Ranges of the flow correlations"); the caller counts the
// flags. Units: Pa, K, W m⁻², W m⁻² K⁻¹, W m⁻¹ K⁻¹, m, kg m⁻³.

#include <optional>

namespace nts::th {

// The friction law f = max(64/Re, a Re^−b) (TM §16.2). The defaults are McAdams (1942)
// Eq. (9a), stated for 5000 ≤ Re ≤ 2e5; the BEAVRS input sets a = 0.204 (TM §16.2, 2.4).
struct FrictionLaw {
    double turbulent_coefficient = 0.184;
    double turbulent_exponent = 0.2;
    double turbulent_min_reynolds = 5000.0;
    double turbulent_max_reynolds = 2.0e5;
};

// One correlation value and whether it was evaluated outside its stated range.
struct ClosureResult {
    double value = 0.0;
    bool out_of_range = false;
};

// Darcy friction factor for Re > 0 (asserted, with a finite law of positive coefficients).
// Flagged iff the turbulent term is the larger and Re lies outside
// [turbulent_min_reynolds, turbulent_max_reynolds]; the laminar term is never flagged.
[[nodiscard]] ClosureResult darcy_friction_factor(double reynolds, const FrictionLaw& law);

// Homogeneous two-phase multiplier Φ²_lo = 1 + x (ρ_f/ρ_g − 1) (TM §16.2) for 0 ≤ x ≤ 1 and
// densities > 0 (asserted).
[[nodiscard]] double homogeneous_multiplier(double quality, double liquid_density_kg_per_m3,
                                            double vapour_density_kg_per_m3);

// Dittus–Boelter range: Re > 2100 (McAdams p. 168); Re ≤ this value is flagged.
inline constexpr double dittus_boelter_min_reynolds = 2100.0;

// h = 0.023 (k/D_h) Re^0.8 Pr^0.4 (TM Eq. (16.1)) for Re, Pr, k, D_h > 0 (asserted).
[[nodiscard]] ClosureResult dittus_boelter_coefficient(double reynolds, double prandtl,
                                                       double thermal_conductivity_w_per_m_k,
                                                       double hydraulic_diameter_m);

// The range of the pitch over the diameter of the rods that both fits below hold in [OURS]: theirs
// are 1.25 to 1.50 (El-Genk) and beyond (Kim and Li).
inline constexpr double rod_bundle_min_pitch_ratio = 1.25;
inline constexpr double rod_bundle_max_pitch_ratio = 1.50;

// Slow flow along a square bundle of rods: the larger of the last two terms of TM Eq. (16.1a).
// Flagged where El-Genk's fit is the larger outside Re 250 to 30,000 or Pr 3 to 9. Arguments > 0
// and the pitch ratio in its range (asserted).
[[nodiscard]] ClosureResult rod_bundle_coefficient(double reynolds, double prandtl,
                                                   double thermal_conductivity_w_per_m_k,
                                                   double hydraulic_diameter_m,
                                                   double pitch_to_diameter);

// Thom range: 750–2000 psi (Thom et al. 1965 via CTF §12.8), 1 psi = 6894.757293168 Pa.
inline constexpr double pascal_per_psi = 6894.757293168;
inline constexpr double thom_min_pressure_pa = 750.0 * pascal_per_psi;
inline constexpr double thom_max_pressure_pa = 2000.0 * pascal_per_psi;

// C(p) = 1942 exp(p/4.35e6) in W m⁻² K⁻² (TM Eq. (16.2)), for p > 0 (asserted).
[[nodiscard]] double thom_coefficient(double pressure_pa);

// q'' = C(p) (T_w − T_sat)² for T_w > T_sat, else 0 (TM Eq. (16.2)). Flagged iff p lies
// outside [thom_min_pressure_pa, thom_max_pressure_pa].
[[nodiscard]] ClosureResult thom_heat_flux(double pressure_pa, double wall_superheat_k);

// Inputs of the wall temperature: heat flux q'' (negative: a wall colder
// than the coolant), bulk and saturation temperature, pressure,
// and the Dittus–Boelter inputs of the bulk state.
struct WallConditions {
    double heat_flux_w_per_m2 = 0.0;
    double bulk_temperature_k = 0.0;
    double saturation_temperature_k = 0.0;
    double pressure_pa = 0.0;
    double reynolds = 0.0;
    double prandtl = 0.0;
    double thermal_conductivity_w_per_m_k = 0.0;
    double hydraulic_diameter_m = 0.0;
    // Of the rods; set where h_DB is not to fall below rod_bundle_coefficient.
    std::optional<double> pitch_to_diameter = std::nullopt;
};

struct WallTemperature {
    double wall_temperature_k = 0.0;
    double convective_coefficient_w_per_m2_k = 0.0; // h_DB, or the larger one of a rod bundle
    // q''/(T_w − T_b) on the boiling branch; h_DB when T_w = T_c (including q'' = 0) or when
    // T_w − T_b is not positive at round-off.
    double effective_coefficient_w_per_m2_k = 0.0;
    // The nucleate boiling temperature T_sat + √(q''/C) is below the convective T_c.
    bool nucleate_boiling = false;
    bool dittus_boelter_out_of_range = false; // where it decides, as the next one
    bool rod_bundle_out_of_range = false;
    // Set only when Thom is evaluated (T_c > T_sat).
    bool thom_out_of_range = false;
};

// TM §16.3: T_c = T_b + q''/h_DB; T_w = T_c when q'' = 0 or T_c ≤ T_sat, else
// T_w = min(T_c, T_sat + √(q''/C(p))). q'' < 0, a wall colder than the coolant: T_w = T_c. Finite
// inputs asserted.
[[nodiscard]] WallTemperature wall_temperature(const WallConditions& conditions);

// Heat flux at the onset of nucleate boiling for subcooling ΔT_sub = T_sat − T_b ≥ 0 and
// h_DB > 0 (asserted): the root of T_b + q''/h = T_sat + √(q''/C(p)), q'' = s²,
// s = (h/2)[C^−1/2 + (C⁻¹ + 4 ΔT_sub/h)^1/2] (TM §16.3).
[[nodiscard]] double onset_of_nucleate_boiling_heat_flux(double subcooling_k,
                                                         double convective_coefficient_w_per_m2_k,
                                                         double pressure_pa);

} // namespace nts::th
