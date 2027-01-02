// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/closures.hpp"

#include "nts/common/invariant.hpp"

#include <algorithm>
#include <cmath>

namespace nts::th {
namespace {

// Laminar friction factor 64/Re (TM §16.2).
constexpr double laminar_friction_numerator = 64.0;
// Dittus–Boelter prefactor (TM Eq. (16.1)).
constexpr double dittus_boelter_prefactor = 0.023;
constexpr double dittus_boelter_reynolds_exponent = 0.8;
constexpr double dittus_boelter_prandtl_exponent = 0.4;
// Thom correlation, TM Eq. (16.2): C(p) = 1942 exp(p / 4.35 MPa).
constexpr double thom_prefactor_w_per_m2_k2 = 1942.0;
constexpr double thom_pressure_scale_pa = 4.35e6;

bool is_finite_positive(double x) {
    return std::isfinite(x) && x > 0.0;
}

bool outside_thom_range(double pressure_pa) {
    return pressure_pa < thom_min_pressure_pa || pressure_pa > thom_max_pressure_pa;
}

} // namespace

ClosureResult darcy_friction_factor(double reynolds, const FrictionLaw& law) {
    NTS_ASSERT(is_finite_positive(reynolds), "Reynolds number must be positive and finite");
    NTS_ASSERT(is_finite_positive(law.turbulent_coefficient),
               "turbulent friction coefficient must be positive and finite");
    NTS_ASSERT(is_finite_positive(law.turbulent_exponent),
               "turbulent friction exponent must be positive and finite");

    // TM §16.2: f = max(64/Re, a Re^−b).
    const double laminar_factor = laminar_friction_numerator / reynolds;
    const double turbulent_factor =
        law.turbulent_coefficient * std::pow(reynolds, -law.turbulent_exponent);
    const bool turbulent_wins = turbulent_factor > laminar_factor;
    const bool outside_range =
        reynolds < law.turbulent_min_reynolds || reynolds > law.turbulent_max_reynolds;
    return ClosureResult{.value = std::max(laminar_factor, turbulent_factor),
                         .out_of_range = turbulent_wins && outside_range};
}

double homogeneous_multiplier(double quality, double liquid_density_kg_per_m3,
                              double vapour_density_kg_per_m3) {
    NTS_ASSERT(std::isfinite(quality) && quality >= 0.0 && quality <= 1.0,
               "quality must lie in [0, 1]");
    NTS_ASSERT(is_finite_positive(liquid_density_kg_per_m3),
               "liquid density must be positive and finite");
    NTS_ASSERT(is_finite_positive(vapour_density_kg_per_m3),
               "vapour density must be positive and finite");

    // TM §16.2: Φ²_lo = 1 + x (ρ_f/ρ_g − 1).
    return 1.0 + (quality * ((liquid_density_kg_per_m3 / vapour_density_kg_per_m3) - 1.0));
}

ClosureResult dittus_boelter_coefficient(double reynolds, double prandtl,
                                         double thermal_conductivity_w_per_m_k,
                                         double hydraulic_diameter_m) {
    NTS_ASSERT(is_finite_positive(reynolds), "Reynolds number must be positive and finite");
    NTS_ASSERT(is_finite_positive(prandtl), "Prandtl number must be positive and finite");
    NTS_ASSERT(is_finite_positive(thermal_conductivity_w_per_m_k),
               "thermal conductivity must be positive and finite");
    NTS_ASSERT(is_finite_positive(hydraulic_diameter_m),
               "hydraulic diameter must be positive and finite");

    // TM Eq. (16.1): h = 0.023 (k/D_h) Re^0.8 Pr^0.4.
    const double coefficient_w_per_m2_k = dittus_boelter_prefactor *
                                          (thermal_conductivity_w_per_m_k / hydraulic_diameter_m) *
                                          std::pow(reynolds, dittus_boelter_reynolds_exponent) *
                                          std::pow(prandtl, dittus_boelter_prandtl_exponent);
    return ClosureResult{.value = coefficient_w_per_m2_k,
                         .out_of_range = reynolds <= dittus_boelter_min_reynolds};
}

ClosureResult rod_bundle_coefficient(double reynolds, double prandtl,
                                     double thermal_conductivity_w_per_m_k,
                                     double hydraulic_diameter_m, double pitch_to_diameter) {
    NTS_ASSERT(is_finite_positive(reynolds) && is_finite_positive(prandtl) &&
                   is_finite_positive(thermal_conductivity_w_per_m_k) &&
                   is_finite_positive(hydraulic_diameter_m),
               "Reynolds and Prandtl number, conductivity and hydraulic diameter must be positive");
    NTS_ASSERT(pitch_to_diameter >= rod_bundle_min_pitch_ratio &&
                   pitch_to_diameter <= rod_bundle_max_pitch_ratio,
               "the pitch over the diameter of the rods lies outside the fits");

    // TM Eq. (16.1a): Nu = max(A Re^B Pr^0.33, Nu_0).
    const double conduction =
        (-5.6605 * pitch_to_diameter * pitch_to_diameter) + (31.061 * pitch_to_diameter) - 24.473;
    const double fitted = (2.97 - (1.76 * pitch_to_diameter)) *
                          std::pow(reynolds, (0.56 * pitch_to_diameter) - 0.30) *
                          std::pow(prandtl, 0.33);
    const bool outside = reynolds < 250.0 || reynolds > 30000.0 || prandtl < 3.0 || prandtl > 9.0;
    return ClosureResult{.value = thermal_conductivity_w_per_m_k / hydraulic_diameter_m *
                                  std::max(fitted, conduction),
                         .out_of_range = outside && fitted > conduction};
}

double thom_coefficient(double pressure_pa) {
    NTS_ASSERT(is_finite_positive(pressure_pa), "pressure must be positive and finite");

    // TM Eq. (16.2): C(p) = 1942 exp(p / 4.35e6) W m⁻² K⁻².
    return thom_prefactor_w_per_m2_k2 * std::exp(pressure_pa / thom_pressure_scale_pa);
}

ClosureResult thom_heat_flux(double pressure_pa, double wall_superheat_k) {
    NTS_ASSERT(std::isfinite(wall_superheat_k), "wall superheat must be finite");

    // TM Eq. (16.2): q'' = C(p) (T_w − T_sat)² for T_w > T_sat, else 0.
    const double flux_w_per_m2 =
        wall_superheat_k > 0.0 ? thom_coefficient(pressure_pa) * wall_superheat_k * wall_superheat_k
                               : 0.0;
    return ClosureResult{.value = flux_w_per_m2, .out_of_range = outside_thom_range(pressure_pa)};
}

WallTemperature wall_temperature(const WallConditions& conditions) {
    NTS_ASSERT(std::isfinite(conditions.heat_flux_w_per_m2), "wall heat flux must be finite");
    NTS_ASSERT(std::isfinite(conditions.bulk_temperature_k) &&
                   std::isfinite(conditions.saturation_temperature_k) &&
                   std::isfinite(conditions.pressure_pa),
               "bulk, saturation temperature and pressure must be finite");

    const double bulk_k = conditions.bulk_temperature_k;
    const double saturation_k = conditions.saturation_temperature_k;
    const double heat_flux = conditions.heat_flux_w_per_m2;

    ClosureResult convective = dittus_boelter_coefficient(conditions.reynolds, conditions.prandtl,
                                                          conditions.thermal_conductivity_w_per_m_k,
                                                          conditions.hydraulic_diameter_m);

    WallTemperature result;
    result.dittus_boelter_out_of_range = convective.out_of_range;
    if (conditions.pitch_to_diameter) {
        const ClosureResult slow = rod_bundle_coefficient(
            conditions.reynolds, conditions.prandtl, conditions.thermal_conductivity_w_per_m_k,
            conditions.hydraulic_diameter_m, *conditions.pitch_to_diameter);
        if (slow.value > convective.value) {
            convective = slow;
            result.dittus_boelter_out_of_range = false;
            result.rod_bundle_out_of_range = slow.out_of_range;
        }
    }
    result.convective_coefficient_w_per_m2_k = convective.value;
    result.wall_temperature_k = bulk_k;
    result.effective_coefficient_w_per_m2_k = convective.value;
    if (heat_flux == 0.0) {
        return result;
    }

    // TM §16.3: T_c = T_b + q''/h_DB. On the convective branch the effective coefficient is h_DB
    // itself: forming q''/(T_c − T_b) would divide by zero once q''/h_DB is below half an ulp of
    // T_b, a valid input.
    const double convective_wall_k = bulk_k + (heat_flux / convective.value);
    if ((convective_wall_k <= saturation_k) || (heat_flux < 0.0)) {
        result.wall_temperature_k = convective_wall_k;
        return result;
    }
    // Boiling wall temperature T_sat + sqrt(q''/C(p)), TM Eq. (16.2) inverted.
    const double boiling_superheat_k =
        std::sqrt(heat_flux / thom_coefficient(conditions.pressure_pa));
    const double boiling_wall_k = saturation_k + boiling_superheat_k;
    result.thom_out_of_range = outside_thom_range(conditions.pressure_pa);
    result.nucleate_boiling = boiling_wall_k < convective_wall_k;
    if (!result.nucleate_boiling) {
        result.wall_temperature_k = convective_wall_k;
        return result;
    }
    // T_w − T_b = (T_sat − T_b) + sqrt(q''/C) without cancellation. A liquid bulk state in the
    // round-off band of the saturated liquid (TM §16.1) may lie above T_sat by round-off, and a
    // q'' that small leaves T_w = T_b to round-off: then the coefficient is h_DB, as at q'' = 0.
    const double wall_superheat_k = (saturation_k - bulk_k) + boiling_superheat_k;
    result.wall_temperature_k = boiling_wall_k;
    if (wall_superheat_k > 0.0) {
        result.effective_coefficient_w_per_m2_k = heat_flux / wall_superheat_k;
    }
    return result;
}

double onset_of_nucleate_boiling_heat_flux(double subcooling_k,
                                           double convective_coefficient_w_per_m2_k,
                                           double pressure_pa) {
    NTS_ASSERT(std::isfinite(subcooling_k) && subcooling_k >= 0.0,
               "subcooling must be non-negative and finite");
    NTS_ASSERT(is_finite_positive(convective_coefficient_w_per_m2_k),
               "convective coefficient must be positive and finite");

    const double h = convective_coefficient_w_per_m2_k;
    const double thom_c = thom_coefficient(pressure_pa);
    // Positive root of q''/h − √(q''/C) − ΔT_sub = 0 in s = √q'' (TM §16.3).
    const double s_w_per_m2_half =
        0.5 * h *
        ((1.0 / std::sqrt(thom_c)) + std::sqrt((1.0 / thom_c) + (4.0 * subcooling_k / h)));
    return s_w_per_m2_half * s_w_per_m2_half;
}

} // namespace nts::th
