// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"

#include "nts/common/invariant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <string>
#include <utility>

namespace nts::th {
namespace {

// Kolev Eq. (17.2.34), Fink et al.: k = 1/(a + b T + c T²) + d T exp(−e/(f T)) at P = 0.
constexpr double fink_a = 6.8337e-2;
constexpr double fink_b = 1.6693e-4;
constexpr double fink_c = 3.1886e-8;
constexpr double fink_d = 1.2783e-1;
constexpr double fink_e_ev = 1.1608;
constexpr double boltzmann_ev_per_k = 8.6144e-5;
// Kolev Eq. (17.2.36): the porosity factor 1 − 2.5 P.
constexpr double porosity_factor_slope = 2.5;

// Kolev Eq. (17.2.30): ρ_TD = 10970 (c₁ − c₂ T − c₃ T² + c₄ T³) kg m⁻³ at T = 293.15 K.
constexpr double theoretical_density_prefactor_kg_per_m3 = 10970.0;
constexpr double theoretical_density_c1 = 1.0056;
constexpr double theoretical_density_c2 = 1.6324e-5;
constexpr double theoretical_density_c3 = 8.3281e-9;
constexpr double theoretical_density_c4 = 2.0176e-13;
constexpr double theoretical_density_reference_k = 293.15;
// The pellet density range is (0.6 ρ_TD, ρ_TD] (plan §3 2.3).
constexpr double min_density_fraction = 0.6;

// MATPRO-11 Eq. (B-2.1): k = 7.51 + 2.09e-2 T − 1.45e-5 T² + 7.67e-9 T³.
constexpr double zircaloy_c0 = 7.51;
constexpr double zircaloy_c1 = 2.09e-2;
constexpr double zircaloy_c2 = 1.45e-5;
constexpr double zircaloy_c3 = 7.67e-9;

// MATPRO-11 Eq. (A-1.1), Table A-1.I, for UO₂: c_p in J kg⁻¹ K⁻¹. Kolev's Table 17.2.1 misprints
// the Einstein temperature.
constexpr double uo2_k1 = 296.7;                  // J kg⁻¹ K⁻¹
constexpr double uo2_k2 = 2.43e-2;                // J kg⁻¹ K⁻²
constexpr double uo2_k3 = 8.745e7;                // J kg⁻¹
constexpr double uo2_einstein_k = 535.285;        // K
constexpr double uo2_defect_k = 1.577e5 / 8.3143; // E_D / R, K

// NEACRP-L-335 (Rev. 1) §2.7, UO₂: k = 1.05 + 2150/(T − 73.15) and c_p, a cubic.
constexpr double neacrp_k0 = 1.05;
constexpr double neacrp_k1 = 2150.0;
constexpr double neacrp_k2 = 73.15;
constexpr double neacrp_c0 = 162.3;
constexpr double neacrp_c1 = 0.3038;
constexpr double neacrp_c2 = -2.391e-4;
constexpr double neacrp_c3 = 6.404e-8;

// Kolev §17.5.1.1: ρ c_p = 1.673e6 + 721.6 T, J m⁻³ K⁻¹.
constexpr double zircaloy_heat_0 = 1.673e6;
constexpr double zircaloy_heat_1 = 721.6;

// Kolev Table 2.5 (Allison et al. 1993): molar mass (g mol⁻¹, only ratios enter), λ₀ (W m⁻¹ K⁻¹)
// and the exponent m of λ = λ₀ T^m. Order as GasSpecies.
struct GasProperties {
    double molar_mass = 0.0;
    double lambda0_w_per_m_k = 0.0;
    double exponent = 0.0;
};

constexpr std::array<GasProperties, gas_species_count> gas_table{{
    {.molar_mass = 4.003, .lambda0_w_per_m_k = 2.639e-3, .exponent = 0.7085},  // helium
    {.molar_mass = 39.944, .lambda0_w_per_m_k = 2.986e-4, .exponent = 0.7224}, // argon
    {.molar_mass = 28.02, .lambda0_w_per_m_k = 5.314e-4, .exponent = 0.6898},  // nitrogen
    {.molar_mass = 131.3, .lambda0_w_per_m_k = 4.351e-5, .exponent = 0.8616},  // xenon
    {.molar_mass = 83.8, .lambda0_w_per_m_k = 8.247e-5, .exponent = 0.8363},   // krypton
}};

// The mole fractions of a mixture must sum to 1 within this tolerance (plan §3 2.3).
constexpr double mole_fraction_sum_tolerance = 1e-12;

FuelRodError invalid(std::string message) {
    return FuelRodError{.kind = FuelRodErrorKind::invalid_input, .message = std::move(message)};
}

bool finite_positive(double x) {
    return std::isfinite(x) && (x > 0.0);
}

// Φ_ik of the Mason–Saxena rule as the contract writes it (Kolev §2.1 item (g); MATPRO
// NUREG/CR-5273 Vol. 4, Eq. (13.2-7)): Wilke's viscosity rule with λ in place of μ. The exponent
// (M_i/M_k)^{1/4} is the contract's.
double mason_saxena_phi(std::size_t i, std::size_t k, double lambda_i_w_per_m_k,
                        double lambda_k_w_per_m_k) {
    const double m_i = gas_table[i].molar_mass;
    const double m_k = gas_table[k].molar_mass;
    const double mass_sum = m_i + m_k;
    const double size_term =
        1.0 + ((2.41 * (m_i - m_k) * (m_i - (0.142 * m_k))) / (mass_sum * mass_sum));
    const double viscosity_term =
        1.0 + (std::sqrt(lambda_i_w_per_m_k / lambda_k_w_per_m_k) * std::pow(m_i / m_k, 0.25));
    const double denominator = (std::pow(2.0, 1.5)) * std::sqrt(1.0 + (m_i / m_k));
    return (size_term * (viscosity_term * viscosity_term)) / denominator;
}

} // namespace

double uo2_theoretical_density_kg_per_m3() {
    const double t = theoretical_density_reference_k;
    const double t2 = t * t;
    const double t3 = t2 * t;
    const double correction = theoretical_density_c1 - (theoretical_density_c2 * t) -
                              (theoretical_density_c3 * t2) + (theoretical_density_c4 * t3);
    return theoretical_density_prefactor_kg_per_m3 * correction;
}

std::expected<ConductivityResult, FuelRodError> uo2_conductivity(double temperature_k,
                                                                 double porosity) {
    NTS_ASSERT(finite_positive(temperature_k), "UO2 temperature must be finite and positive");
    if (!std::isfinite(porosity) || (porosity < 0.0) || (porosity >= uo2_max_porosity)) {
        return std::unexpected(
            invalid(std::format("UO2 porosity {:.9g} is outside [0, 0.4)", porosity)));
    }
    const bool clamped = temperature_k > uo2_max_temperature_k;
    const double t = std::min(temperature_k, uo2_max_temperature_k);
    const double denominator = fink_a + (fink_b * t) + (fink_c * t * t);
    const double exponential = std::exp(-(fink_e_ev / (boltzmann_ev_per_k * t)));
    const double dense = (1.0 / denominator) + (fink_d * t * exponential);
    const double factor = 1.0 - (porosity_factor_slope * porosity);
    return ConductivityResult{.conductivity_w_per_m_k = dense * factor, .clamped = clamped};
}

std::expected<double, FuelRodError> porosity_from_density(double pellet_density_kg_per_m3) {
    const double theoretical = uo2_theoretical_density_kg_per_m3();
    const double lower = min_density_fraction * theoretical;
    if (!std::isfinite(pellet_density_kg_per_m3) || (pellet_density_kg_per_m3 <= lower) ||
        (pellet_density_kg_per_m3 > theoretical)) {
        return std::unexpected(invalid(std::format(
            "UO2 pellet density {:.9g} kg/m3 is outside (0.6 rho_TD, rho_TD] with rho_TD = {:.9g}",
            pellet_density_kg_per_m3, theoretical)));
    }
    return 1.0 - (pellet_density_kg_per_m3 / theoretical);
}

ConductivityResult neacrp_uo2_conductivity(double temperature_k) {
    NTS_ASSERT(finite_positive(temperature_k), "UO2 temperature must be finite and positive");
    const double t = std::clamp(temperature_k, uo2_heat_capacity_min_temperature_k,
                                uo2_heat_capacity_max_temperature_k);
    return ConductivityResult{.conductivity_w_per_m_k = neacrp_k0 + (neacrp_k1 / (t - neacrp_k2)),
                              .clamped = t != temperature_k};
}

ConductivityResult zircaloy_conductivity(double temperature_k) {
    NTS_ASSERT(finite_positive(temperature_k), "Zircaloy temperature must be finite and positive");
    const bool clamped = (temperature_k < zircaloy_min_temperature_k) ||
                         (temperature_k > zircaloy_max_temperature_k);
    const double t =
        std::clamp(temperature_k, zircaloy_min_temperature_k, zircaloy_max_temperature_k);
    const double k =
        zircaloy_c0 + (zircaloy_c1 * t) - (zircaloy_c2 * t * t) + (zircaloy_c3 * t * t * t);
    return ConductivityResult{.conductivity_w_per_m_k = k, .clamped = clamped};
}

HeatCapacityResult uo2_heat_capacity(double temperature_k, double porosity) {
    NTS_ASSERT(finite_positive(temperature_k), "UO2 temperature must be finite and positive");
    NTS_ASSERT((porosity >= 0.0) && (porosity < uo2_max_porosity),
               "UO2 porosity must be in its range");
    const double t = std::clamp(temperature_k, uo2_heat_capacity_min_temperature_k,
                                uo2_heat_capacity_max_temperature_k);
    const double density = (1.0 - porosity) * uo2_theoretical_density_kg_per_m3();
    // 1/(e^{θ/T} − 1) and e^{−E_D/RT}: every term of c_p is the derivative of its term of H.
    const double occupation = 1.0 / std::expm1(uo2_einstein_k / t);
    const double defects = std::exp(-uo2_defect_k / t);
    const double ratio = uo2_einstein_k / t;
    const double specific_heat = (uo2_k1 * ratio * ratio * occupation * (occupation + 1.0)) +
                                 (uo2_k2 * t) + (uo2_k3 * uo2_defect_k * defects / (t * t));
    const double enthalpy =
        (uo2_k1 * uo2_einstein_k * occupation) + (0.5 * uo2_k2 * t * t) + (uo2_k3 * defects);
    return HeatCapacityResult{
        .heat_capacity_j_per_m3_k = density * specific_heat,
        .enthalpy_j_per_m3 = density * (enthalpy + (specific_heat * (temperature_k - t))),
        .clamped = t != temperature_k,
    };
}

HeatCapacityResult neacrp_uo2_heat_capacity(double temperature_k, double porosity) {
    NTS_ASSERT(finite_positive(temperature_k), "UO2 temperature must be finite and positive");
    NTS_ASSERT((porosity >= 0.0) && (porosity < uo2_max_porosity),
               "UO2 porosity must be in its range");
    const double t = std::clamp(temperature_k, uo2_heat_capacity_min_temperature_k,
                                uo2_heat_capacity_max_temperature_k);
    const double density = (1.0 - porosity) * uo2_theoretical_density_kg_per_m3();
    const double specific_heat =
        neacrp_c0 + (t * (neacrp_c1 + (t * (neacrp_c2 + (t * neacrp_c3)))));
    const double enthalpy =
        t *
        (neacrp_c0 + (t * ((neacrp_c1 / 2.0) + (t * ((neacrp_c2 / 3.0) + (t * neacrp_c3 / 4.0))))));
    return HeatCapacityResult{
        .heat_capacity_j_per_m3_k = density * specific_heat,
        .enthalpy_j_per_m3 = density * (enthalpy + (specific_heat * (temperature_k - t))),
        .clamped = t != temperature_k,
    };
}

HeatCapacityResult zircaloy_heat_capacity(double temperature_k) {
    NTS_ASSERT(finite_positive(temperature_k), "Zircaloy temperature must be finite and positive");
    const double t = std::clamp(temperature_k, zircaloy_heat_capacity_min_temperature_k,
                                zircaloy_heat_capacity_max_temperature_k);
    const double heat_capacity = zircaloy_heat_0 + (zircaloy_heat_1 * t);
    return HeatCapacityResult{
        .heat_capacity_j_per_m3_k = heat_capacity,
        .enthalpy_j_per_m3 = (zircaloy_heat_0 * t) + (0.5 * zircaloy_heat_1 * t * t) +
                             (heat_capacity * (temperature_k - t)),
        .clamped = t != temperature_k,
    };
}

double gas_conductivity_w_per_m_k(GasSpecies species, double temperature_k) {
    NTS_ASSERT(finite_positive(temperature_k), "gas temperature must be finite and positive");
    const GasProperties& gas = gas_table[static_cast<std::size_t>(species)];
    return gas.lambda0_w_per_m_k * std::pow(temperature_k, gas.exponent);
}

std::expected<double, FuelRodError>
gas_mixture_conductivity_w_per_m_k(const GasMixture& mole_fraction, double temperature_k) {
    NTS_ASSERT(finite_positive(temperature_k), "gas temperature must be finite and positive");
    double sum = 0.0;
    for (std::size_t i = 0; i < gas_species_count; ++i) {
        const double y = mole_fraction[i];
        if (!std::isfinite(y) || (y < 0.0)) {
            return std::unexpected(invalid(std::format(
                "gas mole fraction of species index {} is {:.9g}, not finite and non-negative", i,
                y)));
        }
        sum += y;
    }
    if (std::abs(sum - 1.0) > mole_fraction_sum_tolerance) {
        return std::unexpected(
            invalid(std::format("gas mole fractions sum to {:.17g}, not 1 within {:.0e}", sum,
                                mole_fraction_sum_tolerance)));
    }

    std::array<double, gas_species_count> lambda{};
    for (std::size_t i = 0; i < gas_species_count; ++i) {
        lambda[i] = gas_conductivity_w_per_m_k(static_cast<GasSpecies>(i), temperature_k);
    }

    double mixture = 0.0;
    for (std::size_t i = 0; i < gas_species_count; ++i) {
        const double y_i = mole_fraction[i];
        if (y_i == 0.0) {
            continue;
        }
        double denominator = y_i;
        for (std::size_t k = 0; k < gas_species_count; ++k) {
            if ((k == i) || (mole_fraction[k] == 0.0)) {
                continue;
            }
            denominator += mole_fraction[k] * mason_saxena_phi(i, k, lambda[i], lambda[k]);
        }
        mixture += (y_i * lambda[i]) / denominator;
    }
    return mixture;
}

} // namespace nts::th
