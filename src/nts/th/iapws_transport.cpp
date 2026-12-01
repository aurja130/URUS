// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/iapws_transport.hpp"

#include "nts/th/if97.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>

namespace nts::th {
namespace {

// R12-08 §2.2, Eqs. (1) to (4); R15-11 §2.2, Eqs. (1) to (6).
constexpr double reference_temperature_k = 647.096;
constexpr double reference_density_kg_per_m3 = 322.0;
constexpr double reference_pressure_pa = 22.064e6;
constexpr double reference_viscosity_pa_s = 1.0e-6;
constexpr double reference_thermal_conductivity_w_per_m_k = 1.0e-3;
// R15-11 Eq. (6): the specific gas constant of R15-11 (not that of IF97), in J kg⁻¹ K⁻¹.
constexpr double r15_gas_constant_j_per_kg_k = 461.51805;

// R15-11 Table 3: critical-region constants.
constexpr double lambda_constant = 177.8514;                // Λ
constexpr double inverse_reference_wave_length_m = 0.40e-9; // q_D⁻¹
constexpr double nu = 0.630;
constexpr double gamma = 1.239;
constexpr double xi0_m = 0.13e-9;
constexpr double gamma0 = 0.06;
constexpr double reference_temperature_ratio = 1.5; // T̄_R

// R15-11 §3.4 footnote 2: the ceiling below which IF97 ζ and c̄_p are taken as computed.
constexpr double footnote_ceiling = 1.0e13;

// R15-11 Eq. (21): Z(y) = 0 below this y.
constexpr double z_cutoff_y = 1.2e-7;

// One term of a double series Σ n (x)^i (y)^j.
struct Coefficient {
    int i;
    int j;
    double n;
};

// x^n for an integer n, by repeated multiplication; a negative n gives the reciprocal.
double ipow(double x, int n) {
    double result = 1.0;
    const int count = n < 0 ? -n : n;
    for (int k = 0; k < count; ++k) {
        result *= x;
    }
    return n < 0 ? 1.0 / result : result;
}

// Σ n x^i y^j over a coefficient table.
double double_series(std::span<const Coefficient> table, double x, double y) {
    double sum = 0.0;
    for (const Coefficient& c : table) {
        sum += c.n * ipow(x, c.i) * ipow(y, c.j);
    }
    return sum;
}

// IAPWS R12-08 Table 1: coefficients H_i of Eq. (11).
constexpr std::array<double, 4> viscosity_h{1.67752, 2.20462, 0.6366564, -0.241605};

// IAPWS R12-08 Table 2: coefficients H_ij of Eq. (12); i is the power of (1/T̄ − 1), j the power
// of (ρ̄ − 1). Omitted entries are zero.
constexpr std::array<Coefficient, 21> viscosity_hij{{
    {.i = 0, .j = 0, .n = 5.20094e-1},  {.i = 1, .j = 0, .n = 8.50895e-2},
    {.i = 2, .j = 0, .n = -1.08374},    {.i = 3, .j = 0, .n = -2.89555e-1},
    {.i = 0, .j = 1, .n = 2.22531e-1},  {.i = 1, .j = 1, .n = 9.99115e-1},
    {.i = 2, .j = 1, .n = 1.88797},     {.i = 3, .j = 1, .n = 1.26613},
    {.i = 5, .j = 1, .n = 1.20573e-1},  {.i = 0, .j = 2, .n = -2.81378e-1},
    {.i = 1, .j = 2, .n = -9.06851e-1}, {.i = 2, .j = 2, .n = -7.72479e-1},
    {.i = 3, .j = 2, .n = -4.89837e-1}, {.i = 4, .j = 2, .n = -2.57040e-1},
    {.i = 0, .j = 3, .n = 1.61913e-1},  {.i = 1, .j = 3, .n = 2.57399e-1},
    {.i = 0, .j = 4, .n = -3.25372e-2}, {.i = 3, .j = 4, .n = 6.98452e-2},
    {.i = 4, .j = 5, .n = 8.72102e-3},  {.i = 3, .j = 6, .n = -4.35673e-3},
    {.i = 5, .j = 6, .n = -5.93264e-4},
}};

// IAPWS R15-11 Table 1: coefficients L_k of Eq. (16).
constexpr std::array<double, 5> conductivity_l{2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3,
                                               4.096266e-4};

// IAPWS R15-11 Table 2: coefficients L_ij of Eq. (17); i is the power of (1/T̄ − 1), j the power
// of (ρ̄ − 1). Omitted entries (i = 3, j = 4 and 5) are zero.
constexpr std::array<Coefficient, 28> conductivity_lij{{
    {.i = 0, .j = 0, .n = 1.60397357},    {.i = 0, .j = 1, .n = -0.646013523},
    {.i = 0, .j = 2, .n = 0.111443906},   {.i = 0, .j = 3, .n = 0.102997357},
    {.i = 0, .j = 4, .n = -0.0504123634}, {.i = 0, .j = 5, .n = 0.00609859258},
    {.i = 1, .j = 0, .n = 2.33771842},    {.i = 1, .j = 1, .n = -2.78843778},
    {.i = 1, .j = 2, .n = 1.53616167},    {.i = 1, .j = 3, .n = -0.463045512},
    {.i = 1, .j = 4, .n = 0.0832827019},  {.i = 1, .j = 5, .n = -0.00719201245},
    {.i = 2, .j = 0, .n = 2.19650529},    {.i = 2, .j = 1, .n = -4.54580785},
    {.i = 2, .j = 2, .n = 3.55777244},    {.i = 2, .j = 3, .n = -1.40944978},
    {.i = 2, .j = 4, .n = 0.275418278},   {.i = 2, .j = 5, .n = -0.0205938816},
    {.i = 3, .j = 0, .n = -1.21051378},   {.i = 3, .j = 1, .n = 1.60812989},
    {.i = 3, .j = 2, .n = -0.621178141},  {.i = 3, .j = 3, .n = 0.0716373224},
    {.i = 4, .j = 0, .n = -2.7203370},    {.i = 4, .j = 1, .n = 4.57586331},
    {.i = 4, .j = 2, .n = -3.18369245},   {.i = 4, .j = 3, .n = 1.11683480},
    {.i = 4, .j = 4, .n = -0.192683050},  {.i = 4, .j = 5, .n = 0.0129138420},
}};

// IAPWS R15-11 Table 6: coefficients A_ij of Eq. (25), indexed [i][j]; i is the power of ρ̄,
// j the density range of Eq. (26).
constexpr std::array<std::array<double, 5>, 6> reference_compressibility_aij{{
    {6.53786807199516, 6.52717759281799, 5.35500529896124, 1.55225959906681, 1.11999926419994},
    {-5.61149954923348, -6.30816983387575, -3.96415689925446, 0.464621290821181, 0.595748562571649},
    {3.39624167361325, 8.08379285492595, 8.91990208918795, 8.93237374861479, 9.88952565078920},
    {-2.27492629730878, -9.82240510197603, -12.0338729505790, -11.0321960061126, -10.3255051147040},
    {10.2631854662709, 12.1358413791395, 9.19494865194302, 6.16780999933360, 4.66861294457414},
    {1.97815050331519, -5.54349664571295, -2.16866274479712, -0.965458722086812,
     -0.503243546373828},
}};

// IAPWS R12-08 Eq. (11) with Table 1: the dilute-gas viscosity μ̄₀(T̄).
double viscosity_dilute_bar(double t) {
    double sum = 0.0;
    for (std::size_t i = 0; i < viscosity_h.size(); ++i) {
        sum += viscosity_h[i] / ipow(t, static_cast<int>(i));
    }
    return 100.0 * std::sqrt(t) / sum;
}

// IAPWS R12-08 Eq. (12) with Table 2: the finite-density viscosity μ̄₁(T̄, ρ̄).
double viscosity_density_bar(double t, double rho) {
    return std::exp(rho * double_series(viscosity_hij, (1.0 / t) - 1.0, rho - 1.0));
}

// IAPWS R15-11 Eq. (16) with Table 1: the dilute-gas conductivity λ̄₀(T̄).
double conductivity_dilute_bar(double t) {
    double sum = 0.0;
    for (std::size_t k = 0; k < conductivity_l.size(); ++k) {
        sum += conductivity_l[k] / ipow(t, static_cast<int>(k));
    }
    return std::sqrt(t) / sum;
}

// IAPWS R15-11 Eq. (17) with Table 2: the finite-density conductivity λ̄₁(T̄, ρ̄).
double conductivity_density_bar(double t, double rho) {
    return std::exp(rho * double_series(conductivity_lij, (1.0 / t) - 1.0, rho - 1.0));
}

// IAPWS R15-11 Eq. (26): the column j of Table 6 for a dimensionless density ρ̄.
std::size_t reference_range(double rho) {
    if (rho <= 0.310559006) {
        return 0;
    }
    if (rho <= 0.776397516) {
        return 1;
    }
    if (rho <= 1.242236025) {
        return 2;
    }
    if (rho <= 1.863354037) {
        return 3;
    }
    return 4;
}

// IAPWS R15-11 Eq. (25) with Table 6: ζ(T̄_R, ρ̄) = (∂ρ̄/∂p̄)_{T̄_R}, dimensionless.
double reference_zeta_bar(double rho) {
    const std::size_t j = reference_range(rho);
    double sum = 0.0;
    for (std::size_t i = 0; i < reference_compressibility_aij.size(); ++i) {
        sum += reference_compressibility_aij[i][j] * ipow(rho, static_cast<int>(i));
    }
    return 1.0 / sum;
}

// IAPWS R15-11 §3.4 footnote 2: a value of ζ or c̄_p from IAPWS-IF97 that is negative or
// greater than 1×10¹³ is set to 1×10¹³.
double footnote_limited(double value) {
    return (value < 0.0 || value > footnote_ceiling) ? footnote_ceiling : value;
}

// IAPWS R15-11 Eq. (19) with Eq. (21): the critical-enhancement function Z(y).
double critical_z(double y, double kappa, double rho) {
    if (y < z_cutoff_y) {
        return 0.0;
    }
    const double bracket_arctan = ((1.0 - (1.0 / kappa)) * std::atan(y)) + (y / kappa);
    const double bracket_exp = 1.0 - std::exp(-1.0 / ((1.0 / y) + (y * y / (3.0 * rho * rho))));
    return 2.0 / (std::numbers::pi * y) * (bracket_arctan - bracket_exp);
}

} // namespace

double viscosity_pa_s(double temperature_k, double density_kg_per_m3) {
    // R12-08 Eq. (10) with μ₂ = 1 (§3).
    const double t = temperature_k / reference_temperature_k;
    const double rho = density_kg_per_m3 / reference_density_kg_per_m3;
    return reference_viscosity_pa_s * viscosity_dilute_bar(t) * viscosity_density_bar(t, rho);
}

double thermal_conductivity_background_w_per_m_k(double temperature_k, double density_kg_per_m3) {
    // R15-11 Eq. (15) without λ̄₂.
    const double t = temperature_k / reference_temperature_k;
    const double rho = density_kg_per_m3 / reference_density_kg_per_m3;
    return reference_thermal_conductivity_w_per_m_k * conductivity_dilute_bar(t) *
           conductivity_density_bar(t, rho);
}

ThermalConductivityTerms thermal_conductivity_terms(const if97::ThermodynamicState& state) {
    const double t = state.temperature_k / reference_temperature_k;
    const double rho = state.density_kg_per_m3 / reference_density_kg_per_m3;

    const double lambda0 = conductivity_dilute_bar(t);
    const double lambda1 = conductivity_density_bar(t, rho);
    const double mu = viscosity_pa_s(state.temperature_k, state.density_kg_per_m3);
    const double mu_bar = mu / reference_viscosity_pa_s;

    // R15-11 Eq. (24): ζ = (∂ρ̄/∂p̄)_T from IF97, with the footnote limit.
    const double zeta = footnote_limited(state.drho_dp_kg_per_m3_pa * reference_pressure_pa /
                                         reference_density_kg_per_m3);
    const double zeta_reference = reference_zeta_bar(rho);
    // R15-11 Eq. (23); Δχ̄ < 0 is set to zero.
    const double delta_chi =
        std::max(rho * (zeta - (zeta_reference * reference_temperature_ratio / t)), 0.0);
    // R15-11 Eq. (22).
    const double xi = xi0_m * std::pow(delta_chi / gamma0, nu / gamma);
    // R15-11 Eq. (20).
    const double y = xi / inverse_reference_wave_length_m;
    const double kappa = state.cp_j_per_kg_k / state.cv_j_per_kg_k;
    const double z = critical_z(y, kappa, rho);
    // R15-11 Eq. (18) with the dimensionless c̄_p = c_p / R of Eq. (12).
    const double cp_bar = footnote_limited(state.cp_j_per_kg_k / r15_gas_constant_j_per_kg_k);
    const double lambda2_bar = lambda_constant * rho * cp_bar * t / mu_bar * z;

    ThermalConductivityTerms terms;
    terms.lambda0 = lambda0;
    terms.lambda1 = lambda1;
    terms.lambda2_w_per_m_k = reference_thermal_conductivity_w_per_m_k * lambda2_bar;
    terms.drho_dp_reference_kg_per_m3_pa =
        zeta_reference * reference_density_kg_per_m3 / reference_pressure_pa;
    terms.correlation_length_m = xi;
    terms.z_function = z;
    terms.viscosity_pa_s = mu;
    terms.thermal_conductivity_w_per_m_k =
        reference_thermal_conductivity_w_per_m_k * ((lambda0 * lambda1) + lambda2_bar);
    return terms;
}

double thermal_conductivity_w_per_m_k(const if97::ThermodynamicState& state) {
    return thermal_conductivity_terms(state).thermal_conductivity_w_per_m_k;
}

} // namespace nts::th
