// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>

// Material properties of the steady fuel rod (TM §14.7, §14.8; milestone 2 plan §3 2.3): the UO₂
// and Zircaloy conductivities, the porosity from the pellet density, and the conductivities of
// five gases with their Mason–Saxena mixture. A temperature outside a correlation's range is
// replaced by the nearest bound and flagged; the caller counts the flags. Units: K, W m⁻¹ K⁻¹,
// kg m⁻³.

namespace nts::th {

// The fuel rod's error: an input outside the contract (invalid_input) or an iteration cap reached
// (not_converged). The message names the quantity, the ring and the value. It is declared here,
// not in fuel_rod.hpp, because the material functions validate their own inputs and fuel_rod.hpp
// includes this header [OURS].
enum class FuelRodErrorKind : std::uint8_t {
    invalid_input,
    not_converged,
};

struct FuelRodError {
    FuelRodErrorKind kind = FuelRodErrorKind::invalid_input;
    std::string message;
};

// Range of the UO₂ correlation (TM §14.7): T ≤ 2670 K; above it the value at 2670 K is used.
inline constexpr double uo2_max_temperature_k = 2670.0;
// Range of the Zircaloy correlation (MATPRO-11 Eq. (B-2.1)): 300 K ≤ T ≤ 1800 K.
inline constexpr double zircaloy_min_temperature_k = 300.0;
inline constexpr double zircaloy_max_temperature_k = 1800.0;
// Range of the UO₂ heat capacity (MATPRO-11 Eq. (A-1.1)): 300 K to the melting point.
inline constexpr double uo2_heat_capacity_min_temperature_k = 300.0;
inline constexpr double uo2_heat_capacity_max_temperature_k = 3113.15;
// Range of the Zircaloy heat capacity (Kolev §17.5.1.1): the alpha phase.
inline constexpr double zircaloy_heat_capacity_min_temperature_k = 300.0;
inline constexpr double zircaloy_heat_capacity_max_temperature_k = 1090.0;
// Porosity P ∈ [0, uo2_max_porosity).
inline constexpr double uo2_max_porosity = 0.4;

// ρ_TD of UO₂ at 293.15 K, kg m⁻³ (Kolev Eq. (17.2.30)): about 10 971.14.
[[nodiscard]] double uo2_theoretical_density_kg_per_m3();

// A property value and whether its temperature lay outside the correlation's range.
struct ConductivityResult {
    double conductivity_w_per_m_k = 0.0;
    bool clamped = false;
};

// UO₂ conductivity: Kolev Eq. (17.2.34) (Fink et al.) times (1 − 2.5 P) (Eq. (17.2.36)). Above
// uo2_max_temperature_k the value at that temperature is returned and flagged. A porosity outside
// [0, uo2_max_porosity) is invalid_input. Temperature finite and > 0 (asserted).
[[nodiscard]] std::expected<ConductivityResult, FuelRodError> uo2_conductivity(double temperature_k,
                                                                               double porosity);

// Porosity P = 1 − ρ/ρ_TD (TM §14.7). A density outside (0.6 ρ_TD, ρ_TD] is invalid_input.
[[nodiscard]] std::expected<double, FuelRodError>
porosity_from_density(double pellet_density_kg_per_m3);

// UO₂ conductivity of the NEACRP benchmark (TM §14.7), in the range of its heat capacity below;
// outside it as above. Temperature finite and > 0 (asserted).
[[nodiscard]] ConductivityResult neacrp_uo2_conductivity(double temperature_k);

// Zircaloy conductivity, MATPRO-11 Eq. (B-2.1). Outside [zircaloy_min, zircaloy_max] the value at
// the nearest bound is returned and flagged. Temperature finite and > 0 (asserted).
[[nodiscard]] ConductivityResult zircaloy_conductivity(double temperature_k);

// ρ c_p and its integral H over temperature, whose zero is arbitrary (TM Eq. (14.11)). Outside the
// range ρ c_p keeps the value at the nearest bound and H continues with it.
struct HeatCapacityResult {
    double heat_capacity_j_per_m3_k = 0.0;
    double enthalpy_j_per_m3 = 0.0;
    bool clamped = false;
};

// UO₂ (TM §14.7) at the density (1 − P) ρ_TD, for a porosity in [0, uo2_max_porosity) and a
// temperature finite and > 0 (asserted).
[[nodiscard]] HeatCapacityResult uo2_heat_capacity(double temperature_k, double porosity);
// The same of the NEACRP benchmark (TM §14.7), at the same density.
[[nodiscard]] HeatCapacityResult neacrp_uo2_heat_capacity(double temperature_k, double porosity);
// Zircaloy (TM §14.7). Temperature finite and > 0 (asserted).
[[nodiscard]] HeatCapacityResult zircaloy_heat_capacity(double temperature_k);

// The gases of the fill gas, in the order of every array indexed by species.
enum class GasSpecies : std::uint8_t { helium, argon, nitrogen, xenon, krypton };
inline constexpr std::size_t gas_species_count = 5;
// Mole fractions in the GasSpecies order.
using GasMixture = std::array<double, gas_species_count>;

// λ_i = λ₀ᵢ T^{mᵢ} (Kolev Table 2.5, Allison et al. 1993). Temperature finite and > 0 (asserted).
[[nodiscard]] double gas_conductivity_w_per_m_k(GasSpecies species, double temperature_k);

// Mason–Saxena mixture, λ_mix = Σ_i y_i λ_i / (y_i + Σ_{k≠i} y_k Φ_ik) (Kolev §2.1 item (g)).
// Species with y_i = 0 contribute nothing. Mole fractions finite and ≥ 0, summing to 1 within
// 1e-12, else invalid_input.
[[nodiscard]] std::expected<double, FuelRodError>
gas_mixture_conductivity_w_per_m_k(const GasMixture& mole_fraction, double temperature_k);

} // namespace nts::th
