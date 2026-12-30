// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/th/if97.hpp"

#include <cstdint>
#include <expected>
#include <string>

// Water and steam properties inside the water property envelope (TM §16.1): 273.15 K ≤ T ≤
// 673.15 K and p_sat(273.15 K) ≤ p ≤ 20 MPa, liquid or vapour. Up to the region 1/3 border
// (623.15 K) the states are IF97 regions 1 and 2; above it, liquid and the vapour above the B23
// boundary are IF97 region 3 (Sect. 5). A state outside the envelope, a non-finite argument, or a
// (p, h) state between the two saturation bounds (see water_state_ph) is an error whose
// message names the state.
// Units: Pa, K, J kg⁻¹, kg m⁻³, Pa s, W m⁻¹ K⁻¹.

namespace nts::th {

inline constexpr double envelope_min_temperature_k = 273.15;
inline constexpr double envelope_max_temperature_k = 673.15;
inline constexpr double envelope_max_pressure_pa = 20.0e6;
// The border between regions 1 and 3 (IF97 Sect. 5): above it, liquid and saturated states are
// region 3, and vapour is region 2 below the B23 boundary (Eqs. (5), (6)), region 3 above it.
inline constexpr double region_border_temperature_k = 623.15;
// p_sat(273.15 K), IF97 Eq. (30): the lowest pressure of the envelope.
[[nodiscard]] double envelope_min_pressure_pa();

// The Newton steps on h(p, T) after the backward equation stop when
// |h(p, T) − h| ≤ enthalpy_tolerance · max(|h|, R T); more than max_newton_steps steps fail an
// invariant check.
inline constexpr double enthalpy_tolerance = 1e-12;
inline constexpr int max_newton_steps = 8;

enum class WaterPhase : std::uint8_t { liquid, vapour };

struct WaterState {
    WaterPhase phase = WaterPhase::liquid;
    if97::ThermodynamicState properties;
    // Newton steps taken after the backward equation; 0 for a (p, T) state.
    int newton_steps = 0;
};

// The saturation state at one pressure: T_sat (IF97 Eq. (31)) and the saturated liquid
// (region 1) and vapour (region 2) at (p, T_sat).
struct SaturationState {
    double pressure_pa = 0.0;
    double temperature_k = 0.0;
    if97::ThermodynamicState liquid;
    if97::ThermodynamicState vapour;
};

enum class WaterStateErrorKind : std::uint8_t {
    not_finite,
    pressure_out_of_range,
    temperature_out_of_range,
    enthalpy_out_of_range,
    two_phase,
};

// Why a state was refused; the message names the state and the limit it breaks.
struct WaterStateError {
    WaterStateErrorKind kind = WaterStateErrorKind::not_finite;
    std::string message;
};

// Liquid when p ≥ p_sat(T), else vapour.
[[nodiscard]] std::expected<WaterState, WaterStateError> water_state_pt(double pressure_pa,
                                                                        double temperature_k);

// Liquid for h ≤ h_f(p) + δ_f, vapour for h ≥ h_g(p) − δ_g, where δ is the Newton tolerance
// at the saturated state, so round-off in h_f and h_g maps back to the same phase. T comes from
// the region's backward equation, then Newton steps on h(p, T) of that region. Region 3 has no
// backward equation: its Newton steps start from the border state and stay in a bracket.
// Between the two bounds: WaterStateErrorKind::two_phase.
[[nodiscard]] std::expected<WaterState, WaterStateError> water_state_ph(double pressure_pa,
                                                                        double enthalpy_j_per_kg);

[[nodiscard]] std::expected<SaturationState, WaterStateError> saturation_at(double pressure_pa);

// p_sat(T), IF97 Eq. (30), for an envelope temperature up to the critical temperature
// 647.096 K. Above it there is no saturation pressure:
// WaterStateErrorKind::temperature_out_of_range. A saturation pressure above
// envelope_max_pressure_pa is WaterStateErrorKind::pressure_out_of_range.
[[nodiscard]] std::expected<double, WaterStateError> saturation_pressure_at(double temperature_k);

struct TransportProperties {
    double viscosity_pa_s = 0.0;
    double thermal_conductivity_w_per_m_k = 0.0;
};

// Viscosity (R12-08, industrial) and thermal conductivity (R15-11, industrial) of a state
// returned by the functions above.
[[nodiscard]] TransportProperties transport_properties(const WaterState& state);

} // namespace nts::th
