// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/water_properties.hpp"

#include "nts/common/invariant.hpp"
#include "nts/th/iapws_transport.hpp"
#include "nts/th/if97.hpp"

#include <algorithm>
#include <cmath>
#include <expected>
#include <format>
#include <optional>

namespace nts::th {
namespace {

// The argument checks of every entry point, in the contract's order: finiteness, then the
// pressure range, then the temperature range. `describe` formats the state for the message and
// runs only when a check fails.

template <typename Describe>
std::optional<WaterStateError> check_finite(bool finite, const Describe& describe) {
    if (finite) {
        return std::nullopt;
    }
    return WaterStateError{.kind = WaterStateErrorKind::not_finite,
                           .message = std::format("{}: non-finite argument", describe())};
}

template <typename Describe>
std::optional<WaterStateError> check_pressure(double pressure_pa, const Describe& describe) {
    const double lower = envelope_min_pressure_pa();
    if (!(pressure_pa >= lower)) {
        return WaterStateError{
            .kind = WaterStateErrorKind::pressure_out_of_range,
            .message =
                std::format("{}: pressure below {:.9g} Pa, the lower limit of the water property "
                            "envelope",
                            describe(), lower)};
    }
    if (!(pressure_pa <= envelope_max_pressure_pa)) {
        return WaterStateError{
            .kind = WaterStateErrorKind::pressure_out_of_range,
            .message =
                std::format("{}: pressure above {:.9g} Pa, the upper limit of the water property "
                            "envelope",
                            describe(), envelope_max_pressure_pa)};
    }
    return std::nullopt;
}

template <typename Describe>
std::optional<WaterStateError> check_temperature(double temperature_k, const Describe& describe) {
    if (!(temperature_k >= envelope_min_temperature_k)) {
        return WaterStateError{
            .kind = WaterStateErrorKind::temperature_out_of_range,
            .message =
                std::format("{}: temperature below {:.9g} K, the lower limit of the water property "
                            "envelope",
                            describe(), envelope_min_temperature_k)};
    }
    if (!(temperature_k <= envelope_max_temperature_k)) {
        return WaterStateError{
            .kind = WaterStateErrorKind::temperature_out_of_range,
            .message =
                std::format("{}: temperature above {:.9g} K, the upper limit of the water property "
                            "envelope",
                            describe(), envelope_max_temperature_k)};
    }
    return std::nullopt;
}

// Region 1 for liquid, region 2 for vapour, at (p, T).
if97::ThermodynamicState region_state(WaterPhase phase, double pressure_pa, double temperature_k) {
    return phase == WaterPhase::liquid ? if97::region1(pressure_pa, temperature_k)
                                       : if97::region2(pressure_pa, temperature_k);
}

// Newton steps on h(p, T) of one region from the backward-equation start T (TM §16.1):
// T ← T − (h(p, T) − h) / c_p until |h(p, T) − h| ≤ enthalpy_tolerance · max(|h|, R T).
// The state returned is the one evaluated at the final T.
WaterState newton_on_enthalpy(WaterPhase phase, double pressure_pa, double enthalpy_j_per_kg,
                              double temperature_k) {
    constexpr double gas_constant = if97::specific_gas_constant_j_per_kg_k;
    int steps = 0;
    double t = temperature_k;
    for (;;) {
        const if97::ThermodynamicState s = region_state(phase, pressure_pa, t);
        const double residual = s.enthalpy_j_per_kg - enthalpy_j_per_kg;
        if (std::abs(residual) <=
            enthalpy_tolerance * std::max(std::abs(enthalpy_j_per_kg), gas_constant * t)) {
            return WaterState{.phase = phase, .properties = s, .newton_steps = steps};
        }
        t -= residual / s.cp_j_per_kg_k;
        ++steps;
        NTS_ASSERT(steps <= max_newton_steps,
                   "Newton steps on h(p, T) did not converge within max_newton_steps");
    }
}

// Region 3 liquid or vapour at (p, T), IF97 Sect. 5 (Table 30, Eqs. (28)-(29)).
if97::ThermodynamicState region3_state(WaterPhase phase, double pressure_pa, double temperature_k) {
    return if97::region3_pt(pressure_pa, temperature_k,
                            phase == WaterPhase::liquid ? if97::Region3Branch::liquid
                                                        : if97::Region3Branch::vapour);
}

// Saturated liquid and vapour at (p, T_sat): regions 1 and 2 up to the region 1/3 border, region 3
// above it.
if97::ThermodynamicState saturated_liquid(double pressure_pa, double t_sat) {
    return t_sat <= region_border_temperature_k
               ? if97::region1(pressure_pa, t_sat)
               : region3_state(WaterPhase::liquid, pressure_pa, t_sat);
}

if97::ThermodynamicState saturated_vapour(double pressure_pa, double t_sat) {
    return t_sat <= region_border_temperature_k
               ? if97::region2(pressure_pa, t_sat)
               : region3_state(WaterPhase::vapour, pressure_pa, t_sat);
}

// Newton steps on h(p, T) of region 3, T ← T − (h − h_target)/c_p, started from the linear
// extrapolation of the bracket end lo and kept in [lo.T, t_hi] by bisection. [OURS]
WaterState newton_bounded_region3(WaterPhase phase, double pressure_pa, double enthalpy_j_per_kg,
                                  const if97::ThermodynamicState& lo, double t_hi) {
    constexpr double gas_constant = if97::specific_gas_constant_j_per_kg_k;
    double bracket_lo = lo.temperature_k;
    double bracket_hi = t_hi;
    double t = std::clamp(lo.temperature_k +
                              ((enthalpy_j_per_kg - lo.enthalpy_j_per_kg) / lo.cp_j_per_kg_k),
                          bracket_lo, bracket_hi);
    int steps = 0;
    for (;;) {
        const if97::ThermodynamicState state = region3_state(phase, pressure_pa, t);
        const double residual = state.enthalpy_j_per_kg - enthalpy_j_per_kg;
        if (std::abs(residual) <=
            enthalpy_tolerance * std::max(std::abs(enthalpy_j_per_kg), gas_constant * t)) {
            return WaterState{.phase = phase, .properties = state, .newton_steps = steps};
        }
        if (residual < 0.0) {
            bracket_lo = t;
        } else {
            bracket_hi = t;
        }
        double next = t - (residual / state.cp_j_per_kg_k);
        if (next <= bracket_lo || next >= bracket_hi) {
            next = 0.5 * (bracket_lo + bracket_hi);
        }
        t = next;
        ++steps;
        NTS_ASSERT(steps <= max_newton_steps,
                   "Region 3 Newton steps on h(p, T) did not converge within max_newton_steps");
    }
}

// Liquid side of water_state_ph: region 1 up to the border temperature; above it, region 1 below
// the border enthalpy, region 3 above it, and the border state nearer in h between them. [OURS]
template <typename Describe>
std::expected<WaterState, WaterStateError> liquid_ph(double pressure_pa, double enthalpy_j_per_kg,
                                                     double t_sat, const Describe& describe) {
    const double h_min = if97::region1(pressure_pa, envelope_min_temperature_k).enthalpy_j_per_kg;
    if (enthalpy_j_per_kg < h_min) {
        return std::unexpected(WaterStateError{
            .kind = WaterStateErrorKind::enthalpy_out_of_range,
            .message =
                std::format("{}: enthalpy below {:.9g} J/kg, the liquid enthalpy at {:.9g} K, "
                            "the lower limit of the water property envelope",
                            describe(), h_min, envelope_min_temperature_k)});
    }
    if (t_sat <= region_border_temperature_k) {
        return newton_on_enthalpy(WaterPhase::liquid, pressure_pa, enthalpy_j_per_kg,
                                  if97::region1_temperature_k(pressure_pa, enthalpy_j_per_kg));
    }
    const if97::ThermodynamicState border_1 =
        if97::region1(pressure_pa, region_border_temperature_k);
    const if97::ThermodynamicState border_3 =
        region3_state(WaterPhase::liquid, pressure_pa, region_border_temperature_k);
    if (enthalpy_j_per_kg <= border_1.enthalpy_j_per_kg) {
        return newton_on_enthalpy(WaterPhase::liquid, pressure_pa, enthalpy_j_per_kg,
                                  if97::region1_temperature_k(pressure_pa, enthalpy_j_per_kg));
    }
    if (enthalpy_j_per_kg >= border_3.enthalpy_j_per_kg) {
        return newton_bounded_region3(WaterPhase::liquid, pressure_pa, enthalpy_j_per_kg, border_3,
                                      t_sat + 1.0);
    }
    const bool nearer_region1 = std::abs(enthalpy_j_per_kg - border_1.enthalpy_j_per_kg) <=
                                std::abs(enthalpy_j_per_kg - border_3.enthalpy_j_per_kg);
    return WaterState{.phase = WaterPhase::liquid,
                      .properties = nearer_region1 ? border_1 : border_3,
                      .newton_steps = 0};
}

// Vapour side of water_state_ph: region 2 up to the border temperature; above it, region 3 from
// the saturated vapour to the B23 border, region 2 above the B23 border, and the border state
// nearer in h in the gap between them. [OURS]
template <typename Describe>
std::expected<WaterState, WaterStateError> vapour_ph(double pressure_pa, double enthalpy_j_per_kg,
                                                     double t_sat, const Describe& describe) {
    const double h_max = if97::region2(pressure_pa, envelope_max_temperature_k).enthalpy_j_per_kg;
    if (enthalpy_j_per_kg > h_max) {
        return std::unexpected(WaterStateError{
            .kind = WaterStateErrorKind::enthalpy_out_of_range,
            .message =
                std::format("{}: enthalpy above {:.9g} J/kg, the vapour enthalpy at {:.9g} K, "
                            "the upper limit of the water property envelope",
                            describe(), h_max, envelope_max_temperature_k)});
    }
    if (t_sat <= region_border_temperature_k) {
        return newton_on_enthalpy(WaterPhase::vapour, pressure_pa, enthalpy_j_per_kg,
                                  if97::region2_temperature_k(pressure_pa, enthalpy_j_per_kg));
    }
    const double t_b23 = if97::b23_temperature_k(pressure_pa);
    const if97::ThermodynamicState border_3 = region3_state(WaterPhase::vapour, pressure_pa, t_b23);
    if (enthalpy_j_per_kg <= border_3.enthalpy_j_per_kg) {
        return newton_bounded_region3(WaterPhase::vapour, pressure_pa, enthalpy_j_per_kg,
                                      saturated_vapour(pressure_pa, t_sat), t_b23);
    }
    const if97::ThermodynamicState border_2 = if97::region2(pressure_pa, t_b23);
    if (enthalpy_j_per_kg >= border_2.enthalpy_j_per_kg) {
        return newton_on_enthalpy(WaterPhase::vapour, pressure_pa, enthalpy_j_per_kg,
                                  if97::region2_temperature_k(pressure_pa, enthalpy_j_per_kg));
    }
    const bool nearer_region3 = std::abs(enthalpy_j_per_kg - border_3.enthalpy_j_per_kg) <=
                                std::abs(enthalpy_j_per_kg - border_2.enthalpy_j_per_kg);
    return WaterState{.phase = WaterPhase::vapour,
                      .properties = nearer_region3 ? border_3 : border_2,
                      .newton_steps = 0};
}

} // namespace

double envelope_min_pressure_pa() {
    // IF97 Eq. (30) at the lowest envelope temperature.
    return if97::saturation_pressure_pa(envelope_min_temperature_k);
}

// TM §16.1; IF97 Eqs. (7), (15) and (30).
std::expected<WaterState, WaterStateError> water_state_pt(double pressure_pa,
                                                          double temperature_k) {
    const auto describe = [&] {
        return std::format("water state p = {:.9g} Pa, T = {:.9g} K", pressure_pa, temperature_k);
    };
    if (const auto error =
            check_finite(std::isfinite(pressure_pa) && std::isfinite(temperature_k), describe)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_pressure(pressure_pa, describe)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_temperature(temperature_k, describe)) {
        return std::unexpected(*error);
    }

    // IF97 Eq. (30): on or above the saturation pressure, the state is liquid. Up to the region 1/3
    // border temperature the states are regions 1 and 2; above it, liquid and the vapour below the
    // B23 boundary (Eq. (5)) are regions 3 and 2 (Sect. 5).
    if (temperature_k <= region_border_temperature_k) {
        const bool liquid = pressure_pa >= if97::saturation_pressure_pa(temperature_k);
        const WaterPhase phase = liquid ? WaterPhase::liquid : WaterPhase::vapour;
        return WaterState{.phase = phase,
                          .properties = region_state(phase, pressure_pa, temperature_k),
                          .newton_steps = 0};
    }
    if (temperature_k <= if97::critical_temperature_k &&
        pressure_pa >= if97::saturation_pressure_pa(temperature_k)) {
        return WaterState{.phase = WaterPhase::liquid,
                          .properties =
                              region3_state(WaterPhase::liquid, pressure_pa, temperature_k),
                          .newton_steps = 0};
    }
    if (pressure_pa <= if97::b23_pressure_pa(temperature_k)) {
        return WaterState{.phase = WaterPhase::vapour,
                          .properties = if97::region2(pressure_pa, temperature_k),
                          .newton_steps = 0};
    }
    return WaterState{.phase = WaterPhase::vapour,
                      .properties = region3_state(WaterPhase::vapour, pressure_pa, temperature_k),
                      .newton_steps = 0};
}

// TM §16.1; IF97 Eqs. (31), (7), (15), (11), (22)–(24), (28) and (5), (6).
std::expected<WaterState, WaterStateError> water_state_ph(double pressure_pa,
                                                          double enthalpy_j_per_kg) {
    const auto describe = [&] {
        return std::format("water state p = {:.9g} Pa, h = {:.9g} J/kg", pressure_pa,
                           enthalpy_j_per_kg);
    };
    if (const auto error = check_finite(
            std::isfinite(pressure_pa) && std::isfinite(enthalpy_j_per_kg), describe)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_pressure(pressure_pa, describe)) {
        return std::unexpected(*error);
    }

    // Saturated liquid and vapour enthalpies at p, IF97 Eq. (31) with regions 1, 2 and 3.
    const double t_sat = if97::saturation_temperature_k(pressure_pa);
    const double h_f = saturated_liquid(pressure_pa, t_sat).enthalpy_j_per_kg;
    const double h_g = saturated_vapour(pressure_pa, t_sat).enthalpy_j_per_kg;
    // Round-off band of the Newton tolerance at each saturated state, see the header.
    constexpr double gas_constant = if97::specific_gas_constant_j_per_kg_k;
    const double band_f = enthalpy_tolerance * std::max(std::abs(h_f), gas_constant * t_sat);
    const double band_g = enthalpy_tolerance * std::max(std::abs(h_g), gas_constant * t_sat);

    if (enthalpy_j_per_kg <= h_f + band_f) {
        return liquid_ph(pressure_pa, enthalpy_j_per_kg, t_sat, describe);
    }
    if (enthalpy_j_per_kg >= h_g - band_g) {
        return vapour_ph(pressure_pa, enthalpy_j_per_kg, t_sat, describe);
    }
    return std::unexpected(WaterStateError{
        .kind = WaterStateErrorKind::two_phase,
        .message =
            std::format("{}: enthalpy between the saturated liquid {:.9g} J/kg and the saturated "
                        "vapour {:.9g} J/kg, a two-phase mixture outside the single-phase envelope",
                        describe(), h_f, h_g)});
}

std::expected<SaturationState, WaterStateError> saturation_at(double pressure_pa) {
    const auto describe = [&] { return std::format("water state p = {:.9g} Pa", pressure_pa); };
    if (const auto error = check_finite(std::isfinite(pressure_pa), describe)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_pressure(pressure_pa, describe)) {
        return std::unexpected(*error);
    }

    const double t_sat = if97::saturation_temperature_k(pressure_pa);
    return SaturationState{.pressure_pa = pressure_pa,
                           .temperature_k = t_sat,
                           .liquid = saturated_liquid(pressure_pa, t_sat),
                           .vapour = saturated_vapour(pressure_pa, t_sat)};
}

std::expected<double, WaterStateError> saturation_pressure_at(double temperature_k) {
    const auto describe = [&] { return std::format("water state T = {:.9g} K", temperature_k); };
    if (const auto error = check_finite(std::isfinite(temperature_k), describe)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_temperature(temperature_k, describe)) {
        return std::unexpected(*error);
    }
    if (temperature_k > if97::critical_temperature_k) {
        return std::unexpected(WaterStateError{
            .kind = WaterStateErrorKind::temperature_out_of_range,
            .message = std::format("{}: temperature above the critical temperature {:.9g} K, "
                                   "no saturation pressure",
                                   describe(), if97::critical_temperature_k)});
    }
    const double p_sat = if97::saturation_pressure_pa(temperature_k);
    if (!(p_sat <= envelope_max_pressure_pa)) {
        return std::unexpected(WaterStateError{
            .kind = WaterStateErrorKind::pressure_out_of_range,
            .message = std::format("{}: saturation pressure {:.9g} Pa above {:.9g} Pa, the upper "
                                   "limit of the water property envelope",
                                   describe(), p_sat, envelope_max_pressure_pa)});
    }
    return p_sat;
}

TransportProperties transport_properties(const WaterState& state) {
    const double t = state.properties.temperature_k;
    const double rho = state.properties.density_kg_per_m3;
    return TransportProperties{.viscosity_pa_s = viscosity_pa_s(t, rho),
                               .thermal_conductivity_w_per_m_k =
                                   thermal_conductivity_w_per_m_k(state.properties)};
}

} // namespace nts::th
