// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/iapws_transport.hpp"
#include "nts/th/if97.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

constexpr double megapascal = 1.0e6;
constexpr std::size_t samples_per_range = 20;

std::string nine_digits(double x) {
    return std::format("{:.9g}", x);
}

// Points lo ... hi, both ends included, evenly spaced.
std::vector<double> linspace(double lo, double hi, std::size_t count) {
    std::vector<double> out;
    out.reserve(count);
    for (std::size_t k = 0; k < count; ++k) {
        if (k + 1 == count) {
            out.push_back(hi);
            break;
        }
        const double f = static_cast<double>(k) / static_cast<double>(count - 1);
        out.push_back(lo + (f * (hi - lo)));
    }
    return out;
}

// The result is an error of the given kind whose message contains the offending number.
template <typename T>
void expect_error(const std::expected<T, WaterStateError>& result, WaterStateErrorKind kind,
                  const std::string& offending) {
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, kind);
    EXPECT_NE(result.error().message.find(offending), std::string::npos) << result.error().message;
}

// The highest temperature whose saturation pressure is inside the envelope, to within 1e-9 K
// below T_sat(20 MPa), IF97 Eq. (31). Eqs. (30) and (31) invert each other to 1e-12 relative
// in p (the p → T_sat → p round trip), 2.0e-5 Pa here, and dp_sat/dT ≈ 2.3e5 Pa/K at
// 639 K, so p_sat at this temperature lies at least 1e-9 K × 2.3e5 Pa/K = 2.3e-4 Pa, about
// 12 times the round-off, below the envelope limit.
double saturation_temperature_at_envelope_max() {
    return if97::saturation_temperature_k(envelope_max_pressure_pa) - 1.0e-9;
}

} // namespace

TEST(WaterPropertiesTest, TemperatureEnthalpyTemperatureRoundTrip) {
    const double p_min = envelope_min_pressure_pa();
    const std::array<double, 11> pressures = {p_min,
                                              0.1 * megapascal,
                                              1.0 * megapascal,
                                              4.3 * megapascal,
                                              5.0 * megapascal,
                                              10.0 * megapascal,
                                              15.5 * megapascal,
                                              16.5 * megapascal,
                                              16.6 * megapascal,
                                              18.0 * megapascal,
                                              envelope_max_pressure_pa};
    const double gas_constant = if97::specific_gas_constant_j_per_kg_k;
    std::map<int, std::size_t> states_by_steps;
    int max_steps = 0;

    for (const double p : pressures) {
        const double t_sat = if97::saturation_temperature_k(p);
        const std::array<std::pair<double, double>, 2> ranges = {
            std::pair{envelope_min_temperature_k, t_sat - 0.01},
            std::pair{t_sat + 0.01, envelope_max_temperature_k}};
        for (const auto& [lo, hi] : ranges) {
            if (!(lo < hi)) {
                continue;
            }
            for (const double t : linspace(lo, hi, samples_per_range)) {
                const auto pt = water_state_pt(p, t);
                ASSERT_TRUE(pt.has_value()) << pt.error().message;
                const double h = pt->properties.enthalpy_j_per_kg;

                const auto ph = water_state_ph(p, h);
                ASSERT_TRUE(ph.has_value()) << ph.error().message;
                const double t_back = ph->properties.temperature_k;
                EXPECT_EQ(ph->phase, pt->phase) << "p = " << p << " T = " << t;
                EXPECT_LE(std::abs(t_back - t), 1e-8) << "p = " << p << " T = " << t;
                EXPECT_LE(std::abs(ph->properties.enthalpy_j_per_kg - h),
                          1e-12 * std::max(std::abs(h), gas_constant * t_back))
                    << "p = " << p << " T = " << t;
                EXPECT_GE(ph->newton_steps, 0);

                max_steps = std::max(max_steps, ph->newton_steps);
                ++states_by_steps[ph->newton_steps];
            }
        }
    }

    RecordProperty("max_newton_steps", std::to_string(max_steps));
    for (const auto& [steps, count] : states_by_steps) {
        RecordProperty("states_with_newton_steps_" + std::to_string(steps), std::to_string(count));
    }
}

TEST(WaterPropertiesTest, SaturationPressureRoundTrip) {
    const double p_min = envelope_min_pressure_pa();
    const double p_max = envelope_max_pressure_pa;
    const double ratio = p_max / p_min;
    constexpr std::size_t count = 50;
    for (std::size_t k = 0; k < count; ++k) {
        const double f = static_cast<double>(k) / static_cast<double>(count - 1);
        const double p = (k + 1 == count) ? p_max : p_min * std::pow(ratio, f);
        const double t_sat = if97::saturation_temperature_k(p);
        const double p_back = if97::saturation_pressure_pa(t_sat);
        EXPECT_LE(std::abs(p_back - p), 1e-12 * p) << "p = " << p << " T_sat = " << t_sat;
    }
}

TEST(WaterPropertiesTest, SaturationStatesAndSaturatedEnthalpies) {
    const std::array<double, 8> pressures = {
        17.0 * megapascal, 18.5 * megapascal, envelope_max_pressure_pa, 0.1 * megapascal,
        1.0 * megapascal,  15.5 * megapascal, 16.5 * megapascal,        envelope_min_pressure_pa()};
    for (const double p : pressures) {
        const auto sat = saturation_at(p);
        ASSERT_TRUE(sat.has_value()) << sat.error().message;
        const double t_s = sat->temperature_k;
        EXPECT_EQ(sat->pressure_pa, p);
        EXPECT_EQ(sat->liquid.temperature_k, t_s);
        EXPECT_EQ(sat->vapour.temperature_k, t_s);
        EXPECT_GT(sat->liquid.density_kg_per_m3, sat->vapour.density_kg_per_m3) << "p = " << p;
        EXPECT_GT(sat->vapour.enthalpy_j_per_kg, sat->liquid.enthalpy_j_per_kg) << "p = " << p;

        const auto liquid = water_state_ph(p, sat->liquid.enthalpy_j_per_kg);
        ASSERT_TRUE(liquid.has_value()) << liquid.error().message;
        EXPECT_EQ(liquid->phase, WaterPhase::liquid);
        EXPECT_LE(std::abs(liquid->properties.temperature_k - t_s), 1e-8) << "p = " << p;

        const auto vapour = water_state_ph(p, sat->vapour.enthalpy_j_per_kg);
        ASSERT_TRUE(vapour.has_value()) << vapour.error().message;
        EXPECT_EQ(vapour->phase, WaterPhase::vapour);
        EXPECT_LE(std::abs(vapour->properties.temperature_k - t_s), 1e-8) << "p = " << p;
    }
}

TEST(WaterPropertiesTest, PhaseSelectionAtPT) {
    const auto liquid = water_state_pt(15.5 * megapascal, 580.0);
    ASSERT_TRUE(liquid.has_value()) << liquid.error().message;
    EXPECT_EQ(liquid->phase, WaterPhase::liquid);
    EXPECT_EQ(liquid->newton_steps, 0);

    const auto vapour = water_state_pt(0.1 * megapascal, 400.0);
    ASSERT_TRUE(vapour.has_value()) << vapour.error().message;
    EXPECT_EQ(vapour->phase, WaterPhase::vapour);
    EXPECT_EQ(vapour->newton_steps, 0);

    const auto p_sat = saturation_pressure_at(500.0);
    ASSERT_TRUE(p_sat.has_value()) << p_sat.error().message;
    const auto at_saturation = water_state_pt(*p_sat, 500.0);
    ASSERT_TRUE(at_saturation.has_value()) << at_saturation.error().message;
    EXPECT_EQ(at_saturation->phase, WaterPhase::liquid);
}

TEST(WaterPropertiesTest, EnvelopeBoundariesAreAccepted) {
    EXPECT_TRUE(water_state_pt(envelope_max_pressure_pa, 600.0).has_value());
    EXPECT_TRUE(water_state_pt(envelope_max_pressure_pa, envelope_max_temperature_k).has_value());
    EXPECT_TRUE(water_state_pt(1.0 * megapascal, envelope_min_temperature_k).has_value());
    const auto at_max = water_state_pt(1.0 * megapascal, envelope_max_temperature_k);
    ASSERT_TRUE(at_max.has_value()) << at_max.error().message;
    EXPECT_EQ(at_max->phase, WaterPhase::vapour);
    EXPECT_TRUE(water_state_pt(envelope_min_pressure_pa(), 300.0).has_value());
    EXPECT_TRUE(saturation_at(envelope_min_pressure_pa()).has_value());
    EXPECT_TRUE(saturation_pressure_at(saturation_temperature_at_envelope_max()).has_value());
}

TEST(WaterPropertiesTest, OutOfEnvelopeStatesAreErrors) {
    expect_error(water_state_pt(20.1 * megapascal, 600.0),
                 WaterStateErrorKind::pressure_out_of_range, nine_digits(20.1 * megapascal));
    expect_error(water_state_pt(500.0, 600.0), WaterStateErrorKind::pressure_out_of_range,
                 nine_digits(500.0));
    expect_error(water_state_pt(1.0 * megapascal, 273.0),
                 WaterStateErrorKind::temperature_out_of_range, nine_digits(273.0));
    expect_error(water_state_pt(1.0 * megapascal, 673.2),
                 WaterStateErrorKind::temperature_out_of_range, nine_digits(673.2));

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    expect_error(water_state_pt(nan, 600.0), WaterStateErrorKind::not_finite, "nan");
    expect_error(water_state_pt(1.0 * megapascal, inf), WaterStateErrorKind::not_finite, "inf");

    expect_error(saturation_at(20.1 * megapascal), WaterStateErrorKind::pressure_out_of_range,
                 nine_digits(20.1 * megapascal));
    expect_error(saturation_pressure_at(700.0), WaterStateErrorKind::temperature_out_of_range,
                 nine_digits(700.0));
    expect_error(saturation_pressure_at(660.0), WaterStateErrorKind::temperature_out_of_range,
                 nine_digits(660.0));
    expect_error(saturation_pressure_at(640.0), WaterStateErrorKind::pressure_out_of_range,
                 nine_digits(640.0));
}

TEST(WaterPropertiesTest, EnthalpyOutsideEnvelopeAndTwoPhaseAreErrors) {
    const double p = 1.0 * megapascal;
    const double h_min = if97::region1(p, envelope_min_temperature_k).enthalpy_j_per_kg;
    const double h_max = if97::region2(p, envelope_max_temperature_k).enthalpy_j_per_kg;
    const double t_sat = if97::saturation_temperature_k(p);
    const double h_f = if97::region1(p, t_sat).enthalpy_j_per_kg;
    const double h_g = if97::region2(p, t_sat).enthalpy_j_per_kg;

    expect_error(water_state_ph(p, h_min - 1000.0), WaterStateErrorKind::enthalpy_out_of_range,
                 nine_digits(h_min - 1000.0));
    expect_error(water_state_ph(p, h_max + 1000.0), WaterStateErrorKind::enthalpy_out_of_range,
                 nine_digits(h_max + 1000.0));
    const double h_mid = 0.5 * (h_f + h_g);
    expect_error(water_state_ph(p, h_mid), WaterStateErrorKind::two_phase, nine_digits(h_mid));

    const double nan = std::numeric_limits<double>::quiet_NaN();
    expect_error(water_state_ph(nan, h_g), WaterStateErrorKind::not_finite, "nan");
}

TEST(WaterPropertiesTest, TransportPropertiesMatchDirectCalls) {
    const auto state = water_state_pt(15.5 * megapascal, 580.0);
    ASSERT_TRUE(state.has_value()) << state.error().message;
    const TransportProperties props = transport_properties(*state);

    EXPECT_GT(props.viscosity_pa_s, 0.0);
    EXPECT_TRUE(std::isfinite(props.viscosity_pa_s));
    EXPECT_GT(props.thermal_conductivity_w_per_m_k, 0.0);
    EXPECT_TRUE(std::isfinite(props.thermal_conductivity_w_per_m_k));
    EXPECT_EQ(props.viscosity_pa_s,
              viscosity_pa_s(state->properties.temperature_k, state->properties.density_kg_per_m3));
    EXPECT_EQ(props.thermal_conductivity_w_per_m_k,
              thermal_conductivity_w_per_m_k(state->properties));
}

TEST(WaterPropertiesTest, SaturationLineIsSinglePhaseOnBothSides) {
    // Round-off in p_sat(T) and T_sat(p) must not move a saturated state into the two-phase gap
    // of water_state_ph. Each T is taken at its own p_sat: the liquid state there is liquid, and
    // the state one ulp lower in pressure is vapour.
    constexpr std::size_t count = 2000;
    const double t_max = saturation_temperature_at_envelope_max();
    for (const double t : linspace(273.16, t_max, count)) {
        const auto p_sat = saturation_pressure_at(t);
        ASSERT_TRUE(p_sat.has_value()) << p_sat.error().message;
        const double p = *p_sat;

        const auto liquid_pt = water_state_pt(p, t);
        ASSERT_TRUE(liquid_pt.has_value()) << liquid_pt.error().message;
        ASSERT_EQ(liquid_pt->phase, WaterPhase::liquid) << "p = " << p << " T = " << t;
        const auto liquid = water_state_ph(p, liquid_pt->properties.enthalpy_j_per_kg);
        ASSERT_TRUE(liquid.has_value()) << liquid.error().message;
        EXPECT_EQ(liquid->phase, WaterPhase::liquid) << "p = " << p << " T = " << t;
        EXPECT_LE(std::abs(liquid->properties.temperature_k - t), 1e-8)
            << "p = " << p << " T = " << t;

        const double p_below = std::nextafter(p, 0.0);
        const auto vapour_pt = water_state_pt(p_below, t);
        ASSERT_TRUE(vapour_pt.has_value()) << vapour_pt.error().message;
        ASSERT_EQ(vapour_pt->phase, WaterPhase::vapour) << "p = " << p_below << " T = " << t;
        const auto vapour = water_state_ph(p_below, vapour_pt->properties.enthalpy_j_per_kg);
        ASSERT_TRUE(vapour.has_value()) << vapour.error().message;
        EXPECT_EQ(vapour->phase, WaterPhase::vapour) << "p = " << p_below << " T = " << t;
        EXPECT_LE(std::abs(vapour->properties.temperature_k - t), 1e-8)
            << "p = " << p_below << " T = " << t;
    }
}

// The equations of the regions meet at their borders within Table 43 of the release (largest
// values): regions 1 and 3 at 623.15 K, 0.004 % in volume and 31 J/kg; regions 2 and 3 at the B23
// line, 0.018 % and 134 J/kg. Half of the last printed digit is added.
TEST(WaterPropertiesTest, StatesAreContinuousAcrossTheBordersOfRegion3) {
    const double t = region_border_temperature_k;
    for (const double p : linspace(16.54 * megapascal, envelope_max_pressure_pa, 8)) {
        const auto below = water_state_pt(p, t).value().properties;
        const auto above = water_state_pt(p, std::nextafter(t, 700.0)).value().properties;
        EXPECT_NE(below.density_kg_per_m3, above.density_kg_per_m3);
        EXPECT_NEAR(below.density_kg_per_m3, above.density_kg_per_m3,
                    4.5e-5 * below.density_kg_per_m3);
        EXPECT_NEAR(below.enthalpy_j_per_kg, above.enthalpy_j_per_kg, 31.5);
        const double t23 = if97::b23_temperature_k(p);
        const auto region3 = water_state_pt(p, t23 - 1e-9).value().properties;
        const auto region2 = water_state_pt(p, t23 + 1e-9).value().properties;
        EXPECT_NE(region3.density_kg_per_m3, region2.density_kg_per_m3);
        EXPECT_NEAR(region3.density_kg_per_m3, region2.density_kg_per_m3,
                    1.85e-4 * region2.density_kg_per_m3);
        EXPECT_NEAR(region3.enthalpy_j_per_kg, region2.enthalpy_j_per_kg, 134.5);
    }
}

// Enthalpies that fall between the two equations at a border still have a state.
TEST(WaterPropertiesTest, EveryEnthalpyBesideTheSaturationLineHasAState) {
    for (const double p : {16.6 * megapascal, 18.0 * megapascal, envelope_max_pressure_pa}) {
        const auto saturated = saturation_at(p).value();
        const double h_min = water_state_pt(p, 600.0).value().properties.enthalpy_j_per_kg;
        const double h_max =
            water_state_pt(p, envelope_max_temperature_k).value().properties.enthalpy_j_per_kg;
        for (const auto& [lo, hi] : {std::pair{h_min, saturated.liquid.enthalpy_j_per_kg},
                                     std::pair{saturated.vapour.enthalpy_j_per_kg, h_max}}) {
            double before = 0.0;
            for (const double h : linspace(lo, hi, 4001)) {
                const auto state = water_state_ph(p, h);
                ASSERT_TRUE(state.has_value()) << state.error().message;
                EXPECT_NEAR(state->properties.enthalpy_j_per_kg, h, 67.5); // half of 134
                EXPECT_GE(state->properties.temperature_k, before);
                before = state->properties.temperature_k;
            }
        }
    }
}

} // namespace nts::th
