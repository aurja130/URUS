// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/closures.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>

namespace nts::th {
namespace {

constexpr double relative_tolerance = 1.0e-12;
constexpr double inf = std::numeric_limits<double>::infinity();

void expect_relative(double actual, double expected, double relative) {
    EXPECT_NEAR(actual, expected, relative * std::abs(expected));
}

// Re = 1e5 and Pr = 1 give Re^0.8 Pr^0.4 = 1e4 exactly; k/D_h = 0.6/0.01 = 60 W m⁻² K⁻¹.
// Hence h = 0.023 · 60 · 1e4 = 13800 W m⁻² K⁻¹.
constexpr double reference_h_w_per_m2_k = 13800.0;
constexpr double bulk_k = 560.0;
constexpr double saturation_k = 580.0;
constexpr double high_pressure_pa = 10.0e6; // inside the Thom range
constexpr double low_pressure_pa = 1.0e5;   // below 750 psi

ClosureResult dittus(double reynolds) {
    return dittus_boelter_coefficient(reynolds, 1.0, 0.6, 0.01);
}

WallConditions conditions(double heat_flux_w_per_m2, double pressure_pa) {
    return WallConditions{.heat_flux_w_per_m2 = heat_flux_w_per_m2,
                          .bulk_temperature_k = bulk_k,
                          .saturation_temperature_k = saturation_k,
                          .pressure_pa = pressure_pa,
                          .reynolds = 1.0e5,
                          .prandtl = 1.0,
                          .thermal_conductivity_w_per_m_k = 0.6,
                          .hydraulic_diameter_m = 0.01};
}

// Friction: laminar branch, turbulent branch, range flags.

TEST(DarcyFriction, LaminarTermWinsBelowTurbulentRangeAndIsNotFlagged) {
    const ClosureResult friction = darcy_friction_factor(1000.0, FrictionLaw{});
    expect_relative(friction.value, 64.0 / 1000.0, relative_tolerance);
    EXPECT_FALSE(friction.out_of_range);
}

TEST(DarcyFriction, TurbulentTermInsideRangeMatchesPowerLaw) {
    const ClosureResult friction = darcy_friction_factor(1.0e4, FrictionLaw{});
    expect_relative(friction.value, 0.184 * std::pow(1.0e4, -0.2), relative_tolerance);
    EXPECT_FALSE(friction.out_of_range);
}

TEST(DarcyFriction, TurbulentTermAboveRangeIsFlagged) {
    const ClosureResult friction = darcy_friction_factor(4.5e5, FrictionLaw{});
    expect_relative(friction.value, 0.184 * std::pow(4.5e5, -0.2), relative_tolerance);
    EXPECT_TRUE(friction.out_of_range);
}

TEST(DarcyFriction, FlagAtLowerBoundaryFollowsTheWinningTerm) {
    // At Re just below 5000 the turbulent term (≈ 0.0335) exceeds 64/Re (≈ 0.0128): flagged.
    const double just_below = std::nextafter(5000.0, 0.0);
    const ClosureResult below = darcy_friction_factor(just_below, FrictionLaw{});
    expect_relative(below.value, 0.184 * std::pow(just_below, -0.2), relative_tolerance);
    EXPECT_TRUE(below.out_of_range);

    const ClosureResult at_bound = darcy_friction_factor(5000.0, FrictionLaw{});
    EXPECT_FALSE(at_bound.out_of_range);
}

TEST(DarcyFriction, FlagAtUpperBoundaryIsStrict) {
    const ClosureResult at_bound = darcy_friction_factor(2.0e5, FrictionLaw{});
    EXPECT_FALSE(at_bound.out_of_range);

    const ClosureResult above = darcy_friction_factor(std::nextafter(2.0e5, inf), FrictionLaw{});
    EXPECT_TRUE(above.out_of_range);
}

TEST(DarcyFriction, CustomCoefficientMatchesPowerLaw) {
    FrictionLaw law;
    law.turbulent_coefficient = 0.204;
    const ClosureResult friction = darcy_friction_factor(1.0e4, law);
    expect_relative(friction.value, 0.204 * std::pow(1.0e4, -0.2), relative_tolerance);
    EXPECT_FALSE(friction.out_of_range);
}

// Homogeneous two-phase multiplier.

TEST(HomogeneousMultiplier, UnityAtZeroQuality) {
    expect_relative(homogeneous_multiplier(0.0, 700.0, 20.0), 1.0, relative_tolerance);
}

TEST(HomogeneousMultiplier, DensityRatioAtUnitQuality) {
    expect_relative(homogeneous_multiplier(1.0, 700.0, 20.0), 700.0 / 20.0, relative_tolerance);
}

TEST(HomogeneousMultiplier, LinearInQualityAtMidpoint) {
    // 1 + 0.5 (700/20 − 1) = 1 + 0.5 · 34 = 18.
    expect_relative(homogeneous_multiplier(0.5, 700.0, 20.0), 18.0, relative_tolerance);
}

// Dittus–Boelter.

TEST(DittusBoelter, MatchesHandValue) {
    expect_relative(dittus(1.0e5).value, reference_h_w_per_m2_k, relative_tolerance);
    EXPECT_FALSE(dittus(1.0e5).out_of_range);
}

TEST(DittusBoelter, RangeFlagAtBoundary) {
    EXPECT_TRUE(dittus(2100.0).out_of_range);
    EXPECT_FALSE(dittus(2100.0001).out_of_range);
}

// Thom coefficient and heat flux.

TEST(ThomCoefficient, MatchesEquation) {
    expect_relative(thom_coefficient(1.0e6), 1942.0 * std::exp(1.0e6 / 4.35e6), relative_tolerance);
}

TEST(ThomHeatFlux, MatchesEquationAboveSaturation) {
    const ClosureResult flux = thom_heat_flux(high_pressure_pa, 10.0);
    expect_relative(flux.value, thom_coefficient(high_pressure_pa) * 100.0, relative_tolerance);
    EXPECT_FALSE(flux.out_of_range);
}

TEST(ThomHeatFlux, ZeroForNonPositiveSuperheat) {
    EXPECT_EQ(thom_heat_flux(high_pressure_pa, 0.0).value, 0.0);
    EXPECT_EQ(thom_heat_flux(high_pressure_pa, -5.0).value, 0.0);
}

TEST(ThomHeatFlux, PressureRangeFlagsAtBothBounds) {
    EXPECT_FALSE(thom_heat_flux(thom_min_pressure_pa, 10.0).out_of_range);
    EXPECT_TRUE(thom_heat_flux(std::nextafter(thom_min_pressure_pa, 0.0), 10.0).out_of_range);
    EXPECT_FALSE(thom_heat_flux(thom_max_pressure_pa, 10.0).out_of_range);
    EXPECT_TRUE(thom_heat_flux(std::nextafter(thom_max_pressure_pa, inf), 10.0).out_of_range);
}

// Wall temperature.

TEST(WallTemperature, ZeroFluxGivesBulkWallAndConvectiveCoefficient) {
    const WallTemperature wall = wall_temperature(conditions(0.0, high_pressure_pa));
    EXPECT_EQ(wall.wall_temperature_k, bulk_k);
    expect_relative(wall.convective_coefficient_w_per_m2_k, reference_h_w_per_m2_k,
                    relative_tolerance);
    expect_relative(wall.effective_coefficient_w_per_m2_k, reference_h_w_per_m2_k,
                    relative_tolerance);
    EXPECT_FALSE(wall.nucleate_boiling);
    EXPECT_FALSE(wall.thom_out_of_range);
}

TEST(WallTemperature, SubcooledConvectionIgnoresThomRange) {
    // T_c = 560 + 1e5/13800 ≈ 567.2 K < T_sat; the out-of-range pressure is not flagged.
    const double flux_w_per_m2 = 1.0e5;
    const WallTemperature wall = wall_temperature(conditions(flux_w_per_m2, low_pressure_pa));
    expect_relative(wall.wall_temperature_k, bulk_k + (flux_w_per_m2 / reference_h_w_per_m2_k),
                    relative_tolerance);
    expect_relative(wall.effective_coefficient_w_per_m2_k, reference_h_w_per_m2_k,
                    relative_tolerance);
    EXPECT_FALSE(wall.nucleate_boiling);
    EXPECT_FALSE(wall.thom_out_of_range);
}

TEST(WallTemperature, NucleateBoilingUsesThomSuperheat) {
    // T_c ≈ 632.5 K > T_sat and T_sat + √(q/C) ≈ 587.2 K < T_c.
    const double flux_w_per_m2 = 1.0e6;
    const WallTemperature wall = wall_temperature(conditions(flux_w_per_m2, high_pressure_pa));
    const double boiling_wall_k =
        saturation_k + std::sqrt(flux_w_per_m2 / thom_coefficient(high_pressure_pa));
    expect_relative(wall.wall_temperature_k, boiling_wall_k, relative_tolerance);
    expect_relative(wall.effective_coefficient_w_per_m2_k,
                    flux_w_per_m2 / (boiling_wall_k - bulk_k), relative_tolerance);
    EXPECT_TRUE(wall.nucleate_boiling);
    EXPECT_FALSE(wall.thom_out_of_range);
}

TEST(WallTemperature, NucleateBoilingOutOfThomRangeIsFlagged) {
    const WallTemperature wall = wall_temperature(conditions(1.0e6, low_pressure_pa));
    EXPECT_TRUE(wall.nucleate_boiling);
    EXPECT_TRUE(wall.thom_out_of_range);
}

TEST(WallTemperature, ThomEvaluatedWithoutBoilingWhenBoilingWallIsHotter) {
    // T_c = 560 + 3e5/13800 ≈ 581.7 K > T_sat, but T_sat + √(q/C) ≈ 592.3 K > T_c.
    const double flux_w_per_m2 = 3.0e5;
    const WallTemperature wall = wall_temperature(conditions(flux_w_per_m2, low_pressure_pa));
    expect_relative(wall.wall_temperature_k, bulk_k + (flux_w_per_m2 / reference_h_w_per_m2_k),
                    relative_tolerance);
    EXPECT_FALSE(wall.nucleate_boiling);
    EXPECT_TRUE(wall.thom_out_of_range);
}

// A flux whose q''/h_DB is below half an ulp of T_b is valid input (review CC-1/F3): T_w = T_b to
// one ulp and the coefficient is h_DB, below T_sat, at T_sat, and one ulp above T_sat (a liquid
// state in the saturated band), where q'' = 1e-25 makes the boiling wall round to T_sat, one ulp
// below T_b.
TEST(WallTemperature, TinyFluxGivesBulkWallAndConvectiveCoefficient) {
    const double above_saturation_k = std::nextafter(saturation_k, inf);
    for (const double bulk_temperature_k : {570.0, saturation_k, above_saturation_k}) {
        for (const double flux_w_per_m2 : {1.0e-12, 1.0e-25}) {
            WallConditions tiny = conditions(flux_w_per_m2, high_pressure_pa);
            tiny.bulk_temperature_k = bulk_temperature_k;
            const WallTemperature wall = wall_temperature(tiny);
            EXPECT_LE(std::abs(wall.wall_temperature_k - bulk_temperature_k),
                      above_saturation_k - saturation_k)
                << bulk_temperature_k << " K, " << flux_w_per_m2 << " W/m²";
            EXPECT_EQ(wall.effective_coefficient_w_per_m2_k, wall.convective_coefficient_w_per_m2_k)
                << bulk_temperature_k << " K, " << flux_w_per_m2 << " W/m²";
        }
    }
}

// Onset of nucleate boiling.

// TM (16.1a): in slow flow El-Genk's fit, in still water Kim and Li's value, in fast flow (16.1).
TEST(RodBundle, TheLargestOfTheThreeLawsHolds) {
    constexpr double ratio = 1.326;
    WallConditions slow = conditions(1.0e4, high_pressure_pa);
    slow.pitch_to_diameter = ratio;
    const double scale = slow.thermal_conductivity_w_per_m_k / slow.hydraulic_diameter_m;
    const auto fitted = [&](double reynolds, double prandtl) {
        return scale * (2.97 - (1.76 * ratio)) * std::pow(reynolds, (0.56 * ratio) - 0.30) *
               std::pow(prandtl, 0.33);
    };
    const double still = scale * ((-5.6605 * ratio * ratio) + (31.061 * ratio) - 24.473);

    slow.reynolds = 1500.0;
    slow.prandtl = 3.0;
    WallTemperature wall = wall_temperature(slow);
    expect_relative(wall.convective_coefficient_w_per_m2_k, fitted(1500.0, 3.0),
                    relative_tolerance);
    EXPECT_FALSE(wall.dittus_boelter_out_of_range);
    EXPECT_FALSE(wall.rod_bundle_out_of_range);
    slow.reynolds = 200.0;
    EXPECT_TRUE(wall_temperature(slow).rod_bundle_out_of_range);
    slow.reynolds = 30.0;
    wall = wall_temperature(slow);
    expect_relative(wall.convective_coefficient_w_per_m2_k, still, relative_tolerance);
    EXPECT_FALSE(wall.rod_bundle_out_of_range);

    WallConditions fast = conditions(1.0e4, high_pressure_pa);
    const WallTemperature alone = wall_temperature(fast);
    fast.pitch_to_diameter = ratio;
    EXPECT_EQ(wall_temperature(fast).effective_coefficient_w_per_m2_k,
              alone.effective_coefficient_w_per_m2_k);
}

// The coefficient rises without a jump from still water to fast flow.
TEST(RodBundle, TheLawsMeetWithoutAJump) {
    WallConditions at = conditions(1.0e4, high_pressure_pa);
    at.prandtl = 3.0;
    at.pitch_to_diameter = 1.326;
    double before = 0.0;
    constexpr double factor = 1.0001;
    for (at.reynolds = 1.0; at.reynolds < 1.0e5; at.reynolds *= factor) {
        const double value = wall_temperature(at).convective_coefficient_w_per_m2_k;
        EXPECT_GE(value, before);
        if (before > 0.0) {
            EXPECT_LT(value / before, factor); // no law rises faster than the flow
        }
        before = value;
    }
}

TEST(OnsetOfNucleateBoiling, NoSubcoolingGivesHSquaredOverC) {
    const double onset_w_per_m2 =
        onset_of_nucleate_boiling_heat_flux(0.0, reference_h_w_per_m2_k, high_pressure_pa);
    expect_relative(onset_w_per_m2,
                    reference_h_w_per_m2_k * reference_h_w_per_m2_k /
                        thom_coefficient(high_pressure_pa),
                    relative_tolerance);
}

TEST(OnsetOfNucleateBoiling, WallTemperaturesCoincideAtOnset) {
    for (const double subcooling_k : {0.0, 5.0, 20.0, 50.0}) {
        const double onset_w_per_m2 = onset_of_nucleate_boiling_heat_flux(
            subcooling_k, reference_h_w_per_m2_k, high_pressure_pa);
        const double bulk_at_subcooling_k = saturation_k - subcooling_k;
        const double convective_wall_k =
            bulk_at_subcooling_k + (onset_w_per_m2 / reference_h_w_per_m2_k);
        const double boiling_wall_k =
            saturation_k + std::sqrt(onset_w_per_m2 / thom_coefficient(high_pressure_pa));
        EXPECT_NEAR(convective_wall_k, boiling_wall_k, 1.0e-10 * convective_wall_k)
            << "subcooling " << subcooling_k << " K";
    }
}

// Plan §5 Closures row: wall_temperature changes regime at the predicted onset heat flux, within
// 1e-10 (review CC-2/F1). Both branches give the same wall temperature there.
TEST(OnsetOfNucleateBoiling, WallTemperatureSwitchesRegimeAtOnset) {
    for (const double subcooling_k : {0.0, 5.0, 20.0, 50.0}) {
        const double onset_w_per_m2 = onset_of_nucleate_boiling_heat_flux(
            subcooling_k, reference_h_w_per_m2_k, high_pressure_pa);
        WallConditions at = conditions(onset_w_per_m2, high_pressure_pa);
        at.bulk_temperature_k = saturation_k - subcooling_k;
        WallConditions below = at;
        below.heat_flux_w_per_m2 = onset_w_per_m2 * (1.0 - 1.0e-10);
        WallConditions above = at;
        above.heat_flux_w_per_m2 = onset_w_per_m2 * (1.0 + 1.0e-10);
        EXPECT_FALSE(wall_temperature(below).nucleate_boiling) << subcooling_k << " K";
        EXPECT_TRUE(wall_temperature(above).nucleate_boiling) << subcooling_k << " K";
        const double convective_wall_k =
            at.bulk_temperature_k + (onset_w_per_m2 / reference_h_w_per_m2_k);
        const double boiling_wall_k =
            saturation_k + std::sqrt(onset_w_per_m2 / thom_coefficient(high_pressure_pa));
        expect_relative(wall_temperature(at).wall_temperature_k, convective_wall_k, 1.0e-10);
        expect_relative(wall_temperature(at).wall_temperature_k, boiling_wall_k, 1.0e-10);
    }
}

} // namespace
} // namespace nts::th
