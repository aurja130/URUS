// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/if97.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>

namespace nts::th::if97 {
namespace {

// A printed release value in SI with its absolute tolerance: half a unit in the last printed
// place, converted to SI together with the value.
struct Expected {
    double value;
    double tolerance;
};

// State properties at (p, T), IAPWS R7-97(2012) Table 5 (region 1) or Table 15 (region 2).
struct PropertyRow {
    double pressure_pa;
    double temperature_k;
    Expected specific_volume_m3_per_kg;
    Expected enthalpy_j_per_kg;
    Expected internal_energy_j_per_kg;
    Expected entropy_j_per_kg_k;
    Expected cp_j_per_kg_k;
    Expected speed_m_per_s;
};

// Backward-equation row: temperature from (p, h), IAPWS R7-97(2012) Table 7 (region 1) or
// Table 24 (region 2).
struct BackwardRow {
    double pressure_pa;
    double enthalpy_j_per_kg;
    Expected temperature_k;
};

// IAPWS R7-97(2012) Table 35: saturation pressure p_s(T), Eqs. (29), (30).
struct SaturationPressureRow {
    double temperature_k;
    Expected pressure_pa;
};

// IAPWS R7-97(2012) Table 36: saturation temperature T_s(p), Eqs. (29), (31).
struct SaturationTemperatureRow {
    double pressure_pa;
    Expected temperature_k;
};

// IAPWS R7-97(2012) Table 5: region 1 properties.
constexpr std::array<PropertyRow, 3> table5_rows{{
    {
        .pressure_pa = 3.0e6,
        .temperature_k = 300.0,
        .specific_volume_m3_per_kg = {.value = 1.00215168e-3, .tolerance = 0.5e-11},
        .enthalpy_j_per_kg = {.value = 115331.273, .tolerance = 0.5e-3},
        .internal_energy_j_per_kg = {.value = 112324.818, .tolerance = 0.5e-3},
        .entropy_j_per_kg_k = {.value = 392.294792, .tolerance = 0.5e-6},
        .cp_j_per_kg_k = {.value = 4173.01218, .tolerance = 0.5e-5},
        .speed_m_per_s = {.value = 1507.73921, .tolerance = 0.5e-5},
    },
    {
        .pressure_pa = 80.0e6,
        .temperature_k = 300.0,
        .specific_volume_m3_per_kg = {.value = 0.971180894e-3, .tolerance = 0.5e-12},
        .enthalpy_j_per_kg = {.value = 184142.828, .tolerance = 0.5e-3},
        .internal_energy_j_per_kg = {.value = 106448.356, .tolerance = 0.5e-3},
        .entropy_j_per_kg_k = {.value = 368.563852, .tolerance = 0.5e-6},
        .cp_j_per_kg_k = {.value = 4010.08987, .tolerance = 0.5e-5},
        .speed_m_per_s = {.value = 1634.69054, .tolerance = 0.5e-5},
    },
    {
        .pressure_pa = 3.0e6,
        .temperature_k = 500.0,
        .specific_volume_m3_per_kg = {.value = 1.20241800e-3, .tolerance = 0.5e-11},
        .enthalpy_j_per_kg = {.value = 975542.239, .tolerance = 0.5e-3},
        .internal_energy_j_per_kg = {.value = 971934.985, .tolerance = 0.5e-3},
        .entropy_j_per_kg_k = {.value = 2580.41912, .tolerance = 0.5e-5},
        .cp_j_per_kg_k = {.value = 4655.80682, .tolerance = 0.5e-5},
        .speed_m_per_s = {.value = 1240.71337, .tolerance = 0.5e-5},
    },
}};

// IAPWS R7-97(2012) Table 15: region 2 properties.
constexpr std::array<PropertyRow, 3> table15_rows{{
    {
        .pressure_pa = 3500.0,
        .temperature_k = 300.0,
        .specific_volume_m3_per_kg = {.value = 39.4913866, .tolerance = 0.5e-7},
        .enthalpy_j_per_kg = {.value = 2549911.45, .tolerance = 0.005},
        .internal_energy_j_per_kg = {.value = 2411691.60, .tolerance = 0.005},
        .entropy_j_per_kg_k = {.value = 8522.38967, .tolerance = 0.5e-5},
        .cp_j_per_kg_k = {.value = 1913.00162, .tolerance = 0.5e-5},
        .speed_m_per_s = {.value = 427.920172, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 3500.0,
        .temperature_k = 700.0,
        .specific_volume_m3_per_kg = {.value = 92.3015898, .tolerance = 0.5e-7},
        .enthalpy_j_per_kg = {.value = 3335683.75, .tolerance = 0.005},
        .internal_energy_j_per_kg = {.value = 3012628.19, .tolerance = 0.005},
        .entropy_j_per_kg_k = {.value = 10174.9996, .tolerance = 0.5e-4},
        .cp_j_per_kg_k = {.value = 2081.41274, .tolerance = 0.5e-5},
        .speed_m_per_s = {.value = 644.289068, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 30.0e6,
        .temperature_k = 700.0,
        .specific_volume_m3_per_kg = {.value = 5.42946619e-3, .tolerance = 0.5e-11},
        .enthalpy_j_per_kg = {.value = 2631494.74, .tolerance = 0.005},
        .internal_energy_j_per_kg = {.value = 2468610.76, .tolerance = 0.005},
        .entropy_j_per_kg_k = {.value = 5175.40298, .tolerance = 0.5e-5},
        .cp_j_per_kg_k = {.value = 10350.5092, .tolerance = 0.5e-4},
        .speed_m_per_s = {.value = 480.386523, .tolerance = 0.5e-6},
    },
}};

// IAPWS R7-97(2012) Table 7: region 1 T(p,h), Eq. (11).
constexpr std::array<BackwardRow, 3> table7_rows{{
    {
        .pressure_pa = 3.0e6,
        .enthalpy_j_per_kg = 500.0e3,
        .temperature_k = {.value = 391.798509, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 80.0e6,
        .enthalpy_j_per_kg = 500.0e3,
        .temperature_k = {.value = 378.108626, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 80.0e6,
        .enthalpy_j_per_kg = 1500.0e3,
        .temperature_k = {.value = 611.041229, .tolerance = 0.5e-6},
    },
}};

// IAPWS R7-97(2012) Table 24: region 2 T(p,h), subregions 2a, 2b, 2c (Eqs. 22-24).
constexpr std::array<BackwardRow, 9> table24_rows{{
    {
        .pressure_pa = 1000.0,
        .enthalpy_j_per_kg = 3000.0e3,
        .temperature_k = {.value = 534.433241, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 3.0e6,
        .enthalpy_j_per_kg = 3000.0e3,
        .temperature_k = {.value = 575.373370, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 3.0e6,
        .enthalpy_j_per_kg = 4000.0e3,
        .temperature_k = {.value = 1010.77577, .tolerance = 0.5e-5},
    },
    {
        .pressure_pa = 5.0e6,
        .enthalpy_j_per_kg = 3500.0e3,
        .temperature_k = {.value = 801.299102, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 5.0e6,
        .enthalpy_j_per_kg = 4000.0e3,
        .temperature_k = {.value = 1015.31583, .tolerance = 0.5e-5},
    },
    {
        .pressure_pa = 25.0e6,
        .enthalpy_j_per_kg = 3500.0e3,
        .temperature_k = {.value = 875.279054, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 40.0e6,
        .enthalpy_j_per_kg = 2700.0e3,
        .temperature_k = {.value = 743.056411, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 60.0e6,
        .enthalpy_j_per_kg = 2700.0e3,
        .temperature_k = {.value = 791.137067, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 60.0e6,
        .enthalpy_j_per_kg = 3200.0e3,
        .temperature_k = {.value = 882.756860, .tolerance = 0.5e-6},
    },
}};

// IAPWS R7-97(2012) Table 35: saturation pressure p_s(T), Eqs. (29), (30).
constexpr std::array<SaturationPressureRow, 3> table35_rows{{
    {.temperature_k = 300.0, .pressure_pa = {.value = 3536.58941, .tolerance = 0.5e-5}},
    {.temperature_k = 500.0, .pressure_pa = {.value = 2638897.76, .tolerance = 0.005}},
    {.temperature_k = 600.0, .pressure_pa = {.value = 12344314.6, .tolerance = 0.05}},
}};

// IAPWS R7-97(2012) Table 36: saturation temperature T_s(p), Eqs. (29), (31).
constexpr std::array<SaturationTemperatureRow, 3> table36_rows{{
    {
        .pressure_pa = 0.1e6,
        .temperature_k = {.value = 372.755919, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 1.0e6,
        .temperature_k = {.value = 453.035632, .tolerance = 0.5e-6},
    },
    {
        .pressure_pa = 10.0e6,
        .temperature_k = {.value = 584.149488, .tolerance = 0.5e-6},
    },
}};

void expect_property_row(const ThermodynamicState& state, const PropertyRow& row) {
    EXPECT_NEAR(state.specific_volume_m3_per_kg, row.specific_volume_m3_per_kg.value,
                row.specific_volume_m3_per_kg.tolerance);
    EXPECT_NEAR(state.enthalpy_j_per_kg, row.enthalpy_j_per_kg.value,
                row.enthalpy_j_per_kg.tolerance);
    EXPECT_NEAR(state.internal_energy_j_per_kg, row.internal_energy_j_per_kg.value,
                row.internal_energy_j_per_kg.tolerance);
    EXPECT_NEAR(state.entropy_j_per_kg_k, row.entropy_j_per_kg_k.value,
                row.entropy_j_per_kg_k.tolerance);
    EXPECT_NEAR(state.cp_j_per_kg_k, row.cp_j_per_kg_k.value, row.cp_j_per_kg_k.tolerance);
    EXPECT_NEAR(state.speed_of_sound_m_per_s, row.speed_m_per_s.value, row.speed_m_per_s.tolerance);
}

// Central difference of the density in pressure at fixed T, relative step 1e-3. Truncation
// error is about (dp/p)^2/6 times a dimensionless third derivative, i.e. ~1e-7 relative here;
// round-off is about eps / (2 (dp/p) p (d rho/dp) / rho), below 1e-9 for both states. A relative
// tolerance of 1e-6 therefore tests the analytic derivative, not the finite-difference error.
void expect_drho_dp_matches_finite_difference(ThermodynamicState (*state_at)(double, double),
                                              double pressure_pa, double temperature_k) {
    const ThermodynamicState state = state_at(pressure_pa, temperature_k);
    const double dp = 1.0e-3 * pressure_pa;
    const double rho_plus = state_at(pressure_pa + dp, temperature_k).density_kg_per_m3;
    const double rho_minus = state_at(pressure_pa - dp, temperature_k).density_kg_per_m3;
    const double finite_difference = (rho_plus - rho_minus) / (2.0 * dp);
    EXPECT_NEAR(state.drho_dp_kg_per_m3_pa, finite_difference,
                1.0e-6 * std::abs(finite_difference));
}

} // namespace

TEST(If97Test, Region1MatchesTable5) {
    for (const PropertyRow& row : table5_rows) {
        expect_property_row(region1(row.pressure_pa, row.temperature_k), row);
    }
}

TEST(If97Test, Region1DensityIsInverseSpecificVolume) {
    for (const PropertyRow& row : table5_rows) {
        const ThermodynamicState state = region1(row.pressure_pa, row.temperature_k);
        EXPECT_DOUBLE_EQ(state.density_kg_per_m3, 1.0 / state.specific_volume_m3_per_kg);
    }
}

TEST(If97Test, Region2MatchesTable15) {
    for (const PropertyRow& row : table15_rows) {
        expect_property_row(region2(row.pressure_pa, row.temperature_k), row);
    }
}

TEST(If97Test, Region2DensityIsInverseSpecificVolume) {
    for (const PropertyRow& row : table15_rows) {
        const ThermodynamicState state = region2(row.pressure_pa, row.temperature_k);
        EXPECT_DOUBLE_EQ(state.density_kg_per_m3, 1.0 / state.specific_volume_m3_per_kg);
    }
}

TEST(If97Test, Region1TemperatureFromPhMatchesTable7) {
    for (const BackwardRow& row : table7_rows) {
        EXPECT_NEAR(region1_temperature_k(row.pressure_pa, row.enthalpy_j_per_kg),
                    row.temperature_k.value, row.temperature_k.tolerance);
    }
}

TEST(If97Test, Region2TemperatureFromPhMatchesTable24) {
    for (const BackwardRow& row : table24_rows) {
        EXPECT_NEAR(region2_temperature_k(row.pressure_pa, row.enthalpy_j_per_kg),
                    row.temperature_k.value, row.temperature_k.tolerance);
    }
}

TEST(If97Test, Region2TemperatureFromPhSubregion2bRoundTrip) {
    // IAPWS R7-97(2012) Table 23, subregion 2b (Eq. (23)): tolerated temperature inconsistency
    // 10 mK. For 4 MPa < p < 6.5467 MPa subregion 2b covers every state, so T runs from
    // T_sat(p) + 1 K up to 623.15 K and beyond.
    constexpr double tolerance_k = 0.010;
    constexpr double megapascal = 1.0e6;
    for (const double p_mpa : {4.1, 4.3, 4.5}) {
        const double p = p_mpa * megapascal;
        const double t_low = saturation_temperature_k(p) + 1.0;
        for (const double t : {t_low, 0.5 * (t_low + 623.15), 623.15, 800.0}) {
            const double h = region2(p, t).enthalpy_j_per_kg;
            EXPECT_NEAR(region2_temperature_k(p, h), t, tolerance_k)
                << "p = " << p << " Pa, T = " << t << " K";
        }
    }
}

TEST(If97Test, B2bcBoundaryMatchesSection6Point) {
    // IAPWS R7-97(2012) Sect. 6.3: p = 100 MPa <-> h = 3516.004323 kJ/kg on the B2bc boundary.
    EXPECT_NEAR(b2bc_pressure_pa(3516004.323), 100.0e6, 0.5);
    EXPECT_NEAR(b2bc_enthalpy_j_per_kg(100.0e6), 3516004.323, 0.5e-3);
}

TEST(If97Test, SaturationPressureMatchesTable35) {
    for (const SaturationPressureRow& row : table35_rows) {
        EXPECT_NEAR(saturation_pressure_pa(row.temperature_k), row.pressure_pa.value,
                    row.pressure_pa.tolerance);
    }
}

TEST(If97Test, SaturationTemperatureMatchesTable36) {
    for (const SaturationTemperatureRow& row : table36_rows) {
        EXPECT_NEAR(saturation_temperature_k(row.pressure_pa), row.temperature_k.value,
                    row.temperature_k.tolerance);
    }
}

TEST(If97Test, DensityPressureDerivativeRegion1MatchesFiniteDifference) {
    expect_drho_dp_matches_finite_difference(region1, 3.0e6, 500.0);
}

TEST(If97Test, DensityPressureDerivativeRegion2MatchesFiniteDifference) {
    expect_drho_dp_matches_finite_difference(region2, 3.5e3, 700.0);
}

} // namespace nts::th::if97
