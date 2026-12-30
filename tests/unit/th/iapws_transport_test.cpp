// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/iapws_transport.hpp"
#include "nts/th/if97.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>

namespace nts::th {
namespace {

constexpr double micropascal_second = 1.0e-6;         // μPa s → Pa s
constexpr double milliwatt_per_metre_kelvin = 1.0e-3; // mW/(m K) → W/(m K)
constexpr double megapascal = 1.0e6;
constexpr double nanometre = 1.0e-9;

// IAPWS R15-11 Table 5: λ̄₀ at T = 647.35 K, printed 51.5764797 (dimensionless, multiplied by
// λ* = 1 mW/(m K)).
constexpr double lambda0_at_647_35_k_printed = 51.5764797;

// IAPWS R15-11 Table 9 at T = 647.35 K. Table 9 prints no pressure; thermal_conductivity_terms
// does not read it, so the critical pressure stands in. Printed cp and cV (kJ/(kg K)) and
// (∂ρ/∂p)_T (kg m⁻³ MPa⁻¹) are converted here to J/(kg K) and kg m⁻³ Pa⁻¹.
if97::ThermodynamicState table9_state(double density_kg_per_m3, double cp_j_per_kg_k,
                                      double cv_j_per_kg_k, double drho_dp_kg_per_m3_pa) {
    return if97::ThermodynamicState{
        .pressure_pa = 22.064e6,
        .temperature_k = 647.35,
        .specific_volume_m3_per_kg = 1.0 / density_kg_per_m3,
        .density_kg_per_m3 = density_kg_per_m3,
        .cp_j_per_kg_k = cp_j_per_kg_k,
        .cv_j_per_kg_k = cv_j_per_kg_k,
        .drho_dp_kg_per_m3_pa = drho_dp_kg_per_m3_pa,
    };
}

} // namespace

// IAPWS R12-08 Table 4: viscosity values printed in μPa s with 6 decimals; half unit in the last
// place is 5e-7 μPa s = 5e-13 Pa s.
TEST(IapwsTransportTest, ViscosityMatchesR12_08Table4) {
    EXPECT_NEAR(viscosity_pa_s(298.15, 998.0), 889.735100 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(298.15, 1200.0), 1437.649467 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(373.15, 1000.0), 307.883622 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(433.15, 1.0), 14.538324 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(433.15, 1000.0), 217.685358 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(873.15, 1.0), 32.619287 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(873.15, 100.0), 35.802262 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(873.15, 600.0), 77.430195 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(1173.15, 1.0), 44.217245 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(1173.15, 100.0), 47.640433 * micropascal_second, 5e-13);
    EXPECT_NEAR(viscosity_pa_s(1173.15, 400.0), 64.154608 * micropascal_second, 5e-13);
}

// IAPWS R15-11 Table 4: background conductivity λ* λ̄₀ λ̄₁ at λ₂ = 0. Printed values in W/(m K)
// with 10 decimals (half unit 5e-11) and 9 decimals (half unit 5e-10).
TEST(IapwsTransportTest, BackgroundConductivityMatchesR15_11Table4) {
    EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(298.15, 0.0), 0.0184341883, 5e-11);
    EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(298.15, 998.0), 0.607712868, 5e-10);
    EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(298.15, 1200.0), 0.799038144, 5e-10);
    EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(873.15, 0.0), 0.0791034659, 5e-11);
}

// IAPWS R15-11 Table 5, λ̄₀ column at T = 647.35 K: printed 51.5764797 with 7 decimals, half unit
// 5e-8, in units of λ* = 1 mW/(m K).
TEST(IapwsTransportTest, DilutePartLambda0MatchesR15_11Table5) {
    // At ρ = 0, λ̄₁ = exp(0) = 1, so the background is exactly λ* λ̄₀.
    EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(647.35, 0.0),
                lambda0_at_647_35_k_printed * milliwatt_per_metre_kelvin, 5e-8 * 1.0e-3);
}

// IAPWS R15-11 Table 5, λ̄₁ column at T = 647.35 K, printed with 7 decimals (half unit 5e-8).
// At ρ = 0 the density factor is exp(0) = 1, so λ̄₁(ρ) = λ(T, ρ) / λ(T, 0).
TEST(IapwsTransportTest, DensityPartLambda1MatchesR15_11Table5) {
    constexpr double t_k = 647.35;
    const double lambda_at_zero_density = thermal_conductivity_background_w_per_m_k(t_k, 0.0);
    const auto check = [&](double rho, double lambda1_printed) {
        EXPECT_NEAR(thermal_conductivity_background_w_per_m_k(t_k, rho) / lambda_at_zero_density,
                    lambda1_printed, 5e-8);
    };
    check(1.0, 1.0068497);
    check(122.0, 2.1445173);
    check(222.0, 3.4840736);
    check(272.0, 4.2233708);
    check(322.0, 4.9681953);
    check(372.0, 5.6961250);
    check(422.0, 6.3973429);
    check(750.0, 11.5870532);
}

// IAPWS R15-11 Table 9, (∂ρ/∂p)_T at (ρ, T_R) printed as 0.311832789×10 and 0.275192511×10
// kg m⁻³ MPa⁻¹: 8 decimals, half unit 5e-9 kg m⁻³ MPa⁻¹ = 5e-15 kg m⁻³ Pa⁻¹. Table 9 values at
// ρ = 222 and 322 kg m⁻³ with cp, cV and (∂ρ/∂p)_T at (ρ, T) converted to SI.
TEST(IapwsTransportTest, ReferenceCompressibilityMatchesR15_11Table9) {
    const auto at_222 =
        thermal_conductivity_terms(table9_state(222.0, 101054.488, 4374.66458, 1.77778595e-4));
    EXPECT_NEAR(at_222.drho_dp_reference_kg_per_m3_pa, 3.11832789e-6, 5e-15);
    const auto at_322 =
        thermal_conductivity_terms(table9_state(322.0, 3120901.24, 4521.63449, 6.92651138e-3));
    EXPECT_NEAR(at_322.drho_dp_reference_kg_per_m3_pa, 2.75192511e-6, 5e-15);
}

// IAPWS R15-11 Eq. (26): the Table 6 column changes at ρ̄ = 1.242236025 and 1.863354037, and
// column j = 3 between them has no printed value. The fit of Eq. (25) jumps 0.17 % and 0.12 %
// there; a wrong exponent or sign of a Table 6 coefficient gives a jump above 1 % (plan §5).
TEST(IapwsTransportTest, ReferenceCompressibilityJumpAcrossTable6RangesIsSmall) {
    const auto zeta_at = [](double rho_bar) {
        return thermal_conductivity_terms(
                   table9_state(322.0 * rho_bar, 3120901.24, 4521.63449, 6.92651138e-3))
            .drho_dp_reference_kg_per_m3_pa;
    };
    for (const double rho_bar : std::array{1.242236025, 1.863354037}) {
        const double below = zeta_at(rho_bar * (1.0 - 1e-6));
        const double above = zeta_at(rho_bar * (1.0 + 1e-6));
        EXPECT_LT(std::abs(above - below) / below, 1e-2) << "rho_bar = " << rho_bar;
    }
}

// IAPWS R15-11 Eqs. (19), (21) and (22): a subcooled liquid state has no critical enhancement;
// the correlation length and Z(y) vanish and the conductivity is the background term alone.
TEST(IapwsTransportTest, SubcooledLiquidHasNoCriticalEnhancement) {
    const auto state = water_state_pt(15.5 * megapascal, 300.0);
    ASSERT_TRUE(state.has_value()) << state.error().message;
    const ThermalConductivityTerms terms = thermal_conductivity_terms(state->properties);
    EXPECT_EQ(terms.correlation_length_m, 0.0);
    EXPECT_EQ(terms.z_function, 0.0);
    EXPECT_EQ(terms.lambda2_w_per_m_k, 0.0);
    const double background = thermal_conductivity_background_w_per_m_k(
        state->properties.temperature_k, state->properties.density_kg_per_m3);
    EXPECT_DOUBLE_EQ(terms.thermal_conductivity_w_per_m_k, background);
}

// IAPWS R15-11 Table 7: region 1 states, full conductivity with critical enhancement, printed in
// SI-converted units (see per-value comments).
TEST(IapwsTransportTest, Region1Table7Rows) {
    {
        // p = 20 MPa, T = 620 K.
        const if97::ThermodynamicState state = if97::region1(20.0 * megapascal, 620.0);
        const ThermalConductivityTerms t = thermal_conductivity_terms(state);
        // λ printed 0.481485195 W/(m K), 9 decimals: half unit 5e-10.
        EXPECT_NEAR(t.thermal_conductivity_w_per_m_k, 0.481485195, 5e-10);
        // λ̄₀ printed 48.4911627, 7 decimals: half unit 5e-8.
        EXPECT_NEAR(t.lambda0, 48.4911627, 5e-8);
        // λ̄₁ printed 9.66869008, 8 decimals: half unit 5e-9.
        EXPECT_NEAR(t.lambda1, 9.66869008, 5e-9);
        // λ₂ printed 0.126391714 × 10² mW/(m K): half unit 5e-11 W/(m K).
        EXPECT_NEAR(t.lambda2_w_per_m_k, 0.0126391714, 5e-11);
        // ρ printed 613.227777 kg/m³, 6 decimals: half unit 5e-7.
        EXPECT_NEAR(state.density_kg_per_m3, 613.227777, 5e-7);
        // (∂ρ/∂p)_T at (ρ, T) printed 5.20937820 × 10⁻⁶ kg m⁻³ Pa⁻¹, half unit 5e-15.
        EXPECT_NEAR(state.drho_dp_kg_per_m3_pa, 5.20937820e-6, 5e-15);
        // (∂ρ/∂p)_T at (ρ, T_R) printed 0.935037951 × 10⁻⁶, half unit 5e-16.
        EXPECT_NEAR(t.drho_dp_reference_kg_per_m3_pa, 0.935037951e-6, 5e-16);
        // ξ printed 0.377694973 nm, half unit 5e-10 nm = 5e-19 m.
        EXPECT_NEAR(t.correlation_length_m, 0.377694973 * nanometre, 5e-19);
        // c_p printed 7634.33705 J/(kg K), 5 decimals: half unit 5e-6.
        EXPECT_NEAR(state.cp_j_per_kg_k, 7634.33705, 5e-6);
        // c_v printed 3037.93441 J/(kg K), 5 decimals: half unit 5e-6.
        EXPECT_NEAR(state.cv_j_per_kg_k, 3037.93441, 5e-6);
        // Z printed 0.166942638, 9 decimals: half unit 5e-10.
        EXPECT_NEAR(t.z_function, 0.166942638, 5e-10);
        // μ printed 70.9051068 μPa s, 7 decimals: half unit 5e-14 Pa s after conversion.
        EXPECT_NEAR(t.viscosity_pa_s, 70.9051068 * micropascal_second, 5e-14);
    }
    {
        // p = 50 MPa, T = 620 K.
        const if97::ThermodynamicState state = if97::region1(50.0 * megapascal, 620.0);
        const ThermalConductivityTerms t = thermal_conductivity_terms(state);
        EXPECT_NEAR(t.thermal_conductivity_w_per_m_k, 0.545038940, 5e-10);
        EXPECT_NEAR(t.lambda0, 48.4911627, 5e-8);
        EXPECT_NEAR(t.lambda1, 11.1212177, 5e-8);
        EXPECT_NEAR(t.lambda2_w_per_m_k, 0.00575816285, 5e-12);
        EXPECT_NEAR(state.density_kg_per_m3, 699.226043, 5e-7);
        EXPECT_NEAR(state.drho_dp_kg_per_m3_pa, 1.84869007e-6, 5e-15);
        EXPECT_NEAR(t.drho_dp_reference_kg_per_m3_pa, 0.639306277e-6, 5e-16);
        EXPECT_NEAR(t.correlation_length_m, 0.189692422 * nanometre, 5e-19);
        EXPECT_NEAR(state.cp_j_per_kg_k, 5320.47725, 5e-6);
        EXPECT_NEAR(state.cv_j_per_kg_k, 2916.92653, 5e-6);
        EXPECT_NEAR(t.z_function, 0.113592223, 5e-10);
        EXPECT_NEAR(t.viscosity_pa_s, 84.1527945 * micropascal_second, 5e-14);
    }
}

// IAPWS R15-11 Table 8: region 2 states, full conductivity with critical enhancement.
TEST(IapwsTransportTest, Region2Table8Rows) {
    {
        // p = 0.3 MPa, T = 650 K.
        const if97::ThermodynamicState state = if97::region2(0.3 * megapascal, 650.0);
        const ThermalConductivityTerms t = thermal_conductivity_terms(state);
        // λ printed 0.0522311024 W/(m K), 10 decimals: half unit 5e-11.
        EXPECT_NEAR(t.thermal_conductivity_w_per_m_k, 0.0522311024, 5e-11);
        // λ̄₀ printed 51.8787461, 7 decimals: half unit 5e-8.
        EXPECT_NEAR(t.lambda0, 51.8787461, 5e-8);
        // λ̄₁ printed 1.00678943, 8 decimals: half unit 5e-9.
        EXPECT_NEAR(t.lambda1, 1.00678943, 5e-9);
        // λ₂ printed 1.29246457e-7 W/(m K): half unit 5e-16.
        EXPECT_NEAR(t.lambda2_w_per_m_k, 1.29246457e-7, 5e-16);
        // ρ printed 0.100452141 × 10 kg/m³ = 1.00452141 kg/m³, 8 decimals: half unit 5e-9.
        EXPECT_NEAR(state.density_kg_per_m3, 1.00452141, 5e-9);
        // (∂ρ/∂p)_T at (ρ, T) printed 3.36351419 × 10⁻⁶, half unit 5e-15.
        EXPECT_NEAR(state.drho_dp_kg_per_m3_pa, 3.36351419e-6, 5e-15);
        // (∂ρ/∂p)_T at (ρ, T_R) printed 2.23819386 × 10⁻⁶, half unit 5e-15.
        EXPECT_NEAR(t.drho_dp_reference_kg_per_m3_pa, 2.23819386e-6, 5e-15);
        // ξ printed 1.04305448 × 10⁻³ nm = 1.04305448e-12 m, half unit 5e-21 m.
        EXPECT_NEAR(t.correlation_length_m, 1.04305448e-12, 5e-21);
        // c_p printed 2070.10035 J/(kg K), 5 decimals: half unit 5e-6.
        EXPECT_NEAR(state.cp_j_per_kg_k, 2070.10035, 5e-6);
        // c_v printed 1596.75313 J/(kg K), 5 decimals: half unit 5e-6.
        EXPECT_NEAR(state.cv_j_per_kg_k, 1596.75313, 5e-6);
        // Z printed 1.21437275 × 10⁻³, half unit 5e-12.
        EXPECT_NEAR(t.z_function, 1.21437275e-3, 5e-12);
        // μ printed 23.4877453 μPa s, 7 decimals: half unit 5e-14 Pa s after conversion.
        EXPECT_NEAR(t.viscosity_pa_s, 23.4877453 * micropascal_second, 5e-14);
    }
    {
        // p = 50 MPa, T = 800 K.
        const if97::ThermodynamicState state = if97::region2(50.0 * megapascal, 800.0);
        const ThermalConductivityTerms t = thermal_conductivity_terms(state);
        EXPECT_NEAR(t.thermal_conductivity_w_per_m_k, 0.177709914, 5e-10);
        EXPECT_NEAR(t.lambda0, 69.8329394, 5e-8);
        EXPECT_NEAR(t.lambda1, 2.44965343, 5e-9);
        EXPECT_NEAR(t.lambda2_w_per_m_k, 0.00664341394, 5e-12);
        EXPECT_NEAR(state.density_kg_per_m3, 218.030012, 5e-7);
        EXPECT_NEAR(state.drho_dp_kg_per_m3_pa, 6.61484493e-6, 5e-15);
        EXPECT_NEAR(t.drho_dp_reference_kg_per_m3_pa, 3.12182530e-6, 5e-15);
        EXPECT_NEAR(t.correlation_length_m, 0.193491903 * nanometre, 5e-19);
        EXPECT_NEAR(state.cp_j_per_kg_k, 5907.18707, 5e-6);
        EXPECT_NEAR(state.cv_j_per_kg_k, 2523.43426, 5e-6);
        EXPECT_NEAR(t.z_function, 0.137263826, 5e-10);
        EXPECT_NEAR(t.viscosity_pa_s, 39.3727534 * micropascal_second, 5e-14);
    }
}

// IAPWS R15-11 Table 9: region 3 states at T = 647.35 K beside the critical point, where the
// enhancement is as large as the background and more. All printed digits.
TEST(IapwsTransportTest, Region3Table9Rows) {
    struct Row {
        double density;
        double conductivity_mw;
        double lambda1;
        double lambda2_mw;
        double drho_dp_per_mpa;
        double drho_dp_reference_per_mpa;
        double correlation_length_nm;
        double cp_kj;
        double cv_kj;
        double z;
        double viscosity_micro;
    };
    for (const Row& row : {Row{.density = 222.0,
                               .conductivity_mw = 0.366879411e3,
                               .lambda1 = 0.348407362e1,
                               .lambda2_mw = 0.187183159e3,
                               .drho_dp_per_mpa = 0.177778595e3,
                               .drho_dp_reference_per_mpa = 0.311832789e1,
                               .correlation_length_nm = 0.158223683e1,
                               .cp_kj = 0.101054488e3,
                               .cv_kj = 0.437466458e1,
                               .z = 0.217577777,
                               .viscosity_micro = 0.312204749e2},
                           Row{.density = 322.0,
                               .conductivity_mw = 0.124182415e4,
                               .lambda1 = 0.496819532e1,
                               .lambda2_mw = 0.985582122e3,
                               .drho_dp_per_mpa = 0.692651138e4,
                               .drho_dp_reference_per_mpa = 0.275192511e1,
                               .correlation_length_nm = 0.124722016e2,
                               .cp_kj = 0.312090124e4,
                               .cv_kj = 0.452163449e1,
                               .z = 0.322306729e-1,
                               .viscosity_micro = 0.393455495e2}}) {
        SCOPED_TRACE(row.density);
        const if97::ThermodynamicState state = if97::region3(row.density, 647.35);
        const ThermalConductivityTerms t = thermal_conductivity_terms(state);
        // Nine digits printed: half a unit of the last is at most 5e-9 of the value.
        const auto expect_printed = [](double value, double printed) {
            EXPECT_NEAR(value / printed, 1.0, 5e-9);
        };
        expect_printed(t.thermal_conductivity_w_per_m_k * 1.0e3, row.conductivity_mw);
        expect_printed(t.lambda0, 0.515764797e2);
        expect_printed(t.lambda1, row.lambda1);
        expect_printed(t.lambda2_w_per_m_k * 1.0e3, row.lambda2_mw);
        expect_printed(state.drho_dp_kg_per_m3_pa * 1.0e6, row.drho_dp_per_mpa);
        expect_printed(t.drho_dp_reference_kg_per_m3_pa * 1.0e6, row.drho_dp_reference_per_mpa);
        expect_printed(t.correlation_length_m * 1.0e9, row.correlation_length_nm);
        expect_printed(state.cp_j_per_kg_k * 1.0e-3, row.cp_kj);
        expect_printed(state.cv_j_per_kg_k * 1.0e-3, row.cv_kj);
        expect_printed(t.z_function, row.z);
        expect_printed(t.viscosity_pa_s * 1.0e6, row.viscosity_micro);
    }
}

} // namespace nts::th
