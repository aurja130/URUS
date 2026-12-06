// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <expected>

namespace nts::th {
namespace {

double value_of(const std::expected<ConductivityResult, FuelRodError>& result) {
    EXPECT_TRUE(result.has_value());
    return result.has_value() ? result->conductivity_w_per_m_k : 0.0;
}

GasMixture pure(GasSpecies species) {
    GasMixture mixture{};
    mixture[static_cast<std::size_t>(species)] = 1.0;
    return mixture;
}

TEST(FuelMaterialsTest, UO2FlagsTemperaturesAboveTheCorrelationRange) {
    const auto at_bound = uo2_conductivity(uo2_max_temperature_k, 0.06);
    const auto above = uo2_conductivity(2670.5, 0.06);
    ASSERT_TRUE(at_bound.has_value());
    ASSERT_TRUE(above.has_value());
    EXPECT_FALSE(at_bound->clamped);
    EXPECT_TRUE(above->clamped);
    // Above the range the value is the one at the bound, not an extrapolation.
    EXPECT_EQ(above->conductivity_w_per_m_k, at_bound->conductivity_w_per_m_k);
}

TEST(FuelMaterialsTest, UO2PorosityMultipliesByOneMinusTwoAndHalfP) {
    const double dense = value_of(uo2_conductivity(1200.0, 0.0));
    const double porous = value_of(uo2_conductivity(1200.0, 0.06));
    EXPECT_NEAR(porous / dense, 1.0 - (2.5 * 0.06), 1e-12);
}

TEST(FuelMaterialsTest, UO2RejectsPorosityOutsideItsRange) {
    EXPECT_FALSE(uo2_conductivity(1000.0, uo2_max_porosity).has_value());
    EXPECT_FALSE(uo2_conductivity(1000.0, -0.01).has_value());
}

TEST(FuelMaterialsTest, ZircaloyFlagsBothBoundsAndHoldsTheNearestValue) {
    const ConductivityResult below = zircaloy_conductivity(299.5);
    const ConductivityResult lower = zircaloy_conductivity(zircaloy_min_temperature_k);
    const ConductivityResult upper = zircaloy_conductivity(zircaloy_max_temperature_k);
    const ConductivityResult above = zircaloy_conductivity(1800.5);
    EXPECT_TRUE(below.clamped);
    EXPECT_FALSE(lower.clamped);
    EXPECT_FALSE(upper.clamped);
    EXPECT_TRUE(above.clamped);
    EXPECT_EQ(below.conductivity_w_per_m_k, lower.conductivity_w_per_m_k);
    EXPECT_EQ(above.conductivity_w_per_m_k, upper.conductivity_w_per_m_k);
}

TEST(FuelMaterialsTest, ZircaloyMatchesMatproAtSixHundredKelvin) {
    // 7.51 + 2.09e-2·600 − 1.45e-5·600² + 7.67e-9·600³ = 16.48672 W m⁻¹ K⁻¹ (MATPRO-11 Eq.
    // (B-2.1)).
    EXPECT_NEAR(zircaloy_conductivity(600.0).conductivity_w_per_m_k, 16.48672, 1e-9);
}

TEST(FuelMaterialsTest, TheoreticalDensityAndPorosityFromDensity) {
    // Kolev Eq. (17.2.30) at 293.15 K gives about 10971.14 kg m⁻³.
    EXPECT_NEAR(uo2_theoretical_density_kg_per_m3(), 10971.14, 0.01);
    const auto zero = porosity_from_density(uo2_theoretical_density_kg_per_m3());
    ASSERT_TRUE(zero.has_value());
    EXPECT_EQ(*zero, 0.0);
    // The 1.6 % BEAVRS pellet density gives a porosity of 0.06 within the density rounding.
    const auto beavrs = porosity_from_density(10313.41);
    ASSERT_TRUE(beavrs.has_value());
    EXPECT_NEAR(*beavrs, 0.06, 1e-4);
}

TEST(FuelMaterialsTest, DensityOutsideTheValidRangeIsRejected) {
    const double td = uo2_theoretical_density_kg_per_m3();
    EXPECT_FALSE(porosity_from_density(0.6 * td).has_value());
    EXPECT_FALSE(porosity_from_density(1.001 * td).has_value());
}

TEST(FuelMaterialsTest, PureGasMixtureIsTheGasConductivity) {
    const double temperature_k = 650.0;
    for (std::size_t i = 0; i < gas_species_count; ++i) {
        const auto species = static_cast<GasSpecies>(i);
        const auto mixture = gas_mixture_conductivity_w_per_m_k(pure(species), temperature_k);
        ASSERT_TRUE(mixture.has_value());
        EXPECT_NEAR(*mixture, gas_conductivity_w_per_m_k(species, temperature_k),
                    1e-12 * gas_conductivity_w_per_m_k(species, temperature_k));
    }
}

TEST(FuelMaterialsTest, GasMixtureRejectsInvalidMoleFractions) {
    GasMixture sum_short{};
    sum_short[0] = 0.5;
    sum_short[3] = 0.4;
    EXPECT_FALSE(gas_mixture_conductivity_w_per_m_k(sum_short, 700.0).has_value());

    GasMixture negative{};
    negative[0] = 1.2;
    negative[3] = -0.2;
    EXPECT_FALSE(gas_mixture_conductivity_w_per_m_k(negative, 700.0).has_value());
}

} // namespace
} // namespace nts::th
