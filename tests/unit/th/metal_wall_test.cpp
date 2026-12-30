// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// A wall of metal beside water (TM §17.2): a thin one against the exponential of two heat
// capacities, a thick one against the series solution of a slab, its balance, and its tables.

#include "nts/th/metal_wall.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <vector>

namespace {

using namespace nts::th; // NOLINT(google-build-using-namespace): the test is about this module

TEST(MetalWall, PropertiesFollowTheTables) {
    const WallProperties steel = wall_properties(WallMaterial::stainless_steel, 588.59);
    EXPECT_DOUBLE_EQ(steel.heat_capacity_j_per_m3_k, 4.224e6);
    EXPECT_NEAR(steel.conductivity_w_per_m_k, 15.5 + ((588.59 - 373.0) / 327.0 * 5.5), 1e-12);
    const WallProperties inconel = wall_properties(WallMaterial::inconel, 644.35);
    EXPECT_NEAR(inconel.conductivity_w_per_m_k, 0.5 * (19.02 + 20.79), 1e-12);
    EXPECT_NEAR(inconel.heat_capacity_j_per_m3_k, 4.201e6 + (0.7135 * 0.122e6), 1e-6);
    EXPECT_EQ(wall_properties(WallMaterial::stainless_steel, 200.0).conductivity_w_per_m_k, 15.5);
}

// Water of a given heat capacity and a thin wall: their difference dies as exp(-t G (1/C + 1/M)).
TEST(MetalWall, AThinWallAndItsWaterMeetExponentially) {
    const MetalWall wall{.area_m2 = 10.0,
                         .thickness_m = 0.001,
                         .material = WallMaterial::inconel,
                         .layers = 1,
                         .heat_transfer_coefficient_w_per_m2_k = 2000.0};
    constexpr double water_j_per_k = 9.0e4;
    constexpr double start_k = 573.0;
    constexpr double difference_k = 1.0e-3; // so small that the properties stay
    const WallProperties metal = wall_properties(wall.material, start_k);
    const double metal_j_per_k = wall.area_m2 * wall.thickness_m * metal.heat_capacity_j_per_m3_k;
    const double conductance =
        wall.area_m2 / ((1.0 / wall.heat_transfer_coefficient_w_per_m2_k) +
                        (0.5 * wall.thickness_m / metal.conductivity_w_per_m_k));
    const double rate = conductance * ((1.0 / water_j_per_k) + (1.0 / metal_j_per_k));
    std::vector<double> error;
    for (const int steps : {20, 40, 80}) {
        const double step_s = 1.0 / rate / steps;
        std::vector<double> layer{start_k};
        double water_k = start_k + difference_k;
        for (int n = 0; n < steps; ++n) {
            // The water at the end of the step, its heat linear in that temperature.
            const WallExchange given = wall_exchange(wall, layer, step_s);
            water_k = ((water_j_per_k * water_k) +
                       (step_s * given.conductance_w_per_k * given.rest_temperature_k)) /
                      (water_j_per_k + (step_s * given.conductance_w_per_k));
            const double stored = advance_wall(wall, water_k, step_s, layer);
            // Round-off of the layer's temperature, 600 K, not of the small heat.
            EXPECT_NEAR(stored, -given.heat_w(water_k) * step_s, 1e-12 * metal_j_per_k);
        }
        error.push_back(std::abs(((water_k - layer[0]) / difference_k) - std::exp(-1.0)));
        EXPECT_NEAR((water_j_per_k * (water_k - start_k - difference_k)) +
                        (metal_j_per_k * (layer[0] - start_k)),
                    0.0, 1e-7 * metal_j_per_k);
    }
    EXPECT_NEAR(std::log2(error[0] / error[1]), 1.0, 0.1);
    EXPECT_NEAR(std::log2(error[1] / error[2]), 1.0, 0.1);
}

// The heat a slab has taken from water of a constant higher temperature, over what it takes in the
// end: 1 - sum of 2 B^2 / (z^2 (B^2 + B + z^2)) exp(-z^2 F) over the roots of z tan z = B.
double slab_series(double biot, double fourier) {
    double sum = 0.0;
    for (int n = 0; n < 400; ++n) {
        double low = n * std::numbers::pi;
        double high = low + (0.5 * std::numbers::pi);
        for (int halving = 0; halving < 60; ++halving) {
            const double middle = 0.5 * (low + high);
            (middle * std::tan(middle) < biot ? low : high) = middle;
        }
        const double z = 0.5 * (low + high);
        sum += 2.0 * biot * biot / (z * z * ((biot * biot) + biot + (z * z))) *
               std::exp(-z * z * fourier);
    }
    return 1.0 - sum;
}

// Zion's vessel wall in layers of 5 mm: 2 % in the heat from half a minute on (plan §5).
TEST(MetalWall, AThickWallTakesHeatAsASlab) {
    const MetalWall wall{.area_m2 = 1.0,
                         .thickness_m = 0.28,
                         .material = WallMaterial::stainless_steel,
                         .layers = 56,
                         .heat_transfer_coefficient_w_per_m2_k = 20000.0};
    constexpr double start_k = 560.0;
    constexpr double step_k = 1.0e-2;
    const WallProperties metal = wall_properties(wall.material, start_k);
    const double biot =
        wall.heat_transfer_coefficient_w_per_m2_k * wall.thickness_m / metal.conductivity_w_per_m_k;
    std::vector<double> layers(wall.layers, start_k);
    double taken = 0.0;
    double time_s = 0.0;
    constexpr double dt_s = 0.1;
    for (const double until_s : {30.0, 60.0, 300.0, 1800.0}) {
        while (time_s < until_s - (0.5 * dt_s)) {
            taken += advance_wall(wall, start_k + step_k, dt_s, layers);
            time_s += dt_s;
        }
        const double fourier =
            metal.conductivity_w_per_m_k * time_s /
            (metal.heat_capacity_j_per_m3_k * wall.thickness_m * wall.thickness_m);
        const double part = taken / (wall.thickness_m * metal.heat_capacity_j_per_m3_k * step_k);
        const double expected = slab_series(biot, fourier);
        EXPECT_NEAR(part, expected, 0.02 * expected) << time_s;
    }
    EXPECT_TRUE(std::ranges::is_sorted(layers, std::ranges::greater{})); // warmest at the water
}

TEST(MetalWall, AWallAtTheTemperatureOfItsWaterGivesNothing) {
    const MetalWall wall{.area_m2 = 3.0,
                         .thickness_m = 0.05,
                         .material = WallMaterial::stainless_steel,
                         .layers = 10,
                         .heat_transfer_coefficient_w_per_m2_k = 1.0e4};
    std::vector<double> layers(wall.layers, 565.0);
    const WallExchange given = wall_exchange(wall, layers, 2.0);
    EXPECT_NEAR(given.heat_w(565.0), 0.0, 1e-12 * given.conductance_w_per_k * 565.0);
    EXPECT_NEAR(given.heat_w(564.0), given.conductance_w_per_k,
                1e-12 * given.conductance_w_per_k * 565.0);
    EXPECT_NEAR(advance_wall(wall, 565.0, 2.0, layers), 0.0,
                1e-12 * wall.area_m2 * wall.thickness_m * 4.0e6 * 565.0);
    for (const double layer : layers) {
        EXPECT_NEAR(layer, 565.0, 1e-12 * 565.0);
    }
}

TEST(MetalWall, TwoWallsActAsTheirSum) {
    const WallExchange a{.conductance_w_per_k = 100.0, .rest_temperature_k = 560.0};
    const WallExchange b{.conductance_w_per_k = 300.0, .rest_temperature_k = 580.0};
    EXPECT_NEAR(together(a, b).heat_w(550.0), a.heat_w(550.0) + b.heat_w(550.0), 1e-9);
    EXPECT_EQ(together({}, {}).heat_w(550.0), 0.0);
}

} // namespace
