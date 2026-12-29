// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The exact step of iodine, xenon, promethium and samarium (TM §10.3; milestone 3 plan §5): one
// step against poison_step_reference.csv, written by tools/references/poison_step.py, the xenon
// peak after a shutdown, the way to equilibrium and the weighting of the rates.

#include "nts/io/nodal_library.hpp"
#include "nts/xs/poisons.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace nts::verification {
namespace {

constexpr double iodine_decay = 2.93e-5; // s^-1, those of the reference
constexpr double xenon_decay = 2.11e-5;
constexpr double promethium_decay = 3.63e-6;

DecayChains chains() {
    DecayChains chains;
    chains.decay_constant = {iodine_decay, xenon_decay, promethium_decay};
    return chains;
}

constexpr PoisonRates at_power{.iodine_source = 4.0e12,
                               .xenon_source = 2.0e11,
                               .promethium_source = 7.0e11,
                               .xenon_absorption_per_s = 1.3e-4,
                               .samarium_absorption_per_s = 2.0e-6};

// TM Eq. (10.3).
PoisonDensities equilibrium(const PoisonRates& rates) {
    PoisonDensities densities;
    densities.iodine_per_cm3 = {rates.iodine_source / iodine_decay};
    densities.xenon_per_cm3 = {(rates.iodine_source + rates.xenon_source) /
                               (xenon_decay + rates.xenon_absorption_per_s)};
    densities.promethium_per_cm3 = {rates.promethium_source / promethium_decay};
    densities.samarium_per_cm3 = {rates.promethium_source / rates.samarium_absorption_per_s};
    return densities;
}

PoisonDensities advance(const PoisonDensities& start, const PoisonRates& rates, double step_s) {
    const std::array<PoisonRates, 1> both{rates};
    return advance_poisons(start, both, both, 0.5, step_s, chains());
}

double relative(double value, double reference) {
    return reference == 0.0 ? std::abs(value) : std::abs((value / reference) - 1.0);
}

double largest_difference(const PoisonDensities& a, const PoisonDensities& b) {
    return std::max({relative(a.iodine_per_cm3[0], b.iodine_per_cm3[0]),
                     relative(a.xenon_per_cm3[0], b.xenon_per_cm3[0]),
                     relative(a.promethium_per_cm3[0], b.promethium_per_cm3[0]),
                     relative(a.samarium_per_cm3[0], b.samarium_per_cm3[0])});
}

TEST(XenonTransient, OneStepMatchesTheReference) {
    std::ifstream file(NTS_POISON_STEP_REFERENCE);
    std::string line;
    ASSERT_TRUE(std::getline(file, line)) << "no reference";
    std::size_t rows = 0;
    while (std::getline(file, line)) {
        std::istringstream fields(line);
        std::string name;
        std::getline(fields, name, ',');
        std::vector<double> v;
        for (std::string field; std::getline(fields, field, ',');) {
            v.push_back(std::stod(field));
        }
        ASSERT_EQ(v.size(), 14U) << line;
        const PoisonDensities start{.iodine_per_cm3 = {v[1]},
                                    .xenon_per_cm3 = {v[2]},
                                    .promethium_per_cm3 = {v[3]},
                                    .samarium_per_cm3 = {v[4]}};
        const PoisonRates rates{.iodine_source = v[5],
                                .xenon_source = v[6],
                                .promethium_source = v[7],
                                .xenon_absorption_per_s = v[8],
                                .samarium_absorption_per_s = v[9]};
        const PoisonDensities expected{.iodine_per_cm3 = {v[10]},
                                       .xenon_per_cm3 = {v[11]},
                                       .promethium_per_cm3 = {v[12]},
                                       .samarium_per_cm3 = {v[13]}};
        const double difference = largest_difference(advance(start, rates, v[0]), expected);
        std::cout << name << ": " << difference << "\n";
        EXPECT_LE(difference, 1.0e-11) << name;
        ++rows;
    }
    EXPECT_EQ(rows, 10U);
}

// After a shutdown from equilibrium xenon rises on the iodine left. Its peak follows from the two
// exponentials: at the time where the derivative vanishes.
TEST(XenonTransient, TheShutdownPeakHasItsHeightAndTime) {
    const PoisonDensities start = equilibrium(at_power);
    const double fed = iodine_decay * start.iodine_per_cm3[0] / (iodine_decay - xenon_decay);
    const double own = start.xenon_per_cm3[0] + fed; // N(t) = own e^{-λ_X t} - fed e^{-λ_I t}
    const double peak_s =
        std::log(iodine_decay * fed / (xenon_decay * own)) / (iodine_decay - xenon_decay);
    const double peak =
        (own * std::exp(-xenon_decay * peak_s)) - (fed * std::exp(-iodine_decay * peak_s));

    constexpr double step_s = 100.0;
    PoisonDensities now = start;
    double highest = 0.0;
    double highest_s = 0.0;
    for (int n = 1; n <= 1000; ++n) {
        now = advance(now, PoisonRates{}, step_s);
        if (now.xenon_per_cm3[0] > highest) {
            highest = now.xenon_per_cm3[0];
            highest_s = step_s * n;
        }
    }
    std::cout << "peak " << peak / start.xenon_per_cm3[0] << " of the start after "
              << peak_s / 3600.0 << " h\n";
    EXPECT_LE(relative(highest, peak), 1.0e-6);
    EXPECT_LE(std::abs(highest_s - peak_s), step_s);
    // All of the promethium becomes samarium.
    EXPECT_LE(relative(now.samarium_per_cm3[0] + now.promethium_per_cm3[0],
                       start.samarium_per_cm3[0] + start.promethium_per_cm3[0]),
              1.0e-11);
}

// Constant power from zero, in steps of an hour for ten years and in one step.
TEST(XenonTransient, ConstantPowerLeadsToTheEquilibrium) {
    const PoisonDensities expected = equilibrium(at_power);
    PoisonDensities now = zero_poison_densities(1);
    for (int hour = 0; hour < 87600; ++hour) {
        now = advance(now, at_power, 3600.0);
    }
    EXPECT_LE(largest_difference(now, expected), 1.0e-8);
    EXPECT_LE(largest_difference(advance(zero_poison_densities(1), at_power, 1.0e12), expected),
              1.0e-8);
    // The equilibrium itself stays.
    EXPECT_LE(largest_difference(advance(expected, at_power, 3600.0), expected), 1.0e-14);
}

// The rates of a step are (1 - θ) those at its start plus θ those at its end.
TEST(XenonTransient, TheRatesFollowThetaOfTheStep) {
    const PoisonDensities start = equilibrium(at_power);
    const std::array<PoisonRates, 1> before{at_power};
    const std::array<PoisonRates, 1> after{};
    const PoisonDensities implicit = advance_poisons(start, before, after, 1.0, 3600.0, chains());
    EXPECT_EQ(implicit.xenon_per_cm3, advance(start, PoisonRates{}, 3600.0).xenon_per_cm3);
    const PoisonRates quarter{.iodine_source = 0.25 * at_power.iodine_source,
                              .xenon_source = 0.25 * at_power.xenon_source,
                              .promethium_source = 0.25 * at_power.promethium_source,
                              .xenon_absorption_per_s = 0.25 * at_power.xenon_absorption_per_s,
                              .samarium_absorption_per_s =
                                  0.25 * at_power.samarium_absorption_per_s};
    EXPECT_LE(largest_difference(advance_poisons(start, before, after, 0.75, 3600.0, chains()),
                                 advance(start, quarter, 3600.0)),
              1.0e-15);
}

} // namespace
} // namespace nts::verification
