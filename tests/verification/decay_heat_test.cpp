// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/decay_heat.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

// The decay heat of a node (TM §12, Eq. (18.1); milestone 3 plan §5) against the reference of
// tools/references/decay_heat.py and the energy balance.

namespace nts::test {
namespace {

// The rows (x, value) of one quantity of a reference file.
std::vector<std::pair<double, double>> reference(const std::string& quantity) {
    std::ifstream file(NTS_DECAY_HEAT_REFERENCE);
    std::vector<std::pair<double, double>> rows;
    std::string line;
    while (std::getline(file, line)) {
        const std::size_t first = line.find(',');
        const std::size_t second = line.find(',', first + 1);
        if (line.substr(0, first) == quantity) {
            rows.emplace_back(std::stod(line.substr(first + 1, second - first - 1)),
                              std::stod(line.substr(second + 1)));
        }
    }
    EXPECT_FALSE(rows.empty()) << quantity;
    return rows;
}

struct Groups {
    std::vector<double> constant;
    std::vector<double> fraction;
};

Groups groups_of(const std::string& nuclide) {
    Groups groups;
    for (const auto& [constant, fraction] : reference("fraction_" + nuclide)) {
        groups.constant.push_back(constant);
        groups.fraction.push_back(fraction);
    }
    return groups;
}

double sum(const std::vector<double>& values) {
    double total = 0.0;
    for (const double value : values) {
        total += value;
    }
    return total;
}

std::vector<double> equilibrium(const Groups& groups, double power_w) {
    std::vector<double> energy(groups.constant.size());
    couple::set_equilibrium_decay_energy(groups.fraction, groups.constant, power_w, energy);
    return energy;
}

TEST(DecayHeat, OneStepWithLinearPowerMatchesTheReference) {
    for (const std::string nuclide : {"U235", "U238"}) {
        const Groups groups = groups_of(nuclide);
        std::vector<double> energy = equilibrium(groups, 1.0);
        const double before = sum(energy);
        const double mean =
            couple::DecayHeatStep(groups.constant, 5.0).advance(groups.fraction, 1.0, 0.2, energy);
        const auto expected = reference("stored_" + nuclide);
        ASSERT_EQ(expected.size(), energy.size());
        for (std::size_t i = 0; i < energy.size(); ++i) {
            EXPECT_NEAR(energy[i], expected[i].second, 1.0e-12 * expected[i].second) << i;
        }
        // (18.1): the generated energy, 3 J, and what the groups gave up; the slow groups' store
        // sets the round-off.
        EXPECT_GT(mean, 0.6);
        EXPECT_NEAR(5.0 * mean, 3.0 + (before - sum(energy)), 1.0e-15 * before);
    }
}

// A steady power keeps the equilibrium at any step, and the thermal power is the fission power.
TEST(DecayHeat, EquilibriumStays) {
    const Groups groups = groups_of("U235");
    const std::vector<double> start = equilibrium(groups, 3.0);
    EXPECT_NEAR(couple::thermal_power_w(groups.fraction, groups.constant, start, 3.0), 3.0, 1e-14);
    for (const double step_s : {1.0e-3, 10.0, 1.0e6}) {
        std::vector<double> energy = start;
        const double mean = couple::DecayHeatStep(groups.constant, step_s)
                                .advance(groups.fraction, 3.0, 3.0, energy);
        EXPECT_NEAR(mean, 3.0, 1.0e-12);
        for (std::size_t i = 0; i < energy.size(); ++i) {
            EXPECT_NEAR(energy[i], start[i], 1.0e-13 * start[i]);
        }
    }
}

// The standard's own table, F(t)/κ of the fission power, after the 1e13 s of operation that it
// calls infinite (TM §12.3); its four digits leave 0.05 %.
TEST(DecayHeat, FollowsTheStandardAfterShutdown) {
    for (const std::string nuclide : {"U235", "U238"}) {
        const Groups groups = groups_of(nuclide);
        std::vector<double> energy(groups.constant.size(), 0.0);
        (void)couple::DecayHeatStep(groups.constant, 1.0e13)
            .advance(groups.fraction, 1.0, 1.0, energy);
        double now = 0.0;
        for (const auto& [t, expected] : reference("after_" + nuclide)) {
            (void)couple::DecayHeatStep(groups.constant, t - now)
                .advance(groups.fraction, 0.0, 0.0, energy);
            now = t;
            EXPECT_NEAR(couple::thermal_power_w(groups.fraction, groups.constant, energy, 0.0),
                        expected, 1.0e-3 * expected)
                << nuclide << " at " << t << " s";
        }
    }
}

// The heat handed over after a shutdown is the stored energy: with groups that empty within the
// run, all of it.
TEST(DecayHeat, EnergyAfterShutdownIsTheStoredEnergy) {
    const Groups groups{.constant = {10.0, 0.5, 0.02}, .fraction = {0.02, 0.03, 0.01}};
    std::vector<double> energy = equilibrium(groups, 1.0e6);
    const double stored = sum(energy);
    double delivered = 0.0;
    for (const double step_s : {0.01, 0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0}) {
        delivered += step_s * couple::DecayHeatStep(groups.constant, step_s)
                                  .advance(groups.fraction, 0.0, 0.0, energy);
    }
    EXPECT_NEAR(delivered, stored, 1.0e-13 * stored);
}

TEST(DecayHeat, WithoutGroupsTheThermalPowerIsTheFissionPower) {
    EXPECT_EQ(couple::thermal_power_w({}, {}, {}, 2.5), 2.5);
    EXPECT_EQ(couple::DecayHeatStep({}, 0.1).advance({}, 1.0, 2.0, {}), 1.5);
}

} // namespace
} // namespace nts::test
