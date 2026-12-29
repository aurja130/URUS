// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/nodal_library.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <vector>

namespace nts {
namespace {

constexpr double relative_tolerance = 1e-12;

// One fuelled node with fission, the poison data of TM §10.1 and the decay constants of the
// fixture: I-135, Xe-135, Pm-149.
NodeCrossSections fuelled_node() {
    NodeCrossSections node;
    node.fission_per_cm = std::array<double, 2>{0.01, 0.10};
    PoisonData poison;
    poison.xenon_absorption_cm2 = {1.0e-22, 2.6e-18};
    poison.samarium_absorption_cm2 = {2.0e-21, 4.0e-20};
    poison.fission_yield = std::array<double, 3>{0.0639, 0.0025, 0.0113};
    node.poison = poison;
    node.absorption_per_cm = {0.02, 0.08};
    node.down_scatter_per_cm = 0.01;
    node.removal_per_cm = {0.03, 0.08};
    return node;
}

DecayChains fixture_chains() {
    DecayChains chains;
    chains.decay_constant = {2.93e-5, 2.11e-5, 3.63e-6};
    return chains;
}

void expect_relative(double actual, double expected) {
    EXPECT_NEAR(actual, expected, relative_tolerance * std::abs(expected));
}

TEST(PoisonsTest, ZeroDensitiesHaveOneZeroEntryPerNode) {
    const PoisonDensities densities = zero_poison_densities(3);
    EXPECT_EQ(densities.iodine_per_cm3, std::vector<double>(3, 0.0));
    EXPECT_EQ(densities.xenon_per_cm3, std::vector<double>(3, 0.0));
    EXPECT_EQ(densities.promethium_per_cm3, std::vector<double>(3, 0.0));
    EXPECT_EQ(densities.samarium_per_cm3, std::vector<double>(3, 0.0));
}

TEST(PoisonsTest, EquilibriumMatchesHandValuesAtSeveralFluxLevels) {
    const DecayChains chains = fixture_chains();
    const NodeCrossSections node = fuelled_node();
    if (!node.poison || !node.poison->fission_yield || !node.fission_per_cm) {
        FAIL() << "the fixture node lacks its poison or fission data";
    }
    const PoisonData& poison = *node.poison;
    const std::array<double, 3>& gamma = *node.poison->fission_yield;
    const std::array<double, 2> fission = *node.fission_per_cm;

    for (const double level : {1.0e12, 1.0e13, 5.0e14}) {
        const std::vector<NodeCrossSections> nodes{node};
        const std::vector<double> flux{level, 0.5 * level};
        PoisonDensities densities = zero_poison_densities(1);
        const PoisonUpdateRecord record = equilibrium_poison_update(nodes, flux, chains, densities);

        const double rate = (fission[0] * flux[0]) + (fission[1] * flux[1]);
        const double xenon_rate =
            (poison.xenon_absorption_cm2[0] * flux[0]) + (poison.xenon_absorption_cm2[1] * flux[1]);
        const double samarium_rate = (poison.samarium_absorption_cm2[0] * flux[0]) +
                                     (poison.samarium_absorption_cm2[1] * flux[1]);
        expect_relative(densities.iodine_per_cm3[0], gamma[0] * rate / chains.decay_constant[0]);
        expect_relative(densities.xenon_per_cm3[0],
                        (gamma[0] + gamma[1]) * rate / (chains.decay_constant[1] + xenon_rate));
        expect_relative(densities.promethium_per_cm3[0],
                        gamma[2] * rate / chains.decay_constant[2]);
        expect_relative(densities.samarium_per_cm3[0], gamma[2] * rate / samarium_rate);
        EXPECT_EQ(record.skipped_nodes, 0);
    }
}

TEST(PoisonsTest, NodeWithoutFissionHasExactlyZeroDensities) {
    NodeCrossSections node = fuelled_node();
    node.fission_per_cm = std::array<double, 2>{0.0, 0.0};
    const std::vector<NodeCrossSections> nodes{node};
    const std::vector<double> flux{1.0e13, 5.0e12};
    PoisonDensities densities{.iodine_per_cm3 = {7.0},
                              .xenon_per_cm3 = {7.0},
                              .promethium_per_cm3 = {7.0},
                              .samarium_per_cm3 = {7.0}};

    const PoisonUpdateRecord record =
        equilibrium_poison_update(nodes, flux, fixture_chains(), densities);

    EXPECT_EQ(densities.iodine_per_cm3[0], 0.0);
    EXPECT_EQ(densities.xenon_per_cm3[0], 0.0);
    EXPECT_EQ(densities.promethium_per_cm3[0], 0.0);
    EXPECT_EQ(densities.samarium_per_cm3[0], 0.0);
    EXPECT_EQ(record.skipped_nodes, 0);
    EXPECT_EQ(record.xenon_density_change, 0.0);
}

TEST(PoisonsTest, UndefinedNodesKeepTheirDensitiesAndAreCounted) {
    const std::vector<double> bad_fluxes{0.0, -1.0e12, std::numeric_limits<double>::quiet_NaN(),
                                         std::numeric_limits<double>::infinity()};
    for (const std::size_t group : {0U, 1U}) {
        for (const double bad : bad_fluxes) {
            SCOPED_TRACE(std::format("group {} flux {}", group, bad));
            const std::vector<NodeCrossSections> nodes{fuelled_node()};
            std::vector<double> flux{1.0e12, 1.0e12};
            flux[group] = bad;
            PoisonDensities densities{.iodine_per_cm3 = {1.0},
                                      .xenon_per_cm3 = {2.0},
                                      .promethium_per_cm3 = {3.0},
                                      .samarium_per_cm3 = {4.0}};

            const PoisonUpdateRecord record =
                equilibrium_poison_update(nodes, flux, fixture_chains(), densities);

            EXPECT_EQ(densities.iodine_per_cm3[0], 1.0);
            EXPECT_EQ(densities.xenon_per_cm3[0], 2.0);
            EXPECT_EQ(densities.promethium_per_cm3[0], 3.0);
            EXPECT_EQ(densities.samarium_per_cm3[0], 4.0);
            EXPECT_EQ(record.skipped_nodes, 1);
        }
    }
}

TEST(PoisonsTest, ZeroSamariumAbsorptionRateIsUndefined) {
    NodeCrossSections node = fuelled_node();
    if (!node.poison) {
        FAIL() << "the fixture node lacks its poison data";
    }
    node.poison->samarium_absorption_cm2 = {0.0, 0.0};
    const std::vector<NodeCrossSections> nodes{node};
    const std::vector<double> flux{1.0e12, 1.0e12};
    PoisonDensities densities{.iodine_per_cm3 = {1.0},
                              .xenon_per_cm3 = {2.0},
                              .promethium_per_cm3 = {3.0},
                              .samarium_per_cm3 = {4.0}};

    const PoisonUpdateRecord record =
        equilibrium_poison_update(nodes, flux, fixture_chains(), densities);

    EXPECT_EQ(densities.samarium_per_cm3[0], 4.0);
    EXPECT_EQ(record.skipped_nodes, 1);
}

TEST(PoisonsTest, XenonChangeIsRelativeToNewDensity) {
    const std::vector<NodeCrossSections> nodes{fuelled_node()};
    const std::vector<double> flux{1.0e13, 5.0e12};
    PoisonDensities densities = zero_poison_densities(1);
    densities.xenon_per_cm3[0] = 1.0e10;

    const PoisonUpdateRecord record =
        equilibrium_poison_update(nodes, flux, fixture_chains(), densities);

    const double new_density = densities.xenon_per_cm3[0];
    EXPECT_NEAR(record.xenon_density_change, std::abs(new_density - 1.0e10) / new_density,
                relative_tolerance);
}

TEST(PoisonsTest, NewZeroXenonDensityIsLeftOutOfTheChange) {
    NodeCrossSections node = fuelled_node();
    if (!node.poison) {
        FAIL() << "the fixture node lacks its poison data";
    }
    node.poison->fission_yield = std::array<double, 3>{0.0, 0.0, 0.0113};
    const std::vector<NodeCrossSections> nodes{node};
    const std::vector<double> flux{1.0e13, 5.0e12};
    PoisonDensities densities = zero_poison_densities(1);

    const PoisonUpdateRecord record =
        equilibrium_poison_update(nodes, flux, fixture_chains(), densities);

    EXPECT_EQ(densities.xenon_per_cm3[0], 0.0);
    EXPECT_EQ(record.xenon_density_change, 0.0);
}

TEST(PoisonsTest, ApplyPoisonAbsorptionAddsSigmaTimesDensityAndRebuildsRemoval) {
    const NodeCrossSections node = fuelled_node();
    const NodeCrossSections before = node;
    std::vector<NodeCrossSections> nodes{node};
    PoisonDensities densities = zero_poison_densities(1);
    densities.xenon_per_cm3[0] = 3.0e9;
    densities.samarium_per_cm3[0] = 2.0e10;

    apply_poison_absorption(nodes, densities);

    if (!before.poison) {
        FAIL() << "the fixture node lacks its poison data";
    }
    const PoisonData& poison = *before.poison;
    for (std::size_t g = 0; g < 2; ++g) {
        const double expected = before.absorption_per_cm[g] +
                                (poison.xenon_absorption_cm2[g] * 3.0e9) +
                                (poison.samarium_absorption_cm2[g] * 2.0e10);
        EXPECT_EQ(nodes[0].absorption_per_cm[g], expected);
    }
    EXPECT_EQ(nodes[0].removal_per_cm[0],
              nodes[0].absorption_per_cm[0] + before.down_scatter_per_cm);
    EXPECT_EQ(nodes[0].removal_per_cm[1], nodes[0].absorption_per_cm[1]);
}

} // namespace
} // namespace nts
