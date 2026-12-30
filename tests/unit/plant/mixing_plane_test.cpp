// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// How a mixing plane shares its water (TM §17.2a): both flow balances at random flows, the limits
// of the mixing width, and a loop whose flow goes to zero (milestone 4 plan §5).

#include "nts/plant/mixing_plane.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <random>
#include <vector>

namespace {

using nts::plant::PlaneVector;
using nts::plant::stream_shares;

PlaneVector direction(double degree) {
    const double angle = degree * std::numbers::pi / 180.0;
    return {.x = std::cos(angle), .y = std::sin(angle)};
}

// A round core of assemblies on a square lattice, over the radius of a circle of their area.
std::vector<PlaneVector> core_places() {
    std::vector<PlaneVector> places;
    for (int j = -7; j <= 7; ++j) {
        for (int i = -7; i <= 7; ++i) {
            if ((i * i) + (j * j) <= 61) {
                places.push_back({.x = static_cast<double>(i), .y = static_cast<double>(j)});
            }
        }
    }
    const double radius = std::sqrt(static_cast<double>(places.size()) / std::numbers::pi);
    for (PlaneVector& place : places) {
        place.x /= radius;
        place.y /= radius;
    }
    return places;
}

double sum_of(const std::vector<double>& values) {
    return std::accumulate(values.begin(), values.end(), 0.0);
}

TEST(MixingPlane, EveryLoopGivesItsFlowAndEveryAssemblyGetsItsOwn) {
    std::mt19937 random(45); // NOLINT(bugprone-random-generator-seed): the same case every time
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    for (int trial = 0; trial < 200; ++trial) {
        const int loops = 1 + (trial % 6);
        std::vector<double> few;
        std::vector<PlaneVector> few_place;
        std::vector<double> many;
        std::vector<PlaneVector> many_place = core_places();
        many.reserve(many_place.size() + 6);
        for (std::size_t c = 0; c < many_place.size(); ++c) {
            many.push_back(80.0 * (0.9 + (0.2 * uniform(random))));
        }
        for (int l = 0; l < loops; ++l) {
            const double kind = uniform(random);
            const PlaneVector place = direction(360.0 * uniform(random));
            // The first loop always brings water; of the others some run backwards or stand still.
            if (l > 0 && kind < 0.3) {
                many.push_back(kind < 0.1 ? 0.0 : 1500.0 * uniform(random));
                many_place.push_back(place);
            } else {
                few.push_back(kind > 0.9 ? 1.0e-9 : 100.0 + (5000.0 * uniform(random)));
                few_place.push_back(place);
            }
        }
        const double whole = sum_of(many);
        const double scale = whole / sum_of(few);
        const double width = std::pow(10.0, -1.5 + (3.0 * uniform(random)));
        const auto share = stream_shares({.flow_kg_per_s = few, .place = few_place},
                                         {.flow_kg_per_s = many, .place = many_place}, width);
        ASSERT_TRUE(share.has_value()) << trial << ": " << share.error();
        std::vector<double> given(few.size(), 0.0);
        for (std::size_t j = 0; j < many.size(); ++j) {
            double parts = 0.0;
            for (std::size_t i = 0; i < few.size(); ++i) {
                const double part = (*share)[(j * few.size()) + i];
                EXPECT_GE(part, 0.0);
                parts += part;
                given[i] += many[j] * part;
            }
            EXPECT_NEAR(parts, 1.0, 1e-12);
        }
        for (std::size_t i = 0; i < few.size(); ++i) {
            EXPECT_NEAR(given[i], scale * few[i], 1e-12 * whole) << trial << " width " << width;
        }
    }
}

TEST(MixingPlane, AVeryLargeWidthMixesPerfectly) {
    const std::vector<double> loops{3.0, 1.0, 4.0, 2.0};
    const std::vector<PlaneVector> places{direction(67), direction(113), direction(247),
                                          direction(293)};
    const std::vector<PlaneVector> core = core_places();
    const std::vector<double> flow(core.size(), 1.0);
    const auto share = stream_shares({.flow_kg_per_s = loops, .place = places},
                                     {.flow_kg_per_s = flow, .place = core}, 1.0e6);
    ASSERT_TRUE(share.has_value()) << share.error();
    for (std::size_t n = 0; n < share->size(); ++n) {
        EXPECT_NEAR((*share)[n], loops[n % 4] / 10.0, 1e-5);
    }
}

TEST(MixingPlane, ASmallWidthGivesSectorsWithStraightBorders) {
    const std::vector<double> loops(4, 1.0);
    const std::vector<PlaneVector> places{direction(0), direction(90), direction(180),
                                          direction(270)};
    const std::vector<PlaneVector> core = core_places();
    const std::vector<double> flow(core.size(), 1.0);
    const auto share = stream_shares({.flow_kg_per_s = loops, .place = places},
                                     {.flow_kg_per_s = flow, .place = core}, 0.01);
    ASSERT_TRUE(share.has_value()) << share.error();
    std::size_t clear = 0;
    for (std::size_t j = 0; j < core.size(); ++j) {
        // The borders between four equal loops are the diagonals.
        if (std::abs(std::abs(core[j].x) - std::abs(core[j].y)) / std::numbers::sqrt2 < 0.1) {
            continue;
        }
        const bool along_x = std::abs(core[j].x) > std::abs(core[j].y);
        const bool backwards = (along_x ? core[j].x : core[j].y) < 0.0;
        const std::size_t own = (along_x ? 0U : 1U) + (backwards ? 2U : 0U);
        EXPECT_GT((*share)[(4 * j) + own], 0.999) << core[j].x << ", " << core[j].y;
        ++clear;
    }
    EXPECT_GT(clear, 100U);
}

// One loop's flow from 1e-3 of the core's to as much the other way, when it takes water from the
// plane: no assembly notices more than 2 % of the difference between the loops.
TEST(MixingPlane, ASectorClosesWithoutAJump) {
    const std::vector<PlaneVector> core = core_places();
    const std::vector<PlaneVector> all{direction(67), direction(113), direction(247),
                                       direction(293)};
    const auto inlets = [&](double part) {
        std::vector<double> few{1.0, 1.0, 1.0};
        std::vector<PlaneVector> few_place{all[1], all[2], all[3]};
        std::vector<double> many(core.size(), 3.0 / static_cast<double>(core.size()));
        std::vector<PlaneVector> many_place = core;
        std::vector<double> value{0.0, 0.0, 0.0};
        if (part > 0.0) {
            few.push_back(3.0 * part);
            few_place.push_back(all[0]);
            value.push_back(1.0); // this loop's water differs by 1
        } else {
            many.push_back(-3.0 * part);
            many_place.push_back(all[0]);
        }
        const auto share = stream_shares({.flow_kg_per_s = few, .place = few_place},
                                         {.flow_kg_per_s = many, .place = many_place}, 0.2);
        EXPECT_TRUE(share.has_value());
        std::vector<double> result(core.size(), 0.0);
        for (std::size_t c = 0; c < core.size(); ++c) {
            for (std::size_t i = 0; i < few.size(); ++i) {
                result[c] += (*share)[(c * few.size()) + i] * value[i];
            }
        }
        return result;
    };
    const std::vector<double> before = inlets(1.0e-3);
    const std::vector<double> after = inlets(-1.0e-3);
    double largest = 0.0;
    for (std::size_t c = 0; c < core.size(); ++c) {
        largest = std::max(largest, std::abs(before[c] - after[c]));
    }
    EXPECT_GT(largest, 0.0);
    EXPECT_LT(largest, 0.02);
}

} // namespace
