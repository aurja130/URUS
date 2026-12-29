// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// A pump's homologous curve (TM §17.4; milestone 4 plan §5, pump curve).

#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_network.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <utility>

namespace {

using nts::plant::CurveValue;
using nts::plant::evaluate;
using nts::plant::HomologousCurve;

const HomologousCurve& curve() {
    static const HomologousCurve instance{
        .by_speed = {{-1.0, 3.2}, {0.0, 1.6}, {0.6, 1.3}, {1.0, 1.0}},
        .by_forward_flow = {{0.0, -0.9}, {0.5, -0.3}, {1.0, 1.0}},
        .by_reversed_flow = {{-1.0, 3.2}, {-0.5, 2.0}, {0.0, 1.4}}};
    return instance;
}

TEST(HomologousCurve, TabledPointsAreExactOnEveryBranch) {
    EXPECT_EQ(evaluate(curve(), 1.0, 1.0).value, 1.0); // the rated point
    EXPECT_EQ(evaluate(curve(), 0.6, 1.0).value, 1.3);
    EXPECT_EQ(evaluate(curve(), 0.0, 1.0).value, 1.6);
    EXPECT_EQ(evaluate(curve(), -1.0, 1.0).value, 3.2);
    EXPECT_EQ(evaluate(curve(), 1.0, 0.5).value, -0.3);
    EXPECT_EQ(evaluate(curve(), -1.0, 0.5).value, 2.0);
    // A rotor at rest: the locked-rotor loss of either direction, and nothing without flow.
    EXPECT_EQ(evaluate(curve(), 1.0, 0.0).value, -0.9);
    EXPECT_EQ(evaluate(curve(), -1.0, 0.0).value, 1.4);
    EXPECT_EQ(evaluate(curve(), 0.0, 0.0).value, 0.0);
}

TEST(HomologousCurve, HeadGoesWithTheSquareOfSpeedAndFlowTogether) {
    for (const auto& [flow, speed] :
         {std::pair{0.7, 1.0}, std::pair{1.0, 0.4}, std::pair{-0.8, 0.3}}) {
        EXPECT_NEAR(evaluate(curve(), 3.0 * flow, 3.0 * speed).value,
                    9.0 * evaluate(curve(), flow, speed).value, 1e-13);
    }
}

TEST(HomologousCurve, TheBranchesMeetWithoutAJump) {
    for (const double flow : {1.0, -1.0}) {
        EXPECT_NEAR(evaluate(curve(), flow, 1.0 - 1e-12).value,
                    evaluate(curve(), flow, 1.0 + 1e-12).value, 1e-10);
    }
}

TEST(HomologousCurve, DerivativesAreThoseOfTheValue) {
    constexpr double step = 1e-6;
    for (const auto& [flow, speed] :
         {std::pair{0.7, 1.1}, std::pair{-0.5, 0.9}, std::pair{1.3, 0.4}, std::pair{-1.2, 0.8}}) {
        const CurveValue at = evaluate(curve(), flow, speed);
        EXPECT_NEAR(at.by_flow,
                    (evaluate(curve(), flow + step, speed).value -
                     evaluate(curve(), flow - step, speed).value) /
                        (2.0 * step),
                    1e-8);
        EXPECT_NEAR(at.by_speed,
                    (evaluate(curve(), flow, speed + step).value -
                     evaluate(curve(), flow, speed - step).value) /
                        (2.0 * step),
                    1e-8);
    }
}

} // namespace
