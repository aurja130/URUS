// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The time integration of one node (TM §11.1–§11.3): identities each piece must hold. The weights
// are compared with their integrals in tests/verification/infinite_medium_kinetics_test.cpp.

#include "nts/io/nodal_library.hpp"
#include "nts/kinetics/time_integration.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace nts::kinetics {
namespace {

// Eight groups of different size; group 5 is empty.
constexpr std::array<double, delayed_group_count> fraction{2.0e-4, 1.0e-3, 9.0e-4, 2.0e-3,
                                                           8.0e-4, 0.0,    6.0e-4, 3.0e-4};
constexpr std::array<double, delayed_group_count> decay{0.0125, 0.0283, 0.0425, 0.133,
                                                        0.292,  0.0,    1.63,   3.55};

double sum(const std::array<double, delayed_group_count>& values) {
    double total = 0.0;
    for (const double value : values) {
        total += value;
    }
    return total;
}

} // namespace

TEST(PrecursorWeights, SumToWhatAConstantSourceEmits) {
    for (const double x : {0.0, 1.0e-9, 1.0e-3, 0.4999999, 0.5, 2.0, 700.0}) {
        for (const double ratio : {0.0, 0.5, 1.0, 3.0}) {
            const PrecursorWeights w = precursor_weights(x, ratio);
            EXPECT_NEAR(w.before_previous + w.previous + w.current, -std::expm1(-x), 1.0e-15);
            EXPECT_EQ(w.decay, std::exp(-x));
        }
    }
}

TEST(PrecursorWeights, ALinearSourceUsesTheLastTwoLevelsOnly) {
    EXPECT_EQ(precursor_weights(0.3, 0.0).before_previous, 0.0);
    EXPECT_EQ(precursor_weights(3.0, 0.0).before_previous, 0.0);
}

// The series and the recurrences meet at x = 0.5.
TEST(DecayMoments, AreContinuousWhereTheFormulaChanges) {
    const std::array<double, 3> below = decay_moments(std::nextafter(0.5, 0.0));
    const std::array<double, 3> above = decay_moments(0.5);
    for (std::size_t j = 0; j < 3; ++j) {
        EXPECT_NEAR(below[j], above[j], 2.0e-15) << j;
    }
}

TEST(Precursors, StayInEquilibriumWithAConstantSource) {
    constexpr double psi = 3.0e12;
    const PrecursorDensities start = equilibrium_precursors(fraction, decay, psi);
    EXPECT_EQ(start[5], 0.0);
    const PastFissionSource past{.before_previous = psi, .previous = psi};
    for (const double step : {1.0e-6, 0.1, 1.0e4}) {
        const GroupWeights weights = group_weights(decay, step, 1.0);
        const PrecursorDensities next =
            advance_precursors(fraction, decay, weights, start, past, psi);
        for (std::size_t k = 0; k < delayed_group_count; ++k) {
            EXPECT_NEAR(next[k], start[k], 1.0e-14 * start[k]) << k;
        }
        // The delayed source is then βψ, whatever the split into known and unknown.
        const DelayedSource source = delayed_source(fraction, decay, weights, start, past);
        EXPECT_NEAR(source.known + (source.weight * psi), sum(fraction) * psi, 1.0e-14 * psi);
        EXPECT_EQ(source.total_fraction, sum(fraction));
    }
}

// (11.6) is λ·(11.4) summed over the groups, for sources that change.
TEST(Precursors, TheDelayedSourceIsTheirDecayRate) {
    const PastFissionSource past{.before_previous = 1.0, .previous = 1.3};
    constexpr double psi = 2.1;
    const PrecursorDensities start = equilibrium_precursors(fraction, decay, 0.7);
    const GroupWeights weights = group_weights(decay, 0.8, 1.6);
    const PrecursorDensities next = advance_precursors(fraction, decay, weights, start, past, psi);
    double rate = 0.0;
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        rate += decay[k] * next[k];
    }
    const DelayedSource source = delayed_source(fraction, decay, weights, start, past);
    EXPECT_NEAR(source.known + (source.weight * psi), rate, 1.0e-15);
}

// An empty group (β = λ = 0) adds nothing and never divides by its λ.
TEST(Precursors, AnEmptyGroupStaysEmpty) {
    const std::array<double, delayed_group_count> none{};
    const GroupWeights weights = group_weights(none, 2.0, 1.0);
    const PrecursorDensities start = equilibrium_precursors(none, none, 5.0);
    const PastFissionSource past{.before_previous = 5.0, .previous = 6.0};
    EXPECT_EQ(start, none);
    EXPECT_EQ(advance_precursors(none, none, weights, start, past, 7.0), none);
    const DelayedSource source = delayed_source(none, none, weights, start, past);
    EXPECT_EQ(source.known, 0.0);
    EXPECT_EQ(source.weight, 0.0);
}

// With α = 0, (11.2) is the plain theta method: φ/(θvΔt) + ΘR.
TEST(ThetaTerms, WithoutTheTransformAreThoseOfTheThetaMethod) {
    const ThetaTerms half = theta_terms(0.5, 0.0, 2.0e-6, 0.01, 4.0, 3.0e-3);
    EXPECT_DOUBLE_EQ(half.removal, 4.0e-4);
    EXPECT_DOUBLE_EQ(half.source, (4.0e-4 * 4.0) + 3.0e-3);
    const ThetaTerms implicit = theta_terms(1.0, 0.0, 2.0e-6, 0.01, 4.0, 3.0e-3);
    EXPECT_DOUBLE_EQ(implicit.removal, 2.0e-4);
    EXPECT_DOUBLE_EQ(implicit.source, 2.0e-4 * 4.0); // no old residual
}

// A flux that grows as e^{αt} with R = (α/v) φ solves (11.2) exactly at any step.
TEST(ThetaTerms, APureExponentialIsExact) {
    constexpr double alpha = 7.0;
    constexpr double inverse_velocity = 3.0e-6;
    constexpr double step = 0.2;
    constexpr double flux = 5.0;
    for (const double theta : {0.5, 0.75, 1.0}) {
        const ThetaTerms terms = theta_terms(theta, alpha, inverse_velocity, step, flux,
                                             alpha * inverse_velocity * flux);
        const double next = flux * std::exp(alpha * step);
        // removal φ^n − R^n = S^n with R^n = (α/v) φ^n
        EXPECT_NEAR((terms.removal * next) - (alpha * inverse_velocity * next), terms.source,
                    1.0e-14 * terms.source);
    }
}

TEST(InversePeriod, IsTheGrowthRateWithinItsLimit) {
    EXPECT_DOUBLE_EQ(inverse_period(std::exp(0.3), 1.0, 0.1, 0.1, 1.0), 3.0);
    EXPECT_DOUBLE_EQ(inverse_period(std::exp(-0.3), 1.0, 0.1, 0.1, 1.0), -3.0);
    // |α| Δt <= limit, on the new step.
    EXPECT_DOUBLE_EQ(inverse_period(std::exp(0.3), 1.0, 0.1, 1.0, 1.0), 1.0);
    EXPECT_DOUBLE_EQ(inverse_period(std::exp(-0.3), 1.0, 0.1, 1.0, 1.0), -1.0);
}

TEST(InversePeriod, IsZeroWhereAFluxIsNotPositive) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (const double bad : {0.0, -1.0, nan, infinity}) {
        EXPECT_EQ(inverse_period(bad, 1.0, 0.1, 0.1, 1.0), 0.0);
        EXPECT_EQ(inverse_period(1.0, bad, 0.1, 0.1, 1.0), 0.0);
    }
}

} // namespace nts::kinetics
