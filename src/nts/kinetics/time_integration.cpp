// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/kinetics/time_integration.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace nts::kinetics {
namespace {

// Below this x the recurrences of TM Eq. (B.1) lose digits (a factor x^-2 in E_2).
constexpr double series_limit = 0.5;
// Terms of the series (B.2): at x = 0.5 the last is below 1e-17 of the first.
constexpr int series_terms = 14;

// Σ_{k=0} (-x)^k m!/(k + m)! with m = j + 1, so that E_j is this over j + 1 (TM Eq. (B.2)).
double moment_series(double x, int order) {
    const int m = order + 1;
    double sum = 1.0;
    for (int k = series_terms; k >= 1; --k) {
        sum = 1.0 - ((x / static_cast<double>(k + m)) * sum);
    }
    return sum / static_cast<double>(m);
}

} // namespace

std::array<double, 3> decay_moments(double x) {
    NTS_ASSERT(x >= 0.0, "a decay exponent is not negative");
    if (x < series_limit) {
        return {moment_series(x, 0), moment_series(x, 1), moment_series(x, 2)};
    }
    const double e0 = -std::expm1(-x) / x;
    const double e1 = (1.0 - e0) / x;
    return {e0, e1, (1.0 - (2.0 * e1)) / x};
}

PrecursorWeights precursor_weights(double x, double step_ratio) {
    const auto [e0, e1, e2] = decay_moments(x);
    PrecursorWeights weights;
    weights.decay = std::exp(-x);
    weights.before_previous = x * step_ratio * step_ratio * (e2 - e1) / (1.0 + step_ratio);
    weights.current = x * ((step_ratio * e2) + e1) / (1.0 + step_ratio);
    weights.previous = (x * e0) - weights.before_previous - weights.current;
    return weights;
}

PrecursorDensities equilibrium_precursors(const std::array<double, delayed_group_count>& fraction,
                                          const std::array<double, delayed_group_count>& decay,
                                          double fission_source) {
    PrecursorDensities densities{};
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        if (decay[k] > 0.0) {
            densities[k] = fraction[k] * fission_source / decay[k];
        }
    }
    return densities;
}

GroupWeights group_weights(const std::array<double, delayed_group_count>& decay, double step_s,
                           double step_ratio) {
    GroupWeights weights;
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        weights[k] = precursor_weights(decay[k] * step_s, step_ratio);
    }
    return weights;
}

DelayedSource delayed_source(const std::array<double, delayed_group_count>& fraction,
                             const std::array<double, delayed_group_count>& decay,
                             const GroupWeights& weights, const PrecursorDensities& densities,
                             const PastFissionSource& past) {
    DelayedSource source;
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        const PrecursorWeights& w = weights[k];
        source.known += (w.decay * decay[k] * densities[k]) +
                        (fraction[k] * ((w.before_previous * past.before_previous) +
                                        (w.previous * past.previous)));
        source.weight += fraction[k] * w.current;
        source.total_fraction += fraction[k];
    }
    return source;
}

PrecursorDensities advance_precursors(const std::array<double, delayed_group_count>& fraction,
                                      const std::array<double, delayed_group_count>& decay,
                                      const GroupWeights& weights,
                                      const PrecursorDensities& densities,
                                      const PastFissionSource& past, double fission_source) {
    PrecursorDensities next{};
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        const PrecursorWeights& w = weights[k];
        next[k] = w.decay * densities[k];
        if (decay[k] > 0.0) {
            next[k] += (fraction[k] / decay[k]) *
                       ((w.before_previous * past.before_previous) + (w.previous * past.previous) +
                        (w.current * fission_source));
        }
    }
    return next;
}

ThetaTerms theta_terms(double theta, double inverse_period, double inverse_velocity, double step_s,
                       double flux, double residual) {
    NTS_ASSERT(theta > 0.0 && theta <= 1.0 && step_s > 0.0,
               "a step has a length and 0 < theta <= 1");
    const double capital_theta = (1.0 / theta) - 1.0; // Θ of TM Eq. (11.1)
    const double rate = inverse_velocity / (theta * step_s);
    const double growth = inverse_period * inverse_velocity;
    return ThetaTerms{
        .removal = rate + growth,
        .source = std::exp(inverse_period * step_s) *
                  (((rate - (capital_theta * growth)) * flux) + (capital_theta * residual))};
}

double inverse_period(double flux, double flux_before, double step_before_s, double step_s,
                      double exponent_limit) {
    if (!std::isfinite(flux) || !std::isfinite(flux_before) || flux <= 0.0 || flux_before <= 0.0) {
        return 0.0;
    }
    const double limit = exponent_limit / step_s;
    return std::clamp(std::log(flux / flux_before) / step_before_s, -limit, limit);
}

} // namespace nts::kinetics
