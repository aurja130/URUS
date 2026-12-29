// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/homologous_curve.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_network.hpp"

#include <cmath>
#include <cstddef>
#include <span>

namespace nts::plant {
namespace {

struct Line {
    double value = 0.0;
    double slope = 0.0;
};

// At a tabled argument the interval below it, except at the first point.
Line interpolate(std::span<const CurvePoint> table, double argument) {
    NTS_ASSERT(table.size() >= 2, "a branch of a homologous curve needs two points");
    std::size_t upper = 1;
    while (upper + 1 < table.size() && table[upper][0] < argument) {
        ++upper;
    }
    const CurvePoint& high = table[upper];
    const CurvePoint& low = table[upper - 1];
    const double slope = (high[1] - low[1]) / (high[0] - low[0]);
    // From the nearer end, so that both tabled points come out exactly.
    const double value = argument - low[0] < high[0] - argument
                             ? low[1] + (slope * (argument - low[0]))
                             : high[1] - (slope * (high[0] - argument));
    return Line{.value = value, .slope = slope};
}

} // namespace

CurveValue evaluate(const HomologousCurve& curve, double relative_flow, double relative_speed) {
    const double v = relative_flow;
    const double a = relative_speed;
    NTS_ASSERT(a >= 0.0, "the rotor of a pump does not turn backwards");
    if (std::abs(v) <= a) {
        if (a == 0.0) {
            return {};
        }
        // a^2 f(v/a)
        const Line f = interpolate(curve.by_speed, v / a);
        return CurveValue{.value = a * a * f.value,
                          .by_flow = a * f.slope,
                          .by_speed = (2.0 * a * f.value) - (v * f.slope)};
    }
    // v^2 g(a/v)
    const Line g = interpolate(v > 0.0 ? curve.by_forward_flow : curve.by_reversed_flow, a / v);
    return CurveValue{.value = v * v * g.value,
                      .by_flow = (2.0 * v * g.value) - (a * g.slope),
                      .by_speed = v * g.slope};
}

} // namespace nts::plant
