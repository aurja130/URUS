// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The value of a pump's homologous curve at a flow and a speed (TM §17.4).

#include "nts/plant/loop_network.hpp"

namespace nts::plant {

struct CurveValue {
    double value = 0.0;    // head over rated head, or torque over rated torque
    double by_flow = 0.0;  // its derivative with respect to the relative flow
    double by_speed = 0.0; // and the relative speed
};

// The curve at the relative flow v (either sign) and the relative speed a >= 0: a^2 f(v/a) for
// |v| <= a, else v^2 g(a/v), f and g linear between the points of their tables. Precondition: the
// branches cover the arguments of contract §9a.
[[nodiscard]] CurveValue evaluate(const HomologousCurve& curve, double relative_flow,
                                  double relative_speed);

} // namespace nts::plant
