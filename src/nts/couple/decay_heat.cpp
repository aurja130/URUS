// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/decay_heat.hpp"

#include "nts/common/invariant.hpp"
#include "nts/kinetics/time_integration.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <span>

namespace nts::couple {

void set_equilibrium_decay_energy(std::span<const double> fraction,
                                  std::span<const double> constant, double fission_power_w,
                                  std::span<double> energy_j) {
    NTS_ASSERT((fraction.size() == constant.size()) && (energy_j.size() == constant.size()),
               "one entry per decay-heat group");
    for (std::size_t i = 0; i < constant.size(); ++i) {
        NTS_ASSERT(std::isfinite(constant[i]) && (constant[i] > 0.0),
                   "a decay-heat constant must be finite and positive");
        energy_j[i] = (fraction[i] * fission_power_w) / constant[i];
    }
}

double thermal_power_w(std::span<const double> fraction, std::span<const double> constant,
                       std::span<const double> energy_j, double fission_power_w) {
    NTS_ASSERT((fraction.size() == constant.size()) && (energy_j.size() == constant.size()),
               "one entry per decay-heat group");
    double power = fission_power_w;
    for (std::size_t i = 0; i < constant.size(); ++i) {
        power += (constant[i] * energy_j[i]) - (fraction[i] * fission_power_w);
    }
    return power;
}

DecayHeatStep::DecayHeatStep(std::span<const double> constant, double step_s) : step_s_(step_s) {
    NTS_ASSERT(std::isfinite(step_s) && (step_s > 0.0), "a time step must be finite and positive");
    weights_.reserve(constant.size());
    for (const double zeta : constant) {
        NTS_ASSERT(std::isfinite(zeta) && (zeta > 0.0),
                   "a decay-heat constant must be finite and positive");
        const double x = zeta * step_s;
        const std::array<double, 3> moment = kinetics::decay_moments(x);
        weights_.push_back(GroupWeights{.released = -std::expm1(-x),
                                        .start_s = step_s * (moment[0] - moment[1]),
                                        .end_s = step_s * moment[1]});
    }
}

double DecayHeatStep::advance(std::span<const double> fraction, double start_power_w,
                              double end_power_w, std::span<double> energy_j) const {
    NTS_ASSERT((fraction.size() == weights_.size()) && (energy_j.size() == weights_.size()),
               "one entry per decay-heat group");
    double stored = 0.0;
    for (std::size_t i = 0; i < weights_.size(); ++i) {
        const GroupWeights& w = weights_[i];
        const double change =
            (fraction[i] * ((w.start_s * start_power_w) + (w.end_s * end_power_w))) -
            (w.released * energy_j[i]);
        energy_j[i] += change;
        stored += change;
    }
    return (0.5 * (start_power_w + end_power_w)) - (stored / step_s_);
}

} // namespace nts::couple
