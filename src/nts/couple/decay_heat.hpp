// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include <span>
#include <vector>

// The decay heat of one node (TM §12): the energy D_i stored in decay-heat groups, J, fed by the
// fraction α_i of the fission power and released with the constant ζ_i, s⁻¹. Every span holds one
// entry per group; without groups the thermal power is the fission power.

namespace nts::couple {

// D_i = α_i P_f / ζ_i, the equilibrium of a steady state (TM §12.1).
void set_equilibrium_decay_energy(std::span<const double> fraction,
                                  std::span<const double> constant, double fission_power_w,
                                  std::span<double> energy_j);

// P_T = (1 − Σα_i) P_f + Σ ζ_i D_i (TM Eq. (12.1)).
[[nodiscard]] double thermal_power_w(std::span<const double> fraction,
                                     std::span<const double> constant,
                                     std::span<const double> energy_j, double fission_power_w);

// One time step of every group (TM Eq. (12.3)), the same for all nodes. Preconditions: every
// constant finite and > 0, the step finite and > 0.
class DecayHeatStep {
public:
    DecayHeatStep(std::span<const double> constant, double step_s);

    // Advances D_i with the fission power linear from `start_power_w` to `end_power_w`, and returns
    // the thermal power as its mean over the step (TM Eq. (18.1)).
    [[nodiscard]] double advance(std::span<const double> fraction, double start_power_w,
                                 double end_power_w, std::span<double> energy_j) const;

private:
    // For x = ζ Δt: 1 − e^{−x}, and Δt times the weights of the two powers in TM Eq. (12.3).
    struct GroupWeights {
        double released = 0.0;
        double start_s = 0.0;
        double end_s = 0.0;
    };
    std::vector<GroupWeights> weights_;
    double step_s_;
};

} // namespace nts::couple
