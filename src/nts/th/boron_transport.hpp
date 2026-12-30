// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Boron carried by the coolant through one channel over a time step (TM §15.7). Boron in ppm of the
// water's mass, SI units else.

#include "nts/th/coolant_channel.hpp"

#include <span>
#include <vector>

namespace nts::th {

// What leaves a channel at the end of a step, linear in what enters it then:
// held_ppm + passes * inlet.
struct ChannelBoronAnswer {
    double held_ppm = 0.0;
    double passes = 0.0; // 0 to 1
};

// The step of advance_channel from `start` to `end`, both of the channel `description`, with
// `start_ppm` per cell at its start.
[[nodiscard]] ChannelBoronAnswer boron_answer(const ChannelDescription& description,
                                              const ChannelTimeState& start,
                                              const ChannelTimeState& end,
                                              std::span<const double> start_ppm, double step_s);

// The boron of every cell at the end of that step, TM Eq. (15.14).
[[nodiscard]] std::vector<double> advance_boron(const ChannelDescription& description,
                                                const ChannelTimeState& start,
                                                const ChannelTimeState& end,
                                                std::span<const double> start_ppm, double inlet_ppm,
                                                double step_s);

// Σ of the mass of water times its boron, kg.
[[nodiscard]] double boron_mass_kg(const ChannelDescription& description,
                                   const ChannelTimeState& state, std::span<const double> ppm);
// Σ of the mass of water, kg.
[[nodiscard]] double water_mass_kg(const ChannelDescription& description,
                                   const ChannelTimeState& state);

inline constexpr double ppm_mass_fraction = 1.0e-6;

} // namespace nts::th
