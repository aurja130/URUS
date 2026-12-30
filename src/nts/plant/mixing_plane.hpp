// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// How the water of the loops is shared among the assemblies, and theirs among the loops (TM
// §17.2a, (17.3a)).

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace nts::plant {

// In the plane of the core: a loop's direction, of length 1, or the place of a channel over the
// core radius; zero for a stream without either.
struct PlaneVector {
    double x = 0.0;
    double y = 0.0;
};

struct PlaneStreams {
    std::span<const double> flow_kg_per_s;
    std::span<const PlaneVector> place;
};

// The flows T_ij of (17.3a) between the streams on one side of a mixing plane and those on the
// other, as parts of the latter: entry j * few + i is T_ij over the flow of stream j of `many`. The
// parts of each j add up to 1, also where its flow is 0; weighted with the flows of `many` they
// give the flow of each stream of `few`. The two sides are first scaled to the same sum.
// Preconditions: flows of `few` > 0, those of `many` >= 0 with a sum > 0; width > 0. The error says
// how far from the flows the iteration stopped.
[[nodiscard]] std::expected<std::vector<double>, std::string>
stream_shares(const PlaneStreams& few, const PlaneStreams& many, double mixing_width);

} // namespace nts::plant
