// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// A loop network of one loop around a core of 3 m, for the tests of the loop solver.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"

#include <cstddef>
#include <string_view>

namespace nts::test {

// A pipe of 0.4 m^2, loss coefficient 0.6 and two cells.
[[nodiscard]] plant::Pipe small_pipe(double length_m, double from_m, double to_m);

void connect(plant::LoopNetwork& network, std::string_view from, std::string_view to);

// bottom, core, top, hot, boiler, suction, pump, cold, surge, pressure; the surge line leaves the
// end of the hot leg.
[[nodiscard]] plant::LoopNetwork small_network();
[[nodiscard]] plant::SteadyCore small_core();

[[nodiscard]] std::size_t index_of(const plant::LoopNetwork& network, std::string_view name);

} // namespace nts::test
