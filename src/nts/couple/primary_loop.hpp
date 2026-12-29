// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The core and the primary loop together.

#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/steady_loop.hpp"

#include <expected>

namespace nts::couple {

// The loop initialization (TM §18.2 step 5): the steady loop around the converged core `thermal`.
// The operating state imposes the core's inlet, so the loop does not act back on the core.
// Precondition: the problem has a loop network and passed load_problem.
[[nodiscard]] std::expected<plant::SteadyLoop, ThermalHydraulicFailure>
initialize_loop(const Problem& problem, const ThermalHydraulicState& thermal);

} // namespace nts::couple
