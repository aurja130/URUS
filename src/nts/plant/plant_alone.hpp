// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#pragma once

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"

#include <cstddef>
#include <expected>
#include <span>
#include <string>

// Circuits without a core (TM §17.10).
namespace nts::plant {

// The given state of a circuit without the core and the scales of its residuals: the flow of its
// pumps and water sources, else that which its heat would drive by the weight of its water; the
// heat of its pipes, its pumps and its heat paths at a difference of 10 K; the rise of its pumps.
[[nodiscard]] std::expected<CircuitConditions, std::string>
circuit_alone(const LoopNetwork& network, const LoopMesh& mesh, std::size_t circuit);

// The steady state of a plant of kind PlantKind::alone, its pumps at rated speed but for those
// `at_rest`, components of the network: in time from water at rest until nothing changes, then
// Newton's method on the steady equations. The error says why there is none.
[[nodiscard]] std::expected<SteadyLoop, std::string>
solve_steady_alone(const LoopNetwork& network, std::span<const std::size_t> at_rest,
                   double tolerance);

// A start for the circuits of `mesh` beside that of the core, written into `x`: their steady state
// while water of the core's inlet flows through the core's circuit wherever it meets them.
[[nodiscard]] std::expected<void, std::string>
start_beside_core(const LoopNetwork& network, const LoopMesh& mesh, const SteadyCore& core,
                  std::span<const std::size_t> at_rest, LoopUnknowns& x);

} // namespace nts::plant
