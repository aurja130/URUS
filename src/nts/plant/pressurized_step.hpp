// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// One time step of the primary loop with its pressurizer: the pressure at which what the loop
// sends just fills the vessel (TM §17.3), and the letdown that holds what it is to hold (§17.7). SI
// units.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace nts::plant {

// The pressurizer of a network, null when its pressure is imposed.
[[nodiscard]] const Pressurizer* pressurizer_of(const LoopNetwork& network);

// The flow per spray leg at which it gives its whole part of the spray: that of the steady state
// `steady`; for a leg without a flow there, the largest one of a running pump. Precondition: a pump
// runs.
[[nodiscard]] std::vector<double>
spray_reference_flow(const LoopNetwork& network, const LoopMesh& mesh, const LoopUnknowns& steady);

// What stays of one solve for the next of the same step, as LoopStepMemory.
struct PressurizedStepMemory {
    LoopStepMemory loop;
    std::optional<double> pressure_pa;                     // where the last solve ended
    std::optional<double> letdown_kg_per_s = std::nullopt; // the same, where it holds something
    // By how much less water leaves the loop over the step for a higher pressure at its end, kg/Pa;
    // may also be that of the step before.
    double held_back_kg_per_pa = 0.0;
};

struct PressurizedStep {
    LoopStep loop;             // iterations and core solves of all pressures tried
    PressurizerTrial vessel;   // its end with the relief tank
    std::size_t pressures = 0; // tried
};

// The loop, the core and the pressurizer from `start` and `vessel` over `step_s`. The pressure,
// the vessel's water and the spray of `knobs` are set here, the flow of `knobs.spray` per leg from
// the set points or by hand; so is the letdown where `devices` hold something by it. Precondition:
// the network then has charging with a largest letdown. `core` is called last with the inlet of the
// result. `memory` is read and written. The error says what failed: the loop, or the vessel without
// water or beyond the pressures of the water properties.
[[nodiscard]] std::expected<PressurizedStep, std::string>
advance_pressurized_loop(const LoopNetwork& network, const LoopMesh& mesh,
                         const LoopTimeState& start, const PressurizerState& vessel,
                         LoopKnobs knobs, const PressurizerKnobs& devices, double step_s,
                         const CoreFunction& core, PressurizedStepMemory& memory,
                         double tolerance = loop_step_tolerance);

} // namespace nts::plant
