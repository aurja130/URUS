// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Boron carried through the primary loop and its pressurizer over a time step whose flows are known
// (TM §17.2, (17.3)). Boron in ppm of the water's mass, SI units else.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/steady_loop.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace nts::plant {

// What leaves each stream of the core, linear in what enters it: held_ppm + passes * inlet.
struct CoreBoron {
    std::vector<double> held_ppm;
    std::vector<double> passes;
};

// The water of the pressurizer over the step; both 0 where the pressure is imposed.
struct VesselWater {
    double start_kg = 0.0;
    double end_kg = 0.0;
    double let_off_kg = 0.0; // through its valves, as water
};

struct LoopBoron {
    // Per cell of the mesh: the core's what leaves it, mixed; that of the pressure boundary the
    // pressurizer's water, or what an imposed boundary sends back.
    std::vector<double> cell_ppm;
    std::vector<double> stream_inlet_ppm; // per stream of the core
    double core_inlet_ppm = 0.0;          // their mean over the flow
};

// The step `step` of `step_s` from `start`, with `start_ppm` per cell at its start and
// `charged_ppm` in the charged water. `core_streams` as in LoopKnobs. The error is that of a mixing
// plane.
[[nodiscard]] std::expected<LoopBoron, std::string>
advance_boron(const LoopNetwork& network, const LoopMesh& mesh, const LoopTimeState& start,
              const LoopStep& step, double step_s, std::span<const double> start_ppm,
              double charged_ppm, const CoreBoron& core, std::span<const PlaneVector> core_streams,
              const VesselWater& vessel);

// Σ of the mass of water times its boron over the cells of the loop, the core not included, kg.
[[nodiscard]] double loop_boron_kg(const LoopMesh& mesh, const LoopTimeState& state,
                                   std::span<const double> cell_ppm);
// What the step brought into loop, core and pressurizer together, less what it took out, kg: the
// charged water, the letdown, the water through the valves, and the surge where the pressure is
// imposed.
[[nodiscard]] double boron_received_kg(const LoopMesh& mesh, const LoopStep& step, double step_s,
                                       const LoopBoron& boron, double charged_ppm,
                                       const VesselWater& vessel);

} // namespace nts::plant
