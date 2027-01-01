// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// One time step of the primary loop with the core closed into it (TM §17.8). SI units.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/plant/steam_side.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace nts::plant {

// The knobs at the end of a step.
struct LoopKnobs {
    double system_pressure_pa = 0.0;
    double heat_load_w = 0.0; // >= 0, of all steam generators
    // > 0; imposed when a pump is driven for it, else a scale. Not used without a core.
    double core_flow_kg_per_s = 0.0;
    std::vector<PumpCondition> pumps; // per pump of the mesh
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<PlaneVector> core_streams = {}; // where they are; needed with sectors
    // With a pressurizer: the enthalpy of its water, and the spray it takes.
    std::optional<double> vessel_enthalpy_j_per_kg = std::nullopt;
    SprayDraw spray = {};
    std::optional<double> charging_kg_per_s = std::nullopt; // of the network without one
    PartKnobs parts = {};
    // With a secondary side, in the place of the heat load.
    std::optional<SteamKnobs> steam = std::nullopt;
};

// What stays of one solve for the next of the same step: a start nearer to the solution, and the
// derivatives of the core's answers, which may also be those of the step before. Empty at first.
struct LoopStepMemory {
    std::optional<LoopUnknowns> x;
    std::optional<CoreDerivatives> derivatives;
};

// ε of the residuals of TM §17.8 over a time step: small enough that no balance of a step is off by
// 1e-9.
inline constexpr double loop_step_tolerance = 1.0e-10;

struct LoopStep {
    LoopTimeState end;
    std::vector<std::vector<LoopCellState>> cells; // as SteadyLoop::cells
    // What entered the core, and its answers, at the end of the step.
    double core_inlet_flow_kg_per_s = 0.0;
    double core_inlet_enthalpy_j_per_kg = 0.0;      // the mean
    std::vector<double> core_stream_inlet_j_per_kg; // as in LoopIterate
    CoreAnswer core;
    double heat_load_w = 0.0;
    double pump_power_w = 0.0;
    std::vector<double> pump_flow_kg_per_s; // per pump of the mesh
    double surge_flow_kg_per_s = 0.0; // out of the first circuit through its pressure boundary
    double surge_enthalpy_w = 0.0;    // carried by it
    double spray_flow_kg_per_s = 0.0; // out of the loop into the pressurizer's steam
    double spray_enthalpy_w = 0.0;    // carried by it
    std::vector<double> spray_leg_flow_kg_per_s; // per spray leg
    ChargedWater charged;
    double charging_w = 0.0; // the enthalpy the charged water brings less that of the letdown
    double heater_w = 0.0;   // of heaters
    std::vector<double> circuit_heat_w; // as in LoopIterate, as the next two
    std::vector<double> link_from_w;
    std::vector<double> link_to_w;
    double metal_energy_change_j = 0.0; // stored in the walls of the first circuit over the step
    // Over the step: change of the mass and the enthalpy of a circuit outside the core, and of the
    // heat in its walls, less what came in, over its scales of flow and heat times the step; that
    // of the circuit, or for energy the walls between two waters, where it is largest.
    double mass_defect = 0.0;
    double energy_defect = 0.0;
    std::optional<SteamSideResult> steam_side; // its state is that of `end`
    std::size_t iterations = 0;
    std::size_t core_solves = 0;
    LoopResiduals residuals;
    LoopSteam steam;
};

// Every pump of the mesh driven for the core flow.
[[nodiscard]] std::vector<PumpCondition> pumps_for_core_flow(const LoopMesh& mesh);

// The loop and the core from `start` over `step_s`. `core` answers for the end of the step (TM
// (17.11)) and is called last with the flow and enthalpy of the result. `memory` is read and
// written. The error names what failed.
[[nodiscard]] std::expected<LoopStep, std::string>
advance_loop(const LoopNetwork& network, const LoopMesh& mesh, const LoopTimeState& start,
             const LoopKnobs& knobs, double step_s, const CoreFunction& core,
             LoopStepMemory& memory, double tolerance = loop_step_tolerance);

// Σ V ρ and Σ V ρ h over the cells of a circuit, the core not included, kg and J.
[[nodiscard]] double loop_mass_kg(const LoopMesh& mesh, const LoopTimeState& state,
                                  std::size_t circuit = 0);
[[nodiscard]] double loop_energy_j(const LoopMesh& mesh, const LoopTimeState& state,
                                   std::size_t circuit = 0);
// Σ V ρ c_p over the cells of the first circuit and what their walls take up within a step, J/K.
[[nodiscard]] double loop_heat_capacity_j_per_k(const LoopMesh& mesh, const LoopTimeState& state,
                                                double step_s);
// Σ V of the same cells, m^3.
[[nodiscard]] double loop_volume_m3(const LoopMesh& mesh, std::size_t circuit = 0);

} // namespace nts::plant
