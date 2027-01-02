// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The steady state of the primary loop around a core whose inlet is imposed (TM §17.8). SI units.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steam_side.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::plant {

// What the loop needs to know of the core at steady state.
struct SteadyCore {
    double system_pressure_pa = 0.0;
    double inlet_enthalpy_j_per_kg = 0.0;
    double flow_kg_per_s = 0.0;    // channels and bypass, > 0
    double heat_w = 0.0;           // to the coolant, >= 0
    double pressure_drop_pa = 0.0; // from the lower to the upper plenum, weight included
    // Per channel, then of the bypass if there is one; needed with sectors. The enthalpy each gains
    // does not depend on what enters it.
    struct Streams {
        std::vector<PlaneVector> place;
        std::vector<double> flow_kg_per_s;
        std::vector<double> gain_j_per_kg;
    };
    Streams streams = {};
};

struct LoopCellState {
    double enthalpy_j_per_kg = 0.0;
    double temperature_k = 0.0;
    double density_kg_per_m3 = 0.0; // at the system pressure
    double pressure_pa = 0.0;       // static and velocity head, at the middle of the cell
    double quality = 0.0;           // the steam's part of the mass
};

// Steam in the loop, but for the core, whose channels count their own, and the branch to the
// pressurizer or the pressure boundary, where it is no surprise.
struct LoopSteam {
    std::size_t cells = 0;
    // Where its part of the mass is largest, an index into the components; unset without steam.
    std::optional<std::size_t> component;
    double quality = 0.0; // there
};

// The plant at one time: what a time step starts from.
struct LoopTimeState {
    LoopUnknowns x;
    std::vector<double> density_kg_per_m3;  // per cell, at the pressure of its circuit
    std::vector<double> wall_temperature_k; // of all layers, by CellWall::first_layer
    // Per circuit its pressure and scales: those of heat stay the ones of the steady state.
    std::vector<CircuitConditions> circuits;
    std::optional<SteamSideState> steam_side = std::nullopt;
    double still_exchange_kg_per_s = 0.0; // LoopConditions
};

struct SteadyLoop {
    // Per component of the network its cells in flow order; that of the core holds the state at its
    // outlet and the pressure at its inlet; none for the pressure boundary; those of a plenum with
    // sectors are the parts of its loops.
    std::vector<std::vector<LoopCellState>> cells;
    std::vector<double> connection_flow_kg_per_s; // of all parallel ones together
    double relative_speed = 0.0;                  // of every running pump of the first circuit
    double secondary_temperature_k = 0.0;
    std::optional<double> holding_opening = std::nullopt; // of the valves that hold the temperature
    double heat_load_w = 0.0;                             // of all steam generators
    double pump_power_w = 0.0; // shaft power of all pumps, all of it heat of the coolant
    ChargedWater charged = {};
    double charging_w = 0.0; // the enthalpy the charged water brings less that of the letdown
    std::vector<double> circuit_heat_w; // as in LoopIterate, as the next two
    std::vector<double> link_from_w;
    std::vector<double> link_to_w;
    // The convergence state: Newton steps and the largest residuals of TM (17.9) and (17.5) over
    // the core flow, the core's heat with the rated power of the pumps, and their largest rated
    // pressure rise.
    std::size_t iterations = 0;
    double mass_residual = 0.0;
    double energy_residual = 0.0;
    double momentum_residual = 0.0;
    // As in LoopIterate; empty without sectors.
    std::vector<double> core_stream_inlet_j_per_kg;
    std::vector<double> lower_share;
    std::vector<double> upper_share;
    LoopTimeState state;
    LoopSteam steam = {};
    // The pressurizer that holds the loop's pressure, for a plant that has one. The loop's solve
    // does not need it and leaves it out.
    std::optional<PressurizerState> pressurizer = std::nullopt;
    std::optional<SteamSideResult> steam_side = std::nullopt; // its state is that of `state`
};

inline constexpr double network_tolerance = 1.0e-8; // milestone 4 plan §2.2, production

// Precondition: check_network finds no fault. The error says why the loop has no steady state or
// was not found: water outside the liquid region, a branch at rest that cannot be, no convergence.
[[nodiscard]] std::expected<SteadyLoop, std::string>
solve_steady_loop(const LoopNetwork& network, const SteadyCore& core,
                  double tolerance = network_tolerance);

// The same with the pumps `at_rest`, components of the network, standing still. When all those that
// drive the core flow do, other pumps move the water or its weight alone: `core` then gives inlet,
// heat and a first guess of the flow, and `answers` what leaves the core and its pressure drop at
// any flow. With driving pumps `answers` is not used. `before`, the unknowns of a solution with a
// core not far from this one, spares the search for a start where the loop decides the flow.
[[nodiscard]] std::expected<SteadyLoop, std::string>
solve_steady_loop(const LoopNetwork& network, const SteadyCore& core,
                  std::span<const std::size_t> at_rest, const CoreFunction& answers,
                  double tolerance, const LoopUnknowns* before = nullptr);

// The secondary temperature at which cells of these temperatures and conductances give off
// `heat_w` > 0 together, none of them taking heat up (TM (17.7)).
[[nodiscard]] double secondary_temperature_k(std::span<const double> temperature_k,
                                             std::span<const double> conductance_w_per_k,
                                             double heat_w);

// The cells of `at` by component, as SteadyLoop::cells, and the state a time step starts from.
[[nodiscard]] std::vector<std::vector<LoopCellState>>
cell_states(const LoopNetwork& network, const LoopMesh& mesh, const LoopIterate& at);
[[nodiscard]] LoopSteam steam_in(const LoopMesh& mesh, const LoopIterate& at);
// The temperatures of all layers of the plant's walls beside water at these enthalpies that has
// stood for long, in the order of LoopTimeState::wall_temperature_k.
[[nodiscard]] std::vector<double> settled_walls(const LoopMesh& mesh, const LoopTimeState& state);
// What a solution of the steady equations says.
[[nodiscard]] SteadyLoop steady_result(const LoopNetwork& network, const LoopMesh& mesh,
                                       const LoopIterate& last, const LoopConditions& conditions,
                                       std::size_t iterations);
// `wall_temperature_k` at that time.
[[nodiscard]] LoopTimeState loop_time_state(const LoopIterate& at, const LoopConditions& conditions,
                                            std::vector<double> wall_temperature_k);

} // namespace nts::plant
