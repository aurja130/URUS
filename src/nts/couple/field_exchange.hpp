// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The field exchange between the neutronics and the thermal hydraulics (TM §18.1): the core
// layout of channels, rods and node roles derived from a validated problem; the steady thermal
// hydraulics at given node powers; the node states the cross sections are evaluated at; and the
// initial power shape of the steady coupled solve (TM §18.2 step 1). Neutronic quantities are in
// cm, thermal-hydraulic ones in SI; every conversion goes through nts/common/units.hpp.

#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/fuel_rod.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::couple {

inline constexpr std::size_t no_index = std::numeric_limits<std::size_t>::max();

// Where a node sits in the thermal hydraulics (TM §18.1, problem input contract §6).
enum class NodeRole : std::uint8_t {
    heated,              // a channel position in a heated layer: cell k − first of its channel
    below_channel,       // a channel position below the heated layers: the channel inlet edge
    above_channel,       // a channel position above the heated layers: the channel outlet edge
    radial_heated_layer, // no channel, in a heated layer: the bypass cell of the layer
    radial_below,        // no channel, below the heated layers: the bypass inlet edge
    radial_above,        // no channel, above the heated layers: the bypass outlet edge
};

struct NodePlace {
    NodeRole role = NodeRole::heated;
    std::size_t channel = no_index; // heated, below_channel, above_channel
    std::size_t cell = no_index;    // heated and radial_heated_layer: k − first heated layer
};

// Derived once from a validated problem with a thermal-hydraulic description.
struct CoreLayout {
    // Per channel, in position order (x fastest): the position index j·nx + i, the assembly type,
    // and the channel description (pitch = node width in m, cells = the heated layers' heights in
    // m, bottom elevation z_b in m from the z_minus face, the type's grids and losses, the friction
    // law f = a Re^−b of the settings with the other FrictionLaw members at their defaults).
    std::vector<std::size_t> channel_positions;
    std::vector<std::size_t> channel_types;
    std::vector<th::ChannelDescription> channels;
    // Per channel, the node index of each cell, bottom to top.
    std::vector<std::vector<std::size_t>> channel_nodes;
    // The bypass (TM §15.8), present exactly when bypass_fraction > 0: an unheated channel over the
    // heated layers with the bypass flow area and wetted perimeter, heated perimeter 0, no grids,
    // no inlet or outlet loss.
    std::optional<th::ChannelDescription> bypass;
    // The streams of the core, every channel, then the bypass if there is one: where a channel
    // stands from the centre of all channels, over the radius of a circle of their area (TM
    // §17.2a); the bypass at the centre.
    std::vector<plant::PlaneVector> streams;
    // With a plant whose core has walls: their parts at the cells of the bypass (TM §17.2), the
    // area of each going with the height.
    std::vector<plant::CellWall> bypass_walls;
    std::size_t bypass_wall_layers = 0;
    // Per assembly type: the average fuel rod with the settings' ring counts.
    std::vector<th::FuelRodDescription> fuel_rods;
    // Per node (the reactor's node order).
    std::vector<NodePlace> nodes;
};

// Preconditions: the problem passed load_problem and has a thermal-hydraulic description.
[[nodiscard]] CoreLayout make_core_layout(const Problem& problem);

// A sub-solve of the thermal hydraulics failed (output contract §2, exit status 5). The message
// names the channel position (i, j) or the node position (i, j, k) and carries the sub-solve's
// own message.
struct ThermalHydraulicFailure {
    std::string message;
};

// What the core receives from outside: the border between the core's thermal hydraulics and
// whatever feeds the core, an imposed inlet or a loop. The outlet pressure is the system pressure.
struct CoreBoundary {
    double system_pressure_pa = 0.0;
    double core_flow_kg_per_s = 0.0;      // including the bypass
    double inlet_enthalpy_j_per_kg = 0.0; // the mean
    // Per stream of CoreLayout::streams; empty when all get the mean.
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<double> stream_inlet_enthalpy_j_per_kg = {};
    double inlet_boron_ppm = 0.0;
};

// The boundary the operating state imposes: h_in = h(p, T_in), IAPWS-IF97 region 1 (TM §16.1).
// Precondition: the problem's operating state has core conditions.
[[nodiscard]] CoreBoundary imposed_core_boundary(const Problem& problem);
// Whether no coolant pump runs at the steady state, so that the core flow is a result of the loop
// (TM §17.12) and that of the operating state a first guess.
[[nodiscard]] bool loop_gives_flow(const Problem& problem);

// The steady thermal-hydraulic state at one set of node powers.
struct ThermalHydraulicState {
    // Per node: the state the cross sections are evaluated at (TM §18.1). Heated nodes: T_m and
    // ρ_m of their cell (TM (15.13)), T_D of their rod (TM (14.10)). Reflector nodes: T_m and ρ_m
    // of the edge or bypass state of their role (without a bypass, the inlet enthalpy at the
    // system pressure), T_D = T_m. Every node: C_B = the inlet boron.
    std::vector<NodeState> node_states;
    // Per node, K; NaN at reflector nodes.
    std::vector<double> centreline_temperature_k;
    std::vector<double> fuel_surface_temperature_k;
    std::vector<double> clad_surface_temperature_k;
    // Per node, the N_f pellet then N_c cladding node temperatures of its rod, K: the start of the
    // next pass's rod iteration. Empty at reflector nodes.
    std::vector<std::vector<double>> ring_temperatures_k;
    // The flow distribution of the channels and the bypass.
    th::FlowDistributionSolution flow;
    std::vector<th::ChannelHeat> channel_heat; // what `flow` was solved with, per channel
    // Where the loop gives the core its flow: its last solution, from which the next one starts.
    std::optional<plant::LoopUnknowns> loop_start;
    // Those of the core boundary.
    double inlet_enthalpy_j_per_kg = 0.0;
    std::vector<double> stream_inlet_enthalpy_j_per_kg;
    // Core energy balance (output contract §5): Σ P_T over the heated nodes, and
    // Σ_c W_c (h_out,c − h_in,c) + W_b (h_out,b − h_in,b).
    double node_power_w = 0.0;
    double coolant_heat_w = 0.0;
    // Rod iteration aggregates over the heated nodes: the largest iteration count and last ring
    // temperature change, and the clamped rings summed.
    std::size_t fuel_rod_iterations = 0;
    double fuel_rod_temperature_change_k = 0.0;
    std::size_t uo2_clamped_rings = 0;
    std::size_t zircaloy_clamped_rings = 0;
};

// One thermal-hydraulic pass (TM §18.2 step 3.3), node powers in W per node: P_T = P_f (steady
// state, TM (12.1) without decay heat); each heated node's power split by th::split_node_power
// (TM (14.2)) into wall heat (1 − η_c) P_T and direct heat η_c P_T of its cell; th::distribute_flow
// once (core flow, bypass fraction, h_in, outlet pressure = system pressure, the settings' split
// and channel tolerance as both the pressure and the flow tolerance, caps 50); then
// th::solve_fuel_rod per heated node with T_b the cell temperature, h_w the cell wall's effective
// coefficient, the settings' rod tolerance and Doppler weight, cap 50, starting from `previous`'s
// ring temperatures when given (else the bulk temperature). The rods run in blocks on
// `parallelism`'s threads; the result is bit-for-bit the same for every thread count.
// Preconditions: layout made for `problem`; node_power_w has one finite entry ≥ 0 per node, 0 at
// reflector nodes.
[[nodiscard]] std::expected<ThermalHydraulicState, ThermalHydraulicFailure>
solve_thermal_hydraulics(const Problem& problem, const CoreLayout& layout,
                         const CoreBoundary& boundary, std::span<const double> node_power_w,
                         const ThermalHydraulicState* previous, const Parallelism& parallelism);

// What entered the core at `steady`: the imposed boundary with its boron, which a search may have
// moved, its inlet per stream and, where the loop gives it, its flow.
[[nodiscard]] CoreBoundary steady_core_boundary(const Problem& problem,
                                                const ThermalHydraulicState& steady);
// The steady channels with the heat of `heated` at another boundary.
[[nodiscard]] std::expected<th::FlowDistributionSolution, std::string>
core_flow_at(const Problem& problem, const CoreLayout& layout, const ThermalHydraulicState& heated,
             const CoreBoundary& boundary, const Parallelism& parallelism);

// What the thermal hydraulics of a time step start from (TM §14.5, §15.5).
struct ThermalTimeState {
    th::CoreFlowState flow;
    std::vector<std::vector<double>> ring_temperatures_k; // per node, empty at reflector nodes
    std::vector<double> bypass_wall_temperature_k;        // of all layers, by CellWall::first_layer
};
// `boundary` is the one `steady` was solved with.
[[nodiscard]] ThermalTimeState thermal_time_state(const Problem& problem, const CoreLayout& layout,
                                                  const CoreBoundary& boundary,
                                                  const ThermalHydraulicState& steady);

// Chooses what enters the core at the end of a step: given a solve of the core's channels at a
// boundary, returns the boundary of the last one called. The solve's result holds until the next.
using CoreSolve = std::function<std::expected<const th::CoreFlowStep*, std::string>(
    const CoreBoundary& boundary)>;
using CoreClosure = std::function<std::expected<CoreBoundary, std::string>(const CoreSolve& solve)>;

struct ThermalStep {
    ThermalHydraulicState state; // at the end of the step; its powers are the step means
    ThermalTimeState end;
    double heat_to_coolant_w = 0.0;     // mean over the step: wall heat released and direct heat
    double fuel_energy_change_j = 0.0;  // of all rods
    double metal_energy_change_j = 0.0; // of the walls beside the bypass, whose heat comes on top
    double outflow_w = 0.0; // of enthalpy from the channels and the bypass, less the inflow
};

// Of the coolant in the channels and the bypass, m^3.
[[nodiscard]] double coolant_volume_m3(const CoreLayout& layout);
// Σ ρ̄ h̄ V of the coolant in the channels and the bypass, J.
[[nodiscard]] double coolant_energy_j(const CoreLayout& layout, const ThermalTimeState& state);

// One pass of TM §18.3 step 5.1 from `start`: every rod over the step, fully implicit, with its
// share of `mean_power_w` (TM Eq. (18.1), W per node) and the coolant of `previous`, the end of the
// step in the last pass; then, with `advance_coolant`, every channel with the wall heat its rods
// release and the direct heat; without it the coolant stays that of `previous` and `start`.
// `imposed` holds at the end of the step; with `closure`, which needs `advance_coolant`, that
// chooses the boundary in its place. Preconditions and thread count as
// solve_thermal_hydraulics.
[[nodiscard]] std::expected<ThermalStep, ThermalHydraulicFailure> advance_thermal_hydraulics(
    const Problem& problem, const CoreLayout& layout, const CoreBoundary& imposed,
    const ThermalTimeState& start, const ThermalHydraulicState& previous,
    std::span<const double> mean_power_w, double step_s, bool advance_coolant,
    const Parallelism& parallelism, const CoreClosure& closure = {});

// Boron moving with the water of the core, ppm: per stream of the layout what enters it, and its
// cells.
struct CoreBoronState {
    double mean_inlet_ppm = 0.0; // over the flow
    std::vector<double> inlet_ppm;
    std::vector<std::vector<double>> cell_ppm;
};

// The boron every node's cross sections see (TM §18.1): that of its cell, at a reflector node that
// of the coolant next to it, without a bypass the mean of what enters the core.
void set_boron(const CoreLayout& layout, const CoreBoronState& boron, std::span<NodeState> states);

// The initial node powers of TM §18.2 step 1, W per node, summing to the thermal power, 0 at
// reflector nodes. flat: P ∝ V^m over the heated nodes. cosine: P ∝ V^m (1/h_k) ∫ cos(π (z −
// z_mid)/H) dz over the node's height, H the heated length and z_mid its centre.
[[nodiscard]] std::vector<double>
initial_node_power(const Problem& problem, const CoreLayout& layout, InitialPowerShape shape);

} // namespace nts::couple
