// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The cells and junctions into which a loop network is divided for its balances (TM §17.1), with
// the data of the equations that do not change with the state. SI units.

#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/th/metal_wall.hpp"

#include <cstddef>
#include <expected>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::plant {

// Where there is no such cell or junction: the core of a plant that has none.
inline constexpr std::size_t nowhere = std::numeric_limits<std::size_t>::max();

// A water volume: one enthalpy and one pressure. The pressure boundary has a cell too, whose
// pressure is given, a water source one whose water is, and a mixing plane one without water: its
// enthalpy is the mean of what enters it.
struct LoopCell {
    std::size_t component = 0;        // index into LoopNetwork::components
    std::size_t circuit = 0;          // index into LoopMesh::circuits
    double elevation_m = 0.0;         // where the pressure holds
    double conductance_w_per_k = 0.0; // to the secondary side, of all parallel ones; tubes only
    double volume_m3 = 0.0; // of all parallel ones; 0 for the core and where the state is given
    double heat_w = 0.0;    // from heaters, of all parallel ones
    // Set in a branch without flow at steady state: the cell it hangs on.
    std::optional<std::size_t> hangs_on;
    // In such a branch, that heat connections decide its temperature.
    bool heated_at_rest = false;
    bool mixing_plane = false;
    std::optional<std::size_t> source; // index into LoopMesh::sources
};

// A flow path: one mass flow, that of all parallel ones together, positive from `from` to `to`.
struct LoopJunction {
    std::size_t from = 0; // index into LoopMesh::cells
    std::size_t to = 0;
    double elevation_m = 0.0;
    // Half a cell of each side: the pressure lost is loss W |W| / density (TM (17.5)), 1/m^4.
    double from_loss = 0.0;
    double to_loss = 0.0;
    double inertia_per_m = 0.0;        // length over flow area, half a cell of each side
    std::optional<std::size_t> pump;   // whose outlet this is, index into LoopMesh::pumps
    std::optional<std::size_t> valve;  // the same, into LoopMesh::valves
    std::optional<std::size_t> source; // whose water it carries, into LoopMesh::sources
};

struct LoopPump {
    std::size_t component = 0;
    std::size_t junction = 0; // at its outlet
    bool drives_core = false; // a coolant pump of the core's circuit
};

// A steam generator with a shell, all parallel ones.
struct LoopShell {
    std::size_t component = 0;
    std::size_t first_tube = 0; // index into LoopMesh::cells
    std::size_t tubes = 0;      // cells
};

struct LoopValve {
    std::size_t component = 0;
    std::size_t junction = 0; // at its outlet
    double loss = 0.0;        // fully open, on the density of its own water, 1/m^4
    double opening = 1.0;     // at the steady state
    bool holds = false;       // holds the temperature there
};

struct LoopSource {
    std::size_t component = 0;
    std::size_t junction = 0;
    double flow_kg_per_s = 0.0; // at the steady state, of all parallel ones
    double enthalpy_j_per_kg = 0.0;
};

// Components joined by coolant connections (TM §17.10).
struct LoopCircuit {
    std::size_t boundary = 0;               // the cell of the pressure boundary or the pressurizer
    std::optional<double> pressure_pa;      // not that of the core, whose pressure is the system's
    double insurge_enthalpy_j_per_kg = 0.0; // the same
};

// A heat path: heat between two cells (TM (17.12), (17.13)).
struct HeatLink {
    std::size_t connection = 0; // index into LoopNetwork::heat_connections
    std::size_t from = 0;
    std::size_t to = 0;
    double conductance_w_per_k = 0.0;     // of all parallel pairs at this cell; without a wall
    std::size_t flow_junction = 0;        // out of the cell `from`, whose flow the law follows
    double reference_flow_kg_per_s = 0.0; // of all parallel ones; 0 without a law
    double exponent = 0.0;
    std::optional<th::DividingWall> wall; // the area of all parallel pairs at this cell
    std::size_t first_layer = 0;          // index into LoopTimeState::wall_temperature_k
};

// The plane between a plenum with sectors and the core (TM §17.2a). The parts of the plenum are the
// cells before it, one per loop in the order of the sectors.
struct MixingPlane {
    std::size_t component = 0; // the plenum
    std::size_t cell = 0;
    double mixing_width = 0.0;
    // Every junction of the plane but that to the core.
    struct Stream {
        std::size_t junction = 0;
        PlaneVector direction;           // zero for one without a direction
        std::optional<std::size_t> loop; // of the sectors
    };
    std::vector<Stream> streams;
};

// A wall of the plant, or its part at one cell.
struct CellWall {
    std::size_t cell = 0;
    th::MetalWall wall;          // the area of all parallel components at this cell
    std::size_t first_layer = 0; // index into LoopTimeState::wall_temperature_k
};

// Where the pressurizer takes its spray from: the last cell of a pipe.
struct SprayLeg {
    std::size_t cell = 0;
    std::size_t junction = 0; // into it, along the pipe
};

struct LoopMesh {
    std::vector<LoopCell> cells;         // component by component, in flow order
    std::vector<std::size_t> first_cell; // per component, and one past the last
    // The connections of the network in their order, then the borders inside components.
    std::vector<LoopJunction> junctions;
    std::vector<LoopPump> pumps; // in the order of the connections, as the next two
    std::vector<LoopValve> valves;
    std::vector<LoopSource> sources;
    std::vector<LoopCircuit> circuits; // that of the core first
    std::vector<HeatLink> heat_links;  // connection by connection
    std::size_t core = nowhere;        // the cell of the core
    std::size_t boundary = nowhere;    // that of the first circuit's pressure boundary
    std::size_t core_inlet = nowhere;  // the junctions beside the core
    std::size_t core_outlet = nowhere;
    // Below and above the core, where the plenum there has sectors.
    std::optional<MixingPlane> lower_plane;
    std::optional<MixingPlane> upper_plane;
    std::vector<CellWall> walls;        // those of the core are not the loop's
    std::size_t wall_layers = 0;        // of all of them and the walls of heat links
    std::vector<SprayLeg> spray_legs;   // in the order of Pressurizer::spray_from
    std::optional<std::size_t> charged; // the cell the charging flow enters, and that the letdown
    std::optional<std::size_t> letdown; // leaves; set together
    std::vector<LoopShell> shells; // in the order of the components, as SteamSideState::volumes
    [[nodiscard]] bool has_planes() const { return lower_plane || upper_plane; }
    [[nodiscard]] bool has_core() const { return core != nowhere; }
    [[nodiscard]] bool is_boundary(std::size_t cell) const {
        return circuits[cells[cell].circuit].boundary == cell;
    }
    [[nodiscard]] std::size_t circuit_of(const LoopJunction& junction) const {
        return cells[junction.from].circuit;
    }
};

// Preconditions: check_network finds no fault; `at_rest` are the pumps that stand still at the
// steady state, indices into the components. The error names a branch that joins the rest at one
// place, or behind a closed valve, and contains a closed path, a running pump, a steam generator or
// heaters (TM §17.8, water at rest), or water that closed valves cut off.
[[nodiscard]] std::expected<LoopMesh, std::string>
make_loop_mesh(const LoopNetwork& network, std::span<const std::size_t> at_rest = {});

// The component whose water closed valves cut off from the place that sets its pressure, so that it
// could not expand; `opening` per valve of the mesh.
[[nodiscard]] std::optional<std::size_t> cut_off(const LoopMesh& mesh,
                                                 std::span<const double> opening);
[[nodiscard]] std::string cut_off_message(const LoopNetwork& network, std::size_t component);

// The names of the pumps in the order of LoopMesh::pumps.
[[nodiscard]] std::vector<std::string> pump_names(const LoopNetwork& network);

} // namespace nts::plant
