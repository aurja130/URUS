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
#include <optional>
#include <string>
#include <vector>

namespace nts::plant {

// One enthalpy and one pressure. The pressure boundary has a cell too, whose pressure is given, and
// a mixing plane one without water: its enthalpy is the mean of what enters it.
struct LoopCell {
    std::size_t component = 0;        // index into LoopNetwork::components
    double elevation_m = 0.0;         // where the pressure holds
    double conductance_w_per_k = 0.0; // to the secondary side, of all parallel ones; tubes only
    double volume_m3 = 0.0; // of all parallel ones; 0 for the core and the pressure boundary
    // Set in a branch without flow at steady state: the cell it hangs on.
    std::optional<std::size_t> hangs_on;
    bool mixing_plane = false;
    // On the branch to a pressurizer, whose saturated water boils as the pressure falls: water and
    // steam may be in equilibrium here (TM §17.3).
    bool may_boil = false;
};

// One mass flow, that of all parallel ones together, positive from `from` to `to`.
struct LoopJunction {
    std::size_t from = 0; // index into LoopMesh::cells
    std::size_t to = 0;
    double elevation_m = 0.0;
    // Half a cell of each side: the pressure lost is loss W |W| / density (TM (17.5)), 1/m^4.
    double from_loss = 0.0;
    double to_loss = 0.0;
    double inertia_per_m = 0.0;      // length over flow area, half a cell of each side
    std::optional<std::size_t> pump; // whose outlet this is, index into LoopMesh::pumps
};

struct LoopPump {
    std::size_t component = 0;
    std::size_t junction = 0; // at its outlet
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
    std::vector<LoopPump> pumps; // in the order of the connections
    std::size_t core = 0;        // the cells of the core and the pressure boundary
    std::size_t boundary = 0;
    std::size_t core_inlet = 0; // the junctions beside the core
    std::size_t core_outlet = 0;
    // Below and above the core, where the plenum there has sectors.
    std::optional<MixingPlane> lower_plane;
    std::optional<MixingPlane> upper_plane;
    std::vector<CellWall> walls;      // those of the core are not the loop's
    std::size_t wall_layers = 0;      // of all of them
    std::vector<SprayLeg> spray_legs; // in the order of Pressurizer::spray_from
    [[nodiscard]] bool has_planes() const { return lower_plane || upper_plane; }
};

// Precondition: check_network finds no fault. The error names a branch that joins the rest at one
// place and contains a closed path, a pump or a steam generator (TM §17.8, water at rest).
[[nodiscard]] std::expected<LoopMesh, std::string> make_loop_mesh(const LoopNetwork& network);

// The names of the pumps in the order of LoopMesh::pumps.
[[nodiscard]] std::vector<std::string> pump_names(const LoopNetwork& network);

} // namespace nts::plant
