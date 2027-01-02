// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The loop network: the components of the primary loop with their data and the coolant connections
// between them (docs/contracts/problem_input.md §9a), and the rules a network meets before it can
// be solved. SI units. Elevations are measured upwards from the bottom of the core's heated length.

#include "nts/th/metal_wall.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace nts::plant {

// A pipe divided into equal cells, its height linear along it: hot leg, suction leg, cold leg,
// downcomer, surge line, one side of a heat exchanger.
struct Pipe {
    double length_m = 0.0;
    double flow_area_m2 = 0.0;
    double loss_coefficient = 0.0; // on its own flow area
    double heat_w = 0.0;           // into its water, as from heaters, in equal parts to its cells
    double inlet_elevation_m = 0.0;
    double outlet_elevation_m = 0.0;
    std::size_t cells = 1;
    // Where the side end sits, as a fraction of the length from the inlet; set exactly when a
    // connection uses the side end.
    std::optional<double> side_position;
};

// The loops' own parts of a plenum beside the core, and how their water is shared among the
// assemblies (TM §17.2a).
struct Sectors {
    std::vector<std::string> component; // names, one per loop, connected to the plenum
    // Where each enters, seen from the core's centre, from rising i towards rising j.
    std::vector<double> direction_degree;
    double mixing_width = 0.0; // over the core radius
};

// A mixed volume, or one per loop. A connection may sit at any height between its bottom and its
// top.
struct Plenum {
    double volume_m3 = 0.0;
    double bottom_elevation_m = 0.0;
    double top_elevation_m = 0.0;
    std::optional<Sectors> sectors = std::nullopt;
};

// The secondary side of one steam generator: water and steam around its tubes (TM §17.11).
struct Shell {
    double volume_m3 = 0.0; // of water and steam together
    // The water content programme, linear in the steam demand between.
    double full_load_water_volume_m3 = 0.0;
    double no_load_water_volume_m3 = 0.0;
    double full_steam_flow_kg_per_s = 0.0;
    std::vector<th::MetalWall> walls; // touched by its water and steam
};

// The primary side: inlet plenum, U-tubes in cells, outlet plenum. The height is linear along the
// first half of the tubes, up, and along the second, down.
struct SteamGenerator {
    std::size_t tube_count = 0;
    double tube_inner_diameter_m = 0.0;
    double tube_length_m = 0.0; // of the mean tube, both legs
    std::size_t tube_cells = 2; // even: as many up as down
    double inlet_plenum_volume_m3 = 0.0;
    double outlet_plenum_volume_m3 = 0.0;
    double loss_coefficient = 0.0; // of the whole steam generator, on the tubes' flow area
    double conductance_w_per_k = 0.0;
    double nozzle_elevation_m = 0.0;     // of the inlet and the outlet
    double tube_sheet_elevation_m = 0.0; // where the tubes begin and end
    double tube_top_elevation_m = 0.0;
    std::optional<Shell> shell = std::nullopt; // of all steam generators or of none
};

// One point of a homologous curve.
using CurvePoint = std::array<double, 2>; // argument, value

// A pump's head or torque for a rotor that turns forward or stands still, with v = flow / rated
// flow and a = speed / rated speed (TM §17.4). Each branch ends where the next begins, so the
// curve covers every flow at every speed a >= 0.
struct HomologousCurve {
    std::vector<CurvePoint> by_speed;         // v / a from -1 to 1; value over a^2
    std::vector<CurvePoint> by_forward_flow;  // a / v from 0 to 1; value over v^2
    std::vector<CurvePoint> by_reversed_flow; // a / v from -1 to 0; value over v^2
};

struct Pump {
    double elevation_m = 0.0; // of the inlet and the outlet
    double volume_m3 = 0.0;
    double rated_head_m = 0.0;
    double rated_flow_m3_per_s = 0.0;
    double rated_speed_rad_per_s = 0.0;
    double rated_torque_n_m = 0.0;
    double rated_density_kg_per_m3 = 0.0; // of the water at the rated torque
    double inertia_kg_m2 = 0.0;
    HomologousCurve head;   // over the rated head
    HomologousCurve torque; // over the rated torque times density / rated density
    // Whether it is one of the coolant pumps, which give the core its flow at the steady state. The
    // others turn at rated speed there (TM §17.12).
    bool drives_core_flow = true;
};

// The channels and the bypass of the reactor, whose data the reactor document holds.
struct Core {
    // The heated length; not set when the reactor's description is unusable.
    std::optional<double> outlet_elevation_m;
    // Of the whole core flow at the inlet, on that area.
    double inlet_loss_coefficient = 0.0;
    double inlet_flow_area_m2 = 1.0;
};

// Where the pressure of a circuit is imposed and the water that no longer fits leaves it.
struct PressureBoundary {
    double insurge_enthalpy_j_per_kg = 0.0; // of the water that comes in when the loop shrinks
    // Of a circuit without the core; that of the core has the system pressure.
    std::optional<double> pressure_pa = std::nullopt;
};

// Loses K W |W| / (2 rho A^2 opening^2); closed, at opening 0, it lets nothing through.
struct Valve {
    double elevation_m = 0.0; // of the inlet and the outlet
    double volume_m3 = 0.0;
    double flow_area_m2 = 0.0;
    double loss_coefficient = 0.0; // fully open, > 0
    double opening = 1.0;          // at the steady state, 0 to 1
    // At the steady state all such valves have the one opening at which the steam generators take
    // no heat (TM §17.12); `opening`, > 0, is then a first guess.
    bool holds_temperature = false;
};

// Water of another system that flows into the inlet of a pipe of an open circuit.
struct WaterSource {
    double flow_kg_per_s = 0.0; // > 0, of one
    double enthalpy_j_per_kg = 0.0;
};

// A device of the pressurizer that follows its pressure: nothing at `none_at_pa`, `capacity` at
// `full_at_pa` and beyond, linear between; the capacity is reached with rising or falling pressure.
struct PressureRamp {
    double capacity = 0.0; // W or kg/s
    double none_at_pa = 0.0;
    double full_at_pa = 0.0;
    [[nodiscard]] double at(double pressure_pa) const {
        return capacity *
               std::clamp((pressure_pa - none_at_pa) / (full_at_pa - none_at_pa), 0.0, 1.0);
    }
};

// Water and nitrogen in a closed tank that takes the steam of the valves (TM (17.4d)).
struct ReliefTank {
    double volume_m3 = 0.0;
    double water_volume_m3 = 0.0; // at the start
    double temperature_k = 0.0;   // at the start
    double pressure_pa = 0.0;     // at the start, of the nitrogen and the vapour
    double rupture_pressure_pa = 0.0;
};

// Water below steam in one vessel, whose pressure is that of the loop (TM (17.4a)). A device that
// is not there has no capacity.
struct Pressurizer {
    double volume_m3 = 0.0;
    double water_volume_m3 = 0.0; // at the steady state
    // Set exactly when the water fills the vessel; else both regions are saturated.
    std::optional<double> water_temperature_k = std::nullopt;
    PressureRamp proportional_heaters{.capacity = 0.0, .none_at_pa = 1.0, .full_at_pa = 0.0};
    PressureRamp backup_heaters{.capacity = 0.0, .none_at_pa = 1.0, .full_at_pa = 0.0};
    // kg/s with all its pumps at their steady flow, in equal parts from the outlets of the pipes
    // `spray_from`.
    PressureRamp spray{.capacity = 0.0, .none_at_pa = 0.0, .full_at_pa = 1.0};
    std::vector<std::string> spray_from;
    PressureRamp relief_valves{.capacity = 0.0, .none_at_pa = 0.0, .full_at_pa = 1.0};
    PressureRamp safety_valves{.capacity = 0.0, .none_at_pa = 0.0, .full_at_pa = 1.0};
    std::optional<ReliefTank> relief_tank = std::nullopt;
};

using ComponentData = std::variant<Pipe, Plenum, SteamGenerator, Pump, Core, PressureBoundary,
                                   Pressurizer, Valve, WaterSource>;

struct Component {
    std::string name;
    std::size_t count = 1; // identical ones in parallel; the data are those of one
    ComponentData data;
    // Metal that touches the water of one component: of a steam generator that in the tubes, of the
    // core that of the bypass.
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<th::MetalWall> walls = {};
};

// Where a connection takes hold of a component. Pipe: inlet, outlet, side; steam generator, pump,
// valve and core: inlet, outlet; plenum, pressure boundary, pressurizer and water source: volume.
enum class EndKind : std::uint8_t { inlet, outlet, side, volume };

struct ComponentEnd {
    std::size_t component = 0; // index into LoopNetwork::components
    EndKind kind = EndKind::volume;
};

// A coolant connection; positive flow goes from `from` to `to`.
struct Connection {
    ComponentEnd from;
    ComponentEnd to;
};

// Water that comes into the loop from outside, and the letdown that leaves it (TM §17.7): the
// charging flow into the last cell of a pipe, seal water into every single pump, the letdown out of
// the first cell of a pipe, at the steady state as much as comes in. The enthalpies are those at
// the system pressure of the steady state.
struct Charging {
    std::string into;
    std::string letdown_from;
    double flow_kg_per_s = 0.0; // at the steady state; seal water comes on top
    double enthalpy_j_per_kg = 0.0;
    double seal_flow_kg_per_s = 0.0; // per pump
    double seal_enthalpy_j_per_kg = 0.0;
    // What the operator may ask for, unset without a limit.
    std::optional<double> largest_flow_kg_per_s = std::nullopt;
    std::optional<double> largest_letdown_kg_per_s = std::nullopt; // needed to hold something
    // Of the charging water that is sprayed into the pressurizer; unset: none can be.
    std::optional<double> spray_enthalpy_j_per_kg = std::nullopt;
};

// Conductance that follows the flow through the first pipe (TM §17.10).
struct ConductanceLaw {
    double reference_flow_kg_per_s = 0.0; // of one pipe, > 0
    double exponent = 0.0;                // > 0, at most 1
};

// Heat between the waters of two pipes with the same number of cells.
struct HeatConnection {
    std::string name;
    std::size_t from = 0; // pipes, indices into LoopNetwork::components
    std::size_t to = 0;
    bool counterflow = true;
    // Of one pair of pipes; with `wall` it is not used.
    double conductance_w_per_k = 0.0;
    std::optional<ConductanceLaw> law = std::nullopt;
    std::optional<th::DividingWall> wall = std::nullopt; // its near side at `from`, of one pair
};

// Lets steam off (TM (17.18)): one at the common line, or one at every steam generator named.
struct SteamValve {
    std::string name;
    std::vector<std::size_t> at;    // indices into LoopNetwork::components; empty: the common line
    std::size_t count = 1;          // equal ones at each place
    double capacity_kg_per_s = 0.0; // of one, open, at this pressure
    double capacity_pressure_pa = 0.0;
    double shut_at_pa = 0.0;
    double open_at_pa = 0.0;
};

// The water that replaces the steam, alike for all steam generators (TM (17.16)).
struct Feedwater {
    std::vector<CurvePoint> temperature_k; // over the steam demand; constant beyond the ends
    double control_time_s = 0.0;
    double largest_flow = 0.0; // over the full steam flow
};

// What all steam generators with a shell have together.
struct SteamSideData {
    Feedwater feedwater;
    std::vector<SteamValve> valves;
};

struct LoopNetwork {
    std::vector<Component> components;
    std::vector<Connection> connections;
    std::optional<Charging> charging = std::nullopt;
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<HeatConnection> heat_connections = {};
    std::optional<SteamSideData> steam_side =
        std::nullopt; // set when the steam generators have shells
};

// The pressurizer of a network, null when its pressure is imposed.
[[nodiscard]] const Pressurizer* pressurizer_of(const LoopNetwork& network);

// Two heights closer than this are the same height.
inline constexpr double elevation_tolerance_m = 1.0e-6;

// The end that `text` names: `<component>` for a plenum, a pressure boundary or a pressurizer, else
// `<component>.<end>` with inlet, outlet or side. An error says what is wrong with the text.
[[nodiscard]] std::expected<ComponentEnd, std::string>
find_end(std::span<const Component> components, std::string_view text);

// The text of an end as find_end reads it.
[[nodiscard]] std::string to_text(const LoopNetwork& network, const ComponentEnd& end);

// The circuit of every component, numbered from 0: components joined by coolant connections share
// one. That of the core is the first; the others follow in the order of their first components.
[[nodiscard]] std::vector<std::size_t> circuits_of(const LoopNetwork& network);

// What is wrong with the network, and where: at a component, at a connection, or, with neither, in
// the network as a whole.
struct NetworkFault {
    std::optional<std::size_t> component;
    std::optional<std::size_t> connection;
    std::string message;
    std::optional<std::size_t> heat_connection = std::nullopt;
};

// Whether a plant has the core of a reactor or runs by itself.
enum class PlantKind : std::uint8_t { with_core, alone };

// The rules of contract §9a that concern the geometry of a component, the numbers of each kind,
// the ends, the heights, the circuits and the heat connections. Every broken rule gives one fault.
// The circuits are looked at only when the ends are all in order. Preconditions: each connection
// names existing components with ends of their kind; the data meet the rules on single values.
[[nodiscard]] std::vector<NetworkFault> check_network(const LoopNetwork& network,
                                                      PlantKind kind = PlantKind::with_core);

} // namespace nts::plant
