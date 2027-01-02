// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/field_exchange.hpp"

#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/common/units.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/th/closures.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/fuel_rod.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

namespace nts::couple {

namespace {

// Caps of the sub-solves (plan §2.1: 50 channel sweeps, 50 flow-split iterations, 50 rod
// iterations).
constexpr int channel_sweep_cap = 50;
constexpr int flow_iteration_cap = 50;
constexpr std::size_t rod_iteration_cap = 50;

// A node's position: i, j, k along x, y, z.
struct Coordinates {
    std::size_t i = 0;
    std::size_t j = 0;
    std::size_t k = 0;
};

// The position index k·nx·ny + j·nx + i, x fastest (contract §4).
Coordinates coordinates_of(std::size_t position, std::size_t nx, std::size_t plane) {
    const std::size_t in_plane = position % plane;
    return Coordinates{.i = in_plane % nx, .j = in_plane / nx, .k = position / plane};
}

std::string position_text(const Coordinates& at) {
    return std::format("({}, {}, {})", at.i, at.j, at.k);
}

// The channel at the in-plane position p = j·nx + i.
std::string channel_text(std::size_t in_plane, std::size_t nx) {
    return std::format("({}, {})", in_plane % nx, in_plane / nx);
}

int int_from_count(std::size_t count) {
    NTS_ASSERT(std::cmp_less_equal(count, std::numeric_limits<int>::max()),
               "a count exceeds the int of the thermal-hydraulic input");
    return static_cast<int>(count);
}

const ThermalHydraulicDescription& hydraulics_of(const Problem& problem) {
    NTS_ASSERT(problem.input.thermal_hydraulics.has_value(),
               "the field exchange needs a thermal-hydraulic description");
    return *problem.input.thermal_hydraulics;
}

const CoreConditions& core_conditions_of(const Problem& problem) {
    NTS_ASSERT(problem.input.operating_state.core_conditions.has_value(),
               "the field exchange needs the feedback 1 core conditions");
    return *problem.input.operating_state.core_conditions;
}

// The place of a node at layer k in a column: with a channel (channel is its index) or without.
NodePlace place_in_column(std::size_t k, std::size_t first, std::size_t last, std::size_t channel) {
    NodePlace place;
    place.channel = channel;
    if (k < first) {
        place.role = channel != no_index ? NodeRole::below_channel : NodeRole::radial_below;
    } else if (k > last) {
        place.role = channel != no_index ? NodeRole::above_channel : NodeRole::radial_above;
    } else {
        place.role = channel != no_index ? NodeRole::heated : NodeRole::radial_heated_layer;
        place.cell = k - first;
    }
    return place;
}

// The state of a channel's inlet edge (below the heated layers) or outlet edge (above them).
std::expected<th::CoolantState, th::ChannelError> edge_state(const th::ChannelSolution& channel,
                                                             bool outlet) {
    if (outlet) {
        return th::coolant_state(channel.edge_pressure_pa.back(),
                                 channel.edge_enthalpy_j_per_kg.back());
    }
    return th::coolant_state(channel.edge_pressure_pa.front(),
                             channel.edge_enthalpy_j_per_kg.front());
}

// The coolant state of a node outside the heated channel cells (TM §18.1): the channel's edges
// below and above the heated layers, the bypass cell of a heated layer and the bypass edges.
// Without a bypass, every radial node holds the inlet enthalpy at the system pressure.
std::expected<th::CoolantState, th::ChannelError>
outside_state(const NodePlace& place, const th::FlowDistributionSolution& flow,
              double system_pressure_pa, double inlet_enthalpy_j_per_kg) {
    if (place.channel != no_index) {
        return edge_state(flow.channels[place.channel], place.role == NodeRole::above_channel);
    }
    if (!flow.bypass.has_value()) {
        return th::coolant_state(system_pressure_pa, inlet_enthalpy_j_per_kg);
    }
    const th::ChannelSolution& bypass = *flow.bypass;
    if (place.role == NodeRole::radial_heated_layer) {
        const th::ChannelCell& cell = bypass.cells[place.cell];
        return th::CoolantState{.temperature_k = cell.temperature_k,
                                .density_kg_per_m3 = cell.density_kg_per_m3,
                                .quality = cell.quality,
                                .two_phase = cell.two_phase};
    }
    return edge_state(bypass, place.role == NodeRole::radial_above);
}

// The failure of a flow distribution; a channel's failure names its position (i, j).
std::string flow_failure_message(const std::string& detail, const CoreLayout& layout,
                                 std::size_t nx) {
    std::string message = "thermal hydraulics: flow distribution: " + detail;
    constexpr std::string_view label = "channel ";
    const std::size_t colon = detail.find(':');
    if (!std::string_view(detail).starts_with(label) || colon == std::string::npos ||
        colon < label.size()) {
        return message;
    }
    std::size_t index = 0;
    const char* first = detail.data() + label.size();
    const char* last = detail.data() + colon;
    const auto parsed = std::from_chars(first, last, index);
    if (parsed.ec != std::errc{} || parsed.ptr != last || index >= layout.channels.size()) {
        return message;
    }
    message += std::format("; channel {} is the channel at position {}", index,
                           channel_text(layout.channel_positions[index], nx));
    return message;
}

// Iteration caps and tolerances of one pass, from the settings.
th::FlowDistributionOptions flow_options(const CouplingOptions& coupling) {
    return th::FlowDistributionOptions{
        .split = coupling.inlet_flow_split,
        .channel = th::ChannelOptions{.pressure_tolerance = coupling.channel_tolerance,
                                      .max_sweeps = channel_sweep_cap},
        .flow_tolerance = coupling.channel_tolerance,
        .max_iterations = flow_iteration_cap,
    };
}

// The places of the channels at the in-plane positions `channels`, and of the bypass.
std::vector<plant::PlaneVector> stream_places(const ReactorDescription& reactor,
                                              std::span<const std::size_t> channels, bool bypass) {
    const auto middles = [](std::span<const double> widths_cm) {
        std::vector<double> result;
        double edge = 0.0;
        for (const double width : widths_cm) {
            result.push_back(edge + (0.5 * width));
            edge += width;
        }
        return result;
    };
    const std::vector<double> x = middles(reactor.width_x_cm);
    const std::vector<double> y = middles(reactor.width_y_cm);
    const std::size_t nx = reactor.nx();
    double area = 0.0;
    plant::PlaneVector centre;
    for (const std::size_t p : channels) {
        const double own = reactor.width_x_cm[p % nx] * reactor.width_y_cm[p / nx];
        area += own;
        centre.x += own * x[p % nx];
        centre.y += own * y[p / nx];
    }
    centre.x /= area;
    centre.y /= area;
    const double radius = std::sqrt(area / std::numbers::pi);
    std::vector<plant::PlaneVector> places;
    for (const std::size_t p : channels) {
        places.push_back(
            {.x = (x[p % nx] - centre.x) / radius, .y = (y[p / nx] - centre.y) / radius});
    }
    if (bypass) {
        places.emplace_back();
    }
    return places;
}

// The walls of the plant's core over the cells of the bypass.
void add_bypass_walls(const Problem& problem, CoreLayout& layout) {
    if (!problem.input.loop_network || !layout.bypass) {
        return;
    }
    const std::vector<double>& heights = layout.bypass->cell_heights_m;
    const double whole = std::accumulate(heights.begin(), heights.end(), 0.0);
    for (const plant::Component& component : problem.input.loop_network->components) {
        if (!std::holds_alternative<plant::Core>(component.data)) {
            continue;
        }
        for (const th::MetalWall& wall : component.walls) {
            for (std::size_t cell = 0; cell < heights.size(); ++cell) {
                plant::CellWall own{
                    .cell = cell, .wall = wall, .first_layer = layout.bypass_wall_layers};
                own.wall.area_m2 *= heights[cell] / whole;
                layout.bypass_wall_layers += wall.layers;
                layout.bypass_walls.push_back(own);
            }
        }
    }
}

// What those walls give each cell of the bypass over a step.
std::vector<th::WallExchange> bypass_metal(const CoreLayout& layout,
                                           std::span<const double> temperature_k, double step_s) {
    if (!layout.bypass || layout.bypass_walls.empty()) {
        return {};
    }
    std::vector<th::WallExchange> metal(layout.bypass->cell_heights_m.size());
    for (const plant::CellWall& wall : layout.bypass_walls) {
        metal[wall.cell] = th::together(
            metal[wall.cell],
            th::wall_exchange(wall.wall, temperature_k.subspan(wall.first_layer, wall.wall.layers),
                              step_s));
    }
    return metal;
}

// Takes the layers `temperature_k` of those walls through the step beside `bypass`, at the end of
// it; the heat they take up, J.
double advance_bypass_walls(const CoreLayout& layout,
                            const std::optional<th::ChannelSolution>& bypass, double step_s,
                            std::span<double> temperature_k) {
    double change_j = 0.0;
    if (bypass) {
        for (const plant::CellWall& wall : layout.bypass_walls) {
            change_j += th::advance_wall(wall.wall, bypass->cells[wall.cell].temperature_k, step_s,
                                         temperature_k.subspan(wall.first_layer, wall.wall.layers));
        }
    }
    return change_j;
}

} // namespace

CoreLayout make_core_layout(const Problem& problem) {
    const ReactorDescription& reactor = problem.input.reactor;
    const ThermalHydraulicDescription& hydraulics = hydraulics_of(problem);
    const CouplingOptions& coupling = problem.input.coupling_options;
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    const std::size_t first = hydraulics.first_heated_layer;
    const std::size_t last = hydraulics.last_heated_layer;
    NTS_ASSERT(first <= last && last < reactor.nz(), "the heated layers lie outside the reactor");
    NTS_ASSERT(hydraulics.channel_map.size() == plane, "the channel map is not per (i, j)");
    NTS_ASSERT(coupling.pellet_rings >= 1 && coupling.clad_rings >= 1,
               "the ring counts are at least one");

    // The heated cells and the bottom elevation z_b: the layers below, summed in cm in layer order
    // and converted once (TM §18.1).
    double bottom_cm = 0.0;
    for (std::size_t k = 0; k < first; ++k) {
        bottom_cm += reactor.width_z_cm[k];
    }
    std::vector<double> cell_heights_m;
    for (std::size_t k = first; k <= last; ++k) {
        cell_heights_m.push_back(units::metres_from_centimetres(reactor.width_z_cm[k]));
    }
    const double bottom_m = units::metres_from_centimetres(bottom_cm);
    const th::FrictionLaw friction{.turbulent_coefficient = coupling.friction_coefficient,
                                   .turbulent_exponent = coupling.friction_exponent};

    CoreLayout layout;
    std::vector<std::size_t> channel_of_position(plane, no_index);
    for (std::size_t p = 0; p < plane; ++p) {
        const std::int64_t type_value = hydraulics.channel_map[p];
        if (type_value < 0) {
            continue;
        }
        NTS_ASSERT(std::cmp_less(type_value, hydraulics.assembly_types.size()),
                   "a channel's assembly type is not in the description");
        const auto type = static_cast<std::size_t>(type_value);
        const AssemblyType& assembly = hydraulics.assembly_types[type];
        const std::size_t i = p % nx;

        // TM §16.3 geometry of the assembly lattice (pitch = the node width in x).
        const auto geometry = th::channel_geometry(th::AssemblyLattice{
            .assembly_pitch_m = units::metres_from_centimetres(reactor.width_x_cm[i]),
            .fuel_rod_count = int_from_count(assembly.fuel_rod_count),
            .fuel_rod_outer_radius_m = assembly.fuel_rod.clad_outer_radius_m,
            .tube_count = int_from_count(assembly.guide_tube_count),
            .tube_outer_radius_m = assembly.guide_tube_outer_radius_m});
        NTS_ASSERT(geometry.has_value(), "the reader validated the channel geometry");

        std::vector<std::size_t> nodes;
        nodes.reserve(cell_heights_m.size());
        for (std::size_t k = first; k <= last; ++k) {
            const std::int64_t node = reactor.position_nodes[(k * plane) + p];
            NTS_ASSERT(node >= 0, "a channel position is excluded in a heated layer");
            nodes.push_back(static_cast<std::size_t>(node));
        }

        channel_of_position[p] = layout.channels.size();
        layout.channel_positions.push_back(p);
        layout.channel_types.push_back(type);
        layout.channels.push_back(th::ChannelDescription{
            .geometry = *geometry,
            .cell_heights_m = cell_heights_m,
            .bottom_elevation_m = bottom_m,
            .grids = assembly.grid_losses,
            .inlet_loss_coefficient = assembly.inlet_loss_coefficient,
            .outlet_loss_coefficient = assembly.outlet_loss_coefficient,
            .friction = friction,
        });
        if (assembly.rod_pitch_m) {
            layout.channels.back().rod_pitch_to_diameter =
                *assembly.rod_pitch_m / (2.0 * assembly.fuel_rod.clad_outer_radius_m);
        }
        layout.channel_nodes.push_back(std::move(nodes));
    }

    // The bypass (TM §15.8): unheated, over the heated layers, no grids and no end losses.
    if (hydraulics.bypass_fraction > 0.0) {
        layout.bypass = th::ChannelDescription{
            .geometry =
                th::ChannelGeometry{.flow_area_m2 = hydraulics.bypass_flow_area_m2,
                                    .wetted_perimeter_m = hydraulics.bypass_wetted_perimeter_m,
                                    .heated_perimeter_m = 0.0},
            .cell_heights_m = cell_heights_m,
            .bottom_elevation_m = bottom_m,
            .grids = {},
            .inlet_loss_coefficient = 0.0,
            .outlet_loss_coefficient = 0.0,
            .friction = friction,
        };
    }

    layout.streams = stream_places(reactor, layout.channel_positions, layout.bypass.has_value());
    add_bypass_walls(problem, layout);

    // The average rod of each type with the settings' ring counts (TM §14).
    for (const AssemblyType& assembly : hydraulics.assembly_types) {
        th::FuelRodDescription rod = assembly.fuel_rod;
        rod.pellet_rings = static_cast<std::size_t>(coupling.pellet_rings);
        rod.clad_rings = static_cast<std::size_t>(coupling.clad_rings);
        layout.fuel_rods.push_back(rod);
    }

    const std::size_t node_count = reactor.node_positions.size();
    layout.nodes.reserve(node_count);
    for (std::size_t n = 0; n < node_count; ++n) {
        const Coordinates at = coordinates_of(reactor.node_positions[n], nx, plane);
        layout.nodes.push_back(
            place_in_column(at.k, first, last, channel_of_position[(at.j * nx) + at.i]));
    }
    return layout;
}

namespace {

// The node power of the heated nodes, summed in node order.
double heated_node_power(const CoreLayout& layout, std::span<const double> node_power_w) {
    double total = 0.0;
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        if (layout.nodes[n].role == NodeRole::heated) {
            total += node_power_w[n];
        }
    }
    return total;
}

// The core coolant heat (output contract §5): each channel's and the bypass's mass flow times
// its enthalpy rise over the inlet.
double coolant_heat_of(const th::FlowDistributionSolution& flow) {
    double total = 0.0;
    for (std::size_t c = 0; c < flow.channels.size(); ++c) {
        total += flow.mass_flow_kg_per_s[c] * (flow.channels[c].edge_enthalpy_j_per_kg.back() -
                                               flow.channels[c].edge_enthalpy_j_per_kg.front());
    }
    if (flow.bypass.has_value()) {
        total += flow.bypass_mass_flow_kg_per_s * (flow.bypass->edge_enthalpy_j_per_kg.back() -
                                                   flow.bypass->edge_enthalpy_j_per_kg.front());
    }
    return total;
}

// The heat of the channel cells and of the rods of the heated nodes, from the node powers.
struct CellHeat {
    std::vector<th::ChannelHeat> channels;
    std::vector<std::size_t> heated;    // heated nodes, in node order
    std::vector<th::PowerSplit> splits; // per heated node
};

std::expected<CellHeat, ThermalHydraulicFailure>
split_node_powers(const Problem& problem, const CoreLayout& layout,
                  std::span<const double> node_power_w) {
    const ReactorDescription& reactor = problem.input.reactor;
    const ThermalHydraulicDescription& hydraulics = hydraulics_of(problem);
    const CouplingOptions& coupling = problem.input.coupling_options;
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    const std::size_t node_count = reactor.node_count();
    // Heat per cell: the node power split into wall and direct heat (TM §14.2, (14.2)).
    const std::size_t channel_count = layout.channels.size();
    std::vector<th::ChannelHeat> heat(channel_count);
    for (std::size_t c = 0; c < channel_count; ++c) {
        const std::size_t cells = layout.channels[c].cell_heights_m.size();
        heat[c].wall_heat_w.assign(cells, 0.0);
        heat[c].direct_heat_w.assign(cells, 0.0);
    }
    std::vector<std::size_t> heated;    // heated nodes, in node order
    std::vector<th::PowerSplit> splits; // per heated node
    for (std::size_t n = 0; n < node_count; ++n) {
        const NodePlace& place = layout.nodes[n];
        if (place.role != NodeRole::heated) {
            continue;
        }
        const std::size_t type = layout.channel_types[place.channel];
        const auto split = th::split_node_power(th::NodePower{
            .node_power_w = node_power_w[n],
            .direct_heating_fraction = coupling.direct_heating_fraction,
            .fuel_rod_count = hydraulics.assembly_types[type].fuel_rod_count,
            .node_height_m = layout.channels[place.channel].cell_heights_m[place.cell]});
        if (!split.has_value()) {
            const Coordinates at = coordinates_of(reactor.node_positions[n], nx, plane);
            return std::unexpected(ThermalHydraulicFailure{
                .message = std::format("thermal hydraulics: node at position {}: {}",
                                       position_text(at), split.error().message)});
        }
        heat[place.channel].direct_heat_w[place.cell] = split->direct_heat_w;
        heat[place.channel].wall_heat_w[place.cell] = node_power_w[n] - split->direct_heat_w;
        heated.push_back(n);
        splits.push_back(*split);
    }
    return CellHeat{
        .channels = std::move(heat), .heated = std::move(heated), .splits = std::move(splits)};
}

// The channels and the bypass with their heat, at the core boundary.
th::CoreChannels core_channels(const Problem& problem, const CoreLayout& layout,
                               std::vector<th::ChannelHeat> heat, const CoreBoundary& boundary) {
    return th::CoreChannels{
        .channels = layout.channels,
        .heat = std::move(heat),
        .bypass = layout.bypass,
        .bypass_heat = {},
        .bypass_fraction = hydraulics_of(problem).bypass_fraction,
        .core_mass_flow_kg_per_s = boundary.core_flow_kg_per_s,
        .inlet_enthalpy_j_per_kg = boundary.inlet_enthalpy_j_per_kg,
        .stream_inlet_enthalpy_j_per_kg = boundary.stream_inlet_enthalpy_j_per_kg,
        .outlet_pressure_pa = boundary.system_pressure_pa,
    };
}

ThermalHydraulicFailure rod_failure(const Problem& problem, std::size_t node,
                                    const std::string& message) {
    const std::size_t nx = problem.input.reactor.nx();
    const Coordinates at = coordinates_of(problem.input.reactor.node_positions[node], nx,
                                          nx * problem.input.reactor.ny());
    return {.message = std::format("thermal hydraulics: fuel rod at position {}: {}",
                                   position_text(at), message)};
}

// The state of the core from its flow and the rods of the heated nodes, in node order.
std::expected<ThermalHydraulicState, ThermalHydraulicFailure>
thermal_state(const Problem& problem, const CoreLayout& layout, th::FlowDistributionSolution flow,
              std::span<const th::FuelRodSolution> rods, std::span<const double> node_power_w,
              const CoreBoundary& boundary) {
    const ReactorDescription& reactor = problem.input.reactor;
    const double h_in = boundary.inlet_enthalpy_j_per_kg;
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    const std::size_t node_count = reactor.node_count();
    ThermalHydraulicState state;
    state.flow = std::move(flow);
    state.inlet_enthalpy_j_per_kg = h_in;
    state.stream_inlet_enthalpy_j_per_kg = boundary.stream_inlet_enthalpy_j_per_kg;
    constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();
    state.node_states.assign(node_count, NodeState{});
    state.centreline_temperature_k.assign(node_count, not_a_number);
    state.fuel_surface_temperature_k.assign(node_count, not_a_number);
    state.clad_surface_temperature_k.assign(node_count, not_a_number);
    state.ring_temperatures_k.assign(node_count, std::vector<double>{});

    // Node states (TM §18.1), in node order; the heated nodes take the rods in the same order.
    std::size_t next_heated = 0;
    for (std::size_t n = 0; n < node_count; ++n) {
        const NodePlace& place = layout.nodes[n];
        NodeState& node = state.node_states[n];
        node.boron_ppm = boundary.inlet_boron_ppm;
        if (place.role == NodeRole::heated) {
            const th::FuelRodSolution& rod = rods[next_heated++];
            const th::ChannelCell& cell = state.flow.channels[place.channel].cells[place.cell];
            node.moderator_temperature_k = cell.temperature_k;
            node.moderator_density_kg_m3 = cell.density_kg_per_m3;
            node.doppler_temperature_k = rod.doppler_temperature_k;
            state.centreline_temperature_k[n] = rod.centreline_temperature_k;
            state.fuel_surface_temperature_k[n] = rod.pellet_surface_temperature_k;
            state.clad_surface_temperature_k[n] = rod.clad_outer_temperature_k;
            std::vector<double>& rings = state.ring_temperatures_k[n];
            rings = rod.pellet_temperature_k;
            rings.insert(rings.end(), rod.clad_temperature_k.begin(), rod.clad_temperature_k.end());
            state.fuel_rod_iterations = std::max(state.fuel_rod_iterations, rod.iterations);
            state.fuel_rod_temperature_change_k =
                std::max(state.fuel_rod_temperature_change_k, rod.last_temperature_change_k);
            state.uo2_clamped_rings += rod.uo2_clamped_rings;
            state.zircaloy_clamped_rings += rod.zircaloy_clamped_rings;
        } else {
            const auto outside =
                outside_state(place, state.flow, boundary.system_pressure_pa, h_in);
            if (!outside.has_value()) {
                const Coordinates at = coordinates_of(reactor.node_positions[n], nx, plane);
                return std::unexpected(ThermalHydraulicFailure{
                    .message = std::format("thermal hydraulics: node at position {}: {}",
                                           position_text(at), outside.error().message)});
            }
            node.moderator_temperature_k = outside->temperature_k;
            node.moderator_density_kg_m3 = outside->density_kg_per_m3;
            node.doppler_temperature_k = outside->temperature_k; // reflector: T_D = T_m
        }
    }

    state.node_power_w = heated_node_power(layout, node_power_w);
    state.coolant_heat_w = coolant_heat_of(state.flow);
    return state;
}

} // namespace

void set_boron(const CoreLayout& layout, const CoreBoronState& boron, std::span<NodeState> states) {
    for (std::size_t n = 0; n < states.size(); ++n) {
        const NodePlace& place = layout.nodes[n];
        if (place.channel == no_index && !layout.bypass) {
            states[n].boron_ppm = boron.mean_inlet_ppm;
            continue;
        }
        // The bypass is the last stream.
        const std::size_t stream =
            place.channel == no_index ? boron.cell_ppm.size() - 1 : place.channel;
        switch (place.role) {
        case NodeRole::heated:
        case NodeRole::radial_heated_layer:
            states[n].boron_ppm = boron.cell_ppm[stream][place.cell];
            break;
        case NodeRole::below_channel:
        case NodeRole::radial_below:
            states[n].boron_ppm = boron.inlet_ppm[stream];
            break;
        case NodeRole::above_channel:
        case NodeRole::radial_above:
            states[n].boron_ppm = boron.cell_ppm[stream].back();
            break;
        }
    }
}

CoreBoundary imposed_core_boundary(const Problem& problem) {
    const CoreConditions& cc = core_conditions_of(problem);
    const auto inlet = th::water_state_pt(cc.system_pressure_pa, cc.inlet_temperature_k);
    NTS_ASSERT(inlet.has_value(), "the reader validated the inlet state");
    return CoreBoundary{.system_pressure_pa = cc.system_pressure_pa,
                        .core_flow_kg_per_s = cc.core_flow_kg_per_s,
                        .inlet_enthalpy_j_per_kg = inlet->properties.enthalpy_j_per_kg,
                        .inlet_boron_ppm = cc.boron_ppm};
}

CoreBoundary steady_core_boundary(const Problem& problem, const ThermalHydraulicState& steady) {
    CoreBoundary boundary = imposed_core_boundary(problem);
    if (loop_gives_flow(problem)) {
        boundary.core_flow_kg_per_s = std::accumulate(steady.flow.mass_flow_kg_per_s.begin(),
                                                      steady.flow.mass_flow_kg_per_s.end(), 0.0) +
                                      steady.flow.bypass_mass_flow_kg_per_s;
    }
    boundary.inlet_boron_ppm = steady.node_states.front().boron_ppm;
    boundary.stream_inlet_enthalpy_j_per_kg = steady.stream_inlet_enthalpy_j_per_kg;
    return boundary;
}

bool loop_gives_flow(const Problem& problem) {
    if (!problem.input.loop_network) {
        return false;
    }
    const plant::LoopNetwork& network = *problem.input.loop_network;
    const std::vector<std::size_t> circuit = plant::circuits_of(network);
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const auto* pump = std::get_if<plant::Pump>(&network.components[c].data);
        if (pump != nullptr && circuit[c] == 0 && pump->drives_core_flow &&
            !std::ranges::contains(problem.input.control_signals.pumps_at_rest, c)) {
            return false;
        }
    }
    return true;
}

std::expected<th::FlowDistributionSolution, std::string>
core_flow_at(const Problem& problem, const CoreLayout& layout, const ThermalHydraulicState& heated,
             const CoreBoundary& boundary, const Parallelism& parallelism) {
    return th::distribute_flow(core_channels(problem, layout, heated.channel_heat, boundary),
                               flow_options(problem.input.coupling_options), parallelism)
        .transform_error([&](const auto& error) {
            return flow_failure_message(error.message, layout, problem.input.reactor.nx());
        });
}

std::expected<ThermalHydraulicState, ThermalHydraulicFailure>
solve_thermal_hydraulics(const Problem& problem, const CoreLayout& layout,
                         const CoreBoundary& boundary, std::span<const double> node_power_w,
                         const ThermalHydraulicState* previous, const Parallelism& parallelism) {
    const ReactorDescription& reactor = problem.input.reactor;
    const CouplingOptions& coupling = problem.input.coupling_options;
    const std::size_t nx = reactor.nx();
    const std::size_t node_count = reactor.node_count();
    NTS_ASSERT(node_power_w.size() == node_count, "the node powers are not one per node");
    NTS_ASSERT(layout.nodes.size() == node_count, "the layout is not of this problem");
    NTS_ASSERT(previous == nullptr || previous->ring_temperatures_k.size() == node_count,
               "the previous state is not of this problem");
    for (std::size_t n = 0; n < node_count; ++n) {
        NTS_ASSERT(layout.nodes[n].role == NodeRole::heated || node_power_w[n] == 0.0,
                   "a reflector node carries power");
    }

    std::expected<CellHeat, ThermalHydraulicFailure> cell_heat =
        split_node_powers(problem, layout, node_power_w);
    if (!cell_heat.has_value()) {
        return std::unexpected(std::move(cell_heat.error()));
    }
    const std::vector<std::size_t>& heated = cell_heat->heated;
    const std::vector<th::PowerSplit>& splits = cell_heat->splits;

    // The flow distribution of the channels and the bypass (TM §15.8, Eq. (15.15)).
    th::CoreChannels core =
        core_channels(problem, layout, std::move(cell_heat->channels), boundary);
    auto flow = th::distribute_flow(core, flow_options(coupling), parallelism);
    if (!flow.has_value()) {
        return std::unexpected(ThermalHydraulicFailure{
            .message = flow_failure_message(flow.error().message, layout, nx)});
    }

    // The rods of the heated nodes (TM §14.4–§14.9), in blocks; each result is stored at its
    // heated node's index, so the first failure in node order is found after the loop.
    std::vector<std::expected<th::FuelRodSolution, th::FuelRodError>> rods(heated.size());
    for_each_range(parallelism, heated.size(), node_block_size, [&](BlockRange range) {
        for (std::size_t h = range.begin; h < range.end; ++h) {
            const std::size_t n = heated[h];
            const NodePlace& place = layout.nodes[n];
            const th::ChannelCell& cell = flow->channels[place.channel].cells[place.cell];
            const th::FuelRodBoundary coolant{
                .linear_power_w_per_m = splits[h].linear_power_w_per_m,
                .bulk_temperature_k = cell.temperature_k,
                .wall_htc_w_per_m2_k = cell.wall.effective_coefficient_w_per_m2_k,
            };
            const th::FuelRodSolveOptions options{
                .temperature_tolerance_k = coupling.fuel_rod_tolerance_k,
                .max_iterations = rod_iteration_cap,
                .doppler_weight = coupling.doppler_weight,
                .start_temperatures_k =
                    previous != nullptr ? previous->ring_temperatures_k[n] : std::vector<double>{},
            };
            rods[h] = th::solve_fuel_rod(layout.fuel_rods[layout.channel_types[place.channel]],
                                         coolant, options);
        }
    });
    std::vector<th::FuelRodSolution> solved;
    solved.reserve(rods.size());
    for (std::size_t h = 0; h < heated.size(); ++h) {
        if (!rods[h].has_value()) {
            return std::unexpected(rod_failure(problem, heated[h], rods[h].error().message));
        }
        solved.push_back(std::move(*rods[h]));
    }
    return thermal_state(problem, layout, std::move(*flow), solved, node_power_w, boundary)
        .transform([&core](ThermalHydraulicState&& state) {
            state.channel_heat = std::move(core.heat);
            return std::move(state);
        });
}

namespace {

double cells_energy_j(const th::ChannelDescription& channel, const th::ChannelTimeState& state) {
    double energy = 0.0;
    for (std::size_t cell = 0; cell < state.cell_enthalpy_j_per_kg.size(); ++cell) {
        energy += channel.geometry.flow_area_m2 * channel.cell_heights_m[cell] *
                  state.cell_density_kg_per_m3[cell] * state.cell_enthalpy_j_per_kg[cell];
    }
    return energy;
}

// What crosses the outlet less what crosses the inlet (the sum of TM Eq. (15.11) over the cells).
double enthalpy_outflow_w(const th::CoreFlowStep& step) {
    const auto of = [](const th::ChannelSolution& channel, const th::ChannelTimeState& state) {
        return (state.edge_mass_flow_kg_per_s.back() * channel.edge_enthalpy_j_per_kg.back()) -
               (state.edge_mass_flow_kg_per_s.front() * channel.edge_enthalpy_j_per_kg.front());
    };
    double outflow = 0.0;
    for (std::size_t c = 0; c < step.flow.channels.size(); ++c) {
        outflow += of(step.flow.channels[c], step.end.channels[c]);
    }
    if (step.flow.bypass && step.end.bypass) {
        outflow += of(*step.flow.bypass, *step.end.bypass);
    }
    return outflow;
}

} // namespace

double coolant_volume_m3(const CoreLayout& layout) {
    const auto volume_of = [](const th::ChannelDescription& channel) {
        double height = 0.0;
        for (const double cell : channel.cell_heights_m) {
            height += cell;
        }
        return height * channel.geometry.flow_area_m2;
    };
    double volume = layout.bypass ? volume_of(*layout.bypass) : 0.0;
    for (const th::ChannelDescription& channel : layout.channels) {
        volume += volume_of(channel);
    }
    return volume;
}

double coolant_energy_j(const CoreLayout& layout, const ThermalTimeState& state) {
    double energy = 0.0;
    for (std::size_t c = 0; c < layout.channels.size(); ++c) {
        energy += cells_energy_j(layout.channels[c], state.flow.channels[c]);
    }
    if (layout.bypass && state.flow.bypass) {
        energy += cells_energy_j(*layout.bypass, *state.flow.bypass);
    }
    return energy;
}

ThermalTimeState thermal_time_state(const Problem& problem, const CoreLayout& layout,
                                    const CoreBoundary& boundary,
                                    const ThermalHydraulicState& steady) {
    const th::CoreChannels core = core_channels(
        problem, layout, std::vector<th::ChannelHeat>(layout.channels.size()), boundary);
    // Every wall has the temperature of its water.
    std::vector<double> walls;
    walls.reserve(layout.bypass_wall_layers);
    if (const std::optional<th::ChannelSolution>& bypass = steady.flow.bypass; bypass) {
        for (const plant::CellWall& wall : layout.bypass_walls) {
            walls.insert(walls.end(), wall.wall.layers, bypass->cells[wall.cell].temperature_k);
        }
    }
    return ThermalTimeState{.flow = th::core_flow_state(core, steady.flow),
                            .ring_temperatures_k = steady.ring_temperatures_k,
                            .bypass_wall_temperature_k = std::move(walls)};
}

std::expected<ThermalStep, ThermalHydraulicFailure> advance_thermal_hydraulics(
    const Problem& problem, const CoreLayout& layout, const CoreBoundary& imposed,
    const ThermalTimeState& start, const ThermalHydraulicState& previous,
    std::span<const double> mean_power_w, double step_s, bool advance_coolant,
    const Parallelism& parallelism, const CoreClosure& closure) {
    const ThermalHydraulicDescription& hydraulics = hydraulics_of(problem);
    const CouplingOptions& coupling = problem.input.coupling_options;
    std::expected<CellHeat, ThermalHydraulicFailure> cell_heat =
        split_node_powers(problem, layout, mean_power_w);
    if (!cell_heat.has_value()) {
        return std::unexpected(std::move(cell_heat.error()));
    }
    const std::vector<std::size_t>& heated = cell_heat->heated;

    std::vector<std::expected<th::FuelRodStepSolution, th::FuelRodError>> rods(heated.size());
    for_each_range(parallelism, heated.size(), node_block_size, [&](BlockRange range) {
        for (std::size_t h = range.begin; h < range.end; ++h) {
            const std::size_t n = heated[h];
            const NodePlace& place = layout.nodes[n];
            const th::ChannelCell& cell = previous.flow.channels[place.channel].cells[place.cell];
            const th::FuelRodDescription& rod =
                layout.fuel_rods[layout.channel_types[place.channel]];
            rods[h] = th::advance_fuel_rod(
                rod,
                th::RodHeatCapacity{.fuel_model =
                                        rod.fuel_model == th::FuelConductivityModel::neacrp
                                            ? th::FuelHeatCapacityModel::neacrp
                                            : th::FuelHeatCapacityModel::matpro,
                                    .clad_model = th::CladHeatCapacityModel::kelly},
                th::FuelRodStep{.step_s = step_s},
                th::FuelRodBoundary{
                    .linear_power_w_per_m = cell_heat->splits[h].linear_power_w_per_m,
                    .bulk_temperature_k = cell.temperature_k,
                    .wall_htc_w_per_m2_k = cell.wall.effective_coefficient_w_per_m2_k},
                th::FuelRodSolveOptions{.temperature_tolerance_k = coupling.fuel_rod_tolerance_k,
                                        .max_iterations = rod_iteration_cap,
                                        .doppler_weight = coupling.doppler_weight,
                                        .start_temperatures_k = start.ring_temperatures_k[n]});
        }
    });
    ThermalStep step;
    std::vector<th::FuelRodSolution> solved;
    solved.reserve(rods.size());
    for (std::size_t h = 0; h < heated.size(); ++h) {
        if (!rods[h].has_value()) {
            return std::unexpected(rod_failure(problem, heated[h], rods[h].error().message));
        }
        const NodePlace& place = layout.nodes[heated[h]];
        const double rod_length_m =
            static_cast<double>(
                hydraulics.assembly_types[layout.channel_types[place.channel]].fuel_rod_count) *
            layout.channels[place.channel].cell_heights_m[place.cell];
        cell_heat->channels[place.channel].wall_heat_w[place.cell] =
            rods[h]->wall_linear_heat_w_per_m * rod_length_m;
        step.fuel_energy_change_j += rods[h]->stored_heat_change_j_per_m * rod_length_m;
        solved.push_back(std::move(rods[h]->end));
    }

    CoreBoundary boundary = imposed;
    th::CoreChannels core =
        core_channels(problem, layout, std::move(cell_heat->channels), boundary);
    for (const th::ChannelHeat& heat : core.heat) {
        for (std::size_t cell = 0; cell < heat.wall_heat_w.size(); ++cell) {
            step.heat_to_coolant_w += heat.wall_heat_w[cell] + heat.direct_heat_w[cell];
        }
    }
    core.bypass_heat.metal = bypass_metal(layout, start.bypass_wall_temperature_k, step_s);
    std::vector<double> walls = start.bypass_wall_temperature_k;
    th::CoreFlowStep flow;
    if (advance_coolant) {
        const CoreSolve solve =
            [&](const CoreBoundary& at) -> std::expected<const th::CoreFlowStep*, std::string> {
            core.core_mass_flow_kg_per_s = at.core_flow_kg_per_s;
            core.inlet_enthalpy_j_per_kg = at.inlet_enthalpy_j_per_kg;
            core.stream_inlet_enthalpy_j_per_kg = at.stream_inlet_enthalpy_j_per_kg;
            core.outlet_pressure_pa = at.system_pressure_pa;
            auto advanced =
                th::advance_flow(core, start.flow, step_s, flow_options(coupling), parallelism);
            if (!advanced.has_value()) {
                return std::unexpected(flow_failure_message(advanced.error().message, layout,
                                                            problem.input.reactor.nx()));
            }
            flow = std::move(*advanced);
            return &flow;
        };
        if (closure) {
            std::expected<CoreBoundary, std::string> chosen = closure(solve);
            if (!chosen) {
                return std::unexpected(
                    ThermalHydraulicFailure{.message = std::move(chosen.error())});
            }
            boundary = *chosen;
        } else if (auto alone = solve(boundary); !alone) {
            return std::unexpected(ThermalHydraulicFailure{.message = std::move(alone.error())});
        }
        step.metal_energy_change_j = advance_bypass_walls(layout, flow.flow.bypass, step_s, walls);
    } else {
        flow = {.flow = previous.flow, .end = start.flow};
    }
    step.outflow_w = enthalpy_outflow_w(flow);
    auto state =
        thermal_state(problem, layout, std::move(flow.flow), solved, mean_power_w, boundary);
    if (!state.has_value()) {
        return std::unexpected(std::move(state.error()));
    }
    step.state = std::move(*state);
    step.end = ThermalTimeState{.flow = std::move(flow.end),
                                .ring_temperatures_k = step.state.ring_temperatures_k,
                                .bypass_wall_temperature_k = std::move(walls)};
    return step;
}

std::vector<double> initial_node_power(const Problem& problem, const CoreLayout& layout,
                                       InitialPowerShape shape) {
    const ReactorDescription& reactor = problem.input.reactor;
    const ThermalHydraulicDescription& hydraulics = hydraulics_of(problem);
    const std::size_t nx = reactor.nx();
    const std::size_t plane = nx * reactor.ny();
    const std::size_t first = hydraulics.first_heated_layer;
    const std::size_t last = hydraulics.last_heated_layer;
    const std::size_t node_count = reactor.node_count();
    NTS_ASSERT(layout.nodes.size() == node_count, "the layout is not of this problem");

    // The bottom face of each layer from the z_minus face, cm, and the heated length H with its
    // centre z_mid (TM §18.2 step 1).
    std::vector<double> layer_bottom_cm(reactor.nz(), 0.0);
    for (std::size_t k = 1; k < reactor.nz(); ++k) {
        layer_bottom_cm[k] = layer_bottom_cm[k - 1] + reactor.width_z_cm[k - 1];
    }
    double heated_cm = 0.0;
    for (std::size_t k = first; k <= last; ++k) {
        heated_cm += reactor.width_z_cm[k];
    }
    const double z_mid_cm = layer_bottom_cm[first] + (0.5 * heated_cm);

    // Weights w ∝ V (flat) or V (1/h_k) ∫ cos(π(z − z_mid)/H) dz (cosine), in cm³; V in cm³.
    std::vector<double> power(node_count, 0.0);
    double total = 0.0;
    for (std::size_t n = 0; n < node_count; ++n) {
        if (layout.nodes[n].role != NodeRole::heated) {
            continue;
        }
        const Coordinates at = coordinates_of(reactor.node_positions[n], nx, plane);
        const double height_cm = reactor.width_z_cm[at.k];
        const double volume_cm3 = reactor.width_x_cm[at.i] * reactor.width_y_cm[at.j] * height_cm;
        double weight = volume_cm3;
        if (shape == InitialPowerShape::cosine) {
            // V (H/(π h_k)) [sin(π(z_hi − z_mid)/H) − sin(π(z_lo − z_mid)/H)] (TM §18.2 step 1).
            const double lower_cm = layer_bottom_cm[at.k] - z_mid_cm;
            const double upper_cm = lower_cm + height_cm;
            weight = volume_cm3 * (heated_cm / (std::numbers::pi * height_cm)) *
                     (std::sin(std::numbers::pi * upper_cm / heated_cm) -
                      std::sin(std::numbers::pi * lower_cm / heated_cm));
        }
        power[n] = weight;
        total += weight;
    }
    NTS_ASSERT(total > 0.0, "the initial power shape has no heated node");
    for (double& node_weight : power) {
        node_weight = problem.input.operating_state.thermal_power_w * node_weight / total;
    }
    return power;
}

} // namespace nts::couple
