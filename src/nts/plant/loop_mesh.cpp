// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/loop_mesh.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/th/metal_wall.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <iterator>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace nts::plant {
namespace {

// Half a cell's share of the loss: K / (2 cells) / (2 A^2 n^2).
double half_cell_loss(double loss_coefficient, std::size_t cells, double area_m2,
                      std::size_t count) {
    const double whole_area = area_m2 * static_cast<double>(count);
    return loss_coefficient / (4.0 * static_cast<double>(cells) * whole_area * whole_area);
}

// Half a cell of a pipe or of the tubes: what it loses, and its length over the flow area of all
// parallel ones.
struct HalfCell {
    double loss = 0.0;
    double inertia_per_m = 0.0;
};

double middle_of(std::size_t cell, std::size_t cells) {
    return (static_cast<double>(cell) + 0.5) / static_cast<double>(cells);
}

class Builder {
public:
    explicit Builder(const LoopNetwork& network) : network_(network) {}

    LoopMesh build() {
        const std::vector<std::size_t> circuit = circuits_of(network_);
        mesh_.circuits.resize(circuit.empty() ? 0 : std::ranges::max(circuit) + 1);
        for (std::size_t c = 0; c < network_.components.size(); ++c) {
            circuit_ = circuit[c];
            mesh_.first_cell.push_back(mesh_.cells.size());
            std::visit([this, c](const auto& data) { add_cells(c, data); },
                       network_.components[c].data);
            add_walls(c);
        }
        mesh_.first_cell.push_back(mesh_.cells.size());
        mesh_.boundary = mesh_.circuits.front().boundary;
        for (const Connection& connection : network_.connections) {
            add_connection(connection);
        }
        for (MixingPlane& plane : planes_) {
            for (MixingPlane::Stream& stream : plane.streams) {
                if (stream.loop) { // so far an index into the borders inside components
                    stream.junction += mesh_.junctions.size();
                }
            }
        }
        std::ranges::move(inside_, std::back_inserter(mesh_.junctions));
        for (MixingPlane& plane : planes_) {
            const bool below = mesh_.junctions[mesh_.core_inlet].from == plane.cell;
            (below ? mesh_.lower_plane : mesh_.upper_plane) = std::move(plane);
        }
        for (std::size_t n = 0; n < network_.heat_connections.size(); ++n) {
            add_heat_links(n);
        }
        return std::move(mesh_);
    }

private:
    // What a component contributes to a junction at one of its ends.
    struct Side {
        std::size_t cell = 0;
        HalfCell half;
        std::optional<double> elevation_m; // not set at a volume
    };

    // `volume_m3` is that of one component.
    void add_cell(std::size_t component, double elevation, double volume_m3,
                  double conductance = 0.0) {
        mesh_.cells.push_back(LoopCell{.component = component,
                                       .circuit = circuit_,
                                       .elevation_m = elevation,
                                       .conductance_w_per_k = conductance,
                                       .volume_m3 = volume_m3 * count_of(component),
                                       .hangs_on = std::nullopt,
                                       .source = std::nullopt});
    }
    // The border between the last two cells.
    void add_border(double elevation, const HalfCell& from, const HalfCell& to) {
        const std::size_t last = mesh_.cells.size() - 1;
        inside_.push_back(LoopJunction{.from = last - 1,
                                       .to = last,
                                       .elevation_m = elevation,
                                       .from_loss = from.loss,
                                       .to_loss = to.loss,
                                       .inertia_per_m = from.inertia_per_m + to.inertia_per_m,
                                       .pump = std::nullopt,
                                       .valve = std::nullopt,
                                       .source = std::nullopt});
    }

    void add_cells(std::size_t c, const Pipe& pipe) {
        const double rise = pipe.outlet_elevation_m - pipe.inlet_elevation_m;
        const HalfCell half = half_cell(c, pipe);
        const double volume = pipe.length_m * pipe.flow_area_m2 / static_cast<double>(pipe.cells);
        for (std::size_t k = 0; k < pipe.cells; ++k) {
            add_cell(c, pipe.inlet_elevation_m + (middle_of(k, pipe.cells) * rise), volume);
            mesh_.cells.back().heat_w = pipe.heat_w * count_of(c) / static_cast<double>(pipe.cells);
            if (k > 0) {
                const double place = static_cast<double>(k) / static_cast<double>(pipe.cells);
                add_border(pipe.inlet_elevation_m + (place * rise), half, half);
            }
        }
    }
    void add_cells(std::size_t c, const Plenum& plenum) {
        const double middle = 0.5 * (plenum.bottom_elevation_m + plenum.top_elevation_m);
        if (!plenum.sectors) {
            add_cell(c, middle, plenum.volume_m3);
            return;
        }
        // One part per loop, and the plane they share with the core; no pressure is lost between.
        const Sectors& sectors = *plenum.sectors;
        const std::size_t loops = sectors.component.size();
        const std::size_t first = mesh_.cells.size();
        MixingPlane plane{.component = c,
                          .cell = first + loops,
                          .mixing_width = sectors.mixing_width,
                          .streams = {}};
        for (std::size_t loop = 0; loop < loops; ++loop) {
            add_cell(c, middle, plenum.volume_m3 / static_cast<double>(loops));
            const double angle = sectors.direction_degree[loop] * std::numbers::pi / 180.0;
            plane.streams.push_back({.junction = inside_.size(),
                                     .direction = {.x = std::cos(angle), .y = std::sin(angle)},
                                     .loop = loop});
            inside_.push_back(LoopJunction{.from = first + loop,
                                           .to = plane.cell,
                                           .elevation_m = middle,
                                           .from_loss = 0.0,
                                           .to_loss = 0.0,
                                           .inertia_per_m = 0.0,
                                           .pump = std::nullopt,
                                           .valve = std::nullopt,
                                           .source = std::nullopt});
        }
        add_cell(c, middle, 0.0);
        mesh_.cells.back().mixing_plane = true;
        planes_.push_back(std::move(plane));
    }
    void add_cells(std::size_t c, const SteamGenerator& generator) {
        const double sheet = generator.tube_sheet_elevation_m;
        const double climb = generator.tube_top_elevation_m - sheet;
        const double plenum = 0.5 * (generator.nozzle_elevation_m + sheet);
        const std::size_t count = network_.components[c].count;
        const std::size_t cells = generator.tube_cells;
        const double diameter = generator.tube_inner_diameter_m;
        const double area = static_cast<double>(generator.tube_count) * 0.25 * std::numbers::pi *
                            diameter * diameter;
        const HalfCell half{.loss = half_cell_loss(generator.loss_coefficient, cells, area, count),
                            .inertia_per_m =
                                0.5 * generator.tube_length_m /
                                (static_cast<double>(cells) * area * static_cast<double>(count))};
        const double volume = generator.tube_length_m * area / static_cast<double>(cells);
        const double conductance =
            generator.conductance_w_per_k * static_cast<double>(count) / static_cast<double>(cells);
        // The height at a fraction of the tube's length: up over the first half, down over the
        // second.
        const auto height = [&](double place) {
            return sheet + (climb * (1.0 - std::abs((2.0 * place) - 1.0)));
        };
        add_cell(c, plenum, generator.inlet_plenum_volume_m3);
        if (generator.shell) {
            mesh_.shells.push_back(
                {.component = c, .first_tube = mesh_.cells.size(), .tubes = cells});
        }
        for (std::size_t k = 0; k < cells; ++k) {
            add_cell(c, height(middle_of(k, cells)), volume, conductance);
            add_border(height(static_cast<double>(k) / static_cast<double>(cells)),
                       k == 0 ? HalfCell{} : half, half);
        }
        add_cell(c, plenum, generator.outlet_plenum_volume_m3);
        add_border(sheet, half, HalfCell{});
    }
    void add_cells(std::size_t c, const Pump& pump) {
        add_cell(c, pump.elevation_m, pump.volume_m3);
    }
    void add_cells(std::size_t c, const Core& /*core*/) {
        mesh_.core = mesh_.cells.size();
        add_cell(c, 0.0, 0.0);
    }
    void add_cells(std::size_t c, const PressureBoundary& boundary) {
        mesh_.circuits[circuit_] = {.boundary = mesh_.cells.size(),
                                    .pressure_pa = boundary.pressure_pa,
                                    .insurge_enthalpy_j_per_kg =
                                        boundary.insurge_enthalpy_j_per_kg};
        add_cell(c, 0.0, 0.0); // the elevation of its connection, set there
    }
    // To the loop's balances the same: a cell whose pressure is given.
    void add_cells(std::size_t c, const Pressurizer& /*vessel*/) {
        add_cells(c, PressureBoundary{});
    }
    void add_cells(std::size_t c, const Valve& valve) {
        add_cell(c, valve.elevation_m, valve.volume_m3);
    }
    void add_cells(std::size_t c, const WaterSource& source) {
        add_cell(c, 0.0, 0.0);
        mesh_.cells.back().source = mesh_.sources.size();
        mesh_.sources.push_back(LoopSource{.component = c,
                                           .junction = nowhere, // known with its connection
                                           .flow_kg_per_s = source.flow_kg_per_s * count_of(c),
                                           .enthalpy_j_per_kg = source.enthalpy_j_per_kg});
    }

    // The walls of a component over its cells: of a steam generator over the tubes, the area in
    // equal parts, that of a plenum over the parts of the loops.
    void add_walls(std::size_t c) {
        const Component& component = network_.components[c];
        if (std::holds_alternative<Core>(component.data)) {
            return;
        }
        std::size_t first = mesh_.first_cell[c];
        std::size_t end = mesh_.cells.size();
        if (std::holds_alternative<SteamGenerator>(component.data)) {
            ++first;
            --end;
        } else if (mesh_.cells[end - 1].mixing_plane) {
            --end;
        }
        for (const th::MetalWall& wall : component.walls) {
            for (std::size_t cell = first; cell < end; ++cell) {
                CellWall own{.cell = cell, .wall = wall, .first_layer = mesh_.wall_layers};
                own.wall.area_m2 *= count_of(c) / static_cast<double>(end - first);
                mesh_.wall_layers += wall.layers;
                mesh_.walls.push_back(own);
            }
        }
    }

    [[nodiscard]] double count_of(std::size_t component) const {
        return static_cast<double>(network_.components[component].count);
    }
    [[nodiscard]] HalfCell half_cell(std::size_t c, const Pipe& pipe) const {
        return HalfCell{.loss = half_cell_loss(pipe.loss_coefficient, pipe.cells, pipe.flow_area_m2,
                                               network_.components[c].count),
                        .inertia_per_m =
                            0.5 * pipe.length_m /
                            (static_cast<double>(pipe.cells) * pipe.flow_area_m2 * count_of(c))};
    }

    void add_heat_links(std::size_t n) {
        const HeatConnection& heat = network_.heat_connections[n];
        const std::size_t from = mesh_.first_cell[heat.from];
        const std::size_t to = mesh_.first_cell[heat.to];
        const std::size_t cells = mesh_.first_cell[heat.from + 1] - from;
        const double count = count_of(heat.from);
        const double part = count / static_cast<double>(cells);
        for (std::size_t k = 0; k < cells; ++k) {
            HeatLink link{.connection = n,
                          .from = from + k,
                          .to = to + (heat.counterflow ? cells - 1 - k : k),
                          .conductance_w_per_k = part * heat.conductance_w_per_k,
                          .wall = heat.wall};
            if (heat.law) {
                link.reference_flow_kg_per_s = count * heat.law->reference_flow_kg_per_s;
                link.exponent = heat.law->exponent;
                link.flow_junction = way_out(heat.from, link.from);
            }
            if (link.wall) {
                link.wall->metal.area_m2 *= part;
                link.first_layer = mesh_.wall_layers;
                mesh_.wall_layers += link.wall->metal.layers;
            }
            mesh_.heat_links.push_back(link);
        }
    }

    // The junction out of a cell of a pipe along it: the next border, or the connection at the end.
    [[nodiscard]] std::size_t way_out(std::size_t pipe, std::size_t cell) const {
        if (cell + 1 < mesh_.first_cell[pipe + 1]) {
            const auto border =
                std::ranges::find_if(mesh_.junctions, [cell](const LoopJunction& own) {
                    return own.from == cell && own.to == cell + 1;
                });
            return static_cast<std::size_t>(border - mesh_.junctions.begin());
        }
        const auto outlet =
            std::ranges::find_if(network_.connections, [pipe](const Connection& connection) {
                return connection.from.component == pipe && connection.from.kind == EndKind::outlet;
            });
        return static_cast<std::size_t>(outlet - network_.connections.begin());
    }

    // Where the component `across` takes hold of a plenum with sectors: a loop at its own part,
    // anything else at the mixing plane.
    [[nodiscard]] std::size_t plenum_cell(std::size_t plenum, std::size_t across) const {
        const auto& sectors = std::get<Plenum>(network_.components[plenum].data).sectors;
        const std::size_t first = mesh_.first_cell[plenum];
        if (!sectors) {
            return first;
        }
        const auto loop = std::ranges::find(sectors->component, network_.components[across].name);
        return first + static_cast<std::size_t>(loop - sectors->component.begin());
    }

    [[nodiscard]] Side side_of(const ComponentEnd& end, std::size_t across) const {
        const Component& component = network_.components[end.component];
        const std::size_t first = mesh_.first_cell[end.component];
        const std::size_t last = mesh_.first_cell[end.component + 1] - 1;
        Side side{.cell = end.kind == EndKind::outlet ? last : first,
                  .half = {},
                  .elevation_m = std::nullopt};
        if (const Pipe* pipe = std::get_if<Pipe>(&component.data)) {
            const double rise = pipe->outlet_elevation_m - pipe->inlet_elevation_m;
            if (end.kind == EndKind::side) {
                NTS_ASSERT(pipe->side_position.has_value(), "a side in use has a position");
                const double place = *pipe->side_position * static_cast<double>(pipe->cells);
                side.cell = first + std::min(static_cast<std::size_t>(place), pipe->cells - 1);
                side.elevation_m = pipe->inlet_elevation_m + (*pipe->side_position * rise);
            } else {
                side.half = half_cell(end.component, *pipe);
                side.elevation_m =
                    end.kind == EndKind::inlet ? pipe->inlet_elevation_m : pipe->outlet_elevation_m;
            }
        } else if (std::holds_alternative<Plenum>(component.data)) {
            side.cell = plenum_cell(end.component, across);
        } else if (const auto* generator = std::get_if<SteamGenerator>(&component.data)) {
            side.elevation_m = generator->nozzle_elevation_m;
        } else if (const Pump* pump = std::get_if<Pump>(&component.data)) {
            side.elevation_m = pump->elevation_m;
        } else if (const Valve* valve = std::get_if<Valve>(&component.data)) {
            side.elevation_m = valve->elevation_m;
        } else if (const Core* core = std::get_if<Core>(&component.data)) {
            NTS_ASSERT(core->outlet_elevation_m.has_value(), "the core's heated length is known");
            side.elevation_m = end.kind == EndKind::inlet ? 0.0 : *core->outlet_elevation_m;
        }
        return side;
    }

    void add_connection(const Connection& connection) {
        Side from = side_of(connection.from, connection.to.component);
        const Side to = side_of(connection.to, connection.from.component);
        const std::optional<double> elevation =
            from.elevation_m ? from.elevation_m : to.elevation_m;
        NTS_ASSERT(elevation.has_value(), "one side of a connection has a height");
        const std::size_t junction = mesh_.junctions.size();
        for (const std::size_t cell : {from.cell, to.cell}) {
            if (mesh_.is_boundary(cell) || mesh_.cells[cell].source) {
                mesh_.cells[cell].elevation_m = *elevation;
            }
        }
        if (to.cell == mesh_.core) {
            mesh_.core_inlet = junction;
            const Core& core = std::get<Core>(network_.components[connection.to.component].data);
            // On the density of the water that comes in.
            from.half.loss += core.inlet_loss_coefficient /
                              (2.0 * core.inlet_flow_area_m2 * core.inlet_flow_area_m2);
        }
        if (from.cell == mesh_.core) {
            mesh_.core_outlet = junction;
        }
        LoopJunction own{.from = from.cell,
                         .to = to.cell,
                         .elevation_m = *elevation,
                         .from_loss = from.half.loss,
                         .to_loss = to.half.loss,
                         .inertia_per_m = from.half.inertia_per_m + to.half.inertia_per_m,
                         .pump = std::nullopt,
                         .valve = std::nullopt,
                         .source = std::nullopt};
        const std::size_t before = connection.from.component;
        if (std::holds_alternative<Pump>(network_.components[before].data)) {
            own.pump = mesh_.pumps.size();
            mesh_.pumps.push_back(LoopPump{.component = before, .junction = junction});
        } else if (const auto* valve = std::get_if<Valve>(&network_.components[before].data)) {
            own.valve = mesh_.valves.size();
            const double area = valve->flow_area_m2 * count_of(before);
            mesh_.valves.push_back(LoopValve{.component = before,
                                             .junction = junction,
                                             .loss = valve->loss_coefficient / (2.0 * area * area),
                                             .opening = valve->opening,
                                             .holds = valve->holds_temperature});
        } else if (const std::optional<std::size_t> source = mesh_.cells[from.cell].source) {
            own.source = source;
            mesh_.sources[*source].junction = junction;
        }
        mesh_.junctions.push_back(own);
        for (MixingPlane& plane : planes_) {
            const bool there = from.cell == plane.cell || to.cell == plane.cell;
            if (there && from.cell != mesh_.core && to.cell != mesh_.core) {
                plane.streams.push_back(
                    {.junction = junction, .direction = {}, .loop = std::nullopt});
            }
        }
    }

    const LoopNetwork& network_;
    LoopMesh mesh_;
    std::size_t circuit_ = 0; // of the component whose cells are added
    std::vector<LoopJunction> inside_;
    std::vector<MixingPlane> planes_;
};

// The junctions that let water through at the openings of the valves.
std::vector<char> open_junctions(const LoopMesh& mesh, std::span<const double> opening) {
    std::vector<char> open(mesh.junctions.size(), 1);
    for (std::size_t v = 0; v < mesh.valves.size(); ++v) {
        open[mesh.valves[v].junction] = opening[v] > 0.0 ? 1 : 0;
    }
    return open;
}

std::vector<double> steady_openings(const LoopMesh& mesh) {
    std::vector<double> opening;
    opening.reserve(mesh.valves.size());
    for (const LoopValve& valve : mesh.valves) {
        opening.push_back(valve.opening);
    }
    return opening;
}

using Reached = std::vector<std::optional<std::size_t>>;

// The cells reached from `start` through the `open` junctions but `without`, each with the cell it
// was reached from.
Reached reach(const LoopMesh& mesh, std::size_t start, const std::vector<char>& open_junction,
              std::size_t without = nowhere) {
    Reached reached_from(mesh.cells.size());
    reached_from[start] = start;
    std::vector<std::size_t> open{start};
    while (!open.empty()) {
        const std::size_t cell = open.back();
        open.pop_back();
        for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
            const LoopJunction& junction = mesh.junctions[j];
            if (j == without || open_junction[j] == 0 ||
                (junction.from != cell && junction.to != cell)) {
                continue;
            }
            const std::size_t other = junction.from == cell ? junction.to : junction.from;
            if (!reached_from[other]) {
                reached_from[other] = cell;
                open.push_back(other);
            }
        }
    }
    return reached_from;
}

// A cell of the circuit through which water flows at steady state, if there is one: the core, a
// water source, or a cell on a closed path; else the pressure boundary.
std::size_t moving_cell(const LoopMesh& mesh, std::size_t circuit, const std::vector<char>& open) {
    if (mesh.has_core() && mesh.cells[mesh.core].circuit == circuit) {
        return mesh.core;
    }
    for (const LoopSource& source : mesh.sources) {
        const LoopJunction& junction = mesh.junctions[source.junction];
        if (mesh.circuit_of(junction) == circuit) {
            return junction.from;
        }
    }
    for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
        const LoopJunction& junction = mesh.junctions[j];
        if (open[j] != 0 && mesh.circuit_of(junction) == circuit &&
            reach(mesh, junction.from, open, j)[junction.to]) {
            return junction.from;
        }
    }
    return mesh.circuits[circuit].boundary;
}

// Whether any water source lies among the cells reached, or among those not.
bool holds_source(const LoopMesh& mesh, std::size_t circuit, const Reached& reached, bool inside) {
    return std::ranges::any_of(mesh.sources, [&](const LoopSource& source) {
        const std::size_t cell = mesh.junctions[source.junction].from;
        return mesh.cells[cell].circuit == circuit && reached[cell].has_value() == inside;
    });
}

// TM §17.8, water at rest: marks the cells of every branch of a circuit that joins the rest at one
// open junction. The water of a source flows through such a junction to the pressure boundary.
std::expected<void, std::string> mark_branches(const LoopNetwork& network, std::size_t circuit,
                                               LoopMesh& mesh) {
    const std::vector<char> open = open_junctions(mesh, steady_openings(mesh));
    const std::size_t start = moving_cell(mesh, circuit, open);
    // On a branch without a closed path the way from the start is the only one.
    const Reached way = reach(mesh, start, open);
    for (std::size_t bridge = 0; bridge < mesh.junctions.size(); ++bridge) {
        const LoopJunction& junction = mesh.junctions[bridge];
        if (open[bridge] == 0 || mesh.circuit_of(junction) != circuit) {
            continue;
        }
        const Reached reached = reach(mesh, start, open, bridge);
        const bool drains = !reached[mesh.circuits[circuit].boundary];
        if (holds_source(mesh, circuit, reached, drains)) {
            continue;
        }
        const auto beyond = [&](std::size_t cell) {
            return mesh.cells[cell].circuit == circuit && !reached[cell];
        };
        std::size_t cells = 0;
        for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
            if (beyond(cell)) {
                ++cells;
                mesh.cells[cell].hangs_on = way[cell];
            }
        }
        if (cells == 0) {
            continue;
        }
        std::size_t borders = 0;
        for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
            const LoopJunction& own = mesh.junctions[j];
            borders += open[j] != 0 && beyond(own.from) && beyond(own.to) ? 1U : 0U;
        }
        if (borders >= cells) {
            const std::size_t inner = reached[junction.from] ? junction.to : junction.from;
            return std::unexpected(std::format(
                "the part of the loop behind component {} joins the rest at one place and "
                "contains a closed path of its own, which has no steady temperature",
                network.components[mesh.cells[inner].component].name));
        }
    }
    return {};
}

// Water that stands in a running pump, at heaters or beside a colder secondary side changes its
// temperature without end. Beside a heat connection it takes the temperature across; where the
// water stands on both sides, only one of them does.
std::expected<void, std::string> check_rest(const LoopNetwork& network,
                                            std::span<const std::size_t> at_rest, LoopMesh& mesh) {
    for (const LoopCell& cell : mesh.cells) {
        if (!cell.hangs_on) {
            continue;
        }
        const Component& component = network.components[cell.component];
        const bool pump = std::holds_alternative<Pump>(component.data) &&
                          !std::ranges::contains(at_rest, cell.component);
        const bool heated = cell.heat_w > 0.0;
        if (pump || heated || std::holds_alternative<SteamGenerator>(component.data)) {
            const std::string_view other = heated ? "heated pipe" : "steam generator";
            return std::unexpected(std::format(
                "{} {} lies on a branch that joins the rest at one place, so no water flows "
                "through it at steady state and its temperature would not settle",
                pump ? "pump" : other, component.name));
        }
    }
    for (const HeatLink& link : mesh.heat_links) {
        LoopCell& from = mesh.cells[link.from];
        LoopCell& to = mesh.cells[link.to];
        if (to.hangs_on) {
            to.heated_at_rest = true;
        } else if (from.hangs_on) {
            from.heated_at_rest = true;
        }
    }
    return {};
}

// Where the pressurizer takes its spray from.
void find_spray_legs(const LoopNetwork& network, LoopMesh& mesh) {
    const auto* vessel =
        std::get_if<Pressurizer>(&network.components[mesh.cells[mesh.boundary].component].data);
    if (vessel == nullptr) {
        return;
    }
    for (const std::string& name : vessel->spray_from) {
        const auto pipe =
            static_cast<std::size_t>(std::ranges::find(network.components, name, &Component::name) -
                                     network.components.begin());
        const std::size_t cell = mesh.first_cell[pipe + 1] - 1;
        // The border before the last cell; of a pipe of one cell the connection at its inlet.
        const auto inlet =
            std::ranges::find_if(network.connections, [pipe](const Connection& connection) {
                return connection.to.component == pipe && connection.to.kind == EndKind::inlet;
            });
        std::size_t junction = static_cast<std::size_t>(inlet - network.connections.begin());
        if (cell != mesh.first_cell[pipe]) {
            const auto border =
                std::ranges::find_if(mesh.junctions, [cell](const LoopJunction& own) {
                    return own.from == cell - 1 && own.to == cell;
                });
            junction = static_cast<std::size_t>(border - mesh.junctions.begin());
        }
        mesh.spray_legs.push_back({.cell = cell, .junction = junction});
    }
}

// Where the charging flow enters and the letdown leaves.
std::expected<void, std::string> find_charging(const LoopNetwork& network, LoopMesh& mesh) {
    if (!network.charging) {
        return {};
    }
    const auto pipe_of = [&network](const std::string& name) {
        return static_cast<std::size_t>(
            std::ranges::find(network.components, name, &Component::name) -
            network.components.begin());
    };
    mesh.charged = mesh.first_cell[pipe_of(network.charging->into) + 1] - 1;
    mesh.letdown = mesh.first_cell[pipe_of(network.charging->letdown_from)];
    for (const std::size_t cell : {*mesh.charged, *mesh.letdown}) {
        if (mesh.cells[cell].hangs_on) {
            return std::unexpected(std::format(
                "charging: pipe {} lies on a branch that joins the rest at one place, so no water "
                "flows through it at steady state",
                network.components[mesh.cells[cell].component].name));
        }
    }
    return {};
}

} // namespace

std::optional<std::size_t> cut_off(const LoopMesh& mesh, std::span<const double> opening) {
    if (std::ranges::all_of(opening, [](double own) { return own > 0.0; })) {
        return std::nullopt;
    }
    const std::vector<char> open = open_junctions(mesh, opening);
    for (std::size_t circuit = 0; circuit < mesh.circuits.size(); ++circuit) {
        const Reached joined = reach(mesh, mesh.circuits[circuit].boundary, open);
        for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
            if (mesh.cells[cell].circuit == circuit && !joined[cell]) {
                return mesh.cells[cell].component;
            }
        }
    }
    return std::nullopt;
}

std::string cut_off_message(const LoopNetwork& network, std::size_t component) {
    return std::format("closed valves cut off {} from the place that sets the pressure, so that "
                       "its water could not expand",
                       network.components[component].name);
}

std::expected<LoopMesh, std::string> make_loop_mesh(const LoopNetwork& network,
                                                    std::span<const std::size_t> at_rest) {
    LoopMesh mesh = Builder(network).build();
    for (LoopPump& pump : mesh.pumps) {
        pump.drives_core = mesh.has_core() && mesh.circuit_of(mesh.junctions[pump.junction]) == 0 &&
                           std::get<Pump>(network.components[pump.component].data).drives_core_flow;
    }
    if (const std::optional<std::size_t> component = cut_off(mesh, steady_openings(mesh))) {
        return std::unexpected(cut_off_message(network, *component));
    }
    for (std::size_t circuit = 0; circuit < mesh.circuits.size(); ++circuit) {
        std::expected<void, std::string> marked = mark_branches(network, circuit, mesh);
        if (!marked) {
            return std::unexpected(std::move(marked.error()));
        }
    }
    if (std::expected<void, std::string> rests = check_rest(network, at_rest, mesh); !rests) {
        return std::unexpected(std::move(rests.error()));
    }
    find_spray_legs(network, mesh);
    if (std::expected<void, std::string> found = find_charging(network, mesh); !found) {
        return std::unexpected(std::move(found.error()));
    }
    return mesh;
}

std::vector<std::string> pump_names(const LoopNetwork& network) {
    std::vector<std::string> names;
    for (const Connection& connection : network.connections) {
        const Component& component = network.components[connection.from.component];
        if (std::holds_alternative<Pump>(component.data)) {
            names.push_back(component.name);
        }
    }
    return names;
}

} // namespace nts::plant
