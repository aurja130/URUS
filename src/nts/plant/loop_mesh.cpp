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
#include <string>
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
        for (std::size_t c = 0; c < network_.components.size(); ++c) {
            mesh_.first_cell.push_back(mesh_.cells.size());
            std::visit([this, c](const auto& data) { add_cells(c, data); },
                       network_.components[c].data);
            add_walls(c);
        }
        mesh_.first_cell.push_back(mesh_.cells.size());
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
                                       .elevation_m = elevation,
                                       .conductance_w_per_k = conductance,
                                       .volume_m3 = volume_m3 * count_of(component),
                                       .hangs_on = std::nullopt,
                                       .mixing_plane = false});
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
                                       .pump = std::nullopt});
    }

    void add_cells(std::size_t c, const Pipe& pipe) {
        const double rise = pipe.outlet_elevation_m - pipe.inlet_elevation_m;
        const HalfCell half = half_cell(c, pipe);
        const double volume = pipe.length_m * pipe.flow_area_m2 / static_cast<double>(pipe.cells);
        for (std::size_t k = 0; k < pipe.cells; ++k) {
            add_cell(c, pipe.inlet_elevation_m + (middle_of(k, pipe.cells) * rise), volume);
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
                                           .pump = std::nullopt});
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
    void add_cells(std::size_t c, const PressureBoundary& /*boundary*/) {
        mesh_.boundary = mesh_.cells.size();
        add_cell(c, 0.0, 0.0); // the elevation of its connection, set there
    }
    // To the loop's balances the same: a cell whose pressure is given.
    void add_cells(std::size_t c, const Pressurizer& /*vessel*/) {
        add_cells(c, PressureBoundary{});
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
        if (from.cell == mesh_.boundary || to.cell == mesh_.boundary) {
            mesh_.cells[mesh_.boundary].elevation_m = *elevation;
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
        std::optional<std::size_t> pump;
        if (std::holds_alternative<Pump>(network_.components[connection.from.component].data)) {
            pump = mesh_.pumps.size();
            mesh_.pumps.push_back(
                LoopPump{.component = connection.from.component, .junction = junction});
        }
        mesh_.junctions.push_back(
            LoopJunction{.from = from.cell,
                         .to = to.cell,
                         .elevation_m = *elevation,
                         .from_loss = from.half.loss,
                         .to_loss = to.half.loss,
                         .inertia_per_m = from.half.inertia_per_m + to.half.inertia_per_m,
                         .pump = pump});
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
    std::vector<LoopJunction> inside_;
    std::vector<MixingPlane> planes_;
};

// The cells reached from the core without the junction `without`, each with the cell it was
// reached from.
std::vector<std::optional<std::size_t>> reach(const LoopMesh& mesh, std::size_t without) {
    std::vector<std::optional<std::size_t>> reached_from(mesh.cells.size());
    reached_from[mesh.core] = mesh.core;
    std::vector<std::size_t> open{mesh.core};
    while (!open.empty()) {
        const std::size_t cell = open.back();
        open.pop_back();
        for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
            const LoopJunction& junction = mesh.junctions[j];
            if (j == without || (junction.from != cell && junction.to != cell)) {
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

// TM §17.8, water at rest: marks the cells of every branch that joins the rest at one junction.
std::expected<void, std::string> mark_branches(const LoopNetwork& network, LoopMesh& mesh) {
    // On a branch without a closed path the way from the core is the only one.
    const std::vector<std::optional<std::size_t>> way = reach(mesh, mesh.junctions.size());
    for (std::size_t bridge = 0; bridge < mesh.junctions.size(); ++bridge) {
        const std::vector<std::optional<std::size_t>> reached = reach(mesh, bridge);
        std::size_t cells = 0;
        for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
            if (!reached[cell]) {
                ++cells;
                mesh.cells[cell].hangs_on = way[cell];
            }
        }
        if (cells == 0) {
            continue;
        }
        const auto borders = static_cast<std::size_t>(
            std::ranges::count_if(mesh.junctions, [&reached](const LoopJunction& junction) {
                return !reached[junction.from] && !reached[junction.to];
            }));
        if (borders >= cells) {
            const LoopJunction& junction = mesh.junctions[bridge];
            const std::size_t inner = reached[junction.from] ? junction.to : junction.from;
            return std::unexpected(std::format(
                "the part of the loop behind component {} joins the rest at one place and "
                "contains a closed path of its own, which has no steady temperature",
                network.components[mesh.cells[inner].component].name));
        }
    }
    // Water that stands in a running pump or beside a colder secondary side changes its temperature
    // without end.
    for (const LoopCell& cell : mesh.cells) {
        const Component& component = network.components[cell.component];
        const bool pump = std::holds_alternative<Pump>(component.data);
        if (cell.hangs_on && (pump || std::holds_alternative<SteamGenerator>(component.data))) {
            return std::unexpected(std::format(
                "{} {} lies on a branch that joins the rest at one place, so no water flows "
                "through it at steady state and its temperature would not settle",
                pump ? "pump" : "steam generator", component.name));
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

std::expected<LoopMesh, std::string> make_loop_mesh(const LoopNetwork& network) {
    LoopMesh mesh = Builder(network).build();
    std::expected<void, std::string> marked = mark_branches(network, mesh);
    if (!marked) {
        return std::unexpected(std::move(marked.error()));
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
