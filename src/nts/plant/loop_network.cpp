// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/loop_network.hpp"

#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace nts::plant {

namespace {

template <typename Data> bool holds(const Component& component) {
    return std::holds_alternative<Data>(component.data);
}

bool has_through_flow(const Component& component) {
    return !holds<Plenum>(component) && !holds<PressureBoundary>(component) &&
           !holds<Pressurizer>(component);
}

std::string_view end_name(EndKind kind) {
    switch (kind) {
    case EndKind::inlet:
        return "inlet";
    case EndKind::outlet:
        return "outlet";
    case EndKind::side:
        return "side";
    case EndKind::volume:
        return "volume";
    }
    std::unreachable();
}

// ----- The geometry of one component --------------------------------------------------------

std::optional<std::string> geometry_problem(const Pipe& pipe) {
    const double rise = std::abs(pipe.outlet_elevation_m - pipe.inlet_elevation_m);
    if (pipe.length_m < rise - elevation_tolerance_m) {
        return std::format("length {} m is shorter than the {} m between inlet_elevation and "
                           "outlet_elevation",
                           pipe.length_m, rise);
    }
    return std::nullopt;
}

std::optional<std::string> geometry_problem(const Plenum& plenum) {
    if (plenum.bottom_elevation_m >= plenum.top_elevation_m) {
        return std::format("bottom_elevation {} m is not below top_elevation {} m",
                           plenum.bottom_elevation_m, plenum.top_elevation_m);
    }
    return std::nullopt;
}

std::optional<std::string> geometry_problem(const SteamGenerator& generator) {
    if (generator.nozzle_elevation_m > generator.tube_sheet_elevation_m ||
        generator.tube_sheet_elevation_m >= generator.tube_top_elevation_m) {
        return std::format("the heights do not rise from nozzle_elevation {} m over "
                           "tube_sheet_elevation {} m to tube_top_elevation {} m",
                           generator.nozzle_elevation_m, generator.tube_sheet_elevation_m,
                           generator.tube_top_elevation_m);
    }
    const double climb = 2.0 * (generator.tube_top_elevation_m - generator.tube_sheet_elevation_m);
    if (generator.tube_length_m < climb - elevation_tolerance_m) {
        return std::format("tube_length {} m is shorter than the {} m from the tube sheet to the "
                           "top and back",
                           generator.tube_length_m, climb);
    }
    return std::nullopt;
}

std::optional<std::string> relief_tank_problem(const Pressurizer& vessel, const ReliefTank& tank) {
    if (vessel.relief_valves.capacity == 0.0 && vessel.safety_valves.capacity == 0.0) {
        return "relief_tank is given, but no valve lets steam into it";
    }
    if (tank.water_volume_m3 >= tank.volume_m3) {
        return std::format("relief_tank: water_volume {} m^3 is not below volume {} m^3",
                           tank.water_volume_m3, tank.volume_m3);
    }
    const auto vapour = th::saturation_pressure_at(tank.temperature_k);
    if (!vapour) {
        return "relief_tank: " + vapour.error().message;
    }
    if (tank.pressure_pa <= *vapour) {
        return std::format("relief_tank: pressure {} Pa is not above that of the vapour, {} Pa",
                           tank.pressure_pa, *vapour);
    }
    if (tank.rupture_pressure_pa <= tank.pressure_pa) {
        return std::format("relief_tank: rupture_pressure {} Pa is not above pressure {} Pa",
                           tank.rupture_pressure_pa, tank.pressure_pa);
    }
    return std::nullopt;
}

// The heaters work as the pressure falls, the others as it rises.
std::optional<std::string> geometry_problem(const Pressurizer& vessel) {
    if (vessel.water_volume_m3 >= vessel.volume_m3) {
        return std::format("water_volume {} m^3 is not below volume {} m^3", vessel.water_volume_m3,
                           vessel.volume_m3);
    }
    struct Device {
        std::string_view name;
        const PressureRamp* ramp;
        bool heats;
    };
    for (const Device& device :
         {Device{
              .name = "proportional_heaters", .ramp = &vessel.proportional_heaters, .heats = true},
          Device{.name = "backup_heaters", .ramp = &vessel.backup_heaters, .heats = true},
          Device{.name = "spray", .ramp = &vessel.spray, .heats = false},
          Device{.name = "relief_valves", .ramp = &vessel.relief_valves, .heats = false},
          Device{.name = "safety_valves", .ramp = &vessel.safety_valves, .heats = false}}) {
        const PressureRamp& ramp = *device.ramp;
        const double rise = ramp.full_at_pa - ramp.none_at_pa;
        if (ramp.capacity > 0.0 && (device.heats ? rise >= 0.0 : rise <= 0.0)) {
            return std::format("{}: full_at {} Pa is not {} none_at {} Pa", device.name,
                               ramp.full_at_pa, device.heats ? "below" : "above", ramp.none_at_pa);
        }
    }
    return vessel.relief_tank ? relief_tank_problem(vessel, *vessel.relief_tank) : std::nullopt;
}

template <typename Data> std::optional<std::string> geometry_problem(const Data& /*data*/) {
    return std::nullopt;
}

// Per component, whether its own geometry is in order.
std::vector<char> check_components(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    std::vector<char> sound(network.components.size(), 1);
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        std::optional<std::string> problem = std::visit(
            [](const auto& data) { return geometry_problem(data); }, network.components[c].data);
        if (problem) {
            sound[c] = 0;
            faults.push_back(NetworkFault{
                .component = c, .connection = std::nullopt, .message = std::move(*problem)});
        }
    }
    return sound;
}

// ----- The number of each kind --------------------------------------------------------------

template <typename Data> std::size_t number_of(const LoopNetwork& network) {
    return static_cast<std::size_t>(std::ranges::count_if(network.components, holds<Data>));
}

void check_numbers(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    const auto add = [&faults](std::string message) {
        faults.push_back(NetworkFault{
            .component = std::nullopt, .connection = std::nullopt, .message = std::move(message)});
    };
    if (const std::size_t cores = number_of<Core>(network); cores != 1) {
        add(std::format("{} components of kind core; exactly one is required", cores));
    }
    if (const std::size_t boundaries =
            number_of<PressureBoundary>(network) + number_of<Pressurizer>(network);
        boundaries != 1) {
        add(std::format("{} components of kind pressure_boundary or pressurizer; exactly one is "
                        "required",
                        boundaries));
    }
    if (number_of<SteamGenerator>(network) == 0) {
        add("no component of kind steam_generator; at least one is required");
    }
    if (number_of<Pump>(network) == 0) {
        add("no component of kind pump; at least one is required");
    }
}

// ----- The connections ----------------------------------------------------------------------

// The height of an end; not set at a volume, which takes a connection at any height it spans, and
// at the outlet of a core of unknown length.
std::optional<double> end_elevation(const Component& component, EndKind kind) {
    if (const Pipe* pipe = std::get_if<Pipe>(&component.data)) {
        const double rise = pipe->outlet_elevation_m - pipe->inlet_elevation_m;
        switch (kind) {
        case EndKind::inlet:
            return pipe->inlet_elevation_m;
        case EndKind::outlet:
            return pipe->outlet_elevation_m;
        default:
            // Without a side position the component is at fault, not the height.
            return pipe->side_position
                       ? std::optional(pipe->inlet_elevation_m + (*pipe->side_position * rise))
                       : std::nullopt;
        }
    }
    if (const auto* generator = std::get_if<SteamGenerator>(&component.data)) {
        return generator->nozzle_elevation_m;
    }
    if (const Pump* pump = std::get_if<Pump>(&component.data)) {
        return pump->elevation_m;
    }
    if (const Core* core = std::get_if<Core>(&component.data)) {
        return kind == EndKind::inlet ? std::optional(0.0) : core->outlet_elevation_m;
    }
    return std::nullopt;
}

// `height`, the elevation of the other end, against the span of `component` when it is a plenum.
std::optional<std::string> outside_plenum(const Component& component, double height) {
    const Plenum* plenum = std::get_if<Plenum>(&component.data);
    if (plenum == nullptr || (height >= plenum->bottom_elevation_m - elevation_tolerance_m &&
                              height <= plenum->top_elevation_m + elevation_tolerance_m)) {
        return std::nullopt;
    }
    return std::format("the connection lies at {} m, outside plenum {} from {} m to {} m", height,
                       component.name, plenum->bottom_elevation_m, plenum->top_elevation_m);
}

std::optional<std::string> height_problem(const LoopNetwork& network,
                                          const Connection& connection) {
    const Component& from = network.components[connection.from.component];
    const Component& to = network.components[connection.to.component];
    const std::optional<double> from_height = end_elevation(from, connection.from.kind);
    const std::optional<double> to_height = end_elevation(to, connection.to.kind);
    if (from_height && to_height) {
        if (std::abs(*from_height - *to_height) > elevation_tolerance_m) {
            return std::format("{} lies at {} m and {} at {} m", to_text(network, connection.from),
                               *from_height, to_text(network, connection.to), *to_height);
        }
        return std::nullopt;
    }
    if (from_height) {
        return outside_plenum(to, *from_height);
    }
    return to_height ? outside_plenum(from, *to_height) : std::nullopt;
}

// The connection carries the inertia and the losses of the components beside it, which a volume, a
// pump and a pressure boundary do not have.
bool has_length(const Component& component) {
    return holds<Pipe>(component) || holds<SteamGenerator>(component) || holds<Core>(component);
}

// Several parallel components may share one plenum or one place at the side of a pipe.
bool takes_any_count(const ComponentEnd& end, const Component& component) {
    return holds<Plenum>(component) || end.kind == EndKind::side;
}

// The first broken rule of a connection, so that one mistake gives one fault. Without
// `heights_known`, the geometry of a component beside it is at fault already, and the heights are
// not compared.
std::optional<std::string> connection_problem(const LoopNetwork& network,
                                              const Connection& connection, bool heights_known) {
    const Component& from = network.components[connection.from.component];
    const Component& to = network.components[connection.to.component];
    if (connection.from.kind == EndKind::inlet) {
        return std::format("from names {}; an inlet belongs in to",
                           to_text(network, connection.from));
    }
    if (connection.to.kind == EndKind::outlet) {
        return std::format("to names {}; an outlet belongs in from",
                           to_text(network, connection.to));
    }
    if (!has_length(from) && !has_length(to)) {
        return std::format("{} and {} are joined directly; one end must be a pipe, a steam "
                           "generator or the core",
                           from.name, to.name);
    }
    if (from.count != to.count && !takes_any_count(connection.from, from) &&
        !takes_any_count(connection.to, to)) {
        return std::format("{} stands for {} and {} for {} in parallel; the numbers may differ "
                           "only at a plenum or a side",
                           from.name, from.count, to.name, to.count);
    }
    return heights_known ? height_problem(network, connection) : std::nullopt;
}

void check_connections(const LoopNetwork& network, const std::vector<char>& sound,
                       std::vector<NetworkFault>& faults) {
    for (std::size_t n = 0; n < network.connections.size(); ++n) {
        const Connection& connection = network.connections[n];
        std::optional<std::string> problem = connection_problem(
            network, connection,
            sound[connection.from.component] != 0 && sound[connection.to.component] != 0);
        if (problem) {
            faults.push_back(NetworkFault{
                .component = std::nullopt, .connection = n, .message = std::move(*problem)});
        }
    }
}

// ----- The ends of the components -----------------------------------------------------------

std::size_t uses_of(const LoopNetwork& network, std::size_t component, EndKind kind) {
    std::size_t uses = 0;
    for (const Connection& connection : network.connections) {
        for (const ComponentEnd& end : {connection.from, connection.to}) {
            uses += end.component == component && end.kind == kind ? 1U : 0U;
        }
    }
    return uses;
}

void check_ends(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const Component& component = network.components[c];
        const auto add = [&faults, c](std::string message) {
            faults.push_back(NetworkFault{
                .component = c, .connection = std::nullopt, .message = std::move(message)});
        };
        const auto expect_once = [&](EndKind kind) {
            if (const std::size_t uses = uses_of(network, c, kind); uses != 1) {
                add(kind == EndKind::volume
                        ? std::format("connected {} times instead of once", uses)
                        : std::format("{} connected {} times instead of once", end_name(kind),
                                      uses));
            }
        };
        if (has_through_flow(component)) {
            expect_once(EndKind::inlet);
            expect_once(EndKind::outlet);
        } else if (holds<PressureBoundary>(component) || holds<Pressurizer>(component)) {
            expect_once(EndKind::volume);
        }
        if (const Pipe* pipe = std::get_if<Pipe>(&component.data)) {
            const bool used = uses_of(network, c, EndKind::side) > 0;
            if (used && !pipe->side_position) {
                add("side_position is required; a connection uses the side end");
            } else if (!used && pipe->side_position) {
                add("side_position is given, but no connection uses the side end");
            }
        }
    }
}

// ----- The paths ----------------------------------------------------------------------------

// The components that a walk from `start` along the connections reaches; `start` itself only when
// the walk comes back to it. With `both_ways` the connections are walked in either direction.
std::vector<char> reached_from(const LoopNetwork& network, std::size_t start, bool both_ways) {
    std::vector<char> reached(network.components.size(), 0);
    std::vector<std::size_t> open{start};
    while (!open.empty()) {
        const std::size_t at = open.back();
        open.pop_back();
        const auto visit = [&](std::size_t next) {
            if (reached[next] == 0) {
                reached[next] = 1;
                open.push_back(next);
            }
        };
        for (const Connection& connection : network.connections) {
            if (connection.from.component == at) {
                visit(connection.to.component);
            }
            if (both_ways && connection.to.component == at) {
                visit(connection.from.component);
            }
        }
    }
    return reached;
}

// The core lies on a closed path, and every other component hangs together with it.
void check_paths(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    const auto core = static_cast<std::size_t>(
        std::ranges::find_if(network.components, holds<Core>) - network.components.begin());
    if (reached_from(network, core, false)[core] == 0) {
        faults.push_back(
            NetworkFault{.component = core,
                         .connection = std::nullopt,
                         .message = "no path leads from its outlet back to its inlet"});
    }
    const std::vector<char> attached = reached_from(network, core, true);
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        if (c != core && attached[c] == 0) {
            faults.push_back(NetworkFault{.component = c,
                                          .connection = std::nullopt,
                                          .message = "not joined to the core by any path"});
        }
    }
}

} // namespace

std::string to_text(const LoopNetwork& network, const ComponentEnd& end) {
    const std::string& name = network.components[end.component].name;
    return end.kind == EndKind::volume ? name : std::format("{}.{}", name, end_name(end.kind));
}

std::expected<ComponentEnd, std::string> find_end(std::span<const Component> components,
                                                  std::string_view text) {
    const std::size_t dot = text.find('.');
    const std::string_view name = text.substr(0, dot);
    const auto found = std::ranges::find(components, name, &Component::name);
    if (found == components.end()) {
        return std::unexpected(std::format("'{}': there is no component '{}'", text, name));
    }
    const auto index = static_cast<std::size_t>(found - components.begin());
    if (!has_through_flow(*found)) {
        if (dot != std::string_view::npos) {
            return std::unexpected(
                std::format("'{}': {} has no ends; write its name alone", text, name));
        }
        return ComponentEnd{.component = index, .kind = EndKind::volume};
    }
    const std::string_view end = dot == std::string_view::npos ? "" : text.substr(dot + 1);
    if (end == "inlet") {
        return ComponentEnd{.component = index, .kind = EndKind::inlet};
    }
    if (end == "outlet") {
        return ComponentEnd{.component = index, .kind = EndKind::outlet};
    }
    if (end == "side" && holds<Pipe>(*found)) {
        return ComponentEnd{.component = index, .kind = EndKind::side};
    }
    return std::unexpected(
        std::format("'{}': the ends of {} are {}", text, name,
                    holds<Pipe>(*found) ? "inlet, outlet and side" : "inlet and outlet"));
}

namespace {

// What is wrong with the sectors of the plenum `c`: every loop is connected to it once.
std::optional<std::string> sector_problem(const LoopNetwork& network, std::size_t c,
                                          const Sectors& sectors) {
    if (network.components[c].count != 1) {
        return "a plenum with sectors stands for one";
    }
    bool beside_core = false;
    std::vector<std::string_view> connected; // the names across each connection of the plenum
    for (const Connection& connection : network.connections) {
        for (const auto& [own, other] : {std::pair{connection.from, connection.to},
                                         std::pair{connection.to, connection.from}}) {
            if (own.component == c) {
                connected.emplace_back(network.components[other.component].name);
                beside_core = beside_core || holds<Core>(network.components[other.component]);
            }
        }
    }
    if (!beside_core) {
        return "a plenum with sectors borders the core";
    }
    for (std::size_t n = 0; n < sectors.component.size(); ++n) {
        const std::string& name = sectors.component[n];
        const auto loop = std::ranges::find(network.components, name, &Component::name);
        if (loop == network.components.end() || holds<Core>(*loop)) {
            return std::format("sectors: '{}' is not a loop's component", name);
        }
        if (std::ranges::count(sectors.component, name) != 1) {
            return std::format("sectors: {} is named more than once", name);
        }
        if (const auto times = std::ranges::count(connected, name); times != 1) {
            return std::format("sectors: {} is connected {} times to the plenum instead of once",
                               name, times);
        }
        if (loop->count != 1 && sectors.component.size() != 1) {
            return std::format("sectors: {} stands for {} loops, which have no direction of their "
                               "own beside others",
                               name, loop->count);
        }
    }
    return std::nullopt;
}

void check_sectors(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const Plenum* plenum = std::get_if<Plenum>(&network.components[c].data);
        if (plenum == nullptr || !plenum->sectors) {
            continue;
        }
        if (std::optional<std::string> problem = sector_problem(network, c, *plenum->sectors)) {
            faults.push_back(NetworkFault{
                .component = c, .connection = std::nullopt, .message = std::move(*problem)});
        }
    }
}

// The pipes a pressurizer sprays from: each there and named once.
void check_spray(const LoopNetwork& network, std::vector<NetworkFault>& faults) {
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const auto* vessel = std::get_if<Pressurizer>(&network.components[c].data);
        if (vessel == nullptr) {
            continue;
        }
        for (auto name = vessel->spray_from.begin(); name != vessel->spray_from.end(); ++name) {
            const auto pipe = std::ranges::find(network.components, *name, &Component::name);
            std::string problem;
            if (pipe == network.components.end() || !holds<Pipe>(*pipe)) {
                problem = std::format("spray: '{}' is not a pipe of the plant", *name);
            } else if (std::find(vessel->spray_from.begin(), name, *name) != name) {
                problem = std::format("spray: {} is named more than once", *name);
            }
            if (!problem.empty()) {
                faults.push_back(NetworkFault{
                    .component = c, .connection = std::nullopt, .message = std::move(problem)});
                break;
            }
        }
    }
}

} // namespace

std::vector<NetworkFault> check_network(const LoopNetwork& network) {
    std::vector<NetworkFault> faults;
    const std::vector<char> sound = check_components(network, faults);
    check_numbers(network, faults);
    const std::size_t before_ends = faults.size();
    check_connections(network, sound, faults);
    check_ends(network, faults);
    if (faults.size() == before_ends && number_of<Core>(network) == 1) {
        check_paths(network, faults);
    }
    check_sectors(network, faults);
    check_spray(network, faults);
    return faults;
}

} // namespace nts::plant
