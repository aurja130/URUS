// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The steady primary loop against tools/references/primary_loop.py, which solves the equations of
// TM §17 by nested roots around the ring (milestone 4 plan §5): the merged Zion loop with its upper
// head, two unequal loops, one loop running backwards through a pump at rest, and natural
// circulation; four loops against the merged one, steady and in time, its pumps running and
// tripped; a stopped pump; and Zion's pump speed.

#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module

constexpr double verification_tolerance = 1.0e-12;
constexpr double agreement = 1.0e-9; // plan §5, steady loop and four loops as one

// One case of the reference: object -> member -> values in the order of their index.
class ReferenceCase {
public:
    explicit ReferenceCase(const std::string& name,
                           const std::string& path = NTS_PRIMARY_LOOP_REFERENCE) {
        std::ifstream file(path);
        std::string line;
        std::getline(file, line);
        EXPECT_EQ(line, "case,object,member,index,value");
        while (std::getline(file, line)) {
            std::istringstream fields(line);
            std::string own;
            std::string object;
            std::string member;
            std::string index;
            std::string value;
            std::getline(fields, own, ',');
            std::getline(fields, object, ',');
            std::getline(fields, member, ',');
            std::getline(fields, index, ',');
            std::getline(fields, value);
            if (own != name) {
                continue;
            }
            if (!values_.contains(object)) {
                objects_.push_back(object);
            }
            std::vector<std::string>& row = values_[object][member];
            EXPECT_EQ(index, std::to_string(row.size())) << line;
            row.push_back(value);
        }
        EXPECT_FALSE(objects_.empty()) << name;
    }

    [[nodiscard]] bool has(const std::string& object, const std::string& member) const {
        return values_.contains(object) && values_.at(object).contains(member);
    }
    [[nodiscard]] const std::vector<std::string>& texts(const std::string& object,
                                                        const std::string& member) const {
        return values_.at(object).at(member);
    }
    [[nodiscard]] std::vector<double> numbers(const std::string& object,
                                              const std::string& member) const {
        std::vector<double> result;
        for (const std::string& text : texts(object, member)) {
            double value = 0.0;
            const auto read = std::from_chars(text.data(), text.data() + text.size(), value);
            EXPECT_EQ(read.ptr, text.data() + text.size()) << text;
            result.push_back(value);
        }
        return result;
    }
    [[nodiscard]] double number(const std::string& object, const std::string& member) const {
        return numbers(object, member).front();
    }
    [[nodiscard]] std::size_t integer(const std::string& object, const std::string& member) const {
        return static_cast<std::size_t>(number(object, member));
    }

    [[nodiscard]] LoopNetwork network() const {
        LoopNetwork result;
        for (const std::string& object : objects_) {
            if (has(object, "kind")) {
                result.components.push_back(Component{
                    .name = object, .count = integer(object, "count"), .data = data(object)});
            }
        }
        const std::vector<std::string>& from = texts("connections", "from");
        const std::vector<std::string>& to = texts("connections", "to");
        for (std::size_t n = 0; n < from.size(); ++n) {
            result.connections.push_back(
                Connection{.from = find_end(result.components, from[n]).value(),
                           .to = find_end(result.components, to[n]).value()});
        }
        for (const std::string& object : objects_) {
            if (object.starts_with("heat/")) {
                const auto pipe = [&](const char* member) {
                    return static_cast<std::size_t>(std::ranges::find(result.components,
                                                                      texts(object, member).front(),
                                                                      &Component::name) -
                                                    result.components.begin());
                };
                result.heat_connections.push_back(
                    HeatConnection{.name = object,
                                   .from = pipe("from"),
                                   .to = pipe("to"),
                                   .conductance_w_per_k = number(object, "conductance")});
            }
        }
        EXPECT_TRUE(check_network(result).empty());
        return result;
    }

    // Components of `network` whose pumps stand still.
    [[nodiscard]] std::vector<std::size_t> pumps_at_rest(const LoopNetwork& network) const {
        std::vector<std::size_t> result;
        for (std::size_t c = 0; c < network.components.size(); ++c) {
            if (has("at_rest/" + network.components[c].name, "speed")) {
                result.push_back(c);
            }
        }
        return result;
    }

    // With a loss of the core: its weight at the mean enthalpy, and the loss on the inlet's
    // density.
    [[nodiscard]] CoreFunction circulating_core() const {
        const SteadyCore given = core();
        const double height = number("core_state", "heated_length");
        const double loss = has("core_state", "loss") ? number("core_state", "loss") : 0.0;
        return [given, height,
                loss](const CoreInlet& enters) -> std::expected<CoreAnswer, std::string> {
            const double flow = enters.flow_kg_per_s;
            const double inlet = enters.enthalpy_j_per_kg;
            const double rise = given.heat_w / flow;
            const auto mean = loop_water(given.system_pressure_pa, inlet + (0.5 * rise));
            const auto cold = loop_water(given.system_pressure_pa, inlet);
            if (!mean || !cold) {
                return std::unexpected(std::string("the core's water is not liquid"));
            }
            return CoreAnswer{.outlet_flow_kg_per_s = flow,
                              .outlet_enthalpy_j_per_kg = inlet + rise,
                              .pressure_drop_pa =
                                  (mean->density_kg_per_m3 * loop_gravity_m_per_s2 * height) +
                                  (loss * flow * std::abs(flow) / cold->density_kg_per_m3)};
        };
    }

    [[nodiscard]] SteadyCore core() const {
        SteadyCore::Streams streams;
        if (has("core_streams", "x")) {
            const std::vector<double> x = numbers("core_streams", "x");
            const std::vector<double> y = numbers("core_streams", "y");
            const std::vector<double> heat = numbers("core_streams", "heat");
            streams.flow_kg_per_s = numbers("core_streams", "flow");
            for (std::size_t c = 0; c < x.size(); ++c) {
                streams.place.push_back({.x = x[c], .y = y[c]});
                streams.gain_j_per_kg.push_back(heat[c] / streams.flow_kg_per_s[c]);
            }
        }
        return SteadyCore{.system_pressure_pa = number("core_state", "system_pressure"),
                          .inlet_enthalpy_j_per_kg = number("core_state", "inlet_enthalpy"),
                          .flow_kg_per_s = number("core_state", "flow"),
                          .heat_w = number("core_state", "heat"),
                          .pressure_drop_pa = number("core_state", "pressure_drop"),
                          .streams = std::move(streams)};
    }

private:
    [[nodiscard]] std::optional<Sectors> sectors(const std::string& object) const {
        if (!has(object, "mixing_width")) {
            return std::nullopt;
        }
        return Sectors{.component = texts(object, "component"),
                       .direction_degree = numbers(object, "direction"),
                       .mixing_width = number(object, "mixing_width")};
    }
    [[nodiscard]] std::vector<CurvePoint> branch(const std::string& object,
                                                 const std::string& member) const {
        const std::vector<double> flat = numbers(object, member);
        std::vector<CurvePoint> points;
        for (std::size_t n = 0; n + 1 < flat.size(); n += 2) {
            points.push_back({flat[n], flat[n + 1]});
        }
        return points;
    }
    [[nodiscard]] HomologousCurve curve(const std::string& object, const std::string& name) const {
        return HomologousCurve{.by_speed = branch(object, name + "/by_speed"),
                               .by_forward_flow = branch(object, name + "/by_forward_flow"),
                               .by_reversed_flow = branch(object, name + "/by_reversed_flow")};
    }
    [[nodiscard]] ComponentData data(const std::string& object) const {
        const std::string& kind = texts(object, "kind").front();
        const auto value = [&](const char* member) { return number(object, member); };
        if (kind == "pipe") {
            return Pipe{.length_m = value("length"),
                        .flow_area_m2 = value("flow_area"),
                        .loss_coefficient = value("loss_coefficient"),
                        .inlet_elevation_m = value("inlet_elevation"),
                        .outlet_elevation_m = value("outlet_elevation"),
                        .cells = integer(object, "cells"),
                        .side_position = has(object, "side_position")
                                             ? std::optional(value("side_position"))
                                             : std::nullopt};
        }
        if (kind == "plenum") {
            return Plenum{.volume_m3 = value("volume"),
                          .bottom_elevation_m = value("bottom_elevation"),
                          .top_elevation_m = value("top_elevation"),
                          .sectors = sectors(object)};
        }
        if (kind == "steam_generator") {
            return SteamGenerator{.tube_count = integer(object, "tube_count"),
                                  .tube_inner_diameter_m = value("tube_inner_diameter"),
                                  .tube_length_m = value("tube_length"),
                                  .tube_cells = integer(object, "tube_cells"),
                                  .inlet_plenum_volume_m3 = value("inlet_plenum_volume"),
                                  .outlet_plenum_volume_m3 = value("outlet_plenum_volume"),
                                  .loss_coefficient = value("loss_coefficient"),
                                  .conductance_w_per_k = value("conductance"),
                                  .nozzle_elevation_m = value("nozzle_elevation"),
                                  .tube_sheet_elevation_m = value("tube_sheet_elevation"),
                                  .tube_top_elevation_m = value("tube_top_elevation")};
        }
        if (kind == "pump") {
            return Pump{.elevation_m = value("elevation"),
                        .volume_m3 = value("volume"),
                        .rated_head_m = value("rated_head"),
                        .rated_flow_m3_per_s = value("rated_flow"),
                        .rated_speed_rad_per_s = value("rated_speed"),
                        .rated_torque_n_m = value("rated_torque"),
                        .rated_density_kg_per_m3 = value("rated_density"),
                        .inertia_kg_m2 = value("inertia"),
                        .head = curve(object, "head_curve"),
                        .torque = curve(object, "torque_curve"),
                        .drives_core_flow = !has(object, "drives_core_flow") ||
                                            number(object, "drives_core_flow") != 0.0};
        }
        if (kind == "valve") {
            return Valve{.elevation_m = value("elevation"),
                         .volume_m3 = value("volume"),
                         .flow_area_m2 = value("flow_area"),
                         .loss_coefficient = value("loss_coefficient"),
                         .opening = value("opening"),
                         .holds_temperature = has(object, "holds_temperature") &&
                                              number(object, "holds_temperature") != 0.0};
        }
        if (kind == "water_source") {
            return WaterSource{.flow_kg_per_s = value("flow"),
                               .enthalpy_j_per_kg = value("enthalpy")};
        }
        if (kind == "core") {
            Core core{.outlet_elevation_m = number("core_state", "heated_length")};
            if (has(object, "inlet_loss_coefficient")) {
                core.inlet_loss_coefficient = value("inlet_loss_coefficient");
                core.inlet_flow_area_m2 = value("inlet_flow_area");
            }
            return core;
        }
        EXPECT_EQ(kind, "pressure_boundary");
        PressureBoundary boundary{.insurge_enthalpy_j_per_kg = value("insurge_enthalpy")};
        if (has(object, "pressure")) {
            boundary.pressure_pa = value("pressure");
        }
        return boundary;
    }

    std::vector<std::string> objects_; // in the order of the file
    std::map<std::string, std::map<std::string, std::vector<std::string>>> values_;
};

SteadyLoop solved(const LoopNetwork& network, const SteadyCore& core) {
    const auto loop = solve_steady_loop(network, core, verification_tolerance);
    EXPECT_TRUE(loop.has_value()) << (loop ? "" : loop.error());
    return loop.value_or(SteadyLoop{});
}

void expect_close(double actual, double expected, double scale, const std::string& what) {
    EXPECT_NEAR(actual, expected, agreement * scale) << what;
}

class PrimaryLoopReference : public testing::TestWithParam<const char*> {};

TEST_P(PrimaryLoopReference, SteadyLoop) {
    const ReferenceCase reference(GetParam());
    const LoopNetwork network = reference.network();
    const SteadyCore core = reference.core();
    const auto found = solve_steady_loop(network, core, reference.pumps_at_rest(network),
                                         reference.circulating_core(), verification_tolerance);
    ASSERT_TRUE(found.has_value()) << found.error();
    const SteadyLoop& loop = *found;
    ASSERT_EQ(loop.cells.size(), network.components.size());

    const auto scalar = [&](const char* member, double actual) {
        const double expected = reference.number("result", member);
        expect_close(actual, expected, std::abs(expected), member);
    };
    scalar("relative_speed", loop.relative_speed);
    scalar("secondary_temperature", loop.secondary_temperature_k);
    scalar("heat_load", loop.heat_load_w);
    scalar("pump_power", loop.pump_power_w);

    std::size_t compared = 0;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const std::string object = "result/" + network.components[c].name;
        if (!reference.has(object, "enthalpy")) {
            continue;
        }
        for (const auto& [member, field] :
             {std::pair{"enthalpy", &LoopCellState::enthalpy_j_per_kg},
              std::pair{"temperature", &LoopCellState::temperature_k},
              std::pair{"density", &LoopCellState::density_kg_per_m3},
              std::pair{"pressure", &LoopCellState::pressure_pa}}) {
            const std::vector<double> expected = reference.numbers(object, member);
            ASSERT_EQ(loop.cells[c].size(), expected.size()) << object;
            for (std::size_t k = 0; k < expected.size(); ++k) {
                expect_close(loop.cells[c][k].*field, expected[k], expected[k],
                             std::format("{} {} {}", object, member, k));
            }
            ++compared;
        }
    }
    EXPECT_EQ(compared, 4 * (network.components.size() - 2)); // all but core and boundary

    if (reference.has("result/core_streams", "inlet_enthalpy")) {
        const std::vector<double> inlet =
            reference.numbers("result/core_streams", "inlet_enthalpy");
        ASSERT_EQ(loop.core_stream_inlet_j_per_kg.size(), inlet.size());
        for (std::size_t c = 0; c < inlet.size(); ++c) {
            expect_close(loop.core_stream_inlet_j_per_kg[c], inlet[c], inlet[c],
                         std::format("inlet of stream {}", c));
        }
        EXPECT_GT(std::ranges::max(inlet) - std::ranges::min(inlet), 1.0e3);
    } else {
        EXPECT_TRUE(loop.core_stream_inlet_j_per_kg.empty());
    }

    // A flow is compared on its own size, that of water at rest on the core's.
    const std::vector<double> flow = reference.numbers("result/connections", "flow");
    ASSERT_EQ(flow.size(), loop.connection_flow_kg_per_s.size());
    for (std::size_t n = 0; n < flow.size(); ++n) {
        expect_close(loop.connection_flow_kg_per_s[n], flow[n],
                     std::abs(flow[n]) < 1.0e-9 * core.flow_kg_per_s ? core.flow_kg_per_s
                                                                     : std::abs(flow[n]),
                     std::format("flow {}", n));
    }
}

INSTANTIATE_TEST_SUITE_P(Cases, PrimaryLoopReference,
                         testing::Values("zion_merged", "unequal_loops", "one_pump_at_rest",
                                         "circulation_2", "circulation_3", "circulation_5",
                                         "sectors_cold_loop", "sectors_pump_at_rest"),
                         [](const auto& tested) { return std::string(tested.param); });

// TM §17.12: a train of residual heat removal and the core's bypass beside two unequal loops.
class LowFlowLoopReference : public testing::TestWithParam<const char*> {};

TEST_P(LowFlowLoopReference, SteadyLoop) {
    const ReferenceCase reference(GetParam(), NTS_LOW_FLOW_LOOP_REFERENCE);
    const LoopNetwork network = reference.network();
    const SteadyCore core = reference.core();
    const auto loop = solve_steady_loop(network, core, reference.pumps_at_rest(network),
                                        reference.circulating_core(), verification_tolerance);
    ASSERT_TRUE(loop.has_value()) << loop.error();

    const double last = reference.number("result", "last");
    const bool runs = reference.has("result", "relative_speed");
    EXPECT_EQ(loop->holding_opening.has_value(), !runs);
    expect_close(loop->holding_opening.value_or(loop->secondary_temperature_k), last, last,
                 "what is found");
    if (runs) {
        const double speed = reference.number("result", "relative_speed");
        expect_close(loop->relative_speed, speed, speed, "speed");
    }
    const std::vector<double> flow = reference.numbers("result/connections", "flow");
    ASSERT_EQ(flow.size(), loop->connection_flow_kg_per_s.size());
    // Where water stands the exchange of 1e-3 kg/s alone decides the enthalpy: the balances, met to
    // the tolerance of all heat, leave it open by so much.
    const double still_enthalpy = verification_tolerance * core.heat_w / 1.0e-3;
    std::vector<bool> still(network.components.size(), false);
    for (std::size_t n = 0; n < flow.size(); ++n) {
        still[network.connections[n].to.component] = std::abs(flow[n]) < 1.0e-2;
    }
    std::size_t compared = 0;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const std::string object = "result/" + network.components[c].name;
        if (!reference.has(object, "enthalpy")) {
            continue;
        }
        const std::vector<double> enthalpy = reference.numbers(object, "enthalpy");
        const std::vector<double> pressure = reference.numbers(object, "pressure");
        ASSERT_EQ(loop->cells[c].size(), enthalpy.size()) << object;
        for (std::size_t k = 0; k < enthalpy.size(); ++k) {
            expect_close(loop->cells[c][k].enthalpy_j_per_kg, enthalpy[k],
                         still[c] ? still_enthalpy / agreement : enthalpy[k], object);
            expect_close(loop->cells[c][k].pressure_pa, pressure[k], pressure[k], object);
        }
        ++compared;
    }
    EXPECT_EQ(compared, network.components.size() - 4); // the core, two boundaries, the source
    for (std::size_t n = 0; n < flow.size(); ++n) {
        expect_close(loop->connection_flow_kg_per_s[n], flow[n], core.flow_kg_per_s,
                     std::format("flow {}", n));
    }
}

INSTANTIATE_TEST_SUITE_P(Cases, LowFlowLoopReference,
                         testing::Values("train_cold", "train_warm", "train_open"),
                         [](const auto& tested) { return std::string(tested.param); });

// The network with every component that stands for n written n times; the surge line stays at the
// first loop.
LoopNetwork written_out(const LoopNetwork& merged) {
    LoopNetwork result;
    std::vector<std::size_t> first; // the first copy of each component
    for (const Component& component : merged.components) {
        first.push_back(result.components.size());
        for (std::size_t copy = 0; copy < component.count; ++copy) {
            Component one = component;
            one.count = 1;
            one.name =
                component.count == 1 ? component.name : std::format("{}_{}", component.name, copy);
            result.components.push_back(std::move(one));
        }
    }
    for (const Connection& connection : merged.connections) {
        const std::size_t from = merged.components[connection.from.component].count;
        const std::size_t to = merged.components[connection.to.component].count;
        const bool surge = connection.from.kind == EndKind::side && from > to;
        for (std::size_t copy = 0; copy < std::max(from, to); ++copy) {
            if (surge && copy > 0) {
                std::get<Pipe>(result.components[first[connection.from.component] + copy].data)
                    .side_position.reset();
                continue;
            }
            Connection one = connection;
            one.from.component = first[connection.from.component] + (from > 1 ? copy : 0);
            one.to.component = first[connection.to.component] + (to > 1 ? copy : 0);
            result.connections.push_back(one);
        }
    }
    EXPECT_TRUE(check_network(result).empty());
    return result;
}

TEST(PrimaryLoop, FourLoopsAreTheMergedOne) {
    const ReferenceCase reference("zion_merged");
    const LoopNetwork merged = reference.network();
    const LoopNetwork four = written_out(merged);
    ASSERT_GT(four.components.size(), 2 * merged.components.size());
    const SteadyLoop one = solved(merged, reference.core());
    const SteadyLoop many = solved(four, reference.core());
    ASSERT_EQ(many.cells.size(), four.components.size());
    expect_close(many.relative_speed, one.relative_speed, 1.0, "speed");
    expect_close(many.secondary_temperature_k, one.secondary_temperature_k, 500.0, "secondary");
    expect_close(many.heat_load_w, one.heat_load_w, one.heat_load_w, "heat load");
    expect_close(many.pump_power_w, one.pump_power_w, one.pump_power_w, "pump power");
    std::size_t next = 0;
    for (std::size_t c = 0; c < merged.components.size(); ++c) {
        for (std::size_t copy = 0; copy < merged.components[c].count; ++copy, ++next) {
            ASSERT_EQ(many.cells[next].size(), one.cells[c].size());
            for (std::size_t k = 0; k < one.cells[c].size(); ++k) {
                const std::string what = std::format("{} {}", four.components[next].name, k);
                expect_close(many.cells[next][k].temperature_k, one.cells[c][k].temperature_k,
                             one.cells[c][k].temperature_k, what);
                expect_close(many.cells[next][k].pressure_pa, one.cells[c][k].pressure_pa,
                             one.cells[c][k].pressure_pa, what);
                expect_close(many.cells[next][k].density_kg_per_m3,
                             one.cells[c][k].density_kg_per_m3, one.cells[c][k].density_kg_per_m3,
                             what);
            }
        }
    }
    // Each loop carries its share of the merged flow.
    next = 0;
    const std::vector<double> flow = reference.numbers("result/connections", "flow");
    for (std::size_t n = 0; n < merged.connections.size(); ++n) {
        const Connection& connection = merged.connections[n];
        const std::size_t from = merged.components[connection.from.component].count;
        const std::size_t to = merged.components[connection.to.component].count;
        const bool surge = connection.from.kind == EndKind::side && from > to;
        const std::size_t copies = surge ? 1 : std::max(from, to);
        for (std::size_t copy = 0; copy < copies; ++copy, ++next) {
            const double share = one.connection_flow_kg_per_s[n] / static_cast<double>(copies);
            expect_close(many.connection_flow_kg_per_s[next], share,
                         flow[n] == 0.0 ? reference.core().flow_kg_per_s : share,
                         std::format("flow {} {}", n, copy));
        }
    }
    EXPECT_EQ(next, four.connections.size());
}

// `network` through a load change of 20 s, at an imposed flow or with all pumps tripped, with the
// core of its steady state: its drop goes with the square of the flow, and it holds no water.
LoopStep after_load_change(const LoopNetwork& network, const SteadyCore& core, bool trip) {
    const LoopMesh mesh = make_loop_mesh(network).value();
    const SteadyLoop steady = solved(network, core);
    LoopTimeState state = steady.state;
    LoopStep last;
    double heat = core.heat_w;
    const CoreFunction answers =
        [&core, &heat](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const double flow = inlet.flow_kg_per_s;
        const double enthalpy = inlet.enthalpy_j_per_kg;
        const double ratio = flow / core.flow_kg_per_s;
        return CoreAnswer{.outlet_flow_kg_per_s = flow,
                          .outlet_enthalpy_j_per_kg = enthalpy + (heat / flow),
                          .pressure_drop_pa = core.pressure_drop_pa * ratio * ratio};
    };
    for (int n = 1; n <= 20; ++n) {
        const double part = std::min(1.0, 0.1 * n);
        LoopKnobs knobs{.system_pressure_pa = core.system_pressure_pa,
                        .heat_load_w = steady.heat_load_w * (1.0 - (0.2 * part)),
                        .core_flow_kg_per_s = core.flow_kg_per_s * (1.0 - (0.1 * part)),
                        .pumps = pumps_for_core_flow(mesh)};
        for (std::size_t pump = 0; trip && pump < mesh.pumps.size(); ++pump) {
            knobs.pumps[pump] = {.drive = PumpDrive::coasting,
                                 .relative_speed = state.x.relative_speed[pump]};
        }
        heat = trip ? core.heat_w * (1.0 - (0.9 * part)) : core.heat_w; // a shutdown with it
        LoopStepMemory memory;
        const auto step =
            advance_loop(network, mesh, state, knobs, 1.0, answers, memory, verification_tolerance);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            break;
        }
        last = *step;
        state = last.end;
    }
    return last;
}

// The surge line joins the upper plenum here: on one of the four hot legs its flow makes that loop
// differ from the others, which one merged loop cannot show.
TEST(PrimaryLoop, FourLoopsAreTheMergedOneInTime) {
    const ReferenceCase reference("zion_merged");
    LoopNetwork merged = reference.network();
    const auto surge = std::ranges::find_if(merged.connections, [&merged](const Connection& c) {
        return merged.components[c.to.component].name == "surge_line";
    });
    ASSERT_NE(surge, merged.connections.end());
    std::get<Pipe>(merged.components[surge->from.component].data).side_position.reset();
    surge->from = find_end(merged.components, "upper_plenum").value();
    ASSERT_TRUE(check_network(merged).empty());
    const SteadyCore core = reference.core();
    for (const bool trip : {false, true}) {
        SCOPED_TRACE(trip ? "pumps tripped" : "flow imposed");
        const LoopStep one = after_load_change(merged, core, trip);
        const LoopStep many = after_load_change(written_out(merged), core, trip);
        expect_close(many.end.x.relative_speed.at(0), one.end.x.relative_speed.at(0), 1.0, "speed");
        expect_close(many.core_inlet_enthalpy_j_per_kg, one.core_inlet_enthalpy_j_per_kg,
                     one.core_inlet_enthalpy_j_per_kg, "inlet enthalpy");
        expect_close(many.end.x.secondary_temperature_k, one.end.x.secondary_temperature_k, 500.0,
                     "secondary");
        expect_close(many.surge_flow_kg_per_s, one.surge_flow_kg_per_s, core.flow_kg_per_s,
                     "surge");
        expect_close(many.core_inlet_flow_kg_per_s, one.core_inlet_flow_kg_per_s,
                     core.flow_kg_per_s, "flow");
        EXPECT_NE(one.surge_flow_kg_per_s, 0.0);
    }
}

// The flow without pumps rises as the cube root of the power: losses go with its square, the weight
// that drives it with the power over it (plan §5).
TEST(PrimaryLoop, NaturalCirculationGoesWithTheCubeRootOfThePower) {
    const auto flow_at = [](const char* name) {
        const ReferenceCase reference(name);
        const LoopNetwork network = reference.network();
        const auto loop =
            solve_steady_loop(network, reference.core(), reference.pumps_at_rest(network),
                              reference.circulating_core(), verification_tolerance);
        EXPECT_TRUE(loop.has_value()) << (loop ? "" : loop.error());
        return loop ? loop->connection_flow_kg_per_s.at(0) : 0.0;
    };
    const double two = flow_at("circulation_2");
    std::cout << "natural circulation at 2, 3 and 5 % of full power: " << two << ", "
              << flow_at("circulation_3") << ", " << flow_at("circulation_5") << " kg/s\n";
    EXPECT_NEAR(flow_at("circulation_3") / two, std::cbrt(3.0 / 2.0), 0.05 * std::cbrt(3.0 / 2.0));
    EXPECT_NEAR(flow_at("circulation_5") / two, std::cbrt(5.0 / 2.0), 0.05 * std::cbrt(5.0 / 2.0));
}

// Equal loops below a core that heats all water alike: every channel gets the same water, at any
// width. The plenum above is mixed there, else the little water of the upper head, which has no
// direction, would reach the hot legs unevenly. Without sectors below the core no channel has an
// inlet of its own, whatever is above it.
TEST(PrimaryLoop, EqualLoopsGiveEveryChannelTheSameWater) {
    const ReferenceCase reference("sectors_cold_loop");
    LoopNetwork network = reference.network();
    const auto named = [&network](const std::string& name) -> Component& {
        return *std::ranges::find(network.components, name, &Component::name);
    };
    named("steam_generator_1").data = named("steam_generator_2").data;
    SteadyCore core = reference.core();
    core.streams.gain_j_per_kg.assign(core.streams.gain_j_per_kg.size(),
                                      core.heat_w / core.flow_kg_per_s);
    std::optional<Sectors>& below = std::get<Plenum>(named("lower_plenum").data).sectors;
    std::optional<Sectors>& above = std::get<Plenum>(named("upper_plenum").data).sectors;
    const std::optional<Sectors> hot_legs = std::exchange(above, std::nullopt);
    ASSERT_TRUE(below.has_value());
    for (const double width : {0.05, 0.2, 5.0}) {
        if (below) {
            below->mixing_width = width;
        }
        const auto loop = solve_steady_loop(network, core, 1.0e-12);
        ASSERT_TRUE(loop.has_value()) << loop.error();
        ASSERT_EQ(loop->core_stream_inlet_j_per_kg.size(), 194U);
        for (const double inlet : loop->core_stream_inlet_j_per_kg) {
            EXPECT_NEAR(inlet, core.inlet_enthalpy_j_per_kg, 1.0e-12 * inlet) << width;
        }
    }
    below.reset();
    above = hot_legs;
    const auto loop = solve_steady_loop(network, core, 1.0e-12);
    ASSERT_TRUE(loop.has_value()) << loop.error();
    EXPECT_TRUE(loop->core_stream_inlet_j_per_kg.empty());
    EXPECT_TRUE(loop->lower_share.empty());
    EXPECT_FALSE(loop->upper_share.empty());
}

// Zion's pump slowed down at its rated flow: the head goes without a jump to that of the locked
// rotor (BEMUSE Table A.41), -0.96 and +1.40 of the rated head.
TEST(PrimaryLoop, AStoppedPumpResistsTheFlowEitherWay) {
    const LoopNetwork network = ReferenceCase("zion_merged").network();
    const auto component = std::ranges::find(network.components, "pump", &Component::name);
    ASSERT_NE(component, network.components.end());
    const Pump& pump = std::get<Pump>(component->data);
    EXPECT_EQ(evaluate(pump.head, 1.0, 0.0).value, -0.96);
    EXPECT_EQ(evaluate(pump.head, -1.0, 0.0).value, 1.40);
    for (const double flow : {1.0, -1.0}) {
        double before = evaluate(pump.head, flow, 1.5).value;
        for (int step = 1500; step >= 0; --step) {
            const double speed = 1.0e-3 * step;
            const double head = evaluate(pump.head, flow, speed).value;
            EXPECT_NEAR(head, before, 1.0e-2) << flow << " at speed " << speed;
            before = head;
        }
        EXPECT_NEAR(before, evaluate(pump.head, flow, 0.0).value, 1.0e-2);
    }
}

// Zion at its own flow, inlet temperature and power, with the losses BEMUSE has in vessel and core.
TEST(PrimaryLoop, ZionRunsNearItsRatedPumpSpeed) {
    const ReferenceCase reference("zion_merged");
    const SteadyLoop loop = solved(reference.network(), reference.core());
    EXPECT_NEAR(loop.relative_speed, 1.0, 0.10); // plan §5: the spread of the two loss sources
}

} // namespace
