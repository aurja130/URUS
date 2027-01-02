// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
//
// Valves, water sources, heated pipes, heat connections and circuits (TM §17.10), alone and beside
// the circuit of a core.
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/plant_alone.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/metal_wall.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <expected>
#include <numeric>
#include <string>
#include <vector>

#include "small_plant.hpp"

namespace nts::test {
namespace {

using plant::HeatConnection;
using plant::loop_water;
using plant::LoopKnobs;
using plant::LoopNetwork;
using plant::LoopStep;
using plant::LoopStepMemory;
using plant::LoopTimeState;
using plant::PartKnobs;
using plant::Pipe;
using plant::PlantKind;
using plant::PressureBoundary;
using plant::SteadyLoop;
using plant::Valve;
using plant::WaterSource;

constexpr double tight = 1.0e-10;

Pipe tube(double from, double to, std::size_t cells, double heat_w = 0.0) {
    Pipe pipe = small_pipe(10.0, from, to);
    pipe.flow_area_m2 = 0.05;
    pipe.loss_coefficient = 5.0;
    pipe.cells = cells;
    pipe.heat_w = heat_w;
    return pipe;
}

// An open circuit `name`: a source, a level pipe and a place that takes the water.
void add_stream(LoopNetwork& network, const std::string& name, double flow, double enthalpy,
                double pressure, std::size_t cells) {
    network.components.push_back(
        {.name = name + " source",
         .data = WaterSource{.flow_kg_per_s = flow, .enthalpy_j_per_kg = enthalpy}});
    network.components.push_back({.name = name, .data = tube(0.0, 0.0, cells)});
    network.components.push_back(
        {.name = name + " end",
         .data = PressureBoundary{.insurge_enthalpy_j_per_kg = enthalpy, .pressure_pa = pressure}});
    connect(network, name + " source", name + ".inlet");
    connect(network, name + ".outlet", name + " end");
}

constexpr double loop_pressure = 7.0e6;
constexpr double sink_enthalpy = 4.0e5;
constexpr double sink_flow = 200.0;
constexpr double cooler_conductance = 2.0e5;

// A heated pipe, a riser, a cooler and a downcomer without a pump; the cooler gives its heat to an
// open circuit.
LoopNetwork heated_loop(double heat_w) {
    LoopNetwork network;
    Pipe riser = tube(4.0, 10.0, 1);
    riser.side_position = 1.0;
    network.components = {{.name = "heater", .data = tube(0.0, 4.0, 1, heat_w)},
                          {.name = "riser", .data = riser},
                          {.name = "cooler", .data = tube(10.0, 6.0, 1)},
                          {.name = "downcomer", .data = tube(6.0, 0.0, 1)},
                          {.name = "surge", .data = tube(10.0, 11.0, 1)},
                          {.name = "tank",
                           .data = PressureBoundary{.insurge_enthalpy_j_per_kg = 6.0e5,
                                                    .pressure_pa = loop_pressure}}};
    connect(network, "heater.outlet", "riser.inlet");
    connect(network, "riser.outlet", "cooler.inlet");
    connect(network, "cooler.outlet", "downcomer.inlet");
    connect(network, "downcomer.outlet", "heater.inlet");
    connect(network, "riser.side", "surge.inlet");
    connect(network, "surge.outlet", "tank");
    add_stream(network, "sink", sink_flow, sink_enthalpy, 1.0e6, 1);
    network.heat_connections.push_back({.name = "cooling",
                                        .from = index_of(network, "cooler"),
                                        .to = index_of(network, "sink"),
                                        .conductance_w_per_k = cooler_conductance});
    return network;
}

template <typename Function> double root(double low, double high, const Function& rising) {
    for (int step = 0; step < 200; ++step) {
        const double middle = 0.5 * (low + high);
        (rising(middle) < 0.0 ? low : high) = middle;
    }
    return 0.5 * (low + high);
}

// The flow by hand: the heat fixes the temperatures up to the flow, the weights and losses of the
// four pipes then the flow.
double circulation_by_hand(double heat_w) {
    const double sink_k = loop_water(1.0e6, sink_enthalpy + (heat_w / sink_flow))->temperature_k;
    const double cooler_k = sink_k + (heat_w / cooler_conductance);
    const double cold = root(1.0e5, 1.2e6, [&](double enthalpy) {
        return loop_water(loop_pressure, enthalpy)->temperature_k - cooler_k;
    });
    const double cold_density = loop_water(loop_pressure, cold)->density_kg_per_m3;
    return root(1.0, 1000.0, [&](double flow) {
        const double hot_density =
            loop_water(loop_pressure, cold + (heat_w / flow))->density_kg_per_m3;
        const double lost = 2.0 * 5.0 * flow * flow / (2.0 * 0.05 * 0.05) *
                            ((1.0 / hot_density) + (1.0 / cold_density));
        return lost - (plant::loop_gravity_m_per_s2 * 10.0 * (cold_density - hot_density));
    });
}

TEST(PlantParts, AHeatedLoopCirculatesAsWeighedByHand) {
    const auto flow_at = [](double heat_w) {
        const LoopNetwork network = heated_loop(heat_w);
        EXPECT_TRUE(plant::check_network(network, PlantKind::alone).empty());
        const auto loop = plant::solve_steady_alone(network, {}, tight);
        EXPECT_TRUE(loop.has_value()) << loop.error();
        const double flow = loop->connection_flow_kg_per_s.front();
        EXPECT_NEAR(flow / circulation_by_hand(heat_w), 1.0, 1.0e-8);
        EXPECT_NEAR(loop->link_to_w.front() / heat_w, 1.0, 1.0e-9);
        return flow;
    };
    // W^3 ~ Q while the water expands evenly.
    const double exponent = std::log(flow_at(2.2e6) / flow_at(2.0e6)) / std::log(1.1);
    EXPECT_NEAR(exponent, 1.0 / 3.0, 0.05);
}

// The effectiveness of a counterflow heat exchanger of N cells, 1 K between the inlets.
TEST(PlantParts, AHeatExchangerApproachesTheEffectivenessOfItsTransferUnits) {
    constexpr double hot_flow = 20.0;
    constexpr double cold_flow = 40.0;
    constexpr double conductance = 1.5e5;
    constexpr double pressure = 2.0e6;
    const double hot_in = 4.0e5;
    const double cold_in = hot_in - 4.2e3;
    const auto water = loop_water(pressure, hot_in);
    const double c_hot = hot_flow / water->temperature_by_enthalpy;
    const double units = conductance / c_hot;
    const double part = std::exp(-units * 0.5);
    const double exact = (1.0 - part) / (1.0 - (0.5 * part));

    std::vector<double> miss;
    for (const std::size_t cells : {20U, 40U, 80U}) {
        LoopNetwork network;
        add_stream(network, "hot", hot_flow, hot_in, pressure, cells);
        add_stream(network, "cold", cold_flow, cold_in, pressure, cells);
        network.heat_connections.push_back({.name = "exchanger",
                                            .from = index_of(network, "hot"),
                                            .to = index_of(network, "cold"),
                                            .conductance_w_per_k = conductance});
        const auto loop = plant::solve_steady_alone(network, {}, tight);
        ASSERT_TRUE(loop.has_value()) << loop.error();
        const auto& hot = loop->cells[index_of(network, "hot")];
        const auto& cold = loop->cells[index_of(network, "cold")];
        const double most =
            c_hot * (water->temperature_k - loop_water(pressure, cold_in)->temperature_k);
        const double heat = std::reduce(loop->link_to_w.begin(), loop->link_to_w.end());
        // Every cell gives what its temperatures and what its water say.
        for (std::size_t i = 0; i < cells; ++i) {
            const double before = i == 0 ? hot_in : hot[i - 1].enthalpy_j_per_kg;
            const double given = hot_flow * (before - hot[i].enthalpy_j_per_kg);
            const double passed = conductance / static_cast<double>(cells) *
                                  (hot[i].temperature_k - cold[cells - 1 - i].temperature_k);
            EXPECT_NEAR(given, passed, 1.0e-9 * most) << i;
        }
        miss.push_back(std::abs((heat / most) - exact));
    }
    EXPECT_NEAR(std::log2(miss[0] / miss[1]), 1.0, 0.2);
    EXPECT_NEAR(std::log2(miss[1] / miss[2]), 1.0, 0.2);
    EXPECT_LT(miss[2], 0.01);
}

// The exchanger of residual heat removal at its design point, Wolf Creek Table 5.4-8 (milestone 5
// plan §3 5.4): 11.43 MW from 239.4 kg/s at 333.2 K to 478.8 kg/s at 313.7 K, within 1 %.
TEST(PlantParts, TheResidualHeatExchangerCarriesItsDesignHeat) {
    constexpr double hot_pressure = 2.0e6;
    constexpr double cold_pressure = 0.6e6;
    constexpr std::size_t cells = 20;
    LoopNetwork network;
    add_stream(network, "hot", 239.4, 2.5282e5, hot_pressure, cells);
    add_stream(network, "cold", 478.8, 1.704e5, cold_pressure, cells);
    network.heat_connections.push_back({.name = "exchanger",
                                        .from = index_of(network, "hot"),
                                        .to = index_of(network, "cold"),
                                        .conductance_w_per_k = 1.120e6});
    EXPECT_NEAR(loop_water(hot_pressure, 2.5282e5)->temperature_k, 333.15, 0.05);
    EXPECT_NEAR(loop_water(cold_pressure, 1.704e5)->temperature_k, 313.71, 0.05);
    const auto loop = plant::solve_steady_alone(network, {}, tight);
    ASSERT_TRUE(loop.has_value()) << loop.error();
    const double heat = std::reduce(loop->link_to_w.begin(), loop->link_to_w.end());
    EXPECT_NEAR(heat, 11.43e6, 0.01 * 11.43e6);
}

TEST(PlantParts, AWallBetweenWatersConductsAsItsResistancesInSeriesAndStoresTheRest) {
    const th::DividingWall wall{.metal = {.area_m2 = 50.0,
                                          .thickness_m = 0.004,
                                          .material = th::WallMaterial::stainless_steel,
                                          .layers = 4,
                                          .heat_transfer_coefficient_w_per_m2_k = 8000.0},
                                .far_heat_transfer_coefficient_w_per_m2_k = 3000.0};
    const auto settled = th::steady_dividing_wall(wall, 420.0, 320.0);
    double resistance = (1.0 / 8000.0) + (1.0 / 3000.0);
    for (const double layer_k : settled.layer_temperature_k) {
        resistance +=
            0.001 /
            th::wall_properties(th::WallMaterial::stainless_steel, layer_k).conductivity_w_per_m_k;
    }
    EXPECT_NEAR(settled.conductance_w_per_k * resistance / 50.0, 1.0, 1.0e-9);

    // From a cold wall step by step: what goes in and does not come out stays, until it is settled.
    std::vector<double> layers(4, 320.0);
    double into = 0.0;
    double out = 0.0;
    for (int step = 0; step < 400; ++step) {
        const th::DividingExchange exchange = th::dividing_exchange(wall, layers, 1.0);
        into = -exchange.near.heat_w(420.0, 320.0);
        out = exchange.far.heat_w(320.0, 420.0);
        const double stored = th::advance_dividing_wall(wall, 420.0, 320.0, 1.0, layers);
        EXPECT_NEAR(stored, into - out, 1.0e-9 * settled.conductance_w_per_k * 100.0) << step;
    }
    EXPECT_NEAR(into / (settled.conductance_w_per_k * 100.0), 1.0, 1.0e-9);
    EXPECT_NEAR(out / into, 1.0, 1.0e-9);
}

// The heated loop with a valve before its heater and a wall in its cooler.
class ValvedLoop {
public:
    ValvedLoop() : network_(heated_loop(2.0e6)) {
        network_.components.push_back({.name = "valve",
                                       .data = Valve{.elevation_m = 0.0,
                                                     .volume_m3 = 0.05,
                                                     .flow_area_m2 = 0.05,
                                                     .loss_coefficient = 2.0}});
        network_.connections[3].to = plant::find_end(network_.components, "valve.inlet").value();
        connect(network_, "valve.outlet", "heater.inlet");
        HeatConnection& cooling = network_.heat_connections.front();
        cooling.wall = th::DividingWall{.metal = {.area_m2 = 60.0,
                                                  .thickness_m = 0.003,
                                                  .material = th::WallMaterial::stainless_steel,
                                                  .layers = 3,
                                                  .heat_transfer_coefficient_w_per_m2_k = 5000.0},
                                        .far_heat_transfer_coefficient_w_per_m2_k = 5000.0};
        steady_ = plant::solve_steady_alone(network_, {}, tight).value();
        mesh_ = plant::make_loop_mesh(network_).value();
        state_ = steady_.state;
    }
    std::expected<LoopStep, std::string> step(double step_s, const PartKnobs& parts) {
        LoopStepMemory memory;
        LoopKnobs knobs;
        knobs.parts = parts;
        auto taken = plant::advance_loop(network_, mesh_, state_, knobs, step_s, {}, memory);
        if (taken) {
            state_ = taken->end;
        }
        return taken;
    }
    [[nodiscard]] const SteadyLoop& steady() const { return steady_; }
    [[nodiscard]] const LoopNetwork& network() const { return network_; }

private:
    LoopNetwork network_;
    SteadyLoop steady_;
    plant::LoopMesh mesh_;
    LoopTimeState state_;
};

TEST(PlantParts, APlantAtRestStaysAndAChangedOneKeepsItsBalances) {
    ValvedLoop loop;
    const double flow = loop.steady().connection_flow_kg_per_s.front();
    const auto still = loop.step(100.0, {});
    ASSERT_TRUE(still.has_value()) << still.error();
    EXPECT_NEAR(still->end.x.flow_kg_per_s.front() / flow, 1.0, 1.0e-7);

    PartKnobs changed{.valve_opening = {0.3},
                      .source_fraction = {0.5},
                      .heat_fraction = std::vector<double>(loop.network().components.size(), 1.4)};
    LoopStep last;
    for (int step = 0; step < 50; ++step) {
        const auto taken = loop.step(20.0, changed);
        ASSERT_TRUE(taken.has_value()) << taken.error();
        EXPECT_LT(std::abs(taken->mass_defect), 1.0e-9) << step;
        EXPECT_LT(std::abs(taken->energy_defect), 1.0e-9) << step;
        last = *taken;
    }
    EXPECT_NEAR(last.heater_w, 2.8e6, 1.0);
    EXPECT_LT(last.end.x.flow_kg_per_s.front(), flow); // the valve outweighs the heat
}

TEST(PlantParts, AClosedValveLetsNothingThrough) {
    ValvedLoop loop;
    const auto taken =
        loop.step(1.0, {.valve_opening = {0.0}, .source_fraction = {}, .heat_fraction = {}});
    ASSERT_TRUE(taken.has_value()) << taken.error();
    const std::size_t outlet = loop.network().connections.size() - 1;
    EXPECT_NEAR(taken->end.x.flow_kg_per_s[outlet], 0.0, 1.0e-9);
    EXPECT_GT(taken->surge_flow_kg_per_s, 0.0); // the heated water swells into the tank
    EXPECT_LT(std::abs(taken->mass_defect), 1.0e-9);
    EXPECT_LT(std::abs(taken->energy_defect), 1.0e-9);
}

TEST(PlantParts, WaterThatClosedValvesCutOffIsAnError) {
    LoopNetwork network = heated_loop(2.0e6);
    for (const std::string name : {"first", "second"}) {
        network.components.push_back({.name = name,
                                      .data = Valve{.elevation_m = name == "first" ? 0.0 : 6.0,
                                                    .volume_m3 = 0.05,
                                                    .flow_area_m2 = 0.05,
                                                    .loss_coefficient = 2.0}});
    }
    network.connections[3].to = plant::find_end(network.components, "first.inlet").value();
    connect(network, "first.outlet", "heater.inlet");
    network.connections[2].to = plant::find_end(network.components, "second.inlet").value();
    connect(network, "second.outlet", "downcomer.inlet");
    const auto mesh = plant::make_loop_mesh(network);
    ASSERT_TRUE(mesh.has_value()) << mesh.error();
    EXPECT_FALSE(plant::cut_off(*mesh, std::vector{1.0, 0.0}).has_value());
    EXPECT_FALSE(plant::cut_off(*mesh, std::vector{0.0, 1.0}).has_value());
    EXPECT_TRUE(plant::cut_off(*mesh, std::vector{0.0, 0.0}).has_value());
}

// The cold leg of the small plant gives heat to an open circuit beside it.
LoopNetwork cooled_plant() {
    LoopNetwork network = small_network();
    add_stream(network, "cooling", 300.0, 2.0e5, 2.0e6, 2);
    network.heat_connections.push_back(
        {.name = "removal",
         .from = index_of(network, "cold"),
         .to = index_of(network, "cooling"),
         .conductance_w_per_k = 1.0e5,
         .law = plant::ConductanceLaw{.reference_flow_kg_per_s = 3000.0, .exponent = 0.8}});
    return network;
}

// Pumps beside the core do not count for its circuit.
TEST(PlantParts, TheCircuitOfTheCoreNeedsItsOwnPump) {
    LoopNetwork network = cooled_plant();
    const plant::Pump pump =
        std::get<plant::Pump>(network.components[index_of(network, "pump")].data);
    network.components[index_of(network, "pump")].data = small_pipe(1.0, 4.0, 4.0);
    network.components.push_back({.name = "other", .data = pump});
    network.components.push_back({.name = "ring", .data = tube(4.0, 4.0, 2)});
    network.components.push_back(
        {.name = "ring end",
         .data = PressureBoundary{.insurge_enthalpy_j_per_kg = 2.0e5, .pressure_pa = 1.0e6}});
    network.components.push_back({.name = "ring line", .data = tube(4.0, 5.0, 1)});
    std::get<Pipe>(network.components[index_of(network, "ring")].data).side_position = 1.0;
    connect(network, "other.outlet", "ring.inlet");
    connect(network, "ring.outlet", "other.inlet");
    connect(network, "ring.side", "ring line.inlet");
    connect(network, "ring line.outlet", "ring end");
    network.heat_connections.push_back({.name = "ring cooling",
                                        .from = index_of(network, "ring"),
                                        .to = index_of(network, "cooling"),
                                        .conductance_w_per_k = 1.0e4});
    const auto faults = plant::check_network(network);
    ASSERT_EQ(faults.size(), 1U) << faults.front().message;
    EXPECT_EQ(faults.front().component, index_of(network, "core"));
    EXPECT_TRUE(faults.front().message.contains("no component of kind pump"));
}

// Each rule of contract §9a on circuits and heat connections, broken once.
TEST(PlantParts, EachWrongPlantIsRefusedWithOneMessageAtItsPlace) {
    const auto faults_of = [](const auto& spoil) {
        LoopNetwork network = cooled_plant();
        spoil(network);
        return plant::check_network(network);
    };
    const auto expect = [&](const std::string& message, const auto& spoil) {
        const auto faults = faults_of(spoil);
        ASSERT_EQ(faults.size(), 1U) << message;
        EXPECT_TRUE(faults.front().message.contains(message)) << faults.front().message;
        EXPECT_TRUE(faults.front().component || faults.front().heat_connection) << message;
    };
    expect("cells", [](LoopNetwork& n) {
        std::get<Pipe>(n.components[index_of(n, "cooling")].data).cells = 3;
    });
    expect("", [](LoopNetwork& n) { n.heat_connections.front().to = index_of(n, "cold"); });
    expect("pressure is rejected in the circuit of the core", [](LoopNetwork& n) {
        std::get<PressureBoundary>(n.components[index_of(n, "pressure")].data).pressure_pa = 1.0e7;
    });
    expect("pressure is required outside the circuit of the core", [](LoopNetwork& n) {
        std::get<PressureBoundary>(n.components[index_of(n, "cooling end")].data)
            .pressure_pa.reset();
    });
    // The same loop without an open circuit to take its heat.
    LoopNetwork hot = heated_loop(2.0e6);
    hot.heat_connections.clear();
    const auto faults = plant::check_network(hot, PlantKind::alone);
    ASSERT_EQ(faults.size(), 1U);
    EXPECT_TRUE(faults.front().message.contains("no way to give off heat"));
}

TEST(PlantParts, ACircuitBesideTheCoreTakesItsHeatFromTheSteamGenerators) {
    const LoopNetwork plain = small_network();
    const LoopNetwork network = cooled_plant();
    const auto faults = plant::check_network(network);
    ASSERT_TRUE(faults.empty()) << faults.front().message;
    const auto without = plant::solve_steady_loop(plain, small_core());
    const auto with = plant::solve_steady_loop(network, small_core());
    ASSERT_TRUE(without.has_value()) << without.error();
    ASSERT_TRUE(with.has_value()) << with.error();
    const double heat = std::reduce(with->link_to_w.begin(), with->link_to_w.end());
    EXPECT_GT(heat, 1.0e7);
    EXPECT_NEAR(with->heat_load_w + heat - with->pump_power_w,
                without->heat_load_w - without->pump_power_w, 1.0);

    const auto mesh = plant::make_loop_mesh(network).value();
    LoopKnobs knobs;
    knobs.system_pressure_pa = small_core().system_pressure_pa;
    knobs.heat_load_w = with->heat_load_w;
    knobs.core_flow_kg_per_s = small_core().flow_kg_per_s;
    knobs.pumps = plant::pumps_for_core_flow(mesh);
    knobs.parts.source_fraction = {1.0};
    const plant::CoreFunction core = [](const plant::CoreInlet& inlet) {
        const plant::SteadyCore given = small_core();
        plant::CoreAnswer answer;
        answer.outlet_flow_kg_per_s = inlet.flow_kg_per_s;
        answer.outlet_enthalpy_j_per_kg =
            inlet.enthalpy_j_per_kg + (given.heat_w / inlet.flow_kg_per_s);
        answer.pressure_drop_pa = given.pressure_drop_pa;
        return std::expected<plant::CoreAnswer, std::string>(answer);
    };
    LoopStepMemory memory;
    const auto still = plant::advance_loop(network, mesh, with->state, knobs, 100.0, core, memory);
    ASSERT_TRUE(still.has_value()) << still.error();
    EXPECT_NEAR(still->core_inlet_enthalpy_j_per_kg / small_core().inlet_enthalpy_j_per_kg, 1.0,
                1.0e-7);
    knobs.parts.source_fraction = {0.2};
    memory = {};
    const auto less = plant::advance_loop(network, mesh, with->state, knobs, 100.0, core, memory);
    ASSERT_TRUE(less.has_value()) << less.error();
    const double removed = std::reduce(less->link_to_w.begin(), less->link_to_w.end());
    EXPECT_LT(removed, heat);
    ASSERT_EQ(less->circuit_heat_w.size(), 2U);
    EXPECT_NEAR(less->circuit_heat_w[0], less->pump_power_w - removed, 1.0e-3);
    EXPECT_NEAR(less->circuit_heat_w[1], removed, 1.0e-3);
    EXPECT_LT(std::abs(less->mass_defect), 1.0e-9);
    EXPECT_LT(std::abs(less->energy_defect), 1.0e-9);
}

} // namespace
} // namespace nts::test
