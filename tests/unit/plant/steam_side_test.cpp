// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The secondary sides of the steam generators (TM §17.11; milestone 5 plan §5): one boiling volume
// by other paths, and the loop that gives it its heat. The comparison with the independent
// reference is tests/verification/secondary_side_test.cpp.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/metal_wall.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "small_plant.hpp"

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module
using nts::test::index_of;
using nts::test::small_core;
using nts::test::small_network;

constexpr double tolerance = 1.0e-12;
constexpr double full_flow = 300.0;
constexpr double shell_volume = 110.0;

// The value of an optional that the test needs.
template <typename Optional> auto& held(Optional& optional) {
    if (!optional) {
        throw std::logic_error("a value the test needs is missing");
    }
    return *optional;
}

SteamSideData small_steam_side() {
    return {.feedwater = {.temperature_k = {{0.0, 320.0}, {0.25, 430.0}, {1.0, 490.0}},
                          .control_time_s = 60.0,
                          .largest_flow = 1.4},
            .valves = {}};
}

// small_network with a secondary side.
LoopNetwork boiling_network(bool metal = false) {
    LoopNetwork network = small_network();
    auto& boiler = std::get<SteamGenerator>(network.components[index_of(network, "boiler")].data);
    boiler.shell = Shell{.volume_m3 = shell_volume,
                         .full_load_water_volume_m3 = 35.0,
                         .no_load_water_volume_m3 = 65.0,
                         .full_steam_flow_kg_per_s = full_flow,
                         .walls = {}};
    if (metal) {
        boiler.shell->walls.push_back({.area_m2 = 150.0,
                                       .thickness_m = 0.08,
                                       .material = nts::th::WallMaterial::stainless_steel,
                                       .layers = 8,
                                       .heat_transfer_coefficient_w_per_m2_k = 1.0e4});
    }
    network.steam_side = small_steam_side();
    return network;
}

// A valve at the boiler that opens within a narrow band.
SteamValve boiler_valve(const LoopNetwork& network, double shut_at_pa) {
    return {.name = "relief",
            .at = {index_of(network, "boiler")},
            .count = 2,
            .capacity_kg_per_s = 40.0,
            .capacity_pressure_pa = 7.0e6,
            .shut_at_pa = shut_at_pa,
            .open_at_pa = shut_at_pa + 2.0e5};
}

CoreFunction core_of(const SteadyCore& steady, double heat_w) {
    return [steady, heat_w](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const double ratio = inlet.flow_kg_per_s / steady.flow_kg_per_s;
        return CoreAnswer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                          .outlet_enthalpy_j_per_kg =
                              inlet.enthalpy_j_per_kg + (heat_w / inlet.flow_kg_per_s),
                          .pressure_drop_pa = steady.pressure_drop_pa * ratio * std::abs(ratio)};
    };
}

// The plant at its steady state, taken through time.
class SteamRun {
public:
    explicit SteamRun(LoopNetwork network, SteadyCore core = small_core(),
                      const std::vector<std::size_t>& at_rest = {})
        : network_(std::move(network)), core_(std::move(core)),
          mesh_(make_loop_mesh(network_).value()),
          steady_(
              solve_steady_loop(network_, core_, at_rest, core_of(core_, core_.heat_w), tolerance)
                  .value()),
          state_(steady_.state), knobs_{.system_pressure_pa = core_.system_pressure_pa,
                                        .heat_load_w = steady_.heat_load_w,
                                        .core_flow_kg_per_s = core_.flow_kg_per_s,
                                        .pumps = pumps_for_core_flow(mesh_)} {
        if (steady_.steam_side) {
            knobs_.steam = SteamKnobs{.demand_kg_per_s = steady_.steam_side->state.demand_kg_per_s,
                                      .valve_opening = {}};
        }
        for (std::size_t pump = 0; pump < mesh_.pumps.size(); ++pump) {
            if (std::ranges::contains(at_rest, mesh_.pumps[pump].component)) {
                knobs_.pumps[pump] = {.drive = PumpDrive::imposed, .relative_speed = 0.0};
            }
        }
    }

    LoopKnobs& knobs() { return knobs_; }
    SteamKnobs& steam() { return held(knobs_.steam); }
    [[nodiscard]] const SteadyLoop& steady() const { return steady_; }
    [[nodiscard]] const BoilingVolume& boiler() const {
        return held(state_.steam_side).volumes.at(0);
    }
    void set_heat(double heat_w) { heat_w_ = heat_w; }

    std::expected<LoopStep, std::string> attempt(double step_s) {
        LoopStepMemory memory;
        return attempt(step_s, memory);
    }
    std::expected<LoopStep, std::string> attempt(double step_s, LoopStepMemory& memory) {
        return advance_loop(network_, mesh_, state_, knobs_, step_s,
                            core_of(core_, heat_w_.value_or(core_.heat_w)), memory, tolerance);
    }
    // One step; the largest balance defects over all steps are kept.
    LoopStep advance(double step_s) {
        const auto step = attempt(step_s);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            return {};
        }
        state_ = step->end;
        const auto keep = [this](double defect) { defect_ = std::max(defect_, std::abs(defect)); };
        keep(step->mass_defect);
        keep(step->energy_defect);
        if (step->steam_side) {
            keep(step->steam_side->mass_defect);
            keep(step->steam_side->energy_defect);
        }
        return *step;
    }
    [[nodiscard]] double defect() const { return defect_; }

private:
    LoopNetwork network_;
    SteadyCore core_;
    LoopMesh mesh_;
    SteadyLoop steady_;
    LoopTimeState state_;
    LoopKnobs knobs_;
    std::optional<double> heat_w_;
    double defect_ = 0.0;
};

// Only a secondary side: its water at `water_m3` and saturated at a temperature.
SteamSideState sealed_state(double temperature_k, double water_m3) {
    const Saturated at = saturated_at(temperature_k);
    const double water = water_m3 / at.water_volume_m3_per_kg;
    const double steam = (shell_volume - water_m3) / at.steam_volume_m3_per_kg;
    return {.volumes = {{.temperature_k = temperature_k,
                         .pressure_pa = at.pressure_pa,
                         .water_kg = water,
                         .water_volume_m3 = water_m3,
                         .mass_kg = water + steam,
                         .energy_j = (water * at.water_energy_j_per_kg) +
                                     (steam * at.steam_energy_j_per_kg),
                         .wall_temperature_k = {}}},
            .line_temperature_k = temperature_k,
            .line_pressure_pa = at.pressure_pa,
            .demand_kg_per_s = 0.0};
}

SteamSideResult taken(const LoopNetwork& network, const SteamSideState& start, double step_s,
                      const TubeHeat& tubes) {
    const SteamStep step(network, start, SteamKnobs{}, step_s);
    const std::vector<TubeHeat> all = {tubes};
    const auto solution = step.solve(all);
    EXPECT_TRUE(solution.has_value()) << (solution ? "" : solution.error());
    const auto end = solution ? step.finish(*solution, all, 1.0e9)
                              : std::expected<SteamSideResult, std::string>{};
    EXPECT_TRUE(end.has_value()) << (end ? "" : end.error());
    return end.value_or(SteamSideResult{});
}

// Nothing flows in or out, so mass and energy give the temperature by a root of their own: the
// energy of this mass in this volume, by the quality of the whole.
TEST(BoilingVolume, HeatAtConstantVolumeRaisesThePressureByTheEnergyOfTheMixture) {
    const LoopNetwork network = boiling_network();
    // More water than the programme asks for: no feedwater.
    const SteamSideState start = sealed_state(540.0, 70.0);
    const BoilingVolume& before = start.volumes.front();
    const double heat_w = 4.0e7;
    const double energy = before.energy_j + (heat_w * 300.0);
    double low = before.temperature_k;
    double high = 620.0;
    for (int n = 0; n < 60; ++n) {
        const double middle = 0.5 * (low + high);
        const Saturated at = saturated_at(middle);
        const double quality = ((shell_volume / before.mass_kg) - at.water_volume_m3_per_kg) /
                               (at.steam_volume_m3_per_kg - at.water_volume_m3_per_kg);
        const double own =
            before.mass_kg * (at.water_energy_j_per_kg +
                              (quality * (at.steam_energy_j_per_kg - at.water_energy_j_per_kg)));
        (own < energy ? low : high) = middle;
    }
    SteamSideState state = start;
    for (int n = 0; n < 10; ++n) {
        const SteamSideResult end =
            taken(network, state, 30.0, {.conductance_w_per_k = 0.0, .warm_w = heat_w});
        EXPECT_EQ(end.flows.front().feedwater_kg_per_s, 0.0);
        state = end.state;
    }
    const double expected = saturated_at(low).pressure_pa;
    EXPECT_GT(expected, 1.2 * before.pressure_pa);
    EXPECT_NEAR(state.volumes.front().pressure_pa, expected, 1e-8 * expected);
    EXPECT_NEAR(state.volumes.front().mass_kg, before.mass_kg, 1e-11 * before.mass_kg);
}

// A body of water of constant heat capacity and a boiling volume come to one temperature; the step
// of the body is taken out by hand.
struct TwoBodies {
    double body_k = 480.0;
    SteamSideState steam = sealed_state(540.0, 70.0);
};
constexpr double body_j_per_k = 4.0e8;

TwoBodies together(double end_s, int steps) {
    const LoopNetwork network = boiling_network();
    const double conductance = 2.0e6;
    TwoBodies bodies;
    const double step_s = end_s / steps;
    for (int n = 0; n < steps; ++n) {
        const double own = conductance / (1.0 + (conductance * step_s / body_j_per_k));
        const SteamSideResult end =
            taken(network, bodies.steam, step_s,
                  {.conductance_w_per_k = own, .warm_w = own * bodies.body_k});
        bodies.body_k -= end.flows.front().heat_w * step_s / body_j_per_k;
        bodies.steam = end.state;
    }
    return bodies;
}

TEST(BoilingVolume, HeatRunsBackwardsUntilBothAreEquallyWarm) {
    const TwoBodies start;
    const double energy = start.steam.volumes.front().energy_j + (body_j_per_k * start.body_k);
    const TwoBodies settled = together(2.0e4, 400);
    EXPECT_NEAR(settled.body_k, settled.steam.volumes.front().temperature_k, 1e-6);
    EXPECT_GT(settled.body_k, start.body_k + 10.0);
    EXPECT_NEAR(settled.steam.volumes.front().energy_j + (body_j_per_k * settled.body_k), energy,
                1e-10 * energy);
    // First order in the step, on the way.
    const double fine = together(200.0, 80).body_k;
    const double middle = together(200.0, 40).body_k;
    const double coarse = together(200.0, 20).body_k;
    EXPECT_NEAR(std::log2((coarse - middle) / (middle - fine)), 1.0, 0.1);
}

// Heat load and steam demand are one set of equations with another unknown given.
TEST(SteamSide, TheSteadyPrimarySideIsThatOfTheHeatLoad) {
    const SteadyLoop with = solve_steady_loop(boiling_network(), small_core(), tolerance).value();
    const SteadyLoop without = solve_steady_loop(small_network(), small_core(), tolerance).value();
    ASSERT_TRUE(with.steam_side.has_value());
    EXPECT_FALSE(without.steam_side.has_value());
    EXPECT_NEAR(with.heat_load_w, without.heat_load_w, 1e-9 * without.heat_load_w);
    EXPECT_NEAR(with.secondary_temperature_k, without.secondary_temperature_k, 1e-9 * 540.0);
    ASSERT_EQ(with.state.x.enthalpy_j_per_kg.size(), without.state.x.enthalpy_j_per_kg.size());
    for (std::size_t n = 0; n < with.state.x.enthalpy_j_per_kg.size(); ++n) {
        EXPECT_NEAR(with.state.x.enthalpy_j_per_kg[n], without.state.x.enthalpy_j_per_kg[n],
                    1e-9 * 1.3e6);
    }
    // TM (17.19): the heat makes the steam, and the water follows its programme.
    const SteamSideResult& steam = held(with.steam_side);
    const double demand = steam.state.demand_kg_per_s / full_flow;
    EXPECT_NEAR(steam.flows.front().heat_w, with.heat_load_w, 1e-9 * with.heat_load_w);
    EXPECT_NEAR(steam.state.volumes.front().water_volume_m3, 65.0 - (30.0 * demand), 1e-9);
    EXPECT_GT(demand, 0.5);
    EXPECT_LT(demand, 1.0);
}

// The same change by either knob ends in the same steady state: the demand first, then the heat
// that the demand drew as the heat load.
TEST(SteamSide, EitherKnobReachesTheSameState) {
    SteamRun demand(boiling_network());
    demand.steam().demand_kg_per_s *= 0.7;
    demand.set_heat(0.7 * small_core().heat_w);
    LoopStep by_demand;
    for (int n = 0; n < 400; ++n) {
        by_demand = demand.advance(n < 100 ? 2.0 : 500.0);
    }
    SteadyCore core = small_core();
    core.heat_w *= 0.7;
    core.inlet_enthalpy_j_per_kg = by_demand.core_inlet_enthalpy_j_per_kg;
    const SteadyLoop by_load = solve_steady_loop(small_network(), core, tolerance).value();
    EXPECT_NEAR(by_demand.heat_load_w, by_load.heat_load_w, 1e-9 * by_load.heat_load_w);
    EXPECT_NEAR(demand.boiler().temperature_k, by_load.secondary_temperature_k, 1e-9 * 540.0);
    const SteadyLoop at_once = solve_steady_loop(boiling_network(), core, tolerance).value();
    EXPECT_NEAR(demand.boiler().pressure_pa,
                held(at_once.steam_side).state.volumes.front().pressure_pa, 1e-8 * 7.0e6);
    EXPECT_NEAR(held(at_once.steam_side).state.demand_kg_per_s, demand.steam().demand_kg_per_s,
                1e-8 * full_flow);
}

TEST(SteamSide, TheSteadyStateStays) {
    SteamRun run(boiling_network(true));
    const BoilingVolume start = run.boiler();
    LoopStep last;
    for (int n = 0; n < 1000; ++n) {
        last = run.advance(0.5);
    }
    EXPECT_NEAR(run.boiler().pressure_pa, start.pressure_pa, 1e-9 * start.pressure_pa);
    EXPECT_NEAR(run.boiler().mass_kg, start.mass_kg, 1e-9 * start.mass_kg);
    EXPECT_NEAR(last.core_inlet_enthalpy_j_per_kg, small_core().inlet_enthalpy_j_per_kg,
                1e-9 * small_core().inlet_enthalpy_j_per_kg);
    EXPECT_LE(run.defect(), 1e-9);
}

// Demand, feedwater temperature and valves all move, in steps of several sizes. What the boiler
// holds at the end is what came in, by the flows of the output.
TEST(SteamSide, EveryStepBalances) {
    LoopNetwork network = boiling_network(true);
    const double start_pa = SteamRun(network).boiler().pressure_pa;
    held(network.steam_side).valves.push_back(boiler_valve(network, start_pa + 1.0e5));
    SteamRun run(network);
    const double steady = run.steam().demand_kg_per_s;
    double mass = run.boiler().mass_kg;
    bool valve_opened = false;
    double time = 0.0;
    for (const double step : {0.1, 0.1, 1.0, 5.0, 5.0, 20.0, 60.0, 0.5, 0.5, 600.0}) {
        time += step;
        run.steam().demand_kg_per_s = steady * (time < 30.0 ? 0.4 : 1.2);
        run.steam().feedwater_temperature_k = 480.0 - (time * 0.1);
        const LoopStep end = run.advance(step);
        ASSERT_TRUE(end.steam_side.has_value());
        const ShellFlows& flows = held(end.steam_side).flows.front();
        mass += (flows.feedwater_kg_per_s - flows.steam_kg_per_s - flows.valves_kg_per_s) * step;
        EXPECT_NEAR(flows.steam_kg_per_s, run.steam().demand_kg_per_s, 1e-9 * full_flow);
        EXPECT_NEAR(flows.heat_w, end.heat_load_w, 1e-9 * end.heat_load_w);
        valve_opened = valve_opened || flows.valves_kg_per_s > 1.0;
    }
    EXPECT_TRUE(valve_opened);
    EXPECT_NEAR(run.boiler().mass_kg, mass, 1e-9 * mass);
    EXPECT_LE(run.defect(), 1e-9);
}

// More steam cools the boiler and with it the loop; less warms both. In first order of the step.
TEST(SteamSide, TheLoopFollowsTheSteamInFirstOrder) {
    const auto after = [](double share, int steps) {
        SteamRun run(boiling_network(true));
        run.steam().demand_kg_per_s *= share;
        LoopStep last;
        for (int n = 0; n < steps; ++n) {
            last = run.advance(64.0 / steps);
        }
        return std::pair{run.boiler().pressure_pa, last.core_inlet_enthalpy_j_per_kg};
    };
    const SteamRun start(boiling_network(true));
    const double inlet = small_core().inlet_enthalpy_j_per_kg;
    const auto more = after(1.2, 16);
    const auto less = after(0.8, 16);
    EXPECT_LT(more.first, start.boiler().pressure_pa);
    EXPECT_LT(more.second, inlet);
    EXPECT_GT(less.first, start.boiler().pressure_pa);
    EXPECT_GT(less.second, inlet);
    const auto coarse = after(1.2, 32);
    const auto middle = after(1.2, 64);
    const auto fine = after(1.2, 128);
    EXPECT_NEAR(std::log2((coarse.first - middle.first) / (middle.first - fine.first)), 1.0, 0.1);
    EXPECT_NEAR(std::log2((coarse.second - middle.second) / (middle.second - fine.second)), 1.0,
                0.1);
}

// As more steam is drawn the metal keeps the pressure up.
TEST(SteamSide, TheShellStoresHeat) {
    const auto pressure = [](bool metal) {
        SteamRun run(boiling_network(metal));
        run.steam().demand_kg_per_s *= 1.5;
        for (int n = 0; n < 20; ++n) {
            run.advance(5.0);
        }
        return run.boiler().pressure_pa;
    };
    EXPECT_GT(pressure(true), pressure(false) + 1.0e4);
}

TEST(SteamSide, AValveFollowsItsRampOrTheHand) {
    LoopNetwork network = boiling_network();
    const double start_pa = SteamRun(network).boiler().pressure_pa;
    held(network.steam_side).valves.push_back(boiler_valve(network, start_pa + 1.0e5));
    SteamRun run(network);
    run.steam().demand_kg_per_s *= 0.9;
    LoopStep end;
    for (int n = 0; n < 60; ++n) {
        end = run.advance(5.0);
    }
    const double pressure = run.boiler().pressure_pa;
    const double opening = (pressure - (start_pa + 1.0e5)) / 2.0e5;
    ASSERT_GT(opening, 0.05);
    ASSERT_LT(opening, 0.95);
    EXPECT_NEAR(held(end.steam_side).valve_kg_per_s.front(),
                2.0 * 40.0 * opening * pressure / 7.0e6, 1e-9 * full_flow);
    EXPECT_EQ(held(end.steam_side).valve_kg_per_s.front(),
              held(end.steam_side).flows.front().valves_kg_per_s);
    run.steam().valve_opening = {1.0};
    end = run.advance(1.0);
    EXPECT_NEAR(held(end.steam_side).valve_kg_per_s.front(),
                2.0 * 40.0 * run.boiler().pressure_pa / 7.0e6, 1e-9 * full_flow);
    run.steam().valve_opening = {0.0};
    end = run.advance(1.0);
    EXPECT_EQ(held(end.steam_side).valve_kg_per_s.front(), 0.0);
}

TEST(SteamSide, AnOpenValveIsPartOfTheSteadyState) {
    LoopNetwork network = boiling_network();
    const SteamRun shut(network);
    held(network.steam_side)
        .valves.push_back(boiler_valve(network, shut.boiler().pressure_pa - 1.0e5));
    SteamRun run(network);
    const SteamSideResult& steam = held(run.steady().steam_side);
    EXPECT_GT(steam.flows.front().valves_kg_per_s, 1.0);
    EXPECT_LT(steam.state.demand_kg_per_s, held(shut.steady().steam_side).state.demand_kg_per_s);
    const double pressure = run.boiler().pressure_pa;
    for (int n = 0; n < 20; ++n) {
        run.advance(10.0);
    }
    EXPECT_NEAR(run.boiler().pressure_pa, pressure, 1e-9 * pressure);
}

// Not a state of operation: colder feedwater needs more heat, so 0.7 of both settles at some 0.2
// MPa.
TEST(SteamSide, LongStepsReachTheSteadyState) {
    const auto after = [](double step_s, int steps) {
        SteamRun run(boiling_network(true));
        run.steam().demand_kg_per_s *= 0.7;
        run.set_heat(0.7 * small_core().heat_w);
        for (int n = 0; n < steps; ++n) {
            run.advance(step_s);
        }
        EXPECT_LE(run.defect(), 1e-9);
        return run.boiler().pressure_pa;
    };
    const double settled = after(3600.0, 60);
    EXPECT_NEAR(after(200.0, 1000), settled, 1e-7 * settled);
}

// A pass begins where another one, here with a longer step and more steam, left the memory.
TEST(SteamSide, WhatAnotherPassLeftDoesNotChangeTheStep) {
    SteamRun run(boiling_network(true));
    LoopStepMemory memory;
    const double steady = run.steam().demand_kg_per_s;
    run.steam().demand_kg_per_s = 2.0 * steady;
    ASSERT_TRUE(run.attempt(8.0, memory).has_value());
    run.steam().demand_kg_per_s = 1.3 * steady;
    LoopStep later = run.attempt(2.0, memory).value();
    LoopStep first = run.attempt(2.0).value();
    const double pressure = held(first.end.steam_side).volumes.front().pressure_pa;
    EXPECT_NEAR(held(later.end.steam_side).volumes.front().pressure_pa, pressure, 1e-10 * pressure);
}

// small_network with two loops: as components of their own, or as one of count 2.
LoopNetwork two_loops(bool written_out) {
    LoopNetwork network = boiling_network(true);
    held(network.steam_side).valves.push_back(boiler_valve(network, 5.0e6));
    const std::vector<std::string> loop = {"hot", "boiler", "suction", "pump", "cold"};
    for (const std::string& name : loop) {
        const std::size_t own = index_of(network, name);
        if (written_out) {
            Component other = network.components[own];
            other.name += "_2";
            network.components.push_back(other);
        } else {
            network.components[own].count = 2;
        }
    }
    if (written_out) {
        nts::test::connect(network, "top", "hot_2.inlet");
        nts::test::connect(network, "hot_2.outlet", "boiler_2.inlet");
        nts::test::connect(network, "boiler_2.outlet", "suction_2.inlet");
        nts::test::connect(network, "suction_2.outlet", "pump_2.inlet");
        nts::test::connect(network, "pump_2.outlet", "cold_2.inlet");
        nts::test::connect(network, "cold_2.outlet", "bottom");
        held(network.steam_side).valves.front().at.push_back(index_of(network, "boiler_2"));
    }
    return network;
}
SteadyCore core_of_two_loops() {
    SteadyCore core = small_core();
    core.flow_kg_per_s *= 2.0;
    core.heat_w *= 2.0;
    return core;
}

TEST(SteamSide, TwoParallelSteamGeneratorsAreTwoWrittenOut) {
    SteamRun merged(two_loops(false), core_of_two_loops());
    SteamRun apart(two_loops(true), core_of_two_loops());
    LoopStep one;
    LoopStep two;
    for (int n = 0; n <= 20; ++n) {
        for (SteamRun* run : {&merged, &apart}) {
            run->steam().demand_kg_per_s *= n == 0 ? 1.2 : 1.0;
        }
        one = merged.advance(5.0);
        two = apart.advance(5.0);
    }
    const SteamSideResult& together = held(one.steam_side);
    const SteamSideResult& each = held(two.steam_side);
    ASSERT_EQ(each.flows.size(), 2U);
    const double pressure = together.state.volumes.front().pressure_pa;
    EXPECT_NEAR(each.state.volumes[0].pressure_pa, pressure, 1e-9 * pressure);
    EXPECT_NEAR(each.state.volumes[0].mass_kg + each.state.volumes[1].mass_kg,
                together.state.volumes.front().mass_kg,
                1e-9 * together.state.volumes.front().mass_kg);
    EXPECT_NEAR(each.flows[0].heat_w + each.flows[1].heat_w, together.flows.front().heat_w,
                1e-9 * together.flows.front().heat_w);
    EXPECT_GT(together.valve_kg_per_s.front(), 1.0);
    // The narrow band of the valve makes its flow some 30 times as sensitive as the pressure.
    EXPECT_NEAR(each.valve_kg_per_s.front(), together.valve_kg_per_s.front(), 1e-8 * full_flow);
    EXPECT_NEAR(each.feedwater_temperature_k, together.feedwater_temperature_k, 1e-9);
}

// One pump stands still: water runs backwards through its steam generator, made colder than the
// steam of the other one by what is charged on its way, so that the steam line shuts it off. The
// other one makes all the steam, at rest and as the demand changes.
TEST(SteamSide, ASteamGeneratorWithoutItsPumpIsShutOff) {
    LoopNetwork network = two_loops(true);
    held(network.steam_side).valves.clear();
    network.charging = Charging{
        .into = "cold_2", .letdown_from = "hot", .flow_kg_per_s = 60.0, .enthalpy_j_per_kg = 2.5e5};
    SteadyCore core = core_of_two_loops();
    core.flow_kg_per_s *= 0.6;
    core.heat_w *= 0.4;
    SteamRun run(network, core, {index_of(network, "pump_2")});
    const SteamSideResult start = held(run.steady().steam_side);
    EXPECT_LT(start.state.volumes[1].temperature_k, start.state.line_temperature_k - 1.0);
    EXPECT_EQ(start.state.volumes[0].temperature_k, start.state.line_temperature_k);
    EXPECT_NEAR(start.flows[1].heat_w, 0.0, 1e-9 * core.heat_w);
    LoopStep end;
    for (int n = 0; n < 20; ++n) {
        end = run.advance(5.0);
    }
    for (std::size_t n = 0; n < 2; ++n) {
        EXPECT_NEAR(held(end.steam_side).state.volumes[n].pressure_pa,
                    start.state.volumes[n].pressure_pa, 1e-9 * start.state.volumes[n].pressure_pa);
    }
    // Much less steam: the line's pressure rises, the water that runs backwards gets warmer.
    run.steam().demand_kg_per_s *= 0.5;
    for (int n = 0; n < 20; ++n) {
        end = run.advance(5.0);
        EXPECT_EQ(held(end.steam_side).flows[1].steam_kg_per_s, 0.0);
    }
    EXPECT_GT(held(end.steam_side).state.volumes[1].temperature_k,
              start.state.volumes[1].temperature_k);
    EXPECT_NEAR(held(end.steam_side).flows[0].steam_kg_per_s, run.steam().demand_kg_per_s,
                1e-9 * full_flow);
    EXPECT_GT(held(end.steam_side).flows[1].heat_w, 0.0);
    // Much more: until the line is as cold as the other steam generator, which then gives steam.
    run.steam().demand_kg_per_s *= 6.0;
    bool joined = false;
    for (int n = 0; n < 200 && !joined; ++n) {
        end = run.advance(1.0);
        joined = held(end.steam_side).flows[1].steam_kg_per_s > 1.0;
    }
    EXPECT_TRUE(joined);
    EXPECT_LE(run.defect(), 1e-9);
}

TEST(SteamSide, NeedsAShellOnEverySteamGenerator) {
    const auto only_fault = [](const LoopNetwork& network, PlantKind kind) {
        const std::vector<NetworkFault> faults = check_network(network, kind);
        EXPECT_EQ(faults.size(), 1U);
        return faults.empty() ? std::string{} : faults.front().message;
    };
    LoopNetwork network = boiling_network();
    EXPECT_TRUE(check_network(network).empty());
    network.steam_side.reset();
    EXPECT_TRUE(only_fault(network, PlantKind::with_core).contains("no steam_side"));
    network = small_network();
    network.steam_side = small_steam_side();
    EXPECT_TRUE(only_fault(network, PlantKind::with_core).contains("has no shell"));
}

// More steam than the feedwater can replace, until the boiler is dry.
TEST(SteamSide, ADryBoilerIsNamed) {
    LoopNetwork network = boiling_network();
    held(network.steam_side).feedwater.largest_flow = 0.1;
    SteamRun run(network);
    std::string error;
    for (int n = 0; n < 200 && error.empty(); ++n) {
        const auto step = run.attempt(5.0);
        if (step) {
            run.advance(5.0);
        } else {
            error = step.error();
        }
    }
    EXPECT_TRUE(error.contains("boiler")) << error;
    EXPECT_TRUE(error.contains("water")) << error;
}

} // namespace
