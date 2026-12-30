// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The loop with its pressurizer over time steps (TM §17.3; milestone 4 plan §5), around a core that
// answers in closed form.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurized_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "small_plant.hpp"

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module
using nts::test::index_of;
using nts::test::small_core;
using nts::test::small_network;

constexpr double operating_pa = 15.5e6; // of small_core()

// A vessel for the small plant, some 50 m^3 of water; at 15.5 MPa half the proportional heaters.
Pressurizer small_vessel() {
    return Pressurizer{
        .volume_m3 = 10.0,
        .water_volume_m3 = 6.0,
        .proportional_heaters = {.capacity = 80.0e3, .none_at_pa = 15.6e6, .full_at_pa = 15.4e6},
        .backup_heaters = {.capacity = 280.0e3, .none_at_pa = 15.21e6, .full_at_pa = 15.17e6},
        .spray = {.capacity = 7.0, .none_at_pa = 15.68e6, .full_at_pa = 16.03e6},
        .spray_from = {"cold"},
        .relief_valves = {.capacity = 10.0, .none_at_pa = 16.20e6, .full_at_pa = 16.30e6},
        .safety_valves = {.capacity = 30.0, .none_at_pa = 17.24e6, .full_at_pa = 17.75e6},
        .relief_tank = ReliefTank{.volume_m3 = 10.0,
                                  .water_volume_m3 = 7.5,
                                  .temperature_k = 322.0,
                                  .pressure_pa = 1.22e5,
                                  .rupture_pressure_pa = 7.91e5}};
}

LoopNetwork network_with(const Pressurizer& vessel) {
    LoopNetwork network = small_network();
    network.components[index_of(network, "pressure")].data = vessel;
    std::get<Pipe>(network.components[index_of(network, "surge")].data).flow_area_m2 = 0.03;
    return network;
}

CoreFunction core_of(const SteadyCore& steady) {
    return [steady](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const double ratio = inlet.flow_kg_per_s / steady.flow_kg_per_s;
        return CoreAnswer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                          .outlet_enthalpy_j_per_kg =
                              inlet.enthalpy_j_per_kg + (steady.heat_w / inlet.flow_kg_per_s),
                          .pressure_drop_pa = steady.pressure_drop_pa * ratio * std::abs(ratio)};
    };
}

// A plant with its pressurizer at the steady state, taken through time.
class VesselRun {
public:
    explicit VesselRun(const Pressurizer& data = small_vessel())
        : data_(data), network_(network_with(data)), core_(small_core()),
          mesh_(make_loop_mesh(network_).value()),
          steady_(solve_steady_loop(network_, core_, 1.0e-12).value()), loop_(steady_.state),
          vessel_(steady_pressurizer(data, core_.system_pressure_pa, {}).value()),
          knobs_{.system_pressure_pa = 0.0,
                 .heat_load_w = steady_.heat_load_w,
                 .core_flow_kg_per_s = core_.flow_kg_per_s,
                 .pumps = pumps_for_core_flow(mesh_)} {
        knobs_.spray.reference_flow_kg_per_s =
            spray_reference_flow(network_, mesh_, steady_.state.x);
    }

    [[nodiscard]] std::expected<PressurizedStep, std::string> attempt(double step_s) {
        PressurizedStepMemory memory;
        memory.held_back_kg_per_pa = held_back_;
        auto step = advance_pressurized_loop(network_, mesh_, loop_, vessel_, knobs_, devices_,
                                             step_s, core_of(core_), memory, accuracy_);
        last_held_back_ = memory.held_back_kg_per_pa;
        return step;
    }

    // One step, whose mass and energy are balanced over loop and vessel together.
    PressurizedStep advance(double step_s) {
        const auto step = attempt(step_s);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            return {};
        }
        const double vented = step->vessel.relief_kg_per_s + step->vessel.safety_kg_per_s;
        const double mass_before = mass();
        const double energy_before = energy();
        const double loss = vessel_.heat_loss_w;
        loop_ = step->loop.end;
        vessel_ = step->vessel.end;
        held_back_ = last_held_back_;
        const double scale_w = steady_.state.heat_scale_w;
        const double in_w = core_.heat_w + step->loop.pump_power_w - step->loop.heat_load_w +
                            step->vessel.heater_w - loss -
                            (vented * vessel_.steam_enthalpy_j_per_kg);
        mass_defect_ = std::max(mass_defect_, std::abs(mass() - mass_before + (vented * step_s)) /
                                                  (core_.flow_kg_per_s * step_s));
        energy_defect_ =
            std::max(energy_defect_,
                     std::abs(energy() - energy_before - (in_w * step_s)) / (scale_w * step_s));
        pressures_ = std::max(pressures_, step->pressures);
        return *step;
    }

    // Of loop and vessel; the energy is the internal one.
    [[nodiscard]] double mass() const {
        return loop_mass_kg(mesh_, loop_) + vessel_.water_mass_kg + vessel_.steam_mass_kg;
    }
    [[nodiscard]] double energy() const {
        return loop_energy_j(mesh_, loop_) +
               (vessel_.water_mass_kg * vessel_.water_enthalpy_j_per_kg) +
               (vessel_.steam_mass_kg * vessel_.steam_enthalpy_j_per_kg) -
               ((loop_volume_m3(mesh_) + data_.volume_m3) * vessel_.pressure_pa);
    }

    void set_accuracy(double accuracy) { accuracy_ = accuracy; }
    LoopKnobs& knobs() { return knobs_; }
    PressurizerKnobs& devices() { return devices_; }
    PressurizerState& vessel() { return vessel_; }
    LoopTimeState& loop() { return loop_; }
    [[nodiscard]] const LoopMesh& mesh() const { return mesh_; }
    [[nodiscard]] double steady_load_w() const { return steady_.heat_load_w; }
    [[nodiscard]] double mass_defect() const { return mass_defect_; }
    [[nodiscard]] double energy_defect() const { return energy_defect_; }
    [[nodiscard]] std::size_t pressures() const { return pressures_; }

private:
    Pressurizer data_;
    LoopNetwork network_;
    SteadyCore core_;
    LoopMesh mesh_;
    SteadyLoop steady_;
    LoopTimeState loop_;
    PressurizerState vessel_;
    LoopKnobs knobs_;
    PressurizerKnobs devices_;
    double accuracy_ = 1.0e-12;
    double held_back_ = 0.0;
    double last_held_back_ = 0.0;
    double mass_defect_ = 0.0;
    double energy_defect_ = 0.0;
    std::size_t pressures_ = 0;
};

TEST(PressurizedStep, TheSteadyStateStays) {
    VesselRun run;
    PressurizedStep last;
    for (int n = 0; n < 1000; ++n) {
        last = run.advance(0.5);
    }
    EXPECT_NEAR(last.vessel.end.pressure_pa, operating_pa, 1e-9 * operating_pa);
    EXPECT_NEAR(last.vessel.water_volume_m3, 6.0, 1e-8);
    EXPECT_NEAR(last.loop.core_inlet_enthalpy_j_per_kg, small_core().inlet_enthalpy_j_per_kg,
                1e-9 * small_core().inlet_enthalpy_j_per_kg);
}

// The heat load falls until spray and relief valves work, then rises until the heaters do.
TEST(PressurizedStep, LoopAndVesselBalanceTogether) {
    VesselRun run;
    bool sprayed = false;
    bool relieved = false;
    bool heated = false;
    double lowest_pa = operating_pa;
    double highest_pa = operating_pa;
    const auto go = [&](double load, double step_s, int steps) {
        run.knobs().heat_load_w = load * run.steady_load_w();
        for (int n = 0; n < steps; ++n) {
            const PressurizedStep step = run.advance(step_s);
            sprayed = sprayed || step.loop.spray_flow_kg_per_s > 1.0;
            relieved = relieved || step.vessel.relief_kg_per_s > 1.0;
            heated = heated || step.vessel.heater_w > 200.0e3;
            lowest_pa = std::min(lowest_pa, step.vessel.end.pressure_pa);
            highest_pa = std::max(highest_pa, step.vessel.end.pressure_pa);
        }
    };
    go(0.88, 0.5, 60);
    go(1.07, 0.5, 160);
    std::cout << "pressure from " << lowest_pa << " to " << highest_pa << " Pa, defects: mass "
              << run.mass_defect() << ", energy " << run.energy_defect() << ", at most "
              << run.pressures() << " pressures in a step\n";
    EXPECT_TRUE(sprayed);
    EXPECT_TRUE(relieved);
    EXPECT_TRUE(heated);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
    EXPECT_LE(run.pressures(), 6U);
    EXPECT_GT(run.vessel().relief_tank.value_or(ReliefTankState{}).temperature_k, 322.1);
}

// What the vessel takes in is what the loop gives out, and a higher pressure at the end of the step
// would have left less than the vessel holds: the result is the one between.
TEST(PressurizedStep, ThePressureIsWhereTheVolumesFillTheVessel) {
    VesselRun run;
    run.knobs().heat_load_w = 0.95 * run.steady_load_w();
    const PressurizedStep step = run.advance(1.0);
    EXPECT_GT(step.vessel.end.pressure_pa, operating_pa + 1.0e4);
    EXPECT_EQ(step.loop.end.system_pressure_pa, step.vessel.end.pressure_pa);
    EXPECT_NEAR(step.vessel.water_volume_m3 + step.vessel.steam_volume_m3, 10.0, 1e-10);
    EXPECT_GT(step.loop.surge_flow_kg_per_s, 0.0);
}

TEST(PressurizedStep, TheStepIsOfFirstOrder) {
    std::vector<double> pressure;
    for (const int steps : {40, 80, 160, 320}) {
        VesselRun run;
        run.set_accuracy(1.0e-10); // round-off over the short steps
        for (int n = 0; n < steps; ++n) {
            const double time_s = 10.0 * (n + 1) / steps;
            run.knobs().heat_load_w = (1.0 - (0.0005 * time_s)) * run.steady_load_w();
            run.advance(10.0 / steps);
        }
        pressure.push_back(run.vessel().pressure_pa);
    }
    EXPECT_GT(pressure.back(), operating_pa + 1.0e4);
    for (std::size_t n = 0; n + 2 < pressure.size(); ++n) {
        EXPECT_NEAR(
            std::log2((pressure[n] - pressure[n + 1]) / (pressure[n + 1] - pressure[n + 2])), 1.0,
            0.2);
    }
}

// Water that left the vessel saturated boils on its way as the pressure falls on: the surge line
// holds water and steam, and every balance closes.
TEST(PressurizedStep, TheSurgeLineBoilsAsThePressureFalls) {
    VesselRun run;
    run.devices().heaters = 0.0;
    run.knobs().heat_load_w = 1.05 * run.steady_load_w();
    const std::size_t surge = run.mesh().first_cell[index_of(small_network(), "surge")];
    double least_ratio = 1.0; // of the density to that of saturated water
    for (int n = 0; n < 300; ++n) {
        const PressurizedStep step = run.advance(0.25);
        const double saturated =
            nts::th::saturation_at(step.vessel.end.pressure_pa).value().liquid.density_kg_per_m3;
        least_ratio = std::min(least_ratio, step.loop.end.density_kg_per_m3[surge] / saturated);
    }
    EXPECT_LT(run.vessel().pressure_pa, operating_pa - 2.0e5);
    EXPECT_LT(least_ratio, 0.999);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
    EXPECT_GT(loop_heat_capacity_j_per_k(run.mesh(), run.loop(), 1.0), 0.0);
}

// The spray comes from the cold leg: with its pump at rest there is none, and by hand it is what
// the hand says at any pressure.
TEST(PressurizedStep, TheSprayNeedsTheFlowOfItsLeg) {
    VesselRun run;
    run.devices().spray = 0.5;
    const PressurizedStep driven = run.advance(1.0);
    EXPECT_NEAR(driven.loop.spray_flow_kg_per_s, 3.5, 1e-6);
    const std::size_t cold = run.mesh().spray_legs.at(0).cell;
    EXPECT_NEAR(driven.loop.spray_enthalpy_w,
                driven.loop.spray_flow_kg_per_s * driven.loop.end.x.enthalpy_j_per_kg[cold], 1.0);
    EXPECT_LT(driven.vessel.end.pressure_pa, operating_pa);
    run.knobs().core_flow_kg_per_s *= 0.5;
    const PressurizedStep slowed = run.advance(1.0);
    EXPECT_NEAR(slowed.loop.spray_flow_kg_per_s, 1.75, 0.02);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

// Legs without a flow at the steady state are compared with that of the running pump: a surge line
// gives nothing, a leg whose pump starts gives its part.
TEST(PressurizedStep, ALegWithoutFlowIsComparedWithARunningPump) {
    Pressurizer vessel = small_vessel();
    vessel.spray_from = {"surge", "cold"};
    const LoopNetwork network = network_with(vessel);
    const LoopMesh mesh = make_loop_mesh(network).value();
    const SteadyLoop steady = solve_steady_loop(network, small_core(), 1.0e-12).value();
    const std::vector<double> reference = spray_reference_flow(network, mesh, steady.state.x);
    ASSERT_EQ(reference.size(), 2U);
    EXPECT_NEAR(reference[0], small_core().flow_kg_per_s, 1e-6);
    EXPECT_NEAR(reference[1], small_core().flow_kg_per_s, 1e-6);
    VesselRun run(vessel);
    run.devices().spray = 1.0;
    const PressurizedStep step = run.advance(0.5);
    EXPECT_NEAR(step.loop.spray_flow_kg_per_s, 3.5, 0.05); // the cold leg's half
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

// Only the vessel's own branch may hold steam: a second one that ends in a plenum may not.
TEST(PressurizedStep, AnotherBranchDoesNotBoil) {
    LoopNetwork network = network_with(small_vessel());
    network.components.push_back(
        {.name = "stub", .data = nts::test::small_pipe(2.0, 4.0, 4.0), .walls = {}});
    network.components.push_back(
        {.name = "end",
         .data = Plenum{.volume_m3 = 1.0, .bottom_elevation_m = 3.0, .top_elevation_m = 5.0},
         .walls = {}});
    nts::test::connect(network, "top", "stub.inlet");
    nts::test::connect(network, "stub.outlet", "end");
    const LoopMesh mesh = make_loop_mesh(network).value();
    for (const LoopCell& cell : mesh.cells) {
        const std::string& name = network.components[cell.component].name;
        EXPECT_EQ(cell.may_boil, name == "surge" || name == "pressure") << name;
    }
}

// A step does not depend on what was tried before it from the same state.
TEST(PressurizedStep, AStepTakenAgainGivesTheSameNumbers) {
    VesselRun run;
    run.knobs().heat_load_w *= 0.97;
    run.advance(0.5);
    const PressurizedStep once = run.attempt(0.25).value();
    EXPECT_TRUE(run.attempt(2.0).has_value());
    const PressurizedStep again = run.attempt(0.25).value();
    EXPECT_EQ(once.vessel.end.pressure_pa, again.vessel.end.pressure_pa);
    EXPECT_EQ(once.vessel.end.water_mass_kg, again.vessel.end.water_mass_kg);
    EXPECT_EQ(once.loop.end.x.enthalpy_j_per_kg, again.loop.end.x.enthalpy_j_per_kg);
    EXPECT_EQ(once.loop.end.x.flow_kg_per_s, again.loop.end.x.flow_kg_per_s);
}

TEST(PressurizedStep, StepsOfAnHourAreSolved) {
    VesselRun run;
    for (int n = 0; n < 5; ++n) {
        run.advance(3600.0);
    }
    EXPECT_NEAR(run.vessel().pressure_pa, operating_pa, 1.0);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

// The message of the step at which a load that stays changed ends the run.
std::string end_of(VesselRun& run, double load) {
    run.knobs().heat_load_w = load * run.steady_load_w();
    for (int n = 0; n < 4000; ++n) {
        const auto step = run.attempt(0.5);
        if (!step) {
            return step.error();
        }
        run.advance(0.5);
    }
    return "none";
}

TEST(PressurizedStep, ARunStopsWhereTheVesselCannotFollow) {
    Pressurizer shut = small_vessel();
    shut.relief_valves.capacity = 0.0;
    shut.safety_valves.capacity = 0.0;
    shut.spray.capacity = 0.0;
    shut.relief_tank.reset();
    VesselRun squeezed(shut);
    const std::string passed = end_of(squeezed, 0.9);
    EXPECT_TRUE(passed.contains("the pressure passes 20.000 MPa")) << passed;

    VesselRun filled; // behind its spray, below the relief valves
    const std::string full = end_of(filled, 0.97);
    EXPECT_TRUE(full.contains("the pressurizer is full of water")) << full;

    VesselRun drained;
    const std::string empty = end_of(drained, 1.1);
    EXPECT_TRUE(empty.contains("the pressurizer has no water left")) << empty;
}

// Above 16.53 MPa saturated water is in region 3 of the water properties, some of it in the surge
// line.
TEST(PressurizedStep, TheSafetyValvesHoldThePressure) {
    Pressurizer vessel = small_vessel();
    vessel.relief_valves.capacity = 0.0;
    vessel.spray.capacity = 0.0;
    VesselRun run(vessel);
    run.knobs().heat_load_w = 0.93 * run.steady_load_w();
    double highest = 0.0;
    double released = 0.0;
    for (int n = 0; n < 80; ++n) {
        const PressurizedStep step = run.advance(0.5);
        highest = std::max(highest, step.vessel.end.pressure_pa);
        released = std::max(released, step.vessel.safety_kg_per_s);
    }
    EXPECT_GT(highest, 17.24e6);
    EXPECT_LT(highest, 17.75e6);
    EXPECT_GT(released, 1.0);
    // From there down again through the border of the regions.
    run.knobs().heat_load_w = 1.05 * run.steady_load_w();
    for (int n = 0; n < 120; ++n) {
        run.advance(0.5);
    }
    EXPECT_LT(run.vessel().pressure_pa, 16.4e6);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

} // namespace
