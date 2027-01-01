// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// A plant whose pressurizer is full of water, its first steam and its last, the letdown by itself
// and the auxiliary spray (TM §17.3, §17.7; milestone 5 plan §5), on a small loop around a core
// that answers in closed form. The vessel alone against the independent reference is
// tests/verification/full_pressurizer_test.cpp.

#include "nts/plant/loop_boron.hpp"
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
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <iostream>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "small_plant.hpp"

namespace {

using namespace nts::plant; // NOLINT(google-build-using-namespace): the test is about this module
using nts::test::index_of;
using nts::test::small_core;
using nts::test::small_network;

constexpr double cold_pa = 2.5e6;
constexpr double vessel_m3 = 10.0;
constexpr double heater_w = 1.0e6;

double water_enthalpy(double pressure_pa, double temperature_k) {
    return nts::th::water_state_pt(pressure_pa, temperature_k).value().properties.enthalpy_j_per_kg;
}

// Some 50 m^3 of water beside a vessel of 10 m^3.
LoopNetwork network_with(std::optional<double> water_k, double water_m3) {
    LoopNetwork network = small_network();
    network.components[index_of(network, "pressure")].data = Pressurizer{
        .volume_m3 = vessel_m3,
        .water_volume_m3 = water_m3,
        .water_temperature_k = water_k,
        .proportional_heaters = {.capacity = 0.2 * heater_w,
                                 .none_at_pa = 15.6e6,
                                 .full_at_pa = 15.4e6},
        .backup_heaters = {.capacity = 0.8 * heater_w,
                           .none_at_pa = 15.21e6,
                           .full_at_pa = 15.17e6},
        .spray_from = {},
        .relief_valves = {.capacity = 10.0, .none_at_pa = 16.20e6, .full_at_pa = 16.30e6}};
    std::get<Pipe>(network.components[index_of(network, "surge")].data).flow_area_m2 = 0.03;
    network.charging = Charging{.into = "cold",
                                .letdown_from = "suction",
                                .flow_kg_per_s = 1.0,
                                .enthalpy_j_per_kg = water_enthalpy(cold_pa, 320.0),
                                .largest_flow_kg_per_s = 4.0,
                                .largest_letdown_kg_per_s = 5.0,
                                .spray_enthalpy_j_per_kg = water_enthalpy(cold_pa, 310.0)};
    return network;
}

PressurizerKnobs heaters_off() {
    PressurizerKnobs knobs;
    knobs.heaters = 0.0;
    return knobs;
}

SteadyCore cold_core(double temperature_k = 333.0) {
    SteadyCore core = small_core();
    core.system_pressure_pa = cold_pa;
    core.inlet_enthalpy_j_per_kg = water_enthalpy(cold_pa, temperature_k);
    core.heat_w = 1.0e6;
    return core;
}

// The plant taken through time; every step is checked for the balance of mass and energy of loop
// and vessel together.
class FullRun {
public:
    explicit FullRun(LoopNetwork network, SteadyCore core = cold_core())
        : network_(std::move(network)), core_(std::move(core)),
          mesh_(make_loop_mesh(network_).value()),
          steady_(solve_steady_loop(network_, core_, 1.0e-12).value()), loop_(steady_.state),
          vessel_(steady_pressurizer(data(), core_.system_pressure_pa, heaters_off()).value()),
          knobs_{.system_pressure_pa = 0.0,
                 .heat_load_w = steady_.heat_load_w,
                 .core_flow_kg_per_s = core_.flow_kg_per_s,
                 .pumps = pumps_for_core_flow(mesh_)} {
        devices_.heaters = 0.0;
    }

    [[nodiscard]] std::expected<PressurizedStep, std::string> attempt(double step_s) {
        PressurizedStepMemory memory;
        memory.held_back_kg_per_pa = held_back_;
        const SteadyCore core = core_;
        auto step = advance_pressurized_loop(
            network_, mesh_, loop_, vessel_, knobs_, devices_, step_s,
            [core](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
                const double ratio = inlet.flow_kg_per_s / core.flow_kg_per_s;
                const double outlet = inlet.enthalpy_j_per_kg + (core.heat_w / inlet.flow_kg_per_s);
                return CoreAnswer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                                  .outlet_enthalpy_j_per_kg = outlet,
                                  .pressure_drop_pa =
                                      core.pressure_drop_pa * ratio * std::abs(ratio),
                                  .streams = {.inlet_flow_kg_per_s = {inlet.flow_kg_per_s},
                                              .outlet_flow_kg_per_s = {inlet.flow_kg_per_s},
                                              .outlet_enthalpy_j_per_kg = {outlet}}};
            },
            memory, accuracy_);
        next_held_back_ = memory.held_back_kg_per_pa;
        return step;
    }

    PressurizedStep advance(double step_s) {
        const auto step = attempt(step_s);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            failed_ = true;
            return {};
        }
        const double mass_before = mass();
        const double energy_before = energy();
        const double loss = vessel_.heat_loss_w;
        loop_ = step->loop.end;
        vessel_ = step->vessel.end;
        held_back_ = next_held_back_;
        const ChargedWater& charged = step->loop.charged;
        const double valves = step->vessel.relief_kg_per_s + step->vessel.safety_kg_per_s;
        const double mass_in = charged.entering_kg_per_s + charged.sprayed_kg_per_s -
                               charged.letdown_kg_per_s - valves;
        const double heat_in = core_.heat_w + step->loop.pump_power_w - step->loop.heat_load_w +
                               step->loop.charging_w +
                               (charged.sprayed_kg_per_s * charged.spray_enthalpy_j_per_kg) +
                               step->vessel.heater_w - loss - (step->vessel.valve_heat_j / step_s);
        mass_defect_ = std::max(mass_defect_, std::abs(mass() - mass_before - (mass_in * step_s)) /
                                                  (core_.flow_kg_per_s * step_s));
        energy_defect_ =
            std::max(energy_defect_, std::abs(energy() - energy_before - (heat_in * step_s)) /
                                         (steady_.state.circuits.front().heat_scale_w * step_s));
        EXPECT_NEAR((step->vessel.water_volume_m3 + step->vessel.steam_volume_m3) / vessel_m3, 1.0,
                    1e-8);
        time_ += step_s;
        return *step;
    }

    [[nodiscard]] double mass() const {
        return loop_mass_kg(mesh_, loop_) + vessel_.water_mass_kg + vessel_.steam_mass_kg;
    }
    [[nodiscard]] double energy() const { // internal
        return loop_energy_j(mesh_, loop_) +
               (vessel_.water_mass_kg * vessel_.water_enthalpy_j_per_kg) +
               (vessel_.steam_mass_kg * vessel_.steam_enthalpy_j_per_kg) -
               ((loop_volume_m3(mesh_) + vessel_m3) * vessel_.pressure_pa);
    }
    [[nodiscard]] const Pressurizer& data() const {
        return std::get<Pressurizer>(network_.components[index_of(network_, "pressure")].data);
    }

    LoopKnobs& knobs() { return knobs_; }
    PressurizerKnobs& devices() { return devices_; }
    [[nodiscard]] const PressurizerState& vessel() const { return vessel_; }
    [[nodiscard]] const LoopMesh& mesh() const { return mesh_; }
    [[nodiscard]] const LoopTimeState& loop() const { return loop_; }
    [[nodiscard]] double mass_defect() const { return mass_defect_; }
    [[nodiscard]] double energy_defect() const { return energy_defect_; }
    [[nodiscard]] double time() const { return time_; }
    [[nodiscard]] bool failed() const { return failed_; }
    void set_accuracy(double accuracy) { accuracy_ = accuracy; }

private:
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
    double next_held_back_ = 0.0;
    double mass_defect_ = 0.0;
    double energy_defect_ = 0.0;
    double time_ = 0.0;
    bool failed_ = false;
};

void expect_balanced(const FullRun& run) {
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

TEST(FullPressurizer, AFullPlantStaysAsItIs) {
    FullRun run(network_with(333.0, vessel_m3));
    EXPECT_EQ(run.vessel().steam_mass_kg, 0.0);
    const double mass = run.vessel().water_mass_kg;
    for (int n = 0; n < 1000; ++n) {
        run.advance(0.5);
    }
    EXPECT_NEAR(run.vessel().water_mass_kg, mass, 1e-9 * mass);
    EXPECT_NEAR(run.vessel().pressure_pa, cold_pa, 1e-7 * cold_pa);
    EXPECT_EQ(run.vessel().steam_mass_kg, 0.0);
    expect_balanced(run);
}

// More charged than let down: the pressure is the one at which all water, heavier by what came in,
// still has the volume of the plant. The water keeps its temperatures but for the work.
TEST(FullPressurizer, WaterTooMuchRaisesThePressureByItsCompression) {
    FullRun run(network_with(333.0, vessel_m3));
    run.knobs().charging.letdown_kg_per_s = 0.9;
    const double volume = loop_volume_m3(run.mesh()) + vessel_m3;
    const double before = run.mass();
    for (int n = 0; n < 20; ++n) {
        run.advance(5.0);
    }
    const double rise = run.vessel().pressure_pa - cold_pa;
    EXPECT_NEAR(run.mass() - before, 10.0, 1e-6);
    // Its density along the work of the pressure, dh = dp / rho, from the properties themselves.
    const double enthalpy = water_enthalpy(cold_pa, 333.0);
    const auto density = [&](double more_pa) {
        return nts::th::water_state_ph(cold_pa + more_pa, enthalpy + (more_pa / 985.0))
            .value()
            .properties.density_kg_per_m3;
    };
    const double estimate = 10.0 * 1.0e5 / (volume * (density(1.0e5) - density(0.0)));
    EXPECT_NEAR(rise / estimate, 1.0, 0.03);
    EXPECT_GT(rise, 2.0e5);
    expect_balanced(run);
}

// The heaters warm the full vessel while the letdown keeps its pressure; at saturation the first
// steam forms and drives the water out. Then the letdown keeps the water instead, and the auxiliary
// spray takes the last steam away again.
TEST(FullPressurizer, SteamComesAndGoesWithoutAJumpOfThePressure) {
    FullRun run(network_with(470.0, vessel_m3));
    run.set_accuracy(1.0e-10); // as in production; the surge turns round
    run.devices().held_pressure_pa = cold_pa;
    // Near saturation few heaters do: each kilogram of steam drives some 65 kg of water out.
    constexpr double strong_s = 1000.0;
    constexpr double weak = 0.05;
    double first_steam_s = 0.0;
    double largest = 0.0;
    double smallest = 5.0;
    while (!run.failed() && run.time() < 3.0e4 && run.vessel().steam_mass_kg < 20.0) {
        run.devices().heaters = run.time() < strong_s ? 1.0 : weak;
        const PressurizedStep step = run.advance(20.0);
        EXPECT_NEAR(run.vessel().pressure_pa, cold_pa, 1e-9 * cold_pa);
        largest = std::max(largest, step.loop.charged.letdown_kg_per_s);
        smallest = std::min(smallest, step.loop.charged.letdown_kg_per_s);
        if (first_steam_s == 0.0 && run.vessel().steam_mass_kg > 0.0) {
            first_steam_s = run.time();
        }
    }
    // The water that is left at 497.1 K and what the surge took along have the heaters' heat.
    const double heat_j = heater_w * (strong_s + (weak * (first_steam_s - strong_s)));
    const double water_kg = 1.0 / nts::th::saturation_at(cold_pa).value().liquid.density_kg_per_m3;
    const double needed_j =
        (vessel_m3 / water_kg) * (nts::th::saturation_at(cold_pa).value().liquid.enthalpy_j_per_kg -
                                  water_enthalpy(cold_pa, 470.0));
    EXPECT_NEAR(heat_j / needed_j, 1.02, 0.02);
    EXPECT_GT(smallest, 1.0); // more than comes in
    EXPECT_LT(largest, 5.0);
    EXPECT_GE(run.vessel().steam_mass_kg, 20.0);

    run.devices().held_pressure_pa.reset();
    run.devices().heaters = 0.0;
    run.devices().held_water_volume_m3 = 8.5;
    PressurizedStep step;
    for (int n = 0; n < 20; ++n) {
        step = run.advance(20.0);
    }
    const double held = step.vessel.water_volume_m3;
    const double letdown = step.loop.charged.letdown_kg_per_s;
    EXPECT_TRUE(std::abs(held - 8.5) <= 1e-9 * vessel_m3 || letdown == 0.0 || letdown == 5.0);

    run.devices().held_water_volume_m3.reset();
    run.knobs().charging = {.flow_kg_per_s = 2.0, .sprayed_part = 0.9, .letdown_kg_per_s = 0.2};
    double highest = 0.0;
    for (int n = 0; n < 4000 && !run.failed() && run.vessel().steam_mass_kg > 0.0; ++n) {
        step = run.advance(5.0);
        highest = std::max(highest, run.vessel().pressure_pa);
    }
    EXPECT_EQ(run.vessel().steam_mass_kg, 0.0);
    EXPECT_LT(highest, 3.0e6);
    EXPECT_NEAR(step.loop.charged.sprayed_kg_per_s, 1.8, 1e-12);
    run.knobs().charging.letdown_kg_per_s = 2.0;
    for (int n = 0; n < 5; ++n) {
        run.advance(5.0);
    }
    EXPECT_EQ(run.vessel().steam_mass_kg, 0.0);
    expect_balanced(run);
}

// With a letdown by hand the pressure falls to first steam, which then carries it up again.
TEST(FullPressurizer, HeatingToFirstSteamIsOfFirstOrder) {
    std::vector<double> pressure;
    for (const int steps : {50, 100, 200, 400}) {
        FullRun run(network_with(495.0, vessel_m3));
        run.set_accuracy(1.0e-11);
        run.devices().heaters = 0.3;
        run.knobs().charging.letdown_kg_per_s = 1.5;
        for (int n = 0; n < steps; ++n) {
            run.advance(1600.0 / steps);
        }
        EXPECT_GT(run.vessel().steam_mass_kg, 1.0);
        pressure.push_back(run.vessel().pressure_pa);
        std::cout << steps << " steps: " << pressure.back() << " Pa\n";
    }
    EXPECT_NEAR(std::log2((pressure[0] - pressure[1]) / (pressure[1] - pressure[2])), 1.0, 0.1);
    EXPECT_NEAR(std::log2((pressure[1] - pressure[2]) / (pressure[2] - pressure[3])), 1.0, 0.1);
}

// A letdown between its bounds holds what it is to hold; at a bound the plant goes its way.
TEST(FullPressurizer, TheLetdownHoldsWithinItsBounds) {
    FullRun run(network_with(std::nullopt, 6.0), [] {
        SteadyCore core = cold_core(480.0);
        return core;
    }());
    run.devices().held_water_volume_m3 = 5.99;
    PressurizedStep step;
    for (int n = 0; n < 30; ++n) {
        step = run.advance(2.0);
    }
    EXPECT_NEAR(step.vessel.water_volume_m3, 5.99, 1e-9 * vessel_m3);
    EXPECT_GT(step.loop.charged.letdown_kg_per_s, 0.0);
    EXPECT_LT(step.loop.charged.letdown_kg_per_s, 5.0);
    run.devices().held_water_volume_m3 = 4.0; // far off: as fast as it can
    step = run.advance(2.0);
    EXPECT_EQ(step.loop.charged.letdown_kg_per_s, 5.0);
    EXPECT_GT(step.vessel.water_volume_m3, 4.0);
    run.devices().held_water_volume_m3 = 7.0;
    step = run.advance(2.0);
    EXPECT_EQ(step.loop.charged.letdown_kg_per_s, 0.0);
    EXPECT_LT(step.vessel.water_volume_m3, 7.0);
    expect_balanced(run);
}

// A relief valve open by hand lets steam off, then water, and the full vessel falls back to
// saturation.
TEST(FullPressurizer, AValvePassesWaterWhenTheSteamIsGone) {
    FullRun run(network_with(490.0, vessel_m3));
    run.devices().relief_valves = 0.1;
    double water_kg = 0.0;
    double steam_kg = 0.0;
    for (int n = 0; n < 60; ++n) {
        const PressurizedStep step = run.advance(2.0);
        water_kg += step.vessel.valve_water_kg;
        steam_kg += (2.0 * step.vessel.relief_kg_per_s) - step.vessel.valve_water_kg;
    }
    EXPECT_GT(water_kg, 1.0);
    EXPECT_GT(steam_kg, 1.0);
    EXPECT_LT(run.vessel().pressure_pa, cold_pa);
    EXPECT_NEAR(water_kg + steam_kg, 120.0, 1e-9);
    expect_balanced(run);
}

// The boron of what is charged, let down and sprayed, over loop and vessel together.
TEST(FullPressurizer, TheSprayBringsItsBoronIntoTheVessel) {
    const LoopNetwork network = network_with(std::nullopt, 6.0);
    FullRun run(network, cold_core(480.0));
    run.knobs().charging = {.flow_kg_per_s = 3.0, .sprayed_part = 0.5, .letdown_kg_per_s = 1.0};
    std::vector<double> ppm(run.mesh().cells.size(), 500.0);
    constexpr double charged_ppm = 2000.0;
    for (int n = 0; n < 20; ++n) {
        const LoopTimeState before = run.loop();
        const PressurizerState vessel = run.vessel();
        const PressurizedStep step = run.advance(5.0);
        const auto after = advance_boron(
            network, run.mesh(), before, step.loop, 5.0, ppm, charged_ppm,
            CoreBoron{.held_ppm = {0.0}, .passes = {1.0}}, {},
            {.start_kg = vessel.water_mass_kg, .end_kg = step.vessel.end.water_mass_kg});
        ASSERT_TRUE(after.has_value()) << after.error();
        const auto held = [&](const LoopTimeState& state, const PressurizerState& water,
                              const std::vector<double>& own) {
            return loop_boron_kg(run.mesh(), state, own) +
                   (1.0e-6 * water.water_mass_kg * own[run.mesh().boundary]);
        };
        const double change =
            held(run.loop(), run.vessel(), after->cell_ppm) - held(before, vessel, ppm);
        const double received = boron_received_kg(
            run.mesh(), step.loop, 5.0, *after, charged_ppm,
            {.start_kg = vessel.water_mass_kg, .end_kg = step.vessel.end.water_mass_kg});
        EXPECT_NEAR(change, received, 1e-9 * held(before, vessel, ppm));
        ppm = after->cell_ppm;
    }
    const double sprayed = 1.5 * 100.0 * (charged_ppm - 500.0) / run.vessel().water_mass_kg;
    EXPECT_NEAR(ppm[run.mesh().boundary] - 500.0, sprayed, 0.1 * sprayed);
}

TEST(FullPressurizer, StepsOfAnHourAndStepsTakenAgain) {
    FullRun run(network_with(333.0, vessel_m3));
    run.devices().held_pressure_pa = cold_pa;
    run.devices().heaters = 0.5;
    for (int n = 0; n < 3; ++n) {
        run.advance(3600.0);
    }
    expect_balanced(run);
    const PressurizedStep once = run.attempt(10.0).value();
    EXPECT_TRUE(run.attempt(100.0).has_value());
    const PressurizedStep again = run.attempt(10.0).value();
    EXPECT_EQ(once.vessel.end.pressure_pa, again.vessel.end.pressure_pa);
    EXPECT_EQ(once.loop.charged.letdown_kg_per_s, again.loop.charged.letdown_kg_per_s);
    EXPECT_EQ(once.loop.end.x.enthalpy_j_per_kg, again.loop.end.x.enthalpy_j_per_kg);
}

// What the letdown is asked to hold may be out of its reach, and the loop may warm or cool: each
// step still ends, on the value or at the letdown's bound.
TEST(FullPressurizer, EveryHoldingStepEnds) {
    const auto pressure = [](double value) {
        PressurizerKnobs devices;
        devices.heaters = 0.1;
        devices.held_pressure_pa = value;
        return devices;
    };
    const auto level = [](double value) {
        PressurizerKnobs devices;
        devices.heaters = 0.1;
        devices.held_water_volume_m3 = value;
        return devices;
    };
    const std::array holdings{pressure(2.5e6), pressure(2.3e6), level(3.99), level(9.5)};
    for (const double water_m3 : {4.0, 9.9, 10.0}) {
        const auto temperature_k = water_m3 == 10.0 ? std::optional(490.0) : std::nullopt;
        const LoopNetwork network = network_with(temperature_k, water_m3);
        for (const double step_s : {1.0, 10.0, 120.0}) {
            for (const double load : {0.5, 1.0, 1.5}) {
                for (std::size_t held = 0; held < holdings.size(); ++held) {
                    FullRun run(network, cold_core(480.0));
                    run.devices() = holdings.at(held);
                    run.knobs().heat_load_w *= load;
                    for (int n = 0; n < 6; ++n) {
                        const auto step = run.attempt(step_s);
                        ASSERT_TRUE(step.has_value())
                            << step.error() << "; water " << water_m3 << ", step " << step_s
                            << ", load " << load << ", holding " << held << ", number " << n;
                        run.advance(step_s);
                    }
                }
            }
        }
    }
}

// Boiling water that gets a little cold spray: with no letdown so much cold water would enter that
// the pressure falls, and a letdown between the bounds still holds it, the surge going out.
TEST(FullPressurizer, AHeldPressureIsNotGivenUpWhereALetdownHoldsIt) {
    for (const double step_s : {10.0, 120.0}) {
        FullRun run(network_with(std::nullopt, 8.0), cold_core());
        run.devices().heaters = 0.018;
        run.devices().held_pressure_pa = cold_pa;
        run.knobs().charging.flow_kg_per_s = 0.3;
        run.advance(step_s);
        run.knobs().charging.sprayed_part = 0.02 / 0.3;
        for (int n = 0; n < 6; ++n) {
            const PressurizedStep step = run.advance(step_s);
            EXPECT_NEAR(step.vessel.end.pressure_pa, cold_pa, 1e-9 * cold_pa) << step_s;
            EXPECT_GT(step.loop.charged.letdown_kg_per_s, 0.3) << step_s;
            EXPECT_LT(step.loop.charged.letdown_kg_per_s, 5.0) << step_s;
            EXPECT_LT(step.loop.surge_flow_kg_per_s, 0.0) << step_s;
        }
        expect_balanced(run);
    }
}

// At rest the vessel is filled exactly where nothing surges. Held from there while the loop cools
// or warms a little, full or with steam.
TEST(FullPressurizer, APressureIsHeldFromRest) {
    for (int tens = 30; tens < 50; ++tens) {
        const double water_k = 10.0 * tens;
        for (const double load : {0.5, 0.99, 1.0, 1.5}) {
            FullRun run(network_with(water_k, vessel_m3));
            run.devices().held_pressure_pa = cold_pa;
            run.knobs().heat_load_w *= load;
            for (int n = 0; n < 3; ++n) {
                const auto tried = run.attempt(10.0);
                ASSERT_TRUE(tried.has_value()) << tried.error() << "; " << water_k << " " << load;
                const PressurizedStep step = run.advance(10.0);
                EXPECT_NEAR(step.vessel.end.pressure_pa, cold_pa, 1e-9 * cold_pa) << water_k;
                EXPECT_GT(step.loop.charged.letdown_kg_per_s, 0.0) << water_k;
                EXPECT_LT(step.loop.charged.letdown_kg_per_s, 5.0) << water_k;
            }
        }
    }
    FullRun run(network_with(std::nullopt, 5.0));
    run.devices().held_pressure_pa = cold_pa;
    run.knobs().heat_load_w *= 0.99;
    EXPECT_NEAR(run.advance(10.0).vessel.end.pressure_pa, cold_pa, 1e-9 * cold_pa);
}

// The water through a valve takes its boron along: where all water has the same, it keeps it.
TEST(FullPressurizer, WaterThroughAValveTakesItsBoronAlong) {
    const LoopNetwork network = network_with(490.0, vessel_m3);
    FullRun run(network);
    run.devices().relief_valves = 0.1;
    constexpr double everywhere_ppm = 1000.0;
    std::vector<double> ppm(run.mesh().cells.size(), everywhere_ppm);
    double water_kg = 0.0;
    const double vessel_kg = run.vessel().water_mass_kg;
    for (int n = 0; n < 60 && water_kg == 0.0; ++n) {
        const LoopTimeState before = run.loop();
        const PressurizerState vessel = run.vessel();
        const PressurizedStep step = run.advance(2.0);
        if (step.vessel.end.steam_mass_kg > 0.0 || vessel.steam_mass_kg > 0.0) {
            continue; // steam takes none along
        }
        water_kg += step.vessel.valve_water_kg;
        const VesselWater water{.start_kg = vessel.water_mass_kg,
                                .end_kg = step.vessel.end.water_mass_kg,
                                .let_off_kg = step.vessel.valve_water_kg};
        const auto after =
            advance_boron(network, run.mesh(), before, step.loop, 2.0, ppm, everywhere_ppm,
                          CoreBoron{.held_ppm = {0.0}, .passes = {1.0}}, {}, water);
        ASSERT_TRUE(after.has_value()) << after.error();
        for (std::size_t cell = 0; cell < ppm.size(); ++cell) {
            EXPECT_NEAR(after->cell_ppm[cell], everywhere_ppm, 1e-8 * everywhere_ppm) << cell;
        }
        // Counted apart: what came in less what left by letdown and valve.
        const double moved =
            1.0e-6 * everywhere_ppm *
            ((2.0 * (step.loop.charged.entering_kg_per_s - step.loop.charged.letdown_kg_per_s)) -
             step.vessel.valve_water_kg);
        EXPECT_NEAR(boron_received_kg(run.mesh(), step.loop, 2.0, *after, everywhere_ppm, water),
                    moved, 1e-9 * std::abs(moved));
    }
    EXPECT_GT(water_kg, 1.0e-4 * vessel_kg);
}

// Hours of a mismatch in one step: the pressure goes far up, in one search.
TEST(FullPressurizer, AFullVesselFindsAPressureFarAway) {
    FullRun run(network_with(333.0, vessel_m3));
    run.knobs().charging.letdown_kg_per_s = 0.0;
    const PressurizedStep step = run.advance(400.0);
    EXPECT_GT(step.vessel.end.pressure_pa, 14.0e6);
    EXPECT_LT(step.vessel.end.pressure_pa, 20.0e6);
}

} // namespace
