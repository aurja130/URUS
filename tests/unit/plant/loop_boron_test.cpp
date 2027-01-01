// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Boron through the loop at known flows (TM §17.2, (17.3)) and the charging that brings it (§17.7).

#include "nts/plant/loop_boron.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurized_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"

#include <gtest/gtest.h>

#include <algorithm>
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

// Charging into the cold leg, letdown out of the suction leg.
Charging some_charging() {
    return {.into = "cold",
            .letdown_from = "suction",
            .flow_kg_per_s = 6.0,
            .enthalpy_j_per_kg = 1.0e6,
            .seal_flow_kg_per_s = 2.0,
            .seal_enthalpy_j_per_kg = 2.4e5};
}

LoopNetwork charged_network() {
    LoopNetwork network = small_network();
    network.charging = some_charging();
    return network;
}

// The small plant from its steady state, whose core passes boron on without holding any.
class BoronRun {
public:
    explicit BoronRun(LoopNetwork network, double start_ppm,
                      std::optional<Pressurizer> vessel = std::nullopt)
        : network_(std::move(network)), core_(small_core()),
          mesh_(make_loop_mesh(network_).value()),
          steady_(solve_steady_loop(network_, core_, 1.0e-12).value()), state_(steady_.state),
          knobs_{.system_pressure_pa = core_.system_pressure_pa,
                 .heat_load_w = steady_.heat_load_w,
                 .core_flow_kg_per_s = core_.flow_kg_per_s,
                 .pumps = pumps_for_core_flow(mesh_)},
          boron_{.cell_ppm = std::vector<double>(mesh_.cells.size(), start_ppm),
                 .stream_inlet_ppm = {},
                 .core_inlet_ppm = start_ppm},
          vessel_data_(std::move(vessel)) {
        if (vessel_data_) {
            vessel_ = steady_pressurizer(*vessel_data_, core_.system_pressure_pa, {}).value();
            knobs_.spray.reference_flow_kg_per_s =
                spray_reference_flow(network_, mesh_, steady_.state.x);
        }
    }

    // One step; what is missing of the boron over what is there is kept.
    void advance(double step_s, double charged_ppm) {
        const LoopStep step = step_of(step_s);
        const CoreBoron core{.held_ppm = {0.0}, .passes = {1.0}};
        const auto boron = advance_boron(network_, mesh_, state_, step, step_s, boron_.cell_ppm,
                                         charged_ppm, core, {}, water_);
        ASSERT_TRUE(boron.has_value()) << boron.error();
        const double before = held();
        const double received =
            boron_received_kg(mesh_, step, step_s, *boron, charged_ppm, vessel_.has_value());
        boron_ = *boron;
        state_ = step.end;
        if (vessel_) {
            vessel_ = next_vessel_;
        }
        defect_ =
            std::max(defect_, std::abs(held() - before - received) / std::max(before, held()));
    }

    [[nodiscard]] double held() const {
        const double vessel = vessel_ ? 1.0e-6 * vessel_->water_mass_kg * ppm("pressure") : 0.0;
        return loop_boron_kg(mesh_, state_, boron_.cell_ppm) + vessel;
    }
    // Of the last cell of the component.
    [[nodiscard]] double ppm(const char* name) const {
        return boron_.cell_ppm[mesh_.first_cell[index_of(network_, name) + 1] - 1];
    }
    [[nodiscard]] double defect() const { return defect_; }
    [[nodiscard]] const LoopBoron& boron() const { return boron_; }
    [[nodiscard]] const LoopMesh& mesh() const { return mesh_; }
    [[nodiscard]] const LoopTimeState& state() const { return state_; }
    LoopKnobs& knobs() { return knobs_; }
    PressurizerKnobs& devices() { return devices_; }
    std::vector<double>& cells() { return boron_.cell_ppm; }

private:
    LoopStep step_of(double step_s) {
        const CoreFunction core =
            [this](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
            const double ratio = inlet.flow_kg_per_s / core_.flow_kg_per_s;
            return CoreAnswer{.outlet_flow_kg_per_s = inlet.flow_kg_per_s,
                              .outlet_enthalpy_j_per_kg =
                                  inlet.enthalpy_j_per_kg + (core_.heat_w / inlet.flow_kg_per_s),
                              .pressure_drop_pa = core_.pressure_drop_pa * ratio * std::abs(ratio),
                              .streams = {.inlet_flow_kg_per_s = {inlet.flow_kg_per_s},
                                          .outlet_flow_kg_per_s = {inlet.flow_kg_per_s},
                                          .outlet_enthalpy_j_per_kg = {}}};
        };
        if (!vessel_) {
            LoopStepMemory memory;
            auto step = advance_loop(network_, mesh_, state_, knobs_, step_s, core, memory);
            EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
            return step ? std::move(*step) : LoopStep{};
        }
        PressurizedStepMemory memory;
        auto step = advance_pressurized_loop(network_, mesh_, state_, *vessel_, knobs_, devices_,
                                             step_s, core, memory);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            return {};
        }
        next_vessel_ = step->vessel.end;
        water_ = {.start_kg = vessel_->water_mass_kg, .end_kg = next_vessel_.water_mass_kg};
        return std::move(step->loop);
    }

    LoopNetwork network_;
    SteadyCore core_;
    LoopMesh mesh_;
    SteadyLoop steady_;
    LoopTimeState state_;
    LoopKnobs knobs_;
    LoopBoron boron_;
    std::optional<Pressurizer> vessel_data_;
    std::optional<PressurizerState> vessel_;
    PressurizerState next_vessel_;
    VesselWater water_;
    PressurizerKnobs devices_;
    double defect_ = 0.0;
};

// The steady loop with charging: mass and heat close, the steam generators get less by what the
// letdown carries away, and the pump passes the seal water on.
TEST(LoopBoron, ChargingCountsInTheSteadyBalances) {
    const LoopNetwork network = charged_network();
    const SteadyLoop with = solve_steady_loop(network, small_core(), 1.0e-12).value();
    const SteadyLoop without = solve_steady_loop(small_network(), small_core(), 1.0e-12).value();
    const double letdown_enthalpy =
        with.cells[index_of(network, "suction")].front().enthalpy_j_per_kg;
    const double loss = (8.0 * letdown_enthalpy) - (6.0 * 1.0e6) - (2.0 * 2.4e5);
    EXPECT_NEAR(with.charging_w, -loss, 1e-9 * loss);
    EXPECT_EQ(with.charged.letdown_kg_per_s, 8.0);
    EXPECT_NEAR(with.heat_load_w, small_core().heat_w + with.pump_power_w - loss,
                1e-9 * with.heat_load_w);
    EXPECT_LT(with.heat_load_w, without.heat_load_w - (0.9 * loss));
    // In connection order: 5 into the pump, 6 out of it, 7 out of the cold leg.
    const std::vector<double>& flow = with.connection_flow_kg_per_s;
    EXPECT_NEAR(flow[7], 3000.0, 1e-7);
    EXPECT_NEAR(flow[6], 3000.0 - 6.0, 1e-7);
    EXPECT_NEAR(flow[5], 3000.0 - 8.0, 1e-7);
}

TEST(LoopBoron, ChargingWithoutFlowPastItIsNamed) {
    LoopNetwork network = small_network();
    Charging charging = some_charging();
    charging.letdown_from = "surge";
    network.charging = charging;
    const auto mesh = make_loop_mesh(network);
    ASSERT_FALSE(mesh.has_value());
    EXPECT_TRUE(mesh.error().contains("charging: pipe surge")) << mesh.error();
}

// With the loop's own boron in the charged water nothing changes, whatever flow and heat do.
TEST(LoopBoron, UniformBoronStays) {
    BoronRun run(charged_network(), 1000.0);
    const double load = run.knobs().heat_load_w;
    for (int n = 1; n <= 200; ++n) {
        run.knobs().heat_load_w = load * (1.0 + (0.05 * std::sin(0.1 * n)));
        run.knobs().charging.flow_kg_per_s = 6.0 + (4.0 * std::cos(0.1 * n));
        run.advance(n % 3 == 0 ? 2.0 : 0.5, 1000.0);
    }
    for (const double ppm : run.boron().cell_ppm) {
        EXPECT_NEAR(ppm, 1000.0, 1e-9);
    }
}

// Injected less removed is the change of the content: clean and borated water, load and pressure
// moving, the surge going both ways.
TEST(LoopBoron, BoronMassBalances) {
    BoronRun run(charged_network(), 800.0);
    const double load = run.knobs().heat_load_w;
    for (int n = 1; n <= 200; ++n) {
        run.knobs().heat_load_w = load * (1.0 + (0.05 * std::sin(0.1 * n)));
        run.knobs().system_pressure_pa = 15.5e6 + (1.0e5 * std::sin(0.07 * n));
        run.advance(0.5, n < 100 ? 0.0 : 7000.0);
    }
    EXPECT_LE(run.defect(), 1e-10);
    EXPECT_GT(run.ppm("cold"), 810.0);
}

// The same with a pressurizer, whose water has its own boron: the surge brings it and takes it, the
// spray too, and what boils or condenses carries none.
TEST(LoopBoron, ThePressurizerHasItsOwnBoron) {
    const Pressurizer vessel{
        .volume_m3 = 10.0,
        .water_volume_m3 = 6.0,
        .proportional_heaters = {.capacity = 80.0e3, .none_at_pa = 15.6e6, .full_at_pa = 15.4e6},
        .spray = {.capacity = 7.0, .none_at_pa = 15.68e6, .full_at_pa = 16.03e6},
        .spray_from = {"cold"}};
    LoopNetwork network = charged_network();
    network.components[index_of(network, "pressure")].data = vessel;
    BoronRun run(network, 1000.0, vessel);
    const double load = run.knobs().heat_load_w;
    run.advance(1.0, 1000.0);
    EXPECT_NEAR(run.ppm("pressure"), 1000.0, 1e-9);
    // Steam that condenses on the spray thins the water by its share.
    run.devices().spray = 1.0;
    for (int n = 0; n < 20; ++n) {
        run.advance(1.0, 1000.0);
    }
    EXPECT_LT(run.ppm("pressure"), 999.0);
    EXPECT_GT(run.ppm("pressure"), 980.0);
    run.devices().spray.reset();
    for (int n = 1; n <= 100; ++n) {
        run.knobs().heat_load_w = load * (1.0 + (0.03 * std::sin(0.1 * n)));
        run.advance(1.0, 7000.0);
    }
    EXPECT_LE(run.defect(), 1e-10);
    EXPECT_GT(run.ppm("cold"), run.ppm("pressure") + 10.0);
}

// A pulse in the first cell of the cold leg leaves it as from N mixed cells in series: at implicit
// steps the mean is N tau and the variance N (tau^2 + tau dt), tau the turnover of one cell.
TEST(LoopBoron, APulsePassesAPipeAsMixedCellsInSeries) {
    constexpr std::size_t cells = 10;
    LoopNetwork network = small_network();
    std::get<Pipe>(network.components[index_of(network, "cold")].data).cells = cells;
    std::get<Plenum>(network.components[index_of(network, "bottom")].data).volume_m3 *= 1.0e6;
    BoronRun run(network, 0.0);
    const std::size_t first = run.mesh().first_cell[index_of(network, "cold")];
    run.cells()[first] = 1.0;
    const double held = run.mesh().cells[first].volume_m3 * run.state().density_kg_per_m3[first];
    const double tau = held / small_core().flow_kg_per_s;
    constexpr double step_s = 0.02;
    double sum = 0.0;
    double mean = 0.0;
    double square = 0.0;
    for (int n = 1; n <= 250; ++n) {
        run.advance(step_s, 0.0);
        const double left = run.ppm("cold");
        const double time = step_s * n;
        sum += left;
        mean += left * time;
        square += left * time * time;
    }
    mean /= sum;
    const double variance = (square / sum) - (mean * mean);
    // The first cell gives already at the end of the first step.
    EXPECT_NEAR(mean, (cells * tau) + step_s, 1e-3 * cells * tau);
    EXPECT_NEAR(variance, cells * ((tau * tau) + (tau * step_s)), 1e-3 * variance);
}

// A loop that turns over far faster than it is diluted falls as one mixed volume, C0 exp(-W t / M).
TEST(LoopBoron, DilutionFallsAsOneMixedVolume) {
    BoronRun run(charged_network(), 1000.0);
    const double mass = loop_mass_kg(run.mesh(), run.state());
    const double tenth_s = 0.1 * mass / 8.0;
    constexpr int steps = 200;
    for (int n = 0; n < steps; ++n) {
        run.advance(tenth_s / steps, 0.0);
    }
    const double left = run.held() * 1.0e6 / mass;
    std::cout << "after a tenth: " << left << " ppm, one mixed volume " << 1000.0 * std::exp(-0.1)
              << "\n";
    EXPECT_NEAR(left, 1000.0 * std::exp(-0.1), 0.02 * 1000.0 * std::exp(-0.1));
}

} // namespace
