// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The loop over time steps (TM §17.8, §17.9; milestone 4 plan §5) around a core that answers in
// closed form: it holds no water of its own, takes up a given heat and loses pressure with the
// square of its flow.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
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

constexpr double tolerance = 1.0e-12;

CoreFunction core_of(const SteadyCore& steady, double heat_w) {
    return [steady, heat_w](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
        const double flow = inlet.flow_kg_per_s;
        const double enthalpy = inlet.enthalpy_j_per_kg;
        const double ratio = flow / steady.flow_kg_per_s;
        return CoreAnswer{.outlet_flow_kg_per_s = flow,
                          .outlet_enthalpy_j_per_kg = enthalpy + (heat_w / flow),
                          .pressure_drop_pa = steady.pressure_drop_pa * ratio * std::abs(ratio)};
    };
}

// A plant at its steady state, taken through time.
class PlantRun {
public:
    explicit PlantRun(LoopNetwork network, SteadyCore core = small_core())
        : network_(std::move(network)), core_(std::move(core)),
          mesh_(make_loop_mesh(network_).value()),
          steady_(solve_steady_loop(network_, core_, tolerance).value()), state_(steady_.state),
          knobs_{.system_pressure_pa = core_.system_pressure_pa,
                 .heat_load_w = steady_.heat_load_w,
                 .core_flow_kg_per_s = core_.flow_kg_per_s,
                 .pumps = pumps_for_core_flow(mesh_)} {}

    LoopKnobs& knobs() { return knobs_; }
    [[nodiscard]] const LoopNetwork& network() const { return network_; }
    [[nodiscard]] const LoopMesh& mesh() const { return mesh_; }
    [[nodiscard]] const SteadyLoop& steady() const { return steady_; }
    LoopTimeState& state() { return state_; }
    void set_heat(double heat_w) { heat_w_ = heat_w; }

    // One step; the largest balance defects over all steps are kept.
    LoopStep advance(double step_s) {
        LoopStepMemory memory;
        const auto step =
            advance_loop(network_, mesh_, state_, knobs_, step_s,
                         core_of(core_, heat_w_.value_or(core_.heat_w)), memory, accuracy_);
        EXPECT_TRUE(step.has_value()) << (step ? "" : step.error());
        if (!step) {
            return {};
        }
        state_ = step->end;
        mass_defect_ = std::max(mass_defect_, std::abs(step->mass_defect));
        energy_defect_ = std::max(energy_defect_, std::abs(step->energy_defect));
        iterations_ = std::max(iterations_, step->iterations);
        return *step;
    }

    void set_accuracy(double accuracy) { accuracy_ = accuracy; }
    // The largest over all steps.
    [[nodiscard]] double mass_defect() const { return mass_defect_; }
    [[nodiscard]] double energy_defect() const { return energy_defect_; }
    [[nodiscard]] std::size_t iterations() const { return iterations_; }

private:
    LoopNetwork network_;
    SteadyCore core_;
    LoopMesh mesh_;
    SteadyLoop steady_;
    LoopTimeState state_;
    LoopKnobs knobs_;
    std::optional<double> heat_w_;
    double accuracy_ = tolerance;
    double mass_defect_ = 0.0;
    double energy_defect_ = 0.0;
    std::size_t iterations_ = 0;
};

TEST(LoopStep, TheSteadyStateStays) {
    PlantRun run(small_network());
    LoopStep last;
    for (int n = 0; n < 1000; ++n) {
        last = run.advance(0.5);
    }
    const double inlet = small_core().inlet_enthalpy_j_per_kg;
    EXPECT_NEAR(last.core_inlet_enthalpy_j_per_kg, inlet, 1e-9 * inlet);
    EXPECT_NEAR(last.end.x.relative_speed.at(0), run.steady().relative_speed, 1e-9);
    EXPECT_NEAR(last.surge_flow_kg_per_s, 0.0, 1e-6);
}

// TM §17.9, energy, and mass with the surge flow: heat load, flow and pressure all move, and steps
// of three sizes follow each other.
TEST(LoopStep, EnergyAndMassBalanceInEveryStep) {
    PlantRun run(small_network());
    const double load = run.knobs().heat_load_w;
    const double mass = loop_mass_kg(run.mesh(), run.state());
    const double energy = loop_energy_j(run.mesh(), run.state());
    double mass_in = 0.0;
    double energy_in = 0.0;
    double time = 0.0;
    for (const double step : {0.1, 0.1, 1.0, 1.0, 1.0, 30.0, 0.5, 0.5}) {
        time += step;
        run.knobs().heat_load_w = load * (1.0 + (0.01 * std::min(time, 5.0)));
        run.knobs().core_flow_kg_per_s = small_core().flow_kg_per_s * (1.0 - (0.005 * time));
        run.knobs().system_pressure_pa = 15.5e6 + (1.0e4 * time);
        const LoopStep taken = run.advance(step);
        mass_in -= taken.surge_flow_kg_per_s * step;
        energy_in += (small_core().heat_w + taken.pump_power_w - taken.heat_load_w -
                      taken.surge_enthalpy_w) *
                     step;
        EXPECT_NEAR(taken.heat_load_w, run.knobs().heat_load_w, 1e-10 * load);
        EXPECT_NEAR(taken.core_inlet_flow_kg_per_s, run.knobs().core_flow_kg_per_s, 1e-8);
    }
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
    const double compression = loop_volume_m3(run.mesh()) * 1.0e4 * time;
    EXPECT_NEAR(loop_mass_kg(run.mesh(), run.state()) - mass, mass_in,
                1e-9 * small_core().flow_kg_per_s * time);
    EXPECT_NEAR(loop_energy_j(run.mesh(), run.state()) - energy, energy_in + compression,
                1e-9 * load * time);
    EXPECT_NE(mass_in, 0.0);
}

LoopNetwork with_walls() {
    LoopNetwork network = small_network();
    const auto put = [&network](const char* name, double thickness_m, std::size_t layers) {
        network.components[index_of(network, name)].walls.push_back(
            {.area_m2 = 40.0,
             .thickness_m = thickness_m,
             .material = nts::th::WallMaterial::stainless_steel,
             .layers = layers,
             .heat_transfer_coefficient_w_per_m2_k = 1.0e4});
    };
    put("hot", 0.06, 12);
    put("boiler", 0.002, 1);
    put("bottom", 0.2, 20);
    put("bottom", 0.03, 3); // two walls at one water
    put("surge", 0.03, 3);
    return network;
}

// Walls at the temperature of their water change nothing. When the heat load falls they take up
// heat: the water warms more slowly than without them, and every step balances with them.
TEST(LoopStep, TheMetalStoresHeatAndTheStepBalances) {
    PlantRun still(with_walls());
    for (int n = 0; n < 200; ++n) {
        EXPECT_NEAR(still.advance(0.5).metal_energy_change_j, 0.0, 1.0);
    }
    PlantRun run(with_walls());
    PlantRun bare(small_network());
    const double load = run.knobs().heat_load_w;
    const double energy = loop_energy_j(run.mesh(), run.state());
    double stored = 0.0;
    double energy_in = 0.0;
    for (const double step : {0.5, 0.5, 2.0, 5.0, 10.0, 30.0}) {
        run.knobs().heat_load_w = 0.99 * load;
        bare.knobs().heat_load_w = 0.99 * load;
        const LoopStep taken = run.advance(step);
        bare.advance(step);
        stored += taken.metal_energy_change_j;
        energy_in += (small_core().heat_w + taken.pump_power_w - taken.heat_load_w -
                      taken.surge_enthalpy_w) *
                     step;
    }
    EXPECT_LE(run.energy_defect(), 1e-9);
    EXPECT_GT(stored, 0.05 * energy_in);
    EXPECT_NEAR(loop_energy_j(run.mesh(), run.state()) - energy + stored, energy_in,
                1e-9 * load * 48.0);
    EXPECT_LT(run.state().x.enthalpy_j_per_kg[run.mesh().core],
              bare.state().x.enthalpy_j_per_kg[bare.mesh().core] - 100.0);
    EXPECT_GT(loop_heat_capacity_j_per_k(run.mesh(), run.state(), 1000.0),
              1.05 * loop_heat_capacity_j_per_k(bare.mesh(), bare.state(), 1000.0));
}

// A cold leg of `cells` cells. The lower plenum is so large that what leaves the leg does not come
// round again.
LoopNetwork with_cold_leg(std::size_t cells) {
    LoopNetwork network = small_network();
    std::get<Pipe>(network.components[index_of(network, "cold")].data).cells = cells;
    std::get<Plenum>(network.components[index_of(network, "bottom")].data).volume_m3 *= 1.0e2;
    return network;
}

// A core without power, so that no steam generator answers to the flow the pulse displaces.
SteadyCore core_without_power() {
    SteadyCore core = small_core();
    core.heat_w = 0.0;
    return core;
}

struct Front {
    double mean_s = 0.0;
    double variance_s2 = 0.0;
};

// What leaves the last cell of the cold leg after its first one was heated a little, by its
// moments.
Front front_through_cold_leg(std::size_t cells, double step_s, double end_s) {
    const LoopNetwork network = with_cold_leg(cells);
    PlantRun run(network, core_without_power());
    const std::size_t first = run.mesh().first_cell[index_of(network, "cold")];
    const double before = run.state().x.enthalpy_j_per_kg[first];
    constexpr double rise = 100.0; // J/kg
    run.set_accuracy(1e-7); // of the pumps' power; round-off in the large plenum over a short step
    const LoopCell& cell = run.mesh().cells[first];
    const double density = run.state().density_kg_per_m3[first];
    run.state().x.enthalpy_j_per_kg[first] = before + rise;
    const double pulse = cell.volume_m3 * density * rise;
    double carried = 0.0;
    double mean = 0.0;
    double square = 0.0;
    double time = 0.0;
    while (time < end_s) {
        const LoopStep step = run.advance(step_s);
        time += step_s;
        const double out = small_core().flow_kg_per_s *
                           (step.end.x.enthalpy_j_per_kg[first + cells - 1] - before) * step_s;
        carried += out;
        mean += out * time;
        square += out * time * time;
    }
    EXPECT_NEAR(carried / pulse, 1.0, 1e-3);
    mean /= carried;
    return Front{.mean_s = mean, .variance_s2 = (square / carried) - (mean * mean)};
}

// TM §17.9, transit. A pulse that starts in the first of N mixed cells leaves the last one after
// N tau on the mean, tau = rho V / W of a cell, with a variance of N tau^2; implicit Euler adds
// N tau dt to it, and to the mean the one step it is counted in.
TEST(LoopStep, AFrontTravelsWithTheWaterThroughAPipe) {
    for (const std::size_t cells : {std::size_t{4}, std::size_t{8}, std::size_t{16}}) {
        const LoopNetwork network = with_cold_leg(cells);
        const PlantRun at_rest(network, core_without_power());
        const std::size_t first = at_rest.mesh().first_cell[index_of(network, "cold")];
        const auto count = static_cast<double>(cells);
        const double tau = at_rest.steady().state.density_kg_per_m3[first] *
                           at_rest.mesh().cells[first].volume_m3 / small_core().flow_kg_per_s;
        const double step = tau / 4.0;
        const Front front = front_through_cold_leg(cells, step, 5.0 * count * tau);
        EXPECT_NEAR(front.mean_s, (count * tau) + step, 1e-3 * count * tau) << cells;
        EXPECT_NEAR(front.variance_s2, count * tau * (tau + step), 1e-2 * count * tau * tau)
            << cells;
    }
}

// Mixing in the lower plenum: with the water that enters held, its enthalpy goes to that of the
// entering water as an exponential with rho V / W.
TEST(LoopStep, APlenumMixesAsAnExponential) {
    const LoopNetwork network = small_network();
    std::vector<double> error;
    for (const double divisions : {20.0, 40.0, 80.0}) {
        PlantRun run(network);
        const std::size_t plenum = run.mesh().first_cell[index_of(network, "bottom")];
        const double before = run.state().x.enthalpy_j_per_kg[plenum];
        const double tau = run.state().density_kg_per_m3[plenum] *
                           run.mesh().cells[plenum].volume_m3 / small_core().flow_kg_per_s;
        run.state().x.enthalpy_j_per_kg[plenum] = before + 1.0;
        double time = 0.0;
        double left = 1.0;
        for (int n = 0; n < static_cast<int>(divisions / 2.0); ++n) {
            left = run.advance(tau / divisions).end.x.enthalpy_j_per_kg[plenum] - before;
            time += tau / divisions;
        }
        error.push_back(std::abs(left - std::exp(-time / tau)));
    }
    EXPECT_NEAR(std::log2(error[0] / error[1]), 1.0, 0.1);
    EXPECT_NEAR(std::log2(error[1] / error[2]), 1.0, 0.1);
}

// Inertia of the water: without a pump head the flow falls as W0 / (1 + t / t_h) with t_h =
// sum(L/A) W0 / dp0. The density is one, so that no weight drives it.
TEST(LoopStep, TheFlowRunsDownAgainstTheLosses) {
    const LoopNetwork network = small_network();
    const SteadyLoop driven = solve_steady_loop(network, small_core(), tolerance).value();
    std::vector<double> error;
    for (const double divisions : {40.0, 80.0, 160.0}) {
        const PlantRun run(network);
        // From here on the pumps give nothing, at rest and with a curve of zeros.
        LoopNetwork free = network;
        Pump& idle = std::get<Pump>(free.components[index_of(free, "pump")].data);
        for (HomologousCurve* curve : {&idle.head, &idle.torque}) {
            for (auto* branch :
                 {&curve->by_speed, &curve->by_forward_flow, &curve->by_reversed_flow}) {
                for (CurvePoint& point : *branch) {
                    point[1] = 0.0;
                }
            }
        }
        // One density everywhere: a cold core, no heat load.
        SteadyCore core = small_core();
        core.heat_w = 0.0;
        LoopTimeState state = driven.state;
        std::ranges::fill(state.x.enthalpy_j_per_kg, core.inlet_enthalpy_j_per_kg);
        const double density =
            loop_water(core.system_pressure_pa, core.inlet_enthalpy_j_per_kg)->density_kg_per_m3;
        std::ranges::fill(state.density_kg_per_m3, density);
        // The core's drop: its loss alone, the weight of its water taken with it.
        const double weight = density * loop_gravity_m_per_s2 * 3.0;
        const CoreFunction answers =
            [&](const CoreInlet& inlet) -> std::expected<CoreAnswer, std::string> {
            const double flow = inlet.flow_kg_per_s;
            const double enthalpy = inlet.enthalpy_j_per_kg;
            const double ratio = flow / core.flow_kg_per_s;
            return CoreAnswer{.outlet_flow_kg_per_s = flow,
                              .outlet_enthalpy_j_per_kg = enthalpy,
                              .pressure_drop_pa = weight + (6.0e4 * ratio * std::abs(ratio))};
        };
        double inertia = 0.0;
        double loss = 6.0e4;
        for (std::size_t j = 0; j < run.mesh().junctions.size(); ++j) {
            const LoopJunction& junction = run.mesh().junctions[j];
            const double flow = state.x.flow_kg_per_s[j];
            if (flow > 1.0) {
                inertia += junction.inertia_per_m;
                loss += (junction.from_loss + junction.to_loss) * flow * flow / density;
            }
        }
        // Half of every pipe's and the tubes' L / A on each side, the surge line left out.
        EXPECT_NEAR(inertia, 67.05, 0.01);
        const double half_time = inertia * core.flow_kg_per_s / loss;
        const LoopKnobs knobs{.system_pressure_pa = core.system_pressure_pa,
                              .heat_load_w = 0.0,
                              .core_flow_kg_per_s = core.flow_kg_per_s,
                              .pumps = {{.drive = PumpDrive::imposed, .relative_speed = 0.0}}};
        const auto steps = static_cast<int>(divisions);
        double flow = 0.0;
        for (int n = 0; n < steps; ++n) {
            LoopStepMemory memory;
            const auto step = advance_loop(free, run.mesh(), state, knobs, half_time / divisions,
                                           answers, memory, tolerance);
            ASSERT_TRUE(step.has_value()) << step.error();
            state = step->end;
            flow = step->core_inlet_flow_kg_per_s;
        }
        error.push_back(std::abs((flow / core.flow_kg_per_s) - 0.5));
    }
    EXPECT_LT(error.back(), 2e-3);
    EXPECT_NEAR(std::log2(error[0] / error[1]), 1.0, 0.1);
    EXPECT_NEAR(std::log2(error[1] / error[2]), 1.0, 0.1);
}

// The network with a pump whose hydraulic torque goes with the square of its speed, whatever the
// flow, as long as the relative flow is below the relative speed.
LoopNetwork with_plain_torque() {
    LoopNetwork network = small_network();
    Pump& pump = std::get<Pump>(network.components[index_of(network, "pump")].data);
    pump.torque.by_speed = {{-1.0, 1.0}, {1.0, 1.0}};
    pump.rated_flow_m3_per_s *= 4.0;
    return network;
}

// A tripped pump against such a torque: N0 / (1 + t / tau), tau = I omega0 / torque0 (plan §5).
TEST(LoopStep, ARotorRunsDownAgainstATorqueWithTheSquareOfItsSpeed) {
    const LoopNetwork network = with_plain_torque();
    const Pump& pump = std::get<Pump>(network.components[index_of(network, "pump")].data);
    std::vector<double> error;
    for (const double divisions : {40.0, 80.0, 160.0}) {
        PlantRun run(network, core_without_power());
        run.set_accuracy(1e-9); // of the pumps' power; round-off
        const double start = run.state().x.relative_speed.at(0);
        const LoopPump& at = run.mesh().pumps.at(0);
        const double density =
            run.state().density_kg_per_m3[run.mesh().junctions[at.junction].from];
        const double torque =
            pump.rated_torque_n_m * density / pump.rated_density_kg_per_m3 * start * start;
        const double tau = pump.inertia_kg_m2 * start * pump.rated_speed_rad_per_s / torque;
        LoopStep step;
        for (int n = 0; n < static_cast<int>(divisions / 2.0); ++n) {
            run.knobs().pumps = {{.drive = PumpDrive::coasting,
                                  .relative_speed = run.state().x.relative_speed.at(0)}};
            step = run.advance(tau / divisions);
        }
        const double flow = step.pump_flow_kg_per_s.at(0) / (density * pump.rated_flow_m3_per_s);
        ASSERT_LT(flow, step.end.x.relative_speed.at(0)); // still on the branch of plain torque
        error.push_back(std::abs((step.end.x.relative_speed.at(0) / start) - (1.0 / 1.5)));
    }
    EXPECT_LT(error.back(), 2e-3);
    EXPECT_NEAR(std::log2(error[0] / error[1]), 1.0, 0.1);
    EXPECT_NEAR(std::log2(error[1] / error[2]), 1.0, 0.1);
}

// The ratchet: a torque that would turn the rotor backwards leaves it at rest, and one that drives
// it, water through a pump at rest, sets it going.
TEST(LoopStep, ARotorStopsAndIsDrivenButDoesNotTurnBackwards) {
    for (const double torque : {1.0, -1.0}) {
        LoopNetwork network = small_network();
        Pump& pump = std::get<Pump>(network.components[index_of(network, "pump")].data);
        pump.torque.by_forward_flow = {{0.0, torque}, {1.0, torque}};
        PlantRun run(network);
        run.state().x.relative_speed.at(0) = 0.0;
        run.knobs().pumps = {{.drive = PumpDrive::coasting, .relative_speed = 0.0}};
        const double speed = run.advance(0.1).end.x.relative_speed.at(0);
        if (torque > 0.0) {
            EXPECT_EQ(speed, 0.0);
        } else {
            EXPECT_GT(speed, 0.0);
        }
    }
}

// Steps far longer than a turn of the loop (critique T-2): converged, in at most twice the Newton
// steps of a step of 1 s.
TEST(LoopStep, LongStepsConvergeLikeShortOnes) {
    PlantRun short_steps(small_network());
    short_steps.knobs().heat_load_w *= 1.05;
    short_steps.advance(1.0);
    PlantRun long_steps(small_network());
    // A balanced change: the core follows the load, so that the end is a steady state.
    long_steps.knobs().heat_load_w *= 1.05;
    long_steps.set_heat(long_steps.knobs().heat_load_w - long_steps.steady().pump_power_w);
    for (int n = 0; n < 5; ++n) {
        long_steps.advance(3600.0);
    }
    EXPECT_LE(long_steps.iterations(), 2 * short_steps.iterations());
    EXPECT_LE(long_steps.energy_defect(), 1e-9);
}

// A step does not depend on what was tried before it from the same state.
TEST(LoopStep, AStepTakenAgainGivesTheSameNumbers) {
    PlantRun run(small_network());
    run.knobs().heat_load_w *= 1.1;
    const LoopTimeState start = run.state();
    const LoopStep once = run.advance(0.25);
    run.state() = start;
    run.advance(2.0);
    run.state() = start;
    const LoopStep again = run.advance(0.25);
    EXPECT_EQ(once.end.x.enthalpy_j_per_kg, again.end.x.enthalpy_j_per_kg);
    EXPECT_EQ(once.end.x.pressure_pa, again.end.x.pressure_pa);
    EXPECT_EQ(once.end.x.flow_kg_per_s, again.end.x.flow_kg_per_s);
    EXPECT_EQ(once.end.x.secondary_temperature_k, again.end.x.secondary_temperature_k);
}

// Without a heat load nothing is removed, and the loop heats up by the core and the pumps.
TEST(LoopStep, NoHeatLoadHeatsTheLoop) {
    PlantRun run(small_network());
    run.knobs().heat_load_w = 0.0;
    const LoopStep step = run.advance(1.0);
    EXPECT_EQ(step.heat_load_w, 0.0);
    EXPECT_GT(loop_energy_j(run.mesh(), step.end) + (step.surge_enthalpy_w * 1.0),
              loop_energy_j(run.mesh(), run.steady().state));
    EXPECT_GT(step.surge_flow_kg_per_s, 0.0); // it expands
    EXPECT_LE(run.energy_defect(), 1e-9);
}

// The imposed pressure falls until the hot leg boils: water and steam in equilibrium, every balance
// held, and the steam counted where it is. Back at the old pressure it is gone.
TEST(LoopStep, TheLoopBoilsAsThePressureFalls) {
    PlantRun run(small_network());
    LoopStep step = run.advance(0.5);
    EXPECT_EQ(step.steam.cells, 0U);
    EXPECT_FALSE(step.steam.component.has_value());
    const auto go_to = [&](double pressure_pa) {
        constexpr int steps = 80;
        const double from = run.state().circuits.front().pressure_pa;
        for (int n = 1; n <= steps; ++n) {
            run.knobs().system_pressure_pa = from + ((pressure_pa - from) * n / steps);
            step = run.advance(0.5);
        }
    };
    go_to(9.5e6);
    ASSERT_TRUE(step.steam.component.has_value());
    EXPECT_GT(step.steam.cells, 0U);
    EXPECT_LT(step.steam.cells, run.mesh().cells.size()); // the cold side is water
    for (const char* name : {"hot", "top"}) {
        const auto component = static_cast<std::size_t>(
            std::ranges::find(run.network().components, name, &Component::name) -
            run.network().components.begin());
        EXPECT_GT(step.cells[component].back().quality, 0.0) << name;
    }
    const std::size_t place = step.steam.component.value_or(0);
    double largest = 0.0;
    for (const LoopCellState& cell : step.cells[place]) {
        largest = std::max(largest, cell.quality);
        if (cell.quality > 0.0) { // the closed form of the mixture
            const auto saturated = nts::th::saturation_at(9.5e6).value();
            const double volume = (cell.quality / saturated.vapour.density_kg_per_m3) +
                                  ((1.0 - cell.quality) / saturated.liquid.density_kg_per_m3);
            EXPECT_NEAR(cell.density_kg_per_m3 * volume, 1.0, 1e-12);
            EXPECT_EQ(cell.temperature_k, saturated.temperature_k);
        }
    }
    EXPECT_EQ(step.steam.quality, largest);
    EXPECT_GT(loop_heat_capacity_j_per_k(run.mesh(), run.state(), 1.0), 1.0e8);
    // Further down the pump turns in steam too.
    const std::size_t pump = run.mesh().pumps[0].component;
    EXPECT_EQ(step.cells[pump][0].quality, 0.0);
    go_to(5.5e6);
    EXPECT_GT(step.cells[pump][0].quality, 0.0);
    go_to(15.5e6);
    EXPECT_EQ(step.steam.cells, 0U);
    EXPECT_LE(run.mass_defect(), 1e-9);
    EXPECT_LE(run.energy_defect(), 1e-9);
}

// Steam without water ends the step by name.
TEST(LoopStep, SteamAloneIsRefused) {
    EXPECT_TRUE(loop_water(9.5e6, 2.0e6).has_value());
    const auto steam = loop_water(9.5e6, 2.9e6);
    ASSERT_FALSE(steam.has_value());
    EXPECT_TRUE(steam.error().contains("steam without water")) << steam.error();
}

// The core's failure ends the step with its message.
TEST(LoopStep, TheCoresFailureIsPassedOn) {
    PlantRun run(small_network());
    LoopStepMemory memory;
    const auto step = advance_loop(
        run.network(), run.mesh(), run.state(), run.knobs(), 1.0,
        [](const CoreInlet&) -> std::expected<CoreAnswer, std::string> {
            return std::unexpected(std::string("channel 7 boils"));
        },
        memory, tolerance);
    ASSERT_FALSE(step.has_value());
    EXPECT_TRUE(step.error().contains("channel 7 boils")) << step.error();
}

} // namespace
