// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/parallel.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <utility>
#include <vector>

// The coolant channels in time (TM §15.5, §15.8; milestone 3 plan §5): the steady state as their
// own steady state, a moving front, the balances, the inertia and the flow split.

namespace nts::test {
namespace {

namespace th = nts::th;

constexpr double pressure_pa = 15.5e6;
constexpr double inlet_enthalpy = 1.29e6; // about 566 K
constexpr double channel_flow = 84.0;     // kg/s, of a BEAVRS assembly
constexpr double height_m = 3.6576;

th::ChannelDescription channel(std::size_t cells, bool with_losses = true) {
    th::ChannelDescription description;
    const auto geometry =
        th::channel_geometry(th::AssemblyLattice{.assembly_pitch_m = 0.2150364,
                                                 .fuel_rod_count = 264,
                                                 .fuel_rod_outer_radius_m = 0.0045720,
                                                 .tube_count = 25,
                                                 .tube_outer_radius_m = 0.0060198});
    if (geometry) {
        description.geometry = *geometry;
    }
    description.cell_heights_m.assign(cells, height_m / static_cast<double>(cells));
    if (with_losses) {
        description.grids = {{.elevation_m = 0.7, .loss_coefficient = 0.8},
                             {.elevation_m = 2.1, .loss_coefficient = 0.9}};
        description.inlet_loss_coefficient = 1.2;
        description.outlet_loss_coefficient = 0.7;
    }
    return description;
}

th::ChannelHeat sine_heat(std::size_t cells, double power_w) {
    th::ChannelHeat heat;
    for (std::size_t k = 0; k < cells; ++k) {
        const double z = (static_cast<double>(k) + 0.5) / static_cast<double>(cells);
        const double share =
            (0.5 * std::numbers::pi * std::sin(std::numbers::pi * z)) / static_cast<double>(cells);
        heat.wall_heat_w.push_back(0.974 * power_w * share);
        heat.direct_heat_w.push_back(0.026 * power_w * share);
    }
    return heat;
}

th::ChannelBoundary inlet(double enthalpy = inlet_enthalpy, double flow = channel_flow) {
    return th::ChannelBoundary{.inlet_enthalpy_j_per_kg = enthalpy,
                               .outlet_pressure_pa = pressure_pa,
                               .mass_flow_kg_per_s = flow};
}

th::ChannelTimeState steady_start(const th::ChannelDescription& description,
                                  const th::ChannelHeat& heat,
                                  const th::ChannelBoundary& boundary) {
    const auto steady = th::solve_channel(description, heat, boundary);
    if (!steady) {
        ADD_FAILURE() << steady.error().message;
        return {};
    }
    return th::channel_time_state(*steady, boundary);
}

double relative(double a, double b) {
    return std::abs(a - b) / std::abs(b);
}

double largest_relative(const std::vector<double>& a, const std::vector<double>& b) {
    double largest = 0.0;
    for (std::size_t k = 0; k < b.size(); ++k) {
        largest = std::max(largest, relative(a[k], b[k]));
    }
    return largest;
}

double largest_relative(const th::ChannelTimeState& a, const th::ChannelTimeState& b) {
    return std::max({largest_relative(a.cell_enthalpy_j_per_kg, b.cell_enthalpy_j_per_kg),
                     largest_relative(a.cell_density_kg_per_m3, b.cell_density_kg_per_m3),
                     largest_relative(a.edge_mass_flow_kg_per_s, b.edge_mass_flow_kg_per_s)});
}

// Three unequal channels, one of them boiling at its top, and a bypass with some direct heat.
th::CoreChannels small_core() {
    constexpr std::size_t cells = 12;
    th::CoreChannels core;
    core.channels.assign(3, channel(cells));
    core.channels[2].grids.front().loss_coefficient = 1.5;
    core.heat = {sine_heat(cells, 8.0e6), sine_heat(cells, 18.0e6), sine_heat(cells, 33.0e6)};
    core.bypass = channel(cells);
    core.bypass_heat.direct_heat_w.assign(cells, 1.0e4);
    core.bypass_fraction = 0.06;
    core.core_mass_flow_kg_per_s = (3.0 * channel_flow) / 0.94;
    core.inlet_enthalpy_j_per_kg = inlet_enthalpy;
    core.outlet_pressure_pa = pressure_pa;
    return core;
}

TEST(ChannelTransient, TheSteadyStateStays) {
    const th::CoreChannels core = small_core();
    const auto steady = th::distribute_flow(core);
    ASSERT_TRUE(steady.has_value()) << steady.error().message;
    ASSERT_GT(steady->channels[2].two_phase_cells, 0);
    const th::CoreFlowState start = th::core_flow_state(core, *steady);
    th::CoreFlowState state = start;
    double drop_pa = 0.0;
    for (int n = 0; n < 1000; ++n) {
        auto step = th::advance_flow(core, state, 0.01);
        ASSERT_TRUE(step.has_value()) << step.error().message;
        state = std::move(step->end);
        drop_pa = step->flow.core_pressure_drop_pa;
    }
    double largest = relative(drop_pa, steady->core_pressure_drop_pa);
    for (std::size_t i = 0; i < start.channels.size(); ++i) {
        largest = std::max(largest, largest_relative(state.channels[i], start.channels[i]));
    }
    if (!state.bypass || !start.bypass) {
        FAIL() << "the bypass is missing";
    }
    largest = std::max(largest, largest_relative(*state.bypass, *start.bypass));
    std::cout << "largest relative change after 1,000 steps: " << largest << "\n";
    EXPECT_LE(largest, 1.0e-9);
}

// A rise of 1 kJ/kg along sin² in 1 s.
double inlet_rise(double t) {
    if (t <= 0.0) {
        return 0.0;
    }
    if (t >= 1.0) {
        return 1000.0;
    }
    const double s = std::sin(0.5 * std::numbers::pi * t);
    return 1000.0 * s * s;
}

// The outlet cell's top edge against the inlet's history delayed by the transit time: the largest
// difference, and the mean delay less the transit time in transit times of one cell.
struct Front {
    double error = 0.0;
    double delay_error_cells = 0.0;
};

Front front(std::size_t cells) {
    const th::ChannelDescription description = channel(cells, false);
    th::ChannelTimeState state = steady_start(description, {}, inlet());
    const double transit_s =
        (state.cell_density_kg_per_m3.front() * description.geometry.flow_area_m2 * height_m) /
        channel_flow;
    const double step_s = 0.8 / static_cast<double>(cells);
    Front result;
    double missing_s = 0.0;
    for (std::size_t n = 1; static_cast<double>(n) * step_s < 6.0; ++n) {
        const double t = static_cast<double>(n) * step_s;
        const auto step = th::advance_channel(description, state, {},
                                              inlet(inlet_enthalpy + inlet_rise(t)), step_s);
        if (!step) {
            ADD_FAILURE() << step.error().message;
            return result;
        }
        state = step->end;
        const double outlet = step->solution.edge_enthalpy_j_per_kg.back() - inlet_enthalpy;
        for (const double enthalpy : state.cell_enthalpy_j_per_kg) {
            EXPECT_GE(enthalpy, inlet_enthalpy - 1.0e-6);
            EXPECT_LE(enthalpy, inlet_enthalpy + 1000.0 + 1.0e-6);
        }
        result.error = std::max(result.error, std::abs(outlet - inlet_rise(t - transit_s)));
        missing_s += step_s * (inlet_rise(t) - outlet) / 1000.0;
    }
    result.delay_error_cells = (missing_s - transit_s) / (transit_s / static_cast<double>(cells));
    return result;
}

TEST(ChannelTransient, AnEnthalpyFrontArrivesInTime) {
    const Front coarse = front(40);
    const Front middle = front(80);
    const Front fine = front(160);
    std::cout << "errors " << coarse.error << ", " << middle.error << ", " << fine.error
              << " J/kg; delay error " << coarse.delay_error_cells << " cells\n";
    EXPECT_LE(std::abs(coarse.delay_error_cells), 1.0);
    EXPECT_NEAR(std::log2(coarse.error / middle.error), 1.0, 0.2);
    EXPECT_NEAR(std::log2(middle.error / fine.error), 1.0, 0.2);
}

// Mass and energy of a channel whose heat, flow, inlet enthalpy and pressure all change.
TEST(ChannelTransient, MassAndEnergyBalance) {
    constexpr std::size_t cells = 12;
    const th::ChannelDescription description = channel(cells);
    const double area = description.geometry.flow_area_m2;
    th::ChannelTimeState state = steady_start(description, sine_heat(cells, 18.0e6), inlet());
    const auto mass = [&](const th::ChannelTimeState& s) {
        double sum = 0.0;
        for (std::size_t k = 0; k < cells; ++k) {
            sum += area * description.cell_heights_m[k] * s.cell_density_kg_per_m3[k];
        }
        return sum;
    };
    const auto energy = [&](const th::ChannelTimeState& s) {
        double sum = 0.0;
        for (std::size_t k = 0; k < cells; ++k) {
            sum += area * description.cell_heights_m[k] * s.cell_density_kg_per_m3[k] *
                   s.cell_enthalpy_j_per_kg[k];
        }
        return sum;
    };
    constexpr double step_s = 0.05;
    for (int n = 1; n <= 40; ++n) {
        const double x = 0.025 * n;
        const th::ChannelHeat heat = sine_heat(cells, 18.0e6 * (1.0 + x));
        th::ChannelBoundary boundary =
            inlet(inlet_enthalpy - (2.0e4 * x), channel_flow * (1 - (0.3 * x)));
        boundary.outlet_pressure_pa -= 2.0e5 * x;
        const auto step = th::advance_channel(description, state, heat, boundary, step_s);
        ASSERT_TRUE(step.has_value()) << step.error().message;
        const double flow_in = step->end.edge_mass_flow_kg_per_s.front();
        const double flow_out = step->end.edge_mass_flow_kg_per_s.back();
        EXPECT_NEAR(((mass(step->end) - mass(state)) / step_s) + flow_out - flow_in, 0.0,
                    1.0e-12 * flow_in);
        double heat_w =
            area * height_m * (boundary.outlet_pressure_pa - state.outlet_pressure_pa) / step_s;
        for (std::size_t k = 0; k < cells; ++k) {
            heat_w += heat.wall_heat_w[k] + heat.direct_heat_w[k];
        }
        const double carried_in = flow_in * step->solution.edge_enthalpy_j_per_kg.front();
        const double carried_out = flow_out * step->solution.edge_enthalpy_j_per_kg.back();
        EXPECT_NEAR(((energy(step->end) - energy(state)) / step_s) + carried_out - carried_in -
                        heat_w,
                    0.0, 1.0e-12 * carried_in);
        state = step->end;
    }
}

// Metal beside the channel (TM §17.2): the step is that of the heat the metal gives at the
// temperatures the step ends with, given as direct heat.
TEST(ChannelTransient, MetalGivesItsHeatAtTheEndOfTheStep) {
    constexpr std::size_t cells = 8;
    const th::ChannelDescription description = channel(cells);
    const th::ChannelHeat steady_heat = sine_heat(cells, 5.0e6);
    const th::ChannelTimeState start = steady_start(description, steady_heat, inlet());
    for (const double step_s : {0.01, 1.0, 1.0e3}) {
        th::ChannelHeat heat = steady_heat;
        heat.metal.assign(cells, {.conductance_w_per_k = 2.0e4, .rest_temperature_k = 595.0});
        const auto with = th::advance_channel(description, start, heat, inlet(), step_s);
        ASSERT_TRUE(with.has_value()) << with.error().message;
        th::ChannelHeat explicit_heat = steady_heat;
        double given = 0.0;
        for (std::size_t k = 0; k < cells; ++k) {
            const double own = heat.metal[k].heat_w(with->solution.cells[k].temperature_k);
            explicit_heat.direct_heat_w[k] += own;
            given += own;
        }
        EXPECT_GT(given, 1.0e5);
        const auto without =
            th::advance_channel(description, start, explicit_heat, inlet(), step_s);
        ASSERT_TRUE(without.has_value()) << without.error().message;
        EXPECT_LE(largest_relative(with->end, without->end), 1.0e-12) << step_s;
    }
    th::ChannelHeat heat;
    heat.metal.assign(cells, {});
    EXPECT_FALSE(th::solve_channel(description, heat, inlet()).has_value()); // steady: no storage
    heat.metal.pop_back();
    EXPECT_FALSE(th::advance_channel(description, start, heat, inlet(), 1.0).has_value());
}

TEST(ChannelTransient, InertiaIsTheFirstTermOfTheMomentumBalance) {
    const th::ChannelDescription description = channel(12);
    const th::ChannelTimeState start = steady_start(description, {}, inlet());
    const double faster = 1.02 * channel_flow;
    const auto step =
        th::advance_channel(description, start, {}, inlet(inlet_enthalpy, faster), 0.1);
    // The same flow reached so slowly that nothing is left of the inertia.
    const auto slow =
        th::advance_channel(description, start, {}, inlet(inlet_enthalpy, faster), 1.0e12);
    ASSERT_TRUE(step.has_value() && slow.has_value());
    const double expected =
        (height_m * (faster - channel_flow)) / (description.geometry.flow_area_m2 * 0.1);
    EXPECT_NEAR(step->inertia_pa, expected, 1.0e-12 * expected);
    EXPECT_NEAR(step->solution.pressure_drop_pa - slow->solution.pressure_drop_pa, expected,
                1.0e-9 * expected);
}

TEST(ChannelTransient, IdenticalChannelsKeepIdenticalFlows) {
    th::CoreChannels core = small_core();
    core.channels.assign(3, core.channels[0]);
    core.heat.assign(3, core.heat[1]);
    const auto steady = th::distribute_flow(core);
    ASSERT_TRUE(steady.has_value());
    th::CoreFlowState state = th::core_flow_state(core, *steady);
    for (int n = 0; n < 20; ++n) {
        core.core_mass_flow_kg_per_s *= 0.99;
        auto step = th::advance_flow(core, state, 0.05);
        ASSERT_TRUE(step.has_value()) << step.error().message;
        for (const double flow : step->flow.mass_flow_kg_per_s) {
            EXPECT_NEAR(flow, (0.94 * core.core_mass_flow_kg_per_s) / 3.0, 1.0e-10 * flow);
        }
        state = std::move(step->end);
    }
}

// The boiling channel loses flow to the others when all heat up, and no thread count changes a bit.
TEST(ChannelTransient, TheFlowSplitFollowsTheHeatAndThreadCountChangesNoBit) {
    th::CoreChannels core = small_core();
    const auto steady = th::distribute_flow(core);
    ASSERT_TRUE(steady.has_value());
    for (th::ChannelHeat& heat : core.heat) {
        for (double& watts : heat.wall_heat_w) {
            watts *= 1.1;
        }
    }
    const auto run = [&](const Parallelism& parallelism) {
        th::CoreFlowState state = th::core_flow_state(core, *steady);
        for (int n = 0; n < 50; ++n) {
            auto step = th::advance_flow(core, state, 0.05, {}, parallelism);
            if (!step) {
                ADD_FAILURE() << step.error().message;
                return state;
            }
            EXPECT_LE(step->flow.pressure_drop_spread, 1.0e-9);
            state = std::move(step->end);
        }
        return state;
    };
    const th::CoreFlowState one = run(Parallelism::serial());
    EXPECT_LT(one.channels[2].edge_mass_flow_kg_per_s.front(), steady->mass_flow_kg_per_s[2]);
    for (const std::size_t threads : {2U, 3U}) {
        const th::CoreFlowState other = run(Parallelism(threads));
        for (std::size_t i = 0; i < one.channels.size(); ++i) {
            EXPECT_EQ(one.channels[i].cell_enthalpy_j_per_kg,
                      other.channels[i].cell_enthalpy_j_per_kg);
            EXPECT_EQ(one.channels[i].edge_mass_flow_kg_per_s,
                      other.channels[i].edge_mass_flow_kg_per_s);
        }
    }
}

// Stopped: a flow turned by a pressure jump that collapses the steam of a boiling channel.
// Rejected: a wrong start, no time step. Accepted: a wall colder than the coolant.
TEST(ChannelTransient, StopsAndAccepts) {
    constexpr std::size_t cells = 12;
    const th::ChannelDescription description = channel(cells);
    const th::ChannelTimeState start = steady_start(description, sine_heat(cells, 18.0e6), inlet());
    const auto kind = [&](const th::ChannelTimeState& from, const th::ChannelHeat& heat,
                          const th::ChannelBoundary& boundary, double step_s) {
        const auto step = th::advance_channel(description, from, heat, boundary, step_s);
        EXPECT_FALSE(step.has_value());
        return step ? th::ChannelErrorKind::not_converged : step.error().kind;
    };
    const th::ChannelHeat strong = sine_heat(cells, 33.0e6);
    th::ChannelBoundary higher = inlet();
    higher.outlet_pressure_pa += 5.0e5;
    EXPECT_EQ(kind(steady_start(description, strong, inlet()), strong, higher, 1.0e-3),
              th::ChannelErrorKind::flow_reversal);
    EXPECT_EQ(kind(start, {}, inlet(), 0.0), th::ChannelErrorKind::invalid_input);
    EXPECT_EQ(kind({}, {}, inlet(), 0.1), th::ChannelErrorKind::invalid_input);

    const th::CoreChannels core = small_core();
    const auto no_step = th::advance_flow(core, {}, 0.0);
    ASSERT_FALSE(no_step.has_value());
    EXPECT_TRUE(no_step.error().message.starts_with("time step"));
    th::ChannelHeat cooling;
    cooling.wall_heat_w.assign(cells, -1.0e4);
    const auto step = th::advance_channel(description, start, cooling, inlet(), 0.1);
    ASSERT_TRUE(step.has_value()) << step.error().message;
    for (const th::ChannelCell& cell : step->solution.cells) {
        EXPECT_LT(cell.wall.wall_temperature_k, cell.temperature_k);
    }
}

} // namespace
} // namespace nts::test
