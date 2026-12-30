// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Boron through one channel (TM §15.7, (15.14)).

#include "nts/th/boron_transport.hpp"
#include "nts/th/coolant_channel.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <vector>

namespace {

using namespace nts::th; // NOLINT(google-build-using-namespace): the test is about this module

constexpr std::size_t cells = 20;

ChannelDescription channel() {
    return ChannelDescription{
        .geometry = {.flow_area_m2 = 0.025, .wetted_perimeter_m = 8.5, .heated_perimeter_m = 7.9},
        .cell_heights_m = std::vector<double>(cells, 3.6 / cells),
        .bottom_elevation_m = 0.0,
        .grids = {},
        .inlet_loss_coefficient = 1.0,
        .outlet_loss_coefficient = 1.0,
        .friction = {}};
}

ChannelBoundary boundary(double flow_kg_per_s) {
    return {.inlet_enthalpy_j_per_kg = 1.27e6,
            .outlet_pressure_pa = 15.5e6,
            .mass_flow_kg_per_s = flow_kg_per_s};
}

ChannelHeat heat(double total_w) {
    return {.wall_heat_w = std::vector<double>(cells, total_w / cells), .direct_heat_w = {}};
}

ChannelTimeState steady(double flow_kg_per_s, double total_w) {
    const auto solution = solve_channel(channel(), heat(total_w), boundary(flow_kg_per_s));
    return channel_time_state(solution.value(), boundary(flow_kg_per_s));
}

// Heat and flow move: what comes in less what leaves is the change of the content, the two ways to
// the outlet agree, and uniform boron stays.
TEST(BoronTransport, EveryStepBalances) {
    ChannelTimeState start = steady(85.0, 1.7e7);
    std::vector<double> ppm(cells, 900.0);
    std::vector<double> uniform(cells, 900.0);
    for (int n = 1; n <= 100; ++n) {
        const double step_s = n % 2 == 0 ? 0.05 : 0.2;
        const auto step = advance_channel(channel(), start, heat(1.7e7 * (1.0 + (0.004 * n))),
                                          boundary(85.0 - (0.1 * n)), step_s);
        ASSERT_TRUE(step.has_value()) << step.error().message;
        const double inlet = 900.0 + (300.0 * std::sin(0.3 * n));
        const std::vector<double> after =
            advance_boron(channel(), start, step->end, ppm, inlet, step_s);
        const ChannelBoronAnswer answer = boron_answer(channel(), start, step->end, ppm, step_s);
        EXPECT_NEAR(answer.held_ppm + (answer.passes * inlet), after.back(), 1e-9);
        const double before = boron_mass_kg(channel(), start, ppm);
        const double content = boron_mass_kg(channel(), step->end, after);
        const double received = 1.0e-6 * step_s *
                                ((step->end.edge_mass_flow_kg_per_s.front() * inlet) -
                                 (step->end.edge_mass_flow_kg_per_s.back() * after.back()));
        EXPECT_NEAR(content - before, received, 1e-12 * content);
        uniform = advance_boron(channel(), start, step->end, uniform, 900.0, step_s);
        ppm = after;
        start = step->end;
    }
    for (const double own : uniform) {
        EXPECT_EQ(own, 900.0);
    }
    EXPECT_NEAR(boron_mass_kg(channel(), start, uniform),
                900.0e-6 * water_mass_kg(channel(), start), 1e-12);
}

// A pulse leaves as from mixed cells in series, mean N tau and variance N (tau^2 + tau dt).
TEST(BoronTransport, APulseTakesTheTransitTime) {
    const ChannelTimeState state = steady(85.0, 0.0);
    const double tau = water_mass_kg(channel(), state) / cells / 85.0;
    const double step_s = 0.2 * tau;
    std::vector<double> ppm(cells, 0.0);
    double sum = 0.0;
    double mean = 0.0;
    double square = 0.0;
    for (int n = 0; n < 1000; ++n) {
        ppm = advance_boron(channel(), state, state, ppm, n == 0 ? 1.0 : 0.0, step_s);
        const double time = step_s * n;
        sum += ppm.back();
        mean += ppm.back() * time;
        square += ppm.back() * time * time;
    }
    mean /= sum;
    EXPECT_NEAR(sum, 1.0, 1e-12);
    EXPECT_NEAR(mean, cells * tau, 1e-3 * cells * tau);
    EXPECT_NEAR((square / sum) - (mean * mean), cells * ((tau * tau) + (tau * step_s)),
                1e-3 * cells * tau * tau);
}

} // namespace
