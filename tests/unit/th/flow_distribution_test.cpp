// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/parallel.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <expected>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

// Returns the value of an optional that the caller has already checked with ASSERT_TRUE. The
// explicit check keeps clang-tidy's unchecked-optional-access rule satisfied; abort is unreachable.
template <class T> [[nodiscard]] const T& checked(const std::optional<T>& opt) {
    if (!opt.has_value()) {
        std::abort();
    }
    return *opt;
}

constexpr double outlet_pressure_pa = 15.5e6;
constexpr double inlet_enthalpy_j_per_kg = 1.1e6;
constexpr std::size_t cells_per_channel = 10;
constexpr double cell_height_m = 0.366;

// BEAVRS-like assembly: 264 fuel rods, 25 tubes, lattice pitch as the assembly pitch.
AssemblyLattice beavrs_lattice(double pitch_m) {
    return AssemblyLattice{
        .assembly_pitch_m = pitch_m,
        .fuel_rod_count = 264,
        .fuel_rod_outer_radius_m = 0.00475,
        .tube_count = 25,
        .tube_outer_radius_m = 0.0056,
    };
}

ChannelDescription make_channel(double pitch_m, std::size_t cells, double height_m,
                                double inlet_loss = 0.0, double outlet_loss = 0.0) {
    ChannelDescription channel;
    channel.geometry = channel_geometry(beavrs_lattice(pitch_m)).value();
    channel.cell_heights_m.assign(cells, height_m);
    channel.inlet_loss_coefficient = inlet_loss;
    channel.outlet_loss_coefficient = outlet_loss;
    return channel;
}

ChannelHeat uniform_wall_heat(std::size_t cells, double watts_per_cell) {
    return ChannelHeat{.wall_heat_w = std::vector<double>(cells, watts_per_cell),
                       .direct_heat_w = {}};
}

CoreChannels make_core(std::vector<ChannelDescription> channels, std::vector<ChannelHeat> heat,
                       double core_flow_kg_per_s) {
    CoreChannels core;
    core.channels = std::move(channels);
    core.heat = std::move(heat);
    core.core_mass_flow_kg_per_s = core_flow_kg_per_s;
    core.inlet_enthalpy_j_per_kg = inlet_enthalpy_j_per_kg;
    core.outlet_pressure_pa = outlet_pressure_pa;
    return core;
}

// Three heated channels of the same geometry with cell powers 5e5, 7.5e5 and 1e6 W.
CoreChannels three_heated_channels(double core_flow_kg_per_s) {
    const ChannelDescription channel = make_channel(0.215, cells_per_channel, cell_height_m);
    return make_core({channel, channel, channel},
                     {uniform_wall_heat(cells_per_channel, 5.0e5),
                      uniform_wall_heat(cells_per_channel, 7.5e5),
                      uniform_wall_heat(cells_per_channel, 1.0e6)},
                     core_flow_kg_per_s);
}

// The heated channels of the thread tests: more channels than threads, each with its own power.
CoreChannels many_heated_channels() {
    constexpr std::size_t channel_count = 23;
    std::vector<ChannelHeat> heat;
    heat.reserve(channel_count);
    double cell_power_w = 4.0e5;
    for (std::size_t i = 0; i < channel_count; ++i) {
        heat.push_back(uniform_wall_heat(cells_per_channel, cell_power_w));
        cell_power_w += 3.0e4;
    }
    const std::vector<ChannelDescription> channels(
        channel_count, make_channel(0.215, cells_per_channel, cell_height_m));
    return make_core(channels, std::move(heat), 100.0 * static_cast<double>(channel_count));
}

// Verification tolerances: the pressure sweep and the flow iteration both to 1e-12.
//
// The spread after the last Newton step is the residual of the pressure drop equation at the
// final flows. The last flow change is at most flow_tolerance · W_i, and the residual of the
// linear model is that change times the difference between the forward-difference derivative
// and the exact one (relative O(derivative_step)), plus the second-order term of the curve,
// which is O(ΔW²); both are O(flow_tolerance) relative to Δp_c. The pressure sweep adds
// pressure_tolerance · |p_in − p_out| to each Δp_i, which is pressure_tolerance relative to
// Δp_c. With both tolerances at 1e-12 the spread is well below the asserted 1e-10.
FlowDistributionOptions tight_options() {
    FlowDistributionOptions options;
    options.channel.pressure_tolerance = 1.0e-12;
    options.flow_tolerance = 1.0e-12;
    return options;
}

} // namespace

TEST(FlowDistributionTest, CoreFlowIsConservedAndBypassIsExact) {
    const double core_flow_kg_per_s = 300.0;
    const double bypass_fraction = 0.05;
    CoreChannels core = three_heated_channels(core_flow_kg_per_s);
    core.bypass = make_channel(0.215, cells_per_channel, cell_height_m);
    core.bypass_heat = ChannelHeat{};
    core.bypass_fraction = bypass_fraction;

    const auto result = distribute_flow(core, tight_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;

    double flow_sum_kg_per_s = 0.0;
    for (const double flow : result->mass_flow_kg_per_s) {
        flow_sum_kg_per_s += flow;
    }
    const double core_share_kg_per_s = (1.0 - bypass_fraction) * core_flow_kg_per_s;
    EXPECT_NEAR(flow_sum_kg_per_s, core_share_kg_per_s, 1.0e-12 * core_share_kg_per_s);

    EXPECT_DOUBLE_EQ(result->bypass_mass_flow_kg_per_s, bypass_fraction * core_flow_kg_per_s);

    // Plan §5 core energy balance, 1e-12: Σ W_i (h_out,i − h_in) + W_b (h_out,b − h_in) = Σ Q.
    double absorbed_w = 0.0;
    double heat_w = 0.0;
    for (std::size_t i = 0; i < result->channels.size(); ++i) {
        const std::vector<double>& edges = result->channels[i].edge_enthalpy_j_per_kg;
        absorbed_w += result->mass_flow_kg_per_s[i] * (edges.back() - core.inlet_enthalpy_j_per_kg);
        for (const double cell_w : core.heat[i].wall_heat_w) {
            heat_w += cell_w;
        }
    }
    ASSERT_TRUE(result->bypass.has_value());
    const ChannelSolution& bypass = checked(result->bypass);
    absorbed_w += result->bypass_mass_flow_kg_per_s *
                  (bypass.edge_enthalpy_j_per_kg.back() - core.inlet_enthalpy_j_per_kg);
    EXPECT_NEAR(absorbed_w, heat_w, 1.0e-12 * heat_w);
}

// A bypass given with its default geometry and a positive bypass fraction is an input error,
// not a 0/0 trap in D_h (review F2).
TEST(FlowDistributionTest, DefaultBypassGeometryIsRejected) {
    CoreChannels core = three_heated_channels(300.0);
    core.bypass = make_channel(0.215, cells_per_channel, cell_height_m);
    core.bypass->geometry = ChannelGeometry{};
    core.bypass_heat = ChannelHeat{};
    core.bypass_fraction = 0.05;
    const auto result = distribute_flow(core);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, ChannelErrorKind::invalid_input);
}

TEST(FlowDistributionTest, EqualPressureDropHoldsAtVerificationTolerance) {
    const CoreChannels core = three_heated_channels(300.0);

    auto result = distribute_flow(core, tight_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;

    EXPECT_GE(result->iterations, 1);
    EXPECT_LE(result->last_relative_flow_change, 1.0e-12);
    EXPECT_LE(result->pressure_drop_spread, 1.0e-10);
    for (std::size_t i = 0; i < result->channels.size(); ++i) {
        EXPECT_NEAR(result->channels[i].pressure_drop_pa, result->core_pressure_drop_pa,
                    1.0e-10 * result->core_pressure_drop_pa)
            << "channel " << i;
    }
}

TEST(FlowDistributionTest, IdenticalChannelsCarryEqualFlows) {
    const ChannelDescription channel = make_channel(0.215, cells_per_channel, cell_height_m);
    const ChannelHeat heat = uniform_wall_heat(cells_per_channel, 5.0e5);
    const CoreChannels core = make_core({channel, channel, channel}, {heat, heat, heat}, 300.0);

    auto result = distribute_flow(core, tight_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;

    const double mean_flow_kg_per_s = 100.0;
    for (const double flow : result->mass_flow_kg_per_s) {
        EXPECT_NEAR(flow, result->mass_flow_kg_per_s[0], 1.0e-14 * result->mass_flow_kg_per_s[0]);
    }
    EXPECT_NEAR(result->mass_flow_kg_per_s[0], mean_flow_kg_per_s, 1.0e-12 * mean_flow_kg_per_s);
}

TEST(FlowDistributionTest, FormLossesOnlyFlowsFollowInverseSqrtOfLossCoefficient) {
    // Unheated, one 1 mm cell: the flows should scale as K^(−1/2) of the total loss coefficient.
    // Half of K at the inlet and half at the outlet.
    const std::vector<double> loss_coefficients{2.0, 5.0, 10.0};
    std::vector<ChannelDescription> channels;
    std::vector<ChannelHeat> heat;
    for (const double loss : loss_coefficients) {
        channels.push_back(make_channel(0.215, 1, 0.001, 0.5 * loss, 0.5 * loss));
        heat.push_back(ChannelHeat{});
    }
    const double area_m2 = channels[0].geometry.flow_area_m2;
    const double mass_flux_kg_per_m2_s = 1.0e4;
    const CoreChannels core = make_core(channels, heat, 3.0 * mass_flux_kg_per_m2_s * area_m2);

    auto result = distribute_flow(core);
    ASSERT_TRUE(result.has_value()) << result.error().message;

    for (std::size_t i = 0; i < loss_coefficients.size(); ++i) {
        for (std::size_t j = 0; j < loss_coefficients.size(); ++j) {
            const double flow_ratio = result->mass_flow_kg_per_s[i] / result->mass_flow_kg_per_s[j];
            const double expected_ratio = std::sqrt(loss_coefficients[j] / loss_coefficients[i]);
            EXPECT_NEAR(flow_ratio / expected_ratio, 1.0, 1.0e-3) << i << " vs " << j;
        }
    }
}

TEST(FlowDistributionTest, HotterChannelTakesLessFlowAtEqualPressureDrop) {
    const CoreChannels core = three_heated_channels(300.0);

    auto result = distribute_flow(core, tight_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;

    EXPECT_LT(result->mass_flow_kg_per_s[2], result->mass_flow_kg_per_s[1]);
    EXPECT_LT(result->mass_flow_kg_per_s[1], result->mass_flow_kg_per_s[0]);
    EXPECT_LE(result->pressure_drop_spread, 1.0e-10);
}

TEST(FlowDistributionTest, BypassPressureDropIsReportedNotEqualised) {
    CoreChannels core = three_heated_channels(300.0);
    core.bypass = make_channel(0.215, cells_per_channel, cell_height_m);
    core.bypass_fraction = 0.05;

    const auto result = distribute_flow(core, tight_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;

    ASSERT_TRUE(result->bypass.has_value());
    const double bypass_pressure_drop_pa = checked(result->bypass).pressure_drop_pa;
    // The bypass carries 5 % of the core flow, so its pressure drop is far from Δp_c.
    EXPECT_GT(std::abs(bypass_pressure_drop_pa - result->core_pressure_drop_pa),
              1.0e-3 * result->core_pressure_drop_pa);
}

TEST(FlowDistributionTest, UniformSplitIsProportionalToFlowArea) {
    const std::vector<double> pitches_m{0.215, 0.205, 0.225};
    std::vector<ChannelDescription> channels;
    std::vector<ChannelHeat> heat;
    for (const double pitch_m : pitches_m) {
        channels.push_back(make_channel(pitch_m, cells_per_channel, cell_height_m));
        heat.push_back(uniform_wall_heat(cells_per_channel, 5.0e5));
    }
    const CoreChannels core = make_core(channels, heat, 300.0);
    FlowDistributionOptions options;
    options.split = InletFlowSplit::uniform_mass_flux;

    auto result = distribute_flow(core, options);
    ASSERT_TRUE(result.has_value()) << result.error().message;

    EXPECT_EQ(result->iterations, 0);
    const double flux_reference_kg_per_m2_s =
        result->mass_flow_kg_per_s[0] / channels[0].geometry.flow_area_m2;
    double weighted_pressure_drop_pa = 0.0;
    double flow_sum_kg_per_s = 0.0;
    for (std::size_t i = 0; i < channels.size(); ++i) {
        const double flux_kg_per_m2_s =
            result->mass_flow_kg_per_s[i] / channels[i].geometry.flow_area_m2;
        EXPECT_NEAR(flux_kg_per_m2_s, flux_reference_kg_per_m2_s,
                    1.0e-14 * flux_reference_kg_per_m2_s)
            << "channel " << i;
        weighted_pressure_drop_pa +=
            result->mass_flow_kg_per_s[i] * result->channels[i].pressure_drop_pa;
        flow_sum_kg_per_s += result->mass_flow_kg_per_s[i];
    }
    EXPECT_NEAR(result->core_pressure_drop_pa, weighted_pressure_drop_pa / flow_sum_kg_per_s,
                1.0e-12 * result->core_pressure_drop_pa);
}

TEST(FlowDistributionTest, OneIterationIsNotConvergedForANontrivialSplit) {
    const CoreChannels core = three_heated_channels(300.0);
    FlowDistributionOptions options;
    options.max_iterations = 1;

    auto result = distribute_flow(core, options);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, ChannelErrorKind::not_converged);
    EXPECT_NE(result.error().message.find("last relative flow change"), std::string::npos)
        << result.error().message;
}

TEST(FlowDistributionTest, InvalidInputsAreRejected) {
    const ChannelDescription channel = make_channel(0.215, cells_per_channel, cell_height_m);
    const ChannelHeat heat = uniform_wall_heat(cells_per_channel, 5.0e5);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();

    const auto base = [&] { return make_core({channel, channel}, {heat, heat}, 200.0); };

    {
        CoreChannels core = base();
        core.channels.clear();
        core.heat.clear();
        EXPECT_EQ(distribute_flow(core).error().kind, ChannelErrorKind::invalid_input);
    }
    {
        CoreChannels core = base();
        core.heat.pop_back();
        EXPECT_EQ(distribute_flow(core).error().kind, ChannelErrorKind::invalid_input);
    }
    for (const double fraction : {1.0, -0.1, nan, infinity}) {
        CoreChannels core = base();
        core.bypass = channel;
        core.bypass_fraction = fraction;
        EXPECT_EQ(distribute_flow(core).error().kind, ChannelErrorKind::invalid_input)
            << "fraction " << fraction;
    }
    {
        CoreChannels core = base();
        core.bypass_fraction = 0.05;
        EXPECT_EQ(distribute_flow(core).error().kind, ChannelErrorKind::invalid_input);
    }
    for (const double flow : {0.0, -1.0, nan, infinity}) {
        CoreChannels core = base();
        core.core_mass_flow_kg_per_s = flow;
        EXPECT_EQ(distribute_flow(core).error().kind, ChannelErrorKind::invalid_input)
            << "core flow " << flow;
    }
    {
        FlowDistributionOptions options;
        options.flow_tolerance = 0.0;
        EXPECT_EQ(distribute_flow(base(), options).error().kind, ChannelErrorKind::invalid_input);
    }
    {
        FlowDistributionOptions options;
        options.max_iterations = 0;
        EXPECT_EQ(distribute_flow(base(), options).error().kind, ChannelErrorKind::invalid_input);
    }
    for (const double step : {0.0, nan, infinity}) {
        FlowDistributionOptions options;
        options.derivative_step = step;
        EXPECT_EQ(distribute_flow(base(), options).error().kind, ChannelErrorKind::invalid_input)
            << "derivative step " << step;
    }
}

TEST(FlowDistributionTest, ChannelErrorIsPrefixedWithItsIndex) {
    const ChannelDescription channel = make_channel(0.215, cells_per_channel, cell_height_m);
    // Channel 1 gets a heat vector of the wrong length: its solve is invalid_input.
    const CoreChannels core = make_core(
        {channel, channel},
        {uniform_wall_heat(cells_per_channel, 5.0e5), uniform_wall_heat(3, 5.0e5)}, 200.0);

    auto result = distribute_flow(core);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, ChannelErrorKind::invalid_input);
    EXPECT_EQ(result.error().message.rfind("channel 1: ", 0), 0U) << result.error().message;
}

TEST(FlowDistributionTest, BypassChannelErrorIsPrefixedWithBypass) {
    const ChannelDescription channel = make_channel(0.215, cells_per_channel, cell_height_m);
    CoreChannels core = make_core({channel}, {uniform_wall_heat(cells_per_channel, 5.0e5)}, 200.0);
    core.bypass = channel;
    core.bypass_heat = uniform_wall_heat(3, 5.0e5);
    core.bypass_fraction = 0.05;

    auto result = distribute_flow(core);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, ChannelErrorKind::invalid_input);
    EXPECT_EQ(result.error().message.rfind("bypass: ", 0), 0U) << result.error().message;
}

TEST(FlowDistributionTest, ResultIsBitIdenticalForEveryThreadCount) {
    const CoreChannels core = many_heated_channels();
    for (const InletFlowSplit split :
         {InletFlowSplit::equal_pressure_drop, InletFlowSplit::uniform_mass_flux}) {
        FlowDistributionOptions options = tight_options();
        options.split = split;
        const auto serial = distribute_flow(core, options);
        ASSERT_TRUE(serial.has_value()) << serial.error().message;
        for (const std::size_t threads : {2U, 3U, 8U}) {
            SCOPED_TRACE(threads);
            const auto threaded = distribute_flow(core, options, Parallelism(threads));
            ASSERT_TRUE(threaded.has_value()) << threaded.error().message;
            EXPECT_EQ(threaded->iterations, serial->iterations);
            EXPECT_EQ(threaded->mass_flow_kg_per_s, serial->mass_flow_kg_per_s);
            EXPECT_EQ(threaded->core_pressure_drop_pa, serial->core_pressure_drop_pa);
            EXPECT_EQ(threaded->last_relative_flow_change, serial->last_relative_flow_change);
            EXPECT_EQ(threaded->pressure_drop_spread, serial->pressure_drop_spread);
            for (std::size_t i = 0; i < core.channels.size(); ++i) {
                EXPECT_EQ(threaded->channels[i].edge_enthalpy_j_per_kg,
                          serial->channels[i].edge_enthalpy_j_per_kg);
                EXPECT_EQ(threaded->channels[i].edge_pressure_pa,
                          serial->channels[i].edge_pressure_pa);
            }
        }
    }
}

// Two channels fail: channel 7 at once, on the length of its heat, and channel 2 only after its
// sweep has reached the top cell, whose heat takes the coolant past saturated steam. The error is
// channel 2's although channel 7 finishes first.
TEST(FlowDistributionTest, TheLowestFailingChannelIsReportedForEveryThreadCount) {
    CoreChannels core = many_heated_channels();
    core.heat[7] = uniform_wall_heat(3, 5.0e5);
    core.heat[2].wall_heat_w.back() = 1.0e9;
    const auto serial = distribute_flow(core);
    ASSERT_FALSE(serial.has_value());
    EXPECT_TRUE(serial.error().message.starts_with("channel 2: ")) << serial.error().message;
    for (const std::size_t threads : {2U, 3U, 8U}) {
        const auto threaded = distribute_flow(core, {}, Parallelism(threads));
        ASSERT_FALSE(threaded.has_value());
        EXPECT_EQ(threaded.error().kind, serial.error().kind);
        EXPECT_EQ(threaded.error().message, serial.error().message);
    }
}

} // namespace nts::th
