// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/parallel.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/th/coolant_channel.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <numbers>
#include <utility>
#include <vector>

#include "../common/test_directory.hpp"
#include "couple_fixture.hpp"

namespace nts::couple {
namespace {

// The coupled test core of couple_fixture.hpp.
constexpr std::size_t nz = test::couple_nz;
constexpr double thermal_power_w = test::couple_thermal_power_w;

Problem make_problem(const std::filesystem::path& dir) {
    return test::make_coupled_problem(dir);
}

using test::node_at;

// The value of a result that the test has already checked to hold one.
template <class T, class E> const T& checked(const std::expected<T, E>& result) {
    if (!result.has_value()) {
        std::abort();
    }
    return *result;
}

// Equal, or both NaN (the reflector nodes have NaN rod temperatures).
bool same_value(double a, double b) {
    return a == b || (std::isnan(a) && std::isnan(b));
}

// The expected role of a node of a channel column (k = 0 below, 3 above, else heated).
NodeRole channel_role(std::size_t k) {
    if (k == 0) {
        return NodeRole::below_channel;
    }
    if (k == nz - 1) {
        return NodeRole::above_channel;
    }
    return NodeRole::heated;
}

// The expected role of a node of a column without a channel.
NodeRole radial_role(std::size_t k) {
    if (k == 0) {
        return NodeRole::radial_below;
    }
    if (k == nz - 1) {
        return NodeRole::radial_above;
    }
    return NodeRole::radial_heated_layer;
}

// The power of one node.
double power_at(const Problem& problem, const std::vector<double>& powers, std::size_t i,
                std::size_t j, std::size_t k) {
    return powers[node_at(problem, i, j, k)];
}

// The homogeneous cosine weight (TM §18.2 step 1) of a node of height h_cm between lo and hi.
double cosine_weight(double volume_cm3, double height_cm, double lower_cm, double upper_cm,
                     double z_mid_cm, double heated_cm) {
    return volume_cm3 * (heated_cm / (std::numbers::pi * height_cm)) *
           (std::sin(std::numbers::pi * (upper_cm - z_mid_cm) / heated_cm) -
            std::sin(std::numbers::pi * (lower_cm - z_mid_cm) / heated_cm));
}

class FieldExchangeTest : public ::testing::Test {
protected:
    test::TestDirectory directory_;
};

TEST_F(FieldExchangeTest, LayoutGivesRolesChannelsAndRods) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);

    // Channels in position order: (2, 0) is position 2 (type 0), (1, 1) is position 4 (type 1).
    EXPECT_EQ(layout.channel_positions, (std::vector<std::size_t>{2, 4}));
    EXPECT_EQ(layout.channel_types, (std::vector<std::size_t>{0, 1}));
    ASSERT_EQ(layout.channels.size(), 2U);
    ASSERT_TRUE(layout.bypass.has_value());

    // Heated cells: 30 and 25 cm (layers 1, 2) above a 20 cm bottom. Unit conversion is exact up
    // to one rounding of a decimal, so 1e-12 m is well below any meaningful difference.
    const std::vector<double> heights{0.3, 0.25};
    EXPECT_NEAR(layout.channels[0].bottom_elevation_m, 0.2, 1e-12);
    ASSERT_EQ(layout.channels[0].cell_heights_m.size(), heights.size());
    for (std::size_t c = 0; c < heights.size(); ++c) {
        EXPECT_NEAR(layout.channels[0].cell_heights_m[c], heights[c], 1e-12);
    }
    // The bypass is unheated and has no grids or end losses.
    if (const auto& bypass = layout.bypass; bypass) {
        EXPECT_EQ(bypass->geometry.heated_perimeter_m, 0.0);
        EXPECT_TRUE(bypass->grids.empty());
    } else {
        ADD_FAILURE() << "the layout has no bypass";
    }

    // Each channel's heated node of cell c is the node at (i, j, c + 1).
    for (std::size_t k = 0; k < nz; ++k) {
        const NodePlace& type0 = layout.nodes[node_at(problem, 2, 0, k)];
        const NodePlace& type1 = layout.nodes[node_at(problem, 1, 1, k)];
        EXPECT_EQ(type0.role, channel_role(k));
        EXPECT_EQ(type1.role, channel_role(k));
        EXPECT_EQ(type0.channel, 0U);
        EXPECT_EQ(type1.channel, 1U);
        if (channel_role(k) == NodeRole::heated) {
            EXPECT_EQ(type0.cell, k - 1);
            EXPECT_EQ(type1.cell, k - 1);
        }
        for (const auto& [i, j] :
             {std::pair{std::size_t{0}, std::size_t{1}}, std::pair{std::size_t{1}, std::size_t{0}},
              std::pair{std::size_t{2}, std::size_t{1}}}) {
            const NodePlace& radial = layout.nodes[node_at(problem, i, j, k)];
            EXPECT_EQ(radial.role, radial_role(k));
            // A radial reflector node in a heated layer takes the bypass state of cell k − 1.
            if (radial.role == NodeRole::radial_heated_layer) {
                EXPECT_EQ(radial.cell, k - 1);
            }
        }
    }

    // One rod per assembly type with the settings' ring counts.
    ASSERT_EQ(layout.fuel_rods.size(), 2U);
    const auto& options = problem.input.coupling_options;
    for (const auto& rod : layout.fuel_rods) {
        EXPECT_EQ(rod.pellet_rings, static_cast<std::size_t>(options.pellet_rings));
        EXPECT_EQ(rod.clad_rings, static_cast<std::size_t>(options.clad_rings));
    }
}

TEST_F(FieldExchangeTest, InitialPowerIsFlatOrCosineAndSumsToThermalPower) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    const auto flat = initial_node_power(problem, layout, InitialPowerShape::flat);
    const auto cosine = initial_node_power(problem, layout, InitialPowerShape::cosine);

    // Flat power is proportional to the node volume: (2, 0, 1) is 10 × 10 × 30 cm³ and (2, 0, 2)
    // is 10 × 10 × 25 cm³. The ratio is exact up to two divisions.
    EXPECT_NEAR(power_at(problem, flat, 2, 0, 1) / power_at(problem, flat, 2, 0, 2), 30.0 / 25.0,
                1e-12);

    // Cosine power against the closed form of TM §18.2 step 1 with H = 55 cm and z_mid = 47.5 cm
    // (heated from 20 to 75 cm). Two weights, compared as a ratio: 1e-12 covers the sin/division
    // round-off.
    const double heated_cm = 55.0;
    const double z_mid_cm = 47.5;
    const double w_a = cosine_weight(10.0 * 10.0 * 30.0, 30.0, 20.0, 50.0, z_mid_cm, heated_cm);
    const double w_b = cosine_weight(10.0 * 10.0 * 25.0, 25.0, 50.0, 75.0, z_mid_cm, heated_cm);
    EXPECT_NEAR(power_at(problem, cosine, 2, 0, 1) / power_at(problem, cosine, 2, 0, 2), w_a / w_b,
                1e-12);

    // Totals equal the thermal power to 1e-14 relative (a few roundings over four heated nodes),
    // and reflector nodes carry no power.
    double flat_total = 0.0;
    double cosine_total = 0.0;
    for (std::size_t n = 0; n < flat.size(); ++n) {
        flat_total += flat[n];
        cosine_total += cosine[n];
        if (layout.nodes[n].role != NodeRole::heated) {
            EXPECT_EQ(flat[n], 0.0);
            EXPECT_EQ(cosine[n], 0.0);
        }
    }
    EXPECT_NEAR(flat_total, thermal_power_w, 1e-14 * thermal_power_w);
    EXPECT_NEAR(cosine_total, thermal_power_w, 1e-14 * thermal_power_w);
}

// Plan §5 zero-power limit: without heat every heated cell holds the inlet enthalpy at its own
// pressure, so T_m = T(p_cell, h_in) (not T_in: the pressure falls along the channel), and the
// rod sits at its bulk temperature.
TEST_F(FieldExchangeTest, ZeroPowerGivesTheInletEnthalpyAtTheCellPressure) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    const std::vector<double> zero(problem.input.reactor.node_count(), 0.0);
    const auto result = solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem),
                                                 zero, nullptr, Parallelism(4));
    ASSERT_TRUE(result.has_value());
    const ThermalHydraulicState& state = checked(result);

    std::size_t heated = 0;
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        const NodePlace& place = layout.nodes[n];
        if (place.role != NodeRole::heated) {
            continue;
        }
        ++heated;
        const th::ChannelCell& cell = state.flow.channels[place.channel].cells[place.cell];
        EXPECT_EQ(cell.mean_enthalpy_j_per_kg, state.inlet_enthalpy_j_per_kg);
        const auto inlet = th::coolant_state(cell.pressure_pa, state.inlet_enthalpy_j_per_kg);
        ASSERT_TRUE(inlet.has_value());
        EXPECT_NEAR(state.node_states[n].moderator_temperature_k, checked(inlet).temperature_k,
                    1e-9);
        // No power: the rod's fixed point is its bulk temperature (Doppler average of equal
        // ring temperatures).
        EXPECT_NEAR(state.node_states[n].doppler_temperature_k,
                    state.node_states[n].moderator_temperature_k, 1e-9);
    }
    EXPECT_EQ(heated, 4U);
    EXPECT_EQ(state.coolant_heat_w, 0.0);
    EXPECT_EQ(state.node_power_w, 0.0);
}

TEST_F(FieldExchangeTest, CoolantHeatMatchesNodePowerAndEdgesCarryTheirStates) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    const auto powers = initial_node_power(problem, layout, InitialPowerShape::cosine);
    const auto result = solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem),
                                                 powers, nullptr, Parallelism(1));
    ASSERT_TRUE(result.has_value());
    const ThermalHydraulicState& state = checked(result);

    // Every watt of the heated nodes ends in the coolant: the flows are solved to 1e-10 relative,
    // so the balance holds to 1e-9 of the power.
    EXPECT_NEAR(state.node_power_w, thermal_power_w, 1e-9 * thermal_power_w);
    EXPECT_NEAR(state.coolant_heat_w, state.node_power_w, 1e-9 * thermal_power_w);

    // A channel's inlet node holds its inlet edge state, and its outlet node the outlet edge
    // state; both are the same coolant_state call as the solution's edges, so they match exactly.
    const th::FlowDistributionSolution& flow = state.flow;
    const auto inlet_state = th::coolant_state(flow.channels[0].edge_pressure_pa.front(),
                                               flow.channels[0].edge_enthalpy_j_per_kg.front());
    const auto outlet_state = th::coolant_state(flow.channels[0].edge_pressure_pa.back(),
                                                flow.channels[0].edge_enthalpy_j_per_kg.back());
    ASSERT_TRUE(inlet_state.has_value());
    ASSERT_TRUE(outlet_state.has_value());
    EXPECT_EQ(state.node_states[node_at(problem, 2, 0, 0)].moderator_temperature_k,
              checked(inlet_state).temperature_k);
    EXPECT_EQ(state.node_states[node_at(problem, 2, 0, nz - 1)].moderator_temperature_k,
              checked(outlet_state).temperature_k);

    // The rods heat the fuel: the Doppler temperature exceeds the coolant at every heated node.
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        if (layout.nodes[n].role == NodeRole::heated) {
            EXPECT_GT(state.node_states[n].doppler_temperature_k,
                      state.node_states[n].moderator_temperature_k);
        }
    }
}

// The core takes flow, inlet enthalpy, boron and pressure from its boundary, not from the operating
// state: two problems whose operating states differ in all four give the same states, bit for bit,
// at one boundary, in a steady pass and in a time step.
TEST_F(FieldExchangeTest, TheBoundaryDecidesNotTheOperatingState) {
    const Problem problem = make_problem(directory_.path());
    const Problem other = test::make_coupled_problem(directory_.path(), [](auto& root) {
        auto& state = root.groups["operating_state"].datasets;
        state["system_pressure"].numbers = {15.0e6};
        state["inlet_temperature"].numbers = {555.0};
        state["core_flow"].numbers = {1000.0};
        state["boron"].numbers = {600.0};
    });
    const CoreLayout layout = make_core_layout(problem);
    const auto powers = initial_node_power(problem, layout, InitialPowerShape::cosine);
    const CoreBoundary before = imposed_core_boundary(problem);
    const CoreBoundary boundary = imposed_core_boundary(other);
    ASSERT_NE(boundary.inlet_enthalpy_j_per_kg, before.inlet_enthalpy_j_per_kg);
    const auto expect_same = [&](const ThermalHydraulicState& a, const ThermalHydraulicState& b) {
        double flow = a.flow.bypass_mass_flow_kg_per_s;
        for (const double channel : a.flow.mass_flow_kg_per_s) {
            flow += channel;
        }
        EXPECT_NEAR(flow, 1000.0, 1e-6);
        EXPECT_EQ(a.inlet_enthalpy_j_per_kg, boundary.inlet_enthalpy_j_per_kg);
        EXPECT_EQ(a.flow.mass_flow_kg_per_s, b.flow.mass_flow_kg_per_s);
        for (std::size_t n = 0; n < a.node_states.size(); ++n) {
            EXPECT_EQ(a.node_states[n].boron_ppm, 600.0);
            EXPECT_EQ(a.node_states[n].moderator_temperature_k,
                      b.node_states[n].moderator_temperature_k);
            EXPECT_EQ(a.node_states[n].moderator_density_kg_m3,
                      b.node_states[n].moderator_density_kg_m3);
            EXPECT_EQ(a.node_states[n].doppler_temperature_k,
                      b.node_states[n].doppler_temperature_k);
        }
    };

    const auto steady =
        solve_thermal_hydraulics(problem, layout, boundary, powers, nullptr, Parallelism(1));
    const auto steady_of_other =
        solve_thermal_hydraulics(other, layout, boundary, powers, nullptr, Parallelism(1));
    ASSERT_TRUE(steady.has_value() && steady_of_other.has_value());
    expect_same(checked(steady), checked(steady_of_other));

    const auto old =
        solve_thermal_hydraulics(problem, layout, before, powers, nullptr, Parallelism(1));
    ASSERT_TRUE(old.has_value());
    const ThermalTimeState start = thermal_time_state(problem, layout, before, checked(old));
    const auto advance = [&](const Problem& of) {
        return advance_thermal_hydraulics(of, layout, boundary, start, checked(old), powers, 100.0,
                                          true, Parallelism(1));
    };
    const auto step = advance(problem);
    const auto step_of_other = advance(other);
    ASSERT_TRUE(step.has_value() && step_of_other.has_value());
    expect_same(checked(step).state, checked(step_of_other).state);
}

TEST_F(FieldExchangeTest, RestartFromPreviousRingsReturnsTheSameStates) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    const auto powers = initial_node_power(problem, layout, InitialPowerShape::cosine);
    const auto first_result = solve_thermal_hydraulics(
        problem, layout, imposed_core_boundary(problem), powers, nullptr, Parallelism(1));
    ASSERT_TRUE(first_result.has_value());
    const ThermalHydraulicState& first = checked(first_result);
    const auto second_result = solve_thermal_hydraulics(
        problem, layout, imposed_core_boundary(problem), powers, &first, Parallelism(1));
    ASSERT_TRUE(second_result.has_value());
    const ThermalHydraulicState& second = checked(second_result);

    // The coolant does not depend on the rods, so its states repeat exactly. The rods stop when
    // a pass changes a temperature by at most the rod tolerance (1e-3 K in the production set);
    // two runs from different starts agree within 1e-2 K, a factor ten above that bound.
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        EXPECT_EQ(second.node_states[n].moderator_temperature_k,
                  first.node_states[n].moderator_temperature_k);
        if (layout.nodes[n].role == NodeRole::heated) {
            EXPECT_NEAR(second.node_states[n].doppler_temperature_k,
                        first.node_states[n].doppler_temperature_k, 1e-2);
        }
    }
}

TEST_F(FieldExchangeTest, ThreadCountDoesNotChangeTheStates) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    const auto powers = initial_node_power(problem, layout, InitialPowerShape::cosine);
    const auto serial = solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem),
                                                 powers, nullptr, Parallelism(1));
    const auto threaded = solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem),
                                                   powers, nullptr, Parallelism(4));
    ASSERT_TRUE(serial.has_value());
    ASSERT_TRUE(threaded.has_value());
    const ThermalHydraulicState& a = checked(serial);
    const ThermalHydraulicState& b = checked(threaded);

    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        EXPECT_TRUE(same_value(a.node_states[n].moderator_temperature_k,
                               b.node_states[n].moderator_temperature_k));
        EXPECT_TRUE(same_value(a.node_states[n].doppler_temperature_k,
                               b.node_states[n].doppler_temperature_k));
        EXPECT_TRUE(same_value(a.node_states[n].moderator_density_kg_m3,
                               b.node_states[n].moderator_density_kg_m3));
        EXPECT_TRUE(same_value(a.centreline_temperature_k[n], b.centreline_temperature_k[n]));
        EXPECT_TRUE(same_value(a.fuel_surface_temperature_k[n], b.fuel_surface_temperature_k[n]));
        EXPECT_TRUE(same_value(a.clad_surface_temperature_k[n], b.clad_surface_temperature_k[n]));
    }
    EXPECT_TRUE(same_value(a.coolant_heat_w, b.coolant_heat_w));
}

TEST_F(FieldExchangeTest, DryoutNamesTheChannelPosition) {
    const Problem problem = make_problem(directory_.path());
    const CoreLayout layout = make_core_layout(problem);
    // 1e10 W per heated node drives both channels past the saturated vapour enthalpy.
    std::vector<double> powers(problem.input.reactor.node_count(), 0.0);
    for (std::size_t n = 0; n < layout.nodes.size(); ++n) {
        if (layout.nodes[n].role == NodeRole::heated) {
            powers[n] = 1e10;
        }
    }
    const auto result = solve_thermal_hydraulics(problem, layout, imposed_core_boundary(problem),
                                                 powers, nullptr, Parallelism(1));
    ASSERT_FALSE(result.has_value());
    const std::string& message = result.error().message;
    EXPECT_TRUE(message.contains("thermal hydraulics: flow distribution:"));
    const bool names_channel =
        message.contains("position (2, 0)") || message.contains("position (1, 1)");
    EXPECT_TRUE(names_channel) << message;
}

} // namespace
} // namespace nts::couple
