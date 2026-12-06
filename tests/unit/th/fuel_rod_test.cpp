// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>

namespace nts::th {
namespace {

// BEAVRS radii, linear power, bulk and wall HTC of the plan §3 2.3 cases.
constexpr double r_f = 0.0039218;
constexpr double r_ci = 0.0040005;
constexpr double r_co = 0.0045720;
constexpr double q_prime = 17600.0;
constexpr double t_b = 580.0;
constexpr double h_w = 34000.0;
constexpr double h_gap = 1.0e4;
constexpr double k_f = 3.0;
constexpr double k_c = 16.0;
constexpr double stefan_boltzmann = 5.670374419e-8;

FuelRodDescription constant_rod(std::size_t pellet_rings, std::size_t clad_rings) {
    return FuelRodDescription{
        .pellet_radius_m = r_f,
        .clad_inner_radius_m = r_ci,
        .clad_outer_radius_m = r_co,
        .pellet_rings = pellet_rings,
        .clad_rings = clad_rings,
        .fuel_model = FuelConductivityModel::constant,
        .fuel_conductivity_w_per_m_k = k_f,
        .porosity = 0.0,
        .clad_model = CladConductivityModel::constant,
        .clad_conductivity_w_per_m_k = k_c,
        .gap_model = GapModel::constant,
        .gap_conductance_w_per_m2_k = h_gap,
        .gas = GasGap{},
    };
}

FuelRodBoundary beavrs_boundary() {
    return FuelRodBoundary{
        .linear_power_w_per_m = q_prime,
        .bulk_temperature_k = t_b,
        .wall_htc_w_per_m2_k = h_w,
    };
}

FuelRodSolution solve_ok(const FuelRodDescription& rod, const FuelRodSolveOptions& options = {}) {
    const auto result = solve_fuel_rod(rod, beavrs_boundary(), options);
    EXPECT_TRUE(result.has_value()) << (result.has_value() ? "" : result.error().message);
    return result.value();
}

FuelRodSolveOptions converged_options() {
    FuelRodSolveOptions options;
    options.temperature_tolerance_k = 1e-9;
    options.max_iterations = 200;
    return options;
}

// Table of §14.9 for a single pellet ring and a single cladding ring with constant properties.
TEST(FuelRodTest, SingleRingsMatchTheClosedForm) {
    const double pi = std::numbers::pi;
    const double ln_clad = std::log(r_co / r_ci) / (2.0 * pi * k_c);
    const double wall = 1.0 / (2.0 * pi * r_co * h_w);
    const double gap_film = 1.0 / (2.0 * pi * r_f * h_gap);
    const double t_co = t_b + (q_prime * wall);
    const double t_ci = t_b + (q_prime * (ln_clad + wall));
    const double t_fs = t_b + (q_prime * (gap_film + ln_clad + wall));
    const double t_cl = t_fs + (q_prime / (4.0 * pi * k_f));
    const double t_1 = t_fs + (q_prime / (8.0 * pi * k_f));

    const FuelRodSolution s = solve_ok(constant_rod(1, 1), converged_options());
    EXPECT_NEAR(s.clad_outer_temperature_k, t_co, 1e-9);
    EXPECT_NEAR(s.clad_inner_temperature_k, t_ci, 1e-9);
    EXPECT_NEAR(s.pellet_surface_temperature_k, t_fs, 1e-9);
    EXPECT_NEAR(s.centreline_temperature_k, t_cl, 1e-9);
    EXPECT_NEAR(s.pellet_average_temperature_k, t_1, 1e-9);
    EXPECT_NEAR(s.doppler_temperature_k, (0.42 * t_cl) + (0.58 * t_fs), 1e-9);
}

TEST(FuelRodTest, ConstantPropertiesConvergeInTwoIterations) {
    const FuelRodSolution s = solve_ok(constant_rod(5, 3), converged_options());
    EXPECT_EQ(s.iterations, 2U);
    EXPECT_EQ(s.last_temperature_change_k, 0.0);
    EXPECT_EQ(s.pellet_temperature_k.size(), 5U);
    EXPECT_EQ(s.clad_temperature_k.size(), 3U);
}

TEST(FuelRodTest, WallCarriesTheWholeRodPower) {
    const FuelRodSolution s = solve_ok(constant_rod(4, 2));
    EXPECT_NEAR(s.wall_linear_heat_w_per_m, q_prime, 1e-12 * q_prime);
    EXPECT_NEAR(s.gap_linear_heat_w_per_m, q_prime, 1e-12 * q_prime);
}

TEST(FuelRodTest, ReachingTheCapReportsNotConvergedWithTheLastChange) {
    FuelRodSolveOptions options;
    options.max_iterations = 1;
    const auto result = solve_fuel_rod(constant_rod(2, 2), beavrs_boundary(), options);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, FuelRodErrorKind::not_converged);
    EXPECT_NE(result.error().message.find("last change"), std::string::npos);
}

TEST(FuelRodTest, MeshHasEqualAreaRingsAndTheContractEndpoints) {
    const auto mesh = rod_mesh(constant_rod(4, 3));
    ASSERT_TRUE(mesh.has_value());
    const double r_f2 = r_f * r_f;
    ASSERT_EQ(mesh->pellet_edge_s_m2.size(), 5U);
    EXPECT_EQ(mesh->pellet_edge_s_m2.front(), 0.0);
    EXPECT_EQ(mesh->pellet_edge_s_m2.back(), r_f2);
    for (std::size_t i = 0; i < 4; ++i) {
        EXPECT_NEAR(mesh->pellet_node_s_m2[i], (static_cast<double>(i) + 0.5) * r_f2 / 4.0, 1e-18);
    }
    EXPECT_EQ(mesh->clad_edge_radius_m.front(), r_ci);
    EXPECT_EQ(mesh->clad_edge_radius_m.back(), r_co);
    // Equal area: π (r_{j+1}² − r_j²) is the same for every cladding ring.
    const double area = std::numbers::pi * ((r_co * r_co) - (r_ci * r_ci)) / 3.0;
    for (std::size_t j = 0; j + 1 < mesh->clad_edge_radius_m.size(); ++j) {
        const double r_out = mesh->clad_edge_radius_m[j + 1];
        const double r_in = mesh->clad_edge_radius_m[j];
        EXPECT_NEAR(std::numbers::pi * ((r_out * r_out) - (r_in * r_in)), area, 1e-15);
    }
}

TEST(FuelRodTest, MeshRejectsRadiiAndRingCountsOutsideTheContract) {
    FuelRodDescription bad_order = constant_rod(2, 2);
    bad_order.clad_inner_radius_m = r_f * 0.5;
    EXPECT_FALSE(rod_mesh(bad_order).has_value());

    FuelRodDescription const no_rings = constant_rod(0, 2);
    EXPECT_FALSE(rod_mesh(no_rings).has_value());
}

TEST(FuelRodTest, NodePowerSplitsIntoLinearAndDirectHeat) {
    const NodePower node{
        .node_power_w = 17e6,
        .direct_heating_fraction = default_direct_heating_fraction,
        .fuel_rod_count = 264,
        .node_height_m = 0.2,
    };
    const auto split = split_node_power(node);
    ASSERT_TRUE(split.has_value());
    EXPECT_NEAR(split->direct_heat_w, 0.038 * 17e6, 1e-9);
    // Conservation: the rods' heat plus the direct heat is the node power (TM §14.2).
    EXPECT_NEAR((split->linear_power_w_per_m * 264.0 * 0.2) + split->direct_heat_w, 17e6, 1e-6);
}

TEST(FuelRodTest, NodePowerRejectsValuesOutsideTheContract) {
    NodePower node{.node_power_w = 1e6,
                   .direct_heating_fraction = 0.0,
                   .fuel_rod_count = 10,
                   .node_height_m = 1.0};
    node.direct_heating_fraction = 1.0;
    EXPECT_FALSE(split_node_power(node).has_value());
    node.direct_heating_fraction = 0.038;
    node.fuel_rod_count = 0;
    EXPECT_FALSE(split_node_power(node).has_value());
    node.fuel_rod_count = 10;
    node.node_power_w = -1.0;
    EXPECT_FALSE(split_node_power(node).has_value());
}

TEST(FuelRodTest, GasGapLimitIsRadiationPlusGasFilmAtEqualTemperatures) {
    GasGap gas;
    gas.mole_fraction = GasMixture{1.0, 0.0, 0.0, 0.0, 0.0};
    gas.gap_width_m = 7.87e-5;
    const double t = 800.0;
    const double denominator = (1.0 / 0.8) + (1.0 / 0.9) - 1.0;
    const double expected = (gas_conductivity_w_per_m_k(GasSpecies::helium, t) / gas.gap_width_m) +
                            ((4.0 * stefan_boltzmann * t * t * t) / denominator);
    const auto h = gas_gap_conductance_w_per_m2_k(gas, t, t);
    ASSERT_TRUE(h.has_value());
    EXPECT_NEAR(*h, expected, 1e-9 * expected);
}

TEST(FuelRodTest, GasGapRejectsInvalidWidthOrEmissivity) {
    GasGap gas;
    gas.mole_fraction = GasMixture{1.0, 0.0, 0.0, 0.0, 0.0};
    gas.gap_width_m = 0.0;
    EXPECT_FALSE(gas_gap_conductance_w_per_m2_k(gas, 900.0, 650.0).has_value());
    gas.gap_width_m = 7.87e-5;
    gas.clad_emissivity = 1.1;
    EXPECT_FALSE(gas_gap_conductance_w_per_m2_k(gas, 900.0, 650.0).has_value());
}

TEST(FuelRodTest, SolveRejectsInputsOutsideTheContract) {
    const auto expect_invalid = [](const FuelRodDescription& rod, FuelRodBoundary boundary,
                                   const FuelRodSolveOptions& options) {
        const auto result = solve_fuel_rod(rod, boundary, options);
        ASSERT_FALSE(result.has_value());
        EXPECT_EQ(result.error().kind, FuelRodErrorKind::invalid_input);
    };
    const FuelRodSolveOptions defaults;

    FuelRodDescription zero_k = constant_rod(2, 2);
    zero_k.fuel_conductivity_w_per_m_k = 0.0;
    expect_invalid(zero_k, beavrs_boundary(), defaults);

    FuelRodDescription zero_gap = constant_rod(2, 2);
    zero_gap.gap_conductance_w_per_m2_k = 0.0;
    expect_invalid(zero_gap, beavrs_boundary(), defaults);

    FuelRodBoundary negative_power = beavrs_boundary();
    negative_power.linear_power_w_per_m = -1.0;
    expect_invalid(constant_rod(2, 2), negative_power, defaults);

    FuelRodBoundary zero_bulk = beavrs_boundary();
    zero_bulk.bulk_temperature_k = 0.0;
    expect_invalid(constant_rod(2, 2), zero_bulk, defaults);

    FuelRodBoundary zero_htc = beavrs_boundary();
    zero_htc.wall_htc_w_per_m2_k = 0.0;
    expect_invalid(constant_rod(2, 2), zero_htc, defaults);

    FuelRodSolveOptions zero_tolerance;
    zero_tolerance.temperature_tolerance_k = 0.0;
    expect_invalid(constant_rod(2, 2), beavrs_boundary(), zero_tolerance);

    FuelRodSolveOptions no_iterations;
    no_iterations.max_iterations = 0;
    expect_invalid(constant_rod(2, 2), beavrs_boundary(), no_iterations);

    FuelRodSolveOptions doppler_out_of_range;
    doppler_out_of_range.doppler_weight = 1.5;
    expect_invalid(constant_rod(2, 2), beavrs_boundary(), doppler_out_of_range);

    FuelRodSolveOptions wrong_start_size;
    wrong_start_size.start_temperatures_k = {900.0, 900.0, 600.0};
    expect_invalid(constant_rod(2, 2), beavrs_boundary(), wrong_start_size);

    FuelRodDescription gas_no_width = constant_rod(2, 2);
    gas_no_width.gap_model = GapModel::gas;
    gas_no_width.gas.mole_fraction = GasMixture{1.0, 0.0, 0.0, 0.0, 0.0};
    gas_no_width.gas.gap_width_m = 0.0;
    expect_invalid(gas_no_width, beavrs_boundary(), converged_options());

    FuelRodDescription gas_bad_sum = gas_no_width;
    gas_bad_sum.gas.gap_width_m = 7.87e-5;
    gas_bad_sum.gas.mole_fraction = GasMixture{0.9, 0.0, 0.0, 0.0, 0.0};
    expect_invalid(gas_bad_sum, beavrs_boundary(), converged_options());
}

TEST(FuelRodTest, FinkFuelAboveItsRangeIsClampedAndCounted) {
    FuelRodDescription rod = constant_rod(10, 2);
    rod.fuel_model = FuelConductivityModel::fink;
    rod.porosity = 0.06;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.linear_power_w_per_m = 1e5;
    FuelRodSolveOptions options;
    options.temperature_tolerance_k = 1e-9;
    options.max_iterations = 200;
    const auto result = solve_fuel_rod(rod, boundary, options);
    ASSERT_TRUE(result.has_value());
    EXPECT_GT(result->centreline_temperature_k, uo2_max_temperature_k);
    EXPECT_GE(result->uo2_clamped_rings, 1U);
    EXPECT_EQ(result->zircaloy_clamped_rings, 0U);
}

TEST(FuelRodTest, MatproCladdingBelowItsRangeIsClampedInEveryRing) {
    FuelRodDescription rod = constant_rod(5, 2);
    rod.clad_model = CladConductivityModel::matpro;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.bulk_temperature_k = 250.0;
    boundary.linear_power_w_per_m = 1000.0;
    FuelRodSolveOptions options;
    options.temperature_tolerance_k = 1e-9;
    options.max_iterations = 200;
    const auto result = solve_fuel_rod(rod, boundary, options);
    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(result->zircaloy_clamped_rings, 2U);
    EXPECT_EQ(result->uo2_clamped_rings, 0U);
}

TEST(FuelRodTest, GasGapHeatBalanceAndStartIndependence) {
    FuelRodDescription rod = constant_rod(5, 3);
    rod.fuel_model = FuelConductivityModel::fink;
    rod.porosity = 0.06;
    rod.clad_model = CladConductivityModel::matpro;
    rod.gap_model = GapModel::gas;
    rod.gas.mole_fraction = GasMixture{0.7, 0.0, 0.0, 0.3, 0.0};
    rod.gas.gap_width_m = 7.87e-5;

    FuelRodSolveOptions from_bulk;
    from_bulk.temperature_tolerance_k = 1e-9;
    from_bulk.max_iterations = 200;
    const FuelRodSolution a = solve_ok(rod, from_bulk);
    EXPECT_NEAR(a.wall_linear_heat_w_per_m, q_prime, 1e-12 * q_prime);
    EXPECT_NEAR(a.gap_linear_heat_w_per_m, q_prime, 1e-12 * q_prime);

    FuelRodSolveOptions from_profile = from_bulk;
    from_profile.start_temperatures_k = {1400.0, 1300.0, 1200.0, 1100.0,
                                         1000.0, 800.0,  700.0,  600.0};
    const FuelRodSolution b = solve_ok(rod, from_profile);
    EXPECT_NEAR(a.centreline_temperature_k, b.centreline_temperature_k, 1e-6);
    EXPECT_NEAR(a.pellet_surface_temperature_k, b.pellet_surface_temperature_k, 1e-6);
}

} // namespace
} // namespace nts::th
