// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <limits>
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
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();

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

// A rod with the gas gap of the plan's gas-gap cases (δ = 7.87e-5 m, ε defaults).
FuelRodDescription gas_rod(std::size_t pellet_rings, std::size_t clad_rings,
                           const GasMixture& mixture) {
    FuelRodDescription rod = constant_rod(pellet_rings, clad_rings);
    rod.gap_model = GapModel::gas;
    rod.gas.mole_fraction = mixture;
    rod.gas.gap_width_m = 7.87e-5;
    return rod;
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

// The result is invalid_input and its message names the offending quantity and value.
template <typename T>
void expect_invalid(const std::expected<T, FuelRodError>& result, const std::string& offending) {
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, FuelRodErrorKind::invalid_input);
    EXPECT_NE(result.error().message.find(offending), std::string::npos) << result.error().message;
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
    EXPECT_EQ(s.gap_bisections, 0U);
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

// TM §14.3: the cladding node of ring j has mid-area squared radius, s_{c,j} = ½ (s_j + s_{j+1}).
TEST(FuelRodTest, CladNodeRadiusIsTheMidAreaRadiusOfItsRing) {
    const auto mesh = rod_mesh(constant_rod(4, 3));
    ASSERT_TRUE(mesh.has_value());
    for (std::size_t j = 0; j < 3; ++j) {
        const double e_in = mesh->clad_edge_radius_m[j];
        const double e_out = mesh->clad_edge_radius_m[j + 1];
        const double mid_area = 0.5 * ((e_in * e_in) + (e_out * e_out));
        const double node = mesh->clad_node_radius_m[j];
        EXPECT_NEAR(node * node, mid_area, 1e-12 * mid_area);
    }
}

TEST(FuelRodTest, MeshRejectsGeometryAndRingCountsWithTheOffendingValue) {
    FuelRodDescription bad_inner = constant_rod(2, 2);
    bad_inner.clad_inner_radius_m = 0.0019609;
    FuelRodDescription bad_outer = constant_rod(2, 2);
    bad_outer.clad_outer_radius_m = r_ci;
    FuelRodDescription nan_pellet = constant_rod(2, 2);
    nan_pellet.pellet_radius_m = nan_value;
    expect_invalid(rod_mesh(bad_inner), "clad inner radius is 0.0019609");
    expect_invalid(rod_mesh(bad_outer), "clad outer radius is 0.0040005");
    expect_invalid(rod_mesh(nan_pellet), "pellet radius (m) is nan");
    expect_invalid(rod_mesh(constant_rod(0, 2)), "pellet ring count is 0");
    expect_invalid(rod_mesh(constant_rod(2, 0)), "cladding ring count is 0");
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

// The rod counts and the height have no defaults: omitting them is invalid input.
TEST(FuelRodTest, NodePowerRejectsValuesOutsideTheContract) {
    const auto valid = [] {
        NodePower node;
        node.node_power_w = 1e6;
        node.fuel_rod_count = 10;
        node.node_height_m = 1.0;
        return node;
    };
    NodePower fraction_one = valid();
    fraction_one.direct_heating_fraction = 1.0;
    expect_invalid(split_node_power(fraction_one), "direct heating fraction (-) is 1");
    NodePower fraction_negative = valid();
    fraction_negative.direct_heating_fraction = -0.1;
    expect_invalid(split_node_power(fraction_negative), "direct heating fraction (-) is -0.1");
    NodePower fraction_nan = valid();
    fraction_nan.direct_heating_fraction = nan_value;
    expect_invalid(split_node_power(fraction_nan), "direct heating fraction (-) is nan");
    NodePower no_rods = valid();
    no_rods.fuel_rod_count = 0;
    expect_invalid(split_node_power(no_rods), "fuel rod count is 0");
    NodePower zero_height = valid();
    zero_height.node_height_m = 0.0;
    expect_invalid(split_node_power(zero_height), "node height (m) is 0");
    NodePower nan_height = valid();
    nan_height.node_height_m = nan_value;
    expect_invalid(split_node_power(nan_height), "node height (m) is nan");
    NodePower negative_power = valid();
    negative_power.node_power_w = -1.0;
    expect_invalid(split_node_power(negative_power), "node power (W) is -1");
    NodePower infinite_power = valid();
    infinite_power.node_power_w = std::numeric_limits<double>::infinity();
    expect_invalid(split_node_power(infinite_power), "node power (W) is inf");
    NodePower only_power;
    only_power.node_power_w = 1e6;
    expect_invalid(split_node_power(only_power), "fuel rod count is 0");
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

TEST(FuelRodTest, GasGapRejectsInvalidWidthAndEmissivitiesWithTheOffendingValue) {
    const GasMixture helium{1.0, 0.0, 0.0, 0.0, 0.0};
    const auto make = [&helium](double width, double fuel_e, double clad_e) {
        return GasGap{.mole_fraction = helium,
                      .gap_width_m = width,
                      .fuel_emissivity = fuel_e,
                      .clad_emissivity = clad_e};
    };
    expect_invalid(gas_gap_conductance_w_per_m2_k(make(0.0, 0.8, 0.9), 900.0, 650.0),
                   "gap width (m) is 0");
    expect_invalid(gas_gap_conductance_w_per_m2_k(make(7.87e-5, 0.8, 1.1), 900.0, 650.0),
                   "clad emissivity (-) is 1.1");
    expect_invalid(gas_gap_conductance_w_per_m2_k(make(7.87e-5, 0.0, 0.9), 900.0, 650.0),
                   "fuel emissivity (-) is 0");
    expect_invalid(gas_gap_conductance_w_per_m2_k(make(7.87e-5, nan_value, 0.9), 900.0, 650.0),
                   "fuel emissivity (-) is nan");
}

// Each rejection names the quantity and the offending value, per the contract's inputs.
TEST(FuelRodTest, SolveRejectsInputsOutsideTheContractWithTheOffendingValue) {
    struct Case {
        FuelRodDescription rod;
        FuelRodBoundary boundary;
        FuelRodSolveOptions options;
        std::string offending;
    };
    const FuelRodSolveOptions defaults;

    FuelRodDescription zero_k = constant_rod(2, 2);
    zero_k.fuel_conductivity_w_per_m_k = 0.0;
    FuelRodDescription negative_clad_k = constant_rod(2, 2);
    negative_clad_k.clad_conductivity_w_per_m_k = -1.0;
    FuelRodDescription zero_gap = constant_rod(2, 2);
    zero_gap.gap_conductance_w_per_m2_k = 0.0;
    const FuelRodDescription no_clad_rings = constant_rod(2, 0);
    FuelRodDescription outer_at_inner = constant_rod(2, 2);
    outer_at_inner.clad_outer_radius_m = r_ci;
    FuelRodDescription bad_porosity = constant_rod(2, 2);
    bad_porosity.fuel_model = FuelConductivityModel::fink;
    bad_porosity.porosity = 0.4;
    FuelRodDescription gas_no_width = gas_rod(2, 2, GasMixture{1.0, 0.0, 0.0, 0.0, 0.0});
    gas_no_width.gas.gap_width_m = 0.0;
    const FuelRodDescription gas_bad_sum = gas_rod(2, 2, GasMixture{0.9, 0.0, 0.0, 0.0, 0.0});
    const FuelRodDescription gas_nan_fraction =
        gas_rod(2, 2, GasMixture{1.0, nan_value, 0.0, 0.0, 0.0});
    FuelRodDescription gas_zero_emissivity = gas_rod(2, 2, GasMixture{1.0, 0.0, 0.0, 0.0, 0.0});
    gas_zero_emissivity.gas.clad_emissivity = 0.0;

    FuelRodBoundary negative_power = beavrs_boundary();
    negative_power.linear_power_w_per_m = -1.0;
    FuelRodBoundary zero_bulk = beavrs_boundary();
    zero_bulk.bulk_temperature_k = 0.0;
    FuelRodBoundary nan_bulk = beavrs_boundary();
    nan_bulk.bulk_temperature_k = nan_value;
    FuelRodBoundary zero_htc = beavrs_boundary();
    zero_htc.wall_htc_w_per_m2_k = 0.0;

    FuelRodSolveOptions zero_tolerance;
    zero_tolerance.temperature_tolerance_k = 0.0;
    FuelRodSolveOptions no_iterations;
    no_iterations.max_iterations = 0;
    FuelRodSolveOptions doppler_out_of_range;
    doppler_out_of_range.doppler_weight = 1.5;
    FuelRodSolveOptions wrong_start_size;
    wrong_start_size.start_temperatures_k = {900.0, 900.0, 600.0};
    FuelRodSolveOptions nan_cladding_start;
    nan_cladding_start.start_temperatures_k = {900.0, 900.0, nan_value, 600.0};
    FuelRodSolveOptions zero_pellet_start;
    zero_pellet_start.start_temperatures_k = {900.0, 0.0, 600.0, 600.0};

    const std::array<Case, 19> cases = {{
        {.rod = zero_k,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "fuel conductivity (W m^-1 K^-1) is 0"},
        {.rod = negative_clad_k,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "cladding conductivity (W m^-1 K^-1) is -1"},
        {.rod = zero_gap,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "gap conductance (W m^-2 K^-1) is 0"},
        {.rod = no_clad_rings,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "cladding ring count is 0"},
        {.rod = outer_at_inner,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "clad outer radius is 0.0040005"},
        {.rod = bad_porosity,
         .boundary = beavrs_boundary(),
         .options = defaults,
         .offending = "UO2 porosity 0.4 is outside"},
        {.rod = constant_rod(2, 2),
         .boundary = negative_power,
         .options = defaults,
         .offending = "linear power (W/m) is -1"},
        {.rod = constant_rod(2, 2),
         .boundary = zero_bulk,
         .options = defaults,
         .offending = "bulk temperature (K) is 0"},
        {.rod = constant_rod(2, 2),
         .boundary = nan_bulk,
         .options = defaults,
         .offending = "bulk temperature (K) is nan"},
        {.rod = constant_rod(2, 2),
         .boundary = zero_htc,
         .options = defaults,
         .offending = "wall heat transfer coefficient (W m^-2 K^-1) is 0"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = zero_tolerance,
         .offending = "temperature tolerance (K) is 0"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = no_iterations,
         .offending = "iteration cap is 0"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = doppler_out_of_range,
         .offending = "Doppler weight (-) is 1.5"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = wrong_start_size,
         .offending = "start temperatures hold 3 values"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = nan_cladding_start,
         .offending = "start temperature of cladding ring 1 (K) is nan"},
        {.rod = constant_rod(2, 2),
         .boundary = beavrs_boundary(),
         .options = zero_pellet_start,
         .offending = "start temperature of pellet ring 2 (K) is 0"},
        {.rod = gas_no_width,
         .boundary = beavrs_boundary(),
         .options = converged_options(),
         .offending = "gap width (m) is 0"},
        {.rod = gas_bad_sum,
         .boundary = beavrs_boundary(),
         .options = converged_options(),
         .offending = "gas mole fractions sum to 0.9"},
        {.rod = gas_nan_fraction,
         .boundary = beavrs_boundary(),
         .options = converged_options(),
         .offending = "gas mole fraction of species index 1 is nan"},
    }};
    for (const Case& c : cases) {
        expect_invalid(solve_fuel_rod(c.rod, c.boundary, c.options), c.offending);
    }
    expect_invalid(solve_fuel_rod(gas_zero_emissivity, beavrs_boundary(), converged_options()),
                   "clad emissivity (-) is 0");
}

TEST(FuelRodTest, FinkFuelAboveItsRangeIsClampedAndCounted) {
    FuelRodDescription rod = constant_rod(10, 2);
    rod.fuel_model = FuelConductivityModel::fink;
    rod.porosity = 0.06;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.linear_power_w_per_m = 1e5;
    const auto result = solve_fuel_rod(rod, boundary, converged_options());
    ASSERT_TRUE(result.has_value());
    std::size_t hot = 0;
    for (const double t : result->pellet_temperature_k) {
        hot += (t > uo2_max_temperature_k) ? 1U : 0U;
    }
    EXPECT_EQ(result->uo2_clamped_rings, hot);
    EXPECT_GT(hot, 0U);
    EXPECT_LT(hot, 10U);
    EXPECT_EQ(result->zircaloy_clamped_rings, 0U);
}

TEST(FuelRodTest, MatproCladdingBelowItsRangeIsClampedInEveryRing) {
    FuelRodDescription rod = constant_rod(5, 2);
    rod.clad_model = CladConductivityModel::matpro;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.bulk_temperature_k = 250.0;
    boundary.linear_power_w_per_m = 1000.0;
    const auto result = solve_fuel_rod(rod, boundary, converged_options());
    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(result->zircaloy_clamped_rings, 2U);
    EXPECT_EQ(result->uo2_clamped_rings, 0U);
}

// Partly clamped cladding: the rings below 300 K are counted, the rest are not.
TEST(FuelRodTest, PartlyClampedCladdingCountsOnlyTheRingsBelowItsRange) {
    FuelRodDescription rod = constant_rod(5, 3);
    rod.clad_model = CladConductivityModel::matpro;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.bulk_temperature_k = 270.0;
    const auto result = solve_fuel_rod(rod, boundary, converged_options());
    ASSERT_TRUE(result.has_value());
    std::size_t cold = 0;
    for (const double t : result->clad_temperature_k) {
        cold += (t < zircaloy_min_temperature_k) ? 1U : 0U;
    }
    EXPECT_EQ(result->zircaloy_clamped_rings, cold);
    EXPECT_GT(cold, 0U);
    EXPECT_LT(cold, 3U);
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

// Pure xenon: the lagged-h iteration of the earlier scheme cycled between two gaps; the amended
// gas-gap iteration converges, with the film heat of the gap balancing q′ at the root (plan
// §3 2.3).
TEST(FuelRodTest, PureXenonGapConvergesWithTheSteadyFilmBalance) {
    const FuelRodDescription rod = gas_rod(3, 2, GasMixture{0.0, 0.0, 0.0, 1.0, 0.0});
    const FuelRodSolution s = solve_ok(rod, converged_options());
    EXPECT_GT(s.gap_bisections, 0U);
    EXPECT_NEAR(s.gap_linear_heat_w_per_m, q_prime, 1e-9 * q_prime);
    const double film = (s.pellet_surface_temperature_k - s.clad_inner_temperature_k) *
                        s.gap_conductance_w_per_m2_k;
    const double film_expected = q_prime / (2.0 * std::numbers::pi * r_f);
    EXPECT_NEAR(film, film_expected, 1e-6 * film_expected);
}

// FR-P5: with h_w = 0.5 W/m²K the cladding is near 1.2e6 K, where adjacent doubles are farther
// apart than the 1e-10 K root width; the bisection must stop at adjacent doubles and return.
TEST(FuelRodTest, GasGapRootEndsWhereDoublesAreCoarserThanItsWidth) {
    const FuelRodDescription rod = gas_rod(3, 2, GasMixture{1.0, 0.0, 0.0, 0.0, 0.0});
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.wall_htc_w_per_m2_k = 0.5;
    const auto result = solve_fuel_rod(rod, boundary, converged_options());
    ASSERT_TRUE(result.has_value()) << result.error().message;
    EXPECT_GT(result->clad_inner_temperature_k, 1048576.0); // 2^20 K: spacing 2.3e-10 K
    EXPECT_GT(result->gap_bisections, 0U);
    EXPECT_LT(result->gap_bisections, 64U);
    EXPECT_NEAR(result->gap_linear_heat_w_per_m, q_prime, 1e-9 * q_prime);
}

// Argon with Fink and MATPRO properties, N_f = 10, 30 kW/m, from the default options.
TEST(FuelRodTest, FinkAndMatproWithArgonConvergeFromTheDefaultOptions) {
    FuelRodDescription rod = gas_rod(10, 2, GasMixture{0.0, 1.0, 0.0, 0.0, 0.0});
    rod.fuel_model = FuelConductivityModel::fink;
    rod.porosity = 0.06;
    rod.clad_model = CladConductivityModel::matpro;
    FuelRodBoundary boundary = beavrs_boundary();
    boundary.linear_power_w_per_m = 3.0e4;
    const auto result = solve_fuel_rod(rod, boundary);
    ASSERT_TRUE(result.has_value()) << result.error().message;
    EXPECT_NEAR(result->gap_linear_heat_w_per_m, 3.0e4, 1e-6 * 3.0e4);
    EXPECT_GT(result->gap_bisections, 0U);
}

} // namespace
} // namespace nts::th
