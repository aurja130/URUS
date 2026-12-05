// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/closures.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/water_properties.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <expected>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

// BEAVRS assembly and the 2.2 reference operating point.
constexpr double beavrs_pitch_m = 0.2150364;
constexpr int beavrs_rod_count = 264;
constexpr double beavrs_rod_radius_m = 0.004572;
constexpr int beavrs_tube_count = 25;
constexpr double beavrs_tube_radius_m = 0.0060198;
constexpr double core_height_m = 3.6576;
constexpr double beavrs_flow_kg_per_s = 84.09;
constexpr double sine_heat_w = 17.0e6;
constexpr double inlet_temperature_k = 565.0;
constexpr double outlet_pressure_pa = 15.51e6;

AssemblyLattice beavrs_lattice() {
    return AssemblyLattice{.assembly_pitch_m = beavrs_pitch_m,
                           .fuel_rod_count = beavrs_rod_count,
                           .fuel_rod_outer_radius_m = beavrs_rod_radius_m,
                           .tube_count = beavrs_tube_count,
                           .tube_outer_radius_m = beavrs_tube_radius_m};
}

ChannelGeometry beavrs_geometry() {
    return channel_geometry(beavrs_lattice()).value();
}

double inlet_enthalpy_j_per_kg() {
    return water_state_pt(outlet_pressure_pa, inlet_temperature_k)
        .value()
        .properties.enthalpy_j_per_kg;
}

std::vector<double> uniform_heights(std::size_t cells, double total_m) {
    return std::vector<double>(cells, total_m / static_cast<double>(cells));
}

ChannelDescription beavrs_channel(std::vector<double> heights_m) {
    ChannelDescription description;
    description.geometry = beavrs_geometry();
    description.cell_heights_m = std::move(heights_m);
    description.inlet_loss_coefficient = 0.5;
    description.outlet_loss_coefficient = 1.0;
    description.friction.turbulent_coefficient = 0.204;
    return description;
}

ChannelBoundary beavrs_boundary(double mass_flow_kg_per_s) {
    return ChannelBoundary{.inlet_enthalpy_j_per_kg = inlet_enthalpy_j_per_kg(),
                           .outlet_pressure_pa = outlet_pressure_pa,
                           .mass_flow_kg_per_s = mass_flow_kg_per_s};
}

// q_k = (Q/2)[cos(π z_lo/H) − cos(π z_hi/H)]: the cell integrals of q(z) = (πQ/2H) sin(πz/H),
// whose total over the column is Q.
ChannelHeat sine_wall_heat(std::size_t cells, double total_w, double height_m) {
    ChannelHeat heat;
    const double dz_m = height_m / static_cast<double>(cells);
    for (std::size_t k = 0; k < cells; ++k) {
        const double z_lo_m = static_cast<double>(k) * dz_m;
        const double z_hi_m = static_cast<double>(k + 1) * dz_m;
        heat.wall_heat_w.push_back(0.5 * total_w *
                                   (std::cos(std::numbers::pi * z_lo_m / height_m) -
                                    std::cos(std::numbers::pi * z_hi_m / height_m)));
    }
    return heat;
}

// Cell mean of h(z) = h_in + (Q/2W)(1 − cos(π z/H)), the exact integral of the sine heat.
double exact_mean_enthalpy_j_per_kg(std::size_t k, std::size_t cells, double total_w,
                                    double mass_flow_kg_per_s, double inlet_j_per_kg,
                                    double height_m) {
    const double pi = std::numbers::pi;
    const double dz_m = height_m / static_cast<double>(cells);
    const double z_lo_m = static_cast<double>(k) * dz_m;
    const double z_hi_m = static_cast<double>(k + 1) * dz_m;
    const double mean_cosine_integral =
        (height_m / (pi * dz_m)) *
        (std::sin(pi * z_hi_m / height_m) - std::sin(pi * z_lo_m / height_m));
    return inlet_j_per_kg + ((total_w / (2.0 * mass_flow_kg_per_s)) * (1.0 - mean_cosine_integral));
}

ChannelSolution solve_ok(const ChannelDescription& description, const ChannelHeat& heat,
                         const ChannelBoundary& boundary, const ChannelOptions& options = {}) {
    return solve_channel(description, heat, boundary, options).value();
}

template <typename T>
void expect_error(const std::expected<T, ChannelError>& result, ChannelErrorKind kind) {
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().kind, kind);
}

void expect_relative(double actual, double expected, double relative_tolerance) {
    EXPECT_LE(std::abs(actual - expected), relative_tolerance * std::abs(expected))
        << "actual " << actual << ", expected " << expected;
}

// Plan §5 node moderator temperature: e_k = T_k − T(p_k, h̄_exact,k) with h̄_exact the exact cell
// mean of the sine enthalpy profile and p_k the solver's cell pressure; the norm is the
// cell-height-weighted root mean square sqrt(Σ Δz_k e_k² / H).
double cell_temperature_error(std::size_t cells) {
    const ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    const ChannelHeat heat = sine_wall_heat(cells, sine_heat_w, core_height_m);
    const ChannelBoundary boundary = beavrs_boundary(beavrs_flow_kg_per_s);
    ChannelOptions options;
    options.pressure_tolerance = 1e-12;
    const ChannelSolution solution = solve_ok(description, heat, boundary, options);
    double weighted_sq_k2_m = 0.0;
    for (std::size_t k = 0; k < cells; ++k) {
        const double exact_j_per_kg =
            exact_mean_enthalpy_j_per_kg(k, cells, sine_heat_w, beavrs_flow_kg_per_s,
                                         boundary.inlet_enthalpy_j_per_kg, core_height_m);
        const ChannelCell& cell = solution.cells[k];
        const double exact_k =
            water_state_ph(cell.pressure_pa, exact_j_per_kg).value().properties.temperature_k;
        const double error_k = cell.temperature_k - exact_k;
        weighted_sq_k2_m += description.cell_heights_m[k] * error_k * error_k;
    }
    return std::sqrt(weighted_sq_k2_m / core_height_m);
}

TEST(CoolantChannelGeometry, MatchesTmFormulas) {
    const auto geometry = channel_geometry(beavrs_lattice());
    ASSERT_TRUE(geometry.has_value());
    const double pi = std::numbers::pi;
    const auto rods = static_cast<double>(beavrs_rod_count);
    const auto tubes = static_cast<double>(beavrs_tube_count);
    const double area_m2 = (beavrs_pitch_m * beavrs_pitch_m) -
                           (pi * ((rods * beavrs_rod_radius_m * beavrs_rod_radius_m) +
                                  (tubes * beavrs_tube_radius_m * beavrs_tube_radius_m)));
    const double wetted_m =
        2.0 * pi * ((rods * beavrs_rod_radius_m) + (tubes * beavrs_tube_radius_m));
    const double heated_m = 2.0 * pi * rods * beavrs_rod_radius_m;
    expect_relative(geometry->flow_area_m2, area_m2, 1e-14);
    expect_relative(geometry->wetted_perimeter_m, wetted_m, 1e-14);
    expect_relative(geometry->heated_perimeter_m, heated_m, 1e-14);
    expect_relative(geometry->hydraulic_diameter_m(), 4.0 * area_m2 / wetted_m, 1e-14);
}

TEST(CoolantChannelGeometry, RejectsInvalidLattices) {
    AssemblyLattice zero_pitch = beavrs_lattice();
    zero_pitch.assembly_pitch_m = 0.0;
    expect_error(channel_geometry(zero_pitch), ChannelErrorKind::invalid_input);

    AssemblyLattice nan_pitch = beavrs_lattice();
    nan_pitch.assembly_pitch_m = std::numeric_limits<double>::quiet_NaN();
    expect_error(channel_geometry(nan_pitch), ChannelErrorKind::invalid_input);

    AssemblyLattice negative_radius = beavrs_lattice();
    negative_radius.fuel_rod_outer_radius_m = -0.001;
    expect_error(channel_geometry(negative_radius), ChannelErrorKind::invalid_input);

    AssemblyLattice negative_count = beavrs_lattice();
    negative_count.tube_count = -1;
    expect_error(channel_geometry(negative_count), ChannelErrorKind::invalid_input);

    // The rods and tubes fill more than the pitch square: A ≤ 0.
    AssemblyLattice crowded = beavrs_lattice();
    crowded.assembly_pitch_m = 0.01;
    expect_error(channel_geometry(crowded), ChannelErrorKind::invalid_input);
}

// Plan §5 channel energy balance and enthalpy rise, 1e-12 relative: (15.8) telescopes.
TEST(CoolantChannelEnergy, BalanceAndRiseFollowTm15_8) {
    const ChannelDescription description = beavrs_channel({0.5, 1.0, 1.5});
    ChannelHeat heat;
    heat.wall_heat_w = {1.0e5, 2.0e5, 3.0e5};
    heat.direct_heat_w = {0.0, 5.0e4, 0.0};
    const double mass_flow_kg_per_s = 20.0;
    const ChannelBoundary boundary = beavrs_boundary(mass_flow_kg_per_s);
    const ChannelSolution solution = solve_ok(description, heat, boundary);

    ASSERT_EQ(solution.edge_enthalpy_j_per_kg.size(), 4U);
    EXPECT_EQ(solution.edge_enthalpy_j_per_kg[0], boundary.inlet_enthalpy_j_per_kg);
    double total_w = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
        total_w += heat.wall_heat_w[k] + heat.direct_heat_w[k];
    }
    const double rise_j_per_kg =
        solution.edge_enthalpy_j_per_kg.back() - solution.edge_enthalpy_j_per_kg.front();
    expect_relative(mass_flow_kg_per_s * rise_j_per_kg, total_w, 1e-12);
    expect_relative(solution.edge_enthalpy_j_per_kg.back(),
                    boundary.inlet_enthalpy_j_per_kg + (total_w / mass_flow_kg_per_s), 1e-12);
}

// Plan §5 node moderator temperature, axial refinement: observed order 2 ± 0.1, 4 to 32 cells.
TEST(CoolantChannelEnergy, NodeTemperatureSecondOrderInAxialMesh) {
    const double error_4 = cell_temperature_error(4);
    const double error_8 = cell_temperature_error(8);
    const double error_16 = cell_temperature_error(16);
    const double error_32 = cell_temperature_error(32);
    EXPECT_GT(error_32, 0.0);
    EXPECT_NEAR(std::log2(error_4 / error_8), 2.0, 0.1);
    EXPECT_NEAR(std::log2(error_8 / error_16), 2.0, 0.1);
    EXPECT_NEAR(std::log2(error_16 / error_32), 2.0, 0.1);
}

TEST(CoolantChannelPressure, DropIsSumOfTermsAndLosses) {
    const ChannelDescription description = beavrs_channel(uniform_heights(8, core_height_m));
    const ChannelHeat heat = sine_wall_heat(8, sine_heat_w, core_height_m);
    const ChannelSolution solution = solve_ok(description, heat, beavrs_boundary(84.09));

    double terms_pa = solution.inlet_loss_pa + solution.outlet_loss_pa;
    for (const ChannelCell& cell : solution.cells) {
        terms_pa += cell.pressure_drop.total_pa;
    }
    expect_relative(solution.pressure_drop_pa, terms_pa, 1e-12);
    expect_relative(solution.edge_pressure_pa.back(), outlet_pressure_pa + solution.outlet_loss_pa,
                    1e-15);
}

TEST(CoolantChannelPressure, IsothermalColumnIsHydrostatic) {
    const std::size_t cells = 4;
    const ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    const ChannelSolution solution = solve_ok(description, ChannelHeat{}, beavrs_boundary(0.6));

    const double dz_m = core_height_m / static_cast<double>(cells);
    for (const ChannelCell& cell : solution.cells) {
        const double gravity_pa = cell.density_kg_per_m3 * standard_gravity_m_per_s2 * dz_m;
        expect_relative(cell.pressure_drop.gravity_pa, gravity_pa, 1e-12);
        EXPECT_LT(std::abs(cell.pressure_drop.acceleration_pa),
                  1e-3 * std::abs(cell.pressure_drop.gravity_pa));
        EXPECT_EQ(cell.pressure_drop.form_pa, 0.0);
    }
}

TEST(CoolantChannelGrids, FormLossGoesToCellContainingElevation) {
    // Edges at 0, 0.25, 0.5, 1.0: a grid at an interior edge belongs to the cell above it, a grid
    // at the top edge to the top cell.
    ChannelDescription description = beavrs_channel({0.25, 0.25, 0.5});
    description.grids = {FormLoss{.elevation_m = 0.25, .loss_coefficient = 1.5},
                         FormLoss{.elevation_m = 0.5, .loss_coefficient = 2.0},
                         FormLoss{.elevation_m = 1.0, .loss_coefficient = 0.7}};
    const ChannelSolution solution = solve_ok(description, ChannelHeat{}, beavrs_boundary(20.0));

    ASSERT_EQ(solution.cells.size(), 3U);
    EXPECT_EQ(solution.cells[0].form_loss_coefficient, 0.0);
    EXPECT_EQ(solution.cells[1].form_loss_coefficient, 1.5);
    EXPECT_NEAR(solution.cells[2].form_loss_coefficient, 2.7, 1e-12);
    for (const ChannelCell& cell : solution.cells) {
        const double specific_volume_m3_per_kg = 1.0 / cell.density_kg_per_m3;
        const double form_pa = cell.form_loss_coefficient * solution.mass_flux_kg_per_m2_s *
                               solution.mass_flux_kg_per_m2_s * specific_volume_m3_per_kg / 2.0;
        expect_relative(cell.pressure_drop.form_pa, form_pa, 1e-12);
    }
}

TEST(CoolantChannelGrids, GridOutsideColumnIsInvalid) {
    ChannelDescription below = beavrs_channel({0.25, 0.25, 0.5});
    below.grids = {FormLoss{.elevation_m = -0.0001, .loss_coefficient = 1.0}};
    expect_error(solve_channel(below, ChannelHeat{}, beavrs_boundary(20.0)),
                 ChannelErrorKind::invalid_input);

    ChannelDescription above = beavrs_channel({0.25, 0.25, 0.5});
    above.grids = {FormLoss{.elevation_m = 1.0001, .loss_coefficient = 1.0}};
    expect_error(solve_channel(above, ChannelHeat{}, beavrs_boundary(20.0)),
                 ChannelErrorKind::invalid_input);
}

// Two-phase cells (homogeneous equilibrium, TM §15): the mixture state, saturated-liquid
// transport, Re and friction on μ_f, friction and form terms on the mixture v̄ = 1/ρ̄
// (Φ²_lo/ρ_f = v̄), and the Thom count of every cell whose convective wall exceeds T_sat
// (15.51 MPa lies above the Thom range). Review finding F5.
TEST(CoolantChannelTwoPhase, EquilibriumCellsMatchSaturationMixture) {
    const std::size_t cells = 8;
    ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    const double dz_m = core_height_m / static_cast<double>(cells);
    for (std::size_t k = 0; k < cells; ++k) {
        description.grids.push_back(FormLoss{.elevation_m = (static_cast<double>(k) + 0.5) * dz_m,
                                             .loss_coefficient = 0.9065});
    }
    ChannelHeat heat;
    heat.wall_heat_w.assign(cells, 2.125e6);
    const ChannelSolution solution = solve_ok(description, heat, beavrs_boundary(20.0));
    const double mass_flux = solution.mass_flux_kg_per_m2_s;
    const double diameter_m = description.geometry.hydraulic_diameter_m();

    int flagged = 0;
    int thom_evaluated = 0;
    for (const ChannelCell& cell : solution.cells) {
        const SaturationState saturation = saturation_at(cell.pressure_pa).value();
        const double convective_wall_k =
            cell.temperature_k +
            (cell.wall_heat_flux_w_per_m2 / cell.wall.convective_coefficient_w_per_m2_k);
        if (convective_wall_k > saturation.temperature_k) {
            ++thom_evaluated;
        }
        if (!cell.two_phase) {
            continue;
        }
        ++flagged;
        const double h_f = saturation.liquid.enthalpy_j_per_kg;
        const double h_g = saturation.vapour.enthalpy_j_per_kg;
        const double rho_f = saturation.liquid.density_kg_per_m3;
        const double rho_g = saturation.vapour.density_kg_per_m3;
        const double quality = (cell.mean_enthalpy_j_per_kg - h_f) / (h_g - h_f);
        const double density = 1.0 / ((quality / rho_g) + ((1.0 - quality) / rho_f));
        expect_relative(cell.quality, quality, 1e-12);
        expect_relative(cell.temperature_k, saturation.temperature_k, 1e-12);
        expect_relative(cell.density_kg_per_m3, density, 1e-12);
        expect_relative(cell.void_fraction, quality / rho_g * density, 1e-12);

        const double liquid_viscosity_pa_s =
            transport_properties(
                WaterState{.phase = WaterPhase::liquid, .properties = saturation.liquid})
                .viscosity_pa_s;
        expect_relative(cell.viscosity_pa_s, liquid_viscosity_pa_s, 1e-12);
        const double reynolds = mass_flux * diameter_m / liquid_viscosity_pa_s;
        expect_relative(cell.reynolds, reynolds, 1e-12);
        const double friction = darcy_friction_factor(reynolds, description.friction).value;
        expect_relative(cell.friction_factor, friction, 1e-12);
        const double mixture_volume_m3_per_kg = 1.0 / density;
        expect_relative(cell.pressure_drop.friction_pa,
                        friction * dz_m / diameter_m * mass_flux * mass_flux *
                            mixture_volume_m3_per_kg / 2.0,
                        1e-12);
        expect_relative(cell.pressure_drop.form_pa,
                        0.9065 * mass_flux * mass_flux * mixture_volume_m3_per_kg / 2.0, 1e-12);
    }
    EXPECT_GE(solution.two_phase_cells, 3);
    EXPECT_EQ(solution.two_phase_cells, flagged);
    EXPECT_GT(solution.nucleate_boiling_cells, 0);
    EXPECT_GE(thom_evaluated, solution.two_phase_cells);
    EXPECT_EQ(solution.out_of_range.thom, thom_evaluated);
}

TEST(CoolantChannelTwoPhase, VapourEnthalpyIsDryout) {
    const std::size_t cells = 8;
    const ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    ChannelHeat heat;
    heat.wall_heat_w.assign(cells, 5.0e6);
    expect_error(solve_channel(description, heat, beavrs_boundary(10.0)), ChannelErrorKind::dryout);
}

TEST(CoolantChannelBoundary, NonPositiveFlowIsFlowReversal) {
    const ChannelDescription description = beavrs_channel(uniform_heights(4, core_height_m));
    expect_error(solve_channel(description, ChannelHeat{}, beavrs_boundary(0.0)),
                 ChannelErrorKind::flow_reversal);
    expect_error(solve_channel(description, ChannelHeat{}, beavrs_boundary(-5.0)),
                 ChannelErrorKind::flow_reversal);
}

// A geometry given directly (the bypass) is checked before D_h = 4A/P_w is formed (review F2):
// the default geometry and P_w = 0 return invalid_input instead of trapping on 0/0 or 1/0.
TEST(CoolantChannelBoundary, InvalidDirectGeometryIsInvalidInput) {
    ChannelDescription defaulted = beavrs_channel(uniform_heights(4, core_height_m));
    defaulted.geometry = ChannelGeometry{};
    expect_error(solve_channel(defaulted, ChannelHeat{}, beavrs_boundary(20.0)),
                 ChannelErrorKind::invalid_input);

    ChannelDescription no_perimeter = defaulted;
    no_perimeter.geometry.flow_area_m2 = 1e-4;
    expect_error(solve_channel(no_perimeter, ChannelHeat{}, beavrs_boundary(20.0)),
                 ChannelErrorKind::invalid_input);

    ChannelDescription infinite = defaulted;
    infinite.geometry.flow_area_m2 = std::numeric_limits<double>::infinity();
    infinite.geometry.wetted_perimeter_m = std::numeric_limits<double>::infinity();
    expect_error(solve_channel(infinite, ChannelHeat{}, beavrs_boundary(20.0)),
                 ChannelErrorKind::invalid_input);
}

// A wall heat whose q''/h_DB is below half an ulp of T_b is valid (review CC-1/F3).
TEST(CoolantChannelBoundary, TinyWallHeatSolves) {
    const ChannelDescription description = beavrs_channel(uniform_heights(4, core_height_m));
    ChannelHeat heat;
    heat.wall_heat_w.assign(4, 1e-10);
    const ChannelSolution solution = solve_ok(description, heat, beavrs_boundary(20.0));
    for (const ChannelCell& cell : solution.cells) {
        EXPECT_EQ(cell.wall.wall_temperature_k, cell.temperature_k);
        EXPECT_EQ(cell.wall.effective_coefficient_w_per_m2_k,
                  cell.wall.convective_coefficient_w_per_m2_k);
    }
}

TEST(CoolantChannelBoundary, NonFiniteInputsAreInvalid) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const ChannelDescription description = beavrs_channel(uniform_heights(4, core_height_m));
    const ChannelHeat heat = sine_wall_heat(4, sine_heat_w, core_height_m);

    ChannelBoundary nan_inlet = beavrs_boundary(beavrs_flow_kg_per_s);
    nan_inlet.inlet_enthalpy_j_per_kg = nan;
    expect_error(solve_channel(description, heat, nan_inlet), ChannelErrorKind::invalid_input);

    ChannelBoundary nan_outlet = beavrs_boundary(beavrs_flow_kg_per_s);
    nan_outlet.outlet_pressure_pa = nan;
    expect_error(solve_channel(description, heat, nan_outlet), ChannelErrorKind::invalid_input);

    expect_error(solve_channel(description, heat, beavrs_boundary(nan)),
                 ChannelErrorKind::invalid_input);

    ChannelHeat nan_heat = heat;
    nan_heat.wall_heat_w[0] = nan;
    expect_error(solve_channel(description, nan_heat, beavrs_boundary(beavrs_flow_kg_per_s)),
                 ChannelErrorKind::invalid_input);
}

TEST(CoolantChannelOptions, DegenerateOptionsAreInvalid) {
    const ChannelDescription description = beavrs_channel(uniform_heights(4, core_height_m));
    const ChannelHeat heat = sine_wall_heat(4, sine_heat_w, core_height_m);
    const ChannelBoundary boundary = beavrs_boundary(beavrs_flow_kg_per_s);

    ChannelOptions zero_tolerance;
    zero_tolerance.pressure_tolerance = 0.0;
    expect_error(solve_channel(description, heat, boundary, zero_tolerance),
                 ChannelErrorKind::invalid_input);

    ChannelOptions no_sweeps;
    no_sweeps.max_sweeps = 0;
    expect_error(solve_channel(description, heat, boundary, no_sweeps),
                 ChannelErrorKind::invalid_input);
}

TEST(CoolantChannelOptions, WallHeatWithoutHeatedPerimeterIsInvalid) {
    ChannelDescription description = beavrs_channel(uniform_heights(4, core_height_m));
    description.geometry.heated_perimeter_m = 0.0;
    const ChannelHeat heat = sine_wall_heat(4, sine_heat_w, core_height_m);
    expect_error(solve_channel(description, heat, beavrs_boundary(beavrs_flow_kg_per_s)),
                 ChannelErrorKind::invalid_input);
}

TEST(CoolantChannelOptions, OneSweepIsNotConverged) {
    const ChannelDescription description = beavrs_channel(uniform_heights(8, core_height_m));
    const ChannelHeat heat = sine_wall_heat(8, sine_heat_w, core_height_m);
    ChannelOptions one_sweep;
    one_sweep.max_sweeps = 1;
    expect_error(solve_channel(description, heat, beavrs_boundary(beavrs_flow_kg_per_s), one_sweep),
                 ChannelErrorKind::not_converged);
}

TEST(CoolantChannelConvergence, PressureSweepsConvergeQuickly) {
    const ChannelDescription description = beavrs_channel(uniform_heights(8, core_height_m));
    const ChannelHeat heat = sine_wall_heat(8, sine_heat_w, core_height_m);
    const ChannelOptions options;
    const ChannelSolution solution =
        solve_ok(description, heat, beavrs_boundary(beavrs_flow_kg_per_s), options);
    EXPECT_LE(solution.sweeps, 10);
    EXPECT_LE(solution.last_pressure_change_pa,
              options.pressure_tolerance * std::abs(solution.pressure_drop_pa));
}

TEST(CoolantChannelFriction, LaminarIsothermalColumnFlagsFriction) {
    // G ≈ 23 kg m⁻² s⁻¹ gives Re ≈ 3×10³: below the turbulent range, the turbulent term larger.
    const std::size_t cells = 4;
    const ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    const ChannelSolution solution = solve_ok(description, ChannelHeat{}, beavrs_boundary(0.6));
    EXPECT_EQ(solution.out_of_range.friction, static_cast<int>(cells));
    EXPECT_EQ(solution.out_of_range.dittus_boelter, 0);
}

TEST(CoolantChannelFriction, TurbulentHeatedColumnFlagsFrictionNotDittusBoelter) {
    // Re ≈ 4×10⁵ in every cell: above the turbulent range, while Dittus–Boelter (Re > 2100)
    // is in range.
    const std::size_t cells = 8;
    const ChannelDescription description = beavrs_channel(uniform_heights(cells, core_height_m));
    const ChannelHeat heat = sine_wall_heat(cells, sine_heat_w, core_height_m);
    const ChannelSolution solution =
        solve_ok(description, heat, beavrs_boundary(beavrs_flow_kg_per_s));
    EXPECT_EQ(solution.out_of_range.friction, static_cast<int>(cells));
    EXPECT_EQ(solution.out_of_range.dittus_boelter, 0);
}

} // namespace
} // namespace nts::th
