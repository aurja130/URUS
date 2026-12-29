// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/th/fuel_materials.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <vector>

// Radial heat conduction in one fuel rod, steady and in time (TM §14.1–§14.9; milestone 2 plan §3
// 2.3, milestone 3 plan §3 3.4): the
// equal-area mesh in s = r², the pellet, gap and cladding conductances per unit length, the wall
// to the coolant, the gas gap, the node-power split, and the solution's derived temperatures
// (TM §14.9, Eq. (14.10)). Units: m, W, K, W m⁻¹ K⁻¹, W m⁻² K⁻¹.

namespace nts::th {

enum class FuelConductivityModel : std::uint8_t { constant, fink, neacrp };
enum class CladConductivityModel : std::uint8_t { constant, matpro };
enum class GapModel : std::uint8_t { constant, gas };

// Defaults: η_c = 0.038 and ω_D = 0.42 (plan §3 2.3, TM Eq. (14.10)); ε_T = 1e-3 K and an
// iteration cap of 50 (plan §3 2.3, §2.1).
inline constexpr double default_direct_heating_fraction = 0.038;
inline constexpr double default_doppler_weight = 0.42;
inline constexpr double default_temperature_tolerance_k = 1e-3;
inline constexpr std::size_t default_max_iterations = 50;

// Gas-gap inputs, used when GapModel::gas. Emissivities default to ε_f = 0.8 and ε_c = 0.9 (plan
// §3 2.3, gas-gap model).
struct GasGap {
    GasMixture mole_fraction{};
    double gap_width_m = 0.0;
    double fuel_emissivity = 0.8;
    double clad_emissivity = 0.9;
};

// Geometry and material models of one rod. Only the fields of the selected models are read.
struct FuelRodDescription {
    double pellet_radius_m = 0.0;
    double clad_inner_radius_m = 0.0;
    double clad_outer_radius_m = 0.0;
    std::size_t pellet_rings = 0;
    std::size_t clad_rings = 0;
    FuelConductivityModel fuel_model = FuelConductivityModel::constant;
    double fuel_conductivity_w_per_m_k = 0.0; // constant model
    double porosity = 0.0;                    // Fink model, UO₂ heat capacity
    CladConductivityModel clad_model = CladConductivityModel::constant;
    double clad_conductivity_w_per_m_k = 0.0; // constant model
    GapModel gap_model = GapModel::constant;
    double gap_conductance_w_per_m2_k = 0.0; // constant model
    GasGap gas{};                            // gas model
};

// Equal-area mesh (TM §14.3). pellet_edge_s_m2 has N_f + 1 entries, s = r² at the edges, from 0
// to R_f²; pellet_node_s_m2 the mid-area node of ring i (N_f entries). clad_edge_radius_m has
// N_c + 1 entries from R_ci to R_co, clad_node_radius_m the N_c node radii.
struct RodMesh {
    std::vector<double> pellet_edge_s_m2;
    std::vector<double> pellet_node_s_m2;
    std::vector<double> clad_edge_radius_m;
    std::vector<double> clad_node_radius_m;
};

// Node power of the reactor, split into the rod's linear power and the direct (γ) heat (TM §14.2).
struct NodePower {
    double node_power_w = 0.0;
    double direct_heating_fraction = default_direct_heating_fraction;
    std::size_t fuel_rod_count = 0;
    double node_height_m = 0.0;
};

struct PowerSplit {
    double linear_power_w_per_m = 0.0; // q′ = (1 − η_c) P_T / (N_fr h_z)
    double direct_heat_w = 0.0;        // Q_γ = η_c P_T
};

// Boundary at the cladding outside: linear power of the rod, coolant bulk temperature, wall HTC.
struct FuelRodBoundary {
    double linear_power_w_per_m = 0.0;
    double bulk_temperature_k = 0.0;
    double wall_htc_w_per_m2_k = 0.0;
};

// Iteration controls. start_temperatures_k holds the N_f pellet then N_c cladding node
// temperatures; empty means all at the bulk temperature (plan §3 2.3).
struct FuelRodSolveOptions {
    double temperature_tolerance_k = default_temperature_tolerance_k;
    std::size_t max_iterations = default_max_iterations;
    double doppler_weight = default_doppler_weight;
    std::vector<double> start_temperatures_k;
};

// Node temperatures and the derived temperatures of TM §14.9. clamped counts are the rings whose
// correlation was evaluated at a bound; they come from the last property evaluation.
struct FuelRodSolution {
    std::vector<double> pellet_temperature_k;
    std::vector<double> clad_temperature_k;
    double centreline_temperature_k = 0.0;
    double pellet_surface_temperature_k = 0.0;
    double clad_inner_temperature_k = 0.0;
    double clad_outer_temperature_k = 0.0;
    double pellet_average_temperature_k = 0.0;
    double doppler_temperature_k = 0.0;
    double gap_linear_heat_w_per_m = 0.0;
    double wall_linear_heat_w_per_m = 0.0;
    double wall_heat_flux_w_per_m2 = 0.0;
    double gap_conductance_w_per_m2_k = 0.0;
    std::size_t gap_bisections = 0; // gas-gap root bisections of the last iterate (plan §3 2.3)
    std::size_t iterations = 0;
    double last_temperature_change_k = 0.0;
    std::size_t uo2_clamped_rings = 0;
    std::size_t zircaloy_clamped_rings = 0;
};

// Equal-area mesh of the rod; invalid_input for radii out of order or ring counts of zero.
[[nodiscard]] std::expected<RodMesh, FuelRodError> rod_mesh(const FuelRodDescription& rod);

// Linear power and direct heat of a node (TM §14.2). Invalid for negative power, η_c outside [0,
// 1), zero rods or non-positive height.
[[nodiscard]] std::expected<PowerSplit, FuelRodError> split_node_power(const NodePower& node);

// Gas-gap conductance h_gap = λ_mix(T_g)/δ + σ (T_fs² + T_ci²)(T_fs + T_ci)/(1/ε_f + 1/ε_c − 1)
// (TM §14.8), T_g = ½(T_fs + T_ci). Invalid for a gap width ≤ 0, emissivities outside (0, 1], or an
// invalid mole fraction.
[[nodiscard]] std::expected<double, FuelRodError>
gas_gap_conductance_w_per_m2_k(const GasGap& gas, double fuel_surface_temperature_k,
                               double clad_inner_temperature_k);

// Steady solution of the rod (TM §14.4–§14.9). Fails with invalid_input on any input outside the
// contract, and with not_converged when the iteration cap is reached before the largest node change
// falls below the tolerance.
[[nodiscard]] std::expected<FuelRodSolution, FuelRodError>
solve_fuel_rod(const FuelRodDescription& rod, const FuelRodBoundary& boundary,
               const FuelRodSolveOptions& options = {});

enum class FuelHeatCapacityModel : std::uint8_t { constant, matpro, neacrp };
enum class CladHeatCapacityModel : std::uint8_t { constant, kelly };

// Heat capacities ρ c_p of the rod's rings; the gap stores no heat (TM §14.3).
struct RodHeatCapacity {
    FuelHeatCapacityModel fuel_model = FuelHeatCapacityModel::constant;
    double fuel_j_per_m3_k = 0.0; // constant model
    CladHeatCapacityModel clad_model = CladHeatCapacityModel::constant;
    double clad_j_per_m3_k = 0.0; // constant model
};

// One time step (TM §14.5). theta in [0.5, 1]; 1 is fully implicit and does not read the coolant
// at the start.
struct FuelRodStep {
    double step_s = 0.0;
    double theta = 1.0;
    double start_bulk_temperature_k = 0.0;
    double start_wall_htc_w_per_m2_k = 0.0;
};

struct FuelRodStepSolution {
    FuelRodSolution end;
    // θ q′_w^n + (1 − θ) q′_w^{n−1}: the heat the coolant receives over the step (TM §18.3).
    double wall_linear_heat_w_per_m = 0.0;
    double stored_heat_change_j_per_m = 0.0;
    // Rings whose heat capacity was evaluated at a bound at the end of the step.
    std::size_t heat_capacity_clamped_rings = 0;
};

// The rod after one step (TM Eq. (14.11)) from the temperatures options.start_temperatures_k, which
// must be given. `boundary` holds the linear power as the mean over the step (TM Eq. (18.1)) and
// the coolant at its end. Fails as solve_fuel_rod does.
[[nodiscard]] std::expected<FuelRodStepSolution, FuelRodError>
advance_fuel_rod(const FuelRodDescription& rod, const RodHeatCapacity& heat_capacity,
                 const FuelRodStep& step, const FuelRodBoundary& boundary,
                 const FuelRodSolveOptions& options);

} // namespace nts::th
