// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/th/closures.hpp"
#include "nts/th/metal_wall.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <vector>

// The steady coolant channel (TM §15.1–§15.4, §15.6; milestone 2 plan §3 2.2): one channel per
// assembly on an axial mesh of cells k = 0 … K−1 (bottom to top) with edges k − 1/2 and
// k + 1/2, numbered 0 … K. Single phase, with the homogeneous equilibrium model for a cell
// whose bulk enthalpy reaches saturation (TM §15.3, C₀ = 1, V_gj = 0). Units: Pa, J kg⁻¹,
// kg s⁻¹, kg m⁻² s⁻¹, m, m², W, W m⁻², K, kg m⁻³.

namespace nts::th {

inline constexpr double standard_gravity_m_per_s2 = 9.80665;

enum class ChannelErrorKind : std::uint8_t {
    invalid_input,
    water_state,   // a state refused by the water properties, other than two-phase
    dryout,        // a cell at or beyond saturated vapour, outside TM §15.10
    flow_reversal, // a channel flow ≤ 0, outside TM §15.10
    not_converged, // a sweep or iteration cap reached, or a falling pressure-drop curve
};

// Why a solve stopped; the message names the channel quantity, the cell and the state.
struct ChannelError {
    ChannelErrorKind kind = ChannelErrorKind::invalid_input;
    std::string message;
};

struct ChannelGeometry {
    double flow_area_m2 = 0.0;
    double wetted_perimeter_m = 0.0;
    double heated_perimeter_m = 0.0;

    // D_h = 4A/P_w (TM §16.3).
    [[nodiscard]] double hydraulic_diameter_m() const;
};

// The square lattice of one assembly: fuel rods (heated) and guide or instrument tubes
// (unheated), all of them wetted.
struct AssemblyLattice {
    double assembly_pitch_m = 0.0;
    int fuel_rod_count = 0;
    double fuel_rod_outer_radius_m = 0.0;
    int tube_count = 0;
    double tube_outer_radius_m = 0.0;
};

// A = pitch² − π(N_fr r_fr² + N_t r_t²), P_w = 2π(N_fr r_fr + N_t r_t), P_h = 2π N_fr r_fr.
// Non-finite, negative or zero pitch, negative counts or radii, or A ≤ 0: invalid_input.
[[nodiscard]] std::expected<ChannelGeometry, ChannelError>
channel_geometry(const AssemblyLattice& lattice);

// A local loss (spacer grid) at an elevation, with its loss coefficient referred to the
// channel flow area.
struct FormLoss {
    double elevation_m = 0.0;
    double loss_coefficient = 0.0;
};

struct ChannelDescription {
    ChannelGeometry geometry;
    std::vector<double> cell_heights_m; // bottom to top, each > 0
    double bottom_elevation_m = 0.0;
    // Each grid goes to the cell with z_{k−1/2} ≤ z_s < z_{k+1/2}; z_s at the top edge goes to
    // the top cell [OURS]; a grid outside [bottom, top] is invalid_input.
    std::vector<FormLoss> grids;
    double inlet_loss_coefficient = 0.0;  // lower plenum to the first edge
    double outlet_loss_coefficient = 0.0; // last edge to the upper plenum
    FrictionLaw friction;
    // Of the rods, within the range of rod_bundle_coefficient; unset: Dittus–Boelter at any flow.
    std::optional<double> rod_pitch_to_diameter = std::nullopt;
};

// Heat per cell in W, each ≥ 0; an empty vector means zero. Wall heat passes through the heated
// perimeter (P_h > 0 needed when any is nonzero); direct heat is deposited in the coolant.
struct ChannelHeat {
    std::vector<double> wall_heat_w;
    std::vector<double> direct_heat_w;
    // Per cell, the metal that touches its water (TM §17.2), over a time step only: its heat
    // follows the cell's temperature at the end of the step and goes to the coolant directly.
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<WallExchange> metal = {};
};

struct ChannelBoundary {
    double inlet_enthalpy_j_per_kg = 0.0;
    double outlet_pressure_pa = 0.0; // upper plenum
    double mass_flow_kg_per_s = 0.0; // > 0, else flow_reversal
};

struct ChannelOptions {
    // The sweep stops when the largest change of the K + 2 pressures (K + 1 edges and the lower
    // plenum) is at most pressure_tolerance · |p_in − p_out| (ε_p of plan §2.1).
    double pressure_tolerance = 1e-10;
    int max_sweeps = 50;
};

// The four terms of TM Eq. (15.9) for one cell, p_{k−1/2} − p_{k+1/2} = total.
struct PressureDropTerms {
    double acceleration_pa = 0.0;
    double gravity_pa = 0.0;
    double friction_pa = 0.0;
    double form_pa = 0.0;
    double total_pa = 0.0;
};

struct ChannelCell {
    double pressure_pa = 0.0;            // ½(p_{k−1/2} + p_{k+1/2})
    double mean_enthalpy_j_per_kg = 0.0; // ½(h_{k−1/2} + h_{k+1/2}), TM Eq. (15.13)
    double temperature_k = 0.0;          // T_sat in a two-phase cell
    double density_kg_per_m3 = 0.0;      // homogeneous mixture density in a two-phase cell
    double quality = 0.0;                // equilibrium quality, 0 in a liquid cell
    double void_fraction = 0.0;          // homogeneous, 0 in a liquid cell
    bool two_phase = false;
    double viscosity_pa_s = 0.0;                 // of the liquid (saturated liquid if two-phase)
    double thermal_conductivity_w_per_m_k = 0.0; // same
    double prandtl = 0.0;                        // same
    double reynolds = 0.0;                       // G D_h / μ
    double friction_factor = 0.0;
    double form_loss_coefficient = 0.0;   // Σ K_s of the grids in this cell
    double wall_heat_flux_w_per_m2 = 0.0; // Q_wall / (P_h Δz)
    WallTemperature wall;
    PressureDropTerms pressure_drop;
};

// Cells whose returned state evaluated a correlation outside its range.
struct OutOfRangeCounts {
    int friction = 0;
    int dittus_boelter = 0;
    int rod_bundle = 0;
    int thom = 0;
};

struct ChannelSolution {
    std::vector<double> edge_enthalpy_j_per_kg; // K + 1, TM Eq. (15.8)
    std::vector<double> edge_pressure_pa;       // K + 1
    std::vector<ChannelCell> cells;             // K
    double inlet_pressure_pa = 0.0;             // lower plenum
    double inlet_loss_pa = 0.0;                 // K_in G² v⁺_{1/2} / 2
    double outlet_loss_pa = 0.0;                // K_out G² v⁺_{K+1/2} / 2
    double pressure_drop_pa = 0.0;              // inlet_pressure − outlet pressure
    double mass_flux_kg_per_m2_s = 0.0;         // G = W / A
    int sweeps = 0;
    double last_pressure_change_pa = 0.0;
    OutOfRangeCounts out_of_range;
    int two_phase_cells = 0;
    int nucleate_boiling_cells = 0;
};

// The steady solve of plan §3 2.2: (15.8) upward, then pressure sweeps of (15.9) downward with
// every state at the previous sweep's pressures (the first sweep at the outlet pressure), until
// the pressures stop changing.
[[nodiscard]] std::expected<ChannelSolution, ChannelError>
solve_channel(const ChannelDescription& description, const ChannelHeat& heat,
              const ChannelBoundary& boundary, const ChannelOptions& options = {});

// One channel at one time (TM §15.5): what the next step starts from.
struct ChannelTimeState {
    std::vector<double> cell_enthalpy_j_per_kg;  // K, the mean of each cell
    std::vector<double> cell_density_kg_per_m3;  // K
    std::vector<double> edge_mass_flow_kg_per_s; // K + 1
    // K + 1: the profile of the steady state, moved with the outlet pressure alone (TM §15.5).
    std::vector<double> edge_pressure_pa;
    double outlet_pressure_pa = 0.0;
};

// The steady state as the start of a transient, whose equations keep it (TM Eq. (15.11a)).
[[nodiscard]] ChannelTimeState channel_time_state(const ChannelSolution& steady,
                                                  const ChannelBoundary& boundary);

struct ChannelStepSolution {
    // At the end of the step: `edge_enthalpy_j_per_kg` holds h_in and what leaves each cell,
    // `edge_pressure_pa` the pressures of the properties, `mass_flux_kg_per_m2_s` that of the
    // inlet, and `pressure_drop_pa` TM Eq. (15.12) with both plenum losses and the inertia. No
    // sweep is made; `inlet_pressure_pa` is the outlet's plus that drop.
    ChannelSolution solution;
    ChannelTimeState end;
    double inertia_pa = 0.0; // Σ Δz_k (G_k^n − G_k^{n−1})/Δt, part of the drop
};

// One time step of the channel (TM Eqs. (15.10)–(15.12)): every cell's enthalpy by (15.11b), from
// the inlet upward. `heat` is the heat of the step, W, and may be negative at the wall; `boundary`
// is that of the end of the step. A flow that is not positive at some edge is flow_reversal.
[[nodiscard]] std::expected<ChannelStepSolution, ChannelError>
advance_channel(const ChannelDescription& description, const ChannelTimeState& start,
                const ChannelHeat& heat, const ChannelBoundary& boundary, double step_s);

// The coolant state at (p, h) as the channel cells take it (TM §15.3, (15.13)): liquid by
// IAPWS-IF97, or the homogeneous two-phase mixture 1/ρ = x/ρ_g + (1 − x)/ρ_f at T_sat; a
// state at or above h_g (dryout) or refused by the water properties is an error.
struct CoolantState {
    double temperature_k = 0.0;
    double density_kg_per_m3 = 0.0;
    double quality = 0.0;
    bool two_phase = false;
};
[[nodiscard]] std::expected<CoolantState, ChannelError> coolant_state(double pressure_pa,
                                                                      double enthalpy_j_per_kg);

} // namespace nts::th
