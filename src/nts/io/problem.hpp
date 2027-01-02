// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The problem input (docs/contracts/problem_input.md, format version 3) and the problem it
// defines once bound to its nodal library. Section numbers below are the contract's.

#include "nts/common/diagnostic.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"
#include "nts/th/fuel_rod.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace nts {

// ----- Reactor description (§3, §4) --------------------------------------------------------

// The six bounding faces of the box, in the order of the library's discontinuity factors.
enum class Face : std::uint8_t { x_minus, x_plus, y_minus, y_plus, z_minus, z_plus };

enum class BoundaryKind : std::uint8_t { reflective, vacuum, zero_flux, albedo, library };

// α_b of TM Eq. (4.4) for each kind with a fixed albedo (TM §4.2).
inline constexpr double reflective_albedo = 0.0;
inline constexpr double vacuum_albedo = 0.5;
inline constexpr double zero_flux_albedo = 1.0e30;

// J_out = α_b φ_s per energy group (TM Eq. (4.4)). `albedo` holds α_b: the fixed value of the
// kind, or the input values for BoundaryKind::albedo. It is unused for BoundaryKind::library, whose
// α_b belongs to the node (NodeCrossSections::library_albedo).
struct BoundaryCondition {
    BoundaryKind kind = BoundaryKind::reflective;
    std::array<double, energy_group_count> albedo{};
};

// An assembly type of the thermal-hydraulic description (§6): the fuel rod and guide tube layout
// and the loss and conduction models of one kind of assembly. Lengths in m.
struct AssemblyType {
    std::size_t fuel_rod_count = 0;
    std::size_t guide_tube_count = 0;
    double guide_tube_outer_radius_m = 0.0;
    std::optional<double> rod_pitch_m; // set: heat transfer in slow flow as TM (16.1a)
    // Radii, models and their constants; porosity from fuel_density (TM §14.7). pellet_rings and
    // clad_rings are 0 here: the field exchange sets them from the coupling options.
    th::FuelRodDescription fuel_rod;
    std::vector<th::FormLoss> grid_losses;
    double inlet_loss_coefficient = 0.0;  // dimensionless
    double outlet_loss_coefficient = 0.0; // dimensionless
};

// Positions are row-major [z][y][x], x fastest; nodes are the positions whose map value is
// not -1, numbered in position order.
struct ReactorDescription {
    std::vector<double> width_x_cm;
    std::vector<double> width_y_cm;
    std::vector<double> width_z_cm;
    std::vector<std::int64_t> composition_map; // per position; -1 excluded
    std::vector<std::size_t> node_positions;   // per node: its position
    std::vector<std::int64_t> position_nodes;  // per position: its node, or -1 when excluded
    std::array<BoundaryCondition, face_count> bounding_faces{}; // in Face order
    BoundaryCondition exterior{}; // reflective when absent (allowed only without exclusions)
    // m of §3 (/geometry/nodes_per_assembly): each node is solved as m x m fine nodes in x and y.
    // The widths, map, nodes and everything but the neutronics stay per node.
    std::size_t nodes_per_assembly = 1;

    [[nodiscard]] std::size_t nx() const { return width_x_cm.size(); }
    [[nodiscard]] std::size_t ny() const { return width_y_cm.size(); }
    [[nodiscard]] std::size_t nz() const { return width_z_cm.size(); }
    [[nodiscard]] std::size_t position_count() const { return nx() * ny() * nz(); }
    [[nodiscard]] std::size_t node_count() const { return node_positions.size(); }
};

// The condition that `face` of node `node` takes (§4): that of the bounding face it lies on, or
// `reactor.exterior` toward an excluded position; nullptr at a face shared with another node.
[[nodiscard]] const BoundaryCondition* face_condition(const ReactorDescription& reactor,
                                                      std::size_t node, Face face);

// Whether a face of node `node` takes the condition of kind library, so that the node needs the
// albedo of its composition in the map.
[[nodiscard]] bool has_library_face(const ReactorDescription& reactor, std::size_t node);

// The thermal-hydraulic description (§6), SI units. `channel_map` is row-major [y][x] over the
// radial plane; each value is -1 (no channel) or an assembly type index. Layers are the z index
// of the axial grid; the heated layers run from first_heated_layer to last_heated_layer.
struct ThermalHydraulicDescription {
    std::vector<std::int64_t> channel_map;
    std::size_t first_heated_layer = 0;
    std::size_t last_heated_layer = 0;
    double bypass_fraction = 0.0;             // dimensionless, 0 <= f_b < 1
    double bypass_flow_area_m2 = 0.0;         // 0 when f_b = 0
    double bypass_wetted_perimeter_m = 0.0;   // 0 when f_b = 0
    std::vector<AssemblyType> assembly_types; // in index order
};

// ----- Rod banks (§6a) ---------------------------------------------------------------------

// A rod bank (§6a, TM §8.1). Elevations in cm from the z_minus bounding face; zone 0 is the tip,
// the lowest zone.
struct RodBank {
    std::string name;
    std::vector<std::array<std::size_t, 2>> assembly_positions; // (i, j), in input order
    double step_length_cm = 0.0;                                // Δz_step, > 0
    double tip_elevation_at_step_zero_cm = 0.0;                 // z_tip(0)
    double maximum_step = 0.0;                                  // > 0, fully withdrawn
    std::vector<double> zone_length_cm;                         // L_a, per zone
    // [zone][input composition]: the rodded input composition, or -1 (the zone leaves that
    // composition unchanged).
    std::vector<std::vector<std::int64_t>> rodded_composition;
    // α_{a,g} per zone, 0 < α <= 1; filled with 1 when the input omits it.
    std::vector<std::array<double, energy_group_count>> flux_weighting_factor;
    bool factor_given = false; // not the default of 1
};

// ----- Library binding (§5) ----------------------------------------------------------------

struct InputComposition {
    std::string library_set;
    std::string library_composition;
};

struct LibraryBinding {
    std::filesystem::path library_file; // resolved against the reactor document file's directory
    std::vector<InputComposition> compositions;
};

// ----- Operating state (§7) ----------------------------------------------------------------

// The state a node's cross sections are interpolated at (TM §7.1).
struct NodeState {
    double doppler_temperature_k = 0.0;
    double moderator_density_kg_m3 = 0.0;
    double moderator_temperature_k = 0.0;
    double boron_ppm = 0.0;
};

// The core conditions of a coupled solve (§7, feedback 1): the system and inlet state that the
// thermal-hydraulic solve starts from. SI units, boron in ppm.
struct CoreConditions {
    double system_pressure_pa = 0.0;
    double inlet_temperature_k = 0.0;
    double core_flow_kg_per_s = 0.0;
    double boron_ppm = 0.0;
};

struct OperatingState {
    double thermal_power_w = 0.0;
    std::vector<NodeState> node_states;            // per node; empty with feedback 1
    std::optional<CoreConditions> core_conditions; // set with feedback 1 only
    // The input densities (§7, TM §10.5), per node, atoms cm^-3; empty unless the poison option
    // is `input`.
    std::vector<double> xenon_density_per_cm3;
    std::vector<double> samarium_density_per_cm3;
    // The same, only with a transient that moves the poisons.
    std::vector<double> iodine_density_per_cm3;
    std::vector<double> promethium_density_per_cm3;
};

// ----- Control signals (§9) ----------------------------------------------------------------

// A knob over time (§9): linear between points, constant after the last; two points at one time are
// a jump. `time_s` starts at 0 and never decreases.
struct KnobTable {
    std::vector<double> time_s;
    std::vector<double> value;
};

// A pump of the plant that has a knob: the course of its speed, or the time its motor stops.
struct PumpSchedule {
    std::size_t component = 0; // of the loop network
    // Of the steady speed of the running pumps; the first is 1, or 0 for a pump at rest.
    std::optional<KnobTable> speed_fraction = std::nullopt;
    std::optional<double> trip_time_s = std::nullopt; // exactly one of the two
};

// A valve, a pipe with heat or a water source of the plant that has a knob: the opening of the
// valve, 0 to 1, whose first value is that of the steady state; of the others the fraction of their
// steady heat or flow, the first 1.
struct PartSchedule {
    std::size_t component = 0; // of the loop network
    KnobTable value;
};

// The steam demand over the full steam flow (§9): that of the steady state up to a time, then
// linear to the first point of the table, whose first time is not before; equal times are a jump.
struct SteamDemandSchedule {
    double hold_until_s = 0.0;
    KnobTable fraction;
};

// A steam valve worked by hand: it follows the pressure up to the first time of the table.
struct SteamValveSchedule {
    std::size_t valve = 0; // of SteamSideData::valves
    KnobTable opening;     // 0 to 1
};

// The knobs that change in a transient (§9); a knob without a table is constant.
struct KnobSchedules {
    // Per rod bank, in steps; empty when no bank has a schedule, else one entry per bank. The first
    // value is the bank's rod_bank_position.
    std::vector<std::optional<KnobTable>> rod_banks;
    std::optional<KnobTable> boron_change_ppm; // against the steady state; the first value is 0
    std::optional<KnobTable> power_fraction;   // of the steady state's; the first value is 1
    // With a plant only: of the steady state's, the first value 1; and a change, the first 0.
    std::optional<KnobTable> heat_load_fraction = std::nullopt;
    std::optional<KnobTable> flow_fraction = std::nullopt;      // imposes the core flow
    std::optional<KnobTable> pressure_change_pa = std::nullopt; // not with a pressurizer
    // Devices of the pressurizer worked by hand, as fractions of their capacity. The first value of
    // the last two is 0; the heaters' decides the heat loss of the steady state.
    std::optional<KnobTable> pressurizer_heaters = std::nullopt;
    std::optional<KnobTable> pressurizer_spray = std::nullopt;
    std::optional<KnobTable> pressurizer_relief_valves = std::nullopt;
    // With a plant that has charging: the charging flow, whose first value is that of the steady
    // state, and the boron of all water that comes in, which up to the first time is that of the
    // steady state. The latter not beside boron_change_ppm.
    std::optional<KnobTable> charging_flow_kg_per_s = std::nullopt;
    std::optional<KnobTable> charged_boron_ppm = std::nullopt;
    // The letdown, from the first time of a table on and until another begins: a flow, or the
    // pressure or the water volume of the pressurizer it holds. Before that as much as comes in.
    std::optional<KnobTable> letdown_flow_kg_per_s = std::nullopt;
    std::optional<KnobTable> letdown_pressure_pa = std::nullopt;
    std::optional<KnobTable> letdown_water_volume_m3 = std::nullopt;
    // Of the charging flow, into the pressurizer; none up to the first time.
    std::optional<KnobTable> auxiliary_spray_part = std::nullopt;
    // The others hold their speed; beside flow_fraction only pumps outside the core's circuit.
    std::vector<PumpSchedule> pumps;
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<PartSchedule> parts = {};
    // With a secondary side only, and then no heat load. The feedwater follows the demand up to the
    // first time of its table.
    std::optional<SteamDemandSchedule> steam_demand = std::nullopt;
    std::optional<KnobTable> feedwater_temperature_k = std::nullopt;
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<SteamValveSchedule> steam_valves = {};
};

struct ControlSignals {
    std::vector<double> rod_bank_position; // s_b in steps, one per rod bank; empty without banks
    // Pumps that stand still at the steady state, components of the loop network; never all.
    std::vector<std::size_t> pumps_at_rest;
    KnobSchedules schedules; // empty without a transient
};

// ----- Solver options (§8) -----------------------------------------------------------------

enum class KernelChoice : std::uint8_t { finite_difference, nem, anm, hybrid };

// TM §5.2: quadratic transverse leakage (Eqs. (5.4)-(5.6)), or flat (ρ1 = ρ2 = 0).
enum class TransverseLeakage : std::uint8_t { quadratic, flat };

// TM §4.4, §4.7: how the shifted eigenvalue k_s of Eq. (4.8) is set. `safeguarded`: Eq. (4.12),
// with k_hi from the bracket held, which after each nodal update is re-evaluated on the rebuilt
// matrix (unshifted only until a bracket exists); then max(k_hi, k_eff) + δk. `parcs`: k_eff + δk
// (PARCS §2.1).
enum class WielandtShiftRule : std::uint8_t { safeguarded, parcs };

// The initial power shape of a coupled solve (§8).
enum class InitialPowerShape : std::uint8_t { cosine, flat };

// Defaults: contract §8.
struct SolverOptions {
    KernelChoice kernel = KernelChoice::hybrid;
    double kernel_switch_threshold = 0.01; // TM Eq. (5.27)
    // TM §5.2, quadratic or flat leakage (see TransverseLeakage).
    TransverseLeakage transverse_leakage = TransverseLeakage::quadratic;
    double wielandt_shift = 0.04; // δk, TM Eqs. (4.8), (4.12)
    WielandtShiftRule wielandt_shift_rule = WielandtShiftRule::safeguarded; // TM §4.7
    double eigenvalue_tolerance = 5.0e-6;                                   // TM Eq. (4.10)
    double fission_source_l2_tolerance = 5.0e-5;                            // TM Eq. (4.10)
    double fission_source_linf_tolerance = 5.0e-4;                          // TM Eq. (4.10)
    double inner_reduction = 0.01;                                          // TM §4.5
    std::int64_t inner_iteration_limit = 5; // PARCS §10.1.7 (3 or 5 for irregular cases)
    std::int64_t outer_iteration_limit = 1000;
    std::int64_t nodal_update_period = 5;           // TM §6.1
    std::int64_t cusping_meshes = 80;               // TM §8.3, N_fine of every material
    double coupling_relaxation = 1.0;               // TM §6.2
    double neighbour_correction_tolerance = 1.0e-5; // TM §7.6
    // TM §7.6; on when the library holds its data for the map, unless the settings say otherwise.
    bool neighbour_correction = false;
    // TM §8.3; on where the input allows it, unless the settings say otherwise.
    bool cusping_correction = false;
    bool adjoint = false;
};

// The coupling options (§8): the feedback switch and the coupled solve's tolerances and
// model choices. Defaults are those of the contract.
struct CouplingOptions {
    bool feedback = false;                // feedback 1: the coupled solve (§7, §8)
    double field_tolerance = 5.0e-4;      // relative change of the coupled fields
    double fuel_rod_tolerance_k = 1.0e-3; // K, fuel rod solve
    double channel_tolerance = 1.0e-10;   // channel solve
    InitialPowerShape initial_power_shape = InitialPowerShape::cosine;
    double power_relaxation = 1.0; // 0 < ω <= 1
    th::InletFlowSplit inlet_flow_split = th::InletFlowSplit::equal_pressure_drop;
    double friction_coefficient = 0.184; // a of f = a Re^-b (TM §16.2), McAdams
    double friction_exponent = 0.2;
    double direct_heating_fraction = 0.038; // η_c
    double doppler_weight = 0.42;           // ω of TM Eq. (14.10)
    std::int64_t pellet_rings = 20;         // >= 1: radial pellet nodes (TM §14)
    std::int64_t clad_rings = 4;            // >= 1: radial clad nodes (TM §14)
};

// The critical boron options (§8, TM §6.3). Defaults are those of the contract.
struct CriticalBoronOptions {
    bool search = false;            // critical_boron_search 1: the boron is the unknown
    double target_eigenvalue = 1.0; // k_target, > 0
    double worth_estimate = 1.0e-4; // w, decrease of k_eff per ppm, > 0
    double step_limit_ppm = 500.0;  // ΔC_max, ppm, > 0 [OURS]
    double tolerance_ppm = 0.05;    // ε_B, ppm, > 0
};

// The delayed-neutron fractions of a transient (§8.1, TM §9.3).
enum class DelayedFractions : std::uint8_t { effective, physical };

// How a time step couples neutronics and coolant (§8.1, TM §18.3): the passes include the coolant,
// or it advances once after them.
enum class CouplingSequence : std::uint8_t { converged, parcs };

// The transient options (§8.1); times in s. Defaults are those of the contract.
struct TransientOptions {
    std::vector<double> step_end_time_s; // strictly increasing; the last ends the transient
    std::vector<double> step_size_s;     // per interval, the largest step in it
    std::vector<double> field_time_s;    // strictly increasing; empty when no fields are asked for
    // θ of TM Eq. (11.1), one for all steps or one per interval.
    std::vector<double> theta{0.5};
    bool exponential_transform = true;       // TM §11.2
    double transform_exponent_limit = 1.0;   // the largest |α Δt|
    double transform_step_ratio_limit = 2.0; // the largest step-size ratio with α ≠ 0
    double step_residual_tolerance = 1.0e-6; // ε_r2 of TM Eq. (11.9)
    std::int64_t step_iteration_limit = 500; // linear iterations of one solve
    double nodal_update_threshold = 1.0e-3;  // ε_Xsec of TM §11.7; 0 updates in every step
    double nodal_update_tolerance = 1.0e-5;  // of the node powers from one update to the next
    std::int64_t nodal_update_limit = 50;    // nodal updates of one step
    DelayedFractions delayed_fractions = DelayedFractions::effective;
    // With feedback 1 (TM §18.3).
    double coupled_tolerance = 1.0e-4;    // between two passes of a step
    std::int64_t coupled_pass_limit = 50; // passes of one step
    CouplingSequence coupling_sequence = CouplingSequence::converged;
    bool decay_heat = false; // the reader's default is on when the library has the data
    // Step control (TM §18.5).
    bool step_control = false;
    double step_power_change_limit = 0.1; // of the core power over a step
    std::int64_t step_halving_limit = 10; // 0 to 30
    std::int64_t step_easy_count = 3;     // steps before a doubling
    bool moving_poisons = false;          // `xenon_samarium` transient (TM §10.3), else frozen
    bool power_held = false; // `power_control` boron (TM §18.7); the reader's default is on with
                             // moving poisons
};

// The poison option (§8, TM §10.5): no xenon and samarium, equilibrium (TM Eq. (10.3)) at every
// nodal-update point, or the input densities of §7 held fixed.
enum class PoisonOption : std::uint8_t { none, equilibrium, input };

// ----- The problem -------------------------------------------------------------------------

// The input documents (§2), in the order of the problem input's root table.
enum class InputDocument : std::uint8_t {
    reactor,
    operating_state,
    control_signals,
    settings,
    plant
};
inline constexpr std::size_t input_document_count = 5;

struct ProblemInput {
    std::filesystem::path file; // the problem input
    // The file holding each document, in InputDocument order: `file` for a document in place,
    // its document file when linked, empty when an optional document is absent.
    std::array<std::filesystem::path, input_document_count> document_files;
    ReactorDescription reactor;
    // The thermal-hydraulic description (§6); set in the reactor document's file.
    std::optional<ThermalHydraulicDescription> thermal_hydraulics;
    LibraryBinding binding;           // library_file resolved against the reactor document's file
    std::vector<RodBank> rod_banks;   // the reactor document (§6a); empty without rods
    OperatingState operating_state;   // the operating state document (§7)
    ControlSignals control_signals;   // the control signals document (§9)
    SolverOptions solver_options;     // the settings document (§8)
    CouplingOptions coupling_options; // the settings document (§8)
    CriticalBoronOptions critical_boron;              // the settings document (§8)
    bool allow_table_clamps = false;                  // the settings document (§8)
    PoisonOption xenon_samarium = PoisonOption::none; // the settings document (§8)
    std::optional<TransientOptions> transient; // the settings document (§8.1); set for a transient
    std::optional<plant::LoopNetwork> loop_network; // the plant document (§9a); absent: no loop
};

// Input composition c is composition `composition` of library.composition_sets[set].
struct BoundComposition {
    std::size_t set = 0;
    std::size_t composition = 0;
};

struct Problem {
    ProblemInput input;
    NodalLibrary library;
    std::vector<BoundComposition> compositions; // per input composition
    // Per input composition, the factor of its β_k in a transient (§8.1): with `effective` the mean
    // over the valid library states of Σβ_eff / Σβ, else 1. Empty without a transient.
    std::vector<double> delayed_fraction_ratio;
};

// The boron search range [C_lo, C_hi] in ppm (§7, TM §6.3): C_lo the largest first point and
// C_hi the smallest last point of the boron axes of the composition sets that `compositions`
// bind; a set without a boron axis does not restrict it. Absent when no bound set has a boron
// axis. C_lo > C_hi is returned as is (an input error of §10 item 14).
[[nodiscard]] std::optional<std::array<double, 2>>
boron_search_range(const NodalLibrary& library, std::span<const BoundComposition> compositions);

// Reads the problem input and its library and checks every rule of contract §10; all
// failures are returned together.
[[nodiscard]] std::expected<Problem, Diagnostics> load_problem(const std::filesystem::path& file);

[[nodiscard]] std::string_view input_document_name(InputDocument document); // "reactor", ...

[[nodiscard]] std::string_view face_name(Face face);                    // "x_minus", ...
[[nodiscard]] std::string_view boundary_kind_name(BoundaryKind kind);   // "reflective", ...
[[nodiscard]] std::string_view kernel_choice_name(KernelChoice kernel); // "hybrid", ...
[[nodiscard]] std::string_view transverse_leakage_name(TransverseLeakage shape); // "quadratic", ...
[[nodiscard]] std::string_view
wielandt_shift_rule_name(WielandtShiftRule rule); // "safeguarded", ...
[[nodiscard]] std::string_view initial_power_shape_name(InitialPowerShape shape); // "cosine", ...
[[nodiscard]] std::string_view inlet_flow_split_name(th::InletFlowSplit split); // "equal_...", ...
[[nodiscard]] std::string_view poison_option_name(PoisonOption option);         // "none", ...
[[nodiscard]] std::string_view
delayed_fractions_name(DelayedFractions fractions); // "effective", ...
[[nodiscard]] std::string_view
coupling_sequence_name(CouplingSequence sequence); // "converged", ...

} // namespace nts
