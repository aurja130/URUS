// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The transient with stated node states (TM §11.1–§11.7): rod and boron schedules, theta method
// with exponential transform, analytic precursors, one fixed-source problem per step, and the
// coupling corrections of the nodal kernels updated when the cross sections have moved; with an
// adjoint flux, the reactivity and the point-kinetics parameters of every level (TM §9.2, §9.3).

#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/reactivity.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/poisons.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::kinetics {

// The knobs of the plant at a time level.
struct PlantKnobs {
    double heat_load_fraction = 1.0; // of the steady state's
    // Of the core flow of the operating state, which the running pumps then follow; nullopt: the
    // pumps hold their speeds and the core flow follows.
    std::optional<double> flow_fraction;
    double pressure_change_pa = 0.0; // against the operating state
    // Per pump of KnobSchedules::pumps.
    struct PumpKnob {
        std::size_t component = 0;
        double speed_fraction = 1.0; // of the running pumps' steady speed, while the motor runs
        bool tripped = false;
    };
    std::vector<PumpKnob> pumps;
    // Devices of the pressurizer worked by hand, as fractions of their capacity; the others follow
    // the pressure.
    std::optional<double> heaters = std::nullopt;
    std::optional<double> spray = std::nullopt;
    std::optional<double> relief_valves = std::nullopt;
    // Of a plant with charging; unset: the flow of the steady state, and water with its boron.
    std::optional<double> charging_flow_kg_per_s = std::nullopt;
    std::optional<double> charged_boron_ppm = std::nullopt;
    double auxiliary_spray_part = 0.0; // of the charging flow
    // At most one is set: a flow, or what the letdown holds. None: as much as comes in.
    struct Letdown {
        std::optional<double> flow_kg_per_s = std::nullopt;
        std::optional<double> pressure_pa = std::nullopt;
        std::optional<double> water_volume_m3 = std::nullopt; // of the pressurizer
    };
    Letdown letdown = {};
    // Per part of KnobSchedules::parts: its component and the value at that time.
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<std::pair<std::size_t, double>> parts = {};
    // With a secondary side: part of the steady state's demand and of the full steam flow.
    struct SteamDemand {
        double steady_share = 1.0;
        double fraction = 0.0;
    };
    SteamDemand steam_demand = {};
    std::optional<double> feedwater_temperature_k = std::nullopt; // unset: by the demand
    // The steam valves worked by hand at that time, and their openings.
    // NOLINTNEXTLINE(readability-redundant-member-init): g++ warns where it is left out
    std::vector<std::pair<std::size_t, double>> steam_valves = {};
};
// Those that `schedules` give at `time_s` >= 0.
[[nodiscard]] PlantKnobs plant_knobs_at(const KnobSchedules& schedules, double time_s);

// What comes into the plant from outside at a level, and the letdown (TM §17.7).
struct ChargingLevel {
    double flow_kg_per_s = 0.0;      // the charging flow, with what of it is sprayed
    double seal_flow_kg_per_s = 0.0; // into all pumps
    double letdown_kg_per_s = 0.0;
    double auxiliary_spray_kg_per_s = 0.0;
    double heat_loss_w = 0.0; // carried away by the letdown beyond what comes in
};

// Boron moving with the water at a level (output contract §5c), ppm but for the last two.
struct BoronLevel {
    double charged_ppm = 0.0;
    double core_inlet_ppm = 0.0;   // the mean over the flow
    double lowest_inlet_ppm = 0.0; // of the channels
    double highest_inlet_ppm = 0.0;
    double core_ppm = 0.0; // the means over the water
    double loop_ppm = 0.0;
    std::optional<double> pressurizer_ppm = std::nullopt;
    double mass_kg = 0.0; // of boron in core, loop and pressurizer
    double defect = 0.0;  // of the step (output contract §5c)
};

// The pressurizer at a level (output contract §5c); flows and powers are those of the step.
struct PressurizerLevel {
    double water_volume_m3 = 0.0;
    double water_mass_kg = 0.0;
    double steam_mass_kg = 0.0;
    double water_enthalpy_j_per_kg = 0.0;
    double steam_enthalpy_j_per_kg = 0.0;
    double heater_power_w = 0.0;
    double spray_flow_kg_per_s = 0.0;
    double relief_flow_kg_per_s = 0.0;
    double safety_flow_kg_per_s = 0.0;
    double volume_defect = 0.0; // the volumes of water and steam over that of the vessel, less 1
    struct ReliefTank {
        double temperature_k = 0.0;
        double pressure_pa = 0.0;
        bool broken = false; // its rupture disks
    };
    std::optional<ReliefTank> relief_tank = std::nullopt;
};

// The parts of a plant at a level that a plain primary loop does not have (output contract §5c).
struct PartsLevel {
    std::vector<double> connection_flow_kg_per_s; // per connection, of all parallel ones
    std::vector<double> temperature_k;            // per component, at the end of its flow
    std::vector<double> heat_connection_heat_w;   // per heat connection, into the water of `to`
    std::vector<double> valve_opening;            // per valve, in the order of the components
    double heater_power_w = 0.0;                  // into the water of all pipes
};

// The secondary sides at a level (output contract §5c); flows and heat are those of the step.
struct SteamLevel {
    struct Volume { // of one steam generator and its parallel ones
        double temperature_k = 0.0;
        double pressure_pa = 0.0;
        double water_volume_m3 = 0.0;
        double mass_kg = 0.0;
        double heat_w = 0.0;
        double steam_flow_kg_per_s = 0.0;
        double valve_flow_kg_per_s = 0.0;
        double feedwater_flow_kg_per_s = 0.0;
    };
    double demand_kg_per_s = 0.0;
    double demand_fraction = 0.0; // of the full steam flow
    double line_pressure_pa = 0.0;
    double feedwater_temperature_k = 0.0;
    std::vector<Volume> volumes;             // per steam generator of the plant
    std::vector<double> valve_flow_kg_per_s; // per steam valve
    double mass_defect = 0.0;
    double energy_defect = 0.0;
};

// The primary loop at a level of a transient with a plant (output contract §5c).
struct LoopLevel {
    double heat_load_w = 0.0;
    double pump_power_w = 0.0;
    double core_flow_kg_per_s = 0.0; // into the core
    double inlet_enthalpy_j_per_kg = 0.0;
    double outlet_enthalpy_j_per_kg = 0.0; // mean of what leaves the core
    double system_pressure_pa = 0.0;
    double secondary_temperature_k = 0.0;
    double surge_flow_kg_per_s = 0.0; // out of the loop
    // Contents of the loop outside the core, against the steady state.
    double loop_energy_j = 0.0;
    double loop_mass_kg = 0.0;
    double mass_defect = 0.0; // of the step (output contract §5c)
    double energy_defect = 0.0;
    std::vector<double> relative_pump_speed; // per pump of the plant
    std::vector<double> pump_flow_kg_per_s;  // the same
    double residual = 0.0;                   // the largest of the last solve of the step
    std::int64_t iterations = 0;             // Newton steps, of all solves of the step
    std::int64_t core_solves = 0;            // of the core's channels, the same
    // Of the channels, with sectors below the core.
    std::optional<double> lowest_inlet_enthalpy_j_per_kg = std::nullopt;
    std::optional<double> highest_inlet_enthalpy_j_per_kg = std::nullopt;
    // Stored in all walls, those beside the bypass included, against the steady state.
    std::optional<double> metal_energy_j = std::nullopt;
    std::optional<PressurizerLevel> pressurizer = std::nullopt; // for a plant that has one
    std::optional<ChargingLevel> charging = std::nullopt;       // the same
    std::optional<BoronLevel> boron = std::nullopt; // where the charged water has its own boron
    // Steam outside the core and the branch to a pressurizer: cells, and the largest part of the
    // mass with its component, unset without steam.
    std::int64_t steam_cells = 0;
    double steam_quality = 0.0;
    std::optional<std::string> steam_component = std::nullopt;
    std::optional<PartsLevel> parts = std::nullopt; // for a plant with such parts
    std::optional<SteamLevel> steam = std::nullopt; // for one with a secondary side
};

// The thermal side of a level of a transient with feedback (output contract §5c).
struct ThermalLevel {
    double thermal_power_w = 0.0;   // q_T of TM Eq. (12.1)
    double coolant_heat_w = 0.0;    // into the coolant, mean over the step
    double coolant_outflow_w = 0.0; // out of the core with the coolant, mean over the step
    // Stored energies against the steady state.
    double fuel_energy_j = 0.0;
    double coolant_energy_j = 0.0;
    double decay_energy_j = 0.0;
    double energy_defect = 0.0;         // of the step, over its fission energy at the steady power
    double doppler_temperature_k = 0.0; // the largest
    double fuel_centre_temperature_k = 0.0;       // the largest
    std::optional<LoopLevel> loop = std::nullopt; // with a plant
};

// What the plant asks of the core over a step, for powers of the shape at its start: with the
// fission power `end_power_w` at its end the core gives the loop what the steam generators take
// beyond the pumps, and the water keeps its mean temperature; every watt more heats it by
// `heating_k_per_w`.
struct PlantHeatBalance {
    double end_power_w = 0.0; // below 0 when other heat is already too much
    double heating_k_per_w = 0.0;
};

// The node states a step reaches, as a function of the node powers at its end (TM §18.3 step 5.1).
// Every proposal starts again from the committed state. `power_w` is the fission power of each node
// of the input at the end of the step; an error is the message of the sub-solve that failed.
class StepFeedback {
public:
    StepFeedback() = default;
    StepFeedback(const StepFeedback&) = delete;
    StepFeedback& operator=(const StepFeedback&) = delete;
    StepFeedback(StepFeedback&&) = delete;
    StepFeedback& operator=(StepFeedback&&) = delete;
    virtual ~StepFeedback() = default;

    // Begins a step, or begins it again: the knobs of the plant at its end.
    virtual void start_step(const PlantKnobs& knobs) = 0;
    // Of the step begun; nullopt without a plant, whose inlet is imposed.
    [[nodiscard]] virtual std::optional<PlantHeatBalance>
    plant_heat_balance(double step_s, double theta) const = 0;
    // One pass. The span holds until the next call.
    [[nodiscard]] virtual std::expected<std::span<const NodeState>, std::string>
    propose(std::span<const double> power_w, double step_s, double theta) = 0;
    // Advances the step with its final powers, so that its energy balances, and commits it. After
    // an error nothing is committed.
    [[nodiscard]] virtual std::expected<void, std::string> finish(std::span<const double> power_w,
                                                                  double step_s, double theta) = 0;
    // Drops the proposals of a step that is not accepted.
    virtual void reject() = 0;

    // Of the committed state.
    [[nodiscard]] virtual std::span<const NodeState> node_states() const = 0;
    [[nodiscard]] virtual ThermalLevel level() const = 0;
};

// The adjoint-weighted edits of one level (output contract §5c).
struct AdjointEdits {
    Reactivity reactivity;
    PointKineticsParameters point_kinetics;
    double amplitude = 0.0; // F(t_n) / F(0)
};

// The poison densities of a level, atoms cm^-3: volume means over the nodes with fission.
struct PoisonMeans {
    double iodine_per_cm3 = 0.0;
    double xenon_per_cm3 = 0.0;
    double promethium_per_cm3 = 0.0;
    double samarium_per_cm3 = 0.0;
};

// Entry n of the history (output contract §5c): entry 0 is the steady state, entry n the end of
// step n. Knob values are those before a jump at that time.
struct TransientLevel {
    double time_s = 0.0;
    double power_w = 0.0;  // Σ_m V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2)
    double step_s = 0.0;   // 0 at entry 0
    double theta = 0.0;    // θ of the step, 1 after a jump; 0 at entry 0
    double residual = 0.0; // δ_2 of TM Eq. (11.9), from the returned flux; 0 at entry 0
    std::int64_t linear_iterations = 0; // of the step, all passes
    std::int64_t nodal_updates = 0;     // the same (TM §11.7)
    std::int64_t clamped_nodes = 0;     // node-axis clamps at the node states of this level
    double axial_offset = 0.0;
    double boron_change_ppm = 0.0;
    std::vector<double> rod_bank_position; // steps, per rod bank; empty without banks
    std::int64_t coupled_passes = 0;       // of the step; 0 without feedback and moving poisons
    double pass_power_change = 0.0;        // the largest relative one of a node, last pass
    double pass_state_change = 0.0;        // of T_D, rho_m and moving N_Xe
    std::optional<ThermalLevel> thermal;   // with feedback
    std::optional<PoisonMeans> poisons;    // with moving poisons
    // Present in every entry or in none: with a converged adjoint of the steady state.
    std::optional<AdjointEdits> edits;
};

// The fields at a requested time, per node of the input (problem input contract §3).
struct TransientFields {
    double time_s = 0.0;
    std::vector<double> power_w;            // per node
    std::vector<double> flux;               // unknown_index layout, cm^-2 s^-1
    std::vector<NodeState> node_states;     // with feedback, else empty
    std::optional<PoisonDensities> poisons; // with moving poisons
};

struct Transient {
    std::vector<TransientLevel> history; // accepted levels, entry 0 included
    std::vector<TransientFields> fields; // the field times reached, in order
    bool converged = false;              // every step up to the end was accepted
    // The step that was not accepted and the time it would have ended at; 0 when converged.
    std::int64_t failed_step = 0;
    double failed_time_s = 0.0;
    std::string failure;                 // the message of the sub-solve that failed, else empty
    std::int64_t rejected_steps = 0;     // taken again in halves (TM §18.5)
    std::int64_t source_level_steps = 0; // held at the source level (TM §18.3)
    std::int64_t non_positive_flux_steps = 0; // accepted steps with a flux entry <= 0
    // Over the nodal updates of the accepted steps (output contract §6).
    std::int64_t skipped_face_updates = 0;
    double largest_coupling_correction_ratio = 0.0;
    // The largest relative change of a node's power by the last nodal update of an accepted step.
    double largest_nodal_power_change = 0.0;
};

// Receives every accepted level as it is recorded, entry 0 included, on the calling thread; it
// changes nothing of the transient.
using LevelObserver = std::function<void(const TransientLevel&)>;

// Of the steady state's power; a transient's core power does not fall below it (TM §18.3).
inline constexpr double source_level = 1.0e-12;

// The power of the upper half of the core less that of the lower over their sum (output contract
// §5c); `power_w` per node of the input. 0 without power.
[[nodiscard]] double axial_offset(const ReactorDescription& reactor,
                                  std::span<const double> power_w);

// Volume means over the nodes with fission. Precondition: one such node at least.
[[nodiscard]] PoisonMeans poison_means(const ReactorDescription& reactor,
                                       std::span<const NodeCrossSections> nodes,
                                       const PoisonDensities& densities);

// Advances the core from `steady` through the time levels of the problem's transient options.
// Every step: knobs at the level; the node states `node_states` with the boron change added; cross
// sections there with the delayed-fraction ratios (Problem::delayed_fraction_ratio) and the poison
// densities `poisons`, held fixed unless the options move them; TM Eq. (11.7) on the nodal mesh
// with the current D̂, solved by solve_inner from φ^{n-1} e^{αΔt} until δ_2 <=
// step_residual_tolerance (at once when it holds already). With a nodal kernel and removal cross
// sections that have changed by nodal_update_threshold since the last update, new D̂ by TM §11.6 and
// the system solved again until no node power changes by more than nodal_update_tolerance. Then R^n
// by (11.8) with the defect of the solve and the precursors by (11.4). A step after a jump takes θ
// = 1; it and the first step take α = 0 and the linear source. α = 0 also after a step whose size
// differs from the one before by more than transform_step_ratio_limit, and the linear source when
// it is longer by more. A step ends the transient, not converged, and nothing of it is kept: when
// its residual stays above the tolerance after step_iteration_limit iterations of one solve, when
// its node powers still change after nodal_update_limit updates, or when a flux entry is not
// finite. Bit-for-bit the same for every thread count. With `feedback` every step is iterated (TM
// §18.3 step 5): node states from the powers of the last pass, cross sections and the step from its
// start, until powers, T_D and ρ_m change by at most coupled_tolerance; then feedback->finish. A
// failed sub-solve or coupled_pass_limit passes: not accepted. Moving poisons take part in the
// passes, which they need also without feedback, with the rates of the last pass (TM §10.3). In the
// passes the core power follows the line of TM §18.3 and the shape Aitken's rule. A core power that
// falls below 1e-12 of the steady one is held there (TM §18.3, source level). With step_control a
// step that is not accepted, changes the core power by more than step_power_change_limit or meets
// the exponent limit is taken again in halves, from the same state, bit for bit as if the schedule
// had asked for the smaller step; after step_halving_limit halvings a step that converged is
// accepted whatever its size. Preconditions: problem.input.transient is set, feedback is given
// exactly with the setting; steady.convergence.converged, with coupling_corrections and
// kernel_history exactly with a nodal kernel; node_states holds one state per node, those the
// steady state was solved at; poisons is present exactly when the poison option is not none.
[[nodiscard]] Transient solve_transient(const Problem& problem, const SteadyState& steady,
                                        std::span<const NodeState> node_states,
                                        const std::optional<PoisonDensities>& poisons,
                                        const Parallelism& parallelism,
                                        StepFeedback* feedback = nullptr,
                                        const LevelObserver& observer = {});

} // namespace nts::kinetics
