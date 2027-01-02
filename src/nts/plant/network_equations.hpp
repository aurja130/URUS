// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The balances of a loop network and Newton's method on them (TM §17.8), at steady state and over
// a time step: the common part of steady_loop.hpp and loop_step.hpp. SI units.

#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/metal_wall.hpp"

#include <Eigen/SparseCore>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {

inline constexpr double loop_gravity_m_per_s2 = 9.80665;

// Water at the system pressure, as the loop takes it: liquid, or beyond saturation water and steam
// in equilibrium that move together (TM §17.3), whose temperature does not change with the
// enthalpy.
struct LoopWater {
    double temperature_k = 0.0;
    double density_kg_per_m3 = 0.0;
    double temperature_by_enthalpy = 0.0; // 1 / c_p; 0 with steam
    double density_by_enthalpy = 0.0;
    double quality = 0.0; // the steam's part of the mass
};
// The error is that of a state outside the water properties, or of steam without water.
[[nodiscard]] std::expected<LoopWater, std::string> loop_water(double pressure_pa,
                                                               double enthalpy_j_per_kg);

// What the secondary temperature says while no heat is taken out: above all water of the loop.
inline constexpr double no_heat_secondary_k = 623.15; // the output contract, §5c

// The state of a network: a value per cell or junction of its mesh.
struct LoopUnknowns {
    std::vector<double> enthalpy_j_per_kg;
    std::vector<double> pressure_pa;
    std::vector<double> flow_kg_per_s;
    std::vector<double> relative_speed; // per pump of the mesh
    // Of all steam generators; with a secondary side that of the common line, and each has its own.
    double secondary_temperature_k = 0.0;
    std::vector<double> shell_temperature_k; // per shell of the mesh; set by evaluate()
    // Steady state, of the valves that hold the temperature (TM §17.12): their one opening.
    double holding_opening = 0.0;
    // With a mixing plane: what entered each stream of the core in its last solve. No unknown; the
    // shares below the core are those of these flows.
    std::vector<double> core_stream_flow_kg_per_s;
};

// What enters the core. Its streams are the channels, then the bypass if there is one.
struct CoreInlet {
    double system_pressure_pa = 0.0;
    double flow_kg_per_s = 0.0;
    double enthalpy_j_per_kg = 0.0;                   // the mean
    std::span<const double> stream_enthalpy_j_per_kg; // empty when all are alike
};

// What the core answers to it (TM (17.11)).
struct CoreAnswer {
    double outlet_flow_kg_per_s = 0.0;
    double outlet_enthalpy_j_per_kg = 0.0; // the mean
    double pressure_drop_pa = 0.0;         // from the lower to the upper plenum, weight included
    // Per stream; needed with a mixing plane.
    struct Streams {
        std::vector<double> inlet_flow_kg_per_s;
        std::vector<double> outlet_flow_kg_per_s;
        std::vector<double> outlet_enthalpy_j_per_kg;
    };
    Streams streams = {};
};
using CoreFunction = std::function<std::expected<CoreAnswer, std::string>(const CoreInlet& inlet)>;

// The derivatives of the core's answers by the flow and by the enthalpy that enter it, the latter
// changed alike in all streams. Of the streams only the outlet enthalpies are set.
struct CoreDerivatives {
    CoreAnswer by_flow;
    CoreAnswer by_enthalpy;
};

// Where a time step starts from.
struct LoopStepStart {
    const std::vector<double>* enthalpy_j_per_kg = nullptr;
    const std::vector<double>* density_kg_per_m3 = nullptr;
    const std::vector<double>* flow_kg_per_s = nullptr;
    double step_s = 0.0;
};

// What decides the speed of a pump.
enum class PumpDrive : std::uint8_t {
    core_flow, // all these pumps turn at the one relative speed at which the core gets its flow
    imposed,
    coasting, // no motor: the balance of the rotor over a time step, TM (17.6a)
};
struct PumpCondition {
    PumpDrive drive = PumpDrive::core_flow;
    double relative_speed = 0.0; // the imposed one, or the one at the start of the step; >= 0
};

// Water taken out of the last cells of the spray legs over a time step: from each this much, times
// its flow over the reference, 0 to 1.
struct SprayDraw {
    double leg_kg_per_s = 0.0;
    std::vector<double> reference_flow_kg_per_s; // > 0, per spray leg of the mesh
    // The part of its flow over the reference that counts.
    [[nodiscard]] double share(std::size_t leg, double flow_kg_per_s) const {
        return std::clamp(flow_kg_per_s / reference_flow_kg_per_s[leg], 0.0, 1.0);
    }
};

// What the operator does with the water of the charging over a time step (TM §17.7).
struct ChargingKnobs {
    std::optional<double> flow_kg_per_s = std::nullopt;    // >= 0; unset: that of the network
    double sprayed_part = 0.0;                             // of it, into the pressurizer
    std::optional<double> letdown_kg_per_s = std::nullopt; // >= 0; unset: what enters the loop
};

// Water that enters cells from outside, and the letdown, which leaves its cell with what it has.
struct ChargedWater {
    struct Entry {
        std::size_t cell = 0;
        double flow_kg_per_s = 0.0;
        double enthalpy_j_per_kg = 0.0;
    };
    std::vector<Entry> enters;
    double entering_kg_per_s = 0.0; // Σ of the flows that enter cells
    double letdown_kg_per_s = 0.0;
    double sprayed_kg_per_s = 0.0; // of the charging flow, into the pressurizer and into no cell
    double spray_enthalpy_j_per_kg = 0.0;
};
// Empty for a network without charging.
[[nodiscard]] ChargedWater charged_water(const LoopNetwork& network, const LoopMesh& mesh,
                                         const ChargingKnobs& knobs = {});

// The given state of a circuit, and what its residuals are measured by.
struct CircuitConditions {
    double pressure_pa = 0.0;
    double start_pressure_pa = 0.0;         // time step: that at its start
    double insurge_enthalpy_j_per_kg = 0.0; // time step: of water that comes in at the boundary
    double flow_scale_kg_per_s = 0.0;       // of mass; > 0, as the next two
    double heat_scale_w = 0.0;
    double pressure_scale_pa = 0.0;
};

// What the steady equations of a plant with a core find in return for the imposed enthalpy at the
// core's inlet.
enum class SteadyUnknown : std::uint8_t {
    secondary_temperature,
    valve_opening,  // of the valves that hold the temperature; the steam generators take no heat
    inlet_enthalpy, // that enthalpy itself, then not imposed; no heat to the steam generators
                    // either
};

// What the equations hold fixed. The flow into the core is imposed when a pump is driven for it,
// and is then the flow scale of its circuit; so is, at steady state, the enthalpy that enters the
// core, and over a time step the heat load.
struct LoopConditions {
    std::vector<CircuitConditions> circuits;   // per circuit of the mesh
    std::vector<PumpCondition> pumps;          // per pump of the mesh
    double core_inlet_enthalpy_j_per_kg = 0.0; // steady state
    double heat_load_w = 0.0;                  // time step
    std::optional<LoopStepStart> start;        // set over a time step
    SteadyUnknown unknown = SteadyUnknown::secondary_temperature;
    // Where no coolant pump drives the steady state (TM §17.12): cells trade as much water both
    // ways while nothing flows between them, less of it the more flows, and a flow smaller than
    // this loses pressure in proportion to it.
    double still_exchange_kg_per_s = 0.0;
    std::span<const PlaneVector> core_streams; // where they are; needed with a mixing plane
    std::vector<th::WallExchange> metal;       // per cell over the step; empty without walls
    SprayDraw spray = {};                      // time step with a pressurizer
    ChargedWater charged = {};
    // NOLINTBEGIN(readability-redundant-member-init): g++ warns where it is left out
    std::vector<double> valve_opening = {};        // per valve of the mesh
    std::vector<double> source_flow_kg_per_s = {}; // per water source of the mesh
    std::vector<double> cell_heat_w = {};          // per cell, of heaters; empty without
    // Per heat link over the step, where it has a wall; empty without such links.
    std::vector<th::DividingExchange> dividing = {};
    // Over a time step with a secondary side, in the place of the heat load.
    std::optional<SteamStep> steam = std::nullopt;
    // NOLINTEND(readability-redundant-member-init)
};

// The parts whose state may change with time (TM §17.10). Empty: that of the steady state.
struct PartKnobs {
    std::vector<double> valve_opening;   // per valve of the mesh, 0 to 1
    std::vector<double> source_fraction; // per water source of the mesh, of its steady flow
    std::vector<double> heat_fraction;   // per component, of the heat of its heaters
};
// Sets what the conditions say of valves, water sources and heaters.
void set_parts(const LoopMesh& mesh, const PartKnobs& knobs, LoopConditions& conditions);

struct LoopResiduals {
    double mass = 0.0;
    double energy = 0.0;
    double momentum = 0.0;
    [[nodiscard]] double largest() const { return std::max({mass, energy, momentum}); }
};

// What the largest residual of each kind may be.
struct LoopTolerance {
    double balances = 0.0; // of mass and energy
    double momentum = 0.0;
    [[nodiscard]] bool met(const LoopResiduals& residuals) const {
        return std::max(residuals.mass, residuals.energy) <= balances &&
               residuals.momentum <= momentum;
    }
};

// The rated shaft power and the largest rated pressure rise of the pumps of a circuit, W and Pa.
[[nodiscard]] double rated_pump_power_w(const LoopNetwork& network, const LoopMesh& mesh,
                                        std::size_t circuit);
[[nodiscard]] double rated_pressure_rise_pa(const LoopNetwork& network, const LoopMesh& mesh,
                                            std::size_t circuit);

// A state with its equations.
struct LoopIterate {
    LoopUnknowns x;
    CoreAnswer core; // at x
    std::vector<LoopWater> water;
    Eigen::VectorXd residual; // scaled
    std::vector<Eigen::Triplet<double>> derivatives;
    LoopResiduals largest;
    double heat_load_w = 0.0;
    std::vector<TubeHeat> tube_heat;          // per shell of the mesh, as the next one
    std::optional<SteamStep::Solution> steam; // over a time step
    double pump_power_w = 0.0;
    double spray_kg_per_s = 0.0;            // drawn from the spray legs
    double spray_w = 0.0;                   // the enthalpy it carries
    std::vector<double> spray_leg_kg_per_s; // per spray leg, while something is sprayed
    double charging_w = 0.0; // the enthalpy that the charged water brings less what leaves
    double heater_w = 0.0;   // of heaters
    std::vector<double> circuit_heat_w; // per circuit: of its pumps, heaters and heat paths
    std::vector<double> link_from_w; // per heat link: into the water of its cell `from`, and `to`
    std::vector<double> link_to_w;
    double core_inlet_enthalpy_j_per_kg = 0.0;      // the mean over what the core took in
    std::vector<double> core_stream_inlet_j_per_kg; // with sectors below the core
    // Per stream of the core and loop of the sectors below and above it: the part of the stream
    // that comes from the loop, or goes to it.
    std::vector<double> lower_share;
    std::vector<double> upper_share;
};

// The enthalpy of water that leaves a mixing plane, and its derivatives by the unknowns.
struct MixedWater {
    double enthalpy_j_per_kg = 0.0;
    std::vector<std::pair<std::size_t, double>> by; // column, derivative
};

// What passes the mixing planes at one state (TM §17.2a).
struct PlaneWater {
    MixedWater into_core;                          // the mean
    std::vector<std::optional<MixedWater>> leaves; // per junction, where a plane is the donor
    // Below the core: the enthalpies that enter the plane, by their columns, and the part of each
    // stream of the core that comes from them.
    std::vector<std::size_t> entering;
    std::vector<double> part;
};

class NetworkEquations {
public:
    // All four outlive the object.
    NetworkEquations(const LoopNetwork& network, const LoopMesh& mesh,
                     const LoopConditions& conditions, const CoreFunction& core)
        : network_(&network), mesh_(&mesh), conditions_(&conditions), core_(&core) {}

    // The equations at `x`. Over a time step the water at the pressure
    // boundary is first set to what enters there, and the secondary temperature to the one that
    // removes the heat load at these enthalpies; those of a secondary side to what TM (17.17) gives
    // there. The error names the cell or is the core's.
    [[nodiscard]] std::expected<LoopIterate, std::string>
    evaluate(LoopUnknowns x, const CoreDerivatives& derivatives) const;

    // By differences of the core's answers about those of `at`: two solves of the core.
    [[nodiscard]] std::expected<CoreDerivatives, std::string>
    core_derivatives(const LoopIterate& at) const;

    // Moves `now` by the longest Newton step, halved, that clearly lowers the largest residual or
    // the step the same matrix asks for next (Deuflhard's natural test), or that meets `tolerance`.
    // Each measure has its blind spot: over a long step a small residual may hide a large error of
    // the loop's temperature; where a flow turns round, the matrix is that of the other side. The
    // error says why there is no such step.
    [[nodiscard]] std::expected<void, std::string> newton_move(LoopIterate& now,
                                                               const CoreDerivatives& derivatives,
                                                               LoopTolerance tolerance) const;
    // The whole step of Newton's method for the steady equations as if the water had to be heated
    // and set in motion over `step_s`: a step in time in all but the loss of the energy stored on
    // the way. Short ones always lead on, long ones are those of Newton's method.
    [[nodiscard]] std::expected<LoopIterate, std::string>
    settling_move(const LoopIterate& now, const CoreDerivatives& derivatives, double step_s) const;

    // The flows and pressures with every loss linear about the last iterate, from those in `x`, at
    // one density and one pressure drop of the core; returns the pressure rise of every running
    // pump over its rated one.
    [[nodiscard]] std::expected<double, std::string>
    linear_flows(double density_kg_per_m3, double core_pressure_drop_pa, LoopUnknowns& x) const;

    // Whether the imposed flow asks for less than pumps at rest let through: a rotor does not turn
    // backwards, so that there is no solution.
    [[nodiscard]] bool flow_below_pumps_at_rest(const LoopIterate& at) const;

    // What passes the mixing planes of a scalar the water carries at the flows of `x` and of the
    // core's streams in `core`, where stream c of the core leaves with held[c] + passes[c] times
    // what enters it: the constant part in place of the enthalpy, the rest by cells.
    [[nodiscard]] std::expected<PlaneWater, std::string>
    carried(const LoopUnknowns& x, const CoreAnswer& core, std::span<const double> held,
            std::span<const double> passes) const;

    // Solves of the core so far.
    [[nodiscard]] std::size_t core_solves() const { return core_solves_; }

private:
    friend class LoopAssembly;

    // Rows: mass per cell, energy per cell, momentum per junction, then what closes the system:
    // the enthalpy into the core or the heat load or the steam of the common line, the temperature
    // of every shell, and the drive of every pump. Columns: enthalpy and pressure per cell, flow
    // per junction, secondary temperature, temperature per shell, speed per pump.
    [[nodiscard]] std::size_t cells() const { return mesh_->cells.size(); }
    [[nodiscard]] std::size_t junctions() const { return mesh_->junctions.size(); }
    [[nodiscard]] std::size_t size() const { return speed(mesh_->pumps.size()); }
    [[nodiscard]] std::size_t flow_of(std::size_t junction) const {
        return (2 * cells()) + junction;
    }
    [[nodiscard]] std::size_t secondary() const { return (2 * cells()) + junctions(); }
    [[nodiscard]] std::size_t shell(std::size_t index) const { return secondary() + 1 + index; }
    [[nodiscard]] std::size_t speed(std::size_t pump) const {
        return shell(mesh_->shells.size()) + pump;
    }
    // The unit of each unknown, so that all entries of the matrix are of like size.
    [[nodiscard]] double unit(std::size_t column) const;
    [[nodiscard]] double count_of(std::size_t component) const {
        return static_cast<double>(network_->components[component].count);
    }
    [[nodiscard]] std::string name_of(std::size_t cell) const;
    // From the middle of a cell up to a junction. In the core the weight is part of its pressure
    // drop.
    [[nodiscard]] double height_to(const LoopJunction& junction, std::size_t cell) const {
        return cell == mesh_->core ? 0.0 : junction.elevation_m - mesh_->cells[cell].elevation_m;
    }
    // Whether the enthalpy of the cell is that of the cell it hangs on.
    [[nodiscard]] std::optional<std::size_t> held_by(std::size_t cell) const {
        const LoopCell& own = mesh_->cells[cell];
        return conditions_->start || own.heated_at_rest ? std::nullopt : own.hangs_on;
    }
    [[nodiscard]] const CircuitConditions& circuit_at(std::size_t cell) const {
        return conditions_->circuits[mesh_->cells[cell].circuit];
    }
    [[nodiscard]] const CircuitConditions& circuit_through(std::size_t junction) const {
        return circuit_at(mesh_->junctions[junction].from);
    }
    // That of the core, the first.
    [[nodiscard]] const CircuitConditions& core_circuit() const {
        return conditions_->circuits.front();
    }
    // Of linear_flows, for a flow of this size, all over the pressure scale: the loss per flow over
    // the core flow, the rise of a pump that drives the flow, and that of one that turns beside it.
    struct LinearJunction {
        double loss = 0.0;
        double rise_unit = 0.0;
        double rise = 0.0;
    };
    // The pumps whose common rise gives the core its flow: those driven for it, else those that
    // turn, else all.
    enum class Drivers : std::uint8_t { core_flow, turning, all };
    [[nodiscard]] Drivers drivers() const;
    [[nodiscard]] LinearJunction linear_junction(const LoopJunction& junction,
                                                 double density_kg_per_m3, double flow_kg_per_s,
                                                 Drivers drivers) const;
    // The balances that linear_flows solves, about the flows of `x`.
    void add_linear_balances(double density_kg_per_m3, double core_pressure_drop_pa,
                             const LoopUnknowns& x, std::vector<Eigen::Triplet<double>>& entries,
                             Eigen::VectorXd& right) const;
    [[nodiscard]] LoopUnknowns moved(const LoopUnknowns& x, const Eigen::VectorXd& step,
                                     double part) const;
    [[nodiscard]] double secondary_temperature(const std::vector<LoopWater>& water) const;
    // Sets the temperatures of a secondary side from the water in the tubes.
    [[nodiscard]] std::expected<void, std::string> set_shells(LoopIterate& at) const;
    [[nodiscard]] std::expected<CoreAnswer, std::string> answer(const CoreInlet& inlet) const;
    // The flow of a stream into the plane.
    [[nodiscard]] double inflow(const MixingPlane& plane, const MixingPlane::Stream& stream,
                                const LoopUnknowns& x) const;
    // What enters the core's streams from the plane below, and the loops that run backwards.
    [[nodiscard]] std::expected<void, std::string> mix_below(LoopIterate& at,
                                                             PlaneWater& water) const;
    // What leaves the plane above, with the core's answers in `at`.
    [[nodiscard]] std::expected<void, std::string>
    mix_above(LoopIterate& at, const CoreDerivatives& derivatives, PlaneWater& water) const;
    // By how much the energy that leaves the planes misses what enters, W.
    [[nodiscard]] double plane_energy_miss_w(const LoopIterate& at, const PlaneWater& water) const;

    const LoopNetwork* network_;
    const LoopMesh* mesh_;
    const LoopConditions* conditions_;
    const CoreFunction* core_;
    mutable std::size_t core_solves_ = 0;
};

// Newton's method from `now` until `tolerance` is met; returns the steps taken. The core's
// derivatives are taken anew when a step leaves more than `renew_above` of the residual; with 1
// never.
[[nodiscard]] std::expected<std::size_t, std::string>
solve_network(const NetworkEquations& equations, LoopTolerance tolerance, double renew_above,
              CoreDerivatives& derivatives, LoopIterate& now);

} // namespace nts::plant
