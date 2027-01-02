// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The core and the primary loop together.

#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_boron.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurized_step.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::couple {

// The loop initialization (TM §18.2 step 5): the steady loop around the converged core `thermal`.
// The operating state imposes the mean at the core's inlet; the loop decides how it differs from
// channel to channel, and the flow where no coolant pump runs (loop_gives_flow): then the channels
// answer with the heat of `thermal`. Precondition: the problem has a loop network and passed
// load_problem.
[[nodiscard]] std::expected<plant::SteadyLoop, ThermalHydraulicFailure>
initialize_loop(const Problem& problem, const CoreLayout& layout,
                const ThermalHydraulicState& thermal, const Parallelism& parallelism);

// Whether the plant's plenum below the core has sectors, so that the loop shapes the core's inlet.
[[nodiscard]] bool loop_shapes_inlet(const Problem& problem);
// The flow into the core of a steady loop, kg/s.
[[nodiscard]] double core_flow_kg_per_s(const plant::LoopNetwork& network,
                                        const plant::SteadyLoop& loop);

// The loop of a transient, step by step (TM §17.8, §18.3). It starts from the steady loop `steady`
// of `network`, with its pumps `at_rest` standing still, whose core had `boundary` and the
// `streams` of its layout, the first `channels` of them channels; the network outlives the object.
class LoopInTime {
public:
    LoopInTime(const plant::LoopNetwork& network, const plant::SteadyLoop& steady,
               const CoreBoundary& boundary, std::vector<plant::PlaneVector> streams,
               std::span<const std::size_t> at_rest, std::size_t channels);

    // Begins a step from the committed state, with the knobs at its end.
    void start_step(const kinetics::PlantKnobs& knobs);
    // A CoreClosure: the loop over the step together with the core, to `tolerance`.
    [[nodiscard]] std::expected<CoreBoundary, std::string> advance(const CoreSolve& solve,
                                                                   double step_s, double tolerance);
    // From now on the boron moves with the water, from `ppm` everywhere.
    void carry_boron(double ppm);
    // The boron of the loop at the end of the last advance(), whose core answers with `core`.
    // Precondition: carry_boron was called.
    [[nodiscard]] std::expected<const plant::LoopBoron*, std::string>
    advance_boron(const plant::CoreBoron& core, double step_s);
    // What core, loop and pressurizer received over that step, and what the latter two hold at its
    // end, kg of boron.
    [[nodiscard]] double boron_received_kg(double step_s) const;
    [[nodiscard]] double boron_held_kg() const;
    // Takes the last advance() as the end of the step.
    void commit();
    void reject();
    // Of the step under way.
    [[nodiscard]] double heat_wanted_w() const; // from the core, for a steady loop
    // Of the water outside the core and what the metal there takes up within the step.
    [[nodiscard]] double heat_capacity_j_per_k(double step_s) const;

    // Of the committed state.
    [[nodiscard]] const CoreBoundary& boundary() const { return boundary_; }
    [[nodiscard]] const kinetics::LoopLevel& level() const { return level_; }

private:
    void forget_step();
    void set_steam_level(const plant::LoopSteam& steam);
    void set_channel_inlets(); // of the level, from the boundary
    void set_boron_level();    // of the level, from the committed boron and the knobs
    [[nodiscard]] double charged_ppm() const;
    [[nodiscard]] plant::VesselWater vessel_water() const; // over the step under way
    // Of the level, from the committed state and the last step.
    void set_pressurizer_level(double heater_w, const plant::PressurizerTrial& trial,
                               double spray_kg_per_s);
    [[nodiscard]] std::vector<plant::PumpCondition>
    pump_conditions(const kinetics::PlantKnobs& knobs) const;

    const plant::LoopNetwork* network_;
    plant::LoopMesh mesh_;
    std::vector<plant::PlaneVector> streams_;
    std::size_t channels_; // the first of them
    double steady_heat_load_w_;
    double steady_steam_demand_kg_per_s_ = 0.0;
    double steady_core_flow_kg_per_s_;
    double steady_pressure_pa_;
    double steady_energy_j_;
    double steady_mass_kg_;
    std::vector<double> steady_speed_; // relative, per pump of the mesh
    plant::LoopTimeState committed_;
    double committed_circuit_heat_w_; // of pumps, heaters and heat paths in the core's circuit
    std::optional<plant::CoreDerivatives> committed_derivatives_; // of the last step taken
    // With a pressurizer.
    std::optional<plant::PressurizerState> committed_vessel_;
    double committed_held_back_ = 0.0; // PressurizedStepMemory::held_back_kg_per_pa
    std::vector<double> spray_reference_kg_per_s_;
    CoreBoundary boundary_;
    kinetics::LoopLevel level_;
    std::optional<plant::LoopBoron> committed_boron_; // where the boron moves
    double steady_boron_ppm_ = 0.0;
    // Of the step under way.
    plant::LoopKnobs knobs_;
    plant::PressurizerKnobs devices_;
    plant::PressurizedStepMemory memory_;
    std::optional<plant::LoopStep> last_;
    std::optional<plant::PressurizerTrial> last_vessel_;
    std::optional<plant::LoopBoron> last_boron_;
    std::optional<double> charged_boron_ppm_; // unset: that of the steady state
    std::size_t iterations_ = 0;
    std::size_t core_solves_ = 0;
};

} // namespace nts::couple
