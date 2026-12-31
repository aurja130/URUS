// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The thermal hydraulics and the decay heat of a transient with feedback, step by step (TM §18.3).

#include "nts/common/parallel.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/primary_loop.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/steady_loop.hpp"

#include <expected>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace nts::couple {

// Sets the largest fuel temperatures of the core.
void set_largest_temperatures(const ThermalHydraulicState& state, kinetics::ThermalLevel& level);

// Fuel rods, channels and decay heat from the coupled steady state `steady`, whose nodes had the
// fission powers `power_w`. With decay heat on, the energy fractions of a node are those of its
// composition in the map at its steady state, for the whole transient, and the decay heat starts in
// equilibrium. With `loop`, the steady loop of the problem's plant around `steady`, the loop
// decides what enters the core, solved together with its channels in every pass that advances the
// coolant. Preconditions: problem.input.transient is set; with its decay heat on, the library has
// the groups and every set of a heated node the fractions. `problem`, `layout` and `parallelism`
// outlive the object.
class ThermalFeedback final : public kinetics::StepFeedback {
public:
    ThermalFeedback(const Problem& problem, const CoreLayout& layout,
                    const ThermalHydraulicState& steady, std::vector<double> power_w,
                    const Parallelism& parallelism, const plant::SteadyLoop* loop = nullptr);

    void start_step(const kinetics::PlantKnobs& knobs) override;
    [[nodiscard]] std::optional<kinetics::PlantHeatBalance>
    plant_heat_balance(double step_s, double theta) const override;
    [[nodiscard]] std::expected<std::span<const NodeState>, std::string>
    propose(std::span<const double> power_w, double step_s, double theta) override;
    [[nodiscard]] std::expected<void, std::string> finish(std::span<const double> power_w,
                                                          double step_s, double theta) override;
    void reject() override;
    [[nodiscard]] std::span<const NodeState> node_states() const override {
        return committed_.node_states;
    }
    [[nodiscard]] kinetics::ThermalLevel level() const override { return level_; }

private:
    // The decay heat over a step.
    struct Decay {
        std::vector<double> energy_j; // at its end, [node][group]
        // Of the core, summed from the changes: the long-lived groups hold so much energy that the
        // difference of two totals would lose it to round-off.
        double change_j = 0.0;
        double fission_j = 0.0; // of the core over the step
    };

    // The mean thermal power of each node over a step with these fission powers at its end.
    [[nodiscard]] std::vector<double> mean_powers(std::span<const double> power_w, double step_s,
                                                  double theta, Decay& decay) const;
    // The step with these powers at its end.
    [[nodiscard]] std::expected<ThermalStep, std::string>
    advance(std::span<const double> power_w, double step_s, double theta, bool advance_coolant,
            double loop_tolerance, Decay& decay);

    // The boron of core and loop at the end of `step`, which advanced the coolant.
    [[nodiscard]] std::expected<void, std::string> advance_boron(const ThermalStep& step,
                                                                 double step_s);
    // What core, loop and pressurizer hold, kg, with `core` the coolant there.
    [[nodiscard]] double boron_mass_kg(const th::CoreFlowState& core, const CoreBoronState& boron,
                                       const LoopInTime& loop) const;

    // The loop's level with the heat in the metal beside the bypass.
    void set_loop_level(const LoopInTime& loop);

    const Problem* problem_;
    const CoreLayout* layout_;
    const Parallelism* parallelism_;
    CoreBoundary boundary_; // at the start of the step, with the boron of the steady state
    std::optional<LoopInTime> loop_;
    double bypass_metal_j_ = 0.0;         // against the steady state
    std::optional<CoreBoronState> boron_; // where it moves with the water, at the start of the step
    std::optional<CoreBoronState> last_boron_; // and at its end in the last pass
    double boron_defect_ = 0.0;                // of the last step taken
    double boron_mass_kg_ = 0.0;               // of core, loop and pressurizer, at the start
    std::span<const double> decay_constant_;   // per group; empty with decay heat off
    std::vector<double> decay_fraction_;       // [node][group]
    // Committed: the start of the step.
    ThermalTimeState start_;
    ThermalHydraulicState committed_;
    std::vector<double> power_w_;
    std::vector<double> decay_j_; // [node][group]
    kinetics::ThermalLevel level_;
    double steady_power_w_;
    double coolant_start_j_; // at the steady state
    // The end of the step in the last pass.
    ThermalHydraulicState last_;
};

} // namespace nts::couple
