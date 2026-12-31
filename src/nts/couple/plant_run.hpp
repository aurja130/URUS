// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#pragma once

#include "nts/io/plant_problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/steady_loop.hpp"

#include <expected>
#include <optional>
#include <string>
#include <vector>

// A plant without a core, by itself (TM §17.10).
namespace nts::couple {

// The plant at one time level.
struct PlantLevel {
    double time_s = 0.0;
    kinetics::PartsLevel parts;
    std::vector<double> relative_pump_speed; // per pump, in the order of plant::pump_names
    std::vector<double> pump_flow_kg_per_s;
    double pump_power_w = 0.0;
    // Of the step that ends here (output contract §5d).
    double mass_defect = 0.0;
    double energy_defect = 0.0;
    double residual = 0.0;
    std::int64_t iterations = 0;
};

struct PlantRun {
    plant::SteadyLoop steady;
    // With a transient: the level at time 0 and the end of every step, up to one that failed.
    std::vector<PlantLevel> history;
    std::optional<std::string> failure = std::nullopt; // why the transient stopped early
};

// The steady state of the plant and its course over the transient, if it has one. The error says
// why there is no steady state.
[[nodiscard]] std::expected<PlantRun, std::string> run_plant(const PlantProblem& problem);

} // namespace nts::couple
