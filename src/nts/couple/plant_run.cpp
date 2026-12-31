// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#include "nts/couple/plant_run.hpp"

#include "nts/common/invariant.hpp"
#include "nts/couple/plant_parts.hpp"
#include "nts/io/plant_problem.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/knob_schedule.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/plant_alone.hpp"
#include "nts/plant/steady_loop.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::couple {
namespace {

PlantLevel level_of(const plant::LoopNetwork& network, const plant::LoopMesh& mesh, double time_s,
                    const plant::LoopTimeState& state, std::span<const double> link_to_w,
                    const plant::PartKnobs& parts) {
    PlantLevel level;
    level.time_s = time_s;
    std::optional<kinetics::PartsLevel> own = parts_level(network, mesh, state, link_to_w, parts);
    NTS_ASSERT(own.has_value(), "a plant without a core is more than a plain primary loop");
    level.parts = std::move(*own);
    level.relative_pump_speed = state.x.relative_speed;
    for (const plant::LoopPump& pump : mesh.pumps) {
        level.pump_flow_kg_per_s.push_back(state.x.flow_kg_per_s[pump.junction]);
    }
    return level;
}

// The pumps over a step that starts from `state`: at their steady speeds but for the knobs.
std::vector<plant::PumpCondition> pumps_of(const plant::LoopMesh& mesh,
                                           const std::vector<double>& steady_speed,
                                           const plant::LoopTimeState& state,
                                           const kinetics::PlantKnobs& knobs) {
    std::vector<plant::PumpCondition> pumps;
    for (std::size_t pump = 0; pump < mesh.pumps.size(); ++pump) {
        const auto knob = std::ranges::find(knobs.pumps, mesh.pumps[pump].component,
                                            &kinetics::PlantKnobs::PumpKnob::component);
        plant::PumpCondition condition{.drive = plant::PumpDrive::imposed,
                                       .relative_speed = steady_speed[pump]};
        if (knob != knobs.pumps.end() && knob->tripped) {
            condition = {.drive = plant::PumpDrive::coasting,
                         .relative_speed = state.x.relative_speed[pump]};
        } else if (knob != knobs.pumps.end()) {
            condition.relative_speed = knob->speed_fraction; // rated speed is the steady one
        }
        pumps.push_back(condition);
    }
    return pumps;
}

// From `state` at `from_s` to `to_s`, in halves where Newton's method finds no end of the whole.
std::expected<PlantLevel, std::string> advance(const plant::LoopNetwork& network,
                                               const plant::LoopMesh& mesh,
                                               const std::vector<double>& steady_speed,
                                               const KnobSchedules& schedules, double from_s,
                                               double to_s, plant::LoopTimeState& state) {
    constexpr int halving_limit = 12;
    const double shortest_s = std::ldexp(to_s - from_s, -halving_limit);
    double at_s = from_s;
    double step_s = to_s - from_s;
    PlantLevel level;
    double mass = 0.0;
    double energy = 0.0;
    std::int64_t iterations = 0;
    while (at_s < to_s) {
        const double end_s = at_s + (1.5 * step_s) >= to_s ? to_s : at_s + step_s;
        const kinetics::PlantKnobs at_end = kinetics::plant_knobs_at(schedules, end_s);
        plant::LoopKnobs knobs;
        knobs.pumps = pumps_of(mesh, steady_speed, state, at_end);
        knobs.parts = part_knobs(network, mesh, at_end.parts);
        plant::LoopStepMemory memory;
        std::expected<plant::LoopStep, std::string> step =
            plant::advance_loop(network, mesh, state, knobs, end_s - at_s, {}, memory);
        if (!step) {
            step_s *= 0.5;
            if (step_s < shortest_s) {
                return std::unexpected(std::move(step.error()));
            }
            continue;
        }
        state = std::move(step->end);
        at_s = end_s;
        iterations += static_cast<std::int64_t>(step->iterations);
        mass = std::abs(step->mass_defect) > std::abs(mass) ? step->mass_defect : mass;
        energy = std::abs(step->energy_defect) > std::abs(energy) ? step->energy_defect : energy;
        if (at_s == to_s) {
            level = level_of(network, mesh, to_s, state, step->link_to_w, knobs.parts);
            level.pump_power_w = step->pump_power_w;
            level.residual = step->residuals.largest();
        }
    }
    level.mass_defect = mass;
    level.energy_defect = energy;
    level.iterations = iterations;
    return level;
}

} // namespace

std::expected<PlantRun, std::string> run_plant(const PlantProblem& problem) {
    std::expected<plant::SteadyLoop, std::string> steady = plant::solve_steady_alone(
        problem.network, problem.pumps_at_rest, plant::loop_step_tolerance);
    if (!steady) {
        return std::unexpected(std::format("plant: {}", steady.error()));
    }
    PlantRun run{.steady = std::move(*steady), .history = {}};
    if (!problem.transient) {
        return run;
    }
    const std::expected<plant::LoopMesh, std::string> mesh =
        plant::make_loop_mesh(problem.network, problem.pumps_at_rest);
    NTS_ASSERT(mesh.has_value(), "a network whose steady state was solved has cells");
    const kinetics::TimeGrid grid = kinetics::time_grid(*problem.transient, problem.schedules);
    plant::LoopTimeState state = run.steady.state;
    run.history.push_back(level_of(problem.network, *mesh, 0.0, state, run.steady.link_to_w, {}));
    run.history.back().pump_power_w = run.steady.pump_power_w;
    const std::vector<double> steady_speed = state.x.relative_speed;
    for (std::size_t n = 1; n < grid.levels.size(); ++n) {
        const double from_s = grid.levels[n - 1].time_s;
        const double to_s = grid.levels[n].time_s;
        std::expected<PlantLevel, std::string> level =
            advance(problem.network, *mesh, steady_speed, grid.schedules, from_s, to_s, state);
        if (!level) {
            run.failure =
                std::format("the step from {} s to {} s: {}", from_s, to_s, level.error());
            break;
        }
        run.history.push_back(std::move(*level));
    }
    return run;
}

} // namespace nts::couple
