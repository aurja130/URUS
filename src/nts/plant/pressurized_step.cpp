// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/pressurized_step.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/pressurizer.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace nts::plant {
namespace {

constexpr std::size_t pressure_limit = 30; // tried in one step
constexpr double largest_move_pa = 0.5e6;  // from one to the next

// What the loop sends to the vessel at pressures near the one it was solved at: the surge falls
// linearly as the pressure rises, and what is sprayed does not surge.
class SurgeModel {
public:
    SurgeModel(const LoopMesh& mesh, const Pressurizer& vessel, const PressurizerState& start,
               const PressurizerKnobs& devices, const LoopKnobs& knobs, const LoopStep& solved,
               double held_back_kg_per_s_pa)
        : vessel_(&vessel), start_(&start), devices_(&devices), solved_(&solved),
          pressure_pa_(knobs.system_pressure_pa), held_back_(held_back_kg_per_s_pa) {
        for (const LoopJunction& junction : mesh.junctions) {
            if (junction.from == mesh.boundary || junction.to == mesh.boundary) {
                const std::size_t cell =
                    junction.from == mesh.boundary ? junction.to : junction.from;
                loop_enthalpy_ = solved.end.x.enthalpy_j_per_kg[cell];
            }
        }
        double enthalpy = 0.0;
        for (std::size_t leg = 0; leg < mesh.spray_legs.size(); ++leg) {
            const auto [cell, junction] = mesh.spray_legs[leg];
            const double share = knobs.spray.share(leg, solved.end.x.flow_kg_per_s[junction]);
            spray_share_ += share;
            enthalpy += share * solved.end.x.enthalpy_j_per_kg[cell];
        }
        if (spray_share_ > 0.0) {
            spray_enthalpy_ = enthalpy / spray_share_;
            spray_share_ /= static_cast<double>(mesh.spray_legs.size());
        }
    }

    [[nodiscard]] std::expected<PressurizerInflow, std::string> at(double pressure_pa) const {
        const auto saturated = th::saturation_at(pressure_pa);
        if (!saturated) {
            return std::unexpected(saturated.error().message);
        }
        const double spray = spray_share_ * spray_kg_per_s(*vessel_, *devices_, pressure_pa);
        const double surge = solved_->surge_flow_kg_per_s -
                             (held_back_ * (pressure_pa - pressure_pa_)) -
                             (spray - solved_->spray_flow_kg_per_s);
        const double carried = surge >= 0.0 ? loop_enthalpy_
                                            : std::min(start_->water_enthalpy_j_per_kg,
                                                       saturated->liquid.enthalpy_j_per_kg);
        return PressurizerInflow{.surge_kg_per_s = surge,
                                 .surge_w = surge * carried,
                                 .spray_kg_per_s = spray,
                                 .spray_w = spray * spray_enthalpy_};
    }

private:
    const Pressurizer* vessel_;
    const PressurizerState* start_;
    const PressurizerKnobs* devices_;
    const LoopStep* solved_;
    double pressure_pa_;
    double held_back_;
    double loop_enthalpy_ = 0.0; // of the water beside the vessel
    double spray_share_ = 0.0;
    double spray_enthalpy_ = 0.0;
};

// The pressure at which `excess`, a falling function with the value `here` at `from`, is 0 within
// `tolerance`, or the farthest one a move may reach. Bracketed by growing moves, then closed in by
// the false position with Illinois's halving.
template <typename Excess>
std::expected<double, std::string> next_pressure(double from, double here, double tolerance,
                                                 const Excess& excess) {
    const double direction = here > 0.0 ? 1.0 : -1.0;
    const double farthest =
        std::clamp(from + (direction * largest_move_pa), th::envelope_min_pressure_pa(),
                   th::envelope_max_pressure_pa);
    double near = from;
    double near_value = here;
    double far = from;
    double far_value = here;
    for (double move = 1.0e3; far_value * direction > 0.0; move *= 4.0) {
        if (far == farthest) {
            return farthest;
        }
        near = far;
        near_value = far_value;
        far = direction > 0.0 ? std::min(farthest, from + move) : std::max(farthest, from - move);
        const std::expected<double, std::string> value = excess(far);
        if (!value) {
            return std::unexpected(value.error());
        }
        far_value = *value;
    }
    constexpr int step_limit = 100;
    for (int step = 0; step < step_limit && std::abs(far_value) > tolerance; ++step) {
        const double middle = far - (far_value * (far - near) / (far_value - near_value));
        if (middle == far || middle == near) {
            break;
        }
        const std::expected<double, std::string> value = excess(middle);
        if (!value) {
            return std::unexpected(value.error());
        }
        if (*value * far_value < 0.0) {
            near = far;
            near_value = far_value;
        } else {
            near_value *= 0.5;
        }
        far = middle;
        far_value = *value;
    }
    return far;
}

// What an error means for the vessel: at the ends of its range it is the reason of all others.
std::string explained(const Pressurizer& data, const PressurizerState& start, bool emptied,
                      const std::string& error) {
    const auto water = th::water_state_ph(start.pressure_pa, start.water_enthalpy_j_per_kg);
    const double filled =
        water ? start.water_mass_kg / water->properties.density_kg_per_m3 / data.volume_m3 : 0.5;
    constexpr double end_of_range = 0.02;
    if (emptied || filled < end_of_range) {
        return "the pressurizer has no water left: " + error;
    }
    if (filled > 1.0 - end_of_range) {
        return "the pressurizer is full of water: " + error;
    }
    return error;
}

std::string megapascal(double pressure_pa) {
    return std::format("{:.3f} MPa", pressure_pa * 1.0e-6);
}

// The relief tank with the steam of an accepted step; unset for a pressurizer without one.
std::expected<std::optional<ReliefTankState>, std::string>
tank_after(const Pressurizer& data, const PressurizerState& vessel, const PressurizerTrial& trial,
           double step_s) {
    if (!data.relief_tank || !vessel.relief_tank) {
        return std::nullopt;
    }
    const double steam_kg = step_s * (trial.relief_kg_per_s + trial.safety_kg_per_s);
    return condense_in_tank(*data.relief_tank, *vessel.relief_tank, steam_kg,
                            steam_kg * trial.end.steam_enthalpy_j_per_kg);
}

} // namespace

const Pressurizer* pressurizer_of(const LoopNetwork& network) {
    for (const Component& component : network.components) {
        if (const auto* vessel = std::get_if<Pressurizer>(&component.data)) {
            return vessel;
        }
    }
    return nullptr;
}

std::vector<double> spray_reference_flow(const LoopNetwork& network, const LoopMesh& mesh,
                                         const LoopUnknowns& steady) {
    const auto count_of = [&network](std::size_t component) {
        return static_cast<double>(network.components[component].count);
    };
    double running = 0.0; // the largest flow through one pump of the core's circuit
    for (const LoopPump& pump : mesh.pumps) {
        if (mesh.circuit_of(mesh.junctions[pump.junction]) == 0) {
            running =
                std::max(running, steady.flow_kg_per_s[pump.junction] / count_of(pump.component));
        }
    }
    NTS_ASSERT(mesh.spray_legs.empty() || running > 0.0, "a pump runs at the steady state");
    std::vector<double> reference;
    for (const SprayLeg& leg : mesh.spray_legs) {
        const double own = steady.flow_kg_per_s[leg.junction];
        // Water that only creeps along a leg at rest is no measure.
        constexpr double least = 1.0e-3;
        const double at_rest = running * count_of(mesh.cells[leg.cell].component);
        reference.push_back(own > least * at_rest ? own : at_rest);
    }
    return reference;
}

std::expected<PressurizedStep, std::string> advance_pressurized_loop(
    const LoopNetwork& network, const LoopMesh& mesh, const LoopTimeState& start,
    const PressurizerState& vessel, LoopKnobs knobs, const PressurizerKnobs& devices, double step_s,
    const CoreFunction& core, PressurizedStepMemory& memory, double tolerance) {
    const Pressurizer* data = pressurizer_of(network);
    NTS_ASSERT(data != nullptr, "the network has a pressurizer");
    NTS_ASSERT(knobs.spray.reference_flow_kg_per_s.size() == mesh.spray_legs.size(),
               "every spray leg has a flow to compare with");
    // The error of the loop's mass balance goes into the vessel; over a long step it is many times
    // the vessel's own content.
    const double throughput =
        1.0 + (knobs.core_flow_kg_per_s * step_s / (vessel.water_mass_kg + vessel.steam_mass_kg));
    const double loop_tolerance =
        std::max(std::min(tolerance, loop_step_tolerance), tolerance / throughput);
    const double excess_tolerance = loop_tolerance * throughput;

    knobs.vessel_enthalpy_j_per_kg = vessel.water_enthalpy_j_per_kg;
    knobs.system_pressure_pa = memory.pressure_pa.value_or(vessel.pressure_pa);
    std::size_t iterations = 0;
    std::size_t core_solves = 0;
    struct Solved {
        double pressure_pa = 0.0;
        double left_kg = 0.0; // the loop over the step
    };
    std::optional<Solved> before;
    bool emptied = false; // at the last pressure
    const auto failed = [&](const std::string& error) {
        return std::unexpected(explained(*data, vessel, emptied, error));
    };
    for (std::size_t tried = 1; tried <= pressure_limit; ++tried) {
        const double pressure = knobs.system_pressure_pa;
        knobs.spray.leg_kg_per_s = mesh.spray_legs.empty()
                                       ? 0.0
                                       : spray_kg_per_s(*data, devices, pressure) /
                                             static_cast<double>(mesh.spray_legs.size());
        std::expected<LoopStep, std::string> loop =
            advance_loop(network, mesh, start, knobs, step_s, core, memory.loop, loop_tolerance);
        if (!loop) {
            return failed(loop.error());
        }
        iterations += loop->iterations;
        core_solves += loop->core_solves;
        std::expected<PressurizerTrial, std::string> trial =
            try_pressure(*data, vessel, devices,
                         {.surge_kg_per_s = loop->surge_flow_kg_per_s,
                          .surge_w = loop->surge_enthalpy_w,
                          .spray_kg_per_s = loop->spray_flow_kg_per_s,
                          .spray_w = loop->spray_enthalpy_w},
                         pressure, step_s);
        if (!trial) {
            return failed("pressurizer: " + trial.error());
        }
        if (std::abs(trial->excess) <= excess_tolerance) {
            memory.pressure_pa = pressure;
            std::expected<std::optional<ReliefTankState>, std::string> tank =
                tank_after(*data, vessel, *trial, step_s);
            if (!tank) {
                return std::unexpected("relief tank: " + tank.error());
            }
            trial->end.relief_tank = *tank;
            loop->iterations = iterations;
            loop->core_solves = core_solves;
            return PressurizedStep{.loop = std::move(*loop), .vessel = *trial, .pressures = tried};
        }

        const Solved now{.pressure_pa = pressure,
                         .left_kg =
                             step_s * (loop->surge_flow_kg_per_s + loop->spray_flow_kg_per_s)};
        // Two solves tell how the loop answers, where the answer stands above their errors.
        if (before && std::abs(now.left_kg - before->left_kg) >=
                          100.0 * loop_tolerance * knobs.core_flow_kg_per_s * step_s) {
            memory.held_back_kg_per_pa =
                std::max(0.0, (before->left_kg - now.left_kg) / (pressure - before->pressure_pa));
        }
        before = now;
        emptied = trial->without_water;
        const SurgeModel surge(mesh, *data, vessel, devices, knobs, *loop,
                               memory.held_back_kg_per_pa / step_s);
        const std::expected<double, std::string> next = next_pressure(
            pressure, trial->excess, 0.01 * excess_tolerance,
            [&](double at) -> std::expected<double, std::string> {
                return surge.at(at)
                    .and_then([&](const PressurizerInflow& inflow) {
                        return try_pressure(*data, vessel, devices, inflow, at, step_s);
                    })
                    .transform([](const PressurizerTrial& there) { return there.excess; });
            });
        if (!next) {
            return failed("pressurizer: " + next.error());
        }
        if (*next == pressure && pressure == th::envelope_min_pressure_pa()) {
            return failed(std::format("pressurizer: no pressure down to {} fills the vessel",
                                      megapascal(pressure)));
        }
        if (*next == pressure && pressure == th::envelope_max_pressure_pa) {
            return failed(std::format("the pressure passes {}, up to which the properties of water "
                                      "are known; the pressurizer holds {:.1f} % water",
                                      megapascal(pressure),
                                      100.0 * trial->water_volume_m3 / data->volume_m3));
        }
        knobs.system_pressure_pa = *next;
    }
    return failed(std::format("pressurizer: no pressure found after {} solves of the "
                              "loop, the last at {}",
                              pressure_limit, megapascal(knobs.system_pressure_pa)));
}

} // namespace nts::plant
