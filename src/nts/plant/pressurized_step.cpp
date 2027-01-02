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
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {
namespace {

constexpr std::size_t pressure_limit = 30;     // tried in one step
constexpr double largest_move_pa = 0.5e6;      // from one to the next
constexpr double largest_full_move_pa = 4.0e6; // with no steam at the start: water answers stiffly

// The end of a step as far as it is free: its pressure and the letdown over it.
struct Ending {
    double pressure_pa = 0.0;
    double letdown_kg_per_s = 0.0;
};

// The enthalpy of the auxiliary spray.
double auxiliary_w(const LoopStep& loop) {
    return loop.charged.sprayed_kg_per_s * loop.charged.spray_enthalpy_j_per_kg;
}

// What the loop sends to the vessel at pressures and letdowns near those it was solved at: the
// surge falls linearly as the pressure rises, and what is sprayed or let down does not surge.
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

    [[nodiscard]] std::expected<PressurizerInflow, std::string> at(const Ending& end) const {
        const double pressure_pa = end.pressure_pa;
        const auto saturated = th::saturation_at(pressure_pa);
        if (!saturated) {
            return std::unexpected(saturated.error().message);
        }
        const double spray = spray_share_ * spray_kg_per_s(*vessel_, *devices_, pressure_pa);
        const double surge = solved_->surge_flow_kg_per_s -
                             (held_back_ * (pressure_pa - pressure_pa_)) -
                             (spray - solved_->spray_flow_kg_per_s) -
                             (end.letdown_kg_per_s - solved_->charged.letdown_kg_per_s);
        const double carried = surge >= 0.0 ? loop_enthalpy_
                                            : std::min(start_->water_enthalpy_j_per_kg,
                                                       saturated->liquid.enthalpy_j_per_kg);
        return PressurizerInflow{.surge_kg_per_s = surge,
                                 .surge_w = surge * carried,
                                 .spray_kg_per_s = spray + solved_->charged.sprayed_kg_per_s,
                                 .spray_w = (spray * spray_enthalpy_) + auxiliary_w(*solved_)};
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

// The root of `excess` between `near` and `far`, where its values have two signs, within
// `tolerance`: the false position with Illinois's halving.
template <typename Excess>
std::expected<double, std::string> close_in(double near, double near_value, double far,
                                            double far_value, double tolerance,
                                            const Excess& excess) {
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

// The pressure at which `excess`, a falling function with the value `here` at `from`, is 0 within
// `tolerance`, or the farthest one a move of `largest_move` may reach. Bracketed by growing moves.
template <typename Excess>
std::expected<double, std::string> next_pressure(double from, double here, double largest_move,
                                                 double tolerance, const Excess& excess) {
    const double direction = here > 0.0 ? 1.0 : -1.0;
    const double farthest =
        std::clamp(from + (direction * largest_move), th::envelope_min_pressure_pa(),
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
    return close_in(near, near_value, far, far_value, tolerance, excess);
}

// What the letdown holds at the end of a step, by the vessel's answer to a pressure and a letdown.
class Holding {
public:
    using Answer = std::function<std::expected<PressurizerTrial, std::string>(const Ending&)>;
    // The letdown with which nothing surges at a pressure; less lets water into the vessel.
    using Still = std::function<std::expected<double, std::string>(double)>;

    // Nothing, when neither is set in `devices`.
    Holding(const PressurizerKnobs& devices, double vessel_m3, double largest_kg_per_s,
            double move_pa)
        : pressure_pa_(devices.held_pressure_pa), water_m3_(devices.held_water_volume_m3),
          vessel_m3_(vessel_m3), largest_(largest_kg_per_s), move_pa_(move_pa) {}

    [[nodiscard]] bool active() const { return pressure_pa_ || water_m3_; }

    // Whether solve `tried` of a step, its volumes filled within `tolerance`, holds it or is at the
    // bound that keeps it from doing so. A volume is known no better than `tolerance`, but mostly
    // one more solve brings it closer: a few are spent on that.
    [[nodiscard]] bool met(const Ending& end, const PressurizerTrial& trial, double tolerance,
                           std::size_t tried) const {
        if (!active()) {
            return true;
        }
        // Above 0 more must be let down.
        const double above =
            pressure_pa_ ? (end.pressure_pa - *pressure_pa_) / *pressure_pa_ : above_water(trial);
        constexpr std::size_t closer = 6;
        const double least = pressure_pa_ || tried < closer ? exact : std::max(exact, tolerance);
        return std::abs(above) <= least || (above < 0.0 && end.letdown_kg_per_s <= 0.0) ||
               (above > 0.0 && end.letdown_kg_per_s >= largest_);
    }

    // The end that `vessel` gives, seen from the solved `from`, which fills it to `excess`.
    [[nodiscard]] std::expected<Ending, std::string> next(const Ending& from, double excess,
                                                          double tolerance, const Answer& vessel,
                                                          const Still& still) const {
        if (!active()) {
            const double letdown = from.letdown_kg_per_s;
            return next_pressure(
                       from.pressure_pa, excess, move_pa_, tolerance,
                       [&](double pressure) {
                           return vessel({.pressure_pa = pressure, .letdown_kg_per_s = letdown})
                               .transform(
                                   [](const PressurizerTrial& trial) { return trial.excess; });
                       })
                .transform([letdown](double pressure) {
                    return Ending{.pressure_pa = pressure, .letdown_kg_per_s = letdown};
                });
        }
        if (pressure_pa_) {
            const double pressure =
                std::clamp(*pressure_pa_, from.pressure_pa - move_pa_, from.pressure_pa + move_pa_);
            const auto letdown = still(pressure).and_then([&](double flow) {
                return letdown_that_fills(pressure, std::clamp(flow, 0.0, largest_), tolerance,
                                          vessel);
            });
            if (!letdown || (*letdown > 0.0 && *letdown < largest_)) {
                return letdown.transform([pressure](double flow) {
                    return Ending{.pressure_pa = pressure, .letdown_kg_per_s = flow};
                });
            }
            return pressure_with(from.pressure_pa, tolerance, vessel,
                                 [&](double) { return letdown; });
        }
        return pressure_with(from.pressure_pa, tolerance, vessel, [&](double pressure) {
            return letdown_for(pressure, tolerance, vessel, [this](const auto& trial) {
                return trial.without_water ? -1.0 : above_water(trial);
            });
        });
    }

private:
    static constexpr double exact = 1.0e-10;

    // The water above what is to be held, over the volume of the vessel.
    [[nodiscard]] double above_water(const PressurizerTrial& trial) const {
        return (trial.water_volume_m3 - water_m3_.value_or(0.0)) / vessel_m3_;
    }

    // The letdown between its bounds that brings `above`, which falls with it, to 0, or the bound
    // it lies beyond.
    template <typename Above>
    std::expected<double, std::string> letdown_for(double pressure, double tolerance,
                                                   const Answer& vessel, const Above& above) const {
        const auto at = [&](double letdown) {
            return vessel({.pressure_pa = pressure, .letdown_kg_per_s = letdown}).transform(above);
        };
        const std::expected<double, std::string> none = at(0.0);
        if (!none || *none <= 0.0) {
            return none.transform([](double) { return 0.0; });
        }
        const std::expected<double, std::string> most = at(largest_);
        if (!most || *most >= 0.0) {
            return most.transform([this](double) { return largest_; });
        }
        return close_in(0.0, *none, largest_, *most, tolerance, at);
    }

    // The letdown between its bounds that fills the vessel at `pressure`, or the bound it lies
    // beyond. Water that leaves the vessel empties it, but cold water that enters boiling water
    // takes more steam away than it has volume: the excess is largest at `still`, where nothing
    // surges, and the root is sought from there to the largest letdown, and only then below.
    [[nodiscard]] std::expected<double, std::string>
    letdown_that_fills(double pressure, double still, double tolerance,
                       const Answer& vessel) const {
        const auto at = [&](double letdown) {
            return vessel({.pressure_pa = pressure, .letdown_kg_per_s = letdown})
                .transform([](const PressurizerTrial& trial) {
                    return trial.without_water ? -1.0 : trial.excess;
                });
        };
        const std::expected<double, std::string> none = at(0.0);
        const std::expected<double, std::string> middle = at(still);
        const std::expected<double, std::string> most = at(largest_);
        for (const auto* answer : {&none, &middle, &most}) {
            if (!*answer) {
                return *answer;
            }
        }
        // At rest the vessel is filled just where nothing surges: a root, and no change of sign.
        if (std::abs(*middle) <= tolerance) {
            return still;
        }
        if (*middle > 0.0 && *most <= 0.0) {
            return close_in(still, *middle, largest_, *most, tolerance, at);
        }
        if (still > 0.0 && *none * *middle <= 0.0) {
            return close_in(0.0, *none, still, *middle, tolerance, at);
        }
        return *most > 0.0 ? largest_ : 0.0;
    }

    // The pressure that fills the vessel with the letdown each pressure asks for.
    template <typename Letdown>
    std::expected<Ending, std::string> pressure_with(double from, double tolerance,
                                                     const Answer& vessel,
                                                     const Letdown& letdown) const {
        const auto excess = [&](double pressure) {
            return std::expected<double, std::string>(letdown(pressure)).and_then([&](double flow) {
                return vessel({.pressure_pa = pressure, .letdown_kg_per_s = flow})
                    .transform([](const PressurizerTrial& trial) { return trial.excess; });
            });
        };
        const std::expected<double, std::string> here = excess(from);
        if (!here) {
            return std::unexpected(here.error());
        }
        const std::expected<double, std::string> pressure =
            std::abs(*here) <= tolerance ? here.transform([from](double) { return from; })
                                         : next_pressure(from, *here, move_pa_, tolerance, excess);
        if (!pressure) {
            return std::unexpected(pressure.error());
        }
        return std::expected<double, std::string>(letdown(*pressure)).transform([&](double flow) {
            return Ending{.pressure_pa = *pressure, .letdown_kg_per_s = flow};
        });
    }

    std::optional<double> pressure_pa_;
    std::optional<double> water_m3_;
    double vessel_m3_;
    double largest_;
    double move_pa_;
};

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
    if (start.steam_mass_kg > 0.0 && filled > 1.0 - end_of_range) {
        return "the pressurizer is full of water: " + error;
    }
    return error;
}

std::string megapascal(double pressure_pa) {
    return std::format("{:.3f} MPa", pressure_pa * 1.0e-6);
}

// A search that stays `here` at an end of the range of pressures, in words.
std::optional<std::string> at_end_of_range(const Ending& here, const Ending& next,
                                           const PressurizerTrial& trial, double vessel_m3) {
    if (next.pressure_pa != here.pressure_pa || next.letdown_kg_per_s != here.letdown_kg_per_s) {
        return std::nullopt;
    }
    if (here.pressure_pa == th::envelope_min_pressure_pa()) {
        return std::format("pressurizer: no pressure down to {} fills the vessel",
                           megapascal(here.pressure_pa));
    }
    if (here.pressure_pa == th::envelope_max_pressure_pa) {
        return std::format("the pressure passes {}, up to which the properties of water are known; "
                           "the pressurizer holds {:.1f} % water",
                           megapascal(here.pressure_pa), 100.0 * trial.water_volume_m3 / vessel_m3);
    }
    return std::nullopt;
}

struct Solved {
    Ending end;
    double left_kg = 0.0; // the loop over the step, by the surge, the spray and the letdown
};

// Two solves tell how the loop answers to the pressure, where the answer stands above their errors,
// `least_kg`, and above what another letdown changes: the surge makes up for it only nearly.
void learn_answer(const std::optional<Solved>& before, const Solved& now, double step_s,
                  double least_kg, PressurizedStepMemory& memory) {
    if (!before) {
        return;
    }
    constexpr double letdown_share = 0.1;
    const double pressure_pa = now.end.pressure_pa - before->end.pressure_pa;
    const double letdown_kg =
        step_s * std::abs(now.end.letdown_kg_per_s - before->end.letdown_kg_per_s);
    if (pressure_pa != 0.0 &&
        std::abs(now.left_kg - before->left_kg) >= std::max(least_kg, letdown_share * letdown_kg)) {
        memory.held_back_kg_per_pa = std::max(0.0, (before->left_kg - now.left_kg) / pressure_pa);
    }
}

// What each spray leg gives at a pressure, by the spray valves.
double leg_spray_kg_per_s(const Pressurizer& data, const LoopMesh& mesh,
                          const PressurizerKnobs& devices, double pressure_pa) {
    return mesh.spray_legs.empty() ? 0.0
                                   : spray_kg_per_s(data, devices, pressure_pa) /
                                         static_cast<double>(mesh.spray_legs.size());
}

// The relief tank with what the valves let off in a step that ends with `trial`; unset for a
// pressurizer without one. An error when the vessel may not end so.
std::expected<std::optional<ReliefTankState>, std::string>
tank_after(const Pressurizer& data, const PressurizerState& vessel, const PressurizerTrial& trial,
           double step_s) {
    if (trial.too_hot) {
        return std::unexpected(std::format("pressurizer: its steam is hotter than {} K, up to "
                                           "which the properties of water are known",
                                           th::envelope_max_temperature_k));
    }
    if (!data.relief_tank || !vessel.relief_tank) {
        return std::nullopt;
    }
    auto tank = condense_in_tank(*data.relief_tank, *vessel.relief_tank,
                                 step_s * (trial.relief_kg_per_s + trial.safety_kg_per_s),
                                 trial.valve_heat_j);
    if (!tank) {
        return std::unexpected("relief tank: " + tank.error());
    }
    return *tank;
}

} // namespace

std::vector<double> spray_reference_flow(const LoopNetwork& network, const LoopMesh& mesh,
                                         const LoopUnknowns& steady) {
    const auto count_of = [&network](std::size_t component) {
        return static_cast<double>(network.components[component].count);
    };
    double running = 0.0; // the largest flow through one coolant pump
    double rated = 0.0;   // the same as rated, for a start with all of them at rest
    bool one_turns = false;
    for (std::size_t index = 0; index < mesh.pumps.size(); ++index) {
        const LoopPump& pump = mesh.pumps[index];
        if (pump.drives_core) {
            const Pump& data = std::get<Pump>(network.components[pump.component].data);
            running =
                std::max(running, steady.flow_kg_per_s[pump.junction] / count_of(pump.component));
            rated = std::max(rated, data.rated_density_kg_per_m3 * data.rated_flow_m3_per_s);
            one_turns = one_turns || steady.relative_speed[index] > 0.0;
        }
    }
    running = one_turns ? running : rated;
    NTS_ASSERT(mesh.spray_legs.empty() || running > 0.0, "the core's circuit has a coolant pump");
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
    const double largest_letdown =
        network.charging ? network.charging->largest_letdown_kg_per_s.value_or(0.0) : 0.0;
    const Holding holding(devices, data->volume_m3, largest_letdown,
                          vessel.steam_mass_kg > 0.0 ? largest_move_pa : largest_full_move_pa);
    if (holding.active()) {
        NTS_ASSERT(largest_letdown > 0.0, "a letdown that holds something has a largest flow");
        knobs.charging.letdown_kg_per_s =
            std::clamp(memory.letdown_kg_per_s.value_or(
                           charged_water(network, mesh, knobs.charging).entering_kg_per_s),
                       0.0, largest_letdown);
    }
    std::size_t iterations = 0;
    std::size_t core_solves = 0;
    std::optional<Solved> before;
    bool emptied = false; // at the last pressure, or at any that a letdown was to hold
    const auto failed = [&](const std::string& error) {
        return std::unexpected(explained(*data, vessel, emptied, error));
    };
    for (std::size_t tried = 1; tried <= pressure_limit; ++tried) {
        const double pressure = knobs.system_pressure_pa;
        knobs.spray.leg_kg_per_s = leg_spray_kg_per_s(*data, mesh, devices, pressure);
        std::expected<LoopStep, std::string> loop =
            advance_loop(network, mesh, start, knobs, step_s, core, memory.loop, loop_tolerance);
        if (!loop) {
            return failed(loop.error());
        }
        iterations += loop->iterations;
        core_solves += loop->core_solves;
        std::expected<PressurizerTrial, std::string> trial = try_pressure(
            *data, vessel, devices,
            {.surge_kg_per_s = loop->surge_flow_kg_per_s,
             .surge_w = loop->surge_enthalpy_w,
             .spray_kg_per_s = loop->spray_flow_kg_per_s + loop->charged.sprayed_kg_per_s,
             .spray_w = loop->spray_enthalpy_w + auxiliary_w(*loop)},
            pressure, step_s);
        if (!trial) {
            return failed("pressurizer: " + trial.error());
        }
        const Ending here{.pressure_pa = pressure,
                          .letdown_kg_per_s = loop->charged.letdown_kg_per_s};
        if (std::abs(trial->excess) <= excess_tolerance &&
            holding.met(here, *trial, excess_tolerance, tried)) {
            auto tank = tank_after(*data, vessel, *trial, step_s);
            if (!tank) {
                return failed(tank.error());
            }
            memory.pressure_pa = pressure;
            memory.letdown_kg_per_s = knobs.charging.letdown_kg_per_s;
            trial->end.relief_tank = *tank;
            loop->iterations = iterations;
            loop->core_solves = core_solves;
            return PressurizedStep{.loop = std::move(*loop), .vessel = *trial, .pressures = tried};
        }

        const Solved now{.end = here,
                         .left_kg =
                             step_s * (loop->surge_flow_kg_per_s + loop->spray_flow_kg_per_s +
                                       (holding.active() ? here.letdown_kg_per_s : 0.0))};
        learn_answer(before, now, step_s,
                     100.0 * loop_tolerance * knobs.core_flow_kg_per_s * step_s, memory);
        before = now;
        emptied = trial->without_water || (emptied && holding.active());
        const SurgeModel surge(mesh, *data, vessel, devices, knobs, *loop,
                               memory.held_back_kg_per_pa / step_s);
        const auto answer = [&](const Ending& end) {
            return surge.at(end).and_then([&](const PressurizerInflow& inflow) {
                return try_pressure(*data, vessel, devices, inflow, end.pressure_pa, step_s);
            });
        };
        const auto still = [&surge](double at) {
            return surge.at({.pressure_pa = at, .letdown_kg_per_s = 0.0})
                .transform([](const PressurizerInflow& inflow) { return inflow.surge_kg_per_s; });
        };
        const double model_tolerance = 0.01 * excess_tolerance;
        const std::expected<Ending, std::string> next =
            holding.next(here, trial->excess, model_tolerance, answer, still);
        if (!next) {
            return failed("pressurizer: " + next.error());
        }
        if (const auto stuck = at_end_of_range(here, *next, *trial, data->volume_m3)) {
            return failed(*stuck);
        }
        knobs.system_pressure_pa = next->pressure_pa;
        if (holding.active()) {
            knobs.charging.letdown_kg_per_s = next->letdown_kg_per_s;
        }
    }
    return failed(std::format("pressurizer: no pressure found after {} solves of the "
                              "loop, the last at {}",
                              pressure_limit, megapascal(knobs.system_pressure_pa)));
}

} // namespace nts::plant
