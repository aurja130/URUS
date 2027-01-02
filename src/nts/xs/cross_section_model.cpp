// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/xs/cross_section_model.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/reflector_faces.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace nts {
namespace {

// The quantities of each energy group, group 0 first.
constexpr std::array<Quantity, energy_group_count> diffusion_quantities{Quantity::d1, Quantity::d2};
constexpr std::array<Quantity, energy_group_count> absorption_quantities{Quantity::sigma_a1,
                                                                         Quantity::sigma_a2};
constexpr std::array<Quantity, energy_group_count> nu_fission_quantities{Quantity::nu_sigma_f1,
                                                                         Quantity::nu_sigma_f2};
constexpr std::array<Quantity, energy_group_count> kappa_fission_quantities{
    Quantity::kappa_sigma_f1, Quantity::kappa_sigma_f2};
constexpr std::array<Quantity, energy_group_count> inverse_velocity_quantities{Quantity::inv_v1,
                                                                               Quantity::inv_v2};
constexpr std::array<Quantity, energy_group_count> fission_quantities{Quantity::sigma_f1,
                                                                      Quantity::sigma_f2};

// A state lies in one interval of each axis, so at most 2^state_axis_count corners
// (TM Eq. (7.2)).
constexpr std::size_t max_corners = std::size_t{1} << state_axis_count;

// The value of `axis` in a node state.
double state_value(const NodeState& state, StateAxis axis) {
    switch (axis) {
    case StateAxis::fuel_temperature:
        return state.doppler_temperature_k;
    case StateAxis::moderator_density:
        return state.moderator_density_kg_m3;
    case StateAxis::moderator_temperature:
        return state.moderator_temperature_k;
    case StateAxis::boron:
        return state.boron_ppm;
    }
    NTS_ASSERT(false, "unknown state axis");
    return 0.0;
}

// The interpolation coordinate of a value on `axis`: √T_D on the fuel temperature axis and the
// value itself on the others (TM §7.2). Values are positive where the square root is taken.
double coordinate(StateAxis axis, double value) {
    return axis == StateAxis::fuel_temperature ? std::sqrt(value) : value;
}

// The weights of the two points of one axis that bracket a state value (TM Eq. (7.2)). Both
// indices name the same point when the value is clamped or the axis has a single point, and
// then one weight is zero.
struct AxisWeights {
    std::array<std::size_t, 2> point{};
    std::array<double, 2> weight{};
    ClampSide side = ClampSide::none;
};

AxisWeights axis_weights(const AxisPoints& axis, double value) {
    const std::vector<double>& points = axis.points;
    NTS_ASSERT(!points.empty(), "a state axis has at least one point");
    NTS_ASSERT(!std::isnan(value), "a node state value is a number");
    const std::size_t last = points.size() - 1;
    if (std::isless(value, points.front())) {
        return {.point = {0, 0}, .weight = {1.0, 0.0}, .side = ClampSide::below};
    }
    if (std::isgreater(value, points.back())) {
        return {.point = {last, last}, .weight = {0.0, 1.0}, .side = ClampSide::above};
    }
    if (last == 0) {
        return {.point = {0, 0}, .weight = {1.0, 0.0}, .side = ClampSide::none};
    }
    // points.front() <= value <= points.back() and the points are strictly ascending, so the
    // first point above value has index 1 or more; the last interval closes on the last point.
    const auto first_above = std::ranges::upper_bound(points, value);
    const std::size_t upper = static_cast<std::size_t>(first_above - points.begin());
    const std::size_t lower = std::min(upper, last) - 1;
    const double lower_coordinate = coordinate(axis.axis, points[lower]);
    const double width = coordinate(axis.axis, points[lower + 1]) - lower_coordinate;
    // Distinct points can share a coordinate after the square root rounds; such an interval has
    // no width, and its value is weighted to the lower point.
    const double t = width > 0.0 ? (coordinate(axis.axis, value) - lower_coordinate) / width : 0.0;
    return {.point = {lower, lower + 1}, .weight = {1.0 - t, t}, .side = ClampSide::none};
}

// One corner of the box around a state: a state index of the composition set and its weight.
struct Corner {
    std::size_t state = 0;
    double weight = 0.0;
};

// The corners of nonzero weight.
struct Corners {
    std::array<Corner, max_corners> corner{};
    std::size_t count = 0;
};

// The multilinear corners of a state over the axes of `set` (TM Eq. (7.2)); the state index is
// row-major with the last axis fastest.
Corners corners_of(const CompositionSet& set, const std::array<AxisWeights, state_axis_count>& w) {
    Corners corners;
    const std::size_t axis_count = set.axes.size();
    for (std::size_t mask = 0; mask < (std::size_t{1} << axis_count); ++mask) {
        Corner corner{.state = 0, .weight = 1.0};
        for (std::size_t a = 0; a < axis_count; ++a) {
            const std::size_t end = (mask >> a) & std::size_t{1};
            const std::size_t point_count = set.axes[a].points.size();
            corner.state = (corner.state * point_count) + w[a].point[end];
            corner.weight *= w[a].weight[end];
        }
        if (corner.weight > 0.0) {
            corners.corner[corners.count] = corner;
            ++corners.count;
        }
    }
    return corners;
}

// The index of one entry of a composition set (contract §3.3 layout).
std::size_t entry_index(const CompositionSet& set, std::size_t composition, std::size_t state,
                        std::size_t components, std::size_t component) {
    return (((composition * set.state_count) + state) * components) + component;
}

// The table of a quantity that a composition set holds; the reader guarantees the table of every
// quantity the model uses.
const QuantityTable& required_table(const CompositionSet& set, Quantity quantity) {
    const QuantityTable* table = set.find(quantity);
    NTS_ASSERT(table != nullptr, "a required quantity is in the composition set");
    return *table;
}

// The multilinear combination of one component of a quantity at the corners (TM Eq. (7.2)).
double combine(const CompositionSet& set, Quantity quantity, std::size_t composition,
               std::size_t component, const Corners& corners) {
    const QuantityTable& table = required_table(set, quantity);
    const std::size_t components = table.components;
    double sum = 0.0;
    for (std::size_t i = 0; i < corners.count; ++i) {
        const Corner& corner = corners.corner[i];
        const std::size_t entry =
            entry_index(set, composition, corner.state, components, component);
        sum += corner.weight * table.value[entry];
    }
    return sum;
}

// The interpolated 1/(3D_g) of one group (TM §7.1): the table holds D, and 1/(3D) is the quantity
// that is interpolated over the corners (TM Eq. (7.2)) before D is recovered from it.
double interpolated_inverse_diffusion(const CompositionSet& set, Quantity quantity,
                                      std::size_t composition, const Corners& corners) {
    const QuantityTable& table = required_table(set, quantity);
    double inverse_sum = 0.0;
    for (std::size_t i = 0; i < corners.count; ++i) {
        const Corner& corner = corners.corner[i];
        const std::size_t entry = entry_index(set, composition, corner.state, 1, 0);
        inverse_sum += corner.weight / (3.0 * table.value[entry]);
    }
    NTS_ASSERT(inverse_sum > 0.0, "the corner weights and the diffusion coefficients are positive");
    return inverse_sum;
}

// Fills every field of one node from the corners of its state (TM §7.1, §7.2); the interpolated
// 1/(3D_g) is kept for the mixing of rodded nodes (TM Eq. (8.2)).
void fill_cross_sections(const CompositionSet& set, std::size_t composition, const Corners& corners,
                         NodeCrossSections& node,
                         std::array<double, energy_group_count>& inverse_three_diffusion) {
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        inverse_three_diffusion[g] =
            interpolated_inverse_diffusion(set, diffusion_quantities[g], composition, corners);
        node.diffusion_cm[g] = 1.0 / (3.0 * inverse_three_diffusion[g]);
        node.absorption_per_cm[g] = combine(set, absorption_quantities[g], composition, 0, corners);
        node.nu_fission_per_cm[g] = combine(set, nu_fission_quantities[g], composition, 0, corners);
        node.kappa_fission_j_per_cm[g] =
            combine(set, kappa_fission_quantities[g], composition, 0, corners);
        node.inverse_velocity_s_per_cm[g] =
            combine(set, inverse_velocity_quantities[g], composition, 0, corners);
    }
    // TM Eq. (3.5): the effective down-scatter is stored; Σ_21 is not used by the model.
    node.down_scatter_per_cm = combine(set, Quantity::sigma_s12, composition, 0, corners);
    node.removal_per_cm[0] = node.absorption_per_cm[0] + node.down_scatter_per_cm;
    node.removal_per_cm[1] = node.absorption_per_cm[1];
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        node.delayed_fraction[k] = combine(set, Quantity::beta, composition, k, corners);
        node.decay_constant_per_s[k] = combine(set, Quantity::lambda, composition, k, corners);
    }
    node.discontinuity_factor.fill(1.0);
    if (set.find(Quantity::discontinuity_factor) != nullptr) {
        for (std::size_t c = 0; c < face_count * energy_group_count; ++c) {
            node.discontinuity_factor[c] =
                combine(set, Quantity::discontinuity_factor, composition, c, corners);
        }
    }
    if (set.find(Quantity::discontinuity_matrix) != nullptr) {
        constexpr std::size_t per_face = energy_group_count * energy_group_count;
        const auto element = [&](std::size_t face, std::size_t row, std::size_t column) {
            return combine(set, Quantity::discontinuity_matrix, composition,
                           (face * per_face) + (row * energy_group_count) + column, corners);
        };
        for (std::size_t face = 0; face < face_count; ++face) {
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                node.discontinuity_factor[(face * energy_group_count) + g] = element(face, g, g);
            }
            node.thermal_factor_from_fast[face] = element(face, 1, 0);
        }
    }
    // Σ_f is optional for both groups together; a lone table is not used.
    if (set.find(Quantity::sigma_f1) != nullptr && set.find(Quantity::sigma_f2) != nullptr) {
        std::array<double, energy_group_count> fission{};
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            fission[g] = combine(set, fission_quantities[g], composition, 0, corners);
        }
        node.fission_per_cm = fission;
    }
}

// The poison data of a composition at the corners (TM §10.1, §10.4): σ^Xe_ag and σ^Sm_ag like
// every quantity, and the yields when the set holds them.
PoisonData poison_at(const CompositionSet& set, std::size_t composition, const Corners& corners) {
    NTS_ASSERT(set.find(Quantity::sigma_a_Xe135) != nullptr,
               "a poison composition set holds sigma_a_Xe135");
    NTS_ASSERT(set.find(Quantity::sigma_a_Sm149) != nullptr,
               "a poison composition set holds sigma_a_Sm149");
    PoisonData poison;
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        poison.xenon_absorption_cm2[g] =
            combine(set, Quantity::sigma_a_Xe135, composition, g, corners);
        poison.samarium_absorption_cm2[g] =
            combine(set, Quantity::sigma_a_Sm149, composition, g, corners);
    }
    if (set.find(Quantity::fission_yield) != nullptr) {
        std::array<double, 3> yield{};
        for (std::size_t c = 0; c < yield.size(); ++c) {
            yield[c] = combine(set, Quantity::fission_yield, composition, c, corners);
        }
        poison.fission_yield = yield;
    }
    return poison;
}

// The corrected cross sections of a node in the order of the library's coefficients.
std::array<double, corrected_count> corrected_values(const NodeCrossSections& node) {
    return {node.absorption_per_cm[0], node.absorption_per_cm[1], node.down_scatter_per_cm,
            node.nu_fission_per_cm[0], node.nu_fission_per_cm[1]};
}

// The correction data of a composition at the corners (TM Eq. (7.6)), from its cross sections
// there.
NeighbourData neighbour_at(const CompositionSet& set, std::size_t composition,
                           const Corners& corners, const NodeCrossSections& node) {
    NeighbourData data;
    data.lattice_per_cm = corrected_values(node);
    std::array<double, neighbour_rows> value{};
    std::ranges::copy(data.lattice_per_cm, value.begin());
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        value[corrected_count + g] = node.kappa_fission_j_per_cm[g];
        value[corrected_count + energy_group_count + g] =
            node.fission_per_cm ? (*node.fission_per_cm)[g] : 0.0;
    }
    const bool slopes = set.find(Quantity::flux_slope_coefficient) != nullptr;
    for (std::size_t x = 0; x < neighbour_rows; ++x) {
        // κΣ_fg and Σ_fg take the coefficients of νΣ_fg.
        const std::size_t row = x < corrected_count ? x : 3 + corrected_group[x];
        for (std::size_t c = 0; c < 2; ++c) {
            data.per_leakage[x][c] = value[x] * combine(set, Quantity::leakage_coefficient,
                                                        composition, (row * 2) + c, corners);
            if (slopes) {
                data.per_flux_slope[x][c] =
                    value[x] * combine(set, Quantity::flux_slope_coefficient, composition,
                                       (row * 2) + c, corners);
            }
        }
    }
    return data;
}

// The corners of `state` in `set` and the axes it clamps (TM §7.2).
struct StateCorners {
    Corners corners;
    StateClamps clamps{};
};

StateCorners state_corners(const CompositionSet& set, const NodeState& state) {
    NTS_ASSERT(set.axes.size() <= state_axis_count, "a composition set has at most four axes");
    std::array<AxisWeights, state_axis_count> weights{};
    StateCorners result;
    for (std::size_t a = 0; a < set.axes.size(); ++a) {
        weights[a] = axis_weights(set.axes[a], state_value(state, set.axes[a].axis));
        result.clamps[static_cast<std::size_t>(set.axes[a].axis)] = weights[a].side;
    }
    result.corners = corners_of(set, weights);
    return result;
}

// Counts the clamped axes of one node into the totals (TM §7.2).
void count_clamps(const StateClamps& clamps, ClampCounts& totals) {
    for (std::size_t a = 0; a < state_axis_count; ++a) {
        if (clamps[a] == ClampSide::below) {
            ++totals[a][0];
        } else if (clamps[a] == ClampSide::above) {
            ++totals[a][1];
        }
    }
}

} // namespace

std::vector<double> interpolate_quantity(const CompositionSet& set, Quantity quantity,
                                         std::size_t composition, const NodeState& state) {
    const QuantityTable* table = set.find(quantity);
    if (table == nullptr) {
        return {};
    }
    const auto [corners, clamps] = state_corners(set, state);
    std::vector<double> values(table->components);
    for (std::size_t component = 0; component < values.size(); ++component) {
        values[component] = combine(set, quantity, composition, component, corners);
    }
    return values;
}

InterpolatedComposition interpolate_composition(const CompositionSet& set, std::size_t composition,
                                                const NodeState& state) {
    return interpolate_composition(set, composition, state, PoisonOption::none);
}

InterpolatedComposition interpolate_composition(const CompositionSet& set, std::size_t composition,
                                                const NodeState& state, PoisonOption poisons) {
    NTS_ASSERT(composition < set.composition_count(), "the composition is in the set");
    const auto [corners, clamps] = state_corners(set, state);
    InterpolatedComposition result;
    result.clamps = clamps;
    fill_cross_sections(set, composition, corners, result.cross_sections,
                        result.inverse_three_diffusion_per_cm);
    if (poisons != PoisonOption::none) {
        result.cross_sections.poison = poison_at(set, composition, corners);
    }
    return result;
}

namespace {

// One composition taking part in a rodded node (TM Eq. (8.2)): its data at the node state and
// its weight per energy group.
struct Participant {
    InterpolatedComposition data;
    std::array<double, energy_group_count> weight{};
};

// The library composition input composition `input` is bound to (contract §5).
const BoundComposition& bound_composition(const Problem& problem, std::size_t input) {
    NTS_ASSERT(input < problem.compositions.size(), "the input composition is bound");
    const BoundComposition& bound = problem.compositions[input];
    NTS_ASSERT(bound.set < problem.library.composition_sets.size(), "the set is in the library");
    return bound;
}

// The data of input composition `input` at `state`; in a transient its β_k times the composition's
// delayed-fraction ratio (TM §9.3).
InterpolatedComposition interpolate_input(const Problem& problem, std::size_t input,
                                          const NodeState& state) {
    const BoundComposition& bound = bound_composition(problem, input);
    const CompositionSet& set = problem.library.composition_sets[bound.set];
    InterpolatedComposition data =
        interpolate_composition(set, bound.composition, state, problem.input.xenon_samarium);
    if (problem.input.solver_options.neighbour_correction &&
        set.find(Quantity::leakage_coefficient) != nullptr) {
        data.cross_sections.neighbour = neighbour_at(
            set, bound.composition, state_corners(set, state).corners, data.cross_sections);
    }
    if (!problem.delayed_fraction_ratio.empty()) {
        for (double& fraction : data.cross_sections.delayed_fraction) {
            fraction *= problem.delayed_fraction_ratio[input];
        }
    }
    return data;
}

// Gives `node` the library albedo of input composition `input` at `state` (TM §4.2), linear in α_g.
// An axis it clamps is a clamped axis of the node, also when a rod keeps that composition out of
// the node's cross sections (contract §6a).
void add_library_albedo(const Problem& problem, std::size_t input, const NodeState& state,
                        InterpolatedComposition& node) {
    const BoundComposition& bound = bound_composition(problem, input);
    const CompositionSet& set = problem.library.composition_sets[bound.set];
    const auto [corners, clamps] = state_corners(set, state);
    std::array<double, energy_group_count> albedo{};
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        albedo[g] = combine(set, Quantity::albedo, bound.composition, g, corners);
    }
    node.cross_sections.library_albedo = albedo;
    for (std::size_t a = 0; a < state_axis_count; ++a) {
        if (node.clamps[a] == ClampSide::none) {
            node.clamps[a] = clamps[a];
        }
    }
}

// The compositions taking part in a node (TM Eq. (8.2); contract §6a): the unrodded composition
// with u_g = max(0, 1 - Σ_a w_{a,g}) when some u_g is positive, then each acting zone with a
// positive weight in either group, in zone order.
std::vector<Participant> participants_of(const Problem& problem, std::size_t input,
                                         const NodeRods& rods, const NodeState& state) {
    std::vector<Participant> participants;
    participants.reserve(rods.zones.size() + 1);
    std::array<double, energy_group_count> unrodded{};
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        unrodded[g] = unrodded_weight(rods, g);
    }
    if (unrodded[0] > 0.0 || unrodded[1] > 0.0) {
        participants.push_back(
            {.data = interpolate_input(problem, input, state), .weight = unrodded});
    }
    for (const ZoneWeight& zone : rods.zones) {
        const bool acting = zone.rodded_composition >= 0;
        const bool weighted = zone.flux_weight[0] > 0.0 || zone.flux_weight[1] > 0.0;
        if (acting && weighted) {
            const auto rodded = static_cast<std::size_t>(zone.rodded_composition);
            participants.push_back(
                {.data = interpolate_input(problem, rodded, state), .weight = zone.flux_weight});
        }
    }
    return participants;
}

// The materials of a partly rodded node, each with the data of its composition.
TipNode tip_of(const Problem& problem, std::size_t input, const NodeRods& rods,
               const NodeState& state) {
    TipNode tip{.node = rods.node,
                .zone_count = rods.zones.size(),
                .segments = rods.segments,
                .materials = {}};
    tip.materials.reserve(tip.segments.size());
    for (const RodSegment& segment : tip.segments) {
        const std::size_t composition =
            segment.zone < 0
                ? input
                : static_cast<std::size_t>(
                      rods.zones[static_cast<std::size_t>(segment.zone)].rodded_composition);
        tip.materials.push_back(interpolate_input(problem, composition, state).cross_sections);
    }
    return tip;
}

// The sum of the participants' values of one quantity, weighted by the weight of `group` and
// summed in participant order (TM Eq. (8.2)).
template <typename Value>
double mix(const std::vector<Participant>& participants, std::size_t group, Value value) {
    double sum = 0.0;
    for (const Participant& participant : participants) {
        sum += participant.weight[group] * value(participant);
    }
    return sum;
}

// The correction data of a rodded node (TM §7.6): every participant brings its own, one without
// coefficients is not corrected; `node` holds the mixed cross sections.
std::optional<NeighbourData> mix_neighbour(const std::vector<Participant>& participants,
                                           const NodeCrossSections& node) {
    if (std::ranges::none_of(participants, [](const Participant& p) {
            return p.data.cross_sections.neighbour.has_value();
        })) {
        return std::nullopt;
    }
    NeighbourData data;
    data.lattice_per_cm = corrected_values(node);
    for (const Participant& participant : participants) {
        const std::optional<NeighbourData>& given = participant.data.cross_sections.neighbour;
        const NeighbourData own = given.value_or(NeighbourData{});
        for (std::size_t x = 0; x < neighbour_rows; ++x) {
            const double weight = participant.weight[corrected_group[x]];
            for (std::size_t c = 0; c < 2; ++c) {
                data.per_leakage[x][c] += weight * own.per_leakage[x][c];
                data.per_flux_slope[x][c] += weight * own.per_flux_slope[x][c];
            }
        }
    }
    return data;
}

// The data of a rodded node (TM Eq. (8.2)). A single participant is taken unchanged. Otherwise
// Σ_a, νΣ_f, κΣ_f, 1/v, Σ_f and the discontinuity factors are mixed with the weight of their
// group, a factor matrix's F_21 with w_{a,2}, Σ_12 with w_{a,1}, β_k and λ_k with w_{a,2}, and
// 1/(3D) is mixed before D is formed.
// The poison data are mixed with the same weights (σ^X_ag with w_{a,g}, yields with w_{a,2}),
// each only when every participant has it. Removal is formed after mixing, without poisons.
InterpolatedComposition mix_participants(const std::vector<Participant>& participants) {
    NTS_ASSERT(!participants.empty(), "a rodded node has a composition taking part");
    if (participants.size() == 1) {
        return participants.front().data;
    }
    InterpolatedComposition mixed;
    NodeCrossSections& node = mixed.cross_sections;
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        mixed.inverse_three_diffusion_per_cm[g] = mix(participants, g, [g](const Participant& p) {
            return p.data.inverse_three_diffusion_per_cm[g];
        });
        NTS_ASSERT(mixed.inverse_three_diffusion_per_cm[g] > 0.0, "the mixed 1/(3D) is positive");
        node.diffusion_cm[g] = 1.0 / (3.0 * mixed.inverse_three_diffusion_per_cm[g]);
        node.absorption_per_cm[g] = mix(participants, g, [g](const Participant& p) {
            return p.data.cross_sections.absorption_per_cm[g];
        });
        node.nu_fission_per_cm[g] = mix(participants, g, [g](const Participant& p) {
            return p.data.cross_sections.nu_fission_per_cm[g];
        });
        node.kappa_fission_j_per_cm[g] = mix(participants, g, [g](const Participant& p) {
            return p.data.cross_sections.kappa_fission_j_per_cm[g];
        });
        node.inverse_velocity_s_per_cm[g] = mix(participants, g, [g](const Participant& p) {
            return p.data.cross_sections.inverse_velocity_s_per_cm[g];
        });
    }
    node.down_scatter_per_cm = mix(participants, 0, [](const Participant& p) {
        return p.data.cross_sections.down_scatter_per_cm;
    });
    // TM Eq. (3.5) and fill_cross_sections: the removal is formed from the mixed data.
    node.removal_per_cm[0] = node.absorption_per_cm[0] + node.down_scatter_per_cm;
    node.removal_per_cm[1] = node.absorption_per_cm[1];
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        node.delayed_fraction[k] = mix(participants, 1, [k](const Participant& p) {
            return p.data.cross_sections.delayed_fraction[k];
        });
        node.decay_constant_per_s[k] = mix(participants, 1, [k](const Participant& p) {
            return p.data.cross_sections.decay_constant_per_s[k];
        });
    }
    for (std::size_t c = 0; c < face_count * energy_group_count; ++c) {
        node.discontinuity_factor[c] =
            mix(participants, c % energy_group_count, [c](const Participant& p) {
                return p.data.cross_sections.discontinuity_factor[c];
            });
    }
    for (std::size_t face = 0; face < face_count; ++face) {
        node.thermal_factor_from_fast[face] = mix(participants, 1, [face](const Participant& p) {
            return p.data.cross_sections.thermal_factor_from_fast[face];
        });
    }
    // Σ_f is mixed only when every participant has it (contract §5).
    const bool fission_everywhere = std::ranges::all_of(participants, [](const Participant& p) {
        return p.data.cross_sections.fission_per_cm.has_value();
    });
    if (fission_everywhere) {
        std::array<double, energy_group_count> fission{};
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            fission[g] = mix(participants, g, [g](const Participant& p) {
                return (*p.data.cross_sections.fission_per_cm)[g];
            });
        }
        node.fission_per_cm = fission;
    }
    // The poison data is mixed only when every participant has it (TM §8.2): σ^X_ag with the
    // weight of group g, and the yields with the weight of group 2 like β and λ.
    const bool poison_everywhere = std::ranges::all_of(participants, [](const Participant& p) {
        return p.data.cross_sections.poison.has_value();
    });
    if (poison_everywhere) {
        PoisonData poison;
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            poison.xenon_absorption_cm2[g] = mix(participants, g, [g](const Participant& p) {
                return p.data.cross_sections.poison->xenon_absorption_cm2[g];
            });
            poison.samarium_absorption_cm2[g] = mix(participants, g, [g](const Participant& p) {
                return p.data.cross_sections.poison->samarium_absorption_cm2[g];
            });
        }
        const bool yields_everywhere = std::ranges::all_of(participants, [](const Participant& p) {
            return p.data.cross_sections.poison->fission_yield.has_value();
        });
        if (yields_everywhere) {
            std::array<double, 3> yield{};
            for (std::size_t c = 0; c < yield.size(); ++c) {
                yield[c] = mix(participants, 1, [c](const Participant& p) {
                    return (*p.data.cross_sections.poison->fission_yield)[c];
                });
            }
            poison.fission_yield = yield;
        }
        node.poison = poison;
    }
    node.neighbour = mix_neighbour(participants, node);
    // A clamped axis of the node is clamped for the first participant that clamps it.
    for (const Participant& participant : participants) {
        for (std::size_t a = 0; a < state_axis_count; ++a) {
            if (mixed.clamps[a] == ClampSide::none) {
                mixed.clamps[a] = participant.data.clamps[a];
            }
        }
    }
    return mixed;
}

} // namespace

CrossSectionField evaluate_cross_sections(const Problem& problem,
                                          std::span<const NodeState> node_states) {
    return evaluate_cross_sections(problem, node_states,
                                   problem.input.control_signals.rod_bank_position);
}

CrossSectionField evaluate_cross_sections(const Problem& problem,
                                          std::span<const NodeState> node_states,
                                          std::span<const double> rod_bank_position,
                                          std::span<const TipShape> shapes) {
    const ReactorDescription& reactor = problem.input.reactor;
    NTS_ASSERT(node_states.size() == reactor.node_count(), "there is one node state per node");
    // The rod weights at the bank positions (TM §8.1, §8.2); none without rod banks.
    RodWeights rods;
    if (!problem.input.rod_banks.empty()) {
        rods = rod_weights(reactor, problem.input.rod_banks, rod_bank_position, shapes);
    }
    std::size_t next_rod_node = 0; // rods.nodes is in node order
    const auto is_library = [](const BoundaryCondition& condition) {
        return condition.kind == BoundaryKind::library;
    };
    const bool library_faces =
        is_library(reactor.exterior) || std::ranges::any_of(reactor.bounding_faces, is_library);

    const FuelOutline outline(problem);

    CrossSectionField field;
    field.nodes.reserve(reactor.node_count());
    field.clamps.reserve(reactor.node_count());
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        NTS_ASSERT(reactor.composition_map[position] >= 0, "a node position holds a composition");
        const auto input = static_cast<std::size_t>(reactor.composition_map[position]);
        InterpolatedComposition interpolated;
        if (next_rod_node < rods.nodes.size() && rods.nodes[next_rod_node].node == node) {
            const NodeRods& own = rods.nodes[next_rod_node];
            interpolated =
                mix_participants(participants_of(problem, input, own, node_states[node]));
            if (own.partly_rodded && problem.input.solver_options.cusping_correction) {
                field.tips.push_back(tip_of(problem, input, own, node_states[node]));
            }
            ++next_rod_node;
        } else {
            interpolated = interpolate_input(problem, input, node_states[node]);
        }
        if (library_faces && has_library_face(reactor, node)) {
            add_library_albedo(problem, input, node_states[node], interpolated);
        }
        if (outline.any()) {
            outline.apply(position, interpolated.cross_sections);
        }
        field.nodes.push_back(interpolated.cross_sections);
        field.clamps.push_back(interpolated.clamps);
        count_clamps(interpolated.clamps, field.clamp_counts);
    }
    return field;
}

CrossSectionField evaluate_cross_sections(const Problem& problem) {
    return evaluate_cross_sections(problem, problem.input.operating_state.node_states);
}

} // namespace nts
