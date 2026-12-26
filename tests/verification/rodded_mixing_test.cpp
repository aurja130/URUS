// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Verification benchmark "Rodded mixing limits" (TM §8.1, §8.2 Evaluation [OURS]; problem input
// contract §6a; milestone 2 plan §5).
//
// Reference. (1) At ζ = 0 and at ζ = 1 a node takes one composition, so its data are the
// unrodded and the rodded composition's data bit for bit. (2) A flat flux at half insertion has
// half of the cross-section difference (TM Appendix C item 5): w = ζ = 1/2 with α = 1. (3) With
// α ≠ 1, w = α ζ, so at ζ = 1/2 the weights are α/2 and the convex form (8.2) gives
// u_g X^U + (α_g/2) X^R with u_g = 1 - α_g/2, which is written out by hand here. (4) Every
// quantity of TM §8.2 is mixed with the weight of its group: Σ_12 with w_{a,1}, β_k and λ_k with
// w_{a,2}, 1/(3D) before D is formed, the six faces' discontinuity factors per group.
//
// Tolerance. 1e-14 relative for the mixed entries, as the expected values are sums of at most
// three products of positive numbers. The limits are compared bit for bit.

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace {

using nts::BoundComposition;
using nts::CompositionSet;
using nts::NodalLibrary;
using nts::NodeCrossSections;
using nts::NodeState;
using nts::Problem;
using nts::Quantity;
using nts::QuantityTable;
using nts::ReactorDescription;
using nts::RodBank;

constexpr std::size_t group_count = nts::energy_group_count;
constexpr std::size_t delayed_count = nts::delayed_group_count;
constexpr std::size_t face_components = nts::face_count * nts::energy_group_count;
constexpr double relative_tolerance = 1.0e-14;

// The input compositions of the problems: the unrodded fuel and the two absorbers that the rods
// make of it. Input 2 is the absorber B, which the zones of the tests never make of anything.
constexpr std::size_t fuel_input = 0;
constexpr std::size_t absorber_a_input = 1;
constexpr std::size_t absorber_b_input = 2;

constexpr std::array<Quantity, group_count> diffusion_quantities{Quantity::d1, Quantity::d2};
constexpr std::array<Quantity, group_count> absorption_quantities{Quantity::sigma_a1,
                                                                  Quantity::sigma_a2};
constexpr std::array<Quantity, group_count> nu_fission_quantities{Quantity::nu_sigma_f1,
                                                                  Quantity::nu_sigma_f2};
constexpr std::array<Quantity, group_count> kappa_fission_quantities{Quantity::kappa_sigma_f1,
                                                                     Quantity::kappa_sigma_f2};
constexpr std::array<Quantity, group_count> inverse_velocity_quantities{Quantity::inv_v1,
                                                                        Quantity::inv_v2};
constexpr std::array<Quantity, group_count> fission_quantities{Quantity::sigma_f1,
                                                               Quantity::sigma_f2};

// The table value of every quantity: a base value scaled by the input and by the component, so
// that no two inputs and no two components agree.
double base_value(Quantity quantity) {
    switch (quantity) {
    case Quantity::d1:
        return 1.4;
    case Quantity::d2:
        return 0.45;
    case Quantity::sigma_a1:
        return 0.011;
    case Quantity::sigma_a2:
        return 0.085;
    case Quantity::sigma_s12:
        return 0.017;
    case Quantity::nu_sigma_f1:
        return 0.0065;
    case Quantity::nu_sigma_f2:
        return 0.14;
    case Quantity::kappa_sigma_f1:
        return 2.0e-12;
    case Quantity::kappa_sigma_f2:
        return 3.2e-11;
    case Quantity::sigma_f1:
        return 0.0042;
    case Quantity::sigma_f2:
        return 0.075;
    case Quantity::inv_v1:
        return 1.0e-7;
    case Quantity::inv_v2:
        return 4.0e-6;
    case Quantity::beta:
        return 8.0e-4;
    case Quantity::lambda:
        return 0.05;
    case Quantity::discontinuity_factor:
        return 0.85;
    case Quantity::sigma_a_Xe135:
        return 2.6e-18;
    case Quantity::sigma_a_Sm149:
        return 4.0e-20;
    case Quantity::fission_yield:
        return 0.06;
    default:
        return 0.0;
    }
}

std::size_t components_of(Quantity quantity) {
    switch (quantity) {
    case Quantity::beta:
    case Quantity::lambda:
        return delayed_count;
    case Quantity::discontinuity_factor:
        return face_components;
    case Quantity::sigma_a_Xe135:
    case Quantity::sigma_a_Sm149:
        return group_count;
    case Quantity::fission_yield:
        return 3;
    default:
        return 1;
    }
}

double value_of(Quantity quantity, std::size_t input, std::size_t component) {
    return base_value(quantity) *
           (1.0 + (0.25 * static_cast<double>(input)) + (0.07 * static_cast<double>(component)));
}

// A composition set over `axes` (none: one state) with the compositions `inputs` in order. Every
// state of a composition holds the same values, so only the clamps depend on the state. Σ_f is
// held only when `fission` is set.
CompositionSet make_set(const std::string& name, const std::vector<std::size_t>& inputs,
                        bool fission, std::vector<nts::AxisPoints> axes = {}) {
    CompositionSet set;
    set.name = name;
    set.axes = std::move(axes);
    set.state_count = 1;
    for (const nts::AxisPoints& axis : set.axes) {
        set.state_count *= axis.points.size();
    }
    set.valid.assign(inputs.size() * set.state_count, 1);
    for (const std::size_t input : inputs) {
        set.composition_names.push_back(std::format("input {}", input));
    }
    std::vector<Quantity> quantities{
        Quantity::d1,
        Quantity::d2,
        Quantity::sigma_a1,
        Quantity::sigma_a2,
        Quantity::sigma_s12,
        Quantity::nu_sigma_f1,
        Quantity::nu_sigma_f2,
        Quantity::kappa_sigma_f1,
        Quantity::kappa_sigma_f2,
        Quantity::inv_v1,
        Quantity::inv_v2,
        Quantity::beta,
        Quantity::lambda,
        Quantity::discontinuity_factor,
        Quantity::sigma_a_Xe135,
        Quantity::sigma_a_Sm149,
    };
    if (fission) {
        quantities.push_back(Quantity::sigma_f1);
        quantities.push_back(Quantity::sigma_f2);
        quantities.push_back(Quantity::fission_yield);
    }
    for (const Quantity quantity : quantities) {
        const std::size_t components = components_of(quantity);
        QuantityTable table;
        table.components = components;
        for (const std::size_t input : inputs) {
            for (std::size_t state = 0; state < set.state_count; ++state) {
                for (std::size_t c = 0; c < components; ++c) {
                    table.value.push_back(value_of(quantity, input, c));
                }
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(quantity)] = std::move(table);
    }
    return set;
}

// The fuel set holds the input 0; the absorber set holds the inputs 1 and 2. The absorber set
// lacks Σ_f when `fission_in_absorber` is false.
NodalLibrary make_library(bool fission_in_absorber) {
    NodalLibrary library;
    library.composition_sets.push_back(make_set("fuel", {fuel_input}, true));
    library.composition_sets.push_back(
        make_set("absorber", {absorber_a_input, absorber_b_input}, fission_in_absorber));
    return library;
}

// A core of one assembly at (0, 0) with two layers of 10 cm, every node of input `input`, and
// the given banks at the given positions (steps; the step length is 1 cm).
Problem make_problem(std::size_t input, std::vector<RodBank> banks, std::vector<double> steps,
                     bool fission_in_absorber = true) {
    ReactorDescription reactor;
    reactor.width_x_cm = {10.0};
    reactor.width_y_cm = {10.0};
    reactor.width_z_cm = {10.0, 10.0};
    const auto composition = static_cast<std::int64_t>(input);
    reactor.composition_map = {composition, composition};
    reactor.node_positions = {0, 1};
    reactor.position_nodes = {0, 1};

    Problem problem;
    problem.input.reactor = reactor;
    problem.input.rod_banks = std::move(banks);
    problem.input.control_signals.rod_bank_position = std::move(steps);
    problem.library = make_library(fission_in_absorber);
    problem.compositions = {
        BoundComposition{.set = 0, .composition = 0},
        BoundComposition{.set = 1, .composition = 0},
        BoundComposition{.set = 1, .composition = 1},
    };
    return problem;
}

// One bank at (0, 0) with its tip at `tip_cm` at step 0, the given zones (zone 0 lowest), their
// rodded compositions per input and their flux-weighting factors.
RodBank make_bank(double tip_cm, std::vector<double> zone_lengths_cm,
                  std::vector<std::vector<std::int64_t>> rodded_composition,
                  std::vector<std::array<double, group_count>> flux_weighting_factor) {
    RodBank bank;
    bank.name = "A";
    bank.assembly_positions = {std::array<std::size_t, 2>{0, 0}};
    bank.step_length_cm = 1.0;
    bank.tip_elevation_at_step_zero_cm = tip_cm;
    bank.maximum_step = 100.0;
    bank.zone_length_cm = std::move(zone_lengths_cm);
    bank.rodded_composition = std::move(rodded_composition);
    bank.flux_weighting_factor = std::move(flux_weighting_factor);
    return bank;
}

// The data of one node of a problem, at the default node state (the library has no state axes).
nts::NodeCrossSections node_of(const Problem& problem, std::size_t node) {
    const std::vector<NodeState> states(problem.input.reactor.node_count());
    return nts::evaluate_cross_sections(problem, states).nodes[node];
}

// One composition taking part in a node and its weight per group (TM Eq. (8.2)).
struct Term {
    std::size_t input = 0;
    std::array<double, group_count> weight{};
};

// TM Eq. (8.2) written out for the given terms, quantity by quantity: 1/(3D) first, then D.
NodeCrossSections expected_node(const std::vector<Term>& terms, bool fission_present) {
    NodeCrossSections expected;
    for (std::size_t g = 0; g < group_count; ++g) {
        double inverse_three_diffusion = 0.0;
        double absorption = 0.0;
        double nu_fission = 0.0;
        double kappa_fission = 0.0;
        double inverse_velocity = 0.0;
        double fission = 0.0;
        for (const Term& term : terms) {
            const double w = term.weight[g];
            inverse_three_diffusion += w / (3.0 * value_of(diffusion_quantities[g], term.input, 0));
            absorption += w * value_of(absorption_quantities[g], term.input, 0);
            nu_fission += w * value_of(nu_fission_quantities[g], term.input, 0);
            kappa_fission += w * value_of(kappa_fission_quantities[g], term.input, 0);
            inverse_velocity += w * value_of(inverse_velocity_quantities[g], term.input, 0);
            fission += w * value_of(fission_quantities[g], term.input, 0);
        }
        expected.diffusion_cm[g] = 1.0 / (3.0 * inverse_three_diffusion);
        expected.absorption_per_cm[g] = absorption;
        expected.nu_fission_per_cm[g] = nu_fission;
        expected.kappa_fission_j_per_cm[g] = kappa_fission;
        expected.inverse_velocity_s_per_cm[g] = inverse_velocity;
        if (fission_present) {
            if (!expected.fission_per_cm) {
                expected.fission_per_cm = std::array<double, group_count>{};
            }
            (*expected.fission_per_cm)[g] = fission;
        }
    }
    // Σ_12 is a fast-group reaction and takes w_{a,1}; β_k and λ_k take the thermal weights.
    double down_scatter = 0.0;
    for (const Term& term : terms) {
        down_scatter += term.weight[0] * value_of(Quantity::sigma_s12, term.input, 0);
    }
    expected.down_scatter_per_cm = down_scatter;
    expected.removal_per_cm[0] = expected.absorption_per_cm[0] + down_scatter;
    expected.removal_per_cm[1] = expected.absorption_per_cm[1];
    for (std::size_t k = 0; k < delayed_count; ++k) {
        for (const Term& term : terms) {
            const double w = term.weight[1];
            expected.delayed_fraction[k] += w * value_of(Quantity::beta, term.input, k);
            expected.decay_constant_per_s[k] += w * value_of(Quantity::lambda, term.input, k);
        }
    }
    // The face at [face * energy_group_count + g] takes the weight of its group.
    for (std::size_t c = 0; c < face_components; ++c) {
        for (const Term& term : terms) {
            expected.discontinuity_factor[c] +=
                term.weight[c % group_count] *
                value_of(Quantity::discontinuity_factor, term.input, c);
        }
    }
    return expected;
}

template <std::size_t N>
void expect_near_relative(const std::array<double, N>& actual,
                          const std::array<double, N>& expected) {
    for (std::size_t i = 0; i < N; ++i) {
        EXPECT_NEAR(actual[i], expected[i], relative_tolerance * std::abs(expected[i]))
            << "component " << i;
    }
}

void expect_node_near(const NodeCrossSections& actual, const NodeCrossSections& expected) {
    expect_near_relative(actual.diffusion_cm, expected.diffusion_cm);
    expect_near_relative(actual.absorption_per_cm, expected.absorption_per_cm);
    EXPECT_NEAR(actual.down_scatter_per_cm, expected.down_scatter_per_cm,
                relative_tolerance * expected.down_scatter_per_cm);
    expect_near_relative(actual.removal_per_cm, expected.removal_per_cm);
    expect_near_relative(actual.nu_fission_per_cm, expected.nu_fission_per_cm);
    expect_near_relative(actual.kappa_fission_j_per_cm, expected.kappa_fission_j_per_cm);
    expect_near_relative(actual.inverse_velocity_s_per_cm, expected.inverse_velocity_s_per_cm);
    expect_near_relative(actual.delayed_fraction, expected.delayed_fraction);
    expect_near_relative(actual.decay_constant_per_s, expected.decay_constant_per_s);
    expect_near_relative(actual.discontinuity_factor, expected.discontinuity_factor);
    expect_near_relative(actual.thermal_factor_from_fast, expected.thermal_factor_from_fast);
    ASSERT_EQ(actual.fission_per_cm.has_value(), expected.fission_per_cm.has_value());
    if (expected.fission_per_cm && actual.fission_per_cm) {
        expect_near_relative(*actual.fission_per_cm, *expected.fission_per_cm);
    }
}

// Every field equal bit for bit.
void expect_node_identical(const NodeCrossSections& actual, const NodeCrossSections& expected) {
    EXPECT_EQ(actual.diffusion_cm, expected.diffusion_cm);
    EXPECT_EQ(actual.absorption_per_cm, expected.absorption_per_cm);
    EXPECT_EQ(actual.down_scatter_per_cm, expected.down_scatter_per_cm);
    EXPECT_EQ(actual.removal_per_cm, expected.removal_per_cm);
    EXPECT_EQ(actual.nu_fission_per_cm, expected.nu_fission_per_cm);
    EXPECT_EQ(actual.kappa_fission_j_per_cm, expected.kappa_fission_j_per_cm);
    EXPECT_EQ(actual.fission_per_cm, expected.fission_per_cm);
    EXPECT_EQ(actual.inverse_velocity_s_per_cm, expected.inverse_velocity_s_per_cm);
    EXPECT_EQ(actual.delayed_fraction, expected.delayed_fraction);
    EXPECT_EQ(actual.decay_constant_per_s, expected.decay_constant_per_s);
    EXPECT_EQ(actual.discontinuity_factor, expected.discontinuity_factor);
    EXPECT_EQ(actual.thermal_factor_from_fast, expected.thermal_factor_from_fast);
}

// The unit weight of the flux-weighting factors, volume weighting (contract §6a).
constexpr std::array<double, group_count> volume_weighting{1.0, 1.0};

// The bank of the two-node core whose tip lies at `tip_cm` and whose one zone of `length_cm`
// makes the absorber A of the fuel, with flux-weighting factors `alpha`.
RodBank single_zone_bank(double tip_cm, double length_cm,
                         std::array<double, group_count> alpha = volume_weighting) {
    return make_bank(tip_cm, {length_cm}, {{static_cast<std::int64_t>(absorber_a_input), -1, -1}},
                     {alpha});
}

// The boron axis of a composition set over [low_ppm, high_ppm] (contract §3.1).
std::vector<nts::AxisPoints> boron_axis(double low_ppm, double high_ppm) {
    return {nts::AxisPoints{.axis = nts::StateAxis::boron, .points = {low_ppm, high_ppm}}};
}

// The problem with its composition sets over the given axes: set 0 holds the fuel, set 1 the
// absorber A and set 2 the absorber B, and every input is bound to its own set.
Problem with_boron_sets(Problem problem, std::vector<nts::AxisPoints> fuel_axes,
                        std::vector<nts::AxisPoints> a_axes, std::vector<nts::AxisPoints> b_axes) {
    problem.library = NodalLibrary{};
    problem.library.composition_sets.push_back(
        make_set("fuel", {fuel_input}, true, std::move(fuel_axes)));
    problem.library.composition_sets.push_back(
        make_set("absorber a", {absorber_a_input}, true, std::move(a_axes)));
    problem.library.composition_sets.push_back(
        make_set("absorber b", {absorber_b_input}, true, std::move(b_axes)));
    problem.compositions = {
        BoundComposition{.set = 0, .composition = 0},
        BoundComposition{.set = 1, .composition = 0},
        BoundComposition{.set = 2, .composition = 0},
    };
    return problem;
}

// The field at boron `boron_ppm`, every other state value at its default.
nts::CrossSectionField field_at_boron(const Problem& problem, double boron_ppm) {
    std::vector<NodeState> states(problem.input.reactor.node_count());
    for (NodeState& state : states) {
        state.boron_ppm = boron_ppm;
    }
    return nts::evaluate_cross_sections(problem, states);
}

} // namespace

TEST(RoddedMixing, WithdrawnBankLeavesEveryNodeUnchanged) {
    const Problem bare = make_problem(fuel_input, {}, {});
    const Problem withdrawn = make_problem(fuel_input, {single_zone_bank(20.0, 100.0)}, {0.0});
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_identical(node_of(withdrawn, n), node_of(bare, n));
    }
}

TEST(RoddedMixing, FullyInsertedBankEqualsAbsorberNodes) {
    const Problem bare = make_problem(absorber_a_input, {}, {});
    const Problem inserted =
        make_problem(fuel_input, {single_zone_bank(0.0, 100.0, {0.6, 0.8})}, {0.0});
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_identical(node_of(inserted, n), node_of(bare, n));
    }
}

TEST(RoddedMixing, HalfInsertedAbsorberWithUnitAlpha) {
    const Problem problem = make_problem(fuel_input, {single_zone_bank(5.0, 10.0)}, {0.0});
    const std::vector<Term> terms = {Term{.input = fuel_input, .weight = {0.5, 0.5}},
                                     Term{.input = absorber_a_input, .weight = {0.5, 0.5}}};
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_near(node_of(problem, n), expected_node(terms, true));
    }
}

TEST(RoddedMixing, HalfInsertedAbsorberWithAlphaWeightsFlux) {
    const Problem problem =
        make_problem(fuel_input, {single_zone_bank(5.0, 10.0, {0.6, 0.8})}, {0.0});
    const std::vector<Term> terms = {Term{.input = fuel_input, .weight = {0.7, 0.6}},
                                     Term{.input = absorber_a_input, .weight = {0.3, 0.4}}};
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_near(node_of(problem, n), expected_node(terms, true));
    }
}

// A factor matrix (TM Eq. (5.29)) mixes like the factors on its diagonal; F_21, a thermal surface
// flux, takes the thermal weights.
TEST(RoddedMixing, FactorMatrixMixesItsLowerElementWithTheThermalWeight) {
    Problem problem = make_problem(fuel_input, {single_zone_bank(5.0, 10.0, {0.6, 0.8})}, {0.0});
    const auto lower_element = [](std::size_t input, std::size_t face) {
        return 0.1 * static_cast<double>(face + 1) * (input == fuel_input ? 1.0 : -3.0);
    };
    std::size_t input = 0;
    for (CompositionSet& set : problem.library.composition_sets) {
        QuantityTable table;
        table.components = 4 * face_components / group_count;
        for (std::size_t c = 0; c < set.composition_names.size(); ++c, ++input) {
            for (std::size_t face = 0; face < face_components / group_count; ++face) {
                const std::size_t fast = face * group_count;
                table.value.insert(table.value.end(),
                                   {value_of(Quantity::discontinuity_factor, input, fast), 0.0,
                                    lower_element(input, face),
                                    value_of(Quantity::discontinuity_factor, input, fast + 1)});
            }
        }
        table.std_dev.assign(table.value.size(), 0.0);
        set.quantities[static_cast<std::size_t>(Quantity::discontinuity_factor)].reset();
        set.quantities[static_cast<std::size_t>(Quantity::discontinuity_matrix)] = std::move(table);
    }
    const std::vector<Term> terms = {Term{.input = fuel_input, .weight = {0.7, 0.6}},
                                     Term{.input = absorber_a_input, .weight = {0.3, 0.4}}};
    NodeCrossSections expected = expected_node(terms, true);
    for (std::size_t face = 0; face < face_components / group_count; ++face) {
        expected.thermal_factor_from_fast[face] =
            (0.6 * lower_element(fuel_input, face)) + (0.4 * lower_element(absorber_a_input, face));
    }
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_near(node_of(problem, n), expected);
    }
}

TEST(RoddedMixing, TwoZonesInOneNodeMixAllCompositions) {
    const RodBank bank = make_bank(5.0, {3.0, 7.0},
                                   {{static_cast<std::int64_t>(absorber_a_input), -1, -1},
                                    {static_cast<std::int64_t>(absorber_b_input), -1, -1}},
                                   {{0.6, 0.8}, volume_weighting});
    const Problem problem = make_problem(fuel_input, {bank}, {0.0});
    const std::vector<Term> lower = {Term{.input = fuel_input, .weight = {0.62, 0.56}},
                                     Term{.input = absorber_a_input, .weight = {0.18, 0.24}},
                                     Term{.input = absorber_b_input, .weight = {0.2, 0.2}}};
    const std::vector<Term> upper = {Term{.input = fuel_input, .weight = {0.5, 0.5}},
                                     Term{.input = absorber_b_input, .weight = {0.5, 0.5}}};
    expect_node_near(node_of(problem, 0), expected_node(lower, true));
    expect_node_near(node_of(problem, 1), expected_node(upper, true));
}

TEST(RoddedMixing, NonActingCompositionLeavesNodeUnchanged) {
    const Problem bare = make_problem(absorber_b_input, {}, {});
    const Problem rodded = make_problem(absorber_b_input, {single_zone_bank(5.0, 10.0)}, {0.0});
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_identical(node_of(rodded, n), node_of(bare, n));
    }
}

TEST(RoddedMixing, MissingFissionInAbsorberRemovesMixedFission) {
    const Problem problem = make_problem(fuel_input, {single_zone_bank(5.0, 10.0)}, {0.0}, false);
    const std::vector<Term> terms = {Term{.input = fuel_input, .weight = {0.5, 0.5}},
                                     Term{.input = absorber_a_input, .weight = {0.5, 0.5}}};
    for (std::size_t n = 0; n < 2; ++n) {
        expect_node_near(node_of(problem, n), expected_node(terms, false));
    }
}

// TM §7.2; contract §6a: a rodded node's clamp on an axis is the first clamp among its
// participants in the order unrodded, zone 0, zone 1, ..., and each clamped node counts once.
constexpr std::size_t boron_axis_index = static_cast<std::size_t>(nts::StateAxis::boron);

TEST(RoddedMixingClamps, UnroddedClampComesBeforeAbsorberClamp) {
    const Problem problem =
        with_boron_sets(make_problem(fuel_input, {single_zone_bank(5.0, 10.0)}, {0.0}),
                        boron_axis(0.0, 200.0), boron_axis(400.0, 500.0), boron_axis(0.0, 1.0));
    const nts::CrossSectionField field = field_at_boron(problem, 300.0);
    for (std::size_t n = 0; n < 2; ++n) {
        EXPECT_EQ(field.clamps[n][boron_axis_index], nts::ClampSide::above) << "node " << n;
    }
    EXPECT_EQ(field.clamp_counts[boron_axis_index][0], 0U);
    EXPECT_EQ(field.clamp_counts[boron_axis_index][1], 2U);
}

TEST(RoddedMixingClamps, UnroddedClampBelowComesFirstWhenAbsorberClampsAbove) {
    const Problem problem =
        with_boron_sets(make_problem(fuel_input, {single_zone_bank(5.0, 10.0)}, {0.0}),
                        boron_axis(400.0, 500.0), boron_axis(0.0, 200.0), boron_axis(0.0, 1.0));
    const nts::CrossSectionField field = field_at_boron(problem, 300.0);
    for (std::size_t n = 0; n < 2; ++n) {
        EXPECT_EQ(field.clamps[n][boron_axis_index], nts::ClampSide::below) << "node " << n;
    }
    EXPECT_EQ(field.clamp_counts[boron_axis_index][0], 2U);
    EXPECT_EQ(field.clamp_counts[boron_axis_index][1], 0U);
}

TEST(RoddedMixingClamps, OnlyTheClampingZoneSetsTheClampOfTheNode) {
    // Zone 0 (absorber A) lies inside the axis and zone 1 (absorber B) clamps below it; the
    // unrodded composition does not clamp, so zone 1's side is the node's.
    const RodBank bank = make_bank(5.0, {3.0, 7.0},
                                   {{static_cast<std::int64_t>(absorber_a_input), -1, -1},
                                    {static_cast<std::int64_t>(absorber_b_input), -1, -1}},
                                   {{0.6, 0.8}, volume_weighting});
    const Problem problem =
        with_boron_sets(make_problem(fuel_input, {bank}, {0.0}), boron_axis(0.0, 1000.0),
                        boron_axis(0.0, 1000.0), boron_axis(400.0, 500.0));
    const nts::CrossSectionField field = field_at_boron(problem, 300.0);
    for (std::size_t n = 0; n < 2; ++n) {
        EXPECT_EQ(field.clamps[n][boron_axis_index], nts::ClampSide::below) << "node " << n;
    }
    EXPECT_EQ(field.clamp_counts[boron_axis_index][0], 2U);
    EXPECT_EQ(field.clamp_counts[boron_axis_index][1], 0U);
}

TEST(RoddedMixingClamps, FullyInsertedNodeKeepsTheClampOfItsAbsorber) {
    const Problem problem =
        with_boron_sets(make_problem(fuel_input, {single_zone_bank(0.0, 100.0, {0.6, 0.8})}, {0.0}),
                        boron_axis(0.0, 200.0), boron_axis(400.0, 500.0), boron_axis(0.0, 1.0));
    const nts::CrossSectionField field = field_at_boron(problem, 300.0);
    for (std::size_t n = 0; n < 2; ++n) {
        EXPECT_EQ(field.clamps[n][boron_axis_index], nts::ClampSide::below) << "node " << n;
    }
    EXPECT_EQ(field.clamp_counts[boron_axis_index][0], 2U);
    EXPECT_EQ(field.clamp_counts[boron_axis_index][1], 0U);
}

// ----- Poisons (TM §8.2, §10.1) -------------------------------------------------------------

namespace {

// The node with the equilibrium poisons on, so that the poison data are evaluated.
nts::NodeCrossSections poisoned_node(Problem problem, std::size_t node) {
    problem.input.xenon_samarium = nts::PoisonOption::equilibrium;
    return node_of(problem, node);
}

void expect_poison_identical(const nts::NodeCrossSections& actual,
                             const nts::NodeCrossSections& expected) {
    if (!actual.poison || !expected.poison) {
        FAIL() << "a node lacks its poison data";
    }
    EXPECT_EQ(actual.poison->xenon_absorption_cm2, expected.poison->xenon_absorption_cm2);
    EXPECT_EQ(actual.poison->samarium_absorption_cm2, expected.poison->samarium_absorption_cm2);
    EXPECT_EQ(actual.poison->fission_yield, expected.poison->fission_yield);
}

} // namespace

TEST(RoddedMixingPoison, WithdrawnAndFullyInsertedLimitsAreBitIdentical) {
    const Problem bare = make_problem(fuel_input, {}, {});
    const Problem withdrawn = make_problem(fuel_input, {single_zone_bank(20.0, 100.0)}, {0.0});
    const Problem absorber = make_problem(absorber_a_input, {}, {});
    const Problem inserted =
        make_problem(fuel_input, {single_zone_bank(0.0, 100.0, {0.6, 0.8})}, {0.0});
    for (std::size_t n = 0; n < 2; ++n) {
        expect_poison_identical(poisoned_node(withdrawn, n), poisoned_node(bare, n));
        expect_poison_identical(poisoned_node(inserted, n), poisoned_node(absorber, n));
    }
}

TEST(RoddedMixingPoison, HalfInsertedAbsorberMixesPoisonsWithGroupWeights) {
    const Problem problem =
        make_problem(fuel_input, {single_zone_bank(5.0, 10.0, {0.6, 0.8})}, {0.0});
    const std::array<double, group_count> fuel_weight{0.7, 0.6};
    const std::array<double, group_count> absorber_weight{0.3, 0.4};
    for (std::size_t n = 0; n < 2; ++n) {
        const nts::NodeCrossSections node = poisoned_node(problem, n);
        if (!node.poison || !node.poison->fission_yield) {
            FAIL() << "the poisoned node lacks its poison data";
        }
        for (std::size_t g = 0; g < group_count; ++g) {
            const double xenon =
                (fuel_weight[g] * value_of(Quantity::sigma_a_Xe135, fuel_input, g)) +
                (absorber_weight[g] * value_of(Quantity::sigma_a_Xe135, absorber_a_input, g));
            const double samarium =
                (fuel_weight[g] * value_of(Quantity::sigma_a_Sm149, fuel_input, g)) +
                (absorber_weight[g] * value_of(Quantity::sigma_a_Sm149, absorber_a_input, g));
            EXPECT_NEAR(node.poison->xenon_absorption_cm2[g], xenon, 1.0e-14 * std::abs(xenon));
            EXPECT_NEAR(node.poison->samarium_absorption_cm2[g], samarium,
                        1.0e-14 * std::abs(samarium));
        }
        // The yields are mixed with the group-2 weight, like β and λ (TM §8.2).
        for (std::size_t c = 0; c < 3; ++c) {
            const double yield =
                (fuel_weight[1] * value_of(Quantity::fission_yield, fuel_input, c)) +
                (absorber_weight[1] * value_of(Quantity::fission_yield, absorber_a_input, c));
            EXPECT_NEAR((*node.poison->fission_yield)[c], yield, 1.0e-14 * std::abs(yield));
        }
    }
}

TEST(RoddedMixingPoison, YieldsAreDroppedWhenAnAbsorberLacksThem) {
    const Problem problem =
        make_problem(fuel_input, {single_zone_bank(5.0, 10.0, {0.6, 0.8})}, {0.0}, false);
    const nts::NodeCrossSections node = poisoned_node(problem, 0);
    if (!node.poison) {
        FAIL() << "the node has no poison data";
    }
    EXPECT_FALSE(node.poison->fission_yield.has_value());
}
