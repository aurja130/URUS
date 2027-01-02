// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/xs/poisons.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// The entries of the decay chain constants and of the fission yields (contract §3.6, §3.3).
constexpr std::size_t iodine_entry = 0;
constexpr std::size_t xenon_entry = 1;
constexpr std::size_t promethium_entry = 2;

// The absorption rate a_X = σ^X_a1 φ_1 + σ^X_a2 φ_2 of one poison in a node (TM §10.2).
double absorption_rate(const std::array<double, energy_group_count>& sigma, double fast,
                       double thermal) {
    return (sigma[0] * fast) + (sigma[1] * thermal);
}

// E(a) = (1 - e^{-a t}) / a, t at a = 0.
double decayed_time(double a, double time_s) {
    return a == 0.0 ? time_s : -std::expm1(-a * time_s) / a;
}

// Φ(a, b) = (e^{-a t} - e^{-b t}) / (b - a), t e^{-a t} at a = b: from the smaller of the two, so
// that nothing overflows.
double chain_time(double a, double b, double time_s) {
    const double least = std::min(a, b);
    return std::exp(-least * time_s) * decayed_time(std::max(a, b) - least, time_s);
}

// A daughter after `time_s`: its own start and source, and the decay of its parent. TM Eqs. (10.6)
// and (10.8), the source of the parent's part written with E and Φ.
struct Parent {
    double start = 0.0;
    double source = 0.0;
    double decay_per_s = 0.0;
};
double daughter(double start, double source, double loss_per_s, const Parent& parent,
                double time_s) {
    const double grown = decayed_time(loss_per_s, time_s);
    const double fed = chain_time(parent.decay_per_s, loss_per_s, time_s);
    return (start * std::exp(-loss_per_s * time_s)) + ((source + parent.source) * grown) +
           (((parent.decay_per_s * parent.start) - parent.source) * fed);
}

// A flux entry or absorption rate that defines (10.3): positive and finite. Finiteness is tested
// first: an ordered comparison with NaN raises FE_INVALID, which the debug builds trap.
bool positive_and_finite(double value) {
    return std::isfinite(value) && value > 0.0;
}

} // namespace

PoisonDensities zero_poison_densities(std::size_t node_count) {
    PoisonDensities densities;
    densities.iodine_per_cm3.assign(node_count, 0.0);
    densities.xenon_per_cm3.assign(node_count, 0.0);
    densities.promethium_per_cm3.assign(node_count, 0.0);
    densities.samarium_per_cm3.assign(node_count, 0.0);
    return densities;
}

PoisonDensities input_poison_densities(const OperatingState& state) {
    NTS_ASSERT(state.xenon_density_per_cm3.size() == state.samarium_density_per_cm3.size(),
               "the input xenon and samarium densities have one entry per node");
    PoisonDensities densities;
    densities.xenon_per_cm3 = state.xenon_density_per_cm3;
    densities.samarium_per_cm3 = state.samarium_density_per_cm3;
    densities.iodine_per_cm3 = state.iodine_density_per_cm3;
    densities.promethium_per_cm3 = state.promethium_density_per_cm3;
    return densities;
}

PoisonUpdateRecord equilibrium_poison_update(std::span<const NodeCrossSections> cross_sections,
                                             std::span<const double> absolute_flux,
                                             const DecayChains& decay_chains,
                                             PoisonDensities& densities) {
    const std::size_t node_count = cross_sections.size();
    NTS_ASSERT(absolute_flux.size() == energy_group_count * node_count,
               "the absolute flux has two entries per node");
    NTS_ASSERT(densities.iodine_per_cm3.size() == node_count &&
                   densities.xenon_per_cm3.size() == node_count &&
                   densities.promethium_per_cm3.size() == node_count &&
                   densities.samarium_per_cm3.size() == node_count,
               "the poison densities have one entry per node");

    PoisonUpdateRecord record;
    record.xenon_density_change = 0.0;
    for (std::size_t node = 0; node < node_count; ++node) {
        const NodeCrossSections& xs = cross_sections[node];
        NTS_ASSERT(xs.fission_per_cm.has_value(), "every node has the fission cross section");
        NTS_ASSERT(xs.poison.has_value() && xs.poison->fission_yield.has_value(),
                   "every node has the poison data with the fission yields");
        const std::array<double, energy_group_count>& fission = *xs.fission_per_cm;
        // A node without fission has no poison source: all four densities are zero (TM §10.2).
        if (fission[0] == 0.0 && fission[1] == 0.0) {
            densities.iodine_per_cm3[node] = 0.0;
            densities.xenon_per_cm3[node] = 0.0;
            densities.promethium_per_cm3[node] = 0.0;
            densities.samarium_per_cm3[node] = 0.0;
            continue;
        }

        const PoisonData& poison = *xs.poison;
        const double fast = absolute_flux[unknown_index(node, 0)];
        const double thermal = absolute_flux[unknown_index(node, 1)];
        if (!positive_and_finite(fast) || !positive_and_finite(thermal)) {
            ++record.skipped_nodes; // (10.3) is undefined here: the densities are kept
            continue;
        }
        // Computed from finite fluxes only: σ = 0 times an infinite flux would raise FE_INVALID.
        const double samarium_rate = absorption_rate(poison.samarium_absorption_cm2, fast, thermal);
        if (!positive_and_finite(samarium_rate)) {
            ++record.skipped_nodes;
            continue;
        }

        const double fission_rate = (fission[0] * fast) + (fission[1] * thermal);
        const std::array<double, 3>& gamma = *poison.fission_yield;
        const double xenon_rate = absorption_rate(poison.xenon_absorption_cm2, fast, thermal);
        const double xenon_old = densities.xenon_per_cm3[node];
        const double xenon_new = (gamma[iodine_entry] + gamma[xenon_entry]) * fission_rate /
                                 (decay_chains.decay_constant[xenon_entry] + xenon_rate);
        densities.iodine_per_cm3[node] =
            gamma[iodine_entry] * fission_rate / decay_chains.decay_constant[iodine_entry];
        densities.xenon_per_cm3[node] = xenon_new;
        densities.promethium_per_cm3[node] =
            gamma[promethium_entry] * fission_rate / decay_chains.decay_constant[promethium_entry];
        densities.samarium_per_cm3[node] = gamma[promethium_entry] * fission_rate / samarium_rate;

        // A node whose new xenon density is zero is left out of the change (TM §10.2).
        if (xenon_new != 0.0) {
            record.xenon_density_change =
                std::max(record.xenon_density_change, std::abs(xenon_new - xenon_old) / xenon_new);
        }
    }
    return record;
}

std::vector<PoisonRates> poison_rates(std::span<const NodeCrossSections> cross_sections,
                                      std::span<const double> absolute_flux) {
    NTS_ASSERT(absolute_flux.size() == energy_group_count * cross_sections.size(),
               "the absolute flux has two entries per node");
    std::vector<PoisonRates> rates(cross_sections.size());
    for (std::size_t node = 0; node < rates.size(); ++node) {
        const NodeCrossSections& xs = cross_sections[node];
        NTS_ASSERT(xs.fission_per_cm.has_value() && xs.poison.has_value() &&
                       xs.poison->fission_yield.has_value(),
                   "every node has the fission cross section and the poison data with yields");
        const double fast = absolute_flux[unknown_index(node, 0)];
        const double thermal = absolute_flux[unknown_index(node, 1)];
        const double fission = absorption_rate(*xs.fission_per_cm, fast, thermal);
        const std::array<double, 3>& gamma = *xs.poison->fission_yield;
        rates[node] =
            PoisonRates{.iodine_source = gamma[iodine_entry] * fission,
                        .xenon_source = gamma[xenon_entry] * fission,
                        .promethium_source = gamma[promethium_entry] * fission,
                        .xenon_absorption_per_s =
                            absorption_rate(xs.poison->xenon_absorption_cm2, fast, thermal),
                        .samarium_absorption_per_s =
                            absorption_rate(xs.poison->samarium_absorption_cm2, fast, thermal)};
    }
    return rates;
}

PoisonDensities advance_poisons(const PoisonDensities& start, std::span<const PoisonRates> before,
                                std::span<const PoisonRates> after, double theta, double step_s,
                                const DecayChains& decay_chains) {
    const std::size_t node_count = start.xenon_per_cm3.size();
    NTS_ASSERT(start.iodine_per_cm3.size() == node_count &&
                   start.promethium_per_cm3.size() == node_count &&
                   start.samarium_per_cm3.size() == node_count && before.size() == node_count &&
                   after.size() == node_count,
               "the four densities and the rates have one entry per node");
    const double iodine_decay = decay_chains.decay_constant[iodine_entry];
    const double xenon_decay = decay_chains.decay_constant[xenon_entry];
    const double promethium_decay = decay_chains.decay_constant[promethium_entry];
    PoisonDensities end = zero_poison_densities(node_count);
    for (std::size_t node = 0; node < node_count; ++node) {
        const auto mean = [&](double PoisonRates::* rate) {
            return ((1.0 - theta) * (before[node].*rate)) + (theta * (after[node].*rate));
        };
        const Parent iodine{.start = start.iodine_per_cm3[node],
                            .source = mean(&PoisonRates::iodine_source),
                            .decay_per_s = iodine_decay};
        const Parent promethium{.start = start.promethium_per_cm3[node],
                                .source = mean(&PoisonRates::promethium_source),
                                .decay_per_s = promethium_decay};
        const auto remaining = [step_s](const Parent& parent) {
            return (parent.start * std::exp(-parent.decay_per_s * step_s)) +
                   (parent.source * decayed_time(parent.decay_per_s, step_s));
        };
        end.iodine_per_cm3[node] = remaining(iodine);
        end.promethium_per_cm3[node] = remaining(promethium);
        end.xenon_per_cm3[node] =
            daughter(start.xenon_per_cm3[node], mean(&PoisonRates::xenon_source),
                     xenon_decay + mean(&PoisonRates::xenon_absorption_per_s), iodine, step_s);
        end.samarium_per_cm3[node] =
            daughter(start.samarium_per_cm3[node], 0.0,
                     mean(&PoisonRates::samarium_absorption_per_s), promethium, step_s);
    }
    return end;
}

PoisonUpdateRecord poison_update(std::span<const NodeCrossSections> cross_sections,
                                 std::span<const double> absolute_flux,
                                 const DecayChains& decay_chains, const PoisonStep* step,
                                 PoisonDensities& densities) {
    if (step == nullptr) {
        return equilibrium_poison_update(cross_sections, absolute_flux, decay_chains, densities);
    }
    std::vector<double> flux(absolute_flux.begin(), absolute_flux.end());
    std::vector<std::size_t> skipped;
    for (std::size_t node = 0; node < cross_sections.size(); ++node) {
        const std::optional<std::array<double, energy_group_count>>& fission =
            cross_sections[node].fission_per_cm;
        const bool fissile = fission && ((*fission)[0] != 0.0 || (*fission)[1] != 0.0);
        double& fast = flux[unknown_index(node, 0)];
        double& thermal = flux[unknown_index(node, 1)];
        if (!positive_and_finite(fast) || !positive_and_finite(thermal)) {
            fast = 0.0; // no rate is formed from it
            thermal = 0.0;
            if (fissile) {
                skipped.push_back(node);
            }
        }
    }
    PoisonDensities next =
        advance_poisons(step->start, step->rates_start, poison_rates(cross_sections, flux),
                        step->theta, step->step_s, decay_chains);
    for (const std::size_t node : skipped) {
        next.iodine_per_cm3[node] = densities.iodine_per_cm3[node];
        next.xenon_per_cm3[node] = densities.xenon_per_cm3[node];
        next.promethium_per_cm3[node] = densities.promethium_per_cm3[node];
        next.samarium_per_cm3[node] = densities.samarium_per_cm3[node];
    }
    PoisonUpdateRecord record{.skipped_nodes = static_cast<std::int64_t>(skipped.size()),
                              .xenon_density_change = 0.0};
    for (std::size_t node = 0; node < cross_sections.size(); ++node) {
        const double xenon = next.xenon_per_cm3[node];
        if (xenon != 0.0) {
            record.xenon_density_change =
                std::max(record.xenon_density_change,
                         std::abs(xenon - densities.xenon_per_cm3[node]) / std::abs(xenon));
        }
    }
    densities = std::move(next);
    return record;
}

namespace {

void add_absorption(NodeCrossSections& xs, double xenon, double samarium) {
    NTS_ASSERT(xs.poison.has_value(), "every node has the poison data");
    const PoisonData& poison = *xs.poison;
    for (std::size_t g = 0; g < energy_group_count; ++g) {
        xs.absorption_per_cm[g] = xs.absorption_per_cm[g] +
                                  (poison.xenon_absorption_cm2[g] * xenon) +
                                  (poison.samarium_absorption_cm2[g] * samarium);
    }
    // TM §7.4 step 3: the removal is formed again from the new absorption.
    xs.removal_per_cm[0] = xs.absorption_per_cm[0] + xs.down_scatter_per_cm;
    xs.removal_per_cm[1] = xs.absorption_per_cm[1];
}

} // namespace

void apply_poison_absorption(std::span<NodeCrossSections> cross_sections,
                             const PoisonDensities& densities) {
    NTS_ASSERT(densities.xenon_per_cm3.size() == cross_sections.size() &&
                   densities.samarium_per_cm3.size() == cross_sections.size(),
               "the xenon and samarium densities have one entry per node");
    for (std::size_t node = 0; node < cross_sections.size(); ++node) {
        add_absorption(cross_sections[node], densities.xenon_per_cm3[node],
                       densities.samarium_per_cm3[node]);
    }
}

void apply_poison_absorption(CrossSectionField& field, const PoisonDensities& densities) {
    apply_poison_absorption(std::span(field.nodes), densities);
    for (TipNode& tip : field.tips) {
        for (NodeCrossSections& material : tip.materials) {
            add_absorption(material, densities.xenon_per_cm3[tip.node],
                           densities.samarium_per_cm3[tip.node]);
        }
    }
}

} // namespace nts
