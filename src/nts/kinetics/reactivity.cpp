// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/kinetics/reactivity.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/solve/inner_solve.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <limits>
#include <span>

namespace nts::kinetics {
namespace {

Eigen::Index row_of(std::size_t node, std::size_t group) {
    return static_cast<Eigen::Index>(unknown_index(node, group));
}

// What the edits hold when they would divide by F = 0.
constexpr double undefined = std::numeric_limits<double>::quiet_NaN();

// The sums of TM Eq. (9.4) over a block of nodes.
struct Sums {
    double source = 0.0;   // Σ V φ*_1 ψ
    double neutrons = 0.0; // Σ V Σ_g φ*_g φ_g / v_g
    std::array<double, delayed_group_count> delayed = {};
};

} // namespace

Eigen::VectorXd adjoint_weight(std::span<const double> adjoint_flux,
                               std::span<const double> volume_cm3) {
    NTS_ASSERT(adjoint_flux.size() == volume_cm3.size() * energy_group_count,
               "one adjoint flux per node and group");
    Eigen::VectorXd weight(static_cast<Eigen::Index>(adjoint_flux.size()));
    for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            weight(row_of(node, g)) = volume_cm3[node] * adjoint_flux[unknown_index(node, g)];
        }
    }
    return weight;
}

double weighted_net_production(const Eigen::VectorXd& weight, const CmfdSystem& system,
                               double inverse_k, const Eigen::VectorXd& flux,
                               const Parallelism& parallelism) {
    Eigen::VectorXd production;
    Eigen::VectorXd loss;
    parallel_multiply(system.production, flux, production, parallelism);
    parallel_multiply(system.migration, flux, loss, parallelism);
    production = (inverse_k * production) - loss;
    return parallel_dot(weight, production, parallelism);
}

PointKineticsParameters point_kinetics_parameters(const Eigen::VectorXd& weight,
                                                  std::span<const NodeCrossSections> nodes,
                                                  double inverse_k, const Eigen::VectorXd& flux,
                                                  const Parallelism& parallelism) {
    NTS_ASSERT(static_cast<std::size_t>(flux.size()) == nodes.size() * energy_group_count &&
                   weight.size() == flux.size(),
               "one flux and one weight per node and group");
    const Sums sums = reduce_blocks(
        parallelism, nodes.size(), node_block_size, Sums{},
        [&](BlockRange range) {
            Sums block;
            for (std::size_t node = range.begin; node < range.end; ++node) {
                const NodeCrossSections& xs = nodes[node];
                const double source = weight(row_of(node, 0)) * inverse_k *
                                      ((xs.nu_fission_per_cm[0] * flux(row_of(node, 0))) +
                                       (xs.nu_fission_per_cm[1] * flux(row_of(node, 1))));
                block.source += source;
                for (std::size_t g = 0; g < energy_group_count; ++g) {
                    block.neutrons += weight(row_of(node, g)) * flux(row_of(node, g)) *
                                      xs.inverse_velocity_s_per_cm[g];
                }
                for (std::size_t k = 0; k < delayed_group_count; ++k) {
                    block.delayed[k] += xs.delayed_fraction[k] * source;
                }
            }
            return block;
        },
        [](Sums a, const Sums& b) {
            a.source += b.source;
            a.neutrons += b.neutrons;
            for (std::size_t k = 0; k < delayed_group_count; ++k) {
                a.delayed[k] += b.delayed[k];
            }
            return a;
        });
    PointKineticsParameters parameters;
    parameters.weighted_fission_source = sums.source;
    if (sums.source == 0.0) {
        parameters.generation_time_s = undefined;
        parameters.delayed_fraction.fill(undefined);
        return parameters;
    }
    parameters.generation_time_s = sums.neutrons / sums.source;
    for (std::size_t k = 0; k < delayed_group_count; ++k) {
        parameters.delayed_fraction[k] = sums.delayed[k] / sums.source;
    }
    return parameters;
}

Reactivity reactivity(const Eigen::VectorXd& weight, const ReactivityOperators& operators,
                      double inverse_k, const Eigen::VectorXd& flux, double weighted_fission_source,
                      const Parallelism& parallelism) {
    NTS_ASSERT(operators.current != nullptr && operators.initial != nullptr,
               "the operators of the level and of the start are needed");
    if (weighted_fission_source == 0.0) {
        return Reactivity{.total = undefined,
                          .rods = undefined,
                          .boron = undefined,
                          .doppler = undefined,
                          .moderator = undefined,
                          .poisons = undefined,
                          .coupling_corrections = undefined,
                          .initial_operator = undefined,
                          .remainder = undefined};
    }
    const auto part = [&](const CmfdSystem& system) {
        return weighted_net_production(weight, system, inverse_k, flux, parallelism) /
               weighted_fission_source;
    };
    Reactivity result;
    result.total = part(*operators.current);
    result.initial_operator = part(*operators.initial);
    const auto cause = [&](const CmfdSystem* system) {
        return system == nullptr ? 0.0 : part(*system) - result.initial_operator;
    };
    result.rods = cause(operators.rods);
    result.boron = cause(operators.boron);
    result.doppler = cause(operators.doppler);
    result.moderator = cause(operators.moderator);
    result.poisons = cause(operators.poisons);
    result.coupling_corrections = cause(operators.coupling_corrections);
    result.remainder = result.total - result.rods - result.boron - result.coupling_corrections -
                       result.initial_operator - (result.doppler + result.moderator) -
                       result.poisons;
    return result;
}

} // namespace nts::kinetics
