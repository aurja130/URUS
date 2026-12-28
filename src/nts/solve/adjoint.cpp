// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/adjoint.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/inner_solve.hpp"

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// The transpose of a, compressed (parallel_multiply and the BILU3D pattern require it).
[[nodiscard]] SparseMatrix transposed(const SparseMatrix& a) {
    SparseMatrix at = a.transpose();
    at.makeCompressed();
    return at;
}

} // namespace

namespace {

// TM §9.1: the entries that decide whether the adjoint is usable, and the smallest over the
// largest.
void count_fission_entries(AdjointSolution& result, std::span<const double> source) {
    for (std::size_t node = 0; node < source.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            const double value = result.flux[unknown_index(node, group)];
            if (source[node] != 0.0 && (!std::isfinite(value) || value <= 0.0)) {
                ++result.convergence.non_positive_fission_entries;
            }
        }
    }
    const auto [smallest, largest] = std::ranges::minmax(result.flux);
    result.convergence.smallest_flux_ratio = smallest / largest;
}

} // namespace

AdjointSolution solve_adjoint(const CmfdSystem& final_system, std::span<const double> forward_flux,
                              std::span<const double> volume_cm3, const SolverOptions& options,
                              const Parallelism& parallelism,
                              const OuterIterationObserver& observer) {
    const auto rows = static_cast<std::size_t>(final_system.migration.rows());
    const std::size_t node_count = rows / energy_group_count;
    NTS_ASSERT(final_system.migration.rows() == final_system.migration.cols(),
               "the migration matrix must be square");
    NTS_ASSERT(final_system.production.rows() == final_system.migration.rows() &&
                   final_system.production.cols() == final_system.migration.cols(),
               "the production matrix must have the shape of the migration matrix");
    NTS_ASSERT(forward_flux.size() == rows, "the forward flux needs one entry per unknown");
    NTS_ASSERT(volume_cm3.size() == node_count, "the volumes need one entry per node");
    NTS_ASSERT(std::ranges::all_of(volume_cm3, [](double v) { return v > 0.0; }),
               "every node volume must be positive");

    // TM Eq. (9.1): Mᵀ(Vφ*) = λFᵀ(Vφ*), solved as the forward eigenvalue problem of the
    // transposed system. The result is w = Vφ*.
    const CmfdSystem transposed_system{
        .migration = transposed(final_system.migration),
        .production = transposed(final_system.production),
        .layout = final_system.layout,
    };
    EigenvalueSolution eigen =
        solve_eigenvalue(transposed_system, options, parallelism, {}, observer);

    AdjointSolution result;
    result.k_eff = eigen.k_eff;
    result.convergence = eigen.convergence;
    result.flux = std::move(eigen.flux);

    // φ*_{n,g} = w_{n,g} / V_n: the volume is divided out exactly once (TM §9.1).
    for_each_range(parallelism, node_count, node_block_size,
                   [&result, volume_cm3](BlockRange range) {
                       for (std::size_t node = range.begin; node < range.end; ++node) {
                           for (std::size_t group = 0; group < energy_group_count; ++group) {
                               result.flux[unknown_index(node, group)] /= volume_cm3[node];
                           }
                       }
                   });

    // S_n = (Fφ)_{n,0} of the forward flux, with the production matrix of the final system.
    const Eigen::VectorXd phi =
        Eigen::Map<const Eigen::VectorXd>(forward_flux.data(), static_cast<Eigen::Index>(rows));
    Eigen::VectorXd f_phi;
    parallel_multiply(final_system.production, phi, f_phi, parallelism);
    std::vector<double> source_per_volume(node_count);
    for_each_range(
        parallelism, node_count, node_block_size, [&source_per_volume, &f_phi](BlockRange range) {
            for (std::size_t node = range.begin; node < range.end; ++node) {
                source_per_volume[node] = f_phi[static_cast<Eigen::Index>(unknown_index(node, 0))];
            }
        });

    // Adjoint normalization ([OURS]): one factor for both groups such that
    // Σ_n V_n φ*_{n,0} S_n = Σ_n V_n S_n.
    const double target = deterministic_sum(parallelism, node_count, node_block_size,
                                            [&volume_cm3, &source_per_volume](std::size_t node) {
                                                return volume_cm3[node] * source_per_volume[node];
                                            });
    const double weighted = deterministic_sum(
        parallelism, node_count, node_block_size,
        [&volume_cm3, &source_per_volume, &result](std::size_t node) {
            return volume_cm3[node] * result.flux[unknown_index(node, 0)] * source_per_volume[node];
        });
    NTS_ASSERT(target > 0.0 && weighted > 0.0,
               "the adjoint normalization needs Σ V S > 0 and a positive adjoint fission weight");
    const double scale = target / weighted;

    for_each_range(parallelism, rows, vector_block_size, [&result, scale](BlockRange range) {
        for (std::size_t index = range.begin; index < range.end; ++index) {
            result.flux[index] *= scale;
        }
    });
    count_fission_entries(result, source_per_volume);
    return result;
}

} // namespace nts
