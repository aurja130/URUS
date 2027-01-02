// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/steady_state.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/diagnostic.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <cstddef>
#include <filesystem>
#include <format>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts {

Diagnostics check_solvable(const ProblemInput& input, const SolverOptions& options,
                           std::span<const NodeCrossSections> cross_sections) {
    // A settings check names the settings document's file: the problem input when that document
    // is in place or absent, else its linked file. The location is `/settings/<name>` in the
    // problem input and `/<name>` in a linked settings file.
    const std::filesystem::path& settings_document =
        input.document_files[static_cast<std::size_t>(InputDocument::settings)];
    const bool in_problem_input = settings_document.empty() || settings_document == input.file;
    const std::string settings_file = (in_problem_input ? input.file : settings_document).string();
    const std::string settings_prefix = in_problem_input ? "/settings/" : "/";

    const std::string file = input.file.string();
    Diagnostics diagnostics;
    if (options.wielandt_shift < minimum_wielandt_shift) {
        diagnostics.push_back(Diagnostic{
            .file = settings_file,
            .location = settings_prefix + "wielandt_shift",
            .entry = {},
            .message = std::format("wielandt_shift {:g} is below the minimum {:g}; a smaller shift "
                                   "cannot move k in the Wielandt iteration",
                                   options.wielandt_shift, minimum_wielandt_shift),
        });
    }

    bool has_production = false;
    bool has_fission_energy = false;
    for (const NodeCrossSections& xs : cross_sections) {
        has_production =
            has_production || (xs.nu_fission_per_cm[0] + xs.nu_fission_per_cm[1] > 0.0);
        has_fission_energy = has_fission_energy ||
                             (xs.kappa_fission_j_per_cm[0] + xs.kappa_fission_j_per_cm[1] > 0.0);
    }
    if (!has_production) {
        diagnostics.push_back(Diagnostic{
            .file = file,
            .location = "cross sections",
            .entry = {},
            .message =
                "no node has fission production (nu Sigma_f), so the problem has no eigenvalue",
        });
    }
    if (!has_fission_energy) {
        diagnostics.push_back(Diagnostic{
            .file = file,
            .location = "cross sections",
            .entry = {},
            .message = "no node has fission energy (kappa Sigma_f), so the flux cannot be scaled "
                       "to the thermal power",
        });
    }
    return diagnostics;
}

NodePowers node_powers(const ReactorDescription& reactor,
                       std::span<const NodeCrossSections> cross_sections,
                       std::span<const double> flux, double thermal_power_w,
                       const Parallelism& parallelism) {
    // TM Eq. (3.10): P^m = V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2), scaled so that Σ P^m = thermal power.
    NodePowers result;
    const std::size_t node_count = reactor.node_count();
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    result.volume_cm3.resize(node_count);
    result.power_w.resize(node_count);
    for_each_range(parallelism, node_count, node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            const std::size_t position = reactor.node_positions[node];
            const std::size_t i = position % nx;
            const std::size_t j = (position / nx) % ny;
            const std::size_t k = position / (nx * ny);
            result.volume_cm3[node] =
                reactor.width_x_cm[i] * reactor.width_y_cm[j] * reactor.width_z_cm[k];
            const NodeCrossSections& xs = cross_sections[node];
            const double fission_energy_per_volume =
                (xs.kappa_fission_j_per_cm[0] * flux[unknown_index(node, 0)]) +
                (xs.kappa_fission_j_per_cm[1] * flux[unknown_index(node, 1)]);
            result.power_w[node] = result.volume_cm3[node] * fission_energy_per_volume;
        }
    });
    // Σ P^m, folded in the deterministic block order of deterministic_sum.
    const double total_w =
        deterministic_sum(parallelism, node_count, node_block_size,
                          [&result](std::size_t node) { return result.power_w[node]; });
    NTS_ASSERT(total_w > 0.0, "the fission power must be positive to scale the flux");

    result.scale = thermal_power_w / total_w;
    const double scale = result.scale;
    for_each_range(parallelism, node_count, node_block_size, [&result, scale](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            result.power_w[node] *= scale;
        }
    });
    return result;
}

void update_corrections(const ReactorDescription& reactor,
                        std::span<const NodeCrossSections> cross_sections,
                        const SolverOptions& options, std::span<const double> flux, double k_eff,
                        CmfdCoupling& coupling, std::span<NodeKernelHistory> kernel_history,
                        CuspingState& cusping, const Parallelism& parallelism,
                        NodalUpdate& update) {
    if (options.kernel == KernelChoice::finite_difference) {
        update.coupling_corrections_updated = false;
        return;
    }
    update.record =
        update_coupling_corrections(reactor, cross_sections, options, flux, k_eff, coupling,
                                    parallelism, {}, kernel_history, &cusping);
    if (!cusping.tips.empty()) {
        update.cusping_update = cusping.last;
    }
}

SteadyState finish_steady_state(const NodalMesh& mesh,
                                std::span<const NodeCrossSections> solve_cross_sections,
                                const SolverOptions& options, double thermal_power_w,
                                const CmfdSystem& initial_system, EigenvalueSolution eigen,
                                const Parallelism& parallelism) {
    SteadyState result;
    result.k_eff = eigen.k_eff;
    result.convergence = eigen.convergence;
    std::vector<double> flux = std::move(eigen.flux);

    NodePowers powers =
        node_powers(mesh.solve(), solve_cross_sections, flux, thermal_power_w, parallelism);
    const double scale = powers.scale;
    for_each_range(parallelism, flux.size(), vector_block_size, [&flux, scale](BlockRange range) {
        for (std::size_t index = range.begin; index < range.end; ++index) {
            flux[index] *= scale;
        }
    });

    // TM Eq. (9.1): the adjoint on the final system, solved after the power scaling so that its
    // normalization refers to the flux of the result. It runs on the solve mesh (§3).
    if (options.adjoint && result.convergence.converged) {
        const CmfdSystem& final_system = eigen.final_system ? *eigen.final_system : initial_system;
        result.adjoint = solve_adjoint(final_system, flux, powers.volume_cm3, options, parallelism);
    }
    // §3: the results are per coarse node.
    if (mesh.refined()) {
        result.flux = mesh.average_flux(std::span<const double>(flux));
        result.nodal_flux = std::move(flux);
    } else {
        result.flux = std::move(flux);
    }
    result.volume_cm3 = mesh.sum_parts(std::move(powers.volume_cm3));
    result.power_w = mesh.sum_parts(std::move(powers.power_w));
    if (result.adjoint && mesh.refined()) {
        result.nodal_adjoint_flux = std::move(result.adjoint->flux);
        result.adjoint->flux =
            mesh.average_flux(std::span<const double>(result.nodal_adjoint_flux));
    }
    return result;
}

SteadyState solve_steady_state(const NodalMesh& mesh,
                               std::span<const NodeCrossSections> cross_sections,
                               const SolverOptions& options, double thermal_power_w,
                               const Parallelism& parallelism) {
    NTS_ASSERT(thermal_power_w > 0.0, "the thermal power must be positive");
    NTS_ASSERT(cross_sections.size() == mesh.coarse().node_count(),
               "one cross-section set is needed per node");

    const ReactorDescription& reactor = mesh.solve();
    std::vector<NodeCrossSections> storage;
    const std::span<const NodeCrossSections> solve_xs = mesh.expand(cross_sections, storage);
    CmfdCoupling coupling = make_cmfd_coupling(reactor, solve_xs);
    const CmfdSystem system = assemble_cmfd_system(reactor, coupling, solve_xs, parallelism);
    // Nodal kernels: each outer iteration updates D̂ (TM §6.1) and rebuilds the system.
    std::vector<NodeKernelHistory> kernel_history(solve_xs.size());
    NodalUpdateHook hook;
    if (options.kernel != KernelChoice::finite_difference) {
        hook = [&reactor, &solve_xs, &options, &coupling, &kernel_history,
                &parallelism](std::span<const double> flux, double k_eff, bool /*tests_held*/) {
            NodalUpdate update;
            update.record = update_coupling_corrections(reactor, solve_xs, options, flux, k_eff,
                                                        coupling, parallelism, {}, kernel_history);
            update.system = assemble_cmfd_system(reactor, coupling, solve_xs, parallelism);
            return update;
        };
    }
    EigenvalueSolution eigen = solve_eigenvalue(system, options, parallelism, hook);
    SteadyState steady = finish_steady_state(mesh, solve_xs, options, thermal_power_w, system,
                                             std::move(eigen), parallelism);
    if (options.kernel != KernelChoice::finite_difference) {
        steady.coupling_corrections = std::move(coupling.d_hat);
        steady.kernel_history = std::move(kernel_history);
    }
    return steady;
}

SteadyState solve_steady_state(const ReactorDescription& reactor,
                               std::span<const NodeCrossSections> cross_sections,
                               const SolverOptions& options, double thermal_power_w,
                               const Parallelism& parallelism) {
    const NodalMesh mesh(reactor);
    return solve_steady_state(mesh, cross_sections, options, thermal_power_w, parallelism);
}

} // namespace nts
