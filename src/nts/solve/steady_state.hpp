// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The steady state without feedback: cross sections at the given node states, the CMFD
// eigenvalue problem with the coupling corrections of the nodal kernels, and the flux scaled to
// the thermal power (TM §3.3, §4, §6).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <optional>
#include <span>
#include <vector>

namespace nts {

struct SteadyState {
    double k_eff = 0.0;
    // Node-average flux in cm^-2 s^-1, unknown_index layout, scaled by TM Eq. (3.10) so that
    // Σ_m V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2) = thermal_power_w.
    std::vector<double> flux;
    std::vector<double> power_w;    // per node: V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2), W
    std::vector<double> volume_cm3; // per node: h_x h_y h_z
    ConvergenceState convergence;
    // Present exactly when options.adjoint and convergence.converged (milestone 1 plan §3 1.7).
    std::optional<AdjointSolution> adjoint;
    // The scaled flux of the nodal mesh (problem input contract §3), unknown_index layout over the
    // solve nodes, from which a transient starts; empty when it is `flux` itself (m = 1).
    std::vector<double> nodal_flux;
    // The adjoint flux of the solve nodes, which weights the edits of a transient; empty when it is
    // `adjoint->flux` itself (m = 1) or without an adjoint.
    std::vector<double> nodal_adjoint_flux;
    // The coupling corrections D̂ of the final system on the nodal mesh (CmfdCoupling::d_hat), from
    // which a transient starts; empty with finite differences, where they are 0.
    std::vector<double> coupling_corrections;
    // What the hybrid choice remembers of each solve node at the end of the solve (TM §5.8), so
    // that a transient keeps the kernels of the steady state; empty with finite differences.
    std::vector<NodeKernelHistory> kernel_history;
    // The neighbour states of the coarse nodes at the end of the solve (TM §7.6), which a transient
    // keeps; empty without the correction.
    std::vector<NeighbourState> neighbour_states;
    // How high the flux stands in the materials of the partly rodded nodes at the end of the solve
    // (TM §8.3); empty without the correction or without such nodes.
    std::vector<TipShape> tip_shapes;
};

// One nodal update of a steady solve with its records, into `update`: the coupling corrections and,
// where nodes have a rod tip, their shapes (TM §8.3). With finite differences there is none.
void update_corrections(const ReactorDescription& reactor,
                        std::span<const NodeCrossSections> cross_sections,
                        const SolverOptions& options, std::span<const double> flux, double k_eff,
                        CmfdCoupling& coupling, std::span<NodeKernelHistory> kernel_history,
                        CuspingState& cusping, const Parallelism& parallelism, NodalUpdate& update);

// The smallest accepted Wielandt shift (TM Eq. (4.8)). k_s = k + shift rounds to k once the
// shift falls to about 1e-16·k; the shifted right-hand side (1/k − 1/k_s)Fφ then vanishes and
// the outer iteration cannot move φ. The floor keeps a wide margin above that point.
inline constexpr double minimum_wielandt_shift = 1.0e-6;

// Checks that the options ask only for what this engine version provides and that the data can
// give an eigenvalue and a power (output contract §6, "Methods this engine version provides"):
// a nodal kernel (options.kernel != finite_difference) is accepted on any reactor (TM §6.1, with
// the transverse leakage of TM §5.2);
// wielandt_shift >= minimum_wielandt_shift; some node with
// νΣ_f1 + νΣ_f2 > 0 and some node with κΣ_f1 + κΣ_f2 > 0. One diagnostic per failed check. The
// settings checks name the file that holds the settings document (the problem input when that
// document is in place or absent, else its linked file), at `/settings/<name>` in the problem
// input and `/<name>` in a settings file. The data checks name the problem input at
// "cross sections".
[[nodiscard]] Diagnostics check_solvable(const ProblemInput& input, const SolverOptions& options,
                                         std::span<const NodeCrossSections> cross_sections);

// The node powers of a flux (TM Eq. (3.10)): P^m = V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2), scaled by
// `scale` so that Σ_m P^m = thermal_power_w. `flux` is unscaled (unknown_index layout).
struct NodePowers {
    std::vector<double> volume_cm3; // per node: h_x h_y h_z
    std::vector<double> power_w;    // per node, scaled, W
    double scale = 0.0;             // thermal_power_w / Σ_m V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2)
};

// Precondition: cross_sections.size() == reactor.node_count(); thermal_power_w > 0.
[[nodiscard]] NodePowers node_powers(const ReactorDescription& reactor,
                                     std::span<const NodeCrossSections> cross_sections,
                                     std::span<const double> flux, double thermal_power_w,
                                     const Parallelism& parallelism);

// Assembles the steady state from the eigenvalue solution `eigen` of the solve mesh (flux
// unscaled, unknown_index layout over the solve nodes; `solve_cross_sections` are the solve nodes'
// cross sections): the flux is scaled by the factor of node_powers, and with options.adjoint and a
// converged solve the adjoint is solved (TM Eq. (9.1)) on eigen.final_system, or on
// `initial_system` when there is none. The result is per coarse node (§3): the flux and adjoint
// flux volume-averaged, the power and volume summed over the parts.
[[nodiscard]] SteadyState
finish_steady_state(const NodalMesh& mesh, std::span<const NodeCrossSections> solve_cross_sections,
                    const SolverOptions& options, double thermal_power_w,
                    const CmfdSystem& initial_system, EigenvalueSolution eigen,
                    const Parallelism& parallelism);

// Builds the coupling (make_cmfd_coupling), the system (assemble_cmfd_system), solves the
// eigenvalue (solve_eigenvalue with `options`) and scales the flux to `thermal_power_w`. For a
// nodal kernel the coupling corrections are updated in the eigenvalue iteration
// (update_coupling_corrections, then assemble_cmfd_system); for finite differences D̂ = 0 and
// the iteration is the finite-difference one. The result of a solve that did not converge is
// returned the same way, with convergence.converged == false. With options.adjoint and a converged
// forward solve, the adjoint is solved on the final system (solve_adjoint, TM Eq. (9.1)) after the
// flux scaling, so the forward results are unchanged.
// Preconditions: check_solvable(…) is empty; cross_sections.size() == mesh.coarse().node_count();
// thermal_power_w > 0. The solve runs on mesh.solve() with the expanded cross sections (§3); the
// result is per coarse node.
[[nodiscard]] SteadyState solve_steady_state(const NodalMesh& mesh,
                                             std::span<const NodeCrossSections> cross_sections,
                                             const SolverOptions& options, double thermal_power_w,
                                             const Parallelism& parallelism);

// solve_steady_state on the mesh of `reactor` (NodalMesh(reactor)).
[[nodiscard]] SteadyState solve_steady_state(const ReactorDescription& reactor,
                                             std::span<const NodeCrossSections> cross_sections,
                                             const SolverOptions& options, double thermal_power_w,
                                             const Parallelism& parallelism);

} // namespace nts
