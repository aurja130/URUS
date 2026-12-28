// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/kinetics/transient.hpp"

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/invariant.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/knob_schedule.hpp"
#include "nts/kinetics/reactivity.hpp"
#include "nts/kinetics/time_integration.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/solve/inner_solve.hpp"
#include "nts/solve/neighbour_correction.hpp"
#include "nts/solve/nodal_mesh.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::kinetics {
namespace {

// The knob values of one time level.
struct Knobs {
    std::vector<double> rod_bank_position;
    double boron_change_ppm = 0.0;

    [[nodiscard]] bool operator==(const Knobs&) const = default;
};

Knobs knobs_at(const Problem& problem, const KnobSchedules& schedules, double time_s) {
    Knobs knobs{.rod_bank_position = problem.input.control_signals.rod_bank_position};
    for (std::size_t bank = 0; bank < schedules.rod_banks.size(); ++bank) {
        const std::optional<KnobTable>& table = schedules.rod_banks[bank];
        if (table) {
            knobs.rod_bank_position[bank] = knob_value(*table, time_s);
        }
    }
    if (schedules.boron_change_ppm) {
        knobs.boron_change_ppm = knob_value(*schedules.boron_change_ppm, time_s);
    }
    return knobs;
}

// The cross sections of the nodes of the input at `knobs`: their states with the boron change
// added, the rod banks at their positions, and the neighbour states of `steady` and the poison
// densities `poisons` held.
CrossSectionField cross_sections_at(const Problem& problem, std::span<const NodeState> node_states,
                                    const SteadyState& steady,
                                    const std::optional<PoisonDensities>& poisons,
                                    const Knobs& knobs) {
    std::vector<NodeState> states(node_states.begin(), node_states.end());
    for (NodeState& state : states) {
        state.boron_ppm += knobs.boron_change_ppm;
    }
    CrossSectionField field = evaluate_cross_sections(problem, states, knobs.rod_bank_position);
    apply_neighbour_correction(field.nodes, steady.neighbour_states);
    if (poisons) {
        apply_poison_absorption(field.nodes, *poisons);
    }
    return field;
}

// The core's data at the knob values of one level: the cross sections of the solve nodes, the
// coupling with its corrections D̂, and the system they give. The cross sections are evaluated again
// only when a knob has moved; D̂ is kept until the next nodal update.
class CoreData {
public:
    // The coupling corrections and the kernel history are those of `steady`, both empty with finite
    // differences.
    CoreData(const Problem& problem, const NodalMesh& mesh, std::span<const NodeState> node_states,
             const std::optional<PoisonDensities>& poisons, const SteadyState& steady,
             const Parallelism& parallelism)
        : problem_(&problem), mesh_(&mesh), node_states_(node_states.begin(), node_states.end()),
          poisons_(&poisons), steady_(&steady), parallelism_(&parallelism),
          steady_kernel_history_(steady.kernel_history) {
        coupling_.d_hat = steady.coupling_corrections;
    }

    void set_knobs(const Knobs& knobs) {
        if (!stale_ && knobs_ && *knobs_ == knobs) {
            return;
        }
        evaluate(knobs);
    }

    void set_state(const Knobs& knobs, std::span<const NodeState> node_states) {
        node_states_.assign(node_states.begin(), node_states.end());
        evaluate(knobs);
    }

    // What the nodal updates of a step change, kept so that a rejected step leaves no trace.
    void save() {
        saved_corrections_ = coupling_.d_hat;
        saved_removal_ = removal_;
    }
    void restore() {
        coupling_.d_hat = saved_corrections_;
        removal_ = saved_removal_;
        stale_ = true;
    }

    // Whether the step makes nodal updates (TM §11.7): a removal cross section has changed by the
    // threshold or more since the last one, or since the steady state.
    [[nodiscard]] bool needs_nodal_update(double threshold) const {
        if (problem_->input.solver_options.kernel == KernelChoice::finite_difference) {
            return false;
        }
        double largest = 0.0;
        for (std::size_t node = 0; node < nodes_.size(); ++node) {
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                const double before = removal_[node][g];
                largest =
                    std::max(largest, std::abs(nodes_[node].removal_per_cm[g] - before) / before);
            }
        }
        return largest >= threshold;
    }

    // New D̂ from the flux of the step (TM §11.6) and the system with it. Each update starts from
    // the kernel history of the steady state: a node it kept on NEM stays there, the others follow
    // TM Eq. (5.27).
    NodalUpdateRecord update_corrections(const Eigen::VectorXd& flux,
                                         const Eigen::VectorXd& added_leakage, double k_eff) {
        const auto values = [](const Eigen::VectorXd& vector) {
            return std::span<const double>(vector.data(), static_cast<std::size_t>(vector.size()));
        };
        std::vector<NodeKernelHistory> kernel_history(steady_kernel_history_.begin(),
                                                      steady_kernel_history_.end());
        const NodalUpdateRecord record = update_coupling_corrections(
            mesh_->solve(), nodes_, problem_->input.solver_options, values(flux), k_eff, coupling_,
            *parallelism_, values(added_leakage), kernel_history);
        system_ = assemble_cmfd_system(mesh_->solve(), coupling_, nodes_, *parallelism_);
        store_removal();
        return record;
    }

    [[nodiscard]] std::span<const NodeCrossSections> nodes() const { return nodes_; }
    [[nodiscard]] std::span<const NodeState> node_states() const { return node_states_; }
    [[nodiscard]] const CmfdSystem& system() const { return system_; }
    [[nodiscard]] const std::vector<double>& coupling_corrections() const {
        return coupling_.d_hat;
    }
    [[nodiscard]] std::int64_t clamped_nodes() const {
        std::size_t count = 0;
        for (const auto& [below, above] : coarse_.clamp_counts) {
            count += below + above;
        }
        return static_cast<std::int64_t>(count);
    }

private:
    void evaluate(const Knobs& knobs) {
        coarse_ = cross_sections_at(*problem_, node_states_, *steady_, *poisons_, knobs);
        nodes_ = mesh_->expand(coarse_.nodes, expanded_);
        CmfdCoupling rebuilt = make_cmfd_coupling(mesh_->solve(), nodes_);
        if (!coupling_.d_hat.empty()) {
            NTS_ASSERT(coupling_.d_hat.size() == rebuilt.d_hat.size(),
                       "the coupling corrections are those of the nodal mesh");
            rebuilt.d_hat = std::move(coupling_.d_hat);
        }
        coupling_ = std::move(rebuilt);
        system_ = assemble_cmfd_system(mesh_->solve(), coupling_, nodes_, *parallelism_);
        if (!knobs_) {
            store_removal();
        }
        knobs_ = knobs;
        stale_ = false;
    }

    void store_removal() {
        removal_.resize(nodes_.size());
        for (std::size_t node = 0; node < nodes_.size(); ++node) {
            removal_[node] = nodes_[node].removal_per_cm;
        }
    }

    const Problem* problem_;
    const NodalMesh* mesh_;
    std::vector<NodeState> node_states_;
    const std::optional<PoisonDensities>* poisons_;
    const SteadyState* steady_;
    const Parallelism* parallelism_;
    std::span<const NodeKernelHistory> steady_kernel_history_;
    std::optional<Knobs> knobs_;
    CrossSectionField coarse_;
    std::vector<NodeCrossSections> expanded_;
    std::span<const NodeCrossSections> nodes_;
    CmfdCoupling coupling_;
    CmfdSystem system_;
    // Σ̂_r of TM §11.7: the removal cross sections at the last nodal update.
    std::vector<std::array<double, energy_group_count>> removal_;
    std::vector<double> saved_corrections_;
    std::vector<std::array<double, energy_group_count>> saved_removal_;
    bool stale_ = false; // the system is that of a rejected step
};

Eigen::Index row_of(std::size_t node, std::size_t group) {
    return static_cast<Eigen::Index>(unknown_index(node, group));
}

// ψ = λ_0 (νΣ_f1 φ_1 + νΣ_f2 φ_2) of one node.
double fission_source(const NodeCrossSections& xs, const Eigen::VectorXd& flux, std::size_t node,
                      double inverse_k) {
    return inverse_k * ((xs.nu_fission_per_cm[0] * flux(row_of(node, 0))) +
                        (xs.nu_fission_per_cm[1] * flux(row_of(node, 1))));
}

// The committed state at a time level, over the solve nodes.
struct KineticState {
    Eigen::VectorXd flux;                       // φ^{n-1}
    Eigen::VectorXd flux_before;                // φ^{n-2}
    Eigen::VectorXd residual;                   // R^{n-1}, TM Eq. (11.8)
    std::vector<PastFissionSource> source;      // ψ^{n-2}, ψ^{n-1} per node
    std::vector<PrecursorDensities> precursors; // C_k^{n-1} per node
    double step_before_s = 0.0;                 // Δt_{n-1}; 0 at the start
};

// How one step is taken (TM §11.2, §11.4).
struct StepRule {
    double step_s = 0.0;
    double theta = 1.0;
    bool guess = false;      // the first guess grows with α of TM Eq. (11.3)
    bool transform = false;  // α enters the equations too, else 0 there
    double step_ratio = 0.0; // γ of TM Eq. (11.5); 0 for the linear source
};

StepRule step_rule(const TransientOptions& options, double step_s, double step_before_s,
                   bool after_jump) {
    StepRule rule{.step_s = step_s, .theta = after_jump ? 1.0 : options.theta};
    if (after_jump || step_before_s == 0.0) {
        return rule;
    }
    rule.guess = true;
    const double ratio = step_s / step_before_s;
    // The excess lets steps that are equal up to round-off pass a limit of 1.
    constexpr double round_off = 1.0e-9;
    const double limit = options.transform_step_ratio_limit * (1.0 + round_off);
    rule.transform = options.exponential_transform && std::max(ratio, 1.0 / ratio) <= limit;
    // A step that is so much longer takes the linear source: the parabola would extrapolate the
    // slope of the short step far beyond it (TM §11.3).
    rule.step_ratio = ratio <= limit ? ratio : 0.0;
    return rule;
}

// The fixed-source problem A φ^n = s of TM Eq. (11.7) and what recovers R^n from its solution.
struct StepProblem {
    Eigen::VectorXd right_hand_side;   // S_g + S̃_d in the fast row, S_g in the thermal row
    Eigen::VectorXd guess;             // φ^{n-1} e^{αΔt}, with or without the transform
    Eigen::VectorXd theta_removal;     // 1/(θvΔt) + α/v
    Eigen::VectorXd theta_source;      // S_g
    Eigen::VectorXd prompt;            // β_p λ_0 in the fast rows, else 0
    Eigen::VectorXd held_back;         // (β − ω) λ_0 in the fast rows, else 0
    std::vector<GroupWeights> weights; // per node
};

StepProblem make_step(const CoreData& core, const KineticState& state, const StepRule& rule,
                      double exponent_limit, double inverse_k, const Parallelism& parallelism) {
    const std::span<const NodeCrossSections> nodes = core.nodes();
    const Eigen::Index size = state.flux.size();
    StepProblem step{.right_hand_side = Eigen::VectorXd(size),
                     .guess = Eigen::VectorXd(size),
                     .theta_removal = Eigen::VectorXd(size),
                     .theta_source = Eigen::VectorXd(size),
                     .prompt = Eigen::VectorXd::Zero(size),
                     .held_back = Eigen::VectorXd::Zero(size),
                     .weights = std::vector<GroupWeights>(nodes.size())};
    for_each_range(parallelism, nodes.size(), node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            const NodeCrossSections& xs = nodes[node];
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                const Eigen::Index row = row_of(node, g);
                // Without the transform α still gives the first guess (TM §11.2).
                const double growth =
                    rule.guess ? inverse_period(state.flux(row), state.flux_before(row),
                                                state.step_before_s, rule.step_s, exponent_limit)
                               : 0.0;
                const double alpha = rule.transform ? growth : 0.0;
                const ThetaTerms terms =
                    theta_terms(rule.theta, alpha, xs.inverse_velocity_s_per_cm[g], rule.step_s,
                                state.flux(row), state.residual(row));
                step.guess(row) = state.flux(row) * std::exp(growth * rule.step_s);
                step.theta_removal(row) = terms.removal;
                step.theta_source(row) = terms.source;
                step.right_hand_side(row) = terms.source;
            }
            step.weights[node] =
                group_weights(xs.decay_constant_per_s, rule.step_s, rule.step_ratio);
            const DelayedSource delayed =
                delayed_source(xs.delayed_fraction, xs.decay_constant_per_s, step.weights[node],
                               state.precursors[node], state.source[node]);
            const Eigen::Index fast = row_of(node, 0);
            step.right_hand_side(fast) += delayed.known;
            step.held_back(fast) = inverse_k * (delayed.total_fraction - delayed.weight);
            step.prompt(fast) = inverse_k * (1.0 - delayed.total_fraction + delayed.weight);
        }
    });
    return step;
}

// A = M + diag(1/(θvΔt) + α/v) − β_p λ_0 F (TM Eq. (11.7)), with M of the current D̂.
SparseMatrix step_matrix(const CmfdSystem& system, const StepProblem& step,
                         const Parallelism& parallelism) {
    SparseMatrix matrix = system.migration - (step.prompt.asDiagonal() * system.production);
    matrix.makeCompressed();
    for_each_range(parallelism, static_cast<std::size_t>(matrix.rows()), vector_block_size,
                   [&](BlockRange range) {
                       for (std::size_t row = range.begin; row < range.end; ++row) {
                           const auto i = static_cast<Eigen::Index>(row);
                           matrix.coeffRef(i, i) += step.theta_removal(i);
                       }
                   });
    return matrix;
}

// What the step adds to the transverse leakage of the nodal problems (TM Eq. (11.10)):
// (1/(θvΔt) + α/v) φ − S_g, and (β − ω) ψ − S̃_d in the fast group. The defect s − A φ of the solve
// goes with it, so that the nodal problems hold the balance of the flux they are given (as R^n).
Eigen::VectorXd added_leakage(const CmfdSystem& system, const StepProblem& step,
                              const Eigen::VectorXd& flux, const Eigen::VectorXd& defect,
                              const Parallelism& parallelism) {
    Eigen::VectorXd production;
    parallel_multiply(system.production, flux, production, parallelism);
    return step.theta_removal.cwiseProduct(flux) - step.right_hand_side + defect +
           step.held_back.cwiseProduct(production);
}

// The nodal updates of one step or of all (output contract §6).
struct NodalUpdateSummary {
    std::int64_t updates = 0;
    std::int64_t skipped_face_updates = 0;
    double largest_ratio = 0.0; // the largest |D̂|/D̃ after any update
    double power_change = 0.0;  // the largest change of a node power by the last update

    void add(const NodalUpdateRecord& record) {
        ++updates;
        skipped_face_updates += record.skipped_face_updates;
        largest_ratio = std::max(largest_ratio, record.largest_coupling_correction_ratio);
    }

    // The updates of a later pass of the same step.
    void add(const NodalUpdateSummary& later) {
        updates += later.updates;
        skipped_face_updates += later.skipped_face_updates;
        largest_ratio = std::max(largest_ratio, later.largest_ratio);
        if (later.updates > 0) {
            power_change = later.power_change;
        }
    }
};

// The solution of a step, with δ_2 of TM Eq. (11.9) from the returned flux and the last matrix.
struct StepSolution {
    Eigen::VectorXd flux;
    Eigen::VectorXd defect; // s − A φ
    double residual = 0.0;
    std::int64_t iterations = 0;
    bool accepted = false;
    NodalUpdateSummary nodal;
};

// Solves A φ = s from solution.flux on.
void solve_linear(const SparseMatrix& matrix, const StepProblem& step, const CmfdLayout& layout,
                  const TransientOptions& options, const Parallelism& parallelism,
                  StepSolution& solution) {
    const auto residual_norm = [&] {
        parallel_multiply(matrix, solution.flux, solution.defect, parallelism);
        solution.defect = step.right_hand_side - solution.defect;
        return std::sqrt(parallel_dot(solution.defect, solution.defect, parallelism));
    };
    const double source_norm =
        std::sqrt(parallel_dot(step.right_hand_side, step.right_hand_side, parallelism));
    const double target = options.step_residual_tolerance * source_norm;
    double norm = residual_norm();
    std::int64_t iterations = 0;
    // One solve reaches the target but for the drift between BiCGSTAB's recurrence residual and
    // the true one, so it aims at half of it and starts again from the true residual if needed.
    constexpr double aim = 0.5;
    while (std::isfinite(norm) && norm > target && iterations < options.step_iteration_limit) {
        const InnerSolveResult inner =
            solve_inner(layout, matrix, step.right_hand_side, solution.flux, aim * target / norm,
                        options.step_iteration_limit - iterations, parallelism);
        iterations += inner.iterations;
        norm = residual_norm();
        if (inner.iterations == 0) {
            break; // a breakdown at the start: no iteration can help
        }
    }
    solution.iterations += iterations;
    solution.residual = source_norm > 0.0 ? norm / source_norm : norm;
    solution.accepted = std::isfinite(norm) && norm <= target && solution.flux.allFinite();
}

// The largest relative change of the fission power of a solve node from `before` to `after`.
double largest_power_change(std::span<const NodeCrossSections> nodes, const Eigen::VectorXd& before,
                            const Eigen::VectorXd& after, const Parallelism& parallelism) {
    const auto power = [&nodes](const Eigen::VectorXd& flux, std::size_t node) {
        return (nodes[node].kappa_fission_j_per_cm[0] * flux(row_of(node, 0))) +
               (nodes[node].kappa_fission_j_per_cm[1] * flux(row_of(node, 1)));
    };
    return reduce_blocks(
        parallelism, nodes.size(), node_block_size, 0.0,
        [&](BlockRange range) {
            double largest = 0.0;
            for (std::size_t node = range.begin; node < range.end; ++node) {
                const double now = power(after, node);
                if (now != 0.0) {
                    largest = std::max(largest, std::abs((now - power(before, node)) / now));
                }
            }
            return largest;
        },
        [](double a, double b) { return std::max(a, b); });
}

// The flux of the step. When the cross sections have moved enough since the last nodal update, the
// coupling corrections are updated from it and the step is solved again until the node powers hold
// (TM §11.7); a step in which they do not within the limit of updates is not accepted.
StepSolution solve_step(CoreData& core, const StepProblem& step, const TransientOptions& options,
                        double inverse_k, const Parallelism& parallelism) {
    StepSolution solution;
    solution.flux = step.guess;
    const auto solve = [&] {
        const SparseMatrix matrix = step_matrix(core.system(), step, parallelism);
        solve_linear(matrix, step, core.system().layout, options, parallelism, solution);
    };
    solve();
    bool settled = !core.needs_nodal_update(options.nodal_update_threshold);
    while (!settled && solution.accepted && solution.nodal.updates < options.nodal_update_limit) {
        const Eigen::VectorXd added =
            added_leakage(core.system(), step, solution.flux, solution.defect, parallelism);
        solution.nodal.add(core.update_corrections(solution.flux, added, 1.0 / inverse_k));
        const Eigen::VectorXd before = solution.flux;
        solve();
        solution.nodal.power_change =
            largest_power_change(core.nodes(), before, solution.flux, parallelism);
        settled = solution.nodal.power_change <= options.nodal_update_tolerance;
    }
    solution.accepted = solution.accepted && settled;
    return solution;
}

// Commits an accepted step: R^n, C_k^n (TM Eq. (11.4)), ψ^n and the fluxes. R^n is (11.8) plus the
// defect s − A φ, which is the balance of the flux itself: (11.8) alone holds the defect of the
// linear solve, a fraction of a source that grows as 1/Δt, and would hand it to the next step.
void commit(const CoreData& core, const StepProblem& step, const StepRule& rule, double inverse_k,
            StepSolution solution, KineticState& state, const Parallelism& parallelism) {
    Eigen::VectorXd& flux = solution.flux;
    const std::span<const NodeCrossSections> nodes = core.nodes();
    for_each_range(parallelism, nodes.size(), node_block_size, [&](BlockRange range) {
        for (std::size_t node = range.begin; node < range.end; ++node) {
            const NodeCrossSections& xs = nodes[node];
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                const Eigen::Index row = row_of(node, g);
                state.residual(row) = (step.theta_removal(row) * flux(row)) -
                                      step.theta_source(row) + solution.defect(row);
            }
            const double source = fission_source(xs, flux, node, inverse_k);
            state.precursors[node] =
                advance_precursors(xs.delayed_fraction, xs.decay_constant_per_s, step.weights[node],
                                   state.precursors[node], state.source[node], source);
            state.source[node] = {.before_previous = state.source[node].previous,
                                  .previous = source};
        }
    });
    state.flux_before = std::exchange(state.flux, std::move(flux));
    state.step_before_s = rule.step_s;
}

// The state of the converged steady state (TM §11.4): R = 0, precursors in equilibrium.
KineticState start_state(const CoreData& core, const SteadyState& steady, double inverse_k) {
    const std::vector<double>& flux = steady.nodal_flux.empty() ? steady.flux : steady.nodal_flux;
    const std::span<const NodeCrossSections> nodes = core.nodes();
    NTS_ASSERT(flux.size() == nodes.size() * energy_group_count,
               "the steady flux is that of the nodal mesh");
    const auto size = static_cast<Eigen::Index>(flux.size());
    KineticState state;
    state.flux = Eigen::Map<const Eigen::VectorXd>(flux.data(), size);
    state.flux_before = state.flux;
    state.residual = Eigen::VectorXd::Zero(size);
    state.source.resize(nodes.size());
    state.precursors.resize(nodes.size());
    for (std::size_t node = 0; node < nodes.size(); ++node) {
        const double source = fission_source(nodes[node], state.flux, node, inverse_k);
        state.source[node] = {.before_previous = source, .previous = source};
        state.precursors[node] = equilibrium_precursors(nodes[node].delayed_fraction,
                                                        nodes[node].decay_constant_per_s, source);
    }
    return state;
}

double node_volume_cm3(const ReactorDescription& reactor, std::size_t node) {
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    const std::size_t position = reactor.node_positions[node];
    return reactor.width_x_cm[position % nx] * reactor.width_y_cm[(position / nx) % ny] *
           reactor.width_z_cm[position / (nx * ny)];
}

// The fission power of each solve node, V^m (κΣ_f1 φ_1 + κΣ_f2 φ_2) (TM Eq. (3.10)).
std::vector<double> solve_node_powers(const ReactorDescription& reactor,
                                      std::span<const NodeCrossSections> nodes,
                                      const Eigen::VectorXd& flux) {
    std::vector<double> power_w(nodes.size());
    for (std::size_t node = 0; node < nodes.size(); ++node) {
        power_w[node] = node_volume_cm3(reactor, node) *
                        ((nodes[node].kappa_fission_j_per_cm[0] * flux(row_of(node, 0))) +
                         (nodes[node].kappa_fission_j_per_cm[1] * flux(row_of(node, 1))));
    }
    return power_w;
}

// The adjoint-weighted edits of the levels (TM §9.2, §9.3), with the operators of the single causes
// kept until their knob or D̂ moves.
class LevelEdits {
public:
    // `core` stands at the start, with the knobs `start`. Precondition: steady.adjoint.
    LevelEdits(const Problem& problem, const NodalMesh& mesh,
               std::span<const NodeState> node_states,
               const std::optional<PoisonDensities>& poisons, const SteadyState& steady,
               const CoreData& core, Knobs start, const Parallelism& parallelism)
        : problem_(&problem), mesh_(&mesh), node_states_(node_states), poisons_(&poisons),
          steady_(&steady), parallelism_(&parallelism), inverse_k_(1.0 / steady.k_eff),
          start_(std::move(start)), start_nodes_(core.nodes().begin(), core.nodes().end()),
          initial_(core.system()), start_corrections_(core.coupling_corrections()),
          rods_at_(start_), boron_at_(start_) {
        NTS_ASSERT(steady.adjoint.has_value(), "the edits are weighted with the adjoint flux");
        std::vector<double> volume_cm3(start_nodes_.size());
        for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
            volume_cm3[node] = node_volume_cm3(mesh.solve(), node);
        }
        weight_ = adjoint_weight(steady.nodal_adjoint_flux.empty() ? steady.adjoint->flux
                                                                   : steady.nodal_adjoint_flux,
                                 volume_cm3);
    }

    // The edits of the level at `knobs`, whose data `core` holds; `corrections_moved` when the step
    // made nodal updates.
    AdjointEdits evaluate(const CoreData& core, const Knobs& knobs, const Eigen::VectorXd& flux,
                          bool corrections_moved) {
        Knobs rods = start_;
        rods.rod_bank_position = knobs.rod_bank_position;
        renew(rods, rods_at_, rods_);
        Knobs boron = start_;
        boron.boron_change_ppm = knobs.boron_change_ppm;
        renew(boron, boron_at_, boron_);
        if (problem_->input.coupling_options.feedback) {
            doppler_ = thermal_cause(core.node_states(), true);
            moderator_ = thermal_cause(core.node_states(), false);
        }
        if (corrections_moved) {
            corrections_ = system_of(start_nodes_, core.coupling_corrections());
        }
        const auto pointer = [](const std::optional<CmfdSystem>& system) {
            return system ? &*system : nullptr;
        };
        const PointKineticsParameters parameters =
            point_kinetics_parameters(weight_, core.nodes(), inverse_k_, flux, *parallelism_);
        if (start_source_ == 0.0) {
            start_source_ = parameters.weighted_fission_source;
        }
        return AdjointEdits{
            .reactivity =
                reactivity(weight_,
                           ReactivityOperators{.current = &core.system(),
                                               .initial = &initial_,
                                               .rods = pointer(rods_),
                                               .boron = pointer(boron_),
                                               .doppler = pointer(doppler_),
                                               .moderator = pointer(moderator_),
                                               .coupling_corrections = pointer(corrections_)},
                           inverse_k_, flux, parameters.weighted_fission_source, *parallelism_),
            .point_kinetics = parameters,
            .amplitude = parameters.weighted_fission_source / start_source_};
    }

private:
    [[nodiscard]] CmfdSystem system_of(std::span<const NodeCrossSections> nodes,
                                       const std::vector<double>& corrections) const {
        CmfdCoupling coupling = make_cmfd_coupling(mesh_->solve(), nodes);
        if (!corrections.empty()) {
            coupling.d_hat = corrections;
        }
        return assemble_cmfd_system(mesh_->solve(), coupling, nodes, *parallelism_);
    }

    // The operator with T_D alone, or T_m and ρ_m alone, from `now`.
    [[nodiscard]] CmfdSystem thermal_cause(std::span<const NodeState> now, bool doppler) const {
        std::vector<NodeState> states(node_states_.begin(), node_states_.end());
        for (std::size_t node = 0; node < states.size(); ++node) {
            if (doppler) {
                states[node].doppler_temperature_k = now[node].doppler_temperature_k;
            } else {
                states[node].moderator_temperature_k = now[node].moderator_temperature_k;
                states[node].moderator_density_kg_m3 = now[node].moderator_density_kg_m3;
            }
        }
        const CrossSectionField field =
            cross_sections_at(*problem_, states, *steady_, *poisons_, start_);
        std::vector<NodeCrossSections> storage;
        return system_of(mesh_->expand(field.nodes, storage), start_corrections_);
    }

    // The operator with one knob moved, none while it stands at the start.
    void renew(const Knobs& knobs, Knobs& at, std::optional<CmfdSystem>& system) const {
        if (knobs == at) {
            return;
        }
        at = knobs;
        if (knobs == start_) {
            system.reset();
            return;
        }
        const CrossSectionField field =
            cross_sections_at(*problem_, node_states_, *steady_, *poisons_, knobs);
        std::vector<NodeCrossSections> storage;
        system = system_of(mesh_->expand(field.nodes, storage), start_corrections_);
    }

    const Problem* problem_;
    const NodalMesh* mesh_;
    std::span<const NodeState> node_states_;
    const std::optional<PoisonDensities>* poisons_;
    const SteadyState* steady_;
    const Parallelism* parallelism_;
    double inverse_k_;
    Knobs start_;
    std::vector<NodeCrossSections> start_nodes_;
    CmfdSystem initial_;
    std::vector<double> start_corrections_;
    Knobs rods_at_;
    Knobs boron_at_;
    std::optional<CmfdSystem> rods_;
    std::optional<CmfdSystem> boron_;
    std::optional<CmfdSystem> doppler_;
    std::optional<CmfdSystem> moderator_;
    std::optional<CmfdSystem> corrections_;
    Eigen::VectorXd weight_;
    double start_source_ = 0.0; // F(0)
};

// The largest relative change of a node's power, over the new values that are not 0.
double largest_change(std::span<const double> before, std::span<const double> after) {
    double largest = 0.0;
    for (std::size_t node = 0; node < after.size(); ++node) {
        if (after[node] != 0.0) {
            largest = std::max(largest, std::abs((after[node] - before[node]) / after[node]));
        }
    }
    return largest;
}

// The same of T_D and ρ_m.
double largest_change(std::span<const NodeState> before, std::span<const NodeState> after) {
    double largest = 0.0;
    for (std::size_t node = 0; node < after.size(); ++node) {
        const NodeState& a = before[node];
        const NodeState& b = after[node];
        largest = std::max({largest,
                            std::abs((b.doppler_temperature_k - a.doppler_temperature_k) /
                                     b.doppler_temperature_k),
                            std::abs((b.moderator_density_kg_m3 - a.moderator_density_kg_m3) /
                                     b.moderator_density_kg_m3)});
    }
    return largest;
}

// The node powers at the last two levels and what they predict for the next (TM §18.3 step 3).
struct PassPowers {
    std::vector<double> now;
    std::vector<double> before; // empty after the start
    double step_before_s = 0.0;

    // Linear in time, never below 0; the last powers after the start and after a jump.
    [[nodiscard]] std::vector<double> predicted(const StepRule& rule) const {
        std::vector<double> power_w = now;
        if (rule.guess && !before.empty()) {
            const double ratio = rule.step_s / step_before_s;
            for (std::size_t node = 0; node < power_w.size(); ++node) {
                power_w[node] = std::max(0.0, now[node] + (ratio * (now[node] - before[node])));
            }
        }
        return power_w;
    }

    void commit(std::vector<double> power_w, double step_s) {
        before = std::exchange(now, std::move(power_w));
        step_before_s = step_s;
    }
};

// Whether the first guess of the step met the limit of |α Δt| at an unknown (TM §11.2).
bool meets_exponent_limit(const StepProblem& step, const KineticState& state, double limit) {
    constexpr double round_off = 1.0e-9;
    const double largest = std::exp(limit * (1.0 - round_off));
    for (Eigen::Index row = 0; row < state.flux.size(); ++row) {
        const double ratio = step.guess(row) / state.flux(row);
        if (ratio >= largest || ratio <= 1.0 / largest) {
            return true;
        }
    }
    return false;
}

// The step between two time levels of the schedule, cut in halves (TM §18.5): 2^depth equal steps,
// of which `index` are done. Without step control the depth stays 0.
class StepCutting {
public:
    explicit StepCutting(const TransientOptions& options) : options_(&options) {}

    // A new step of the schedule: cut until no step is longer than the last one of a cut step.
    void start(double schedule_step_s) {
        const double wanted_s = depth_ == 0 ? schedule_step_s : step_s();
        schedule_step_s_ = schedule_step_s;
        index_ = 0;
        depth_ = 0;
        constexpr double round_off = 1.0e-9;
        while (step_s() > wanted_s * (1.0 + round_off) && !exhausted()) {
            ++depth_;
        }
    }
    [[nodiscard]] bool done() const { return index_ == count(); }
    [[nodiscard]] bool first() const { return index_ == 0; }
    [[nodiscard]] bool last() const { return index_ + 1 == count(); }
    [[nodiscard]] double step_s() const { return schedule_step_s_ / static_cast<double>(count()); }
    [[nodiscard]] double end_offset_s() const { return static_cast<double>(index_ + 1) * step_s(); }
    [[nodiscard]] bool exhausted() const { return depth_ >= options_->step_halving_limit; }
    void halve() {
        ++depth_;
        index_ *= 2;
        easy_ = 0;
    }
    void accept(bool easy) {
        ++index_;
        easy_ = easy ? easy_ + 1 : 0;
        if (depth_ > 0 && easy_ >= options_->step_easy_count && index_ % 2 == 0) {
            --depth_;
            index_ /= 2;
            easy_ = 0;
        }
    }

private:
    [[nodiscard]] std::int64_t count() const { return std::int64_t{1} << depth_; }

    const TransientOptions* options_;
    double schedule_step_s_ = 0.0;
    std::int64_t depth_ = 0;
    std::int64_t index_ = 0;
    std::int64_t easy_ = 0;
};

// The core power to try in the next pass. In a long step the core is nearly critical: the power B a
// pass gives back for the power A it was given is a source over a small reactivity, B = S/(a + b
// A), with a pole near the solution, so handing B on diverges. 1/B is nearly linear in A. The line
// through the last two passes and 1/B = 1/A give the next A.
class PowerSearch {
public:
    double next(double given, double found) {
        const double inverse = 1.0 / found;
        double tried = found;
        if (before_) {
            const double slope = (inverse - before_->inverse) / (given - before_->given);
            const double constant = inverse - (slope * given);
            const double root = (constant * constant) + (4.0 * slope);
            if (std::isfinite(slope) && slope > 0.0 && root > 0.0) {
                tried = 2.0 / (constant + std::sqrt(root));
            }
        }
        before_ = Point{.given = given, .inverse = inverse};
        // A negative B is beyond the pole: the feedback needs more power.
        constexpr double largest_factor = 1.5;
        if (tried <= 0.0) {
            return largest_factor * given;
        }
        return std::clamp(tried, given / largest_factor, largest_factor * given);
    }

private:
    struct Point {
        double given = 0.0;
        double inverse = 0.0;
    };
    std::optional<Point> before_;
};

// The shape of the node powers to try in the next pass, relaxed by Aitken's rule: where the shape a
// pass gives back overshoots the one it was given, the next step is shortened to where the last two
// passes say the difference vanishes. Both shapes add up to 1.
class ShapeSearch {
public:
    void next(std::span<const double> given, std::span<double> found) {
        std::vector<double> difference(given.size());
        for (std::size_t node = 0; node < difference.size(); ++node) {
            difference[node] = found[node] - given[node];
        }
        if (!before_.empty()) {
            double along = 0.0;
            double square = 0.0;
            for (std::size_t node = 0; node < difference.size(); ++node) {
                const double change = difference[node] - before_[node];
                along += before_[node] * change;
                square += change * change;
            }
            constexpr double least = 0.1;
            if (square > 0.0) {
                relaxation_ = std::clamp(-relaxation_ * along / square, least, 1.0);
            }
        }
        for (std::size_t node = 0; node < difference.size(); ++node) {
            found[node] = given[node] + (relaxation_ * difference[node]);
        }
        before_ = std::move(difference);
    }

private:
    std::vector<double> before_;
    double relaxation_ = 1.0;
};

// A step taken from the committed state, not committed yet.
struct Attempt {
    StepSolution solution;
    std::vector<double> power_w; // per node of the input, with feedback
    TransientLevel entry;        // what the passes record
    std::string failure;
};

// The transient while it runs: the committed state of the core and what is recorded of it.
class Run {
public:
    // `schedules`: those of the time grid, whose times are its levels.
    Run(const Problem& problem, const TransientOptions& options, const KnobSchedules& schedules,
        const SteadyState& steady, std::span<const NodeState> node_states,
        const std::optional<PoisonDensities>& poisons, const Parallelism& parallelism,
        StepFeedback* feedback)
        : problem_(&problem), schedules_(&schedules), options_(&options),
          parallelism_(&parallelism), feedback_(feedback), inverse_k_(1.0 / steady.k_eff),
          mesh_(problem.input.reactor),
          core_(problem, mesh_, node_states, poisons, steady, parallelism) {
        const Knobs start = knobs_at(problem, schedules, 0.0);
        core_.set_knobs(start);
        state_ = start_state(core_, steady, inverse_k_);
        if (steady.adjoint && steady.adjoint->convergence.converged) {
            edits_.emplace(problem, mesh_, node_states, poisons, steady, core_, start, parallelism);
        }
        if (feedback_ != nullptr) {
            powers_.now = input_powers(state_.flux);
        }
        record(TimeLevel{}, start, {});
    }

    // The steps between two levels of the schedule; false when one is not accepted.
    bool advance(const TimeLevel& before, const TimeLevel& level, StepCutting& cutting) {
        cutting.start(level.time_s - before.time_s);
        while (!cutting.done()) {
            const double end_s =
                cutting.last() ? level.time_s : before.time_s + cutting.end_offset_s();
            const StepRule rule = step_rule(*options_, cutting.step_s(), state_.step_before_s,
                                            before.jump && cutting.first());
            const Knobs knobs = knobs_at(*problem_, *schedules_, end_s);
            if (options_->step_control) {
                core_.save();
            }
            Attempt attempt = take(rule, knobs);
            const double power_change = relative_power_change(attempt);
            if (!accept(rule, power_change, cutting.exhausted(), attempt)) {
                if (feedback_ != nullptr) {
                    feedback_->reject();
                }
                if (!options_->step_control || cutting.exhausted()) {
                    result_.failed_step = static_cast<std::int64_t>(result_.history.size());
                    result_.failed_time_s = end_s;
                    result_.failure = std::move(attempt.failure);
                    return false;
                }
                core_.restore();
                cutting.halve();
                ++result_.rejected_steps;
                continue;
            }
            commit_step(rule, attempt);
            record(TimeLevel{.time_s = end_s, .field = cutting.last() ? level.field : -1}, knobs,
                   std::move(attempt.entry));
            cutting.accept(power_change <= 0.5 * options_->step_power_change_limit);
        }
        return true;
    }

    [[nodiscard]] Transient finish(bool converged) {
        result_.converged = converged;
        return std::move(result_);
    }

private:
    [[nodiscard]] std::vector<double> input_powers(const Eigen::VectorXd& flux) const {
        return mesh_.sum_parts(solve_node_powers(mesh_.solve(), core_.nodes(), flux));
    }

    [[nodiscard]] double total_power(const std::vector<double>& power_w) const {
        return deterministic_sum(*parallelism_, power_w.size(), node_block_size,
                                 [&power_w](std::size_t node) { return power_w[node]; });
    }

    // The step at the cross sections `core_` holds.
    StepSolution solve(const StepRule& rule) {
        step_ = make_step(core_, state_, rule, options_->transform_exponent_limit, inverse_k_,
                          *parallelism_);
        return solve_step(core_, step_, *options_, inverse_k_, *parallelism_);
    }

    Attempt take(const StepRule& rule, const Knobs& knobs) {
        if (feedback_ != nullptr) {
            return iterate(rule, knobs);
        }
        core_.set_knobs(knobs);
        return Attempt{.solution = solve(rule), .power_w = {}, .entry = {}, .failure = {}};
    }

    // TM §18.3 step 5.
    Attempt iterate(const StepRule& rule, const Knobs& knobs) {
        Attempt attempt;
        TransientLevel& entry = attempt.entry;
        attempt.power_w = powers_.predicted(rule);
        NodalUpdateSummary nodal; // of all passes, and their linear iterations
        std::int64_t iterations = 0;
        std::vector<NodeState> last;
        PowerSearch search;
        ShapeSearch shape;
        bool held = false;
        while (!held && entry.coupled_passes < options_->coupled_pass_limit) {
            const auto states = feedback_->propose(attempt.power_w, rule.step_s, rule.theta);
            if (!states) {
                attempt.failure = states.error();
                break;
            }
            core_.set_state(knobs, *states);
            attempt.solution = solve(rule);
            nodal.add(attempt.solution.nodal);
            iterations += attempt.solution.iterations;
            ++entry.coupled_passes;
            if (!attempt.solution.accepted) {
                break;
            }
            std::vector<double> now = input_powers(attempt.solution.flux);
            entry.pass_power_change = largest_change(attempt.power_w, now);
            entry.pass_state_change = last.empty() ? 1.0 : largest_change(last, *states);
            held = entry.pass_power_change <= options_->coupled_tolerance &&
                   entry.pass_state_change <= options_->coupled_tolerance;
            last.assign(states->begin(), states->end());
            if (!held) {
                const double given = total_power(attempt.power_w);
                const double found = total_power(now);
                std::vector<double> given_shape = attempt.power_w;
                for (std::size_t node = 0; node < now.size(); ++node) {
                    given_shape[node] /= given;
                    now[node] /= found;
                }
                shape.next(given_shape, now);
                const double tried = search.next(given, found);
                for (double& power : now) {
                    power *= tried;
                }
            }
            attempt.power_w = std::move(now);
        }
        attempt.solution.nodal = nodal;
        attempt.solution.iterations = iterations;
        attempt.solution.accepted = attempt.solution.accepted && held;
        return attempt;
    }

    // Of the core over the step, against its power at the start of the step; only the step control
    // asks.
    [[nodiscard]] double relative_power_change(const Attempt& attempt) const {
        if (!options_->step_control || !attempt.solution.accepted) {
            return 0.0;
        }
        const double power_w =
            total_power(solve_node_powers(mesh_.solve(), core_.nodes(), attempt.solution.flux));
        const double before_w = result_.history.back().power_w;
        return std::abs((power_w - before_w) / before_w);
    }

    // Whether the step stands; with feedback its thermal side is then committed.
    bool accept(const StepRule& rule, double power_change, bool exhausted, Attempt& attempt) {
        if (!attempt.solution.accepted) {
            return false;
        }
        if (options_->step_control && !exhausted &&
            (power_change > options_->step_power_change_limit ||
             meets_exponent_limit(step_, state_, options_->transform_exponent_limit))) {
            return false;
        }
        if (feedback_ != nullptr) {
            auto finished = feedback_->finish(attempt.power_w, rule.step_s, rule.theta);
            if (!finished) {
                attempt.failure = std::move(finished.error());
                return false;
            }
        }
        return true;
    }

    void commit_step(const StepRule& rule, Attempt& attempt) {
        StepSolution& solution = attempt.solution;
        if (solution.flux.minCoeff() <= 0.0) {
            ++result_.non_positive_flux_steps;
        }
        attempt.entry.step_s = rule.step_s;
        attempt.entry.theta = rule.theta;
        attempt.entry.residual = solution.residual;
        attempt.entry.linear_iterations = solution.iterations;
        attempt.entry.nodal_updates = solution.nodal.updates;
        result_.skipped_face_updates += solution.nodal.skipped_face_updates;
        result_.largest_coupling_correction_ratio =
            std::max(result_.largest_coupling_correction_ratio, solution.nodal.largest_ratio);
        result_.largest_nodal_power_change =
            std::max(result_.largest_nodal_power_change, solution.nodal.power_change);
        powers_.commit(std::move(attempt.power_w), rule.step_s);
        commit(core_, step_, rule, inverse_k_, std::move(solution), state_, *parallelism_);
    }

    // Writes the committed state down as the level.
    void record(const TimeLevel& level, const Knobs& knobs, TransientLevel entry) {
        std::vector<double> power_w = solve_node_powers(mesh_.solve(), core_.nodes(), state_.flux);
        entry.time_s = level.time_s;
        entry.power_w = total_power(power_w);
        if (feedback_ != nullptr) {
            entry.thermal = feedback_->level();
        }
        entry.clamped_nodes = core_.clamped_nodes();
        entry.boron_change_ppm = knobs.boron_change_ppm;
        entry.rod_bank_position = knobs.rod_bank_position;
        if (edits_) {
            entry.edits = edits_->evaluate(core_, knobs, state_.flux, entry.nodal_updates > 0);
        }
        result_.history.push_back(std::move(entry));
        if (level.field < 0) {
            return;
        }
        const std::span<const double> flux(state_.flux.data(),
                                           static_cast<std::size_t>(state_.flux.size()));
        TransientFields fields{.time_s = level.time_s,
                               .power_w = mesh_.sum_parts(std::move(power_w)),
                               .flux = mesh_.average_flux(flux),
                               .node_states = {}};
        if (feedback_ != nullptr) {
            const std::span<const NodeState> states = feedback_->node_states();
            fields.node_states.assign(states.begin(), states.end());
        }
        result_.fields.push_back(std::move(fields));
    }

    const Problem* problem_;
    const KnobSchedules* schedules_;
    const TransientOptions* options_;
    const Parallelism* parallelism_;
    StepFeedback* feedback_;
    double inverse_k_; // λ_0
    NodalMesh mesh_;
    CoreData core_;
    KineticState state_;
    std::optional<LevelEdits> edits_;
    PassPowers powers_;
    StepProblem step_; // the last one taken
    Transient result_;
};

} // namespace

Transient solve_transient(const Problem& problem, const SteadyState& steady,
                          std::span<const NodeState> node_states,
                          const std::optional<PoisonDensities>& poisons,
                          const Parallelism& parallelism, StepFeedback* feedback) {
    NTS_ASSERT(problem.input.transient.has_value(), "the problem has a transient");
    NTS_ASSERT(problem.input.coupling_options.feedback == (feedback != nullptr),
               "the feedback comes with the setting");
    const bool finite_differences =
        problem.input.solver_options.kernel == KernelChoice::finite_difference;
    NTS_ASSERT(
        finite_differences == steady.coupling_corrections.empty() &&
            finite_differences == steady.kernel_history.empty(),
        "a nodal kernel starts from the coupling corrections and kernels of the steady state");
    NTS_ASSERT(steady.convergence.converged, "a transient starts from a converged steady state");
    NTS_ASSERT(node_states.size() == problem.input.reactor.node_count(),
               "one node state per node is needed");
    NTS_ASSERT(problem.delayed_fraction_ratio.size() == problem.compositions.size(),
               "one delayed-fraction ratio per input composition is needed");
    const TransientOptions& options = *problem.input.transient;
    const TimeGrid grid = time_grid(options, problem.input.control_signals.schedules);
    Run run(problem, options, grid.schedules, steady, node_states, poisons, parallelism, feedback);
    StepCutting cutting(options);
    for (std::size_t n = 1; n < grid.levels.size(); ++n) {
        if (!run.advance(grid.levels[n - 1], grid.levels[n], cutting)) {
            return run.finish(false);
        }
    }
    return run.finish(true);
}

} // namespace nts::kinetics
