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
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <Eigen/Core>
#include <Eigen/QR>
#include <Eigen/SparseCore>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <iterator>
#include <limits>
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

} // namespace

PlantKnobs plant_knobs_at(const KnobSchedules& schedules, double time_s) {
    const auto value = [time_s](const std::optional<KnobTable>& table, double constant) {
        return table ? knob_value(*table, time_s) : constant;
    };
    std::vector<PlantKnobs::PumpKnob> pumps;
    pumps.reserve(schedules.pumps.size());
    for (const PumpSchedule& pump : schedules.pumps) {
        pumps.push_back(PlantKnobs::PumpKnob{
            .component = pump.component,
            .speed_fraction = value(pump.speed_fraction, 1.0),
            // The trip is a time level: a step that ends after it starts at or after it.
            .tripped = pump.trip_time_s && *pump.trip_time_s < time_s});
    }
    const auto by_hand = [time_s](const std::optional<KnobTable>& table) {
        return table.transform([time_s](const KnobTable& own) { return knob_value(own, time_s); });
    };
    // Up to its first time the charged water has the boron of the loop.
    const std::optional<KnobTable>& boron = schedules.charged_boron_ppm;
    const std::optional<double> charged =
        boron && time_s > boron->time_s.front() ? by_hand(boron) : std::nullopt;
    std::vector<std::pair<std::size_t, double>> parts;
    parts.reserve(schedules.parts.size());
    for (const PartSchedule& part : schedules.parts) {
        parts.emplace_back(part.component, knob_value(part.value, time_s));
    }
    PlantKnobs::SteamDemand demand;
    if (schedules.steam_demand && time_s > schedules.steam_demand->hold_until_s) {
        const double hold = schedules.steam_demand->hold_until_s;
        const KnobTable& table = schedules.steam_demand->fraction;
        const double first = table.time_s.front();
        demand.steady_share = time_s < first ? (first - time_s) / (first - hold) : 0.0;
        demand.fraction = (1.0 - demand.steady_share) * knob_value(table, std::max(time_s, first));
    }
    const std::optional<KnobTable>& feedwater = schedules.feedwater_temperature_k;
    std::vector<std::pair<std::size_t, double>> steam_valves;
    for (const SteamValveSchedule& valve : schedules.steam_valves) {
        if (time_s > valve.opening.time_s.front()) {
            steam_valves.emplace_back(valve.valve, knob_value(valve.opening, time_s));
        }
    }
    // The letdown follows the table that began last.
    PlantKnobs::Letdown letdown;
    double began = -1.0;
    for (const auto& [table, member] :
         {std::pair{&schedules.letdown_flow_kg_per_s, &PlantKnobs::Letdown::flow_kg_per_s},
          std::pair{&schedules.letdown_pressure_pa, &PlantKnobs::Letdown::pressure_pa},
          std::pair{&schedules.letdown_water_volume_m3, &PlantKnobs::Letdown::water_volume_m3}}) {
        if (*table && time_s > (*table)->time_s.front() && (*table)->time_s.front() > began) {
            began = (*table)->time_s.front();
            letdown = {};
            letdown.*member = knob_value(**table, time_s);
        }
    }
    const std::optional<KnobTable>& auxiliary = schedules.auxiliary_spray_part;
    return PlantKnobs{
        .heat_load_fraction = value(schedules.heat_load_fraction, 1.0),
        .flow_fraction = by_hand(schedules.flow_fraction),
        .pressure_change_pa = value(schedules.pressure_change_pa, 0.0),
        .pumps = std::move(pumps),
        .heaters = by_hand(schedules.pressurizer_heaters),
        .spray = by_hand(schedules.pressurizer_spray),
        .relief_valves = by_hand(schedules.pressurizer_relief_valves),
        .charging_flow_kg_per_s = by_hand(schedules.charging_flow_kg_per_s),
        .charged_boron_ppm = charged,
        .auxiliary_spray_part =
            auxiliary && time_s > auxiliary->time_s.front() ? knob_value(*auxiliary, time_s) : 0.0,
        .letdown = letdown,
        .parts = std::move(parts),
        .steam_demand = demand,
        .feedwater_temperature_k =
            feedwater && time_s > feedwater->time_s.front() ? by_hand(feedwater) : std::nullopt,
        .steam_valves = std::move(steam_valves)};
}

namespace {

// The cross sections of the nodes of the input at `knobs`: their states with the boron change
// added, the rod banks at their positions, and the neighbour states of `steady` and the poison
// densities `poisons` held; `shapes` are those of the partly rodded nodes (TM §8.3).
CrossSectionField cross_sections_at(const Problem& problem, std::span<const NodeState> node_states,
                                    const SteadyState& steady,
                                    const std::optional<PoisonDensities>& poisons,
                                    const Knobs& knobs, std::span<const TipShape> shapes) {
    std::vector<NodeState> states(node_states.begin(), node_states.end());
    for (NodeState& state : states) {
        state.boron_ppm += knobs.boron_change_ppm;
    }
    CrossSectionField field =
        evaluate_cross_sections(problem, states, knobs.rod_bank_position, shapes);
    apply_neighbour_correction(field, steady.neighbour_states);
    if (poisons) {
        apply_poison_absorption(field, *poisons);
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
          poisons_(poisons), steady_(&steady), parallelism_(&parallelism),
          steady_kernel_history_(steady.kernel_history) {
        coupling_.d_hat = steady.coupling_corrections;
        cusping_.shapes = steady.tip_shapes;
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

    // The densities of the next evaluation.
    void set_poisons(const PoisonDensities& poisons) {
        poisons_ = poisons;
        stale_ = true;
    }

    // What the nodal updates of a step change, kept so that a rejected step leaves no trace.
    void save() {
        saved_corrections_ = coupling_.d_hat;
        saved_removal_ = removal_;
        saved_shapes_ = cusping_.shapes;
        saved_tips_ = updated_tips_;
    }
    void restore() {
        coupling_.d_hat = saved_corrections_;
        removal_ = saved_removal_;
        cusping_.shapes = saved_shapes_;
        updated_tips_ = saved_tips_;
        stale_ = true;
    }

    // Whether the step makes nodal updates (TM §11.7): a removal cross section has changed by the
    // threshold or more since the last one, or since the steady state.
    [[nodiscard]] bool needs_nodal_update(double threshold) const {
        if (problem_->input.solver_options.kernel == KernelChoice::finite_difference) {
            return false;
        }
        if (tips_now() != updated_tips_) {
            return true; // a rodded fraction has changed (TM §8.3)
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
            *parallelism_, values(added_leakage), kernel_history, &cusping_);
        if (cusping_.tips.empty()) {
            system_ = assemble_cmfd_system(mesh_->solve(), coupling_, nodes_, *parallelism_);
        } else { // the weights of the tips are new
            NTS_ASSERT(knobs_.has_value(), "an update follows an evaluation");
            evaluate(Knobs(*knobs_));
        }
        store_removal();
        return record;
    }

    [[nodiscard]] std::span<const NodeCrossSections> nodes() const { return nodes_; }
    // Per node of the input.
    [[nodiscard]] std::span<const NodeCrossSections> input_nodes() const { return coarse_.nodes; }
    [[nodiscard]] const std::optional<PoisonDensities>& poisons() const { return poisons_; }
    [[nodiscard]] std::span<const NodeState> node_states() const { return node_states_; }
    [[nodiscard]] const CmfdSystem& system() const { return system_; }
    [[nodiscard]] std::span<const TipShape> tip_shapes() const { return cusping_.shapes; }
    [[nodiscard]] bool has_tips() const { return !cusping_.tips.empty(); }
    // No node with a tip was refused by the last nodal update (TM §8.3).
    [[nodiscard]] bool tips_hold() const {
        return cusping_.tips.empty() || cusping_.last.refused_nodes == 0;
    }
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
        coarse_ =
            cross_sections_at(*problem_, node_states_, *steady_, poisons_, knobs, cusping_.shapes);
        nodes_ = mesh_->expand(coarse_.nodes, expanded_);
        cusping_.tips = mesh_->parts_of(coarse_.tips);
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

    // The partly rodded nodes with the heights of their materials.
    [[nodiscard]] std::vector<std::pair<std::size_t, double>> tips_now() const {
        std::vector<std::pair<std::size_t, double>> tips;
        for (const TipNode& tip : coarse_.tips) {
            for (const RodSegment& segment : tip.segments) {
                tips.emplace_back(tip.node, segment.top);
            }
        }
        return tips;
    }

    void store_removal() {
        updated_tips_ = tips_now();
        removal_.resize(nodes_.size());
        for (std::size_t node = 0; node < nodes_.size(); ++node) {
            removal_[node] = nodes_[node].removal_per_cm;
        }
    }

    const Problem* problem_;
    const NodalMesh* mesh_;
    std::vector<NodeState> node_states_;
    std::optional<PoisonDensities> poisons_;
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
    CuspingState cusping_;
    std::vector<std::pair<std::size_t, double>> updated_tips_; // at the last nodal update
    std::vector<TipShape> saved_shapes_;
    std::vector<std::pair<std::size_t, double>> saved_tips_;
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
    bool near = false;       // no more than the ratio limit longer than the step before
};

// `theta`: that of the interval the step lies in.
StepRule step_rule(const TransientOptions& options, double theta, double step_s,
                   double step_before_s, bool after_jump) {
    StepRule rule{.step_s = step_s, .theta = after_jump ? 1.0 : theta};
    if (after_jump || step_before_s == 0.0) {
        return rule;
    }
    rule.guess = true;
    const double ratio = step_s / step_before_s;
    // The excess lets steps that are equal up to round-off pass a limit of 1.
    constexpr double round_off = 1.0e-9;
    const double limit = options.transform_step_ratio_limit * (1.0 + round_off);
    rule.transform = options.exponential_transform && std::max(ratio, 1.0 / ratio) <= limit;
    rule.near = ratio <= limit;
    // A step that is so much longer takes the linear source: the parabola would extrapolate the
    // slope of the short step far beyond it (TM §11.3).
    // So does one with θ = 1: over a long step in which the power falls far, the parabola would dip
    // below 0.
    rule.step_ratio = ratio <= limit && rule.theta < 1.0 ? ratio : 0.0;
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
// (TM §11.7); a step in which they do not within the limit of updates is not accepted. An update
// that weighs a rod tip anew (TM §8.3) changes the velocities and delayed data of its node too:
// `remake` then makes `step` again from them.
template <typename Remake>
StepSolution solve_step(CoreData& core, const StepProblem& step, const TransientOptions& options,
                        double inverse_k, const Parallelism& parallelism, const Remake& remake) {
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
        if (core.has_tips()) {
            remake();
        }
        const Eigen::VectorXd before = solution.flux;
        solve();
        solution.nodal.power_change =
            largest_power_change(core.nodes(), before, solution.flux, parallelism);
        settled = core.tips_hold() && solution.nodal.power_change <= options.nodal_update_tolerance;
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
          moving_poisons_(problem.input.transient && problem.input.transient->moving_poisons),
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
        // The flux around a tip moves on while the rod stands.
        if (!core.tip_shapes().empty() && rods != start_) {
            rods_at_ = start_;
        }
        renew(rods, rods_at_, rods_, core.tip_shapes());
        Knobs boron = start_;
        boron.boron_change_ppm = knobs.boron_change_ppm;
        renew(boron, boron_at_, boron_, steady_->tip_shapes);
        if (problem_->input.control_signals.schedules.charged_boron_ppm) {
            boron_ = state_cause(core.node_states(), Cause::boron); // carried by the water
        }
        if (problem_->input.coupling_options.feedback) {
            doppler_ = state_cause(core.node_states(), Cause::doppler);
            moderator_ = state_cause(core.node_states(), Cause::moderator);
        }
        if (moving_poisons_) {
            const CrossSectionField field = cross_sections_at(
                *problem_, node_states_, *steady_, core.poisons(), start_, steady_->tip_shapes);
            std::vector<NodeCrossSections> storage;
            moved_poisons_ = system_of(mesh_->expand(field.nodes, storage), start_corrections_);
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
                                               .poisons = pointer(moved_poisons_),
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

    enum class Cause : std::uint8_t { doppler, moderator, boron };
    // The operator with T_D alone, T_m and ρ_m alone or the boron alone from `now`.
    [[nodiscard]] CmfdSystem state_cause(std::span<const NodeState> now, Cause cause) const {
        std::vector<NodeState> states(node_states_.begin(), node_states_.end());
        for (std::size_t node = 0; node < states.size(); ++node) {
            switch (cause) {
            case Cause::doppler:
                states[node].doppler_temperature_k = now[node].doppler_temperature_k;
                break;
            case Cause::moderator:
                states[node].moderator_temperature_k = now[node].moderator_temperature_k;
                states[node].moderator_density_kg_m3 = now[node].moderator_density_kg_m3;
                break;
            case Cause::boron:
                states[node].boron_ppm = now[node].boron_ppm;
                break;
            }
        }
        const CrossSectionField field =
            cross_sections_at(*problem_, states, *steady_, *poisons_, start_, steady_->tip_shapes);
        std::vector<NodeCrossSections> storage;
        return system_of(mesh_->expand(field.nodes, storage), start_corrections_);
    }

    // The operator with one knob moved, none while it stands at the start.
    void renew(const Knobs& knobs, Knobs& at, std::optional<CmfdSystem>& system,
               std::span<const TipShape> shapes) const {
        if (knobs == at) {
            return;
        }
        at = knobs;
        if (knobs == start_) {
            system.reset();
            return;
        }
        const CrossSectionField field =
            cross_sections_at(*problem_, node_states_, *steady_, *poisons_, knobs, shapes);
        std::vector<NodeCrossSections> storage;
        system = system_of(mesh_->expand(field.nodes, storage), start_corrections_);
    }

    const Problem* problem_;
    const NodalMesh* mesh_;
    std::span<const NodeState> node_states_;
    const std::optional<PoisonDensities>* poisons_;
    bool moving_poisons_;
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
    std::optional<CmfdSystem> moved_poisons_;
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

// The moving poison densities (TM §10.3): committed at the start of the step with the rates there,
// and those of the passes at its end.
class PoisonMotion {
public:
    // `chains` outlives the object.
    PoisonMotion(const DecayChains& chains, PoisonDensities start, std::vector<PoisonRates> rates)
        : chains_(&chains), start_(std::move(start)), rates_start_(std::move(rates)) {}

    void start_step() {
        rates_end_ = rates_start_;
        end_ = start_;
    }
    // The densities at the end of the step with the end rates; the largest relative change of N_Xe
    // against those of the pass before.
    double advance(const StepRule& rule) {
        PoisonDensities next =
            advance_poisons(start_, rates_start_, rates_end_, rule.theta, rule.step_s, *chains_);
        const double change = largest_change(end_.xenon_per_cm3, next.xenon_per_cm3);
        end_ = std::move(next);
        return change;
    }
    void set_end_rates(std::vector<PoisonRates> rates) { rates_end_ = std::move(rates); }
    // The end rates at the powers the next pass tries, from those at the powers of the last flux.
    void scale_end_rates(std::span<const double> flux_power_w,
                         std::span<const double> tried_power_w) {
        for (std::size_t node = 0; node < flux_power_w.size(); ++node) {
            if (flux_power_w[node] == 0.0) {
                continue; // no fission: no poisons either
            }
            const double factor = tried_power_w[node] / flux_power_w[node];
            scale(rates_end_[node], factor);
        }
    }
    // Once more with the rates of the final flux, those the next step starts from.
    void commit(const StepRule& rule) {
        static_cast<void>(advance(rule));
        std::swap(start_, end_);
        std::swap(rates_start_, rates_end_);
    }

    // The state the next step starts from, with every flux times `factor`.
    void scale_start(double factor) {
        for (PoisonRates& rates : rates_start_) {
            scale(rates, factor);
        }
    }

    [[nodiscard]] const PoisonDensities& committed() const { return start_; }
    [[nodiscard]] const PoisonDensities& at_end() const { return end_; }

private:
    static void scale(PoisonRates& rates, double factor) {
        rates.iodine_source *= factor;
        rates.xenon_source *= factor;
        rates.promethium_source *= factor;
        rates.xenon_absorption_per_s *= factor;
        rates.samarium_absorption_per_s *= factor;
    }

    const DecayChains* chains_;
    PoisonDensities start_;
    std::vector<PoisonRates> rates_start_;
    PoisonDensities end_;
    std::vector<PoisonRates> rates_end_;
};

// The node powers at the last two levels and what they predict for the next (TM §18.3 step 3).
struct PassPowers {
    std::vector<double> now;
    std::vector<double> before; // empty after the start
    double step_before_s = 0.0;

    // Linear in time, never below a tenth of the last powers; these themselves after the start,
    // after a jump and in a step so much longer than the one before that the line says nothing.
    [[nodiscard]] std::vector<double> predicted(const StepRule& rule) const {
        std::vector<double> power_w = now;
        if (rule.guess && rule.near && !before.empty()) {
            const double ratio = rule.step_s / step_before_s;
            for (std::size_t node = 0; node < power_w.size(); ++node) {
                power_w[node] =
                    std::max(0.1 * now[node], now[node] + (ratio * (now[node] - before[node])));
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

// How far the core is from holding a core power A over a step (TM §18.3, long steps): the step is
// solved with its fission source times a multiplier μ, and the balance of that solution, of core
// power B, tells the rest. In a long step the solution at μ = 1 has a pole near the wanted one; the
// multiplier that gives A is always near 1.
struct PowerBalance {
    double drive = 0.0;   // ε = the known sources over the fission source at A, > 0
    double deficit = 0.0; // b = what the losses exceed the fission source by, over it

    // The coefficient c of the deficit per relative power, typical of a reactor; it only sets how
    // fast the passes of a long step converge.
    double coefficient = fuel_coefficient;
    static constexpr double fuel_coefficient = 1.0e-2;

    // Of a long step the sources known at its start hardly matter; the first pass tells, for all
    // passes of the step.
    std::optional<bool> long_step;
    // From a solution at `at` with the known sources over the fission source `known` and `ratio`
    // times the power A.
    void set(double known, double ratio, double at) {
        drive = known * ratio;
        deficit = (at - 1.0) + known;
        if (!long_step) {
            constexpr double small_drive = 1.0e-3;
            long_step = drive < small_drive;
        }
    }

    // μ at which the core power is A.
    [[nodiscard]] double multiplier() const { return 1.0 + deficit - drive; }

    // x for the core power A x where the drive makes up for the deficit, c x^2 + (b - c) x = ε: in
    // a long step with the coefficient c; in a short one c = 0, x = B / A.
    [[nodiscard]] double next_factor() const {
        const double used = long_step.value_or(false) ? coefficient : 0.0;
        const double linear = deficit - used;
        const double root = std::sqrt((linear * linear) + (4.0 * used * drive));
        constexpr double largest = 1.0e2; // a supercritical short step holds no power
        return linear + root > 0.0 ? std::min(2.0 * drive / (linear + root), largest) : largest;
    }
};

// The node powers to try in the next pass of a step (TM §18.3): Anderson's method on the logarithm
// of the core power and the shares of the nodes together, since each moves the other.
class PassSearch {
public:
    // `given` and `found`: the powers a pass was given and those of its flux, the latter replaced
    // by the powers to try next; `low`: the core power is far below that of the steady state.
    void next(std::span<const double> given, double given_w, std::span<double> found,
              double found_w, const PowerBalance& balance, bool low) {
        const auto nodes = static_cast<Eigen::Index>(given.size());
        Point point{.unknown = Eigen::VectorXd(nodes + 1), .residual = Eigen::VectorXd(nodes + 1)};
        // The shares weigh by their mean, so that both residuals are relative.
        const auto count = static_cast<double>(nodes);
        for (Eigen::Index node = 0; node < nodes; ++node) {
            const auto index = static_cast<std::size_t>(node);
            point.unknown(node) = count * given[index] / given_w;
            point.residual(node) = (count * found[index] / found_w) - point.unknown(node);
        }
        point.unknown(nodes) = std::log(given_w);
        point.residual(nodes) = std::log(balance.next_factor());
        if (last_) {
            if (changes_.size() == depth) {
                changes_.erase(changes_.begin());
            }
            changes_.push_back(Point{.unknown = point.unknown - last_->unknown,
                                     .residual = point.residual - last_->residual});
        }
        Eigen::VectorXd step = combined_step(point.residual);
        const double largest_rise = low ? 3.0 : 0.3;
        const double change = std::clamp(step(nodes), -largest_fall, largest_rise);
        double sum = 0.0;
        for (Eigen::Index node = 0; node < nodes; ++node) {
            // No share falls to less than a tenth in one pass.
            const double before = point.unknown(node);
            const double share = std::max(0.1 * before, before + step(node));
            found[static_cast<std::size_t>(node)] = share;
            sum += share;
        }
        const double scale = given_w * std::exp(change) / sum;
        for (double& power : found) {
            power *= scale;
        }
        last_ = std::move(point);
    }

private:
    struct Point {
        Eigen::VectorXd unknown;
        Eigen::VectorXd residual;
    };
    static constexpr std::size_t depth = 8;
    static constexpr double largest_fall = 14.0;

    [[nodiscard]] Eigen::VectorXd combined_step(const Eigen::VectorXd& residual) const {
        Eigen::VectorXd step = residual;
        if (changes_.empty()) {
            return step;
        }
        Eigen::MatrixXd columns(residual.size(), static_cast<Eigen::Index>(changes_.size()));
        for (std::size_t column = 0; column < changes_.size(); ++column) {
            columns.col(static_cast<Eigen::Index>(column)) = changes_[column].residual;
        }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> factors;
        // Directions the passes have hardly explored tell only round-off.
        factors.setThreshold(1.0e-8);
        factors.compute(columns);
        const Eigen::VectorXd weight = factors.solve(residual);
        for (std::size_t column = 0; column < changes_.size(); ++column) {
            step -= weight(static_cast<Eigen::Index>(column)) *
                    (changes_[column].residual + changes_[column].unknown);
        }
        return step;
    }

    std::vector<Point> changes_; // from pass to pass, the oldest first
    std::optional<Point> last_;
};

// What the first pass of a step takes over from the step before (TM §18.3, long steps).
struct StepKind {
    bool long_step = false;
    double first_offset = 0.0; // |μ − 1| in its first pass
};

// The passes of one step.
// The core powers a plant allows the passes of a step to try (TM §18.3, long steps with a plant):
// its water would boil at most others. Without a plant all.
class PlantGuide {
public:
    PlantGuide() = default;
    explicit PlantGuide(const PlantHeatBalance& balance)
        : balanced_w_(balance.end_power_w), k_per_w_(balance.heating_k_per_w),
          reach_w_(largest_heating_k / k_per_w_) {}

    // The first power to try, > 0: the predicted one unless the water would heat or cool too much.
    [[nodiscard]] double first(double predicted_w) const {
        if (std::abs(predicted_w - balanced_w_) <= reach_w_) {
            return predicted_w;
        }
        // Where other heat is already too much, as little as heats the water no further than that.
        return balanced_w_ > 0.0
                   ? balanced_w_
                   : std::min(predicted_w, std::max(balanced_w_ + reach_w_, 1.0e-3 * predicted_w));
    }
    // The power to try after `given_w`, for the one the search wants.
    [[nodiscard]] double next(double wanted_w, double given_w) const {
        return std::clamp(wanted_w, given_w - reach_w_, given_w + reach_w_);
    }
    // c of PowerBalance at this power.
    [[nodiscard]] double coefficient(double power_w) const {
        constexpr double per_k = 1.0e-4; // typical of a reactor's moderator
        return PowerBalance::fuel_coefficient + (per_k * k_per_w_ * power_w);
    }

private:
    static constexpr double largest_heating_k = 10.0;

    double balanced_w_ = 0.0;
    double k_per_w_ = 0.0; // heating of the loop's water per power at the end of the step
    double reach_w_ = std::numeric_limits<double>::infinity();
};

struct Passes {
    PassSearch search;
    PowerBalance balance;
    PlantGuide guide;
    double multiplier = 1.0; // μ
    Eigen::VectorXd guess;   // of the flux; empty before the first pass
    std::vector<NodeState> last_states;
    double xenon_change = 0.0;
    bool held = false;
};

// A step taken from the committed state, not committed yet.
struct Attempt {
    StepSolution solution;
    std::vector<double> power_w; // per node of the input, with feedback
    TransientLevel entry;        // what the passes record
    std::string failure;
    StepKind kind;
};

// The transient while it runs: the committed state of the core and what is recorded of it.
class Run {
public:
    // `schedules`: those of the time grid, whose times are its levels.
    Run(const Problem& problem, const TransientOptions& options, const KnobSchedules& schedules,
        const SteadyState& steady, std::span<const NodeState> node_states,
        const std::optional<PoisonDensities>& poisons, const Parallelism& parallelism,
        StepFeedback* feedback, const LevelObserver& observer)
        : problem_(&problem), schedules_(&schedules), options_(&options),
          parallelism_(&parallelism), feedback_(feedback), observer_(&observer),
          inverse_k_(1.0 / steady.k_eff), mesh_(problem.input.reactor),
          core_(problem, mesh_, node_states, poisons, steady, parallelism) {
        const Knobs start = knobs_at(problem, schedules, 0.0);
        core_.set_knobs(start);
        state_ = start_state(core_, steady, inverse_k_);
        if (steady.adjoint && steady.adjoint->convergence.converged) {
            edits_.emplace(problem, mesh_, node_states, poisons, steady, core_, start, parallelism);
        }
        if (iterated()) {
            powers_.now = input_powers(state_.flux);
        }
        if (options.moving_poisons) {
            NTS_ASSERT(poisons.has_value() && problem.library.decay_chains.has_value(),
                       "moving poisons start from densities");
            poisons_.emplace(*problem.library.decay_chains, *poisons, rates_of(state_.flux));
        }
        steady_power_w_ = total_power(solve_node_powers(mesh_.solve(), core_.nodes(), state_.flux));
        record(TimeLevel{}, start, {});
    }

    // The steps between two levels of the schedule; false when one is not accepted.
    bool advance(const TimeLevel& before, const TimeLevel& level, StepCutting& cutting) {
        cutting.start(level.time_s - before.time_s);
        while (!cutting.done()) {
            const double end_s =
                cutting.last() ? level.time_s : before.time_s + cutting.end_offset_s();
            const double theta = options_->theta.size() == 1 ? options_->theta.front()
                                                             : options_->theta[level.interval];
            const StepRule rule = step_rule(*options_, theta, cutting.step_s(),
                                            state_.step_before_s, before.jump && cutting.first());
            const Knobs knobs = knobs_at(*problem_, *schedules_, end_s);
            if (options_->step_control) {
                core_.save();
            }
            const StepKind committed_kind = kind_;
            if (feedback_ != nullptr) {
                feedback_->start_step(plant_knobs_at(*schedules_, end_s));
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
                kind_ = committed_kind;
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
    // Whether the steps take passes.
    [[nodiscard]] bool iterated() const { return feedback_ != nullptr || options_->moving_poisons; }

    [[nodiscard]] std::vector<PoisonRates> rates_of(const Eigen::VectorXd& flux) const {
        const std::span<const double> values(flux.data(), static_cast<std::size_t>(flux.size()));
        return poison_rates(core_.input_nodes(), mesh_.average_flux(values));
    }

    // The node states at these powers. A proposal takes the rods with the coolant of the one
    // before; where that matters, in a long step, it is repeated until the states are those of the
    // powers alone, as the search for the powers takes them to be.
    [[nodiscard]] std::expected<std::span<const NodeState>, std::string>
    proposed_states(std::span<const double> power_w, const StepRule& rule) {
        auto states = feedback_->propose(power_w, rule.step_s, rule.theta);
        constexpr int repeats = 20;
        for (int repeat = 0; kind_.long_step && repeat < repeats && states; ++repeat) {
            const std::vector<NodeState> before(states->begin(), states->end());
            states = feedback_->propose(power_w, rule.step_s, rule.theta);
            if (states && largest_change(before, *states) <= 0.1 * options_->coupled_tolerance) {
                break;
            }
        }
        return states;
    }

    [[nodiscard]] std::vector<double> input_powers(const Eigen::VectorXd& flux) const {
        return mesh_.sum_parts(solve_node_powers(mesh_.solve(), core_.nodes(), flux));
    }

    [[nodiscard]] double total_power(const std::vector<double>& power_w) const {
        return deterministic_sum(*parallelism_, power_w.size(), node_block_size,
                                 [&power_w](std::size_t node) { return power_w[node]; });
    }

    // The step at the cross sections `core_` holds.
    StepSolution solve(const StepRule& rule) {
        const auto make = [&] { step_ = step_problem(rule); };
        make();
        return solve_step(core_, step_, *options_, inverse_k_, *parallelism_, make);
    }

    [[nodiscard]] StepProblem step_problem(const StepRule& rule) const {
        return make_step(core_, state_, rule, options_->transform_exponent_limit, inverse_k_,
                         *parallelism_);
    }

    // The step with the fission source times the multiplier of the passes, which is moved until the
    // core power is that given in a long step, else within a factor of 2 of it.
    StepSolution solve_near(const StepRule& rule, double given_w, Passes& passes) {
        step_ = step_problem(rule);
        if (passes.guess.size() > 0) {
            step_.guess = passes.guess;
        }
        StepProblem plain = step_;
        const auto remake = [&] {
            Eigen::VectorXd guess = std::move(plain.guess);
            plain = step_problem(rule);
            plain.guess = std::move(guess);
            step_ = plain;
            scale_fission(plain, passes.multiplier);
        };
        constexpr int tries = 8;
        NodalUpdateSummary nodal;
        std::int64_t iterations = 0;
        for (int attempt = 0;; ++attempt) {
            scale_fission(plain, passes.multiplier);
            StepSolution solution =
                solve_step(core_, step_, *options_, inverse_k_, *parallelism_, remake);
            nodal.add(solution.nodal);
            iterations += solution.iterations;
            solution.nodal = nodal;
            solution.iterations = iterations;
            const double found_w =
                solution.accepted ? total_power(input_powers(solution.flux)) : 0.0;
            if (found_w == 0.0) {
                if (attempt == tries) {
                    return solution;
                }
                // Too near the pole or beyond it for the linear solve.
                constexpr double retreat = 1.0e-4;
                passes.multiplier -= retreat * static_cast<double>(1 << attempt);
                step_.guess = plain.guess;
                continue;
            }
            const double ratio = found_w / given_w;
            passes.balance.set(parallel_sum(plain.right_hand_side) / fission_sum(solution.flux),
                               ratio, passes.multiplier);
            // With a plant the power decides the temperature of its water, the closer the longer
            // the step.
            const double allowed =
                passes.balance.long_step.value_or(false)
                    ? options_->coupled_tolerance *
                          (PowerBalance::fuel_coefficient / passes.balance.coefficient)
                    : 1.0;
            if (std::abs(ratio - 1.0) <= allowed || attempt == tries) {
                return solution;
            }
            passes.multiplier = passes.balance.multiplier();
            step_.guess = solution.flux / ratio;
        }
    }

    // The fission source of `plain` times `multiplier`.
    void scale_fission(const StepProblem& plain, double multiplier) {
        const double shift = (1.0 - multiplier) * inverse_k_;
        for (std::size_t node = 0; node < core_.nodes().size(); ++node) {
            const Eigen::Index fast = row_of(node, 0);
            step_.prompt(fast) = plain.prompt(fast) - shift;
            step_.held_back(fast) = plain.held_back(fast) + shift;
        }
    }

    [[nodiscard]] double parallel_sum(const Eigen::VectorXd& values) const {
        return deterministic_sum(
            *parallelism_, static_cast<std::size_t>(values.size()), vector_block_size,
            [&values](std::size_t row) { return values(static_cast<Eigen::Index>(row)); });
    }

    // Σ λ_0 F φ over the rows of the step's system.
    [[nodiscard]] double fission_sum(const Eigen::VectorXd& flux) const {
        const std::span<const NodeCrossSections> nodes = core_.nodes();
        return deterministic_sum(
            *parallelism_, nodes.size(), node_block_size,
            [&](std::size_t node) { return fission_source(nodes[node], flux, node, inverse_k_); });
    }

    Attempt take(const StepRule& rule, const Knobs& knobs) {
        if (iterated()) {
            return iterate(rule, knobs);
        }
        core_.set_knobs(knobs);
        return Attempt{
            .solution = solve(rule), .power_w = {}, .entry = {}, .failure = {}, .kind = {}};
    }

    // TM §18.3 step 5.
    Attempt iterate(const StepRule& rule, const Knobs& knobs) {
        Attempt attempt;
        attempt.power_w = powers_.predicted(rule);
        PlantGuide guide;
        if (const auto balance = feedback_ == nullptr
                                     ? std::nullopt
                                     : feedback_->plant_heat_balance(rule.step_s, rule.theta)) {
            guide = PlantGuide(*balance);
            const double predicted_w = total_power(attempt.power_w);
            rescale(attempt.power_w, predicted_w, guide.first(predicted_w));
        }
        NodalUpdateSummary nodal; // of all passes, and their linear iterations
        std::int64_t iterations = 0;
        Passes passes;
        passes.multiplier = 1.0 - kind_.first_offset;
        passes.guide = guide;
        passes.balance.coefficient = guide.coefficient(total_power(attempt.power_w));
        if (poisons_) {
            poisons_->start_step();
        }
        while (!passes.held && attempt.entry.coupled_passes < options_->coupled_pass_limit) {
            if (!set_pass_data(rule, knobs, attempt, passes)) {
                break;
            }
            attempt.solution = solve_near(rule, total_power(attempt.power_w), passes);
            nodal.add(attempt.solution.nodal);
            iterations += attempt.solution.iterations;
            ++attempt.entry.coupled_passes;
            if (!attempt.solution.accepted) {
                break;
            }
            finish_pass(attempt, passes);
        }
        attempt.solution.nodal = nodal;
        attempt.solution.iterations = iterations;
        attempt.solution.accepted = attempt.solution.accepted && passes.held;
        return attempt;
    }

    // The cross sections of a pass: the poisons and the node states at the powers it tries. False
    // with the message of a sub-solve that failed.
    bool set_pass_data(const StepRule& rule, const Knobs& knobs, Attempt& attempt, Passes& passes) {
        if (poisons_) {
            passes.xenon_change = poisons_->advance(rule);
            core_.set_poisons(poisons_->at_end());
        }
        if (feedback_ == nullptr) {
            core_.set_knobs(knobs);
            return true;
        }
        const auto states = proposed_states(attempt.power_w, rule);
        if (!states) {
            attempt.failure = states.error();
            return false;
        }
        core_.set_state(knobs, *states);
        return true;
    }

    // Judges the pass and, unless it holds the step, chooses the powers of the next.
    void finish_pass(Attempt& attempt, Passes& passes) {
        TransientLevel& entry = attempt.entry;
        std::vector<double> now = input_powers(attempt.solution.flux);
        const double given_w = total_power(attempt.power_w);
        const double found_w = total_power(now);
        const std::span<const NodeState> states = core_.node_states();
        entry.pass_state_change =
            passes.last_states.empty()
                ? 1.0
                : std::max(passes.xenon_change, largest_change(passes.last_states, states));
        passes.last_states.assign(states.begin(), states.end());
        if (poisons_) {
            poisons_->set_end_rates(rates_of(attempt.solution.flux));
        }
        const bool long_step = passes.balance.long_step.value_or(false);
        // In a long step the change of what is tried: the power it gives back says little.
        entry.pass_power_change =
            long_step
                ? largest_change(attempt.power_w,
                                 scaled(now, given_w * passes.balance.next_factor() / found_w))
                : largest_change(attempt.power_w, now);
        // There the fission source is right to a reactivity of 1e-8, far below what moves the power
        // by the tolerance; else exactly. With a plant a little power moves the water a lot: to
        // what moves the power by 0.03 of the tolerance, some 0.03 K at 1e-4 in a step of an hour.
        const double plant_coefficient =
            passes.balance.coefficient - PowerBalance::fuel_coefficient;
        const double reactivity_tolerance =
            1.0e-8 + (0.03 * options_->coupled_tolerance * plant_coefficient);
        passes.held =
            std::abs(passes.multiplier - 1.0) <= (long_step ? reactivity_tolerance : 0.0) &&
            entry.pass_power_change <= options_->coupled_tolerance &&
            entry.pass_state_change <= options_->coupled_tolerance;
        const double wanted = long_step ? passes.balance.multiplier() : 1.0;
        if (entry.coupled_passes == 1) {
            attempt.kind = StepKind{.long_step = long_step, .first_offset = std::abs(wanted - 1.0)};
            kind_.long_step = long_step;
        }
        if (!passes.held) {
            const std::vector<double> flux_power_w = now;
            constexpr double low_power = 1.0e-2; // of the steady one
            passes.search.next(attempt.power_w, given_w, now, found_w, passes.balance,
                               given_w < low_power * steady_power_w_);
            const double wanted_w = total_power(now);
            rescale(now, wanted_w, passes.guide.next(wanted_w, given_w));
            passes.guess = attempt.solution.flux * (total_power(now) / found_w);
            passes.multiplier = wanted;
            if (poisons_) {
                poisons_->scale_end_rates(flux_power_w, now);
            }
        }
        attempt.power_w = std::move(now);
    }

    // Leaves the powers alone, to the last bit, when they already sum to `wanted_w`.
    static void rescale(std::vector<double>& power_w, double sum_w, double wanted_w) {
        if (wanted_w != sum_w) {
            for (double& power : power_w) {
                power *= wanted_w / sum_w;
            }
        }
    }

    [[nodiscard]] static std::vector<double> scaled(std::vector<double> values, double factor) {
        for (double& value : values) {
            value *= factor;
        }
        return values;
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
        // At the source level the power is not that of the step.
        if (before_w <= 1.001 * source_level * steady_power_w_ && power_w < before_w) {
            return 0.0;
        }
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
        if (poisons_) {
            poisons_->commit(rule);
        }
        kind_ = attempt.kind;
        powers_.commit(std::move(attempt.power_w), rule.step_s);
        commit(core_, step_, rule, inverse_k_, std::move(solution), state_, *parallelism_);
        hold_source_level();
    }

    // TM §18.3, source level: a shut-down core stays where its neutron source would keep it.
    void hold_source_level() {
        const double power_w =
            total_power(solve_node_powers(mesh_.solve(), core_.nodes(), state_.flux));
        const double level_w = source_level * steady_power_w_;
        if (!(power_w > 0.0) || power_w >= level_w) {
            return;
        }
        const double factor = level_w / power_w;
        state_.flux *= factor;
        state_.flux_before *= factor;
        state_.residual *= factor;
        for (std::size_t node = 0; node < state_.source.size(); ++node) {
            state_.source[node].before_previous *= factor;
            state_.source[node].previous *= factor;
            for (double& density : state_.precursors[node]) {
                density *= factor;
            }
        }
        for (std::vector<double>* power : {&powers_.now, &powers_.before}) {
            for (double& value : *power) {
                value *= factor;
            }
        }
        if (poisons_) {
            poisons_->scale_start(factor);
        }
        ++result_.source_level_steps;
    }

    // Writes the committed state down as the level.
    void record(const TimeLevel& level, const Knobs& knobs, TransientLevel entry) {
        std::vector<double> power_w = solve_node_powers(mesh_.solve(), core_.nodes(), state_.flux);
        entry.time_s = level.time_s;
        entry.power_w = total_power(power_w);
        power_w = mesh_.sum_parts(std::move(power_w));
        entry.axial_offset = axial_offset(mesh_.coarse(), power_w);
        if (feedback_ != nullptr) {
            entry.thermal = feedback_->level();
        }
        if (poisons_) {
            entry.poisons =
                poison_means(mesh_.coarse(), core_.input_nodes(), poisons_->committed());
        }
        entry.clamped_nodes = core_.clamped_nodes();
        entry.boron_change_ppm = knobs.boron_change_ppm;
        entry.rod_bank_position = knobs.rod_bank_position;
        if (edits_) {
            entry.edits = edits_->evaluate(core_, knobs, state_.flux, entry.nodal_updates > 0);
        }
        result_.history.push_back(std::move(entry));
        if (*observer_) {
            (*observer_)(result_.history.back());
        }
        if (level.field < 0) {
            return;
        }
        const std::span<const double> flux(state_.flux.data(),
                                           static_cast<std::size_t>(state_.flux.size()));
        TransientFields fields{.time_s = level.time_s,
                               .power_w = std::move(power_w),
                               .flux = mesh_.average_flux(flux),
                               .node_states = {},
                               .poisons = {}};
        if (poisons_) {
            fields.poisons = poisons_->committed();
        }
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
    const LevelObserver* observer_; // never null, may be empty
    double inverse_k_;              // λ_0
    NodalMesh mesh_;
    CoreData core_;
    KineticState state_;
    std::optional<LevelEdits> edits_;
    PassPowers powers_;
    StepKind kind_;                       // of the last step
    std::optional<PoisonMotion> poisons_; // with moving poisons
    double steady_power_w_ = 0.0;
    StepProblem step_; // the last one taken
    Transient result_;
};

} // namespace

double axial_offset(const ReactorDescription& reactor, std::span<const double> power_w) {
    const std::size_t plane = reactor.nx() * reactor.ny();
    std::vector<double> layer_w(reactor.nz(), 0.0);
    for (std::size_t node = 0; node < power_w.size(); ++node) {
        layer_w[reactor.node_positions[node] / plane] += power_w[node];
    }
    const auto powered = [](double value) { return value != 0.0; };
    const auto first = std::ranges::find_if(layer_w, powered);
    if (first == layer_w.end()) {
        return 0.0;
    }
    const auto low = static_cast<std::size_t>(std::distance(layer_w.begin(), first));
    std::size_t high = layer_w.size();
    while (!powered(layer_w[high - 1])) {
        --high;
    }
    double height = 0.0;
    for (std::size_t layer = low; layer < high; ++layer) {
        height += reactor.width_z_cm[layer];
    }
    double below = 0.0;
    double total = 0.0;
    double upper = 0.0;
    for (std::size_t layer = low; layer < high; ++layer) {
        const double width = reactor.width_z_cm[layer];
        // The share of the layer above the middle.
        const double share = std::clamp((below + width - (0.5 * height)) / width, 0.0, 1.0);
        below += width;
        total += layer_w[layer];
        upper += share * layer_w[layer];
    }
    return total == 0.0 ? 0.0 : ((2.0 * upper) - total) / total;
}

PoisonMeans poison_means(const ReactorDescription& reactor,
                         std::span<const NodeCrossSections> nodes,
                         const PoisonDensities& densities) {
    PoisonMeans sums;
    double volume_cm3 = 0.0;
    for (std::size_t node = 0; node < nodes.size(); ++node) {
        const std::optional<std::array<double, energy_group_count>>& fission =
            nodes[node].fission_per_cm;
        if (!fission || ((*fission)[0] == 0.0 && (*fission)[1] == 0.0)) {
            continue;
        }
        const double volume = node_volume_cm3(reactor, node);
        volume_cm3 += volume;
        sums.iodine_per_cm3 += volume * densities.iodine_per_cm3[node];
        sums.xenon_per_cm3 += volume * densities.xenon_per_cm3[node];
        sums.promethium_per_cm3 += volume * densities.promethium_per_cm3[node];
        sums.samarium_per_cm3 += volume * densities.samarium_per_cm3[node];
    }
    return PoisonMeans{.iodine_per_cm3 = sums.iodine_per_cm3 / volume_cm3,
                       .xenon_per_cm3 = sums.xenon_per_cm3 / volume_cm3,
                       .promethium_per_cm3 = sums.promethium_per_cm3 / volume_cm3,
                       .samarium_per_cm3 = sums.samarium_per_cm3 / volume_cm3};
}

Transient solve_transient(const Problem& problem, const SteadyState& steady,
                          std::span<const NodeState> node_states,
                          const std::optional<PoisonDensities>& poisons,
                          const Parallelism& parallelism, StepFeedback* feedback,
                          const LevelObserver& observer) {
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
    Run run(problem, options, grid.schedules, steady, node_states, poisons, parallelism, feedback,
            observer);
    StepCutting cutting(options);
    for (std::size_t n = 1; n < grid.levels.size(); ++n) {
        if (!run.advance(grid.levels[n - 1], grid.levels[n], cutting)) {
            return run.finish(false);
        }
    }
    return run.finish(true);
}

} // namespace nts::kinetics
