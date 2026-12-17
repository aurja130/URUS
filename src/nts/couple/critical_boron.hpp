// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The critical boron search (TM §6.3, PARCS §9.1 Eq. (9.1)): the uniform boron that makes
// k_eff equal the target eigenvalue, one boron step at each nodal-update point of the
// eigenvalue iteration (TM §18.2 step 3 item 5).

#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

namespace nts::couple {

// How a boron step's slope was taken (TM §6.3): the input worth estimate w (first step, or a
// secant slope that is not negative) or the secant of Eq. (6.1).
enum class BoronStepRule : std::uint8_t { worth_estimate, secant };

// Output contract §5b `history/rule`: "worth estimate", "secant".
[[nodiscard]] std::string_view boron_step_rule_name(BoronStepRule rule);

// One boron step of the search history (output contract §5b): the boron C^(n−1) in effect at the
// nodal-update point (ppm), the eigenvalue k_n there, the boron C^(n) chosen (ppm), the slope
// rule, whether the step limit cut the step, and the range clamp (−1 to C_lo, +1 to C_hi, 0 none).
struct BoronSearchStep {
    double boron_ppm = 0.0;
    double k_eff = 0.0;
    double next_boron_ppm = 0.0;
    BoronStepRule rule = BoronStepRule::worth_estimate;
    bool step_limited = false;
    std::int8_t range_clamp = 0;
};

// The result of a search (output contract §5b). `boron_ppm`: the boron in effect at the end (the
// start when no step ran; the range end after a range-end stop). `boron_converged`: the last step
// passed the boron test. `stopped_at_range_end`: the range-end stop ended the search.
struct CriticalBoronResult {
    double boron_ppm = 0.0;
    double target_eigenvalue = 1.0;
    std::array<double, 2> range_ppm{}; // [C_lo, C_hi]
    std::vector<BoronSearchStep> history;
    bool boron_converged = false;
    bool stopped_at_range_end = false;
};

// What one step hands the eigenvalue solve: its record, and whether the range-end stop ends the
// solve (the boron is then unchanged, at the range end).
struct BoronStepOutcome {
    BoronStepRecord record;
    bool range_end_stop = false;
};

// TM §6.3. One instance per solve. Preconditions: options.target_eigenvalue, worth_estimate,
// step_limit_ppm and tolerance_ppm finite and > 0; eigenvalue_tolerance > 0;
// range_ppm[0] <= start_ppm <= range_ppm[1].
class CriticalBoronSearch {
public:
    CriticalBoronSearch(const CriticalBoronOptions& options, double eigenvalue_tolerance,
                        std::array<double, 2> range_ppm, double start_ppm);

    // The boron in effect, ppm.
    [[nodiscard]] double boron_ppm() const { return result_.boron_ppm; }

    // One boron step at a nodal-update point with eigenvalue k_eff (TM §6.3): the pair
    // (C^(n−1), k_eff) is recorded; the slope s is the secant of the two latest pairs when there
    // are two and it is finite and negative, else s = −w; the step ΔC = (k_target − k_eff)/s, cut
    // to |ΔC| ≤ step_limit_ppm; C^(n) = C^(n−1) + ΔC clamped to the range. The boron test passes
    // when |k_eff − k_target| < eigenvalue_tolerance, |C^(n) − C^(n−1)| < tolerance_ppm and the
    // clamp did not act. The range-end stop: C^(n−1) is a range end, the unclamped C^(n) lies
    // beyond that same end, tests_held and fields_converged (true without feedback); C stays at
    // the end and the step is recorded with its clamp. Precondition: the search has not stopped.
    [[nodiscard]] BoronStepOutcome step(double k_eff, bool tests_held, bool fields_converged);

    [[nodiscard]] const CriticalBoronResult& result() const { return result_; }

private:
    CriticalBoronOptions options_;
    double eigenvalue_tolerance_ = 0.0;
    CriticalBoronResult result_;
};

// The node states of `stated` with every node's boron set to `boron_ppm`.
[[nodiscard]] std::vector<NodeState> with_boron(std::span<const NodeState> stated,
                                                double boron_ppm);

// The critical boron search without feedback (feedback 0, TM §6.3).
struct StatedCriticalBoron {
    SteadyState steady;                 // at the final boron; convergence carries the boron members
    CrossSectionField cross_sections;   // at the final boron
    std::vector<NodeState> node_states; // the stated node states at the final boron
    CriticalBoronResult search;
};

// The steady state of solve_steady_state with the boron the unknown: the node states are the
// stated ones with the search's boron (start: the stated boron, uniform by §10 item 13/14). The
// eigenvalue hook runs at each nodal-update point with every kernel: the nodal update when the
// kernel is nodal; the boron step; the cross sections at the new node states, D̃ from
// make_cmfd_coupling with the current D̂ kept, reassembly. A range-end stop sets
// convergence.boron_range_end_stop. Bit-for-bit the same for every thread count.
// Preconditions: load_problem passed with feedback 0 and critical_boron.search; check_solvable
// empty for the cross sections at the stated node states.
[[nodiscard]] StatedCriticalBoron solve_critical_boron_stated(const Problem& problem,
                                                              const Parallelism& parallelism);

} // namespace nts::couple
