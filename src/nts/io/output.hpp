// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The output of a run (docs/contracts/output.md, format version 3): eigenvalue, solution
// fields, the thermal-hydraulic results of a coupled run and the run record.

#include "nts/common/build_info.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/plant_run.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <optional>
#include <span>
#include <string>

namespace nts {

inline constexpr std::int64_t output_format_version = 3;

// Output contract §2.
enum class ExitStatus : std::uint8_t {
    valid = 0,
    usage_or_write_error = 1,
    rejected = 2,
    not_converged = 3,
    clamped = 4,
    thermal_hydraulic_failure = 5
};

// Output contract §2: first match wins. A forward solve not converged gives not_converged (the
// range-end stop of the critical boron search has its own reason); then a forward positivity stop;
// then a forward eigenvalue stop; then non-positive forward flux; then an adjoint solve not
// converged, positivity stop, eigenvalue stop or non-positive adjoint flux in a node with fission
// (not_converged; elsewhere it is only reported);
// otherwise any clamp count > 0 gives clamped; otherwise valid.
struct RunClassification {
    ExitStatus exit_status = ExitStatus::valid;
    bool valid = false;
    // "converged"; "not converged: outer iteration limit <n> reached";
    // "not converged: critical boron outside the library boron range, stopped at <C_B> ppm"
    // (convergence.boron_range_end_stop; C_B = convergence.boron_step.boron_ppm, format {});
    // "not converged: fission source not positive at outer iteration <i>";
    // "not converged: eigenvalue not positive at outer iteration <i>";
    // "not the fundamental mode: <n> non-positive flux entries" (m_matrix true) or
    // "non-positive flux under coupling corrections: <n> non-positive flux entries" (m_matrix
    // false); "not converged: adjoint outer iteration limit <n> reached"; "not converged: adjoint
    // fission source not positive at outer iteration <i>"; "not converged: adjoint eigenvalue not
    // positive at outer iteration <i>"; "not the fundamental mode: <n> non-positive adjoint flux
    // entries" (m_matrix true) or "non-positive nodal adjoint: <n> non-positive adjoint flux
    // entries" (m_matrix false); "converged with table clamps: <n> node-axis clamps" (n the sum of
    // all counts).
    std::string reason;
};

// adjoint_convergence is the state of the adjoint solve; absent when no adjoint was solved.
[[nodiscard]] RunClassification
classify_run(const ConvergenceState& convergence,
             const std::optional<ConvergenceState>& adjoint_convergence,
             std::int64_t outer_iteration_limit, const ClampCounts& clamp_counts);

// Output contract §2, §5c, §6: the classification of the whole run from its steady-state
// classification `steady` (classify_run) and its transient, when there is one. The steady reasons
// come first; then a transient not converged gives status 3 with its time step; then a clamped
// steady state keeps its reason; then clamps in any time step of the transient give status 4.
[[nodiscard]] RunClassification
classify_run_with_transient(const RunClassification& steady,
                            const std::optional<kinetics::Transient>& transient);

// One input file of the run: absolute path and SHA-256 (64 lower-case hex digits); both empty
// for an absent optional document.
struct FileProvenance {
    std::filesystem::path file;
    std::string sha256;
};

// Everything the run record of output contract §6 holds.
struct RunRecord {
    RunClassification classification;
    ConvergenceState convergence;
    std::optional<ConvergenceState> adjoint_convergence; // present when an adjoint was solved
    ClampCounts clamp_counts{};
    SolverOptions options;
    bool allow_table_clamps = false;
    FileProvenance problem_input;
    std::array<FileProvenance, input_document_count> documents; // InputDocument order
    FileProvenance library;
    BuildInfo build;
    double wall_time_s = 0.0;
    std::size_t threads = 1;        // Parallelism::thread_count() of the run, `provenance/threads`
    double solve_wall_time_s = 0.0; // the solve alone (Vision P8), `provenance/solve_wall_time`
    CouplingOptions coupling_options;
    CriticalBoronOptions critical_boron;              // `options/` (output contract §6)
    PoisonOption xenon_samarium = PoisonOption::none; // `options/`, `methods/poisons`
    std::optional<TransientOptions> transient; // options/transient/ (§6); with a transient (§8.1)
};

// Output contract §5: the thermal-hydraulic results of the last coupled pass, with the layout
// that names their channels. Present exactly when the run's `feedback` is 1.
struct ThermalHydraulicOutput {
    const couple::CoreLayout& layout;
    const couple::ThermalHydraulicState& state;
};

// Output contract §5a and §6 (`methods/rod_mixing`): the rod banks of the run, their positions
// (steps) and the rod weights they were evaluated with. Present exactly when the reactor has rod
// banks.
struct RodOutput {
    std::span<const RodBank> banks;
    std::span<const double> positions;
    const RodWeights& weights;
    bool cusping_corrected = false; // TM §8.3
};

// Output contract §5c: the transient of the run and the delayed-fraction ratio of each input
// composition (`Problem::delayed_fraction_ratio`). Present exactly when the steady state converged
// and the input is a transient.
struct TransientOutput {
    const kinetics::Transient& transient;
    std::span<const double> delayed_fraction_ratio;
    // With a plant, in the order of kinetics::LoopLevel::relative_pump_speed.
    std::vector<std::string> pump_names;
};

// Output contract §5d: the steady loop around the core, whose boron is that of the core. Present
// exactly when the input has a plant and the steady state converged.
struct LoopOutput {
    const plant::LoopNetwork& network;
    const plant::SteadyLoop& loop;
    double boron_ppm = 0.0;
    std::size_t channels = 0; // of the core
};
// Output contract §5e: a plant without a reactor. Of `record` its classification and provenance
// are written. Returns as write_output.
[[nodiscard]] std::expected<void, std::string> write_plant_output(const std::filesystem::path& file,
                                                                  const plant::LoopNetwork& network,
                                                                  const couple::PlantRun& run,
                                                                  const RunRecord& record);

// Output contract §6, `methods/loop_steam`: what a run with steam in the loop has to say about it,
// nothing without; `urus` prints the same text. `transient` may be null.
[[nodiscard]] std::optional<std::string> loop_steam_note(const LoopOutput& loop,
                                                         const kinetics::Transient* transient);

// Output contract §5a: the cusping note of a run with partly rodded nodes; `urus` prints the same
// text after the eigenvalue.
inline std::string rod_cusping_note(std::size_t partly_rodded_nodes) {
    return std::format("rod cusping uncorrected: {} partly rodded nodes mixed with w = alpha zeta "
                       "and input alpha (TM §8.2); the cusping correction (TM §8.3) is off",
                       partly_rodded_nodes);
}

// Writes output contract §3-§6 for `reactor`, `state` and `node_states` (the node states the
// final cross sections were evaluated at) to `file`: first to a temporary file in the same
// directory, renamed onto `file` when complete. Returns an error message naming the file on
// failure, after removing the temporary file; `file` is then untouched.
// Preconditions: state.flux.size() == 2 * reactor.node_count(), state.power_w.size() ==
// state.volume_cm3.size() == node_states.size() == reactor.node_count(); state.adjoint.has_value()
// == record.adjoint_convergence.has_value(); thermal_hydraulics.has_value() ==
// record.coupling_options.feedback; record.classification.exit_status is valid, not_converged or
// clamped; rods is present exactly when the reactor has rod banks, and then holds at least one
// bank; boron_search is present exactly when record.critical_boron.search (output contract §5b,
// `critical_boron/`); poisons is present exactly when record.xenon_samarium is not none, with
// xenon and samarium one entry per node, and iodine and promethium one entry per node with
// `equilibrium`, empty with `input` (output contract §5, the poison densities).
// transient (output contract §5c) is present exactly when record.transient is set (the input is a
// transient) and the steady state converged; then it is written with its options (§6).
[[nodiscard]] std::expected<void, std::string>
write_output(const std::filesystem::path& file, const ReactorDescription& reactor,
             const SteadyState& state, std::span<const NodeState> node_states,
             const RunRecord& record,
             const std::optional<ThermalHydraulicOutput>& thermal_hydraulics,
             const std::optional<RodOutput>& rods,
             const std::optional<couple::CriticalBoronResult>& boron_search,
             const std::optional<PoisonDensities>& poisons,
             const std::optional<TransientOutput>& transient = std::nullopt,
             const std::optional<LoopOutput>& loop = std::nullopt);

} // namespace nts
