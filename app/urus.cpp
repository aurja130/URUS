// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// urus: solves the steady state of a problem input and writes the output file (output contract §2).

#include "nts/common/build_info.hpp"
#include "nts/common/diagnostic.hpp"
#include "nts/common/floating_point.hpp"
#include "nts/common/parallel.hpp"
#include "nts/common/sha256.hpp"
#include "nts/couple/coupled_steady_state.hpp"
#include "nts/couple/coupled_step.hpp"
#include "nts/couple/critical_boron.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/couple/plant_run.hpp"
#include "nts/couple/power_held.hpp"
#include "nts/couple/primary_loop.hpp"
#include "nts/couple/stated_steady_state.hpp"
#include "nts/io/output.hpp"
#include "nts/io/plant_problem.hpp"
#include "nts/io/problem.hpp"
#include "nts/io/progress.hpp"
#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/control_rods.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/poisons.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <expected>
#include <filesystem>
#include <limits>
#include <optional>
#include <print>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {

// TM Eq. (4.11) bracket of the last outer iteration, whether it is proven (safeguarded rule with
// a bound vector, TM §4.7), and the fundamental-mode count of non-positive flux entries.
void print_bracket(std::string_view label, const nts::ConvergenceState& convergence) {
    std::println("{}eigenvalue bracket = [{:.10f}, {:.10f}], proven = {}", label,
                 convergence.eigenvalue_lower_bound, convergence.eigenvalue_upper_bound,
                 convergence.eigenvalue_bracket_proven);
    std::println("{}non-positive flux entries = {}", label, convergence.non_positive_flux_entries);
}

constexpr int exit_usage = 1;
constexpr int exit_rejected = 2;
constexpr int exit_thermal_hydraulic_failure = 5;

constexpr std::size_t max_threads = 4096;

// The command line of output contract §2.
struct Arguments {
    std::filesystem::path input;
    std::filesystem::path output;
    std::size_t threads = nts::hardware_thread_count();
    std::optional<std::filesystem::path> progress = std::nullopt;
};

void print_usage() {
    std::println(stderr,
                 "usage: urus <problem input> -o <output> [--threads <n>] [--progress <file>]");
}

// Output contract §2: `<n>` is a decimal integer written with digits only, from 1 to 4096.
std::optional<std::size_t> parse_thread_count(std::string_view text) {
    const bool digits_only =
        !text.empty() && std::ranges::all_of(text, [](char c) { return c >= '0' && c <= '9'; });
    if (!digits_only) {
        return std::nullopt;
    }
    std::size_t count = 0;
    const std::from_chars_result result =
        std::from_chars(text.data(), text.data() + text.size(), count);
    if (result.ec != std::errc{} || count < 1 || count > max_threads) {
        return std::nullopt;
    }
    return count;
}

// `<input> -o <output>`, then `--threads <n>` and `--progress <file>`, each at most once and in
// either order (output contract §2).
std::optional<Arguments> parse_arguments(int argc, char** argv) {
    if (argc < 4 || argc % 2 != 0 || std::string_view(argv[2]) != "-o") {
        return std::nullopt;
    }
    Arguments arguments{.input = argv[1], .output = argv[3]};
    bool threads_given = false;
    for (int option = 4; option < argc; option += 2) {
        const std::string_view name = argv[option];
        const std::string_view value = argv[option + 1];
        if (name == "--threads" && !threads_given) {
            const std::optional<std::size_t> threads = parse_thread_count(value);
            if (!threads) {
                return std::nullopt;
            }
            arguments.threads = *threads;
            threads_given = true;
        } else if (name == "--progress" && !arguments.progress && !value.empty()) {
            arguments.progress = value;
        } else {
            return std::nullopt;
        }
    }
    return arguments;
}

void print_diagnostics(const nts::Diagnostics& diagnostics) {
    for (const nts::Diagnostic& diagnostic : diagnostics) {
        std::println(stderr, "{}", nts::to_string(diagnostic));
    }
}

// Output contract §6 provenance: absolute path and SHA-256 of an input file; empty when absent.
std::expected<nts::FileProvenance, std::string> file_provenance(const std::filesystem::path& file) {
    nts::FileProvenance provenance;
    if (file.empty()) {
        return provenance;
    }
    provenance.file = std::filesystem::absolute(file);
    std::expected<std::string, std::string> hash = nts::sha256_file_hex(provenance.file);
    if (!hash) {
        return std::unexpected(hash.error());
    }
    provenance.sha256 = std::move(*hash);
    return provenance;
}

std::expected<void, std::string> record_inputs(const nts::Problem& problem,
                                               nts::RunRecord& record) {
    std::expected<nts::FileProvenance, std::string> input = file_provenance(problem.input.file);
    if (!input) {
        return std::unexpected(input.error());
    }
    record.problem_input = std::move(*input);
    for (std::size_t document = 0; document < nts::input_document_count; ++document) {
        std::expected<nts::FileProvenance, std::string> provenance =
            file_provenance(problem.input.document_files[document]);
        if (!provenance) {
            return std::unexpected(provenance.error());
        }
        record.documents[document] = std::move(*provenance);
    }
    std::expected<nts::FileProvenance, std::string> library =
        file_provenance(problem.input.binding.library_file);
    if (!library) {
        return std::unexpected(library.error());
    }
    record.library = std::move(*library);
    return {};
}

// The forward solve of a run and what the output records of it. With feedback 1 the layout and
// the thermal-hydraulic results of the last coupled pass.
struct Forward {
    nts::SteadyState state;
    nts::ClampCounts clamp_counts;
    nts::couple::CoreLayout layout = {};
    std::optional<nts::couple::ThermalHydraulicState> thermal_hydraulics = std::nullopt;
    // The critical boron search (output contract §5b) and, with feedback 0, the node states at
    // its boron, which the output records in place of the stated ones.
    std::optional<nts::couple::CriticalBoronResult> boron_search = std::nullopt;
    std::optional<std::vector<nts::NodeState>> boron_node_states = std::nullopt;
    // The poison densities (TM §10.2), present exactly when the poison option is not none.
    std::optional<nts::PoisonDensities> poisons = std::nullopt;
    // The primary loop, with a plant and a converged steady state (output contract §5d).
    std::optional<nts::plant::SteadyLoop> loop = std::nullopt;
};

// The forward solve (output contract §5, §6): the steady state with the stated node states, or
// with feedback 1 the coupled solve. A rejected input is printed and gives its exit status.
std::expected<Forward, int> solve_forward(const nts::Problem& problem,
                                          const nts::Parallelism& parallelism) {
    const nts::SolverOptions& options = problem.input.solver_options;
    if (!problem.input.coupling_options.feedback) {
        nts::CrossSectionField field = nts::evaluate_cross_sections(problem);
        std::optional<nts::PoisonDensities> poisons;
        if (problem.input.xenon_samarium == nts::PoisonOption::input) {
            poisons = nts::input_poison_densities(problem.input.operating_state);
            nts::apply_poison_absorption(field.nodes, *poisons);
        }
        const nts::Diagnostics solvable = nts::check_solvable(problem.input, options, field.nodes);
        if (!solvable.empty()) {
            print_diagnostics(solvable);
            return std::unexpected(exit_rejected);
        }
        // The critical boron search, the equilibrium poison update, the neighbour and the cusping
        // correction run at each nodal-update point (TM §6.3, §7.6, §8.3, §10.2); otherwise the
        // steady state is solved at the stated node states.
        if (problem.input.critical_boron.search ||
            problem.input.xenon_samarium == nts::PoisonOption::equilibrium ||
            options.neighbour_correction || !field.tips.empty()) {
            nts::couple::StatedSteadyState stated =
                nts::couple::solve_stated_with_updates(problem, parallelism);
            return Forward{.state = std::move(stated.steady),
                           .clamp_counts = stated.cross_sections.clamp_counts,
                           .boron_search = std::move(stated.search),
                           .boron_node_states = std::move(stated.node_states),
                           .poisons = std::move(stated.poisons)};
        }
        return Forward{.state = nts::solve_steady_state(
                           problem.input.reactor, field.nodes, options,
                           problem.input.operating_state.thermal_power_w, parallelism),
                       .clamp_counts = field.clamp_counts,
                       .poisons = std::move(poisons)};
    }

    std::expected<nts::couple::CoupledStart, nts::couple::ThermalHydraulicFailure> start =
        nts::couple::start_coupled_steady_state(problem, parallelism);
    if (!start) {
        std::println(stderr, "urus: thermal-hydraulic failure: {}", start.error().message);
        return std::unexpected(exit_thermal_hydraulic_failure);
    }
    const nts::Diagnostics solvable =
        nts::check_solvable(problem.input, options, start->cross_sections.nodes);
    if (!solvable.empty()) {
        print_diagnostics(solvable);
        return std::unexpected(exit_rejected);
    }
    const nts::Diagnostics reflector =
        nts::couple::check_reflector_fission(problem, start->layout, start->cross_sections.nodes);
    if (!reflector.empty()) {
        print_diagnostics(reflector);
        return std::unexpected(exit_rejected);
    }
    // The solve consumes the start, so the layout the output names its channels by is copied.
    nts::couple::CoreLayout layout = start->layout;
    std::expected<nts::couple::CoupledSteadyState, nts::couple::ThermalHydraulicFailure> coupled =
        nts::couple::solve_coupled_steady_state(problem, std::move(*start), parallelism);
    if (!coupled) {
        std::println(stderr, "urus: thermal-hydraulic failure: {}", coupled.error().message);
        return std::unexpected(exit_thermal_hydraulic_failure);
    }
    std::optional<nts::plant::SteadyLoop> loop;
    if (problem.input.loop_network && coupled->steady.convergence.converged) {
        std::expected<nts::plant::SteadyLoop, nts::couple::ThermalHydraulicFailure> solved =
            nts::couple::initialize_loop(problem, layout, coupled->thermal_hydraulics, parallelism);
        if (!solved) {
            std::println(stderr, "urus: thermal-hydraulic failure: {}", solved.error().message);
            return std::unexpected(exit_thermal_hydraulic_failure);
        }
        loop = std::move(*solved);
    }
    return Forward{.state = std::move(coupled->steady),
                   .clamp_counts = coupled->cross_sections.clamp_counts,
                   .layout = std::move(layout),
                   .thermal_hydraulics = std::move(coupled->thermal_hydraulics),
                   .boron_search = std::move(coupled->boron_search),
                   .poisons = std::move(coupled->poisons),
                   .loop = std::move(loop)};
}

// The node states the output records and a transient starts from (output contract §5): those of
// the coupled solve, those at the found boron, or the stated ones.
std::span<const nts::NodeState> recorded_node_states(const nts::Problem& problem,
                                                     const Forward& forward) {
    if (forward.thermal_hydraulics) {
        return forward.thermal_hydraulics->node_states;
    }
    if (forward.boron_node_states) {
        return *forward.boron_node_states;
    }
    return problem.input.operating_state.node_states;
}

std::vector<std::string> pump_names_of(const nts::Problem& problem) {
    return problem.input.loop_network ? nts::plant::pump_names(*problem.input.loop_network)
                                      : std::vector<std::string>{};
}

std::vector<std::string> bank_names_of(const nts::Problem& problem) {
    std::vector<std::string> names;
    names.reserve(problem.input.rod_banks.size());
    for (const nts::RodBank& bank : problem.input.rod_banks) {
        names.push_back(bank.name);
    }
    return names;
}

// The progress file of a run that asks for one (output contract §2a); without a transient it stays
// empty.
std::expected<std::optional<nts::ProgressFile>, int> open_progress(const Arguments& arguments,
                                                                   const nts::Problem& problem) {
    std::optional<nts::ProgressFile> progress;
    if (!arguments.progress) {
        return progress;
    }
    progress.emplace(*arguments.progress, pump_names_of(problem), bank_names_of(problem));
    if (!progress->good()) {
        std::println(stderr, "urus: cannot write the progress file {}",
                     arguments.progress->string());
        return std::unexpected(exit_usage);
    }
    return progress;
}

// A progress file that could not be written to its end leaves the results as they are.
void print_if_incomplete(const std::optional<nts::ProgressFile>& progress) {
    if (progress && !progress->good()) {
        std::println(stderr, "urus: the progress file is incomplete: writing it failed");
    }
}

// The transient of the input from the converged steady state, with feedback when that has it.
std::optional<nts::kinetics::Transient>
solve_transient_of(const nts::Problem& problem, const Forward& forward,
                   std::span<const nts::NodeState> node_states, const nts::Parallelism& parallelism,
                   std::optional<nts::ProgressFile>& progress) {
    if (!problem.input.transient || !forward.state.convergence.converged) {
        return std::nullopt;
    }
    nts::kinetics::LevelObserver observer;
    if (progress) {
        observer = [&progress](const nts::kinetics::TransientLevel& level) {
            progress->write(level);
        };
    }
    if (problem.input.transient->power_held) {
        const nts::couple::HeldStart start{
            .steady = &forward.state,
            .poisons = forward.poisons ? &*forward.poisons : nullptr,
            .node_states = node_states,
            .thermal = forward.thermal_hydraulics ? &*forward.thermal_hydraulics : nullptr};
        return nts::couple::solve_power_held(problem, start, parallelism, observer);
    }
    std::optional<nts::couple::ThermalFeedback> feedback;
    if (forward.thermal_hydraulics) {
        feedback.emplace(problem, forward.layout, *forward.thermal_hydraulics,
                         forward.state.power_w, parallelism,
                         forward.loop ? &*forward.loop : nullptr);
    }
    return nts::kinetics::solve_transient(problem, forward.state, node_states, forward.poisons,
                                          parallelism, feedback ? &*feedback : nullptr, observer);
}

void print_transient(const nts::kinetics::Transient& transient, bool decay_heat) {
    const nts::kinetics::TransientLevel& last = transient.history.back();
    const double largest_residual =
        std::ranges::max(transient.history, {}, &nts::kinetics::TransientLevel::residual).residual;
    std::println("transient converged = {}, steps = {}, end time = {:.6e} s, power = {:.6e} W, "
                 "largest residual = {:.3e}",
                 transient.converged, transient.history.size() - 1, last.time_s, last.power_w,
                 largest_residual);
    if (last.thermal && !decay_heat) {
        std::println("decay heat off: the thermal power is the fission power");
    }
}

void print_loop(const nts::plant::LoopNetwork& network,
                const std::optional<nts::plant::SteadyLoop>& loop) {
    std::println("plant: {} components and {} connections{}", network.components.size(),
                 network.connections.size(),
                 loop ? "" : "; the loop is not solved, since the steady state did not converge");
    if (!loop) {
        return;
    }
    std::println("primary loop: heat load = {:.6e} W, of it pump power = {:.6e} W, pump speed = "
                 "{:.6f} of the rated one, secondary temperature = {:.3f} K",
                 loop->heat_load_w, loop->pump_power_w, loop->relative_speed,
                 loop->secondary_temperature_k);
    if (loop->steam_side) {
        const nts::plant::SteamSideState& steam = loop->steam_side->state;
        std::println("secondary side: steam demand = {:.4f} of the full steam flow, {:.3f} kg/s at "
                     "{:.4f} MPa, feedwater {:.2f} K",
                     steam.demand_kg_per_s / nts::plant::full_steam_flow_kg_per_s(network),
                     steam.demand_kg_per_s, steam.line_pressure_pa * 1.0e-6,
                     loop->steam_side->feedwater_temperature_k);
    }
    const std::vector<std::string> pumps = nts::plant::pump_names(network);
    for (std::size_t pump = 0; pump < pumps.size(); ++pump) {
        if (loop->state.x.relative_speed[pump] == 0.0) {
            std::println("pump at rest: {}", pumps[pump]);
        }
    }
    std::println("loop iterations = {}, residuals: mass = {:.3e}, energy = {:.3e}, momentum = "
                 "{:.3e}, tolerance = {:.0e}",
                 loop->iterations, loop->mass_residual, loop->energy_residual,
                 loop->momentum_residual, nts::plant::network_tolerance);
}

void print_steam(const std::optional<nts::LoopOutput>& loop,
                 const std::optional<nts::kinetics::Transient>& transient) {
    const std::optional<std::string> note =
        loop ? nts::loop_steam_note(*loop, transient ? &*transient : nullptr) : std::nullopt;
    if (note) {
        std::println("{}", *note);
    }
}

// A plant without a reactor (problem input contract §9b, output contract §5e).
int run_plant_problem(const Arguments& arguments, std::chrono::steady_clock::time_point start) {
    const std::expected<nts::PlantProblem, nts::Diagnostics> problem =
        nts::load_plant_problem(arguments.input);
    if (!problem) {
        print_diagnostics(problem.error());
        return exit_rejected;
    }
    if (arguments.progress) {
        std::println(stderr, "urus: a plant without a reactor writes no progress file");
        return exit_usage;
    }
    nts::RunRecord record;
    std::expected<nts::FileProvenance, std::string> input = file_provenance(problem->file);
    if (!input) {
        std::println(stderr, "urus: {}", input.error());
        return exit_rejected;
    }
    record.problem_input = std::move(*input);
    for (std::size_t document = 0; document < nts::input_document_count; ++document) {
        std::expected<nts::FileProvenance, std::string> provenance =
            file_provenance(problem->document_files[document]);
        if (!provenance) {
            std::println(stderr, "urus: {}", provenance.error());
            return exit_rejected;
        }
        record.documents[document] = std::move(*provenance);
    }

    const std::chrono::steady_clock::time_point solve_start = std::chrono::steady_clock::now();
    const std::expected<nts::couple::PlantRun, std::string> run = nts::couple::run_plant(*problem);
    if (!run) {
        std::println(stderr, "urus: thermal-hydraulic failure: {}", run.error());
        return exit_thermal_hydraulic_failure;
    }
    const auto now = std::chrono::steady_clock::now();
    record.solve_wall_time_s = std::chrono::duration<double>(now - solve_start).count();
    record.wall_time_s = std::chrono::duration<double>(now - start).count();
    record.build = nts::build_info();
    record.classification = {
        .exit_status = nts::ExitStatus::valid, .valid = true, .reason = "converged"};
    if (run->failure) {
        record.classification = {.exit_status = nts::ExitStatus::not_converged,
                                 .valid = false,
                                 .reason = "transient not converged: " + *run->failure};
    }
    const std::expected<void, std::string> written =
        nts::write_plant_output(arguments.output, problem->network, *run, record);
    if (!written) {
        std::println(stderr, "urus: {}", written.error());
        return exit_usage;
    }
    std::println("plant without a reactor: {} components, {} connections and {} heat connections",
                 problem->network.components.size(), problem->network.connections.size(),
                 problem->network.heat_connections.size());
    std::println("iterations = {}, residuals: mass = {:.3e}, energy = {:.3e}, momentum = {:.3e}, "
                 "tolerance = {:.0e}",
                 run->steady.iterations, run->steady.mass_residual, run->steady.energy_residual,
                 run->steady.momentum_residual, nts::plant::loop_step_tolerance);
    std::println("status = {} ({})", static_cast<int>(record.classification.exit_status),
                 record.classification.reason);
    if (!run->history.empty()) {
        std::println("time steps = {}, end time = {:.6e} s", run->history.size() - 1,
                     run->history.back().time_s);
    }
    return static_cast<int>(record.classification.exit_status);
}

int run_urus(int argc, char** argv) {
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    const std::optional<Arguments> arguments = parse_arguments(argc, argv);
    if (!arguments) {
        print_usage();
        return exit_usage;
    }
    const std::filesystem::path& input_file = arguments->input;
    const std::filesystem::path& output_file = arguments->output;
    const nts::Parallelism parallelism(arguments->threads);

    if (nts::is_plant_problem(input_file)) {
        return run_plant_problem(*arguments, start);
    }
    std::expected<nts::Problem, nts::Diagnostics> loaded = nts::load_problem(input_file);
    if (!loaded) {
        print_diagnostics(loaded.error());
        return exit_rejected;
    }
    const nts::Problem problem = std::move(*loaded);
    const nts::SolverOptions& options = problem.input.solver_options;

    nts::RunRecord record;
    std::expected<void, std::string> inputs = record_inputs(problem, record);
    if (!inputs) {
        std::println(stderr, "urus: {}", inputs.error());
        return exit_rejected;
    }

    std::expected<std::optional<nts::ProgressFile>, int> progress =
        open_progress(*arguments, problem);
    if (!progress) {
        return progress.error();
    }

    const std::chrono::steady_clock::time_point solve_start = std::chrono::steady_clock::now();
    const std::expected<Forward, int> forward = solve_forward(problem, parallelism);
    if (!forward) {
        return forward.error();
    }
    // The transient (output contract §5c) starts from the steady state at the node states the
    // output records; it is solved only when the steady state converged.
    const std::span<const nts::NodeState> node_states = recorded_node_states(problem, *forward);
    const std::optional<nts::kinetics::Transient> transient =
        solve_transient_of(problem, *forward, node_states, parallelism, *progress);
    print_if_incomplete(*progress);
    const double solve_wall_time_s =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - solve_start).count();
    const double wall_time_s =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

    std::optional<nts::ConvergenceState> adjoint_convergence;
    if (forward->state.adjoint) {
        adjoint_convergence = forward->state.adjoint->convergence;
    }
    record.classification = nts::classify_run_with_transient(
        nts::classify_run(forward->state.convergence, adjoint_convergence,
                          options.outer_iteration_limit, forward->clamp_counts),
        transient);
    record.convergence = forward->state.convergence;
    record.adjoint_convergence = adjoint_convergence;
    record.clamp_counts = forward->clamp_counts;
    record.options = options;
    record.allow_table_clamps = problem.input.allow_table_clamps;
    record.coupling_options = problem.input.coupling_options;
    record.critical_boron = problem.input.critical_boron;
    record.xenon_samarium = problem.input.xenon_samarium;
    record.transient = problem.input.transient;
    record.threads = parallelism.thread_count();
    record.build = nts::build_info();
    record.wall_time_s = wall_time_s;
    record.solve_wall_time_s = solve_wall_time_s;

    const nts::SteadyState& state = forward->state;
    std::optional<nts::ThermalHydraulicOutput> thermal_output;
    if (forward->thermal_hydraulics) {
        thermal_output.emplace(nts::ThermalHydraulicOutput{.layout = forward->layout,
                                                           .state = *forward->thermal_hydraulics});
    }
    // The rod weights of the run's rod banks at the control positions (output contract §5a).
    std::optional<nts::RodWeights> rod_weights_value;
    std::optional<nts::RodOutput> rods;
    if (!problem.input.rod_banks.empty()) {
        rod_weights_value =
            nts::rod_weights(problem.input.reactor, problem.input.rod_banks,
                             problem.input.control_signals.rod_bank_position, state.tip_shapes);
        rods.emplace(nts::RodOutput{.banks = problem.input.rod_banks,
                                    .positions = problem.input.control_signals.rod_bank_position,
                                    .weights = *rod_weights_value,
                                    .cusping_corrected = options.cusping_correction});
    }
    std::optional<nts::TransientOutput> transient_output;
    if (transient) {
        transient_output.emplace(
            nts::TransientOutput{.transient = *transient,
                                 .delayed_fraction_ratio = problem.delayed_fraction_ratio,
                                 .pump_names = pump_names_of(problem)});
    }
    std::optional<nts::LoopOutput> loop_output;
    if (forward->loop && problem.input.loop_network) {
        loop_output.emplace(nts::LoopOutput{.network = *problem.input.loop_network,
                                            .loop = *forward->loop,
                                            .boron_ppm = node_states.front().boron_ppm,
                                            .channels = forward->layout.channels.size()});
    }
    const std::expected<void, std::string> written = nts::write_output(
        output_file, problem.input.reactor, state, node_states, record, thermal_output, rods,
        forward->boron_search, forward->poisons, transient_output, loop_output);
    if (!written) {
        std::println(stderr, "urus: {}", written.error());
        return exit_usage;
    }

    print_steam(loop_output, transient);
    std::println("k_eff = {:.10f}", state.k_eff);
    if (forward->boron_search) {
        const nts::couple::CriticalBoronResult& search = *forward->boron_search;
        double boron_change = std::numeric_limits<double>::quiet_NaN();
        double eigenvalue_deviation = std::numeric_limits<double>::quiet_NaN();
        if (!search.history.empty()) {
            const nts::couple::BoronSearchStep& last = search.history.back();
            boron_change = last.next_boron_ppm - last.boron_ppm;
            eigenvalue_deviation = last.k_eff - search.target_eigenvalue;
        }
        std::println("critical boron: {} ppm, steps = {}, boron change = {:.3e} ppm, "
                     "eigenvalue deviation = {:.3e}",
                     search.boron_ppm, search.history.size(), boron_change, eigenvalue_deviation);
    }
    if (rod_weights_value && rod_weights_value->partly_rodded_node_count > 0 &&
        !options.cusping_correction) {
        std::println("{}", nts::rod_cusping_note(rod_weights_value->partly_rodded_node_count));
    }
    std::println("converged = {}, outer iterations = {}, eigenvalue change = {:.3e}",
                 state.convergence.converged, state.convergence.outer_iterations,
                 state.convergence.eigenvalue_change);
    print_bracket("", state.convergence);
    if (problem.input.loop_network) {
        print_loop(*problem.input.loop_network, forward->loop);
    }
    std::println("status = {} ({})", static_cast<int>(record.classification.exit_status),
                 record.classification.reason);
    if (transient) {
        print_transient(*transient, record.transient && record.transient->decay_heat);
    }
    if (forward->thermal_hydraulics.has_value()) { // present exactly with feedback 1
        const nts::ConvergenceState& convergence = state.convergence;
        const nts::couple::ThermalHydraulicState& thermal = *forward->thermal_hydraulics;
        std::println("coupled passes = {}, moderator density change = {:.3e}, "
                     "doppler temperature change = {:.3e}, fields converged = {}",
                     convergence.coupled_passes, convergence.moderator_density_change,
                     convergence.doppler_temperature_change, convergence.fields_converged);
        std::println("node power = {:.6e} W, coolant heat = {:.6e} W, relative imbalance = {:.3e}",
                     thermal.node_power_w, thermal.coolant_heat_w,
                     (thermal.coolant_heat_w - thermal.node_power_w) / thermal.node_power_w);
    }
    if (state.adjoint) {
        const nts::AdjointSolution& adjoint = *state.adjoint;
        std::println("adjoint k_eff = {:.10f}", adjoint.k_eff);
        std::println("eigenvalue difference = {:.3e}", adjoint.k_eff - state.k_eff);
        std::println("adjoint converged = {}, outer iterations = {}, eigenvalue change = {:.3e}",
                     adjoint.convergence.converged, adjoint.convergence.outer_iterations,
                     adjoint.convergence.eigenvalue_change);
        print_bracket("adjoint ", adjoint.convergence);
        if (adjoint.convergence.non_positive_flux_entries > 0) {
            std::println("adjoint non-positive entries in nodes with fission = {}, smallest over "
                         "largest adjoint flux = {:.3e}",
                         adjoint.convergence.non_positive_fission_entries,
                         adjoint.convergence.smallest_flux_ratio);
        }
    }
    return static_cast<int>(record.classification.exit_status);
}

} // namespace

int main(int argc, char** argv) {
    // The handlers print with C stdio, which does not throw, so no exception leaves main.
    try {
        nts::configure_floating_point_environment();
        return run_urus(argc, argv);
    } catch (const std::exception& failure) {
        std::fputs("urus: ", stderr);
        std::fputs(failure.what(), stderr);
        std::fputs("\n", stderr);
    } catch (...) {
        std::fputs("urus: unknown error\n", stderr);
    }
    return exit_usage;
}
