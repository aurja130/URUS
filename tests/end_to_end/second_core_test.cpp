// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// End-to-end tests of the `urus` executable on the second core (milestone 2 plan §3 2.4): the
// coupled steady state at the production tolerances, the thermal-hydraulic failure, and the
// rejected inputs. The problem inputs are written by tools/inputs/second_core.py against the
// second-core library, run through the binary, and the output is read back. Exit statuses and
// output members follow docs/contracts/output.md (sections 2, 5 and 6); the diagnostics follow
// docs/contracts/problem_input.md (section 10).

#include <gtest/gtest.h>

#include <H5Cpp.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <iterator>
#include <numeric>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <vector>

namespace nts::test {
namespace {

namespace fs = std::filesystem;

constexpr int status_ok = 0;
constexpr int status_rejected = 2;
constexpr int status_thermal_hydraulic_failure = 5;

// The second core of tools/inputs/second_core.py: an 11 x 11 x 14 grid of positions with 69 fuel
// (channel) positions, at the production tolerances, carrying 8.5e8 W.
constexpr std::ptrdiff_t core_side = 11;
constexpr std::ptrdiff_t core_layers = 14;
constexpr std::size_t core_positions_per_layer = static_cast<std::size_t>(core_side * core_side);
constexpr std::size_t channel_count = 69;
constexpr double thermal_power_w = 8.5e8;
// The production tolerances of milestone 2 plan §2.1: ε_F for the field changes, ε_T for the
// fuel rods, and the energy balance of plan §5 ('Core energy balance').
constexpr double production_field_tolerance = 5e-4;
constexpr double production_fuel_rod_tolerance_k = 1e-3;
constexpr double energy_balance_tolerance = 1e-12;
constexpr std::string_view problem_file = "problem.h5";

std::string shell_quote(const std::string& text) {
    std::string quoted{"'"};
    for (const char c : text) {
        if (c == '\'') {
            quoted += R"('\'')";
        } else {
            quoted += c;
        }
    }
    quoted += '\'';
    return quoted;
}

std::string read_text(const fs::path& file) {
    std::ifstream in(file, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

std::int64_t int_attribute(const H5::H5Object& object, const std::string& name) {
    const H5::Attribute attribute = object.openAttribute(name);
    std::int64_t value = 0;
    attribute.read(H5::PredType::NATIVE_INT64, &value);
    return value;
}

std::size_t element_count(const H5::DataSet& dataset) {
    return static_cast<std::size_t>(dataset.getSpace().getSimpleExtentNpoints());
}

std::vector<double> doubles(const H5::Group& group, const std::string& name) {
    const H5::DataSet dataset = group.openDataSet(name);
    std::vector<double> values(element_count(dataset));
    dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

std::vector<std::int64_t> integers(const H5::Group& group, const std::string& name) {
    const H5::DataSet dataset = group.openDataSet(name);
    std::vector<std::int64_t> values(element_count(dataset));
    dataset.read(values.data(), H5::PredType::NATIVE_INT64);
    return values;
}

double scalar_double(const H5::Group& group, const std::string& name) {
    return doubles(group, name).at(0);
}

std::int64_t scalar_int(const H5::Group& group, const std::string& name) {
    return integers(group, name).at(0);
}

struct RunResult {
    int status = -1;
    std::string out;
    std::string err;
};

// The radial positions the second core excludes (tools/inputs/second_core.py): a fuel position
// (a channel) and a reflector position, one with a fuel position among its eight neighbours, are
// nodes; every other position is excluded. Indexed j * 11 + i.
std::vector<bool> excluded_positions(const std::vector<std::int64_t>& channel_position) {
    std::vector<bool> fuel(core_positions_per_layer, false);
    for (std::size_t channel = 0; channel < channel_count; ++channel) {
        const auto i = static_cast<std::size_t>(channel_position[2 * channel]);
        const auto j = static_cast<std::size_t>(channel_position[(2 * channel) + 1]);
        fuel[(j * 11) + i] = true;
    }
    std::vector<bool> excluded(core_positions_per_layer, false);
    for (std::ptrdiff_t j = 0; j < core_side; ++j) {
        for (std::ptrdiff_t i = 0; i < core_side; ++i) {
            bool near_fuel = false;
            for (std::ptrdiff_t dj = -1; dj <= 1; ++dj) {
                for (std::ptrdiff_t di = -1; di <= 1; ++di) {
                    const std::ptrdiff_t ni = i + di;
                    const std::ptrdiff_t nj = j + dj;
                    if (ni < 0 || nj < 0 || ni >= core_side || nj >= core_side) {
                        continue;
                    }
                    near_fuel = near_fuel || fuel[static_cast<std::size_t>((nj * core_side) + ni)];
                }
            }
            const auto index = static_cast<std::size_t>((j * core_side) + i);
            excluded[index] = !fuel[index] && !near_fuel;
        }
    }
    return excluded;
}

// Prints the convergence state of the run: the acceptance record of the coupled steady state.
void print_convergence_state(const H5::Group& root) {
    const H5::Group record = root.openGroup("run_record");
    const H5::Group convergence = record.openGroup("convergence");
    const H5::Group coupled = record.openGroup("coupled_convergence");
    const std::vector<std::int64_t> counts = integers(record.openGroup("table_clamps"), "counts");
    const auto clamps = std::accumulate(counts.begin(), counts.end(), std::int64_t{0});
    std::println(
        "second core: k_eff {:.12f}, outer iterations {}, nodal updates {}, coupled passes "
        "{}",
        scalar_double(root.openGroup("eigenvalue"), "k_eff"),
        scalar_int(convergence, "outer_iterations"), scalar_int(convergence, "nodal_updates"),
        scalar_int(coupled, "coupled_passes"));
    std::println(
        "second core: field changes: moderator density {:.3e}, doppler temperature {:.3e}, "
        "fuel rod temperature {:.3e} K",
        scalar_double(coupled, "moderator_density_change"),
        scalar_double(coupled, "doppler_temperature_change"),
        scalar_double(coupled, "fuel_rod_temperature_change"));
    std::println("second core: residual {:.3e}, table clamps {}, UO2 clamped rings {}, zircaloy "
                 "clamped rings {}",
                 scalar_double(convergence, "residual"), clamps,
                 scalar_int(coupled, "uo2_clamped_rings"),
                 scalar_int(coupled, "zircaloy_clamped_rings"));
}

// Two fields of the same size are equal, with NaN (the excluded positions) equal to NaN.
void expect_same_values(const std::vector<double>& actual, const std::vector<double>& expected,
                        const std::string& name) {
    ASSERT_EQ(actual.size(), expected.size()) << name;
    for (std::size_t i = 0; i < actual.size(); ++i) {
        if (std::isnan(expected[i])) {
            EXPECT_TRUE(std::isnan(actual[i])) << name << " at " << i;
        } else {
            EXPECT_EQ(actual[i], expected[i]) << name << " at " << i;
        }
    }
}

// A scalar double of two runs, equal bit for bit (NaN equal to NaN).
void expect_same_scalar(const H5::Group& actual, const H5::Group& expected,
                        const std::string& name) {
    expect_same_values({scalar_double(actual, name)}, {scalar_double(expected, name)}, name);
}

// The solution of two runs, equal bit for bit: k_eff, every node field of output contract §5 and
// every convergence dataset of §6 (the coupled one with feedback 1).
void expect_same_solution(const H5::Group& actual, const H5::Group& expected) {
    expect_same_scalar(actual.openGroup("eigenvalue"), expected.openGroup("eigenvalue"), "k_eff");
    const H5::Group actual_fields = actual.openGroup("fields");
    const H5::Group expected_fields = expected.openGroup("fields");
    for (const std::string name :
         {"flux", "power", "power_density", "doppler_temperature", "moderator_temperature",
          "moderator_density", "boron", "fuel_centreline_temperature", "fuel_surface_temperature",
          "clad_surface_temperature"}) {
        expect_same_values(doubles(actual_fields, name), doubles(expected_fields, name), name);
    }

    const H5::Group actual_record = actual.openGroup("run_record");
    const H5::Group expected_record = expected.openGroup("run_record");
    const H5::Group actual_convergence = actual_record.openGroup("convergence");
    const H5::Group expected_convergence = expected_record.openGroup("convergence");
    for (const std::string name : {"converged", "outer_iterations", "inner_iterations",
                                   "nodal_updates", "skipped_face_updates", "dominance_loss_faces",
                                   "eigenvalue_bracket_proven", "non_positive_flux_entries"}) {
        EXPECT_EQ(scalar_int(actual_convergence, name), scalar_int(expected_convergence, name))
            << name;
    }
    for (const std::string name :
         {"eigenvalue_change", "fission_source_l2_change", "fission_source_linf_change", "residual",
          "coupling_correction_change", "eigenvalue_lower_bound", "eigenvalue_upper_bound",
          "largest_coupling_correction_ratio"}) {
        expect_same_scalar(actual_convergence, expected_convergence, name);
    }
    const H5::Group actual_coupled = actual_record.openGroup("coupled_convergence");
    const H5::Group expected_coupled = expected_record.openGroup("coupled_convergence");
    for (const std::string name :
         {"coupled_passes", "fields_converged", "flow_iterations", "channel_sweeps",
          "fuel_rod_iterations", "uo2_clamped_rings", "zircaloy_clamped_rings",
          "friction_out_of_range", "dittus_boelter_out_of_range", "thom_out_of_range",
          "two_phase_cells", "nucleate_boiling_cells"}) {
        EXPECT_EQ(scalar_int(actual_coupled, name), scalar_int(expected_coupled, name)) << name;
    }
    for (const std::string name :
         {"moderator_density_change", "doppler_temperature_change", "flow_change",
          "pressure_drop_spread", "channel_pressure_change", "fuel_rod_temperature_change"}) {
        expect_same_scalar(actual_coupled, expected_coupled, name);
    }
}

class SecondCoreEndToEnd : public testing::Test {
protected:
    void SetUp() override {
        const std::string test_name = testing::UnitTest::GetInstance()->current_test_info()->name();
        root_ =
            fs::temp_directory_path() / std::format("nts_second_core_{}_{}", getpid(), test_name);
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
        static_cast<void>(fs::create_directories(root_, ignored));
    }

    void TearDown() override {
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
    }

    // Writes the case `case_name` of tools/inputs/second_core.py into root_/<directory>, against
    // the second-core library, with the writer's `options`. Returns the problem input's path
    // relative to root_.
    std::string write_case(const std::string& case_name, const std::string& directory,
                           const std::string& options) {
        const std::string command =
            std::format("cd {} && {} -m tools.inputs.second_core {} {} --library {} {}",
                        shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE), case_name,
                        shell_quote((root_ / directory).string()),
                        shell_quote(NTS_SECOND_CORE_LIBRARY), options);
        const RunResult written = run_shell(command, "write_" + directory);
        EXPECT_EQ(written.status, status_ok) << written.err;
        return directory + "/" + std::string(problem_file);
    }

    // The case `case_name` written into root_/<case_name>.
    std::string write_second_core(const std::string& case_name, const std::string& options) {
        return write_case(case_name, case_name, options);
    }

    // Writes the case into root_/<directory> with the writer's `options` and runs urus on it, the
    // output being root_/<directory>.h5.
    RunResult solve(const std::string& case_name, const std::string& directory,
                    const std::string& options) {
        const std::string input = write_case(case_name, directory, options);
        return run_urus(std::format("{} -o {}.h5 --threads {}", shell_quote(input), directory,
                                    NTS_TEST_THREADS),
                        directory);
    }

    // Runs urus from root_, the working directory, with `arguments` as given.
    RunResult run_urus(const std::string& arguments, const std::string& tag) {
        const std::string command = std::format("cd {} && {} {}", shell_quote(root_.string()),
                                                shell_quote(NTS_URUS_EXECUTABLE), arguments);
        return run_shell(command, tag);
    }

    // Runs a shell command with its stdout and stderr captured in root_/<tag>.{stdout,stderr}.
    RunResult run_shell(const std::string& command, const std::string& tag) {
        const fs::path out = root_ / (tag + ".stdout");
        const fs::path err = root_ / (tag + ".stderr");
        const std::string full = std::format("{} > {} 2> {}", command, shell_quote(out.string()),
                                             shell_quote(err.string()));
        // The test drives the command line as a user would; every path in `full` is shell-quoted
        // and comes from the test itself.
        // NOLINTNEXTLINE(bugprone-command-processor): see above.
        const int wait_status = std::system(full.c_str());
        RunResult result;
        // POSIX defines WIFEXITED and WEXITSTATUS in <stdlib.h>, reached through <cstdlib>.
        // NOLINTNEXTLINE(misc-include-cleaner): see above.
        result.status = WIFEXITED(wait_status) ? WEXITSTATUS(wait_status) : -1;
        result.out = read_text(out);
        result.err = read_text(err);
        return result;
    }

    // Exit status 2 or 5 writes nothing: the output named `output_name` is not created, and the
    // diagnostic is on stderr.
    void expect_no_output(const RunResult& run, const std::string& output_name,
                          const std::string& diagnostic) {
        EXPECT_NE(run.err.find(diagnostic), std::string::npos) << run.err;
        EXPECT_FALSE(fs::exists(root_ / output_name));
    }

    // NOLINTNEXTLINE(misc-non-private-member-variables-in-classes): TEST_F bodies are subclasses
    fs::path root_;
};

TEST_F(SecondCoreEndToEnd, ConvergesAtProductionTolerances) {
    // Acceptance of plan §3 2.4: the coupled steady state converges at the production tolerances
    // and records its convergence state (TM §18.2).
    const std::string input = write_second_core("second_core", "");
    const RunResult run = run_urus(
        std::format("{} -o second_core.h5 --threads {}", shell_quote(input), NTS_TEST_THREADS),
        "second_core");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "second_core.h5"));

    const H5::H5File file((root_ / "second_core.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    EXPECT_EQ(int_attribute(root, "format_version"), 3);
    print_convergence_state(root);

    const H5::Group record = root.openGroup("run_record");
    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    const H5::Group coupled = record.openGroup("coupled_convergence");
    EXPECT_EQ(scalar_int(coupled, "fields_converged"), 1);
    EXPECT_GE(scalar_int(coupled, "coupled_passes"), 1);
    EXPECT_LE(scalar_double(coupled, "moderator_density_change"), production_field_tolerance);
    EXPECT_LE(scalar_double(coupled, "doppler_temperature_change"), production_field_tolerance);
    EXPECT_LE(scalar_double(coupled, "fuel_rod_temperature_change"),
              production_fuel_rod_tolerance_k);

    // The energy balance of the last coupled pass closes to round-off (plan §5).
    const H5::Group thermal = root.openGroup("thermal_hydraulics");
    const double imbalance =
        scalar_double(thermal.openGroup("energy_balance"), "relative_imbalance");
    EXPECT_LE(std::abs(imbalance), energy_balance_tolerance);
    EXPECT_EQ(integers(thermal, "channel_position").size(), 2 * channel_count);

    // The power is NaN exactly at the excluded positions, and sums to the thermal power.
    const std::vector<std::int64_t> channel_position = integers(thermal, "channel_position");
    const std::vector<bool> excluded = excluded_positions(channel_position);
    const std::vector<double> power = doubles(root.openGroup("fields"), "power");
    ASSERT_EQ(power.size(), core_positions_per_layer * static_cast<std::size_t>(core_layers));
    double total = 0.0;
    for (std::size_t node = 0; node < power.size(); ++node) {
        const bool hole = excluded[node % core_positions_per_layer];
        EXPECT_EQ(std::isnan(power[node]), hole) << "node " << node;
        if (!std::isnan(power[node])) {
            total += power[node];
        }
    }
    EXPECT_NEAR(total, thermal_power_w, 1e-10 * thermal_power_w);
}

TEST_F(SecondCoreEndToEnd, VerificationCoreConvergesOnTheDividedMesh) {
    // Problem input contract §3: coupled passes with the nodal kernel on 2 x 2 nodes per position.
    // The coolant takes the power summed over the parts, and every field keeps the input's shape.
    const std::string input = write_second_core("verification_core", "");
    const RunResult whole = run_urus(std::format("{} -o whole.h5", shell_quote(input)), "whole");
    ASSERT_EQ(whole.status, status_ok) << whole.err;
    {
        const H5::H5File file((root_ / input).string(), H5F_ACC_RDWR);
        const std::int64_t two = 2;
        file.openGroup("reactor/geometry")
            .createDataSet("nodes_per_assembly", H5::PredType::NATIVE_INT64,
                           H5::DataSpace(H5S_SCALAR))
            .write(&two, H5::PredType::NATIVE_INT64);
    }
    const RunResult divided =
        run_urus(std::format("{} -o divided.h5", shell_quote(input)), "divided");
    ASSERT_EQ(divided.status, status_ok) << divided.err;

    const H5::H5File whole_file((root_ / "whole.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File divided_file((root_ / "divided.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = divided_file.openGroup("/");
    EXPECT_EQ(doubles(root.openGroup("fields"), "flux").size(),
              doubles(whole_file.openGroup("fields"), "flux").size());
    EXPECT_LE(std::abs(scalar_double(root.openGroup("thermal_hydraulics/energy_balance"),
                                     "relative_imbalance")),
              energy_balance_tolerance);
    // The division moves k by the mesh error: more than the convergence tolerance of 5e-6, less
    // than 1 %, far below what a lost or doubled part of the source would do.
    const double difference = std::abs(scalar_double(root.openGroup("eigenvalue"), "k_eff") -
                                       scalar_double(whole_file.openGroup("eigenvalue"), "k_eff"));
    EXPECT_GT(difference, 1e-5);
    EXPECT_LT(difference, 1e-2);
}

TEST_F(SecondCoreEndToEnd, ThermalHydraulicFailureExitsFive) {
    // Output contract §2, status 5: a coupled pass whose sub-solve fails (here the power of the
    // verification core is raised until a water state leaves the envelope) ends the run with no
    // output.
    const std::string input = write_second_core("verification_core", "--thermal-power-w 4e10");
    const RunResult run =
        run_urus(std::format("{} -o thermal_failure.h5", shell_quote(input)), "thermal_failure");
    EXPECT_EQ(run.status, status_thermal_hydraulic_failure) << run.err;
    expect_no_output(run, "thermal_failure.h5",
                     "urus: thermal-hydraulic failure: thermal hydraulics: ");
}

TEST_F(SecondCoreEndToEnd, InvalidCouplingOptionExitsTwo) {
    // Problem input contract §10 item 8: a coupling option is checked whatever `feedback` is.
    const std::string input = write_second_core("invalid_coupling_option", "");
    const RunResult run =
        run_urus(std::format("{} -o invalid_coupling_option.h5", shell_quote(input)),
                 "invalid_coupling_option");
    EXPECT_EQ(run.status, status_rejected) << run.err;
    expect_no_output(run, "invalid_coupling_option.h5",
                     "field_tolerance: value 0 is not finite and positive");
    EXPECT_TRUE(run.out.empty());
}

TEST_F(SecondCoreEndToEnd, MissingThermalHydraulicsExitsTwo) {
    // Problem input contract §10 item 9: the thermal-hydraulic group is required with feedback 1.
    const std::string input = write_second_core("missing_thermal_hydraulics", "");
    const RunResult run =
        run_urus(std::format("{} -o missing_thermal_hydraulics.h5", shell_quote(input)),
                 "missing_thermal_hydraulics");
    EXPECT_EQ(run.status, status_rejected) << run.err;
    expect_no_output(run, "missing_thermal_hydraulics.h5",
                     "thermal_hydraulics: group is required with feedback = 1");
}

TEST_F(SecondCoreEndToEnd, MissingCoreFlowExitsTwo) {
    // Problem input contract §10 item 11: the operating state with feedback 1 holds core_flow.
    const std::string input = write_second_core("missing_core_flow", "");
    const RunResult run = run_urus(std::format("{} -o missing_core_flow.h5", shell_quote(input)),
                                   "missing_core_flow");
    EXPECT_EQ(run.status, status_rejected) << run.err;
    expect_no_output(run, "missing_core_flow.h5", "core_flow: dataset is missing");
}

TEST_F(SecondCoreEndToEnd, VerificationCoreWithdrawnRodBankLeavesTheSolutionBitIdentical) {
    // TM §8.2: a bank whose tip lies above the core rods no node, so the run is that of the core
    // without banks, bit for bit; only the /rods/ group (output contract §5a) is added.
    const RunResult with_bank = solve("verification_core_rod_bank", "withdrawn", "");
    const RunResult without_banks =
        solve("verification_core_rod_bank", "no_banks", "--no-rod-banks");
    ASSERT_EQ(with_bank.status, status_ok) << with_bank.err;
    ASSERT_EQ(without_banks.status, status_ok) << without_banks.err;

    const H5::H5File withdrawn_file((root_ / "withdrawn.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File plain_file((root_ / "no_banks.h5").string(), H5F_ACC_RDONLY);
    const H5::Group withdrawn = withdrawn_file.openGroup("/");
    const H5::Group plain = plain_file.openGroup("/");
    EXPECT_TRUE(withdrawn.nameExists("rods"));
    EXPECT_FALSE(plain.nameExists("rods"));

    expect_same_solution(withdrawn, plain);
}

TEST_F(SecondCoreEndToEnd, VerificationCoreRodBankAtZeroStepsMatchesTheRoddedMapBitForBit) {
    // TM Eq. (8.1): CTR at step 0 has its tip at 20 cm, the bottom of heated layer 1, so its zone
    // covers heated layers 1 to 4 at (2, 2), where the rodded map has the A16-AIC composition with
    // w = 1; the mixing of one participant is the composition itself (TM §8.2).
    const RunResult banked =
        solve("verification_core_rod_bank", "ctr_zero", "--bank-position CTR=0");
    const RunResult mapped = solve("verification_core_rodded_map", "rodded_map", "");
    ASSERT_EQ(banked.status, status_ok) << banked.err;
    ASSERT_EQ(mapped.status, status_ok) << mapped.err;

    const H5::H5File banked_file((root_ / "ctr_zero.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File mapped_file((root_ / "rodded_map.h5").string(), H5F_ACC_RDONLY);
    const H5::Group banked_root = banked_file.openGroup("/");
    const H5::Group mapped_root = mapped_file.openGroup("/");
    EXPECT_TRUE(banked_root.nameExists("rods"));
    EXPECT_FALSE(mapped_root.nameExists("rods"));

    expect_same_solution(banked_root, mapped_root);
}

// The cusping correction (TM §8.3), on by itself when no bank gives weights: no note, the weights
// it used in the output, and its record; also in time, where a slow rod passes the border of a
// node.
TEST_F(SecondCoreEndToEnd, TheCuspingCorrectionWeighsTheTip) {
    const RunResult run = solve("verification_core_rod_bank", "tip",
                                "--cusping-correction --bank-position CTR=35 --transient-feedback "
                                "--transient 20 1 --bank-schedule CTR=0:35,20:45");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_FALSE(run.out.contains("cusping")) << run.out;
    const H5::H5File file((root_ / "tip.h5").string(), H5F_ACC_RDONLY);
    const H5::Group rods = file.openGroup("rods");
    EXPECT_EQ(scalar_int(rods, "partly_rodded_nodes"), 1);
    EXPECT_FALSE(rods.nameExists("cusping_note"));
    const std::vector<double> fraction = doubles(rods, "rodded_fraction");
    const std::vector<double> weight = doubles(rods, "flux_weight");
    std::size_t partly = 0;
    for (std::size_t n = 0; n < fraction.size(); ++n) {
        if (fraction[n] > 0.0 && fraction[n] < 1.0) {
            ++partly;
            for (const std::size_t group : {0U, 1U}) {
                const double own = weight[(group * fraction.size()) + n];
                EXPECT_GT(own, 0.0);
                EXPECT_LT(own, fraction[n]); // the absorber stands in less flux
            }
        }
    }
    EXPECT_EQ(partly, 1U);
    const H5::Group record = file.openGroup("run_record");
    EXPECT_EQ(scalar_int(record.openGroup("options"), "cusping_correction"), 1);
    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_GT(scalar_int(convergence, "cusping_updates"), 1);
    EXPECT_EQ(scalar_int(convergence, "cusping_refused_nodes"), 0);
    EXPECT_LE(scalar_double(convergence, "cusping_weight_change"), 1.0e-5);
    EXPECT_LT(scalar_double(convergence, "cusping_flux_miss"), 1.0e-4);
}

TEST_F(SecondCoreEndToEnd, EigenvalueFallsAsAbsorberIsInsertedAndCuspingNoteFollowsPartlyRodded) {
    // TM §8.2 without the cusping correction of TM §8.3: insertion lowers k monotonically, and
    // the cusping note (output contract §5a) appears exactly when a node is partly rodded. The
    // tip is at a node edge at steps 60, 80 and 100 (tips at 110, 140 and 170 cm), so no node is
    // partly rodded there.
    std::vector<double> k_values;
    for (int step = 100; step >= 60; step -= 5) {
        const std::string directory = std::format("aic_{}", step);
        const RunResult run =
            solve("second_core", directory,
                  std::format("--bank-position AIC={} --bank-position B4C=200", step));
        ASSERT_EQ(run.status, status_ok) << run.err;

        const H5::H5File file((root_ / (directory + ".h5")).string(), H5F_ACC_RDONLY);
        const H5::Group root = file.openGroup("/");
        k_values.push_back(scalar_double(root.openGroup("eigenvalue"), "k_eff"));

        const H5::Group rods = root.openGroup("rods");
        const bool partly_rodded = scalar_int(rods, "partly_rodded_nodes") > 0;
        const bool at_node_edge = step == 60 || step == 80 || step == 100;
        EXPECT_EQ(partly_rodded, !at_node_edge) << "step " << step;
        EXPECT_EQ(rods.nameExists("cusping_note"), partly_rodded) << "step " << step;
        EXPECT_EQ(run.out.contains("rod cusping uncorrected:"), partly_rodded)
            << "step " << step << ": " << run.out;
    }
    for (std::size_t i = 1; i < k_values.size(); ++i) {
        EXPECT_LE(k_values[i], k_values[i - 1]) << "step " << (100 - (5 * static_cast<int>(i)));
    }
}

TEST_F(SecondCoreEndToEnd, CriticalBoronSearchFindsTheBoronOfTheSecondCore) {
    // Plan §3 2.6 acceptance: the search of the second core at the production tolerances (ε_k
    // 5e-6, ε_B 0.05 ppm) ends converged inside the library boron range, at k_target = 1.
    constexpr double production_eigenvalue_tolerance = 5e-6;
    const RunResult run = solve("second_core", "critical_boron", "--critical-boron");
    ASSERT_EQ(run.status, status_ok) << run.err;

    const H5::H5File file((root_ / "critical_boron.h5").string(), H5F_ACC_RDONLY);
    const H5::Group critical = file.openGroup("/").openGroup("critical_boron");
    const double boron = scalar_double(critical, "boron");
    EXPECT_GE(boron, 0.0);
    EXPECT_LE(boron, 2500.0);
    EXPECT_EQ(scalar_int(critical, "boron_converged"), 1);
    EXPECT_EQ(scalar_int(critical, "stopped_at_range_end"), 0);
    const double deviation = scalar_double(critical, "eigenvalue_deviation");
    EXPECT_LE(deviation, production_eigenvalue_tolerance);
    EXPECT_GE(deviation, -production_eigenvalue_tolerance);
    EXPECT_TRUE(run.out.contains("critical boron:")) << run.out;
}

TEST_F(SecondCoreEndToEnd, CriticalBoronBelowTheLibraryRangeStopsAtTheRangeEnd) {
    // Output contract §6: a search that stops at the range end is not converged (exit 3); the
    // output is written and the reason names the boron of the stop, the range end at 0 ppm.
    constexpr int status_not_converged = 3;
    const RunResult run =
        solve("verification_core", "beyond", "--critical-boron --target-eigenvalue 1.5");
    ASSERT_EQ(run.status, status_not_converged) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "beyond.h5"));

    const H5::H5File file((root_ / "beyond.h5").string(), H5F_ACC_RDONLY);
    const H5::Group critical = file.openGroup("/").openGroup("critical_boron");
    EXPECT_EQ(scalar_double(critical, "boron"), 0.0);
    EXPECT_EQ(scalar_int(critical, "boron_converged"), 0);
    EXPECT_EQ(scalar_int(critical, "stopped_at_range_end"), 1);
    // TM §18.2 and output contract §6: the stopping pass counts as a coupled pass, and its nodal
    // update is not recorded (the kept state is the previous pass's). The hybrid kernel is a nodal
    // kernel, so every recorded pass carries a nodal update.
    const H5::Group run_record = file.openGroup("/").openGroup("run_record");
    EXPECT_EQ(scalar_int(run_record.openGroup("coupled_convergence"), "coupled_passes"),
              scalar_int(run_record.openGroup("convergence"), "nodal_updates") + 1);
    EXPECT_TRUE((run.out + run.err)
                    .contains("not converged: critical boron outside the library boron range, "
                              "stopped at 0 ppm"))
        << run.out << run.err;
}

TEST_F(SecondCoreEndToEnd, CriticalBoronSearchAtVerificationTolerances) {
    // Milestone 2 plan §5, verification tolerances (ε_k 1e-12, ε_B 1e-8 ppm): the search of the
    // verification second core ends converged; a second start finds the same boron within
    // 1e-6 ppm; and the fixed-boron run at the found boron has |k − 1| ≤ 1e-10.
    constexpr double verification_eigenvalue_tolerance = 1e-12;
    constexpr double start_independence_ppm = 1e-6;
    constexpr double consistency_tolerance = 1e-10;
    const auto found_boron = [&](const std::string& directory, const std::string& options) {
        const RunResult run = solve("second_core_verification", directory, options);
        EXPECT_EQ(run.status, status_ok) << run.err;
        const H5::H5File file((root_ / (directory + ".h5")).string(), H5F_ACC_RDONLY);
        const H5::Group critical = file.openGroup("/").openGroup("critical_boron");
        const double boron = scalar_double(critical, "boron");
        EXPECT_GE(boron, 0.0);
        EXPECT_LE(boron, 2500.0);
        EXPECT_EQ(scalar_int(critical, "boron_converged"), 1);
        EXPECT_EQ(scalar_int(critical, "stopped_at_range_end"), 0);
        EXPECT_LE(std::abs(scalar_double(critical, "eigenvalue_deviation")),
                  verification_eigenvalue_tolerance);
        return boron;
    };
    const double boron = found_boron("critical_boron_verification", "--critical-boron");
    const double other_start =
        found_boron("critical_boron_other_start", "--critical-boron --boron 500");
    EXPECT_LE(std::abs(boron - other_start), start_independence_ppm);

    const RunResult fixed =
        solve("second_core_verification", "fixed_boron", std::format("--boron {}", boron));
    ASSERT_EQ(fixed.status, status_ok) << fixed.err;
    const H5::H5File file((root_ / "fixed_boron.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    EXPECT_FALSE(root.exists("critical_boron"));
    EXPECT_LE(std::abs(scalar_double(root.openGroup("eigenvalue"), "k_eff") - 1.0),
              consistency_tolerance);
}

TEST_F(SecondCoreEndToEnd, EquilibriumXenonAgreesWithTheInputDensitiesItProduces) {
    // Milestone 2 plan §5 'Equilibrium xenon, consistency' (TM §10.5): the equilibrium run of the
    // second core at the verification tolerances, with feedback and the search, converges with
    // poison updates that skip no node. Its xenon and samarium
    // densities, given back as input densities with the same boron start, reproduce its k_eff to
    // 1e-10, its fluxes to 1e-8 relative per node, and its found boron to 1e-6 ppm.
    constexpr double consistency_tolerance = 1e-10;
    constexpr double flux_relative_tolerance = 1e-8;
    constexpr double start_independence_ppm = 1e-6;
    const RunResult equilibrium = solve("second_core_verification", "equilibrium",
                                        "--critical-boron --xenon-samarium equilibrium");
    ASSERT_EQ(equilibrium.status, status_ok) << equilibrium.err;

    double boron = 0.0;
    double k_eff = 0.0;
    std::vector<double> flux;
    {
        const H5::H5File file((root_ / "equilibrium.h5").string(), H5F_ACC_RDONLY);
        const H5::Group root = file.openGroup("/");
        const H5::Group convergence = root.openGroup("run_record").openGroup("convergence");
        EXPECT_EQ(scalar_int(convergence, "converged"), 1);
        EXPECT_GT(scalar_int(convergence, "poison_updates"), 0);
        EXPECT_EQ(scalar_int(convergence, "poison_skipped_nodes"), 0);
        boron = scalar_double(root.openGroup("critical_boron"), "boron");
        k_eff = scalar_double(root.openGroup("eigenvalue"), "k_eff");
        flux = doubles(root.openGroup("fields"), "flux");
    }

    // The densities of that run (NaN at the excluded positions taken as 0) become the input
    // densities of a problem with the same boron start and the search on. The writer has no
    // density option, so a script sets the operating state and the poison option of the case.
    const std::string source = write_case("second_core_verification", "boron_input",
                                          std::format("--critical-boron --boron {}", boron));
    const fs::path script = root_ / "input_densities.py";
    {
        std::ofstream out(script);
        out << R"PY(import dataclasses
import sys
from pathlib import Path

import h5py
import numpy as np

from tools.inputs import problem_input as pi

source, equilibrium, target = (Path(argument) for argument in sys.argv[1:4])
problem = pi.read_problem_input(source)
assert problem.settings is not None
with h5py.File(equilibrium, "r") as result:
    xenon = np.nan_to_num(result["fields/xenon_density"][()], nan=0.0)
    samarium = np.nan_to_num(result["fields/samarium_density"][()], nan=0.0)
state = dataclasses.replace(
    problem.operating_state.operating_state,
    xenon_density_cm3=xenon,
    samarium_density_cm3=samarium,
)
updated = dataclasses.replace(
    problem,
    operating_state=pi.OperatingStateDocument(state),
    settings=dataclasses.replace(problem.settings, xenon_samarium=pi.PoisonOption.INPUT),
)
target.parent.mkdir(parents=True, exist_ok=True)
pi.write_problem_input(updated, target)
)PY";
    }
    const std::string python = std::format(
        "PYTHONPATH={} {} {} {} {} {}", shell_quote(NTS_SOURCE_DIR),
        shell_quote(NTS_PYTHON_EXECUTABLE), shell_quote(script.string()),
        shell_quote((root_ / source).string()), shell_quote((root_ / "equilibrium.h5").string()),
        shell_quote((root_ / "input_densities" / problem_file).string()));
    const RunResult written = run_shell(python, "input_densities");
    ASSERT_EQ(written.status, status_ok) << written.err;

    const RunResult input = run_urus(
        std::format("{} -o input.h5 --threads {}",
                    shell_quote("input_densities/" + std::string(problem_file)), NTS_TEST_THREADS),
        "input");
    ASSERT_EQ(input.status, status_ok) << input.err;

    const H5::H5File file((root_ / "input.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group critical = root.openGroup("critical_boron");
    EXPECT_EQ(scalar_int(critical, "boron_converged"), 1);
    EXPECT_LE(std::abs(scalar_double(critical, "boron") - boron), start_independence_ppm);
    EXPECT_NEAR(scalar_double(root.openGroup("eigenvalue"), "k_eff"), k_eff, consistency_tolerance);
    const std::vector<double> input_flux = doubles(root.openGroup("fields"), "flux");
    ASSERT_EQ(input_flux.size(), flux.size());
    for (std::size_t node = 0; node < flux.size(); ++node) {
        if (std::isnan(flux[node])) {
            EXPECT_TRUE(std::isnan(input_flux[node])) << "node " << node;
        } else {
            EXPECT_LE(std::abs(input_flux[node] - flux[node]),
                      flux_relative_tolerance * std::abs(flux[node]))
                << "node " << node;
        }
    }
}

// Milestone 5 plan §3 5.1: plants the engine was not written for (tools/inputs/example_plants.py).
TEST_F(SecondCoreEndToEnd, PlantsPutTogetherFromPartsRun) {
    const RunResult written =
        run_shell(std::format("cd {} && {} -m tools.inputs.example_plants {} --library {}",
                              shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE),
                              shell_quote(root_.string()), shell_quote(NTS_SECOND_CORE_LIBRARY)),
                  "examples");
    ASSERT_EQ(written.status, status_ok) << written.err;
    for (const std::string name : {"heated_loop", "two_circuits"}) {
        const RunResult run =
            run_urus(std::format("{0}.h5 -o {0}.out --threads {1}", name, NTS_TEST_THREADS), name);
        ASSERT_EQ(run.status, status_ok) << name << run.err;
        const H5::H5File output((root_ / (name + ".out")).string(), H5F_ACC_RDONLY);
        const H5::Group plant = output.openGroup("plant");
        const double given = name == "heated_loop" ? 3.0e6 : 5.0e6;
        const double pumps = doubles(plant, "pump_power").front();
        const double removed = doubles(plant.openGroup("heat_connections/cooler"), "heat").front();
        EXPECT_NEAR(removed / (given + pumps), 1.0, 1.0e-9) << name;
        const H5::Group history = output.openGroup("transient/history");
        for (const std::string defect : {"mass_defect", "energy_defect"}) {
            for (const double value : doubles(history, defect)) {
                EXPECT_LT(std::abs(value), 1.0e-9) << name << " " << defect;
            }
        }
    }
    {
        const H5::H5File input((root_ / "heated_loop.h5").string(), H5F_ACC_RDWR);
        input.openGroup("settings").createGroup("theta");
    }
    const RunResult refused = run_urus("heated_loop.h5 -o refused.out", "refused");
    EXPECT_EQ(refused.status, 2);
    EXPECT_TRUE(refused.err.contains("theta")) << refused.err;
}

// Milestone 4 plan §3 4.2: the loop is solved around the converged core (output contract §5d), and
// every result of the core is that of the run without it, bit for bit.
TEST_F(SecondCoreEndToEnd, APlantIsSolvedAndLeavesTheCoreAsItIs) {
    const std::string options = "--kernel finite_difference";
    const RunResult without = solve("verification_core", "without", options);
    const RunResult with = solve("verification_core", "with", options + " --plant");
    ASSERT_EQ(without.status, status_ok) << without.err;
    ASSERT_EQ(with.status, status_ok) << with.err;
    EXPECT_FALSE(without.out.contains("plant"));
    EXPECT_TRUE(with.out.contains("plant: 16 components and 17 connections\n")) << with.out;
    EXPECT_TRUE(with.out.contains("primary loop: heat load = ")) << with.out;

    const H5::H5File a((root_ / "without.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File b((root_ / "with.h5").string(), H5F_ACC_RDONLY);
    EXPECT_EQ(doubles(a.openGroup("eigenvalue"), "k_eff"),
              doubles(b.openGroup("eigenvalue"), "k_eff"));
    for (const char* field : {"flux", "power", "moderator_density", "doppler_temperature"}) {
        const std::vector<double> x = doubles(a.openGroup("fields"), field);
        const std::vector<double> y = doubles(b.openGroup("fields"), field);
        ASSERT_EQ(x.size(), y.size()) << field;
        for (std::size_t n = 0; n < x.size(); ++n) {
            EXPECT_TRUE(x[n] == y[n] || (std::isnan(x[n]) && std::isnan(y[n]))) << field << n;
        }
    }
    EXPECT_FALSE(a.openGroup("run_record/provenance").nameExists("plant_file"));
    EXPECT_TRUE(b.openGroup("run_record/provenance").nameExists("plant_file"));

    EXPECT_FALSE(a.nameExists("primary_loop"));
    const H5::Group loop = b.openGroup("primary_loop");
    const H5::Group components = loop.openGroup("components");
    const double heat =
        scalar_double(b.openGroup("thermal_hydraulics/energy_balance"), "coolant_heat");
    EXPECT_NEAR(scalar_double(loop, "heat_load"), heat + scalar_double(loop, "pump_power"),
                1e-7 * heat);
    // The water that the loop gives back is what the operating state lets into the core.
    const double inlet = scalar_double(b.openGroup("thermal_hydraulics"), "inlet_enthalpy");
    EXPECT_NEAR(doubles(components.openGroup("bottom"), "enthalpy").front(), inlet, 1e-7 * inlet);
    EXPECT_EQ(doubles(components.openGroup("boiler_a"), "temperature").size(), 10U);
    EXPECT_EQ(doubles(components.openGroup("hot_b"), "boron").front(),
              doubles(b.openGroup("fields"), "boron")[0]);
    EXPECT_NEAR(scalar_double(components.openGroup("pump_a"), "speed"),
                155.0 * scalar_double(loop, "relative_pump_speed"), 1e-9);
    EXPECT_FALSE(components.nameExists("pressure"));
    const std::vector<double> flow = doubles(loop.openGroup("connections"), "flow");
    ASSERT_EQ(flow.size(), 17U);
    const H5::Group convergence = b.openGroup("run_record/loop_convergence");
    for (const char* residual : {"mass_residual", "energy_residual", "momentum_residual"}) {
        EXPECT_LE(scalar_double(convergence, residual), scalar_double(convergence, "tolerance"));
    }

    const RunResult held =
        solve("verification_core", "held",
              options + " --plant --transient 7200 3600 --transient-feedback --xenon-samarium "
                        "equilibrium --power-schedule 0:1,3600:0.5");
    EXPECT_EQ(held.status, status_rejected);
    expect_no_output(held, "held.h5", "/plant: a transient whose boron holds the power");
}

// The steam generators take less: the water comes back hotter and the power follows down.
TEST_F(SecondCoreEndToEnd, TheReactorFollowsTheHeatLoadOfItsPlant) {
    const std::string options = "--kernel finite_difference --plant --transient-feedback "
                                "--transient 30 1 --heat-load-schedule 0:1,5:0.9 "
                                "--pressure-schedule 0:0,30:-1e4";
    const RunResult result = solve("verification_core", "follow", options);
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "follow.h5").string(), H5F_ACC_RDONLY);
    const H5::Group history = file.openGroup("transient/history");
    const auto of = [&history](const char* name) { return doubles(history, name); };
    const std::vector<double> load = of("heat_load");
    ASSERT_EQ(load.size(), 31U);
    EXPECT_EQ(load.front(), scalar_double(file.openGroup("primary_loop"), "heat_load"));
    EXPECT_NEAR(load.back() / load.front(), 0.9, 1e-9);
    EXPECT_NEAR(of("system_pressure").back() - of("system_pressure").front(), -1.0e4, 1e-6);
    // The pump holds its speed, so the flow follows the density of the water.
    const std::vector<double> speed = doubles(history.openGroup("pumps/pump_a"), "relative_speed");
    EXPECT_NEAR(speed.back(), speed.front(), 1e-12);
    EXPECT_LT(of("core_flow").back(), of("core_flow").front());
    EXPECT_GT(of("secondary_temperature").back(), of("secondary_temperature").front());
    EXPECT_GT(of("core_inlet_enthalpy").back(), of("core_inlet_enthalpy").front());
    EXPECT_LT(of("power").back(), of("power").front());
    EXPECT_GT(of("surge_flow").at(5), 0.0);
    for (const char* defect : {"loop_energy_defect", "loop_mass_defect", "energy_defect"}) {
        for (const double value : of(defect)) {
            EXPECT_LE(std::abs(value), 1e-9) << defect;
        }
    }
    for (const double residual : of("loop_residual")) {
        EXPECT_LE(residual, 1e-10);
    }
}

// More steam is drawn and no rod moves: the steam generators cool the loop, and the power follows.
// The steam dump is then opened by hand.
TEST_F(SecondCoreEndToEnd, TheReactorFollowsTheSteamDemand) {
    const std::string plant =
        "--kernel finite_difference --plant --plant-metal --transient-feedback ";
    const std::string more = "--steam-demand-schedule 5:0.3 --steam-demand-hold 2 "
                             "--steam-valve dump=40:0,45:0.5";
    const RunResult result =
        solve("verification_core", "steam", plant + "--plant-secondary --transient 60 1 " + more);
    ASSERT_EQ(result.status, status_ok) << result.err;
    EXPECT_TRUE(result.out.contains("secondary side: steam demand = ")) << result.out;
    const RunResult load = solve("verification_core", "load", plant + "--transient 1 1");
    ASSERT_EQ(load.status, status_ok) << load.err;
    const H5::H5File file((root_ / "steam.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File load_file((root_ / "load.h5").string(), H5F_ACC_RDONLY);
    const H5::Group steady = file.openGroup("primary_loop");
    const H5::Group steady_load = load_file.openGroup("primary_loop");
    // The steady state is that of the heat load (milestone 5 plan §5).
    for (const char* name : {"heat_load", "secondary_temperature", "pump_power"}) {
        const double value = scalar_double(steady_load, name);
        EXPECT_NEAR(scalar_double(steady, name), value, 1e-9 * value) << name;
    }
    const H5::Group history = file.openGroup("transient/history");
    const H5::Group steam = history.openGroup("steam");
    const auto of = [&history](const char* name) { return doubles(history, name); };
    const std::vector<double> demand = doubles(steam, "demand_fraction");
    ASSERT_EQ(demand.size(), 61U);
    EXPECT_EQ(demand.front(), scalar_double(steady.openGroup("steam"), "demand_fraction"));
    EXPECT_EQ(demand.at(2), demand.front());
    EXPECT_NEAR(demand.at(3), demand.front() + ((0.3 - demand.front()) / 3.0), 1e-12);
    EXPECT_EQ(demand.at(5), 0.3);
    EXPECT_EQ(demand.back(), 0.3);
    const std::vector<double> pressure = doubles(steam, "line_pressure");
    EXPECT_NEAR(pressure.at(2), pressure.front(), 1e-9 * pressure.front());
    EXPECT_LT(pressure.at(40), pressure.front() - 1e5);
    EXPECT_LT(of("core_inlet_enthalpy").at(40), of("core_inlet_enthalpy").front() - 1e3);
    EXPECT_GT(of("heat_load").at(40), 1.5 * of("heat_load").front());
    const std::vector<double> dump = doubles(steam.openGroup("valves/dump"), "flow");
    EXPECT_EQ(dump.at(40), 0.0);
    EXPECT_GT(dump.back(), 10.0);
    // Both steam generators feed the line.
    double given = 0.0;
    for (const char* name : {"boiler_a", "boiler_b"}) {
        const H5::Group own = steam.openGroup(std::string("steam_generators/") + name);
        given += doubles(own, "steam_flow").back();
        EXPECT_EQ(doubles(own, "pressure").back(), pressure.back());
    }
    EXPECT_NEAR(given, doubles(steam, "demand").back() + dump.back(), 1e-9 * given);
    for (const char* defect : {"mass_defect", "energy_defect"}) {
        for (const double value : doubles(steam, defect)) {
            EXPECT_LE(std::abs(value), 1e-9) << defect;
        }
    }
    for (const double value : of("loop_energy_defect")) {
        EXPECT_LE(std::abs(value), 1e-9);
    }
}

// A pressurizer full of water: the letdown by hand lets the pressure go up, then holds it, and then
// the water in the vessel once its steam is there. At last the charging is sprayed into it.
TEST_F(SecondCoreEndToEnd, AFullPressurizerLivesByItsLetdown) {
    const RunResult result = solve(
        "verification_core", "full",
        "--kernel finite_difference --plant --plant-pressurizer --plant-charging --plant-full-at "
        "610 --transient-feedback --transient 400 2 --heaters-schedule 0:1 --letdown-schedule "
        "10:1.4 --letdown-pressure-schedule 20:15.4e6 --letdown-water-schedule 300:11.85 "
        "--auxiliary-spray-schedule 380:1 --charged-boron-schedule 0:900");
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "full.h5").string(), H5F_ACC_RDONLY);
    const H5::Group history = file.openGroup("transient/history");
    const auto of = [&history](const char* name) { return doubles(history, name); };
    const std::vector<double> pressure = of("system_pressure");
    const std::vector<double> letdown = of("charging/letdown_flow");
    const std::vector<double> flow = of("charging/flow");
    const std::vector<double> seal = of("charging/seal_flow");
    const std::vector<double> spray = of("charging/auxiliary_spray_flow");
    const std::vector<double> steam = of("pressurizer/steam_mass");
    EXPECT_EQ(steam.front(), 0.0);
    EXPECT_EQ(letdown.at(5), flow.at(5) + seal.at(5)); // up to 10 s as much as comes in
    EXPECT_EQ(letdown.at(6), 1.4);
    EXPECT_GT(pressure.at(10), pressure.at(5));
    EXPECT_NEAR(pressure.at(100), 15.4e6, 1e-9 * 15.4e6);
    const std::vector<double> water = of("pressurizer/water_volume");
    EXPECT_NEAR(water.at(185), 11.85, 1e-9 * 11.85);
    EXPECT_EQ(spray.at(189), 0.0);
    EXPECT_NEAR(spray.back(), flow.back(), 1e-12);
    for (const double value : letdown) {
        EXPECT_GE(value, 0.0);
        EXPECT_LE(value, 5.0);
    }
    for (const char* defect : {"loop_energy_defect", "loop_mass_defect", "boron/defect"}) {
        for (const double value : of(defect)) {
            EXPECT_LE(std::abs(value), 1e-9) << defect;
        }
    }
}

// A pump trips: the output names both pumps and shows the coastdown.
TEST_F(SecondCoreEndToEnd, APumpTripsAndTheOtherRunsOn) {
    const RunResult result =
        solve("verification_core", "trip",
              "--kernel finite_difference --plant --transient-feedback --transient 5 0.5 "
              "--pump-trip pump_a=1 --pump-speed pump_b=0:1,5:0.9");
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "trip.h5").string(), H5F_ACC_RDONLY);
    const H5::Group pumps = file.openGroup("transient/history/pumps");
    const std::vector<double> tripped = doubles(pumps.openGroup("pump_a"), "relative_speed");
    const std::vector<double> slowed = doubles(pumps.openGroup("pump_b"), "relative_speed");
    ASSERT_EQ(tripped.size(), 11U);
    EXPECT_NEAR(tripped[2], tripped[0], 1e-12); // up to the trip at 1 s
    EXPECT_LT(tripped[3], tripped[2]);
    EXPECT_NEAR(slowed.back(), 0.9 * slowed.front(), 1e-12);
    EXPECT_EQ(doubles(pumps.openGroup("pump_b"), "flow").size(), 11U);
}

// Residual heat removal holds the plant while every coolant pump stands (TM §17.12): the state
// found stays in time, and the balances hold when the train stops or a coolant pump starts.
TEST_F(SecondCoreEndToEnd, ATrainHoldsThePlantWithoutCoolantPumps) {
    const std::string options =
        "--kernel finite_difference --plant --plant-train --pump-at-rest pump_a --pump-at-rest "
        "pump_b --thermal-power-w 5e6 --transient-feedback --transient ";
    const auto expect_balances = [](const H5::Group& history) {
        for (const char* defect : {"loop_energy_defect", "loop_mass_defect"}) {
            for (const double value : doubles(history, defect)) {
                EXPECT_LE(std::abs(value), 1e-9) << defect;
            }
        }
    };
    {
        const RunResult result = solve("verification_core", "held", options + "1000 1");
        ASSERT_EQ(result.status, status_ok) << result.err;
        const H5::H5File file((root_ / "held.h5").string(), H5F_ACC_RDONLY);
        const H5::Group loop = file.openGroup("primary_loop");
        EXPECT_EQ(scalar_double(loop, "relative_pump_speed"), 0.0);
        EXPECT_GT(scalar_double(loop.openGroup("components/train_valve"), "opening"), 0.0);
        EXPECT_LT(scalar_double(loop.openGroup("components/train_valve"), "opening"), 1.0);
        const H5::Group history = file.openGroup("transient/history");
        // What core and pump give leaves through the exchanger.
        const double heat =
            doubles(loop.openGroup("heat_connections/train_heat_exchanger"), "heat").front();
        EXPECT_NEAR(heat, 5.0e6 + scalar_double(loop, "pump_power"), 1e-7 * heat);
        const std::vector<double> flow = doubles(history, "core_flow");
        ASSERT_EQ(flow.size(), 1001U);
        for (const double value : flow) {
            EXPECT_NEAR(value, flow.front(), 1e-7 * flow.front());
        }
        for (const double value : doubles(history.openGroup("components/core"), "temperature")) {
            EXPECT_NEAR(value, doubles(loop.openGroup("components/core"), "temperature").front(),
                        1e-7 * 10.0); // of the rise through the core
        }
        expect_balances(history);
    }
    {
        const RunResult result =
            solve("verification_core", "stopped", options + "100 1 --pump-trip train_pump=20");
        ASSERT_EQ(result.status, status_ok) << result.err;
        const H5::H5File file((root_ / "stopped.h5").string(), H5F_ACC_RDONLY);
        const H5::Group history = file.openGroup("transient/history");
        const std::vector<double> flow = doubles(history.openGroup("pumps/train_pump"), "flow");
        EXPECT_LT(flow.back(), 0.1 * flow.front());
        EXPECT_GT(flow.back(), 0.0); // the loops still turn by themselves
        EXPECT_GT(doubles(history, "core_flow").back(), 0.0);
        expect_balances(history);
    }
    {
        const RunResult result = solve("verification_core", "started",
                                       options + "100 1 --pump-speed pump_a=0:0,20:0,60:1");
        ASSERT_EQ(result.status, status_ok) << result.err;
        const H5::H5File file((root_ / "started.h5").string(), H5F_ACC_RDONLY);
        const H5::Group history = file.openGroup("transient/history");
        // Of its rated speed, since no coolant pump ran.
        EXPECT_NEAR(doubles(history.openGroup("pumps/pump_a"), "relative_speed").back(), 1.0,
                    1e-12);
        EXPECT_GT(doubles(history, "core_flow").back(),
                  10.0 * doubles(history, "core_flow").front());
        expect_balances(history);
    }
    const RunResult imposed =
        solve("verification_core", "imposed", options + "5 1 --flow-schedule 0:1,5:1");
    expect_no_output(imposed, "imposed.h5", "needs a coolant pump that runs at the start");
}

// The progress file (output contract §2a): one line per level with the values of the output, which
// is the same with and without it.
TEST_F(SecondCoreEndToEnd, TheProgressFileFollowsTheTransient) {
    const std::string input = write_case(
        "verification_core_rod_bank", "watched",
        "--kernel finite_difference --plant --plant-pressurizer --plant-charging "
        "--charged-boron-schedule 0:0 --transient-feedback --transient 3 0.5 --pump-trip pump_a=1");
    const RunResult plain = run_urus(
        std::format("{} -o plain.h5 --threads {}", shell_quote(input), NTS_TEST_THREADS), "plain");
    ASSERT_EQ(plain.status, status_ok) << plain.err;
    const RunResult watched =
        run_urus(std::format("{} -o watched.h5 --progress watched.tsv --threads {}",
                             shell_quote(input), NTS_TEST_THREADS),
                 "watched");
    ASSERT_EQ(watched.status, status_ok) << watched.err;
    EXPECT_EQ(watched.out, plain.out);
    const H5::H5File file((root_ / "watched.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File reference((root_ / "plain.h5").string(), H5F_ACC_RDONLY);
    const H5::Group history = file.openGroup("transient/history");
    EXPECT_EQ(doubles(history, "power"),
              doubles(reference.openGroup("transient/history"), "power"));

    std::ifstream progress(root_ / "watched.tsv");
    std::string line;
    ASSERT_TRUE(std::getline(progress, line));
    std::vector<std::string> names;
    std::istringstream head(line);
    for (std::string name; std::getline(head, name, '\t');) {
        names.push_back(name);
    }
    std::vector<std::vector<double>> columns(names.size());
    while (std::getline(progress, line)) {
        std::istringstream row(line);
        for (std::vector<double>& column : columns) {
            double value = 0.0;
            ASSERT_TRUE(row >> value) << line;
            column.push_back(value);
        }
    }
    for (const std::string name :
         {"time", "power", "thermal_power", "heat_load", "core_flow", "core_inlet_enthalpy",
          "system_pressure", "pressurizer/water_volume", "charging/letdown_flow",
          "boron/core_inlet", "pumps/pump_a/flow", "pumps/pump_b/flow"}) {
        const auto found = std::ranges::find(names, name);
        ASSERT_NE(found, names.end()) << name;
        const std::vector<double>& column =
            columns[static_cast<std::size_t>(std::distance(names.begin(), found))];
        const std::vector<double> expected = doubles(history, name);
        ASSERT_EQ(column.size(), expected.size()) << name;
        for (std::size_t n = 0; n < column.size(); ++n) {
            EXPECT_NEAR(column[n], expected[n], 1e-8 * std::abs(expected[n])) << name;
        }
    }
    EXPECT_NE(std::ranges::find(names, "rod_bank_position/CTR"), names.end());

    const RunResult nowhere =
        run_urus(std::format("{} -o nowhere.h5 --progress none/p.tsv", shell_quote(input)), "no");
    expect_no_output(nowhere, "nowhere.h5", "cannot write the progress file");

    // A steady run replaces an earlier file by an empty one; a device without room fails later, and
    // the run goes on.
    const std::string steady = write_case("verification_core", "steady", "");
    const RunResult empty = run_urus(
        std::format("{} -o steady.h5 --progress watched.tsv", shell_quote(steady)), "steady");
    ASSERT_EQ(empty.status, status_ok) << empty.err;
    EXPECT_EQ(fs::file_size(root_ / "watched.tsv"), 0U);
    const RunResult full = run_urus(std::format("{} -o full.h5 --progress /dev/full --threads {}",
                                                shell_quote(input), NTS_TEST_THREADS),
                                    "full");
    EXPECT_EQ(full.status, status_ok);
    EXPECT_TRUE(full.err.contains("the progress file is incomplete"));
    EXPECT_EQ(full.out, plain.out);
}

// Loops with sectors and walls of metal: what each channel gets, whose water it is, and the heat
// in the metal, all in the output.
TEST_F(SecondCoreEndToEnd, SectorsAndMetalAreInTheOutput) {
    const RunResult result =
        solve("verification_core", "sectors",
              "--kernel finite_difference --plant --plant-sectors --plant-metal "
              "--pump-at-rest pump_a --transient-feedback --transient 5 0.5 "
              "--heat-load-schedule 0:1,5:0.9");
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "sectors.h5").string(), H5F_ACC_RDONLY);
    const H5::Group thermal = file.openGroup("thermal_hydraulics");
    const std::vector<double> inlet = doubles(thermal, "channel_inlet_enthalpy");
    const std::vector<double> flow = doubles(thermal, "channel_inlet_flow");
    ASSERT_EQ(inlet.size(), flow.size());
    const H5::Group sectors = file.openGroup("primary_loop/sectors");
    ASSERT_EQ(sectors.getNumObjs(), 2U);
    for (hsize_t p = 0; p < 2; ++p) {
        const std::vector<double> share =
            doubles(sectors.openGroup(sectors.getObjnameByIdx(p)), "share");
        ASSERT_EQ(share.size(), 2 * inlet.size());
        for (std::size_t c = 0; c < inlet.size(); ++c) {
            EXPECT_GE(share[2 * c], 0.0);
            EXPECT_LE(share[2 * c] + share[(2 * c) + 1], 1.0 + 1e-12);
        }
    }
    const H5::Group history = file.openGroup("transient/history");
    const std::vector<double> mean = doubles(history, "core_inlet_enthalpy");
    const std::vector<double> lowest = doubles(history, "lowest_inlet_enthalpy");
    const std::vector<double> highest = doubles(history, "highest_inlet_enthalpy");
    const std::vector<double> metal = doubles(history, "metal_energy");
    ASSERT_EQ(metal.size(), 11U);
    for (std::size_t n = 0; n < metal.size(); ++n) {
        EXPECT_LE(lowest[n], mean[n] * (1.0 + 1e-12));
        EXPECT_GE(highest[n], mean[n] * (1.0 - 1e-12));
    }
    EXPECT_NEAR(*std::ranges::min_element(inlet), lowest.front(), 1e-9 * lowest.front());
    EXPECT_EQ(metal.front(), 0.0);
    EXPECT_GT(metal.back(), 0.0); // less heat leaves: the water warms, and the metal with it
}

// The pressure of a plant with a pressurizer is a result: it rises as the load falls, and the
// output holds the vessel, its devices and its relief tank.
TEST_F(SecondCoreEndToEnd, APressurizerHoldsThePressureOfItsPlant) {
    const std::string options = "--kernel finite_difference --plant --plant-pressurizer "
                                "--transient-feedback --transient 10 0.5 ";
    const RunResult result = solve("verification_core", "vessel",
                                   options + "--heat-load-schedule 0:1,5:0.9 "
                                             "--relief-valves-schedule 0:0,8:0,8:0.5");
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "vessel.h5").string(), H5F_ACC_RDONLY);
    const H5::Group steady = file.openGroup("primary_loop/components/pressure");
    EXPECT_NEAR(scalar_double(steady, "heat_loss"), 0.5 * 100.0e3, 1.0);
    EXPECT_EQ(scalar_double(steady, "pressure"), 15.5e6);
    const H5::Group history = file.openGroup("transient/history");
    const H5::Group vessel = history.openGroup("pressurizer");
    const std::vector<double> pressure = doubles(history, "system_pressure");
    ASSERT_EQ(pressure.size(), 21U);
    EXPECT_GT(pressure[16], pressure[0] + 1.0e4);
    EXPECT_LT(pressure[20], pressure[16]); // the valves are open
    EXPECT_EQ(doubles(vessel, "water_mass")[0], scalar_double(steady, "water_mass"));
    EXPECT_GT(doubles(vessel, "water_volume")[16], 7.0);
    EXPECT_NEAR(doubles(vessel, "relief_valve_flow")[20], 6.5, 1e-9);
    EXPECT_EQ(doubles(vessel, "safety_valve_flow")[20], 0.0);
    const std::vector<double> tank = doubles(vessel.openGroup("relief_tank"), "temperature");
    EXPECT_EQ(tank[16], tank[0]);
    EXPECT_GT(tank[20], tank[16]);
    for (const char* defect : {"loop_energy_defect", "loop_mass_defect", "energy_defect"}) {
        for (const double value : doubles(history, defect)) {
            EXPECT_LE(std::abs(value), 1e-9) << defect;
        }
    }
    const RunResult both =
        solve("verification_core", "both", options + "--pressure-schedule 0:0,5:1e4");
    expect_no_output(both, "both.h5", "schedules/pressure: rejected with a pressurizer");
    const RunResult none =
        solve("verification_core", "none",
              "--plant --transient-feedback --transient 5 1 --spray-schedule 0:0,5:1");
    expect_no_output(none, "none.h5", "needs a plant with a pressurizer");
}

// One pump stands still at the start and is then started: its loop runs backwards, then forwards.
// Clean water charged into one loop: the core sees it after the way through cold leg, downcomer and
// lower plenum, on that loop's side first, and its reactivity is counted as the boron's.
TEST_F(SecondCoreEndToEnd, CleanWaterReachesTheCore) {
    const std::string options = "--kernel finite_difference --adjoint --plant --plant-sectors "
                                "--plant-pressurizer --transient-feedback --transient 40 0.5 ";
    const RunResult result = solve("verification_core", "clean",
                                   options + "--plant-charging --charged-boron-schedule 0:0 "
                                             "--charging-schedule 0:1.2,10:12");
    ASSERT_EQ(result.status, status_ok) << result.err;
    const H5::H5File file((root_ / "clean.h5").string(), H5F_ACC_RDONLY);
    const H5::Group steady = file.openGroup("primary_loop/charging");
    EXPECT_EQ(scalar_double(steady, "flow"), 1.2);
    EXPECT_NEAR(scalar_double(steady, "seal_flow"), 0.4, 1e-12);
    EXPECT_GT(scalar_double(steady, "heat_loss"), 0.0);
    const H5::Group history = file.openGroup("transient/history");
    EXPECT_EQ(doubles(history, "charging/flow").back(), 12.0);
    const H5::Group boron = history.openGroup("boron");
    const std::vector<double> inlet = doubles(boron, "core_inlet");
    ASSERT_EQ(inlet.size(), 81U);
    EXPECT_LT(inlet[0] - inlet[2], 0.01); // after 1 s nothing yet
    EXPECT_GT(inlet[0] - inlet[80], 1.0);
    EXPECT_LT(doubles(boron, "lowest_inlet").back(), inlet.back());
    EXPECT_GT(doubles(boron, "highest_inlet").back(), inlet.back());
    for (const double value : doubles(boron, "defect")) {
        EXPECT_LE(std::abs(value), 1e-10);
    }
    EXPECT_GT(doubles(history, "reactivity/boron").back(), 1.0e-5);
    EXPECT_LE(std::abs(doubles(history, "reactivity/remainder").back()), 1.0e-5);
    EXPECT_TRUE(file.openGroup("transient/fields").nameExists("boron"));

    const RunResult none =
        solve("verification_core", "none", options + "--charged-boron-schedule 0:0");
    expect_no_output(none, "none.h5", "needs a plant with charging");
    const RunResult both = solve("verification_core", "both",
                                 options + "--plant-charging --charged-boron-schedule 0:0 "
                                           "--boron-schedule 0:0,1:5");
    expect_no_output(both, "both.h5", "rejected with schedules/boron");
}

// The pressure is let down until the loop boils: counted, named and said, with every balance held.
TEST_F(SecondCoreEndToEnd, ALoopThatBoilsSaysSo) {
    const std::string options = "--kernel finite_difference --plant --plant-sectors --plant-metal "
                                "--transient-feedback --transient 30 0.5 --pressure-schedule ";
    const RunResult dry = solve("verification_core", "dry", options + "0:0,30:-1e6");
    ASSERT_EQ(dry.status, status_ok) << dry.err;
    EXPECT_FALSE(dry.out.contains("steam in the primary loop"));
    const H5::H5File quiet((root_ / "dry.h5").string(), H5F_ACC_RDONLY);
    EXPECT_FALSE(quiet.openGroup("run_record/methods").nameExists("loop_steam"));
    EXPECT_EQ(doubles(quiet.openGroup("transient/history"), "loop_steam_quality").back(), 0.0);

    const RunResult result = solve("verification_core", "wet", options + "0:0,30:-9e6");
    ASSERT_EQ(result.status, status_ok) << result.err << result.out;
    const H5::H5File file((root_ / "wet.h5").string(), H5F_ACC_RDONLY);
    const H5::DataSet said = file.openDataSet("run_record/methods/loop_steam");
    std::string note;
    said.read(note, said.getStrType());
    EXPECT_TRUE(note.contains("steam in the primary loop at")) << note;
    EXPECT_TRUE(result.out.contains(note));
    const H5::Group history = file.openGroup("transient/history");
    const std::vector<double> quality = doubles(history, "loop_steam_quality");
    EXPECT_EQ(quality[0], 0.0);
    EXPECT_GT(quality.back(), 0.0);
    EXPECT_EQ(integers(history, "loop_steam_cells")[0], 0);
    EXPECT_GT(integers(history, "loop_steam_cells").back(), 1);
    for (const char* defect : {"loop_energy_defect", "loop_mass_defect", "energy_defect"}) {
        for (const double value : doubles(history, defect)) {
            EXPECT_LE(std::abs(value), 1e-9) << defect;
        }
    }
}

TEST_F(SecondCoreEndToEnd, APumpAtRestIsStarted) {
    const std::string options = "--kernel finite_difference --plant --pump-at-rest pump_a "
                                "--transient-feedback --transient 20 1 --pump-speed pump_a=";
    const RunResult result = solve("verification_core", "start", options + "0:0,1:0,11:1");
    ASSERT_EQ(result.status, status_ok) << result.err;
    EXPECT_TRUE(result.out.contains("pump at rest: pump_a\n")) << result.out;
    const H5::H5File file((root_ / "start.h5").string(), H5F_ACC_RDONLY);
    const H5::Group loop = file.openGroup("primary_loop");
    EXPECT_EQ(scalar_double(loop.openGroup("components/pump_a"), "speed"), 0.0);
    EXPECT_NEAR(scalar_double(loop.openGroup("components/pump_b"), "speed"),
                155.0 * scalar_double(loop, "relative_pump_speed"), 1e-9);
    const H5::Group pumps = file.openGroup("transient/history/pumps");
    const std::vector<double> flow = doubles(pumps.openGroup("pump_a"), "flow");
    EXPECT_LT(flow.front(), 0.0);
    EXPECT_GT(flow.back(), 0.0);
    EXPECT_NEAR(doubles(pumps.openGroup("pump_a"), "relative_speed").back(),
                doubles(pumps.openGroup("pump_b"), "relative_speed").back(), 1e-12);

    const RunResult moving = solve("verification_core", "moving", options + "0:1,1:1");
    expect_no_output(moving, "moving.h5",
                     "/schedules/pumps/pump_a/speed: the first value 1 is not 0");
    const RunResult tripped =
        solve("verification_core", "tripped",
              "--plant --pump-at-rest pump_a --transient-feedback --transient 5 1 "
              "--pump-trip pump_a=1");
    expect_no_output(tripped, "tripped.h5", "a pump at rest has nothing to trip");
    const RunResult twice =
        solve("verification_core", "twice", "--plant --pump-at-rest pump_a --pump-at-rest pump_a");
    expect_no_output(twice, "twice.h5", "pump_a is named twice");
}

// The generic four-loop plant, with four loops and with one merged loop, around a core of BEAVRS's
// heated length: the second core with its layers stretched from 3 m to 3.6576 m. One outer
// iteration is enough, since the input is what is judged.
TEST_F(SecondCoreEndToEnd, TheGenericFourLoopPlantIsAccepted) {
    const std::string source = write_case("second_core", "source", "--kernel finite_difference");
    const fs::path script = root_ / "zion.py";
    {
        std::ofstream out(script);
        out << R"PY(import dataclasses
import sys
from pathlib import Path

from tools.inputs import problem_input as pi
from tools.inputs import zion_plant

source, target, merged = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3] == "merged"
problem = pi.read_problem_input(source)
assert problem.settings is not None
geometry = problem.reactor.reactor
stretched = dataclasses.replace(
    geometry, width_z_cm=tuple(1.2192 * width for width in geometry.width_z_cm)
)
reactor = dataclasses.replace(problem.reactor, reactor=stretched)
options = dataclasses.replace(problem.settings.solver_options, outer_iteration_limit=1)
target.parent.mkdir(parents=True, exist_ok=True)
pi.write_problem_input(
    dataclasses.replace(
        problem,
        reactor=reactor,
        settings=dataclasses.replace(problem.settings, solver_options=options),
        plant=pi.PlantDocument(
            zion_plant.plant(pi.heated_length_m(reactor), merged=merged)
        ),
    ),
    target,
)
)PY";
    }
    const std::vector<std::pair<std::string, std::string>> plants{
        {"four", "plant: 39 components and 46 connections; the loop is not solved"},
        {"merged", "plant: 15 components and 16 connections; the loop is not solved"}};
    for (const auto& [name, message] : plants) {
        const std::string python =
            std::format("PYTHONPATH={} {} {} {} {} {}", shell_quote(NTS_SOURCE_DIR),
                        shell_quote(NTS_PYTHON_EXECUTABLE), shell_quote(script.string()),
                        shell_quote((root_ / source).string()),
                        shell_quote((root_ / name / problem_file).string()), name);
        const RunResult written = run_shell(python, "write_" + name);
        ASSERT_EQ(written.status, status_ok) << written.err;
        const RunResult run =
            run_urus(std::format("{} -o {}.h5 --threads {}",
                                 shell_quote(name + "/" + std::string(problem_file)), name,
                                 NTS_TEST_THREADS),
                     name);
        EXPECT_EQ(run.status, 3) << run.err; // one outer iteration: not converged
        EXPECT_TRUE(run.err.empty()) << run.err;
        EXPECT_TRUE(run.out.contains(message)) << run.out;
    }
}

// A loop without a steady state ends the run as every failed sub-solve does, with its name and
// without an output (output contract §2): here a ring of pipes that hangs on the loop at one place.
TEST_F(SecondCoreEndToEnd, ALoopWithoutASteadyStateStopsTheRun) {
    const std::string source =
        write_case("verification_core", "source", "--kernel finite_difference --plant");
    const fs::path script = root_ / "ring.py";
    {
        std::ofstream out(script);
        out << R"PY(import dataclasses
import sys
from pathlib import Path

from tools.inputs import plant as loop
from tools.inputs import problem_input as pi

problem = pi.read_problem_input(Path(sys.argv[1]))
assert problem.plant is not None
plant = problem.plant.plant
pipe = loop.Pipe(
    length_m=2.0,
    flow_area_m2=0.1,
    loss_coefficient=1.0,
    inlet_elevation_m=4.5,
    outlet_elevation_m=4.5,
    cells=1,
)
tank = loop.Plenum(volume_m3=1.0, bottom_elevation_m=4.0, top_elevation_m=5.0)
ring = {"neck": pipe, "near": tank, "far": tank, "over": pipe, "under": pipe}
ways = loop.chain("=top", "neck", "=near")
ways += loop.chain("=near", "over", "=far") + loop.chain("=far", "under", "=near")
changed = loop.Plant(
    components={**plant.components, **ring}, connections=(*plant.connections, *ways)
)
target = Path(sys.argv[2])
target.parent.mkdir(parents=True, exist_ok=True)
pi.write_problem_input(
    dataclasses.replace(problem, plant=pi.PlantDocument(changed)), target
)
)PY";
    }
    const std::string python =
        std::format("PYTHONPATH={} {} {} {} {}", shell_quote(NTS_SOURCE_DIR),
                    shell_quote(NTS_PYTHON_EXECUTABLE), shell_quote(script.string()),
                    shell_quote((root_ / source).string()),
                    shell_quote((root_ / "ring" / problem_file).string()));
    const RunResult written = run_shell(python, "write_ring");
    ASSERT_EQ(written.status, status_ok) << written.err;
    const RunResult run =
        run_urus(std::format("{} -o ring.h5 --threads {}",
                             shell_quote("ring/" + std::string(problem_file)), NTS_TEST_THREADS),
                 "ring");
    EXPECT_EQ(run.status, 5) << run.err;
    expect_no_output(run, "ring.h5",
                     "thermal-hydraulic failure: primary loop: the part of the "
                     "loop behind component neck");
}

// Milestone 3 plan §3 3.1: a transient from input file to output file, on a core that is not
// BEAVRS. It starts from the critical boron search; the bank AIC goes in for 1 s, and the boron
// falls by 20 ppm at 1.5 s.
TEST_F(SecondCoreEndToEnd, TransientFollowsItsSchedulesFromTheCriticalState) {
    const RunResult run =
        solve("second_core", "transient",
              "--critical-boron --bank-position AIC=100 --transient 2 0.1 --adjoint "
              "--bank-schedule AIC=0:100,1:90 --boron-schedule 0:0,1.5:0,1.5:-20");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_NE(run.out.find("transient converged = true, steps = 20"), std::string::npos) << run.out;

    const H5::H5File file((root_ / "transient.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group transient = root.openGroup("transient");
    const H5::Group history = transient.openGroup("history");
    const std::vector<double> power = doubles(history, "power");
    const std::vector<double> bank = doubles(history, "rod_bank_position"); // [level][AIC, B4C]
    const std::vector<double> boron = doubles(history, "boron_change");
    ASSERT_EQ(power.size(), 21U);
    ASSERT_EQ(bank.size(), 42U);
    EXPECT_NEAR(power[0], thermal_power_w, 1e-9 * thermal_power_w);
    EXPECT_EQ(doubles(history, "time").back(), 2.0);
    EXPECT_NEAR(bank[std::size_t{2} * 5], 95.0, 1e-9);
    EXPECT_EQ(bank[std::size_t{2} * 20], 90.0);
    EXPECT_EQ(bank[(std::size_t{2} * 20) + 1], 200.0);
    EXPECT_EQ(boron[15], 0.0);
    EXPECT_EQ(boron[16], -20.0);
    for (std::size_t n = 1; n <= 15; ++n) { // the rods go in, then delayed neutrons decay
        EXPECT_LT(power[n], power[n - 1]) << n;
    }
    EXPECT_GT(power[16], 1.2 * power[15]); // the prompt rise

    // The edits (3.3): the bank and the boron move the reactivity their own way, and what the parts
    // leave is their cross term.
    const H5::Group reactivity = history.openGroup("reactivity");
    const std::vector<double> total_reactivity = doubles(reactivity, "total");
    const std::vector<double> remainder = doubles(reactivity, "remainder");
    ASSERT_EQ(total_reactivity.size(), 21U);
    EXPECT_LT(std::abs(total_reactivity.front()), 1e-6);
    EXPECT_LT(doubles(reactivity, "rods").back(), -1e-4);
    EXPECT_EQ(doubles(reactivity, "boron")[15], 0.0);
    EXPECT_GT(doubles(reactivity, "boron").back(), 1e-3);
    EXPECT_LT(std::abs(remainder[15]), 1e-10); // the bank alone
    EXPECT_LT(std::abs(remainder.back()), 0.05 * doubles(reactivity, "boron").back());
    const H5::Group point_kinetics = history.openGroup("point_kinetics");
    EXPECT_EQ(doubles(point_kinetics, "effective_delayed_fraction").size(), 21U * 8U);
    EXPECT_EQ(doubles(point_kinetics, "amplitude").front(), 1.0);

    const H5::Group fields = transient.openGroup("fields");
    EXPECT_EQ(doubles(fields, "time"), std::vector<double>{2.0});
    double total = 0.0;
    for (const double node : doubles(fields, "power")) {
        total += std::isnan(node) ? 0.0 : node; // NaN at excluded positions
    }
    EXPECT_NEAR(total, power.back(), 1e-12 * total);

    const H5::Group convergence = root.openGroup("run_record").openGroup("transient_convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    EXPECT_EQ(scalar_int(convergence, "steps"), 20);
    // The hybrid kernel: the bank and the boron move the cross sections by the threshold of 1e-3
    // in some steps, and nothing moves after them.
    const std::vector<std::int64_t> updates = integers(history, "nodal_updates");
    EXPECT_EQ(updates.front(), 0);
    EXPECT_EQ(updates.back(), 0);
    EXPECT_GE(updates[16], 1); // the jump
    EXPECT_LE(scalar_double(convergence, "largest_nodal_power_change"), 1e-5);
    EXPECT_EQ(scalar_int(convergence, "nodal_updates"),
              std::accumulate(updates.begin(), updates.end(), std::int64_t{0}));
    EXPECT_GT(scalar_double(convergence, "largest_coupling_correction_ratio"), 0.0);
    EXPECT_LE(scalar_double(convergence, "largest_residual"), 1e-6);
}

// Milestone 3 plan §3 3.6: the bank moves at power with feedback, on a library without decay heat.
TEST_F(SecondCoreEndToEnd, CoupledTransientFollowsARodWithdrawalAtPower) {
    const RunResult run =
        solve("second_core", "transient_coupled",
              "--critical-boron --bank-position AIC=100 --transient 4 0.1 --transient-feedback "
              "--adjoint --bank-schedule AIC=0:100,1:110");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_NE(run.out.find("transient converged = true, steps = 40"), std::string::npos) << run.out;
    EXPECT_NE(run.out.find("decay heat off"), std::string::npos) << run.out;
    const H5::H5File file((root_ / "transient_coupled.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group history = root.openGroup("transient").openGroup("history");
    const std::vector<double> power = doubles(history, "power");
    EXPECT_NEAR(power[0], thermal_power_w, 1e-9 * thermal_power_w);
    EXPECT_GT(power[10], 1.01 * power[0]); // the bank going out
    EXPECT_GT(doubles(history, "doppler_temperature").back(),
              doubles(history, "doppler_temperature").front());
    EXPECT_GT(doubles(history, "fuel_energy").back(), 0.0);
    EXPECT_NEAR(doubles(history, "thermal_power").back(), power.back(), 1e-12 * power.back());
    for (const double defect : doubles(history, "energy_defect")) {
        EXPECT_LE(std::abs(defect), 1e-6); // the rods' tolerance is the default 1e-3 K
    }
    const H5::Group reactivity = history.openGroup("reactivity");
    EXPECT_GT(doubles(reactivity, "rods").back(), 1e-4);
    EXPECT_LT(doubles(reactivity, "doppler").back(), 0.0);
    EXPECT_LT(std::abs(doubles(reactivity, "remainder").back()),
              0.05 * doubles(reactivity, "rods").back());
    const H5::Group convergence = root.openGroup("run_record").openGroup("transient_convergence");
    EXPECT_EQ(scalar_int(convergence, "decay_heat"), 0);
    EXPECT_EQ(scalar_int(convergence, "rejected_steps"), 0);
    EXPECT_FALSE(convergence.nameExists("failure"));
    // The updates of every pass count, and their part of the reactivity is written.
    EXPECT_GT(scalar_int(convergence, "nodal_updates"), 0);
    EXPECT_GT(std::abs(doubles(reactivity, "coupling_corrections").back()), 1e-5);
    for (const std::int64_t passes : integers(history, "coupled_passes")) {
        EXPECT_LE(passes, 10);
    }
}

// The power held by boron over ten hours at half power.
TEST_F(SecondCoreEndToEnd, PowerHeldByBoronFollowsItsSchedule) {
    const RunResult run =
        solve("second_core", "power_held",
              "--critical-boron --xenon-samarium equilibrium --transient 36000 3600 "
              "--transient-feedback --power-schedule 0:1,0:0.5");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_NE(run.out.find("transient converged = true, steps = 10"), std::string::npos) << run.out;
    const H5::H5File file((root_ / "power_held.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group history = root.openGroup("transient").openGroup("history");
    const std::vector<double> power = doubles(history, "power");
    EXPECT_NEAR(power.front(), thermal_power_w, 1e-9 * thermal_power_w);
    EXPECT_NEAR(power.back(), 0.5 * thermal_power_w, 1e-9 * thermal_power_w);
    EXPECT_EQ(doubles(history, "boron_change").front(), 0.0);
    EXPECT_NE(doubles(history, "boron_change").back(), 0.0);
    EXPECT_GT(doubles(history, "xenon_density")[3], doubles(history, "xenon_density").front());
    EXPECT_LT(std::abs(doubles(history, "axial_offset").front()), 1.0);
    EXPECT_FALSE(history.nameExists("reactivity"));
    const H5::Group record = root.openGroup("run_record");
    const H5::Group convergence = record.openGroup("transient_convergence");
    EXPECT_EQ(scalar_int(convergence, "decay_heat"), 0);
    EXPECT_GT(scalar_double(convergence, "largest_coupling_correction_ratio"), 0.0);
    H5std_string control;
    const H5::DataSet dataset =
        record.openGroup("options").openGroup("transient").openDataSet("power_control");
    dataset.read(control, dataset.getStrType());
    EXPECT_EQ(control, "boron");

    const RunResult watched =
        run_urus(std::format("power_held/{} -o again.h5 --threads {} --progress held.tsv",
                             problem_file, NTS_TEST_THREADS),
                 "watched");
    ASSERT_EQ(watched.status, status_ok) << watched.err;
    std::ifstream progress(root_ / "held.tsv");
    EXPECT_EQ(std::count(std::istreambuf_iterator<char>(progress), {}, '\n'), 12); // with the names
}

TEST_F(SecondCoreEndToEnd, TransientWithFiniteDifferencesMakesNoNodalUpdates) {
    const RunResult run = solve("second_core", "transient_fd",
                                "--kernel finite_difference --transient 1 0.1 "
                                "--boron-schedule 0:0,0.5:-20");
    ASSERT_EQ(run.status, status_ok) << run.err;
    const H5::H5File file((root_ / "transient_fd.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group history = root.openGroup("transient").openGroup("history");
    EXPECT_EQ(integers(history, "nodal_updates"), std::vector<std::int64_t>(11, 0));
    const std::vector<double> power = doubles(history, "power");
    EXPECT_GT(power.back(), 1.05 * power.front());
    const H5::Group convergence = root.openGroup("run_record").openGroup("transient_convergence");
    EXPECT_EQ(scalar_int(convergence, "nodal_updates"), 0);
    EXPECT_EQ(scalar_double(convergence, "largest_coupling_correction_ratio"), 0.0);
}

} // namespace
} // namespace nts::test
