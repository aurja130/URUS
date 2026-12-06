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
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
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

    // Writes the case `case_name` of tools/inputs/second_core.py into root_/<case_name>, against
    // the second-core library, with the writer's `options`. Returns the problem input's path
    // relative to root_.
    std::string write_second_core(const std::string& case_name, const std::string& options) {
        const std::string command =
            std::format("cd {} && {} -m tools.inputs.second_core {} {} --library {} {}",
                        shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE), case_name,
                        shell_quote((root_ / case_name).string()),
                        shell_quote(NTS_SECOND_CORE_LIBRARY), options);
        const RunResult written = run_shell(command, "write_" + case_name);
        EXPECT_EQ(written.status, status_ok) << written.err;
        return case_name + "/" + std::string(problem_file);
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
    // Problem input contract §10 item 10: the operating state with feedback 1 holds core_flow.
    const std::string input = write_second_core("missing_core_flow", "");
    const RunResult run = run_urus(std::format("{} -o missing_core_flow.h5", shell_quote(input)),
                                   "missing_core_flow");
    EXPECT_EQ(run.status, status_rejected) << run.err;
    expect_no_output(run, "missing_core_flow.h5", "core_flow: dataset is missing");
}

} // namespace
} // namespace nts::test
