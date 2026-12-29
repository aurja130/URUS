// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// End-to-end test of the BEAVRS full core with the adjoint flux (milestone 1 plan §3 1.7). The
// problem input is written by tools/inputs/beavrs.py against the present nodal library, run
// through the `urus` executable with each nodal kernel, and the output is read back. Exit status
// and output members follow docs/contracts/output.md (sections 2, 4-6).

#include <gtest/gtest.h>

#include <H5Cpp.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <vector>

namespace nts::test {
namespace {

namespace fs = std::filesystem;

constexpr int status_ok = 0;
constexpr std::size_t nx = 15;
constexpr std::size_t ny = 15;
constexpr std::size_t nz = 17;
constexpr std::size_t nodes = nx * ny * nz; // 3825 mesh nodes per group
constexpr std::size_t fuel_nodes_per_plane = 193;
constexpr std::size_t excluded_columns = 32;                  // (x, y) columns outside the core
constexpr std::size_t fuel_nodes = fuel_nodes_per_plane * nz; // 3281
constexpr std::size_t excluded_nodes = excluded_columns * nz; // 544
constexpr std::string_view adjoint_method =
    "Wielandt-shifted inverse iteration with the safeguarded shift on the transposed final CMFD "
    "system (TM Eqs. (4.12), (9.1), PARCS §9.4)";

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

// Variable-length UTF-8, the string type of the output contract.
H5::StrType utf8_string_type() {
    const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    type.setCset(H5T_CSET_UTF8);
    return type;
}

std::string string_attribute(const H5::H5Object& object, const std::string& name) {
    const H5::Attribute attribute = object.openAttribute(name);
    const H5::StrType type = utf8_string_type();
    char* text = nullptr;
    attribute.read(type, static_cast<void*>(&text));
    std::string value = text == nullptr ? std::string{} : std::string(text);
    H5free_memory(text);
    return value;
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

std::string scalar_string(const H5::Group& group, const std::string& name) {
    const H5::DataSet dataset = group.openDataSet(name);
    std::vector<char*> raw(element_count(dataset), nullptr);
    const H5::StrType type = utf8_string_type();
    dataset.read(static_cast<void*>(raw.data()), type);
    std::string value = raw.at(0) == nullptr ? std::string{} : std::string(raw.at(0));
    H5free_memory(raw.at(0));
    return value;
}

struct RunResult {
    int status = -1;
    std::string out;
    std::string err;
};

class BeavrsEndToEnd : public testing::Test {
protected:
    void SetUp() override {
        const std::string test_name = testing::UnitTest::GetInstance()->current_test_info()->name();
        root_ = fs::temp_directory_path() / std::format("nts_beavrs_{}_{}", getpid(), test_name);
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
        static_cast<void>(fs::create_directories(root_, ignored));
    }

    void TearDown() override {
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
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
        // NOLINTNEXTLINE(misc-include-cleaner): WIFEXITED and WEXITSTATUS are POSIX <stdlib.h>.
        result.status = WIFEXITED(wait_status) ? WEXITSTATUS(wait_status) : -1;
        result.out = read_text(out);
        result.err = read_text(err);
        return result;
    }

    // Writes the BEAVRS problem with `kernel` and, when `state` is not empty, the coupled
    // operating state of that name; runs urus on it, checks the solution and returns its k_eff
    // (NaN when a fatal check failed before it was read).
    double run_beavrs(const std::string& kernel, const std::string& state = "") {
        const std::string tag = state.empty() ? kernel : kernel + "_" + state;
        const std::string problem_dir = "problem_" + tag;
        const std::string state_option = state.empty() ? "" : " --state " + state;
        const std::string write_command =
            std::format("cd {} && {} -m tools.inputs.beavrs --library {} --kernel {} "
                        "--output-dir {}{}",
                        shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE),
                        shell_quote(NTS_PRESENT_LIBRARY), kernel,
                        shell_quote((root_ / problem_dir).string()), state_option);
        const RunResult written = run_shell(write_command, "write_" + tag);
        EXPECT_EQ(written.status, status_ok) << written.err;
        if (written.status != status_ok) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        const std::string input = (root_ / problem_dir / "problem.h5").string();
        const std::string output_name = tag + ".h5";
        const std::string run_command =
            std::format("cd {} && {} {} -o {} --threads {}", shell_quote(root_.string()),
                        shell_quote(NTS_URUS_EXECUTABLE), shell_quote(input),
                        shell_quote(output_name), NTS_TEST_THREADS);
        const RunResult run = run_shell(run_command, "run_" + tag);
        EXPECT_EQ(run.status, status_ok) << run.err;
        if (run.status != status_ok) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        EXPECT_NE(run.out.find("k_eff = "), std::string::npos);
        EXPECT_NE(run.out.find("adjoint k_eff = "), std::string::npos);
        EXPECT_NE(run.out.find("eigenvalue difference = "), std::string::npos);
        EXPECT_NE(run.out.find("adjoint converged = true"), std::string::npos) << run.out;

        const fs::path output = root_ / output_name;
        EXPECT_TRUE(fs::exists(output));
        if (!fs::exists(output)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const H5::H5File file(output.string(), H5F_ACC_RDONLY);
        const H5::Group root = file.openGroup("/");
        expect_adjoint_solution(root, kernel);
        if (!state.empty()) {
            expect_coupled_solution(root, state);
        }
        return scalar_double(root.openGroup("eigenvalue"), "k_eff");
    }

    // Checks the adjoint members of docs/contracts/output.md §4-§6 on the BEAVRS core.
    static void expect_adjoint_solution(const H5::Group& root, const std::string& kernel) {
        EXPECT_EQ(int_attribute(root, "format_version"), 3);
        const H5::Group eigenvalue = root.openGroup("eigenvalue");
        const double k_eff = scalar_double(eigenvalue, "k_eff");
        const double adjoint_k_eff = scalar_double(eigenvalue, "adjoint_k_eff");
        const double difference = scalar_double(eigenvalue, "adjoint_eigenvalue_difference");
        EXPECT_TRUE(std::isfinite(k_eff));
        EXPECT_TRUE(std::isfinite(adjoint_k_eff));
        EXPECT_GT(adjoint_k_eff, 0.0);
        EXPECT_NEAR(difference, adjoint_k_eff - k_eff, 1e-12);
        EXPECT_EQ(string_attribute(eigenvalue.openDataSet("adjoint_k_eff"), "units"), "1");
        EXPECT_EQ(
            string_attribute(eigenvalue.openDataSet("adjoint_eigenvalue_difference"), "units"),
            "1");

        const H5::Group fields = root.openGroup("fields");
        const std::vector<double> flux = doubles(fields, "flux");
        const std::vector<double> adjoint = doubles(fields, "adjoint_flux");
        ASSERT_EQ(flux.size(), 2 * nodes);
        ASSERT_EQ(adjoint.size(), 2 * nodes);
        EXPECT_EQ(string_attribute(fields.openDataSet("adjoint_flux"), "units"), "1");

        // The excluded columns are NaN in both fluxes, at the same positions; every other
        // position is finite and positive.
        std::size_t nan_count = 0;
        std::size_t positive_count = 0;
        for (std::size_t index = 0; index < adjoint.size(); ++index) {
            EXPECT_EQ(std::isnan(flux[index]), std::isnan(adjoint[index])) << index;
            if (std::isnan(adjoint[index])) {
                ++nan_count;
                continue;
            }
            EXPECT_TRUE(std::isfinite(flux[index])) << index;
            EXPECT_GT(flux[index], 0.0) << index;
            EXPECT_TRUE(std::isfinite(adjoint[index])) << index;
            EXPECT_GT(adjoint[index], 0.0) << index;
            ++positive_count;
        }
        EXPECT_EQ(nan_count, 2 * excluded_nodes);
        EXPECT_EQ(positive_count, 2 * fuel_nodes);

        const H5::Group record = root.openGroup("run_record");
        EXPECT_EQ(int_attribute(record, "valid"), 1);
        EXPECT_EQ(int_attribute(record, "exit_status"), status_ok);
        EXPECT_EQ(string_attribute(record, "reason"), "converged");
        const H5::Group convergence = record.openGroup("convergence");
        const H5::Group adjoint_convergence = record.openGroup("adjoint_convergence");
        EXPECT_EQ(scalar_int(convergence, "converged"), 1);
        EXPECT_EQ(scalar_int(adjoint_convergence, "converged"), 1);
        EXPECT_GT(scalar_int(adjoint_convergence, "outer_iterations"), 0);
        EXPECT_GT(scalar_int(adjoint_convergence, "inner_iterations"), 0);
        EXPECT_TRUE(std::isfinite(scalar_double(adjoint_convergence, "eigenvalue_change")));
        EXPECT_TRUE(std::isfinite(scalar_double(adjoint_convergence, "residual")));

        const std::vector<std::int64_t> counts =
            integers(record.openGroup("table_clamps"), "counts");
        ASSERT_EQ(counts.size(), 8U);
        for (const std::int64_t count : counts) {
            EXPECT_EQ(count, 0);
        }

        // The run used the kernel asked for and the production tolerances, the defaults of
        // problem input contract §8 (milestone 1 plan §3 1.7).
        const H5::Group options = record.openGroup("options");
        EXPECT_EQ(scalar_string(options, "kernel"), kernel);
        EXPECT_EQ(scalar_int(options, "adjoint"), 1);
        EXPECT_EQ(scalar_double(options, "eigenvalue_tolerance"), 5e-6);
        EXPECT_EQ(scalar_double(options, "fission_source_l2_tolerance"), 5e-5);
        EXPECT_EQ(scalar_double(options, "fission_source_linf_tolerance"), 5e-4);
        EXPECT_EQ(scalar_string(options, "wielandt_shift_rule"), "safeguarded");

        const H5::Group methods = record.openGroup("methods");
        EXPECT_EQ(scalar_string(methods, "kernel"), kernel);
        EXPECT_EQ(scalar_string(methods, "adjoint_iteration"), std::string(adjoint_method));
        EXPECT_EQ(scalar_int(convergence, "non_positive_flux_entries"), 0);
        EXPECT_EQ(scalar_int(adjoint_convergence, "non_positive_flux_entries"), 0);
        if (kernel == "finite_difference") {
            // The finite-difference brackets are proven and each contains its k_eff.
            EXPECT_EQ(scalar_int(convergence, "eigenvalue_bracket_proven"), 1);
            EXPECT_LE(scalar_double(convergence, "eigenvalue_lower_bound"), k_eff);
            EXPECT_GE(scalar_double(convergence, "eigenvalue_upper_bound"), k_eff);
            EXPECT_EQ(scalar_int(adjoint_convergence, "eigenvalue_bracket_proven"), 1);
            EXPECT_LE(scalar_double(adjoint_convergence, "eigenvalue_lower_bound"), adjoint_k_eff);
            EXPECT_GE(scalar_double(adjoint_convergence, "eigenvalue_upper_bound"), adjoint_k_eff);
        }

        std::cout << std::format(
            "[beavrs {}] k_eff = {:.10f}, adjoint k_eff = {:.10f}, difference = {:.3e}\n"
            "[beavrs {}] forward: outer = {}, inner = {}, nodal updates = {}, eigenvalue change = "
            "{:.3e}, L2 = {:.3e}, Linf = {:.3e}, residual = {:.3e}, coupling correction change = "
            "{:.3e}, skipped face updates = {}, dominance loss faces = {}\n"
            "[beavrs {}] adjoint: outer = {}, inner = {}, eigenvalue change = {:.3e}, L2 = {:.3e}, "
            "Linf = {:.3e}, residual = {:.3e}\n",
            kernel, k_eff, adjoint_k_eff, difference, kernel,
            scalar_int(convergence, "outer_iterations"),
            scalar_int(convergence, "inner_iterations"), scalar_int(convergence, "nodal_updates"),
            scalar_double(convergence, "eigenvalue_change"),
            scalar_double(convergence, "fission_source_l2_change"),
            scalar_double(convergence, "fission_source_linf_change"),
            scalar_double(convergence, "residual"),
            scalar_double(convergence, "coupling_correction_change"),
            scalar_int(convergence, "skipped_face_updates"),
            scalar_int(convergence, "dominance_loss_faces"), kernel,
            scalar_int(adjoint_convergence, "outer_iterations"),
            scalar_int(adjoint_convergence, "inner_iterations"),
            scalar_double(adjoint_convergence, "eigenvalue_change"),
            scalar_double(adjoint_convergence, "fission_source_l2_change"),
            scalar_double(adjoint_convergence, "fission_source_linf_change"),
            scalar_double(adjoint_convergence, "residual"));
        std::cout << std::format(
            "[beavrs {}] forward bracket = [{:.10f}, {:.10f}], proven = {}, non-positive = {}; "
            "adjoint bracket = [{:.10f}, {:.10f}], proven = {}, non-positive = {}\n",
            kernel, scalar_double(convergence, "eigenvalue_lower_bound"),
            scalar_double(convergence, "eigenvalue_upper_bound"),
            scalar_int(convergence, "eigenvalue_bracket_proven"),
            scalar_int(convergence, "non_positive_flux_entries"),
            scalar_double(adjoint_convergence, "eigenvalue_lower_bound"),
            scalar_double(adjoint_convergence, "eigenvalue_upper_bound"),
            scalar_int(adjoint_convergence, "eigenvalue_bracket_proven"),
            scalar_int(adjoint_convergence, "non_positive_flux_entries"));
        ::testing::Test::RecordProperty("adjoint_k_eff_" + kernel,
                                        std::format("{:.10f}", adjoint_k_eff));
        ::testing::Test::RecordProperty("eigenvalue_difference_" + kernel,
                                        std::format("{:.3e}", difference));
    }

    // Checks the coupled members of docs/contracts/output.md §5-§6 at the operating state `state`:
    // the coupled solve converged within the default field tolerance 5e-4 (problem input contract
    // §8), and the coolant balance closes to 1e-12 of the node power (plan §5, energy balance).
    static void expect_coupled_solution(const H5::Group& root, const std::string& state) {
        const H5::Group coupled = root.openGroup("run_record").openGroup("coupled_convergence");
        EXPECT_GT(scalar_int(coupled, "coupled_passes"), 0);
        EXPECT_EQ(scalar_int(coupled, "fields_converged"), 1);
        EXPECT_LE(scalar_double(coupled, "moderator_density_change"), 5e-4);
        EXPECT_LE(scalar_double(coupled, "doppler_temperature_change"), 5e-4);

        const H5::Group thermal = root.openGroup("thermal_hydraulics");
        EXPECT_EQ(element_count(thermal.openDataSet("channel_inlet_flow")), fuel_nodes_per_plane);
        EXPECT_GT(scalar_double(thermal, "bypass_flow"), 0.0);
        const double imbalance =
            scalar_double(thermal.openGroup("energy_balance"), "relative_imbalance");
        EXPECT_LE(std::abs(imbalance), 1e-12);

        const std::vector<std::int64_t> clamps =
            integers(root.openGroup("run_record").openGroup("table_clamps"), "counts");
        std::cout << std::format(
            "[beavrs {}] coupled passes = {}, moderator density change = {:.3e}, doppler "
            "temperature change = {:.3e}, relative imbalance = {:.3e}\n"
            "[beavrs {}] table clamps = {}, UO2 clamped rings = {}, Zircaloy clamped rings = {}, "
            "friction out of range = {}, Dittus-Boelter out of range = {}, Thom out of range = "
            "{}, two-phase cells = {}, nucleate boiling cells = {}\n",
            state, scalar_int(coupled, "coupled_passes"),
            scalar_double(coupled, "moderator_density_change"),
            scalar_double(coupled, "doppler_temperature_change"), imbalance, state,
            std::accumulate(clamps.begin(), clamps.end(), std::int64_t{0}),
            scalar_int(coupled, "uo2_clamped_rings"), scalar_int(coupled, "zircaloy_clamped_rings"),
            scalar_int(coupled, "friction_out_of_range"),
            scalar_int(coupled, "dittus_boelter_out_of_range"),
            scalar_int(coupled, "thom_out_of_range"), scalar_int(coupled, "two_phase_cells"),
            scalar_int(coupled, "nucleate_boiling_cells"));
    }

    // NOLINTNEXTLINE(misc-non-private-member-variables-in-classes): TEST_F bodies are subclasses
    fs::path root_;
};

TEST_F(BeavrsEndToEnd, HybridKernelSolvesTheCoreWithAnAdjoint) {
    run_beavrs("hybrid");
}

TEST_F(BeavrsEndToEnd, FiniteDifferenceKernelSolvesTheCoreWithAnAdjoint) {
    run_beavrs("finite_difference");
}

// Plan §3 2.4: both coupled states converge at the production tolerances, and the fuel and
// coolant temperature rise of hot full power lowers k_eff (a positive power defect, TM §19.2).
TEST_F(BeavrsEndToEnd, HotZeroAndFullPowerCoupledSolvesConvergeAndPowerLowersK) {
    const double hot_zero_power_k = run_beavrs("hybrid", "hzp");
    const double hot_full_power_k = run_beavrs("hybrid", "hfp");
    EXPECT_GT(hot_zero_power_k, hot_full_power_k);
    std::cout << std::format("[beavrs] power defect = {:.1f} pcm\n",
                             1e5 * ((1.0 / hot_full_power_k) - (1.0 / hot_zero_power_k)));
}

} // namespace
} // namespace nts::test
