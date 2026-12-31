// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// End-to-end tests of the `urus` executable. The problem inputs are written by
// tools/inputs/cases.py against the C++ library fixture, run through the binary, and the
// output is read back. Exit statuses and output members follow docs/contracts/output.md
// (sections 2 and 6).

#include "nts/common/parallel.hpp"

#include <gtest/gtest.h>

#include <H5Cpp.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <iterator>
#include <map>
#include <numeric>
#include <string>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <vector>

#include "../unit/io/library_fixture.hpp"

namespace nts::test {
namespace {

namespace fs = std::filesystem;

constexpr int status_ok = 0;
constexpr int status_usage_or_write = 1;
constexpr int status_rejected = 2;
constexpr int status_not_converged = 3;
constexpr int status_clamped = 4;

// The grid of tools/inputs/cases.py: [nz][ny][nx] nodes, widths in cm.
constexpr std::size_t nx = 3;
constexpr std::size_t ny = 3;
constexpr std::size_t nz = 2;
constexpr std::size_t nodes = nx * ny * nz;
// The large grid of tools/inputs/cases.py: 12 x 12 x 8 positions, excluded ones included.
constexpr std::size_t large_grid_positions = std::size_t{12} * 12 * 8;
constexpr std::array<double, nx> width_x_cm{10.0, 10.0, 10.0};
constexpr std::array<double, ny> width_y_cm{10.0, 10.0, 10.0};
constexpr std::array<double, nz> width_z_cm{15.0, 15.0};
constexpr double thermal_power_w = 1.0e8;
constexpr std::size_t input_documents = 4; // reactor, operating_state, control_signals, settings
constexpr std::size_t clamp_axes = 4;      // fuel_temperature, density, temperature, boron
constexpr std::size_t clamp_sides = 2;     // below the first point, above the last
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

void write_text(const fs::path& file, const std::string& text) {
    std::ofstream out(file, std::ios::binary);
    out << text;
}

bool is_sha256(const std::string& text) {
    if (text.size() != 64) {
        return false;
    }
    return std::ranges::all_of(
        text, [](char c) { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); });
}

// True when `recorded` names the file `expected`, after resolving symbolic links.
bool same_location(const std::string& recorded, const fs::path& expected) {
    std::error_code ignored;
    return fs::weakly_canonical(fs::path(recorded), ignored) ==
           fs::weakly_canonical(expected, ignored);
}

// Variable-length UTF-8, the string type of the output contract; HDF5 refuses to convert an
// ASCII string to it, so a read also checks the character set.
H5::StrType utf8_string_type() {
    const H5::StrType type(H5::PredType::C_S1, H5T_VARIABLE);
    type.setCset(H5T_CSET_UTF8);
    return type;
}

std::int64_t int_attribute(const H5::H5Object& object, const std::string& name) {
    const H5::Attribute attribute = object.openAttribute(name);
    std::int64_t value = 0;
    attribute.read(H5::PredType::NATIVE_INT64, &value);
    return value;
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

std::vector<std::string> strings(const H5::Group& group, const std::string& name) {
    const H5::DataSet dataset = group.openDataSet(name);
    std::vector<char*> raw(element_count(dataset), nullptr);
    const H5::StrType type = utf8_string_type();
    dataset.read(static_cast<void*>(raw.data()), type);
    std::vector<std::string> values;
    values.reserve(raw.size());
    for (char* text : raw) {
        values.emplace_back(text == nullptr ? "" : text);
        H5free_memory(text);
    }
    return values;
}

double scalar_double(const H5::Group& group, const std::string& name) {
    return doubles(group, name).at(0);
}

std::int64_t scalar_int(const H5::Group& group, const std::string& name) {
    return integers(group, name).at(0);
}

std::string scalar_string(const H5::Group& group, const std::string& name) {
    return strings(group, name).at(0);
}

// True when `group` holds a member of its own named `name`.
bool has_member(const H5::Group& group, const std::string& name) {
    return H5Lexists(group.getId(), name.c_str(), H5P_DEFAULT) > 0;
}

// The raw bytes of every dataset directly in `group`, by name: equal bytes are equal values.
std::map<std::string, std::vector<std::byte>> raw_datasets(const H5::Group& group) {
    std::map<std::string, std::vector<std::byte>> datasets;
    for (hsize_t index = 0; index < group.getNumObjs(); ++index) {
        if (group.getObjTypeByIdx(index) != H5G_DATASET) {
            continue;
        }
        const std::string name = group.getObjnameByIdx(index);
        const H5::DataSet dataset = group.openDataSet(name);
        const H5::DataType type = dataset.getDataType();
        std::vector<std::byte> bytes(element_count(dataset) * type.getSize());
        dataset.read(bytes.data(), type);
        datasets.emplace(name, std::move(bytes));
    }
    return datasets;
}

struct RunResult {
    int status = -1;
    std::string out;
    std::string err;
};

class UrusEndToEnd : public testing::Test {
protected:
    void SetUp() override {
        const std::string test_name = testing::UnitTest::GetInstance()->current_test_info()->name();
        root_ = fs::temp_directory_path() / std::format("nts_urus_{}_{}", getpid(), test_name);
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
        static_cast<void>(fs::create_directories(root_, ignored));
        library_ = root_ / "library.h5";
        write_fixture(make_valid_fixture(), library_);
    }

    void TearDown() override {
        std::error_code ignored;
        static_cast<void>(fs::remove_all(root_, ignored));
    }

    // Writes case `name` into root_/<name> with tools/inputs/cases.py, against `library`.
    // Returns the problem input's path relative to root_.
    std::string write_case_against(const std::string& name, const fs::path& library) {
        const std::string command =
            std::format("cd {} && {} -m tools.inputs.cases {} {} --library {}",
                        shell_quote(NTS_SOURCE_DIR), shell_quote(NTS_PYTHON_EXECUTABLE), name,
                        shell_quote((root_ / name).string()), shell_quote(library.string()));
        const RunResult written = run_shell(command, "write_" + name);
        EXPECT_EQ(written.status, status_ok) << written.err;
        return name + "/" + std::string(problem_file);
    }

    // Writes case `name` against the default library.
    std::string write_case(const std::string& name) { return write_case_against(name, library_); }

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

    std::string sha256_of(const fs::path& file) {
        const RunResult result =
            run_shell(std::format("{} {}", shell_quote(NTS_SHA256SUM), shell_quote(file.string())),
                      "sha256_" + file.filename().string());
        EXPECT_EQ(result.status, status_ok) << result.err;
        return result.out.substr(0, 64);
    }

    // The solution members of docs/contracts/output.md §3-§5 for the 3 x 3 x 2 grid.
    static void expect_solution(const H5::Group& root) {
        EXPECT_EQ(int_attribute(root, "format_version"), 3);
        const double k_eff = scalar_double(root.openGroup("eigenvalue"), "k_eff");
        EXPECT_TRUE(std::isfinite(k_eff));
        EXPECT_GT(k_eff, 0.0);

        const H5::Group fields = root.openGroup("fields");
        const H5::DataSet flux = fields.openDataSet("flux");
        const std::vector<double> fluxes = doubles(fields, "flux");
        ASSERT_EQ(fluxes.size(), 2 * nodes);
        EXPECT_EQ(string_attribute(flux, "units"), "cm^-2 s^-1");
        for (const double value : fluxes) {
            EXPECT_TRUE(std::isfinite(value));
            EXPECT_GT(value, 0.0);
        }

        const std::vector<double> power = doubles(fields, "power");
        const std::vector<double> density = doubles(fields, "power_density");
        ASSERT_EQ(power.size(), nodes);
        ASSERT_EQ(density.size(), nodes);
        EXPECT_EQ(string_attribute(fields.openDataSet("power"), "units"), "W");
        EXPECT_EQ(string_attribute(fields.openDataSet("power_density"), "units"), "W cm^-3");
        const double total_power = std::accumulate(power.begin(), power.end(), 0.0);
        EXPECT_NEAR(total_power, thermal_power_w, 1e-10 * thermal_power_w);
        for (std::size_t k = 0; k < nz; ++k) {
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t i = 0; i < nx; ++i) {
                    const std::size_t node = (((k * ny) + j) * nx) + i;
                    const double volume_cm3 = width_x_cm[i] * width_y_cm[j] * width_z_cm[k];
                    // The cases put the fission-free reflector at [z 1][y 2][x 2].
                    if (k == 1 && j == 2 && i == 2) {
                        EXPECT_EQ(power[node], 0.0);
                    } else {
                        EXPECT_GT(power[node], 0.0);
                    }
                    EXPECT_NEAR(density[node], power[node] / volume_cm3,
                                1e-12 * (power[node] / volume_cm3));
                }
            }
        }
    }

    // The adjoint members of docs/contracts/output.md §4-§6 for a run whose adjoint was solved: the
    // adjoint flux has the shape of the forward flux and is NaN exactly where that is NaN, positive
    // elsewhere, and the difference is the adjoint k_eff minus the forward one.
    static void expect_adjoint(const H5::Group& root) {
        const H5::Group eigenvalue = root.openGroup("eigenvalue");
        const double k_eff = scalar_double(eigenvalue, "k_eff");
        const double adjoint_k_eff = scalar_double(eigenvalue, "adjoint_k_eff");
        EXPECT_TRUE(std::isfinite(adjoint_k_eff));
        EXPECT_GT(adjoint_k_eff, 0.0);
        EXPECT_EQ(string_attribute(eigenvalue.openDataSet("adjoint_k_eff"), "units"), "1");
        const double difference = scalar_double(eigenvalue, "adjoint_eigenvalue_difference");
        EXPECT_EQ(difference, adjoint_k_eff - k_eff);
        EXPECT_NEAR(difference, 0.0, 1e-6);
        EXPECT_EQ(
            string_attribute(eigenvalue.openDataSet("adjoint_eigenvalue_difference"), "units"),
            "1");

        const H5::Group fields = root.openGroup("fields");
        const std::vector<double> flux = doubles(fields, "flux");
        const std::vector<double> adjoint_flux = doubles(fields, "adjoint_flux");
        ASSERT_EQ(adjoint_flux.size(), flux.size());
        EXPECT_EQ(string_attribute(fields.openDataSet("adjoint_flux"), "units"), "1");
        for (std::size_t i = 0; i < flux.size(); ++i) {
            if (std::isnan(flux[i])) {
                EXPECT_TRUE(std::isnan(adjoint_flux[i])) << "entry " << i;
            } else {
                EXPECT_TRUE(std::isfinite(adjoint_flux[i])) << "entry " << i;
                EXPECT_GT(adjoint_flux[i], 0.0) << "entry " << i;
            }
        }

        const H5::Group record = root.openGroup("run_record");
        EXPECT_EQ(scalar_int(record.openGroup("options"), "adjoint"), 1);
        EXPECT_EQ(scalar_string(record.openGroup("methods"), "adjoint_iteration"),
                  "Wielandt-shifted inverse iteration with the safeguarded shift on the "
                  "transposed final CMFD system (TM Eqs. (4.12), (9.1), PARCS §9.4)");
        const H5::Group convergence = record.openGroup("adjoint_convergence");
        EXPECT_EQ(scalar_int(convergence, "converged"), 1);
        EXPECT_GT(scalar_int(convergence, "outer_iterations"), 0);
        EXPECT_GT(scalar_int(convergence, "inner_iterations"), 0);
        EXPECT_EQ(scalar_int(convergence, "nodal_updates"), 0);
        EXPECT_EQ(scalar_int(convergence, "non_positive_flux_entries"), 0);
        for (const std::string name :
             {"eigenvalue_change", "fission_source_l2_change", "fission_source_linf_change",
              "residual", "coupling_correction_change"}) {
            EXPECT_EQ(string_attribute(convergence.openDataSet(name), "units"), "1") << name;
        }
    }

    // Provenance of docs/contracts/output.md §6. `documents` holds the file expected for each
    // input document, empty for an absent one.
    void expect_provenance(const H5::Group& root, const fs::path& input,
                           const std::array<fs::path, input_documents>& documents) {
        const H5::Group provenance = root.openGroup("provenance");
        const std::string recorded_input = scalar_string(provenance, "problem_input");
        EXPECT_TRUE(fs::path(recorded_input).is_absolute());
        EXPECT_TRUE(same_location(recorded_input, input));
        const std::string input_sha = scalar_string(provenance, "problem_input_sha256");
        EXPECT_TRUE(is_sha256(input_sha));
        EXPECT_EQ(input_sha, sha256_of(input));

        const std::vector<std::string> files = strings(provenance, "document_files");
        const std::vector<std::string> hashes = strings(provenance, "document_sha256");
        ASSERT_EQ(files.size(), input_documents);
        ASSERT_EQ(hashes.size(), input_documents);
        for (std::size_t d = 0; d < input_documents; ++d) {
            if (documents[d].empty()) {
                EXPECT_TRUE(files[d].empty());
                EXPECT_TRUE(hashes[d].empty());
                continue;
            }
            EXPECT_TRUE(fs::path(files[d]).is_absolute());
            EXPECT_TRUE(same_location(files[d], documents[d]));
            EXPECT_EQ(hashes[d], sha256_of(documents[d]));
        }

        const std::string recorded_library = scalar_string(provenance, "library");
        EXPECT_TRUE(fs::path(recorded_library).is_absolute());
        EXPECT_TRUE(same_location(recorded_library, library_));
        EXPECT_EQ(scalar_string(provenance, "library_sha256"), sha256_of(library_));
        EXPECT_FALSE(scalar_string(provenance, "engine_version").empty());
        EXPECT_FALSE(scalar_string(provenance, "engine_commit").empty());
        EXPECT_FALSE(scalar_string(provenance, "build_preset").empty());
        EXPECT_FALSE(scalar_string(provenance, "build_type").empty());
        const H5::DataSet wall_time = provenance.openDataSet("wall_time");
        EXPECT_EQ(string_attribute(wall_time, "units"), "s");
        EXPECT_GT(scalar_double(provenance, "wall_time"), 0.0);
    }

    // Exit status 2 writes nothing: a previous output stays as it was. The diagnostic must
    // start with the prefix from diagnostic_prefix (the file and location check_solvable names,
    // problem input contract §10).
    void expect_rejected(const std::string& case_name, const std::string& diagnostic) {
        const std::string input = write_case(case_name);
        const std::string output_name = case_name + ".h5";
        const std::string previous = "previous output, kept as it was\n";
        write_text(root_ / output_name, previous);

        const RunResult run = run_urus(
            std::format("{} -o {}", shell_quote(input), shell_quote(output_name)), case_name);
        EXPECT_EQ(run.status, status_rejected) << run.err;
        EXPECT_NE(run.err.find(diagnostic), std::string::npos) << run.err;
        EXPECT_EQ(run.out.find("k_eff = "), std::string::npos);
        EXPECT_EQ(read_text(root_ / output_name), previous);
    }

    // The diagnostic prefix urus prints for `location` in `file`. Diagnostics name files as urus
    // was given them, so `file` is relative to root_, where urus runs.
    static std::string diagnostic_prefix(const fs::path& file, const std::string& location) {
        return std::format("{}: {}:", file.string(), location);
    }

    // NOLINTNEXTLINE(misc-non-private-member-variables-in-classes): TEST_F bodies are subclasses
    fs::path root_;
    // NOLINTNEXTLINE(misc-non-private-member-variables-in-classes): TEST_F bodies are subclasses
    fs::path library_;
};

TEST_F(UrusEndToEnd, ValidCaseWritesASolutionAndAValidRecord) {
    // The input is in a subdirectory and urus runs from the root: the working directory
    // differs from the input's directory.
    const std::string input = write_case("valid");
    const RunResult run = run_urus(std::format("{} -o valid.h5", shell_quote(input)), "valid");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_NE(run.out.find("k_eff = "), std::string::npos);
    ASSERT_TRUE(fs::exists(root_ / "valid.h5"));

    const H5::H5File file((root_ / "valid.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 1);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_ok);
    EXPECT_EQ(string_attribute(record, "reason"), "converged");

    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    EXPECT_GT(scalar_int(convergence, "outer_iterations"), 0);
    EXPECT_GT(scalar_int(convergence, "inner_iterations"), 0);
    EXPECT_EQ(scalar_int(convergence, "nodal_updates"), 0);
    for (const std::string name :
         {"eigenvalue_change", "fission_source_l2_change", "fission_source_linf_change", "residual",
          "coupling_correction_change"}) {
        EXPECT_TRUE(std::isfinite(scalar_double(convergence, name))) << name;
        EXPECT_GE(scalar_double(convergence, name), 0.0) << name;
    }
    EXPECT_EQ(scalar_double(convergence, "coupling_correction_change"), 0.0);
    EXPECT_EQ(scalar_int(convergence, "non_positive_flux_entries"), 0);

    const std::vector<std::int64_t> counts = integers(record.openGroup("table_clamps"), "counts");
    ASSERT_EQ(counts.size(), clamp_axes * clamp_sides);
    for (const std::int64_t count : counts) {
        EXPECT_EQ(count, 0);
    }

    const H5::Group options = record.openGroup("options");
    EXPECT_EQ(scalar_string(options, "kernel"), "finite_difference");
    EXPECT_EQ(scalar_int(options, "adjoint"), 0);
    EXPECT_EQ(scalar_int(options, "allow_table_clamps"), 0);
    EXPECT_EQ(scalar_int(options, "outer_iteration_limit"), 1000);
    EXPECT_EQ(scalar_int(options, "nodal_update_period"), 5);
    EXPECT_DOUBLE_EQ(scalar_double(options, "eigenvalue_tolerance"), 5e-6);
    EXPECT_DOUBLE_EQ(scalar_double(options, "fission_source_l2_tolerance"), 5e-5);
    EXPECT_DOUBLE_EQ(scalar_double(options, "fission_source_linf_tolerance"), 5e-4);

    EXPECT_EQ(scalar_string(options, "transverse_leakage"), "quadratic");
    EXPECT_EQ(scalar_string(options, "wielandt_shift_rule"), "safeguarded");
    const H5::Group methods = record.openGroup("methods");
    EXPECT_EQ(scalar_string(methods, "kernel"), "finite_difference");
    EXPECT_EQ(scalar_string(methods, "transverse_leakage"), "quadratic");
    EXPECT_EQ(scalar_string(methods, "eigenvalue_iteration"),
              "Wielandt-shifted inverse iteration with the safeguarded shift "
              "(TM Eqs. (4.8)-(4.12))");
    EXPECT_EQ(scalar_string(methods, "linear_solver"), "BiCGSTAB (PARCS §3.2.1)");
    EXPECT_EQ(scalar_string(methods, "preconditioner"), "BILU3D (PARCS §3.2.3-3.2.6)");
    // Without an adjoint solve the output has none of the adjoint members (output contract §4-§6).
    EXPECT_FALSE(has_member(root.openGroup("eigenvalue"), "adjoint_k_eff"));
    EXPECT_FALSE(has_member(root.openGroup("eigenvalue"), "adjoint_eigenvalue_difference"));
    EXPECT_FALSE(has_member(root.openGroup("fields"), "adjoint_flux"));
    EXPECT_FALSE(has_member(record, "adjoint_convergence"));
    EXPECT_FALSE(has_member(methods, "adjoint_iteration"));

    // All three documents are written in place: each is the problem input itself.
    expect_provenance(record, root_ / input,
                      {root_ / input, root_ / input, fs::path{}, root_ / input});
}

TEST_F(UrusEndToEnd, LinkedCaseReadsItsDocumentFilesAndRecordsThem) {
    const std::string input = write_case("linked");
    const RunResult run = run_urus(std::format("{} -o linked.h5", shell_quote(input)), "linked");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "linked.h5"));

    const H5::H5File file((root_ / "linked.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);
    EXPECT_EQ(int_attribute(root.openGroup("run_record"), "valid"), 1);

    const fs::path directory = root_ / "linked";
    expect_provenance(
        root.openGroup("run_record"), root_ / input,
        {root_ / input, directory / "operating_state.h5", fs::path{}, directory / "settings.h5"});
}

TEST_F(UrusEndToEnd, DefaultKernelConvergesWithQuadraticTransverseLeakage) {
    const std::string input = write_case("default_kernel");
    const RunResult run =
        run_urus(std::format("{} -o default_kernel.h5", shell_quote(input)), "default_kernel");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "default_kernel.h5"));

    const H5::H5File file((root_ / "default_kernel.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);
    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(string_attribute(record, "reason"), "converged");
    EXPECT_EQ(scalar_string(record.openGroup("options"), "transverse_leakage"), "quadratic");
    EXPECT_EQ(scalar_string(record.openGroup("methods"), "kernel"), "hybrid");
    EXPECT_EQ(scalar_string(record.openGroup("methods"), "transverse_leakage"), "quadratic");
    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    EXPECT_GE(scalar_int(convergence, "nodal_updates"), 1);
    EXPECT_EQ(scalar_int(convergence, "skipped_face_updates"), 0);
}

TEST_F(UrusEndToEnd, NodalLineWithTheDefaultHybridKernelConvergesWithoutSkips) {
    const std::string input = write_case("nodal_slab");
    const RunResult run =
        run_urus(std::format("{} -o nodal_slab.h5", shell_quote(input)), "nodal_slab");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "nodal_slab.h5"));

    const H5::H5File file((root_ / "nodal_slab.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    EXPECT_GT(scalar_double(root.openGroup("eigenvalue"), "k_eff"), 0.0);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "exit_status"), status_ok);
    EXPECT_EQ(string_attribute(record, "reason"), "converged");
    const H5::Group options = record.openGroup("options");
    EXPECT_EQ(scalar_string(options, "kernel"), "hybrid");

    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    EXPECT_GE(scalar_int(convergence, "nodal_updates"), 1);
    // This line has no zero-flux face-group, so the update skips nothing.
    EXPECT_EQ(scalar_int(convergence, "skipped_face_updates"), 0);
}

// Writes nodes_per_assembly = `value` into the geometry group of the problem file at `path`.
void set_nodes_per_assembly(const fs::path& path, std::int64_t value) {
    const H5::H5File file(path.string(), H5F_ACC_RDWR);
    const H5::Group geometry = file.openGroup("reactor/geometry");
    const H5::DataSet dataset = geometry.createDataSet(
        "nodes_per_assembly", H5::PredType::NATIVE_INT64, H5::DataSpace(H5S_SCALAR));
    dataset.write(&value, H5::PredType::NATIVE_INT64);
}

// Problem input §3 with two parts per coarse node: the solve runs on the divided mesh, the output
// keeps the coarse shape of the input, and the run record names the division.
TEST_F(UrusEndToEnd, DividedNodesSolveAndKeepTheCoarseOutputShape) {
    const std::string input = write_case("valid");
    set_nodes_per_assembly(root_ / input, 2);
    const RunResult run = run_urus(std::format("{} -o divided.h5", shell_quote(input)), "divided");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "divided.h5"));

    const H5::H5File file((root_ / "divided.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);
    EXPECT_EQ(scalar_int(root.openGroup("run_record").openGroup("methods"), "nodes_per_assembly"),
              2);
}

// nodes_per_assembly 1 is the coarse mesh itself: the eigenvalue and the flux are bit for bit those
// of the input without the dataset.
TEST_F(UrusEndToEnd, SinglePartDivisionIsTheCoarseMeshBitForBit) {
    const std::string input = write_case("valid");
    const RunResult plain = run_urus(std::format("{} -o plain.h5", shell_quote(input)), "plain");
    ASSERT_EQ(plain.status, status_ok) << plain.err;
    set_nodes_per_assembly(root_ / input, 1);
    const RunResult single = run_urus(std::format("{} -o single.h5", shell_quote(input)), "single");
    ASSERT_EQ(single.status, status_ok) << single.err;

    const H5::H5File plain_file((root_ / "plain.h5").string(), H5F_ACC_RDONLY);
    const H5::H5File single_file((root_ / "single.h5").string(), H5F_ACC_RDONLY);
    const H5::Group plain_root = plain_file.openGroup("/");
    const H5::Group single_root = single_file.openGroup("/");
    EXPECT_EQ(scalar_double(plain_root.openGroup("eigenvalue"), "k_eff"),
              scalar_double(single_root.openGroup("eigenvalue"), "k_eff"));
    EXPECT_EQ(doubles(plain_root.openGroup("fields"), "flux"),
              doubles(single_root.openGroup("fields"), "flux"));
}

TEST_F(UrusEndToEnd, AdjointSolvesTheTransposedSystemAndWritesItsMembers) {
    const std::string input = write_case("adjoint");
    const RunResult run = run_urus(std::format("{} -o adjoint.h5", shell_quote(input)), "adjoint");
    ASSERT_EQ(run.status, status_ok) << run.err;
    EXPECT_NE(run.out.find("adjoint k_eff = "), std::string::npos);
    EXPECT_NE(run.out.find("eigenvalue difference = "), std::string::npos);
    EXPECT_NE(run.out.find("adjoint converged = true"), std::string::npos) << run.out;
    ASSERT_TRUE(fs::exists(root_ / "adjoint.h5"));

    const H5::H5File file((root_ / "adjoint.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);
    expect_adjoint(root);
    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 1);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_ok);
    EXPECT_EQ(string_attribute(record, "reason"), "converged");
}

TEST_F(UrusEndToEnd, AdjointFluxIsNaNExactlyAtTheExcludedPositions) {
    const std::string input = write_case("adjoint_large_grid");
    const RunResult run = run_urus(std::format("{} -o adjoint_large_grid.h5 --threads {}",
                                               shell_quote(input), NTS_TEST_THREADS),
                                   "adjoint_large_grid");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "adjoint_large_grid.h5"));

    const H5::H5File file((root_ / "adjoint_large_grid.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_adjoint(root);
    // Two corner columns of 8 positions each are excluded; each position holds NaN in both groups.
    const std::vector<double> adjoint_flux = doubles(root.openGroup("fields"), "adjoint_flux");
    const auto excluded = static_cast<std::size_t>(
        std::ranges::count_if(adjoint_flux, [](double value) { return std::isnan(value); }));
    EXPECT_EQ(excluded, std::size_t{2} * 8 * 2);
}

TEST_F(UrusEndToEnd, CriticalBoronWithoutFeedbackRecordsTheFoundBoron) {
    // Output contract §5 and §5b: the search (no feedback) ends converged inside the boron axis at
    // the target eigenvalue, and the boron field holds the found boron at every node (NaN exactly
    // where the flux is NaN). The library's boron dependence is in Sigma_a2 only.
    const fs::path boron_library = root_ / "boron_library.h5";
    write_fixture(make_boron_absorption_fixture(), boron_library);
    const std::string input = write_case_against("critical_boron", boron_library);
    const RunResult run = run_urus(
        std::format("{} -o critical_boron.h5 --threads {}", shell_quote(input), NTS_TEST_THREADS),
        "critical_boron");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "critical_boron.h5"));

    const H5::H5File file((root_ / "critical_boron.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group critical = root.openGroup("critical_boron");
    const double boron = scalar_double(critical, "boron");
    EXPECT_EQ(scalar_int(critical, "boron_converged"), 1);
    EXPECT_EQ(scalar_int(critical, "stopped_at_range_end"), 0);
    EXPECT_GT(boron, 0.0);
    EXPECT_LT(boron, 1000.0);
    EXPECT_LE(std::abs(scalar_double(root.openGroup("eigenvalue"), "k_eff") -
                       scalar_double(critical, "target_eigenvalue")),
              1e-10);

    // fields/flux is [2][nz][ny][nx]: its first block, group 1, has the node layout of the boron.
    const H5::Group fields = root.openGroup("fields");
    const std::vector<double> flux = doubles(fields, "flux");
    const std::vector<double> field = doubles(fields, "boron");
    ASSERT_EQ(flux.size(), std::size_t{2} * field.size());
    for (std::size_t node = 0; node < field.size(); ++node) {
        EXPECT_EQ(std::isnan(field[node]), std::isnan(flux[node])) << "node " << node;
        if (!std::isnan(field[node])) {
            EXPECT_EQ(field[node], boron) << "node " << node;
        }
    }
}

TEST_F(UrusEndToEnd, LinkedWielandtShiftIsRejectedNamingTheLinkedSettingsFile) {
    expect_rejected(
        "linked_wielandt_shift",
        diagnostic_prefix(fs::path{"linked_wielandt_shift"} / "settings.h5", "/wielandt_shift"));
}

TEST_F(UrusEndToEnd, WielandtShiftThatCannotMoveKIsRejectedWithExitStatus2AndNoOutput) {
    expect_rejected("wielandt_shift", diagnostic_prefix(fs::path{"wielandt_shift"} / problem_file,
                                                        "/settings/wielandt_shift"));
}

TEST_F(UrusEndToEnd, InvalidInputIsRejectedWithExitStatus2AndNoOutput) {
    expect_rejected("invalid", "thermal_power");
}

TEST_F(UrusEndToEnd, NotConvergedWritesTheOutputWithAnInvalidRecordAndExitsWith3) {
    const std::string input = write_case("not_converged");
    const RunResult run =
        run_urus(std::format("{} -o not_converged.h5", shell_quote(input)), "not_converged");
    ASSERT_EQ(run.status, status_not_converged) << run.err;
    EXPECT_NE(run.out.find("k_eff = "), std::string::npos);
    ASSERT_TRUE(fs::exists(root_ / "not_converged.h5"));

    const H5::H5File file((root_ / "not_converged.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 0);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_not_converged);
    EXPECT_EQ(string_attribute(record, "reason"), "not converged: outer iteration limit 1 reached");
    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 0);
    EXPECT_EQ(scalar_int(convergence, "outer_iterations"), 1);
    EXPECT_GT(scalar_int(convergence, "inner_iterations"), 0);
}

// With one inner iteration and shift 0.01 the forward solve converges in 13 outer iterations and
// the adjoint does not converge within 15; with the limit at 15 only the adjoint stops short, and
// the run record names it (output contract §6).
TEST_F(UrusEndToEnd, AdjointNotConvergedWritesTheOutputWithAnInvalidRecordAndExitsWith3) {
    const std::string input = write_case("adjoint_not_converged");
    const RunResult run = run_urus(std::format("{} -o adjoint_not_converged.h5 --threads {}",
                                               shell_quote(input), NTS_TEST_THREADS),
                                   "adjoint_not_converged");
    ASSERT_EQ(run.status, status_not_converged) << run.err;
    EXPECT_NE(run.out.find("adjoint converged = false"), std::string::npos) << run.out;
    ASSERT_TRUE(fs::exists(root_ / "adjoint_not_converged.h5"));

    const H5::H5File file((root_ / "adjoint_not_converged.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 0);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_not_converged);
    EXPECT_EQ(string_attribute(record, "reason"),
              "not converged: adjoint outer iteration limit 15 reached");
    EXPECT_EQ(scalar_int(record.openGroup("options"), "outer_iteration_limit"), 15);

    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "converged"), 1);
    EXPECT_EQ(scalar_int(convergence, "outer_iterations"), 13);
    const H5::Group adjoint_convergence = record.openGroup("adjoint_convergence");
    EXPECT_EQ(scalar_int(adjoint_convergence, "converged"), 0);
    EXPECT_EQ(scalar_int(adjoint_convergence, "outer_iterations"), 15);
    EXPECT_GT(scalar_int(adjoint_convergence, "inner_iterations"), 0);

    // The unconverged adjoint is still written, over the whole grid.
    const H5::Group fields = root.openGroup("fields");
    EXPECT_EQ(doubles(fields, "adjoint_flux").size(), doubles(fields, "flux").size());
    EXPECT_TRUE(std::isfinite(scalar_double(root.openGroup("eigenvalue"), "adjoint_k_eff")));
}

// The E1 case of tools/inputs/cases.py (12x12x8 grid): the PARCS shift converges to a higher
// harmonic with negative flux entries, so the run is written as not the fundamental mode
// (output contract §6), with the k_eff of that mode.
TEST_F(UrusEndToEnd, HarmonicParcsRunIsRejectedAsNotTheFundamentalMode) {
    const std::string input = write_case("harmonic_parcs");
    const RunResult run = run_urus(
        std::format("{} -o harmonic_parcs.h5 --threads {}", shell_quote(input), NTS_TEST_THREADS),
        "harmonic_parcs");
    ASSERT_EQ(run.status, status_not_converged) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "harmonic_parcs.h5"));

    const H5::H5File file((root_ / "harmonic_parcs.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    EXPECT_EQ(doubles(root.openGroup("fields"), "flux").size(), 2 * large_grid_positions);
    EXPECT_NEAR(scalar_double(root.openGroup("eigenvalue"), "k_eff"), 1.1148782200, 1e-5);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 0);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_not_converged);
    EXPECT_EQ(string_attribute(record, "reason"),
              "not the fundamental mode: 1116 non-positive flux entries");
    EXPECT_EQ(scalar_string(record.openGroup("options"), "wielandt_shift_rule"), "parcs");
    EXPECT_EQ(scalar_int(record.openGroup("convergence"), "non_positive_flux_entries"), 1116);
}

// The same case with the default safeguarded shift reaches the fundamental mode: the flux and the
// adjoint flux are positive, and the proven bracket contains each k_eff (output contract §6).
TEST_F(UrusEndToEnd, SafeguardedShiftReachesTheFundamentalModeWithAProvenBracket) {
    const std::string input = write_case("harmonic_safeguarded");
    const RunResult run = run_urus(std::format("{} -o harmonic_safeguarded.h5 --threads {}",
                                               shell_quote(input), NTS_TEST_THREADS),
                                   "harmonic_safeguarded");
    ASSERT_EQ(run.status, status_ok) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "harmonic_safeguarded.h5"));

    const H5::H5File file((root_ / "harmonic_safeguarded.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    const H5::Group fields = root.openGroup("fields");
    for (const char* name : {"flux", "adjoint_flux"}) {
        const std::vector<double> values = doubles(fields, name);
        ASSERT_EQ(values.size(), 2 * large_grid_positions) << name;
        // Excluded positions carry NaN (output contract §3); every other entry is positive.
        EXPECT_EQ(std::ranges::count_if(
                      values, [](double value) { return !std::isnan(value) && !(value > 0.0); }),
                  0)
            << name;
    }
    EXPECT_NEAR(scalar_double(root.openGroup("eigenvalue"), "k_eff"), 1.18157193, 1e-5);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 1);
    EXPECT_EQ(string_attribute(record, "reason"), "converged");
    EXPECT_EQ(scalar_string(record.openGroup("options"), "wielandt_shift_rule"), "safeguarded");

    const double k_eff = scalar_double(root.openGroup("eigenvalue"), "k_eff");
    const H5::Group convergence = record.openGroup("convergence");
    EXPECT_EQ(scalar_int(convergence, "non_positive_flux_entries"), 0);
    EXPECT_EQ(scalar_int(convergence, "eigenvalue_bracket_proven"), 1);
    EXPECT_LE(scalar_double(convergence, "eigenvalue_lower_bound"), k_eff);
    EXPECT_GE(scalar_double(convergence, "eigenvalue_upper_bound"), k_eff);

    const double adjoint_k_eff = scalar_double(root.openGroup("eigenvalue"), "adjoint_k_eff");
    const H5::Group adjoint_convergence = record.openGroup("adjoint_convergence");
    EXPECT_EQ(scalar_int(adjoint_convergence, "non_positive_flux_entries"), 0);
    EXPECT_EQ(scalar_int(adjoint_convergence, "eigenvalue_bracket_proven"), 1);
    EXPECT_LE(scalar_double(adjoint_convergence, "eigenvalue_lower_bound"), adjoint_k_eff);
    EXPECT_GE(scalar_double(adjoint_convergence, "eigenvalue_upper_bound"), adjoint_k_eff);
}

TEST_F(UrusEndToEnd, ClampedStateWritesTheOutputWithCountsAndExitsWith4) {
    const std::string input = write_case("clamped");
    const RunResult run = run_urus(std::format("{} -o clamped.h5", shell_quote(input)), "clamped");
    ASSERT_EQ(run.status, status_clamped) << run.err;
    ASSERT_TRUE(fs::exists(root_ / "clamped.h5"));

    const H5::H5File file((root_ / "clamped.h5").string(), H5F_ACC_RDONLY);
    const H5::Group root = file.openGroup("/");
    expect_solution(root);

    const H5::Group record = root.openGroup("run_record");
    EXPECT_EQ(int_attribute(record, "valid"), 0);
    EXPECT_EQ(int_attribute(record, "exit_status"), status_clamped);
    EXPECT_EQ(string_attribute(record, "reason"),
              "converged with table clamps: 1 node-axis clamps");
    EXPECT_EQ(scalar_int(record.openGroup("convergence"), "converged"), 1);

    // One node (x 0, y 0, z 0) above the last fuel_temperature point: row 0, column 1.
    const std::vector<std::int64_t> counts = integers(record.openGroup("table_clamps"), "counts");
    ASSERT_EQ(counts.size(), clamp_axes * clamp_sides);
    for (std::size_t axis = 0; axis < clamp_axes; ++axis) {
        for (std::size_t side = 0; side < clamp_sides; ++side) {
            const std::int64_t expected = (axis == 0 && side == 1) ? 1 : 0;
            EXPECT_EQ(counts[(axis * clamp_sides) + side], expected)
                << "axis " << axis << " side " << side;
        }
    }
    EXPECT_EQ(scalar_int(record.openGroup("options"), "allow_table_clamps"), 1);
}

TEST_F(UrusEndToEnd, NoArgumentsIsAUsageErrorWithExitStatus1) {
    const RunResult run = run_urus("", "no_arguments");
    EXPECT_EQ(run.status, status_usage_or_write) << run.err;
    EXPECT_FALSE(run.err.empty());
    EXPECT_TRUE(run.out.empty());
}

TEST_F(UrusEndToEnd, OutputInANonExistentDirectoryIsAWriteErrorWithExitStatus1) {
    const std::string input = write_case("valid");
    const RunResult run = run_urus(
        std::format("{} -o {}", shell_quote(input), shell_quote("missing/out.h5")), "missing_dir");
    EXPECT_EQ(run.status, status_usage_or_write) << run.err;
    EXPECT_FALSE(fs::exists(root_ / "missing"));
}

TEST_F(UrusEndToEnd, MalformedCommandLinesAreUsageErrorsWithExitStatus1AndNoOutput) {
    const std::string quoted_input = shell_quote(write_case("valid"));
    const std::array<std::string, 3> command_lines{
        quoted_input + " -x out.h5",                // unknown flag
        quoted_input + " -o",                       // missing output
        quoted_input + " -o out.h5 extra_argument", // extra argument
    };
    for (std::size_t n = 0; n < command_lines.size(); ++n) {
        SCOPED_TRACE(command_lines[n]);
        const RunResult run = run_urus(command_lines[n], std::format("usage_{}", n));
        EXPECT_EQ(run.status, status_usage_or_write) << run.err;
        EXPECT_FALSE(fs::exists(root_ / "out.h5"));
    }
}

TEST_F(UrusEndToEnd, ThreadCountDoesNotChangeTheResults) {
    // large_grid: 1136 nodes and 2272 unknowns span 18 node blocks and 3 vector blocks, so the
    // parallel loops run in several blocks; the solution must be bit-identical for 1, 2, 3 and 8.
    // The output flux covers the whole 12 × 12 × 8 grid, excluded positions included.
    constexpr std::size_t grid_positions = std::size_t{12} * 12 * 8;
    const auto bits = [](double value) { return std::bit_cast<std::uint64_t>(value); };
    const std::string input = write_case("large_grid");
    const RunResult serial =
        run_urus(std::format("{} -o serial.h5 --threads 1", shell_quote(input)), "serial");
    ASSERT_EQ(serial.status, status_ok) << serial.err;

    const H5::H5File one((root_ / "serial.h5").string(), H5F_ACC_RDONLY);
    const double k_one = scalar_double(one.openGroup("eigenvalue"), "k_eff");
    const std::vector<double> flux_one = doubles(one.openGroup("fields"), "flux");
    ASSERT_EQ(flux_one.size(), 2 * grid_positions);
    EXPECT_EQ(scalar_int(one.openGroup("run_record/provenance"), "threads"), 1);

    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        const std::string tag = std::format("threaded_{}", threads);
        const RunResult threaded = run_urus(
            std::format("{} -o {}.h5 --threads {}", shell_quote(input), tag, threads), tag);
        ASSERT_EQ(threaded.status, status_ok) << threaded.err;

        const H5::H5File file((root_ / (tag + ".h5")).string(), H5F_ACC_RDONLY);
        EXPECT_EQ(bits(scalar_double(file.openGroup("eigenvalue"), "k_eff")), bits(k_one))
            << "threads " << threads;
        const std::vector<double> flux = doubles(file.openGroup("fields"), "flux");
        ASSERT_EQ(flux.size(), flux_one.size());
        for (std::size_t i = 0; i < flux.size(); ++i) {
            EXPECT_EQ(bits(flux[i]), bits(flux_one[i])) << "entry " << i << " threads " << threads;
        }
        // The solution and the convergence state hold the same bytes for every thread count.
        for (const std::string path :
             {"eigenvalue", "fields", "run_record/convergence", "run_record/table_clamps"}) {
            const std::map<std::string, std::vector<std::byte>> expected =
                raw_datasets(one.openGroup(path));
            const std::map<std::string, std::vector<std::byte>> actual =
                raw_datasets(file.openGroup(path));
            EXPECT_FALSE(expected.empty()) << path;
            EXPECT_EQ(actual.size(), expected.size()) << path;
            for (const auto& [name, data] : expected) {
                const auto found = actual.find(name);
                ASSERT_NE(found, actual.end()) << path << "/" << name;
                EXPECT_TRUE(data == found->second) << path << "/" << name;
            }
        }
        EXPECT_EQ(scalar_int(file.openGroup("run_record/provenance"), "threads"),
                  static_cast<std::int64_t>(threads));
    }
}

TEST_F(UrusEndToEnd, RecordsTheThreadCountOfTheRun) {
    const std::string input = write_case("valid");
    const RunResult given =
        run_urus(std::format("{} -o given.h5 --threads 3", shell_quote(input)), "given");
    ASSERT_EQ(given.status, status_ok) << given.err;
    const RunResult defaulted =
        run_urus(std::format("{} -o defaulted.h5", shell_quote(input)), "defaulted");
    ASSERT_EQ(defaulted.status, status_ok) << defaulted.err;

    const H5::H5File given_file((root_ / "given.h5").string(), H5F_ACC_RDONLY);
    EXPECT_EQ(scalar_int(given_file.openGroup("run_record/provenance"), "threads"), 3);
    const H5::H5File defaulted_file((root_ / "defaulted.h5").string(), H5F_ACC_RDONLY);
    EXPECT_EQ(scalar_int(defaulted_file.openGroup("run_record/provenance"), "threads"),
              static_cast<std::int64_t>(nts::hardware_thread_count()));
}

TEST_F(UrusEndToEnd, MalformedThreadsOptionIsAUsageErrorWithExitStatus1AndNoOutput) {
    const std::string quoted_input = shell_quote(write_case("valid"));
    const std::array<std::string, 12> option_lines{
        "-o out.h5 --threads",               // no value
        "-o out.h5 --threads 0",             // below 1
        "-o out.h5 --threads 4097",          // above 4096
        "-o out.h5 --threads +3",            // sign
        "-o out.h5 --threads 3x",            // trailing text
        "-o out.h5 --threads ''",            // empty
        "-o out.h5 --threads -1",            // negative
        "-o out.h5 --threads 2 --threads 2", // repeated
        "-o out.h5 --verbose",               // unknown extra argument
        "-o out.h5 --progress",              // no value
        "-o out.h5 --progress a --progress b",
        "-o out.h5 --progress ''",
    };
    for (std::size_t n = 0; n < option_lines.size(); ++n) {
        SCOPED_TRACE(option_lines[n]);
        const RunResult run =
            run_urus(quoted_input + " " + option_lines[n], std::format("threads_{}", n));
        EXPECT_EQ(run.status, status_usage_or_write) << run.err;
        EXPECT_FALSE(run.err.empty());
        EXPECT_TRUE(run.out.empty());
        EXPECT_FALSE(fs::exists(root_ / "out.h5"));
    }
}

} // namespace
} // namespace nts::test
