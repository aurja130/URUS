// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/problem.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "library_fixture.hpp"
#include "problem_fixture.hpp"
#include "problem_test_support.hpp"

namespace {

using nts::BoundaryKind;
using nts::Face;
using nts::face_name;
using nts::InputDocument;
using nts::KernelChoice;
using nts::load_problem;
using nts::Problem;
using nts::TransverseLeakage;
using nts::WielandtShiftRule;
using nts::test::all_text;
using nts::test::expect_one;
using nts::test::FixtureDataset;
using nts::test::FixtureGroup;
using nts::test::FixtureSet;
using nts::test::FixtureType;
using nts::test::float64_array;
using nts::test::float64_scalar;
using nts::test::has_diagnostic;
using nts::test::has_entry_diagnostic;
using nts::test::integer_scalar;
using nts::test::make_valid_problem;
using nts::test::ProblemTest;
using nts::test::string_array;
using nts::test::string_scalar;

// ----- The valid problem of problem_fixture.hpp, restated from contract §3 to §8 -------------

// Boundary albedos per kind (contract §4 table), and the `albedo` kind's values.
constexpr double reflective_albedo = 0.0;
constexpr double vacuum_albedo = 0.5;
constexpr double zero_flux_albedo = 1.0e30;
constexpr double fast_albedo = 0.3;
constexpr double thermal_albedo = 0.6;

struct FaceRow {
    Face face;
    BoundaryKind kind;
    std::array<double, 2> albedo;
};

// The six bounding faces of the valid problem.
constexpr std::array<FaceRow, 6> valid_faces{{
    {.face = Face::x_minus, .kind = BoundaryKind::vacuum, .albedo = {vacuum_albedo, vacuum_albedo}},
    {.face = Face::x_plus,
     .kind = BoundaryKind::reflective,
     .albedo = {reflective_albedo, reflective_albedo}},
    {.face = Face::y_minus,
     .kind = BoundaryKind::zero_flux,
     .albedo = {zero_flux_albedo, zero_flux_albedo}},
    {.face = Face::y_plus, .kind = BoundaryKind::albedo, .albedo = {fast_albedo, thermal_albedo}},
    {.face = Face::z_minus, .kind = BoundaryKind::vacuum, .albedo = {vacuum_albedo, vacuum_albedo}},
    {.face = Face::z_plus,
     .kind = BoundaryKind::reflective,
     .albedo = {reflective_albedo, reflective_albedo}},
}};

// Positions are row-major [z][y][x] with nx = 3, ny = 2, nz = 2: position = i + 3 j + 6 k.
// Excluded: (0, 0, 0) = 0 and (0, 0, 1) = 6. Position (2, 1, 1) = 11 is of composition 1.
constexpr std::size_t valid_node_count = 10;

// ----- Successful read (contract §1 to §8) --------------------------------------------------

TEST_F(ProblemTest, ReadsEveryFieldOfTheValidProblem) {
    const Problem loaded = accepted();
    const auto& reactor = loaded.input.reactor;

    // Documents (§2): the reactor and the operating state are in place; the others are absent.
    const auto reactor_index = static_cast<std::size_t>(InputDocument::reactor);
    const auto operating_state_index = static_cast<std::size_t>(InputDocument::operating_state);
    EXPECT_EQ(loaded.input.document_files[reactor_index], problem_file());
    EXPECT_EQ(loaded.input.document_files[operating_state_index], problem_file());
    EXPECT_TRUE(
        loaded.input.document_files[static_cast<std::size_t>(InputDocument::control_signals)]
            .empty());
    EXPECT_TRUE(
        loaded.input.document_files[static_cast<std::size_t>(InputDocument::settings)].empty());

    // Geometry (§3).
    EXPECT_EQ(reactor.width_x_cm, (std::vector<double>{10.0, 21.5, 10.0}));
    EXPECT_EQ(reactor.width_y_cm, (std::vector<double>{15.0, 15.0}));
    EXPECT_EQ(reactor.width_z_cm, (std::vector<double>{20.0, 30.0}));
    const std::vector<std::int64_t> expected_map{-1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1};
    EXPECT_EQ(reactor.composition_map, expected_map);
    EXPECT_EQ(reactor.node_count(), valid_node_count);
    const std::vector<std::size_t> expected_nodes{1, 2, 3, 4, 5, 7, 8, 9, 10, 11};
    EXPECT_EQ(reactor.node_positions, expected_nodes);
    const std::vector<std::int64_t> expected_position_nodes{-1, 0, 1, 2, 3, 4, -1, 5, 6, 7, 8, 9};
    EXPECT_EQ(reactor.position_nodes, expected_position_nodes);

    // Boundary conditions (§4), per face and per energy group, and the exterior face.
    for (const FaceRow& row : valid_faces) {
        SCOPED_TRACE(std::string(face_name(row.face)));
        const auto& condition = reactor.bounding_faces[static_cast<std::size_t>(row.face)];
        EXPECT_EQ(condition.kind, row.kind);
        for (std::size_t group = 0; group < row.albedo.size(); ++group) {
            EXPECT_DOUBLE_EQ(condition.albedo[group], row.albedo[group]) << "group " << group;
        }
    }
    EXPECT_EQ(reactor.exterior.kind, BoundaryKind::vacuum);
    for (const double albedo : reactor.exterior.albedo) {
        EXPECT_DOUBLE_EQ(albedo, vacuum_albedo);
    }

    // Library binding (§5).
    const auto& binding = loaded.input.binding;
    EXPECT_EQ(binding.library_file, library_file());
    ASSERT_EQ(binding.compositions.size(), 2U);
    EXPECT_EQ(binding.compositions[0].library_set, "test_set");
    EXPECT_EQ(binding.compositions[0].library_composition, "fuel");
    EXPECT_EQ(binding.compositions[1].library_set, "test_set");
    EXPECT_EQ(binding.compositions[1].library_composition, "reflector");
    ASSERT_EQ(loaded.compositions.size(), 2U);
    EXPECT_EQ(loaded.compositions[0].set, 0U);
    EXPECT_EQ(loaded.compositions[0].composition, 0U);
    EXPECT_EQ(loaded.compositions[1].set, 0U);
    EXPECT_EQ(loaded.compositions[1].composition, 1U);
    ASSERT_FALSE(loaded.library.composition_sets.empty());
    EXPECT_EQ(loaded.library.composition_sets.front().name, "test_set");

    // Initial state (§7): a scalar state applies to every node.
    const auto& state = loaded.input.operating_state;
    EXPECT_DOUBLE_EQ(state.thermal_power_w, 1.0e6);
    ASSERT_EQ(state.node_states.size(), valid_node_count);
    for (const auto& node : state.node_states) {
        EXPECT_DOUBLE_EQ(node.doppler_temperature_k, 700.0);
        EXPECT_DOUBLE_EQ(node.moderator_density_kg_m3, 700.0);
        EXPECT_DOUBLE_EQ(node.moderator_temperature_k, 560.0);
        EXPECT_DOUBLE_EQ(node.boron_ppm, 500.0);
    }

    // Settings (§8): no settings document, so every default.
    const auto& options = loaded.input.solver_options;
    EXPECT_FALSE(loaded.input.allow_table_clamps);
    EXPECT_EQ(options.kernel, KernelChoice::hybrid);
    EXPECT_EQ(options.transverse_leakage, TransverseLeakage::quadratic);
    EXPECT_EQ(options.wielandt_shift_rule, WielandtShiftRule::safeguarded);
    EXPECT_DOUBLE_EQ(options.kernel_switch_threshold, 0.01);
    EXPECT_DOUBLE_EQ(options.wielandt_shift, 0.04);
    EXPECT_DOUBLE_EQ(options.eigenvalue_tolerance, 5.0e-6);
    EXPECT_DOUBLE_EQ(options.fission_source_l2_tolerance, 5.0e-5);
    EXPECT_DOUBLE_EQ(options.fission_source_linf_tolerance, 5.0e-4);
    EXPECT_DOUBLE_EQ(options.inner_reduction, 0.01);
    EXPECT_EQ(options.inner_iteration_limit, 5);
    EXPECT_EQ(options.outer_iteration_limit, 1000);
    EXPECT_EQ(options.nodal_update_period, 5);
    EXPECT_DOUBLE_EQ(options.coupling_relaxation, 1.0);
    EXPECT_FALSE(options.adjoint);
}

// The working directory is not the problem's directory, so a read succeeds only when the
// relative path is resolved against the directory that holds the problem input (§5).
TEST_F(ProblemTest, ResolvesARelativeLibraryPathAgainstTheProblemDirectory) {
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.binding.library_file, library_file());
}

TEST_F(ProblemTest, ReadsAnAbsoluteLibraryPathAsWritten) {
    problem().groups["reactor"].groups["library"].attributes["path"] = library_file().string();
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.binding.library_file, library_file());
}

TEST_F(ProblemTest, IgnoresARootAttributeTheContractDoesNotName) {
    problem().attributes["comment"] = std::string{"not part of the contract"};
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.reactor.node_count(), valid_node_count);
}

// ----- Check 1: the file exists and opens as HDF5 (§10) --------------------------------------

TEST_F(ProblemTest, RejectsAMissingFile) {
    // Nothing is written: the problem input does not exist.
    const auto result = load_problem(problem_file());
    ASSERT_FALSE(result.has_value());
    expect_one(result.error(), "/", "does not exist");
    EXPECT_EQ(result.error().front().file, problem_file().string());
}

TEST_F(ProblemTest, RejectsAFileThatIsNotHdf5) {
    std::filesystem::create_directories(problem_file().parent_path());
    std::ofstream(problem_file()) << "not an HDF5 file\n";
    const auto result = load_problem(problem_file());
    ASSERT_FALSE(result.has_value());
    expect_one(result.error(), "/", "not an HDF5 file");
}

// ----- Check 2: format_version; on failure nothing else is checked (§2, §10) -----------------

// The reactor is erased as well: nothing else may be reported once the version fails.
TEST_F(ProblemTest, RejectsAMissingFormatVersion) {
    problem().attributes.erase("format_version");
    problem().groups.erase("reactor");
    expect_one(rejected(), "/@format_version", "attribute is missing");
}

TEST_F(ProblemTest, RejectsAFormatVersionThatIsNotAnInteger) {
    problem().attributes["format_version"] = std::string{"2"};
    problem().groups.erase("reactor");
    expect_one(rejected(), "/@format_version", "attribute is not an integer");
}

TEST_F(ProblemTest, RejectsAnUnsupportedFormatVersion) {
    problem().attributes["format_version"] = std::int64_t{1};
    problem().groups.erase("reactor");
    expect_one(rejected(), "/@format_version",
               "format version 1 is not supported; this engine reads version 3");
}

// ----- Check 3: root members (§2) and unknown members (§1, §10) ------------------------------

TEST_F(ProblemTest, RejectsAnUnknownRootGroup) {
    problem().groups["extra"] = FixtureGroup{};
    expect_one(rejected(), "/extra", "not a member of the problem input contract");
}

TEST_F(ProblemTest, RejectsAnUnknownRootDataset) {
    problem().datasets["extra"] = integer_scalar(1);
    expect_one(rejected(), "/extra", "not a member of the problem input contract");
}

TEST_F(ProblemTest, RejectsAMissingRequiredDocument) {
    for (const std::string document : {"reactor", "operating_state"}) {
        SCOPED_TRACE(document);
        problem() = make_valid_problem("library.h5");
        problem().groups.erase(document);
        EXPECT_TRUE(has_diagnostic(rejected(), "/" + document, "document is missing"));
    }
}

TEST_F(ProblemTest, ReportsAMissingDocumentBeforeTheGeometry) {
    // §10 item 3 (root members) precedes item 4 (geometry): the missing document is reported first.
    problem().groups["reactor"].groups["geometry"].datasets["width_x"].numbers[1] = -1.0;
    problem().groups.erase("operating_state");
    const auto diagnostics = rejected();
    ASSERT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_EQ(diagnostics[0].location, "/operating_state");
    EXPECT_EQ(diagnostics[0].message, "document is missing");
    EXPECT_EQ(diagnostics[1].location, "/reactor/geometry/width_x");
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/geometry/width_x", "index 1",
                                     "width -1 cm is not finite and positive"));
}

TEST_F(ProblemTest, ReportsARootMemberOfTheWrongKind) {
    // §2: a document member must be a group or an external link.
    problem().groups.erase("reactor");
    problem().datasets["reactor"] = integer_scalar(1);
    EXPECT_TRUE(has_diagnostic(rejected(), "/reactor", "not a group or an external link"));
}

TEST_F(ProblemTest, RejectsADocumentWhoseKindIsWrong) {
    // §2: the `document` attribute names the member the document is read as.
    problem().groups["operating_state"].attributes["document"] = std::string{"settings"};
    expect_one(rejected(), "/operating_state@document",
               "document kind 'settings' is not 'operating_state'");
}

TEST_F(ProblemTest, RejectsADocumentWhoseFormatVersionIsUnsupported) {
    // §2: a document is not read further when its format_version is wrong.
    problem().groups["reactor"].attributes["format_version"] = std::int64_t{1};
    expect_one(rejected(), "/reactor@format_version",
               "format version 1 is not supported; this engine reads version 3");
}

// ----- Collection: every failure is reported, in contract §10 order -------------------------

TEST_F(ProblemTest, ReportsTheDefectsOfThreeSectionsInContractOrder) {
    // Geometry (§3): width_x[1] is not positive.
    problem().groups["reactor"].groups["geometry"].datasets["width_x"].numbers[1] = -1.0;
    // Operating state (§7): boron is not non-negative. Checked after the settings (§10 item 11).
    problem().groups["operating_state"].datasets["boron"] = float64_scalar(-1.0, "ppm");
    // Settings (§8): an unknown kernel.
    FixtureGroup& settings = problem().groups["settings"];
    settings.attributes["document"] = std::string{"settings"};
    settings.attributes["format_version"] = std::int64_t{3};
    settings.datasets["kernel"] = string_scalar("bogus");

    const auto diagnostics = rejected();
    ASSERT_EQ(diagnostics.size(), 3U) << all_text(diagnostics);
    EXPECT_EQ(diagnostics[0].location, "/reactor/geometry/width_x");
    EXPECT_EQ(diagnostics[1].location, "/settings/kernel");
    EXPECT_EQ(diagnostics[2].location, "/operating_state/boron");
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/geometry/width_x", "index 1",
                                     "width -1 cm is not finite and positive"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/operating_state/boron", "-1 ppm"));
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/kernel", "unknown kernel 'bogus'"));
}

TEST_F(ProblemTest, RejectsAnUnknownTransverseLeakageWithItsLocation) {
    FixtureGroup& settings = problem().groups["settings"];
    settings.attributes["document"] = std::string{"settings"};
    settings.attributes["format_version"] = std::int64_t{3};
    settings.datasets["transverse_leakage"] = string_scalar("magic");

    const auto diagnostics = rejected();
    ASSERT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_EQ(diagnostics[0].location, "/settings/transverse_leakage");
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/transverse_leakage",
                               "unknown transverse_leakage 'magic'"));
}

TEST_F(ProblemTest, RejectsAnUnknownWielandtShiftRuleWithItsLocation) {
    FixtureGroup& settings = problem().groups["settings"];
    settings.attributes["document"] = std::string{"settings"};
    settings.attributes["format_version"] = std::int64_t{3};
    settings.datasets["wielandt_shift_rule"] = string_scalar("magic");

    const auto diagnostics = rejected();
    ASSERT_EQ(diagnostics.size(), 1U) << all_text(diagnostics);
    EXPECT_EQ(diagnostics[0].location, "/settings/wielandt_shift_rule");
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/wielandt_shift_rule",
                               "unknown wielandt_shift_rule 'magic'"));
}

// ----- Check 15: poison data of the composition sets (§8, §10 item 15)
// ----------------------------

// The valid problem on the version 2 library, whose composition sets hold the poison quantities.
class PoisonDataTest : public ProblemTest {
protected:
    void SetUp() override { library() = nts::test::make_valid_v2_fixture(); }

    void set_poison(std::string_view option) {
        set_option("xenon_samarium", nts::test::string_scalar(std::string(option)));
    }

    void set_densities() {
        operating_state().datasets["xenon_density"] = float64_scalar(1.0e15, "cm^-3");
        operating_state().datasets["samarium_density"] = float64_scalar(2.0e14, "cm^-3");
    }
};

TEST_F(PoisonDataTest, AcceptsEquilibriumWithEveryPoisonQuantity) {
    set_poison("equilibrium");
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.xenon_samarium, nts::PoisonOption::equilibrium);
}

TEST_F(PoisonDataTest, AcceptsInputWithItsDensitiesAndEveryPoisonQuantity) {
    set_poison("input");
    set_densities();
    const Problem loaded = accepted();
    EXPECT_EQ(loaded.input.xenon_samarium, nts::PoisonOption::input);
}

TEST_F(PoisonDataTest, DoesNotCheckPoisonQuantitiesWithoutAPoisonOption) {
    library().sets.front().quantities.erase("sigma_a_Xe135");
    accepted();
}

TEST_F(PoisonDataTest, ReportsEachMissingEquilibriumQuantityOfTheSet) {
    library().sets.front().quantities.erase("sigma_a_Xe135");
    library().sets.front().quantities.erase("Sigma_f2");
    set_poison("equilibrium");
    const auto diagnostics = rejected();
    EXPECT_EQ(diagnostics.size(), 2U) << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/xenon_samarium",
                               "composition set 'test_set' lacks sigma_a_Xe135, needed with "
                               "xenon_samarium equilibrium"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/xenon_samarium",
                               "composition set 'test_set' lacks Sigma_f2, needed with "
                               "xenon_samarium equilibrium"))
        << all_text(diagnostics);
}

TEST_F(PoisonDataTest, InputNeedsOnlyTheXenonAndSamariumQuantities) {
    library().sets.front().quantities.erase("Sigma_f1");
    library().sets.front().quantities.erase("fission_yield");
    set_poison("input");
    set_densities();
    accepted();
}

TEST_F(PoisonDataTest, ReportsAMissingSamariumQuantityOfTheInputOption) {
    library().sets.front().quantities.erase("sigma_a_Sm149");
    set_poison("input");
    set_densities();
    expect_one(rejected(), "/settings/xenon_samarium",
               "composition set 'test_set' lacks sigma_a_Sm149, needed with xenon_samarium input");
}

// One quantity that the option needs and test_set lacks: with equilibrium all five of §8, with
// input the xenon and samarium ones.
struct MissingQuantityCase {
    std::string_view option;
    std::string_view quantity;
};

class MissingPoisonQuantityTest : public PoisonDataTest,
                                  public testing::WithParamInterface<MissingQuantityCase> {};

// Each quantity the option needs is reported once, for the one set the input compositions bind.
TEST_P(MissingPoisonQuantityTest, ReportsEachMissingQuantityOfEachOption) {
    const MissingQuantityCase param = GetParam();
    library().sets.front().quantities.erase(std::string(param.quantity));
    set_poison(param.option);
    if (param.option == "input") {
        set_densities();
    }
    expect_one(rejected(), "/settings/xenon_samarium",
               std::format("composition set 'test_set' lacks {}, needed with xenon_samarium {}",
                           param.quantity, param.option));
}

constexpr std::array missing_quantity_cases{
    MissingQuantityCase{.option = "equilibrium", .quantity = "sigma_a_Xe135"},
    MissingQuantityCase{.option = "equilibrium", .quantity = "sigma_a_Sm149"},
    MissingQuantityCase{.option = "equilibrium", .quantity = "Sigma_f1"},
    MissingQuantityCase{.option = "equilibrium", .quantity = "Sigma_f2"},
    MissingQuantityCase{.option = "equilibrium", .quantity = "fission_yield"},
    MissingQuantityCase{.option = "input", .quantity = "sigma_a_Xe135"},
    MissingQuantityCase{.option = "input", .quantity = "sigma_a_Sm149"},
};

INSTANTIATE_TEST_SUITE_P(PoisonQuantities, MissingPoisonQuantityTest,
                         testing::ValuesIn(missing_quantity_cases),
                         [](const testing::TestParamInfo<MissingQuantityCase>& case_info) {
                             return std::format("{}_{}", case_info.param.option,
                                                case_info.param.quantity);
                         });

// Both input compositions bind test_set, which lacks fission_yield: the set is reported once.
TEST_F(PoisonDataTest, ReportsASetOnceWhenTwoCompositionsBindIt) {
    library().sets.front().quantities.erase("fission_yield");
    set_poison("equilibrium");
    expect_one(rejected(), "/settings/xenon_samarium",
               "composition set 'test_set' lacks fission_yield, needed with xenon_samarium "
               "equilibrium");
}

// A set bound only as a rodded composition (§6a). Input composition 2 is ("rod_set", "fuel"), a
// copy of test_set without `missing`, that no node is made of: the rod bank rods the fuel
// (composition 0) into it, in a zone of `zone_length` cm.
class RoddedPoisonDataTest : public PoisonDataTest {
protected:
    void bind_rodded_set(std::string_view missing, double zone_length = 30.0) {
        FixtureSet rod = library().sets.front();
        rod.name = "rod_set";
        rod.quantities.erase(std::string(missing));
        library().sets.push_back(std::move(rod));
        FixtureGroup& compositions = reactor().groups["compositions"];
        compositions.datasets["library_set"] = string_array({"test_set", "test_set", "rod_set"});
        compositions.datasets["library_composition"] = string_array({"fuel", "reflector", "fuel"});
        add_rod_bank({2.0, -1.0, -1.0}, zone_length);
    }

    // One rod bank at assembly position (1, 0) with one zone, its rodded composition row `row`
    // (§6a), standing at 10 steps.
    void add_rod_bank(std::vector<double> row, double zone_length) {
        FixtureGroup bank;
        bank.datasets["name"] = string_scalar("AIC");
        FixtureDataset positions;
        positions.type = FixtureType::int64;
        positions.shape = {1, 2};
        positions.numbers = {1.0, 0.0};
        bank.datasets["assembly_positions"] = std::move(positions);
        bank.datasets["step_length"] = float64_scalar(1.5, "cm");
        bank.datasets["tip_elevation_at_step_zero"] = float64_scalar(20.0, "cm");
        bank.datasets["maximum_step"] = float64_scalar(200.0, "1");
        bank.datasets["zone_length"] = float64_array({zone_length}, {1}, "cm");
        FixtureDataset rodded;
        rodded.type = FixtureType::int64;
        rodded.shape = {std::size_t{1}, row.size()};
        rodded.numbers = std::move(row);
        bank.datasets["rodded_composition"] = std::move(rodded);
        reactor().groups["rod_banks"].groups["0"] = std::move(bank);
        control_signals().datasets["rod_bank_position"] = float64_array({10.0}, {1}, "1");
    }
};

TEST_F(RoddedPoisonDataTest, ReportsASetBoundOnlyThroughARoddedComposition) {
    bind_rodded_set("sigma_a_Sm149");
    set_poison("equilibrium");
    expect_one(rejected(), "/settings/xenon_samarium",
               "composition set 'rod_set' lacks sigma_a_Sm149, needed with xenon_samarium "
               "equilibrium");
}

// Item 15 applies whatever the rod banks are: a bank with a non-positive zone is rejected, and the
// rodded set is still checked.
TEST_F(RoddedPoisonDataTest, ReportsARoddedSetWhateverTheRodBanksAre) {
    bind_rodded_set("sigma_a_Xe135", 0.0);
    set_poison("equilibrium");
    const auto diagnostics = rejected();
    EXPECT_TRUE(has_entry_diagnostic(diagnostics, "/reactor/rod_banks/0/zone_length",
                                     "rod bank 0 zone 0", "0 cm is not finite and positive"))
        << all_text(diagnostics);
    EXPECT_TRUE(has_diagnostic(diagnostics, "/settings/xenon_samarium",
                               "composition set 'rod_set' lacks sigma_a_Xe135, needed with "
                               "xenon_samarium equilibrium"))
        << all_text(diagnostics);
}

} // namespace
