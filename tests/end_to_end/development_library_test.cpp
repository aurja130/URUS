// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The development library, read by the engine as nodal library format version 2 (contract
// §3.3, §3.5, §3.6). Always built; its tests run only when NTS_DEVELOPMENT_LIBRARY names the
// library's file.

#include "nts/common/diagnostic.hpp"
#include "nts/io/nodal_library.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <expected>
#include <numeric>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace {

std::string all_text(const nts::Diagnostics& diagnostics) {
    std::string text;
    for (const auto& diagnostic : diagnostics) {
        text += nts::to_string(diagnostic) + "\n";
    }
    return text;
}

// Returns the value of an optional that the caller has already checked with ASSERT_TRUE. The
// explicit check keeps clang-tidy's unchecked-optional-access rule satisfied; abort is unreachable.
template <class T> [[nodiscard]] const T& checked(const std::optional<T>& opt) {
    if (!opt.has_value()) {
        std::abort();
    }
    return *opt;
}

// Read once for all tests.
const std::expected<nts::NodalLibrary, nts::Diagnostics>& development_library() {
    static const auto library = nts::read_nodal_library(NTS_DEVELOPMENT_LIBRARY);
    return library;
}

TEST(DevelopmentLibrary, ReadsAsFormatVersion2WithDecayGroups) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    EXPECT_EQ(read->format_version, 2);
    ASSERT_EQ(read->composition_sets.size(), 1U);
    ASSERT_TRUE(read->decay_heat.has_value());
    ASSERT_TRUE(read->decay_chains.has_value());
}

TEST(DevelopmentLibrary, CarriesEveryVersion2Quantity) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    const nts::CompositionSet& set = read->composition_sets.front();
    // The nine version 2 quantities of contract §3.3, named here rather than taken from the specs.
    constexpr std::array<std::string_view, 9> names{
        "beta_effective",         "corner_discontinuity_factor",
        "form_function",          "detector_cross_section",
        "detector_form_function", "sigma_a_Xe135",
        "sigma_a_Sm149",          "fission_yield",
        "decay_heat_fraction"};
    const auto specs = nts::quantity_specs();
    for (const std::string_view name : names) {
        const auto spec =
            std::ranges::find_if(specs, [name](const auto& s) { return s.name == name; });
        ASSERT_NE(spec, specs.end()) << name;
        const nts::QuantityTable* table = set.find(spec->quantity);
        ASSERT_NE(table, nullptr) << name;
        EXPECT_FALSE(table->value.empty()) << name;
    }
}

TEST(DevelopmentLibrary, DecayHeatFractionsHaveOneComponentPerDecayHeatGroup) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    ASSERT_TRUE(read->decay_heat.has_value());
    const nts::QuantityTable* fraction =
        read->composition_sets.front().find(nts::Quantity::decay_heat_fraction);
    ASSERT_NE(fraction, nullptr);
    EXPECT_EQ(fraction->components, checked(read->decay_heat).decay_constant.size());
}

TEST(DevelopmentLibrary, HoldsTheBeavrsAssembliesSetWithItsAxes) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    const nts::CompositionSet& set = read->composition_sets.front();
    EXPECT_EQ(set.name, "beavrs_assemblies");
    // The 13 eight-fold symmetric run compositions and one rotated composition per BEAVRS
    // orientation of C31-06 and C31-15 (library contract §7.5).
    const std::vector<std::string> compositions{
        "A16",      "A16-AIC",  "A16-B4C",  "B24",     "B24-12",  "B24-16",  "B24-AIC",
        "B24-B4C",  "C31",      "C31-06E",  "C31-06N", "C31-06S", "C31-06W", "C31-15NE",
        "C31-15NW", "C31-15SE", "C31-15SW", "C31-16",  "C31-20",  "C31-AIC", "C31-B4C"};
    EXPECT_EQ(set.composition_names, compositions);
    EXPECT_EQ(set.composition_count(), 21U);
    ASSERT_EQ(set.axes.size(), 4U);
    const std::array<std::string_view, 4> names{"fuel_temperature", "moderator_density",
                                                "moderator_temperature", "boron"};
    const std::array<std::size_t, 4> lengths{4, 8, 6, 6};
    for (std::size_t a = 0; a < 4; ++a) {
        EXPECT_EQ(nts::state_axis_name(set.axes[a].axis), names[a]);
        EXPECT_EQ(set.axes[a].points.size(), lengths[a]) << names[a];
    }
    EXPECT_EQ(set.state_count, 1152U);
}

TEST(DevelopmentLibrary, EveryEntryIsValid) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    const nts::CompositionSet& set = read->composition_sets.front();
    ASSERT_EQ(set.valid.size(), set.composition_count() * set.state_count);
    std::size_t invalid = 0;
    std::string first_invalid;
    for (std::size_t i = 0; i < set.valid.size(); ++i) {
        if (set.valid[i] == 1) {
            continue;
        }
        ++invalid;
        if (invalid <= 5) {
            first_invalid += nts::describe_entry(set, i / set.state_count, i % set.state_count);
            first_invalid += "\n";
        }
    }
    EXPECT_EQ(invalid, 0U) << "first invalid entries:\n" << first_invalid;
}

TEST(DevelopmentLibrary, EveryCompositionIsUsable) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    const nts::CompositionSet& set = read->composition_sets.front();
    std::vector<std::size_t> compositions(set.composition_count());
    std::ranges::iota(compositions, std::size_t{0});
    const nts::Diagnostics diagnostics = nts::check_compositions_usable(*read, set, compositions);
    EXPECT_TRUE(diagnostics.empty()) << all_text(diagnostics);
}

TEST(DevelopmentLibrary, DecayHeatGroupsAreTheTwoFissionableNuclides) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    ASSERT_TRUE(read->decay_heat.has_value());
    const nts::DecayHeatGroups& heat = checked(read->decay_heat);
    ASSERT_EQ(heat.decay_constant.size(), 46U);
    ASSERT_EQ(heat.nuclide.size(), 46U);
    for (std::size_t g = 0; g < 46; ++g) {
        EXPECT_EQ(heat.nuclide[g], g < 23 ? "U-235" : "U-238") << "decay-heat group " << g;
    }
}

TEST(DevelopmentLibrary, DecayChainConstantsArePositive) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    ASSERT_TRUE(read->decay_chains.has_value());
    for (const double constant : checked(read->decay_chains).decay_constant) {
        EXPECT_GT(constant, 0.0);
    }
}

TEST(DevelopmentLibrary, FormFunctionIsA17By17PinGridOfTwoGroups) {
    const auto& read = development_library();
    ASSERT_TRUE(read.has_value()) << all_text(read.error());
    const nts::CompositionSet& set = read->composition_sets.front();
    const nts::QuantityTable* form = set.find(nts::Quantity::form_function);
    ASSERT_NE(form, nullptr);
    EXPECT_EQ(form->extra, (std::vector<std::size_t>{17, 17, 2}));
}

} // namespace
