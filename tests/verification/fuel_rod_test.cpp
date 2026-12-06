// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <gtest/gtest.h>

#include <charconv>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <vector>

namespace nts::test {
namespace {

namespace th = nts::th;

// Reference table row key: (case, quantity, index).
using Key = std::tuple<std::string, std::string, std::size_t>;

class Reference {
public:
    void add(const std::string& case_name, const std::string& quantity, std::size_t index,
             double value) {
        cases_.insert(case_name);
        values_[Key{case_name, quantity, index}] = value;
    }

    [[nodiscard]]
    double value(const std::string& case_name, const std::string& quantity,
                 std::size_t index = 0) const {
        const auto it = values_.find(Key{case_name, quantity, index});
        if (it == values_.end()) {
            throw std::runtime_error("reference value missing: " + case_name + "." + quantity);
        }
        return it->second;
    }

    [[nodiscard]]
    double value_or(const std::string& case_name, const std::string& quantity, double fallback,
                    std::size_t index = 0) const {
        const auto it = values_.find(Key{case_name, quantity, index});
        return it == values_.end() ? fallback : it->second;
    }

    // All cases with the prefix; the family must hold exactly `expected` cases.
    [[nodiscard]]
    std::vector<std::string> family(const std::string& prefix, std::size_t expected) const {
        std::vector<std::string> names;
        for (const auto& name : cases_) {
            if (name.starts_with(prefix)) {
                names.push_back(name);
            }
        }
        if (names.size() != expected) {
            throw std::runtime_error("reference family " + prefix + " has " +
                                     std::to_string(names.size()) + " cases, expected " +
                                     std::to_string(expected));
        }
        return names;
    }

private:
    std::map<Key, double> values_;
    std::set<std::string> cases_;
};

std::vector<std::string> split_fields(std::string_view line) {
    std::vector<std::string> fields;
    while (true) {
        const std::size_t pos = line.find(',');
        fields.emplace_back(line.substr(0, pos));
        if (pos == std::string_view::npos) {
            break;
        }
        line.remove_prefix(pos + 1);
    }
    return fields;
}

double parse_double(const std::string& text) {
    double value = 0.0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if ((ec != std::errc{}) || (ptr != last)) {
        throw std::runtime_error("bad number in reference: " + text);
    }
    return value;
}

std::size_t parse_index(const std::string& text) {
    std::size_t value = 0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if ((ec != std::errc{}) || (ptr != last)) {
        throw std::runtime_error("bad index in reference: " + text);
    }
    return value;
}

Reference load_reference() {
    std::ifstream in(NTS_FUEL_ROD_REFERENCE);
    if (!in) {
        throw std::runtime_error(std::string("cannot open ") + NTS_FUEL_ROD_REFERENCE);
    }
    std::string line;
    if (!std::getline(in, line) || (line != "case,quantity,index,value")) {
        throw std::runtime_error("unexpected header in fuel rod reference");
    }
    Reference ref;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> fields = split_fields(line);
        if (fields.size() != 4) {
            throw std::runtime_error("malformed row in fuel rod reference: " + line);
        }
        ref.add(fields[0], fields[1], parse_index(fields[2]), parse_double(fields[3]));
    }
    return ref;
}

const Reference& reference() {
    static const Reference ref = load_reference();
    return ref;
}

void expect_relative(double actual, double expected, double tolerance, const std::string& what) {
    if (expected == 0.0) {
        EXPECT_NEAR(actual, expected, 1e-12) << what;
    } else {
        EXPECT_NEAR(actual, expected, tolerance * std::abs(expected)) << what;
    }
}

std::size_t count_of(const Reference& ref, const std::string& case_name,
                     const std::string& quantity) {
    return static_cast<std::size_t>(std::llround(ref.value(case_name, quantity)));
}

th::GasMixture gas_fractions(const Reference& ref, const std::string& case_name) {
    th::GasMixture fractions{};
    for (std::size_t i = 0; i < th::gas_species_count; ++i) {
        fractions[i] = ref.value_or(case_name, "gas_mole_fraction", 0.0, i);
    }
    return fractions;
}

th::FuelRodDescription rod_of(const Reference& ref, const std::string& c) {
    return th::FuelRodDescription{
        .pellet_radius_m = ref.value(c, "pellet_radius_m"),
        .clad_inner_radius_m = ref.value(c, "clad_inner_radius_m"),
        .clad_outer_radius_m = ref.value(c, "clad_outer_radius_m"),
        .pellet_rings = count_of(ref, c, "pellet_rings"),
        .clad_rings = count_of(ref, c, "clad_rings"),
        .fuel_model = ref.value(c, "fuel_model") == 1.0 ? th::FuelConductivityModel::fink
                                                        : th::FuelConductivityModel::constant,
        .fuel_conductivity_w_per_m_k = ref.value_or(c, "fuel_conductivity_w_per_m_k", 0.0),
        .porosity = ref.value_or(c, "porosity", 0.0),
        .clad_model = ref.value(c, "clad_model") == 1.0 ? th::CladConductivityModel::matpro
                                                        : th::CladConductivityModel::constant,
        .clad_conductivity_w_per_m_k = ref.value_or(c, "clad_conductivity_w_per_m_k", 0.0),
        .gap_model = ref.value(c, "gap_model") == 1.0 ? th::GapModel::gas : th::GapModel::constant,
        .gap_conductance_w_per_m2_k = ref.value_or(c, "gap_conductance_w_per_m2_k", 0.0),
        .gas =
            th::GasGap{
                .mole_fraction = gas_fractions(ref, c),
                .gap_width_m = ref.value_or(c, "gap_width_m", 0.0),
                .fuel_emissivity = ref.value_or(c, "fuel_emissivity", 0.8),
                .clad_emissivity = ref.value_or(c, "clad_emissivity", 0.9),
            },
    };
}

th::FuelRodSolution solve_case(const Reference& ref, const std::string& c) {
    const th::FuelRodBoundary boundary{
        .linear_power_w_per_m = ref.value(c, "linear_power_w_per_m"),
        .bulk_temperature_k = ref.value(c, "bulk_temperature_k"),
        .wall_htc_w_per_m2_k = ref.value(c, "wall_htc_w_per_m2_k"),
    };
    const th::FuelRodSolveOptions options{
        .temperature_tolerance_k = 1e-9,
        .max_iterations = 200,
        .doppler_weight = ref.value(c, "doppler_weight"),
        .start_temperatures_k = {},
    };
    const auto result = th::solve_fuel_rod(rod_of(ref, c), boundary, options);
    if (!result) {
        throw std::runtime_error(c + ": " + result.error().message);
    }
    // Convergence state of every rod case (iterations, last largest node change in K).
    ::testing::Test::RecordProperty(c + "_iterations", std::to_string(result->iterations));
    ::testing::Test::RecordProperty(c + "_last_change_k",
                                    std::format("{:.3e}", result->last_temperature_change_k));
    ::testing::Test::RecordProperty(c + "_gap_bisections", std::to_string(result->gap_bisections));
    return *result;
}

void expect_continuum_temperatures(const Reference& ref, const std::string& c,
                                   const th::FuelRodSolution& s, double tolerance) {
    EXPECT_NEAR(s.centreline_temperature_k, ref.value(c, "centreline_temperature_k"), tolerance)
        << c;
    EXPECT_NEAR(s.pellet_surface_temperature_k, ref.value(c, "pellet_surface_temperature_k"),
                tolerance)
        << c;
    EXPECT_NEAR(s.clad_inner_temperature_k, ref.value(c, "clad_inner_temperature_k"), tolerance)
        << c;
    EXPECT_NEAR(s.clad_outer_temperature_k, ref.value(c, "clad_outer_temperature_k"), tolerance)
        << c;
    EXPECT_NEAR(s.pellet_average_temperature_k, ref.value(c, "pellet_average_temperature_k"),
                tolerance)
        << c;
    EXPECT_NEAR(s.doppler_temperature_k, ref.value(c, "doppler_temperature_k"), tolerance) << c;
}

// Wall heat carries the whole rod power (TM §14.8 balance).
void expect_wall_carries_power(const Reference& ref, const std::string& c,
                               const th::FuelRodSolution& s) {
    expect_relative(s.wall_linear_heat_w_per_m, ref.value(c, "linear_power_w_per_m"), 1e-12,
                    c + " wall heat");
}

// Observed order log2(e_N / e_2N) between successive refinements must be 2 within 0.1.
void expect_second_order(const std::vector<double>& errors, const std::string& what) {
    for (std::size_t i = 0; i + 1 < errors.size(); ++i) {
        ASSERT_GT(errors[i], 0.0) << what;
        ASSERT_GT(errors[i + 1], 0.0) << what;
        EXPECT_NEAR(std::log2(errors[i] / errors[i + 1]), 2.0, 0.1) << what << " refinement " << i;
    }
}

TEST(FuelRodReference, ConstantConductivityRodsMatchTheContinuumSolution) {
    const Reference& ref = reference();
    for (const std::size_t n_f : {1U, 2U, 5U, 10U}) {
        for (const std::size_t n_c : {1U, 3U}) {
            const std::string c = "const_f" + std::to_string(n_f) + "_c" + std::to_string(n_c);
            const th::FuelRodSolution s = solve_case(ref, c);
            expect_continuum_temperatures(ref, c, s, 1e-9);
            expect_wall_carries_power(ref, c, s);
        }
    }
}

TEST(FuelRodReference, FinkFuelConvergesSecondOrderInPelletRings) {
    const Reference& ref = reference();
    std::vector<double> errors;
    for (const std::size_t n_f : {5U, 10U, 20U, 40U}) {
        const std::string c = "fink_f" + std::to_string(n_f);
        const th::FuelRodSolution s = solve_case(ref, c);
        errors.push_back(
            std::abs(s.centreline_temperature_k - ref.value(c, "centreline_temperature_k")));
        EXPECT_NEAR(s.pellet_surface_temperature_k, ref.value(c, "pellet_surface_temperature_k"),
                    1e-9)
            << c;
        expect_wall_carries_power(ref, c, s);
    }
    expect_second_order(errors, "fink centreline");
    // errors[2] is the 20-ring case.
    EXPECT_LE(errors[2], 0.01);
}

TEST(FuelRodReference, MatproCladdingConvergesSecondOrderInCladRings) {
    const Reference& ref = reference();
    std::vector<double> errors;
    for (const std::size_t n_c : {2U, 4U, 8U, 16U}) {
        const std::string c = "matpro_c" + std::to_string(n_c);
        const th::FuelRodSolution s = solve_case(ref, c);
        errors.push_back(
            std::abs(s.clad_inner_temperature_k - ref.value(c, "clad_inner_temperature_k")));
        expect_wall_carries_power(ref, c, s);
    }
    expect_second_order(errors, "matpro clad inner");
}

TEST(FuelRodReference, GasGapRodsMatchTheReference) {
    const Reference& ref = reference();
    for (const std::string c : {"gasrod_he_f3_c2", "gasrod_xe_f3_c2", "gasrod_hexe_f3_c2"}) {
        const th::FuelRodSolution s = solve_case(ref, c);
        EXPECT_NEAR(s.centreline_temperature_k, ref.value(c, "centreline_temperature_k"), 1e-7)
            << c;
        EXPECT_NEAR(s.pellet_surface_temperature_k, ref.value(c, "pellet_surface_temperature_k"),
                    1e-7)
            << c;
        EXPECT_NEAR(s.clad_inner_temperature_k, ref.value(c, "clad_inner_temperature_k"), 1e-7)
            << c;
        // The gap conductance is a function of the converged gap temperatures; 1e-7 relative
        // follows from the 1e-7 K temperature agreement.
        expect_relative(s.gap_conductance_w_per_m2_k,
                        ref.value(c, "gap_conductance_w_per_m2_k_result"), 1e-7, c + " h_gap");
        expect_wall_carries_power(ref, c, s);
    }
}

TEST(FuelRodReference, UO2ConductivityMatchesFinkAndFlagsTheClamp) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("uo2_", 9)) {
        const auto result =
            th::uo2_conductivity(ref.value(c, "temperature_k"), ref.value(c, "porosity"));
        ASSERT_TRUE(result.has_value()) << c;
        expect_relative(result->conductivity_w_per_m_k, ref.value(c, "conductivity_w_per_m_k"),
                        1e-12, c);
        EXPECT_EQ(result->clamped, ref.value(c, "clamped") == 1.0) << c;
    }
}

TEST(FuelRodReference, ZircaloyConductivityMatchesMatproAndFlagsTheClamp) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("zircaloy_", 10)) {
        const th::ConductivityResult result =
            th::zircaloy_conductivity(ref.value(c, "temperature_k"));
        expect_relative(result.conductivity_w_per_m_k, ref.value(c, "conductivity_w_per_m_k"),
                        1e-12, c);
        EXPECT_EQ(result.clamped, ref.value(c, "clamped") == 1.0) << c;
    }
}

TEST(FuelRodReference, TheoreticalDensityMatchesKolev) {
    const Reference& ref = reference();
    const auto names = ref.family("theoretical_density", 1);
    expect_relative(th::uo2_theoretical_density_kg_per_m3(),
                    ref.value(names[0], "density_kg_per_m3"), 1e-12, names[0]);
}

TEST(FuelRodReference, BeavrsPelletPorosityMatchesReference) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("density_", 3)) {
        const auto porosity = th::porosity_from_density(ref.value(c, "pellet_density_kg_per_m3"));
        ASSERT_TRUE(porosity.has_value()) << c;
        expect_relative(*porosity, ref.value(c, "porosity"), 1e-12, c);
    }
}

TEST(FuelRodReference, GasMixtureConductivityMatchesReference) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("gasmix_", 4)) {
        const auto k = th::gas_mixture_conductivity_w_per_m_k(gas_fractions(ref, c),
                                                              ref.value(c, "temperature_k"));
        ASSERT_TRUE(k.has_value()) << c;
        expect_relative(*k, ref.value(c, "conductivity_w_per_m_k"), 1e-12, c);
    }
}

TEST(FuelRodReference, GasGapConductanceMatchesReference) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("gasgap_", 3)) {
        const th::GasGap gas{
            .mole_fraction = gas_fractions(ref, c),
            .gap_width_m = ref.value(c, "gap_width_m"),
            .fuel_emissivity = ref.value(c, "fuel_emissivity"),
            .clad_emissivity = ref.value(c, "clad_emissivity"),
        };
        const auto h =
            th::gas_gap_conductance_w_per_m2_k(gas, ref.value(c, "pellet_surface_temperature_k"),
                                               ref.value(c, "clad_inner_temperature_k"));
        ASSERT_TRUE(h.has_value()) << c;
        expect_relative(*h, ref.value(c, "gap_conductance_w_per_m2_k"), 1e-12, c);
    }
}

TEST(FuelRodReference, NodePowerSplitMatchesReference) {
    const Reference& ref = reference();
    for (const auto& c : ref.family("split_", 3)) {
        const th::NodePower node{
            .node_power_w = ref.value(c, "node_power_w"),
            .direct_heating_fraction = ref.value(c, "direct_heating_fraction"),
            .fuel_rod_count = count_of(ref, c, "fuel_rod_count"),
            .node_height_m = ref.value(c, "node_height_m"),
        };
        const auto split = th::split_node_power(node);
        ASSERT_TRUE(split.has_value()) << c;
        expect_relative(split->linear_power_w_per_m, ref.value(c, "linear_power_w_per_m"), 1e-12,
                        c);
        expect_relative(split->direct_heat_w, ref.value(c, "direct_heat_w"), 1e-12, c);
        // TM §14.2: the rods' linear heat over the node plus the direct heat is the node power.
        const double rod_heat_w = static_cast<double>(node.fuel_rod_count) * node.node_height_m *
                                  split->linear_power_w_per_m;
        expect_relative(rod_heat_w + split->direct_heat_w, node.node_power_w, 1e-12, c + " P_T");
    }
}

} // namespace
} // namespace nts::test
