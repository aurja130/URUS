// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Coolant channel verification (milestone 2.2): the steady single-channel solve (TM §15), the
// flow split of TM Eq. (15.15) and the closures of TM §16. The reference values of
// tests/verification/coolant_channel_reference.csv come from the independent script
// tools/references/coolant_channel.py (IAPWS-IF97 and R12-08 property evaluation). Geometry,
// heat and boundary inputs are read from the same file, so this test shares no property code
// with the engine except the closures and the lattice geometry it checks.

#include "nts/th/closures.hpp"
#include "nts/th/coolant_channel.hpp"
#include "nts/th/flow_distribution.hpp"

#include <gtest/gtest.h>

#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <expected>
#include <format>
#include <fstream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace nts::test {
namespace {

namespace th = nts::th;

// Returns the value of an optional that the caller has already checked with ASSERT_TRUE. The
// explicit check keeps clang-tidy's unchecked-optional-access rule satisfied; abort is unreachable.
template <class T> [[nodiscard]] const T& checked(const std::optional<T>& opt) {
    if (!opt.has_value()) {
        std::abort();
    }
    return *opt;
}

// Tolerances fixed by the plan (§5). Relative to the reference value.
constexpr double channel_tolerance = 1e-10;  // solve: terms, totals, pressures, flow split
constexpr double enthalpy_tolerance = 1e-12; // edge enthalpy and enthalpy rise
constexpr double closure_tolerance = 1e-12;  // correlations

// Inputs of the wall and flow-split cases, as written by tools/references/coolant_channel.py.
constexpr double wall_reynolds = 4.5e5;
constexpr double wall_prandtl = 0.9;
constexpr double wall_conductivity_w_per_m_k = 0.55;
constexpr double wall_hydraulic_diameter_m = 0.01222;
constexpr double core_mass_flow_kg_per_s = 4.0 * 84.09;

using Series = std::vector<double>;
using Key = std::pair<std::string, std::string>;

[[nodiscard]] std::vector<std::string> split_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    while (true) {
        const std::size_t comma = line.find(',', start);
        const std::size_t end = (comma == std::string::npos) ? line.size() : comma;
        fields.push_back(line.substr(start, end - start));
        if (comma == std::string::npos) {
            return fields;
        }
        start = comma + 1;
    }
}

[[nodiscard]] double parse_double(const std::string& text) {
    double value = 0.0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if (ec != std::errc{} || ptr != last) {
        throw std::runtime_error("malformed number in reference CSV: " + text);
    }
    return value;
}

[[nodiscard]] std::size_t parse_index(const std::string& text) {
    std::size_t value = 0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if (ec != std::errc{} || ptr != last) {
        throw std::runtime_error("malformed index in reference CSV: " + text);
    }
    return value;
}

// Long-format values keyed by (case, quantity); the entry is the series over the index.
class Reference {
public:
    void add(const std::string& case_name, const std::string& quantity, std::size_t index,
             double value) {
        Series& series = values_[Key{case_name, quantity}];
        if (index >= series.size()) {
            series.resize(index + 1);
        }
        series[index] = value;
    }

    [[nodiscard]] bool has(const std::string& case_name, const std::string& quantity) const {
        return values_.contains(Key{case_name, quantity});
    }

    [[nodiscard]] const Series& series(const std::string& case_name,
                                       const std::string& quantity) const {
        const auto it = values_.find(Key{case_name, quantity});
        if (it == values_.end()) {
            throw std::runtime_error("reference has no " + quantity + " for " + case_name);
        }
        return it->second;
    }

    [[nodiscard]] double scalar(const std::string& case_name, const std::string& quantity) const {
        return series(case_name, quantity).at(0);
    }

private:
    std::map<Key, Series> values_;
};

[[nodiscard]] Reference load_reference() {
    std::ifstream in(NTS_COOLANT_CHANNEL_REFERENCE);
    if (!in) {
        throw std::runtime_error(std::string("cannot open ") + NTS_COOLANT_CHANNEL_REFERENCE);
    }
    std::string line;
    if (!std::getline(in, line)) {
        throw std::runtime_error("reference CSV is empty");
    }
    if (split_fields(line) != std::vector<std::string>{"case", "quantity", "index", "value"}) {
        throw std::runtime_error("reference CSV has an unexpected header");
    }
    Reference ref;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> row = split_fields(line);
        if (row.size() != 4) {
            throw std::runtime_error("reference CSV row has the wrong number of fields");
        }
        ref.add(row[0], row[1], parse_index(row[2]), parse_double(row[3]));
    }
    return ref;
}

[[nodiscard]] const Reference& reference() {
    static const Reference ref = load_reference();
    return ref;
}

template <typename T>
[[nodiscard]] T unwrap(std::expected<T, th::ChannelError> result, const std::string& what) {
    if (!result.has_value()) {
        throw std::runtime_error(what + " failed: " + result.error().message);
    }
    return std::move(result).value();
}

void expect_relative(double actual, double expected, double relative_tolerance,
                     const std::string& label) {
    EXPECT_NEAR(actual, expected, relative_tolerance * std::abs(expected)) << label;
}

// Plan §2.1 verification tolerance ε_p for the channel pressure sweep.
[[nodiscard]] th::ChannelOptions verification_channel_options() {
    th::ChannelOptions options;
    options.pressure_tolerance = 1e-12;
    return options;
}

[[nodiscard]] std::string scientific(double value) {
    return std::format("{:.3e}", value);
}

[[nodiscard]] th::ChannelDescription channel_description(const Reference& ref,
                                                         const std::string& name) {
    th::ChannelDescription description;
    description.geometry.flow_area_m2 = ref.scalar(name, "flow_area_m2");
    description.geometry.wetted_perimeter_m = ref.scalar(name, "wetted_perimeter_m");
    description.geometry.heated_perimeter_m = ref.scalar(name, "heated_perimeter_m");
    description.cell_heights_m = ref.series(name, "cell_height_m");
    description.bottom_elevation_m = ref.scalar(name, "bottom_elevation_m");
    if (ref.has(name, "grid_elevation_m")) {
        const Series& elevations = ref.series(name, "grid_elevation_m");
        const Series& coefficients = ref.series(name, "grid_loss_coefficient");
        if (elevations.size() != coefficients.size()) {
            throw std::runtime_error("reference grids are inconsistent for " + name);
        }
        for (std::size_t i = 0; i < elevations.size(); ++i) {
            description.grids.push_back(
                th::FormLoss{.elevation_m = elevations[i], .loss_coefficient = coefficients[i]});
        }
    }
    description.inlet_loss_coefficient = ref.scalar(name, "inlet_loss_coefficient");
    description.outlet_loss_coefficient = ref.scalar(name, "outlet_loss_coefficient");
    description.friction.turbulent_coefficient = ref.scalar(name, "friction_turbulent_coefficient");
    description.friction.turbulent_exponent = ref.scalar(name, "friction_turbulent_exponent");
    return description;
}

[[nodiscard]] th::ChannelHeat channel_heat(const Reference& ref, const std::string& name) {
    return th::ChannelHeat{
        .wall_heat_w = ref.series(name, "wall_heat_w"),
        .direct_heat_w = ref.series(name, "direct_heat_w"),
    };
}

[[nodiscard]] th::ChannelBoundary channel_boundary(const Reference& ref, const std::string& name) {
    return th::ChannelBoundary{
        .inlet_enthalpy_j_per_kg = ref.scalar(name, "inlet_enthalpy_j_per_kg"),
        .outlet_pressure_pa = ref.scalar(name, "outlet_pressure_pa"),
        .mass_flow_kg_per_s = ref.scalar(name, "mass_flow_kg_per_s"),
    };
}

// The lattice of the reference: channel geometry from the assembly, checked against the file.
TEST(CoolantChannelReference, LatticeGeometryMatchesReference) {
    const Reference& ref = reference();
    const th::AssemblyLattice lattice{
        .assembly_pitch_m = ref.scalar("lattice", "assembly_pitch_m"),
        .fuel_rod_count = static_cast<int>(ref.scalar("lattice", "fuel_rod_count")),
        .fuel_rod_outer_radius_m = ref.scalar("lattice", "fuel_rod_outer_radius_m"),
        .tube_count = static_cast<int>(ref.scalar("lattice", "tube_count")),
        .tube_outer_radius_m = ref.scalar("lattice", "tube_outer_radius_m"),
    };
    const th::ChannelGeometry geometry = unwrap(th::channel_geometry(lattice), "channel_geometry");
    expect_relative(geometry.flow_area_m2, ref.scalar("lattice", "flow_area_m2"),
                    enthalpy_tolerance, "flow area");
    expect_relative(geometry.wetted_perimeter_m, ref.scalar("lattice", "wetted_perimeter_m"),
                    enthalpy_tolerance, "wetted perimeter");
    expect_relative(geometry.heated_perimeter_m, ref.scalar("lattice", "heated_perimeter_m"),
                    enthalpy_tolerance, "heated perimeter");
    expect_relative(geometry.hydraulic_diameter_m(), ref.scalar("lattice", "hydraulic_diameter_m"),
                    enthalpy_tolerance, "hydraulic diameter");
}

// Case A: one heated channel with grids, at a fixed mass flow. Enthalpy rise from the input heat
// (15.8), the pressure terms (15.9) and the per-cell state of the final sweep.
TEST(CoolantChannelReference, CaseASolveMatchesReference) {
    const Reference& ref = reference();
    // Plan §5: the solve converges at the verification tolerance (1e-12), the comparison is at
    // 1e-10.
    const th::ChannelSolution sol =
        unwrap(th::solve_channel(channel_description(ref, "A"), channel_heat(ref, "A"),
                                 channel_boundary(ref, "A"), verification_channel_options()),
               "solve_channel A");
    RecordProperty("sweeps", std::to_string(sol.sweeps));
    RecordProperty("last_pressure_change_pa", scientific(sol.last_pressure_change_pa));

    const Series& wall = ref.series("A", "wall_heat_w");
    const Series& direct = ref.series("A", "direct_heat_w");
    double total_heat_w = 0.0;
    for (std::size_t k = 0; k < wall.size(); ++k) {
        total_heat_w += wall[k] + direct[k];
    }
    const double mass_flow = ref.scalar("A", "mass_flow_kg_per_s");
    expect_relative(sol.edge_enthalpy_j_per_kg.back() - sol.edge_enthalpy_j_per_kg.front(),
                    total_heat_w / mass_flow, enthalpy_tolerance, "A enthalpy rise");

    const Series& ref_edge_h = ref.series("A", "edge_enthalpy_j_per_kg");
    const Series& ref_edge_p = ref.series("A", "edge_pressure_pa");
    const double p_out = ref.scalar("A", "outlet_pressure_pa");
    ASSERT_EQ(sol.edge_enthalpy_j_per_kg.size(), ref_edge_h.size());
    for (std::size_t e = 0; e < ref_edge_h.size(); ++e) {
        expect_relative(sol.edge_enthalpy_j_per_kg[e], ref_edge_h[e], enthalpy_tolerance,
                        "A edge enthalpy " + std::to_string(e));
        expect_relative(sol.edge_pressure_pa[e] - p_out, ref_edge_p[e] - p_out, channel_tolerance,
                        "A edge pressure " + std::to_string(e));
    }

    ASSERT_EQ(sol.cells.size(), ref.series("A", "cell_pressure_pa").size());
    for (std::size_t k = 0; k < sol.cells.size(); ++k) {
        const th::ChannelCell& cell = sol.cells[k];
        const std::string at = " A cell " + std::to_string(k) + " ";
        expect_relative(cell.pressure_pa - p_out, ref.series("A", "cell_pressure_pa")[k] - p_out,
                        channel_tolerance, "pressure" + at);
        expect_relative(cell.mean_enthalpy_j_per_kg, ref.series("A", "mean_enthalpy_j_per_kg")[k],
                        enthalpy_tolerance, "mean enthalpy" + at);
        expect_relative(cell.temperature_k, ref.series("A", "temperature_k")[k], channel_tolerance,
                        "temperature" + at);
        expect_relative(cell.density_kg_per_m3, ref.series("A", "density_kg_per_m3")[k],
                        channel_tolerance, "density" + at);
        expect_relative(cell.viscosity_pa_s, ref.series("A", "viscosity_pa_s")[k],
                        channel_tolerance, "viscosity" + at);
        expect_relative(cell.reynolds, ref.series("A", "reynolds")[k], channel_tolerance,
                        "reynolds" + at);
        expect_relative(cell.friction_factor, ref.series("A", "friction_factor")[k],
                        channel_tolerance, "friction factor" + at);
        expect_relative(cell.form_loss_coefficient, ref.series("A", "form_loss_coefficient")[k],
                        channel_tolerance, "form loss coefficient" + at);
        expect_relative(cell.pressure_drop.acceleration_pa, ref.series("A", "acceleration_pa")[k],
                        channel_tolerance, "acceleration" + at);
        expect_relative(cell.pressure_drop.gravity_pa, ref.series("A", "gravity_pa")[k],
                        channel_tolerance, "gravity" + at);
        expect_relative(cell.pressure_drop.friction_pa, ref.series("A", "friction_pa")[k],
                        channel_tolerance, "friction" + at);
        expect_relative(cell.pressure_drop.form_pa, ref.series("A", "form_pa")[k],
                        channel_tolerance, "form" + at);
        expect_relative(cell.pressure_drop.total_pa, ref.series("A", "total_pa")[k],
                        channel_tolerance, "total" + at);
    }

    expect_relative(sol.inlet_pressure_pa, ref.scalar("A", "inlet_pressure_pa"), channel_tolerance,
                    "A inlet pressure");
    expect_relative(sol.inlet_loss_pa, ref.scalar("A", "inlet_loss_pa"), channel_tolerance,
                    "A inlet loss");
    expect_relative(sol.outlet_loss_pa, ref.scalar("A", "outlet_loss_pa"), channel_tolerance,
                    "A outlet loss");
    expect_relative(sol.pressure_drop_pa, ref.scalar("A", "pressure_drop_pa"), channel_tolerance,
                    "A pressure drop");
    expect_relative(sol.mass_flux_kg_per_m2_s, ref.scalar("A", "mass_flux_kg_per_m2_s"),
                    channel_tolerance, "A mass flux");
}

[[nodiscard]] th::CoreChannels core_for(const Reference& ref, const std::string& split,
                                        const std::optional<std::string>& bypass_name) {
    th::CoreChannels core;
    const std::size_t count = ref.series(split, "mass_flow_kg_per_s").size();
    for (std::size_t i = 0; i < count; ++i) {
        const std::string name = split + "_channel" + std::to_string(i);
        core.channels.push_back(channel_description(ref, name));
        core.heat.push_back(channel_heat(ref, name));
    }
    const std::string first = split + "_channel0";
    core.core_mass_flow_kg_per_s = core_mass_flow_kg_per_s;
    core.inlet_enthalpy_j_per_kg = ref.scalar(first, "inlet_enthalpy_j_per_kg");
    core.outlet_pressure_pa = ref.scalar(first, "outlet_pressure_pa");
    if (bypass_name) {
        core.bypass = channel_description(ref, *bypass_name);
        core.bypass_heat = channel_heat(ref, *bypass_name);
        core.bypass_fraction = ref.scalar(split, "bypass_fraction");
    }
    return core;
}

// Flow split (15.15): flows and channel drops of the converged Newton, mass balance, bypass.
void expect_flow_split(const Reference& ref, const std::string& split,
                       const std::optional<std::string>& bypass_name) {
    th::FlowDistributionOptions options;
    options.channel = verification_channel_options();
    options.flow_tolerance = 1e-12;
    const th::FlowDistributionSolution result =
        unwrap(th::distribute_flow(core_for(ref, split, bypass_name), options),
               split + " distribute_flow");
    ::testing::Test::RecordProperty(split + "_iterations", std::to_string(result.iterations));
    ::testing::Test::RecordProperty(split + "_last_relative_flow_change",
                                    scientific(result.last_relative_flow_change));
    ::testing::Test::RecordProperty(split + "_pressure_drop_spread",
                                    scientific(result.pressure_drop_spread));

    const Series& flows = ref.series(split, "mass_flow_kg_per_s");
    const Series& drops = ref.series(split, "channel_pressure_drop_pa");
    ASSERT_EQ(result.mass_flow_kg_per_s.size(), flows.size());
    double total_flow = result.bypass_mass_flow_kg_per_s;
    for (std::size_t i = 0; i < flows.size(); ++i) {
        const std::string label = split + " channel " + std::to_string(i);
        expect_relative(result.mass_flow_kg_per_s[i], flows[i], channel_tolerance, label + " flow");
        expect_relative(result.channels[i].pressure_drop_pa, drops[i], channel_tolerance,
                        label + " pressure drop");
        total_flow += result.mass_flow_kg_per_s[i];
    }
    expect_relative(result.core_pressure_drop_pa, ref.scalar(split, "core_pressure_drop_pa"),
                    channel_tolerance, split + " core pressure drop");
    expect_relative(total_flow, core_mass_flow_kg_per_s, channel_tolerance,
                    split + " mass balance");
    if (bypass_name) {
        ASSERT_TRUE(result.bypass.has_value());
        const th::ChannelSolution& bypass = checked(result.bypass);
        expect_relative(result.bypass_mass_flow_kg_per_s,
                        ref.scalar(split, "bypass_mass_flow_kg_per_s"), channel_tolerance,
                        split + " bypass flow");
        expect_relative(bypass.pressure_drop_pa, ref.scalar(split, "bypass_pressure_drop_pa"),
                        channel_tolerance, split + " bypass pressure drop");
    }
}

TEST(CoolantChannelReference, CaseB1FlowSplitMatchesReference) {
    expect_flow_split(reference(), "B1", std::nullopt);
}

TEST(CoolantChannelReference, CaseB2FlowSplitWithBypassMatchesReference) {
    expect_flow_split(reference(), "B2", std::string("B2_bypass"));
}

TEST(CoolantChannelClosures, DarcyFrictionMatchesReference) {
    const Reference& ref = reference();
    constexpr std::array<std::string_view, 8> cases{
        "C_friction_re1000",         "C_friction_re10000",    "C_friction_re450000",
        "C_friction_re450000_a0204", "C_friction_re5000",     "C_friction_re4999_9",
        "C_friction_re200000",       "C_friction_re200000_1",
    };
    for (const std::string_view name : cases) {
        const std::string c(name);
        th::FrictionLaw law;
        law.turbulent_coefficient = ref.scalar(c, "turbulent_coefficient");
        const th::ClosureResult result = th::darcy_friction_factor(ref.scalar(c, "reynolds"), law);
        expect_relative(result.value, ref.scalar(c, "friction_factor"), closure_tolerance, c);
        EXPECT_EQ(result.out_of_range, ref.scalar(c, "out_of_range") != 0.0) << c;
    }
}

TEST(CoolantChannelClosures, DittusBoelterMatchesReference) {
    const Reference& ref = reference();
    constexpr std::array<std::string_view, 3> cases{
        "C_dittus_boelter",
        "C_dittus_boelter_re2100",
        "C_dittus_boelter_re2100_5",
    };
    for (const std::string_view name : cases) {
        const std::string c(name);
        const th::ClosureResult result = th::dittus_boelter_coefficient(
            ref.scalar(c, "reynolds"), ref.scalar(c, "prandtl"),
            ref.scalar(c, "conductivity_w_per_m_k"), ref.scalar(c, "hydraulic_diameter_m"));
        expect_relative(result.value, ref.scalar(c, "coefficient_w_per_m2_k"), closure_tolerance,
                        c);
        EXPECT_EQ(result.out_of_range, ref.scalar(c, "out_of_range") != 0.0) << c;
    }
}

TEST(CoolantChannelClosures, ThomCoefficientAndHeatFluxMatchReference) {
    const Reference& ref = reference();
    const std::string c = "C_thom_p15_51MPa";
    const double pressure_pa = ref.scalar(c, "pressure_pa");
    expect_relative(th::thom_coefficient(pressure_pa), ref.scalar(c, "thom_coefficient"),
                    closure_tolerance, c + " coefficient");
    const th::ClosureResult flux = th::thom_heat_flux(pressure_pa, ref.scalar(c, "superheat_k"));
    expect_relative(flux.value, ref.scalar(c, "heat_flux_w_per_m2"), closure_tolerance,
                    c + " heat flux");
    EXPECT_EQ(flux.out_of_range, ref.scalar(c, "out_of_range") != 0.0) << c;
}

TEST(CoolantChannelClosures, ThomRangeFlagsAtPressureLimitsMatchReference) {
    const Reference& ref = reference();
    constexpr std::array<std::string_view, 4> cases{
        "C_thom_p_min",
        "C_thom_p_min_below",
        "C_thom_p_max",
        "C_thom_p_max_above",
    };
    for (const std::string_view name : cases) {
        const std::string c(name);
        const th::ClosureResult flux = th::thom_heat_flux(ref.scalar(c, "pressure_pa"), 5.0);
        EXPECT_EQ(flux.out_of_range, ref.scalar(c, "out_of_range") != 0.0) << c;
    }
}

TEST(CoolantChannelClosures, WallTemperatureMatchesReference) {
    const Reference& ref = reference();
    constexpr std::array<std::string_view, 2> cases{"C_wall_nucleate", "C_wall_single"};
    for (const std::string_view name : cases) {
        const std::string c(name);
        th::WallConditions conditions;
        conditions.heat_flux_w_per_m2 = ref.scalar(c, "heat_flux_w_per_m2");
        conditions.bulk_temperature_k = ref.scalar(c, "bulk_temperature_k");
        conditions.saturation_temperature_k = ref.scalar(c, "saturation_temperature_k");
        conditions.pressure_pa = ref.scalar(c, "pressure_pa");
        conditions.reynolds = wall_reynolds;
        conditions.prandtl = wall_prandtl;
        conditions.thermal_conductivity_w_per_m_k = wall_conductivity_w_per_m_k;
        conditions.hydraulic_diameter_m = wall_hydraulic_diameter_m;
        const th::WallTemperature state = th::wall_temperature(conditions);
        expect_relative(state.wall_temperature_k, ref.scalar(c, "wall_temperature_k"),
                        closure_tolerance, c + " wall temperature");
        expect_relative(state.effective_coefficient_w_per_m2_k,
                        ref.scalar(c, "effective_coefficient_w_per_m2_k"), closure_tolerance,
                        c + " effective coefficient");
        EXPECT_EQ(state.nucleate_boiling, ref.scalar(c, "nucleate_boiling") != 0.0) << c;
        EXPECT_EQ(state.thom_out_of_range, ref.scalar(c, "thom_out_of_range") != 0.0) << c;
        EXPECT_EQ(state.dittus_boelter_out_of_range,
                  ref.scalar(c, "dittus_boelter_out_of_range") != 0.0)
            << c;
    }
}

TEST(CoolantChannelClosures, OnsetOfNucleateBoilingMatchesReference) {
    const Reference& ref = reference();
    const std::string c = "C_onb";
    expect_relative(th::onset_of_nucleate_boiling_heat_flux(ref.scalar(c, "subcooling_k"),
                                                            ref.scalar(c, "coefficient_w_per_m2_k"),
                                                            ref.scalar(c, "pressure_pa")),
                    ref.scalar(c, "onset_heat_flux_w_per_m2"), closure_tolerance, c);
}

// Plan §5 Closures row: the onset of nucleate boiling at the predicted heat flux within 1e-10.
// At the C_wall_single state, wall_temperature is convective at q''_ONB (1 − 1e-10), boiling at
// q''_ONB (1 + 1e-10), and both branches give its wall temperature at q''_ONB.
TEST(CoolantChannelClosures, WallTemperatureSwitchesRegimeAtOnset) {
    const Reference& ref = reference();
    const std::string c = "C_wall_single";
    th::WallConditions at;
    at.bulk_temperature_k = ref.scalar(c, "bulk_temperature_k");
    at.saturation_temperature_k = ref.scalar(c, "saturation_temperature_k");
    at.pressure_pa = ref.scalar(c, "pressure_pa");
    at.reynolds = wall_reynolds;
    at.prandtl = wall_prandtl;
    at.thermal_conductivity_w_per_m_k = wall_conductivity_w_per_m_k;
    at.hydraulic_diameter_m = wall_hydraulic_diameter_m;
    const double coefficient_w_per_m2_k =
        th::wall_temperature(at).convective_coefficient_w_per_m2_k;
    const double onset_w_per_m2 =
        th::onset_of_nucleate_boiling_heat_flux(at.saturation_temperature_k - at.bulk_temperature_k,
                                                coefficient_w_per_m2_k, at.pressure_pa);
    at.heat_flux_w_per_m2 = onset_w_per_m2;
    th::WallConditions below = at;
    below.heat_flux_w_per_m2 = onset_w_per_m2 * (1.0 - 1e-10);
    th::WallConditions above = at;
    above.heat_flux_w_per_m2 = onset_w_per_m2 * (1.0 + 1e-10);
    EXPECT_FALSE(th::wall_temperature(below).nucleate_boiling);
    EXPECT_TRUE(th::wall_temperature(above).nucleate_boiling);
    const double wall_k = th::wall_temperature(at).wall_temperature_k;
    expect_relative(wall_k, at.bulk_temperature_k + (onset_w_per_m2 / coefficient_w_per_m2_k),
                    1e-10, "convective wall at onset");
    expect_relative(wall_k,
                    at.saturation_temperature_k +
                        std::sqrt(onset_w_per_m2 / th::thom_coefficient(at.pressure_pa)),
                    1e-10, "boiling wall at onset");
}

TEST(CoolantChannelClosures, HomogeneousMultiplierMatchesReference) {
    const Reference& ref = reference();
    const std::string c = "C_homogeneous";
    expect_relative(th::homogeneous_multiplier(ref.scalar(c, "quality"),
                                               ref.scalar(c, "liquid_density_kg_per_m3"),
                                               ref.scalar(c, "vapour_density_kg_per_m3")),
                    ref.scalar(c, "multiplier"), closure_tolerance, c);
}

} // namespace
} // namespace nts::test
