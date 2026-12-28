// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_materials.hpp"
#include "nts/th/fuel_rod.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// The fuel rod in time (TM §14.5, Eq. (14.11); milestone 3 plan §5): closed forms, the steady rod,
// the energy balance and the reference of tools/references/fuel_rod_transient.py.

namespace nts::test {
namespace {

namespace th = nts::th;

// The rows (x, value) of one quantity of a reference file.
std::vector<std::pair<double, double>> reference(const std::string& quantity) {
    std::ifstream file(NTS_FUEL_ROD_TRANSIENT_REFERENCE);
    std::vector<std::pair<double, double>> rows;
    std::string line;
    while (std::getline(file, line)) {
        const std::size_t first = line.find(',');
        const std::size_t second = line.find(',', first + 1);
        if (line.substr(0, first) == quantity) {
            rows.emplace_back(std::stod(line.substr(first + 1, second - first - 1)),
                              std::stod(line.substr(second + 1)));
        }
    }
    EXPECT_FALSE(rows.empty()) << quantity;
    return rows;
}

th::FuelRodDescription beavrs_rod() {
    th::FuelRodDescription rod;
    rod.pellet_radius_m = 0.0039218;
    rod.clad_inner_radius_m = 0.0040005;
    rod.clad_outer_radius_m = 0.0045720;
    rod.pellet_rings = 10;
    rod.clad_rings = 3;
    rod.fuel_model = th::FuelConductivityModel::fink;
    rod.porosity = 0.06;
    rod.clad_model = th::CladConductivityModel::matpro;
    rod.gap_model = th::GapModel::gas;
    rod.gas.mole_fraction[static_cast<std::size_t>(th::GasSpecies::helium)] = 1.0;
    rod.gas.gap_width_m = 7.87e-5;
    return rod;
}

constexpr th::RodHeatCapacity real_heat{.fuel_model = th::FuelHeatCapacityModel::matpro,
                                        .clad_model = th::CladHeatCapacityModel::kelly};
constexpr th::RodHeatCapacity constant_heat{.fuel_j_per_m3_k = 3.0e6, .clad_j_per_m3_k = 2.1e6};

constexpr th::FuelRodBoundary nominal{
    .linear_power_w_per_m = 17600.0, .bulk_temperature_k = 580.0, .wall_htc_w_per_m2_k = 34000.0};

std::vector<double> ring_temperatures(const th::FuelRodSolution& solution) {
    std::vector<double> t = solution.pellet_temperature_k;
    t.insert(t.end(), solution.clad_temperature_k.begin(), solution.clad_temperature_k.end());
    return t;
}

th::FuelRodSolveOptions tight(std::vector<double> start = {}) {
    return th::FuelRodSolveOptions{.temperature_tolerance_k = 1.0e-9,
                                   .max_iterations = 200,
                                   .start_temperatures_k = std::move(start)};
}

double largest_difference(const std::vector<double>& a, const std::vector<double>& b) {
    double largest = 0.0;
    for (std::size_t p = 0; p < a.size(); ++p) {
        largest = std::max(largest, std::abs(a[p] - b[p]));
    }
    return largest;
}

// What a run of equal steps leaves: the ring temperatures and the energy balance per length.
struct StepRun {
    std::vector<double> temperature_k;
    double heat_in_j_per_m = 0.0;
    double heat_out_j_per_m = 0.0;
    double stored_j_per_m = 0.0;
};

StepRun run(const th::FuelRodDescription& rod, const th::RodHeatCapacity& heat,
            const th::FuelRodBoundary& boundary, std::vector<double> start, double end_s,
            std::size_t steps, double theta) {
    StepRun result{.temperature_k = std::move(start)};
    const th::FuelRodStep step{.step_s = end_s / static_cast<double>(steps),
                               .theta = theta,
                               .start_bulk_temperature_k = boundary.bulk_temperature_k,
                               .start_wall_htc_w_per_m2_k = boundary.wall_htc_w_per_m2_k};
    for (std::size_t n = 0; n < steps; ++n) {
        const auto next =
            th::advance_fuel_rod(rod, heat, step, boundary, tight(result.temperature_k));
        if (!next) {
            ADD_FAILURE() << next.error().message;
            return result;
        }
        result.temperature_k = ring_temperatures(next->end);
        result.heat_in_j_per_m += boundary.linear_power_w_per_m * step.step_s;
        result.heat_out_j_per_m += next->wall_linear_heat_w_per_m * step.step_s;
        result.stored_j_per_m += next->stored_heat_change_j_per_m;
    }
    return result;
}

std::vector<double> steady_temperatures(const th::FuelRodDescription& rod,
                                        const th::FuelRodBoundary& boundary) {
    const auto steady = th::solve_fuel_rod(rod, boundary, tight());
    if (!steady) {
        ADD_FAILURE() << steady.error().message;
        return {};
    }
    return ring_temperatures(*steady);
}

// A rod that conducts so well that it has one temperature cools as one heat capacity C through the
// wall film: T − T_b falls as exp(−t G/C), G = 2π R_co h_w.
TEST(FuelRodTransient, LumpedRodDecaysWithTheOrderOfTheta) {
    th::FuelRodDescription rod = beavrs_rod();
    rod.fuel_model = th::FuelConductivityModel::constant;
    rod.fuel_conductivity_w_per_m_k = 1.0e9;
    rod.clad_model = th::CladConductivityModel::constant;
    rod.clad_conductivity_w_per_m_k = 1.0e9;
    rod.gap_model = th::GapModel::constant;
    rod.gap_conductance_w_per_m2_k = 1.0e12;
    const double r_f2 = rod.pellet_radius_m * rod.pellet_radius_m;
    const double r_ci2 = rod.clad_inner_radius_m * rod.clad_inner_radius_m;
    const double r_co2 = rod.clad_outer_radius_m * rod.clad_outer_radius_m;
    const double capacity = std::numbers::pi * ((constant_heat.fuel_j_per_m3_k * r_f2) +
                                                (constant_heat.clad_j_per_m3_k * (r_co2 - r_ci2)));
    const double conductance =
        2.0 * std::numbers::pi * rod.clad_outer_radius_m * nominal.wall_htc_w_per_m2_k;
    const th::FuelRodBoundary cooling{.linear_power_w_per_m = 0.0,
                                      .bulk_temperature_k = 580.0,
                                      .wall_htc_w_per_m2_k = nominal.wall_htc_w_per_m2_k};
    const double exact = 580.0 + (400.0 * std::exp(-2.0));
    for (const auto& [theta, order] : {std::pair{1.0, 1.0}, std::pair{0.5, 2.0}}) {
        std::vector<double> error;
        for (const std::size_t steps : {20U, 40U, 80U}) {
            const StepRun result = run(rod, constant_heat, cooling, std::vector<double>(13, 980.0),
                                       (2.0 * capacity) / conductance, steps, theta);
            error.push_back(std::abs(result.temperature_k.front() - exact));
        }
        std::cout << "theta " << theta << ": errors " << error[0] << ", " << error[1] << ", "
                  << error[2] << " K\n";
        EXPECT_NEAR(std::log2(error[0] / error[1]), order, 0.1) << theta;
        EXPECT_NEAR(std::log2(error[1] / error[2]), order, 0.1) << theta;
    }
}

// A BEAVRS rod after a jump from half to nominal power, against sixteen times finer steps.
TEST(FuelRodTransient, StepRefinementIsOfFirstOrder) {
    const th::FuelRodDescription rod = beavrs_rod();
    th::FuelRodBoundary half = nominal;
    half.linear_power_w_per_m *= 0.5;
    const std::vector<double> start = steady_temperatures(rod, half);
    const auto at = [&](std::size_t steps) {
        return run(rod, real_heat, nominal, start, 5.0, steps, 1.0).temperature_k;
    };
    const std::vector<double> fine = at(1280);
    // Against a reference 16 times finer the first order shows as e(h) − e(h_fine).
    const double coarse = largest_difference(at(40), fine) / (1.0 - (1.0 / 32.0));
    const double middle = largest_difference(at(80), fine) / (1.0 - (1.0 / 16.0));
    std::cout << "step 0.125 s: " << coarse << " K, half of it: " << middle << " K\n";
    EXPECT_NEAR(std::log2(coarse / middle), 1.0, 0.1);
}

TEST(FuelRodTransient, EnergyBalances) {
    const th::FuelRodDescription rod = beavrs_rod();
    th::FuelRodBoundary low = nominal;
    low.linear_power_w_per_m *= 0.1;
    const std::vector<double> start = steady_temperatures(rod, low);
    for (const th::RodHeatCapacity& heat : {constant_heat, real_heat}) {
        // The one short step warms every pellet ring by less than the 0.1 K below which the secant
        // heat capacity is no difference of enthalpies.
        for (const auto& [end_s, steps, theta] :
             {std::tuple{4.0, 40U, 1.0}, std::tuple{4.0, 40U, 0.5}, std::tuple{8.0e-4, 1U, 1.0},
              std::tuple{8.0e-4, 1U, 0.5}}) {
            const StepRun result = run(rod, heat, nominal, start, end_s, steps, theta);
            if (steps == 1) {
                EXPECT_LT(largest_difference(result.temperature_k, start), 0.1);
            }
            EXPECT_GT(result.stored_j_per_m, 0.1 * result.heat_in_j_per_m);
            EXPECT_LE(
                std::abs(result.heat_in_j_per_m - result.heat_out_j_per_m - result.stored_j_per_m),
                1.0e-10 * result.heat_in_j_per_m)
                << theta << ", " << end_s << " s";
        }
    }
}

// Without storage worth speaking of, and from the steady state itself, the step is the steady rod.
TEST(FuelRodTransient, LongStepAndSteadyStartGiveTheSteadyRod) {
    const th::FuelRodDescription rod = beavrs_rod();
    const std::vector<double> steady = steady_temperatures(rod, nominal);
    const StepRun cold =
        run(rod, real_heat, nominal, std::vector<double>(13, 580.0), 1.0e12, 1, 1.0);
    EXPECT_LE(largest_difference(cold.temperature_k, steady), 1.0e-6);
    for (const double theta : {1.0, 0.5}) {
        const StepRun still = run(rod, real_heat, nominal, steady, 1.0, 10, theta);
        EXPECT_LE(largest_difference(still.temperature_k, steady), 1.0e-6) << theta;
    }
}

// Outside its range a heat capacity keeps the bound's value, is flagged, and its enthalpy goes on
// with that slope.
TEST(FuelRodTransient, HeatCapacitiesOutsideTheirRange) {
    const auto check = [](auto&& of, double bound, double outside) {
        const th::HeatCapacityResult at = of(bound);
        const th::HeatCapacityResult beyond = of(outside);
        EXPECT_FALSE(at.clamped);
        EXPECT_TRUE(beyond.clamped);
        EXPECT_EQ(beyond.heat_capacity_j_per_m3_k, at.heat_capacity_j_per_m3_k);
        const double expected = at.heat_capacity_j_per_m3_k * (outside - bound);
        EXPECT_NEAR(beyond.enthalpy_j_per_m3 - at.enthalpy_j_per_m3, expected,
                    1.0e-12 * at.enthalpy_j_per_m3);
    };
    const auto uo2 = [](double t) { return th::uo2_heat_capacity(t, 0.05); };
    check(uo2, 300.0, 280.0);
    check(uo2, 3113.15, 3200.0);
    check(th::zircaloy_heat_capacity, 300.0, 280.0);
    check(th::zircaloy_heat_capacity, 1090.0, 1300.0);
}

TEST(FuelRodTransient, RejectsAStepOutsideTheContract) {
    const th::FuelRodDescription rod = beavrs_rod();
    const std::vector<double> start(13, 600.0);
    const th::FuelRodStep step{.step_s = 0.1};
    const auto message = [&](const th::RodHeatCapacity& heat, const th::FuelRodStep& s,
                             const th::FuelRodSolveOptions& options) {
        const auto result = th::advance_fuel_rod(rod, heat, s, nominal, options);
        EXPECT_FALSE(result.has_value());
        return result ? std::string{} : result.error().message;
    };
    const auto contains = [](const std::string& text, const std::string& part) {
        return text.contains(part);
    };
    EXPECT_TRUE(contains(message(real_heat, {.step_s = 0.0}, tight(start)), "time step"));
    EXPECT_TRUE(contains(message(real_heat, {.step_s = 0.1, .theta = 0.4}, tight(start)), "theta"));
    EXPECT_TRUE(contains(message(real_heat, {.step_s = 0.1, .theta = 0.5}, tight(start)),
                         "bulk temperature at the start"));
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(contains(message(real_heat, {.step_s = 0.1, .theta = nan}, tight(start)), "theta"));
    EXPECT_TRUE(contains(message({}, step, tight(start)), "fuel heat capacity"));
    EXPECT_TRUE(contains(message({.fuel_j_per_m3_k = 3.0e6}, step, tight(start)), "cladding"));
    EXPECT_TRUE(contains(message(real_heat, step, tight()), "at its start"));
    th::FuelRodSolveOptions one_pass = tight(start);
    one_pass.max_iterations = 1;
    EXPECT_TRUE(contains(message(real_heat, step, one_pass), "did not converge"));
}

TEST(FuelRodTransient, HeatCapacitiesMatchTheReference) {
    const auto uo2 = [](double t) { return th::uo2_heat_capacity(t, 0.0); };
    for (const auto& [t, value] : reference("uo2_heat_capacity")) {
        EXPECT_NEAR(uo2(t).heat_capacity_j_per_m3_k, value, 1.0e-12 * value) << t;
    }
    for (const auto& [t, value] : reference("uo2_enthalpy_from_600")) {
        EXPECT_NEAR(uo2(t).enthalpy_j_per_m3 - uo2(600.0).enthalpy_j_per_m3, value,
                    1.0e-9 * std::abs(value))
            << t;
    }
    for (const auto& [t, value] : reference("zircaloy_heat_capacity")) {
        EXPECT_NEAR(th::zircaloy_heat_capacity(t).heat_capacity_j_per_m3_k, value, 1.0e-12 * value);
    }
    for (const auto& [t, value] : reference("zircaloy_enthalpy_from_600")) {
        EXPECT_NEAR(th::zircaloy_heat_capacity(t).enthalpy_j_per_m3 -
                        th::zircaloy_heat_capacity(600.0).enthalpy_j_per_m3,
                    value, 1.0e-9 * std::abs(value))
            << t;
    }
    // MATPRO-11, listing of CCP: 10 J/(kg K) below 1090 K, here at 6,550 kg/m³.
    constexpr double matpro_standard_error = 10.0 * 6550.0;
    for (const auto& [t, value] : reference("matpro_zircaloy_heat_capacity")) {
        EXPECT_NEAR(th::zircaloy_heat_capacity(t).heat_capacity_j_per_m3_k, value,
                    matpro_standard_error)
            << t;
    }
}

} // namespace
} // namespace nts::test
