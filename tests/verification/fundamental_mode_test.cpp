// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// TM §4.7, Eqs. (4.8)-(4.12), and the fundamental-mode check: the safeguarded eigenvalue iteration
// returns the positive fundamental mode on the E1 large grid; the bracket of Eq. (4.11)
// contains the eigenvalue at every outer iteration on E1 and four small heterogeneous grids; the
// PARCS rule on the E1 grid returns a higher harmonic that the mode check flags.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/diagnostic.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/adjoint.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <fstream>
#include <print>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "core_fixture.hpp"
#include "library_fixture.hpp"

namespace nts::test {
namespace {

// The safeguarded forward and adjoint eigenvalues against the reference, verification options.
constexpr double reference_tolerance = 1.0e-10;
// PARCS, shift 0.01, production tolerances on the E1 grid: a higher harmonic (contract, E1 case).
constexpr double parcs_higher_harmonic_k = 1.1148782200;
constexpr double parcs_k_tolerance = 1.0e-9;
constexpr std::int64_t parcs_non_positive_count = 1116;

// Fixture composition order: "fuel" then "reflector" (library_fixture.hpp).
constexpr std::size_t fuel_composition = 0;
constexpr std::size_t reflector_composition = 1;

struct Grid {
    std::string name;
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
};

// A forward solve: the system and the eigenvalue solution on it, with every outer iteration.
struct ForwardRun {
    CmfdSystem system;
    EigenvalueSolution eigen;
    std::vector<OuterIterationReport> reports;
};

struct AdjointRun {
    AdjointSolution solution;
    std::vector<OuterIterationReport> reports;
};

// Reference k_eff of `case_name` at `mode` from fundamental_mode_reference.csv.
[[nodiscard]] double reference_k(std::string_view case_name, std::int64_t mode) {
    std::ifstream file{NTS_FUNDAMENTAL_MODE_REFERENCE};
    std::string line;
    std::getline(file, line); // header: case,mode,k_eff
    while (std::getline(file, line)) {
        std::istringstream row(line);
        std::string name;
        std::string mode_text;
        std::string k_text;
        std::getline(row, name, ',');
        std::getline(row, mode_text, ',');
        std::getline(row, k_text);
        if (name == case_name && std::stoll(mode_text) == mode) {
            return std::stod(k_text);
        }
    }
    ADD_FAILURE() << "no reference row " << case_name << " mode " << mode;
    return 0.0;
}

[[nodiscard]] std::expected<NodalLibrary, Diagnostics> load_library(std::string_view test_name) {
    const std::filesystem::path path = fixture_path(test_name);
    write_fixture(make_valid_fixture(), path);
    return read_nodal_library(path);
}

[[nodiscard]] const CompositionSet* find_set(const NodalLibrary& library, std::string_view name) {
    for (const CompositionSet& set : library.composition_sets) {
        if (set.name == name) {
            return &set;
        }
    }
    return nullptr;
}

// The E1 large grid of tools/inputs/cases.py::_large_grid_reactor: 12x12x8 positions, 10 cm in x
// and y, 15 cm in z; columns (x0,y0) and (x11,y11) excluded (1136 nodes); reflector at position
// 1019 = (x11,y0,z7); reflective x-, y-, z-; vacuum on the + faces and as exterior. The state is
// T_D 750 K, boron 500 ppm; the moderator axes are absent from the fixture set.
[[nodiscard]] Grid large_grid(const CompositionSet& set) {
    constexpr std::size_t nx = 12;
    constexpr std::size_t ny = 12;
    constexpr std::size_t nz = 8;
    constexpr std::size_t reflector_position = 1019;
    std::vector<std::size_t> excluded;
    for (std::size_t z = 0; z < nz; ++z) {
        excluded.push_back(z * nx * ny);                                // (x0, y0)
        excluded.push_back((z * nx * ny) + ((ny - 1) * nx) + (nx - 1)); // (x11, y11)
    }
    Grid grid{.name = "large_grid",
              .reactor = make_reactor(
                  uniform_widths(120.0, nx), uniform_widths(120.0, ny), uniform_widths(120.0, nz),
                  {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                   boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                   boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum)},
                  boundary(BoundaryKind::vacuum), excluded),
              .xs = {}};
    const NodeState state{.doppler_temperature_k = 750.0,
                          .moderator_density_kg_m3 = 740.0,
                          .moderator_temperature_k = 580.0,
                          .boron_ppm = 500.0};
    for (std::size_t node = 0; node < grid.reactor.node_count(); ++node) {
        const std::size_t position = grid.reactor.node_positions[node];
        const std::size_t composition =
            position == reflector_position ? reflector_composition : fuel_composition;
        grid.xs.push_back(interpolate_composition(set, composition, state).cross_sections);
    }
    return grid;
}

// Fuel everywhere except the last x column, which is reflector.
[[nodiscard]] Grid make_small_grid(std::string name, ReactorDescription reactor) {
    Grid grid{.name = std::move(name), .reactor = std::move(reactor), .xs = {}};
    const std::size_t nx = grid.reactor.nx();
    for (std::size_t node = 0; node < grid.reactor.node_count(); ++node) {
        const std::size_t i = grid.reactor.node_positions[node] % nx;
        grid.xs.push_back(i + 1 == nx ? example_reflector() : example_fuel());
    }
    return grid;
}

// Three small heterogeneous problems on non-uniform meshes with excluded positions, as in
// adjoint_test.cpp: every bounding-face kind appears, and the exterior kinds vary.
[[nodiscard]] std::vector<Grid> small_grids() {
    std::vector<Grid> result;
    result.push_back(make_small_grid(
        "zero_flux_exterior",
        make_reactor({4.0, 8.0, 12.0}, {10.0, 14.0}, {10.0, 14.0},
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::albedo, {0.3, 0.6}),
                      boundary(BoundaryKind::vacuum), boundary(BoundaryKind::reflective)},
                     boundary(BoundaryKind::zero_flux), {11})));
    result.push_back(make_small_grid(
        "vacuum_exterior",
        make_reactor({6.0, 3.0, 9.0}, {12.0, 5.0}, {7.0, 15.0},
                     {boundary(BoundaryKind::vacuum), boundary(BoundaryKind::albedo, {0.5, 0.2}),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::zero_flux),
                      boundary(BoundaryKind::albedo, {0.1, 0.4}), boundary(BoundaryKind::vacuum)},
                     boundary(BoundaryKind::vacuum), {0})));
    result.push_back(make_small_grid(
        "albedo_exterior",
        make_reactor({5.0, 10.0, 7.0}, {4.0, 9.0, 6.0}, {8.0, 16.0},
                     {boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.2, 0.7}), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.6, 0.3})},
                     boundary(BoundaryKind::albedo, {0.4, 0.7}), {4})));
    // The adjoint volume-weighting case of adjoint_test.cpp (Σ_12 = 0, νΣ_f2 = 0; k about 0.113):
    // an eigenvalue far below 1, with a fission source in the fast rows only.
    Grid self_adjoint = make_small_grid(
        "self_adjoint",
        make_reactor({3.0, 12.0, 6.0}, {4.0, 9.0}, {5.0, 20.0},
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::albedo, {0.3, 0.6}), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::reflective)},
                     boundary(BoundaryKind::vacuum), {11}));
    const NodeCrossSections fuel = make_cross_sections(1.4, 0.4, 0.010, 0.08, 0.0, 0.006, 0.0);
    for (NodeCrossSections& xs : self_adjoint.xs) {
        xs = fuel;
    }
    result.push_back(std::move(self_adjoint));
    return result;
}

[[nodiscard]] std::vector<double> node_volumes(const ReactorDescription& reactor) {
    const std::size_t nx = reactor.nx();
    const std::size_t ny = reactor.ny();
    std::vector<double> volume_cm3(reactor.node_count());
    for (std::size_t node = 0; node < volume_cm3.size(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        const std::size_t i = position % nx;
        const std::size_t j = (position / nx) % ny;
        const std::size_t k = position / (nx * ny);
        volume_cm3[node] = reactor.width_x_cm[i] * reactor.width_y_cm[j] * reactor.width_z_cm[k];
    }
    return volume_cm3;
}

[[nodiscard]] OuterIterationObserver recorder(std::vector<OuterIterationReport>& reports) {
    return [&reports](const OuterIterationReport& report) { reports.push_back(report); };
}

// The finite-difference forward solve (no nodal update) on the grid.
[[nodiscard]] ForwardRun solve_forward(const Grid& grid, const SolverOptions& options,
                                       const Parallelism& parallelism) {
    ForwardRun run;
    const CmfdCoupling coupling = make_cmfd_coupling(grid.reactor, grid.xs);
    run.system = assemble_cmfd_system(grid.reactor, coupling, grid.xs, parallelism);
    run.eigen = solve_eigenvalue(run.system, options, parallelism, NodalUpdateHook{},
                                 recorder(run.reports));
    return run;
}

[[nodiscard]] AdjointRun solve_adjoint_run(const Grid& grid, const ForwardRun& forward,
                                           const SolverOptions& options,
                                           const Parallelism& parallelism) {
    AdjointRun run;
    const std::vector<double> volume_cm3 = node_volumes(grid.reactor);
    run.solution = solve_adjoint(forward.system, forward.eigen.flux, volume_cm3, options,
                                 parallelism, recorder(run.reports));
    return run;
}

// Every outer iteration's bracket contains k: lower <= k <= upper, within `slack`
// (plan §3 1.9 acceptance: 1e-10 for the reference eigenvalue, ε_k for the converged one).
void expect_bracket_contains(const std::vector<OuterIterationReport>& reports, double k,
                             double slack) {
    EXPECT_FALSE(reports.empty());
    for (const OuterIterationReport& report : reports) {
        EXPECT_LE(report.lower_bound, k + slack) << "outer " << report.iteration;
        EXPECT_GE(report.upper_bound, k - slack) << "outer " << report.iteration;
    }
}

// The bracket is not vacuous: every outer iteration after the first, which starts from the flat
// flux, gives a finite bracket with a positive lower end (TM Eq. (4.11)).
void expect_bracket_defined(const std::vector<OuterIterationReport>& reports) {
    for (const OuterIterationReport& report : reports) {
        if (report.iteration > 1) {
            EXPECT_GT(report.lower_bound, 0.0) << "outer " << report.iteration;
            EXPECT_TRUE(std::isfinite(report.upper_bound)) << "outer " << report.iteration;
        }
    }
}

[[nodiscard]] std::size_t count_non_positive(std::span<const double> values) {
    return static_cast<std::size_t>(std::ranges::count_if(
        values, [](double value) { return !std::isfinite(value) || value <= 0.0; }));
}

void print_run(std::string_view label, const ConvergenceState& c, double k) {
    std::println("run {}: k = {:.12f}, outer {}, inner {}, bracket [{:.12f}, {:.12f}], "
                 "proven {}, non-positive {}",
                 label, k, c.outer_iterations, c.inner_iterations, c.eigenvalue_lower_bound,
                 c.eigenvalue_upper_bound, c.eigenvalue_bracket_proven ? 1 : 0,
                 c.non_positive_flux_entries);
}

} // namespace

// The safeguarded rule, over the shift sweep, returns the fundamental mode of the E1 grid: the
// forward and adjoint eigenvalues match the reference, the flux is positive everywhere, the bracket
// is proven, and it contains the reference eigenvalue at every outer iteration.
TEST(FundamentalMode, SafeguardedShiftsConvergeToTheFundamentalMode) {
    const std::expected<NodalLibrary, Diagnostics> library =
        load_library("FundamentalMode_Safeguarded");
    ASSERT_TRUE(library.has_value());
    const CompositionSet* set = find_set(*library, "test_set");
    ASSERT_NE(set, nullptr);
    const Grid grid = large_grid(*set);
    const double k_ref = reference_k("large_grid", 0);
    const Parallelism parallelism(NTS_TEST_THREADS);

    for (const double shift : {1.0e-6, 1.0e-3, 1.0e-2, 4.0e-2, 1.0e-1}) {
        SCOPED_TRACE("shift " + std::to_string(shift));
        SolverOptions options = verification_options();
        options.kernel = KernelChoice::finite_difference;
        options.wielandt_shift = shift;
        options.wielandt_shift_rule = WielandtShiftRule::safeguarded;

        const ForwardRun forward = solve_forward(grid, options, parallelism);
        ASSERT_TRUE(forward.eigen.convergence.converged);
        EXPECT_NEAR(forward.eigen.k_eff, k_ref, reference_tolerance);
        EXPECT_EQ(forward.eigen.convergence.non_positive_flux_entries, 0);
        EXPECT_EQ(count_non_positive(forward.eigen.flux), 0U);
        EXPECT_TRUE(forward.eigen.convergence.eigenvalue_bracket_proven);
        expect_bracket_contains(forward.reports, k_ref, reference_tolerance);
        expect_bracket_defined(forward.reports);
        print_run("E1 forward shift " + std::to_string(shift), forward.eigen.convergence,
                  forward.eigen.k_eff);

        const AdjointRun adjoint = solve_adjoint_run(grid, forward, options, parallelism);
        ASSERT_TRUE(adjoint.solution.convergence.converged);
        EXPECT_NEAR(adjoint.solution.k_eff, k_ref, reference_tolerance);
        EXPECT_EQ(adjoint.solution.convergence.non_positive_flux_entries, 0);
        EXPECT_EQ(count_non_positive(adjoint.solution.flux), 0U);
        EXPECT_TRUE(adjoint.solution.convergence.eigenvalue_bracket_proven);
        expect_bracket_contains(adjoint.reports, k_ref, reference_tolerance);
        expect_bracket_defined(adjoint.reports);
        print_run("E1 adjoint shift " + std::to_string(shift), adjoint.solution.convergence,
                  adjoint.solution.k_eff);
    }
}

// On the E1 grid and the four small grids, with one and five inner iterations per outer
// iteration, every outer iteration's bracket contains the converged eigenvalue, forward and
// adjoint.
TEST(FundamentalMode, BracketContainsTheEigenvalueAtEveryOuterIteration) {
    const std::expected<NodalLibrary, Diagnostics> library =
        load_library("FundamentalMode_Bracket");
    ASSERT_TRUE(library.has_value());
    const CompositionSet* set = find_set(*library, "test_set");
    ASSERT_NE(set, nullptr);
    std::vector<Grid> grids = small_grids();
    grids.insert(grids.begin(), large_grid(*set));
    const Parallelism parallelism(NTS_TEST_THREADS);

    for (const Grid& grid : grids) {
        for (const std::int64_t inner_limit : {std::int64_t{1}, std::int64_t{5}}) {
            SCOPED_TRACE(grid.name + " inner " + std::to_string(inner_limit));
            SolverOptions options = verification_options();
            options.kernel = KernelChoice::finite_difference;
            options.wielandt_shift_rule = WielandtShiftRule::safeguarded;
            options.inner_iteration_limit = inner_limit;

            const ForwardRun forward = solve_forward(grid, options, parallelism);
            ASSERT_TRUE(forward.eigen.convergence.converged);
            const double k = forward.eigen.k_eff;
            expect_bracket_contains(forward.reports, k, options.eigenvalue_tolerance);
            print_run(grid.name + " forward inner " + std::to_string(inner_limit),
                      forward.eigen.convergence, k);

            const AdjointRun adjoint = solve_adjoint_run(grid, forward, options, parallelism);
            ASSERT_TRUE(adjoint.solution.convergence.converged);
            expect_bracket_contains(adjoint.reports, adjoint.solution.k_eff,
                                    options.eigenvalue_tolerance);
            print_run(grid.name + " adjoint inner " + std::to_string(inner_limit),
                      adjoint.solution.convergence, adjoint.solution.k_eff);
        }
    }
}

// The PARCS rule (k_s = k + δk every iteration) with production tolerances and shift 0.01 on the
// E1 grid converges to a higher harmonic, and the mode check counts its non-positive entries, in
// the forward and in the adjoint flux.
TEST(FundamentalMode, ParcsRuleReturnsAHigherHarmonicFlaggedByTheModeCheck) {
    const std::expected<NodalLibrary, Diagnostics> library = load_library("FundamentalMode_Parcs");
    ASSERT_TRUE(library.has_value());
    const CompositionSet* set = find_set(*library, "test_set");
    ASSERT_NE(set, nullptr);
    const Grid grid = large_grid(*set);
    const Parallelism parallelism(NTS_TEST_THREADS);

    SolverOptions options;
    options.kernel = KernelChoice::finite_difference;
    options.wielandt_shift = 0.01;
    options.wielandt_shift_rule = WielandtShiftRule::parcs;

    const ForwardRun forward = solve_forward(grid, options, parallelism);
    EXPECT_NEAR(forward.eigen.k_eff, parcs_higher_harmonic_k, parcs_k_tolerance);
    EXPECT_EQ(forward.eigen.convergence.non_positive_flux_entries, parcs_non_positive_count);
    EXPECT_EQ(count_non_positive(forward.eigen.flux),
              static_cast<std::size_t>(parcs_non_positive_count));
    print_run("E1 forward parcs", forward.eigen.convergence, forward.eigen.k_eff);

    const AdjointRun adjoint = solve_adjoint_run(grid, forward, options, parallelism);
    EXPECT_EQ(adjoint.solution.convergence.non_positive_flux_entries, parcs_non_positive_count);
    // A harmonic is negative in fuel too, so the adjoint is still refused.
    EXPECT_GT(adjoint.solution.convergence.non_positive_fission_entries, 0);
    print_run("E1 adjoint parcs", adjoint.solution.convergence, adjoint.solution.k_eff);
}

} // namespace nts::test
