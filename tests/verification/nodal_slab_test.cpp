// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Two-group one-dimensional nodal slab (milestone 1.5): fuel 0-120 cm, reflector 120-150 cm,
// reflective at x = 0 and Marshak vacuum at x = 150 cm. The analytic eigenvalue and node
// fluxes of tests/verification/nodal_slab_reference.csv are the reference; the kernel errors
// are those of the TM §19.1 script (ANM exact, NEM and the zero-correction kernel off by the
// stated pcm).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

constexpr double thermal_power_w = 1.0e6;
constexpr double slab_cm = 150.0;
constexpr double fuel_cm = 120.0;
// Tolerances of the analytic comparison, fixed by the plan (§5). Relative to the reference.
constexpr double anm_k_tolerance_no_factors = 1.0e-9;
constexpr double anm_k_tolerance_factors = 1.0e-10;
constexpr double anm_flux_tolerance = 1.0e-9; // every node and group
// NEM and the zero-correction kernel: the TM §19.1 values, quoted to 0.01 pcm.
constexpr double quoted_pcm_tolerance = 0.1;
// Axis and mirror symmetry: the same problem in another numbering. Relative.
constexpr double symmetry_k_tolerance = 1.0e-12;
constexpr double symmetry_flux_tolerance = 1.0e-10;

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

// The reference of one (case, node width): k_eff and the node fluxes (fast, thermal) from node 0.
struct ReferenceMesh {
    double k_eff = 0.0;
    std::vector<std::array<double, energy_group_count>> flux;
};

[[nodiscard]] ReferenceMesh reference_mesh(std::string_view case_name, double node_width_cm) {
    std::ifstream in(NTS_NODAL_SLAB_REFERENCE);
    if (!in) {
        throw std::runtime_error(std::string("cannot open ") + NTS_NODAL_SLAB_REFERENCE);
    }
    std::string line;
    if (!std::getline(in, line)) {
        throw std::runtime_error("reference CSV is empty");
    }
    const std::vector<std::string> header = split_fields(line);
    if (header != std::vector<std::string>{"case", "node_width_cm", "k_eff", "node", "flux_fast",
                                           "flux_thermal"}) {
        throw std::runtime_error("reference CSV has an unexpected header");
    }

    ReferenceMesh mesh;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const std::vector<std::string> row = split_fields(line);
        if (row.size() != header.size()) {
            throw std::runtime_error("reference CSV row has the wrong number of fields");
        }
        if (row[0] != case_name || parse_double(row[1]) != node_width_cm) {
            continue;
        }
        const double node = parse_double(row[3]);
        if (node != static_cast<double>(mesh.flux.size())) {
            throw std::runtime_error("reference CSV nodes are not consecutive from 0");
        }
        mesh.k_eff = parse_double(row[2]);
        mesh.flux.push_back({parse_double(row[4]), parse_double(row[5])});
    }
    if (mesh.flux.empty()) {
        throw std::runtime_error("reference CSV has no rows for the requested mesh");
    }
    return mesh;
}

// The slab as solver input. `axis` is the direction of the slab (0 x, 1 y, 2 z); `mirrored`
// reverses the node order and the boundary conditions (vacuum at the origin, reflective at 150).
struct SlabCase {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
    std::vector<double> node_width_cm;
};

[[nodiscard]] SlabCase build_slab(double node_width_cm, bool factored, std::size_t axis,
                                  bool mirrored) {
    const auto count = static_cast<std::size_t>(std::lround(slab_cm / node_width_cm));
    const std::vector<double> widths(count, node_width_cm);
    const std::vector<double> one = {1.0};

    // Material per node in the reference order: fuel where the node centre is below 120 cm.
    std::vector<bool> fuel(count);
    for (std::size_t node = 0; node < count; ++node) {
        fuel[node] = (static_cast<double>(node) + 0.5) * node_width_cm < fuel_cm;
    }
    if (mirrored) {
        std::ranges::reverse(fuel);
    }

    std::array<BoundaryCondition, face_count> faces{};
    for (std::size_t a = 0; a < 3; ++a) {
        BoundaryKind minus = BoundaryKind::reflective;
        BoundaryKind plus = BoundaryKind::reflective;
        if (a == axis) {
            minus = mirrored ? BoundaryKind::vacuum : BoundaryKind::reflective;
            plus = mirrored ? BoundaryKind::reflective : BoundaryKind::vacuum;
        }
        faces[2 * a] = boundary(minus);
        faces[(2 * a) + 1] = boundary(plus);
    }

    SlabCase slab{.reactor = make_reactor(axis == 0 ? widths : one, axis == 1 ? widths : one,
                                          axis == 2 ? widths : one, faces),
                  .xs = {},
                  .node_width_cm = widths};
    slab.xs.reserve(count);
    for (std::size_t node = 0; node < count; ++node) {
        NodeCrossSections xs = fuel[node]
                                   ? make_cross_sections(1.5, 0.4, 0.01, 0.085, 0.02, 0.0, 0.135)
                                   : make_cross_sections(2.0, 0.3, 0.0, 0.01, 0.04, 0.0, 0.0);
        if (factored) {
            const std::array<double, energy_group_count> factor =
                fuel[node] ? std::array<double, energy_group_count>{1.05, 0.92}
                           : std::array<double, energy_group_count>{0.97, 1.15};
            for (std::size_t face = 0; face < face_count; ++face) {
                xs.discontinuity_factor[face * energy_group_count] = factor[0];
                xs.discontinuity_factor[(face * energy_group_count) + 1] = factor[1];
            }
        }
        slab.xs.push_back(xs);
    }
    return slab;
}

// One line per run for the verification record (ctest -V). The pcm error is printed when a
// reference k_eff is given.
void print_run(const std::string& label, const SteadyState& state, std::optional<double> k_ref) {
    const ConvergenceState& c = state.convergence;
    std::cout << std::setprecision(17) << "run " << label << ": k_eff " << state.k_eff;
    if (k_ref) {
        std::cout << " error_pcm " << 1.0e5 * (state.k_eff - *k_ref);
    }
    std::cout << " outer " << c.outer_iterations << " nodal_updates " << c.nodal_updates
              << " eigenvalue_change " << c.eigenvalue_change << " fission_l2 "
              << c.fission_source_l2_change << " fission_linf " << c.fission_source_linf_change
              << " residual " << c.residual << " coupling_correction_change "
              << c.coupling_correction_change << " skipped " << c.skipped_face_updates
              << " dominance_loss " << c.dominance_loss_faces << '\n';
}

[[nodiscard]] SteadyState solve(const std::string& label, const SlabCase& slab, KernelChoice kernel,
                                std::optional<double> k_ref = std::nullopt) {
    SolverOptions options = verification_options();
    options.kernel = kernel;
    const SteadyState state = solve_steady_state(slab.reactor, slab.xs, options, thermal_power_w);
    print_run(label, state, k_ref);
    EXPECT_EQ(state.convergence.skipped_face_updates, 0) << label;
    return state;
}

// Node fluxes scaled as the reference: Σ_n h_n (νΣf1 φ1 + νΣf2 φ2) = 1.
[[nodiscard]] std::vector<std::array<double, energy_group_count>>
normalized_flux(const SlabCase& slab, const SteadyState& state) {
    double production = 0.0;
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            production += slab.node_width_cm[node] * slab.xs[node].nu_fission_per_cm[group] *
                          state.flux[unknown_index(node, group)];
        }
    }
    std::vector<std::array<double, energy_group_count>> flux(slab.xs.size());
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            flux[node][group] = state.flux[unknown_index(node, group)] / production;
        }
    }
    return flux;
}

[[nodiscard]] double pcm_error(double k_eff, double k_ref) {
    return 1.0e5 * (k_eff - k_ref);
}

void expect_reference_fluxes(const std::vector<std::array<double, energy_group_count>>& flux,
                             const ReferenceMesh& reference, const std::string& label) {
    ASSERT_EQ(flux.size(), reference.flux.size()) << label;
    for (std::size_t node = 0; node < flux.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            const double want = reference.flux[node][group];
            EXPECT_NEAR(flux[node][group], want, anm_flux_tolerance * want)
                << label << " node " << node << " group " << group;
        }
    }
}

} // namespace

// ANM reproduces the analytic eigenvalue and node fluxes on both meshes, with and without
// discontinuity factors.
TEST(NodalSlab, AnmReproducesTheAnalyticSlab) {
    for (const bool factored : {false, true}) {
        for (const double width : {30.0, 15.0}) {
            const std::string case_name = factored ? "factors" : "no_factors";
            const std::string label = case_name + " " + std::to_string(width) + " cm";
            const ReferenceMesh reference = reference_mesh(case_name, width);
            const SlabCase slab = build_slab(width, factored, 0, false);
            const SteadyState state = solve(label, slab, KernelChoice::anm, reference.k_eff);

            ASSERT_TRUE(state.convergence.converged) << label;
            EXPECT_GE(state.convergence.nodal_updates, 1) << label;
            const double k_tolerance =
                factored ? anm_k_tolerance_factors : anm_k_tolerance_no_factors;
            EXPECT_LE(std::abs((state.k_eff / reference.k_eff) - 1.0), k_tolerance) << label;
            expect_reference_fluxes(normalized_flux(slab, state), reference, label);
        }
    }
}

// NEM errors of the TM §19.1 script on the undecorated slab: −8.9 pcm (30 cm), −1.0 (15 cm).
TEST(NodalSlab, NemErrorMatchesTheTheoryManualScript) {
    struct Expected {
        double width;
        double pcm;
    };
    const std::array<Expected, 2> expected{Expected{.width = 30.0, .pcm = -8.91},
                                           Expected{.width = 15.0, .pcm = -1.03}};
    for (const auto& [width, pcm] : expected) {
        const ReferenceMesh reference = reference_mesh("no_factors", width);
        const SteadyState state =
            solve("nem " + std::to_string(width) + " cm", build_slab(width, false, 0, false),
                  KernelChoice::nem, reference.k_eff);
        ASSERT_TRUE(state.convergence.converged) << width;
        EXPECT_NEAR(pcm_error(state.k_eff, reference.k_eff), pcm, quoted_pcm_tolerance) << width;
    }
}

// The zero-correction kernel (finite difference, D̂ = 0): +32.9 pcm (30 cm), −17.6 pcm (15 cm).
TEST(NodalSlab, FiniteDifferenceErrorMatchesTheTheoryManualScript) {
    struct Expected {
        double width;
        double pcm;
    };
    const std::array<Expected, 2> expected{Expected{.width = 30.0, .pcm = 32.9},
                                           Expected{.width = 15.0, .pcm = -17.6}};
    for (const auto& [width, pcm] : expected) {
        const ReferenceMesh reference = reference_mesh("no_factors", width);
        const SteadyState state = solve("finite difference " + std::to_string(width) + " cm",
                                        build_slab(width, false, 0, false),
                                        KernelChoice::finite_difference, reference.k_eff);
        ASSERT_TRUE(state.convergence.converged) << width;
        EXPECT_EQ(state.convergence.nodal_updates, 0) << width;
        EXPECT_NEAR(pcm_error(state.k_eff, reference.k_eff), pcm, quoted_pcm_tolerance) << width;
    }
}

// The 1D problem along y or z is the same problem as along x.
TEST(NodalSlab, SlabAlongYAndZGivesTheSameSolutionAsAlongX) {
    const SlabCase along_x = build_slab(30.0, true, 0, false);
    const SteadyState reference = solve("along x 30 cm", along_x, KernelChoice::anm);
    ASSERT_TRUE(reference.convergence.converged);
    const auto flux_x = normalized_flux(along_x, reference);
    for (const std::size_t axis : {std::size_t{1}, std::size_t{2}}) {
        const SlabCase along = build_slab(30.0, true, axis, false);
        const SteadyState state =
            solve("axis " + std::to_string(axis), along, KernelChoice::anm, reference.k_eff);
        ASSERT_TRUE(state.convergence.converged) << axis;
        EXPECT_LE(std::abs((state.k_eff / reference.k_eff) - 1.0), symmetry_k_tolerance) << axis;
        const auto flux = normalized_flux(along, state);
        ASSERT_EQ(flux.size(), flux_x.size()) << axis;
        for (std::size_t node = 0; node < flux.size(); ++node) {
            for (std::size_t group = 0; group < energy_group_count; ++group) {
                EXPECT_NEAR(flux[node][group], flux_x[node][group],
                            symmetry_flux_tolerance * flux_x[node][group])
                    << "axis " << axis << " node " << node << " group " << group;
            }
        }
    }
}

// Reversing the slab (vacuum at the origin, reflective at 150 cm) gives the same k_eff and the
// reversed node fluxes.
TEST(NodalSlab, MirroredSlabGivesTheSameEigenvalueAndReversedFluxes) {
    const SlabCase original = build_slab(30.0, true, 0, false);
    const SlabCase mirrored = build_slab(30.0, true, 0, true);
    const SteadyState a = solve("mirror original", original, KernelChoice::anm);
    const SteadyState b = solve("mirror reversed", mirrored, KernelChoice::anm, a.k_eff);
    ASSERT_TRUE(a.convergence.converged);
    ASSERT_TRUE(b.convergence.converged);
    EXPECT_LE(std::abs((b.k_eff / a.k_eff) - 1.0), symmetry_k_tolerance);

    const auto flux_a = normalized_flux(original, a);
    const auto flux_b = normalized_flux(mirrored, b);
    ASSERT_EQ(flux_a.size(), flux_b.size());
    for (std::size_t node = 0; node < flux_a.size(); ++node) {
        const std::size_t reversed = flux_a.size() - 1 - node;
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            EXPECT_NEAR(flux_b[reversed][group], flux_a[node][group],
                        symmetry_flux_tolerance * flux_a[node][group])
                << "node " << node << " group " << group;
        }
    }
}

} // namespace nts::test
