// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// Two-group one-dimensional nodal slab (milestone 1.5): fuel 0-120 cm, reflector 120-150 cm,
// reflective at x = 0 and Marshak vacuum at x = 150 cm. The analytic eigenvalue and node
// fluxes of tests/verification/nodal_slab_reference.csv are the reference; the kernel errors
// are those of the TM §19.1 script (ANM exact, NEM and the zero-correction kernel off by the
// stated pcm).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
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
#include <numeric>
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
// `transverse_cm` are the node widths of the two other axes; {1.0} is the one-dimensional slab.
struct SlabCase {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
    std::vector<std::size_t> axial; // axial node of each node, in the reference order
    std::vector<double> volume_cm3; // axial width times column area of each node
    double transverse_area_cm2 = 1.0;
};

// Reflective everywhere except along `axis`: reflective at the origin and vacuum at 150 cm, or
// the reverse when `mirrored`.
[[nodiscard]] std::array<BoundaryCondition, face_count> slab_faces(std::size_t axis,
                                                                   bool mirrored) {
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
    return faces;
}

// Fuel or reflector data of one node, with its discontinuity factors on every face when
// `factored`.
[[nodiscard]] NodeCrossSections slab_cross_sections(bool fuel, bool factored) {
    NodeCrossSections xs = fuel ? make_cross_sections(1.5, 0.4, 0.01, 0.085, 0.02, 0.0, 0.135)
                                : make_cross_sections(2.0, 0.3, 0.0, 0.01, 0.04, 0.0, 0.0);
    if (factored) {
        const std::array<double, energy_group_count> factor =
            fuel ? std::array<double, energy_group_count>{1.05, 0.92}
                 : std::array<double, energy_group_count>{0.97, 1.15};
        for (std::size_t face = 0; face < face_count; ++face) {
            xs.discontinuity_factor[face * energy_group_count] = factor[0];
            xs.discontinuity_factor[(face * energy_group_count) + 1] = factor[1];
        }
    }
    return xs;
}

[[nodiscard]] SlabCase build_slab(double node_width_cm, bool factored, std::size_t axis,
                                  bool mirrored, const std::vector<double>& transverse_cm = {1.0}) {
    const auto count = static_cast<std::size_t>(std::lround(slab_cm / node_width_cm));

    // Material per axial node in the reference order: fuel where the node centre is below 120 cm.
    std::vector<bool> fuel(count);
    for (std::size_t node = 0; node < count; ++node) {
        fuel[node] = (static_cast<double>(node) + 0.5) * node_width_cm < fuel_cm;
    }
    if (mirrored) {
        std::ranges::reverse(fuel);
    }

    const std::array<BoundaryCondition, face_count> faces = slab_faces(axis, mirrored);

    std::array<std::vector<double>, 3> widths{transverse_cm, transverse_cm, transverse_cm};
    widths[axis] = std::vector<double>(count, node_width_cm);
    double transverse_area = 1.0;
    for (std::size_t a = 0; a < 3; ++a) {
        if (a != axis) {
            transverse_area *= std::accumulate(transverse_cm.begin(), transverse_cm.end(), 0.0);
        }
    }
    SlabCase slab{.reactor = make_reactor(widths[0], widths[1], widths[2], faces),
                  .xs = {},
                  .axial = {},
                  .volume_cm3 = {},
                  .transverse_area_cm2 = transverse_area};

    // Node k of the solver is position k with x fastest: i + nx (j + ny k).
    const std::size_t nx = widths[0].size();
    const std::size_t ny = widths[1].size();
    const std::size_t positions = nx * ny * widths[2].size();
    for (std::size_t position = 0; position < positions; ++position) {
        const std::array<std::size_t, 3> at{position % nx, (position / nx) % ny,
                                            position / (nx * ny)};
        const std::size_t axial_node = at[axis];
        double column_area = 1.0;
        for (std::size_t a = 0; a < 3; ++a) {
            if (a != axis) {
                column_area *= widths[a][at[a]];
            }
        }
        slab.xs.push_back(slab_cross_sections(fuel[axial_node], factored));
        slab.axial.push_back(axial_node);
        slab.volume_cm3.push_back(node_width_cm * column_area);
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
                                WielandtShiftRule rule,
                                std::optional<double> k_ref = std::nullopt) {
    SolverOptions options = verification_options();
    options.kernel = kernel;
    options.wielandt_shift_rule = rule;
    const SteadyState state = solve_steady_state(slab.reactor, slab.xs, options, thermal_power_w,
                                                 Parallelism(NTS_TEST_THREADS));
    print_run(label, state, k_ref);
    EXPECT_EQ(state.convergence.skipped_face_updates, 0) << label;
    return state;
}

// Node fluxes scaled as the reference: Σ_n h_n (νΣf1 φ1 + νΣf2 φ2) = 1 per unit transverse area.
// The production is summed over node volumes, so it equals the transverse area times that sum.
[[nodiscard]] std::vector<std::array<double, energy_group_count>>
normalized_flux(const SlabCase& slab, const SteadyState& state) {
    double production = 0.0;
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            production += slab.volume_cm3[node] * slab.xs[node].nu_fission_per_cm[group] *
                          state.flux[unknown_index(node, group)];
        }
    }
    std::vector<std::array<double, energy_group_count>> flux(slab.xs.size());
    for (std::size_t node = 0; node < slab.xs.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            flux[node][group] =
                state.flux[unknown_index(node, group)] * slab.transverse_area_cm2 / production;
        }
    }
    return flux;
}

[[nodiscard]] double pcm_error(double k_eff, double k_ref) {
    return 1.0e5 * (k_eff - k_ref);
}

// Every node against the reference node of its axial layer (the transverse layers are the same).
void expect_reference_fluxes(const std::vector<std::array<double, energy_group_count>>& flux,
                             const std::vector<std::size_t>& axial, const ReferenceMesh& reference,
                             const std::string& label) {
    ASSERT_EQ(flux.size(), axial.size()) << label;
    for (std::size_t node = 0; node < flux.size(); ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            const double want = reference.flux[axial[node]][group];
            EXPECT_NEAR(flux[node][group], want, anm_flux_tolerance * want)
                << label << " node " << node << " group " << group;
        }
    }
}

// Transverse node widths of the thin three-dimensional slab: two nodes per transverse axis.
[[nodiscard]] std::vector<double> thin_transverse_cm() {
    return {7.0, 13.0};
}

[[nodiscard]] std::string
shift_rule_test_name(const testing::TestParamInfo<WielandtShiftRule>& info) {
    return std::string(wielandt_shift_rule_name(info.param));
}

class NodalSlab : public testing::TestWithParam<WielandtShiftRule> {};

// One face's factor matrix [[f11, 0], [f21, f22]] (TM Eq. (5.29)).
void set_matrix(NodeCrossSections& xs, std::size_t face, double f11, double f21, double f22) {
    xs.discontinuity_factor[face * energy_group_count] = f11;
    xs.discontinuity_factor[(face * energy_group_count) + 1] = f22;
    xs.thermal_factor_from_fast[face] = f21;
}

// The slab with the factor matrices of the reference case `matrix` on the reflector's faces along
// `axis`, the vacuum face having its own, and a matrix that must not matter on its other faces. The
// fuel keeps its factors.
SlabCase with_matrix(SlabCase slab, std::size_t axis, bool mirrored) {
    for (NodeCrossSections& xs : slab.xs) {
        if (xs.nu_fission_per_cm[1] > 0.0) {
            continue;
        }
        for (std::size_t face = 0; face < face_count; ++face) {
            if (face / 2 == axis) {
                set_matrix(xs, face, 0.97, -0.16, 0.53);
            } else {
                set_matrix(xs, face, 3.0, 5.0, 2.0);
            }
        }
    }
    // Faces in the order minus, plus per axis; nodes ascend along the axis.
    if (mirrored) {
        set_matrix(slab.xs.front(), 2 * axis, 0.9, 0.1, 0.7);
    } else {
        set_matrix(slab.xs.back(), (2 * axis) + 1, 0.9, 0.1, 0.7);
    }
    return slab;
}

} // namespace

// ANM reproduces the analytic eigenvalue and node fluxes on both meshes, with and without
// discontinuity factors.
TEST_P(NodalSlab, AnmReproducesTheAnalyticSlab) {
    for (const bool factored : {false, true}) {
        for (const double width : {30.0, 15.0}) {
            const std::string case_name = factored ? "factors" : "no_factors";
            const std::string label = case_name + " " + std::to_string(width) + " cm";
            const ReferenceMesh reference = reference_mesh(case_name, width);
            const SlabCase slab = build_slab(width, factored, 0, false);
            const SteadyState state =
                solve(label, slab, KernelChoice::anm, GetParam(), reference.k_eff);

            ASSERT_TRUE(state.convergence.converged) << label;
            EXPECT_GE(state.convergence.nodal_updates, 1) << label;
            const double k_tolerance =
                factored ? anm_k_tolerance_factors : anm_k_tolerance_no_factors;
            EXPECT_LE(std::abs((state.k_eff / reference.k_eff) - 1.0), k_tolerance) << label;
            expect_reference_fluxes(normalized_flux(slab, state), slab.axial, reference, label);
        }
    }
}

// A factor matrix on every reflector face (TM Eq. (5.29)) and another one on the vacuum face: ANM
// reproduces the analytic slab along every axis and mirrored. The transverse faces, reflective,
// carry a third one that must not matter, so each face takes its own matrix.
TEST_P(NodalSlab, AnmReproducesTheAnalyticSlabWithAFactorMatrix) {
    for (const double width : {30.0, 15.0}) {
        const ReferenceMesh reference = reference_mesh("matrix", width);
        for (const std::size_t axis : {std::size_t{0}, std::size_t{1}, std::size_t{2}}) {
            for (const bool mirrored : {false, true}) {
                const std::string label = "matrix " + std::to_string(width) + " cm axis " +
                                          std::to_string(axis) + (mirrored ? " mirrored" : "");
                const SlabCase slab =
                    with_matrix(build_slab(width, true, axis, mirrored), axis, mirrored);
                const SteadyState state =
                    solve(label, slab, KernelChoice::anm, GetParam(), reference.k_eff);
                ASSERT_TRUE(state.convergence.converged) << label;
                EXPECT_LE(std::abs((state.k_eff / reference.k_eff) - 1.0), anm_k_tolerance_factors)
                    << label;
                if (!mirrored) {
                    expect_reference_fluxes(normalized_flux(slab, state), slab.axial, reference,
                                            label);
                }
            }
        }
    }
}

// The thin three-dimensional slab: each axial layer split into two transverse nodes per axis, with
// reflective transverse faces. The flux does not depend on y or z, so the transverse leakage of the
// x problem vanishes; along y and z the shape vanishes too, since the mirror images of equal
// leakage give ρ1 = ρ2 = 0. ANM then reproduces the one-dimensional reference node by node.
TEST_P(NodalSlab, ThinThreeDimensionalSlabReproducesTheAnalyticSlab) {
    for (const bool factored : {false, true}) {
        for (const double width : {30.0, 15.0}) {
            const std::string case_name = factored ? "factors" : "no_factors";
            const std::string label = "thin 3d " + case_name + " " + std::to_string(width) + " cm";
            const ReferenceMesh reference = reference_mesh(case_name, width);
            const SlabCase slab = build_slab(width, factored, 0, false, thin_transverse_cm());
            const SteadyState state =
                solve(label, slab, KernelChoice::anm, GetParam(), reference.k_eff);

            ASSERT_TRUE(state.convergence.converged) << label;
            EXPECT_GE(state.convergence.nodal_updates, 1) << label;
            const double k_tolerance =
                factored ? anm_k_tolerance_factors : anm_k_tolerance_no_factors;
            EXPECT_LE(std::abs((state.k_eff / reference.k_eff) - 1.0), k_tolerance) << label;
            expect_reference_fluxes(normalized_flux(slab, state), slab.axial, reference, label);
        }
    }
}

// NEM errors of the TM §19.1 script on the undecorated slab: −8.9 pcm (30 cm), −1.0 (15 cm). The
// thin three-dimensional slab: the transverse leakage of its x problem vanishes and, along y and
// z, its shape vanishes, so it carries the same errors.
TEST_P(NodalSlab, NemErrorMatchesTheTheoryManualScript) {
    struct Expected {
        double width;
        double pcm;
    };
    const std::array<Expected, 2> expected{Expected{.width = 30.0, .pcm = -8.91},
                                           Expected{.width = 15.0, .pcm = -1.03}};
    const std::array<std::vector<double>, 2> layouts{std::vector<double>{1.0},
                                                     thin_transverse_cm()};
    for (const auto& [width, pcm] : expected) {
        for (const auto& transverse : layouts) {
            const std::string label = std::string("nem ") +
                                      (transverse.size() == 1 ? "1d " : "thin 3d ") +
                                      std::to_string(width) + " cm";
            const ReferenceMesh reference = reference_mesh("no_factors", width);
            const SteadyState state = solve(label, build_slab(width, false, 0, false, transverse),
                                            KernelChoice::nem, GetParam(), reference.k_eff);
            ASSERT_TRUE(state.convergence.converged) << label;
            EXPECT_NEAR(pcm_error(state.k_eff, reference.k_eff), pcm, quoted_pcm_tolerance)
                << label;
        }
    }
}

// The zero-correction kernel (finite difference, D̂ = 0): +32.9 pcm (30 cm), −17.6 pcm (15 cm). As
// for NEM, the thin three-dimensional slab carries the same errors.
TEST_P(NodalSlab, FiniteDifferenceErrorMatchesTheTheoryManualScript) {
    struct Expected {
        double width;
        double pcm;
    };
    const std::array<Expected, 2> expected{Expected{.width = 30.0, .pcm = 32.9},
                                           Expected{.width = 15.0, .pcm = -17.6}};
    const std::array<std::vector<double>, 2> layouts{std::vector<double>{1.0},
                                                     thin_transverse_cm()};
    for (const auto& [width, pcm] : expected) {
        for (const auto& transverse : layouts) {
            const std::string label = std::string("finite difference ") +
                                      (transverse.size() == 1 ? "1d " : "thin 3d ") +
                                      std::to_string(width) + " cm";
            const ReferenceMesh reference = reference_mesh("no_factors", width);
            const SteadyState state =
                solve(label, build_slab(width, false, 0, false, transverse),
                      KernelChoice::finite_difference, GetParam(), reference.k_eff);
            ASSERT_TRUE(state.convergence.converged) << label;
            EXPECT_EQ(state.convergence.nodal_updates, 0) << label;
            EXPECT_NEAR(pcm_error(state.k_eff, reference.k_eff), pcm, quoted_pcm_tolerance)
                << label;
        }
    }
}

// The 1D problem along y or z is the same problem as along x.
TEST_P(NodalSlab, SlabAlongYAndZGivesTheSameSolutionAsAlongX) {
    const SlabCase along_x = build_slab(30.0, true, 0, false);
    const SteadyState reference = solve("along x 30 cm", along_x, KernelChoice::anm, GetParam());
    ASSERT_TRUE(reference.convergence.converged);
    const auto flux_x = normalized_flux(along_x, reference);
    for (const std::size_t axis : {std::size_t{1}, std::size_t{2}}) {
        const SlabCase along = build_slab(30.0, true, axis, false);
        const SteadyState state = solve("axis " + std::to_string(axis), along, KernelChoice::anm,
                                        GetParam(), reference.k_eff);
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
TEST_P(NodalSlab, MirroredSlabGivesTheSameEigenvalueAndReversedFluxes) {
    const SlabCase original = build_slab(30.0, true, 0, false);
    const SlabCase mirrored = build_slab(30.0, true, 0, true);
    const SteadyState a = solve("mirror original", original, KernelChoice::anm, GetParam());
    const SteadyState b =
        solve("mirror reversed", mirrored, KernelChoice::anm, GetParam(), a.k_eff);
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

INSTANTIATE_TEST_SUITE_P(, NodalSlab,
                         testing::Values(WielandtShiftRule::safeguarded, WielandtShiftRule::parcs),
                         shift_rule_test_name);

} // namespace nts::test
