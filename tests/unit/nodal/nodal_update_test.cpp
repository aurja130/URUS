// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/interface_solve.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

// A reactor with widths `widths` along `axis` (0 x, 1 y, 2 z), one position across the other
// two axes; vacuum on the two faces of `axis`, reflective elsewhere.
[[nodiscard]] ReactorDescription slab_reactor(std::size_t axis, const std::vector<double>& widths) {
    std::array<BoundaryCondition, face_count> faces{};
    for (std::size_t a = 0; a < 3; ++a) {
        const BoundaryKind kind = (a == axis) ? BoundaryKind::vacuum : BoundaryKind::reflective;
        faces[2 * a] = boundary(kind);
        faces[(2 * a) + 1] = boundary(kind);
    }
    const std::vector<double> one = {10.0};
    return make_reactor(axis == 0 ? widths : one, axis == 1 ? widths : one,
                        axis == 2 ? widths : one, faces);
}

// A coupling state for the nodal update: the reactor, its node data, the flux in the
// unknown_index layout and the coupling of make_cmfd_coupling (every D̂ = 0).
struct Line {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
    std::vector<double> flux;
    CmfdCoupling coupling;
};

[[nodiscard]] Line make_line(ReactorDescription reactor, std::vector<NodeCrossSections> xs,
                             std::vector<double> flux) {
    CmfdCoupling coupling = make_cmfd_coupling(reactor, xs);
    return Line{.reactor = std::move(reactor),
                .xs = std::move(xs),
                .flux = std::move(flux),
                .coupling = std::move(coupling)};
}

// Two nodes of 15 cm along x, fuel and reflector, vacuum on both x faces.
[[nodiscard]] Line two_node_line(std::vector<double> flux) {
    return make_line(slab_reactor(0, uniform_widths(30.0, 2)),
                     {example_fuel(), example_reflector()}, std::move(flux));
}

[[nodiscard]] SolverOptions nodal_options(double relaxation) {
    SolverOptions options;
    options.kernel = KernelChoice::anm;
    options.coupling_relaxation = relaxation;
    return options;
}

NodalUpdateRecord update(Line& line, const SolverOptions& options, double k_eff) {
    return update_coupling_corrections(line.reactor, line.xs, options, line.flux, k_eff,
                                       line.coupling);
}

// Node-averaged flux of `node` (cm^-2 s^-1).
[[nodiscard]] Eigen::Vector2d average_of(const std::vector<double>& flux, std::size_t node) {
    return {flux[unknown_index(node, 0)], flux[unknown_index(node, 1)]};
}

// Discontinuity factors of `face`, one per group.
[[nodiscard]] Eigen::Vector2d factors_of(const NodeCrossSections& xs, Face face) {
    const std::size_t base = static_cast<std::size_t>(face) * energy_group_count;
    return {xs.discontinuity_factor[base], xs.discontinuity_factor[base + 1]};
}

// The nodal response of node `node` along x of a line (TM §5), ρ = 0, with the transverse leakage
// `transverse` (TM Eq. (5.4)) given per group.
[[nodiscard]] std::optional<NodeResponse>
x_response(const Line& line, std::size_t node, double k_eff, const Eigen::Vector2d& transverse) {
    NodeProblem problem;
    problem.width_cm = line.reactor.width_x_cm[node];
    problem.inverse_eigenvalue = 1.0 / k_eff;
    problem.average_flux = average_of(line.flux, node);
    problem.leakage_average = transverse;
    return node_response(NodeKernel::anm, line.xs[node], problem);
}

// TM Eq. (3.9): the leakage L_u = (J_u+ − J_u−) / h_u of `node` along `axis` (1 y, 2 z) per group,
// from the face currents of `coupling` (as it stands) and the flux of `line`.
[[nodiscard]] Eigen::Vector2d leakage_along(const Line& line, const CmfdCoupling& coupling,
                                            std::size_t node, std::size_t axis) {
    const double width = (axis == 1 ? line.reactor.width_y_cm : line.reactor.width_z_cm)[0];
    const auto minus = static_cast<Face>(2 * axis);
    const auto plus = static_cast<Face>((2 * axis) + 1);
    Eigen::Vector2d leak = Eigen::Vector2d::Zero();
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        leak[g] = (face_current(coupling, line.flux, node, plus, group) -
                   face_current(coupling, line.flux, node, minus, group)) /
                  width;
    }
    return leak;
}

void set_factors(NodeCrossSections& xs, Face face, double group1, double group2) {
    const std::size_t base = static_cast<std::size_t>(face) * energy_group_count;
    xs.discontinuity_factor[base] = group1;
    xs.discontinuity_factor[base + 1] = group2;
}

} // namespace

// With every face reflective, D̂ stays zero, no candidate is formed and nothing is counted.
TEST(NodalUpdate, ReflectiveBoxKeepsZeroCorrectionsUncounted) {
    std::array<BoundaryCondition, face_count> faces{};
    for (BoundaryCondition& face : faces) {
        face = boundary(BoundaryKind::reflective);
    }
    Line line =
        make_line(make_reactor({10.0}, {10.0}, {10.0}, faces), {example_fuel()}, {1.0, 0.5});
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);
    EXPECT_EQ(record.skipped_face_updates, 0);
    EXPECT_EQ(record.dominance_loss_faces, 0);
    EXPECT_EQ(record.largest_change, 0.0);
    for (const double d_hat : line.coupling.d_hat) {
        EXPECT_EQ(d_hat, 0.0);
    }
}

// An interior face is one face: both of its slots hold the same D̂ in each group.
TEST(NodalUpdate, InteriorFaceHoldsOneCorrectionInBothSlots) {
    Line line = two_node_line({1.0, 0.4, 0.6, 0.2});
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);
    EXPECT_GT(record.largest_change, 0.0);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        EXPECT_EQ(line.coupling.d_hat[face_slot(0, Face::x_plus, group)],
                  line.coupling.d_hat[face_slot(1, Face::x_minus, group)]);
    }
}

// TM Eqs. (4.1), (4.3), (4.5) with ω_D = 1: after the update the CMFD face current of every
// face equals the nodal current of the same face (interface_current or boundary_current).
TEST(NodalUpdate, AppliedCorrectionsReproduceTheNodalCurrents) {
    const double k_eff = 1.05;
    NodeCrossSections fuel = example_fuel();
    set_factors(fuel, Face::x_plus, 1.05, 0.92);
    NodeCrossSections reflector = example_reflector();
    set_factors(reflector, Face::x_minus, 0.97, 1.15);
    Line line = make_line(slab_reactor(0, uniform_widths(30.0, 2)), {fuel, reflector},
                          {1.0, 0.4, 0.6, 0.2});
    update(line, nodal_options(1.0), k_eff);

    const std::optional<NodeResponse> left = x_response(line, 0, k_eff, Eigen::Vector2d::Zero());
    const std::optional<NodeResponse> right = x_response(line, 1, k_eff, Eigen::Vector2d::Zero());
    if (!left.has_value() || !right.has_value()) {
        ADD_FAILURE() << "no nodal response for the two nodes";
        return;
    }
    const std::optional<Eigen::Vector2d> interior = interface_current(
        *left, *right, factors_of(line.xs[0], Face::x_plus), factors_of(line.xs[1], Face::x_minus));
    const std::optional<Eigen::Vector2d> left_boundary =
        boundary_current(*left, FaceSide::minus, line.coupling.faces[0][0].albedo,
                         factors_of(line.xs[0], Face::x_minus));
    const std::optional<Eigen::Vector2d> right_boundary =
        boundary_current(*right, FaceSide::plus, line.coupling.faces[1][1].albedo,
                         factors_of(line.xs[1], Face::x_plus));
    if (!interior.has_value() || !left_boundary.has_value() || !right_boundary.has_value()) {
        ADD_FAILURE() << "no interface or boundary current";
        return;
    }
    const Eigen::Vector2d& interior_current = *interior;
    const Eigen::Vector2d& left_current = *left_boundary;
    const Eigen::Vector2d& right_current = *right_boundary;

    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        EXPECT_NEAR(face_current(line.coupling, line.flux, 0, Face::x_plus, group),
                    interior_current[g], 1.0e-10);
        EXPECT_NEAR(face_current(line.coupling, line.flux, 1, Face::x_minus, group),
                    interior_current[g], 1.0e-10);
        EXPECT_NEAR(face_current(line.coupling, line.flux, 0, Face::x_minus, group),
                    left_current[g], 1.0e-10);
        EXPECT_NEAR(face_current(line.coupling, line.flux, 1, Face::x_plus, group),
                    right_current[g], 1.0e-10);
    }
}

// A face-group whose average fluxes sum to zero receives no candidate: its D̂ stays at the
// old value (zero) in that group, while the other group is updated. In group 0 the skipped
// face-groups are the interior face (both averages zero) and the two vacuum faces (average
// flux zero), exactly three. Reflective transverse faces return before counting.
TEST(NodalUpdate, ZeroFluxGroupIsNotUpdatedAndIsCounted) {
    Line line = two_node_line({0.0, 1.0, 0.0, 0.7});
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);
    for (std::size_t node = 0; node < 2; ++node) {
        for (std::size_t face = 0; face < face_count; ++face) {
            EXPECT_EQ(line.coupling.d_hat[face_slot(node, static_cast<Face>(face), 0)], 0.0);
        }
    }
    EXPECT_EQ(record.skipped_face_updates, 3);
    EXPECT_GT(record.largest_change, 0.0);
}

// TM §6.2 relaxation: from the same start, ω_D = 0.5 applies half of the candidate of ω_D = 1.
TEST(NodalUpdate, RelaxationAppliesTheStatedFractionOfTheChange) {
    Line full = two_node_line({1.0, 0.4, 0.6, 0.2});
    const NodalUpdateRecord full_record = update(full, nodal_options(1.0), 1.05);
    Line half = two_node_line({1.0, 0.4, 0.6, 0.2});
    const NodalUpdateRecord half_record = update(half, nodal_options(0.5), 1.05);

    ASSERT_GT(full_record.largest_change, 0.0);
    EXPECT_NEAR(half_record.largest_change, 0.5 * full_record.largest_change,
                1.0e-12 * full_record.largest_change);
    ASSERT_EQ(half.coupling.d_hat.size(), full.coupling.d_hat.size());
    for (std::size_t slot = 0; slot < full.coupling.d_hat.size(); ++slot) {
        EXPECT_NEAR(half.coupling.d_hat[slot], 0.5 * full.coupling.d_hat[slot],
                    1.0e-12 * (1.0 + std::abs(full.coupling.d_hat[slot])));
    }
}

// The dominance-loss count is the number of face-group pairs with |D̂_g| > D̃_g after the
// update; an interior face is visited once from its plus side and contributes once per group.
// The largest change from zero equals the largest applied D̂.
TEST(NodalUpdate, DominanceLossCountsFaceGroupPairs) {
    Line line = two_node_line({1.0, 0.4, 0.6, 0.2});
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);

    std::int64_t want_loss = 0;
    double want_largest = 0.0;
    for (std::size_t node = 0; node < line.reactor.node_count(); ++node) {
        for (std::size_t face = 0; face < face_count; ++face) {
            const bool plus = (face % 2) == 1;
            if (line.coupling.faces[node][face].neighbour >= 0 && !plus) {
                continue; // interior face, counted from its plus side
            }
            for (std::size_t group = 0; group < energy_group_count; ++group) {
                const std::size_t slot = face_slot(node, static_cast<Face>(face), group);
                const double d_hat = line.coupling.d_hat[slot];
                want_largest = std::max(want_largest, std::abs(d_hat));
                if (std::abs(d_hat) > line.coupling.d_tilde[slot]) {
                    ++want_loss;
                }
            }
        }
    }
    EXPECT_EQ(record.dominance_loss_faces, want_loss);
    EXPECT_DOUBLE_EQ(record.largest_change, want_largest);
}

// The nodal responses depend on the node width along the direction only: a line along y or z
// of the same nodes gives the same corrections on its own axis.
TEST(NodalUpdate, OneDimensionalLinesAlongYAndZGiveTheSameCorrections) {
    const std::vector<double> widths = uniform_widths(30.0, 2);
    const std::vector<double> flux = {1.0, 0.4, 0.6, 0.2};
    Line along_x = make_line(slab_reactor(0, widths), {example_fuel(), example_reflector()}, flux);
    update(along_x, nodal_options(1.0), 1.05);
    for (const std::size_t axis : {std::size_t{1}, std::size_t{2}}) {
        Line along =
            make_line(slab_reactor(axis, widths), {example_fuel(), example_reflector()}, flux);
        update(along, nodal_options(1.0), 1.05);
        for (std::size_t node = 0; node < 2; ++node) {
            for (std::size_t side = 0; side < 2; ++side) {
                for (std::size_t group = 0; group < energy_group_count; ++group) {
                    const std::size_t x_slot = face_slot(node, static_cast<Face>(side), group);
                    const std::size_t u_slot =
                        face_slot(node, static_cast<Face>((2 * axis) + side), group);
                    EXPECT_NEAR(along.coupling.d_hat[u_slot], along_x.coupling.d_hat[x_slot],
                                1.0e-12 * (1.0 + std::abs(along_x.coupling.d_hat[x_slot])));
                }
            }
        }
    }
}

// Numbering is arbitrary: reversing the node order (and the flux with it) maps the corrections of
// the two vacuum faces onto each other with the sign reversed. D̂ is defined along +u (TM Eqs.
// (4.3), (5.26)); mirroring maps J → −J and φ_l ↔ φ_r, so D̂ → −D̂.
TEST(NodalUpdate, MirroredNumberingGivesMirroredCorrections) {
    const std::vector<NodeCrossSections> xs = {example_fuel(), example_fuel(), example_reflector()};
    const std::vector<double> flux = {1.0, 0.4, 0.8, 0.3, 0.5, 0.2};
    Line original = make_line(slab_reactor(0, uniform_widths(30.0, 3)), xs, flux);
    update(original, nodal_options(1.0), 1.05);

    const std::vector<NodeCrossSections> mirrored_xs = {example_reflector(), example_fuel(),
                                                        example_fuel()};
    std::vector<double> mirrored_flux(flux.size());
    for (std::size_t node = 0; node < 3; ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            mirrored_flux[unknown_index(2 - node, group)] = flux[unknown_index(node, group)];
        }
    }
    Line mirrored = make_line(slab_reactor(0, uniform_widths(30.0, 3)), mirrored_xs, mirrored_flux);
    update(mirrored, nodal_options(1.0), 1.05);

    for (std::size_t node = 0; node < 3; ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            EXPECT_NEAR(
                mirrored.coupling.d_hat[face_slot(2 - node, Face::x_plus, group)],
                -original.coupling.d_hat[face_slot(node, Face::x_minus, group)],
                1.0e-12 *
                    (1.0 +
                     std::abs(original.coupling.d_hat[face_slot(node, Face::x_minus, group)])));
            EXPECT_NEAR(
                mirrored.coupling.d_hat[face_slot(2 - node, Face::x_minus, group)],
                -original.coupling.d_hat[face_slot(node, Face::x_plus, group)],
                1.0e-12 *
                    (1.0 +
                     std::abs(original.coupling.d_hat[face_slot(node, Face::x_plus, group)])));
        }
    }
}

// TM Eq. (5.4) with the transverse leakage of TM Eq. (3.9): the x-problem of each node takes
// L_y + L_z from the face currents of the coupling before the second update writes D̂. Vacuum y
// faces make L_y non-zero, so a missing axis, a sign error, or currents read after a D̂ write
// changes the x-face corrections that TM Eqs. (4.3), (5.26) give from the same inputs.
TEST(NodalUpdate, TransverseLeakageEntersEachNodalResponse) {
    const double k_eff = 1.05;
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    Line line = make_line(make_reactor(uniform_widths(30.0, 2), std::vector<double>{10.0},
                                       std::vector<double>{10.0}, faces),
                          {example_fuel(), example_reflector()}, {1.0, 0.4, 0.6, 0.2});
    update(line, nodal_options(1.0), k_eff);
    // The currents of the second update are those of this copy, taken before it writes D̂.
    const CmfdCoupling before = line.coupling;
    update(line, nodal_options(1.0), k_eff);

    ASSERT_GT(leakage_along(line, before, 0, 1).norm(), 0.0);
    ASSERT_GT(leakage_along(line, before, 1, 1).norm(), 0.0);
    const Eigen::Vector2d transverse_left =
        leakage_along(line, before, 0, 1) + leakage_along(line, before, 0, 2);
    const Eigen::Vector2d transverse_right =
        leakage_along(line, before, 1, 1) + leakage_along(line, before, 1, 2);
    const std::optional<NodeResponse> left = x_response(line, 0, k_eff, transverse_left);
    const std::optional<NodeResponse> right = x_response(line, 1, k_eff, transverse_right);
    if (!left.has_value() || !right.has_value()) {
        ADD_FAILURE() << "no nodal response for the two nodes";
        return;
    }
    const std::optional<Eigen::Vector2d> interior = interface_current(
        *left, *right, factors_of(line.xs[0], Face::x_plus), factors_of(line.xs[1], Face::x_minus));
    const std::optional<Eigen::Vector2d> left_boundary = boundary_current(
        *left, FaceSide::minus, before.faces[0][0].albedo, factors_of(line.xs[0], Face::x_minus));
    const std::optional<Eigen::Vector2d> right_boundary = boundary_current(
        *right, FaceSide::plus, before.faces[1][1].albedo, factors_of(line.xs[1], Face::x_plus));
    if (!interior.has_value() || !left_boundary.has_value() || !right_boundary.has_value()) {
        ADD_FAILURE() << "no interface or boundary current";
        return;
    }
    const Eigen::Vector2d& interior_current = *interior;
    const Eigen::Vector2d& left_current = *left_boundary;
    const Eigen::Vector2d& right_current = *right_boundary;
    const Eigen::Vector2d phi_left = average_of(line.flux, 0);
    const Eigen::Vector2d phi_right = average_of(line.flux, 1);

    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        const double want_interior = interior_coupling_correction(
            interior_current[g], before.d_tilde[face_slot(0, Face::x_plus, group)], phi_left[g],
            phi_right[g]);
        EXPECT_NEAR(line.coupling.d_hat[face_slot(0, Face::x_plus, group)], want_interior, 1.0e-12);
        EXPECT_NEAR(line.coupling.d_hat[face_slot(1, Face::x_minus, group)], want_interior,
                    1.0e-12);
        const double want_left = boundary_coupling_correction(
            left_current[g], before.d_tilde[face_slot(0, Face::x_minus, group)], phi_left[g],
            FaceSide::minus);
        EXPECT_NEAR(line.coupling.d_hat[face_slot(0, Face::x_minus, group)], want_left, 1.0e-12);
        const double want_right = boundary_coupling_correction(
            right_current[g], before.d_tilde[face_slot(1, Face::x_plus, group)], phi_right[g],
            FaceSide::plus);
        EXPECT_NEAR(line.coupling.d_hat[face_slot(1, Face::x_plus, group)], want_right, 1.0e-12);
    }
}

} // namespace nts::test
