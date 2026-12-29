// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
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
#include <bit>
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
                                       line.coupling, Parallelism::serial());
}

// Node-averaged flux of `node` (cm^-2 s^-1).
[[nodiscard]] Eigen::Vector2d average_of(const std::vector<double>& flux, std::size_t node) {
    return {flux[unknown_index(node, 0)], flux[unknown_index(node, 1)]};
}

// Discontinuity factors of `face`, one per group.
[[nodiscard]] Eigen::Matrix2d factors_of(const NodeCrossSections& xs, Face face) {
    const std::size_t base = static_cast<std::size_t>(face) * energy_group_count;
    Eigen::Matrix2d factor = Eigen::Matrix2d::Zero();
    factor(0, 0) = xs.discontinuity_factor[base];
    factor(1, 1) = xs.discontinuity_factor[base + 1];
    factor(1, 0) = xs.thermal_factor_from_fast[static_cast<std::size_t>(face)];
    return factor;
}

// The nodal response of node `node` along x of a line (TM §5) with the transverse leakage
// `transverse` (TM Eq. (5.4)) and the shape `shape` (ρ1, ρ2 of TM Eqs. (5.5)–(5.6)), per group.
[[nodiscard]] std::optional<NodeResponse> x_response(const Line& line, std::size_t node,
                                                     double k_eff,
                                                     const Eigen::Vector2d& transverse,
                                                     const TransverseShape& shape) {
    NodeProblem problem;
    problem.width_cm = line.reactor.width_x_cm[node];
    problem.inverse_eigenvalue = 1.0 / k_eff;
    problem.average_flux = average_of(line.flux, node);
    problem.leakage_average = transverse;
    problem.leakage_linear = shape.linear;
    problem.leakage_quadratic = shape.quadratic;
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

// A library albedo can become zero during a solve; the correction left from before then goes, or
// the reflective face would leak through it (TM §4.2).
TEST(NodalUpdate, AFaceWhoseAlbedoBecameZeroLosesItsCorrection) {
    std::array<BoundaryCondition, face_count> faces{};
    for (BoundaryCondition& face : faces) {
        face = boundary(BoundaryKind::reflective);
    }
    Line line =
        make_line(make_reactor({10.0}, {10.0}, {10.0}, faces), {example_fuel()}, {1.0, 0.5});
    line.coupling.d_hat[face_slot(0, Face::x_plus, 0)] = 0.1;
    line.coupling.d_hat[face_slot(0, Face::x_plus, 1)] = -0.2;
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);
    EXPECT_EQ(record.largest_change, 0.2);
    EXPECT_EQ(record.skipped_face_updates, 0);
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

    const std::optional<NodeResponse> left =
        x_response(line, 0, k_eff, Eigen::Vector2d::Zero(), TransverseShape{});
    const std::optional<NodeResponse> right =
        x_response(line, 1, k_eff, Eigen::Vector2d::Zero(), TransverseShape{});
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

// TM §18.4: the largest coupling-correction ratio is the maximum of |D̂_g| / D̃_g over the
// face-group pairs of the dominance count, after the update; pairs with D̃_g = 0 are left out.
TEST(NodalUpdate, LargestCouplingCorrectionRatioIsTheMaxOverDominanceFaces) {
    Line line = two_node_line({1.0, 0.4, 0.6, 0.2});
    const NodalUpdateRecord record = update(line, nodal_options(1.0), 1.05);

    double want_largest_ratio = 0.0;
    for (std::size_t node = 0; node < line.reactor.node_count(); ++node) {
        for (std::size_t face = 0; face < face_count; ++face) {
            const bool plus = (face % 2) == 1;
            if (line.coupling.faces[node][face].neighbour >= 0 && !plus) {
                continue; // interior face, counted from its plus side
            }
            for (std::size_t group = 0; group < energy_group_count; ++group) {
                const std::size_t slot = face_slot(node, static_cast<Face>(face), group);
                if (line.coupling.d_tilde[slot] > 0.0) {
                    want_largest_ratio =
                        std::max(want_largest_ratio,
                                 std::abs(line.coupling.d_hat[slot]) / line.coupling.d_tilde[slot]);
                }
            }
        }
    }
    ASSERT_GT(want_largest_ratio, 0.0);
    EXPECT_EQ(record.largest_coupling_correction_ratio, want_largest_ratio);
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

// The x-face corrections of a two-node line against the nodal responses of TM §5.1–5.2. Two updates
// run with vacuum on the x faces and reflective y and z faces, so L_y and L_z are non-zero once D̂
// is set and ℓ̄ = L_y + L_z differs between fuel and reflector. The second update's currents are
// those of `before`, a copy taken before it writes D̂. With quadratic leakage the x-shape ρ1, ρ2 of
// each node comes from TM Eqs. (5.5)–(5.6) with the neighbour along x, or from the
// missing-neighbour rule (O7) at the vacuum faces; with flat leakage ρ1 = ρ2 = 0.
namespace {

void expect_transverse_leakage_enters_responses(const std::vector<double>& widths,
                                                TransverseLeakage leakage) {
    const double k_eff = 1.05;
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::vacuum),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    Line line =
        make_line(make_reactor(widths, std::vector<double>{10.0}, std::vector<double>{10.0}, faces),
                  {example_fuel(), example_reflector()}, {1.0, 0.4, 0.6, 0.2});
    SolverOptions options = nodal_options(1.0);
    options.transverse_leakage = leakage;
    update(line, options, k_eff);
    // The currents of the second update are those of this copy, taken before it writes D̂.
    const CmfdCoupling before = line.coupling;
    update(line, options, k_eff);

    ASSERT_GT(leakage_along(line, before, 0, 1).norm(), 0.0);
    ASSERT_GT(leakage_along(line, before, 1, 1).norm(), 0.0);
    const Eigen::Vector2d transverse_left =
        leakage_along(line, before, 0, 1) + leakage_along(line, before, 0, 2);
    const Eigen::Vector2d transverse_right =
        leakage_along(line, before, 1, 1) + leakage_along(line, before, 1, 2);
    const bool quadratic = leakage == TransverseLeakage::quadratic;
    const NeighbourLeakage right_as_plus{.average = transverse_right,
                                         .width_ratio = widths[1] / widths[0]};
    const NeighbourLeakage left_as_minus{.average = transverse_left,
                                         .width_ratio = widths[0] / widths[1]};
    const TransverseShape left_shape =
        quadratic ? transverse_shape(
                        transverse_left,
                        missing_neighbour_leakage(transverse_left, before.faces[0][0].albedo),
                        right_as_plus)
                  : TransverseShape{};
    const TransverseShape right_shape =
        quadratic ? transverse_shape(
                        transverse_right, left_as_minus,
                        missing_neighbour_leakage(transverse_right, before.faces[1][1].albedo))
                  : TransverseShape{};
    const std::optional<NodeResponse> left =
        x_response(line, 0, k_eff, transverse_left, left_shape);
    const std::optional<NodeResponse> right =
        x_response(line, 1, k_eff, transverse_right, right_shape);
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

} // namespace

// TM Eq. (5.4) with the transverse leakage of TM Eq. (3.9): the x-problem of each node takes
// L_y + L_z from the face currents of the coupling before the second update writes D̂. Vacuum y
// faces make L_y non-zero, so a missing axis, a sign error, or currents read after a D̂ write
// changes the x-face corrections that TM Eqs. (4.3), (5.26) give from the same inputs.
TEST(NodalUpdate, FlatTransverseLeakageEntersEachNodalResponseWithoutShape) {
    expect_transverse_leakage_enters_responses(uniform_widths(30.0, 2), TransverseLeakage::flat);
}

// TM Eqs. (5.5)–(5.6): the quadratic shape of the nodes along x is added to the responses.
TEST(NodalUpdate, QuadraticTransverseLeakageEntersEachNodalResponse) {
    expect_transverse_leakage_enters_responses(uniform_widths(30.0, 2),
                                               TransverseLeakage::quadratic);
}

// TM Eq. (5.5): the neighbour's width ratio r± = h±/h enters the shape of a non-uniform mesh.
TEST(NodalUpdate, QuadraticShapeUsesTheWidthRatioOfTheNeighbour) {
    expect_transverse_leakage_enters_responses(std::vector<double>{10.0, 20.0},
                                               TransverseLeakage::quadratic);
}

// TM Eqs. (5.5)–(5.6) on a non-uniform mesh: the shape reproduces both neighbours' ℓ̄. The oracle is
// the quadratic ℓ̄ + ρ1 ξ + ρ2 (3ξ² − ¼) averaged over each neighbour's extent in ξ (in units of h):
// [½, ½ + r+] for the plus side and [−½ − r−, −½] for the minus side, with the means
// ½(1 + r+), ½ + 3r+/2 + r+² and −½(1 + r−), ½ + 3r−/2 + r−² of ξ and 3ξ² − ¼.
TEST(NodalUpdate, TransverseShapeReproducesBothNonUniformNeighbours) {
    const Eigen::Vector2d self(2.0, -1.0);
    const NeighbourLeakage minus{.average = Eigen::Vector2d(-3.0, 4.0), .width_ratio = 0.5};
    const NeighbourLeakage plus{.average = Eigen::Vector2d(5.0, 0.5), .width_ratio = 2.0};
    const TransverseShape shape = transverse_shape(self, minus, plus);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        const double a = shape.linear[g];
        const double b = shape.quadratic[g];
        const double r_plus = plus.width_ratio;
        const double r_minus = minus.width_ratio;
        const double plus_average = self[g] + ((a * (1.0 + r_plus)) / 2.0) +
                                    (b * (0.5 + (1.5 * r_plus) + (r_plus * r_plus)));
        const double minus_average = self[g] - ((a * (1.0 + r_minus)) / 2.0) +
                                     (b * (0.5 + (1.5 * r_minus) + (r_minus * r_minus)));
        EXPECT_NEAR(plus_average, plus.average[g], 1.0e-12);
        EXPECT_NEAR(minus_average, minus.average[g], 1.0e-12);
    }
}

// TM Eqs. (5.5)–(5.6) on a uniform mesh: ρ1 = ½(ℓ̄+ − ℓ̄−) and ρ2 = (ℓ̄+ + ℓ̄− − 2ℓ̄)/6.
TEST(NodalUpdate, TransverseShapeOnAUniformMeshIsTheSimpleDifference) {
    const Eigen::Vector2d self(1.0, 2.0);
    const Eigen::Vector2d minus_average(0.5, 3.0);
    const Eigen::Vector2d plus_average(4.0, 1.0);
    const TransverseShape shape =
        transverse_shape(self, {.average = minus_average}, {.average = plus_average});
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        EXPECT_NEAR(shape.linear[g], 0.5 * (plus_average[g] - minus_average[g]), 1.0e-12);
        EXPECT_NEAR(shape.quadratic[g],
                    (plus_average[g] + minus_average[g] - (2.0 * self[g])) / 6.0, 1.0e-12);
    }
}

// TM §5.2 and O7: a missing neighbour is the mirror image (ℓ̄_g of the node) in each group whose
// albedo is zero and the zero-leakage ghost otherwise, with r± = 1.
TEST(NodalUpdate, MissingNeighbourMirrorsZeroAlbedoGroupsAndGhostsTheRest) {
    const Eigen::Vector2d self(2.0, 3.0);
    const NeighbourLeakage mirrored = missing_neighbour_leakage(self, {0.0, 0.0});
    EXPECT_DOUBLE_EQ(mirrored.average[0], 2.0);
    EXPECT_DOUBLE_EQ(mirrored.average[1], 3.0);
    EXPECT_DOUBLE_EQ(mirrored.width_ratio, 1.0);
    const NeighbourLeakage mixed = missing_neighbour_leakage(self, {0.0, 0.5});
    EXPECT_DOUBLE_EQ(mixed.average[0], 2.0);
    EXPECT_DOUBLE_EQ(mixed.average[1], 0.0);
    EXPECT_DOUBLE_EQ(mixed.width_ratio, 1.0);
    const NeighbourLeakage ghost = missing_neighbour_leakage(self, {0.3, 0.7});
    EXPECT_DOUBLE_EQ(ghost.average[0], 0.0);
    EXPECT_DOUBLE_EQ(ghost.average[1], 0.0);
    EXPECT_DOUBLE_EQ(ghost.width_ratio, 1.0);
}

// A node whose neighbours are both mirror images has the same ℓ̄ on both sides: no shape.
TEST(NodalUpdate, MirroredNeighboursGiveNoTransverseShape) {
    const Eigen::Vector2d self(1.5, 2.5);
    const NeighbourLeakage mirror = missing_neighbour_leakage(self, {0.0, 0.0});
    const TransverseShape shape = transverse_shape(self, mirror, mirror);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        EXPECT_DOUBLE_EQ(shape.linear[g], 0.0);
        EXPECT_DOUBLE_EQ(shape.quadratic[g], 0.0);
    }
}

namespace {

// The plane test: 3 x 3 positions, one node thick along z; the position of cell (i, j) is
// i + 3 j, and the excluded position is the corner (2, 2) = 8.
constexpr std::size_t plane_size = 3;

[[nodiscard]] std::optional<std::size_t> node_at(const ReactorDescription& reactor,
                                                 std::size_t position) {
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        if (reactor.node_positions[node] == position) {
            return node;
        }
    }
    return std::nullopt;
}

// Width h_u (cm) of `node` along `axis` (0 x, 1 y, 2 z).
[[nodiscard]] double plane_width(const ReactorDescription& reactor, std::size_t node,
                                 std::size_t axis) {
    const std::size_t position = reactor.node_positions[node];
    if (axis == 0) {
        return reactor.width_x_cm[position % plane_size];
    }
    if (axis == 1) {
        return reactor.width_y_cm[(position / plane_size) % plane_size];
    }
    return reactor.width_z_cm[position / (plane_size * plane_size)];
}

// The face of `axis` (0 x, 1 y, 2 z) on the plus or minus side, in Face order.
[[nodiscard]] Face plane_face(std::size_t axis, bool plus) {
    return static_cast<Face>((2 * axis) + (plus ? 1U : 0U));
}

// The node across the face of `node` along `axis` (0 x or 1 y), or nullopt when the face is a
// bounding face or faces the excluded position.
[[nodiscard]] std::optional<std::size_t>
plane_neighbour(const ReactorDescription& reactor, std::size_t node, std::size_t axis, bool plus) {
    const std::size_t position = reactor.node_positions[node];
    std::array<std::size_t, 2> cell{position % plane_size, (position / plane_size) % plane_size};
    if (plus) {
        if (cell[axis] + 1 >= plane_size) {
            return std::nullopt;
        }
        ++cell[axis];
    } else {
        if (cell[axis] == 0) {
            return std::nullopt;
        }
        --cell[axis];
    }
    return node_at(reactor, cell[0] + (plane_size * cell[1]));
}

// The albedo of a face without neighbour: the bounding face's albedo, or the exterior albedo when
// the face faces the excluded position.
[[nodiscard]] std::array<double, energy_group_count>
missing_albedo(const ReactorDescription& reactor,
               const std::array<BoundaryCondition, face_count>& faces,
               const BoundaryCondition& exterior, std::size_t node, std::size_t axis, bool plus) {
    const std::size_t position = reactor.node_positions[node];
    const std::size_t cell =
        axis == 0 ? position % plane_size : (position / plane_size) % plane_size;
    const bool bounding = plus ? cell + 1 == plane_size : cell == 0;
    return bounding ? faces[static_cast<std::size_t>(plane_face(axis, plus))].albedo
                    : exterior.albedo;
}

// The inputs of one planar oracle: the reactor, cross sections, flux and the couplings before the
// update that it predicts.
struct PlaneCase {
    const ReactorDescription& reactor;
    const std::vector<NodeCrossSections>& xs;
    const std::vector<double>& flux;
    const CmfdCoupling& before;
    const std::array<BoundaryCondition, face_count>& faces;
    const BoundaryCondition& exterior;
    double k_eff;
};

[[nodiscard]] Eigen::Vector2d plane_flux(const std::vector<double>& flux, std::size_t node) {
    return {flux[unknown_index(node, 0)], flux[unknown_index(node, 1)]};
}

// L_v of `node` along `axis` per group: (J_v+ − J_v−)/h_v of the pre-update currents (TM Eq.
// (3.9)).
[[nodiscard]] Eigen::Vector2d plane_leakage(const PlaneCase& plane, std::size_t node,
                                            std::size_t axis) {
    Eigen::Vector2d l = Eigen::Vector2d::Zero();
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        l[g] = (face_current(plane.before, plane.flux, node, plane_face(axis, true), group) -
                face_current(plane.before, plane.flux, node, plane_face(axis, false), group)) /
               plane_width(plane.reactor, node, axis);
    }
    return l;
}

// ℓ̄_u of every node and axis: ℓ̄_u = Σ_{v≠u} L_v (TM Eqs. (3.9), (5.4)).
[[nodiscard]] std::vector<std::array<Eigen::Vector2d, 3>> plane_transverse(const PlaneCase& plane) {
    const std::size_t count = plane.reactor.node_count();
    std::vector<std::array<Eigen::Vector2d, 3>> leak(count);
    for (std::size_t node = 0; node < count; ++node) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            leak[node][axis] = plane_leakage(plane, node, axis);
        }
    }
    std::vector<std::array<Eigen::Vector2d, 3>> transverse(count);
    for (std::size_t node = 0; node < count; ++node) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            transverse[node][axis] = Eigen::Vector2d::Zero();
            for (std::size_t other = 0; other < 3; ++other) {
                if (other != axis) {
                    transverse[node][axis] += leak[node][other];
                }
            }
        }
    }
    return transverse;
}

// The side of `node` along `axis`: the neighbour's ℓ̄ along `axis` and r± = h±/h (TM Eq. (5.5)), or
// for a missing neighbour the mirror image (zero albedo in the group, r± = 1) or the zero-leakage
// ghost (otherwise, r± = 1).
struct PlaneSide {
    Eigen::Vector2d average;
    double ratio;
};

[[nodiscard]] PlaneSide plane_side(const PlaneCase& plane,
                                   const std::vector<std::array<Eigen::Vector2d, 3>>& transverse,
                                   std::size_t node, std::size_t axis, bool plus) {
    if (const auto other = plane_neighbour(plane.reactor, node, axis, plus)) {
        return PlaneSide{.average = transverse[*other][axis],
                         .ratio = plane_width(plane.reactor, *other, axis) /
                                  plane_width(plane.reactor, node, axis)};
    }
    const auto albedo =
        missing_albedo(plane.reactor, plane.faces, plane.exterior, node, axis, plus);
    Eigen::Vector2d average = Eigen::Vector2d::Zero();
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        if (albedo[group] == 0.0) {
            const auto g = static_cast<Eigen::Index>(group);
            average[g] = transverse[node][axis][g];
        }
    }
    return PlaneSide{.average = average, .ratio = 1.0};
}

// The nodal response of `node` along `axis` (0 x, 1 y) with the ANM kernel: TM Eqs. (5.5)–(5.6).
[[nodiscard]] std::optional<NodeResponse>
plane_response(const PlaneCase& plane,
               const std::vector<std::array<Eigen::Vector2d, 3>>& transverse, std::size_t node,
               std::size_t axis) {
    const PlaneSide minus = plane_side(plane, transverse, node, axis, false);
    const PlaneSide plus = plane_side(plane, transverse, node, axis, true);
    const Eigen::Vector2d self = transverse[node][axis];
    const Eigen::Vector2d d_plus = (2.0 / (1.0 + plus.ratio)) * (plus.average - self);
    const Eigen::Vector2d d_minus = (2.0 / (1.0 + minus.ratio)) * (minus.average - self);
    const double denominator = 2.0 * (1.0 + plus.ratio + minus.ratio);
    NodeProblem problem;
    problem.width_cm = plane_width(plane.reactor, node, axis);
    problem.inverse_eigenvalue = 1.0 / plane.k_eff;
    problem.average_flux = plane_flux(plane.flux, node);
    problem.leakage_average = self;
    problem.leakage_linear =
        (((1.0 + (2.0 * minus.ratio)) * d_plus) - ((1.0 + (2.0 * plus.ratio)) * d_minus)) /
        denominator;
    problem.leakage_quadratic = (d_plus + d_minus) / denominator;
    return node_response(NodeKernel::anm, plane.xs[node], problem);
}

// The D̂ of the boundary face of `node` along `axis` on the given side, from the boundary solve of
// TM Eqs. (5.23)–(5.26). A face with zero albedo in both groups keeps its D̂.
void plane_boundary(const PlaneCase& plane, std::optional<NodeResponse> response, std::size_t node,
                    std::size_t axis, bool plus, std::vector<double>& expected) {
    const auto albedo =
        missing_albedo(plane.reactor, plane.faces, plane.exterior, node, axis, plus);
    if (albedo[0] == 0.0 && albedo[1] == 0.0) {
        return;
    }
    if (!response) {
        ADD_FAILURE() << "no nodal response at node " << node;
        return;
    }
    const Face face = plane_face(axis, plus);
    const FaceSide side = plus ? FaceSide::plus : FaceSide::minus;
    const std::optional<Eigen::Vector2d> current =
        boundary_current(*response, side, albedo, factors_of(plane.xs[node], face));
    if (!current) {
        ADD_FAILURE() << "no boundary current at node " << node;
        return;
    }
    const Eigen::Vector2d phi = plane_flux(plane.flux, node);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        const std::size_t slot = face_slot(node, face, group);
        expected[slot] =
            boundary_coupling_correction((*current)[g], plane.before.d_tilde[slot], phi[g], side);
    }
}

// The D̂ of the interior face between `node` (plus side) and `right` (minus side) along `axis`,
// from the interface solve of TM Eq. (4.3) and Eqs. (5.23)–(5.26).
void plane_interior(const PlaneCase& plane, std::optional<NodeResponse> left,
                    std::optional<NodeResponse> right, std::size_t node, std::size_t right_node,
                    std::size_t axis, std::vector<double>& expected) {
    if (!left || !right) {
        ADD_FAILURE() << "no nodal response for the interface at node " << node;
        return;
    }
    const Face left_face = plane_face(axis, true);
    const Face right_face = plane_face(axis, false);
    const std::optional<Eigen::Vector2d> current =
        interface_current(*left, *right, factors_of(plane.xs[node], left_face),
                          factors_of(plane.xs[right_node], right_face));
    if (!current) {
        ADD_FAILURE() << "no interface current at node " << node;
        return;
    }
    const Eigen::Vector2d phi_left = plane_flux(plane.flux, node);
    const Eigen::Vector2d phi_right = plane_flux(plane.flux, right_node);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        const auto g = static_cast<Eigen::Index>(group);
        const double value = interior_coupling_correction(
            (*current)[g], plane.before.d_tilde[face_slot(node, left_face, group)], phi_left[g],
            phi_right[g]);
        expected[face_slot(node, left_face, group)] = value;
        expected[face_slot(right_node, right_face, group)] = value;
    }
}

// Hand-built oracle of one update of the plane test with relaxation 1: the x and y D̂ that the
// pre-update couplings give through TM Eqs. (3.9), (5.4)–(5.6) for the shape (ℓ̄ of a missing
// neighbour by O7), the nodal responses and the solves of TM Eqs. (4.3), (5.23)–(5.26). The z faces
// are reflective and keep D̂ = 0.
[[nodiscard]] std::vector<double> plane_expected_d_hat(const PlaneCase& plane) {
    const std::size_t count = plane.reactor.node_count();
    const auto transverse = plane_transverse(plane);
    std::vector<std::array<std::optional<NodeResponse>, 2>> response(count);
    for (std::size_t node = 0; node < count; ++node) {
        for (std::size_t axis = 0; axis < 2; ++axis) {
            response[node][axis] = plane_response(plane, transverse, node, axis);
        }
    }
    std::vector<double> expected = plane.before.d_hat;
    for (std::size_t node = 0; node < count; ++node) {
        for (std::size_t axis = 0; axis < 2; ++axis) {
            if (!plane_neighbour(plane.reactor, node, axis, false)) {
                plane_boundary(plane, response[node][axis], node, axis, false, expected);
            }
            const auto right = plane_neighbour(plane.reactor, node, axis, true);
            if (!right) {
                plane_boundary(plane, response[node][axis], node, axis, true, expected);
                continue;
            }
            plane_interior(plane, response[node][axis], response[*right][axis], node, *right, axis,
                           expected);
        }
    }
    return expected;
}

} // namespace

// A 3 x 3 plane with non-uniform widths along x and y, a vacuum-type excluded corner, mixed
// bounding faces (reflective, zero-albedo in one group, vacuum, and a non-zero albedo) and
// heterogeneous nodes. After one update with relaxation 1 the x and y D̂ of the centre node, an
// edge node and the node next to the excluded corner equal the hand-built responses of
// TM §5.2 (quadratic transverse leakage with missing neighbours by O7).
TEST(NodalUpdate, QuadraticTransverseLeakageOnAPlaneWithAnExcludedCornerMatchesHandBuiltResponses) {
    const double k_eff = 1.05;
    const std::array<BoundaryCondition, face_count> faces = {
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::albedo, {0.0, 0.4}),
        boundary(BoundaryKind::vacuum),     boundary(BoundaryKind::albedo, {0.5, 0.1}),
        boundary(BoundaryKind::reflective), boundary(BoundaryKind::reflective)};
    const BoundaryCondition exterior = boundary(BoundaryKind::albedo, {0.3, 0.2});
    const ReactorDescription reactor =
        make_reactor({10.0, 20.0, 15.0}, {12.0, 18.0, 9.0}, {10.0}, faces, exterior, {8});
    std::vector<NodeCrossSections> xs;
    std::vector<double> flux;
    for (std::size_t node = 0; node < reactor.node_count(); ++node) {
        const std::size_t position = reactor.node_positions[node];
        const bool fuel = position == 0 || position == 4;
        NodeCrossSections data = fuel ? example_fuel() : example_reflector();
        if (fuel) {
            set_factors(data, Face::x_plus, 1.05, 0.92);
        } else {
            set_factors(data, Face::y_plus, 0.97, 1.15);
        }
        xs.push_back(data);
        flux.push_back(1.0 + (0.1 * static_cast<double>(node)));
        flux.push_back(0.4 + (0.05 * static_cast<double>(node)));
    }

    Line line = make_line(reactor, xs, flux);
    update(line, nodal_options(1.0), k_eff);
    const CmfdCoupling before = line.coupling;
    const NodalUpdateRecord record = update(line, nodal_options(1.0), k_eff);
    EXPECT_GT(record.largest_change, 0.0);

    const PlaneCase plane{.reactor = line.reactor,
                          .xs = line.xs,
                          .flux = line.flux,
                          .before = before,
                          .faces = faces,
                          .exterior = exterior,
                          .k_eff = k_eff};
    const std::vector<double> expected = plane_expected_d_hat(plane);
    for (const std::size_t position : {std::size_t{4}, std::size_t{1}, std::size_t{5}}) {
        const std::optional<std::size_t> node = node_at(reactor, position);
        if (!node) {
            ADD_FAILURE() << "no node at position " << position;
            continue;
        }
        for (std::size_t face = 0; face < 4; ++face) {
            for (std::size_t group = 0; group < energy_group_count; ++group) {
                const std::size_t slot = face_slot(*node, static_cast<Face>(face), group);
                EXPECT_NEAR(line.coupling.d_hat[slot], expected[slot], 1.0e-12)
                    << "position " << position << " face " << face << " group " << group;
            }
        }
    }
}

// The nodal update is bit-for-bit the same for every thread count: 6 × 6 × 5 = 180 positions with
// the four corner columns excluded give 160 nodes in three node blocks. Widths of 8, 10 and 12 cm
// alternate along each axis; x- reflective, y- albedo {0.3, 0.6}, z- reflective, the rest vacuum,
// and the exterior of the excluded columns albedo {0.0, 0.5}. One node in three is reflector. The
// hybrid kernel and non-uniform fluxes make the D̂ non-trivial.
TEST(NodalUpdate, ResultIsBitIdenticalForEveryThreadCount) {
    std::array<BoundaryCondition, face_count> faces{};
    faces.fill(boundary(BoundaryKind::vacuum));
    faces[static_cast<std::size_t>(Face::x_minus)] = boundary(BoundaryKind::reflective);
    faces[static_cast<std::size_t>(Face::y_minus)] = boundary(BoundaryKind::albedo, {0.3, 0.6});
    faces[static_cast<std::size_t>(Face::z_minus)] = boundary(BoundaryKind::reflective);
    constexpr std::size_t nx = 6;
    constexpr std::size_t ny = 6;
    constexpr std::size_t nz = 5;
    std::vector<std::size_t> excluded;
    for (std::size_t z = 0; z < nz; ++z) {
        for (const std::size_t y : {std::size_t{0}, ny - 1}) {
            for (const std::size_t x : {std::size_t{0}, nx - 1}) {
                excluded.push_back((((z * ny) + y) * nx) + x);
            }
        }
    }
    const ReactorDescription reactor = make_reactor(
        {8.0, 10.0, 12.0, 8.0, 10.0, 12.0}, {8.0, 10.0, 12.0, 8.0, 10.0, 12.0},
        {8.0, 10.0, 12.0, 8.0, 10.0}, faces, boundary(BoundaryKind::albedo, {0.0, 0.5}), excluded);
    const std::size_t node_count = reactor.node_count();
    ASSERT_EQ(node_count, 160U);
    std::vector<NodeCrossSections> xs;
    xs.reserve(node_count);
    std::vector<double> flux(2 * node_count);
    for (std::size_t node = 0; node < node_count; ++node) {
        xs.push_back((node % 3 == 0) ? example_reflector() : example_fuel());
        flux[unknown_index(node, 0)] = 1.0 + (0.013 * static_cast<double>(node));
        flux[unknown_index(node, 1)] = 0.4 + (0.007 * static_cast<double>(node % 11));
    }
    SolverOptions options = nodal_options(0.7);
    options.kernel = KernelChoice::hybrid;
    const auto run = [&](std::size_t threads) {
        Line line = make_line(reactor, xs, flux);
        const NodalUpdateRecord record = update_coupling_corrections(
            line.reactor, line.xs, options, line.flux, 1.0, line.coupling, Parallelism(threads));
        return std::pair{record, std::move(line.coupling)};
    };

    const auto [reference_record, reference] = run(1);
    ASSERT_GT(reference_record.largest_change, 0.0);
    for (const std::size_t threads : {std::size_t{2}, std::size_t{3}, std::size_t{8}}) {
        const auto [record, coupling] = run(threads);
        EXPECT_EQ(record.skipped_face_updates, reference_record.skipped_face_updates);
        EXPECT_EQ(record.dominance_loss_faces, reference_record.dominance_loss_faces);
        EXPECT_EQ(std::bit_cast<std::uint64_t>(record.largest_change),
                  std::bit_cast<std::uint64_t>(reference_record.largest_change));
        ASSERT_EQ(coupling.d_hat.size(), reference.d_hat.size());
        for (std::size_t slot = 0; slot < coupling.d_hat.size(); ++slot) {
            EXPECT_EQ(std::bit_cast<std::uint64_t>(coupling.d_hat[slot]),
                      std::bit_cast<std::uint64_t>(reference.d_hat[slot]))
                << "slot " << slot << " threads " << threads;
        }
    }
}

} // namespace nts::test
