// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/nodal/interface_solve.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <optional>

namespace nts::test {
namespace {
// Returns the value of an optional that the caller has already checked with ASSERT_TRUE. The
// explicit check keeps clang-tidy's unchecked-optional-access rule satisfied; abort is unreachable.
template <class T> [[nodiscard]] const T& checked(const std::optional<T>& opt) {
    if (!opt.has_value()) {
        std::abort();
    }
    return *opt;
}

using Vector2 = Eigen::Vector2d;

NodeCrossSections make_xs(std::array<double, 2> diffusion, std::array<double, 2> removal,
                          double down_scatter, std::array<double, 2> nu_fission) {
    NodeCrossSections xs;
    xs.diffusion_cm = diffusion;
    xs.removal_per_cm = removal;
    xs.down_scatter_per_cm = down_scatter;
    xs.nu_fission_per_cm = nu_fission;
    return xs;
}

NodeCrossSections reference_xs() {
    return make_xs({1.4, 0.4}, {0.03, 0.1}, 0.02, {0.006, 0.15});
}

NodeCrossSections second_xs() {
    return make_xs({1.2, 0.5}, {0.04, 0.12}, 0.03, {0.008, 0.12});
}

NodeProblem make_problem(double width_cm, double k_eff, const Vector2& average_flux,
                         const Vector2& leakage_average, const Vector2& leakage_linear,
                         const Vector2& leakage_quadratic) {
    NodeProblem problem;
    problem.width_cm = width_cm;
    problem.inverse_eigenvalue = 1.0 / k_eff;
    problem.average_flux = average_flux;
    problem.leakage_average = leakage_average;
    problem.leakage_linear = leakage_linear;
    problem.leakage_quadratic = leakage_quadratic;
    return problem;
}

// Recover the free coefficient x from a face current J = j + Q x, then the face flux p + P x.
// The current on that face determines x uniquely when Q is invertible.
[[nodiscard]] Vector2 flux_from_current(const NodeResponse& response, FaceSide side,
                                        const Vector2& current) {
    const std::size_t f = face_index(side);
    const Vector2 x =
        response.current_slope[f].partialPivLu().solve(current - response.current_offset[f]);
    return response.flux_offset[f] + response.flux_slope[f] * x;
}

// TM Eq. (5.25): s·J = α·f·φ(face) per group, with s = +1 at plus and −1 at minus (J is along +u).
// Albedo 1e30 is zero flux: φ(face) must vanish relative to the node average.
TEST(InterfaceSolveTest, BoundaryCurrentSatisfiesAlbedoCondition) {
    const NodeCrossSections xs = reference_xs();
    const NodeProblem problem =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const Vector2 factor(1.05, 0.92);
    const std::array<std::array<double, 2>, 4> albedos{
        std::array<double, 2>{0.5, 0.5}, std::array<double, 2>{1e30, 1e30},
        std::array<double, 2>{0.3, 0.7}, std::array<double, 2>{0.0, 0.0}};
    const double flux_scale = problem.average_flux.cwiseAbs().maxCoeff();
    // Physical current scale D_g |φ̄_g| / h: a result of ~1e-17 must not set its own tolerance.
    const Vector2 diffusion(xs.diffusion_cm[0], xs.diffusion_cm[1]);
    const double current_scale =
        (diffusion.cwiseProduct(problem.average_flux.cwiseAbs()) / problem.width_cm).maxCoeff();

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto response = node_response(kernel, xs, problem);
        ASSERT_TRUE(response.has_value());
        for (const FaceSide side : {FaceSide::minus, FaceSide::plus}) {
            const double sign = side == FaceSide::plus ? 1.0 : -1.0;
            for (const auto& albedo : albedos) {
                const auto current =
                    boundary_current(checked(response), side, albedo, factor.asDiagonal());
                ASSERT_TRUE(current.has_value());
                const Vector2 phi = flux_from_current(checked(response), side, checked(current));

                if (albedo[0] >= 1e29 && albedo[1] >= 1e29) {
                    EXPECT_LE(phi.cwiseAbs().maxCoeff(), 1e-12 * flux_scale);
                    continue;
                }
                const Vector2 alpha(albedo[0], albedo[1]);
                const Vector2 lhs = sign * checked(current);
                const Vector2 rhs = alpha.cwiseProduct(factor).cwiseProduct(phi);
                const double scale =
                    std::max({current_scale, lhs.cwiseAbs().maxCoeff(), rhs.cwiseAbs().maxCoeff()});
                EXPECT_LE((lhs - rhs).cwiseAbs().maxCoeff(), 1e-12 * scale);
            }
        }
    }
}

// TM Eqs. (5.23)–(5.24): with discontinuity factors f_l+ and f_r−, the interface flux continuity
// f_l+ φ_l(+½) = f_r− φ_r(−½) holds to 1e-12 relative. The shared current J is the same from both
// sides by construction, which is checked by reconstructing each node's odd coefficient from J.
TEST(InterfaceSolveTest, InterfaceFactorsGiveFluxContinuity) {
    const NodeCrossSections xs_left = reference_xs();
    const NodeCrossSections xs_right = second_xs();
    const NodeProblem prob_left =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const NodeProblem prob_right = make_problem(20.0, 1.0, {0.8, 0.3}, {-0.0015, 0.0008},
                                                {-0.0004, 0.0005}, {0.0002, -0.0001});
    const Vector2 factor_left(1.05, 0.92);
    const Vector2 factor_right(0.97, 1.15);

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto left = node_response(kernel, xs_left, prob_left);
        const auto right = node_response(kernel, xs_right, prob_right);
        ASSERT_TRUE(left.has_value());
        ASSERT_TRUE(right.has_value());

        const auto current = interface_current(checked(left), checked(right),
                                               factor_left.asDiagonal(), factor_right.asDiagonal());
        ASSERT_TRUE(current.has_value());
        const Vector2 phi_left = flux_from_current(checked(left), FaceSide::plus, checked(current));
        const Vector2 phi_right =
            flux_from_current(checked(right), FaceSide::minus, checked(current));

        const Vector2 lhs = factor_left.cwiseProduct(phi_left);
        const Vector2 rhs = factor_right.cwiseProduct(phi_right);
        const double scale = std::max(lhs.cwiseAbs().maxCoeff(), rhs.cwiseAbs().maxCoeff());
        EXPECT_LE((lhs - rhs).cwiseAbs().maxCoeff(), 1e-12 * scale);
    }
}

// TM Eq. (5.29): with factor matrices the interface flux continuity F_l φ_l = F_r φ_r holds, and
// only the product F_l⁻¹ F_r matters: moving the left matrix to the right side leaves the current.
TEST(InterfaceSolveTest, FactorMatricesGiveFluxContinuityAndOnlyTheirRatioMatters) {
    const NodeProblem prob_left =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const NodeProblem prob_right = make_problem(20.0, 1.0, {0.8, 0.3}, {-0.0015, 0.0008},
                                                {-0.0004, 0.0005}, {0.0002, -0.0001});
    Eigen::Matrix2d factor_left;
    factor_left << 1.05, 0.0, 0.07, 0.92;
    Eigen::Matrix2d factor_right;
    factor_right << 0.97, 0.0, -0.16, 0.53;

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto left = node_response(kernel, reference_xs(), prob_left);
        const auto right = node_response(kernel, second_xs(), prob_right);
        ASSERT_TRUE(left.has_value());
        ASSERT_TRUE(right.has_value());
        const auto current =
            interface_current(checked(left), checked(right), factor_left, factor_right);
        ASSERT_TRUE(current.has_value());
        const Vector2 lhs =
            factor_left * flux_from_current(checked(left), FaceSide::plus, checked(current));
        const Vector2 rhs =
            factor_right * flux_from_current(checked(right), FaceSide::minus, checked(current));
        EXPECT_LE((lhs - rhs).cwiseAbs().maxCoeff(), 1e-12 * lhs.cwiseAbs().maxCoeff());

        // F_l⁻¹ F_r of two lower triangular matrices, with the upper element exactly zero.
        const double f11 = factor_right(0, 0) / factor_left(0, 0);
        const double f22 = factor_right(1, 1) / factor_left(1, 1);
        const double f21 = (factor_right(1, 0) - (factor_left(1, 0) * f11)) / factor_left(1, 1);
        Eigen::Matrix2d ratio;
        ratio << f11, 0.0, f21, f22;
        const auto moved =
            interface_current(checked(left), checked(right), Eigen::Matrix2d::Identity(), ratio);
        ASSERT_TRUE(moved.has_value());
        EXPECT_LE((checked(moved) - checked(current)).cwiseAbs().maxCoeff(),
                  1e-12 * checked(current).cwiseAbs().maxCoeff());

        // The off-diagonal element acts: without it the current is another.
        const auto diagonal =
            interface_current(checked(left), checked(right), factor_left.diagonal().asDiagonal(),
                              factor_right.diagonal().asDiagonal());
        ASSERT_TRUE(diagonal.has_value());
        EXPECT_GT((checked(diagonal) - checked(current)).cwiseAbs().maxCoeff(),
                  1e-3 * checked(current).cwiseAbs().maxCoeff());
    }
}

// TM Eqs. (5.25), (5.29): s J = α F φ at a boundary face with a factor matrix.
TEST(InterfaceSolveTest, BoundaryCurrentSatisfiesAlbedoConditionWithAFactorMatrix) {
    const NodeProblem problem =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    Eigen::Matrix2d factor;
    factor << 0.97, 0.0, -0.16, 0.53;
    const std::array<double, 2> albedo{0.5, 3.0}; // on both sides of the row scaling at 1
    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto response = node_response(kernel, reference_xs(), problem);
        ASSERT_TRUE(response.has_value());
        for (const FaceSide side : {FaceSide::minus, FaceSide::plus}) {
            const double sign = side == FaceSide::plus ? 1.0 : -1.0;
            const auto current = boundary_current(checked(response), side, albedo, factor);
            ASSERT_TRUE(current.has_value());
            const Vector2 surface =
                factor * flux_from_current(checked(response), side, checked(current));
            const Vector2 expected(albedo[0] * surface[0], albedo[1] * surface[1]);
            EXPECT_LE(((sign * checked(current)) - expected).cwiseAbs().maxCoeff(),
                      1e-12 * expected.cwiseAbs().maxCoeff());
        }
    }
}

// TM Eqs. (4.1), (4.3): the interior coupling correction D̂ makes J = −D̃(φ_r − φ_l) − D̂(φ_r + φ_l)
// reproduce the nodal interface current to 1e-14 relative to the larger of the two terms.
TEST(InterfaceSolveTest, InteriorCouplingCorrectionRecoversNodalCurrent) {
    const NodeCrossSections xs_left = reference_xs();
    const NodeCrossSections xs_right = second_xs();
    const double width = 20.0;
    const NodeProblem prob_left =
        make_problem(width, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const NodeProblem prob_right = make_problem(width, 1.0, {0.8, 0.3}, {-0.0015, 0.0008},
                                                {-0.0004, 0.0005}, {0.0002, -0.0001});
    const Vector2 ones = Vector2::Ones();

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto left = node_response(kernel, xs_left, prob_left);
        const auto right = node_response(kernel, xs_right, prob_right);
        ASSERT_TRUE(left.has_value());
        ASSERT_TRUE(right.has_value());
        const auto current =
            interface_current(checked(left), checked(right), ones.asDiagonal(), ones.asDiagonal());
        ASSERT_TRUE(current.has_value());

        for (std::size_t g = 0; g < 2; ++g) {
            const double d_left = xs_left.diffusion_cm[g];
            const double d_right = xs_right.diffusion_cm[g];
            // Equal widths: D̃ = 2 D_l D_r / (h (D_l + D_r)).
            const double d_tilde = 2.0 * d_left * d_right / (width * (d_left + d_right));
            const double phi_left = prob_left.average_flux[static_cast<Eigen::Index>(g)];
            const double phi_right = prob_right.average_flux[static_cast<Eigen::Index>(g)];
            const double nodal = checked(current)[static_cast<Eigen::Index>(g)];

            const double d_hat = interior_coupling_correction(nodal, d_tilde, phi_left, phi_right);
            const double reconstructed =
                -(d_tilde * (phi_right - phi_left)) - (d_hat * (phi_right + phi_left));
            const double scale =
                std::max(std::abs(nodal), std::abs(d_tilde * (phi_right - phi_left)));
            EXPECT_LE(std::abs(reconstructed - nodal), 1e-14 * scale);
        }
    }
}

// TM Eqs. (4.4), (4.5), (5.26): plus: (D̃ − D̂)φ̄ = J; minus: −(D̃ + D̂)φ̄ = J, to 1e-14 relative.
TEST(InterfaceSolveTest, BoundaryCouplingCorrectionRecoversNodalCurrent) {
    const NodeCrossSections xs = reference_xs();
    const double width = 30.0;
    const NodeProblem problem =
        make_problem(width, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const std::array<double, 2> albedo{0.5, 0.3};
    const Vector2 ones = Vector2::Ones();

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto response = node_response(kernel, xs, problem);
        ASSERT_TRUE(response.has_value());
        for (const FaceSide side : {FaceSide::minus, FaceSide::plus}) {
            const auto current =
                boundary_current(checked(response), side, albedo, ones.asDiagonal());
            ASSERT_TRUE(current.has_value());

            for (std::size_t g = 0; g < 2; ++g) {
                const double diffusion = xs.diffusion_cm[g];
                const double alpha = albedo[g];
                // TM Eq. (4.4) with the boundary albedo: D̃ = 2αD / (2D + αh).
                const double d_tilde =
                    (2.0 * alpha * diffusion) / ((2.0 * diffusion) + (alpha * width));
                const double flux = problem.average_flux[static_cast<Eigen::Index>(g)];
                const double nodal = checked(current)[static_cast<Eigen::Index>(g)];

                const double d_hat = boundary_coupling_correction(nodal, d_tilde, flux, side);
                const double reconstructed =
                    side == FaceSide::plus ? (d_tilde - d_hat) * flux : -(d_tilde + d_hat) * flux;
                const double scale = std::max(std::abs(nodal), std::abs(d_tilde * flux));
                EXPECT_LE(std::abs(reconstructed - nodal), 1e-14 * scale);
            }
        }
    }
}

// One albedo case at one face. Groups with α ≥ 1e29 must give φ ≈ 0; the others must satisfy
// s·J = α f φ. Every case must agree with the 1e30 limit, which is the same zero-flux limit.
void expect_large_albedo_case(const NodeResponse& response, FaceSide side,
                              const std::array<double, 2>& albedo,
                              const std::array<double, 2>& limit, const Vector2& factor,
                              double current_scale, double flux_scale) {
    const auto current = boundary_current(response, side, albedo, factor.asDiagonal());
    const auto reference = boundary_current(response, side, limit, factor.asDiagonal());
    ASSERT_TRUE(current.has_value());
    ASSERT_TRUE(reference.has_value());
    EXPECT_TRUE(checked(current).allFinite());
    const Vector2 phi = flux_from_current(response, side, checked(current));
    const double sign = side == FaceSide::plus ? 1.0 : -1.0;
    for (std::size_t g = 0; g < 2; ++g) {
        const auto gi = static_cast<Eigen::Index>(g);
        if (albedo[g] >= 1e29) {
            EXPECT_LE(std::abs(phi[gi]), 1e-12 * flux_scale);
        } else {
            const double lhs = sign * checked(current)[gi];
            const double rhs = albedo[g] * factor[gi] * phi[gi];
            const double scale = std::max({current_scale, std::abs(lhs), std::abs(rhs)});
            EXPECT_LE(std::abs(lhs - rhs), 1e-12 * scale);
        }
        EXPECT_LE(std::abs(checked(current)[gi] - checked(reference)[gi]), 1e-12 * current_scale);
    }
}

// Albedo accepts any finite positive value, so α = DBL_MAX must not overflow α·f in the boundary
// system, and must agree with α = 1e30 (both zero-flux limits) to 1e-12 of the current scale.
TEST(InterfaceSolveTest, LargeAlbedoFiniteAndAgreesWithHugeFiniteLimit) {
    const NodeCrossSections xs = reference_xs();
    const NodeProblem problem =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    const Vector2 factor(1.05, 0.92);
    const double huge = std::numeric_limits<double>::max();
    const Vector2 diffusion(xs.diffusion_cm[0], xs.diffusion_cm[1]);
    const double current_scale =
        (diffusion.cwiseProduct(problem.average_flux.cwiseAbs()) / problem.width_cm).maxCoeff();
    const double flux_scale = problem.average_flux.cwiseAbs().maxCoeff();

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto response = node_response(kernel, xs, problem);
        ASSERT_TRUE(response.has_value());
        for (const FaceSide side : {FaceSide::minus, FaceSide::plus}) {
            expect_large_albedo_case(checked(response), side, {huge, huge}, {1e30, 1e30}, factor,
                                     current_scale, flux_scale);
            expect_large_albedo_case(checked(response), side, {0.5, huge}, {0.5, 1e30}, factor,
                                     current_scale, flux_scale);
        }
    }
}

// Zero slopes leave no unknowns to solve for: the interface and boundary systems are singular and
// the solves must return nullopt.
TEST(InterfaceSolveTest, ZeroSlopeResponseGivesNullopt) {
    NodeResponse response;
    for (std::size_t f = 0; f < 2; ++f) {
        response.flux_offset[f] = Vector2::Zero();
        response.flux_slope[f] = Eigen::Matrix2d::Zero();
        response.current_offset[f] = Vector2::Zero();
        response.current_slope[f] = Eigen::Matrix2d::Zero();
    }
    const Vector2 factor(1.0, 1.0);
    EXPECT_FALSE(interface_current(response, response, factor.asDiagonal(), factor.asDiagonal())
                     .has_value());
    EXPECT_FALSE(
        boundary_current(response, FaceSide::plus, {0.5, 0.5}, factor.asDiagonal()).has_value());
}

} // namespace
} // namespace nts::test
