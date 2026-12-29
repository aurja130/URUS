// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/problem.hpp"
#include "nts/nodal/interface_solve.hpp"
#include "nts/nodal/node_response.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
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
using Matrix2 = Eigen::Matrix2d;

// Cross sections with the group ordering used throughout: index 0 fast, 1 thermal.
NodeCrossSections make_xs(std::array<double, 2> diffusion, std::array<double, 2> removal,
                          double down_scatter, std::array<double, 2> nu_fission) {
    NodeCrossSections xs;
    xs.diffusion_cm = diffusion;
    xs.removal_per_cm = removal;
    xs.down_scatter_per_cm = down_scatter;
    xs.nu_fission_per_cm = nu_fission;
    return xs;
}

// Coupled reference node: k∞ = 1.2, B0² = 0.004 cm⁻² (trigonometric), B1² = −0.271 cm⁻²
// (hyperbolic).
NodeCrossSections reference_xs() {
    return make_xs({1.4, 0.4}, {0.03, 0.1}, 0.02, {0.006, 0.15});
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

// Non-trivial leakage: ℓ̄, ρ1 and ρ2 all non-zero.
NodeProblem leaky_problem(double width_cm, double k_eff) {
    return make_problem(width_cm, k_eff, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003},
                        {-0.0004, 0.0002});
}

[[nodiscard]] bool all_finite(const NodeResponse& response) {
    for (std::size_t f = 0; f < 2; ++f) {
        if (!response.flux_offset[f].allFinite() || !response.flux_slope[f].allFinite() ||
            !response.current_offset[f].allFinite() || !response.current_slope[f].allFinite()) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] double max_abs(const NodeResponse& response) {
    double m = 0.0;
    for (std::size_t f = 0; f < 2; ++f) {
        m = std::max(m, response.flux_offset[f].cwiseAbs().maxCoeff());
        m = std::max(m, response.flux_slope[f].cwiseAbs().maxCoeff());
        m = std::max(m, response.current_offset[f].cwiseAbs().maxCoeff());
        m = std::max(m, response.current_slope[f].cwiseAbs().maxCoeff());
    }
    return m;
}

[[nodiscard]] double max_diff(const NodeResponse& a, const NodeResponse& b) {
    double m = 0.0;
    for (std::size_t f = 0; f < 2; ++f) {
        m = std::max(m, (a.flux_offset[f] - b.flux_offset[f]).cwiseAbs().maxCoeff());
        m = std::max(m, (a.flux_slope[f] - b.flux_slope[f]).cwiseAbs().maxCoeff());
        m = std::max(m, (a.current_offset[f] - b.current_offset[f]).cwiseAbs().maxCoeff());
        m = std::max(m, (a.current_slope[f] - b.current_slope[f]).cwiseAbs().maxCoeff());
    }
    return m;
}

void expect_close(const Vector2& actual, const Vector2& expected, double scale) {
    EXPECT_LE((actual - expected).cwiseAbs().maxCoeff(), 1e-12 * scale);
}

// ---------------------------------------------------------------------------------------------
// Independent exact solution of TM Eq. (5.1) with the quadratic leakage of TM Eq. (5.4).
// Built without the kernel's eigenvector or particular-solution code: the modes come from
// Eigen::EigenSolver on D⁻¹A, the particular polynomial from monomial matching, and the even
// amplitudes from the node-average constraint.
// ---------------------------------------------------------------------------------------------

struct ModeBasis {
    double even;
    double even_slope; // d/du
    double odd;        // odd with odd(0) = 0, odd'(0) = 1
    double odd_slope;  // d/du
};

// Mode with eigenvalue μ of D⁻¹A, so that E'' = μE, u = ξh. μ = −B².
[[nodiscard]] ModeBasis mode_basis(double mu, double u) {
    if (mu == 0.0) {
        return {.even = 1.0, .even_slope = 0.0, .odd = u, .odd_slope = 1.0};
    }
    if (mu < 0.0) {
        const double kappa = std::sqrt(-mu);
        return {.even = std::cos(kappa * u),
                .even_slope = -kappa * std::sin(kappa * u),
                .odd = std::sin(kappa * u) / kappa,
                .odd_slope = std::cos(kappa * u)};
    }
    const double kappa = std::sqrt(mu);
    return {.even = std::cosh(kappa * u),
            .even_slope = kappa * std::sinh(kappa * u),
            .odd = std::sinh(kappa * u) / kappa,
            .odd_slope = std::cosh(kappa * u)};
}

// (1/h)∫ even(u) du over the node.
[[nodiscard]] double even_average(double mu, double h) {
    if (mu == 0.0) {
        return 1.0;
    }
    const double w = std::sqrt(std::abs(mu)) * h / 2.0;
    return mu < 0.0 ? std::sin(w) / w : std::sinh(w) / w;
}

struct ExactProfile {
    std::array<Vector2, 2> flux;    // indexed by face_index(FaceSide)
    std::array<Vector2, 2> current; // net current along +u, J = −D dφ/du
};

// φ(ξ) = P(ξ) + Σ_i s_i (e_i E_i(u) + odd_i O_i(u)) with P(ξ) = d0 + d1 ξ + d2 ξ² solving
// D P'' = h²(A P + ℓ(ξ)) by monomial matching, and e fixed by (1/h)∫φ = φ̄. `odd` is the free
// amplitude of each odd mode.
[[nodiscard]] ExactProfile exact_profile(const NodeCrossSections& xs, const NodeProblem& problem,
                                         const Vector2& odd) {
    const double h = problem.width_cm;
    const double lambda = problem.inverse_eigenvalue;
    Matrix2 a;
    a << xs.removal_per_cm[0] - (lambda * xs.nu_fission_per_cm[0]),
        -(lambda * xs.nu_fission_per_cm[1]), -xs.down_scatter_per_cm, xs.removal_per_cm[1];
    const Vector2 diagonal(xs.diffusion_cm[0], xs.diffusion_cm[1]);
    const Matrix2 d = diagonal.asDiagonal();

    // ℓ(ξ) = ℓ̄ + ρ1 ξ + ρ2 (3ξ² − ¼). Monomials of D P'' = h²(A P + ℓ):
    //   ξ¹: A d1 = −ρ1;  ξ²: A d2 = −3ρ2;  ξ⁰: A d0 = 2 D d2 / h² − ℓ̄ + ρ2 / 4.
    const Matrix2 a_inv = a.inverse();
    const Vector2 d1 = -(a_inv * problem.leakage_linear);
    const Vector2 d2 = -3.0 * (a_inv * problem.leakage_quadratic);
    const Vector2 d0 = a_inv * ((2.0 / (h * h)) * (d * d2) - problem.leakage_average +
                                0.25 * problem.leakage_quadratic);

    // Modes: D⁻¹A s = μ s gives E'' = μE for φ = s·E(u).
    const Matrix2 m = d.inverse() * a;
    const Eigen::EigenSolver<Matrix2> solver(m);
    std::array<double, 2> mu{};
    std::array<Vector2, 2> s{};
    for (std::size_t i = 0; i < 2; ++i) {
        const auto index = static_cast<Eigen::Index>(i);
        EXPECT_NEAR(solver.eigenvalues()[index].imag(), 0.0, 1e-14);
        mu[i] = solver.eigenvalues()[index].real();
        s[i] = solver.eigenvectors().col(index).real();
    }

    // Node average: avg(P) + Σ s_i e_i avgE_i = φ̄, with avg(P) = d0 + d2/12.
    const Vector2 average_p = d0 + d2 / 12.0;
    Matrix2 s_mat;
    s_mat.col(0) = s[0];
    s_mat.col(1) = s[1];
    const Vector2 gamma = s_mat.partialPivLu().solve(problem.average_flux - average_p);
    std::array<double, 2> e{};
    for (std::size_t i = 0; i < 2; ++i) {
        e[i] = gamma[static_cast<Eigen::Index>(i)] / even_average(mu[i], h);
    }

    ExactProfile profile;
    const std::array<FaceSide, 2> sides{FaceSide::minus, FaceSide::plus};
    for (const FaceSide side : sides) {
        const double xi = side == FaceSide::plus ? 0.5 : -0.5;
        const double u = xi * h;
        Vector2 phi = d0 + xi * d1 + (xi * xi) * d2;
        Vector2 slope = (d1 + 2.0 * xi * d2) / h; // dP/du
        for (std::size_t i = 0; i < 2; ++i) {
            const ModeBasis basis = mode_basis(mu[i], u);
            const double ei = e[i];
            const double oi = odd[static_cast<Eigen::Index>(i)];
            phi += s[i] * ((ei * basis.even) + (oi * basis.odd));
            slope += s[i] * ((ei * basis.even_slope) + (oi * basis.odd_slope));
        }
        profile.flux[face_index(side)] = phi;
        profile.current[face_index(side)] = -(d * slope);
    }
    return profile;
}

// ANM must reproduce the exact solution. The + face flux fixes the free coefficient x through
// φ(+½) = p+ + P+ x; the − face flux and both face currents are then independent checks.
void expect_anm_matches_exact(const NodeCrossSections& xs, const NodeProblem& problem) {
    const Vector2 odd(0.02, -0.01);
    const std::optional<NodeResponse> response = anm_response(xs, problem);
    ASSERT_TRUE(response.has_value());
    const ExactProfile exact = exact_profile(xs, problem, odd);

    const std::size_t minus = face_index(FaceSide::minus);
    const std::size_t plus = face_index(FaceSide::plus);
    const NodeResponse& r = checked(response);
    const Vector2 x =
        r.flux_slope[plus].partialPivLu().solve(exact.flux[plus] - r.flux_offset[plus]);

    const double flux_scale = problem.average_flux.cwiseAbs().maxCoeff();
    const double current_scale = std::max(exact.current[minus].cwiseAbs().maxCoeff(),
                                          exact.current[plus].cwiseAbs().maxCoeff());

    expect_close(r.flux_offset[minus] + r.flux_slope[minus] * x, exact.flux[minus], flux_scale);
    expect_close(r.current_offset[plus] + r.current_slope[plus] * x, exact.current[plus],
                 current_scale);
    expect_close(r.current_offset[minus] + r.current_slope[minus] * x, exact.current[minus],
                 current_scale);
}

[[nodiscard]] std::optional<Vector2> interface_at(NodeKernel kernel, const NodeCrossSections& xs,
                                                  double width_cm, const Vector2& phi_left,
                                                  const Vector2& phi_right, double k_eff = 1.0) {
    const Vector2 zero = Vector2::Zero();
    const auto left =
        node_response(kernel, xs, make_problem(width_cm, k_eff, phi_left, zero, zero, zero));
    const auto right =
        node_response(kernel, xs, make_problem(width_cm, k_eff, phi_right, zero, zero, zero));
    if (!left.has_value() || !right.has_value()) {
        return std::nullopt;
    }
    return interface_current(*left, *right, Eigen::Matrix2d::Identity(),
                             Eigen::Matrix2d::Identity());
}

[[nodiscard]] NodeProblem mirrored(NodeProblem problem) {
    problem.leakage_linear = -problem.leakage_linear; // f1 is odd, f2 and ℓ̄ are even
    return problem;
}

// Face flux and net current of a response at the free coefficients x (TM Eq. (5.7)).
[[nodiscard]] Vector2 face_flux(const NodeResponse& response, FaceSide side, const Vector2& x) {
    const std::size_t f = face_index(side);
    return response.flux_offset[f] + (response.flux_slope[f] * x);
}

[[nodiscard]] Vector2 face_current(const NodeResponse& response, FaceSide side, const Vector2& x) {
    const std::size_t f = face_index(side);
    return response.current_offset[f] + (response.current_slope[f] * x);
}

// Removal operator A of TM Eq. (5.2) at inverse eigenvalue λ.
[[nodiscard]] Matrix2 removal_operator(const NodeCrossSections& xs, double lambda) {
    Matrix2 a;
    a << xs.removal_per_cm[0] - (lambda * xs.nu_fission_per_cm[0]),
        -(lambda * xs.nu_fission_per_cm[1]), -xs.down_scatter_per_cm, xs.removal_per_cm[1];
    return a;
}
} // namespace

// TM Eqs. (5.16)–(5.22): the analytic kernel reproduces the exact solution of (5.1) for both
// signs of B0², with the trigonometric (k∞ > k) and hyperbolic (k∞ < k) fundamental mode, and
// with non-zero ℓ̄, ρ1 and ρ2. Tolerance 1e-12 relative to the scale of each quantity.
TEST(NodeResponseTest, AnmMatchesExactSolutionWithLeakage) {
    const NodeCrossSections xs = reference_xs();
    expect_anm_matches_exact(xs, leaky_problem(30.0, 1.0)); // k∞ > k
    expect_anm_matches_exact(xs, leaky_problem(30.0, 1.5)); // k∞ < k
}

TEST(NodeResponseTest, AnmMatchesExactSolutionFlatLeakage) {
    const NodeCrossSections xs = reference_xs();
    const NodeProblem flat =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0, 0.0}, {0.0, 0.0});
    expect_anm_matches_exact(xs, flat);
}

// TM Eqs. (5.8)–(5.15) against the analytic kernel: the NEM is a quartic approximation, so it
// must agree with ANM on a fine mesh and differ measurably on a coarse one.
// Fine mesh: (κh)⁴ with κh ≈ 0.26 for the harmonic mode gives a truncation of order 1e-6 relative;
// the 1e-4 bound leaves margin.
TEST(NodeResponseTest, NemApproachesAnmOnFineMeshAndDiffersOnCoarse) {
    const NodeCrossSections xs = reference_xs();
    const Vector2 phi_left(1.0, 0.4);
    const Vector2 phi_right(0.7, 0.25);

    const auto anm_fine = interface_at(NodeKernel::anm, xs, 0.5, phi_left, phi_right);
    const auto nem_fine = interface_at(NodeKernel::nem, xs, 0.5, phi_left, phi_right);
    ASSERT_TRUE(anm_fine.has_value());
    ASSERT_TRUE(nem_fine.has_value());
    const double fine_scale = checked(anm_fine).cwiseAbs().maxCoeff();
    EXPECT_LE((checked(nem_fine) - checked(anm_fine)).cwiseAbs().maxCoeff(), 1e-4 * fine_scale);

    const auto anm_coarse = interface_at(NodeKernel::anm, xs, 30.0, phi_left, phi_right);
    const auto nem_coarse = interface_at(NodeKernel::nem, xs, 30.0, phi_left, phi_right);
    ASSERT_TRUE(anm_coarse.has_value());
    ASSERT_TRUE(nem_coarse.has_value());
    const double coarse_scale = checked(anm_coarse).cwiseAbs().maxCoeff();
    EXPECT_GT((checked(nem_coarse) - checked(anm_coarse)).cwiseAbs().maxCoeff(),
              1e-3 * coarse_scale);
}

// TM §5.4–5.5: mirroring a pair (ξ → −ξ with ρ1 → −ρ1, and the two nodes swapped) reverses the
// net interface current. Checked for both kernels with different materials and factors.
TEST(NodeResponseTest, MirroredPairReversesInterfaceCurrent) {
    const NodeCrossSections xs_a = make_xs({1.4, 0.4}, {0.03, 0.1}, 0.02, {0.006, 0.15});
    const NodeCrossSections xs_b = make_xs({1.2, 0.5}, {0.04, 0.12}, 0.03, {0.008, 0.12});
    const NodeProblem prob_l =
        make_problem(20.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0006, 0.0002}, {-0.0003, 0.0001});
    const NodeProblem prob_r = make_problem(15.0, 1.0, {0.8, 0.3}, {-0.0015, 0.0008},
                                            {-0.0004, 0.0005}, {0.0002, -0.0001});
    const Vector2 factor_l(1.05, 0.92);
    const Vector2 factor_r(0.97, 1.15);

    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto left = node_response(kernel, xs_a, prob_l);
        const auto right = node_response(kernel, xs_b, prob_r);
        const auto mirror_left = node_response(kernel, xs_b, mirrored(prob_r));
        const auto mirror_right = node_response(kernel, xs_a, mirrored(prob_l));
        ASSERT_TRUE(left.has_value());
        ASSERT_TRUE(right.has_value());
        ASSERT_TRUE(mirror_left.has_value());
        ASSERT_TRUE(mirror_right.has_value());

        const auto j = interface_current(checked(left), checked(right), factor_l.asDiagonal(),
                                         factor_r.asDiagonal());
        const auto j_mirror = interface_current(checked(mirror_left), checked(mirror_right),
                                                factor_r.asDiagonal(), factor_l.asDiagonal());
        ASSERT_TRUE(j.has_value());
        ASSERT_TRUE(j_mirror.has_value());
        EXPECT_LE((checked(j_mirror) + checked(j)).cwiseAbs().maxCoeff(),
                  1e-12 * checked(j).cwiseAbs().maxCoeff());
    }
}

// TM Eq. (5.27): hybrid selects NEM iff |1 − k∞/k_eff| < threshold, with the boundary case
// (equality) choosing ANM.
TEST(NodeResponseTest, SelectKernelThresholdBehaviour) {
    const NodeCrossSections fissile = reference_xs(); // k∞ = 1.2
    const NodeCrossSections reflector = make_xs({1.4, 0.4}, {0.03, 0.1}, 0.0, {0.0, 0.0}); // k∞ = 0
    EXPECT_DOUBLE_EQ(k_infinity(fissile), 1.2);
    EXPECT_DOUBLE_EQ(k_infinity(reflector), 0.0);

    EXPECT_EQ(select_kernel(KernelChoice::nem, fissile, 1.0, 0.0), NodeKernel::nem);
    EXPECT_EQ(select_kernel(KernelChoice::anm, reflector, 1.0, 1.5), NodeKernel::anm);

    // Threshold 0: |1 − k∞/k_eff| < 0 never holds, so every case goes to ANM (TM §5.8, ε_k = 0).
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, fissile, 1.2, 0.0), NodeKernel::anm);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, fissile, 1.2 * (1.0 + 1e-12), 0.0),
              NodeKernel::anm);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, fissile, 1.2 * (1.0 - 1e-12), 0.0),
              NodeKernel::anm);

    // Threshold 1.5: a reflector (|1 − 0| = 1) and fissile node at k_eff = 1 (|1 − 1.2| = 0.2) are
    // NEM; far from criticality (|1 − 4| = 3) is ANM.
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, reflector, 1.0, 1.5), NodeKernel::nem);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, fissile, 1.0, 1.5), NodeKernel::nem);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, fissile, 0.3, 1.5), NodeKernel::anm);

    // Exactly at and just either side of threshold 0.5 for k∞ = 1: |1 − 1/k_eff| = 0.5 exactly at
    // k_eff = 2 (ANM), and 0.5 ∓ 5e-10 at k_eff = 2(1 ∓ 1e-9) (NEM below, ANM above).
    const NodeCrossSections unit = make_xs({1.4, 0.4}, {0.1, 0.1}, 0.0, {0.1, 0.0});
    EXPECT_DOUBLE_EQ(k_infinity(unit), 1.0);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, unit, 2.0, 0.5), NodeKernel::anm);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, unit, 2.0 * (1.0 - 1e-9), 0.5), NodeKernel::nem);
    EXPECT_EQ(select_kernel(KernelChoice::hybrid, unit, 2.0 * (1.0 + 1e-9), 0.5), NodeKernel::anm);
}

// TM §5.8: the choice is followed until a node enters NEM for the third time, then NEM is kept.
// Staying in a kernel is not an entry.
TEST(NodeResponseTest, SettleKernelKeepsNemFromItsThirdEntry) {
    constexpr NodeKernel nem = NodeKernel::nem;
    constexpr NodeKernel anm = NodeKernel::anm;
    NodeKernelHistory history;
    for (const NodeKernel selected : {nem, nem, nem, nem, anm, anm, nem, nem, anm}) {
        EXPECT_EQ(settle_kernel(selected, history), selected); // two entries
    }
    EXPECT_EQ(settle_kernel(nem, history), nem); // the third
    EXPECT_EQ(settle_kernel(anm, history), nem);
    EXPECT_EQ(settle_kernel(anm, history), nem);
}

// TM Eqs. (5.17)–(5.20) with Σ12 = 0: the decoupled eigenvalue branch. ANM must be exact and NEM
// must stay finite.
TEST(NodeResponseTest, DecoupledNodeAnmExactAndNemFinite) {
    const NodeCrossSections xs = make_xs({1.4, 0.4}, {0.03, 0.1}, 0.0, {0.006, 0.15});
    const NodeProblem problem = leaky_problem(30.0, 1.0);
    expect_anm_matches_exact(xs, problem);

    const auto nem = nem_response(xs, problem);
    ASSERT_TRUE(nem.has_value());
    EXPECT_TRUE(all_finite(checked(nem)));
}

// Coincident eigenvalues with Σ12 = 0 and a12 = 0: D⁻¹A is diagonal (already an eigenvector basis),
// so ANM must still be exact.
TEST(NodeResponseTest, CoincidentDiagonalEigenvaluesAnmExact) {
    const NodeCrossSections xs = make_xs({1.0, 0.5}, {0.1, 0.05}, 0.0, {0.0, 0.0});
    const NodeProblem problem =
        make_problem(4.0, 1.0, {1.0, 0.4}, {0.002, -0.001}, {0.0005, 0.0003}, {-0.0004, 0.0002});
    expect_anm_matches_exact(xs, problem);
}

// Defective coupled node: p = q and a12 = 0 with Σ12 > 0 gives a Jordan block for D⁻¹A, so no
// eigenvector basis exists and ANM must return nullopt.
TEST(NodeResponseTest, DefectiveCoupledNodeAnmNullopt) {
    const NodeCrossSections xs = make_xs({1.0, 1.0}, {0.1, 0.05}, 0.02, {0.05, 0.0});
    const NodeProblem problem =
        make_problem(4.0, 1.0, {1.0, 0.4}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0});
    EXPECT_FALSE(anm_response(xs, problem).has_value());
}

// Large w = κh/2 must not overflow: responses stay finite. Interface currents at these widths are
// ill-conditioned for k_eff = 1 (w₁ ≈ 780 at h = 3000): the exact solution changes by ~1.8 in J for
// a 1e-6 change in h, so continuity is not tested there. See the test below.
TEST(NodeResponseTest, LargeWidthStaysFinite) {
    const NodeCrossSections xs = reference_xs();
    const std::array<double, 3> widths{1200.0, 2000.0, 3000.0}; // w1 ≈ 312, 520, 780
    for (const double width : widths) {
        const auto anm = anm_response(xs, leaky_problem(width, 1.0));
        const auto nem = nem_response(xs, leaky_problem(width, 1.0));
        ASSERT_TRUE(anm.has_value());
        ASSERT_TRUE(nem.has_value());
        EXPECT_TRUE(all_finite(checked(anm)));
        EXPECT_TRUE(all_finite(checked(nem)));
    }

    const auto at = interface_at(NodeKernel::anm, xs, 3000.0, {1.0, 0.4}, {0.7, 0.25});
    ASSERT_TRUE(at.has_value());
    EXPECT_TRUE(checked(at).allFinite());
}

// Continuity in h where the solution is well conditioned. At k_eff = 1.5 both modes are hyperbolic
// (μ = 0.0041, 0.265) and w ≈ 1.0 and 7.7 at h = 30. The exact solution changes by ~1.6e-6
// relative for a 1e-6 change in h (high-precision reference), so the 1e-4 bound has ~60x margin.
TEST(NodeResponseTest, InterfaceCurrentContinuousInWidthWhenWellConditioned) {
    const NodeCrossSections xs = reference_xs();
    const auto at = interface_at(NodeKernel::anm, xs, 30.0, {1.0, 0.4}, {0.7, 0.25}, 1.5);
    const auto perturbed =
        interface_at(NodeKernel::anm, xs, 30.0 * (1.0 + 1e-6), {1.0, 0.4}, {0.7, 0.25}, 1.5);
    ASSERT_TRUE(at.has_value());
    ASSERT_TRUE(perturbed.has_value());
    EXPECT_TRUE(checked(at).allFinite());
    EXPECT_LE((checked(perturbed) - checked(at)).cwiseAbs().maxCoeff(),
              1e-4 * checked(at).cwiseAbs().maxCoeff());
}

// Series switch at w = 0.5 (TM Eqs. (5.18)–(5.20)): the response must be continuous across the
// switch for both trigonometric and hyperbolic modes. The physical change over h(1 ± 1e-10) is
// ~1e-10 relative, so 1e-8 separates real discontinuities from rounding.
TEST(NodeResponseTest, SeriesSwitchContinuity) {
    const NodeProblem problem =
        make_problem(1.0, 1.0, {1.0, 0.4}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0});
    // Decoupled node: B1² = −(Σr1 − νΣf1)/D1, so the first mode is the one crossing the switch.
    for (const double nu_f1 : {0.0, 0.15}) {
        const NodeCrossSections xs = make_xs({1.0, 0.5}, {0.1, 0.2}, 0.0, {nu_f1, 0.0});
        const double buckling_sq = -(0.1 - nu_f1) / 1.0;
        const double kappa = std::sqrt(std::abs(buckling_sq));
        const double h_star = 1.0 / kappa; // w = κh/2 = 0.5
        NodeProblem below = problem;
        NodeProblem above = problem;
        below.width_cm = h_star * (1.0 - 1e-10);
        above.width_cm = h_star * (1.0 + 1e-10);
        const auto response_below = anm_response(xs, below);
        const auto response_above = anm_response(xs, above);
        ASSERT_TRUE(response_below.has_value());
        ASSERT_TRUE(response_above.has_value());
        EXPECT_LE(max_diff(checked(response_below), checked(response_above)),
                  1e-8 * max_abs(checked(response_below)));
    }
}

// Fundamental mode at B0² = 0: λk∞ = 1 ± 1e-12 with zero leakage. The response is continuous
// through B0² = 0.
TEST(NodeResponseTest, FundamentalModeCrossingZeroBucklingContinuous) {
    const double nu_f2 = 0.1;
    const std::array<double, 2> removal{0.03, 0.1};
    const double down_scatter = 0.02;
    const NodeProblem problem =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0});
    std::array<NodeResponse, 2> responses{};
    for (std::size_t index = 0; index < 2; ++index) {
        const double sign = index == 0 ? 1.0 : -1.0;
        // k∞ = νΣf1/Σr1 + (Σ12/Σr1)(νΣf2/Σr2) = 1 + sign·1e-12 by construction.
        const double nu_f1 =
            (removal[0] * (1.0 + (sign * 1e-12))) - ((down_scatter * nu_f2) / removal[1]);
        const NodeCrossSections xs = make_xs({1.4, 0.4}, removal, down_scatter, {nu_f1, nu_f2});
        const auto response = anm_response(xs, problem);
        ASSERT_TRUE(response.has_value());
        responses[index] = checked(response);
    }
    EXPECT_LE(max_diff(responses[0], responses[1]), 1e-8 * max_abs(responses[0]));
}

// λk∞ = 1 exactly: det A = 0 exactly. Zero leakage gives a finite response; non-zero leakage has
// no solution and must return nullopt (TM Eq. (5.16) with A⁻¹).
TEST(NodeResponseTest, ExactlyCriticalDetZero) {
    const NodeCrossSections xs = make_xs({1.4, 0.4}, {0.03, 0.1}, 0.02, {0.03, 0.0});
    EXPECT_DOUBLE_EQ(k_infinity(xs), 1.0);

    const NodeProblem zero_leakage =
        make_problem(30.0, 1.0, {1.0, 0.4}, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0});
    const auto finite = anm_response(xs, zero_leakage);
    ASSERT_TRUE(finite.has_value());
    EXPECT_TRUE(all_finite(checked(finite)));

    EXPECT_FALSE(anm_response(xs, leaky_problem(30.0, 1.0)).has_value());

    // λk∞ = 1 ± 1e-12 with zero leakage: the response is continuous through det A = 0.
    for (const double sign : {1.0, -1.0}) {
        NodeProblem perturbed = zero_leakage;
        perturbed.inverse_eigenvalue = 1.0 + (sign * 1e-12);
        const auto response = anm_response(xs, perturbed);
        ASSERT_TRUE(response.has_value());
        EXPECT_LE(max_diff(checked(finite), checked(response)), 1e-8 * max_abs(checked(finite)));
    }
}

// Σ12 = 0 with a12 = −λνΣf2 ≠ 0 and coincident eigenvalues a11/D1 = a22/D2 = 0.1. The second
// eigenvector's denominator a22 D1 − a11 D2 = 0.05 − 0.05 is exactly zero, so ANM returns nullopt.
TEST(NodeResponseTest, DecoupledCoincidentEigenvaluesAnmNullopt) {
    const NodeCrossSections xs = make_xs({1.0, 0.5}, {0.1, 0.05}, 0.0, {0.0, 0.1});
    EXPECT_FALSE(anm_response(xs, leaky_problem(30.0, 1.0)).has_value());
}

// TM Eqs. (5.8)–(5.12): the NEM quartic must satisfy the transverse-integrated equation (5.1)
// weighted by 1, f1 = ξ and f2 = 3ξ² − ¼ (TM Eq. (5.4)). The quartic is rebuilt from the face
// values alone (TM Eq. (5.9)), so none of the kernel's constants 60, 140, 10, 35 or 10/3 is reused.
TEST(NodeResponseTest, NemSatisfiesMomentEquationsWithLeakage) {
    const NodeCrossSections xs = reference_xs();
    const NodeProblem problem = leaky_problem(30.0, 1.0);
    const auto response = nem_response(xs, problem);
    ASSERT_TRUE(response.has_value());

    const Vector2 x(0.3, -0.2);
    const Vector2 flux_minus = face_flux(checked(response), FaceSide::minus, x);
    const Vector2 flux_plus = face_flux(checked(response), FaceSide::plus, x);
    const Vector2 current_minus = face_current(checked(response), FaceSide::minus, x);
    const Vector2 current_plus = face_current(checked(response), FaceSide::plus, x);

    const double h = problem.width_cm;
    const double h_sq = h * h;
    const Vector2 diffusion(xs.diffusion_cm[0], xs.diffusion_cm[1]);
    const Matrix2 a = removal_operator(xs, problem.inverse_eigenvalue);
    const Vector2& phi_bar = problem.average_flux;

    // TM Eq. (5.9) inverted: a1 = φ+ − φ−, a2 = φ+ + φ− − 2φ̄, s± = −h D⁻¹ J± = a1 ± 3a2 + a3/2 ±
    // a4/5.
    const Vector2 a1 = flux_plus - flux_minus;
    const Vector2 a2 = flux_plus + flux_minus - (2.0 * phi_bar);
    const Vector2 s_plus = -(h * current_plus.cwiseQuotient(diffusion));
    const Vector2 s_minus = -(h * current_minus.cwiseQuotient(diffusion));
    const Vector2 a3 = s_plus + s_minus - (2.0 * a1);
    const Vector2 a4 = 2.5 * ((s_plus - s_minus) - (6.0 * a2));

    // 5-point Gauss–Legendre on [−½, ½]: exact for the degree-6 integrands below.
    constexpr std::array<double, 5> nodes{-0.45308992296933200, -0.26923465505284155, 0.0,
                                          0.26923465505284155, 0.45308992296933200};
    constexpr std::array<double, 5> weights{0.11846344252809455, 0.23931433524968325,
                                            0.28444444444444444, 0.23931433524968325,
                                            0.11846344252809455};

    std::array<Vector2, 3> residual{Vector2::Zero(), Vector2::Zero(), Vector2::Zero()};
    std::array<Vector2, 3> magnitude{Vector2::Zero(), Vector2::Zero(), Vector2::Zero()};
    for (std::size_t q = 0; q < nodes.size(); ++q) {
        const double xi = nodes[q];
        const double xi_sq = xi * xi;
        const double f2 = (3.0 * xi_sq) - 0.25;
        const double f3 = (xi * xi_sq) - (0.25 * xi);
        const double f4 = (xi_sq * xi_sq) - (0.3 * xi_sq) + (1.0 / 80.0);
        const Vector2 phi = phi_bar + (xi * a1) + (f2 * a2) + (f3 * a3) + (f4 * a4);
        const Vector2 phi_xx = (6.0 * a2) + ((6.0 * xi) * a3) + (((12.0 * xi_sq) - 0.6) * a4);
        const Vector2 leakage = problem.leakage_average + (xi * problem.leakage_linear) +
                                (f2 * problem.leakage_quadratic);
        const Vector2 diffusion_term = -(diffusion.cwiseProduct(phi_xx) / h_sq);
        const Vector2 absorption = a * phi;
        const Vector2 r = diffusion_term + absorption + leakage;
        const Vector2 bound =
            diffusion_term.cwiseAbs() + absorption.cwiseAbs() + leakage.cwiseAbs();
        const std::array<double, 3> test_weight{1.0, xi, f2};
        for (std::size_t k = 0; k < 3; ++k) {
            residual[k] += weights[q] * test_weight[k] * r;
            magnitude[k] += weights[q] * std::abs(test_weight[k]) * bound;
        }
    }
    for (std::size_t k = 0; k < 3; ++k) {
        for (Eigen::Index g = 0; g < 2; ++g) {
            EXPECT_LE(std::abs(residual[k][g]), 1e-13 * magnitude[k][g]);
        }
    }
}

// TM Eq. (3.9) integrated over the node: (J+ − J−)/h + Aφ̄ + ℓ̄ = 0, for any x and both kernels.
TEST(NodeResponseTest, NodeBalanceHoldsForBothKernelsWithLeakage) {
    const NodeCrossSections xs = reference_xs();
    const NodeProblem problem = leaky_problem(30.0, 1.0);
    const Vector2 x(0.3, -0.2);
    const Matrix2 a = removal_operator(xs, problem.inverse_eigenvalue);
    const Vector2 absorption = a * problem.average_flux;
    for (const NodeKernel kernel : {NodeKernel::nem, NodeKernel::anm}) {
        const auto response = node_response(kernel, xs, problem);
        ASSERT_TRUE(response.has_value());
        const Vector2 net = (face_current(checked(response), FaceSide::plus, x) -
                             face_current(checked(response), FaceSide::minus, x)) /
                            problem.width_cm;
        const Vector2 balance = net + absorption + problem.leakage_average;
        const double scale = std::max({net.cwiseAbs().maxCoeff(), absorption.cwiseAbs().maxCoeff(),
                                       problem.leakage_average.cwiseAbs().maxCoeff()});
        EXPECT_LE(balance.cwiseAbs().maxCoeff(), 1e-12 * scale);
    }
}

} // namespace nts::test
