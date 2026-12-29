// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/nodal/node_response.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/LU>

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>

namespace nts {
namespace {

using Matrix2 = Eigen::Matrix2d;
using Vector2 = Eigen::Vector2d;

// Taylor series of sin w / w (sign −1) and sinh w / w (sign +1) in w²: below the switch the first
// seven terms carry the truncation error well below 1e-16 relative.
constexpr double series_switch = 0.5;
constexpr int series_terms = 7;

// Σ_n (sign·w²)^n / (2n+1)!.
[[nodiscard]] double odd_series(double w, double sign) {
    const double ratio = sign * w * w;
    double term = 1.0;
    double sum = 0.0;
    for (int n = 0; n < series_terms; ++n) {
        sum += term;
        const int k = 2 * n;
        term *= ratio / static_cast<double>((k + 2) * (k + 3));
    }
    return sum;
}

void check_problem(const NodeCrossSections& xs, const NodeProblem& problem) {
    NTS_ASSERT(problem.width_cm > 0.0, "node width must be positive");
    NTS_ASSERT(problem.inverse_eigenvalue > 0.0, "inverse eigenvalue 1/k_eff must be positive");
    NTS_ASSERT(xs.diffusion_cm[0] > 0.0 && xs.diffusion_cm[1] > 0.0,
               "diffusion coefficients must be positive");
}

[[nodiscard]] bool is_zero(const Vector2& v) {
    return v.cwiseAbs().maxCoeff() == 0.0;
}

[[nodiscard]] Matrix2 diffusion_matrix(const NodeCrossSections& xs) {
    const Vector2 diagonal(xs.diffusion_cm[0], xs.diffusion_cm[1]);
    return diagonal.asDiagonal();
}

// TM Eq. (5.2): A = [[Σr1 − λνΣf1, −λνΣf2], [−Σ12, Σr2]].
[[nodiscard]] Matrix2 removal_matrix(const NodeCrossSections& xs, double inverse_eigenvalue) {
    Matrix2 a;
    a << xs.removal_per_cm[0] - (inverse_eigenvalue * xs.nu_fission_per_cm[0]),
        -(inverse_eigenvalue * xs.nu_fission_per_cm[1]), -xs.down_scatter_per_cm,
        xs.removal_per_cm[1];
    return a;
}

// (r, 1) scaled so its largest entry has modulus one; the same eigenvector.
[[nodiscard]] Vector2 ratio_vector(double r) {
    return std::abs(r) <= 1.0 ? Vector2(r, 1.0) : Vector2(1.0, 1.0 / r);
}

// One mode of the homogeneous problem: buckling B² = −μ and eigenvector s of D⁻¹A (TM Eq. (5.17)).
struct Mode {
    double buckling_sq_per_cm2 = 0.0;
    Vector2 eigenvector = Vector2::Zero();
};

// TM Eqs. (5.17)–(5.18): the two roots and eigenvectors of D⁻¹A. Coupled groups (Σ12 > 0) take the
// roots of the quadratic in stable form, with eigenvectors (r, 1), r = (D2 B² + Σr2)/Σ12.
// Decoupled groups have A triangular: roots −a11/D1 with s = (1, 0) and −a22/D2 with
// s = (r, 1), r = a12 D2 / (a22 D1 − a11 D2). nullopt when that r is undefined with a12 ≠ 0.
[[nodiscard]] std::optional<std::array<Mode, 2>> eigenmodes(const NodeCrossSections& xs,
                                                            const Matrix2& a) {
    const double d1 = xs.diffusion_cm[0];
    const double d2 = xs.diffusion_cm[1];
    if (xs.down_scatter_per_cm != 0.0) {
        const double p = a(0, 0) / d1;
        const double q = a(1, 1) / d2;
        const double b = 0.5 * (p + q);
        const double c = ((a(0, 0) * a(1, 1)) - (a(0, 1) * a(1, 0))) / (d1 * d2);
        const double disc = (0.25 * (p - q) * (p - q)) + (a(0, 1) * a(1, 0) / (d1 * d2));
        // disc = 0 only when p = q and a12 = 0 with Σ12 > 0: a double root whose D⁻¹A is a Jordan
        // block, so no eigenvector basis exists (TM Eq. (5.17)).
        if (disc == 0.0) {
            return std::nullopt;
        }
        const double t = -(b + std::copysign(std::sqrt(disc), b));
        // disc > 0 here, so |t| ≥ √disc > 0 and c / t is finite.
        const double other = c / t;
        std::array<Mode, 2> modes{};
        for (std::size_t i = 0; i < 2; ++i) {
            const double buckling_sq = i == 0 ? t : other;
            const double r = ((d2 * buckling_sq) + a(1, 1)) / xs.down_scatter_per_cm;
            modes[i] = Mode{.buckling_sq_per_cm2 = buckling_sq, .eigenvector = ratio_vector(r)};
        }
        return modes;
    }
    const double den = (a(1, 1) * d1) - (a(0, 0) * d2);
    Vector2 second_vector = Vector2(0.0, 1.0);
    if (den != 0.0) {
        second_vector = ratio_vector(a(0, 1) * d2 / den);
    } else if (a(0, 1) != 0.0) {
        return std::nullopt;
    }
    return std::array<Mode, 2>{
        Mode{.buckling_sq_per_cm2 = -a(0, 0) / d1, .eigenvector = Vector2(1.0, 0.0)},
        Mode{.buckling_sq_per_cm2 = -a(1, 1) / d2, .eigenvector = second_vector}};
}

// Face and node-averaged values of the normalised mode functions of TM Eq. (5.19):
// ĉ = cos(κu) or cosh(κu)/cosh w, ŝ = sin(κu)/κ or sinh(κu)/(κ cosh w). With these scalings
// ĉ(±h/2) = C, ŝ(±h/2) = ±(h/2)S, ĉ'(h/2) = −B²(h/2)S, ŝ'(h/2) = C, and the node average of ĉ is S.
struct ModeFactors {
    double face_cos = 1.0;  // C
    double sin_ratio = 1.0; // S
};

// w = κh/2 with κ = √|B²|. For B² < 0 the scaled average is tanh w / w (sinh w / w over cosh w).
[[nodiscard]] ModeFactors mode_factors(double buckling_sq_per_cm2, double width_cm) {
    const double w = std::sqrt(std::abs(buckling_sq_per_cm2)) * width_cm / 2.0;
    if (buckling_sq_per_cm2 >= 0.0) {
        return ModeFactors{.face_cos = std::cos(w),
                           .sin_ratio = w < series_switch ? odd_series(w, -1.0) : std::sin(w) / w};
    }
    if (w < series_switch) {
        return ModeFactors{.face_cos = 1.0, .sin_ratio = odd_series(w, 1.0) / std::cosh(w)};
    }
    return ModeFactors{.face_cos = 1.0, .sin_ratio = std::tanh(w) / w};
}

} // namespace

// TM Eq. (5.3).
double k_infinity(const NodeCrossSections& xs) {
    const double nu_f1 = xs.nu_fission_per_cm[0];
    const double nu_f2 = xs.nu_fission_per_cm[1];
    if (nu_f1 == 0.0 && nu_f2 == 0.0) {
        return 0.0;
    }
    NTS_ASSERT(xs.removal_per_cm[0] > 0.0, "fast removal cross section must be positive");
    double k = nu_f1 / xs.removal_per_cm[0];
    if (nu_f2 != 0.0) {
        NTS_ASSERT(xs.removal_per_cm[1] > 0.0, "thermal removal cross section must be positive");
        k += (xs.down_scatter_per_cm / xs.removal_per_cm[0]) * (nu_f2 / xs.removal_per_cm[1]);
    }
    return k;
}

// TM Eq. (5.27).
NodeKernel select_kernel(KernelChoice choice, const NodeCrossSections& xs, double k_eff,
                         double threshold) {
    NTS_ASSERT(choice != KernelChoice::finite_difference, "select_kernel needs a nodal kernel");
    NTS_ASSERT(k_eff > 0.0, "k_eff must be positive");
    NTS_ASSERT(threshold >= 0.0, "kernel switch threshold must be non-negative");
    if (choice == KernelChoice::nem) {
        return NodeKernel::nem;
    }
    if (choice == KernelChoice::anm) {
        return NodeKernel::anm;
    }
    return std::abs(1.0 - (k_infinity(xs) / k_eff)) < threshold ? NodeKernel::nem : NodeKernel::anm;
}

NodeKernel settle_kernel(NodeKernel selected, NodeKernelHistory& history) {
    if (history.nem_entries >= kept_nem_entry) {
        return NodeKernel::nem;
    }
    if (selected == NodeKernel::nem && history.last == NodeKernel::anm) {
        ++history.nem_entries;
    }
    history.last = selected;
    return selected;
}

// TM Eqs. (5.8)–(5.15): the transverse-integrated quartic NEM, with the flux moments a2, a4 and the
// linear and quadratic leakage responses through M3 = 60D/h² + A and M4 = 140D/h² + (10/3)A.
std::optional<NodeResponse> nem_response(const NodeCrossSections& xs, const NodeProblem& problem) {
    check_problem(xs, problem);
    const double h = problem.width_cm;
    const double h_sq = h * h;
    const Matrix2 d = diffusion_matrix(xs);
    const Matrix2 d_inv = d.inverse();
    const Matrix2 a = removal_matrix(xs, problem.inverse_eigenvalue);
    const Matrix2 m3 = ((60.0 / h_sq) * d) + a;
    const Matrix2 m4 = ((140.0 / h_sq) * d) + ((10.0 / 3.0) * a);
    if (m3.determinant() == 0.0 || m4.determinant() == 0.0) {
        return std::nullopt;
    }
    const Vector2 g = (a * problem.average_flux) + problem.leakage_average;
    const Vector2 dinv_g = d_inv * g;
    const Vector2 a4 =
        m4.inverse() * ((35.0 * problem.leakage_quadratic) + ((35.0 / 6.0) * h_sq * (a * dinv_g)));
    const Vector2 a2 = ((h_sq / 6.0) * dinv_g) - (a4 / 15.0);
    const Matrix2 m3_inv = m3.inverse();
    const Matrix2 t_mat = 10.0 * (m3_inv * a);
    const Vector2 t_vec = 10.0 * (m3_inv * problem.leakage_linear);

    NodeResponse response;
    const Vector2 flux = problem.average_flux + (0.5 * a2);
    response.flux_offset[face_index(FaceSide::minus)] = flux;
    response.flux_offset[face_index(FaceSide::plus)] = flux;
    response.flux_slope[face_index(FaceSide::minus)] = -0.5 * Matrix2::Identity();
    response.flux_slope[face_index(FaceSide::plus)] = 0.5 * Matrix2::Identity();
    response.current_offset[face_index(FaceSide::plus)] =
        -((1.0 / h) * (d * ((3.0 * a2) + (0.5 * t_vec) + (0.2 * a4))));
    response.current_offset[face_index(FaceSide::minus)] =
        -((1.0 / h) * (d * ((-3.0 * a2) + (0.5 * t_vec) - (0.2 * a4))));
    const Matrix2 current_slope = -((1.0 / h) * (d * (Matrix2::Identity() + (0.5 * t_mat))));
    response.current_slope[face_index(FaceSide::minus)] = current_slope;
    response.current_slope[face_index(FaceSide::plus)] = current_slope;
    return response;
}

// TM Eqs. (5.16)–(5.22).
std::optional<NodeResponse> anm_response(const NodeCrossSections& xs, const NodeProblem& problem) {
    check_problem(xs, problem);
    const double h = problem.width_cm;
    const Matrix2 d = diffusion_matrix(xs);
    const Matrix2 a = removal_matrix(xs, problem.inverse_eigenvalue);
    const bool leaky = !is_zero(problem.leakage_average) || !is_zero(problem.leakage_linear) ||
                       !is_zero(problem.leakage_quadratic);
    const double det_a = (a(0, 0) * a(1, 1)) - (a(0, 1) * a(1, 0));

    // TM Eq. (5.16): particular solution φ^P(ξ) = c0 + c1 ξ + c2 (3ξ² − ¼), with 6/h² from D φ^P''.
    Vector2 c0 = Vector2::Zero();
    Vector2 c1 = Vector2::Zero();
    Vector2 c2 = Vector2::Zero();
    if (det_a == 0.0) {
        if (leaky) {
            return std::nullopt;
        }
    } else {
        const Matrix2 a_inv = a.inverse();
        c2 = -(a_inv * problem.leakage_quadratic);
        c1 = -(a_inv * problem.leakage_linear);
        c0 = -(a_inv * (problem.leakage_average - ((6.0 / (h * h)) * (d * c2))));
    }

    // TM Eqs. (5.17)–(5.19): homogeneous modes Σ_i s_i (α_i ĉ_i(ξ) + β_i ŝ_i(ξ)).
    const auto modes = eigenmodes(xs, a);
    if (!modes) {
        return std::nullopt;
    }
    Matrix2 s_mat = Matrix2::Zero();
    Vector2 face_cos = Vector2::Zero();
    Vector2 sin_ratio = Vector2::Zero();
    Vector2 buckling_sq = Vector2::Zero();
    for (Eigen::Index i = 0; i < 2; ++i) {
        const Mode& mode = (*modes)[static_cast<std::size_t>(i)];
        const ModeFactors f = mode_factors(mode.buckling_sq_per_cm2, h);
        s_mat.col(i) = mode.eigenvector;
        face_cos(i) = f.face_cos;
        sin_ratio(i) = f.sin_ratio;
        buckling_sq(i) = mode.buckling_sq_per_cm2;
    }

    // TM Eq. (5.21): Σ_i s_i S_i e_i = φ̄ − c0 for the even amplitudes e_i.
    const Matrix2 even_matrix = s_mat * sin_ratio.asDiagonal();
    if (even_matrix.determinant() == 0.0) {
        return std::nullopt;
    }
    const Vector2 e = even_matrix.inverse() * (problem.average_flux - c0);

    // TM Eq. (5.20): derivatives of the even functions at the face, ĉ'(h/2) = −B²(h/2)S.
    const Vector2 even_slope_factor = -(0.5 * h) * buckling_sq.cwiseProduct(sin_ratio);
    const Matrix2 face_cos_matrix = s_mat * face_cos.asDiagonal();
    const Matrix2 even_slope_matrix = s_mat * even_slope_factor.asDiagonal();

    const Vector2 even_flux = face_cos_matrix * e;
    const Vector2 even_derivative = even_slope_matrix * e;
    const Vector2 linear_half = 0.5 * c1;
    const Vector2 quadratic_half = 0.5 * c2;

    NodeResponse response;
    response.flux_offset[face_index(FaceSide::minus)] =
        even_flux + c0 - linear_half + quadratic_half;
    response.flux_offset[face_index(FaceSide::plus)] =
        even_flux + c0 + linear_half + quadratic_half;
    response.flux_slope[face_index(FaceSide::minus)] = -(0.5 * h) * even_matrix;
    response.flux_slope[face_index(FaceSide::plus)] = (0.5 * h) * even_matrix;
    response.current_offset[face_index(FaceSide::plus)] =
        -(d * (even_derivative + ((c1 + (3.0 * c2)) / h)));
    response.current_offset[face_index(FaceSide::minus)] =
        -(d * (-even_derivative + ((c1 - (3.0 * c2)) / h)));
    const Matrix2 current_slope = -(d * face_cos_matrix);
    response.current_slope[face_index(FaceSide::minus)] = current_slope;
    response.current_slope[face_index(FaceSide::plus)] = current_slope;
    return response;
}

std::optional<NodeResponse> node_response(NodeKernel kernel, const NodeCrossSections& xs,
                                          const NodeProblem& problem) {
    return kernel == NodeKernel::nem ? nem_response(xs, problem) : anm_response(xs, problem);
}

} // namespace nts
