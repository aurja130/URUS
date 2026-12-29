// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The adjoint flux of the CMFD eigenvalue problem: the forward eigenvalue iteration on the
// transposed final system (TM §9.1, Eq. (9.1); PARCS §9.4).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"

#include <span>
#include <vector>

namespace nts {

struct AdjointSolution {
    double k_eff = 0.0;           // eigenvalue of Mᵀw = λFᵀw at its last outer iteration
    std::vector<double> flux;     // φ*, unknown_index layout, dimensionless, adjoint normalization
    ConvergenceState convergence; // of the adjoint iteration on Mᵀ, Fᵀ and w = Vφ*
};

// TM Eq. (9.1), PARCS §9.4. The volume-integrated forward system is (VM)φ = λ(VF)φ, so its
// adjoint is (VM)ᵀφ* = λ(VF)ᵀφ* ⇔ Mᵀ(Vφ*) = λFᵀ(Vφ*). The transposed final system is solved by
// solve_eigenvalue (no nodal hook, same options), and φ*_{n,g} = w_{n,g} / V_n (volume weighting
// once). Normalization ([OURS]): with S_n = (F φ)_{n,0} of the forward flux, both groups are scaled
// by one factor so that Σ_n V_n φ*_{n,0} S_n = Σ_n V_n S_n. Sums are deterministic reductions.
// Preconditions: final_system square with M and F of the same shape; forward_flux.size() ==
// rows; volume_cm3.size() == node count; all volumes > 0; Σ V S > 0, and the adjoint's fission
// weight Σ V φ*₁ S > 0 before scaling (both asserted).
// The convergence state counts the entries that are not positive in all nodes and in those with
// fission (S_n ≠ 0), and holds the smallest entry over the largest.
// The observer, if given, receives each outer iteration of the adjoint eigenvalue solve (see
// solve_eigenvalue).
[[nodiscard]] AdjointSolution
solve_adjoint(const CmfdSystem& final_system, std::span<const double> forward_flux,
              std::span<const double> volume_cm3, const SolverOptions& options,
              const Parallelism& parallelism, const OuterIterationObserver& observer = {});

} // namespace nts
