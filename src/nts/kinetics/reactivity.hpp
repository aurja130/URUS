// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The adjoint-weighted edits of a changed core (TM §9.2, §9.3): the dynamic reactivity, its parts
// by cause and the point-kinetics parameters. They read a solution and change nothing in it.

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <array>
#include <span>

namespace nts::kinetics {

// The adjoint flux times the node volume, V^m φ*_{0,g}^m, in the unknown_index layout of the solve
// nodes: the weight of every sum below. Preconditions: adjoint_flux.size() == 2 volume_cm3.size().
[[nodiscard]] Eigen::VectorXd adjoint_weight(std::span<const double> adjoint_flux,
                                             std::span<const double> volume_cm3);

// ⟨φ*_0, (λ_0 F − M) φ⟩ of the operator `system` (the numerator of TM Eq. (9.2)).
[[nodiscard]] double weighted_net_production(const Eigen::VectorXd& weight,
                                             const CmfdSystem& system, double inverse_k,
                                             const Eigen::VectorXd& flux,
                                             const Parallelism& parallelism);

// The point-kinetics parameters of TM Eq. (9.4).
struct PointKineticsParameters {
    double weighted_fission_source = 0.0;                          // F = ⟨φ*_0, λ_0 F φ⟩
    double generation_time_s = 0.0;                                // Λ
    std::array<double, delayed_group_count> delayed_fraction = {}; // β_k^eff
};

// From the cross sections of the solve nodes, with the delayed fractions they carry. A flux that is
// not positive everywhere (a transient that has gone unstable) is no error here; Λ and β_k^eff are
// NaN when F = 0.
[[nodiscard]] PointKineticsParameters
point_kinetics_parameters(const Eigen::VectorXd& weight, std::span<const NodeCrossSections> nodes,
                          double inverse_k, const Eigen::VectorXd& flux,
                          const Parallelism& parallelism);

// The operators of TM Eq. (9.3): that of the level, that of the start, and those with one cause
// alone changed from the start. A null pointer is a cause that has not changed.
struct ReactivityOperators {
    const CmfdSystem* current = nullptr; // never null
    const CmfdSystem* initial = nullptr; // never null
    const CmfdSystem* rods = nullptr;
    const CmfdSystem* boron = nullptr;
    const CmfdSystem* doppler = nullptr;   // T_D
    const CmfdSystem* moderator = nullptr; // T_m and rho_m
    const CmfdSystem* poisons = nullptr;   // the xenon and samarium densities
    const CmfdSystem* coupling_corrections = nullptr;
};

struct Reactivity {
    double total = 0.0;                // ρ, TM Eq. (9.2)
    double rods = 0.0;                 // ρ_X of TM Eq. (9.3) ...
    double boron = 0.0;                //
    double doppler = 0.0;              //
    double moderator = 0.0;            //
    double poisons = 0.0;              //
    double coupling_corrections = 0.0; // ... of D̂
    double initial_operator = 0.0;     // ρ_NULL
    double remainder = 0.0;            // total − the others
};

// `weighted_fission_source` is F of the same flux with the current cross sections; every part is
// NaN when it is 0.
[[nodiscard]] Reactivity reactivity(const Eigen::VectorXd& weight,
                                    const ReactivityOperators& operators, double inverse_k,
                                    const Eigen::VectorXd& flux, double weighted_fission_source,
                                    const Parallelism& parallelism);

} // namespace nts::kinetics
