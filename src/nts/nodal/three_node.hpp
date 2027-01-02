// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The fine-mesh problem around a rod tip (TM §8.3, Eq. (8.4)): a partly rodded node with the nodes
// below and above it, each of one or more materials along z, in mesh-centred finite differences.

#include "nts/io/nodal_library.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace nts {

// One material of a column node, from `bottom` to `top`, fractions of its height.
struct ColumnMaterial {
    double bottom = 0.0;
    double top = 1.0;
    const NodeCrossSections* cross_sections = nullptr;
};

struct ColumnNode {
    double height_cm = 0.0;
    Eigen::Vector2d average_flux = Eigen::Vector2d::Zero();
    // The transverse leakage ℓ̄ + ρ1 ξ + ρ2 (3ξ² − ¼) of TM Eq. (5.4), cm^-3 s^-1.
    Eigen::Vector2d leakage_average = Eigen::Vector2d::Zero();
    Eigen::Vector2d leakage_linear = Eigen::Vector2d::Zero();
    Eigen::Vector2d leakage_quadratic = Eigen::Vector2d::Zero();
    std::vector<ColumnMaterial> materials; // from the bottom up, without gaps
};

struct ThreeNodeProblem {
    // Without a node there the end of `tip` has the albedo below.
    std::optional<ColumnNode> below;
    ColumnNode tip;
    std::optional<ColumnNode> above;
    std::array<double, energy_group_count> albedo_below{};
    std::array<double, energy_group_count> albedo_above{};
    double inverse_eigenvalue = 0.0; // λ
    std::size_t meshes = 0;          // N_fine, of every material
};

struct ThreeNodeSolution {
    Eigen::Vector2d current_below; // net, +z, through the faces of `tip`
    Eigen::Vector2d current_above;
    std::vector<Eigen::Vector2d> material_flux; // the means over the materials of `tip`
    Eigen::Vector2d average_flux;               // over `tip`; its own average_flux is not imposed
};

// nullopt when the equations are singular or not met to 1e-8 of their largest term, or when a mesh
// flux of `tip` is not positive.
[[nodiscard]] std::optional<ThreeNodeSolution> solve_three_nodes(const ThreeNodeProblem& problem);

} // namespace nts
