// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The neutronics mesh of §3 (nodes_per_assembly m): every coarse node is solved as m x m equal
// fine nodes in x and y. The coarse node stays the unit of the input, the thermal hydraulics, the
// rods, the poisons and the output; this module maps the coarse data onto the fine mesh and the
// fine results back onto the coarse nodes. With m = 1 nothing is copied: the solve uses the coarse
// reactor and cross sections themselves.

#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace nts {

class NodalMesh {
public:
    // The solve mesh of `coarse`, with m = coarse.nodes_per_assembly. `coarse` must outlive the
    // mesh and is not copied.
    explicit NodalMesh(const ReactorDescription& coarse);
    NodalMesh(const NodalMesh&) = delete;
    NodalMesh& operator=(const NodalMesh&) = delete;
    NodalMesh(NodalMesh&&) = delete;
    NodalMesh& operator=(NodalMesh&&) = delete;
    ~NodalMesh() = default;

    [[nodiscard]] std::size_t nodes_per_assembly() const { return m_; }
    // m > 1: the solve works on the refined mesh.
    [[nodiscard]] bool refined() const { return m_ > 1; }
    [[nodiscard]] const ReactorDescription& coarse() const { return *coarse_; }
    // The reactor the neutronics solves: the refined copy, or the coarse reactor when m = 1.
    [[nodiscard]] const ReactorDescription& solve() const;

    // The cross sections of the solve nodes. m = 1: `coarse_xs` itself. m > 1: one copy per fine
    // node of its coarse node, with the discontinuity factors and F_21 of the faces between parts
    // of one coarse node set to 1 and 0 (§3: the factors act on the outline faces only); `storage`
    // holds the copies and must outlive the returned span.
    [[nodiscard]] std::span<const NodeCrossSections>
    expand(std::span<const NodeCrossSections> coarse_xs,
           std::vector<NodeCrossSections>& storage) const;

    // The solve nodes of every node with a tip, the parts of one together. They point into `tips`.
    [[nodiscard]] std::vector<SolveTip> parts_of(std::span<const TipNode> tips) const;

    // Per coarse node: the sum of the values of its solve nodes (powers, volumes), in solve-node
    // order. m = 1: `solve_values` itself, moved, not copied.
    [[nodiscard]] std::vector<double> sum_parts(std::vector<double> solve_values) const;

    // Per coarse node and group (unknown_index layout): the solve flux averaged over the volumes
    // of its solve nodes (§3: fluxes are volume-averaged). m = 1: a copy of `solve_flux`.
    [[nodiscard]] std::vector<double> average_flux(std::span<const double> solve_flux) const;
    // The same of a flux no longer needed; m = 1: `solve_flux` itself, moved.
    [[nodiscard]] std::vector<double> average_flux(std::vector<double>&& solve_flux) const;

    // s_{u,g} of TM Eq. (7.6) per coarse node: the relative rise of the solve flux across the node
    // along x and y, [direction][group]. `average` is average_flux(solve_flux). Precondition: m
    // > 1.
    using FluxRise = std::array<std::array<double, energy_group_count>, 2>;
    [[nodiscard]] std::vector<FluxRise> flux_rise(std::span<const double> solve_flux,
                                                  std::span<const double> average) const;

private:
    const ReactorDescription* coarse_;
    std::size_t m_;
    ReactorDescription refined_;           // used only when m > 1
    std::vector<std::size_t> parent_;      // per solve node: its coarse node (m > 1)
    std::vector<double> solve_volume_cm3_; // per solve node (m > 1)
};

} // namespace nts
