// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/solve/nodal_mesh.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/nodal/nodal_update.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace nts {
namespace {

// The fine width of each of the m parts of every coarse width, in coarse order (§3: m equal nodes).
std::vector<double> refined_widths(const std::vector<double>& coarse, std::size_t m) {
    std::vector<double> fine;
    fine.reserve(coarse.size() * m);
    for (const double width : coarse) {
        for (std::size_t part = 0; part < m; ++part) {
            fine.push_back(width / static_cast<double>(m));
        }
    }
    return fine;
}

// §3: a discontinuity factor and F_21 of a face shared by two parts of one coarse node are
// 1 and 0; the factors act on the outline faces of the coarse node only.
void set_inner_face(NodeCrossSections& xs, Face face) {
    const auto index = static_cast<std::size_t>(face);
    for (std::size_t group = 0; group < energy_group_count; ++group) {
        xs.discontinuity_factor[(index * energy_group_count) + group] = 1.0;
    }
    xs.thermal_factor_from_fast[index] = 0.0;
}

} // namespace

NodalMesh::NodalMesh(const ReactorDescription& coarse)
    : coarse_(&coarse), m_(coarse.nodes_per_assembly) {
    NTS_ASSERT(m_ >= 1, "nodes_per_assembly must be at least 1");
    if (m_ == 1) {
        return;
    }
    const std::size_t nx = coarse.nx();
    const std::size_t ny = coarse.ny();
    const std::size_t nz = coarse.nz();
    refined_.width_x_cm = refined_widths(coarse.width_x_cm, m_);
    refined_.width_y_cm = refined_widths(coarse.width_y_cm, m_);
    refined_.width_z_cm = coarse.width_z_cm;
    refined_.bounding_faces = coarse.bounding_faces;
    refined_.exterior = coarse.exterior;
    const std::size_t fnx = nx * m_;
    const std::size_t fny = ny * m_;
    refined_.composition_map.assign(fnx * fny * nz, -1);
    refined_.position_nodes.assign(fnx * fny * nz, -1);
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t fj = 0; fj < fny; ++fj) {
            for (std::size_t fi = 0; fi < fnx; ++fi) {
                const std::size_t position = (((k * fny) + fj) * fnx) + fi;
                const std::size_t coarse_position = (((k * ny) + (fj / m_)) * nx) + (fi / m_);
                const std::int64_t value = coarse.composition_map[coarse_position];
                refined_.composition_map[position] = value;
                if (value == -1) {
                    continue;
                }
                // §3: the solve nodes of a coarse node are numbered in the refined position order.
                refined_.position_nodes[position] =
                    static_cast<std::int64_t>(refined_.node_positions.size());
                refined_.node_positions.push_back(position);
                parent_.push_back(static_cast<std::size_t>(coarse.position_nodes[coarse_position]));
                solve_volume_cm3_.push_back(refined_.width_x_cm[fi] * refined_.width_y_cm[fj] *
                                            refined_.width_z_cm[k]);
            }
        }
    }
}

const ReactorDescription& NodalMesh::solve() const {
    return refined() ? refined_ : *coarse_;
}

std::span<const NodeCrossSections>
NodalMesh::expand(std::span<const NodeCrossSections> coarse_xs,
                  std::vector<NodeCrossSections>& storage) const {
    NTS_ASSERT(coarse_xs.size() == coarse_->node_count(),
               "one cross section set per coarse node is needed");
    if (!refined()) {
        return coarse_xs;
    }
    storage.resize(parent_.size());
    const std::size_t fnx = refined_.nx();
    const std::size_t fny = refined_.ny();
    for (std::size_t node = 0; node < parent_.size(); ++node) {
        NodeCrossSections& xs = storage[node];
        xs = coarse_xs[parent_[node]];
        const std::size_t position = refined_.node_positions[node];
        const std::size_t i = (position % fnx) % m_;
        const std::size_t j = ((position / fnx) % fny) % m_;
        if (i > 0) {
            set_inner_face(xs, Face::x_minus);
        }
        if (i + 1 < m_) {
            set_inner_face(xs, Face::x_plus);
        }
        if (j > 0) {
            set_inner_face(xs, Face::y_minus);
        }
        if (j + 1 < m_) {
            set_inner_face(xs, Face::y_plus);
        }
    }
    return storage;
}

std::vector<double> NodalMesh::sum_parts(std::vector<double> solve_values) const {
    NTS_ASSERT(solve_values.size() == (refined() ? parent_.size() : coarse_->node_count()),
               "one value per solve node is needed");
    if (!refined()) {
        return solve_values;
    }
    std::vector<double> sums(coarse_->node_count(), 0.0);
    for (std::size_t node = 0; node < parent_.size(); ++node) {
        sums[parent_[node]] += solve_values[node];
    }
    return sums;
}

std::vector<double> NodalMesh::average_flux(std::vector<double>&& solve_flux) const {
    if (!refined()) {
        return std::move(solve_flux);
    }
    return average_flux(std::span<const double>(solve_flux));
}

std::vector<double> NodalMesh::average_flux(std::span<const double> solve_flux) const {
    NTS_ASSERT(solve_flux.size() ==
                   energy_group_count * (refined() ? parent_.size() : coarse_->node_count()),
               "the solve flux is in unknown_index layout over the solve nodes");
    if (!refined()) {
        return {solve_flux.begin(), solve_flux.end()};
    }
    const std::size_t coarse_count = coarse_->node_count();
    std::vector<double> flux(energy_group_count * coarse_count, 0.0);
    std::vector<double> volume(coarse_count, 0.0);
    for (std::size_t node = 0; node < parent_.size(); ++node) {
        const std::size_t parent = parent_[node];
        volume[parent] += solve_volume_cm3_[node];
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            flux[(parent * energy_group_count) + group] +=
                solve_volume_cm3_[node] * solve_flux[(node * energy_group_count) + group];
        }
    }
    for (std::size_t node = 0; node < coarse_count; ++node) {
        for (std::size_t group = 0; group < energy_group_count; ++group) {
            flux[(node * energy_group_count) + group] /= volume[node];
        }
    }
    return flux;
}

std::vector<SolveTip> NodalMesh::parts_of(std::span<const TipNode> tips) const {
    std::vector<SolveTip> parts;
    for (const TipNode& tip : tips) {
        if (!refined()) {
            parts.push_back({.node = tip.node, .tip = &tip});
            continue;
        }
        for (std::size_t node = 0; node < parent_.size(); ++node) {
            if (parent_[node] == tip.node) {
                parts.push_back({.node = node, .tip = &tip});
            }
        }
    }
    return parts;
}

std::vector<NodalMesh::FluxRise> NodalMesh::flux_rise(std::span<const double> solve_flux,
                                                      std::span<const double> average) const {
    NTS_ASSERT(refined(), "the flux rise needs two solve nodes on a side");
    NTS_ASSERT(solve_flux.size() == energy_group_count * parent_.size() &&
                   average.size() == energy_group_count * coarse_->node_count(),
               "one flux per solve node and one average per coarse node are needed");
    const auto m = static_cast<double>(m_);
    // The m² parts of a node are equal, so its mean of ξ φ is their sum over m².
    const double factor = 12.0 / ((1.0 - (1.0 / (m * m))) * m * m);
    std::vector<FluxRise> rise(coarse_->node_count(), FluxRise{});
    for (std::size_t node = 0; node < parent_.size(); ++node) {
        const std::size_t position = refined_.node_positions[node];
        const std::array<std::size_t, 2> part{(position % refined_.nx()) % m_,
                                              ((position / refined_.nx()) % refined_.ny()) % m_};
        FluxRise& own = rise[parent_[node]];
        for (std::size_t u = 0; u < 2; ++u) {
            const double centre = ((static_cast<double>(part[u]) + 0.5) / m) - 0.5;
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                own[u][g] += factor * centre * solve_flux[(node * energy_group_count) + g];
            }
        }
    }
    for (std::size_t node = 0; node < rise.size(); ++node) {
        for (std::array<double, energy_group_count>& direction : rise[node]) {
            for (std::size_t g = 0; g < energy_group_count; ++g) {
                const double mean = average[(node * energy_group_count) + g];
                direction[g] = mean > 0.0 ? direction[g] / mean : 0.0;
            }
        }
    }
    return rise;
}

} // namespace nts
