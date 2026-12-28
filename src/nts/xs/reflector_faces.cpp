// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/xs/reflector_faces.hpp"

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace nts {
namespace {

struct Step {
    std::ptrdiff_t i = 0;
    std::ptrdiff_t j = 0;
};

// The step across a radial face; nullopt for an axial one.
std::optional<Step> step_across(Face face) {
    switch (face) {
    case Face::x_minus:
        return Step{.i = -1, .j = 0};
    case Face::x_plus:
        return Step{.i = 1, .j = 0};
    case Face::y_minus:
        return Step{.i = 0, .j = -1};
    case Face::y_plus:
        return Step{.i = 0, .j = 1};
    default:
        return std::nullopt;
    }
}

// The index of a node one step outside the map or inside it: at a reflective bounding face the map
// goes on as its mirror image, elsewhere nothing is there.
std::optional<std::size_t> mirrored(const ReactorDescription& reactor, std::ptrdiff_t index,
                                    std::size_t count, Face low, Face high) {
    const auto reflective = [&reactor](Face face) {
        return reactor.bounding_faces.at(static_cast<std::size_t>(face)).kind ==
               BoundaryKind::reflective;
    };
    if (index >= 0 && static_cast<std::size_t>(index) < count) {
        return static_cast<std::size_t>(index);
    }
    if (index < 0) {
        return reflective(low) ? std::optional<std::size_t>(0) : std::nullopt;
    }
    return reflective(high) ? std::optional(count - 1) : std::nullopt;
}

} // namespace

FuelOutline::FuelOutline(const Problem& problem) : reactor_(&problem.input.reactor) {
    if (!problem.input.solver_options.neighbour_correction) {
        return;
    }
    factors_.assign(reactor_->position_count(), nullptr);
    for (const std::size_t position : reactor_->node_positions) {
        const auto input = static_cast<std::size_t>(reactor_->composition_map[position]);
        const CompositionSet& set =
            problem.library.composition_sets[problem.compositions[input].set];
        if (set.reflector_face_factor) {
            factors_[position] = &*set.reflector_face_factor;
            any_ = true;
        }
    }
}

bool FuelOutline::is_fuel(std::ptrdiff_t i, std::ptrdiff_t j, std::size_t k) const {
    const std::optional<std::size_t> column =
        mirrored(*reactor_, i, reactor_->nx(), Face::x_minus, Face::x_plus);
    const std::optional<std::size_t> row =
        mirrored(*reactor_, j, reactor_->ny(), Face::y_minus, Face::y_plus);
    return column && row &&
           factors_[(((k * reactor_->ny()) + *row) * reactor_->nx()) + *column] != nullptr;
}

std::optional<ReflectorFaceClass> FuelOutline::face_class(std::size_t position, Face face) const {
    const std::optional<Step> across = step_across(face);
    if (!any_ || !across || factors_[position] == nullptr) {
        return std::nullopt;
    }
    const std::size_t nx = reactor_->nx();
    const auto i = static_cast<std::ptrdiff_t>(position % nx);
    const auto j = static_cast<std::ptrdiff_t>((position / nx) % reactor_->ny());
    const std::size_t k = position / (nx * reactor_->ny());
    const std::ptrdiff_t beyond_i = i + across->i;
    const std::ptrdiff_t beyond_j = j + across->j;
    if (beyond_i < 0 || beyond_j < 0 || static_cast<std::size_t>(beyond_i) >= nx ||
        static_cast<std::size_t>(beyond_j) >= reactor_->ny()) {
        return std::nullopt; // a bounding face
    }
    const std::size_t beyond = (((k * reactor_->ny()) + static_cast<std::size_t>(beyond_j)) * nx) +
                               static_cast<std::size_t>(beyond_i);
    if (reactor_->composition_map[beyond] < 0 || factors_[beyond] != nullptr) {
        return std::nullopt; // no node, or fuel
    }
    int outward = 0;
    int straight = 0;
    for (const std::ptrdiff_t end : {-1, 1}) {
        // Along the face: the direction across it turned by a right angle.
        const std::ptrdiff_t side_i = i + (end * across->j);
        const std::ptrdiff_t side_j = j + (end * across->i);
        if (is_fuel(side_i + across->i, side_j + across->j, k)) {
            continue; // turns inward
        }
        if (is_fuel(side_i, side_j, k)) {
            ++straight;
        } else {
            ++outward;
        }
    }
    return outward == 1 && straight == 1 ? ReflectorFaceClass::outward_corner
                                         : ReflectorFaceClass::other;
}

void FuelOutline::apply(std::size_t position, NodeCrossSections& node) const {
    for (std::size_t face = 0; face < face_count; ++face) {
        const std::optional<ReflectorFaceClass> found =
            face_class(position, static_cast<Face>(face));
        if (!found) {
            continue;
        }
        const std::array<double, energy_group_count>& factor =
            factors_[position]->at(static_cast<std::size_t>(*found));
        for (std::size_t g = 0; g < energy_group_count; ++g) {
            node.discontinuity_factor[(face * energy_group_count) + g] *= factor[g];
        }
    }
}

} // namespace nts
