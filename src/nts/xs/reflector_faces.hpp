// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The faces of the fuel at the reflector and their factors (TM §7.7).

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace nts {

// The class of a radial face between a fuel node and a node that is not fuel (TM §7.7), in the
// order of the library's rows.
enum class ReflectorFaceClass : std::uint8_t { outward_corner, other };

// The fuel of a reactor's map for TM Eq. (7.7): per position, the factors of the set its
// composition is bound to, null where that set holds none and at an excluded position.
class FuelOutline {
public:
    using Factors = std::array<std::array<double, energy_group_count>, 2>; // [class][group]

    explicit FuelOutline(const Problem& problem);

    // Whether some node has factors; else apply() changes nothing.
    [[nodiscard]] bool any() const { return any_; }
    // The class of `face` of the node at `position`; nullopt when the node is no fuel, its
    // neighbour there is, or the face is axial.
    [[nodiscard]] std::optional<ReflectorFaceClass> face_class(std::size_t position,
                                                               Face face) const;
    // Multiplies the discontinuity factors of the node at `position` by e_g on its faces with a
    // class.
    void apply(std::size_t position, NodeCrossSections& node) const;

private:
    [[nodiscard]] bool is_fuel(std::ptrdiff_t i, std::ptrdiff_t j, std::size_t k) const;

    const ReactorDescription* reactor_;
    std::vector<const Factors*> factors_; // per position; empty when no set holds factors
    bool any_ = false;
};

} // namespace nts
