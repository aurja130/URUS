// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"
#include "nts/xs/reflector_faces.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <optional>
#include <string>
#include <vector>

// The factors at the reflector (TM §7.7): the class of every face against a list made by hand.

namespace nts::test {
namespace {

std::int64_t composition_of(char mark) {
    if (mark == 'F') {
        return 0;
    }
    return mark == 'r' ? 1 : -1;
}

char mark_of(const std::optional<ReflectorFaceClass>& found) {
    if (!found) {
        return '-';
    }
    return *found == ReflectorFaceClass::outward_corner ? 'O' : 'o';
}

// A one-layer map drawn from the top row down: F fuel, r reflector, a dot no node.
struct Drawn {
    Problem problem;
    std::size_t nx = 0;
    std::size_t ny = 0;

    explicit Drawn(const std::vector<std::string>& rows)
        : nx(rows.front().size()), ny(rows.size()) {
        ReactorDescription& reactor = problem.input.reactor;
        reactor.width_x_cm.assign(nx, 20.0);
        reactor.width_y_cm.assign(ny, 20.0);
        reactor.width_z_cm = {20.0};
        for (BoundaryCondition& condition : reactor.bounding_faces) {
            condition.kind = BoundaryKind::vacuum;
        }
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                const char mark = rows[ny - 1 - j][i];
                const std::size_t position = (j * nx) + i;
                reactor.composition_map.push_back(composition_of(mark));
                reactor.position_nodes.push_back(
                    mark == '.' ? -1 : static_cast<std::int64_t>(reactor.node_positions.size()));
                if (mark != '.') {
                    reactor.node_positions.push_back(position);
                }
            }
        }
        problem.library.composition_sets.resize(2);
        problem.library.composition_sets[0].reflector_face_factor = {{{1.06, 1.13}, {1.02, 1.05}}};
        problem.compositions = {{.set = 0, .composition = 0}, {.set = 1, .composition = 0}};
        problem.input.solver_options.neighbour_correction = true;
    }

    // "O" outward corner, "o" other, "-" no class: x-, x+, y-, y+ of the node at (i, j).
    [[nodiscard]] std::string classes(std::size_t i, std::size_t j) const {
        const FuelOutline outline(problem);
        std::string text;
        for (const Face face : {Face::x_minus, Face::x_plus, Face::y_minus, Face::y_plus}) {
            const auto found = outline.face_class((j * nx) + i, face);
            text += mark_of(found);
        }
        return text;
    }
};

TEST(ReflectorFaces, EveryKindOfEnd) {
    // A step up on the right, a lone assembly on top, a hole and a map edge at the bottom.
    const Drawn map({
        ".rrr..", //
        ".rFrr.", //
        "rFFFFr", //
        "rFrFFr", //
        "rFFFFr", //
    });
    EXPECT_EQ(map.classes(2, 3), "oo-o"); // the lone one: sides inward and outward, top twice out
    EXPECT_EQ(map.classes(1, 2),
              "O--o"); // left: straight below, outward above; top inward, outward
    EXPECT_EQ(map.classes(4, 2), "-O-O"); // the upper right corner
    EXPECT_EQ(map.classes(3, 2), "---o"); // top: inward beside the lone one, straight on
    EXPECT_EQ(map.classes(4, 1), "-o--"); // right: straight on both ways
    EXPECT_EQ(map.classes(1, 1), "oo--"); // left straight; right: the hole, inward both ways
    EXPECT_EQ(map.classes(2, 0), "---o"); // bottom on the map's outside: none; top: the hole
    EXPECT_EQ(map.classes(4, 0), "-O--"); // right: straight above, nothing below
    EXPECT_EQ(map.classes(0, 1), "----"); // a reflector node
}

TEST(ReflectorFaces, TheOutlineOfBeavrs) {
    std::vector<std::string> rows(17, std::string(17, 'r'));
    // The fuel positions from the middle row outwards: half widths.
    const std::array<std::size_t, 8> reach{7, 7, 7, 7, 6, 6, 5, 3};
    for (std::size_t j = 0; j < reach.size(); ++j) {
        const std::string row = std::string(8 - reach.at(j), 'r') +
                                std::string((2 * reach.at(j)) + 1, 'F') +
                                std::string(8 - reach.at(j), 'r');
        rows.at(8 + j) = row;
        rows.at(8 - j) = row;
    }
    const Drawn map(rows);
    std::array<std::ptrdiff_t, 2> count{};
    for (std::size_t j = 0; j < 17; ++j) {
        for (std::size_t i = 0; i < 17; ++i) {
            const std::string text = map.classes(i, j);
            count[0] += std::ranges::count(text, 'O');
            count[1] += std::ranges::count(text, 'o');
        }
    }
    EXPECT_EQ(count[0], 16);
    EXPECT_EQ(count[1], 44);
}

// A quarter of a core between two mirrors has the classes of the whole.
TEST(ReflectorFaces, TheOutlineGoesOnBehindAMirror) {
    const Drawn whole({"rrrrrr", "rFFFFr", "rFFFFr", "rFFFFr", "rFFFFr", "rrrrrr"});
    Drawn quarter({"rrr", "FFr", "FFr"});
    EXPECT_EQ(quarter.classes(1, 0), "-O--"); // without mirrors the outline ends below
    for (const Face face : {Face::x_minus, Face::y_minus}) {
        quarter.problem.input.reactor.bounding_faces.at(static_cast<std::size_t>(face)).kind =
            BoundaryKind::reflective;
    }
    for (std::size_t j = 0; j < 3; ++j) {
        for (std::size_t i = 0; i < 3; ++i) {
            EXPECT_EQ(quarter.classes(i, j), whole.classes(i + 3, j + 3)) << i << ", " << j;
        }
    }
}

TEST(ReflectorFaces, OnlyFacesWithAClassTakeTheirFactor) {
    Drawn map({"rrr", "rFF", "rFF"});
    NodeCrossSections node;
    node.discontinuity_factor.fill(1.0);
    FuelOutline(map.problem).apply((1 * 3) + 1, node); // left and top at the outer corner
    const std::array<double, 12> expected{1.06, 1.13, 1.0, 1.0, 1.0, 1.0,
                                          1.06, 1.13, 1.0, 1.0, 1.0, 1.0};
    EXPECT_EQ(node.discontinuity_factor, expected);

    map.problem.input.solver_options.neighbour_correction = false;
    NodeCrossSections plain;
    plain.discontinuity_factor.fill(1.0);
    const FuelOutline off(map.problem);
    EXPECT_FALSE(off.any());
    off.apply((1 * 3) + 1, plain);
    EXPECT_TRUE(std::ranges::all_of(plain.discontinuity_factor, [](double f) { return f == 1.0; }));
    EXPECT_FALSE(off.face_class((1 * 3) + 1, Face::x_minus).has_value());
}

} // namespace
} // namespace nts::test
