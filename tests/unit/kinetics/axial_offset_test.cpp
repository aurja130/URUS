// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// The axial offset of a transient's history (output contract §5c).

#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/kinetics/transient.hpp"

#include <gtest/gtest.h>

#include <array>
#include <vector>

#include "core_fixture.hpp"

namespace {

// Two columns. Reflector layers of 7 and 20 cm around fuel layers of 10, 30 and 60 cm: the middle
// of the fuel is 50 cm up, inside the third fuel layer, five sixths of which lie above.
TEST(AxialOffset, HalvesTheHeightWithFission) {
    std::array<nts::BoundaryCondition, nts::face_count> faces{};
    faces.fill(nts::test::boundary(nts::BoundaryKind::reflective));
    const nts::ReactorDescription reactor =
        nts::test::make_reactor({1.0, 1.0}, {1.0}, {7.0, 10.0, 30.0, 60.0, 20.0}, faces);
    const std::vector<double> power{0.0, 0.0, 1.0, 3.0, 5.0, 3.0, 6.0, 6.0, 0.0, 0.0};
    // Upper 10, lower 4 + 8 + 2 of 24.
    EXPECT_DOUBLE_EQ(nts::kinetics::axial_offset(reactor, power), (10.0 - 14.0) / 24.0);
    EXPECT_EQ(nts::kinetics::axial_offset(reactor, std::vector<double>(10, 0.0)), 0.0);
}

} // namespace
