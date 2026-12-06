// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/units.hpp"

#include <gtest/gtest.h>

namespace {

TEST(UnitsTest, LengthFromCentimetresIsExact) {
    EXPECT_DOUBLE_EQ(nts::units::metres_from_centimetres(10.0), 0.1);
    EXPECT_DOUBLE_EQ(nts::units::metres_from_centimetres(21.5), 0.215);
    EXPECT_DOUBLE_EQ(nts::units::metres_from_centimetres(0.0), 0.0);
}

TEST(UnitsTest, AreaFromSquareCentimetresIsExact) {
    EXPECT_DOUBLE_EQ(nts::units::square_metres_from_square_centimetres(1.0), 1.0e-4);
    EXPECT_DOUBLE_EQ(nts::units::square_metres_from_square_centimetres(250.0), 0.025);
    EXPECT_DOUBLE_EQ(nts::units::square_metres_from_square_centimetres(0.0), 0.0);
}

TEST(UnitsTest, VolumeFromCubicCentimetresIsExact) {
    EXPECT_DOUBLE_EQ(nts::units::cubic_metres_from_cubic_centimetres(1.0), 1.0e-6);
    EXPECT_DOUBLE_EQ(nts::units::cubic_metres_from_cubic_centimetres(2500.0), 2.5e-3);
    EXPECT_DOUBLE_EQ(nts::units::cubic_metres_from_cubic_centimetres(0.0), 0.0);
}

TEST(UnitsTest, DensityFromGramsPerCubicCentimetreIsExact) {
    EXPECT_DOUBLE_EQ(nts::units::kilograms_per_cubic_metre_from_grams_per_cubic_centimetre(1.0),
                     1.0e3);
    EXPECT_DOUBLE_EQ(
        nts::units::kilograms_per_cubic_metre_from_grams_per_cubic_centimetre(10.97114), 10971.14);
    EXPECT_DOUBLE_EQ(nts::units::kilograms_per_cubic_metre_from_grams_per_cubic_centimetre(0.0),
                     0.0);
}

TEST(UnitsTest, ConversionsRoundTripThroughTheSiUnit) {
    constexpr double centimetres = 17.25;
    const double metres = nts::units::metres_from_centimetres(centimetres);
    EXPECT_NEAR(metres * 100.0, centimetres, 1e-12);

    constexpr double square_centimetres = 36.5;
    const double square_metres =
        nts::units::square_metres_from_square_centimetres(square_centimetres);
    EXPECT_NEAR(square_metres * 1.0e4, square_centimetres, 1e-12);

    constexpr double cubic_centimetres = 1234.5;
    const double cubic_metres = nts::units::cubic_metres_from_cubic_centimetres(cubic_centimetres);
    EXPECT_NEAR(cubic_metres * 1.0e6, cubic_centimetres, 1e-9);

    constexpr double grams_per_cubic_centimetre = 7.8;
    const double kilograms_per_cubic_metre =
        nts::units::kilograms_per_cubic_metre_from_grams_per_cubic_centimetre(
            grams_per_cubic_centimetre);
    EXPECT_NEAR(kilograms_per_cubic_metre / 1.0e3, grams_per_cubic_centimetre, 1e-12);
}

} // namespace
