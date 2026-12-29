// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The unit conversions between the problem input's units and SI (docs/contracts/problem_input.md).
// These functions are the only place a cm, cm^2 or cm^3 to SI factor may appear.

namespace nts::units {

// Length: 1 cm = 1e-2 m.
[[nodiscard]] constexpr double metres_from_centimetres(double centimetres) {
    return centimetres / 100.0;
}

// Area: 1 cm^2 = 1e-4 m^2.
[[nodiscard]] constexpr double square_metres_from_square_centimetres(double square_centimetres) {
    return square_centimetres / 1.0e4;
}

// Volume: 1 cm^3 = 1e-6 m^3.
[[nodiscard]] constexpr double cubic_metres_from_cubic_centimetres(double cubic_centimetres) {
    return cubic_centimetres / 1.0e6;
}

// Density: 1 g cm^-3 = 1000 kg m^-3.
[[nodiscard]] constexpr double
kilograms_per_cubic_metre_from_grams_per_cubic_centimetre(double grams_per_cubic_centimetre) {
    return grams_per_cubic_centimetre * 1.0e3;
}

} // namespace nts::units
