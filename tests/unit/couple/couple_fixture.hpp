// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The coupled test core (feedback 1) for the field-exchange and coupled-solve tests.

#include "nts/io/problem.hpp"

#include <cstddef>
#include <filesystem>
#include <functional>

#include "../io/library_fixture.hpp"
#include "../io/problem_fixture.hpp"

namespace nts::test {

// 3 × 2 × 4 positions (widths x 10, 21.5, 10 cm; y 10, 21.5 cm; z 20, 30, 25, 15 cm); position
// (0, 0) excluded; channels at (2, 0) (type 0) and (1, 1) (type 1); heated layers 1 and 2 (z 0.2
// to 0.75 m) holding composition 0 ("fuel") in the channels; every other node composition 1
// ("reflector", no fission); grids at 0.25 and 0.4 m; so every node role occurs (20 nodes: 4
// heated, 2 + 2 channel edges, 6 + 3 + 3 radial). Settings document with feedback 1; operating
// state of make_feedback_operating_state (15.5 MPa, 565 K, 1200 kg/s, 500 ppm) at
// couple_thermal_power_w, which keeps the fuel inside the library's 500 to 1500 K (T_D about 1000
// K).
inline constexpr std::size_t couple_nx = 3;
inline constexpr std::size_t couple_ny = 2;
inline constexpr std::size_t couple_nz = 4;
inline constexpr double couple_thermal_power_w = 2.5e4;

// The library of the coupled core: make_valid_fixture_on_axes on fuel_temperature {500, 1500} K,
// moderator_density {600, 800} kg m^-3 and boron {0, 1000} ppm, where the fuel's Σ_a1 grows by
// 5 % from 500 to 1500 K (Doppler) and its Σ_s12 is proportional to ρ_m (moderation): both
// feedbacks lower k as the power rises.
[[nodiscard]] FixtureLibrary make_feedback_library();

// Writes the library and the problem input of the coupled core to `dir` (library.h5,
// problem.h5), `edit` applied to the problem tree first; returns the problem's path.
[[nodiscard]] std::filesystem::path
write_coupled_problem(const std::filesystem::path& dir,
                      const std::function<void(FixtureGroup&)>& edit = {});

// write_coupled_problem, then loads the problem; aborts with the diagnostics printed when the
// load fails.
[[nodiscard]] Problem make_coupled_problem(const std::filesystem::path& dir,
                                           const std::function<void(FixtureGroup&)>& edit = {});

// The node at position (i, j, k) of a loaded problem; aborts when the position holds none.
[[nodiscard]] std::size_t node_at(const Problem& problem, std::size_t i, std::size_t j,
                                  std::size_t k);

} // namespace nts::test
