// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "couple_fixture.hpp"

#include "nts/common/diagnostic.hpp"
#include "nts/io/problem.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <expected>
#include <filesystem>
#include <functional>
#include <print>
#include <string>
#include <utility>
#include <vector>

#include "../io/library_fixture.hpp"
#include "../io/problem_fixture.hpp"

namespace nts::test {

FixtureLibrary make_feedback_library() {
    FixtureLibrary library = make_valid_fixture_on_axes(
        {FixtureAxis{.name = "fuel_temperature", .units = "K", .points = {500.0, 1500.0}},
         FixtureAxis{.name = "moderator_density", .units = "kg m^-3", .points = {600.0, 800.0}},
         FixtureAxis{.name = "boron", .units = "ppm", .points = {0.0, 1000.0}}});
    FixtureSet& set = library.sets.front();
    const std::vector<double> temperatures{500.0, 1500.0};
    const std::vector<double> densities{600.0, 800.0};
    constexpr std::size_t fuel = 0;
    // State index (t · 2 + r) · 2 + b: the axes in the order given.
    for (std::size_t t = 0; t < temperatures.size(); ++t) {
        for (std::size_t r = 0; r < densities.size(); ++r) {
            for (std::size_t b = 0; b < 2; ++b) {
                const std::size_t state = (((t * 2) + r) * 2) + b;
                entry_value(set, "Sigma_a1", fuel, state) *=
                    1.0 + (0.05 * (temperatures[t] - 500.0) / 1000.0);
                entry_value(set, "Sigma_s12", fuel, state) *= densities[r] / 700.0;
            }
        }
    }
    return library;
}

std::filesystem::path write_coupled_problem(const std::filesystem::path& dir,
                                            const std::function<void(FixtureGroup&)>& edit) {
    write_fixture(make_feedback_library(), dir / "library.h5");
    FixtureGroup root = make_valid_problem("library.h5");

    FixtureGroup& reactor = root.groups["reactor"];
    FixtureGroup& geometry = reactor.groups["geometry"];
    geometry.datasets["width_z"] = float64_array({20.0, 30.0, 25.0, 15.0}, {couple_nz}, "cm");
    FixtureDataset composition;
    composition.type = FixtureType::int32;
    composition.shape = {couple_nz, couple_ny, couple_nx};
    for (std::size_t k = 0; k < couple_nz; ++k) {
        for (std::size_t j = 0; j < couple_ny; ++j) {
            for (std::size_t i = 0; i < couple_nx; ++i) {
                double value = 1.0; // reflector
                if (i == 0 && j == 0) {
                    value = -1.0; // excluded
                } else if (((i == 2 && j == 0) || (i == 1 && j == 1)) && k >= 1 && k <= 2) {
                    value = 0.0; // fuel in the heated layers of the channels
                }
                composition.numbers.push_back(value);
            }
        }
    }
    geometry.datasets["composition_map"] = composition;

    add_thermal_hydraulics(reactor);
    FixtureGroup& hydraulics = reactor.groups["thermal_hydraulics"];
    hydraulics.datasets["first_heated_layer"] = integer_scalar(1);
    hydraulics.datasets["last_heated_layer"] = integer_scalar(2);
    // Grids inside the heated extent [0.2, 0.75] m.
    for (const std::string& type : {std::string{"0"}, std::string{"1"}}) {
        hydraulics.groups["assembly_types"].groups[type].datasets["grid_elevation"] =
            float64_array({0.25, 0.4}, {2}, "m");
    }
    FixtureGroup& settings = root.groups["settings"];
    settings.attributes.try_emplace("document", std::string{"settings"});
    settings.attributes.try_emplace("format_version", std::int64_t{3});
    settings.datasets["feedback"] = integer_scalar(1);
    make_feedback_operating_state(root.groups["operating_state"]);
    root.groups["operating_state"].datasets["thermal_power"] =
        float64_scalar(couple_thermal_power_w, "W");
    if (edit) {
        edit(root);
    }
    const std::filesystem::path problem_path = dir / "problem.h5";
    write_problem(root, problem_path);
    return problem_path;
}

Problem make_coupled_problem(const std::filesystem::path& dir,
                             const std::function<void(FixtureGroup&)>& edit) {
    std::expected<Problem, Diagnostics> loaded = load_problem(write_coupled_problem(dir, edit));
    if (!loaded.has_value()) {
        for (const Diagnostic& diagnostic : loaded.error()) {
            std::println(stderr, "{}: {}: {}", diagnostic.location, diagnostic.entry,
                         diagnostic.message);
        }
        std::abort();
    }
    return std::move(*loaded);
}

std::size_t node_at(const Problem& problem, std::size_t i, std::size_t j, std::size_t k) {
    const std::size_t position = (((k * couple_ny) + j) * couple_nx) + i;
    const std::vector<std::size_t>& positions = problem.input.reactor.node_positions;
    for (std::size_t node = 0; node < positions.size(); ++node) {
        if (positions[node] == position) {
            return node;
        }
    }
    std::abort();
}

} // namespace nts::test
