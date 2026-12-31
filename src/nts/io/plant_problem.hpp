// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#pragma once

#include "nts/io/problem.hpp"
#include "nts/plant/loop_network.hpp"

#include <array>
#include <cstddef>
#include <expected>
#include <filesystem>
#include <optional>
#include <vector>

namespace nts {

// A problem input with a plant and no reactor (problem input contract §9b).
struct PlantProblem {
    std::filesystem::path file;
    // Per InputDocument; those of the reactor and the operating state stay empty.
    std::array<std::filesystem::path, input_document_count> document_files;
    plant::LoopNetwork network;
    std::vector<std::size_t> pumps_at_rest; // components of the network
    KnobSchedules schedules;                // of pumps and parts alone
    std::optional<TransientOptions> transient;
};

// Whether the file is a problem input with a plant and no reactor. False also where it cannot be
// read: load_problem then says why.
[[nodiscard]] bool is_plant_problem(const std::filesystem::path& file);

// Reads the problem input and checks every rule of contract §9b; all failures are returned
// together.
[[nodiscard]] std::expected<PlantProblem, Diagnostics>
load_plant_problem(const std::filesystem::path& file);

} // namespace nts
