// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
#pragma once

#include "nts/kinetics/transient.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <utility>

// The valves, water sources, heaters and heat connections of a plant between its knobs and what a
// time level reports of them (TM §17.10).
namespace nts::couple {

// `parts` names components and their values, PlantKnobs::parts; the rest stays as at the steady
// state.
[[nodiscard]] plant::PartKnobs part_knobs(const plant::LoopNetwork& network,
                                          const plant::LoopMesh& mesh,
                                          std::span<const std::pair<std::size_t, double>> parts);

// Of a plant at `state`, with `link_to_w` of its heat links; unset for a plain primary loop, which
// has one circuit, a core, and no such part.
[[nodiscard]] std::optional<kinetics::PartsLevel> parts_level(const plant::LoopNetwork& network,
                                                              const plant::LoopMesh& mesh,
                                                              const plant::LoopTimeState& state,
                                                              std::span<const double> link_to_w,
                                                              const plant::PartKnobs& knobs);

} // namespace nts::couple
