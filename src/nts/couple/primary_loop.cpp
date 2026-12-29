// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/couple/primary_loop.hpp"

#include "nts/common/invariant.hpp"
#include "nts/couple/field_exchange.hpp"
#include "nts/io/problem.hpp"
#include "nts/plant/steady_loop.hpp"

#include <expected>
#include <format>
#include <string>

namespace nts::couple {

std::expected<plant::SteadyLoop, ThermalHydraulicFailure>
initialize_loop(const Problem& problem, const ThermalHydraulicState& thermal) {
    NTS_ASSERT(problem.input.loop_network.has_value(), "the problem has a loop network");
    const CoreBoundary boundary = imposed_core_boundary(problem);
    std::expected<plant::SteadyLoop, std::string> loop = plant::solve_steady_loop(
        *problem.input.loop_network,
        plant::SteadyCore{.system_pressure_pa = boundary.system_pressure_pa,
                          .inlet_enthalpy_j_per_kg = boundary.inlet_enthalpy_j_per_kg,
                          .flow_kg_per_s = boundary.core_flow_kg_per_s,
                          .heat_w = thermal.coolant_heat_w,
                          .pressure_drop_pa = thermal.flow.core_pressure_drop_pa});
    return loop.transform_error([](const std::string& message) {
        return ThermalHydraulicFailure{.message = std::format("primary loop: {}", message)};
    });
}

} // namespace nts::couple
