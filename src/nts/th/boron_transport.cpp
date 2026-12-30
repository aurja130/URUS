// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/boron_transport.hpp"

#include "nts/common/invariant.hpp"
#include "nts/th/coolant_channel.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace nts::th {
namespace {

// Eq. (15.14) with the mass balance (15.10) taken out: the water of a cell at the start of the step
// mixes with what flows in, and that leaves. Uniform boron so stays uniform to the last bit but
// one.
double cell_ppm(const ChannelDescription& description, const ChannelTimeState& start,
                const ChannelTimeState& end, std::size_t cell, double start_ppm, double inlet_ppm,
                double step_s) {
    const double held_kg_per_s = description.geometry.flow_area_m2 *
                                 description.cell_heights_m[cell] *
                                 start.cell_density_kg_per_m3[cell] / step_s;
    const double inflow_kg_per_s = end.edge_mass_flow_kg_per_s[cell];
    return start_ppm +
           ((inflow_kg_per_s / (held_kg_per_s + inflow_kg_per_s)) * (inlet_ppm - start_ppm));
}

} // namespace

ChannelBoronAnswer boron_answer(const ChannelDescription& description,
                                const ChannelTimeState& start, const ChannelTimeState& end,
                                std::span<const double> start_ppm, double step_s) {
    NTS_ASSERT(start_ppm.size() == description.cell_heights_m.size(),
               "every cell of a channel has its boron");
    ChannelBoronAnswer answer{.held_ppm = 0.0, .passes = 1.0};
    for (std::size_t cell = 0; cell < start_ppm.size(); ++cell) {
        answer.held_ppm =
            cell_ppm(description, start, end, cell, start_ppm[cell], answer.held_ppm, step_s);
        answer.passes = cell_ppm(description, start, end, cell, 0.0, answer.passes, step_s);
    }
    return answer;
}

std::vector<double> advance_boron(const ChannelDescription& description,
                                  const ChannelTimeState& start, const ChannelTimeState& end,
                                  std::span<const double> start_ppm, double inlet_ppm,
                                  double step_s) {
    std::vector<double> ppm;
    ppm.reserve(start_ppm.size());
    double below_ppm = inlet_ppm;
    for (std::size_t cell = 0; cell < start_ppm.size(); ++cell) {
        below_ppm = cell_ppm(description, start, end, cell, start_ppm[cell], below_ppm, step_s);
        ppm.push_back(below_ppm);
    }
    return ppm;
}

double boron_mass_kg(const ChannelDescription& description, const ChannelTimeState& state,
                     std::span<const double> ppm) {
    double sum = 0.0;
    for (std::size_t cell = 0; cell < ppm.size(); ++cell) {
        sum += description.cell_heights_m[cell] * state.cell_density_kg_per_m3[cell] * ppm[cell];
    }
    return ppm_mass_fraction * description.geometry.flow_area_m2 * sum;
}

double water_mass_kg(const ChannelDescription& description, const ChannelTimeState& state) {
    double sum = 0.0;
    for (std::size_t cell = 0; cell < state.cell_density_kg_per_m3.size(); ++cell) {
        sum += description.cell_heights_m[cell] * state.cell_density_kg_per_m3[cell];
    }
    return description.geometry.flow_area_m2 * sum;
}

} // namespace nts::th
