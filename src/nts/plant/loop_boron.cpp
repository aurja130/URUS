// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/loop_boron.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/loop_step.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/network_equations.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/boron_transport.hpp"

#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {
namespace {

// One linear equation per cell. A cell's water at the start of the step mixes with what flows in,
// and that leaves: (17.3) with the mass balance (17.1) taken out, so that uniform boron stays.
class BoronEquations {
public:
    BoronEquations(const LoopMesh& mesh, const LoopStep& step, std::span<const double> start_ppm)
        : mesh_(mesh), step_(step), start_ppm_(start_ppm), weight_(mesh.cells.size(), 0.0),
          right_(Eigen::VectorXd::Zero(static_cast<Eigen::Index>(mesh.cells.size()))) {}

    // `flow` of water with `ppm` comes into the cell.
    void take(std::size_t cell, double flow_kg_per_s, double ppm) {
        weight_[cell] += flow_kg_per_s;
        right_[static_cast<Eigen::Index>(cell)] += flow_kg_per_s * ppm;
    }
    // The same of the water of the cell `from`.
    void take_from(std::size_t cell, double flow_kg_per_s, std::size_t from) {
        weight_[cell] += flow_kg_per_s;
        entry(cell, from, -flow_kg_per_s);
    }
    void take_mixed(std::size_t cell, double flow_kg_per_s, const MixedWater& water) {
        take(cell, flow_kg_per_s, water.enthalpy_j_per_kg);
        for (const auto& [from, part] : water.by) {
            if (part != 0.0) {
                entry(cell, from, -flow_kg_per_s * part);
            }
        }
    }

    // More water in the cell with what it has, below 0 less.
    void dilute(std::size_t cell, double flow_kg_per_s) { weight_[cell] += flow_kg_per_s; }

    // What the junctions of the first circuit bring to every cell but the core, and to the boundary
    // only as a vessel. The water of the others carries no boron (PLANT_MODEL.md).
    void add_flows(const PlaneWater& planes, bool vessel) {
        for (std::size_t j = 0; j < mesh_.junctions.size(); ++j) {
            const LoopJunction& junction = mesh_.junctions[j];
            const double flow = step_.end.x.flow_kg_per_s[j];
            const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
            const std::size_t taker = flow >= 0.0 ? junction.to : junction.from;
            if (mesh_.cells[taker].circuit != 0 || taker == mesh_.core ||
                (taker == mesh_.boundary && !vessel) || flow == 0.0) {
                continue;
            }
            const std::optional<MixedWater> none;
            const std::optional<MixedWater>& mixed =
                mesh_.cells[donor].mixing_plane ? planes.leaves[j] : none;
            if (mixed) {
                take_mixed(taker, std::abs(flow), *mixed);
            } else {
                take_from(taker, std::abs(flow), donor);
            }
        }
    }

    [[nodiscard]] std::expected<std::vector<double>, std::string> solve() {
        const std::size_t size = weight_.size();
        for (std::size_t cell = 0; cell < size; ++cell) {
            if (weight_[cell] == 0.0) { // nothing comes, and it holds no water
                take(cell, 1.0, start_ppm_[cell]);
            }
            entry(cell, cell, weight_[cell]);
        }
        const auto count = static_cast<Eigen::Index>(size);
        Eigen::SparseMatrix<double> matrix(count, count);
        matrix.setFromTriplets(entries_.begin(), entries_.end());
        Eigen::SparseLU<Eigen::SparseMatrix<double>> factors;
        factors.compute(matrix);
        if (factors.info() != Eigen::Success) {
            return std::unexpected(std::string("the boron of the loop has no solution"));
        }
        const Eigen::VectorXd ppm = factors.solve(right_);
        return std::vector<double>(ppm.begin(), ppm.end());
    }

private:
    void entry(std::size_t row, std::size_t column, double value) {
        entries_.emplace_back(static_cast<int>(row), static_cast<int>(column), value);
    }

    const LoopMesh& mesh_;
    const LoopStep& step_;
    std::span<const double> start_ppm_;
    std::vector<double> weight_; // what comes into each cell, its own water included
    std::vector<Eigen::Triplet<double>> entries_;
    Eigen::VectorXd right_;
};

double sum_of(std::span<const double> values) {
    double sum = 0.0;
    for (const double value : values) {
        sum += value;
    }
    return sum;
}

// The row of the core's outlet: its streams, mixed.
MixedWater leaving_core(const PlaneWater& planes, const CoreBoron& core,
                        std::span<const double> flow_kg_per_s, std::size_t before_core) {
    const std::size_t sources = planes.part.empty() ? 1 : planes.entering.size();
    std::vector<double> by(sources, 0.0);
    MixedWater water;
    const double whole = sum_of(flow_kg_per_s);
    for (std::size_t c = 0; c < flow_kg_per_s.size(); ++c) {
        const double part = flow_kg_per_s[c] / whole;
        water.enthalpy_j_per_kg += part * core.held_ppm[c];
        for (std::size_t i = 0; i < sources; ++i) {
            by[i] += part * core.passes[c] *
                     (planes.part.empty() ? 1.0 : planes.part[(c * sources) + i]);
        }
    }
    for (std::size_t i = 0; i < sources; ++i) {
        water.by.emplace_back(planes.part.empty() ? before_core : planes.entering[i], by[i]);
    }
    return water;
}

} // namespace

std::expected<LoopBoron, std::string>
advance_boron(const LoopNetwork& network, const LoopMesh& mesh, const LoopTimeState& start,
              const LoopStep& step, double step_s, std::span<const double> start_ppm,
              double charged_ppm, const CoreBoron& core, std::span<const PlaneVector> core_streams,
              const VesselWater& vessel) {
    const std::vector<double>& leaves = step.core.streams.outlet_flow_kg_per_s;
    NTS_ASSERT(start_ppm.size() == mesh.cells.size(), "every cell of the loop has its boron");
    NTS_ASSERT(core.held_ppm.size() == leaves.size() && core.passes.size() == leaves.size(),
               "every stream of the core has its boron");
    LoopConditions conditions;
    conditions.core_streams = core_streams;
    const CoreFunction none;
    const std::expected<PlaneWater, std::string> planes =
        NetworkEquations(network, mesh, conditions, none)
            .carried(step.end.x, step.core, core.held_ppm, core.passes);
    if (!planes) {
        return std::unexpected(planes.error());
    }

    BoronEquations equations(mesh, step, start_ppm);
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        const double held_kg = mesh.cells[cell].volume_m3 * start.density_kg_per_m3[cell];
        if (held_kg > 0.0 && cell != mesh.boundary && mesh.cells[cell].circuit == 0) {
            equations.take(cell, held_kg / step_s, start_ppm[cell]);
        }
    }
    const std::size_t before_core = mesh.junctions[mesh.core_inlet].from;
    equations.take_mixed(mesh.core, 1.0, leaving_core(*planes, core, leaves, before_core));
    for (const ChargedWater::Entry& entry : step.charged.enters) {
        equations.take(entry.cell, entry.flow_kg_per_s, charged_ppm);
    }
    if (vessel.end_kg > 0.0) {
        // What boils or condenses in the vessel carries none. Its water at the end, and what it
        // gave to the loop or through its valves, have its boron at the end; the rest of the weight
        // is what came in.
        for (std::size_t leg = 0; leg < mesh.spray_legs.size(); ++leg) {
            equations.take_from(mesh.boundary, step.spray_leg_flow_kg_per_s[leg],
                                mesh.spray_legs[leg].cell);
        }
        if (step.charged.sprayed_kg_per_s > 0.0) {
            equations.take(mesh.boundary, step.charged.sprayed_kg_per_s, charged_ppm);
        }
        const double came_kg_per_s = step.spray_flow_kg_per_s +
                                     std::max(0.0, step.surge_flow_kg_per_s) +
                                     step.charged.sprayed_kg_per_s;
        const double gave_kg_per_s =
            std::max(0.0, -step.surge_flow_kg_per_s) + (vessel.let_off_kg / step_s);
        equations.take(mesh.boundary, vessel.start_kg / step_s, start_ppm[mesh.boundary]);
        equations.dilute(mesh.boundary, (vessel.end_kg / step_s) + gave_kg_per_s -
                                            (vessel.start_kg / step_s) - came_kg_per_s);
    }
    equations.add_flows(*planes, vessel.end_kg > 0.0);

    std::expected<std::vector<double>, std::string> ppm = equations.solve();
    if (!ppm) {
        return std::unexpected(std::move(ppm.error()));
    }
    LoopBoron boron{.cell_ppm = std::move(*ppm), .stream_inlet_ppm = {}, .core_inlet_ppm = 0.0};
    const std::vector<double>& enters = step.core.streams.inlet_flow_kg_per_s;
    const std::size_t sources = planes->entering.size();
    for (std::size_t c = 0; c < enters.size(); ++c) {
        double own = boron.cell_ppm[before_core];
        if (!planes->part.empty()) {
            own = 0.0;
            for (std::size_t i = 0; i < sources; ++i) {
                own += planes->part[(c * sources) + i] * boron.cell_ppm[planes->entering[i]];
            }
        }
        boron.stream_inlet_ppm.push_back(own);
        boron.core_inlet_ppm += enters[c] * own;
    }
    boron.core_inlet_ppm /= sum_of(enters);
    return boron;
}

double loop_boron_kg(const LoopMesh& mesh, const LoopTimeState& state,
                     std::span<const double> cell_ppm) {
    double sum = 0.0;
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (mesh.cells[cell].circuit == 0) {
            sum += mesh.cells[cell].volume_m3 * state.density_kg_per_m3[cell] * cell_ppm[cell];
        }
    }
    return th::ppm_mass_fraction * sum;
}

double boron_received_kg(const LoopMesh& mesh, const LoopStep& step, double step_s,
                         const LoopBoron& boron, double charged_ppm, const VesselWater& vessel) {
    double rate = 0.0;
    for (const ChargedWater::Entry& entry : step.charged.enters) {
        rate += entry.flow_kg_per_s * charged_ppm;
    }
    rate += step.charged.sprayed_kg_per_s * charged_ppm;
    if (mesh.letdown) {
        rate -= step.charged.letdown_kg_per_s * boron.cell_ppm[*mesh.letdown];
    }
    if (vessel.end_kg > 0.0) {
        rate -= (vessel.let_off_kg / step_s) * boron.cell_ppm[mesh.boundary];
    } else {
        for (std::size_t j = 0; j < mesh.junctions.size(); ++j) {
            const LoopJunction& junction = mesh.junctions[j];
            if (junction.from != mesh.boundary && junction.to != mesh.boundary) {
                continue;
            }
            const double flow = step.end.x.flow_kg_per_s[j];
            const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
            rate += (junction.from == mesh.boundary ? flow : -flow) * boron.cell_ppm[donor];
        }
    }
    return th::ppm_mass_fraction * rate * step_s;
}

} // namespace nts::plant
