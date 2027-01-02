// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/network_equations.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/mixing_plane.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/plant/steam_side.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

namespace nts::plant {
namespace {

constexpr std::size_t newton_limit = 50;
constexpr int halving_limit = 12;
constexpr std::size_t start_limit = 50;
constexpr double start_tolerance = 1.0e-3;

using Matrix = Eigen::SparseMatrix<double>;
using Triplets = std::vector<Eigen::Triplet<double>>;

Eigen::Index index(std::size_t i) {
    return static_cast<Eigen::Index>(i);
}

// The matrix of `entries` factorized; false when it is singular.
bool factorize(const Triplets& entries, Eigen::Index size, Eigen::SparseLU<Matrix>& factors) {
    Matrix matrix(size, size);
    matrix.setFromTriplets(entries.begin(), entries.end());
    factors.compute(matrix);
    return factors.info() == Eigen::Success;
}

constexpr const char* singular = "the equations of the loop are singular";

std::expected<Eigen::VectorXd, std::string> solve(const Triplets& entries,
                                                  const Eigen::VectorXd& right) {
    Eigen::SparseLU<Matrix> factors;
    if (!factorize(entries, right.size(), factors)) {
        return std::unexpected(std::string(singular));
    }
    return Eigen::VectorXd(factors.solve(right));
}

} // namespace

std::expected<LoopWater, std::string> loop_water(double pressure_pa, double enthalpy_j_per_kg) {
    const auto state = th::water_state_ph(pressure_pa, enthalpy_j_per_kg);
    if (!state && state.error().kind == th::WaterStateErrorKind::two_phase) {
        const auto saturated = th::saturation_at(pressure_pa);
        NTS_ASSERT(saturated.has_value(), "a two-phase state has a saturated one");
        const double h_f = saturated->liquid.enthalpy_j_per_kg;
        const double v_f = saturated->liquid.specific_volume_m3_per_kg;
        const double volume_by_enthalpy = (saturated->vapour.specific_volume_m3_per_kg - v_f) /
                                          (saturated->vapour.enthalpy_j_per_kg - h_f);
        const double density = 1.0 / (v_f + (volume_by_enthalpy * (enthalpy_j_per_kg - h_f)));
        return LoopWater{.temperature_k = saturated->temperature_k,
                         .density_kg_per_m3 = density,
                         .temperature_by_enthalpy = 0.0,
                         .density_by_enthalpy = -density * density * volume_by_enthalpy,
                         .quality = (enthalpy_j_per_kg - h_f) /
                                    (saturated->vapour.enthalpy_j_per_kg - h_f)};
    }
    if (!state) {
        return std::unexpected(state.error().message);
    }
    if (state->phase != th::WaterPhase::liquid) {
        return std::unexpected(
            std::format("steam without water at enthalpy {} J/kg", enthalpy_j_per_kg));
    }
    const auto& p = state->properties;
    // c_p - c_v = T (drho/dT)_p^2 / (rho^2 (drho/dp)_T); water expands on heating.
    const double by_temperature =
        -p.density_kg_per_m3 *
        std::sqrt((p.cp_j_per_kg_k - p.cv_j_per_kg_k) * p.drho_dp_kg_per_m3_pa / p.temperature_k);
    return LoopWater{.temperature_k = p.temperature_k,
                     .density_kg_per_m3 = p.density_kg_per_m3,
                     .temperature_by_enthalpy = 1.0 / p.cp_j_per_kg_k,
                     .density_by_enthalpy = by_temperature / p.cp_j_per_kg_k};
}

double rated_pump_power_w(const LoopNetwork& network, const LoopMesh& mesh, std::size_t circuit) {
    double power = 0.0;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const Component& component = network.components[c];
        const Pump* pump = std::get_if<Pump>(&component.data);
        if (pump != nullptr && mesh.cells[mesh.first_cell[c]].circuit == circuit) {
            power += static_cast<double>(component.count) * pump->rated_torque_n_m *
                     pump->rated_speed_rad_per_s;
        }
    }
    return power;
}

double rated_pressure_rise_pa(const LoopNetwork& network, const LoopMesh& mesh,
                              std::size_t circuit) {
    double rise = 0.0;
    for (std::size_t c = 0; c < network.components.size(); ++c) {
        const Pump* pump = std::get_if<Pump>(&network.components[c].data);
        if (pump != nullptr && mesh.cells[mesh.first_cell[c]].circuit == circuit) {
            rise = std::max(rise, pump->rated_density_kg_per_m3 * loop_gravity_m_per_s2 *
                                      pump->rated_head_m);
        }
    }
    return rise;
}

void set_parts(const LoopMesh& mesh, const PartKnobs& knobs, LoopConditions& conditions) {
    conditions.valve_opening = knobs.valve_opening;
    if (knobs.valve_opening.empty()) {
        for (const LoopValve& valve : mesh.valves) {
            conditions.valve_opening.push_back(valve.opening);
        }
    }
    conditions.source_flow_kg_per_s.clear();
    for (std::size_t s = 0; s < mesh.sources.size(); ++s) {
        conditions.source_flow_kg_per_s.push_back(
            mesh.sources[s].flow_kg_per_s *
            (knobs.source_fraction.empty() ? 1.0 : knobs.source_fraction[s]));
    }
    conditions.cell_heat_w.clear();
    if (std::ranges::any_of(mesh.cells, [](const LoopCell& cell) { return cell.heat_w > 0.0; })) {
        for (const LoopCell& cell : mesh.cells) {
            conditions.cell_heat_w.push_back(
                cell.heat_w *
                (knobs.heat_fraction.empty() ? 1.0 : knobs.heat_fraction[cell.component]));
        }
    }
}

ChargedWater charged_water(const LoopNetwork& network, const LoopMesh& mesh,
                           const ChargingKnobs& knobs) {
    ChargedWater water;
    if (!network.charging) {
        return water;
    }
    const Charging& charging = *network.charging;
    NTS_ASSERT(mesh.charged.has_value(), "the mesh is that of the network");
    const double charged = knobs.flow_kg_per_s.value_or(charging.flow_kg_per_s);
    if (knobs.sprayed_part > 0.0) {
        NTS_ASSERT(charging.spray_enthalpy_j_per_kg.has_value(), "what is sprayed has an enthalpy");
        water.sprayed_kg_per_s = charged * knobs.sprayed_part;
        water.spray_enthalpy_j_per_kg = *charging.spray_enthalpy_j_per_kg;
    }
    water.enters.push_back({.cell = *mesh.charged,
                            .flow_kg_per_s = charged - water.sprayed_kg_per_s,
                            .enthalpy_j_per_kg = charging.enthalpy_j_per_kg});
    if (charging.seal_flow_kg_per_s > 0.0) {
        for (const LoopPump& pump : mesh.pumps) {
            if (pump.drives_core) {
                const auto count = static_cast<double>(network.components[pump.component].count);
                water.enters.push_back({.cell = mesh.first_cell[pump.component],
                                        .flow_kg_per_s = count * charging.seal_flow_kg_per_s,
                                        .enthalpy_j_per_kg = charging.seal_enthalpy_j_per_kg});
            }
        }
    }
    for (const ChargedWater::Entry& entry : water.enters) {
        water.entering_kg_per_s += entry.flow_kg_per_s;
    }
    water.letdown_kg_per_s = knobs.letdown_kg_per_s.value_or(water.entering_kg_per_s);
    return water;
}

// Collects the equations at one state, entry by entry.
class LoopAssembly {
public:
    // `out` holds the state, the core's answers and the water.
    LoopAssembly(const NetworkEquations& equations, const CoreDerivatives& derivatives,
                 const PlaneWater& planes, LoopIterate& out)
        : eq_(equations), mesh_(*equations.mesh_), given_(*equations.conditions_), x_(out.x),
          core_(derivatives), planes_(planes), out_(out) {
        out_.residual = Eigen::VectorXd::Zero(index(eq_.size()));
    }

    void run() {
        out_.circuit_heat_w.assign(mesh_.circuits.size(), 0.0);
        for (std::size_t j = 0; j < eq_.junctions(); ++j) {
            add_flow(j);
            add_momentum(j);
        }
        if (given_.spray.leg_kg_per_s > 0.0) {
            for (std::size_t leg = 0; leg < mesh_.spray_legs.size(); ++leg) {
                add_spray(leg);
            }
        }
        add_charged_water();
        for (std::size_t cell = 0; cell < eq_.cells(); ++cell) {
            if (mesh_.shells.empty()) {
                add_secondary_heat(cell);
            }
            add_storage(cell);
            add_metal(cell);
            add_heaters(cell);
            if (const std::optional<std::size_t> from = eq_.held_by(cell)) {
                hold_enthalpy(cell, *from);
            }
        }
        for (std::size_t link = 0; link < mesh_.heat_links.size(); ++link) {
            add_heat_link(link);
        }
        for (std::size_t shell = 0; shell < mesh_.shells.size(); ++shell) {
            add_shell_heat(shell);
        }
        close();
        scale();
    }

private:
    [[nodiscard]] static std::size_t mass_row(std::size_t cell) { return cell; }
    [[nodiscard]] std::size_t energy_row(std::size_t cell) const { return eq_.cells() + cell; }
    [[nodiscard]] std::size_t momentum_row(std::size_t j) const { return eq_.flow_of(j); }
    [[nodiscard]] static std::size_t enthalpy(std::size_t cell) { return cell; }
    [[nodiscard]] std::size_t pressure(std::size_t cell) const { return eq_.cells() + cell; }

    void add(std::size_t row, double value) { out_.residual[index(row)] += value; }
    void derive(std::size_t row, std::size_t column, double value) {
        out_.derivatives.emplace_back(static_cast<int>(row), static_cast<int>(column), value);
    }

    // Whether the balances (17.9) hold in a cell as they stand: not where the pressure or the
    // enthalpy is given.
    [[nodiscard]] bool is_given(std::size_t cell) const {
        return cell == mesh_.core || mesh_.is_boundary(cell) || mesh_.cells[cell].source;
    }
    [[nodiscard]] bool has_mass_row(std::size_t cell) const { return !is_given(cell); }
    [[nodiscard]] bool has_energy_row(std::size_t cell) const {
        return !is_given(cell) && !eq_.held_by(cell);
    }

    // What a mixing plane sends down junction j, whose water comes from cell `donor`; null when the
    // water is the cell's own.
    [[nodiscard]] const MixedWater* water_from_plane(std::size_t j, std::size_t donor) const {
        if (!mesh_.cells[donor].mixing_plane) {
            return nullptr;
        }
        const std::optional<MixedWater>& leaves = planes_.leaves[j];
        return leaves ? &*leaves : nullptr;
    }

    // Mass and energy that the junction carries, TM (17.9).
    void add_flow(std::size_t j) {
        const LoopJunction& junction = mesh_.junctions[j];
        const double flow = x_.flow_kg_per_s[j];
        const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
        for (const auto& [cell, sign] :
             {std::pair{junction.from, -1.0}, std::pair{junction.to, 1.0}}) {
            if (has_mass_row(cell)) {
                add(mass_row(cell), sign * flow);
                derive(mass_row(cell), eq_.flow_of(j), sign);
            }
            if (!has_energy_row(cell)) {
                continue;
            }
            // The balance of the plane itself gives the mean of what enters it.
            const MixedWater* mixed = cell != donor ? water_from_plane(j, donor) : nullptr;
            const double carried =
                mixed != nullptr ? mixed->enthalpy_j_per_kg : x_.enthalpy_j_per_kg[donor];
            add(energy_row(cell), sign * flow * carried);
            derive(energy_row(cell), eq_.flow_of(j), sign * carried);
            if (mixed != nullptr) {
                for (const auto& [column, slope] : mixed->by) {
                    derive(energy_row(cell), column, sign * flow * slope);
                }
            } else {
                derive(energy_row(cell), enthalpy(donor), sign * flow);
            }
        }
        if (given_.still_exchange_kg_per_s > 0.0) {
            add_exchange(j);
        }
    }

    // The water two cells trade besides what flows, TM §17.12. A mixing plane stores nothing: what
    // it trades counts for the part of the first loop beside it.
    void add_exchange(std::size_t j) {
        const LoopJunction& junction = mesh_.junctions[j];
        const auto counts_for = [this](std::size_t cell) {
            return mesh_.cells[cell].mixing_plane ? mesh_.first_cell[mesh_.cells[cell].component]
                                                  : cell;
        };
        const std::size_t from = counts_for(junction.from);
        const std::size_t to = counts_for(junction.to);
        const bool shut = junction.valve && given_.valve_opening[*junction.valve] <= 0.0;
        if (shut || junction.source || from == to || !has_energy_row(from) || !has_energy_row(to)) {
            return;
        }
        const double flow = x_.flow_kg_per_s[j];
        const double size = std::hypot(flow, given_.still_exchange_kg_per_s);
        const double traded = 0.5 * (size - std::abs(flow));
        const double by_flow = 0.5 * ((flow / size) - (flow >= 0.0 ? 1.0 : -1.0));
        const double difference =
            x_.enthalpy_j_per_kg[junction.from] - x_.enthalpy_j_per_kg[junction.to];
        for (const auto& [cell, sign] : {std::pair{from, -1.0}, std::pair{to, 1.0}}) {
            add(energy_row(cell), sign * traded * difference);
            derive(energy_row(cell), eq_.flow_of(j), sign * by_flow * difference);
            derive(energy_row(cell), enthalpy(junction.from), sign * traded);
            derive(energy_row(cell), enthalpy(junction.to), -sign * traded);
        }
    }

    // A junction whose flow is given: that of a water source, and none through a closed valve.
    void impose_flow(std::size_t j, double given_kg_per_s) {
        const CircuitConditions& circuit = eq_.circuit_through(j);
        const double unit = circuit.pressure_scale_pa / circuit.flow_scale_kg_per_s;
        add(momentum_row(j), unit * (given_kg_per_s - x_.flow_kg_per_s[j]));
        derive(momentum_row(j), eq_.flow_of(j), -unit);
    }

    // TM (17.5), with the loss of a valve, TM §17.10.
    void add_momentum(std::size_t j) {
        const LoopJunction& junction = mesh_.junctions[j];
        if (junction.source) {
            impose_flow(j, given_.source_flow_kg_per_s[*junction.source]);
            return;
        }
        double valve_loss = 0.0;
        if (junction.valve) {
            const bool found = given_.unknown == SteadyUnknown::valve_opening &&
                               mesh_.valves[*junction.valve].holds;
            const double opening =
                found ? x_.holding_opening : given_.valve_opening[*junction.valve];
            if (opening <= 0.0) {
                impose_flow(j, 0.0);
                return;
            }
            valve_loss = mesh_.valves[*junction.valve].loss / (opening * opening);
            if (found) {
                const double flow = x_.flow_kg_per_s[j];
                derive(momentum_row(j), eq_.secondary(),
                       2.0 * valve_loss * flow * std::abs(flow) /
                           (opening * out_.water[junction.from].density_kg_per_m3));
            }
        }
        const std::size_t row = momentum_row(j);
        const double flow = x_.flow_kg_per_s[j];
        add(row, x_.pressure_pa[junction.from] - x_.pressure_pa[junction.to]);
        derive(row, pressure(junction.from), 1.0);
        derive(row, pressure(junction.to), -1.0);
        for (const auto& [cell, loss, up] :
             {std::tuple{junction.from, junction.from_loss + valve_loss, 1.0},
              std::tuple{junction.to, junction.to_loss, -1.0}}) {
            const LoopWater& water = out_.water[cell];
            const double size = given_.still_exchange_kg_per_s > 0.0
                                    ? std::hypot(flow, given_.still_exchange_kg_per_s)
                                    : std::abs(flow);
            const double lost = loss * flow * size / water.density_kg_per_m3;
            const double height = up * eq_.height_to(junction, cell);
            add(row, -lost - (water.density_kg_per_m3 * loop_gravity_m_per_s2 * height));
            const double by_flow =
                given_.still_exchange_kg_per_s > 0.0 ? size + (flow * flow / size) : 2.0 * size;
            derive(row, eq_.flow_of(j), -loss * by_flow / water.density_kg_per_m3);
            derive(row, enthalpy(cell),
                   ((lost / water.density_kg_per_m3) - (loop_gravity_m_per_s2 * height)) *
                       water.density_by_enthalpy);
        }
        if (j == mesh_.core_outlet) {
            add(row, -out_.core.pressure_drop_pa);
            derive_by_inlet(row, -core_.by_flow.pressure_drop_pa,
                            -core_.by_enthalpy.pressure_drop_pa);
        }
        if (given_.start) {
            const double rate = junction.inertia_per_m / given_.start->step_s;
            add(row, -rate * (flow - (*given_.start->flow_kg_per_s)[j]));
            derive(row, eq_.flow_of(j), -rate);
        }
        if (junction.pump) {
            add_pump(j, *junction.pump);
        }
    }

    // TM (17.6), and the shaft power that heats the pump's water.
    void add_pump(std::size_t j, std::size_t index) {
        const std::size_t component = mesh_.pumps[index].component;
        const Pump& pump = std::get<Pump>(eq_.network_->components[component].data);
        const double speed = x_.relative_speed[index];
        const std::size_t cell = mesh_.junctions[j].from;
        const LoopWater& water = out_.water[cell];
        const double count = eq_.count_of(component);
        const double flow_unit = water.density_kg_per_m3 * count * pump.rated_flow_m3_per_s;
        const double relative_flow = x_.flow_kg_per_s[j] / flow_unit;
        // The relative flow falls as the density rises.
        const double flow_by_enthalpy =
            -relative_flow / water.density_kg_per_m3 * water.density_by_enthalpy;
        const std::size_t row = momentum_row(j);

        const CurveValue head = plant::evaluate(pump.head, relative_flow, speed);
        const double head_unit =
            water.density_kg_per_m3 * loop_gravity_m_per_s2 * pump.rated_head_m;
        add(row, head_unit * head.value);
        derive(row, eq_.flow_of(j), head_unit * head.by_flow / flow_unit);
        derive(row, eq_.speed(index), head_unit * head.by_speed);
        derive(
            row, enthalpy(cell),
            (loop_gravity_m_per_s2 * pump.rated_head_m * head.value * water.density_by_enthalpy) +
                (head_unit * head.by_flow * flow_by_enthalpy));

        const CurveValue torque = plant::evaluate(pump.torque, relative_flow, speed);
        const double power_unit = count * pump.rated_torque_n_m * pump.rated_speed_rad_per_s /
                                  pump.rated_density_kg_per_m3;
        const double power = power_unit * water.density_kg_per_m3 * torque.value * speed;
        const std::size_t heat = energy_row(cell);
        out_.pump_power_w += power;
        out_.circuit_heat_w[mesh_.cells[cell].circuit] += power;
        add(heat, power);
        derive(heat, eq_.flow_of(j),
               power_unit * water.density_kg_per_m3 * torque.by_flow * speed / flow_unit);
        derive(heat, eq_.speed(index),
               power_unit * water.density_kg_per_m3 * ((torque.by_speed * speed) + torque.value));
        derive(heat, enthalpy(cell),
               power_unit * speed *
                   ((torque.value * water.density_by_enthalpy) +
                    (water.density_kg_per_m3 * torque.by_flow * flow_by_enthalpy)));

        if (given_.pumps[index].drive == PumpDrive::coasting) {
            // TM (17.6a): the speed the hydraulic torque leaves, 0 where that is negative.
            NTS_ASSERT(given_.start.has_value(), "a rotor coasts over a time step");
            const std::size_t drive_row = eq_.speed(index);
            // Makes it a residual of mass.
            const double flow_scale = eq_.circuit_at(cell).flow_scale_kg_per_s;
            const double slowing = given_.start->step_s * pump.rated_torque_n_m /
                                   (pump.inertia_kg_m2 * pump.rated_speed_rad_per_s *
                                    pump.rated_density_kg_per_m3); // per density and torque
            const double left = given_.pumps[index].relative_speed -
                                (slowing * water.density_kg_per_m3 * torque.value);
            add(drive_row, flow_scale * (std::max(0.0, left) - speed));
            derive(drive_row, eq_.speed(index), -flow_scale);
            if (left > 0.0) {
                const double unit = -flow_scale * slowing;
                derive(drive_row, eq_.speed(index),
                       unit * water.density_kg_per_m3 * torque.by_speed);
                derive(drive_row, eq_.flow_of(j),
                       unit * water.density_kg_per_m3 * torque.by_flow / flow_unit);
                derive(drive_row, enthalpy(cell),
                       unit * ((torque.value * water.density_by_enthalpy) +
                               (water.density_kg_per_m3 * torque.by_flow * flow_by_enthalpy)));
            }
        }
    }

    // What the pressurizer's spray takes out of a leg.
    void add_spray(std::size_t leg) {
        const auto [cell, junction] = mesh_.spray_legs[leg];
        const double full = given_.spray.leg_kg_per_s;
        const double share = given_.spray.share(leg, x_.flow_kg_per_s[junction]);
        const double by_flow =
            share > 0.0 && share < 1.0 ? full / given_.spray.reference_flow_kg_per_s[leg] : 0.0;
        const double taken = full * share;
        const double carried = x_.enthalpy_j_per_kg[cell];
        out_.spray_kg_per_s += taken;
        out_.spray_leg_kg_per_s.push_back(taken);
        out_.spray_w += taken * carried;
        add(mass_row(cell), -taken);
        derive(mass_row(cell), eq_.flow_of(junction), -by_flow);
        add(energy_row(cell), -taken * carried);
        derive(energy_row(cell), eq_.flow_of(junction), -by_flow * carried);
        derive(energy_row(cell), enthalpy(cell), -taken);
    }

    // What comes in from outside and the letdown, TM §17.7.
    void add_charged_water() {
        for (const ChargedWater::Entry& entry : given_.charged.enters) {
            const double heat_w = entry.flow_kg_per_s * entry.enthalpy_j_per_kg;
            out_.charging_w += heat_w;
            add(mass_row(entry.cell), entry.flow_kg_per_s);
            add(energy_row(entry.cell), heat_w);
        }
        if (mesh_.letdown) {
            const std::size_t cell = *mesh_.letdown;
            const double flow = given_.charged.letdown_kg_per_s;
            out_.charging_w -= flow * x_.enthalpy_j_per_kg[cell];
            add(mass_row(cell), -flow);
            add(energy_row(cell), -flow * x_.enthalpy_j_per_kg[cell]);
            derive(energy_row(cell), enthalpy(cell), -flow);
        }
    }

    // TM (17.7).
    void add_secondary_heat(std::size_t cell) {
        const double conductance = mesh_.cells[cell].conductance_w_per_k;
        const double difference = out_.water[cell].temperature_k - x_.secondary_temperature_k;
        if (conductance == 0.0 || difference <= 0.0) {
            return;
        }
        out_.heat_load_w += conductance * difference;
        add(energy_row(cell), -conductance * difference);
        derive(energy_row(cell), enthalpy(cell),
               -conductance * out_.water[cell].temperature_by_enthalpy);
        derive(energy_row(cell), eq_.secondary(), conductance);
    }

    // The tubes of one steam generator against its secondary side, TM (17.15), in either direction.
    void add_shell_heat(std::size_t shell) {
        const LoopShell& own = mesh_.shells[shell];
        const double steam_k = x_.shell_temperature_k[shell];
        for (std::size_t cell = own.first_tube; cell < own.first_tube + own.tubes; ++cell) {
            const double conductance = mesh_.cells[cell].conductance_w_per_k;
            const LoopWater& water = out_.water[cell];
            const double heat = conductance * (water.temperature_k - steam_k);
            out_.heat_load_w += heat;
            add(energy_row(cell), -heat);
            derive(energy_row(cell), enthalpy(cell), -conductance * water.temperature_by_enthalpy);
            derive(energy_row(cell), eq_.shell(shell), conductance);
        }
    }

    // What the walls give the water of a cell over a time step, TM (17.2b).
    void add_metal(std::size_t cell) {
        if (given_.metal.empty() || given_.metal[cell].conductance_w_per_k == 0.0) {
            return;
        }
        const LoopWater& water = out_.water[cell];
        add(energy_row(cell), given_.metal[cell].heat_w(water.temperature_k));
        derive(energy_row(cell), enthalpy(cell),
               -given_.metal[cell].conductance_w_per_k * water.temperature_by_enthalpy);
    }

    void add_heaters(std::size_t cell) {
        if (!given_.cell_heat_w.empty()) {
            add(energy_row(cell), given_.cell_heat_w[cell]);
            out_.heater_w += given_.cell_heat_w[cell];
            out_.circuit_heat_w[mesh_.cells[cell].circuit] += given_.cell_heat_w[cell];
        }
    }

    // Heat into the water of `cell` = conductance (rest + by_other T_other - T_own).
    double add_side(std::size_t cell, std::size_t other, const th::SideExchange& side) {
        const LoopWater& own_water = out_.water[cell];
        const LoopWater& other_water = out_.water[other];
        const double heat = side.heat_w(own_water.temperature_k, other_water.temperature_k);
        out_.circuit_heat_w[mesh_.cells[cell].circuit] += heat;
        if (has_energy_row(cell)) {
            const std::size_t row = energy_row(cell);
            add(row, heat);
            derive(row, enthalpy(cell),
                   -side.conductance_w_per_k * own_water.temperature_by_enthalpy);
            derive(row, enthalpy(other),
                   side.conductance_w_per_k * side.by_other * other_water.temperature_by_enthalpy);
        }
        return heat;
    }

    // TM (17.12), (17.13). The conductivity of a wall at steady state changes so little with the
    // temperatures that its slope is left out of the matrix.
    void add_heat_link(std::size_t index) {
        const HeatLink& link = mesh_.heat_links[index];
        if (link.wall && given_.start) {
            const th::DividingExchange& wall = given_.dividing[index];
            out_.link_from_w.push_back(add_side(link.from, link.to, wall.near));
            out_.link_to_w.push_back(add_side(link.to, link.from, wall.far));
            return;
        }
        double conductance = link.conductance_w_per_k;
        double by_flow = 0.0;
        if (link.wall) {
            conductance = th::steady_dividing_wall(*link.wall, out_.water[link.from].temperature_k,
                                                   out_.water[link.to].temperature_k)
                              .conductance_w_per_k;
        } else if (link.reference_flow_kg_per_s > 0.0) {
            const double flow = x_.flow_kg_per_s[link.flow_junction] / link.reference_flow_kg_per_s;
            constexpr double rounding = 1.0e-6; // the square of 1e-3
            const double square = (flow * flow) + rounding;
            conductance *= std::pow(square / (1.0 + rounding), 0.5 * link.exponent);
            by_flow = conductance * link.exponent * flow / (square * link.reference_flow_kg_per_s);
        }
        const th::SideExchange side{
            .conductance_w_per_k = conductance, .rest_temperature_k = 0.0, .by_other = 1.0};
        const double heat = add_side(link.from, link.to, side);
        out_.link_from_w.push_back(heat);
        out_.link_to_w.push_back(add_side(link.to, link.from, side));
        if (by_flow != 0.0) {
            for (const auto& [cell, sign] : {std::pair{link.from, 1.0}, std::pair{link.to, -1.0}}) {
                if (has_energy_row(cell)) {
                    derive(energy_row(cell), eq_.flow_of(link.flow_junction),
                           sign * heat / conductance * by_flow);
                }
            }
        }
    }

    // Water at rest has the enthalpy of the cell it hangs on.
    void hold_enthalpy(std::size_t cell, std::size_t from) {
        // Makes it a residual of energy.
        const double flow = eq_.circuit_at(cell).flow_scale_kg_per_s;
        add(energy_row(cell), flow * (x_.enthalpy_j_per_kg[from] - x_.enthalpy_j_per_kg[cell]));
        derive(energy_row(cell), enthalpy(from), flow);
        derive(energy_row(cell), enthalpy(cell), -flow);
    }

    // What a cell stores over a time step, TM (17.10).
    void add_storage(std::size_t cell) {
        const double volume = mesh_.cells[cell].volume_m3;
        if (!given_.start || volume == 0.0) {
            return;
        }
        const LoopStepStart& start = *given_.start;
        const LoopWater& water = out_.water[cell];
        const double rate = volume / start.step_s;
        const double density = (*start.density_kg_per_m3)[cell];
        const double enthalpy_now = x_.enthalpy_j_per_kg[cell];
        add(mass_row(cell), -rate * (water.density_kg_per_m3 - density));
        derive(mass_row(cell), enthalpy(cell), -rate * water.density_by_enthalpy);
        add(energy_row(cell),
            -rate * ((water.density_kg_per_m3 * enthalpy_now) -
                     (density * (*start.enthalpy_j_per_kg)[cell]) -
                     (eq_.circuit_at(cell).pressure_pa - eq_.circuit_at(cell).start_pressure_pa)));
        derive(energy_row(cell), enthalpy(cell),
               -rate * (water.density_kg_per_m3 + (enthalpy_now * water.density_by_enthalpy)));
    }

    // Derivatives by what enters the core.
    void derive_by_inlet(std::size_t row, double by_flow, double by_enthalpy) {
        derive(row, eq_.flow_of(mesh_.core_inlet), by_flow);
        for (const auto& [column, slope] : planes_.into_core.by) {
            derive(row, column, by_enthalpy * slope);
        }
    }

    // The core's answers, the given cells, and the conditions that close the system.
    void close() {
        if (mesh_.has_core()) {
            close_core();
        }
        for (std::size_t circuit = 0; circuit < mesh_.circuits.size(); ++circuit) {
            close_boundary(mesh_.circuits[circuit].boundary, given_.circuits[circuit]);
        }
        for (const LoopSource& source : mesh_.sources) {
            close_source(source);
        }
        const std::size_t heat_row = eq_.secondary();
        if (!mesh_.shells.empty()) {
            close_shells();
        }
        if (given_.start && out_.steam) {
            close_steam_line(heat_row);
        } else if (given_.start) {
            close_heat_load(heat_row);
        } else if (mesh_.has_core() && given_.unknown != SteadyUnknown::inlet_enthalpy) {
            const double flow = eq_.core_circuit().flow_scale_kg_per_s;
            add(heat_row,
                flow * (given_.core_inlet_enthalpy_j_per_kg - planes_.into_core.enthalpy_j_per_kg));
            for (const auto& [column, slope] : planes_.into_core.by) {
                derive(heat_row, column, -flow * slope);
            }
        } else { // nothing takes the secondary temperature's place
            derive(heat_row, eq_.secondary(), 1.0);
        }

        close_drives();
    }

    void close_core() {
        const double flow = eq_.core_circuit().flow_scale_kg_per_s;
        const std::size_t core = mesh_.core;
        add(mass_row(core), out_.core.outlet_flow_kg_per_s - x_.flow_kg_per_s[mesh_.core_outlet]);
        derive(mass_row(core), eq_.flow_of(mesh_.core_outlet), -1.0);
        derive_by_inlet(mass_row(core), core_.by_flow.outlet_flow_kg_per_s,
                        core_.by_enthalpy.outlet_flow_kg_per_s);
        add(energy_row(core),
            flow * (out_.core.outlet_enthalpy_j_per_kg - x_.enthalpy_j_per_kg[core]));
        derive(energy_row(core), enthalpy(core), -flow);
        derive_by_inlet(energy_row(core), flow * core_.by_flow.outlet_enthalpy_j_per_kg,
                        flow * core_.by_enthalpy.outlet_enthalpy_j_per_kg);
    }

    void close_boundary(std::size_t boundary, const CircuitConditions& circuit) {
        const double flow = circuit.flow_scale_kg_per_s;
        add(mass_row(boundary),
            (circuit.pressure_pa - x_.pressure_pa[boundary]) * flow / circuit.pressure_scale_pa);
        derive(mass_row(boundary), pressure(boundary), -flow / circuit.pressure_scale_pa);
        // Water that comes in has the given state; water that flows out takes its own along, and
        // at rest the cell hangs on its neighbor.
        if (given_.start || !eq_.held_by(boundary)) {
            add(energy_row(boundary),
                flow * (circuit.insurge_enthalpy_j_per_kg - x_.enthalpy_j_per_kg[boundary]));
            derive(energy_row(boundary), enthalpy(boundary), -flow);
        }
    }

    // Its water is given, and it has the pressure of the cell it flows into.
    void close_source(const LoopSource& source) {
        const LoopJunction& junction = mesh_.junctions[source.junction];
        const std::size_t cell = junction.from;
        const CircuitConditions& circuit = eq_.circuit_at(cell);
        const double flow = circuit.flow_scale_kg_per_s;
        const double unit = flow / circuit.pressure_scale_pa;
        add(mass_row(cell), unit * (x_.pressure_pa[junction.to] - x_.pressure_pa[cell]));
        derive(mass_row(cell), pressure(junction.to), unit);
        derive(mass_row(cell), pressure(cell), -unit);
        add(energy_row(cell), flow * (source.enthalpy_j_per_kg - x_.enthalpy_j_per_kg[cell]));
        derive(energy_row(cell), enthalpy(cell), -flow);
    }

    // The speeds of the pumps that do not coast.
    void close_drives() {
        std::optional<std::size_t> leader; // the first pump driven for the core flow
        for (std::size_t pump = 0; pump < given_.pumps.size(); ++pump) {
            const PumpCondition& condition = given_.pumps[pump];
            const double flow = eq_.circuit_through(mesh_.pumps[pump].junction).flow_scale_kg_per_s;
            const std::size_t row = eq_.speed(pump);
            const double speed = x_.relative_speed[pump];
            if (condition.drive == PumpDrive::imposed) {
                add(row, flow * (condition.relative_speed - speed));
                derive(row, eq_.speed(pump), -flow);
            } else if (condition.drive == PumpDrive::core_flow && leader) {
                add(row, flow * (x_.relative_speed[*leader] - speed));
                derive(row, eq_.speed(*leader), flow);
                derive(row, eq_.speed(pump), -flow);
            } else if (condition.drive == PumpDrive::core_flow) {
                leader = pump;
                add(row, flow - x_.flow_kg_per_s[mesh_.core_inlet]);
                derive(row, eq_.flow_of(mesh_.core_inlet), -1.0);
            }
        }
    }

    // The tubes remove the imposed heat load; without one the secondary temperature stands above
    // all water (NetworkEquations::secondary_temperature).
    void close_heat_load(std::size_t row) {
        if (given_.heat_load_w == 0.0) {
            derive(row, eq_.secondary(), 1.0);
            return;
        }
        add(row, given_.heat_load_w - out_.heat_load_w);
        for (std::size_t cell = 0; cell < eq_.cells(); ++cell) {
            const double conductance = mesh_.cells[cell].conductance_w_per_k;
            if (conductance > 0.0 && out_.water[cell].temperature_k > x_.secondary_temperature_k) {
                derive(row, enthalpy(cell),
                       -conductance * out_.water[cell].temperature_by_enthalpy);
                derive(row, eq_.secondary(), conductance);
            }
        }
    }

    // By the tubes' heat to a shell, `per_w` for each watt.
    void derive_by_tubes(std::size_t row, std::size_t shell, double per_w) {
        const LoopShell& own = mesh_.shells[shell];
        for (std::size_t cell = own.first_tube; cell < own.first_tube + own.tubes; ++cell) {
            derive(row, enthalpy(cell),
                   per_w * mesh_.cells[cell].conductance_w_per_k *
                       out_.water[cell].temperature_by_enthalpy);
        }
    }

    // The slopes of F_i of TM §17.11 at the shell's temperature: by it, the tubes' heat included,
    // and by that heat alone.
    struct SupplySlopes {
        double by_temperature = 0.0;
        double by_heat = 0.0;
    };
    [[nodiscard]] SupplySlopes supply_slopes(std::size_t shell) const {
        NTS_ASSERT(given_.steam.has_value(), "the slopes are those of a time step");
        const SteamStep& steam = *given_.steam;
        const TubeHeat& tubes = out_.tube_heat[shell];
        const double here = x_.shell_temperature_k[shell];
        constexpr double temperature_step = 1.0e-3;
        constexpr double heat_step = 1.0e6;
        const double low = std::max(coldest_steam_k, here - temperature_step);
        const double high = std::min(hottest_steam_k, here + temperature_step);
        const double heat = tubes.at(here);
        return {.by_temperature = (steam.supply_kg_per_s(shell, high, tubes.at(high)) -
                                   steam.supply_kg_per_s(shell, low, tubes.at(low))) /
                                  (high - low),
                .by_heat = (steam.supply_kg_per_s(shell, here, heat + heat_step) -
                            steam.supply_kg_per_s(shell, here, heat)) /
                           heat_step};
    }

    // Steam as a residual of energy.
    static constexpr double heat_of_steam_j_per_kg = 2.0e6;

    // A shell has the temperature of the common line, or by itself the one at which nothing leaves
    // it for the line; at steady state that of no net heat.
    void close_shells() {
        for (std::size_t shell = 0; shell < mesh_.shells.size(); ++shell) {
            const std::size_t row = eq_.shell(shell);
            const TubeHeat& tubes = out_.tube_heat[shell];
            const double here = x_.shell_temperature_k[shell];
            const bool on_line = out_.steam ? out_.steam->on_line[shell]
                                            : tubes.at(x_.secondary_temperature_k) > 0.0;
            if (on_line) {
                const double conductance = tubes.conductance_w_per_k;
                add(row, conductance * (x_.secondary_temperature_k - here));
                derive(row, eq_.secondary(), conductance);
                derive(row, eq_.shell(shell), -conductance);
            } else if (out_.steam) {
                const SupplySlopes slopes = supply_slopes(shell);
                derive(row, eq_.shell(shell), heat_of_steam_j_per_kg * slopes.by_temperature);
                derive_by_tubes(row, shell, heat_of_steam_j_per_kg * slopes.by_heat);
            } else {
                add(row, tubes.at(here));
                derive(row, eq_.shell(shell), -tubes.conductance_w_per_k);
                derive_by_tubes(row, shell, 1.0);
            }
        }
    }

    // TM (17.17). The temperatures satisfy it already; its slopes say how they move.
    void close_steam_line(std::size_t row) {
        NTS_ASSERT(out_.steam.has_value() && given_.steam.has_value(),
                   "the line of a time step is solved");
        if (!std::ranges::contains(out_.steam->on_line, true)) {
            derive(row, eq_.secondary(), eq_.core_circuit().heat_scale_w); // nothing flows
            return;
        }
        for (std::size_t shell = 0; shell < mesh_.shells.size(); ++shell) {
            if (out_.steam->on_line[shell]) {
                const SupplySlopes slopes = supply_slopes(shell);
                derive(row, eq_.shell(shell), heat_of_steam_j_per_kg * slopes.by_temperature);
                derive_by_tubes(row, shell, heat_of_steam_j_per_kg * slopes.by_heat);
            }
        }
        constexpr double temperature_step = 1.0e-3;
        const double low = x_.secondary_temperature_k - temperature_step;
        const double high = x_.secondary_temperature_k + temperature_step;
        if (low > coldest_steam_k && high < hottest_steam_k) {
            derive(row, eq_.secondary(),
                   -heat_of_steam_j_per_kg *
                       (given_.steam->drawn_kg_per_s(high) - given_.steam->drawn_kg_per_s(low)) /
                       (high - low));
        }
    }

    void scale() {
        std::vector<double> factors(eq_.size());
        for (std::size_t row = 0; row < eq_.size(); ++row) {
            // By what the row balances: its unit, and the largest residual of its kind.
            double unit = 0.0;
            double* largest = &out_.largest.momentum;
            if (row < eq_.cells()) {
                unit = eq_.circuit_at(row).flow_scale_kg_per_s;
                largest = &out_.largest.mass;
            } else if (row < 2 * eq_.cells()) {
                unit = eq_.circuit_at(row - eq_.cells()).heat_scale_w;
                largest = &out_.largest.energy;
            } else if (row < eq_.secondary()) {
                unit = eq_.circuit_through(row - eq_.flow_of(0)).pressure_scale_pa;
            } else if (row < eq_.speed(0)) {
                unit = eq_.core_circuit().heat_scale_w;
                largest = &out_.largest.energy;
            } else {
                const LoopPump& pump = mesh_.pumps[row - eq_.speed(0)];
                unit = eq_.circuit_through(pump.junction).flow_scale_kg_per_s;
                largest = &out_.largest.mass;
            }
            factors[row] = 1.0 / unit;
            double& value = out_.residual[index(row)];
            value *= factors[row];
            *largest = std::max(*largest, std::abs(value));
        }
        for (Eigen::Triplet<double>& entry : out_.derivatives) {
            const double scaled = entry.value() * factors[static_cast<std::size_t>(entry.row())] *
                                  eq_.unit(static_cast<std::size_t>(entry.col()));
            entry = Eigen::Triplet<double>(entry.row(), entry.col(), scaled);
        }
    }

    const NetworkEquations& eq_;
    const LoopMesh& mesh_;
    const LoopConditions& given_;
    const LoopUnknowns& x_;
    const CoreDerivatives& core_;
    const PlaneWater& planes_;
    LoopIterate& out_;
};

double NetworkEquations::unit(std::size_t column) const {
    if (column < cells()) {
        const CircuitConditions& circuit = circuit_at(column);
        return circuit.heat_scale_w / circuit.flow_scale_kg_per_s;
    }
    if (column < 2 * cells()) {
        return circuit_at(column - cells()).pressure_scale_pa;
    }
    if (column < secondary()) {
        return circuit_through(column - flow_of(0)).flow_scale_kg_per_s;
    }
    return column < speed(0) ? 100.0 : 1.0; // K, and the relative speed
}

std::string NetworkEquations::name_of(std::size_t cell) const {
    const std::size_t component = mesh_->cells[cell].component;
    if (mesh_->cells[cell].mixing_plane) {
        return std::format("{}, mixing plane", network_->components[component].name);
    }
    return std::format("{}, cell {}", network_->components[component].name,
                       cell - mesh_->first_cell[component]);
}

double NetworkEquations::secondary_temperature(const std::vector<LoopWater>& water) const {
    if (conditions_->heat_load_w == 0.0) {
        return no_heat_secondary_k;
    }
    std::vector<double> temperature;
    std::vector<double> conductance;
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        if (mesh_->cells[cell].conductance_w_per_k > 0.0) {
            temperature.push_back(water[cell].temperature_k);
            conductance.push_back(mesh_->cells[cell].conductance_w_per_k);
        }
    }
    return secondary_temperature_k(temperature, conductance, conditions_->heat_load_w);
}

std::expected<void, std::string> NetworkEquations::set_shells(LoopIterate& at) const {
    at.x.shell_temperature_k.clear();
    for (const LoopShell& shell : mesh_->shells) {
        TubeHeat tubes;
        for (std::size_t cell = shell.first_tube; cell < shell.first_tube + shell.tubes; ++cell) {
            const double conductance = mesh_->cells[cell].conductance_w_per_k;
            tubes.conductance_w_per_k += conductance;
            tubes.warm_w += conductance * at.water[cell].temperature_k;
        }
        at.tube_heat.push_back(tubes);
    }
    if (!conditions_->start) {
        for (const TubeHeat& tubes : at.tube_heat) {
            at.x.shell_temperature_k.push_back(
                std::min(at.x.secondary_temperature_k, tubes.warm_w / tubes.conductance_w_per_k));
        }
        return {};
    }
    NTS_ASSERT(conditions_->steam.has_value(), "a step of a plant with shells has its steam side");
    std::expected<SteamStep::Solution, std::string> steam = conditions_->steam->solve(at.tube_heat);
    if (!steam) {
        return std::unexpected(std::move(steam.error()));
    }
    at.x.secondary_temperature_k = steam->line_temperature_k;
    at.x.shell_temperature_k = steam->temperature_k;
    at.steam = std::move(*steam);
    return {};
}

std::expected<CoreAnswer, std::string> NetworkEquations::answer(const CoreInlet& inlet) const {
    ++core_solves_;
    std::expected<CoreAnswer, std::string> result = (*core_)(inlet);
    if (result && mesh_->has_planes()) {
        const std::size_t count = conditions_->core_streams.size();
        const CoreAnswer::Streams& streams = result->streams;
        NTS_ASSERT(count > 0 && streams.inlet_flow_kg_per_s.size() == count &&
                       streams.outlet_flow_kg_per_s.size() == count &&
                       streams.outlet_enthalpy_j_per_kg.size() == count,
                   "beside a mixing plane the core answers stream by stream");
    }
    return result;
}

double NetworkEquations::inflow(const MixingPlane& plane, const MixingPlane::Stream& stream,
                                const LoopUnknowns& x) const {
    const double flow = x.flow_kg_per_s[stream.junction];
    return mesh_->junctions[stream.junction].to == plane.cell ? flow : -flow;
}

namespace {

// The streams on one side of a mixing plane.
struct SideStreams {
    std::vector<double> flow_kg_per_s;
    std::vector<PlaneVector> place;
    std::vector<const MixingPlane::Stream*> stream; // of those that are not the core's

    void add(const MixingPlane::Stream& own, double flow) {
        flow_kg_per_s.push_back(flow);
        place.push_back(own.direction);
        stream.push_back(&own);
    }
    [[nodiscard]] PlaneStreams view() const {
        return {.flow_kg_per_s = flow_kg_per_s, .place = place};
    }
};

// The core's streams with `flow`, scaled to `total`.
SideStreams core_side(std::span<const PlaneVector> place, std::span<const double> flow,
                      double total) {
    NTS_ASSERT(!place.empty() && place.size() == flow.size(),
               "every stream of the core has a flow");
    const double scale = total / std::accumulate(flow.begin(), flow.end(), 0.0);
    SideStreams side;
    for (std::size_t c = 0; c < place.size(); ++c) {
        side.flow_kg_per_s.push_back(scale * flow[c]);
        side.place.push_back(place[c]);
    }
    return side;
}

// The parts `share` of the core's streams, the first of the many, that belong to the few, by the
// loops of the plane.
std::vector<double> by_loop(const std::vector<double>& share, const SideStreams& few,
                            std::size_t core_streams, const MixingPlane& plane) {
    const auto loops = static_cast<std::size_t>(std::ranges::count_if(
        plane.streams, [](const MixingPlane::Stream& stream) { return stream.loop.has_value(); }));
    std::vector<double> result(core_streams * loops, 0.0);
    const std::size_t count = few.stream.size();
    for (std::size_t i = 0; i < count; ++i) {
        if (const std::optional<std::size_t> loop = few.stream[i]->loop; loop) {
            for (std::size_t c = 0; c < core_streams; ++c) {
                result[(c * loops) + *loop] = share[(c * count) + i];
            }
        }
    }
    return result;
}

// Adds to the water of a stream that leaves the plane above the core what the core's streams bring,
// `part` of which each makes up, with its slopes by what enters the core below and by the flow
// through the core, unknown `core_flow`.
void add_core(MixedWater& mixed, std::span<const double> part, const PlaneWater& water,
              const CoreAnswer& core, const CoreDerivatives& derivatives, std::size_t core_flow) {
    const std::vector<double>& outlet = core.streams.outlet_enthalpy_j_per_kg;
    const std::vector<double>& by_inlet = derivatives.by_enthalpy.streams.outlet_enthalpy_j_per_kg;
    const std::vector<double>& by_flow = derivatives.by_flow.streams.outlet_enthalpy_j_per_kg;
    const std::size_t sources = water.entering.size();
    std::vector<double> by_source(sources, 0.0);
    double by_core_flow = 0.0;
    for (std::size_t c = 0; c < outlet.size(); ++c) {
        mixed.enthalpy_j_per_kg += part[c] * outlet[c];
        by_core_flow += by_flow.empty() ? 0.0 : part[c] * by_flow[c];
    }
    for (std::size_t c = 0; c < by_inlet.size(); ++c) {
        for (std::size_t i = 0; i < sources; ++i) {
            by_source[i] += part[c] * by_inlet[c] * water.part[(c * sources) + i];
        }
    }
    for (std::size_t i = 0; i < sources; ++i) {
        mixed.by.emplace_back(water.entering[i], by_source[i]);
    }
    mixed.by.emplace_back(core_flow, by_core_flow);
}

} // namespace

std::expected<void, std::string> NetworkEquations::mix_below(LoopIterate& at,
                                                             PlaneWater& water) const {
    const std::size_t before = mesh_->junctions[mesh_->core_inlet].from;
    if (!mesh_->lower_plane) {
        water.into_core = {.enthalpy_j_per_kg = at.x.enthalpy_j_per_kg[before],
                           .by = {{before, 1.0}}};
        if (mesh_->upper_plane) {
            water.entering = {before};
            water.part.assign(conditions_->core_streams.size(), 1.0);
        }
        return {};
    }
    const MixingPlane& plane = *mesh_->lower_plane;
    const double core_flow = at.x.flow_kg_per_s[mesh_->core_inlet];
    if (!(core_flow > 0.0)) {
        return std::unexpected(std::string("the flow into the core is not upward"));
    }
    SideStreams enter;
    SideStreams leave =
        core_side(conditions_->core_streams, at.x.core_stream_flow_kg_per_s, core_flow);
    for (const MixingPlane::Stream& stream : plane.streams) {
        const double flow = inflow(plane, stream, at.x);
        flow > 0.0 ? enter.add(stream, flow) : leave.add(stream, -flow);
    }
    if (enter.stream.empty()) {
        return std::unexpected(std::string("no loop brings water to the core"));
    }
    const std::expected<std::vector<double>, std::string> share =
        stream_shares(enter.view(), leave.view(), plane.mixing_width);
    if (!share) {
        return std::unexpected(std::format("{}: {}", name_of(plane.cell), share.error()));
    }
    const std::size_t count = enter.stream.size();
    for (const MixingPlane::Stream* stream : enter.stream) {
        const LoopJunction& junction = mesh_->junctions[stream->junction];
        water.entering.push_back(junction.to == plane.cell ? junction.from : junction.to);
    }
    const auto mixed = [&](std::size_t j) {
        MixedWater result;
        for (std::size_t i = 0; i < count; ++i) {
            const double part = (*share)[(j * count) + i];
            result.enthalpy_j_per_kg += part * at.x.enthalpy_j_per_kg[water.entering[i]];
            result.by.emplace_back(water.entering[i], part);
        }
        return result;
    };
    const std::size_t streams = conditions_->core_streams.size();
    water.part.assign(share->begin(),
                      share->begin() + static_cast<std::ptrdiff_t>(streams * count));
    for (const std::size_t column : water.entering) {
        water.into_core.by.emplace_back(column, 0.0);
    }
    for (std::size_t c = 0; c < streams; ++c) {
        const MixedWater own = mixed(c);
        const double weight = leave.flow_kg_per_s[c] / core_flow;
        at.core_stream_inlet_j_per_kg.push_back(own.enthalpy_j_per_kg);
        water.into_core.enthalpy_j_per_kg += weight * own.enthalpy_j_per_kg;
        for (std::size_t i = 0; i < count; ++i) {
            water.into_core.by[i].second += weight * own.by[i].second;
        }
    }
    for (std::size_t j = 0; j < leave.stream.size(); ++j) {
        water.leaves[leave.stream[j]->junction] = mixed(streams + j);
    }
    at.lower_share = by_loop(*share, enter, streams, plane);
    return {};
}

std::expected<void, std::string> NetworkEquations::mix_above(LoopIterate& at,
                                                             const CoreDerivatives& derivatives,
                                                             PlaneWater& water) const {
    if (!mesh_->upper_plane) {
        return {};
    }
    const MixingPlane& plane = *mesh_->upper_plane;
    const CoreAnswer::Streams& core = at.core.streams;
    const double core_flow = at.x.flow_kg_per_s[mesh_->core_outlet];
    if (!(core_flow > 0.0)) {
        return std::unexpected(std::string("the flow out of the core is not upward"));
    }
    SideStreams leave;
    SideStreams enter = core_side(conditions_->core_streams, core.outlet_flow_kg_per_s, core_flow);
    for (const MixingPlane::Stream& stream : plane.streams) {
        const double flow = inflow(plane, stream, at.x);
        flow < 0.0 ? leave.add(stream, -flow) : enter.add(stream, flow);
    }
    if (leave.stream.empty()) {
        return std::unexpected(std::string("no loop takes water from the core"));
    }
    const std::expected<std::vector<double>, std::string> share =
        stream_shares(leave.view(), enter.view(), plane.mixing_width);
    if (!share) {
        return std::unexpected(std::format("{}: {}", name_of(plane.cell), share.error()));
    }
    const std::size_t streams = conditions_->core_streams.size();
    const std::size_t count = leave.stream.size();
    for (std::size_t l = 0; l < count; ++l) {
        std::vector<double> part(enter.flow_kg_per_s.size());
        double whole = 0.0;
        for (std::size_t j = 0; j < part.size(); ++j) {
            part[j] = enter.flow_kg_per_s[j] * (*share)[(j * count) + l];
            whole += part[j];
        }
        for (double& own : part) {
            own /= whole;
        }
        MixedWater mixed;
        add_core(mixed, part, water, at.core, derivatives, flow_of(mesh_->core_inlet));
        for (std::size_t j = 0; j < enter.stream.size(); ++j) {
            const LoopJunction& junction = mesh_->junctions[enter.stream[j]->junction];
            const std::size_t donor = junction.to == plane.cell ? junction.from : junction.to;
            mixed.enthalpy_j_per_kg += part[streams + j] * at.x.enthalpy_j_per_kg[donor];
            mixed.by.emplace_back(donor, part[streams + j]);
        }
        water.leaves[leave.stream[l]->junction] = std::move(mixed);
    }
    at.upper_share = by_loop(*share, leave, streams, plane);
    return {};
}

double NetworkEquations::plane_energy_miss_w(const LoopIterate& at, const PlaneWater& water) const {
    const auto miss = [&](const MixingPlane& plane) {
        // Against the plane's mean, so that what is missing of the mass does not count here.
        const double mean = at.x.enthalpy_j_per_kg[plane.cell];
        double sum = 0.0;
        for (const MixingPlane::Stream& stream : plane.streams) {
            const LoopJunction& junction = mesh_->junctions[stream.junction];
            const double flow = inflow(plane, stream, at.x);
            const std::size_t across = junction.to == plane.cell ? junction.from : junction.to;
            const std::optional<MixedWater>& leaves = water.leaves[stream.junction];
            sum += flow *
                   ((leaves ? leaves->enthalpy_j_per_kg : at.x.enthalpy_j_per_kg[across]) - mean);
        }
        const CoreAnswer::Streams& core = at.core.streams;
        const bool below = plane.cell == mesh_->junctions[mesh_->core_inlet].from;
        for (std::size_t c = 0; c < core.inlet_flow_kg_per_s.size(); ++c) {
            sum += below ? -core.inlet_flow_kg_per_s[c] * (at.core_stream_inlet_j_per_kg[c] - mean)
                         : core.outlet_flow_kg_per_s[c] * (core.outlet_enthalpy_j_per_kg[c] - mean);
        }
        return std::abs(sum);
    };
    return std::max(mesh_->lower_plane ? miss(*mesh_->lower_plane) : 0.0,
                    mesh_->upper_plane ? miss(*mesh_->upper_plane) : 0.0);
}

std::expected<PlaneWater, std::string>
NetworkEquations::carried(const LoopUnknowns& x, const CoreAnswer& core,
                          std::span<const double> held, std::span<const double> passes) const {
    LoopIterate at;
    at.x = x;
    std::ranges::fill(at.x.enthalpy_j_per_kg, 0.0);
    at.x.core_stream_flow_kg_per_s = core.streams.inlet_flow_kg_per_s;
    at.core = core;
    at.core.streams.outlet_enthalpy_j_per_kg.assign(held.begin(), held.end());
    CoreDerivatives derivatives;
    derivatives.by_enthalpy.streams.outlet_enthalpy_j_per_kg.assign(passes.begin(), passes.end());
    PlaneWater planes;
    if (mesh_->has_planes()) {
        planes.leaves.resize(junctions());
    }
    if (std::expected<void, std::string> mixed = mix_below(at, planes); !mixed) {
        return std::unexpected(std::move(mixed.error()));
    }
    if (std::expected<void, std::string> mixed = mix_above(at, derivatives, planes); !mixed) {
        return std::unexpected(std::move(mixed.error()));
    }
    return planes;
}

std::expected<LoopIterate, std::string>
NetworkEquations::evaluate(LoopUnknowns x, const CoreDerivatives& derivatives) const {
    LoopIterate at;
    at.x = std::move(x);
    if (conditions_->start) {
        for (std::size_t circuit = 0; circuit < mesh_->circuits.size(); ++circuit) {
            at.x.enthalpy_j_per_kg[mesh_->circuits[circuit].boundary] =
                conditions_->circuits[circuit].insurge_enthalpy_j_per_kg;
        }
    }
    at.water.reserve(cells());
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        const std::expected<LoopWater, std::string> state =
            loop_water(circuit_at(cell).pressure_pa, at.x.enthalpy_j_per_kg[cell]);
        if (!state) {
            return std::unexpected(std::format("{}: {}", name_of(cell), state.error()));
        }
        at.water.push_back(*state);
    }
    if (!mesh_->shells.empty()) {
        if (std::expected<void, std::string> set = set_shells(at); !set) {
            return std::unexpected(std::move(set.error()));
        }
    } else if (conditions_->start) {
        at.x.secondary_temperature_k = secondary_temperature(at.water);
    }
    if (!mesh_->has_core()) {
        LoopAssembly(*this, derivatives, {}, at).run();
        return at;
    }
    PlaneWater planes;
    if (mesh_->has_planes()) {
        planes.leaves.resize(junctions());
    }
    if (std::expected<void, std::string> mixed = mix_below(at, planes); !mixed) {
        return std::unexpected(std::move(mixed.error()));
    }
    std::expected<CoreAnswer, std::string> core =
        answer({.system_pressure_pa = core_circuit().pressure_pa,
                .flow_kg_per_s = at.x.flow_kg_per_s[mesh_->core_inlet],
                .enthalpy_j_per_kg = planes.into_core.enthalpy_j_per_kg,
                .stream_enthalpy_j_per_kg = at.core_stream_inlet_j_per_kg});
    if (!core) {
        return std::unexpected(std::move(core.error()));
    }
    at.core = std::move(*core);
    at.core_inlet_enthalpy_j_per_kg = planes.into_core.enthalpy_j_per_kg;
    if (mesh_->lower_plane) {
        const std::vector<double>& flow = at.core.streams.inlet_flow_kg_per_s;
        at.core_inlet_enthalpy_j_per_kg =
            std::inner_product(flow.begin(), flow.end(), at.core_stream_inlet_j_per_kg.begin(),
                               0.0) /
            std::accumulate(flow.begin(), flow.end(), 0.0);
    }
    if (std::expected<void, std::string> mixed = mix_above(at, derivatives, planes); !mixed) {
        return std::unexpected(std::move(mixed.error()));
    }
    LoopAssembly(*this, derivatives, planes, at).run();
    if (mesh_->has_planes()) {
        at.largest.energy = std::max(at.largest.energy,
                                     plane_energy_miss_w(at, planes) / core_circuit().heat_scale_w);
        at.x.core_stream_flow_kg_per_s = at.core.streams.inlet_flow_kg_per_s;
    }
    return at;
}

std::expected<CoreDerivatives, std::string>
NetworkEquations::core_derivatives(const LoopIterate& at) const {
    if (!mesh_->has_core()) {
        return CoreDerivatives{};
    }
    const double flow = at.x.flow_kg_per_s[mesh_->core_inlet];
    const double enthalpy = at.core_inlet_enthalpy_j_per_kg;
    const double flow_step = 1.0e-5 * core_circuit().flow_scale_kg_per_s;
    constexpr double enthalpy_step = 1.0e3; // J/kg, some 0.2 K
    std::vector<double> streams = at.core_stream_inlet_j_per_kg;
    const std::expected<CoreAnswer, std::string> more =
        answer({.system_pressure_pa = core_circuit().pressure_pa,
                .flow_kg_per_s = flow + flow_step,
                .enthalpy_j_per_kg = enthalpy,
                .stream_enthalpy_j_per_kg = streams});
    for (double& own : streams) {
        own += enthalpy_step;
    }
    const std::expected<CoreAnswer, std::string> hotter =
        answer({.system_pressure_pa = core_circuit().pressure_pa,
                .flow_kg_per_s = flow,
                .enthalpy_j_per_kg = enthalpy + enthalpy_step,
                .stream_enthalpy_j_per_kg = streams});
    if (!more || !hotter) {
        return std::unexpected(more ? hotter.error() : more.error());
    }
    const auto slope = [&at](const CoreAnswer& there, double step) {
        CoreAnswer result{
            .outlet_flow_kg_per_s =
                (there.outlet_flow_kg_per_s - at.core.outlet_flow_kg_per_s) / step,
            .outlet_enthalpy_j_per_kg =
                (there.outlet_enthalpy_j_per_kg - at.core.outlet_enthalpy_j_per_kg) / step,
            .pressure_drop_pa = (there.pressure_drop_pa - at.core.pressure_drop_pa) / step};
        const std::vector<double>& here = at.core.streams.outlet_enthalpy_j_per_kg;
        for (std::size_t c = 0; c < here.size(); ++c) {
            result.streams.outlet_enthalpy_j_per_kg.push_back(
                (there.streams.outlet_enthalpy_j_per_kg[c] - here[c]) / step);
        }
        return result;
    };
    return CoreDerivatives{.by_flow = slope(*more, flow_step),
                           .by_enthalpy = slope(*hotter, enthalpy_step)};
}

bool NetworkEquations::flow_below_pumps_at_rest(const LoopIterate& at) const {
    for (std::size_t pump = 0; pump < conditions_->pumps.size(); ++pump) {
        if (conditions_->pumps[pump].drive == PumpDrive::core_flow &&
            at.x.relative_speed[pump] == 0.0) {
            return true;
        }
    }
    return false;
}

LoopUnknowns NetworkEquations::moved(const LoopUnknowns& x, const Eigen::VectorXd& step,
                                     double part) const {
    LoopUnknowns next = x;
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        next.enthalpy_j_per_kg[cell] += part * step[index(cell)];
        next.pressure_pa[cell] += part * step[index(cells() + cell)];
    }
    for (std::size_t j = 0; j < junctions(); ++j) {
        next.flow_kg_per_s[j] += part * step[index(flow_of(j))];
    }
    if (conditions_->unknown == SteadyUnknown::valve_opening) {
        constexpr double least = 0.1; // the loss goes with 1 / opening^2
        next.holding_opening = std::max(least * x.holding_opening,
                                        x.holding_opening + (part * step[index(secondary())]));
    } else {
        next.secondary_temperature_k += part * step[index(secondary())];
    }
    for (std::size_t pump = 0; pump < x.relative_speed.size(); ++pump) {
        // The rotor does not turn backwards.
        next.relative_speed[pump] =
            std::max(0.0, x.relative_speed[pump] + (part * step[index(speed(pump))]));
    }
    return next;
}

std::expected<void, std::string> NetworkEquations::newton_move(LoopIterate& now,
                                                               const CoreDerivatives& derivatives,
                                                               LoopTolerance tolerance) const {
    Eigen::SparseLU<Matrix> factors;
    if (!factorize(now.derivatives, now.residual.size(), factors)) {
        return std::unexpected(std::string(singular));
    }
    const Eigen::VectorXd correction = factors.solve(-now.residual);
    const double length = correction.lpNorm<Eigen::Infinity>();
    Eigen::VectorXd step = correction;
    for (std::size_t column = 0; column < size(); ++column) {
        step[index(column)] *= unit(column);
    }
    std::string refused = "no step brings the solution nearer";
    double part = 1.0;
    for (int halving = 0; halving <= halving_limit; ++halving, part *= 0.5) {
        std::expected<LoopIterate, std::string> there =
            evaluate(moved(now.x, step, part), derivatives);
        if (!there) {
            refused = std::move(there.error());
            continue;
        }
        const double wanted = 1.0 - (0.5 * part);
        const Eigen::VectorXd left = factors.solve(-there->residual);
        if (tolerance.met(there->largest) ||
            there->largest.largest() <= wanted * now.largest.largest() ||
            left.lpNorm<Eigen::Infinity>() <= wanted * length) {
            now = std::move(*there);
            return {};
        }
    }
    return std::unexpected(std::move(refused));
}

std::expected<LoopIterate, std::string>
NetworkEquations::settling_move(const LoopIterate& now, const CoreDerivatives& derivatives,
                                double step_s) const {
    Triplets entries = now.derivatives;
    const auto hold = [&](std::size_t row, double stored, double row_unit) {
        entries.emplace_back(static_cast<int>(row), static_cast<int>(row),
                             -stored / step_s * unit(row) / row_unit);
    };
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        const LoopCell& own = mesh_->cells[cell];
        if (own.volume_m3 > 0.0 && cell != mesh_->core && !mesh_->is_boundary(cell) &&
            !own.source && !held_by(cell)) {
            // The energy row of a cell and its enthalpy.
            entries.emplace_back(static_cast<int>(cells() + cell), static_cast<int>(cell),
                                 -now.water[cell].density_kg_per_m3 * own.volume_m3 / step_s *
                                     unit(cell) / circuit_at(cell).heat_scale_w);
        }
    }
    for (std::size_t j = 0; j < junctions(); ++j) {
        hold(flow_of(j), mesh_->junctions[j].inertia_per_m, circuit_through(j).pressure_scale_pa);
    }
    const std::expected<Eigen::VectorXd, std::string> correction = solve(entries, -now.residual);
    if (!correction) {
        return std::unexpected(correction.error());
    }
    Eigen::VectorXd step = *correction;
    for (std::size_t column = 0; column < size(); ++column) {
        step[index(column)] *= unit(column);
    }
    return evaluate(moved(now.x, step, 1.0), derivatives);
}

NetworkEquations::LinearJunction NetworkEquations::linear_junction(const LoopJunction& junction,
                                                                   double density, double flow,
                                                                   Drivers drivers) const {
    // Over the pressure scale, for the flow over the core flow; still times loss / density.
    const double pressure_scale = core_circuit().pressure_scale_pa;
    const double turbulent = flow * core_circuit().flow_scale_kg_per_s / pressure_scale;
    double loss = (junction.from_loss + junction.to_loss) * turbulent / density;
    if (junction.valve) {
        const double opening = conditions_->valve_opening[*junction.valve];
        loss += mesh_->valves[*junction.valve].loss * turbulent / (density * opening * opening);
    }
    if (!junction.pump) {
        return {.loss = loss};
    }
    const LoopPump& own = mesh_->pumps[*junction.pump];
    const Pump& pump = std::get<Pump>(network_->components[own.component].data);
    const PumpCondition& condition = conditions_->pumps[*junction.pump];
    const double head = density * loop_gravity_m_per_s2 * pump.rated_head_m;
    const bool turns = condition.relative_speed > 0.0;
    if (drivers == Drivers::all ||
        (drivers == Drivers::core_flow ? condition.drive == PumpDrive::core_flow : turns)) {
        return {.loss = loss, .rise_unit = head / pressure_scale};
    }
    const double flow_unit = density * count_of(own.component) * pump.rated_flow_m3_per_s;
    if (turns) { // beside those driven for the core flow
        const double rise =
            plant::evaluate(pump.head, flow / flow_unit, condition.relative_speed).value;
        return {.loss = loss, .rise = head * rise / pressure_scale};
    }
    const double locked = std::abs(plant::evaluate(pump.head, 1.0, 0.0).value);
    return {.loss = loss + (head * locked * turbulent / (flow_unit * flow_unit))};
}

NetworkEquations::Drivers NetworkEquations::drivers() const {
    Drivers result = Drivers::all;
    for (std::size_t pump = 0; pump < conditions_->pumps.size(); ++pump) {
        const PumpCondition& condition = conditions_->pumps[pump];
        if (condition.drive == PumpDrive::core_flow) {
            return Drivers::core_flow;
        }
        if (condition.relative_speed > 0.0 &&
            mesh_->circuit_of(mesh_->junctions[mesh_->pumps[pump].junction]) == 0) {
            result = Drivers::turning;
        }
    }
    return result;
}

void NetworkEquations::add_linear_balances(double density, double core_pressure_drop_pa,
                                           const LoopUnknowns& x,
                                           std::vector<Eigen::Triplet<double>>& entries,
                                           Eigen::VectorXd& right) const {
    const double pressure_scale = core_circuit().pressure_scale_pa;
    const std::size_t count = cells() + junctions() + 1;
    const Drivers driven_by = drivers();
    const auto put = [&entries](std::size_t row, std::size_t column, double value) {
        entries.emplace_back(static_cast<int>(row), static_cast<int>(column), value);
    };
    for (std::size_t j = 0; j < junctions(); ++j) {
        const LoopJunction& junction = mesh_->junctions[j];
        const std::size_t row = cells() + j;
        const bool closed = junction.valve && conditions_->valve_opening[*junction.valve] <= 0.0;
        if (mesh_->circuit_of(junction) != 0 || closed) {
            put(row, row, 1.0); // stays as it is, or carries nothing
            continue;
        }
        put(row, junction.from, 1.0);
        put(row, junction.to, -1.0);
        const LinearJunction linear =
            linear_junction(junction, density, std::abs(x.flow_kg_per_s[j]), driven_by);
        if (linear.rise_unit != 0.0) {
            put(row, count - 1, linear.rise_unit);
        }
        // A little resistance everywhere: junctions without loss would leave the split open.
        put(row, row, -(linear.loss + 1.0e-6));
        right[index(row)] =
            (density * loop_gravity_m_per_s2 *
             (height_to(junction, junction.from) - height_to(junction, junction.to)) /
             pressure_scale) -
            linear.rise;
        if (j == mesh_->core_outlet) {
            right[index(row)] += core_pressure_drop_pa / pressure_scale;
        }
        if (junction.from != mesh_->boundary) {
            put(junction.from, row, -1.0);
        }
        if (junction.to != mesh_->boundary) {
            put(junction.to, row, 1.0);
        }
    }
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        if (mesh_->cells[cell].circuit != 0) {
            put(cell, cell, 1.0);
        }
    }
    put(mesh_->boundary, mesh_->boundary, 1.0);
    right[index(mesh_->boundary)] = core_circuit().pressure_pa / pressure_scale;
    put(count - 1, cells() + mesh_->core_inlet, 1.0);
    right[index(count - 1)] = 1.0;
}

std::expected<double, std::string> NetworkEquations::linear_flows(double density,
                                                                  double core_pressure_drop_pa,
                                                                  LoopUnknowns& x) const {
    const double flow_scale = core_circuit().flow_scale_kg_per_s;
    const double pressure_scale = core_circuit().pressure_scale_pa;
    // Unknown: pressures over the pressure scale, flows over the core flow, and the pumps' rise.
    const std::size_t count = cells() + junctions() + 1;
    double rise = 0.0;
    for (std::size_t iteration = 0; iteration < start_limit; ++iteration) {
        Triplets entries;
        Eigen::VectorXd right = Eigen::VectorXd::Zero(index(count));
        add_linear_balances(density, core_pressure_drop_pa, x, entries, right);
        const std::expected<Eigen::VectorXd, std::string> next = solve(entries, right);
        if (!next) {
            return std::unexpected(next.error());
        }
        double change = 0.0;
        for (std::size_t j = 0; j < junctions(); ++j) {
            if (mesh_->circuit_of(mesh_->junctions[j]) != 0) {
                continue;
            }
            const double flow = flow_scale * (*next)[index(cells() + j)];
            change = std::max(change, std::abs(flow - x.flow_kg_per_s[j]) / flow_scale);
            x.flow_kg_per_s[j] = 0.5 * (x.flow_kg_per_s[j] + flow);
        }
        for (std::size_t cell = 0; cell < cells(); ++cell) {
            if (mesh_->cells[cell].circuit == 0) {
                x.pressure_pa[cell] = pressure_scale * (*next)[index(cell)];
            }
        }
        rise = (*next)[index(count - 1)];
        if (change <= start_tolerance) {
            break;
        }
    }
    return rise;
}

std::expected<std::size_t, std::string> solve_network(const NetworkEquations& equations,
                                                      LoopTolerance tolerance, double renew_above,
                                                      CoreDerivatives& derivatives,
                                                      LoopIterate& now) {
    std::size_t iterations = 0;
    bool fresh = true; // the derivatives are those of the state before the last step
    while (!tolerance.met(now.largest)) {
        const double before = now.largest.largest();
        const std::expected<void, std::string> moved =
            iterations < newton_limit ? equations.newton_move(now, derivatives, tolerance)
                                      : std::unexpected(std::string("the limit is reached"));
        const bool slow = !moved || now.largest.largest() > renew_above * before;
        if (slow && renew_above < 1.0 && !tolerance.met(now.largest) && iterations < newton_limit &&
            (moved || !fresh)) {
            const std::expected<CoreDerivatives, std::string> renewed =
                equations.core_derivatives(now);
            if (!renewed) {
                return std::unexpected(renewed.error());
            }
            derivatives = *renewed;
            std::expected<LoopIterate, std::string> again = equations.evaluate(now.x, derivatives);
            if (!again) {
                return std::unexpected(std::move(again.error()));
            }
            now = std::move(*again);
            fresh = true;
        } else if (!moved) {
            return std::unexpected(std::format(
                "no solution found after {} Newton steps, {}; residuals: mass {:.3e}, energy "
                "{:.3e}, momentum {:.3e}{}",
                iterations, moved.error(), now.largest.mass, now.largest.energy,
                now.largest.momentum,
                equations.flow_below_pumps_at_rest(now)
                    ? "; the pumps stand still, and more water passes them than the imposed flow"
                    : ""));
        } else {
            fresh = false;
        }
        ++iterations;
    }
    return iterations;
}

} // namespace nts::plant
