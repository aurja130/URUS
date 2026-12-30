// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/network_equations.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
#include "nts/plant/steady_loop.hpp"
#include "nts/th/water_properties.hpp"

#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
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
    if (!state) {
        return std::unexpected(state.error().message);
    }
    if (state->phase != th::WaterPhase::liquid) {
        return std::unexpected(std::format("steam at enthalpy {} J/kg", enthalpy_j_per_kg));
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

std::expected<double, std::string>
insurge_enthalpy_j_per_kg(const LoopNetwork& network, const LoopMesh& mesh, double pressure_pa) {
    const auto saturated = th::saturation_at(pressure_pa);
    if (!saturated) {
        return std::unexpected(saturated.error().message);
    }
    const Component& boundary = network.components[mesh.cells[mesh.boundary].component];
    return std::min(std::get<PressureBoundary>(boundary.data).insurge_enthalpy_j_per_kg,
                    saturated->liquid.enthalpy_j_per_kg);
}

double rated_pump_power_w(const LoopNetwork& network) {
    double power = 0.0;
    for (const Component& component : network.components) {
        if (const Pump* pump = std::get_if<Pump>(&component.data)) {
            power += static_cast<double>(component.count) * pump->rated_torque_n_m *
                     pump->rated_speed_rad_per_s;
        }
    }
    return power;
}

double rated_pressure_rise_pa(const LoopNetwork& network) {
    double rise = 0.0;
    for (const Component& component : network.components) {
        if (const Pump* pump = std::get_if<Pump>(&component.data)) {
            rise = std::max(rise, pump->rated_density_kg_per_m3 * loop_gravity_m_per_s2 *
                                      pump->rated_head_m);
        }
    }
    return rise;
}

// Collects the equations at one state, entry by entry.
class LoopAssembly {
public:
    // `out` holds the state, the core's answers and the water.
    LoopAssembly(const NetworkEquations& equations, const CoreDerivatives& derivatives,
                 LoopIterate& out)
        : eq_(equations), mesh_(*equations.mesh_), given_(*equations.conditions_), x_(out.x),
          core_(derivatives), out_(out) {
        out_.residual = Eigen::VectorXd::Zero(index(eq_.size()));
    }

    void run() {
        for (std::size_t j = 0; j < eq_.junctions(); ++j) {
            add_flow(j);
            add_momentum(j);
        }
        for (std::size_t cell = 0; cell < eq_.cells(); ++cell) {
            add_secondary_heat(cell);
            add_storage(cell);
            if (const std::optional<std::size_t> from = eq_.held_by(cell)) {
                hold_enthalpy(cell, *from);
            }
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
    [[nodiscard]] bool has_mass_row(std::size_t cell) const {
        return cell != mesh_.boundary && cell != mesh_.core;
    }
    [[nodiscard]] bool has_energy_row(std::size_t cell) const {
        return cell != mesh_.core && cell != mesh_.boundary && !eq_.held_by(cell);
    }

    // Mass and energy that the junction carries, TM (17.9).
    void add_flow(std::size_t j) {
        const LoopJunction& junction = mesh_.junctions[j];
        const double flow = x_.flow_kg_per_s[j];
        const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
        const double carried = x_.enthalpy_j_per_kg[donor];
        for (const auto& [cell, sign] :
             {std::pair{junction.from, -1.0}, std::pair{junction.to, 1.0}}) {
            if (has_mass_row(cell)) {
                add(mass_row(cell), sign * flow);
                derive(mass_row(cell), eq_.flow_of(j), sign);
            }
            if (has_energy_row(cell)) {
                add(energy_row(cell), sign * flow * carried);
                derive(energy_row(cell), eq_.flow_of(j), sign * carried);
                derive(energy_row(cell), enthalpy(donor), sign * flow);
            }
        }
    }

    // TM (17.5).
    void add_momentum(std::size_t j) {
        const LoopJunction& junction = mesh_.junctions[j];
        const std::size_t row = momentum_row(j);
        const double flow = x_.flow_kg_per_s[j];
        add(row, x_.pressure_pa[junction.from] - x_.pressure_pa[junction.to]);
        derive(row, pressure(junction.from), 1.0);
        derive(row, pressure(junction.to), -1.0);
        for (const auto& [cell, loss, up] : {std::tuple{junction.from, junction.from_loss, 1.0},
                                             std::tuple{junction.to, junction.to_loss, -1.0}}) {
            const LoopWater& water = out_.water[cell];
            const double lost = loss * flow * std::abs(flow) / water.density_kg_per_m3;
            const double height = up * eq_.height_to(junction, cell);
            add(row, -lost - (water.density_kg_per_m3 * loop_gravity_m_per_s2 * height));
            derive(row, eq_.flow_of(j), -2.0 * loss * std::abs(flow) / water.density_kg_per_m3);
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
            const double flow_scale = given_.core_flow_kg_per_s; // makes it a residual of mass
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

    // Water at rest has the enthalpy of the cell it hangs on.
    void hold_enthalpy(std::size_t cell, std::size_t from) {
        const double flow = given_.core_flow_kg_per_s; // makes it a residual of energy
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
        add(energy_row(cell), -rate * ((water.density_kg_per_m3 * enthalpy_now) -
                                       (density * (*start.enthalpy_j_per_kg)[cell]) -
                                       (given_.system_pressure_pa - start.system_pressure_pa)));
        derive(energy_row(cell), enthalpy(cell),
               -rate * (water.density_kg_per_m3 + (enthalpy_now * water.density_by_enthalpy)));
    }

    // Derivatives by what enters the core.
    void derive_by_inlet(std::size_t row, double by_flow, double by_enthalpy) {
        const LoopJunction& inlet = mesh_.junctions[mesh_.core_inlet];
        derive(row, eq_.flow_of(mesh_.core_inlet), by_flow);
        derive(row, enthalpy(inlet.from), by_enthalpy);
    }

    // The core's answers, the pressure boundary, and the two conditions that close the system.
    void close() {
        const double flow = given_.core_flow_kg_per_s;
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

        const std::size_t boundary = mesh_.boundary;
        add(mass_row(boundary),
            (given_.system_pressure_pa - x_.pressure_pa[boundary]) * flow / eq_.pressure_scale_);
        derive(mass_row(boundary), pressure(boundary), -flow / eq_.pressure_scale_);
        if (given_.start) { // water that comes in
            add(energy_row(boundary),
                flow * (given_.insurge_enthalpy_j_per_kg - x_.enthalpy_j_per_kg[boundary]));
            derive(energy_row(boundary), enthalpy(boundary), -flow);
        }

        const std::size_t heat_row = eq_.secondary();
        if (given_.start) {
            close_heat_load(heat_row);
        } else {
            const std::size_t before = mesh_.junctions[mesh_.core_inlet].from;
            add(heat_row,
                flow * (given_.core_inlet_enthalpy_j_per_kg - x_.enthalpy_j_per_kg[before]));
            derive(heat_row, enthalpy(before), -flow);
        }

        close_drives();
    }

    // The speeds of the pumps that do not coast.
    void close_drives() {
        const double flow = given_.core_flow_kg_per_s;
        std::optional<std::size_t> leader; // the first pump driven for the core flow
        for (std::size_t pump = 0; pump < given_.pumps.size(); ++pump) {
            const PumpCondition& condition = given_.pumps[pump];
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

    void scale() {
        std::vector<double> factors(eq_.size());
        for (std::size_t row = 0; row < eq_.size(); ++row) {
            // By what the row balances: its unit, and the largest residual of its kind.
            double unit = eq_.pressure_scale_;
            double* largest = &out_.largest.momentum;
            if (row < eq_.cells() || row > eq_.secondary()) {
                unit = given_.core_flow_kg_per_s;
                largest = &out_.largest.mass;
            } else if (row < 2 * eq_.cells() || row == eq_.secondary()) {
                unit = given_.heat_scale_w;
                largest = &out_.largest.energy;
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
    LoopIterate& out_;
};

NetworkEquations::NetworkEquations(const LoopNetwork& network, const LoopMesh& mesh,
                                   const LoopConditions& conditions, const CoreFunction& core)
    : network_(&network), mesh_(&mesh), conditions_(&conditions), core_(&core),
      pressure_scale_(rated_pressure_rise_pa(network)) {}

double NetworkEquations::unit(std::size_t column) const {
    if (column < cells()) {
        return conditions_->heat_scale_w / conditions_->core_flow_kg_per_s;
    }
    if (column < 2 * cells()) {
        return pressure_scale_;
    }
    if (column < secondary()) {
        return conditions_->core_flow_kg_per_s;
    }
    return column == secondary() ? 100.0 : 1.0; // K, and the relative speed
}

std::string NetworkEquations::name_of(std::size_t cell) const {
    const std::size_t component = mesh_->cells[cell].component;
    return std::format("{}, cell {}", network_->components[component].name,
                       cell - mesh_->first_cell[component]);
}

double NetworkEquations::secondary_temperature(const std::vector<LoopWater>& water) const {
    if (conditions_->heat_load_w == 0.0) {
        return th::envelope_max_temperature_k;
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

std::expected<CoreAnswer, std::string> NetworkEquations::answer(double flow,
                                                                double enthalpy) const {
    ++core_solves_;
    return (*core_)(flow, enthalpy);
}

std::expected<LoopIterate, std::string>
NetworkEquations::evaluate(LoopUnknowns x, const CoreDerivatives& derivatives) const {
    LoopIterate at;
    at.x = std::move(x);
    if (conditions_->start) {
        at.x.enthalpy_j_per_kg[mesh_->boundary] = conditions_->insurge_enthalpy_j_per_kg;
    }
    at.water.reserve(cells());
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        const std::expected<LoopWater, std::string> state =
            loop_water(conditions_->system_pressure_pa, at.x.enthalpy_j_per_kg[cell]);
        if (!state) {
            return std::unexpected(std::format("{}: {}", name_of(cell), state.error()));
        }
        at.water.push_back(*state);
    }
    if (conditions_->start) {
        at.x.secondary_temperature_k = secondary_temperature(at.water);
    }
    const LoopJunction& inlet = mesh_->junctions[mesh_->core_inlet];
    std::expected<CoreAnswer, std::string> core =
        answer(at.x.flow_kg_per_s[mesh_->core_inlet], at.x.enthalpy_j_per_kg[inlet.from]);
    if (!core) {
        return std::unexpected(std::move(core.error()));
    }
    at.core = *core;
    LoopAssembly(*this, derivatives, at).run();
    return at;
}

std::expected<CoreDerivatives, std::string>
NetworkEquations::core_derivatives(const LoopIterate& at) const {
    const double flow = at.x.flow_kg_per_s[mesh_->core_inlet];
    const double enthalpy = at.x.enthalpy_j_per_kg[mesh_->junctions[mesh_->core_inlet].from];
    const double flow_step = 1.0e-5 * conditions_->core_flow_kg_per_s;
    constexpr double enthalpy_step = 1.0e3; // J/kg, some 0.2 K
    const std::expected<CoreAnswer, std::string> more = answer(flow + flow_step, enthalpy);
    const std::expected<CoreAnswer, std::string> hotter = answer(flow, enthalpy + enthalpy_step);
    if (!more || !hotter) {
        return std::unexpected(more ? hotter.error() : more.error());
    }
    const auto slope = [&at](const CoreAnswer& there, double step) {
        return CoreAnswer{
            .outlet_flow_kg_per_s =
                (there.outlet_flow_kg_per_s - at.core.outlet_flow_kg_per_s) / step,
            .outlet_enthalpy_j_per_kg =
                (there.outlet_enthalpy_j_per_kg - at.core.outlet_enthalpy_j_per_kg) / step,
            .pressure_drop_pa = (there.pressure_drop_pa - at.core.pressure_drop_pa) / step};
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
    next.secondary_temperature_k += part * step[index(secondary())];
    for (std::size_t pump = 0; pump < x.relative_speed.size(); ++pump) {
        // The rotor does not turn backwards.
        next.relative_speed[pump] =
            std::max(0.0, x.relative_speed[pump] + (part * step[index(speed(pump))]));
    }
    return next;
}

std::expected<void, std::string> NetworkEquations::newton_move(LoopIterate& now,
                                                               const CoreDerivatives& derivatives,
                                                               double tolerance) const {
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
        if (there->largest.largest() <= tolerance ||
            there->largest.largest() <= wanted * now.largest.largest() ||
            left.lpNorm<Eigen::Infinity>() <= wanted * length) {
            now = std::move(*there);
            return {};
        }
    }
    return std::unexpected(std::move(refused));
}

std::pair<double, double> NetworkEquations::linear_junction(const LoopJunction& junction,
                                                            double density, double flow,
                                                            bool some_run) const {
    // Over the pressure scale, for the flow over the core flow; still times loss / density.
    const double turbulent = flow * conditions_->core_flow_kg_per_s / pressure_scale_;
    const double loss = (junction.from_loss + junction.to_loss) * turbulent / density;
    if (!junction.pump) {
        return {loss, 0.0};
    }
    const LoopPump& own = mesh_->pumps[*junction.pump];
    const Pump& pump = std::get<Pump>(network_->components[own.component].data);
    const double head = density * loop_gravity_m_per_s2 * pump.rated_head_m;
    if (!some_run || conditions_->pumps[*junction.pump].drive != PumpDrive::imposed) {
        return {loss, head / pressure_scale_};
    }
    const double flow_unit = density * count_of(own.component) * pump.rated_flow_m3_per_s;
    const double locked = std::abs(plant::evaluate(pump.head, 1.0, 0.0).value);
    return {loss + (head * locked * turbulent / (flow_unit * flow_unit)), 0.0};
}

std::expected<double, std::string> NetworkEquations::linear_flows(double density,
                                                                  double core_pressure_drop_pa,
                                                                  LoopUnknowns& x) const {
    const double flow_scale = conditions_->core_flow_kg_per_s;
    // Unknown: pressures over the pressure scale, flows over the core flow, and the pumps' rise.
    const std::size_t count = cells() + junctions() + 1;
    const bool some_run = std::ranges::any_of(conditions_->pumps, [](const PumpCondition& pump) {
        return pump.drive == PumpDrive::core_flow;
    });
    double rise = 0.0;
    for (std::size_t iteration = 0; iteration < start_limit; ++iteration) {
        Triplets entries;
        Eigen::VectorXd right = Eigen::VectorXd::Zero(index(count));
        const auto put = [&entries](std::size_t row, std::size_t column, double value) {
            entries.emplace_back(static_cast<int>(row), static_cast<int>(column), value);
        };
        for (std::size_t j = 0; j < junctions(); ++j) {
            const LoopJunction& junction = mesh_->junctions[j];
            const std::size_t row = cells() + j;
            put(row, junction.from, 1.0);
            put(row, junction.to, -1.0);
            const auto [loss, rise_unit] =
                linear_junction(junction, density, std::abs(x.flow_kg_per_s[j]), some_run);
            if (rise_unit != 0.0) {
                put(row, count - 1, rise_unit);
            }
            // A little resistance everywhere: junctions without loss would leave the split open.
            put(row, row, -(loss + 1.0e-6));
            right[index(row)] =
                density * loop_gravity_m_per_s2 *
                (height_to(junction, junction.from) - height_to(junction, junction.to)) /
                pressure_scale_;
            if (j == mesh_->core_outlet) {
                right[index(row)] += core_pressure_drop_pa / pressure_scale_;
            }
            if (junction.from != mesh_->boundary) {
                put(junction.from, row, -1.0);
            }
            if (junction.to != mesh_->boundary) {
                put(junction.to, row, 1.0);
            }
        }
        put(mesh_->boundary, mesh_->boundary, 1.0);
        right[index(mesh_->boundary)] = conditions_->system_pressure_pa / pressure_scale_;
        put(count - 1, cells() + mesh_->core_inlet, 1.0);
        right[index(count - 1)] = 1.0;
        const std::expected<Eigen::VectorXd, std::string> next = solve(entries, right);
        if (!next) {
            return std::unexpected(next.error());
        }
        double change = 0.0;
        for (std::size_t j = 0; j < junctions(); ++j) {
            const double flow = flow_scale * (*next)[index(cells() + j)];
            change = std::max(change, std::abs(flow - x.flow_kg_per_s[j]) / flow_scale);
            x.flow_kg_per_s[j] = 0.5 * (x.flow_kg_per_s[j] + flow);
        }
        for (std::size_t cell = 0; cell < cells(); ++cell) {
            x.pressure_pa[cell] = pressure_scale_ * (*next)[index(cell)];
        }
        rise = (*next)[index(count - 1)];
        if (change <= start_tolerance) {
            break;
        }
    }
    return rise;
}

std::expected<std::size_t, std::string> solve_network(const NetworkEquations& equations,
                                                      double tolerance, bool renew,
                                                      CoreDerivatives& derivatives,
                                                      LoopIterate& now) {
    std::size_t iterations = 0;
    bool fresh = true; // the derivatives are those of the state before the last step
    while (now.largest.largest() > tolerance) {
        const double before = now.largest.largest();
        const std::expected<void, std::string> moved =
            iterations < newton_limit ? equations.newton_move(now, derivatives, tolerance)
                                      : std::unexpected(std::string("the limit is reached"));
        const bool slow = !moved || now.largest.largest() > 0.1 * before;
        if (slow && renew && now.largest.largest() > tolerance && iterations < newton_limit &&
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
