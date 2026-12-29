// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/steady_loop.hpp"

#include "nts/common/invariant.hpp"
#include "nts/plant/homologous_curve.hpp"
#include "nts/plant/loop_mesh.hpp"
#include "nts/plant/loop_network.hpp"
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

constexpr double gravity_m_per_s2 = 9.80665;
constexpr std::size_t newton_limit = 50;
constexpr int halving_limit = 12;
constexpr std::size_t start_limit = 50;
constexpr double start_tolerance = 1.0e-3;

using Matrix = Eigen::SparseMatrix<double>;
using Triplets = std::vector<Eigen::Triplet<double>>;

Eigen::Index index(std::size_t i) {
    return static_cast<Eigen::Index>(i);
}

// Liquid at the system pressure.
struct Water {
    double temperature_k = 0.0;
    double density = 0.0;
    double temperature_by_enthalpy = 0.0; // 1 / c_p
    double density_by_enthalpy = 0.0;
};

std::expected<Water, std::string> water_at(double pressure_pa, double enthalpy) {
    const auto state = th::water_state_ph(pressure_pa, enthalpy);
    if (!state) {
        return std::unexpected(state.error().message);
    }
    if (state->phase != th::WaterPhase::liquid) {
        return std::unexpected(std::format("steam at enthalpy {} J/kg", enthalpy));
    }
    const auto& p = state->properties;
    // c_p - c_v = T (drho/dT)_p^2 / (rho^2 (drho/dp)_T); water expands on heating.
    const double by_temperature =
        -p.density_kg_per_m3 *
        std::sqrt((p.cp_j_per_kg_k - p.cv_j_per_kg_k) * p.drho_dp_kg_per_m3_pa / p.temperature_k);
    return Water{.temperature_k = p.temperature_k,
                 .density = p.density_kg_per_m3,
                 .temperature_by_enthalpy = 1.0 / p.cp_j_per_kg_k,
                 .density_by_enthalpy = by_temperature / p.cp_j_per_kg_k};
}

// The unknowns of TM §17.8.
struct Unknowns {
    std::vector<double> enthalpy; // per cell
    std::vector<double> pressure; // per cell
    std::vector<double> flow;     // per junction
    double relative_speed = 0.0;
    double secondary_temperature = 0.0;
};

struct Residuals {
    double mass = 0.0;
    double energy = 0.0;
    double momentum = 0.0;
    [[nodiscard]] double largest() const { return std::max({mass, energy, momentum}); }
};

// The equations at one state: residuals, scaled, and their derivatives by the scaled unknowns.
struct Linearization {
    Eigen::VectorXd residual;
    Triplets derivatives;
    std::vector<Water> water;
    Residuals largest;
    double heat_load = 0.0;
    double pump_power = 0.0;
};

class SteadyEquations {
public:
    SteadyEquations(const LoopNetwork& network, const LoopMesh& mesh, const SteadyCore& core)
        : network_(network), mesh_(mesh), core_(core), heat_scale_(core.heat_w) {
        for (const Component& component : network.components) {
            if (const Pump* pump = std::get_if<Pump>(&component.data)) {
                pressure_scale_ =
                    std::max(pressure_scale_,
                             pump->rated_density_kg_per_m3 * gravity_m_per_s2 * pump->rated_head_m);
                heat_scale_ += static_cast<double>(component.count) * pump->rated_torque_n_m *
                               pump->rated_speed_rad_per_s;
            }
        }
    }

    [[nodiscard]] std::expected<Unknowns, std::string> start() const;
    [[nodiscard]] std::expected<Linearization, std::string> evaluate(const Unknowns& x) const;
    // The Newton step at `at`, or nothing when the matrix is singular.
    [[nodiscard]] std::expected<Eigen::VectorXd, std::string>
    newton_step(const Linearization& at) const;
    [[nodiscard]] Unknowns moved(const Unknowns& x, const Eigen::VectorXd& step, double part) const;

private:
    // Rows: mass per cell, energy per cell, momentum per junction, core inlet enthalpy, core flow.
    // Columns: enthalpy and pressure per cell, flow per junction, secondary temperature, speed.
    [[nodiscard]] std::size_t cells() const { return mesh_.cells.size(); }
    [[nodiscard]] std::size_t junctions() const { return mesh_.junctions.size(); }
    [[nodiscard]] std::size_t size() const { return (2 * cells()) + junctions() + 2; }
    [[nodiscard]] std::size_t flow_of(std::size_t junction) const {
        return (2 * cells()) + junction;
    }
    [[nodiscard]] std::size_t secondary() const { return size() - 2; }
    [[nodiscard]] std::size_t speed() const { return size() - 1; }

    // The unit of each unknown, so that all entries of the matrix are of like size.
    [[nodiscard]] double unit(std::size_t column) const {
        if (column < cells()) {
            return heat_scale_ / core_.flow_kg_per_s;
        }
        if (column < 2 * cells()) {
            return pressure_scale_;
        }
        if (column < secondary()) {
            return core_.flow_kg_per_s;
        }
        return column == secondary() ? 100.0 : 1.0; // K, and the relative speed
    }

    // The flows and pressures with every loss linear about the last iterate, from those in `x`, at
    // one density; returns the pressure rise of every pump over its rated one.
    [[nodiscard]] std::expected<double, std::string> linear_flows(double density,
                                                                  Unknowns& x) const;

    [[nodiscard]] double count_of(std::size_t component) const {
        return static_cast<double>(network_.components[component].count);
    }
    [[nodiscard]] std::string name_of(std::size_t cell) const {
        const std::size_t component = mesh_.cells[cell].component;
        return std::format("{}, cell {}", network_.components[component].name,
                           cell - mesh_.first_cell[component]);
    }

    // The weight of the water between the middle of a cell and a junction, up to it. In the core it
    // is part of its pressure drop.
    [[nodiscard]] double height_to(const LoopJunction& junction, std::size_t cell) const {
        return cell == mesh_.core ? 0.0 : junction.elevation_m - mesh_.cells[cell].elevation_m;
    }

    const LoopNetwork& network_;
    const LoopMesh& mesh_;
    const SteadyCore& core_;
    double pressure_scale_ = 0.0;
    double heat_scale_ = 0.0; // the core's heat and the rated power of the pumps

    friend class Assembly;
};

// Collects one linearization, entry by entry.
class Assembly {
public:
    Assembly(const SteadyEquations& equations, const Unknowns& x, std::vector<Water> water)
        : eq_(equations), x_(x) {
        out_.residual = Eigen::VectorXd::Zero(index(eq_.size()));
        out_.water = std::move(water);
    }

    Linearization run() {
        for (std::size_t j = 0; j < eq_.junctions(); ++j) {
            add_flow(j);
            add_momentum(j);
        }
        for (std::size_t cell = 0; cell < eq_.cells(); ++cell) {
            add_secondary_heat(cell);
            if (const std::optional<std::size_t> from = eq_.mesh_.cells[cell].hangs_on) {
                hold_enthalpy(cell, *from);
            }
        }
        close();
        scale();
        return std::move(out_);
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
    [[nodiscard]] bool has_mass_row(std::size_t cell) const { return cell != eq_.mesh_.boundary; }
    [[nodiscard]] bool has_energy_row(std::size_t cell) const {
        return cell != eq_.mesh_.core && !eq_.mesh_.cells[cell].hangs_on;
    }

    // Mass and energy that the junction carries, TM (17.9).
    void add_flow(std::size_t j) {
        const LoopJunction& junction = eq_.mesh_.junctions[j];
        const double flow = x_.flow[j];
        const std::size_t donor = flow >= 0.0 ? junction.from : junction.to;
        const double carried = x_.enthalpy[donor];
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

    // TM (17.5) at steady state.
    void add_momentum(std::size_t j) {
        const LoopJunction& junction = eq_.mesh_.junctions[j];
        const std::size_t row = momentum_row(j);
        const double flow = x_.flow[j];
        add(row, x_.pressure[junction.from] - x_.pressure[junction.to]);
        derive(row, pressure(junction.from), 1.0);
        derive(row, pressure(junction.to), -1.0);
        for (const auto& [cell, loss, up] : {std::tuple{junction.from, junction.from_loss, 1.0},
                                             std::tuple{junction.to, junction.to_loss, -1.0}}) {
            const Water& water = out_.water[cell];
            const double lost = loss * flow * std::abs(flow) / water.density;
            const double height = up * eq_.height_to(junction, cell);
            add(row, -lost - (water.density * gravity_m_per_s2 * height));
            derive(row, eq_.flow_of(j), -2.0 * loss * std::abs(flow) / water.density);
            derive(row, enthalpy(cell),
                   ((lost / water.density) - (gravity_m_per_s2 * height)) *
                       water.density_by_enthalpy);
        }
        if (j == eq_.mesh_.core_outlet) {
            add(row, -eq_.core_.pressure_drop_pa);
        }
        if (junction.pump) {
            add_pump(j, *junction.pump);
        }
    }

    // TM (17.6), and the shaft power that heats the pump's water.
    void add_pump(std::size_t j, std::size_t component) {
        const Pump& pump = std::get<Pump>(eq_.network_.components[component].data);
        const std::size_t cell = eq_.mesh_.junctions[j].from;
        const Water& water = out_.water[cell];
        const double count = eq_.count_of(component);
        const double flow_unit = water.density * count * pump.rated_flow_m3_per_s;
        const double relative_flow = x_.flow[j] / flow_unit;
        // The relative flow falls as the density rises.
        const double flow_by_enthalpy = -relative_flow / water.density * water.density_by_enthalpy;
        const std::size_t row = momentum_row(j);

        const CurveValue head = plant::evaluate(pump.head, relative_flow, x_.relative_speed);
        const double head_unit = water.density * gravity_m_per_s2 * pump.rated_head_m;
        add(row, head_unit * head.value);
        derive(row, eq_.flow_of(j), head_unit * head.by_flow / flow_unit);
        derive(row, eq_.speed(), head_unit * head.by_speed);
        derive(row, enthalpy(cell),
               (gravity_m_per_s2 * pump.rated_head_m * head.value * water.density_by_enthalpy) +
                   (head_unit * head.by_flow * flow_by_enthalpy));

        const CurveValue torque = plant::evaluate(pump.torque, relative_flow, x_.relative_speed);
        const double power_unit = count * pump.rated_torque_n_m * pump.rated_speed_rad_per_s /
                                  pump.rated_density_kg_per_m3;
        const double speed = x_.relative_speed;
        const double power = power_unit * water.density * torque.value * speed;
        const std::size_t heat = energy_row(cell);
        out_.pump_power += power;
        add(heat, power);
        derive(heat, eq_.flow_of(j),
               power_unit * water.density * torque.by_flow * speed / flow_unit);
        derive(heat, eq_.speed(),
               power_unit * water.density * ((torque.by_speed * speed) + torque.value));
        derive(heat, enthalpy(cell),
               power_unit * speed *
                   ((torque.value * water.density_by_enthalpy) +
                    (water.density * torque.by_flow * flow_by_enthalpy)));
    }

    // TM (17.7).
    void add_secondary_heat(std::size_t cell) {
        const double conductance = eq_.mesh_.cells[cell].conductance_w_per_k;
        const double difference = out_.water[cell].temperature_k - x_.secondary_temperature;
        if (conductance == 0.0 || difference <= 0.0) {
            return;
        }
        out_.heat_load += conductance * difference;
        add(energy_row(cell), -conductance * difference);
        derive(energy_row(cell), enthalpy(cell),
               -conductance * out_.water[cell].temperature_by_enthalpy);
        derive(energy_row(cell), eq_.secondary(), conductance);
    }

    // Water at rest has the enthalpy of the cell it hangs on.
    void hold_enthalpy(std::size_t cell, std::size_t from) {
        const double flow = eq_.core_.flow_kg_per_s; // makes it a residual of energy
        add(energy_row(cell), flow * (x_.enthalpy[from] - x_.enthalpy[cell]));
        derive(energy_row(cell), enthalpy(from), flow);
        derive(energy_row(cell), enthalpy(cell), -flow);
    }

    // What the core and the pressure boundary give, and the two imposed values.
    void close() {
        const SteadyCore& core = eq_.core_;
        const double flow = core.flow_kg_per_s;
        const std::size_t core_cell = eq_.mesh_.core;
        const double outlet = core.inlet_enthalpy_j_per_kg + (core.heat_w / flow);
        add(energy_row(core_cell), flow * (outlet - x_.enthalpy[core_cell]));
        derive(energy_row(core_cell), enthalpy(core_cell), -flow);

        const std::size_t boundary = eq_.mesh_.boundary;
        add(mass_row(boundary),
            (core.system_pressure_pa - x_.pressure[boundary]) * flow / eq_.pressure_scale_);
        derive(mass_row(boundary), pressure(boundary), -flow / eq_.pressure_scale_);

        const std::size_t before = eq_.mesh_.junctions[eq_.mesh_.core_inlet].from;
        const std::size_t inlet_row = eq_.size() - 2;
        add(inlet_row, flow * (core.inlet_enthalpy_j_per_kg - x_.enthalpy[before]));
        derive(inlet_row, enthalpy(before), -flow);

        const std::size_t flow_row = eq_.size() - 1;
        add(flow_row, flow - x_.flow[eq_.mesh_.core_inlet]);
        derive(flow_row, eq_.flow_of(eq_.mesh_.core_inlet), -1.0);
    }

    void scale() {
        std::vector<double> factors(eq_.size());
        for (std::size_t row = 0; row < eq_.size(); ++row) {
            // By what the row balances: its unit, and the largest residual of its kind.
            double unit = eq_.pressure_scale_;
            double* largest = &out_.largest.momentum;
            if (row < eq_.cells() || row == eq_.size() - 1) {
                unit = eq_.core_.flow_kg_per_s;
                largest = &out_.largest.mass;
            } else if (row < 2 * eq_.cells() || row == eq_.size() - 2) {
                unit = eq_.heat_scale_;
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

    const SteadyEquations& eq_;
    const Unknowns& x_;
    Linearization out_;
};

std::expected<Linearization, std::string> SteadyEquations::evaluate(const Unknowns& x) const {
    std::vector<Water> water;
    water.reserve(cells());
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        const std::expected<Water, std::string> state =
            water_at(core_.system_pressure_pa, x.enthalpy[cell]);
        if (!state) {
            return std::unexpected(std::format("{}: {}", name_of(cell), state.error()));
        }
        water.push_back(*state);
    }
    return Assembly(*this, x, std::move(water)).run();
}

std::expected<Eigen::VectorXd, std::string> solve(const Triplets& entries,
                                                  const Eigen::VectorXd& right) {
    Matrix matrix(right.size(), right.size());
    matrix.setFromTriplets(entries.begin(), entries.end());
    Eigen::SparseLU<Matrix> factors;
    factors.compute(matrix);
    if (factors.info() != Eigen::Success) {
        return std::unexpected(std::string("the equations of the loop are singular"));
    }
    return Eigen::VectorXd(factors.solve(right));
}

std::expected<Eigen::VectorXd, std::string>
SteadyEquations::newton_step(const Linearization& at) const {
    std::expected<Eigen::VectorXd, std::string> step = solve(at.derivatives, -at.residual);
    if (step) {
        for (std::size_t column = 0; column < size(); ++column) {
            (*step)[index(column)] *= unit(column);
        }
    }
    return step;
}

Unknowns SteadyEquations::moved(const Unknowns& x, const Eigen::VectorXd& step, double part) const {
    Unknowns next = x;
    for (std::size_t cell = 0; cell < cells(); ++cell) {
        next.enthalpy[cell] += part * step[index(cell)];
        next.pressure[cell] += part * step[index(cells() + cell)];
    }
    for (std::size_t j = 0; j < junctions(); ++j) {
        next.flow[j] += part * step[index(flow_of(j))];
    }
    next.secondary_temperature += part * step[index(secondary())];
    // The rotor does not turn backwards.
    next.relative_speed = std::max(0.0, x.relative_speed + (part * step[index(speed())]));
    return next;
}

// The speed at which the head curve gives `head` at `relative_flow`, by bisection.
double speed_for(const Pump& pump, double relative_flow, double head) {
    double low = 0.0;
    double high = 1.0;
    while (evaluate(pump.head, relative_flow, high).value < head && high < 1.0e3) {
        high *= 2.0;
    }
    for (int step = 0; step < 40; ++step) {
        const double middle = 0.5 * (low + high);
        (evaluate(pump.head, relative_flow, middle).value < head ? low : high) = middle;
    }
    return 0.5 * (low + high);
}

std::expected<double, std::string> SteadyEquations::linear_flows(double density,
                                                                 Unknowns& x) const {
    // Unknown: pressures over the pressure scale, flows over the core flow, and the pumps' rise.
    const std::size_t count = cells() + junctions() + 1;
    double rise = 0.0;
    for (std::size_t iteration = 0; iteration < start_limit; ++iteration) {
        Triplets entries;
        Eigen::VectorXd right = Eigen::VectorXd::Zero(index(count));
        const auto put = [&entries](std::size_t row, std::size_t column, double value) {
            entries.emplace_back(static_cast<int>(row), static_cast<int>(column), value);
        };
        for (std::size_t j = 0; j < junctions(); ++j) {
            const LoopJunction& junction = mesh_.junctions[j];
            const std::size_t row = cells() + j;
            put(row, junction.from, 1.0);
            put(row, junction.to, -1.0);
            const double loss = (junction.from_loss + junction.to_loss) * std::abs(x.flow[j]) *
                                core_.flow_kg_per_s / (density * pressure_scale_);
            // A little resistance everywhere: junctions without loss would leave the split open.
            put(row, row, -(loss + 1.0e-6));
            right[index(row)] =
                density * gravity_m_per_s2 *
                (height_to(junction, junction.from) - height_to(junction, junction.to)) /
                pressure_scale_;
            if (j == mesh_.core_outlet) {
                right[index(row)] += core_.pressure_drop_pa / pressure_scale_;
            }
            if (junction.pump) {
                const Pump& pump = std::get<Pump>(network_.components[*junction.pump].data);
                put(row, count - 1,
                    density * gravity_m_per_s2 * pump.rated_head_m / pressure_scale_);
            }
            if (junction.from != mesh_.boundary) {
                put(junction.from, row, -1.0);
            }
            if (junction.to != mesh_.boundary) {
                put(junction.to, row, 1.0);
            }
        }
        put(mesh_.boundary, mesh_.boundary, 1.0);
        right[index(mesh_.boundary)] = core_.system_pressure_pa / pressure_scale_;
        put(count - 1, cells() + mesh_.core_inlet, 1.0);
        right[index(count - 1)] = 1.0;
        const std::expected<Eigen::VectorXd, std::string> next = solve(entries, right);
        if (!next) {
            return std::unexpected(next.error());
        }
        double change = 0.0;
        for (std::size_t j = 0; j < junctions(); ++j) {
            const double flow = core_.flow_kg_per_s * (*next)[index(cells() + j)];
            change = std::max(change, std::abs(flow - x.flow[j]) / core_.flow_kg_per_s);
            x.flow[j] = 0.5 * (x.flow[j] + flow);
        }
        for (std::size_t cell = 0; cell < cells(); ++cell) {
            x.pressure[cell] = pressure_scale_ * (*next)[index(cell)];
        }
        rise = (*next)[index(count - 1)];
        if (change <= start_tolerance) {
            break;
        }
    }
    return rise;
}

std::expected<Unknowns, std::string> SteadyEquations::start() const {
    const double outlet = core_.inlet_enthalpy_j_per_kg + (core_.heat_w / core_.flow_kg_per_s);
    Unknowns x;
    x.enthalpy.assign(cells(), core_.inlet_enthalpy_j_per_kg);
    x.enthalpy[mesh_.core] = outlet;
    x.pressure.assign(cells(), core_.system_pressure_pa);
    x.flow.assign(junctions(), core_.flow_kg_per_s);
    const std::expected<Water, std::string> inlet =
        water_at(core_.system_pressure_pa, core_.inlet_enthalpy_j_per_kg);
    const std::expected<Water, std::string> hot = water_at(core_.system_pressure_pa, outlet);
    if (!inlet || !hot) {
        return std::unexpected(std::format("the core's {}: {}", inlet ? "outlet" : "inlet",
                                           inlet ? hot.error() : inlet.error()));
    }

    const std::expected<double, std::string> rise = linear_flows(inlet->density, x);
    if (!rise) {
        return std::unexpected(rise.error());
    }
    // Any of the pumps gives the speed that raises the pressure so far.
    for (std::size_t j = 0; j < junctions(); ++j) {
        if (const std::optional<std::size_t> component = mesh_.junctions[j].pump) {
            const Pump& pump = std::get<Pump>(network_.components[*component].data);
            const double flow_unit =
                inlet->density * count_of(*component) * pump.rated_flow_m3_per_s;
            x.relative_speed = speed_for(pump, x.flow[j] / flow_unit, *rise);
            break;
        }
    }

    std::vector<double> conductance;
    for (const LoopCell& cell : mesh_.cells) {
        if (cell.conductance_w_per_k > 0.0) {
            conductance.push_back(cell.conductance_w_per_k);
        }
    }
    const std::vector<double> tubes(conductance.size(), inlet->temperature_k);
    x.secondary_temperature = secondary_temperature_k(tubes, conductance, heat_scale_);
    return x;
}

// A state with its equations.
struct Iterate {
    Unknowns x;
    Linearization at;
};

// Moves `now` by the longest step, halved, that lowers its largest residual; the error says why
// there is none.
std::expected<void, std::string> newton_move(const SteadyEquations& equations, Iterate& now) {
    const std::expected<Eigen::VectorXd, std::string> step = equations.newton_step(now.at);
    if (!step) {
        return std::unexpected(step.error());
    }
    std::string refused = "no step lowers the residual";
    double part = 1.0;
    for (int halving = 0; halving <= halving_limit; ++halving, part *= 0.5) {
        Unknowns next = equations.moved(now.x, *step, part);
        std::expected<Linearization, std::string> there = equations.evaluate(next);
        if (!there) {
            refused = std::move(there.error());
        } else if (there->largest.largest() < now.at.largest.largest()) {
            now = Iterate{.x = std::move(next), .at = std::move(*there)};
            return {};
        }
    }
    return std::unexpected(std::move(refused));
}

SteadyLoop result_of(const LoopNetwork& network, const LoopMesh& mesh, const Iterate& last,
                     std::size_t iterations) {
    const auto& [x, at] = last;
    SteadyLoop loop{.cells = std::vector<std::vector<LoopCellState>>(network.components.size()),
                    .connection_flow_kg_per_s = x.flow,
                    .relative_speed = x.relative_speed,
                    .secondary_temperature_k = x.secondary_temperature,
                    .heat_load_w = at.heat_load,
                    .pump_power_w = at.pump_power,
                    .iterations = iterations,
                    .mass_residual = at.largest.mass,
                    .energy_residual = at.largest.energy,
                    .momentum_residual = at.largest.momentum};
    loop.connection_flow_kg_per_s.resize(network.connections.size()); // the connections come first
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
        if (cell != mesh.boundary) {
            loop.cells[mesh.cells[cell].component].push_back(
                LoopCellState{.enthalpy_j_per_kg = x.enthalpy[cell],
                              .temperature_k = at.water[cell].temperature_k,
                              .density_kg_per_m3 = at.water[cell].density,
                              .pressure_pa = x.pressure[cell]});
        }
    }
    return loop;
}

} // namespace

double secondary_temperature_k(std::span<const double> temperature_k,
                               std::span<const double> conductance_w_per_k, double heat_w) {
    NTS_ASSERT(!temperature_k.empty() && temperature_k.size() == conductance_w_per_k.size() &&
                   heat_w > 0.0,
               "the secondary temperature needs cells and a heat load");
    std::vector<std::size_t> hottest_first(temperature_k.size());
    std::ranges::iota(hottest_first, std::size_t{0});
    std::ranges::sort(hottest_first, [&](std::size_t a, std::size_t b) {
        return temperature_k[a] > temperature_k[b];
    });
    // With the k hottest cells at work the temperature follows; it is the solution when the next
    // cell is not above it.
    double conductance = 0.0;
    double weighted = 0.0;
    double result = 0.0;
    for (std::size_t k = 0; k < hottest_first.size(); ++k) {
        const std::size_t cell = hottest_first[k];
        conductance += conductance_w_per_k[cell];
        weighted += conductance_w_per_k[cell] * temperature_k[cell];
        result = (weighted - heat_w) / conductance;
        if (k + 1 == hottest_first.size() || temperature_k[hottest_first[k + 1]] <= result) {
            break;
        }
    }
    return result;
}

std::expected<SteadyLoop, std::string> solve_steady_loop(const LoopNetwork& network,
                                                         const SteadyCore& core, double tolerance) {
    const std::expected<LoopMesh, std::string> mesh = make_loop_mesh(network);
    if (!mesh) {
        return std::unexpected(mesh.error());
    }
    const SteadyEquations equations(network, *mesh, core);
    std::expected<Unknowns, std::string> start = equations.start();
    if (!start) {
        return std::unexpected(std::move(start.error()));
    }
    std::expected<Linearization, std::string> first = equations.evaluate(*start);
    if (!first) {
        return std::unexpected(std::move(first.error()));
    }
    Iterate now{.x = std::move(*start), .at = std::move(*first)};
    std::size_t iterations = 0;
    while (now.at.largest.largest() > tolerance) {
        const std::expected<void, std::string> moved =
            iterations < newton_limit ? newton_move(equations, now)
                                      : std::unexpected(std::string("the limit is reached"));
        if (!moved) {
            const Residuals& left = now.at.largest;
            return std::unexpected(std::format(
                "no steady state found after {} Newton steps, {}; residuals: mass {:.3e}, energy "
                "{:.3e}, momentum {:.3e}",
                iterations, moved.error(), left.mass, left.energy, left.momentum));
        }
        ++iterations;
    }
    return result_of(network, *mesh, now, iterations);
}

} // namespace nts::plant
