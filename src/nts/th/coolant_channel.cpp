// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/coolant_channel.hpp"

#include "nts/th/closures.hpp"
#include "nts/th/metal_wall.hpp"
#include "nts/th/water_properties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace nts::th {

namespace {

bool finite_positive(double value) {
    return std::isfinite(value) && value > 0.0;
}

bool finite_nonnegative(double value) {
    return std::isfinite(value) && value >= 0.0;
}

ChannelError invalid_input(std::string message) {
    return ChannelError{.kind = ChannelErrorKind::invalid_input, .message = std::move(message)};
}

// Where a state is evaluated, for the messages.
struct Site {
    bool is_cell = false;
    std::size_t index = 0;
    double elevation_m = 0.0;
};

ChannelError state_error(ChannelErrorKind kind, const Site& site, double pressure_pa,
                         double enthalpy_j_per_kg, std::string_view detail) {
    return ChannelError{.kind = kind,
                        .message =
                            std::format("{} {} at z = {:.9g} m, p = {:.9g} Pa, h = {:.9g} J/kg: {}",
                                        site.is_cell ? "cell" : "edge", site.index,
                                        site.elevation_m, pressure_pa, enthalpy_j_per_kg, detail)};
}

// The coolant state at one (p, h): the homogeneous mixture, or the liquid (saturated liquid for
// the transport of a two-phase state).
struct FluidState {
    double temperature_k = 0.0;
    double density_kg_per_m3 = 0.0;
    double specific_volume_m3_per_kg = 0.0;
    double quality = 0.0;
    double void_fraction = 0.0;
    bool two_phase = false;
    TransportProperties liquid_transport;
    double liquid_prandtl = 0.0;
};

double prandtl_number(const TransportProperties& transport, double cp_j_per_kg_k) {
    return transport.viscosity_pa_s * cp_j_per_kg_k / transport.thermal_conductivity_w_per_m_k;
}

FluidState liquid_fluid_state(const WaterState& liquid) {
    FluidState state;
    state.temperature_k = liquid.properties.temperature_k;
    state.density_kg_per_m3 = liquid.properties.density_kg_per_m3;
    state.specific_volume_m3_per_kg = liquid.properties.specific_volume_m3_per_kg;
    state.liquid_transport = transport_properties(liquid);
    state.liquid_prandtl = prandtl_number(state.liquid_transport, liquid.properties.cp_j_per_kg_k);
    return state;
}

// TM §15.3 with C₀ = 1, V_gj = 0: 1/ρ = x/ρ_g + (1 − x)/ρ_f, α = (x/ρ_g) ρ.
FluidState two_phase_fluid_state(double enthalpy_j_per_kg, const SaturationState& saturation) {
    const double h_f = saturation.liquid.enthalpy_j_per_kg;
    const double h_g = saturation.vapour.enthalpy_j_per_kg;
    const double rho_f = saturation.liquid.density_kg_per_m3;
    const double rho_g = saturation.vapour.density_kg_per_m3;
    const double quality = (enthalpy_j_per_kg - h_f) / (h_g - h_f);
    const double specific_volume = (quality / rho_g) + ((1.0 - quality) / rho_f);
    const double density = 1.0 / specific_volume;

    FluidState state;
    state.temperature_k = saturation.temperature_k;
    state.density_kg_per_m3 = density;
    state.specific_volume_m3_per_kg = specific_volume;
    state.quality = quality;
    state.void_fraction = quality / rho_g * density;
    state.two_phase = true;
    state.liquid_transport = transport_properties(
        WaterState{.phase = WaterPhase::liquid, .properties = saturation.liquid});
    state.liquid_prandtl = prandtl_number(state.liquid_transport, saturation.liquid.cp_j_per_kg_k);
    return state;
}

// Liquid, two-phase, dryout (vapour, or h at or above h_g) or a refused state, at one (p, h).
std::expected<FluidState, ChannelError> evaluate_state(double pressure_pa, double enthalpy_j_per_kg,
                                                       const Site& site) {
    const auto water = water_state_ph(pressure_pa, enthalpy_j_per_kg);
    if (water && water->phase == WaterPhase::liquid) {
        return liquid_fluid_state(*water);
    }
    const auto saturation = saturation_at(pressure_pa);
    if (!saturation) {
        return std::unexpected(state_error(ChannelErrorKind::water_state, site, pressure_pa,
                                           enthalpy_j_per_kg, saturation.error().message));
    }
    if ((water && water->phase == WaterPhase::vapour) ||
        enthalpy_j_per_kg >= saturation->vapour.enthalpy_j_per_kg) {
        return std::unexpected(state_error(ChannelErrorKind::dryout, site, pressure_pa,
                                           enthalpy_j_per_kg,
                                           std::format("not liquid or two-phase, h_g = {:.9g} J/kg",
                                                       saturation->vapour.enthalpy_j_per_kg)));
    }
    if (!water && water.error().kind == WaterStateErrorKind::two_phase) {
        return two_phase_fluid_state(enthalpy_j_per_kg, *saturation);
    }
    return std::unexpected(state_error(ChannelErrorKind::water_state, site, pressure_pa,
                                       enthalpy_j_per_kg, water.error().message));
}

// Geometry, mesh, heat and boundary of one channel, in the form the sweeps use.
struct ChannelModel {
    std::vector<double> height_m;
    std::vector<double> edge_elevation_m;       // K + 1
    std::vector<double> edge_enthalpy_j_per_kg; // K + 1, TM Eq. (15.8)
    std::vector<double> form_loss;              // Σ K_s of the grids in each cell
    std::vector<double> wall_heat_flux_w_per_m2;
    double mass_flux_kg_per_m2_s = 0.0;
    double hydraulic_diameter_m = 0.0;
    FrictionLaw friction;
    std::optional<double> pitch_to_diameter; // of the rods
};

// Tallies of the returned cells of one sweep.
struct Tally {
    OutOfRangeCounts out_of_range;
    int two_phase_cells = 0;
    int nucleate_boiling_cells = 0;
};

struct SweepStates {
    std::vector<FluidState> edges;  // K + 1, at the edge pressures of the sweep
    std::vector<ChannelCell> cells; // K, at the mean cell pressures of the sweep
    Tally tally;
};

// A, P_w and P_h are checked before D_h = 4A/P_w is formed: a zero or non-finite P_w would trap
// in the Debug floating-point environment instead of returning the input error.
std::optional<ChannelError> check_geometry(const ChannelGeometry& geometry) {
    if (!finite_positive(geometry.flow_area_m2) || !finite_positive(geometry.wetted_perimeter_m) ||
        !finite_nonnegative(geometry.heated_perimeter_m) ||
        !finite_positive(geometry.hydraulic_diameter_m())) {
        return invalid_input(std::format(
            "channel geometry: A = {:.9g} m², P_w = {:.9g} m, P_h = {:.9g} m must be finite with "
            "A > 0, P_w > 0, P_h ≥ 0 and D_h > 0",
            geometry.flow_area_m2, geometry.wetted_perimeter_m, geometry.heated_perimeter_m));
    }
    return std::nullopt;
}

std::optional<ChannelError> check_description(const ChannelDescription& description) {
    if (auto error = check_geometry(description.geometry)) {
        return error;
    }
    if (description.cell_heights_m.empty()) {
        return invalid_input("channel description has no cells");
    }
    for (std::size_t k = 0; k < description.cell_heights_m.size(); ++k) {
        const double height_m = description.cell_heights_m[k];
        if (!finite_positive(height_m)) {
            return invalid_input(
                std::format("cell {} height {:.9g} m is not finite and positive", k, height_m));
        }
    }
    if (!std::isfinite(description.bottom_elevation_m)) {
        return invalid_input(
            std::format("bottom elevation {:.9g} m is not finite", description.bottom_elevation_m));
    }
    if (!finite_nonnegative(description.inlet_loss_coefficient) ||
        !finite_nonnegative(description.outlet_loss_coefficient)) {
        return invalid_input(
            std::format("inlet loss {:.9g} and outlet loss {:.9g} must be finite and ≥ 0",
                        description.inlet_loss_coefficient, description.outlet_loss_coefficient));
    }
    const FrictionLaw& law = description.friction;
    if (!finite_positive(law.turbulent_coefficient) || !finite_positive(law.turbulent_exponent) ||
        !finite_positive(law.turbulent_min_reynolds) ||
        !finite_positive(law.turbulent_max_reynolds)) {
        return invalid_input("friction law: coefficient, exponent and Reynolds bounds must be "
                             "finite and positive");
    }
    if (const std::optional<double>& ratio = description.rod_pitch_to_diameter) {
        const bool inside =
            *ratio >= rod_bundle_min_pitch_ratio && *ratio <= rod_bundle_max_pitch_ratio;
        if (!inside) {
            return invalid_input(std::format("rod pitch over diameter {:.9g} is outside {} to {}",
                                             *ratio, rod_bundle_min_pitch_ratio,
                                             rod_bundle_max_pitch_ratio));
        }
    }
    return std::nullopt;
}

// Whether heat may leave the coolant through the wall: in a time step only.
enum class WallCooling : bool { rejected, accepted };

std::optional<ChannelError> check_heat(const ChannelDescription& description,
                                       const ChannelHeat& heat, WallCooling cooling) {
    const std::size_t cells = description.cell_heights_m.size();
    const auto check = [cells](const std::vector<double>& values, std::string_view name,
                               bool any_sign) -> std::optional<ChannelError> {
        if (!values.empty() && values.size() != cells) {
            return invalid_input(
                std::format("{} has {} entries for {} cells", name, values.size(), cells));
        }
        for (std::size_t k = 0; k < values.size(); ++k) {
            if (any_sign ? !std::isfinite(values[k]) : !finite_nonnegative(values[k])) {
                return invalid_input(std::format("{} of cell {} is {:.9g} W, not finite{}", name, k,
                                                 values[k], any_sign ? "" : " and ≥ 0"));
            }
        }
        return std::nullopt;
    };
    if (auto error = check(heat.wall_heat_w, "wall heat", cooling == WallCooling::accepted)) {
        return error;
    }
    if (auto error = check(heat.direct_heat_w, "direct heat", false)) {
        return error;
    }
    if (!heat.metal.empty() && (cooling == WallCooling::rejected || heat.metal.size() != cells)) {
        return invalid_input(std::format("metal at {} of {} cells; it needs a time step and an "
                                         "entry per cell",
                                         heat.metal.size(), cells));
    }
    const bool any_wall_heat =
        std::ranges::any_of(heat.wall_heat_w, [](double watts) { return watts != 0.0; });
    if (any_wall_heat && !(description.geometry.heated_perimeter_m > 0.0)) {
        return invalid_input("wall heat needs a heated perimeter P_h > 0");
    }
    return std::nullopt;
}

std::optional<ChannelError> check_boundary(const ChannelBoundary& boundary) {
    if (!std::isfinite(boundary.inlet_enthalpy_j_per_kg)) {
        return invalid_input(std::format("inlet enthalpy {:.9g} J/kg is not finite",
                                         boundary.inlet_enthalpy_j_per_kg));
    }
    if (!std::isfinite(boundary.outlet_pressure_pa)) {
        return invalid_input(
            std::format("outlet pressure {:.9g} Pa is not finite", boundary.outlet_pressure_pa));
    }
    if (!std::isfinite(boundary.mass_flow_kg_per_s)) {
        return invalid_input(
            std::format("mass flow {:.9g} kg/s is not finite", boundary.mass_flow_kg_per_s));
    }
    if (boundary.mass_flow_kg_per_s <= 0.0) {
        return ChannelError{.kind = ChannelErrorKind::flow_reversal,
                            .message = std::format("channel mass flow {:.9g} kg/s ≤ 0",
                                                   boundary.mass_flow_kg_per_s)};
    }
    return std::nullopt;
}

std::optional<ChannelError> check_options(const ChannelOptions& options) {
    if (!finite_positive(options.pressure_tolerance)) {
        return invalid_input(std::format("pressure tolerance {:.9g} is not finite and positive",
                                         options.pressure_tolerance));
    }
    if (options.max_sweeps < 1) {
        return invalid_input(std::format("max sweeps {} is below 1", options.max_sweeps));
    }
    return std::nullopt;
}

double heat_at(const std::vector<double>& heat_w, std::size_t k) {
    return heat_w.empty() ? 0.0 : heat_w[k];
}

// Mesh, form losses, wall heat flux and the (15.8) enthalpy march. Assumes the description and
// heat are checked; grids outside the channel are reported here.
std::expected<ChannelModel, ChannelError> build_model(const ChannelDescription& description,
                                                      const ChannelHeat& heat,
                                                      const ChannelBoundary& boundary) {
    const std::size_t cells = description.cell_heights_m.size();
    ChannelModel model;
    model.pitch_to_diameter = description.rod_pitch_to_diameter;
    model.height_m = description.cell_heights_m;
    model.edge_elevation_m.assign(cells + 1, description.bottom_elevation_m);
    for (std::size_t k = 0; k < cells; ++k) {
        model.edge_elevation_m[k + 1] = model.edge_elevation_m[k] + model.height_m[k];
    }
    const double bottom_m = model.edge_elevation_m.front();
    const double top_m = model.edge_elevation_m.back();

    model.form_loss.assign(cells, 0.0);
    for (const FormLoss& grid : description.grids) {
        if (!std::isfinite(grid.elevation_m) || grid.elevation_m < bottom_m ||
            grid.elevation_m > top_m) {
            return std::unexpected(invalid_input(
                std::format("grid at z = {:.9g} m lies outside the channel [{:.9g}, {:.9g}] m",
                            grid.elevation_m, bottom_m, top_m)));
        }
        if (!finite_nonnegative(grid.loss_coefficient)) {
            return std::unexpected(invalid_input(
                std::format("grid at z = {:.9g} m has loss coefficient {:.9g}, not finite and ≥ 0",
                            grid.elevation_m, grid.loss_coefficient)));
        }
        // Cell k holds z_{k−1/2} ≤ z_s < z_{k+1/2}; the top edge belongs to the top cell.
        const auto next_edge = std::ranges::upper_bound(model.edge_elevation_m, grid.elevation_m);
        const auto index = static_cast<std::size_t>(next_edge - model.edge_elevation_m.begin()) - 1;
        model.form_loss[std::min(index, cells - 1)] += grid.loss_coefficient;
    }

    const double mass_flow = boundary.mass_flow_kg_per_s;
    model.mass_flux_kg_per_m2_s = mass_flow / description.geometry.flow_area_m2;
    model.hydraulic_diameter_m = description.geometry.hydraulic_diameter_m();
    model.friction = description.friction;

    // (15.8): W (h_{k+1/2} − h_{k−1/2}) = Q_k, h_{1/2} = h_in.
    model.edge_enthalpy_j_per_kg.assign(cells + 1, boundary.inlet_enthalpy_j_per_kg);
    model.wall_heat_flux_w_per_m2.assign(cells, 0.0);
    for (std::size_t k = 0; k < cells; ++k) {
        const double wall_w = heat_at(heat.wall_heat_w, k);
        const double direct_w = heat_at(heat.direct_heat_w, k);
        model.edge_enthalpy_j_per_kg[k + 1] =
            model.edge_enthalpy_j_per_kg[k] + ((wall_w + direct_w) / mass_flow);
        if (wall_w != 0.0) {
            model.wall_heat_flux_w_per_m2[k] =
                wall_w / (description.geometry.heated_perimeter_m * model.height_m[k]);
        }
    }
    return model;
}

// The mean pressure, enthalpy, state and mass flux of a cell.
struct CellMean {
    double pressure_pa = 0.0;
    double enthalpy_j_per_kg = 0.0;
    FluidState state;
    double mass_flux_kg_per_m2_s = 0.0;
};

Site cell_site(const ChannelModel& model, std::size_t k) {
    return Site{.is_cell = true,
                .index = k,
                .elevation_m = model.edge_elevation_m[k] + (0.5 * model.height_m[k])};
}

// One cell: its state at the mean enthalpy and pressure, the four terms of (15.9) with the
// lower and upper edge states, and the wall result.
std::expected<ChannelCell, ChannelError> evaluate_cell(const ChannelModel& model, std::size_t k,
                                                       const CellMean& mean,
                                                       const FluidState& lower_edge,
                                                       const FluidState& upper_edge, Tally& tally) {
    const double pressure_pa = mean.pressure_pa;
    const double enthalpy_j_per_kg = mean.enthalpy_j_per_kg;
    const double height_m = model.height_m[k];
    const FluidState& state = mean.state;
    const auto saturation = saturation_at(pressure_pa);
    if (!saturation) {
        return std::unexpected(state_error(ChannelErrorKind::water_state, cell_site(model, k),
                                           pressure_pa, enthalpy_j_per_kg,
                                           saturation.error().message));
    }

    const double mass_flux = mean.mass_flux_kg_per_m2_s;
    const double mass_flux_sq = mass_flux * mass_flux;
    const double hydraulic_diameter_m = model.hydraulic_diameter_m;
    const double viscosity_pa_s = state.liquid_transport.viscosity_pa_s;

    ChannelCell cell;
    cell.pressure_pa = pressure_pa;
    cell.mean_enthalpy_j_per_kg = enthalpy_j_per_kg;
    cell.temperature_k = state.temperature_k;
    cell.density_kg_per_m3 = state.density_kg_per_m3;
    cell.quality = state.quality;
    cell.void_fraction = state.void_fraction;
    cell.two_phase = state.two_phase;
    cell.viscosity_pa_s = viscosity_pa_s;
    cell.thermal_conductivity_w_per_m_k = state.liquid_transport.thermal_conductivity_w_per_m_k;
    cell.prandtl = state.liquid_prandtl;
    cell.reynolds = mass_flux * hydraulic_diameter_m / viscosity_pa_s;
    const ClosureResult friction = darcy_friction_factor(cell.reynolds, model.friction);
    cell.friction_factor = friction.value;
    cell.form_loss_coefficient = model.form_loss[k];
    cell.wall_heat_flux_w_per_m2 = model.wall_heat_flux_w_per_m2[k];

    cell.wall = wall_temperature(WallConditions{
        .heat_flux_w_per_m2 = cell.wall_heat_flux_w_per_m2,
        .bulk_temperature_k = state.temperature_k,
        .saturation_temperature_k = saturation->temperature_k,
        .pressure_pa = pressure_pa,
        .reynolds = cell.reynolds,
        .prandtl = state.liquid_prandtl,
        .thermal_conductivity_w_per_m_k = state.liquid_transport.thermal_conductivity_w_per_m_k,
        .hydraulic_diameter_m = hydraulic_diameter_m,
        .pitch_to_diameter = model.pitch_to_diameter});

    // TM Eq. (15.9): p_{k−1/2} − p_{k+1/2} = acceleration + gravity + friction + form.
    const double specific_volume = state.specific_volume_m3_per_kg;
    PressureDropTerms& terms = cell.pressure_drop;
    terms.acceleration_pa = mass_flux_sq * (upper_edge.specific_volume_m3_per_kg -
                                            lower_edge.specific_volume_m3_per_kg);
    terms.gravity_pa = state.density_kg_per_m3 * standard_gravity_m_per_s2 * height_m;
    terms.friction_pa =
        friction.value * height_m / hydraulic_diameter_m * mass_flux_sq * specific_volume / 2.0;
    terms.form_pa = model.form_loss[k] * mass_flux_sq * specific_volume / 2.0;
    terms.total_pa = terms.acceleration_pa + terms.gravity_pa + terms.friction_pa + terms.form_pa;

    if (friction.out_of_range) {
        ++tally.out_of_range.friction;
    }
    if (cell.wall.dittus_boelter_out_of_range) {
        ++tally.out_of_range.dittus_boelter;
    }
    if (cell.wall.rod_bundle_out_of_range) {
        ++tally.out_of_range.rod_bundle;
    }
    if (cell.wall.thom_out_of_range) {
        ++tally.out_of_range.thom;
    }
    if (cell.two_phase) {
        ++tally.two_phase_cells;
    }
    if (cell.wall.nucleate_boiling) {
        ++tally.nucleate_boiling_cells;
    }
    return cell;
}

// Every edge state at the edge pressures, then every cell state at the mean cell pressures.
std::expected<void, ChannelError> evaluate_sweep(const ChannelModel& model,
                                                 const std::vector<double>& edge_pressure_pa,
                                                 SweepStates& states) {
    states.tally = Tally{};
    const std::size_t cells = model.height_m.size();
    for (std::size_t k = 0; k <= cells; ++k) {
        auto edge = evaluate_state(
            edge_pressure_pa[k], model.edge_enthalpy_j_per_kg[k],
            Site{.is_cell = false, .index = k, .elevation_m = model.edge_elevation_m[k]});
        if (!edge) {
            return std::unexpected(edge.error());
        }
        states.edges[k] = *edge;
    }
    for (std::size_t k = 0; k < cells; ++k) {
        const double pressure_pa = 0.5 * (edge_pressure_pa[k] + edge_pressure_pa[k + 1]);
        const double enthalpy_j_per_kg =
            0.5 * (model.edge_enthalpy_j_per_kg[k] + model.edge_enthalpy_j_per_kg[k + 1]);
        const auto state = evaluate_state(pressure_pa, enthalpy_j_per_kg, cell_site(model, k));
        if (!state) {
            return std::unexpected(state.error());
        }
        const CellMean mean{.pressure_pa = pressure_pa,
                            .enthalpy_j_per_kg = enthalpy_j_per_kg,
                            .state = *state,
                            .mass_flux_kg_per_m2_s = model.mass_flux_kg_per_m2_s};
        auto cell =
            evaluate_cell(model, k, mean, states.edges[k], states.edges[k + 1], states.tally);
        if (!cell) {
            return std::unexpected(cell.error());
        }
        states.cells[k] = *cell;
    }
    return {};
}

// The enthalpy of a cell that is `without_metal` as long as its metal gives no heat, and rises by
// `per_watt` for every watt it gives (TM (15.11b), (17.2b)). The heat falls as the enthalpy rises,
// so that there is one solution; it is found by the secant method.
std::expected<double, ChannelError> enthalpy_beside_metal(const WallExchange& metal,
                                                          double without_metal, double per_watt,
                                                          double pressure_pa, const Site& site) {
    constexpr int iteration_cap = 50;
    constexpr double tolerance = 1.0e-13;
    const auto given = [&](double enthalpy) -> std::expected<double, ChannelError> {
        return evaluate_state(pressure_pa, enthalpy, site).transform([&](const FluidState& state) {
            return without_metal + (per_watt * metal.heat_w(state.temperature_k));
        });
    };
    double before = without_metal;
    auto next = given(before);
    if (!next) {
        return next;
    }
    double miss_before = *next - before;
    if (miss_before == 0.0) {
        return before;
    }
    // The heat of the metal without its feedback overshoots; the solution lies on the way.
    double enthalpy = before + (0.5 * miss_before);
    for (int iteration = 0; iteration < iteration_cap; ++iteration) {
        next = given(enthalpy);
        if (!next) {
            return next;
        }
        const double miss = *next - enthalpy;
        if (std::abs(miss) <= tolerance * std::abs(enthalpy) || miss == miss_before) {
            return enthalpy;
        }
        const double step = -miss * (enthalpy - before) / (miss - miss_before);
        before = enthalpy;
        miss_before = miss;
        enthalpy += step;
        if (std::abs(step) <= tolerance * std::abs(enthalpy)) {
            return enthalpy;
        }
    }
    return std::unexpected(ChannelError{
        .kind = ChannelErrorKind::not_converged,
        .message = std::format("the heat between the metal and the water of cell {} did not settle",
                               site.index)});
}

} // namespace

double ChannelGeometry::hydraulic_diameter_m() const {
    return 4.0 * flow_area_m2 / wetted_perimeter_m;
}

std::expected<ChannelGeometry, ChannelError> channel_geometry(const AssemblyLattice& lattice) {
    const double pitch_m = lattice.assembly_pitch_m;
    if (!finite_positive(pitch_m)) {
        return std::unexpected(invalid_input(
            std::format("assembly pitch {:.9g} m is not finite and positive", pitch_m)));
    }
    if (lattice.fuel_rod_count < 0 || lattice.tube_count < 0) {
        return std::unexpected(
            invalid_input(std::format("lattice has {} fuel rods and {} tubes; counts must be ≥ 0",
                                      lattice.fuel_rod_count, lattice.tube_count)));
    }
    if (!finite_nonnegative(lattice.fuel_rod_outer_radius_m) ||
        !finite_nonnegative(lattice.tube_outer_radius_m)) {
        return std::unexpected(invalid_input(
            std::format("lattice radii {:.9g} m and {:.9g} m must be finite and ≥ 0",
                        lattice.fuel_rod_outer_radius_m, lattice.tube_outer_radius_m)));
    }
    const auto rods = static_cast<double>(lattice.fuel_rod_count);
    const auto tubes = static_cast<double>(lattice.tube_count);
    const double rod_r_m = lattice.fuel_rod_outer_radius_m;
    const double tube_r_m = lattice.tube_outer_radius_m;

    ChannelGeometry geometry;
    geometry.flow_area_m2 =
        (pitch_m * pitch_m) -
        (std::numbers::pi * ((rods * rod_r_m * rod_r_m) + (tubes * tube_r_m * tube_r_m)));
    geometry.wetted_perimeter_m = 2.0 * std::numbers::pi * ((rods * rod_r_m) + (tubes * tube_r_m));
    geometry.heated_perimeter_m = 2.0 * std::numbers::pi * rods * rod_r_m;
    if (!finite_positive(geometry.flow_area_m2)) {
        return std::unexpected(invalid_input(std::format(
            "lattice flow area {:.9g} m² is not finite and positive", geometry.flow_area_m2)));
    }
    if (!finite_positive(geometry.wetted_perimeter_m)) {
        return std::unexpected(invalid_input(
            std::format("lattice wetted perimeter {:.9g} m is not finite and positive",
                        geometry.wetted_perimeter_m)));
    }
    return geometry;
}

std::expected<ChannelSolution, ChannelError> solve_channel(const ChannelDescription& description,
                                                           const ChannelHeat& heat,
                                                           const ChannelBoundary& boundary,
                                                           const ChannelOptions& options) {
    if (auto error = check_description(description)) {
        return std::unexpected(std::move(*error));
    }
    if (auto error = check_heat(description, heat, WallCooling::rejected)) {
        return std::unexpected(std::move(*error));
    }
    if (auto error = check_boundary(boundary)) {
        return std::unexpected(std::move(*error));
    }
    if (auto error = check_options(options)) {
        return std::unexpected(std::move(*error));
    }
    auto built = build_model(description, heat, boundary);
    if (!built) {
        return std::unexpected(built.error());
    }
    const ChannelModel& model = *built;

    const std::size_t cells = model.height_m.size();
    const double outlet_pressure_pa = boundary.outlet_pressure_pa;
    const double mass_flux_sq = model.mass_flux_kg_per_m2_s * model.mass_flux_kg_per_m2_s;
    SweepStates states{.edges = std::vector<FluidState>(cells + 1),
                       .cells = std::vector<ChannelCell>(cells),
                       .tally = {}};
    std::vector<double> edge_pressure_pa(cells + 1, outlet_pressure_pa);
    std::vector<double> next_pressure_pa(cells + 1, outlet_pressure_pa);
    double previous_inlet_pressure_pa = outlet_pressure_pa;
    double last_change_pa = 0.0;

    for (int sweep = 1; sweep <= options.max_sweeps; ++sweep) {
        if (auto result = evaluate_sweep(model, edge_pressure_pa, states); !result) {
            return std::unexpected(result.error());
        }
        // Upper plenum to the top edge, then (15.9) downwards, then the lower plenum.
        const double outlet_loss_pa = description.outlet_loss_coefficient * mass_flux_sq *
                                      states.edges[cells].specific_volume_m3_per_kg / 2.0;
        next_pressure_pa[cells] = outlet_pressure_pa + outlet_loss_pa;
        for (std::size_t k = cells; k-- > 0;) {
            next_pressure_pa[k] = next_pressure_pa[k + 1] + states.cells[k].pressure_drop.total_pa;
        }
        const double inlet_loss_pa = description.inlet_loss_coefficient * mass_flux_sq *
                                     states.edges[0].specific_volume_m3_per_kg / 2.0;
        const double inlet_pressure_pa = next_pressure_pa[0] + inlet_loss_pa;

        double change_pa = std::abs(inlet_pressure_pa - previous_inlet_pressure_pa);
        for (std::size_t k = 0; k <= cells; ++k) {
            change_pa = std::max(change_pa, std::abs(next_pressure_pa[k] - edge_pressure_pa[k]));
        }
        last_change_pa = change_pa;
        const double drop_pa = inlet_pressure_pa - outlet_pressure_pa;

        if (change_pa <= options.pressure_tolerance * std::abs(drop_pa)) {
            ChannelSolution solution;
            solution.edge_enthalpy_j_per_kg = model.edge_enthalpy_j_per_kg;
            solution.edge_pressure_pa = std::move(next_pressure_pa);
            solution.cells = std::move(states.cells);
            solution.inlet_pressure_pa = inlet_pressure_pa;
            solution.inlet_loss_pa = inlet_loss_pa;
            solution.outlet_loss_pa = outlet_loss_pa;
            solution.pressure_drop_pa = drop_pa;
            solution.mass_flux_kg_per_m2_s = model.mass_flux_kg_per_m2_s;
            solution.sweeps = sweep;
            solution.last_pressure_change_pa = change_pa;
            solution.out_of_range = states.tally.out_of_range;
            solution.two_phase_cells = states.tally.two_phase_cells;
            solution.nucleate_boiling_cells = states.tally.nucleate_boiling_cells;
            return solution;
        }
        std::swap(edge_pressure_pa, next_pressure_pa);
        previous_inlet_pressure_pa = inlet_pressure_pa;
    }
    return std::unexpected(ChannelError{
        .kind = ChannelErrorKind::not_converged,
        .message = std::format("channel pressure sweeps did not converge in {} sweeps; last "
                               "change {:.9g} Pa",
                               options.max_sweeps, last_change_pa)});
}

ChannelTimeState channel_time_state(const ChannelSolution& steady,
                                    const ChannelBoundary& boundary) {
    ChannelTimeState state;
    state.cell_enthalpy_j_per_kg.reserve(steady.cells.size());
    state.cell_density_kg_per_m3.reserve(steady.cells.size());
    for (const ChannelCell& cell : steady.cells) {
        state.cell_enthalpy_j_per_kg.push_back(cell.mean_enthalpy_j_per_kg);
        state.cell_density_kg_per_m3.push_back(cell.density_kg_per_m3);
    }
    state.edge_mass_flow_kg_per_s.assign(steady.cells.size() + 1, boundary.mass_flow_kg_per_s);
    state.edge_pressure_pa = steady.edge_pressure_pa;
    state.outlet_pressure_pa = boundary.outlet_pressure_pa;
    return state;
}

std::expected<ChannelStepSolution, ChannelError>
advance_channel(const ChannelDescription& description, const ChannelTimeState& start,
                const ChannelHeat& heat, const ChannelBoundary& boundary, double step_s) {
    if (auto error = check_description(description)) {
        return std::unexpected(std::move(*error));
    }
    if (auto error = check_heat(description, heat, WallCooling::accepted)) {
        return std::unexpected(std::move(*error));
    }
    if (auto error = check_boundary(boundary)) {
        return std::unexpected(std::move(*error));
    }
    if (!finite_positive(step_s)) {
        return std::unexpected(
            invalid_input(std::format("time step {:.9g} s is not finite and positive", step_s)));
    }
    const std::size_t cells = description.cell_heights_m.size();
    if ((start.cell_enthalpy_j_per_kg.size() != cells) ||
        (start.cell_density_kg_per_m3.size() != cells) ||
        (start.edge_mass_flow_kg_per_s.size() != cells + 1) ||
        (start.edge_pressure_pa.size() != cells + 1)) {
        return std::unexpected(
            invalid_input(std::format("the start of the step does not hold {} cells", cells)));
    }
    auto built = build_model(description, heat, boundary);
    if (!built) {
        return std::unexpected(built.error());
    }
    ChannelModel& model = *built;
    const double area_m2 = description.geometry.flow_area_m2;
    const double pressure_change_pa = boundary.outlet_pressure_pa - start.outlet_pressure_pa;

    ChannelStepSolution step;
    ChannelTimeState& end = step.end;
    end.outlet_pressure_pa = boundary.outlet_pressure_pa;
    end.edge_pressure_pa = start.edge_pressure_pa;
    for (double& pressure_pa : end.edge_pressure_pa) {
        pressure_pa += pressure_change_pa;
    }
    end.cell_enthalpy_j_per_kg.resize(cells);
    end.cell_density_kg_per_m3.resize(cells);
    end.edge_mass_flow_kg_per_s.resize(cells + 1);
    end.edge_mass_flow_kg_per_s[0] = boundary.mass_flow_kg_per_s;

    ChannelSolution& solution = step.solution;
    solution.cells.resize(cells);
    Tally tally;
    const auto edge_state = [&](std::size_t k) {
        return evaluate_state(
            end.edge_pressure_pa[k], model.edge_enthalpy_j_per_kg[k],
            Site{.is_cell = false, .index = k, .elevation_m = model.edge_elevation_m[k]});
    };
    auto lower_edge = edge_state(0);
    if (!lower_edge) {
        return std::unexpected(lower_edge.error());
    }
    // G² v at an edge, and K G² v/2 of a plenum loss.
    const auto momentum_flux = [&](std::size_t k, const FluidState& state) {
        const double mass_flux = end.edge_mass_flow_kg_per_s[k] / area_m2;
        return mass_flux * mass_flux * state.specific_volume_m3_per_kg;
    };
    solution.inlet_loss_pa =
        description.inlet_loss_coefficient * momentum_flux(0, *lower_edge) / 2.0;
    double drop_pa = solution.inlet_loss_pa;

    for (std::size_t k = 0; k < cells; ++k) {
        // (15.11b): the mass at the start, and the flow and enthalpy that enter from below.
        const double volume_m3 = area_m2 * model.height_m[k];
        const double held_kg_per_s = (volume_m3 * start.cell_density_kg_per_m3[k]) / step_s;
        const double inflow_kg_per_s = end.edge_mass_flow_kg_per_s[k];
        double heat_w = heat_at(heat.wall_heat_w, k) + heat_at(heat.direct_heat_w, k);
        double enthalpy_j_per_kg = ((held_kg_per_s * start.cell_enthalpy_j_per_kg[k]) +
                                    (inflow_kg_per_s * model.edge_enthalpy_j_per_kg[k]) +
                                    (0.5 * heat_w) + ((volume_m3 * pressure_change_pa) / step_s)) /
                                   (held_kg_per_s + inflow_kg_per_s);
        const double pressure_pa = 0.5 * (end.edge_pressure_pa[k] + end.edge_pressure_pa[k + 1]);
        if (!heat.metal.empty()) {
            const auto with_metal = enthalpy_beside_metal(heat.metal[k], enthalpy_j_per_kg,
                                                          0.5 / (held_kg_per_s + inflow_kg_per_s),
                                                          pressure_pa, cell_site(model, k));
            if (!with_metal) {
                return std::unexpected(with_metal.error());
            }
            enthalpy_j_per_kg = *with_metal;
        }
        const auto mean_state = evaluate_state(pressure_pa, enthalpy_j_per_kg, cell_site(model, k));
        if (!mean_state) {
            return std::unexpected(mean_state.error());
        }
        if (!heat.metal.empty()) {
            heat_w += heat.metal[k].heat_w(mean_state->temperature_k);
        }
        // (15.10) and (15.11a).
        const double outflow_kg_per_s =
            inflow_kg_per_s -
            ((volume_m3 * (mean_state->density_kg_per_m3 - start.cell_density_kg_per_m3[k])) /
             step_s);
        if (!(outflow_kg_per_s > 0.0)) {
            return std::unexpected(
                ChannelError{.kind = ChannelErrorKind::flow_reversal,
                             .message = std::format("mass flow {:.9g} kg/s ≤ 0 leaves cell {}",
                                                    outflow_kg_per_s, k)});
        }
        end.cell_enthalpy_j_per_kg[k] = enthalpy_j_per_kg;
        end.cell_density_kg_per_m3[k] = mean_state->density_kg_per_m3;
        end.edge_mass_flow_kg_per_s[k + 1] = outflow_kg_per_s;
        model.edge_enthalpy_j_per_kg[k + 1] =
            enthalpy_j_per_kg + ((0.5 * heat_w) / outflow_kg_per_s);
        const auto upper_edge = edge_state(k + 1);
        if (!upper_edge) {
            return std::unexpected(upper_edge.error());
        }

        // (15.12).
        const double mass_flux = (inflow_kg_per_s + outflow_kg_per_s) / (2.0 * area_m2);
        auto cell = evaluate_cell(model, k,
                                  CellMean{.pressure_pa = pressure_pa,
                                           .enthalpy_j_per_kg = enthalpy_j_per_kg,
                                           .state = *mean_state,
                                           .mass_flux_kg_per_m2_s = mass_flux},
                                  *lower_edge, *upper_edge, tally);
        if (!cell) {
            return std::unexpected(cell.error());
        }
        PressureDropTerms& terms = cell->pressure_drop;
        terms.acceleration_pa = momentum_flux(k + 1, *upper_edge) - momentum_flux(k, *lower_edge);
        terms.total_pa =
            terms.acceleration_pa + terms.gravity_pa + terms.friction_pa + terms.form_pa;
        const double start_mass_flux =
            (start.edge_mass_flow_kg_per_s[k] + start.edge_mass_flow_kg_per_s[k + 1]) /
            (2.0 * area_m2);
        step.inertia_pa += (model.height_m[k] * (mass_flux - start_mass_flux)) / step_s;
        drop_pa += terms.total_pa;
        solution.cells[k] = *cell;
        lower_edge = upper_edge;
    }

    solution.outlet_loss_pa =
        description.outlet_loss_coefficient * momentum_flux(cells, *lower_edge) / 2.0;
    drop_pa += solution.outlet_loss_pa + step.inertia_pa;
    solution.edge_enthalpy_j_per_kg = std::move(model.edge_enthalpy_j_per_kg);
    solution.edge_pressure_pa = end.edge_pressure_pa;
    solution.pressure_drop_pa = drop_pa;
    solution.inlet_pressure_pa = boundary.outlet_pressure_pa + drop_pa;
    solution.mass_flux_kg_per_m2_s = model.mass_flux_kg_per_m2_s;
    solution.out_of_range = tally.out_of_range;
    solution.two_phase_cells = tally.two_phase_cells;
    solution.nucleate_boiling_cells = tally.nucleate_boiling_cells;
    return step;
}

std::expected<CoolantState, ChannelError> coolant_state(double pressure_pa,
                                                        double enthalpy_j_per_kg) {
    const Site site{.is_cell = false, .index = 0, .elevation_m = 0.0};
    auto evaluated = evaluate_state(pressure_pa, enthalpy_j_per_kg, site);
    if (!evaluated) {
        return std::unexpected(evaluated.error());
    }
    return CoolantState{.temperature_k = evaluated->temperature_k,
                        .density_kg_per_m3 = evaluated->density_kg_per_m3,
                        .quality = evaluated->quality,
                        .two_phase = evaluated->two_phase};
}

} // namespace nts::th
