// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/fuel_rod.hpp"

#include "nts/common/invariant.hpp"
#include "nts/th/fuel_materials.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

// TM §14.8: Stefan–Boltzmann constant, W m⁻² K⁻⁴.
constexpr double stefan_boltzmann_w_per_m2_k4 = 5.670374419e-8;

// The gas-gap root is accepted at a bracket width of 1e-10 K, or once its ends are adjacent
// doubles (above 2^19 K their spacing exceeds 1e-10 K) (plan §3 2.3).
constexpr double gap_root_width_k = 1e-10;
// Passes of the fixed point of a gas gap in time: its error falls by two to ten in each.
constexpr std::size_t gap_fixed_point_limit = 100;
// Below this difference the secant heat capacity comes from Simpson's rule (TM §14.5).
constexpr double secant_min_difference_k = 0.1;

bool finite_positive(double x) {
    return std::isfinite(x) && (x > 0.0);
}

bool finite_non_negative(double x) {
    return std::isfinite(x) && (x >= 0.0);
}

FuelRodError invalid(std::string message) {
    return FuelRodError{.kind = FuelRodErrorKind::invalid_input, .message = std::move(message)};
}

// "quantity is value, expected expectation" for one input; the unit is part of the quantity.
FuelRodError invalid_value(std::string_view quantity, double value, std::string_view expectation) {
    return invalid(std::format("{} is {:.9g}, expected {}", quantity, value, expectation));
}

// Per-iteration conductances of the chain (TM §14.5–§14.8). link[p] joins chain nodes p and p+1,
// the pellet rings first, then the cladding rings; the gap joins nodes N_f − 1 and N_f.
struct ChainLinks {
    std::vector<double> link;
    double gap_conductance = 0.0;       // K_gap, TM Eq. (14.7)
    double inv_fuel_surface_half = 0.0; // 1/K_fs,½ = (R_f² − s_N) / (4π k_N R_f²)
    double inv_clad_inner_half = 0.0;   // 1/K_ci,½ = ln(r_c1/R_ci) / (2π k_c1)
    double wall_conductance = 0.0;      // K_w, TM Eq. (14.8)
    double h_gap = 0.0;
    std::size_t gap_bisections = 0; // bisections of the gas-gap root in this iterate
};

// Gap heat and the surface temperatures derived from it (TM §14.9).
struct GapState {
    double linear_heat_w_per_m = 0.0; // q′_gap
    double fuel_surface_k = 0.0;      // T_fs
    double clad_inner_k = 0.0;        // T_ci
};

// The gap conductance of an iterate and the bisections of its gas-gap root (0 for a constant gap).
struct GapConductance {
    double h_gap = 0.0;
    std::size_t bisections = 0;
};

// Rings whose correlation was evaluated at a bound in one property evaluation.
struct PropertyCounts {
    std::size_t uo2_clamped = 0;
    std::size_t zircaloy_clamped = 0;
};

std::optional<FuelRodError> check_solve_inputs(const FuelRodDescription& rod,
                                               const FuelRodBoundary& boundary,
                                               const FuelRodSolveOptions& options) {
    if (!finite_non_negative(boundary.linear_power_w_per_m)) {
        return invalid_value("linear power (W/m)", boundary.linear_power_w_per_m,
                             "finite and >= 0");
    }
    if (!finite_positive(boundary.bulk_temperature_k)) {
        return invalid_value("bulk temperature (K)", boundary.bulk_temperature_k, "finite and > 0");
    }
    if (!finite_positive(boundary.wall_htc_w_per_m2_k)) {
        return invalid_value("wall heat transfer coefficient (W m^-2 K^-1)",
                             boundary.wall_htc_w_per_m2_k, "finite and > 0");
    }
    if (!finite_positive(options.temperature_tolerance_k)) {
        return invalid_value("temperature tolerance (K)", options.temperature_tolerance_k,
                             "finite and > 0");
    }
    if (options.max_iterations == 0) {
        return invalid(
            std::format("iteration cap is {}, expected at least 1", options.max_iterations));
    }
    if (!std::isfinite(options.doppler_weight) || (options.doppler_weight < 0.0) ||
        (options.doppler_weight > 1.0)) {
        return invalid_value("Doppler weight (-)", options.doppler_weight, "in [0, 1]");
    }
    if ((rod.fuel_model == FuelConductivityModel::constant) &&
        !finite_positive(rod.fuel_conductivity_w_per_m_k)) {
        return invalid_value("fuel conductivity (W m^-1 K^-1)", rod.fuel_conductivity_w_per_m_k,
                             "finite and > 0");
    }
    if ((rod.clad_model == CladConductivityModel::constant) &&
        !finite_positive(rod.clad_conductivity_w_per_m_k)) {
        return invalid_value("cladding conductivity (W m^-1 K^-1)", rod.clad_conductivity_w_per_m_k,
                             "finite and > 0");
    }
    if ((rod.gap_model == GapModel::constant) && !finite_positive(rod.gap_conductance_w_per_m2_k)) {
        return invalid_value("gap conductance (W m^-2 K^-1)", rod.gap_conductance_w_per_m2_k,
                             "finite and > 0");
    }
    return std::nullopt;
}

// Start temperatures, N_f pellet rings then N_c cladding rings; empty means T_b everywhere (plan
// §3 2.3).
std::expected<std::vector<double>, FuelRodError> start_profile(const FuelRodSolveOptions& options,
                                                               std::size_t n_f, std::size_t n,
                                                               double bulk_temperature_k) {
    if (options.start_temperatures_k.empty()) {
        return std::vector<double>(n, bulk_temperature_k);
    }
    if (options.start_temperatures_k.size() != n) {
        return std::unexpected(
            invalid(std::format("start temperatures hold {} values, expected N_f + N_c = {}",
                                options.start_temperatures_k.size(), n)));
    }
    for (std::size_t p = 0; p < n; ++p) {
        const double t = options.start_temperatures_k[p];
        if (!finite_positive(t)) {
            const std::string label = (p < n_f) ? std::format("pellet ring {}", p + 1)
                                                : std::format("cladding ring {}", p - n_f + 1);
            return std::unexpected(
                invalid_value("start temperature of " + label + " (K)", t, "finite and > 0"));
        }
    }
    return options.start_temperatures_k;
}

// Ring sources per unit length, q′ A_i / (π R_f²) with A_i = π (s_{i+½} − s_{i−½}) (TM §14.2).
std::vector<double> ring_sources(const RodMesh& mesh, double linear_power_w_per_m) {
    const double r_f2 = mesh.pellet_edge_s_m2.back();
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    std::vector<double> source(n_f + mesh.clad_node_radius_m.size(), 0.0);
    for (std::size_t p = 0; p < n_f; ++p) {
        const double ring_area_s = mesh.pellet_edge_s_m2[p + 1] - mesh.pellet_edge_s_m2[p];
        source[p] = (linear_power_w_per_m * ring_area_s) / r_f2;
    }
    return source;
}

// Conductivities at the given temperatures (TM §14.7 for UO₂, MATPRO-11 for Zircaloy).
std::expected<PropertyCounts, FuelRodError>
evaluate_conductivities(const FuelRodDescription& rod, std::span<const double> temperature_k,
                        std::span<double> k) {
    PropertyCounts counts;
    const std::size_t n_f = rod.pellet_rings;
    for (std::size_t p = 0; p < n_f; ++p) {
        if (rod.fuel_model == FuelConductivityModel::fink) {
            const auto uo2 = uo2_conductivity(temperature_k[p], rod.porosity);
            if (!uo2) {
                return std::unexpected(uo2.error());
            }
            k[p] = uo2->conductivity_w_per_m_k;
            counts.uo2_clamped += uo2->clamped ? 1U : 0U;
        } else if (rod.fuel_model == FuelConductivityModel::neacrp) {
            const ConductivityResult uo2 = neacrp_uo2_conductivity(temperature_k[p]);
            k[p] = uo2.conductivity_w_per_m_k;
            counts.uo2_clamped += uo2.clamped ? 1U : 0U;
        } else {
            k[p] = rod.fuel_conductivity_w_per_m_k;
        }
    }
    for (std::size_t c = 0; c < rod.clad_rings; ++c) {
        if (rod.clad_model == CladConductivityModel::matpro) {
            const ConductivityResult zircaloy = zircaloy_conductivity(temperature_k[n_f + c]);
            k[n_f + c] = zircaloy.conductivity_w_per_m_k;
            counts.zircaloy_clamped += zircaloy.clamped ? 1U : 0U;
        } else {
            k[n_f + c] = rod.clad_conductivity_w_per_m_k;
        }
    }
    return counts;
}

// Pellet links K_{i+½} = 4π s_{i+½} / [(s_{i+½} − s_i)/k_i + (s_{i+1} − s_{i+½})/k_{i+1}] (TM
// Eq. (14.5), harmonic mean of k inside the bracket).
void pellet_links(const RodMesh& mesh, std::span<const double> k, std::span<double> link) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    for (std::size_t p = 0; p + 1 < n_f; ++p) {
        const double s_edge = mesh.pellet_edge_s_m2[p + 1];
        const double s_a = mesh.pellet_node_s_m2[p];
        const double s_b = mesh.pellet_node_s_m2[p + 1];
        const double resistance = ((s_edge - s_a) / k[p]) + ((s_b - s_edge) / k[p + 1]);
        link[p] = (4.0 * std::numbers::pi * s_edge) / resistance;
    }
}

// Cladding links 1/K = ln(r_e/r_c,j)/(2π k_c,j) + ln(r_c,j+1/r_e)/(2π k_c,j+1) (TM Eq. (14.6)).
void clad_links(const RodMesh& mesh, std::span<const double> k, std::span<double> link) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    const std::size_t n_c = mesh.clad_node_radius_m.size();
    for (std::size_t c = 0; c + 1 < n_c; ++c) {
        const double r_e = mesh.clad_edge_radius_m[c + 1];
        const double inv =
            (std::log(r_e / mesh.clad_node_radius_m[c]) / (2.0 * std::numbers::pi * k[n_f + c])) +
            (std::log(mesh.clad_node_radius_m[c + 1] / r_e) /
             (2.0 * std::numbers::pi * k[n_f + c + 1]));
        link[n_f + c] = 1.0 / inv;
    }
}

// Wall conductance K_w (TM Eq. (14.8)): cladding outer half-ring and the film at R_co.
double wall_conductance(const RodMesh& mesh, double wall_htc_w_per_m2_k,
                        std::span<const double> k) {
    const std::size_t n = k.size();
    const double r_co = mesh.clad_edge_radius_m.back();
    const double inv_wall =
        (std::log(r_co / mesh.clad_node_radius_m.back()) / (2.0 * std::numbers::pi * k[n - 1])) +
        (1.0 / (2.0 * std::numbers::pi * r_co * wall_htc_w_per_m2_k));
    return 1.0 / inv_wall;
}

// The resistances of the gap's two half-rings, which do not depend on h_gap (TM Eq. (14.7)).
void set_gap_resistances(const RodMesh& mesh, const FuelRodDescription& rod,
                         std::span<const double> k, ChainLinks& links) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    const double r_f2 = mesh.pellet_edge_s_m2.back();
    const double s_last = mesh.pellet_node_s_m2[n_f - 1];
    links.inv_fuel_surface_half = (r_f2 - s_last) / (4.0 * std::numbers::pi * k[n_f - 1] * r_f2);
    links.inv_clad_inner_half = std::log(mesh.clad_node_radius_m[0] / rod.clad_inner_radius_m) /
                                (2.0 * std::numbers::pi * k[n_f]);
}

// Gap link K_gap (TM Eq. (14.7)) from h_gap: the gap film at R_f is in series with the half-rings.
void set_gap_link(const RodMesh& mesh, const FuelRodDescription& rod, double h_gap,
                  ChainLinks& links) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    const double inv_gap_film = 1.0 / (2.0 * std::numbers::pi * rod.pellet_radius_m * h_gap);
    links.gap_conductance =
        1.0 / (links.inv_fuel_surface_half + inv_gap_film + links.inv_clad_inner_half);
    links.link[n_f - 1] = links.gap_conductance;
    links.h_gap = h_gap;
}

// g(T_fs) = (T_fs − T_ci) h_gap(T_fs, T_ci) − q′/(2π R_f) (plan §3 2.3): zero at the steady gap.
std::expected<double, FuelRodError> gap_residual(const GasGap& gas, double t_fs, double t_ci,
                                                 double target) {
    const auto h = gas_gap_conductance_w_per_m2_k(gas, t_fs, t_ci);
    if (!h) {
        return std::unexpected(h.error());
    }
    return ((t_fs - t_ci) * *h) - target;
}

// T_ci from the wall and the cladding links alone (plan §3 2.3, TM §14.9): at steady state the
// heat q′ leaves through the wall and every cladding link, and crosses the inner half-ring.
double clad_inner_from_wall(const ChainLinks& links, std::size_t n_f, double linear_heat_w_per_m,
                            double bulk_temperature_k) {
    const std::size_t n = links.link.size() + 1;
    double t = bulk_temperature_k + (linear_heat_w_per_m / links.wall_conductance);
    for (std::size_t p = n - 1; p > n_f; --p) {
        t += linear_heat_w_per_m / links.link[p - 1];
    }
    return t + (linear_heat_w_per_m * links.inv_clad_inner_half);
}

// Every conductance but the gap's.
void set_solid_links(const RodMesh& mesh, const FuelRodDescription& rod, double wall_htc_w_per_m2_k,
                     std::span<const double> k, ChainLinks& links) {
    pellet_links(mesh, k, links.link);
    clad_links(mesh, k, links.link);
    links.wall_conductance = wall_conductance(mesh, wall_htc_w_per_m2_k, k);
    set_gap_resistances(mesh, rod, k, links);
}

// The gas-gap root of plan §3 2.3: T_fs by bisection of g on [T_ci, T_ci + w], w = q′/(2π R_f
// h(T_ci, T_ci)) doubled until g ≥ 0, to a bracket width ≤ 1e-10 K; h_gap at the root.
std::expected<GapConductance, FuelRodError> gas_gap_root(const FuelRodDescription& rod,
                                                         const RodMesh& mesh,
                                                         const FuelRodBoundary& boundary,
                                                         const ChainLinks& links) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    const double t_ci = clad_inner_from_wall(links, n_f, boundary.linear_power_w_per_m,
                                             boundary.bulk_temperature_k);
    const double target =
        boundary.linear_power_w_per_m / (2.0 * std::numbers::pi * rod.pellet_radius_m);

    const auto h_start = gas_gap_conductance_w_per_m2_k(rod.gas, t_ci, t_ci);
    if (!h_start) {
        return std::unexpected(h_start.error());
    }
    double width = target / *h_start;
    auto g = gap_residual(rod.gas, t_ci + width, t_ci, target);
    while (g && (*g < 0.0)) {
        width *= 2.0;
        g = gap_residual(rod.gas, t_ci + width, t_ci, target);
    }
    if (!g) {
        return std::unexpected(g.error());
    }

    double lo = t_ci;
    double hi = t_ci + width;
    std::size_t bisections = 0;
    while ((hi - lo) > gap_root_width_k) {
        const double mid = 0.5 * (lo + hi);
        if ((mid <= lo) || (mid >= hi)) {
            break;
        }
        const auto g_mid = gap_residual(rod.gas, mid, t_ci, target);
        if (!g_mid) {
            return std::unexpected(g_mid.error());
        }
        if (*g_mid >= 0.0) {
            hi = mid;
        } else {
            lo = mid;
        }
        ++bisections;
    }

    const auto h = gas_gap_conductance_w_per_m2_k(rod.gas, 0.5 * (lo + hi), t_ci);
    if (!h) {
        return std::unexpected(h.error());
    }
    return GapConductance{.h_gap = *h, .bisections = bisections};
}

std::expected<GapConductance, FuelRodError> gap_conductance_for(const FuelRodDescription& rod,
                                                                const RodMesh& mesh,
                                                                const FuelRodBoundary& boundary,
                                                                const ChainLinks& links) {
    if (rod.gap_model == GapModel::constant) {
        return GapConductance{.h_gap = rod.gap_conductance_w_per_m2_k, .bisections = 0};
    }
    return gas_gap_root(rod, mesh, boundary, links);
}

// The gap conductance at the surface temperatures that two ring temperatures and the gap's own heat
// flow give (TM §14.5): a fixed point, since h_gap depends weakly on the surface temperatures.
std::expected<double, FuelRodError> gap_conductance_between(const FuelRodDescription& rod,
                                                            const ChainLinks& links,
                                                            double t_pellet_last,
                                                            double t_clad_first) {
    if (rod.gap_model == GapModel::constant) {
        return rod.gap_conductance_w_per_m2_k;
    }
    double t_fs = t_pellet_last;
    double t_ci = t_clad_first;
    for (std::size_t pass = 0; pass < gap_fixed_point_limit; ++pass) {
        const auto h = gas_gap_conductance_w_per_m2_k(rod.gas, t_fs, t_ci);
        if (!h) {
            return std::unexpected(h.error());
        }
        const double film = 1.0 / (2.0 * std::numbers::pi * rod.pellet_radius_m * *h);
        const double heat = (t_pellet_last - t_clad_first) /
                            (links.inv_fuel_surface_half + film + links.inv_clad_inner_half);
        const double next_fs = t_pellet_last - (heat * links.inv_fuel_surface_half);
        const double next_ci = t_clad_first + (heat * links.inv_clad_inner_half);
        const double change = std::max(std::abs(next_fs - t_fs), std::abs(next_ci - t_ci));
        t_fs = next_fs;
        t_ci = next_ci;
        if (change <= gap_root_width_k) {
            return gas_gap_conductance_w_per_m2_k(rod.gas, t_fs, t_ci);
        }
    }
    return std::unexpected(FuelRodError{
        .kind = FuelRodErrorKind::not_converged,
        .message = std::format("gap surface temperatures did not converge in {} passes",
                               gap_fixed_point_limit),
    });
}

// All conductances of one iterate, from the conductivities at the previous temperatures.
std::expected<void, FuelRodError> set_chain_links(const RodMesh& mesh,
                                                  const FuelRodDescription& rod,
                                                  const FuelRodBoundary& boundary,
                                                  std::span<const double> k, ChainLinks& links) {
    set_solid_links(mesh, rod, boundary.wall_htc_w_per_m2_k, k, links);
    const auto gap = gap_conductance_for(rod, mesh, boundary, links);
    if (!gap) {
        return std::unexpected(gap.error());
    }
    set_gap_link(mesh, rod, gap->h_gap, links);
    links.gap_bisections = gap->bisections;
    return {};
}

// The storage term of a time step (TM Eq. (14.11)): C/Δt per ring, and the weight θ of the
// conductances. A steady solve has no storage and the weight 1.
struct StorageTerm {
    std::span<const double> capacity_w_per_m_k;
    double weight = 1.0;
};

// Thomas solve of the balance of the chain (TM §14.4): C T = θ Σ K (T_nb − T) + source, with the
// last node coupled to the bulk through the wall conductance. cprime is scratch of length n.
void solve_chain(const ChainLinks& links, double bulk_temperature_k, std::span<const double> source,
                 const StorageTerm& storage, std::span<double> cprime, std::span<double> x) {
    const double wall_conductance_w_per_m = storage.weight * links.wall_conductance;
    const std::size_t n = x.size();
    for (std::size_t p = 0; p < n; ++p) {
        const bool last = (p + 1 == n);
        const double lower_k = (p > 0) ? storage.weight * links.link[p - 1] : 0.0;
        const double upper_k = last ? 0.0 : storage.weight * links.link[p];
        const double diagonal =
            lower_k + upper_k + (last ? wall_conductance_w_per_m : 0.0) +
            (storage.capacity_w_per_m_k.empty() ? 0.0 : storage.capacity_w_per_m_k[p]);
        const double rhs =
            source[p] + (last ? (wall_conductance_w_per_m * bulk_temperature_k) : 0.0);
        if (p == 0) {
            cprime[0] = upper_k / diagonal;
            x[0] = rhs / diagonal;
        } else {
            const double denominator = diagonal - (lower_k * cprime[p - 1]);
            cprime[p] = upper_k / denominator;
            x[p] = (rhs + (lower_k * x[p - 1])) / denominator;
        }
    }
    for (std::size_t p = n - 1; p-- > 0;) {
        x[p] += cprime[p] * x[p + 1];
    }
}

GapState gap_state(const ChainLinks& links, double t_pellet_last, double t_clad_first) {
    const double heat = links.gap_conductance * (t_pellet_last - t_clad_first);
    return GapState{
        .linear_heat_w_per_m = heat,
        .fuel_surface_k = t_pellet_last - (heat * links.inv_fuel_surface_half),
        .clad_inner_k = t_clad_first + (heat * links.inv_clad_inner_half),
    };
}

double max_change(std::span<const double> previous, std::span<const double> next) {
    double change = 0.0;
    for (std::size_t p = 0; p < next.size(); ++p) {
        change = std::max(change, std::abs(next[p] - previous[p]));
    }
    return change;
}

FuelRodSolution make_solution(const RodMesh& mesh, const FuelRodBoundary& boundary,
                              const FuelRodSolveOptions& options,
                              std::span<const double> temperature, std::span<const double> k,
                              const ChainLinks& links, const GapState& gap,
                              const PropertyCounts& counts, std::size_t iteration, double change) {
    const std::size_t n_f = mesh.pellet_node_s_m2.size();
    const std::size_t n = temperature.size();
    const double r_f2 = mesh.pellet_edge_s_m2.back();

    // Centreline from the first ring (TM Eq. (14.9)): T_cl = T_1 + H_1 s_1 / (4 k_1 A_1), with
    // H_1 = K_{3/2}(T_1 − T_2), or the gap heat for a single ring, and A_1 = π R_f² / N_f.
    const double h_1 =
        (n_f > 1) ? (links.link[0] * (temperature[0] - temperature[1])) : gap.linear_heat_w_per_m;
    const double a_1 = (std::numbers::pi * r_f2) / static_cast<double>(n_f);
    const double t_cl = temperature[0] + ((h_1 * mesh.pellet_node_s_m2[0]) / (4.0 * k[0] * a_1));

    double pellet_sum = 0.0;
    for (std::size_t p = 0; p < n_f; ++p) {
        pellet_sum += temperature[p];
    }

    const double r_co = mesh.clad_edge_radius_m.back();
    const double wall_linear_heat =
        links.wall_conductance * (temperature[n - 1] - boundary.bulk_temperature_k);
    const double wall_flux = wall_linear_heat / (2.0 * std::numbers::pi * r_co);
    const double t_co = boundary.bulk_temperature_k + (wall_flux / boundary.wall_htc_w_per_m2_k);

    FuelRodSolution solution;
    solution.pellet_temperature_k.assign(temperature.begin(),
                                         temperature.begin() + static_cast<std::ptrdiff_t>(n_f));
    solution.clad_temperature_k.assign(temperature.begin() + static_cast<std::ptrdiff_t>(n_f),
                                       temperature.end());
    solution.centreline_temperature_k = t_cl;
    solution.pellet_surface_temperature_k = gap.fuel_surface_k;
    solution.clad_inner_temperature_k = gap.clad_inner_k;
    solution.clad_outer_temperature_k = t_co;
    solution.pellet_average_temperature_k = pellet_sum / static_cast<double>(n_f);
    solution.doppler_temperature_k =
        (options.doppler_weight * t_cl) + ((1.0 - options.doppler_weight) * gap.fuel_surface_k);
    solution.gap_linear_heat_w_per_m = gap.linear_heat_w_per_m;
    solution.wall_linear_heat_w_per_m = wall_linear_heat;
    solution.wall_heat_flux_w_per_m2 = wall_flux;
    solution.gap_conductance_w_per_m2_k = links.h_gap;
    solution.gap_bisections = links.gap_bisections;
    solution.iterations = iteration;
    solution.last_temperature_change_k = change;
    solution.uo2_clamped_rings = counts.uo2_clamped;
    solution.zircaloy_clamped_rings = counts.zircaloy_clamped;
    return solution;
}

// ρ c_p and H of every ring.
struct RingHeat {
    std::vector<double> heat_capacity_j_per_m3_k;
    std::vector<double> enthalpy_j_per_m3;
    std::size_t clamped = 0;
};

void evaluate_heat(const FuelRodDescription& rod, const RodHeatCapacity& model,
                   std::span<const double> temperature_k, RingHeat& heat) {
    heat.heat_capacity_j_per_m3_k.resize(temperature_k.size());
    heat.enthalpy_j_per_m3.resize(temperature_k.size());
    heat.clamped = 0;
    const auto constant = [](double heat_capacity, double t) {
        return HeatCapacityResult{.heat_capacity_j_per_m3_k = heat_capacity,
                                  .enthalpy_j_per_m3 = heat_capacity * t,
                                  .clamped = false};
    };
    for (std::size_t p = 0; p < temperature_k.size(); ++p) {
        const double t = temperature_k[p];
        HeatCapacityResult ring;
        if (p < rod.pellet_rings) {
            switch (model.fuel_model) {
            case FuelHeatCapacityModel::constant:
                ring = constant(model.fuel_j_per_m3_k, t);
                break;
            case FuelHeatCapacityModel::matpro:
                ring = uo2_heat_capacity(t, rod.porosity);
                break;
            case FuelHeatCapacityModel::neacrp:
                ring = neacrp_uo2_heat_capacity(t, rod.porosity);
                break;
            }
        } else {
            ring = (model.clad_model == CladHeatCapacityModel::kelly)
                       ? zircaloy_heat_capacity(t)
                       : constant(model.clad_j_per_m3_k, t);
        }
        heat.heat_capacity_j_per_m3_k[p] = ring.heat_capacity_j_per_m3_k;
        heat.enthalpy_j_per_m3[p] = ring.enthalpy_j_per_m3;
        heat.clamped += ring.clamped ? 1U : 0U;
    }
}

// Ring areas, m² (TM §14.3): all pellet rings are equal, and all cladding rings.
std::vector<double> ring_areas(const FuelRodDescription& rod) {
    const double r_ci2 = rod.clad_inner_radius_m * rod.clad_inner_radius_m;
    const double r_co2 = rod.clad_outer_radius_m * rod.clad_outer_radius_m;
    std::vector<double> area(rod.pellet_rings + rod.clad_rings,
                             (std::numbers::pi * (r_co2 - r_ci2)) /
                                 static_cast<double>(rod.clad_rings));
    std::fill_n(area.begin(), rod.pellet_rings,
                (std::numbers::pi * rod.pellet_radius_m * rod.pellet_radius_m) /
                    static_cast<double>(rod.pellet_rings));
    return area;
}

// One ring at the start of a step, at the latest iterate and at their mean temperature.
struct RingStep {
    double temperature_change_k = 0.0;
    double enthalpy_change_j_per_m3 = 0.0;
    double start_heat_capacity = 0.0; // J m⁻³ K⁻¹, as the two below
    double mean_heat_capacity = 0.0;
    double latest_heat_capacity = 0.0;
};

// The secant capacity (TM §14.5): the enthalpy change over the temperature change, or its integral
// by Simpson's rule when the temperatures are too close for the difference.
double secant_heat_capacity(const RingStep& ring) {
    if (std::abs(ring.temperature_change_k) >= secant_min_difference_k) {
        return ring.enthalpy_change_j_per_m3 / ring.temperature_change_k;
    }
    return (ring.start_heat_capacity + (4.0 * ring.mean_heat_capacity) +
            ring.latest_heat_capacity) /
           6.0;
}

std::optional<FuelRodError> check_step_inputs(const FuelRodDescription& rod,
                                              const RodHeatCapacity& heat_capacity,
                                              const FuelRodStep& step,
                                              const FuelRodSolveOptions& options) {
    if (!finite_positive(step.step_s)) {
        return invalid_value("time step (s)", step.step_s, "finite and > 0");
    }
    if (!std::isfinite(step.theta) || (step.theta < 0.5) || (step.theta > 1.0)) {
        return invalid_value("theta of the rod (-)", step.theta, "in [0.5, 1]");
    }
    if (step.theta < 1.0) {
        if (!finite_positive(step.start_bulk_temperature_k)) {
            return invalid_value("bulk temperature at the start (K)", step.start_bulk_temperature_k,
                                 "finite and > 0");
        }
        if (!finite_positive(step.start_wall_htc_w_per_m2_k)) {
            return invalid_value("wall heat transfer coefficient at the start (W m^-2 K^-1)",
                                 step.start_wall_htc_w_per_m2_k, "finite and > 0");
        }
    }
    if ((heat_capacity.fuel_model == FuelHeatCapacityModel::constant) &&
        !finite_positive(heat_capacity.fuel_j_per_m3_k)) {
        return invalid_value("fuel heat capacity (J m^-3 K^-1)", heat_capacity.fuel_j_per_m3_k,
                             "finite and > 0");
    }
    if ((heat_capacity.clad_model == CladHeatCapacityModel::constant) &&
        !finite_positive(heat_capacity.clad_j_per_m3_k)) {
        return invalid_value("cladding heat capacity (J m^-3 K^-1)", heat_capacity.clad_j_per_m3_k,
                             "finite and > 0");
    }
    if ((heat_capacity.fuel_model != FuelHeatCapacityModel::constant) &&
        (!std::isfinite(rod.porosity) || (rod.porosity < 0.0) ||
         (rod.porosity >= uo2_max_porosity))) {
        return invalid_value("UO2 porosity (-)", rod.porosity, "in [0, 0.4)");
    }
    if (options.start_temperatures_k.empty()) {
        return invalid("a time step needs the ring temperatures at its start");
    }
    return std::nullopt;
}

// Every conductance at given ring temperatures, the gap's from its own heat flow.
std::expected<PropertyCounts, FuelRodError>
links_at(const RodMesh& mesh, const FuelRodDescription& rod, double wall_htc_w_per_m2_k,
         std::span<const double> temperature_k, std::span<double> k, ChainLinks& links) {
    const auto counts = evaluate_conductivities(rod, temperature_k, k);
    if (!counts) {
        return std::unexpected(counts.error());
    }
    set_solid_links(mesh, rod, wall_htc_w_per_m2_k, k, links);
    const std::size_t n_f = rod.pellet_rings;
    const auto h = gap_conductance_between(rod, links, temperature_k[n_f - 1], temperature_k[n_f]);
    if (!h) {
        return std::unexpected(h.error());
    }
    set_gap_link(mesh, rod, *h, links);
    return *counts;
}

// The heat conducted into every ring, W m⁻¹: the right-hand side of TM Eq. (14.4) without its
// source.
void add_conduction(const ChainLinks& links, double bulk_temperature_k,
                    std::span<const double> temperature_k, double weight, std::span<double> into) {
    for (std::size_t p = 0; p + 1 < temperature_k.size(); ++p) {
        const double heat = weight * links.link[p] * (temperature_k[p] - temperature_k[p + 1]);
        into[p] -= heat;
        into[p + 1] += heat;
    }
    into.back() -= weight * links.wall_conductance * (temperature_k.back() - bulk_temperature_k);
}

} // namespace

std::expected<RodMesh, FuelRodError> rod_mesh(const FuelRodDescription& rod) {
    if (!finite_positive(rod.pellet_radius_m)) {
        return std::unexpected(
            invalid_value("pellet radius (m)", rod.pellet_radius_m, "finite and > 0"));
    }
    if (!finite_positive(rod.clad_inner_radius_m)) {
        return std::unexpected(
            invalid_value("clad inner radius (m)", rod.clad_inner_radius_m, "finite and > 0"));
    }
    if (!finite_positive(rod.clad_outer_radius_m)) {
        return std::unexpected(
            invalid_value("clad outer radius (m)", rod.clad_outer_radius_m, "finite and > 0"));
    }
    if (rod.clad_inner_radius_m < rod.pellet_radius_m) {
        return std::unexpected(invalid(std::format(
            "clad inner radius is {:.9g} m, expected at least the pellet radius {:.9g} m",
            rod.clad_inner_radius_m, rod.pellet_radius_m)));
    }
    if (rod.clad_outer_radius_m <= rod.clad_inner_radius_m) {
        return std::unexpected(invalid(std::format(
            "clad outer radius is {:.9g} m, expected above the clad inner radius {:.9g} m",
            rod.clad_outer_radius_m, rod.clad_inner_radius_m)));
    }
    if (rod.pellet_rings == 0) {
        return std::unexpected(invalid("pellet ring count is 0, expected at least 1"));
    }
    if (rod.clad_rings == 0) {
        return std::unexpected(invalid("cladding ring count is 0, expected at least 1"));
    }

    const std::size_t n_f = rod.pellet_rings;
    const std::size_t n_c = rod.clad_rings;
    const double r_f2 = rod.pellet_radius_m * rod.pellet_radius_m;
    const double r_ci2 = rod.clad_inner_radius_m * rod.clad_inner_radius_m;
    const double r_co2 = rod.clad_outer_radius_m * rod.clad_outer_radius_m;

    RodMesh mesh;
    mesh.pellet_edge_s_m2.resize(n_f + 1);
    mesh.pellet_node_s_m2.resize(n_f);
    for (std::size_t i = 0; i < n_f; ++i) {
        // s_{i+½} = i R_f² / N_f for the edge after i rings (TM §14.3).
        mesh.pellet_edge_s_m2[i] = (static_cast<double>(i) * r_f2) / static_cast<double>(n_f);
    }
    mesh.pellet_edge_s_m2[n_f] = r_f2;
    for (std::size_t i = 0; i < n_f; ++i) {
        mesh.pellet_node_s_m2[i] = 0.5 * (mesh.pellet_edge_s_m2[i] + mesh.pellet_edge_s_m2[i + 1]);
    }

    // Cladding: equal-area rings between R_ci² and R_co² (TM §14.3).
    mesh.clad_edge_radius_m.resize(n_c + 1);
    mesh.clad_node_radius_m.resize(n_c);
    std::vector<double> clad_edge_s(n_c + 1);
    for (std::size_t j = 0; j <= n_c; ++j) {
        clad_edge_s[j] =
            r_ci2 + ((static_cast<double>(j) * (r_co2 - r_ci2)) / static_cast<double>(n_c));
        mesh.clad_edge_radius_m[j] = std::sqrt(clad_edge_s[j]);
    }
    mesh.clad_edge_radius_m.front() = rod.clad_inner_radius_m;
    mesh.clad_edge_radius_m.back() = rod.clad_outer_radius_m;
    for (std::size_t j = 0; j < n_c; ++j) {
        mesh.clad_node_radius_m[j] = std::sqrt(0.5 * (clad_edge_s[j] + clad_edge_s[j + 1]));
    }
    return mesh;
}

std::expected<PowerSplit, FuelRodError> split_node_power(const NodePower& node) {
    if (!finite_non_negative(node.node_power_w)) {
        return std::unexpected(
            invalid_value("node power (W)", node.node_power_w, "finite and >= 0"));
    }
    if (!std::isfinite(node.direct_heating_fraction) || (node.direct_heating_fraction < 0.0) ||
        (node.direct_heating_fraction >= 1.0)) {
        return std::unexpected(invalid_value("direct heating fraction (-)",
                                             node.direct_heating_fraction, "in [0, 1)"));
    }
    if (node.fuel_rod_count == 0) {
        return std::unexpected(invalid("fuel rod count is 0, expected at least 1"));
    }
    if (!finite_positive(node.node_height_m)) {
        return std::unexpected(
            invalid_value("node height (m)", node.node_height_m, "finite and > 0"));
    }
    const double fraction = node.direct_heating_fraction;
    const auto rods = static_cast<double>(node.fuel_rod_count);
    return PowerSplit{
        .linear_power_w_per_m =
            ((1.0 - fraction) * node.node_power_w) / (rods * node.node_height_m),
        .direct_heat_w = fraction * node.node_power_w,
    };
}

std::expected<double, FuelRodError>
gas_gap_conductance_w_per_m2_k(const GasGap& gas, double fuel_surface_temperature_k,
                               double clad_inner_temperature_k) {
    NTS_ASSERT(finite_positive(fuel_surface_temperature_k) &&
                   finite_positive(clad_inner_temperature_k),
               "gap surface temperatures must be finite and positive");
    if (!finite_positive(gas.gap_width_m)) {
        return std::unexpected(invalid_value("gap width (m)", gas.gap_width_m, "finite and > 0"));
    }
    const auto emissivity_ok = [](double e) { return std::isfinite(e) && (e > 0.0) && (e <= 1.0); };
    if (!emissivity_ok(gas.fuel_emissivity)) {
        return std::unexpected(
            invalid_value("fuel emissivity (-)", gas.fuel_emissivity, "in (0, 1]"));
    }
    if (!emissivity_ok(gas.clad_emissivity)) {
        return std::unexpected(
            invalid_value("clad emissivity (-)", gas.clad_emissivity, "in (0, 1]"));
    }
    const double t_gap = 0.5 * (fuel_surface_temperature_k + clad_inner_temperature_k);
    const auto lambda = gas_mixture_conductivity_w_per_m_k(gas.mole_fraction, t_gap);
    if (!lambda) {
        return std::unexpected(lambda.error());
    }
    const double t_fs = fuel_surface_temperature_k;
    const double t_ci = clad_inner_temperature_k;
    const double radiation_denominator =
        (1.0 / gas.fuel_emissivity) + (1.0 / gas.clad_emissivity) - 1.0;
    const double radiation =
        (stefan_boltzmann_w_per_m2_k4 * ((t_fs * t_fs) + (t_ci * t_ci)) * (t_fs + t_ci)) /
        radiation_denominator;
    return (*lambda / gas.gap_width_m) + radiation;
}

std::expected<FuelRodSolution, FuelRodError> solve_fuel_rod(const FuelRodDescription& rod,
                                                            const FuelRodBoundary& boundary,
                                                            const FuelRodSolveOptions& options) {
    const auto mesh_or = rod_mesh(rod);
    if (!mesh_or) {
        return std::unexpected(mesh_or.error());
    }
    if (const auto error = check_solve_inputs(rod, boundary, options)) {
        return std::unexpected(*error);
    }
    const RodMesh& mesh = *mesh_or;
    const std::size_t n_f = rod.pellet_rings;
    const std::size_t n = n_f + rod.clad_rings;

    auto start = start_profile(options, n_f, n, boundary.bulk_temperature_k);
    if (!start) {
        return std::unexpected(start.error());
    }
    std::vector<double> prev = std::move(*start);
    std::vector<double> next(n);
    std::vector<double> k(n);
    std::vector<double> cprime(n);
    const std::vector<double> source = ring_sources(mesh, boundary.linear_power_w_per_m);
    ChainLinks links;
    links.link.assign(n - 1, 0.0);
    double change = 0.0;

    for (std::size_t iteration = 1; iteration <= options.max_iterations; ++iteration) {
        const auto counts = evaluate_conductivities(rod, prev, k);
        if (!counts) {
            return std::unexpected(counts.error());
        }
        const auto chain = set_chain_links(mesh, rod, boundary, k, links);
        if (!chain) {
            return std::unexpected(chain.error());
        }
        solve_chain(links, boundary.bulk_temperature_k, source, StorageTerm{}, cprime, next);

        change = max_change(prev, next);
        if (change <= options.temperature_tolerance_k) {
            const GapState gap = gap_state(links, next[n_f - 1], next[n_f]);
            return make_solution(mesh, boundary, options, next, k, links, gap, *counts, iteration,
                                 change);
        }
        std::swap(prev, next);
    }

    return std::unexpected(FuelRodError{
        .kind = FuelRodErrorKind::not_converged,
        .message = std::format("fuel rod did not converge in {} iterations; last change {:.9g} K",
                               options.max_iterations, change),
    });
}

std::expected<FuelRodStepSolution, FuelRodError>
advance_fuel_rod(const FuelRodDescription& rod, const RodHeatCapacity& heat_capacity,
                 const FuelRodStep& step, const FuelRodBoundary& boundary,
                 const FuelRodSolveOptions& options) {
    const auto mesh_or = rod_mesh(rod);
    if (!mesh_or) {
        return std::unexpected(mesh_or.error());
    }
    if (const auto error = check_solve_inputs(rod, boundary, options)) {
        return std::unexpected(*error);
    }
    if (const auto error = check_step_inputs(rod, heat_capacity, step, options)) {
        return std::unexpected(*error);
    }
    const RodMesh& mesh = *mesh_or;
    const std::size_t n_f = rod.pellet_rings;
    const std::size_t n = n_f + rod.clad_rings;
    const auto start_or = start_profile(options, n_f, n, boundary.bulk_temperature_k);
    if (!start_or) {
        return std::unexpected(start_or.error());
    }
    const std::vector<double>& start = *start_or;

    std::vector<double> k(n);
    ChainLinks links;
    links.link.assign(n - 1, 0.0);

    // What does not depend on the new temperatures: the source and the start's share of conduction.
    std::vector<double> known = ring_sources(mesh, boundary.linear_power_w_per_m);
    double start_wall_heat = 0.0;
    if (step.theta < 1.0) {
        const auto counts = links_at(mesh, rod, step.start_wall_htc_w_per_m2_k, start, k, links);
        if (!counts) {
            return std::unexpected(counts.error());
        }
        add_conduction(links, step.start_bulk_temperature_k, start, 1.0 - step.theta, known);
        start_wall_heat = links.wall_conductance * (start.back() - step.start_bulk_temperature_k);
    }

    const std::vector<double> area = ring_areas(rod);
    RingHeat start_heat;
    evaluate_heat(rod, heat_capacity, start, start_heat);
    RingHeat heat;
    RingHeat mean_heat;
    std::vector<double> prev = start;
    std::vector<double> next(n);
    std::vector<double> mean(n);
    std::vector<double> capacity(n);
    std::vector<double> source(n);
    std::vector<double> cprime(n);
    double change = 0.0;

    for (std::size_t iteration = 1; iteration <= options.max_iterations; ++iteration) {
        const auto counts = links_at(mesh, rod, boundary.wall_htc_w_per_m2_k, prev, k, links);
        if (!counts) {
            return std::unexpected(counts.error());
        }
        for (std::size_t p = 0; p < n; ++p) {
            mean[p] = 0.5 * (prev[p] + start[p]);
        }
        evaluate_heat(rod, heat_capacity, prev, heat);
        evaluate_heat(rod, heat_capacity, mean, mean_heat);
        for (std::size_t p = 0; p < n; ++p) {
            const double secant = secant_heat_capacity(RingStep{
                .temperature_change_k = prev[p] - start[p],
                .enthalpy_change_j_per_m3 =
                    heat.enthalpy_j_per_m3[p] - start_heat.enthalpy_j_per_m3[p],
                .start_heat_capacity = start_heat.heat_capacity_j_per_m3_k[p],
                .mean_heat_capacity = mean_heat.heat_capacity_j_per_m3_k[p],
                .latest_heat_capacity = heat.heat_capacity_j_per_m3_k[p],
            });
            capacity[p] = (secant * area[p]) / step.step_s;
            source[p] = known[p] + (capacity[p] * start[p]);
        }
        solve_chain(links, boundary.bulk_temperature_k, source,
                    StorageTerm{.capacity_w_per_m_k = capacity, .weight = step.theta}, cprime,
                    next);

        change = max_change(prev, next);
        if (change <= options.temperature_tolerance_k) {
            const GapState gap = gap_state(links, next[n_f - 1], next[n_f]);
            evaluate_heat(rod, heat_capacity, next, heat);
            FuelRodStepSolution solution;
            solution.end = make_solution(mesh, boundary, options, next, k, links, gap, *counts,
                                         iteration, change);
            solution.wall_linear_heat_w_per_m =
                (step.theta * solution.end.wall_linear_heat_w_per_m) +
                ((1.0 - step.theta) * start_wall_heat);
            for (std::size_t p = 0; p < n; ++p) {
                solution.stored_heat_change_j_per_m +=
                    area[p] * (heat.enthalpy_j_per_m3[p] - start_heat.enthalpy_j_per_m3[p]);
            }
            solution.heat_capacity_clamped_rings = heat.clamped;
            return solution;
        }
        std::swap(prev, next);
    }

    return std::unexpected(FuelRodError{
        .kind = FuelRodErrorKind::not_converged,
        .message =
            std::format("fuel rod step did not converge in {} iterations; last change {:.9g} K",
                        options.max_iterations, change),
    });
}

} // namespace nts::th
