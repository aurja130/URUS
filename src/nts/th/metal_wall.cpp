// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/metal_wall.hpp"

#include "nts/common/invariant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace nts::th {
namespace {

using Point = std::pair<double, double>; // temperature, value

// W/(m K) and J/(m^3 K).
constexpr std::array<Point, 3> steel_conductivity{{{373.0, 15.5}, {700.0, 21.0}, {1000.0, 26.3}}};
constexpr std::array<Point, 8> steel_heat_capacity{{{273.15, 3.474e6},
                                                    {366.50, 3.870e6},
                                                    {477.59, 4.114e6},
                                                    {588.59, 4.224e6},
                                                    {699.82, 4.290e6},
                                                    {810.93, 4.366e6},
                                                    {922.04, 4.474e6},
                                                    {1144.26, 4.721e6}}};
constexpr std::array<Point, 8> inconel_conductivity{{{366.5, 15.55},
                                                     {477.6, 17.29},
                                                     {588.7, 19.02},
                                                     {700.0, 20.79},
                                                     {810.9, 22.65},
                                                     {922.0, 24.65},
                                                     {1033.2, 26.72},
                                                     {1144.3, 28.64}}};
constexpr std::array<Point, 11> inconel_heat_capacity{{{293.0, 3.761e6},
                                                       {373.0, 3.926e6},
                                                       {473.0, 4.086e6},
                                                       {573.0, 4.201e6},
                                                       {673.0, 4.323e6},
                                                       {773.0, 4.443e6},
                                                       {873.0, 4.765e6},
                                                       {973.0, 4.877e6},
                                                       {1073.0, 4.980e6},
                                                       {1173.0, 5.089e6},
                                                       {1373.0, 5.304e6}}};

double interpolate(std::span<const Point> table, double temperature_k) {
    const auto above = std::ranges::upper_bound(table, temperature_k, {}, &Point::first);
    if (above == table.begin()) {
        return table.front().second;
    }
    if (above == table.end()) {
        return table.back().second;
    }
    const Point& low = *(above - 1);
    const double part = (temperature_k - low.first) / (above->first - low.first);
    return low.second + (part * (above->second - low.second));
}

// The conductances of a wall and what its layers hold, W/K; TM (17.2b).
struct Layers {
    std::vector<double> before; // G_{i-1/2}: towards the water
    std::vector<double> held;   // A d c_i / dt
};

Layers layers_of(const MetalWall& wall, std::span<const double> temperature_k, double step_s) {
    NTS_ASSERT(wall.layers > 0 && temperature_k.size() == wall.layers && step_s > 0.0,
               "a wall has a temperature per layer, and a time step a length");
    const double depth = wall.thickness_m / static_cast<double>(wall.layers);
    Layers layers;
    layers.before.reserve(wall.layers);
    layers.held.reserve(wall.layers);
    double resistance = 1.0 / wall.heat_transfer_coefficient_w_per_m2_k; // up to the last border
    for (const double temperature : temperature_k) {
        const WallProperties metal = wall_properties(wall.material, temperature);
        const double half = 0.5 * depth / metal.conductivity_w_per_m_k;
        layers.before.push_back(wall.area_m2 / (resistance + half));
        layers.held.push_back(wall.area_m2 * depth * metal.heat_capacity_j_per_m3_k / step_s);
        resistance = half;
    }
    return layers;
}

// What the wall from each layer inwards looks like from the layer's border: heat taken in =
// conductance (temperature of the layer before - rest temperature). Eliminated from the inside.
std::vector<WallExchange> inwards(const Layers& layers, std::span<const double> temperature_k) {
    std::vector<WallExchange> seen(temperature_k.size());
    WallExchange behind; // nothing passes the insulated side
    for (std::size_t i = temperature_k.size(); i-- > 0;) {
        const double held = layers.held[i];
        const double whole = held + behind.conductance_w_per_k;
        const double rest =
            ((held * temperature_k[i]) + (behind.conductance_w_per_k * behind.rest_temperature_k)) /
            whole;
        behind = {.conductance_w_per_k = layers.before[i] * whole / (layers.before[i] + whole),
                  .rest_temperature_k = rest};
        seen[i] = behind;
    }
    return seen;
}

// Heat into what lies beyond a border = conductance (temperature this side - rest - slope T_other).
struct Beyond {
    double conductance = 0.0;
    double rest = 0.0;
    double slope = 0.0;
};

// A dividing wall over a step: conductances from water to first layer, layer to layer and last
// layer to water, and what the layers hold, both W/K.
struct Division {
    std::vector<double> between; // one more than layers
    std::vector<double> held;
};

Division division_of(const DividingWall& wall, std::span<const double> temperature_k,
                     double step_s) {
    Layers layers = layers_of(wall.metal, temperature_k, step_s);
    const double depth = wall.metal.thickness_m / static_cast<double>(wall.metal.layers);
    const double conductivity =
        wall_properties(wall.metal.material, temperature_k.back()).conductivity_w_per_m_k;
    layers.before.push_back(
        wall.metal.area_m2 /
        ((0.5 * depth / conductivity) + (1.0 / wall.far_heat_transfer_coefficient_w_per_m2_k)));
    return {.between = std::move(layers.before), .held = std::move(layers.held)};
}

// From each border on what lies beyond it, eliminated from the far water.
std::vector<Beyond> beyond(const Division& wall, std::span<const double> temperature_k) {
    std::vector<Beyond> seen(temperature_k.size());
    Beyond behind{.conductance = wall.between.back(), .rest = 0.0, .slope = 1.0};
    for (std::size_t i = temperature_k.size(); i-- > 0;) {
        const double whole = wall.held[i] + behind.conductance;
        behind = {.conductance = wall.between[i] * whole / (wall.between[i] + whole),
                  .rest = ((wall.held[i] * temperature_k[i]) + (behind.conductance * behind.rest)) /
                          whole,
                  .slope = behind.conductance * behind.slope / whole};
        seen[i] = behind;
    }
    return seen;
}

SideExchange side_of(const Beyond& seen) {
    return {.conductance_w_per_k = seen.conductance,
            .rest_temperature_k = seen.rest,
            .by_other = seen.slope};
}

} // namespace

WallProperties wall_properties(WallMaterial material, double temperature_k) {
    if (material == WallMaterial::inconel) {
        return {.conductivity_w_per_m_k = interpolate(inconel_conductivity, temperature_k),
                .heat_capacity_j_per_m3_k = interpolate(inconel_heat_capacity, temperature_k)};
    }
    return {.conductivity_w_per_m_k = interpolate(steel_conductivity, temperature_k),
            .heat_capacity_j_per_m3_k = interpolate(steel_heat_capacity, temperature_k)};
}

WallExchange wall_exchange(const MetalWall& wall, std::span<const double> layer_temperature_k,
                           double step_s) {
    return inwards(layers_of(wall, layer_temperature_k, step_s), layer_temperature_k).front();
}

WallExchange together(const WallExchange& a, const WallExchange& b) {
    const double conductance = a.conductance_w_per_k + b.conductance_w_per_k;
    if (conductance == 0.0) {
        return {};
    }
    return {.conductance_w_per_k = conductance,
            .rest_temperature_k = ((a.conductance_w_per_k * a.rest_temperature_k) +
                                   (b.conductance_w_per_k * b.rest_temperature_k)) /
                                  conductance};
}

double advance_wall(const MetalWall& wall, double water_temperature_k, double step_s,
                    std::span<double> layer_temperature_k) {
    const Layers layers = layers_of(wall, layer_temperature_k, step_s);
    const std::vector<WallExchange> seen = inwards(layers, layer_temperature_k);
    double before = water_temperature_k;
    double stored = 0.0;
    for (std::size_t i = 0; i < seen.size(); ++i) {
        // The heat that passes the border divides over the half layers on the way to the middle.
        const double taken = -seen[i].heat_w(before);
        const double now = before - (taken / layers.before[i]);
        stored += layers.held[i] * (now - layer_temperature_k[i]) * step_s;
        layer_temperature_k[i] = now;
        before = now;
    }
    return stored;
}

DividingExchange dividing_exchange(const DividingWall& wall,
                                   std::span<const double> layer_temperature_k, double step_s) {
    Division division = division_of(wall, layer_temperature_k, step_s);
    const SideExchange near = side_of(beyond(division, layer_temperature_k).front());
    const std::vector<double> turned(layer_temperature_k.rbegin(), layer_temperature_k.rend());
    std::ranges::reverse(division.between);
    std::ranges::reverse(division.held);
    return {.near = near, .far = side_of(beyond(division, turned).front())};
}

double advance_dividing_wall(const DividingWall& wall, double near_temperature_k,
                             double far_temperature_k, double step_s,
                             std::span<double> layer_temperature_k) {
    const Division division = division_of(wall, layer_temperature_k, step_s);
    const std::vector<Beyond> seen = beyond(division, layer_temperature_k);
    double before = near_temperature_k;
    double stored = 0.0;
    for (std::size_t i = 0; i < seen.size(); ++i) {
        const double taken =
            seen[i].conductance * (before - seen[i].rest - (seen[i].slope * far_temperature_k));
        const double now = before - (taken / division.between[i]);
        stored += division.held[i] * (now - layer_temperature_k[i]) * step_s;
        layer_temperature_k[i] = now;
        before = now;
    }
    return stored;
}

SteadyDividingWall steady_dividing_wall(const DividingWall& wall, double near_temperature_k,
                                        double far_temperature_k) {
    const double difference = far_temperature_k - near_temperature_k;
    SteadyDividingWall steady;
    std::vector<double>& layer = steady.layer_temperature_k;
    layer.assign(wall.metal.layers, near_temperature_k + (0.5 * difference));
    // The conductivity changes by some 1e-3 of itself per kelvin, so that this contracts.
    constexpr int limit = 60;
    for (int iteration = 0; iteration < limit; ++iteration) {
        const Division division = division_of(wall, layer, 1.0);
        double resistance = 0.0;
        for (const double conductance : division.between) {
            resistance += 1.0 / conductance;
        }
        double passed = 0.0;
        double change = 0.0;
        for (std::size_t i = 0; i < layer.size(); ++i) {
            passed += 1.0 / division.between[i];
            const double now = near_temperature_k + (difference * passed / resistance);
            change = std::max(change, std::abs(now - layer[i]));
            layer[i] = now;
        }
        steady.conductance_w_per_k = 1.0 / resistance;
        if (change <= 1.0e-14 * near_temperature_k) {
            break;
        }
    }
    return steady;
}

} // namespace nts::th
