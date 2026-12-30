// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/th/metal_wall.hpp"

#include "nts/common/invariant.hpp"

#include <algorithm>
#include <array>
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

} // namespace nts::th
