// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// Heat stored in the metal that touches the coolant (TM §17.2, (17.2b)): a slab in equal layers,
// touched by water on one side and insulated on the other. SI units.

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace nts::th {

enum class WallMaterial : std::uint8_t { stainless_steel, inconel };

struct MetalWall {
    double area_m2 = 0.0; // touched by the water
    double thickness_m = 0.0;
    WallMaterial material = WallMaterial::stainless_steel;
    std::size_t layers = 1;
    double heat_transfer_coefficient_w_per_m2_k = 0.0;
};

// NEA/CSNI/R(2008)6/VOL2 Tables A.7 to A.10, linear between the points and constant beyond them.
struct WallProperties {
    double conductivity_w_per_m_k = 0.0;
    double heat_capacity_j_per_m3_k = 0.0;
};
[[nodiscard]] WallProperties wall_properties(WallMaterial material, double temperature_k);

// The heat a wall gives its water over a time step, linear in the water's temperature at the end of
// the step: conductance (rest_temperature - water temperature), W.
struct WallExchange {
    double conductance_w_per_k = 0.0;
    double rest_temperature_k = 0.0; // of water that would get no heat
    [[nodiscard]] double heat_w(double water_temperature_k) const {
        return conductance_w_per_k * (rest_temperature_k - water_temperature_k);
    }
};

// `layer_temperature_k`, that at the water first, holds at the start of the step.
[[nodiscard]] WallExchange
wall_exchange(const MetalWall& wall, std::span<const double> layer_temperature_k, double step_s);

// The two as one, for walls that touch the same water.
[[nodiscard]] WallExchange together(const WallExchange& a, const WallExchange& b);

// Moves the layers over the step to its end, where the water has `water_temperature_k`. Returns the
// heat stored meanwhile, J, with the heat capacities of the start as in the balance.
double advance_wall(const MetalWall& wall, double water_temperature_k, double step_s,
                    std::span<double> layer_temperature_k);

// Metal between two waters (TM (17.13)): `metal` with the coefficient of the near side, the far
// side with its own in place of the insulation.
struct DividingWall {
    MetalWall metal;
    double far_heat_transfer_coefficient_w_per_m2_k = 0.0;
};

// The heat one side gives its water over a step, W: conductance (rest + by_other T_other - T_own).
struct SideExchange {
    double conductance_w_per_k = 0.0;
    double rest_temperature_k = 0.0;
    double by_other = 0.0;
    [[nodiscard]] double heat_w(double own_temperature_k, double other_temperature_k) const {
        return conductance_w_per_k *
               (rest_temperature_k + (by_other * other_temperature_k) - own_temperature_k);
    }
};
struct DividingExchange {
    SideExchange near;
    SideExchange far;
};

// Over a step of `step_s`, implicit Euler, with the properties at the layers' temperatures at its
// start; the first layer is that at the near side.
[[nodiscard]] DividingExchange dividing_exchange(const DividingWall& wall,
                                                 std::span<const double> layer_temperature_k,
                                                 double step_s);

// As advance_wall, between waters of these temperatures at the end of the step.
double advance_dividing_wall(const DividingWall& wall, double near_temperature_k,
                             double far_temperature_k, double step_s,
                             std::span<double> layer_temperature_k);

// At steady state: the conductance from one water to the other, W/K, and the layers, every one with
// the conductivity at its own temperature.
struct SteadyDividingWall {
    double conductance_w_per_k = 0.0;
    std::vector<double> layer_temperature_k;
};
[[nodiscard]] SteadyDividingWall
steady_dividing_wall(const DividingWall& wall, double near_temperature_k, double far_temperature_k);

} // namespace nts::th
