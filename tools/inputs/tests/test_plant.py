# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The generic four-loop plant against the approved data set (milestone 4 plan §8)."""

from __future__ import annotations

import math

import pytest

from tools.inputs import plant as loop
from tools.inputs import zion_plant
from tools.references import coolant_channel as water

# The SI column of plan §8.2, with its printed digits.
PLAN_SI = {
    "thermal_power": 3250e6,
    "coolant_flow": 17010.0,
    "vessel_inlet_temperature": 549.93,
    "vessel_outlet_temperature": 585.48,
    "hot_leg_diameter": 0.7366,
    "suction_leg_diameter": 0.7874,
    "cold_leg_diameter": 0.6985,
    "heat_transfer_area": 4784.5,
    "steam_generator_volume": 30.58,
    "steam_generator_heat": 812.4e6,
    "steam_temperature": 536.65,
    "pump_head": 81.38,
    "pump_flow": 5.520,
    "pump_speed": 124.62,
    "pump_inertia": 3455.0,
    "pump_volume": 1.586,
    "lower_plenum_volume": 29.73,
    "core_water_volume": 18.83,
    "vessel_water_volume": 140.0,
    "pressurizer_water_volume": 17.67,
    "pressurizer_steam_volume": 33.30,
    "pressurizer_diameter": 2.134,
    "largest_spray": 0.0505,
    "surge_line_diameter": 0.2842,
    "operating_pressure": 15.51e6,
    "proportional_heaters_begin": 15.61e6,
    "proportional_heaters_full": 15.41e6,
    "backup_heaters_on": 15.17e6,
    "spray_begins": 15.68e6,
    "spray_full": 16.03e6,
    "relief_valve_opens": 16.20e6,
    "relief_valve_flow": 26.5,
    "hot_leg_drop": 20.7e3,
    "steam_generator_drop": 207.5e3,
    "suction_leg_drop": 17.9e3,
    "cold_leg_drop": 26.2e3,
    "vessel_drop": 358.5e3,
    "system_volume": 359.9,
}


@pytest.mark.parametrize("name", PLAN_SI)
def test_printed_values_convert_to_the_approved_si_values(name: str) -> None:
    assert zion_plant.DATA[name].si == pytest.approx(PLAN_SI[name], rel=2e-3)


def test_densities_are_those_of_water_at_the_plant_state() -> None:
    pressure = zion_plant.DATA["operating_pressure"].si
    for constant, name in (
        (zion_plant.COLD_DENSITY_KG_M3, "vessel_inlet_temperature"),
        (zion_plant.HOT_DENSITY_KG_M3, "vessel_outlet_temperature"),
        (zion_plant.PUMP_RATED_DENSITY_KG_M3, "pump_suction_temperature"),
    ):
        temperature = zion_plant.DATA[name].si
        assert water.region1_density(pressure, temperature) == pytest.approx(constant, rel=1e-5)
    saturated = water.region1_enthalpy(pressure, water.saturation_temperature_k(pressure))
    assert pytest.approx(saturated, rel=1e-4) == zion_plant.SATURATED_ENTHALPY_J_KG


def _component[C: loop.Component](plant: loop.Plant, name: str, kind: type[C]) -> C:
    component = plant.components[name]
    assert isinstance(component, kind)
    return component


def test_derived_values_are_those_of_the_approved_data_set() -> None:
    plant = zion_plant.plant(3.6576, 1.08e5)
    generator = _component(plant, "steam_generator_1", loop.SteamGenerator)
    assert generator.tube_length_m == pytest.approx(20.23, abs=0.005)
    assert generator.inlet_plenum_volume_m3 == pytest.approx(4.86, abs=0.005)
    assert generator.tube_top_elevation_m == pytest.approx(17.4, abs=0.05)
    assert generator.conductance_w_k == pytest.approx(29.8e6, abs=0.05e6)
    assert generator.loss_coefficient == pytest.approx(17.9, abs=0.05)
    assert _component(plant, "pump_1", loop.Pump).rated_torque_n_m == pytest.approx(
        35.9e3, rel=2e-3
    )
    assert _component(plant, "hot_leg_1", loop.Pipe).loss_coefficient == pytest.approx(
        0.29, abs=0.005
    )
    assert _component(plant, "cold_leg_1", loop.Pipe).loss_coefficient == pytest.approx(
        0.33, abs=0.005
    )
    down = _component(plant, "suction_down_1", loop.Pipe)
    up = _component(plant, "suction_up_1", loop.Pipe)
    assert down.length_m + up.length_m == pytest.approx(11.3)
    assert down.loss_coefficient + up.loss_coefficient == pytest.approx(0.36, abs=0.005)
    assert _component(plant, "upper_plenum", loop.Plenum).volume_m3 == pytest.approx(23.6, abs=0.05)
    assert _component(plant, "upper_head", loop.Plenum).volume_m3 == pytest.approx(42.5, abs=0.05)
    downcomer = _component(plant, "downcomer_1", loop.Pipe)
    assert 4 * downcomer.flow_area_m2 * downcomer.length_m == pytest.approx(25.3, abs=0.05)


def test_the_upper_head_paths_pass_their_flow_at_the_vessel_pressure_drop() -> None:
    plant = zion_plant.plant(3.6576, 1.08e5)
    inlets = [
        _component(plant, name, loop.Pipe) for name in plant.components if "head_inlet" in name
    ]
    drop = zion_plant.DATA["vessel_drop"].si
    flow = sum(
        pipe.flow_area_m2
        * math.sqrt(2.0 * zion_plant.COLD_DENSITY_KG_M3 * drop / pipe.loss_coefficient)
        for pipe in inlets
    )
    assert len(inlets) == 4
    assert flow == pytest.approx(22.2)


def test_the_merged_plant_holds_the_same_water_and_tubes_as_the_four_loops() -> None:
    """The volumes and the flow areas of all loops together, whichever way they are listed."""

    def totals(plant: loop.Plant) -> tuple[float, float, float]:
        pipes = [part for part in plant.components.values() if isinstance(part, loop.Pipe)]
        volume = sum(pipe.count * pipe.flow_area_m2 * pipe.length_m for pipe in pipes)
        area = sum(pipe.count * pipe.flow_area_m2 for pipe in pipes)
        tubes = sum(
            part.count * part.tube_count
            for part in plant.components.values()
            if isinstance(part, loop.SteamGenerator)
        )
        return volume, area, tubes

    four = totals(zion_plant.plant(3.6576, 1.08e5))
    merged = totals(zion_plant.plant(3.6576, 1.08e5, merged=True))
    assert merged == pytest.approx(four)
