# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The generic four-loop plant against the approved data set (milestone 4 plan §8)."""

from __future__ import annotations

import math

import pytest

from tools.inputs import plant as loop
from tools.inputs import second_plant, zion_plant
from tools.references import coolant_channel as water
from tools.references import secondary_side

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
    "safety_valve_opens": 17.24e6,
    "safety_valve_flow": 52.9,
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


def _temperature(pressure_pa: float, enthalpy: float) -> float:
    """The temperature of water of this enthalpy, by bisection."""
    low, high = 500.0, 615.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if water.region1_enthalpy(pressure_pa, middle) < enthalpy:
            low = middle
        else:
            high = middle
    return low


def test_densities_are_those_of_water_at_the_plant_state() -> None:
    pressure = zion_plant.DATA["operating_pressure"].si
    for constant, name in (
        (zion_plant.COLD_DENSITY_KG_M3, "vessel_inlet_temperature"),
        (zion_plant.HOT_DENSITY_KG_M3, "vessel_outlet_temperature"),
        (zion_plant.PUMP_RATED_DENSITY_KG_M3, "pump_suction_temperature"),
    ):
        temperature = zion_plant.DATA[name].si
        assert water.region1_density(pressure, temperature) == pytest.approx(constant, rel=1e-5)
    # BEMUSE: the core's outlet temperature is printed; the core's flow and the whole flow take up
    # the same power from the same inlet.
    data = zion_plant.DATA
    flow, power = data["bemuse_coolant_flow"].si, data["thermal_power"].si
    fuel_flow = flow - data["bemuse_core_bypass_flow"].si - data["upper_head_flow"].si
    top_pressure = data["bemuse_core_top_pressure"].si
    top = data["bemuse_core_outlet_temperature"].si
    inlet = water.region1_enthalpy(top_pressure, top) - power / fuel_flow
    assert water.region1_density(top_pressure, top) == pytest.approx(
        zion_plant.BEMUSE_CORE_TOP_DENSITY_KG_M3, rel=1e-5
    )
    for constant, name, enthalpy in (
        (zion_plant.BEMUSE_COLD_DENSITY_KG_M3, "bemuse_cold_leg_outlet_pressure", inlet),
        (
            zion_plant.BEMUSE_HOT_DENSITY_KG_M3,
            "bemuse_hot_leg_inlet_pressure",
            inlet + power / flow,
        ),
    ):
        at = data[name].si
        temperature = _temperature(at, enthalpy)
        assert water.region1_density(at, temperature) == pytest.approx(constant, rel=1e-5)
    saturated = water.region1_enthalpy(pressure, water.saturation_temperature_k(pressure))
    assert pytest.approx(saturated, rel=1e-4) == zion_plant.SATURATED_ENTHALPY_J_KG


def _component[C: loop.Component](plant: loop.Plant, name: str, kind: type[C]) -> C:
    component = plant.components[name]
    assert isinstance(component, kind)
    return component


def test_derived_values_are_those_of_the_approved_data_set() -> None:
    plant = zion_plant.plant(3.6576)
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
        0.78, abs=0.005
    )
    assert _component(plant, "cold_leg_1", loop.Pipe).loss_coefficient == pytest.approx(
        1.21, abs=0.005
    )
    down = _component(plant, "suction_down_1", loop.Pipe)
    up = _component(plant, "suction_up_1", loop.Pipe)
    assert down.length_m + up.length_m == pytest.approx(11.3)
    assert down.loss_coefficient + up.loss_coefficient == pytest.approx(0.36, abs=0.005)
    assert _component(plant, "upper_plenum", loop.Plenum).volume_m3 == pytest.approx(23.6, abs=0.05)
    assert _component(plant, "upper_head", loop.Plenum).volume_m3 == pytest.approx(42.5, abs=0.05)
    downcomer = _component(plant, "downcomer_1", loop.Pipe)
    assert 4 * downcomer.flow_area_m2 * downcomer.length_m == pytest.approx(25.3, abs=0.05)


def test_the_pressurizer_is_that_of_the_plan() -> None:
    """Plan §3 4.6, §8.2, §8.3 and §8.5: volumes, set points in MPa and capacities."""
    vessel = _component(zion_plant.plant(3.6576), "pressurizer", loop.Pressurizer)
    assert vessel.volume_m3 == pytest.approx(50.97, abs=0.005)
    assert vessel.water_volume_m3 == pytest.approx(30.58, abs=0.005)
    expected = {
        "proportional_heaters": (415.0e3, 15.61, 15.41),
        "backup_heaters": (1385.0e3, 15.21, 15.17),
        "relief_valves": (52.9, 16.20, 16.30),
        "safety_valves": (158.8, 17.24, 17.75),
        "spray": (38.86, 15.68, 16.03),
    }
    for name, (capacity, none_at, full_at) in expected.items():
        device = getattr(vessel, name)
        own = device.capacity_w if isinstance(device, loop.Heaters) else device.capacity_kg_s
        assert own == pytest.approx(capacity, rel=1e-3), name
        assert device.none_at_pa == pytest.approx(1e6 * none_at, abs=6e3), name
        assert device.full_at_pa == pytest.approx(1e6 * full_at, abs=6e3), name
    assert vessel.spray is not None and vessel.relief_tank is not None
    assert vessel.spray.from_pipes == ("cold_leg_1", "cold_leg_2")
    assert vessel.relief_tank.water_volume_m3 == pytest.approx(38.2, abs=0.05)
    assert vessel.relief_tank.temperature_k == pytest.approx(322.0, abs=0.1)
    assert vessel.relief_tank.pressure_pa == pytest.approx(1.22e5, rel=1e-3)
    assert vessel.relief_tank.rupture_pressure_pa == pytest.approx(7.91e5, rel=1e-3)
    imposed = zion_plant.plant(3.6576, pressurizer=False)
    assert "pressurizer" not in imposed.components
    assert ("surge_line.outlet", "pressure_boundary") in imposed.connections


def test_the_vessel_losses_are_bemuse_pressures_without_height_and_speed() -> None:
    """Hand-computed from Tables A.1, A.2, A.4 and A.5: 103, 35, 74 and 39 kPa."""
    losses = zion_plant.vessel_losses()
    assert losses.cold_leg_to_plenum_pa == pytest.approx(103.0e3, abs=100.0)
    assert losses.plenum_to_core_pa == pytest.approx(34.6e3, abs=100.0)
    assert losses.core_pa == pytest.approx(74.3e3, abs=100.0)
    assert losses.core_to_hot_leg_pa == pytest.approx(39.1e3, abs=100.0)


def test_the_plant_repeats_the_bemuse_pressures() -> None:
    """Bernoulli along the plant's own pipes at BEMUSE's flow and densities, less the losses of the
    legs, which BEMUSE's points leave out, gives its pressures back."""
    plant = zion_plant.plant(3.6576)
    data = zion_plant.DATA
    flow = data["bemuse_coolant_flow"].si
    leg = data["leg_elevation"].si
    cold, hot = zion_plant.BEMUSE_COLD_DENSITY_KG_M3, zion_plant.BEMUSE_HOT_DENSITY_KG_M3
    g = 9.80665

    def loss(name: str, mass_flow: float, density: float, less: float = 0.0) -> float:
        pipe = _component(plant, name, loop.Pipe)
        return (pipe.loss_coefficient - less) * head(pipe, mass_flow, density)

    def head(pipe: loop.Pipe, mass_flow: float, density: float) -> float:
        return mass_flow**2 / (2.0 * density * pipe.flow_area_m2**2)

    cold_leg = _component(plant, "cold_leg_1", loop.Pipe)
    hot_leg = _component(plant, "hot_leg_1", loop.Pipe)
    own_cold = 2.0 * zion_plant.COLD_DENSITY_KG_M3 * data["cold_leg_drop"].si
    own_cold *= (cold_leg.flow_area_m2 / (data["coolant_flow"].si / 4)) ** 2
    own_hot = 2.0 * zion_plant.HOT_DENSITY_KG_M3 * data["hot_leg_drop"].si
    own_hot *= (hot_leg.flow_area_m2 / (data["coolant_flow"].si / 4)) ** 2
    lower = _component(plant, "lower_plenum", loop.Plenum).bottom_elevation_m + 0.2

    pressure = data["bemuse_cold_leg_outlet_pressure"].si + head(cold_leg, flow / 4, cold)
    pressure -= loss("cold_leg_1", flow / 4, cold, own_cold) + loss("downcomer_1", flow / 4, cold)
    pressure += cold * g * (leg - lower)
    assert pressure == pytest.approx(15.81e6, abs=10.0)

    fuel_flow = flow - 22.2 - 220.7
    core = _component(plant, "core", loop.Core)
    core_area = core.inlet_flow_area_m2
    core_loss = core.inlet_loss_coefficient
    assert core_area is not None and core_loss is not None

    def core_head(mass_flow: float, density: float) -> float:
        return mass_flow**2 / (2.0 * density * core_area**2)

    pressure -= core_loss * core_head(flow - 22.2, cold) - cold * g * lower
    pressure -= core_head(fuel_flow, cold)
    assert pressure == pytest.approx(15.75e6, abs=10.0)

    pressure = 15.65e6 + core_head(fuel_flow, zion_plant.BEMUSE_CORE_TOP_DENSITY_KG_M3)
    pressure -= loss("hot_leg_1", flow / 4, hot, own_hot) + head(hot_leg, flow / 4, hot)
    pressure -= hot * g * (leg - 3.6576)
    assert pressure == pytest.approx(15.53e6, abs=10.0)


def test_the_upper_head_paths_pass_their_flow_past_downcomer_and_core() -> None:
    plant = zion_plant.plant(3.6576)
    inlets = [
        _component(plant, name, loop.Pipe) for name in plant.components if "head_inlet" in name
    ]
    losses = zion_plant.vessel_losses()
    drop = 0.25 * losses.cold_leg_to_plenum_pa + losses.plenum_to_core_pa + losses.core_pa
    flow = sum(
        pipe.flow_area_m2
        * math.sqrt(2.0 * zion_plant.BEMUSE_COLD_DENSITY_KG_M3 * drop / pipe.loss_coefficient)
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

    four = totals(zion_plant.plant(3.6576))
    merged = totals(zion_plant.plant(3.6576, merged=True))
    assert merged == pytest.approx(four)


def _metal(plant: loop.Plant) -> dict[str, float]:
    """The heat capacity of the metal at 560 K by component, all loops together, MJ/K."""
    result: dict[str, float] = {}
    for name, part in plant.components.items():
        if isinstance(part, loop.PressureBoundary | loop.Pressurizer | loop.WaterSource):
            continue
        count = 1 if isinstance(part, loop.Core) else part.count
        capacity = sum(zion_plant.metal_heat_capacity_j_k(wall) for wall in part.walls.values())
        kind = name.rstrip("_1234")
        result[kind] = result.get(kind, 0.0) + 1e-6 * count * capacity
    return result


def test_the_metal_is_that_of_the_plan() -> None:
    """Every component against the table of plan §8.3, MJ/K at 560 K."""
    metal = _metal(zion_plant.plant(3.6576))
    generator = _component(zion_plant.plant(3.6576), "steam_generator_1", loop.SteamGenerator)
    tubes = 4e-6 * zion_plant.metal_heat_capacity_j_k(generator.walls["tubes"])
    expected = {
        "lower_plenum": 65.0,
        "core": 11.5,
        "upper_plenum": 28.0,
        "upper_head": 63.0,
        "surge_line": 3.0,
        "hot_leg": 18.5,
        "steam_generator": 218.0,
        "pump": 112.0,
        "cold_leg": 20.4,
        "downcomer": 174.0,
    }
    assert {name: metal[name] for name in expected} == pytest.approx(expected, rel=0.02)
    assert metal["suction_down"] + metal["suction_up"] == pytest.approx(34.6, rel=0.02)
    assert tubes == pytest.approx(101.0, rel=0.02)
    assert sum(metal.values()) == pytest.approx(746.0, rel=0.01)
    casing = _component(zion_plant.plant(3.6576), "pump_1", loop.Pump).walls["casing"]
    assert 7850.0 * casing.area_m2 * casing.thickness_m == pytest.approx(52.0e3, rel=0.02)


def test_four_loops_and_the_merged_one_hold_the_same_metal() -> None:
    assert _metal(zion_plant.plant(3.6576, merged=True)) == pytest.approx(
        _metal(zion_plant.plant(3.6576))
    )
    assert not any(_metal(zion_plant.plant(3.6576, metal=False)).values())


@pytest.mark.parametrize(
    "plant", [zion_plant.plant(3.6576), second_plant.plant(3.0, sectors=True, metal=True)]
)
def test_the_sectors_name_components_beside_their_plenum(plant: loop.Plant) -> None:
    with_sectors = 0
    for name, part in plant.components.items():
        if isinstance(part, loop.Plenum) and part.sectors is not None:
            with_sectors += 1
            beside = {
                end.partition(".")[0] for ends in plant.connections if name in ends for end in ends
            }
            assert set(part.sectors.component) <= beside
            assert len(part.sectors.direction_degree) == len(part.sectors.component)
    assert with_sectors == 2


def test_the_charging_of_zion_is_the_manuals() -> None:
    charging = zion_plant.plant(3.6576).charging
    assert charging is not None
    assert (charging.into, charging.letdown_from) == ("cold_leg_3", "cold_leg_3")
    # 55 and 5 US gallons of cold water per minute; 500 and 130 degrees Fahrenheit.
    assert charging.flow_kg_s == pytest.approx(3.47, abs=0.005)
    assert charging.seal_flow_kg_s == pytest.approx(0.3155, abs=0.0005)
    assert charging.temperature_k == pytest.approx(533.15, abs=0.01)
    assert charging.seal_temperature_k == pytest.approx(327.59, abs=0.01)
    merged = zion_plant.plant(3.6576, merged=True).charging
    assert merged is not None and merged.into == "cold_leg"
    assert zion_plant.plant(3.6576, charging=False).charging is None


def test_the_secondary_side_is_that_of_the_plan() -> None:
    plant = zion_plant.plant(3.6576, secondary=True)
    names = [name for name in plant.components if name.startswith("steam_generator")]
    assert len(names) == zion_plant.LOOPS
    generator = plant.components[names[0]]
    assert isinstance(generator, loop.SteamGenerator)
    shell = generator.shell
    assert shell is not None
    assert shell.volume_m3 == pytest.approx(166.16, rel=1e-3)
    assert shell.full_load_water_volume_m3 == pytest.approx(52.05, rel=1e-3)
    assert shell.no_load_water_volume_m3 == pytest.approx(99.79, rel=1e-3)
    assert shell.full_steam_flow_kg_s == pytest.approx(441.0, rel=1e-3)
    # Steel of the shell above the tube sheet, plan §8: some 142 t.
    metal = sum(wall.area_m2 * wall.thickness_m for wall in shell.walls.values())
    assert 7850.0 * metal == pytest.approx(142e3, rel=0.03)
    assert plant.steam_side is not None
    feedwater = plant.steam_side.feedwater
    assert feedwater.temperature_k == pytest.approx(
        (322.04, 427.59, 440.93, 472.04, 488.43, 493.48), abs=0.01
    )
    assert len(feedwater.steam_demand) == len(feedwater.temperature_k)
    valves = plant.steam_side.valves
    full = shell.full_steam_flow_kg_s
    assert valves["dump"].at is None
    assert valves["dump"].capacity_kg_s == pytest.approx(0.4 * 4 * full)
    safety = [valves[f"safety_{n}"] for n in range(1, 6)]
    assert all(valve.at == tuple(names) for valve in (*safety, valves["relief"]))
    assert sum(valve.capacity_kg_s for valve in safety) == pytest.approx(1.093 * full, rel=1e-3)
    opens = [valve.shut_at_pa for valve in (valves["dump"], valves["relief"], *safety)]
    assert opens == sorted(opens)
    assert valves["relief"].open_at_pa == valves["safety_1"].shut_at_pa


def test_the_feedwater_table_turns_powers_into_steam_demands() -> None:
    steam = secondary_side.saturated(536.618).steam.enthalpy  # at 705 psig
    plant = zion_plant.plant(3.6576, secondary=True)
    assert plant.steam_side is not None
    feedwater = plant.steam_side.feedwater
    heat = [steam - water.region1_enthalpy(4.9621e6, kelvin) for kelvin in feedwater.temperature_k]
    for power, own, demand in zip(
        (0.0, 0.24, 0.297, 0.665, 0.89, 1.0), heat, feedwater.steam_demand, strict=True
    ):
        assert demand == pytest.approx(power * heat[-1] / own, abs=1e-5)


def test_the_merged_plant_has_the_secondary_side_of_each_of_its_loops() -> None:
    merged = zion_plant.plant(3.6576, merged=True, secondary=True)
    generator = merged.components["steam_generator"]
    assert isinstance(generator, loop.SteamGenerator)
    assert generator.count == zion_plant.LOOPS
    assert generator.shell is not None
    assert generator.shell.volume_m3 == pytest.approx(166.16, rel=1e-3)
    assert merged.steam_side is not None
    assert merged.steam_side.valves["relief"].at == ("steam_generator",)


def test_the_limits_of_zions_water_content_are_the_approved_ones() -> None:
    hot, cold = zion_plant.plant(3.6576), zion_plant.plant(3.6576, full_at_k=333.0)
    assert hot.charging is not None
    assert cold.charging is not None
    for charging in (hot.charging, cold.charging):
        assert charging.largest_letdown_kg_s == pytest.approx(7.57, abs=0.005)
        assert charging.largest_flow_kg_s == pytest.approx(6.31, abs=0.005)
        assert charging.auxiliary_spray_temperature_k == pytest.approx(327.6, abs=0.05)
    assert hot.charging.temperature_k == pytest.approx(533.15)
    assert cold.charging.temperature_k == cold.charging.auxiliary_spray_temperature_k
    full, level = cold.components["pressurizer"], hot.components["pressurizer"]
    assert isinstance(full, loop.Pressurizer)
    assert isinstance(level, loop.Pressurizer)
    assert full.volume_m3 == full.water_volume_m3 == level.volume_m3 > level.water_volume_m3
    assert (full.water_temperature_k, level.water_temperature_k) == (333.0, None)
