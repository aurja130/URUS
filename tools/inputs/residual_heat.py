# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

"""Residual heat removal beside the loops of a plant, and the core's bypass as a pipe (milestone 5
plan §3 5.4, TM §17.12).

A train takes water from a hot leg through an isolation valve and a pump, leads it through a heat
exchanger with its valve or past it through the bypass valve, and returns it to two cold legs. Its
numbers are those of Wolf Creek, a four-loop Westinghouse plant, with the pump curve of Vogtle.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Final

from tools.inputs import plant as loop
from tools.inputs import zion_plant
from tools.inputs.zion_plant import Printed, circle_area, loss_coefficient

WOLF_CREEK: Final = "Wolf Creek Table 5.4-8"
NOTES: Final = "Wolf Creek notes to Fig. 5.4-8, mode B"
DATA: Final[Mapping[str, Printed]] = {
    "pump_flow": Printed(3800.0, "gal/min", WOLF_CREEK),
    "pump_head": Printed(350.0, "ft", WOLF_CREEK),
    "motor_power": Printed(500.0, "hp", WOLF_CREEK),
    "pump_speed": Printed(1780.0, "rpm", "NUREG/CR-2792, pumps of McGuire and Salem"),
    "exchanger_duty": Printed(39.0e6, "Btu/h", WOLF_CREEK),
    "coolant_flow": Printed(1.9e6, "lb/h", WOLF_CREEK),
    "coolant_inlet": Printed(140.0, "degF", WOLF_CREEK),
    "coolant_outlet": Printed(119.4, "degF", WOLF_CREEK),
    "cooling_water_flow": Printed(3.8e6, "lb/h", WOLF_CREEK),
    "cooling_water_inlet": Printed(105.0, "degF", WOLF_CREEK),
    # Pressure lost at `measured_flow`, water of 140 °F.
    "measured_flow": Printed(1.87e6, "lb/h", NOTES),
    "discharge_drop": Printed(156.0 - 149.0, "psi", NOTES),
    "exchanger_drop": Printed(149.0 - 129.0, "psi", NOTES),
    "valve_drop": Printed(129.0 - 93.0, "psi", NOTES),
    # The suction line with them: its loss cannot be told from its height.
    "return_drop": Printed((156.0 - 7.0) - 2.0 - 7.0 - 20.0 - 36.0, "psi", NOTES),
}
DENSITY_KG_M3: Final = 983.3  # of water at 140 °F

# The minimum curve of Vogtle's pumps over their design head, Fig. 5.4.7-2, from no flow to 1.5
# times the design flow; elsewhere [OURS] the curve of the coolant pumps.
_RISING: Final = ((0.0, 1.195), (1.0 / 3.0, 1.110), (2.0 / 3.0, 1.051), (1.0, 1.0))
_BEYOND: Final = ((1.0 / 1.517, 0.820), (0.75, 0.897), (1.0, 1.0))
HEAD_CURVE: Final = loop.HomologousCurve(
    by_speed=(*(p for p in zion_plant.HEAD_CURVE.by_speed if p[0] < 0.0), *_RISING),
    by_forward_flow=(
        *(p for p in zion_plant.HEAD_CURVE.by_forward_flow if p[0] < 0.5),
        *((ratio, head * ratio**2) for ratio, head in _BEYOND),
    ),
    by_reversed_flow=zion_plant.HEAD_CURVE.by_reversed_flow,
)
# [OURS], plan §3 5.4.
PUMP_INERTIA_KG_M2: Final = 10.0
EXCHANGER_CELLS: Final = 20
# At that number of cells the one that carries the duty at the table's flows and temperatures.
CONDUCTANCE_W_K: Final = 1.1200e6
PIPE_DIAMETER_M: Final = 0.25
PIPE_LENGTHS_M: Final = {"suction": 8.0, "inlet": 2.0, "discharge": 10.0, "return": 10.0}
EXCHANGER_LENGTH_M: Final = 10.0  # as if of pipe: its water
SHORT_M: Final = 1.0
VALVE_VOLUME_M3: Final = 0.02
JUNCTION_VOLUME_M3: Final = 0.1
ISOLATION_LOSS: Final = 0.1
COOLING_WATER_PRESSURE_PA: Final = 1.0e6


@dataclass(frozen=True)
class Train:
    """One train: where its water comes from and goes to, its steady state, and its size over that
    of Wolf Creek. Out of service its isolation and exchanger valves are shut; its pump must then
    be named among those at rest."""

    hot_leg: str
    cold_legs: tuple[str, ...]
    in_service: bool = True
    holds_temperature: bool = False  # the exchanger valve finds its opening
    opening: float = 1.0  # of the exchanger valve, or its first guess
    bypass_opening: float = 0.0
    size: float = 1.0
    cooling_water_k: float = DATA["cooling_water_inlet"].si


def bypass_opening(exchanger_opening: float) -> float:
    """The opening of the bypass valve with which the flow of the train stays that of the open
    exchanger valve."""
    exchanger, valve = DATA["exchanger_drop"].si, DATA["valve_drop"].si
    return 1.0 - math.sqrt((exchanger + valve) / (exchanger + valve / exchanger_opening**2))


def _components(
    name: str, train: Train, height_m: float, hot_leg_m: float
) -> dict[str, loop.Component]:
    diameter = PIPE_DIAMETER_M * math.sqrt(train.size)
    area = circle_area(diameter)
    flow = DATA["measured_flow"].si * train.size

    def loss(key: str, part: float = 1.0) -> float:
        return loss_coefficient(DATA[key].si, part * flow, area, DENSITY_KG_M3)

    def pipe(
        length: float, coefficient: float = 0.0, cells: int = 1, inlet: float = height_m
    ) -> loop.Pipe:
        return loop.Pipe(
            length_m=length,
            flow_area_m2=area,
            loss_coefficient=coefficient,
            inlet_elevation_m=inlet,
            outlet_elevation_m=height_m,
            cells=cells,
        )

    def valve(coefficient: float, opening: float, holds: bool = False) -> loop.Valve:
        return loop.Valve(
            elevation_m=height_m,
            volume_m3=VALVE_VOLUME_M3 * train.size,
            flow_area_m2=area,
            loss_coefficient=coefficient,
            opening=opening,
            holds_temperature=1 if holds else None,
        )

    junction = loop.Plenum(
        JUNCTION_VOLUME_M3 * train.size, height_m - 0.5 * diameter, height_m + 0.5 * diameter
    )
    speed = DATA["pump_speed"].si
    isolated = 1.0 if train.in_service else 0.0
    cooling_flow = DATA["cooling_water_flow"].si * train.size
    return {
        f"{name}_suction": pipe(PIPE_LENGTHS_M["suction"], inlet=hot_leg_m),
        f"{name}_isolation": valve(ISOLATION_LOSS, isolated),
        f"{name}_inlet": pipe(PIPE_LENGTHS_M["inlet"]),
        f"{name}_pump": loop.Pump(
            elevation_m=height_m,
            volume_m3=JUNCTION_VOLUME_M3 * train.size,
            rated_head_m=DATA["pump_head"].si,
            rated_flow_m3_s=DATA["pump_flow"].si * train.size,
            rated_speed_rad_s=speed,
            rated_torque_n_m=DATA["motor_power"].si * train.size / speed,  # the motor's rating
            rated_density_kg_m3=DENSITY_KG_M3,
            inertia_kg_m2=PUMP_INERTIA_KG_M2 * train.size,
            head_curve=HEAD_CURVE,
            torque_curve=zion_plant.TORQUE_CURVE,
            drives_core_flow=0,
        ),
        f"{name}_discharge": pipe(PIPE_LENGTHS_M["discharge"], loss("discharge_drop")),
        f"{name}_split": junction,
        f"{name}_exchanger": pipe(EXCHANGER_LENGTH_M, loss("exchanger_drop"), EXCHANGER_CELLS),
        f"{name}_valve": valve(
            loss("valve_drop"),
            train.opening if train.in_service else 0.0,
            train.holds_temperature and train.in_service,
        ),
        f"{name}_outlet": pipe(SHORT_M),
        f"{name}_bypass": pipe(SHORT_M),
        # As much loss as exchanger and valve together, so that either way carries the whole flow.
        f"{name}_bypass_valve": valve(
            loss("exchanger_drop") + loss("valve_drop"),
            train.bypass_opening if train.in_service else 1.0,
        ),
        f"{name}_bypass_outlet": pipe(SHORT_M),
        f"{name}_join": junction,
        **{
            f"{name}_return_{number}": pipe(
                PIPE_LENGTHS_M["return"], loss("return_drop", 1.0 / len(train.cold_legs))
            )
            for number in range(1, len(train.cold_legs) + 1)
        },
        f"{name}_cooling_source": loop.WaterSource(cooling_flow, train.cooling_water_k),
        f"{name}_cooling": pipe(EXCHANGER_LENGTH_M, 1.0, EXCHANGER_CELLS),
        f"{name}_cooling_end": loop.PressureBoundary(
            insurge_enthalpy_j_kg=1.7e5, pressure_pa=COOLING_WATER_PRESSURE_PA
        ),
    }


def _connections(name: str, train: Train) -> list[tuple[str, str]]:
    def own(*parts: str) -> list[str]:
        return [f"={name}_{p[1:]}" if p.startswith("=") else f"{name}_{p}" for p in parts]

    connections = [(f"{train.hot_leg}.side", f"{name}_suction.inlet")]
    connections += loop.chain(*own("suction", "isolation", "inlet", "pump", "discharge", "=split"))
    connections += loop.chain(*own("=split", "exchanger", "valve", "outlet", "=join"))
    connections += loop.chain(*own("=split", "bypass", "bypass_valve", "bypass_outlet", "=join"))
    for number, leg in enumerate(train.cold_legs, start=1):
        connections.append((f"{name}_join", f"{name}_return_{number}.inlet"))
        connections.append((f"{name}_return_{number}.outlet", f"{leg}.side"))
    return connections + loop.chain(*own("=cooling_source", "cooling", "=cooling_end"))


def _with_side(components: dict[str, loop.Component], name: str) -> float:
    """Gives the pipe a side in its middle unless it has one; returns the height of the side."""
    pipe = components[name]
    assert isinstance(pipe, loop.Pipe)
    position = 0.5 if pipe.side_position is None else pipe.side_position
    components[name] = replace(pipe, side_position=position)
    return pipe.inlet_elevation_m + position * (pipe.outlet_elevation_m - pipe.inlet_elevation_m)


def with_residual_heat_removal(base: loop.Plant, trains: Mapping[str, Train]) -> loop.Plant:
    """`base` with the trains beside its loops; the parts of a train start with its name."""
    components = dict(base.components)
    connections = list(base.connections)
    exchangers = dict(base.heat_connections)
    for name, train in trains.items():
        heights = {leg: _with_side(components, leg) for leg in (train.hot_leg, *train.cold_legs)}
        height = heights[train.cold_legs[0]]
        components |= _components(name, train, height, heights[train.hot_leg])
        connections += _connections(name, train)
        exchangers[f"{name}_heat_exchanger"] = loop.HeatConnection(
            f"{name}_exchanger",
            f"{name}_cooling",
            "counterflow",
            conductance_w_k=CONDUCTANCE_W_K * train.size,
        )
    return replace(
        base,
        components=components,
        connections=tuple(connections),
        heat_connections=exchangers,
    )


def zion_trains(
    opening: float = 1.0,
    *,
    holds_temperature: bool = False,
    in_service: Sequence[str] = ("rhr_1", "rhr_4"),
    constant_flow: bool = True,
) -> dict[str, Train]:
    """The two trains of Wolf Creek on the legs of `zion_plant`. With `constant_flow` the bypass
    valves let through what the exchanger valves at `opening` hold back."""
    beside = bypass_opening(opening) if constant_flow else 0.0
    legs = {"rhr_1": ("hot_leg_1", (1, 2)), "rhr_4": ("hot_leg_4", (3, 4))}
    return {
        name: Train(
            hot_leg,
            tuple(f"cold_leg_{number}" for number in numbers),
            in_service=name in in_service,
            holds_temperature=holds_temperature,
            opening=opening,
            bypass_opening=beside,
        )
        for name, (hot_leg, numbers) in legs.items()
    }


@dataclass(frozen=True)
class BypassPipe:
    """The core's bypass as a pipe: its flow at full power, and there the pressure between the
    plena less the weight of its own water."""

    flow_kg_s: float
    flow_area_m2: float
    drop_pa: float
    density_kg_m3: float  # of its water there
    cells: int = 10


def with_bypass_pipe(base: loop.Plant, heated_length_m: float, bypass: BypassPipe) -> loop.Plant:
    """`base` with the pipe `core_bypass` beside the core, which takes over the core's walls."""
    components = dict(base.components)
    core = components["core"]
    assert isinstance(core, loop.Core)
    components["core"] = replace(core, walls={})
    components["core_bypass"] = loop.Pipe(
        length_m=heated_length_m,
        flow_area_m2=bypass.flow_area_m2,
        loss_coefficient=loss_coefficient(
            bypass.drop_pa, bypass.flow_kg_s, bypass.flow_area_m2, bypass.density_kg_m3
        ),
        inlet_elevation_m=0.0,
        outlet_elevation_m=heated_length_m,
        cells=bypass.cells,
        walls=core.walls,
    )
    return replace(
        base,
        components=components,
        connections=(
            *base.connections,
            *loop.chain("=lower_plenum", "core_bypass", "=upper_plenum"),
        ),
    )
