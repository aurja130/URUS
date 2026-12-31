# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Plants put together from parts: a heat exchanger from its tubes, and a pressurized water reactor
with any number of equal loops from the parts of one (milestone 5 plan §2.1).

The numbers are the caller's; what is derived from them is stated in each function.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, replace

from tools.inputs import plant as loop


@dataclass(frozen=True)
class Tubes:
    """The tubes of one heat exchanger and the water around them."""

    count: int
    inner_diameter_m: float
    wall_m: float
    length_m: float
    shell_flow_area_m2: float
    material: str  # of the tubes, as Wall.material
    inside_coefficient_w_m2_k: float
    outside_coefficient_w_m2_k: float
    loss_coefficient_inside: float
    loss_coefficient_shell: float


@dataclass(frozen=True)
class HeatExchanger:
    """The pipes `<name>_tubes` and `<name>_shell` and what joins them."""

    components: Mapping[str, loop.Component]
    heat_connections: Mapping[str, loop.HeatConnection]


def heat_exchanger(
    name: str,
    tubes: Tubes,
    *,
    elevation_m: float,
    cells: int,
    layers: int = 2,
    count: int = 1,
    counterflow: bool = True,
) -> HeatExchanger:
    """A level heat exchanger, or `count` equal ones in parallel. Its wall is a slab of the area at
    the mean radius of the tubes; the coefficients, which belong to the true surfaces, are given on
    that area, so that the resistances of both films are those of the tubes."""
    mean_m = tubes.inner_diameter_m + tubes.wall_m
    outer_m = tubes.inner_diameter_m + 2.0 * tubes.wall_m

    def pipe(area_m2: float, loss: float) -> loop.Pipe:
        return loop.Pipe(
            length_m=tubes.length_m,
            flow_area_m2=area_m2,
            loss_coefficient=loss,
            inlet_elevation_m=elevation_m,
            outlet_elevation_m=elevation_m,
            cells=cells,
            count=count,
        )

    inside = tubes.count * math.pi / 4.0 * tubes.inner_diameter_m**2
    wall = loop.DividingWall(
        area_m2=tubes.count * math.pi * mean_m * tubes.length_m,
        thickness_m=tubes.wall_m,
        material=tubes.material,
        layers=layers,
        heat_transfer_coefficient_from_w_m2_k=(
            tubes.inside_coefficient_w_m2_k * tubes.inner_diameter_m / mean_m
        ),
        heat_transfer_coefficient_to_w_m2_k=tubes.outside_coefficient_w_m2_k * outer_m / mean_m,
    )
    return HeatExchanger(
        components={
            f"{name}_tubes": pipe(inside, tubes.loss_coefficient_inside),
            f"{name}_shell": pipe(tubes.shell_flow_area_m2, tubes.loss_coefficient_shell),
        },
        heat_connections={
            name: loop.HeatConnection(
                from_pipe=f"{name}_tubes",
                to_pipe=f"{name}_shell",
                arrangement="counterflow" if counterflow else "parallel",
                wall=wall,
            )
        },
    )


@dataclass(frozen=True)
class PrimaryLoop:
    """The parts of one loop, in flow order from the upper plenum to the downcomer."""

    hot_leg: loop.Pipe
    steam_generator: loop.SteamGenerator
    suction: tuple[loop.Pipe, ...]
    pump: loop.Pump
    cold_leg: loop.Pipe


@dataclass(frozen=True)
class Vessel:
    """The parts that all loops share; `downcomer` is the whole of it."""

    lower_plenum: loop.Plenum
    core: loop.Core
    upper_plenum: loop.Plenum
    downcomer: loop.Pipe


def westinghouse_plant(
    one: PrimaryLoop,
    vessel: Vessel,
    loops: int,
    *,
    pressure: loop.Pressurizer | loop.PressureBoundary,
    surge_line: loop.Pipe,
    surge_position: float,
    mixing_width: float | None = None,
) -> loop.Plant:
    """`loops` equal loops `_1`, `_2`, ... evenly around a core. Each has its part of the downcomer,
    with an equal share of its flow area and walls. The surge line leaves the hot leg of the last
    loop at `surge_position`. With `mixing_width` the plena have sectors per loop."""

    def sectors(part: str) -> loop.Sectors | None:
        if mixing_width is None:
            return None
        return loop.Sectors(
            component=tuple(f"{part}_{number}" for number in range(1, loops + 1)),
            direction_degree=tuple(360.0 * number / loops for number in range(loops)),
            mixing_width=mixing_width,
        )

    share = replace(
        vessel.downcomer,
        flow_area_m2=vessel.downcomer.flow_area_m2 / loops,
        walls={
            name: replace(wall, area_m2=wall.area_m2 / loops)
            for name, wall in vessel.downcomer.walls.items()
        },
    )
    components: dict[str, loop.Component] = {
        "lower_plenum": replace(vessel.lower_plenum, sectors=sectors("downcomer")),
        "core": vessel.core,
        "upper_plenum": replace(vessel.upper_plenum, sectors=sectors("hot_leg")),
        "surge_line": surge_line,
        "pressure": pressure,
    }
    connections = loop.chain("=lower_plenum", "core", "=upper_plenum")
    for number in range(1, loops + 1):
        hot_leg = one.hot_leg
        if number == loops:
            hot_leg = replace(hot_leg, side_position=surge_position)
        parts: dict[str, loop.Component] = {
            "hot_leg": hot_leg,
            "steam_generator": one.steam_generator,
            **{f"suction_{place}": pipe for place, pipe in enumerate(one.suction, start=1)},
            "pump": one.pump,
            "cold_leg": one.cold_leg,
            "downcomer": share,
        }
        components |= {f"{part}_{number}": data for part, data in parts.items()}
        names = [f"{part}_{number}" for part in parts]
        connections += loop.chain("=upper_plenum", *names, "=lower_plenum")
    connections.append((f"hot_leg_{loops}.side", "surge_line.inlet"))
    connections += loop.chain("surge_line", "=pressure")
    return loop.Plant(components=components, connections=tuple(connections))
