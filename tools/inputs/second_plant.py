# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The second plant: made-up loops for the second core (milestone 4 plan §3 4.1).

Every number is [OURS], chosen so that two pumps at about their rating carry the second core's
5000 kg/s at 565 K. It differs from Zion's plant where a program could have grown used to one
arrangement: two loops, of unequal length, one downcomer that both share below a mixing annulus,
suction legs without a low point, a pressure boundary on the second loop without a surge line, no
upper head, coarse pump curves. On request the loops have sectors in the plena, parts
of the plant walls of metal, and the pressure boundary is a pressurizer.
"""

from __future__ import annotations

import math
from dataclasses import replace
from typing import Final

from tools.inputs import plant as loop

LEG_ELEVATION_M: Final = 4.4
NOZZLE_ELEVATION_M: Final = 4.9
COLD_LEG_LENGTH_M: Final = {"a": 6.0, "b": 9.0}
SATURATED_ENTHALPY_J_KG: Final = 1.63e6  # water at 15.5 MPa

# [OURS] Made-up wall numbers of the second plant: the coefficient is one value for all walls.
WALL_COEFFICIENT_W_M2_K: Final = 5000.0
LAYER_M: Final = 0.005
PIPE_WALL_M: Final = 0.05
DOWNCOMER_WALL_M: Final = 0.2
DOWNCOMER_WALL_AREA_M2: Final = 50.0
MIXING_WIDTH: Final = 0.5  # two opposite loops mix more than four (milestone 4 plan §3 4.5)
BOILER_TUBE_WALL_M: Final = 0.002
STAINLESS: Final = "stainless_steel"
INCONEL: Final = "inconel"

# A pressurizer in proportion to Zion's, at the second core's 15.5 MPa.
PRESSURIZER: Final = loop.Pressurizer(
    volume_m3=12.0,
    water_volume_m3=7.0,
    proportional_heaters=loop.Heaters(100.0e3, none_at_pa=15.6e6, full_at_pa=15.4e6),
    backup_heaters=loop.Heaters(330.0e3, none_at_pa=15.22e6, full_at_pa=15.17e6),
    spray=loop.Spray(9.0, none_at_pa=15.68e6, full_at_pa=16.03e6, from_pipes=("cold_a", "cold_b")),
    relief_valves=loop.Valves(13.0, none_at_pa=16.2e6, full_at_pa=16.3e6),
    safety_valves=loop.Valves(38.0, none_at_pa=17.24e6, full_at_pa=17.75e6),
    relief_tank=loop.ReliefTank(
        12.0,
        water_volume_m3=9.0,
        temperature_k=322.0,
        pressure_pa=1.22e5,
        rupture_pressure_pa=7.9e5,
    ),
)

# Charging in proportion to the second plant's water, in the same places as Zion's, but the letdown
# leaves the suction leg.
CHARGING: Final = loop.Charging(
    into="cold_a",
    letdown_from="suction_a",
    flow_kg_s=1.2,
    temperature_k=520.0,
    seal_flow_kg_s=0.2,
    seal_temperature_k=330.0,
    largest_flow_kg_s=12.0,
    largest_letdown_kg_s=5.0,
    auxiliary_spray_temperature_k=330.0,
)

# [OURS] A made-up secondary side: each steam generator gives half of some 500 MW.
SHELL: Final = loop.Shell(
    volume_m3=60.0,
    full_load_water_volume_m3=22.0,
    no_load_water_volume_m3=38.0,
    full_steam_flow_kg_s=140.0,
)
STEAM_SIDE: Final = loop.SteamSide(
    feedwater=loop.Feedwater(
        steam_demand=(0.0, 0.2, 1.0),
        temperature_k=(330.0, 430.0, 500.0),
        control_time_s=60.0,
        largest_flow=1.3,
    ),
    valves={
        "dump": loop.SteamValve(
            capacity_kg_s=25.0,
            capacity_pressure_pa=6.0e6,
            shut_at_pa=7.8e6,
            open_at_pa=8.3e6,
            count=4,
        ),
        "relief": loop.SteamValve(
            capacity_kg_s=15.0,
            capacity_pressure_pa=8.0e6,
            shut_at_pa=8.4e6,
            open_at_pa=8.6e6,
            at=("boiler_a", "boiler_b"),
        ),
    },
)
SHELL_WALL_M: Final = 0.08
SHELL_WALL_AREA_M2: Final = 90.0

HEAD_CURVE: Final = loop.HomologousCurve(
    by_speed=((-1.0, 3.2), (0.0, 1.6), (0.5, 1.35), (1.0, 1.0)),
    by_forward_flow=((0.0, -1.0), (0.5, -0.3), (1.0, 1.0)),
    by_reversed_flow=((-1.0, 3.2), (-0.5, 2.0), (0.0, 1.3)),
)
TORQUE_CURVE: Final = loop.HomologousCurve(
    by_speed=((-1.0, 2.6), (0.0, 0.9), (1.0, 1.0)),
    by_forward_flow=((0.0, -0.8), (0.5, -0.1), (1.0, 1.0)),
    by_reversed_flow=((-1.0, 2.6), (0.0, 1.2)),
)


def _wall(metal_m3: float, area_m2: float, material: str) -> loop.Wall:
    """A wall of `metal_m3` wetted over `area_m2`; its thickness is the metal over the area."""
    thickness = metal_m3 / area_m2
    return loop.Wall(
        area_m2=area_m2,
        thickness_m=thickness,
        material=material,
        layers=max(1, math.ceil(thickness / LAYER_M)),
        heat_transfer_coefficient_w_m2_k=WALL_COEFFICIENT_W_M2_K,
    )


def _pipe_wall(flow_area_m2: float, wall_m: float, length_m: float) -> loop.Wall:
    """A steel pipe's wall on the water inside, the pipe's diameter from its flow area."""
    inner = 2.0 * math.sqrt(flow_area_m2 / math.pi)
    outer = inner + 2.0 * wall_m
    metal = 0.25 * math.pi * (outer**2 - inner**2) * length_m
    return _wall(metal, math.pi * inner * length_m, STAINLESS)


def _tube_wall() -> loop.Wall:
    """The boiler's tubes, 2600 of 0.018 m inside, wetted inside."""
    tubes, inner, length = 2600, 0.018, 12.6
    outer = inner + 2.0 * BOILER_TUBE_WALL_M
    metal = tubes * 0.25 * math.pi * (outer**2 - inner**2) * length
    return _wall(metal, tubes * math.pi * inner * length, INCONEL)


def _pressurizer(full_at_k: float | None) -> loop.Pressurizer:
    if full_at_k is None:
        return PRESSURIZER
    return replace(
        PRESSURIZER, water_volume_m3=PRESSURIZER.volume_m3, water_temperature_k=full_at_k
    )


def _shell(metal: bool) -> loop.Shell:
    walls = {"shell": _wall(SHELL_WALL_M * SHELL_WALL_AREA_M2, SHELL_WALL_AREA_M2, STAINLESS)}
    return replace(SHELL, walls=walls) if metal else SHELL


def _loop(name: str, metal: bool, secondary: bool) -> dict[str, loop.Component]:
    return {
        f"hot_{name}": loop.Pipe(
            length_m=5.0,
            flow_area_m2=0.3,
            loss_coefficient=0.5,
            inlet_elevation_m=LEG_ELEVATION_M,
            outlet_elevation_m=NOZZLE_ELEVATION_M,
            cells=3,
            side_position=0.75 if name == "b" else None,
            walls={"pipe": _pipe_wall(0.3, PIPE_WALL_M, 5.0)} if metal else {},
        ),
        f"boiler_{name}": loop.SteamGenerator(
            tube_count=2600,
            tube_inner_diameter_m=0.018,
            tube_length_m=12.6,
            tube_cells=8,
            inlet_plenum_volume_m3=2.5,
            outlet_plenum_volume_m3=3.0,
            loss_coefficient=14.0,
            conductance_w_k=1.1e7,
            nozzle_elevation_m=NOZZLE_ELEVATION_M,
            tube_sheet_elevation_m=6.0,
            tube_top_elevation_m=12.0,
            walls={"tubes": _tube_wall()} if metal else {},
            shell=_shell(metal) if secondary else None,
        ),
        f"suction_{name}": loop.Pipe(
            length_m=9.0,
            flow_area_m2=0.3,
            loss_coefficient=1.5,
            inlet_elevation_m=NOZZLE_ELEVATION_M,
            outlet_elevation_m=LEG_ELEVATION_M,
            cells=4,
        ),
        f"pump_{name}": loop.Pump(
            elevation_m=LEG_ELEVATION_M,
            volume_m3=0.8,
            rated_head_m=55.0,
            rated_flow_m3_s=3.4,
            rated_speed_rad_s=155.0,
            rated_torque_n_m=1.1e4,
            rated_density_kg_m3=750.0,
            inertia_kg_m2=900.0,
            head_curve=HEAD_CURVE,
            torque_curve=TORQUE_CURVE,
        ),
        f"cold_{name}": loop.Pipe(
            length_m=COLD_LEG_LENGTH_M[name],
            flow_area_m2=0.28,
            loss_coefficient=0.8,
            inlet_elevation_m=LEG_ELEVATION_M,
            outlet_elevation_m=LEG_ELEVATION_M,
            cells=3,
        ),
    }


def _downcomer(metal: bool, loops: int) -> loop.Pipe:
    """The downcomer, or the part of one of `loops`."""
    area = 2.5 / loops
    wetted = DOWNCOMER_WALL_AREA_M2 / loops
    walls = {"vessel": _wall(DOWNCOMER_WALL_M * wetted, wetted, STAINLESS)}
    return loop.Pipe(
        length_m=LEG_ELEVATION_M,
        flow_area_m2=area,
        loss_coefficient=15.0,
        inlet_elevation_m=LEG_ELEVATION_M,
        outlet_elevation_m=0.0,
        cells=5,
        walls=walls if metal else {},
    )


def plant(
    heated_length_m: float,
    *,
    sectors: bool = False,
    metal: bool = False,
    core_metal: bool = False,
    pressurizer: bool = False,
    charging: bool = False,
    secondary: bool = False,
    full_at_k: float | None = None,
) -> loop.Plant:
    """The two loops around a core of `heated_length_m`, at most 4.4 m. With `sectors` each loop has
    its own half of the downcomer and its own part of the plena, opposite to the other's; `metal`
    gives the hot legs, tubes and downcomer walls, `core_metal` the core's bypass, which it must
    have; `pressurizer` puts one in the place of the pressure boundary, with `full_at_k`
    full of water of that temperature; `charging` lets water in and out;
    `secondary` gives the steam generators a secondary side."""

    def shares(part: str) -> loop.Sectors | None:
        if not sectors:
            return None
        return loop.Sectors(
            component=(f"{part}_a", f"{part}_b"),
            direction_degree=(0.0, 180.0),
            mixing_width=MIXING_WIDTH,
        )

    core_walls = {"barrel": _wall(0.8, 30.0, STAINLESS)} if core_metal else {}
    components: dict[str, loop.Component] = {
        "bottom": loop.Plenum(
            volume_m3=9.0,
            bottom_elevation_m=-1.5,
            top_elevation_m=0.0,
            sectors=shares("downcomer"),
        ),
        "core": loop.Core(walls=core_walls),
        "top": loop.Plenum(
            volume_m3=8.0,
            bottom_elevation_m=heated_length_m,
            top_elevation_m=5.0,
            sectors=shares("hot"),
        ),
        "pressure": (
            _pressurizer(full_at_k)
            if pressurizer
            else loop.PressureBoundary(SATURATED_ENTHALPY_J_KG)
        ),
    }
    connections = loop.chain("=bottom", "core", "=top")
    if not sectors:
        components["annulus"] = loop.Plenum(
            volume_m3=1.5, bottom_elevation_m=4.0, top_elevation_m=4.8
        )
        components["downcomer"] = _downcomer(metal, 1)
        connections = loop.chain("=annulus", "downcomer", "=bottom") + connections
    for name in COLD_LEG_LENGTH_M:
        components |= _loop(name, metal, secondary)
        legs = [f"{part}_{name}" for part in ("hot", "boiler", "suction", "pump", "cold")]
        if sectors:
            components[f"downcomer_{name}"] = _downcomer(metal, len(COLD_LEG_LENGTH_M))
            connections += loop.chain("=top", *legs, f"downcomer_{name}", "=bottom")
        else:
            connections += loop.chain("=top", *legs, "=annulus")
    connections.append(("hot_b.side", "pressure"))
    return loop.Plant(
        components=components,
        connections=tuple(connections),
        charging=CHARGING if charging else None,
        steam_side=STEAM_SIDE if secondary else None,
    )
