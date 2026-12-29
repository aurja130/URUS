# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The second plant: made-up loops for the second core (milestone 4 plan §3 4.1).

Every number is [OURS], chosen so that two pumps at about their rating carry the second core's
5000 kg/s at 565 K. It differs from Zion's plant where a program could have grown used to one
arrangement: two loops, of unequal length, one downcomer that both share below a mixing annulus,
suction legs without a low point, a pressure boundary on the second loop without a surge line, no
upper head, coarse pump curves.
"""

from __future__ import annotations

from typing import Final

from tools.inputs import plant as loop

LEG_ELEVATION_M: Final = 4.4
NOZZLE_ELEVATION_M: Final = 4.9
COLD_LEG_LENGTH_M: Final = {"a": 6.0, "b": 9.0}
SATURATED_ENTHALPY_J_KG: Final = 1.63e6  # water at 15.5 MPa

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


def _loop(name: str) -> dict[str, loop.Component]:
    return {
        f"hot_{name}": loop.Pipe(
            length_m=5.0,
            flow_area_m2=0.3,
            loss_coefficient=0.5,
            inlet_elevation_m=LEG_ELEVATION_M,
            outlet_elevation_m=NOZZLE_ELEVATION_M,
            cells=3,
            side_position=0.75 if name == "b" else None,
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


def plant(heated_length_m: float) -> loop.Plant:
    """The two loops around a core of `heated_length_m`, at most 4.4 m."""
    components: dict[str, loop.Component] = {
        "bottom": loop.Plenum(volume_m3=9.0, bottom_elevation_m=-1.5, top_elevation_m=0.0),
        "core": loop.Core(),
        "top": loop.Plenum(volume_m3=8.0, bottom_elevation_m=heated_length_m, top_elevation_m=5.0),
        "annulus": loop.Plenum(volume_m3=1.5, bottom_elevation_m=4.0, top_elevation_m=4.8),
        "downcomer": loop.Pipe(
            length_m=LEG_ELEVATION_M,
            flow_area_m2=2.5,
            loss_coefficient=15.0,
            inlet_elevation_m=LEG_ELEVATION_M,
            outlet_elevation_m=0.0,
            cells=5,
        ),
        "pressure": loop.PressureBoundary(SATURATED_ENTHALPY_J_KG),
    }
    connections = loop.chain("=annulus", "downcomer", "=bottom")
    connections += loop.chain("=bottom", "core", "=top")
    for name in COLD_LEG_LENGTH_M:
        components |= _loop(name)
        legs = (f"{part}_{name}" for part in ("hot", "boiler", "suction", "pump", "cold"))
        connections += loop.chain("=top", *legs, "=annulus")
    connections.append(("hot_b.side", "pressure"))
    return loop.Plant(components=components, connections=tuple(connections))
