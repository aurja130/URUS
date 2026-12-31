# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Three plants that no part of the engine was written for (milestone 5 plan §3 5.1).

Usage (from the repository root)::

    python3 -m tools.inputs.example_plants <directory> [--library <file>]

writes `three_loops.h5`, `heated_loop.h5` and `two_circuits.h5`; the first needs the library of the
second core. All numbers are [OURS]: made up, of the size of the second plant (`second_plant`).
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from dataclasses import replace
from pathlib import Path
from typing import Final

from tools.inputs import plant as loop
from tools.inputs import plant_blocks as blocks
from tools.inputs import problem_input as pi
from tools.inputs import second_core, second_plant

COLD_WATER_J_KG: Final = 4.0e5


def three_loops(heated_length_m: float) -> loop.Plant:
    """Three equal loops around the second core, from the parts of the second plant."""
    two = second_plant.plant(heated_length_m).components
    hot, suction, cold = (two[f"{part}_a"] for part in ("hot", "suction", "cold"))
    boiler, pump, downcomer = two["boiler_a"], two["pump_a"], two["downcomer"]
    bottom, core, top, pressure = (two[name] for name in ("bottom", "core", "top", "pressure"))
    assert isinstance(hot, loop.Pipe) and isinstance(suction, loop.Pipe)
    assert isinstance(cold, loop.Pipe) and isinstance(downcomer, loop.Pipe)
    assert isinstance(boiler, loop.SteamGenerator) and isinstance(pump, loop.Pump)
    assert isinstance(bottom, loop.Plenum) and isinstance(top, loop.Plenum)
    assert isinstance(core, loop.Core) and isinstance(pressure, loop.PressureBoundary)
    line = loop.Pipe(
        length_m=6.0,
        flow_area_m2=0.05,
        loss_coefficient=1.0,
        inlet_elevation_m=0.5 * (hot.inlet_elevation_m + hot.outlet_elevation_m),
        outlet_elevation_m=8.0,
        cells=2,
    )
    return blocks.westinghouse_plant(
        blocks.PrimaryLoop(
            hot_leg=hot,
            steam_generator=boiler,
            suction=(suction,),
            pump=replace(pump, rated_flow_m3_s=pump.rated_flow_m3_s * 2.0 / 3.0),
            cold_leg=cold,
        ),
        blocks.Vessel(lower_plenum=bottom, core=core, upper_plenum=top, downcomer=downcomer),
        3,
        pressure=pressure,
        surge_line=line,
        surge_position=0.5,
        mixing_width=0.4,
    )


def _pipe(length_m: float, start_m: float, end_m: float, **more: float) -> loop.Pipe:
    return loop.Pipe(
        length_m=length_m,
        flow_area_m2=0.05,
        loss_coefficient=2.0,
        inlet_elevation_m=start_m,
        outlet_elevation_m=end_m,
        cells=4,
        **more,  # pyright: ignore[reportArgumentType]
    )


def _exchanger(elevation_m: float) -> blocks.HeatExchanger:
    return blocks.heat_exchanger(
        "cooler",
        blocks.Tubes(
            count=400,
            inner_diameter_m=0.016,
            wall_m=0.0015,
            length_m=6.0,
            shell_flow_area_m2=0.15,
            material="stainless_steel",
            inside_coefficient_w_m2_k=4000.0,
            outside_coefficient_w_m2_k=3000.0,
            loss_coefficient_inside=4.0,
            loss_coefficient_shell=3.0,
        ),
        elevation_m=elevation_m,
        cells=6,
    )


def _service_water(shell: str) -> tuple[dict[str, loop.Component], list[tuple[str, str]]]:
    """Water of another system through the pipe `shell`."""
    components: dict[str, loop.Component] = {
        "service_water": loop.WaterSource(flow_kg_s=120.0, temperature_k=300.0),
        "service_outlet": loop.PressureBoundary(COLD_WATER_J_KG, pressure_pa=5.0e5),
    }
    return components, [
        ("service_water", f"{shell}.inlet"),
        (f"{shell}.outlet", "service_outlet"),
    ]


def heated_loop() -> loop.Plant:
    """Heaters below, a cooler above, and a valve; no pump and no core."""
    cooler = _exchanger(12.0)
    service, joints = _service_water("cooler_shell")
    components: dict[str, loop.Component] = {
        "heaters": _pipe(4.0, 0.0, 3.0, heat_w=3.0e6),
        "riser": replace(_pipe(10.0, 3.0, 12.0), side_position=1.0),
        "downcomer": _pipe(14.0, 12.0, 0.0),
        "valve": loop.Valve(
            elevation_m=0.0, volume_m3=0.05, flow_area_m2=0.05, loss_coefficient=1.0
        ),
        "surge_line": _pipe(2.0, 12.0, 13.0),
        "tank": loop.PressureBoundary(COLD_WATER_J_KG, pressure_pa=6.0e6),
        **service,
        **cooler.components,
    }
    around = ("heaters", "riser", "cooler_tubes", "downcomer", "valve", "heaters")
    connections = [*loop.chain(*around), ("riser.side", "surge_line.inlet")]
    connections += [*loop.chain("surge_line", "=tank"), *joints]
    return loop.Plant(components, tuple(connections), heat_connections=cooler.heat_connections)


def two_circuits() -> loop.Plant:
    """A pumped circuit with heaters gives its heat to a second pumped circuit, which gives it to
    service water: two closed circuits and an open one."""
    cooler = _exchanger(2.0)
    service, joints = _service_water("cooler_shell")
    curve = second_plant.HEAD_CURVE

    def pump(flow_m3_s: float) -> loop.Pump:
        return loop.Pump(
            elevation_m=0.0,
            volume_m3=0.05,
            rated_head_m=30.0,
            rated_flow_m3_s=flow_m3_s,
            rated_speed_rad_s=300.0,
            rated_torque_n_m=1.2e5 * flow_m3_s / 100.0,
            rated_density_kg_m3=950.0,
            inertia_kg_m2=5.0,
            head_curve=curve,
            torque_curve=second_plant.TORQUE_CURVE,
        )

    components: dict[str, loop.Component] = {**service, **cooler.components}
    connections = joints
    for name, flow, pressure in (("hot", 0.15, 6.0e6), ("middle", 0.1, 2.0e6)):
        heat = {"heat_w": 5.0e6} if name == "hot" else {}
        components |= {
            f"{name}_pump": pump(flow),
            f"{name}_rise": replace(_pipe(5.0, 0.0, 2.0, **heat), side_position=1.0),
            f"{name}_across": _pipe(6.0, 2.0, 2.0),
            f"{name}_fall": _pipe(5.0, 2.0, 0.0),
            f"{name}_line": _pipe(2.0, 2.0, 3.0),
            f"{name}_tank": loop.PressureBoundary(COLD_WATER_J_KG, pressure_pa=pressure),
        }
        connections += [(f"{name}_rise.side", f"{name}_line.inlet")]
        connections += loop.chain(f"{name}_line", f"={name}_tank")
    connections += loop.chain("hot_pump", "hot_rise", "hot_across", "hot_fall", "hot_pump")
    connections += loop.chain(
        "middle_pump", "middle_rise", "middle_across", "cooler_tubes", "middle_fall", "middle_pump"
    )
    between = loop.HeatConnection(
        from_pipe="hot_across",
        to_pipe="middle_across",
        arrangement="counterflow",
        conductance_w_k=1.5e5,
        reference_flow_kg_s=100.0,
        flow_exponent=0.8,
    )
    return loop.Plant(
        components,
        tuple(connections),
        heat_connections={"between": between, **cooler.heat_connections},
    )


def write_all(directory: Path, library: Path) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    trip = second_core.TransientCase(
        end_s=10.0,
        step_s=0.25,
        pumps={"pump_2": pi.PumpSchedule(trip_time_s=1.0)},
        feedback=True,
    )
    with tempfile.TemporaryDirectory() as scratch:
        path = second_core.write_case(
            "second_core", Path(scratch), library=library, plant=True, transient=trip
        )
        problem = pi.read_problem_input(path)
        own = pi.PlantDocument(three_loops(pi.heated_length_m(problem.reactor)))
        pi.write_problem_input(replace(problem, plant=own), directory / "three_loops.h5")
    course = pi.KnobTable
    pi.write_plant_problem(
        directory / "heated_loop.h5",
        heated_loop(),
        step_end_time_s=(600.0, 3600.0),
        step_size_s=(5.0, 50.0),
        schedules=pi.Schedules(
            heaters={"heaters": course((0.0, 60.0), (1.0, 0.5))},
            valves={"valve": course((0.0, 600.0, 660.0), (1.0, 1.0, 0.2))},
        ),
    )
    pi.write_plant_problem(
        directory / "two_circuits.h5",
        two_circuits(),
        step_end_time_s=(30.0, 1800.0),
        step_size_s=(0.5, 30.0),
        schedules=pi.Schedules(
            pumps={"middle_pump": pi.PumpSchedule(trip_time_s=5.0)},
            heaters={"hot_rise": course((0.0, 5.0, 6.0), (1.0, 1.0, 0.1))},
        ),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m tools.inputs.example_plants")
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--library",
        type=Path,
        default=Path("external/BEAVRS_minimal/second_core_library.hdf5"),
    )
    arguments = parser.parse_args(argv)
    write_all(arguments.directory, arguments.library)
    return 0


if __name__ == "__main__":
    sys.exit(main())
