# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the steady primary loop (milestone 4.2, TM Section 17).

The equations are those of TM Section 17.1, 17.4, 17.5 and 17.8; the method is another than the
engine's Newton iteration on all unknowns. For a pump speed, a division of the flow and a secondary
temperature the enthalpy is marched around the loops cell by cell, each tube cell by its own root;
then the pressure is marched from the upper plenum. Three nested bracketing roots close it: the
secondary temperature, so that the loops return the core's inlet enthalpy; the division of the flow,
so that parallel ways lose the same pressure; the speed, so that the way round closes.
`residuals` then evaluates every balance from the results alone, connection by connection.

With pumps at rest the water has no march, since loops may run backwards: `one_pump_at_rest` and
`circulation_2`, `_3` and `_5` are solved by Newton's method with a dense matrix of differences on
`balances`, the check of the results, from a start that is no solution.

Cases: `zion_merged`, the generic four-loop plant as one merged loop, whose upper head passes some
water by the core; `unequal_loops`, the second plant with a tighter cold leg and a smaller steam
generator in one of its two loops, so that they differ in flow and in temperature;
`one_pump_at_rest`, the generic plant with three merged loops and one whose pump stands;
`circulation_<n>`, the merged plant without its upper head, with its pumps at rest at n per cent of
full power, whose core loses pressure by its weight and with the square of the flow. The cores of
the others are plain constants. The file holds the whole plant, so that the engine's test reads all
of its input from it. Water comes from IF97 region 1 in `coolant_channel`. This module shares no
code with the engine.

`python3 -m tools.references.primary_loop` writes tests/verification/primary_loop_reference.csv.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, fields, replace
from functools import lru_cache
from itertools import pairwise
from pathlib import Path
from typing import Final, cast

import numpy as np

from tools.inputs import plant as loop
from tools.inputs import second_plant, zion_plant
from tools.references import coolant_channel as water

DESCRIPTION: Final = "Independent reference of the steady primary loop (milestone 4.2)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "primary_loop_reference.csv"
CSV_COLUMNS: Final = ("case", "object", "member", "index", "value")
GRAVITY_M_S2: Final = 9.80665
RESIDUAL_LIMIT: Final = 1e-11

type Row = tuple[str, str, str, int, str]


@dataclass(frozen=True)
class CoreState:
    system_pressure_pa: float
    inlet_temperature_k: float
    flow_kg_s: float
    heat_w: float
    pressure_drop_pa: float
    heated_length_m: float

    @property
    def inlet_enthalpy(self) -> float:
        return water.region1_enthalpy(self.system_pressure_pa, self.inlet_temperature_k)


@dataclass(frozen=True)
class Layout:
    """The ways of a plant: parallel loops from the upper plenum to where they meet, on through the
    downcomer and the lower plenum to the core; a way past the core from the downcomer's side."""

    loops: tuple[tuple[str, ...], ...]
    meeting: tuple[str, ...]  # a plenum before the downcomer, or nothing
    downcomer: str
    to_core: tuple[str, ...]
    upper_plenum: str
    past_core: tuple[str, ...]
    surge: tuple[str, ...]  # the pipes from the side of the first or last loop's hot leg


@dataclass(frozen=True)
class Case:
    plant: loop.Plant
    core: CoreState
    layout: Layout | None  # None: solved by balances alone
    at_rest: tuple[str, ...] = ()  # pumps
    # Only with all pumps at rest, when the core's flow is a result: K of the core's loss
    # K W^2 / density of the inlet, beside the weight of water at the core's mean enthalpy.
    core_loss_per_m4: float | None = None


@dataclass
class Solution:
    relative_speed: float = 0.0  # of the running pumps
    secondary_temperature: float = 0.0
    heat_load: float = 0.0
    pump_power: float = 0.0
    enthalpy: dict[str, list[float]] = field(default_factory=dict[str, list[float]])
    pressure: dict[str, list[float]] = field(default_factory=dict[str, list[float]])
    flow: list[float] = field(default_factory=list[float])  # per connection


def cases() -> dict[str, Case]:
    zion = Case(
        plant=zion_plant.plant(3.6576, merged=True),
        core=CoreState(15.511e6, 549.93, 17010.0, 3250.0e6, 100.3e3, 3.6576),
        layout=Layout(
            loops=(
                ("hot_leg", "steam_generator", "suction_down", "suction_up", "pump", "cold_leg"),
            ),
            meeting=(),
            downcomer="downcomer",
            to_core=("lower_plenum", "core_inlet"),
            upper_plenum="upper_plenum",
            past_core=("head_inlet", "upper_head", "head_outlet"),
            surge=("surge_line",),
        ),
    )
    plant = second_plant.plant(3.0)
    cold, boiler = plant.components["cold_b"], plant.components["boiler_b"]
    assert isinstance(cold, loop.Pipe)
    assert isinstance(boiler, loop.SteamGenerator)
    changed = {
        "cold_b": replace(cold, loss_coefficient=4.0),
        "boiler_b": replace(boiler, conductance_w_k=0.6 * boiler.conductance_w_k),
    }
    unequal = Case(
        plant=replace(plant, components={**plant.components, **changed}),
        core=CoreState(15.5e6, 560.0, 4800.0, 850.0e6, 90.0e3, 3.0),
        layout=Layout(
            loops=tuple(
                tuple(f"{part}_{name}" for part in ("hot", "boiler", "suction", "pump", "cold"))
                for name in ("a", "b")
            ),
            meeting=("annulus",),
            downcomer="downcomer",
            to_core=("bottom",),
            upper_plenum="top",
            past_core=(),
            surge=(),
        ),
    )
    # The loss of the core at full flow without the weight of its water, on the inlet's density.
    full = zion.core
    mean = full.inlet_enthalpy + 0.5 * full.heat_w / full.flow_kg_s
    weight = density(full.system_pressure_pa, mean) * GRAVITY_M_S2 * full.heated_length_m
    loss = (full.pressure_drop_pa - weight) / full.flow_kg_s**2
    loss *= density(full.system_pressure_pa, full.inlet_enthalpy)
    circulating = {
        f"circulation_{percent}": Case(
            plant=_without_head(zion.plant),
            core=replace(full, heat_w=0.01 * percent * full.heat_w),
            layout=None,
            at_rest=("pump",),
            core_loss_per_m4=loss,
        )
        for percent in (2, 3, 5)
    }
    resting = Case(plant=_one_loop_apart(zion.plant), core=full, layout=None, at_rest=("pump_d",))
    return {
        "zion_merged": zion,
        "unequal_loops": unequal,
        "one_pump_at_rest": resting,
        **circulating,
    }


def _without_head(plant: loop.Plant) -> loop.Plant:
    """The plant without the way through the upper head: without pumps its water stands still, at a
    temperature that no balance settles."""
    gone = {"head_inlet", "upper_head", "head_outlet"}
    downcomer = plant.components["downcomer"]
    assert isinstance(downcomer, loop.Pipe)
    return replace(
        plant,
        components={name: part for name, part in plant.components.items() if name not in gone}
        | {"downcomer": replace(downcomer, side_position=None)},
        connections=tuple(
            ends
            for ends in plant.connections
            if not gone & {text.partition(".")[0] for text in ends}
        ),
    )


def _one_loop_apart(merged: loop.Plant) -> loop.Plant:
    """The merged plant with one of the parallel loops, its parts named `_d`, beside the others."""
    components: dict[str, loop.Component] = {}
    many = {name for name, part in merged.components.items() if getattr(part, "count", 1) > 1}
    for name, part in merged.components.items():
        if name not in many:
            components[name] = part
            continue
        assert not isinstance(part, loop.Core | loop.PressureBoundary)
        components[name] = replace(part, count=part.count - 1)
        alone = replace(part, count=1)
        # The surge line stays with the merged loops; other sides serve every loop.
        if isinstance(alone, loop.Pipe) and name == "hot_leg":
            alone = replace(alone, side_position=None)
        components[f"{name}_d"] = alone
    connections: list[tuple[str, str]] = []
    for source, target in merged.connections:
        connections.append((source, target))
        ends = [text.partition(".") for text in (source, target)]
        if source == "hot_leg.side" or not any(name in many for name, _, _ in ends):
            continue
        copied = [
            f"{name}_d{dot}{end}" if name in many else f"{name}{dot}{end}"
            for name, dot, end in ends
        ]
        connections.append((copied[0], copied[1]))
    return replace(merged, components=components, connections=tuple(connections))


# ----- Roots and water ------------------------------------------------------------------------


def root(function: Callable[[float], float], low: float, high: float) -> float:
    """A bracketed root to the last digits: regula falsi steps (Illinois), with a bisection whenever
    three of them have not halved the bracket."""
    f_low, f_high = function(low), function(high)
    if f_low == 0.0:
        return low
    if f_high == 0.0:
        return high
    if (f_low > 0.0) == (f_high > 0.0):
        raise ValueError(f"no sign change on [{low}, {high}]: {f_low}, {f_high}")
    side, checked, width = 0, 0, high - low
    best, f_best = (low, abs(f_low)) if abs(f_low) < abs(f_high) else (high, abs(f_high))
    for _ in range(400):
        checked += 1
        middle = (low * f_high - high * f_low) / (f_high - f_low)
        if checked == 3:
            if high - low > 0.5 * width:
                middle = 0.5 * (low + high)
            checked, width = 0, high - low
        if not low < middle < high:
            middle = 0.5 * (low + high)
            if not low < middle < high:
                break
        value = function(middle)
        if abs(value) < f_best:
            best, f_best = middle, abs(value)
        if value == 0.0 or high - low < 4.0 * math.ulp(high):
            break
        if (value > 0.0) == (f_high > 0.0):
            high, f_high = middle, value
            f_low = 0.5 * f_low if side == 1 else f_low
            side = 1
        else:
            low, f_low = middle, value
            f_high = 0.5 * f_high if side == -1 else f_high
            side = -1
    return best


@lru_cache(maxsize=200000)
def temperature(pressure: float, enthalpy: float) -> float:
    """T(p, h) by Newton's method to round-off."""
    result = 570.0
    for _ in range(12):
        step = (enthalpy - water.region1_enthalpy(pressure, result)) / water.region1_cp(
            pressure, result
        )
        result += step
        if abs(step) < 1e-12 * result:
            break
    return result


@lru_cache(maxsize=200000)
def density(pressure: float, enthalpy: float) -> float:
    return water.region1_density(pressure, temperature(pressure, enthalpy))


# ----- The parts of a plant (TM 17.1) ---------------------------------------------------------


@dataclass(frozen=True)
class Piece:
    """The cells of one component: heights of their middles, heights of the borders (the ends
    included), and half a cell's loss, drop = loss W^2 / rho, on either side of each border."""

    middles: tuple[float, ...]
    borders: tuple[float, ...]
    before: tuple[float, ...]  # per border, the half cell upstream of it; 0 at the inlet
    after: tuple[float, ...]  # and downstream; 0 at the outlet


def piece(part: loop.Component) -> Piece:
    if isinstance(part, loop.Pipe):
        n = part.cells
        whole = part.flow_area_m2 * part.count
        half = part.loss_coefficient / (2.0 * n) / (2.0 * whole**2)

        def pipe_height(place: float) -> float:
            return part.inlet_elevation_m * (1.0 - place) + part.outlet_elevation_m * place

        return Piece(
            middles=tuple(pipe_height((k + 0.5) / n) for k in range(n)),
            borders=tuple(pipe_height(k / n) for k in range(n + 1)),
            before=(0.0, *[half] * n),
            after=(*[half] * n, 0.0),
        )
    if isinstance(part, loop.Plenum):
        middle = 0.5 * (part.bottom_elevation_m + part.top_elevation_m)
        return Piece((middle,), (math.nan, math.nan), (0.0, 0.0), (0.0, 0.0))
    if isinstance(part, loop.Pump):
        height = part.elevation_m
        return Piece((height,), (height, height), (0.0, 0.0), (0.0, 0.0))
    assert isinstance(part, loop.SteamGenerator)
    n = part.tube_cells
    area = part.count * part.tube_count * math.pi * (0.5 * part.tube_inner_diameter_m) ** 2
    half = part.loss_coefficient / (2.0 * n) / (2.0 * area**2)
    sheet, top = part.tube_sheet_elevation_m, part.tube_top_elevation_m

    def tube_height(place: float) -> float:
        up = 2.0 * place if place <= 0.5 else 2.0 - 2.0 * place
        return sheet * (1.0 - up) + top * up

    plenum = 0.5 * (part.nozzle_elevation_m + sheet)
    return Piece(
        middles=(plenum, *(tube_height((k + 0.5) / n) for k in range(n)), plenum),
        borders=(
            part.nozzle_elevation_m,
            *(tube_height(k / n) for k in range(n + 1)),
            part.nozzle_elevation_m,
        ),
        before=(0.0, 0.0, *[half] * n, 0.0),
        after=(0.0, *[half] * n, 0.0, 0.0),
    )


def interpolate(table: Sequence[loop.Point], argument: float) -> float:
    for (x0, y0), (x1, y1) in pairwise(table):
        if x0 <= argument <= x1:
            return (y0 * (x1 - argument) + y1 * (argument - x0)) / (x1 - x0)
    raise ValueError(f"argument {argument} outside the curve")


def curve(curve_of: loop.HomologousCurve, flow: float, speed: float) -> float:
    """TM 17.4 at a relative flow and speed."""
    if abs(flow) <= speed:
        return speed**2 * interpolate(curve_of.by_speed, flow / speed)
    table = curve_of.by_forward_flow if flow > 0.0 else curve_of.by_reversed_flow
    return flow**2 * interpolate(table, speed / flow)


# ----- The march ------------------------------------------------------------------------------


class March:
    def __init__(self, case: Case) -> None:
        self.case = case
        self.core = case.core
        self.parts = case.plant.components
        self.pressure = case.core.system_pressure_pa
        self.inlet = case.core.inlet_enthalpy
        self.pieces: Mapping[str, Piece] = {
            name: piece(part)
            for name, part in self.parts.items()
            if not isinstance(part, loop.Core | loop.PressureBoundary)
        }

    @property
    def layout(self) -> Layout:
        assert self.case.layout is not None, "only a case with a layout can be marched"
        return self.case.layout

    def pump_flow(self, pump: loop.Pump, flow: float, enthalpy: float) -> float:
        return flow / (density(self.pressure, enthalpy) * pump.count * pump.rated_flow_m3_s)

    def pump_power(self, pump: loop.Pump, flow: float, speed: float, enthalpy: float) -> float:
        rho = density(self.pressure, enthalpy)
        torque = curve(pump.torque_curve, self.pump_flow(pump, flow, enthalpy), speed)
        torque *= pump.rated_torque_n_m * rho / pump.rated_density_kg_m3
        return pump.count * torque * speed * pump.rated_speed_rad_s

    def tubes(
        self, part: loop.SteamGenerator, flow: float, enthalpy: float, secondary: float
    ) -> list[float]:
        """The enthalpies along the tubes; each cell: flow (h_before - h) = UA (T(h) - T_sec)."""
        conductance = part.conductance_w_k * part.count / part.tube_cells
        result: list[float] = []
        t = temperature(self.pressure, enthalpy)
        for _ in range(part.tube_cells):
            for _ in range(30):
                h = water.region1_enthalpy(self.pressure, t)
                excess = flow * (enthalpy - h) - conductance * (t - secondary)
                step = excess / (flow * water.region1_cp(self.pressure, t) + conductance)
                t += step
                if abs(step) < 1e-13 * t:
                    break
            enthalpy = water.region1_enthalpy(self.pressure, t)
            result.append(enthalpy)
        return result

    def loop_enthalpies(
        self, names: Sequence[str], flow: float, speed: float, secondary: float, enthalpy: float
    ) -> dict[str, list[float]]:
        result: dict[str, list[float]] = {}
        for name in names:
            part = self.parts[name]
            if isinstance(part, loop.SteamGenerator):
                along = self.tubes(part, flow, enthalpy, secondary)
                result[name] = [enthalpy, *along, along[-1]]
                enthalpy = along[-1]
                continue
            if isinstance(part, loop.Pump):
                # The heat depends on the density behind the heating; a contraction.
                before = enthalpy
                for _ in range(30):
                    enthalpy = before + self.pump_power(part, flow, speed, enthalpy) / flow
            result[name] = [enthalpy] * len(self.pieces[name].middles)
        return result

    def walk(
        self,
        pressure: float,
        start: tuple[str, int],
        names: Sequence[str],
        flow: float,
        enthalpy: Mapping[str, list[float]],
        speed: float = 0.0,
        side_height: float | None = None,
    ) -> dict[str, list[float]]:
        """The pressures of the cells of `names`, from that of the cell `start` upstream; from the
        side of a pipe the first border is at `side_height` and has no loss upstream (TM 17.4)."""
        result: dict[str, list[float]] = {}
        name, cell = start
        here = self.pieces[name]
        rho = density(self.pressure, enthalpy[name][cell])
        z = here.middles[cell]
        out_loss = 0.0 if side_height is not None else here.before[cell + 1]
        out_height = side_height if side_height is not None else here.borders[cell + 1]
        rise = 0.0
        for following in names:
            there = self.pieces[following]
            result[following] = []
            for k, middle in enumerate(there.middles):
                border = there.borders[k]
                if math.isnan(border):
                    border = out_height
                rho_next = density(self.pressure, enthalpy[following][k])
                pressure += rise
                pressure -= flow**2 * (out_loss / rho + there.after[k] / rho_next)
                pressure -= GRAVITY_M_S2 * (rho * (border - z) + rho_next * (middle - border))
                result[following].append(pressure)
                rho, z, rise = rho_next, middle, 0.0
                out_loss, out_height = there.before[k + 1], there.borders[k + 1]
            part = self.parts[following]
            if isinstance(part, loop.Pump):
                own = enthalpy[following][0]
                head = curve(part.head_curve, self.pump_flow(part, flow, own), speed)
                rise = density(self.pressure, own) * GRAVITY_M_S2 * part.rated_head_m * head
        return result

    # The three nested roots.

    def flows(self, division: float) -> tuple[list[float], float]:
        """The flow of every loop, and the flow past the core."""
        if self.layout.past_core:
            return [self.core.flow_kg_s + division], division
        return [division, self.core.flow_kg_s - division], 0.0

    def energy(self, speed: float, division: float) -> tuple[float, dict[str, list[float]]]:
        layout = self.layout
        flows, past = self.flows(division)
        outlet = self.inlet + self.core.heat_w / self.core.flow_kg_s
        top = (self.core.flow_kg_s * outlet + past * self.inlet) / (self.core.flow_kg_s + past)

        def around(secondary: float) -> list[dict[str, list[float]]]:
            return [
                self.loop_enthalpies(names, flow, speed, secondary, top)
                for names, flow in zip(layout.loops, flows, strict=True)
            ]

        def excess(secondary: float) -> float:
            ends = [
                part[names[-1]][-1]
                for part, names in zip(around(secondary), layout.loops, strict=True)
            ]
            carried = math.fsum(
                flow * (h - self.inlet) for flow, h in zip(flows, ends, strict=True)
            )
            return carried / self.core.heat_w

        secondary = root(excess, 450.0, self.core.inlet_temperature_k)
        enthalpy: dict[str, list[float]] = {layout.upper_plenum: [top]}
        for part in around(secondary):
            enthalpy |= part
        for name in (*layout.meeting, layout.downcomer, *layout.to_core, *layout.past_core):
            enthalpy[name] = [self.inlet] * len(self.pieces[name].middles)
        return secondary, enthalpy

    def pressures(
        self, speed: float, division: float, enthalpy: Mapping[str, list[float]]
    ) -> tuple[float, float, dict[str, list[float]]]:
        """The pressures against the upper plenum's; what the parallel ways and the way round the
        core miss."""
        layout = self.layout
        flows, past = self.flows(division)
        top = layout.upper_plenum
        result: dict[str, list[float]] = {top: [0.0]}
        ends: list[float] = []
        meeting = layout.meeting or (layout.downcomer,)
        for names, flow in zip(layout.loops, flows, strict=True):
            # Up to the first cell where the loops meet.
            own = self.walk(0.0, (top, 0), names, flow, enthalpy, speed)
            result |= own
            end = self.into(names[-1], own[names[-1]][-1], meeting[0], flow, enthalpy)
            ends.append(end)
        core_flow = self.core.flow_kg_s
        if layout.meeting:
            result[meeting[0]] = [ends[0]]
            result |= self.walk(ends[0], (meeting[0], 0), (layout.downcomer,), core_flow, enthalpy)
        else:
            result[layout.downcomer] = self.along(layout.downcomer, ends[0], core_flow, enthalpy)
        last = len(self.pieces[layout.downcomer].middles) - 1
        result |= self.walk(
            result[layout.downcomer][-1],
            (layout.downcomer, last),
            layout.to_core,
            core_flow,
            enthalpy,
        )
        # Into the core at elevation 0, and out of it into the upper plenum.
        name = layout.to_core[-1]
        own_piece = self.pieces[name]
        rho = density(self.pressure, self.inlet)
        pressure = result[name][-1] - core_flow**2 * own_piece.before[-1] / rho
        pressure -= GRAVITY_M_S2 * rho * (0.0 - own_piece.middles[-1])
        result["core"] = [pressure]
        pressure -= self.core.pressure_drop_pa
        rho_top = density(self.pressure, enthalpy[top][0])
        pressure -= (
            GRAVITY_M_S2 * rho_top * (self.pieces[top].middles[0] - self.core.heated_length_m)
        )
        if layout.past_core:
            part = self.parts[layout.downcomer]
            assert isinstance(part, loop.Pipe)
            assert part.side_position == 0.0  # the first cell
            branch = self.walk(
                result[layout.downcomer][0],
                (layout.downcomer, 0),
                (*layout.past_core, top),
                past,
                enthalpy,
                side_height=part.inlet_elevation_m,
            )
            parallel = branch.pop(top)[0]
            result |= branch
        else:
            parallel = ends[0] - ends[1]
        return parallel, pressure, result

    def into(
        self,
        before: str,
        pressure: float,
        name: str,
        flow: float,
        enthalpy: Mapping[str, list[float]],
    ) -> float:
        """The pressure of the first cell of `name` behind the last cell of `before`."""
        up, down = self.pieces[before], self.pieces[name]
        height = up.borders[-1]
        rho_up = density(self.pressure, enthalpy[before][-1])
        rho_down = density(self.pressure, enthalpy[name][0])
        pressure -= flow**2 * (up.before[-1] / rho_up + down.after[0] / rho_down)
        pressure -= GRAVITY_M_S2 * rho_up * (height - up.middles[-1])
        return pressure - GRAVITY_M_S2 * rho_down * (down.middles[0] - height)

    def along(
        self, name: str, first: float, flow: float, enthalpy: Mapping[str, list[float]]
    ) -> list[float]:
        """The pressures of the cells of a pipe of one density, from that of the first."""
        own = self.pieces[name]
        rho = density(self.pressure, enthalpy[name][0])
        result = [first]
        for k in range(1, len(own.middles)):
            lost = flow**2 * (own.before[k] + own.after[k]) / rho
            weight = GRAVITY_M_S2 * rho * (own.middles[k] - own.middles[k - 1])
            result.append(result[-1] - lost - weight)
        return result

    def solve(self) -> Solution:
        flow = self.core.flow_kg_s
        bracket = (1e-4 * flow, 0.05 * flow) if self.layout.past_core else (0.3 * flow, 0.7 * flow)

        def divided(speed: float) -> float:
            def miss(division: float) -> float:
                return self.pressures(speed, division, self.energy(speed, division)[1])[0]

            return root(miss, *bracket)

        def gap(speed: float) -> float:
            division = divided(speed)
            return self.pressures(speed, division, self.energy(speed, division)[1])[1]

        # Much slower, and the water past the core would turn round.
        speed = root(gap, 0.9, 1.1)
        division = divided(speed)
        secondary, enthalpy = self.energy(speed, division)
        pressure = self.pressures(speed, division, enthalpy)[2]
        return self.finished(speed, division, secondary, enthalpy, pressure)

    def finished(
        self,
        speed: float,
        division: float,
        secondary: float,
        enthalpy: dict[str, list[float]],
        pressure: dict[str, list[float]],
    ) -> Solution:
        """Pressures on the level of the pressure boundary, water at rest, flows by connection."""
        layout = self.layout
        plant = self.case.plant
        at_side = [source for source, _ in plant.connections if source.endswith(".side")]
        hot = next(
            source
            for source in at_side
            if source.removesuffix(".side") in {names[0] for names in layout.loops}
        )
        leg = self.parts[hot.removesuffix(".side")]
        assert isinstance(leg, loop.Pipe)
        assert leg.side_position is not None
        name = hot.removesuffix(".side")
        cell = min(int(leg.side_position * leg.cells), leg.cells - 1)
        still = enthalpy[name][cell]
        rho = density(self.pressure, still)
        end = leg.inlet_elevation_m + leg.side_position * (
            leg.outlet_elevation_m - leg.inlet_elevation_m
        )
        if layout.surge:
            last = self.parts[layout.surge[-1]]
            assert isinstance(last, loop.Pipe)
            end = last.outlet_elevation_m

        def at_rest(height: float) -> float:
            return self.pressure + rho * GRAVITY_M_S2 * (end - height)

        shift = at_rest(self.pieces[name].middles[cell]) - pressure[name][cell]
        level = {key: [p + shift for p in values] for key, values in pressure.items()}
        for key in layout.surge:
            enthalpy[key] = [still] * len(self.pieces[key].middles)
            level[key] = [at_rest(z) for z in self.pieces[key].middles]

        flows, past = self.flows(division)
        flow_of = {
            part: flow for names, flow in zip(layout.loops, flows, strict=True) for part in names
        }
        flow_of |= dict.fromkeys(layout.past_core, past) | dict.fromkeys(layout.surge, 0.0)
        by_connection: list[float] = []
        for source, target in plant.connections:
            ends = [text.split(".")[0] for text in (source, target)]
            if source.endswith(".side") and not layout.past_core:
                by_connection.append(0.0)
                continue
            special = [flow_of[e] for e in ends if e in layout.past_core or e in layout.surge]
            known = [flow_of[e] for e in ends if e in flow_of]
            by_connection.append((special or known or [self.core.flow_kg_s])[0])

        power, load = 0.0, 0.0
        for key, part in self.parts.items():
            if isinstance(part, loop.Pump):
                power += self.pump_power(part, flow_of[key], speed, enthalpy[key][0])
            elif isinstance(part, loop.SteamGenerator):
                share = part.conductance_w_k * part.count / part.tube_cells
                load += math.fsum(
                    share * max(temperature(self.pressure, h) - secondary, 0.0)
                    for h in enthalpy[key][1:-1]
                )
        return Solution(speed, secondary, load, power, enthalpy, level, by_connection)


# ----- The check ------------------------------------------------------------------------------


@dataclass
class Balances:
    """The residual of every balance of TM (17.9) and (17.5), from the results alone: over the core
    flow, the core's heat and the pumps' rated pressure rise."""

    mass: list[float]
    energy: list[float]
    momentum: list[float]


def balances(case: Case, solution: Solution) -> Balances:
    core, parts = case.core, case.plant.components
    p_sys = core.system_pressure_pa
    march = March(case)
    into_core = next(
        n for n, (_, target) in enumerate(case.plant.connections) if target == "core.inlet"
    )
    # Without running pumps the core's flow is a result, and its drop goes with it.
    core_flow, core_drop = core.flow_kg_s, core.pressure_drop_pa
    if case.core_loss_per_m4 is not None:
        core_flow = solution.flow[into_core]
        mean = core.inlet_enthalpy + 0.5 * core.heat_w / core_flow
        core_drop = density(p_sys, mean) * GRAVITY_M_S2 * core.heated_length_m
        core_drop += (
            case.core_loss_per_m4 * core_flow * abs(core_flow) / density(p_sys, core.inlet_enthalpy)
        )
    pump = next(part for part in parts.values() if isinstance(part, loop.Pump))
    rated = pump.rated_density_kg_m3 * GRAVITY_M_S2 * pump.rated_head_m

    enthalpy = dict(solution.enthalpy)
    enthalpy["core"] = [core.inlet_enthalpy + core.heat_w / core_flow]
    mass: dict[tuple[str, int], float] = {}
    energy: dict[tuple[str, int], float] = {}
    momentum: list[float] = []

    def carry(source: tuple[str, int], target: tuple[str, int], flow: float) -> None:
        donor = source if flow >= 0.0 else target
        for cell, sign in ((source, -1.0), (target, 1.0)):
            mass[cell] = mass.get(cell, 0.0) + sign * flow
            heat = sign * flow * (enthalpy[donor[0]][donor[1]] - core.inlet_enthalpy)
            energy[cell] = energy.get(cell, 0.0) + heat

    # One side of a junction: the cell, the pressure at the junction's height without the flow, and
    # half a cell's loss over the density.
    def side(text: str, height: float) -> tuple[tuple[str, int], float, float]:
        name, _, end = text.partition(".")
        part = parts[name]
        if isinstance(part, loop.Core):
            drop = core_drop if end == "outlet" else 0.0
            return (name, 0), solution.pressure[name][0] - drop, 0.0
        own = march.pieces[name]
        cell, loss = 0, own.after[0]
        if end == "outlet":
            cell, loss = len(own.middles) - 1, own.before[-1]
        elif end == "side":
            assert isinstance(part, loop.Pipe)
            assert part.side_position is not None
            cell, loss = min(int(part.side_position * part.cells), part.cells - 1), 0.0
        elif end == "":
            loss = 0.0
        rho = density(p_sys, enthalpy[name][cell])
        level = solution.pressure[name][cell] - rho * GRAVITY_M_S2 * (height - own.middles[cell])
        return (name, cell), level, loss / rho

    def height_of(text: str) -> float | None:
        name, _, end = text.partition(".")
        part = parts[name]
        if isinstance(part, loop.Core):
            return 0.0 if end == "inlet" else core.heated_length_m
        if isinstance(part, loop.Plenum | loop.PressureBoundary):
            return None
        if end == "side":
            assert isinstance(part, loop.Pipe)
            assert part.side_position is not None
            rise = part.outlet_elevation_m - part.inlet_elevation_m
            return part.inlet_elevation_m + part.side_position * rise
        return march.pieces[name].borders[0 if end == "inlet" else -1]

    for (source, target), flow in zip(case.plant.connections, solution.flow, strict=True):
        height = next(h for h in (height_of(source), height_of(target)) if h is not None)
        start, p_start, loss_start = side(source, height)
        name = source.partition(".")[0]
        part = parts[name]
        if isinstance(part, loop.Pump):
            own = enthalpy[name][0]
            relative = march.pump_flow(part, flow, own)
            speed = 0.0 if name in case.at_rest else solution.relative_speed
            head = curve(part.head_curve, relative, speed)
            p_start += density(p_sys, own) * GRAVITY_M_S2 * part.rated_head_m * head
            power = march.pump_power(part, flow, speed, own)
            energy[start] = energy.get(start, 0.0) + power
        if isinstance(parts[target.partition(".")[0]], loop.PressureBoundary):
            momentum.append(p_start - p_sys - loss_start * flow * abs(flow))
            mass[start] = mass.get(start, 0.0) - flow
            energy[start] = energy.get(start, 0.0) - flow * (
                enthalpy[start[0]][start[1]] - core.inlet_enthalpy
            )
            continue
        stop, p_stop, loss_stop = side(target, height)
        lost = (loss_start + loss_stop) * flow * abs(flow)
        momentum.append(p_start - p_stop - lost)
        carry(start, stop, flow)
    # The borders inside a component: a first pass gives its inflow.
    for name, own in march.pieces.items():
        part = parts[name]
        for k in range(1, len(own.middles)):
            flow = mass[(name, k - 1)]
            rho = [density(p_sys, enthalpy[name][m]) for m in (k - 1, k)]
            p = solution.pressure[name]
            drop = (
                p[k - 1]
                - p[k]
                - flow * abs(flow) * (own.before[k] / rho[0] + own.after[k] / rho[1])
            )
            drop -= GRAVITY_M_S2 * rho[0] * (own.borders[k] - own.middles[k - 1])
            drop -= GRAVITY_M_S2 * rho[1] * (own.middles[k] - own.borders[k])
            momentum.append(drop)
            carry((name, k - 1), (name, k), flow)
            del mass[(name, k - 1)]  # its flow was taken from it
        if isinstance(part, loop.SteamGenerator):
            share = part.conductance_w_k * part.count / part.tube_cells
            for k in range(1, part.tube_cells + 1):
                t = temperature(p_sys, enthalpy[name][k])
                excess = max(t - solution.secondary_temperature, 0.0)
                energy[(name, k)] -= share * excess
    del energy[("core", 0)]  # its heat is given; its enthalpy is not a result
    # The two imposed values: what enters the core, and how much.
    before = case.plant.connections[into_core][0].partition(".")[0]
    energy[("core inlet", 0)] = core_flow * (enthalpy[before][-1] - core.inlet_enthalpy)
    if case.core_loss_per_m4 is None:
        mass[("core inlet", 0)] = solution.flow[into_core] - core.flow_kg_s
    # Water at rest: the enthalpy of the cell it hangs on takes the place of the balance.
    for source, target in case.plant.connections:
        name, still = source.partition(".")[0], target.partition(".")[0]
        if (
            isinstance(parts[name], loop.Pipe)
            and source.endswith(".side")
            and still in still_of(case)
        ):
            leg = parts[name]
            assert isinstance(leg, loop.Pipe)
            assert leg.side_position is not None
            hung = enthalpy[name][min(int(leg.side_position * leg.cells), leg.cells - 1)]
            for k, own_enthalpy in enumerate(enthalpy[still]):
                energy[(still, k)] = core.flow_kg_s * (own_enthalpy - hung)
    return Balances(
        mass=[value / core.flow_kg_s for value in mass.values()],
        energy=[value / core.heat_w for value in energy.values()],
        momentum=[value / rated for value in momentum],
    )


def still_of(case: Case) -> set[str]:
    """The pipes between the loop and the pressure boundary."""
    parts = case.plant.components
    return {
        source.partition(".")[0]
        for source, target in case.plant.connections
        if isinstance(parts[target.partition(".")[0]], loop.PressureBoundary)
        and source.endswith(".outlet")
    }


def residuals(case: Case, solution: Solution) -> dict[str, float]:
    """The largest residual of each kind."""
    found = balances(case, solution)
    return {
        "mass": max(map(abs, found.mass)),
        "energy": max(map(abs, found.energy)),
        "momentum": max(map(abs, found.momentum)),
    }


# ----- Pumps at rest --------------------------------------------------------------------------


class Balanced:
    """Newton's method on `balances`, the matrix by differences."""

    # What a unit of each unknown is worth, J/kg, Pa, kg/s, K and a relative speed.
    UNITS: Final = (1.0e5, 1.0e5, 1.0e4, 10.0, 1.0)

    def __init__(self, case: Case) -> None:
        self.case = case
        self.names = {name: len(own.middles) for name, own in March(case).pieces.items()}
        self.cells = sum(self.names.values())
        self.flows = len(case.plant.connections)
        self.runs = case.core_loss_per_m4 is None  # some pump runs

    def solution(self, x: np.ndarray) -> Solution:
        """x: enthalpies, pressures, that at the core's inlet last, connection flows, T_sec and,
        with a running pump, the speed."""
        n = self.cells
        enthalpy = self.UNITS[0] * x[:n]
        pressure = self.UNITS[1] * x[n : 2 * n + 1]
        flow = self.UNITS[2] * x[2 * n + 1 : 2 * n + 1 + self.flows]
        result = Solution(
            relative_speed=float(x[-1]) if self.runs else 0.0,
            secondary_temperature=self.UNITS[3] * float(x[2 * n + 1 + self.flows]),
            flow=[float(value) for value in flow],
        )
        first = 0
        for name, count in self.names.items():
            result.enthalpy[name] = [float(h) for h in enthalpy[first : first + count]]
            result.pressure[name] = [float(p) for p in pressure[first : first + count]]
            first += count
        result.pressure["core"] = [float(pressure[-1])]
        return result

    def misses(self, x: np.ndarray) -> np.ndarray:
        found = balances(self.case, self.solution(x))
        return np.array([*found.mass, *found.energy, *found.momentum])

    def start(self) -> np.ndarray:
        core, n = self.case.core, self.cells
        flow = core.flow_kg_s if self.runs else 0.05 * core.flow_kg_s
        parts = self.case.plant.components
        many = max(getattr(part, "count", 1) for part in parts.values())
        flows: list[float] = []
        for source, target in self.case.plant.connections:
            ends = [text.partition(".")[0] for text in (source, target)]
            if any(end in still_of(self.case) for end in ends):
                flows.append(0.0)
                continue
            if any(end.startswith("head_") or end == "upper_head" for end in ends):
                flows.append(1e-3 * flow)
                continue
            alone = any(end.endswith("_d") for end in ends)
            split = any(end.endswith("_d") for end in parts)
            loops = [end for end in ends if getattr(parts[end], "count", 1) == many]
            # A loop whose pump stands runs backwards with a tenth of the core's flow.
            flows.append(-0.1 * flow if alone else 1.1 * flow if split and loops else flow)
        outlet = core.inlet_enthalpy + core.heat_w / flow
        hot = {"upper_plenum", "hot_leg", "surge_line", "upper_head", "head_outlet"}
        enthalpy = [
            outlet if name in hot else core.inlet_enthalpy
            for name, count in self.names.items()
            for _ in range(count)
        ]
        speed = [1.0] if self.runs else []
        return np.array(
            [
                *(h / self.UNITS[0] for h in enthalpy),
                *([core.system_pressure_pa / self.UNITS[1]] * (n + 1)),
                *(w / self.UNITS[2] for w in flows),
                (core.inlet_temperature_k - 5.0) / self.UNITS[3],
                *speed,
            ]
        )

    def matrix(self, x: np.ndarray, miss: np.ndarray) -> np.ndarray:
        """The derivatives of `misses` at `x`, where it is `miss`."""
        result = np.empty((len(miss), len(x)))
        for column in range(len(x)):
            there = x.copy()
            there[column] += 1e-7 * max(1.0, abs(x[column]))
            result[:, column] = (self.misses(there) - miss) / (there[column] - x[column])
        return result

    def solve(self) -> Solution:
        x = self.start()
        miss = self.misses(x)
        best = float(np.abs(miss).max())
        matrix = self.matrix(x, miss)  # kept while it serves
        fresh, leaps = True, 0
        for _ in range(200):
            step = np.linalg.solve(matrix, -miss)
            part = 1.0
            while part > 1e-4:
                try:
                    tried = self.misses(x + part * step)
                except (ValueError, ArithmeticError):
                    tried = np.array([math.inf])
                if float(np.abs(tried).max()) < best:
                    break
                part *= 0.5
            else:
                if best < 1e-13 or leaps == 20:
                    break  # round-off
                if fresh:
                    # Where a tube cell falls to the secondary temperature the slope changes, and
                    # only a full step gets across.
                    leaps += 1
                    x = x + step
                    miss = self.misses(x)
                    best = float(np.abs(miss).max())
                matrix, fresh = self.matrix(x, miss), True
                continue
            x = x + part * step
            miss, before = tried, best
            best = float(np.abs(tried).max())
            fresh = best > 0.1 * before
            if fresh:
                matrix = self.matrix(x, miss)
        solution = self.solution(x)
        march, parts = March(self.case), self.case.plant.components
        for (source, _), flow in zip(self.case.plant.connections, solution.flow, strict=True):
            name = source.partition(".")[0]
            part = parts[name]
            if isinstance(part, loop.Pump) and name not in self.case.at_rest:
                own = solution.enthalpy[name][0]
                solution.pump_power += march.pump_power(part, flow, solution.relative_speed, own)
        for name, part in parts.items():
            if isinstance(part, loop.SteamGenerator):
                share = part.conductance_w_k * part.count / part.tube_cells
                solution.heat_load += math.fsum(
                    share
                    * max(
                        temperature(self.case.core.system_pressure_pa, h)
                        - solution.secondary_temperature,
                        0.0,
                    )
                    for h in solution.enthalpy[name][1:-1]
                )
        return solution


# ----- The file -------------------------------------------------------------------------------


def plant_rows(case: str, plant: loop.Plant) -> list[Row]:
    rows: list[Row] = []
    for name, part in plant.components.items():
        rows.append((case, name, "kind", 0, part.KIND))
        members = {f.name for f in fields(part)}
        if "count" not in members:
            rows.append((case, name, "count", 0, "1"))
        for f in fields(part):
            value = cast("float | loop.HomologousCurve | None", getattr(part, f.name))
            dataset = str(f.metadata[loop.DATASET])
            if value is None:
                continue
            if isinstance(value, loop.HomologousCurve):
                for branch in fields(value):
                    points = cast("tuple[loop.Point, ...]", getattr(value, branch.name))
                    flat = [number for point in points for number in point]
                    rows += [
                        (case, name, f"{dataset}/{branch.name}", n, repr(number))
                        for n, number in enumerate(flat)
                    ]
            else:
                rows.append((case, name, dataset, 0, repr(value)))
    for member, side in (("from", 0), ("to", 1)):
        rows += [
            (case, "connections", member, n, pair[side]) for n, pair in enumerate(plant.connections)
        ]
    return rows


def result_rows(name: str, case: Case, solution: Solution) -> list[Row]:
    core = case.core
    rows: list[Row] = [
        (name, "core_state", member, 0, repr(value))
        for member, value in (
            ("system_pressure", core.system_pressure_pa),
            ("inlet_enthalpy", core.inlet_enthalpy),
            ("flow", core.flow_kg_s),
            ("heat", core.heat_w),
            ("pressure_drop", core.pressure_drop_pa),
            ("heated_length", core.heated_length_m),
        )
    ]
    if case.core_loss_per_m4 is not None:
        rows.append((name, "core_state", "loss", 0, repr(case.core_loss_per_m4)))
    rows += [(name, f"at_rest/{pump}", "speed", 0, "0.0") for pump in case.at_rest]
    if case.layout is None:
        inlet = solution.pressure["core"][0]
        rows.append((name, "result/core", "inlet_pressure", 0, repr(inlet)))
    rows += [
        (name, "result", member, 0, repr(value))
        for member, value in (
            ("relative_speed", solution.relative_speed),
            ("secondary_temperature", solution.secondary_temperature),
            ("heat_load", solution.heat_load),
            ("pump_power", solution.pump_power),
        )
    ]
    p = core.system_pressure_pa
    for part in case.plant.components:
        if part not in solution.enthalpy:
            continue
        enthalpy = solution.enthalpy[part]
        for member, values in (
            ("enthalpy", enthalpy),
            ("temperature", [temperature(p, h) for h in enthalpy]),
            ("density", [density(p, h) for h in enthalpy]),
            ("pressure", solution.pressure[part]),
        ):
            rows += [
                (name, f"result/{part}", member, n, repr(value)) for n, value in enumerate(values)
            ]
    rows += [
        (name, "result/connections", "flow", n, repr(value))
        for n, value in enumerate(solution.flow)
    ]
    return rows


def solve(case: Case) -> Solution:
    """The steady loop, its balances checked."""
    solution = Balanced(case).solve() if case.layout is None else March(case).solve()
    left = residuals(case, solution)
    if max(left.values()) > RESIDUAL_LIMIT:
        raise ArithmeticError(f"the balances do not hold: {left}")
    return solution


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    output = cast("Path", parser.parse_args(argv).output)
    rows: list[Row] = []
    for name, case in cases().items():
        solution = solve(case)
        rows += plant_rows(name, case.plant) + result_rows(name, case, solution)
    lines = [",".join(CSV_COLUMNS), *(",".join(map(str, row)) for row in rows)]
    output.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
