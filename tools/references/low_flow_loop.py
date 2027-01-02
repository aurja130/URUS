# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of a steady loop that no coolant pump drives (milestone 5 plan §3 5.4, TM
Section 17.12).

The plant is the second one without secondary sides: two unequal loops whose coolant pumps rest, a
train of residual heat removal between them and the core's bypass as a pipe. The heat of the core
leaves through the exchanger, whose valve finds the opening that holds the core's inlet
temperature. The equations are those of TM Sections 17.1, 17.4, 17.5, 17.10 and 17.12, written out
cell by cell from `tools.inputs.plant`; the matrix comes from differences, and the solution is
approached in pseudo-time at given openings before Newton's method closes it. The core is
`core_loss` W^2 over the density of its inlet beside the weight of water at its mean enthalpy.

Cases: `train_cold`, next to no heat, so that the pump of the train drives both loops backwards and
the bypass upwards; `train_warm`, enough heat that the loops run forwards beside the train;
`train_open`, the coolant pumps running, its valves at given openings and the temperature set by
that of the secondary sides.

This module shares no code with the engine. `python3 -m tools.references.low_flow_loop` writes
tests/verification/low_flow_loop_reference.csv.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final, cast

import numpy as np

from tools.inputs import plant as loop
from tools.inputs import residual_heat, second_plant
from tools.references import coolant_channel as water
from tools.references.primary_loop import (
    CSV_COLUMNS,
    GRAVITY_M_S2,
    REPO_ROOT,
    Row,
    curve,
    density,
    piece,
    plant_rows,
    temperature,
)

DESCRIPTION: Final = "Independent reference of a loop without coolant pumps (milestone 5.4)."
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "low_flow_loop_reference.csv"
HEATED_LENGTH_M: Final = 3.0
STILL_EXCHANGE_KG_S: Final = 1.0e-3  # TM Section 17.12
NO_HEAT_K: Final = 623.15
RESIDUAL_LIMIT: Final = 1e-11

type Cell = tuple[str, int]


@dataclass(frozen=True)
class Case:
    plant: loop.Plant
    pressure_pa: float
    inlet_temperature_k: float
    heat_w: float
    first_flow_kg_s: float  # the core's, a guess where no coolant pump runs
    core_loss_per_m4: float
    at_rest: tuple[str, ...] = ()

    @property
    def inlet_enthalpy(self) -> float:
        return water.region1_enthalpy(self.pressure_pa, self.inlet_temperature_k)


@dataclass(frozen=True)
class Joint:
    """What two cells share: the loss on either side, drop = loss W^2 / rho, over its height."""

    start: Cell
    stop: Cell
    height_m: float
    loss_start: float
    loss_stop: float
    connection: int | None
    valve: str | None = None
    pump: str | None = None
    source: str | None = None


def _plant(train: residual_heat.Train) -> loop.Plant:
    base = second_plant.plant(HEATED_LENGTH_M)
    components = {
        name: replace(part, tube_cells=4) if isinstance(part, loop.SteamGenerator) else part
        for name, part in base.components.items()
    }
    base = replace(base, components=components)
    bypass = loop.Pipe(
        length_m=HEATED_LENGTH_M,
        flow_area_m2=0.5,
        loss_coefficient=60.0,
        inlet_elevation_m=0.0,
        outlet_elevation_m=HEATED_LENGTH_M,
        cells=3,
    )
    base = replace(
        base,
        components={**base.components, "bypass": bypass},
        connections=(*base.connections, *loop.chain("=bottom", "bypass", "=top")),
    )
    plant = residual_heat.with_residual_heat_removal(base, {"train": train})
    coarse = {"train_exchanger", "train_cooling"}
    return replace(
        plant,
        components={
            name: replace(part, cells=4) if name in coarse and isinstance(part, loop.Pipe) else part
            for name, part in plant.components.items()
        },
    )


def cases() -> dict[str, Case]:
    train = residual_heat.Train(
        "hot_a", ("cold_a", "cold_b"), holds_temperature=True, opening=0.2, bypass_opening=0.5
    )
    resting = Case(
        plant=_plant(train),
        pressure_pa=2.5e6,
        inlet_temperature_k=340.0,
        heat_w=1.0e5,
        first_flow_kg_s=150.0,
        core_loss_per_m4=2.5,
        at_rest=("pump_a", "pump_b"),
    )
    running = replace(
        resting,
        plant=_plant(replace(train, holds_temperature=False)),
        pressure_pa=15.5e6,
        inlet_temperature_k=440.0,
        heat_w=6.0e7,
        first_flow_kg_s=4800.0,
        at_rest=(),
    )
    return {
        "train_cold": resting,
        "train_warm": replace(resting, inlet_temperature_k=400.0, heat_w=5.0e7),
        "train_open": running,
    }


class Network:
    """All balances of a case as one function of all unknowns."""

    def __init__(self, case: Case) -> None:
        self.case = case
        self.parts = case.plant.components
        self.cells: list[Cell] = []
        self.height: dict[Cell, float] = {}
        self.joints: list[Joint] = []
        self.runs = len(case.at_rest) == 0
        self.holds = any(
            isinstance(part, loop.Valve) and part.holds_temperature for part in self.parts.values()
        )
        self._place_cells()
        for number, ends in enumerate(case.plant.connections):
            self.joints.append(self._joint(number, *ends))
        self.index = {cell: n for n, cell in enumerate(self.cells)}
        self.beside = self._circuit_beside()

    # ----- layout

    def _middles(self, name: str) -> tuple[float, ...]:
        part = self.parts[name]
        if isinstance(part, loop.Valve):
            return (part.elevation_m,)
        if isinstance(part, loop.Core | loop.PressureBoundary | loop.WaterSource):
            return (math.nan,)
        return piece(part).middles

    def _place_cells(self) -> None:
        for name, part in self.parts.items():
            middles = self._middles(name)
            for k, middle in enumerate(middles):
                self.cells.append((name, k))
                self.height[name, k] = middle
            if isinstance(part, loop.Pipe | loop.SteamGenerator):
                own = piece(part)
                for k in range(1, len(middles)):
                    self.joints.append(
                        Joint(
                            (name, k - 1), (name, k), own.borders[k], own.before[k], own.after[k],
                            None,
                        )
                    )  # fmt: skip

    def _end(self, text: str) -> tuple[Cell, float | None, float]:
        """The cell, the height (None where the part has a range of heights) and the loss."""
        name, _, end = text.partition(".")
        part = self.parts[name]
        if isinstance(part, loop.Core):
            return (name, 0), 0.0 if end == "inlet" else HEATED_LENGTH_M, 0.0
        if isinstance(part, loop.Valve):
            return (name, 0), part.elevation_m, 0.0
        if isinstance(part, loop.Plenum | loop.PressureBoundary | loop.WaterSource):
            return (name, 0), None, 0.0
        own = piece(part)
        if end == "inlet":
            return (name, 0), own.borders[0], own.after[0]
        if end == "outlet":
            return (name, len(own.middles) - 1), own.borders[-1], own.before[-1]
        assert isinstance(part, loop.Pipe)
        assert part.side_position is not None
        rise = part.outlet_elevation_m - part.inlet_elevation_m
        cell = min(int(part.side_position * part.cells), part.cells - 1)
        return (name, cell), part.inlet_elevation_m + part.side_position * rise, 0.0

    def _joint(self, number: int, source: str, target: str) -> Joint:
        start, height, loss_start = self._end(source)
        stop, other, loss_stop = self._end(target)
        at = height if height is not None else other
        assert at is not None
        part = self.parts[start[0]]
        return Joint(
            start,
            stop,
            at,
            loss_start,
            loss_stop,
            number,
            valve=start[0] if isinstance(part, loop.Valve) else None,
            pump=start[0] if isinstance(part, loop.Pump) else None,
            source=start[0] if isinstance(part, loop.WaterSource) else None,
        )

    def _circuit_beside(self) -> set[Cell]:
        """The cells of the cooling water."""
        found = {("train_cooling_source", 0)}
        for _ in self.cells:
            for joint in self.joints:
                if joint.start in found or joint.stop in found:
                    found |= {joint.start, joint.stop}
        return found

    # ----- the unknowns: enthalpies, pressures, flows, then the speed of the coolant pumps if they
    # run, and the opening of the valve or the secondary temperature

    def units(self) -> np.ndarray:
        n, m = len(self.cells), len(self.joints)
        flow = self.case.first_flow_kg_s
        last = [1.0] if self.runs else []
        return np.array([*[1e5] * n, *[1e5] * n, *[flow] * m, *last, 1.0 if self.holds else 100.0])

    def pressure_of(self, cell: Cell) -> float:
        """At which the water of the cell is taken."""
        if cell in self.beside:
            return residual_heat.COOLING_WATER_PRESSURE_PA
        return self.case.pressure_pa

    def misses(self, x: np.ndarray, given_closing: float | None = None) -> np.ndarray:
        """With `given_closing` the last unknown has this value and the enthalpy into the core is a
        result."""
        case, n, m = self.case, len(self.cells), len(self.joints)
        value = x * self.units()
        h = dict(zip(self.cells, value[:n], strict=True))
        p = dict(zip(self.cells, value[n : 2 * n], strict=True))
        flow = value[2 * n : 2 * n + m]
        closing = float(value[-1])
        speed = float(value[2 * n + m]) if self.runs else 0.0
        secondary = NO_HEAT_K if self.holds else closing
        rho = {cell: density(self.pressure_of(cell), float(h[cell])) for cell in self.cells}
        into_core = next(k for k, joint in enumerate(self.joints) if joint.stop == ("core", 0))
        core_flow = float(flow[into_core])
        entering = float(h[self.joints[into_core].start])
        leaving = entering + case.heat_w / core_flow
        mean = density(case.pressure_pa, 0.5 * (entering + leaving))
        core_drop = mean * GRAVITY_M_S2 * HEATED_LENGTH_M
        core_drop += (
            case.core_loss_per_m4 * core_flow * abs(core_flow) / density(case.pressure_pa, entering)
        )

        mass = dict.fromkeys(self.cells, 0.0)
        energy = dict.fromkeys(self.cells, 0.0)
        momentum: list[float] = []
        still = 0.0 if self.runs else STILL_EXCHANGE_KG_S
        given = {("core", 0), ("train_cooling_source", 0), ("train_cooling_end", 0)}
        given.add(("pressure", 0))
        for joint, w in zip(self.joints, flow, strict=True):
            w = float(w)
            donor = joint.start if w >= 0.0 else joint.stop
            size = math.hypot(w, still)
            traded = 0.0
            if not ({joint.start, joint.stop} & given):
                traded = 0.5 * (size - abs(w)) * float(h[joint.start] - h[joint.stop])
            carried = w * float(h[donor]) + traded
            for cell, sign in ((joint.start, -1.0), (joint.stop, 1.0)):
                mass[cell] += sign * w
                energy[cell] += sign * carried
            if joint.source is not None:
                source = self.parts[joint.source]
                assert isinstance(source, loop.WaterSource)
                momentum.append((source.flow_kg_s - w) * 1e3)
                continue
            above = p[joint.start] - rho[joint.start] * GRAVITY_M_S2 * self._rise(joint, 0)
            below = p[joint.stop] - rho[joint.stop] * GRAVITY_M_S2 * self._rise(joint, 1)
            loss_start = joint.loss_start
            if joint.valve is not None:
                valve = self.parts[joint.valve]
                assert isinstance(valve, loop.Valve)
                open_ = closing if valve.holds_temperature else valve.opening
                loss_start += valve.loss_coefficient / (2.0 * (valve.flow_area_m2 * open_) ** 2)
            lost = (loss_start / rho[joint.start] + joint.loss_stop / rho[joint.stop]) * w * size
            if joint.start == ("core", 0):
                above -= core_drop
            if joint.pump is not None:
                rise, power = self._pump(joint.pump, w, rho[joint.start], speed)
                above += rise
                energy[joint.start] += power
            momentum.append(float(above - below - lost))
        for connection in case.plant.heat_connections.values():
            hot = self.parts[connection.from_pipe]
            assert isinstance(hot, loop.Pipe)
            assert connection.conductance_w_k is not None
            for k in range(hot.cells):
                near, far = (connection.from_pipe, k), (connection.to_pipe, hot.cells - 1 - k)
                passed = (connection.conductance_w_k / hot.cells) * (
                    self._temperature(near, h) - self._temperature(far, h)
                )
                energy[near] -= passed
                energy[far] += passed
        for name, part in self.parts.items():
            if isinstance(part, loop.SteamGenerator):
                for k in range(1, part.tube_cells + 1):
                    excess = max(self._temperature((name, k), h) - secondary, 0.0)
                    energy[name, k] -= part.conductance_w_k / part.tube_cells * excess

        heat = case.heat_w + 1.0e6
        rows_mass: list[float] = []
        rows_energy: list[float] = []
        for cell in self.cells:
            name = cell[0]
            own_mass, own_energy = mass[cell] / case.first_flow_kg_s, energy[cell] / heat
            if name == "core":
                own_energy = (leaving - float(h[cell])) / 1e5
            elif name in ("pressure", "train_cooling_end"):
                own_mass = (self.pressure_of(cell) - float(p[cell])) / 1e5
                # Nothing flows to the first; water leaves through the second with what it has.
                beside = next(j.start for j in self.joints if j.stop == cell)
                own_energy = float(h[beside] - h[cell]) / 1e5
            elif name == "train_cooling_source":
                source = self.parts[name]
                assert isinstance(source, loop.WaterSource)
                beside = next(j.stop for j in self.joints if j.start == cell)
                own_mass = float(p[beside] - p[cell]) / 1e5
                wanted = water.region1_enthalpy(self.pressure_of(cell), source.temperature_k)
                own_energy = (wanted - float(h[cell])) / 1e5
            rows_mass.append(own_mass)
            rows_energy.append(own_energy)
        closure = [(case.first_flow_kg_s - core_flow) / case.first_flow_kg_s] if self.runs else []
        last = (case.inlet_enthalpy - entering) / 1e5
        if given_closing is not None:
            last = given_closing / self.units()[-1] - x[-1]
        return np.array([*rows_mass, *rows_energy, *(v / 1e5 for v in momentum), *closure, last])

    def _rise(self, joint: Joint, side: int) -> float:
        cell = (joint.start, joint.stop)[side]
        middle = self.height[cell]
        return 0.0 if math.isnan(middle) else joint.height_m - middle

    def _temperature(self, cell: Cell, h: dict[Cell, float]) -> float:
        return temperature(self.pressure_of(cell), float(h[cell]))

    def _pump(self, name: str, flow: float, rho: float, common: float) -> tuple[float, float]:
        pump = self.parts[name]
        assert isinstance(pump, loop.Pump)
        speed = 0.0 if name in self.case.at_rest else common
        if pump.drives_core_flow == 0:
            speed = 1.0
        relative = flow / (rho * pump.rated_flow_m3_s)
        rise = rho * GRAVITY_M_S2 * pump.rated_head_m * curve(pump.head_curve, relative, speed)
        torque = curve(pump.torque_curve, relative, speed) * pump.rated_torque_n_m
        torque *= rho / pump.rated_density_kg_m3
        return rise, torque * speed * pump.rated_speed_rad_s

    # ----- the solution

    def start(self) -> np.ndarray:
        """Cold water everywhere, the pump of the train moving it round through the core."""
        case = self.case
        n = len(self.cells)
        cool = water.region1_enthalpy(residual_heat.COOLING_WATER_PRESSURE_PA, 315.0)
        enthalpy = [cool if c in self.beside else case.inlet_enthalpy for c in self.cells]
        pressure = [self.pressure_of(cell) for cell in self.cells]
        flow: list[float] = []
        cooling = self.parts["train_cooling_source"]
        assert isinstance(cooling, loop.WaterSource)
        for joint in self.joints:
            names = {joint.start[0], joint.stop[0]}
            if joint.start in self.beside:
                flow.append(cooling.flow_kg_s)
            elif "pressure" in names:
                flow.append(0.0)
            elif any(name.startswith("train") for name in names):
                flow.append(0.5 * 240.0)
            elif self.runs and not names & {"core", "bypass", "downcomer"}:
                flow.append(0.5 * case.first_flow_kg_s)
            elif self.runs or "core" in names:
                flow.append(case.first_flow_kg_s)
            else:
                flow.append(10.0 if "bypass" in names or "downcomer" in names else -20.0)
        flow = self._balanced(flow)
        last = [*([1.0] if self.runs else []), 0.2 if self.holds else case.inlet_temperature_k - 5]
        assert len(enthalpy) == n
        return np.array([*enthalpy, *pressure, *flow, *last]) / self.units()

    def _balanced(self, flow: list[float]) -> list[float]:
        """The flows nearest to `flow` that keep the mass of every cell between two joints."""
        ends = {("pressure", 0), ("train_cooling_source", 0), ("train_cooling_end", 0)}
        cells = [cell for cell in self.cells if cell not in ends]
        rows = np.array(
            [
                [float(joint.stop == cell) - float(joint.start == cell) for joint in self.joints]
                for cell in cells
            ]
        )
        guess = np.array(flow)
        return [float(w) for w in guess - np.linalg.pinv(rows) @ (rows @ guess)]

    def matrix(self, x: np.ndarray, miss: np.ndarray, closing: float | None) -> np.ndarray:
        result = np.empty((len(miss), len(x)))
        for column in range(len(x)):
            there = x.copy()
            there[column] += 1e-7 * max(1.0, abs(x[column]))
            result[:, column] = (self.misses(there, closing) - miss) / (there[column] - x[column])
        return result

    def settled(self, x: np.ndarray, closing: float, hold: float) -> tuple[np.ndarray, float]:
        """The state with the last unknown given, by Newton steps held back by a storage that fades
        from `hold`; and by how much the enthalpy into the core misses the wanted one."""
        n = len(self.cells)
        x = x.copy()
        x[-1] = closing / self.units()[-1]
        for count in range(400):
            miss = self.misses(x, closing)
            if float(np.abs(miss).max()) < 1e-9:
                into_core = next(j.start for j in self.joints if j.stop == ("core", 0))
                entering = float(x[self.index[into_core]]) * 1e5
                return x, entering - self.case.inlet_enthalpy
            slowed = self.matrix(x, miss, closing)
            for k in range(n):
                slowed[n + k, k] -= hold  # energy row, its enthalpy
            # The flows too, unless the speed follows from that of the core at once.
            for k in range(0 if self.runs else len(self.joints)):
                slowed[2 * n + k, 2 * n + k] -= hold
            step = np.linalg.solve(slowed, -miss)
            size = float(np.abs(step[: 2 * n + len(self.joints)]).max())
            try:
                self.misses(x + step, closing)
            except (ValueError, ArithmeticError):
                size = math.inf
            if size > 0.5 and (count > 20 or size == math.inf or hold < 1e3):
                hold *= 4.0
                continue
            x = x + step
            hold *= 0.5
        raise ArithmeticError("the start does not settle")

    def solve(self) -> np.ndarray:
        # More opening and a colder secondary side both cool the core's inlet.
        step = -0.3 if self.holds else 5.0
        place = math.log(0.2) if self.holds else self.case.inlet_temperature_k - 5.0

        def closing(at: float) -> float:
            return math.exp(at) if self.holds else at

        x, off = self.settled(self.start(), closing(place), 1e3)
        for _ in range(30):
            if abs(off) < 50.0:
                break
            last, off_last = place, off
            place += step if off < 0.0 else -step
            x, off = self.settled(x, closing(place), 0.1)
            slope = (place - last) / (off - off_last)
            step = float(np.clip(-off * slope * (1.0 if off < 0.0 else -1.0), -1e3, 1e3))
            limit = 0.5 if self.holds else 10.0
            step = max(-limit, min(limit, step))
        miss = self.misses(x)
        for _ in range(40):
            x = x + np.linalg.solve(self.matrix(x, miss, None), -miss)
            miss = self.misses(x)
            if float(np.abs(miss).max()) < 1e-13:
                break
        if float(np.abs(miss).max()) > RESIDUAL_LIMIT:
            raise ArithmeticError(f"the balances do not hold: {np.abs(miss).max()}")
        return x


def file_rows(name: str, case: Case, network: Network, x: np.ndarray) -> list[Row]:
    """The input of a case, its solution, and `state`, the solution as `Network.misses` takes it."""
    rows = plant_rows(name, case.plant)
    for key, connection in case.plant.heat_connections.items():
        rows += [
            (name, f"heat/{key}", "from", 0, connection.from_pipe),
            (name, f"heat/{key}", "to", 0, connection.to_pipe),
            (name, f"heat/{key}", "conductance", 0, repr(connection.conductance_w_k)),
        ]
    for part, source in case.plant.components.items():
        if isinstance(source, loop.WaterSource):
            enthalpy = water.region1_enthalpy(
                residual_heat.COOLING_WATER_PRESSURE_PA, source.temperature_k
            )
            rows.append((name, part, "enthalpy", 0, repr(enthalpy)))
    rows += [
        (name, "core_state", member, 0, repr(value))
        for member, value in (
            ("system_pressure", case.pressure_pa),
            ("inlet_enthalpy", case.inlet_enthalpy),
            ("flow", case.first_flow_kg_s),
            ("heat", case.heat_w),
            ("heated_length", HEATED_LENGTH_M),
            ("loss", case.core_loss_per_m4),
        )
    ]
    rows += [(name, f"at_rest/{pump}", "speed", 0, "0.0") for pump in case.at_rest]
    value = x * network.units()
    n, m = len(network.cells), len(network.joints)
    rows.append((name, "result", "last", 0, repr(float(value[-1]))))
    if network.runs:
        rows.append((name, "result", "relative_speed", 0, repr(float(value[-2]))))
    # What the engine is told of the core: its drop at the guessed flow.
    mean = case.inlet_enthalpy + 0.5 * case.heat_w / case.first_flow_kg_s
    drop = density(case.pressure_pa, mean) * GRAVITY_M_S2 * HEATED_LENGTH_M
    drop += (
        case.core_loss_per_m4
        * case.first_flow_kg_s**2
        / density(case.pressure_pa, case.inlet_enthalpy)
    )
    rows.append((name, "core_state", "pressure_drop", 0, repr(drop)))
    for k, (part, cell) in enumerate(network.cells):
        if isinstance(
            case.plant.components[part], loop.PressureBoundary | loop.WaterSource | loop.Core
        ):
            continue
        rows.append((name, f"result/{part}", "enthalpy", cell, repr(float(value[k]))))
        rows.append((name, f"result/{part}", "pressure", cell, repr(float(value[n + k]))))
    flows = {
        joint.connection: float(w)
        for joint, w in zip(network.joints, value[2 * n : 2 * n + m], strict=True)
        if joint.connection is not None
    }
    rows += [
        (name, "result/connections", "flow", k, repr(flows[k]))
        for k in range(len(case.plant.connections))
    ]
    rows += [(name, "state", "x", k, repr(float(v))) for k, v in enumerate(x)]
    return rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    output = cast("Path", parser.parse_args(argv).output)
    rows: list[Row] = []
    for name, case in cases().items():
        network = Network(case)
        rows += file_rows(name, case, network, network.solve())
    lines = [",".join(CSV_COLUMNS), *(",".join(map(str, row)) for row in rows)]
    output.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
