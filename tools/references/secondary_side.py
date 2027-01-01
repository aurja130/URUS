# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of the secondary side of the steam generators (milestone 5.2, TM 17.11).

The steam side alone: the temperatures of the primary water in the tube cells are given and do not
change. Implicit Euler steps of TM Eqs. (17.14)-(17.18), without metal. The engine reduces a step
to one root in the line's temperature; here nothing is eliminated. The unknowns are the temperature,
the mass of water, the steam to the line and the feedwater of every steam generator and the line's
temperature. Every condition of the equations has its branches: a steam generator gives steam to the
line or is shut off; its feedwater is at 0, on its programme or at its largest; a valve is shut,
between or open. Within one choice of branches the equations are smooth and solved by Newton's
method with a dense matrix of differences; the choice is then corrected from the result until the
result agrees with it, and if that runs in a circle every choice is tried.

Water is IAPWS-IF97: region 1 and the saturation line from `coolant_channel`, region 2 here. The
feedwater's enthalpy is that of region 1 at its temperature and the pressure at the start of the
step, or its own saturation pressure where that is higher. This module shares no code with the
engine.

Data of every case: volume 166.0 m^3, water 99.8 m^3 without load and 52.0 m^3 at full load, full
steam flow 441.0 kg/s per steam generator, feedwater time constant 120 s and largest flow
1.4 * 441.0 kg/s, conductance 29.8e6 W/K per steam generator in equal parts over its tube cells.
At the start both phases are saturated at T0 and the water has the volume of the programme at d0.

- `load_step`: tubes 590, 575, 560 K; T0 545 K, d0 0.9; demand 0.5, feedwater 470 K; 40 x 5 s.
- `heat_backwards`: tubes 500 K; T0 540 K, d0 0; demand 0, feedwater 320 K; 30 x 20 s.
- `two_unequal`: two steam generators, tubes 585, 570 K and 538, 538 K; T0 545 K, d0 0.5; demand
  0.25 of both together, feedwater 430 K; 40 x 5 s. At each a relief valve: 44.1 kg/s at 7.63e6 Pa,
  shut at 7.858e6 Pa, open at 8.168e6 Pa.
- `dump`: tubes 575, 568 K; T0 560 K, d0 0.1; demand 0, feedwater 322 K; 40 x 5 s. At the line a
  steam dump: 176.4 kg/s at 4.96e6 Pa, shut at 7.63e6 Pa, open at 8.32e6 Pa.
- `dump_by_hand`: as `dump`, but tubes 450, 450 K, the dump's opening 0.3 by hand from the start,
  60 x 30 s.
- `demand_beyond_feedwater`: as `load_step`, but demand 1.5; the feedwater stays at its largest and
  the water content falls.
- `no_load_start`: as `two_unequal`, but d0 0; the shut-off steam generator takes no feedwater.
- `both_on_line`: as `two_unequal`, but tubes 582, 577 K and 581, 576 K, T0 566 K, d0 0.1,
  demand 0.1; both give steam and both relief valves open.

The file has every fifth step and the last; its lines with `#` repeat the data. `heat_w` is the
heat from the tubes, `steam_flow_kg_s` the steam to the line, `valve_flow_kg_s` that through the
valve at the steam generator, `line_valve_kg_s` that through the valve at the line.

`python3 -m tools.references.secondary_side` writes tests/verification/secondary_side_reference.csv
and prints the balances of every case.
"""

from __future__ import annotations

import argparse
import itertools
import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final, cast

import numpy as np
import numpy.typing as npt

from tools.references import coolant_channel as water

type Array = npt.NDArray[np.float64]

DESCRIPTION: Final = "Independent reference of the secondary side (milestone 5.2)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "secondary_side_reference.csv"
CSV_COLUMNS: Final = (
    "case",
    "step",
    "steam_generator",
    "time_s",
    "temperature_k",
    "pressure_pa",
    "water_volume_m3",
    "mass_kg",
    "energy_j",
    "steam_flow_kg_s",
    "valve_flow_kg_s",
    "feedwater_flow_kg_s",
    "heat_w",
    "line_temperature_k",
    "line_valve_kg_s",
)
WRITE_EVERY: Final = 5

VOLUME_M3: Final = 166.0
WATER_NO_LOAD_M3: Final = 99.8
WATER_FULL_LOAD_M3: Final = 52.0
FULL_STEAM_KG_S: Final = 441.0  # per steam generator
FEEDWATER_TIME_S: Final = 120.0
FEEDWATER_MAX_KG_S: Final = 1.4 * FULL_STEAM_KG_S
CONDUCTANCE_W_K: Final = 29.8e6  # per steam generator

# Scales of the unknowns and equations.
WATER_SCALE_KG: Final = 1.0e4
POWER_SCALE_W: Final = 1.0e9
DIFFERENCE: Final = 1.0e-4  # of a scaled unknown
NEWTON_LIMIT: Final = 40
STEP_LIMIT: Final = 1.0e-10  # scaled; only below it may a step that grew end the iteration
BRANCH_SLACK: Final = 1.0e-9  # round-off allowed where a result stands at a border of its branch
CORRECTION_LIMIT: Final = 20
REGION1_TOP_K: Final = 623.15

# IF97 region 2: p* = 1 MPa, T* = 540 K.
REGION2_PSTAR_PA: Final = 1.0e6
REGION2_TSTAR_K: Final = 540.0
REGION2_R_J_PER_KG_K: Final = 461.526
# Table 10: (J, n) of the ideal-gas part, Eq. (16).
REGION2_IDEAL: Final = (
    (0, -0.96927686500217e1),
    (1, 0.10086655968018e2),
    (-5, -0.56087911283020e-2),
    (-4, 0.71452738081455e-1),
    (-3, -0.40710498223928),
    (-2, 0.14240819171444e1),
    (-1, -0.43839511319450e1),
    (2, -0.28408632460772),
    (3, 0.21268463753307e-1),
)
# Table 11: (I, J, n) of the residual part, Eq. (17).
REGION2_RESIDUAL: Final = (
    (1, 0, -0.17731742473213e-2),
    (1, 1, -0.17834862292358e-1),
    (1, 2, -0.45996013696365e-1),
    (1, 3, -0.57581259083432e-1),
    (1, 6, -0.50325278727930e-1),
    (2, 1, -0.33032641670203e-4),
    (2, 2, -0.18948987516315e-3),
    (2, 4, -0.39392777243355e-2),
    (2, 7, -0.43797295650573e-1),
    (2, 36, -0.26674547914087e-4),
    (3, 0, 0.20481737692309e-7),
    (3, 1, 0.43870667284435e-6),
    (3, 3, -0.32277677238570e-4),
    (3, 6, -0.15033924542148e-2),
    (3, 35, -0.40668253562649e-1),
    (4, 1, -0.78847309559367e-9),
    (4, 2, 0.12790717852285e-7),
    (4, 3, 0.48225372718507e-6),
    (5, 7, 0.22922076337661e-5),
    (6, 3, -0.16714766451061e-10),
    (6, 16, -0.21171472321355e-2),
    (6, 35, -0.23895741934104e2),
    (7, 0, -0.59059564324270e-17),
    (7, 11, -0.12621808899101e-5),
    (7, 25, -0.38946842435739e-1),
    (8, 8, 0.11256211360459e-10),
    (8, 36, -0.82311340897998e1),
    (9, 13, 0.19809712802088e-7),
    (10, 4, 0.10406965210174e-18),
    (10, 10, -0.10234747095929e-12),
    (10, 14, -0.10018179379511e-8),
    (16, 29, -0.80882908646985e-10),
    (16, 50, 0.10693031879409),
    (18, 57, -0.33662250574171),
    (20, 20, 0.89185845355421e-24),
    (20, 35, 0.30629316876232e-12),
    (20, 48, -0.42002467698208e-5),
    (21, 21, -0.59056029685639e-25),
    (22, 53, 0.37826947613457e-5),
    (23, 39, -0.12768608934681e-14),
    (24, 26, 0.73087610595061e-28),
    (24, 40, 0.55414715350778e-16),
    (24, 58, -0.94369707241210e-6),
)


# ----- Water ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Phase:
    volume: float  # m^3/kg
    energy: float  # J/kg
    enthalpy: float  # J/kg


@dataclass(frozen=True)
class Saturated:
    pressure: float
    liquid: Phase
    steam: Phase


def region1(pressure_pa: float, temperature_k: float) -> Phase:
    volume = 1.0 / water.region1_density(pressure_pa, temperature_k)
    enthalpy = water.region1_enthalpy(pressure_pa, temperature_k)
    return Phase(volume, enthalpy - pressure_pa * volume, enthalpy)


def region2(pressure_pa: float, temperature_k: float) -> Phase:
    """IF97 Eqs. (15)-(17) with the relations of Table 12."""
    pi = pressure_pa / REGION2_PSTAR_PA
    tau = REGION2_TSTAR_K / temperature_k
    gamma_pi = 1.0 / pi
    gamma_tau = 0.0
    for j, n in REGION2_IDEAL:
        gamma_tau += n * j * tau ** (j - 1)
    for i, j, n in REGION2_RESIDUAL:
        gamma_pi += n * i * pi ** (i - 1) * (tau - 0.5) ** j
        gamma_tau += n * pi**i * j * (tau - 0.5) ** (j - 1)
    gas = REGION2_R_J_PER_KG_K * temperature_k
    volume = gas / pressure_pa * pi * gamma_pi
    enthalpy = gas * tau * gamma_tau
    return Phase(volume, enthalpy - pressure_pa * volume, enthalpy)


def saturated(temperature_k: float) -> Saturated:
    if not 273.15 <= temperature_k <= REGION1_TOP_K:
        raise ArithmeticError(f"{temperature_k} K is outside regions 1 and 2 at saturation")
    pressure = water.saturation_pressure_pa(temperature_k)
    return Saturated(pressure, region1(pressure, temperature_k), region2(pressure, temperature_k))


# ----- Cases ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Valve:
    """TM Eq. (17.18)."""

    flow_kg_s: float
    flow_pressure_pa: float
    shut_pa: float
    open_pa: float
    by_hand: float | None = None

    def opening(self, pressure_pa: float) -> float:
        """The opening without its limits."""
        return (pressure_pa - self.shut_pa) / (self.open_pa - self.shut_pa)


@dataclass(frozen=True)
class Case:
    tubes_k: tuple[tuple[float, ...], ...]  # per steam generator
    start_k: float
    start_demand: float  # sets the water volume at the start
    demand: float
    feedwater_k: float
    steps: int
    step_s: float
    own_valve: Valve | None = None  # one at each steam generator
    line_valve: Valve | None = None

    @property
    def demand_kg_s(self) -> float:
        return self.demand * FULL_STEAM_KG_S * len(self.tubes_k)


def cases() -> dict[str, Case]:
    dump = Valve(176.4, 4.96e6, 7.63e6, 8.32e6)
    by_hand = Valve(176.4, 4.96e6, 7.63e6, 8.32e6, by_hand=0.3)
    load_step = Case(((590.0, 575.0, 560.0),), 545.0, 0.9, 0.5, 470.0, 40, 5.0)
    two_unequal = Case(
        ((585.0, 570.0), (538.0, 538.0)),
        545.0,
        0.5,
        0.25,
        430.0,
        40,
        5.0,
        own_valve=Valve(44.1, 7.63e6, 7.858e6, 8.168e6),
    )
    return {
        "load_step": load_step,
        "heat_backwards": Case(((500.0,),), 540.0, 0.0, 0.0, 320.0, 30, 20.0),
        "two_unequal": two_unequal,
        "dump": Case(((575.0, 568.0),), 560.0, 0.1, 0.0, 322.0, 40, 5.0, line_valve=dump),
        "dump_by_hand": Case(
            ((450.0, 450.0),), 560.0, 0.1, 0.0, 322.0, 60, 30.0, line_valve=by_hand
        ),
        "demand_beyond_feedwater": replace(load_step, demand=1.5),
        "no_load_start": replace(two_unequal, start_demand=0.0),
        "both_on_line": replace(
            two_unequal,
            tubes_k=((582.0, 577.0), (581.0, 576.0)),
            start_k=566.0,
            start_demand=0.1,
            demand=0.1,
        ),
    }


def programme_m3(demand: float) -> float:
    """V* of TM 17.11."""
    return WATER_NO_LOAD_M3 + (WATER_FULL_LOAD_M3 - WATER_NO_LOAD_M3) * min(demand, 1.0)


# ----- One step -------------------------------------------------------------------------------


@dataclass(frozen=True)
class State:
    """At the end of a step; lists go over the steam generators."""

    temperature: tuple[float, ...]
    water_mass: tuple[float, ...]
    steam: tuple[float, ...]  # to the line
    feedwater: tuple[float, ...]
    line_temperature: float
    mass: tuple[float, ...]
    energy: tuple[float, ...]
    pressure: tuple[float, ...]
    water_volume: tuple[float, ...]
    valve: tuple[float, ...]
    heat: tuple[float, ...]
    line_valve: float


@dataclass(frozen=True)
class Branches:
    """Feedwater and valves: -1 at the lower limit, 0 between, 1 at the upper limit."""

    joined: tuple[bool, ...]  # to the line
    feedwater: tuple[int, ...]
    own_valve: tuple[int, ...]
    line_valve: int


def contents(t: float, water_mass: float) -> tuple[float, float]:
    """M and U of TM Eq. (17.14)."""
    at = saturated(t)
    steam_mass = (VOLUME_M3 - water_mass * at.liquid.volume) / at.steam.volume
    return (
        water_mass + steam_mass,
        water_mass * at.liquid.energy + steam_mass * at.steam.energy,
    )


def valve_flow(valve: Valve | None, branch: int, pressure: float) -> float:
    if valve is None:
        return 0.0
    if valve.by_hand is not None:
        opening = valve.by_hand
    else:
        opening = (0.0, valve.opening(pressure), 1.0)[branch + 1]
    return valve.flow_kg_s * opening * pressure / valve.flow_pressure_pa


def _side(opening: float) -> int:
    return -1 if opening < 0.0 else 1 if opening > 1.0 else 0


class Step:
    """The equations of one step from `before`."""

    def __init__(self, case: Case, before: State) -> None:
        self.case = case
        self.before = before
        self.count = len(case.tubes_k)
        feedwater_saturation = water.saturation_pressure_pa(case.feedwater_k)
        self.feedwater_enthalpy = [
            region1(max(p, feedwater_saturation), case.feedwater_k).enthalpy
            for p in before.pressure
        ]

    def packed(self, state: State) -> Array:
        columns = zip(
            state.temperature, state.water_mass, state.steam, state.feedwater, strict=True
        )
        scaled = [
            value
            for t, mass, steam, feed in columns
            for value in (
                t,
                mass / WATER_SCALE_KG,
                steam / FULL_STEAM_KG_S,
                feed / FULL_STEAM_KG_S,
            )
        ]
        return np.array([*scaled, state.line_temperature])

    def state(self, x: Array, branches: Branches) -> State:
        values = [float(value) for value in x]
        line = values.pop()
        t = tuple(values[0::4])
        mass = tuple(WATER_SCALE_KG * value for value in values[1::4])
        at = [saturated(value) for value in t]
        held = [contents(value, m) for value, m in zip(t, mass, strict=True)]
        return State(
            temperature=t,
            water_mass=mass,
            steam=tuple(FULL_STEAM_KG_S * value for value in values[2::4]),
            feedwater=tuple(FULL_STEAM_KG_S * value for value in values[3::4]),
            line_temperature=line,
            mass=tuple(m for m, _ in held),
            energy=tuple(u for _, u in held),
            pressure=tuple(s.pressure for s in at),
            water_volume=tuple(m * s.liquid.volume for m, s in zip(mass, at, strict=True)),
            valve=tuple(
                valve_flow(self.case.own_valve, branch, s.pressure)
                for branch, s in zip(branches.own_valve, at, strict=True)
            ),
            heat=tuple(
                math.fsum(CONDUCTANCE_W_K / len(tubes) * (cell - value) for cell in tubes)
                for tubes, value in zip(self.case.tubes_k, t, strict=True)
            ),
            line_valve=valve_flow(
                self.case.line_valve, branches.line_valve, water.saturation_pressure_pa(line)
            ),
        )

    def programmed_feedwater(self, state: State, n: int) -> float:
        """TM Eq. (17.16) without its limits."""
        missing = programme_m3(self.case.demand) / saturated(state.temperature[n]).liquid.volume
        missing -= state.water_mass[n]
        return state.steam[n] + state.valve[n] + missing / FEEDWATER_TIME_S

    def misses(self, x: Array, branches: Branches) -> Array:
        """TM Eqs. (17.15)-(17.17), scaled, within the branches."""
        state = self.state(x, branches)
        result: list[float] = []
        for n in range(self.count):
            out = state.steam[n] + state.valve[n]
            feed = state.feedwater[n]
            stored = (state.mass[n] - self.before.mass[n]) / self.case.step_s
            result.append((stored - feed + out) / FULL_STEAM_KG_S)
            stored = (state.energy[n] - self.before.energy[n]) / self.case.step_s
            carried = feed * self.feedwater_enthalpy[n]
            carried -= out * saturated(state.temperature[n]).steam.enthalpy
            result.append((stored - carried - state.heat[n]) / POWER_SCALE_W)
            if branches.feedwater[n] == 0:
                target = self.programmed_feedwater(state, n)
            else:
                target = FEEDWATER_MAX_KG_S if branches.feedwater[n] > 0 else 0.0
            result.append((feed - target) / FULL_STEAM_KG_S)
            if branches.joined[n]:
                result.append(state.temperature[n] - state.line_temperature)
            else:
                result.append(state.steam[n] / FULL_STEAM_KG_S)
        drawn = self.case.demand_kg_s + state.line_valve
        result.append((math.fsum(state.steam) - drawn) / FULL_STEAM_KG_S)
        return np.array(result)

    def newton(self, x: Array, branches: Branches) -> Array:
        """The root within the branches, to round-off: steps are taken until they stop shrinking."""
        last = math.inf
        for _ in range(NEWTON_LIMIT):
            miss = self.misses(x, branches)
            matrix = np.empty((x.size, x.size))
            for column in range(x.size):
                shift = np.zeros(x.size)
                shift[column] = DIFFERENCE
                change = self.misses(x + shift, branches) - self.misses(x - shift, branches)
                matrix[:, column] = change / (2.0 * DIFFERENCE)
            step = np.linalg.solve(matrix, miss)
            size = float(np.abs(step).max())
            if size >= last and last < STEP_LIMIT:
                return x
            x = x - step
            last = size
        raise ArithmeticError(f"no convergence within {branches}")

    def start_branches(self) -> Branches:
        own, line = self.case.own_valve, self.case.line_valve
        return Branches(
            joined=(True,) * self.count,
            feedwater=(0,) * self.count,
            own_valve=tuple(
                0 if own is None or own.by_hand is not None else _side(own.opening(p))
                for p in self.before.pressure
            ),
            line_valve=0
            if line is None or line.by_hand is not None
            else _side(line.opening(water.saturation_pressure_pa(self.before.line_temperature))),
        )

    def corrected(self, state: State, branches: Branches) -> Branches:
        """The branches that the state itself asks for; the same ones if it is the solution."""

        def limited(branch: int, value: float, low: float, high: float) -> int:
            slack = BRANCH_SLACK * (high - low)
            if branch == 0:
                return -1 if value < low - slack else 1 if value > high + slack else 0
            within = value > low + slack if branch < 0 else value < high - slack
            return 0 if within else branch

        def valve_branch(valve: Valve | None, branch: int, pressure: float) -> int:
            if valve is None or valve.by_hand is not None:
                return 0
            return limited(branch, valve.opening(pressure), 0.0, 1.0)

        line = state.line_temperature
        joined = [
            steam >= -BRANCH_SLACK * FULL_STEAM_KG_S if joins else t > line + BRANCH_SLACK * line
            for joins, steam, t in zip(branches.joined, state.steam, state.temperature, strict=True)
        ]
        if not any(joined):  # the line has the highest pressure
            joined[state.temperature.index(max(state.temperature))] = True
        return Branches(
            joined=tuple(joined),
            feedwater=tuple(
                limited(branch, self.programmed_feedwater(state, n), 0.0, FEEDWATER_MAX_KG_S)
                for n, branch in enumerate(branches.feedwater)
            ),
            own_valve=tuple(
                valve_branch(self.case.own_valve, branch, p)
                for branch, p in zip(branches.own_valve, state.pressure, strict=True)
            ),
            line_valve=valve_branch(
                self.case.line_valve, branches.line_valve, water.saturation_pressure_pa(line)
            ),
        )

    def solve(self, branches: Branches) -> tuple[State, Branches]:
        start = self.packed(self.before)
        seen: set[Branches] = set()
        while branches not in seen and len(seen) < CORRECTION_LIMIT:
            seen.add(branches)
            try:
                state = self.state(self.newton(start, branches), branches)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                break
            wanted = self.corrected(state, branches)
            if wanted == branches:
                return state, branches
            branches = wanted
        found = self.every_solution()
        if not found:
            raise ArithmeticError("no choice of branches solves the step")
        return found[0]

    def every_solution(self) -> list[tuple[State, Branches]]:
        """The states that agree with their branches, over every choice of branches."""

        def choices(valve: Valve | None) -> tuple[int, ...]:
            return (0,) if valve is None or valve.by_hand is not None else (-1, 0, 1)

        start = self.packed(self.before)
        found: list[tuple[State, Branches]] = []
        for joined, feedwater, own, line in itertools.product(
            itertools.product((True, False), repeat=self.count),
            itertools.product((0, -1, 1), repeat=self.count),
            itertools.product(choices(self.case.own_valve), repeat=self.count),
            choices(self.case.line_valve),
        ):
            if not any(joined):
                continue
            branches = Branches(joined, feedwater, own, line)
            try:
                state = self.state(self.newton(start, branches), branches)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError):
                continue
            if self.corrected(state, branches) == branches:
                found.append((state, branches))
        return found


# ----- The run --------------------------------------------------------------------------------


def start(case: Case) -> State:
    """Saturated at T0; the flows are only where the first Newton iteration starts."""
    at = saturated(case.start_k)
    count = len(case.tubes_k)
    volume = programme_m3(case.start_demand)
    mass = volume / at.liquid.volume
    held = contents(case.start_k, mass)
    flow = case.demand_kg_s / count
    return State(
        temperature=(case.start_k,) * count,
        water_mass=(mass,) * count,
        steam=(flow,) * count,
        feedwater=(flow,) * count,
        line_temperature=case.start_k,
        mass=(held[0],) * count,
        energy=(held[1],) * count,
        pressure=(at.pressure,) * count,
        water_volume=(volume,) * count,
        valve=(0.0,) * count,
        heat=(0.0,) * count,
        line_valve=0.0,
    )


def run(case: Case) -> list[State]:
    """The start and the state after every step."""
    states = [start(case)]
    branches = Step(case, states[0]).start_branches()
    for _ in range(case.steps):
        state, branches = Step(case, states[-1]).solve(branches)
        states.append(state)
    return states


def balance(case: Case, states: Sequence[State]) -> tuple[float, float, float, float]:
    """The change of the content over the run and what its flows leave unexplained: kg, kg, J, J."""
    incoming: list[float] = []
    heating: list[float] = []
    for before, after in itertools.pairwise(states):
        step = Step(case, before)
        for n, t in enumerate(after.temperature):
            out = after.steam[n] + after.valve[n]
            feed = after.feedwater[n]
            incoming.append(case.step_s * (feed - out))
            carried = feed * step.feedwater_enthalpy[n] - out * saturated(t).steam.enthalpy
            heating.append(case.step_s * (carried + after.heat[n]))
    mass = math.fsum(states[-1].mass) - math.fsum(states[0].mass)
    energy = math.fsum(states[-1].energy) - math.fsum(states[0].energy)
    return mass, mass - math.fsum(incoming), energy, energy - math.fsum(heating)


# ----- The file -------------------------------------------------------------------------------


def _valve_text(valve: Valve) -> str:
    text = (
        f"{valve.flow_kg_s} kg/s at {valve.flow_pressure_pa} Pa, "
        f"shut {valve.shut_pa} Pa, open {valve.open_pa} Pa"
    )
    return text if valve.by_hand is None else f"{text}, opening {valve.by_hand} by hand"


def header() -> list[str]:
    lines = [
        "SPDX-License-Identifier: GPL-3.0-or-later",
        "Copyright (C) 2027 Aurora Jahan",
        "Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.",
        "Written by python3 -m tools.references.secondary_side; TM Eqs. (17.14)-(17.18).",
        f"Per steam generator: volume {VOLUME_M3} m3, water {WATER_NO_LOAD_M3} m3 without load and"
        f" {WATER_FULL_LOAD_M3} m3 at full load, full steam flow {FULL_STEAM_KG_S} kg/s,"
        f" feedwater time constant {FEEDWATER_TIME_S} s and largest flow"
        f" 1.4 x {FULL_STEAM_KG_S} kg/s, conductance {CONDUCTANCE_W_K} W/K in equal parts.",
    ]
    for name, case in cases().items():
        tubes = " and ".join(" ".join(map(str, cells)) for cells in case.tubes_k)
        text = (
            f"{name}: tubes {tubes} K; start {case.start_k} K, water for demand"
            f" {case.start_demand}; demand {case.demand}; feedwater {case.feedwater_k} K;"
            f" {case.steps} steps of {case.step_s} s"
        )
        if case.own_valve is not None:
            text += f"; valve at each steam generator {_valve_text(case.own_valve)}"
        if case.line_valve is not None:
            text += f"; valve at the line {_valve_text(case.line_valve)}"
        lines.append(text)
    return [f"# {line}" for line in lines]


def rows(name: str, case: Case, states: Sequence[State]) -> list[str]:
    result: list[str] = []
    for step, state in enumerate(states):
        if step == 0 or (step % WRITE_EVERY != 0 and step != case.steps):
            continue
        for n in range(len(case.tubes_k)):
            values = (
                step * case.step_s,
                state.temperature[n],
                state.pressure[n],
                state.water_volume[n],
                state.mass[n],
                state.energy[n],
                state.steam[n],
                state.valve[n],
                state.feedwater[n],
                state.heat[n],
                state.line_temperature,
                state.line_valve,
            )
            result.append(",".join([name, str(step), str(n + 1), *map(repr, values)]))
    return result


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("output", nargs="?", type=Path, default=REFERENCE_CSV)
    output = cast("Path", parser.parse_args(argv).output)
    lines = [*header(), ",".join(CSV_COLUMNS)]
    for name, case in cases().items():
        states = run(case)
        lines += rows(name, case, states)
        mass, mass_left, energy, energy_left = balance(case, states)
        print(
            f"{name}: mass {mass:+.6e} kg, unexplained {mass_left:+.1e} kg;"
            f" energy {energy:+.6e} J, unexplained {energy_left:+.1e} J"
        )
    output.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
