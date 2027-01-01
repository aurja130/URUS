# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Independent reference of a pressurizer with and without steam (milestone 5.3, TM 17.3).

The vessel alone, with every inflow given: implicit steps of TM Eqs. (17.4a)-(17.4c) and, when it
holds no steam or a step would leave none, of (17.4e). Each of the two ways makes the contents a
function of the pressure at the end of the step; the pressure is where they fill the vessel. The
way with steam holds if it leaves steam, the way without if it leaves none of what there was.
`Step.every_solution` looks for all the roots of both over the whole range of pressure: a large
valve on a nearly full vessel can have several, where steam that boils into it cools the water. No
step of these cases does; `Step.solve` would take the one next to the pressure at the start.

Where the text leaves a choice, this is done here:

- The steam does its work, its condensate falls out, what boils off joins, the spray condenses some
  of the mixture, and the valves let off the same: both W_co and W_v take h_s of the end.
- When the steam goes within the step, its volume at the end is 0: all of V dp belongs to the water,
  and the steam that the valves take, r_s h_s, has had no work.
- `r_s` is the steam left after condensate, spray and boiling, at most what the valves pass. With it
  taken out of M' and H', M_b of the text is the steam that stays; nothing is taken twice.
- Without steam its enthalpy is written as 0.

Water is IAPWS-IF97, regions 1, 2 and the saturation line, from `secondary_side` and
`coolant_channel`. This module shares no code with the engine.

Every case has a vessel of 10 m^3. The header of the file has the start, the flows and the valve of
each; what they are for:

- `water_added`: full and cold, a little water in; the pressure rises.
- `first_steam`: full and hot, heaters on and a small outsurge; the first steam forms and grows. In
  the last 20 steps a little spray, which meets superheated steam while water boils.
- `collapse`: cold spray and a cold insurge take the last steam; then full.
- `valve_passes_water`: full, an insurge against a relief valve that ends passing it as water.
- `valve_takes_the_last_steam`: little steam; one step lets it off and then water.
- `flash_through_the_valve`: full, the valve open; the water boils and steam leaves.
- `squeezed`: an insurge superheats the steam, then an outsurge makes it condense and water boil.

`python3 -m tools.references.full_pressurizer` writes
tests/verification/full_pressurizer_reference.csv and prints the balances of every case.
"""

from __future__ import annotations

import argparse
import itertools
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Final, cast

from tools.references import coolant_channel as water
from tools.references.secondary_side import REGION1_TOP_K, Saturated, region1, region2

DESCRIPTION: Final = "Independent reference of a pressurizer with and without steam (5.3)."
REPO_ROOT: Final = Path(__file__).resolve().parents[2]
REFERENCE_CSV: Final = REPO_ROOT / "tests" / "verification" / "full_pressurizer_reference.csv"
CSV_COLUMNS: Final = (
    "case",
    "step",
    "dt_s",
    "surge_kg_s",
    "surge_h_j_kg",
    "spray_kg_s",
    "spray_h_j_kg",
    "heater_w",
    "valve_opening",
    "pressure_pa",
    "water_kg",
    "water_h_j_kg",
    "steam_kg",
    "steam_h_j_kg",
    "valve_steam_kg_s",
    "valve_water_kg_s",
)

VOLUME_M3: Final = 10.0
NO_STEAM: Final = 1.0e-9  # of the volume; with less at its start a step takes (17.4e)

LOWEST_K: Final = 273.16
HIGHEST_K: Final = 1073.15  # of region 2
LOWEST_PA: Final = 1.0e5
HIGHEST_PA: Final = 1.65e7  # regions 1 and 2 meet the saturation line up to 16.529 MPa
FIRST_STRIDE_PA: Final = 100.0
ROOT_LIMIT: Final = 200
WORK_LIMIT: Final = 50
EPS: Final = 2.0**-52


# ----- Water ----------------------------------------------------------------------------------


def root(function: Callable[[float], float], low: float, high: float) -> float:
    """Chandrupatla's method, until the bracket is two units of the last place wide."""
    a, b = high, low
    fa, fb = function(a), function(b)
    if fa == 0.0 or fb == 0.0:
        return a if fa == 0.0 else b
    if (fa > 0.0) == (fb > 0.0):
        raise ArithmeticError(f"no change of sign between {low} and {high}")
    c, fc = a, fa
    part = 0.5
    for _ in range(ROOT_LIMIT):
        x = a + part * (b - a)
        fx = function(x)
        if (fx > 0.0) == (fa > 0.0):
            c, fc = a, fa
        else:
            c, fc, b, fb = b, fb, a, fa
        a, fa = x, fx
        best, miss = (a, fa) if abs(fa) < abs(fb) else (b, fb)
        smallest = 2.0 * EPS * abs(best) / abs(b - a)
        if smallest >= 0.5 or miss == 0.0:
            return best
        xi, phi = (a - b) / (c - b), (fa - fb) / (fc - fb)
        part = 0.5
        if phi * phi < xi and (1.0 - phi) ** 2 < 1.0 - xi:  # inverse quadratic interpolation
            part = fa / (fb - fa) * fc / (fb - fc)
            part += (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
        part = min(1.0 - smallest, max(smallest, part))
    raise ArithmeticError(f"no root to round-off between {low} and {high}")


@lru_cache(maxsize=4096)
def boiling(pressure_pa: float) -> tuple[float, Saturated]:
    """The saturation temperature and both phases."""
    temperature = root(
        lambda t: water.saturation_pressure_pa(t) - pressure_pa, LOWEST_K, REGION1_TOP_K
    )
    liquid, steam = region1(pressure_pa, temperature), region2(pressure_pa, temperature)
    return temperature, Saturated(pressure_pa, liquid, steam)


def water_volume(pressure_pa: float, enthalpy: float) -> float:
    """Of a kilogram of water at or below saturation."""
    top, at = boiling(pressure_pa)
    if enthalpy >= at.liquid.enthalpy:
        return at.liquid.volume
    temperature = root(lambda t: region1(pressure_pa, t).enthalpy - enthalpy, LOWEST_K, top)
    return region1(pressure_pa, temperature).volume


def steam_volume(pressure_pa: float, enthalpy: float) -> float:
    """Of a kilogram of steam at or above saturation."""
    bottom, at = boiling(pressure_pa)
    if enthalpy <= at.steam.enthalpy:
        return at.steam.volume
    temperature = root(lambda t: region2(pressure_pa, t).enthalpy - enthalpy, bottom, HIGHEST_K)
    return region2(pressure_pa, temperature).volume


# ----- Cases ----------------------------------------------------------------------------------


@dataclass(frozen=True)
class State:
    pressure: float
    water_mass: float
    water_enthalpy: float
    steam_mass: float
    steam_enthalpy: float  # 0 without steam
    valve_steam: float = 0.0  # kg/s, over the step that ends here
    valve_water: float = 0.0
    valve_steam_enthalpy: float = 0.0

    @property
    def mass(self) -> float:
        return self.water_mass + self.steam_mass

    @property
    def enthalpy(self) -> float:
        return self.water_mass * self.water_enthalpy + self.steam_mass * self.steam_enthalpy


@dataclass(frozen=True)
class Flows:
    surge: float = 0.0  # kg/s, positive into the vessel
    surge_enthalpy: float = 0.0  # of an insurge
    spray: float = 0.0
    spray_enthalpy: float = 0.0
    heater: float = 0.0
    opening: float | None = 0.0  # by hand; None: the ramp


@dataclass(frozen=True)
class Valve:
    capacity_kg_s: float
    shut_pa: float | None = None  # without a ramp it is opened by hand
    open_pa: float | None = None

    def flow(self, opening: float | None, pressure_pa: float) -> float:
        if opening is None:
            if self.shut_pa is None or self.open_pa is None:
                raise ValueError("a valve without a ramp needs an opening")
            opening = (pressure_pa - self.shut_pa) / (self.open_pa - self.shut_pa)
            opening = min(1.0, max(0.0, opening))
        return self.capacity_kg_s * opening


@dataclass(frozen=True)
class Case:
    pressure_pa: float
    water_k: float
    steam_m3: float  # saturated steam at the start
    step_s: float
    phases: tuple[tuple[int, Flows], ...]  # steps and their flows, in turn
    valve: Valve = Valve(0.0)

    @property
    def flows(self) -> list[Flows]:
        return [flows for count, flows in self.phases for _ in range(count)]


def cases() -> dict[str, Case]:
    return {
        "water_added": Case(2.5e6, 333.0, 0.0, 5.0, ((30, Flows(0.1, 200.0e3)),)),
        "first_steam": Case(
            2.6e6,
            470.0,
            0.0,
            30.0,
            (
                (20, Flows(-0.56, heater=1.8e6)),
                (20, Flows(-0.56, heater=0.4e6)),
                (20, Flows(-0.56, 0.0, 0.05, 230.0e3, heater=0.4e6)),
            ),
        ),
        "collapse": Case(
            2.6e6,
            469.0,
            0.4,
            5.0,
            ((34, Flows(0.5, 230.0e3, 2.0, 230.0e3)), (16, Flows(0.1, 230.0e3))),
        ),
        "valve_passes_water": Case(
            2.6e6,
            479.0,
            0.0,
            2.0,
            ((30, Flows(8.0, 800.0e3, opening=None)),),
            Valve(20.0, 3.0e6, 3.5e6),
        ),
        "valve_takes_the_last_steam": Case(
            2.6e6,
            490.0,
            0.01,
            1.0,
            (
                (5, Flows(2.0, 900.0e3)),
                (1, Flows(18.0, 900.0e3, opening=0.5)),
                (20, Flows(12.0, 900.0e3, opening=0.5)),
            ),
            Valve(24.0),
        ),
        "flash_through_the_valve": Case(
            2.6e6, 480.0, 0.0, 5.0, ((40, Flows(opening=0.5)),), Valve(10.0)
        ),
        "squeezed": Case(2.6e6, 490.0, 0.5, 5.0, ((20, Flows(2.0, 900.0e3)), (30, Flows(-3.0)))),
    }


# ----- One step -------------------------------------------------------------------------------


@dataclass(frozen=True)
class Trial:
    """What a way makes of the vessel at a pressure."""

    state: State
    excess_m3: float  # volume of the contents less that of the vessel
    holds: bool  # the way agrees with its own result


class Step:
    """The equations of one step from `before`."""

    def __init__(self, case: Case, flows: Flows, before: State) -> None:
        self.dt = case.step_s
        self.valve = case.valve
        self.flows = flows
        self.before = before
        volume = 0.0
        if before.steam_mass > 0.0:
            volume = before.steam_mass * steam_volume(before.pressure, before.steam_enthalpy)
        self.has_steam = volume > NO_STEAM * VOLUME_M3

    def surge_heat(self, pressure: float) -> float:
        """What the surge brings, J/s; water that leaves boils no later than at the new pressure."""
        if self.flows.surge >= 0.0:
            return self.flows.surge * self.flows.surge_enthalpy
        saturation = boiling(pressure)[1].liquid.enthalpy
        return self.flows.surge * min(self.before.water_enthalpy, saturation)

    def water_heat(self, pressure: float, condensate_heat: float) -> float:
        """Of the water, J, without its work, the steam condensed by the spray and the boiled."""
        flows = self.flows
        spray = flows.spray * boiling(pressure)[1].liquid.enthalpy
        gain = self.dt * (self.surge_heat(pressure) + spray + flows.heater)
        return self.before.water_mass * self.before.water_enthalpy + gain + condensate_heat

    def dried(self, at: Saturated, enthalpy: float) -> tuple[float, float, float]:
        """Condensate, the steam left and its enthalpy, no less than saturated."""
        h_f, h_g = at.liquid.enthalpy, at.steam.enthalpy
        mass = self.before.steam_mass
        condensate = max(0.0, mass * (h_g - enthalpy) / (h_g - h_f))
        return condensate, mass - condensate, max(enthalpy, h_g)

    def condensed_by_spray(self, at: Saturated, steam_enthalpy: float) -> float:
        """TM Eq. (17.4b), kg."""
        h_f = at.liquid.enthalpy
        cold = h_f - self.flows.spray_enthalpy
        return self.dt * self.flows.spray * cold / (steam_enthalpy - h_f)

    def with_steam(self, pressure: float) -> Trial:
        """TM Eqs. (17.4a), (17.4b); steam masses below 0 are kept, to have a smooth function."""
        at = boiling(pressure)[1]
        h_f, h_g = at.liquid.enthalpy, at.steam.enthalpy
        before, flows, dt = self.before, self.flows, self.dt
        rise = pressure - before.pressure
        let_off = dt * self.valve.flow(flows.opening, pressure)

        def given(volume: float) -> tuple[State, float]:
            """Everything, if the water's volume at the end were `volume`; and what it is then."""
            work = (VOLUME_M3 - volume) * rise / before.steam_mass
            condensate, there, h_s = self.dried(at, before.steam_enthalpy + work)
            mass = before.water_mass + dt * (flows.surge + flows.spray) + condensate
            heat = self.water_heat(pressure, condensate * h_f) + volume * rise
            boiled = max(0.0, (heat - mass * h_f) / (h_g - h_f))
            if boiled > 0.0:
                h_s = (there * h_s + boiled * h_g) / (there + boiled)
            by_spray = self.condensed_by_spray(at, h_s)
            mass += by_spray - boiled
            h_w = (heat + by_spray * h_f - boiled * h_g) / mass
            steam = there + boiled - by_spray - let_off
            state = State(pressure, mass, h_w, steam, h_s, let_off / dt, 0.0, h_s)
            return state, mass * water_volume(pressure, h_w)

        # The water's volume moves itself by some 1e-3 of an error in it.
        volume = VOLUME_M3
        last = math.inf
        for _ in range(WORK_LIMIT):
            state, result = given(volume)
            change = abs(result - volume)
            volume = result
            if change == 0.0 or (change >= last and change < 1.0e-12 * VOLUME_M3):
                break
            last = change
        else:
            raise ArithmeticError(f"no volume of water at {pressure} Pa")
        steam = state.steam_mass * steam_volume(pressure, state.steam_enthalpy)
        return Trial(state, volume + steam - VOLUME_M3, state.steam_mass > 0.0)

    def without_steam(self, pressure: float) -> Trial:
        """TM Eq. (17.4e)."""
        at = boiling(pressure)[1]
        h_f, h_g = at.liquid.enthalpy, at.steam.enthalpy
        before, flows, dt = self.before, self.flows, self.dt
        mass = before.mass + dt * (flows.surge + flows.spray)
        work = VOLUME_M3 * (pressure - before.pressure)
        heat = before.enthalpy + work
        heat += dt * (self.surge_heat(pressure) + flows.spray * flows.spray_enthalpy + flows.heater)

        if self.has_steam:
            condensate, there, h_s = self.dried(at, before.steam_enthalpy)
            water_mass = before.water_mass + dt * (flows.surge + flows.spray) + condensate
            excess = self.water_heat(pressure, condensate * h_f) + work - water_mass * h_f
            boiled = max(0.0, excess / (h_g - h_f))
            if boiled > 0.0:
                h_s = (there * h_s + boiled * h_g) / (there + boiled)
            steam = max(0.0, there + boiled - self.condensed_by_spray(at, h_s))
        else:
            steam, h_s = max(0.0, (heat - mass * h_f) / (h_g - h_f)), h_g

        h_valve = h_s
        let_off = dt * self.valve.flow(flows.opening, pressure)
        as_steam = min(steam, let_off)
        as_water = let_off - as_steam
        mass -= as_steam
        heat -= as_steam * h_s
        if steam <= let_off:
            h_w, stays, h_s = heat / mass, 0.0, 0.0
            volume = (mass - as_water) * water_volume(pressure, h_w)
        else:
            h_w, stays, h_s = h_f, (heat - mass * h_f) / (h_g - h_f), h_g
            volume = (mass - stays) * at.liquid.volume + stays * at.steam.volume
        state = State(
            pressure,
            mass - stays - as_water,
            h_w,
            stays,
            h_s,
            as_steam / dt,
            as_water / dt,
            h_valve,
        )
        return Trial(state, volume - VOLUME_M3, not self.has_steam or stays == 0.0)

    def nearest(self, way: Callable[[float], Trial]) -> Trial | None:
        """The root next to the pressure at the start: too large a volume asks for more."""
        here = self.before.pressure
        excess = way(here).excess_m3
        stride = math.copysign(FIRST_STRIDE_PA, excess)
        while LOWEST_PA < here < HIGHEST_PA:
            there = min(HIGHEST_PA, max(LOWEST_PA, here + stride))
            try:
                other = way(there).excess_m3
                if (other > 0.0) != (excess > 0.0):
                    return way(root(lambda p: way(p).excess_m3, here, there))
            except ArithmeticError:  # out of the range of the water's equations
                return None
            here, excess = there, other
            stride *= 2.0
        return None

    def solve(self) -> State:
        ways = (self.with_steam, self.without_steam) if self.has_steam else (self.without_steam,)
        found = [trial.state for way in ways if (trial := self.nearest(way)) and trial.holds]
        if not found:
            raise ArithmeticError("neither way solves the step")
        return min(found, key=lambda state: abs(state.pressure - self.before.pressure))

    def every_solution(self, points: int) -> list[State]:
        """Those of both ways, between pressures in even ratios and the one at the start."""
        ratio = (HIGHEST_PA / LOWEST_PA) ** (1.0 / points)
        grid = sorted([*(LOWEST_PA * ratio**n for n in range(points)), self.before.pressure])
        found: list[State] = []
        ways = (self.with_steam, self.without_steam) if self.has_steam else (self.without_steam,)
        for way in ways:
            excess: list[float] = []
            for p in grid:
                try:
                    excess.append(way(p).excess_m3)
                except ArithmeticError:
                    excess.append(math.nan)
            for (p, one), (q, other) in itertools.pairwise(zip(grid, excess, strict=True)):
                if one * other <= 0.0:
                    trial = way(root(lambda x, way=way: way(x).excess_m3, p, q))
                    if trial.holds:
                        found.append(trial.state)
        return found


# ----- The run --------------------------------------------------------------------------------


def start(case: Case) -> State:
    liquid = region1(case.pressure_pa, case.water_k)
    steam = boiling(case.pressure_pa)[1].steam
    water_mass = (VOLUME_M3 - case.steam_m3) / liquid.volume
    if case.steam_m3 == 0.0:
        return State(case.pressure_pa, water_mass, liquid.enthalpy, 0.0, 0.0)
    steam_mass = case.steam_m3 / steam.volume
    return State(case.pressure_pa, water_mass, liquid.enthalpy, steam_mass, steam.enthalpy)


def run(case: Case) -> list[State]:
    """The start and the state after every step."""
    states = [start(case)]
    for flows in case.flows:
        states.append(Step(case, flows, states[-1]).solve())
    return states


def balance(case: Case, states: Sequence[State]) -> tuple[float, float, float, float]:
    """The change of the content over the run and what its flows leave unexplained: kg, kg, J, J."""
    incoming: list[float] = []
    heating: list[float] = []
    for flows, (before, after) in zip(case.flows, itertools.pairwise(states), strict=True):
        let_off = after.valve_steam + after.valve_water
        incoming.append(case.step_s * (flows.surge + flows.spray - let_off))
        heat = Step(case, flows, before).surge_heat(after.pressure)
        heat += flows.spray * flows.spray_enthalpy + flows.heater
        heat -= after.valve_steam * after.valve_steam_enthalpy
        heat -= after.valve_water * after.water_enthalpy
        heating.append(case.step_s * heat + VOLUME_M3 * (after.pressure - before.pressure))
    mass = states[-1].mass - states[0].mass
    energy = states[-1].enthalpy - states[0].enthalpy
    return mass, mass - math.fsum(incoming), energy, energy - math.fsum(heating)


# ----- The file -------------------------------------------------------------------------------


def _valve_text(valve: Valve) -> str:
    if valve.capacity_kg_s == 0.0:
        return "no valve"
    text = f"valve capacity {valve.capacity_kg_s} kg/s"
    if valve.shut_pa is None:
        return f"{text}, opened by hand"
    return f"{text}, ramp from 0 at {valve.shut_pa} Pa to 1 at {valve.open_pa} Pa"


def header() -> list[str]:
    lines = [
        "SPDX-License-Identifier: GPL-3.0-or-later",
        "Copyright (C) 2027 Aurora Jahan",
        "Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.",
        "Written by python3 -m tools.references.full_pressurizer; TM Eqs. (17.4a)-(17.4c) and"
        " (17.4e).",
        f"Volume {VOLUME_M3} m3, no heat loss. Step 0 is the start. The flows, the heaters and the"
        " opening of a row hold over the step that ends in it; the surge is positive into the"
        " vessel, its enthalpy 0 when it leaves. The opening is empty where the ramp sets it.",
        "Steam enthalpy 0: no steam.",
    ]
    for name, case in cases().items():
        lines.append(
            f"{name}: start {case.pressure_pa} Pa, water {case.water_k} K, saturated steam"
            f" {case.steam_m3} m3; {len(case.flows)} steps of {case.step_s} s;"
            f" {_valve_text(case.valve)}"
        )
    return [f"# {line}" for line in lines]


def rows(name: str, case: Case, states: Sequence[State]) -> list[str]:
    result: list[str] = []
    still = Flows(opening=None if case.valve.shut_pa is not None else 0.0)
    for step, (flows, state) in enumerate(zip([still, *case.flows], states, strict=True)):
        given = (
            case.step_s,
            flows.surge,
            flows.surge_enthalpy,
            flows.spray,
            flows.spray_enthalpy,
            flows.heater,
        )
        found = (
            state.pressure,
            state.water_mass,
            state.water_enthalpy,
            state.steam_mass,
            state.steam_enthalpy,
            state.valve_steam,
            state.valve_water,
        )
        opening = "" if flows.opening is None else repr(flows.opening)
        fields = [name, str(step), *map(repr, given), opening, *(f"{x:.17g}" for x in found)]
        result.append(",".join(fields))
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
