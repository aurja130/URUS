# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The scenarios of milestone 4 against their hand estimates (milestone 4 plan §5.1).

BEAVRS on the generic four-loop plant, each knob in turn, then from zero to full power and a
shutdown by boron; and each knob on the second core with its made-up plant. An estimate is no
measurement: a row that passes says that the engine does what a hand calculation expects.

`basis` solves the states the estimates rest on, none of them with a plant: rod worth, coefficients
and critical boron of steady full-power cores with frozen xenon, and the critical boron along the
rise to full power, held by boron. It writes `<dir>/basis.json`. `run` reads that file, writes the
schedules it implies, runs the scenarios and judges them; `<dir>/report.md` holds the rows and the
convergence state of every run.

CLI: `python3 -m tools.comparisons.plant_scenarios {basis,run} --library <file> --urus <program>
--output-dir <dir> [--second-library <file>] [--scenarios NAME ...] [--jobs N] [--threads N]`.
Exit status of `run`: 0 only when every run converged and every row passes.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Final, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.comparisons import live_view
from tools.inputs import beavrs_core as core
from tools.inputs import plant as loop
from tools.inputs import problem_input as pi
from tools.inputs import second_core, zion_plant

type Array = NDArray[np.float64]
type Rows = list["Row"]

HOUR: Final = 3600.0
MARGIN: Final = 0.30  # plan §5.1: a number agrees within 30 %
FULL: Final = replace(core.POINTS[core.Point.HOT_FULL_POWER], nodes_per_assembly=2)
ZERO: Final = replace(
    core.POINTS[core.Point.HOT_ZERO_POWER], nodes_per_assembly=2, equilibrium_poisons=True
)
FULL_POWER_W: Final = FULL.thermal_power_w
ZERO_POWER_W: Final = ZERO.thermal_power_w
PUMPS: Final = tuple(f"pump_{n}" for n in range(1, zion_plant.LOOPS + 1))
STEADY: Final = ((0.0,), (1.0,))

# Numbers of the estimates; their derivation is in the plan, §5.1.
WATER_HEAT_J_K: Final = 1106.0e6  # of the loop's water
WATER_METAL_HEAT_J_K: Final = 2000.0e6  # with the metal and the pressurizer's hotter water
LOOP_WATER_KG: Final = 198.0e3  # that passes the core in seconds
ALL_WATER_KG: Final = (240.0e3, 231.0e3)  # with the upper head, at zero and full power
CHARGED_KG_S: Final = 4.73
PUMP_HEAT_W: Final = 16.4e6
CHARGING_LOSS_W: Final = 1.9e6
STORED_HEAT_J: Final = 36.0e9  # that fuel, water and metal give up from full to zero power
INLET_CP_J_KG_K: Final = 5450.0
# Of the second core. At its critical 1300 ppm warmer water adds reactivity, 11 pcm/K, and nothing
# holds its power but the operator; at 600 ppm it takes 10 pcm/K (plan §3 4.8).
SECOND_BORON_PPM: Final = 600.0
ROD_STEP: Final = 170.0  # of bank D, about 100 pcm below step 207
BORIC_ACID_PPM: Final = zion_plant.BORIC_ACID_TANK_PPM

# Of the steam demand (milestone 5 plan §3 5.2, Result).
MORE_STEAM: Final = 1.15  # of the full steam flow
STEAM_STEP_S: Final = 1.0
STEAM_HEAT_J_KG: Final = 1.84e6  # from feedwater of 493 K to steam of 5.4 to 6.3 MPa
TUBES_W_K: Final = 1.19e8  # of the four steam generators
# Per kelvin of all boiling water: 158 t of water, and steam that forms as its density rises.
BOILING_HEAT_J_K: Final = 1.2e9

# Drawing the bubble in the cold plant (milestone 5 plan §3 5.3, §5.1).
COLD_K: Final = 333.0
COLD_PA: Final = 2.5e6
COLD_POWER_W: Final = 1.0  # nothing but the pumps and the heaters warms the plant
MISMATCH_S: Final = (60.0, 120.0)  # the letdown takes 1 kg/s less than comes in
PRESSURE_PER_KG_PA: Final = 6.4e3  # of a full plant, for water too much
HEATERS_W: Final = 1.8e6
ALL_HEATERS_END_H: Final = 5.0
FEW_HEATERS: Final = 0.08  # from there on: each kilogram of steam drives 66 kg of water out
NO_LOAD_LEVEL_START_H: Final = 8.0
WARM_WATER_LOAD: Final = 1.0 + 5.1 * 0.7e6 / PUMP_HEAT_W  # what the pressurizer gives the loop
BUBBLE_END_H: Final = 9.0

# From zero to full power: pump 1 is started, then load and rods, then boron follows the xenon.
RISE_START_H: Final = 0.5
RISE_END_H: Final = 6.5
RODS_END_H: Final = 3.5
PROGRAMME_END_H: Final = 48.0
ZERO_POWER_ROD_STEP: Final = 100.0
FULL_POWER_ROD_STEP: Final = 207.0
THREE_PUMP_FLOW: Final = 0.72  # of the full flow, which gives the pumps their usual speed
ZERO_POWER_WATER_M3: Final = 12.7  # a quarter of the pressurizer, the no-load level of the manual

POWER_POINTS: Final = (0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02)
INLET_POINTS_K: Final = (-10.0, -5.0, 5.0)


@dataclass(frozen=True)
class Basis:
    """What `basis` finds, in pcm, K and ppm."""

    rod_worth_pcm: float  # of bank D from step 207 to ROD_STEP, negative
    power_defect_pcm: tuple[float, float]  # fixed inlet, at 0.9 and 1.1 of the power
    inlet_k: tuple[float, ...]  # the change of the inlet temperature
    inlet_pcm: tuple[float, ...]  # its reactivity at constant power
    boron_ppm: float  # critical at full power
    power: tuple[float, ...]  # rising
    power_boron_ppm: tuple[float, ...]  # critical at that power with full-power xenon
    programme_h: tuple[float, ...]
    programme_ppm: tuple[float, ...]  # critical boron along the rise to full power
    programme_xenon_cm3: float  # at its end

    def inlet_change_k(self, reactivity_pcm: float) -> float:
        """The change of the inlet that makes up for `reactivity_pcm` at constant power."""
        points = sorted([*zip(self.inlet_pcm, self.inlet_k, strict=True), (0.0, 0.0)])
        rho, change = zip(*points, strict=True)
        return float(np.interp(-reactivity_pcm, rho, change))


@dataclass(frozen=True)
class Row:
    """One judged quantity: it passes inside [low, high]."""

    scenario: str
    quantity: str
    computed: float
    estimate: str
    low: float
    high: float

    @property
    def passed(self) -> bool:
        return self.low <= self.computed <= self.high


def about(scenario: str, quantity: str, computed: float, estimate: float) -> Row:
    """A row that agrees with `estimate` within MARGIN."""
    ends = sorted((estimate * (1.0 - MARGIN), estimate * (1.0 + MARGIN)))
    return Row(scenario, quantity, computed, f"{estimate:.4g}", ends[0], ends[1])


class History:
    """The history of a transient, by name; times in s."""

    def __init__(self, path: Path):
        with h5py.File(str(path), "r") as file:
            members: dict[str, Array] = {}

            def keep(name: str, item: object) -> None:
                if isinstance(item, h5py.Dataset) and item.dtype.kind in "fi":
                    members[name] = np.asarray(item[()], dtype=np.float64)

            cast(h5py.Group, file["transient/history"]).visititems(keep)
        self.members = members
        self.time = members["time"]

    def __getitem__(self, name: str) -> Array:
        return self.members[name]

    def over_start(self, name: str) -> Array:
        return self[name] / self[name][0]

    def inlet_change_k(self) -> Array:
        enthalpy = self["core_inlet_enthalpy"]
        return (enthalpy - enthalpy[0]) / INLET_CP_J_KG_K

    def at(self, name: str, time_s: float) -> float:
        return float(np.interp(time_s, self.time, self[name]))


def crossing(time: Array, values: Array, level: float) -> float:
    """The first time `values`, falling from above, reaches `level`; infinite when never."""
    below = np.flatnonzero(values <= level)
    if below.size == 0:
        return float("inf")
    n = int(below[0])
    if n == 0:
        return float(time[0])
    share = (values[n - 1] - level) / (values[n - 1] - values[n])
    return float(time[n - 1] + share * (time[n] - time[n - 1]))


def decay_heat(after_s: float) -> float:
    """Decay heat over the power before a shutdown `after_s` ago, by hand (Untermyer and Weills)."""
    return float(0.1 * (after_s + 10.0) ** -0.2 - 0.087 * (after_s + 2.0e7) ** -0.2)


def charged_boron(basis: Basis) -> pi.KnobTable:
    """The boron of the charged water that makes one mixed volume follow the programme."""
    time = np.asarray(basis.programme_h) * HOUR
    boron = np.asarray(basis.programme_ppm)
    rise = np.interp(time, (RISE_START_H * HOUR, RISE_END_H * HOUR), (0.0, 1.0))
    water = ALL_WATER_KG[0] + (ALL_WATER_KG[1] - ALL_WATER_KG[0]) * rise
    wanted = boron + water / CHARGED_KG_S * np.gradient(boron, time)
    return pi.KnobTable(tuple(time.tolist()), tuple(np.maximum(wanted, 0.0).tolist()))


def rise_load(start_heat_load_w: float) -> pi.KnobTable:
    """The heat load along the rise, over that of the start: the core's power and the pumps'."""
    pumps = PUMP_HEAT_W - CHARGING_LOSS_W
    low = (ZERO_POWER_W + pumps) / start_heat_load_w
    return pi.KnobTable(
        (0.0, 600.0, 660.0, RISE_START_H * HOUR, RISE_END_H * HOUR),
        (1.0, 1.0, low, low, (FULL_POWER_W + pumps) / start_heat_load_w),
    )


def shutdown_load(basis: Basis) -> pi.KnobTable:
    """The heat load that keeps the inlet while borated water shuts the core down.

    The power is the one critical at the boron of the moment, at least the decay heat of a
    shutdown at half power; the load also takes what fuel, water and metal give up.
    """
    rate = CHARGED_KG_S * (BORIC_ACID_PPM - basis.boron_ppm) / LOOP_WATER_KG
    boron = np.asarray(basis.power_boron_ppm)
    reached = 10.0 + (boron[::-1] - basis.boron_ppm) / rate
    time = np.concatenate(([0.0, 10.0], reached[1:], np.arange(720.0, 1801.0, 60.0)))
    power = np.interp(time, reached, np.asarray(basis.power)[::-1])
    middle = float(np.interp(0.5, basis.power, basis.power_boron_ppm))
    shutdown = 10.0 + (middle - basis.boron_ppm) / rate
    floor = np.array([decay_heat(t - shutdown) if t > shutdown else 0.0 for t in time])
    power = np.maximum(power, floor)
    released = -STORED_HEAT_J * np.gradient(power, time)
    pumps = PUMP_HEAT_W - CHARGING_LOSS_W
    load = (power * FULL_POWER_W + released + pumps) / (FULL_POWER_W + pumps)
    load[:2] = 1.0
    return pi.KnobTable(tuple(time.tolist()), tuple(load.tolist()))


def _transient(
    problem: pi.ProblemInput, schedules: pi.Schedules, options: pi.TransientOptions
) -> pi.ProblemInput:
    signals = problem.control_signals or pi.ControlSignalsDocument()
    settings = problem.settings or pi.SettingsDocument()
    return replace(
        problem,
        control_signals=replace(signals, schedules=schedules),
        settings=replace(settings, transient=options),
    )


def _times(end_s: Sequence[float], step_s: Sequence[float]) -> pi.TransientOptions:
    return pi.TransientOptions(step_end_time_s=tuple(end_s), step_size_s=tuple(step_s))


def _on_plant(width: float = zion_plant.MIXING_WIDTH) -> core.CoreCase:
    return replace(FULL, plant="four_loops", mixing_width=width)


def _bank_d(*points: tuple[float, float]) -> dict[int, pi.KnobTable]:
    time, step = zip(*points, strict=True)
    return {core.BANKS.index("D"): pi.KnobTable(time, step)}


def _ramp(value: float, seconds: float) -> pi.KnobTable:
    return pi.KnobTable((0.0, 1.0, 1.0 + seconds), (1.0, 1.0, value))


ROD_MOVE: Final = ((0.0, 207.0), (1.0, 207.0), (1.0 + (207.0 - ROD_STEP) / 1.2, ROD_STEP))


def _load(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    return _transient(
        core.problem(library, _on_plant()),
        pi.Schedules(heat_load_fraction=_ramp(1.1, 10.0)),
        _times((60.0, 900.0), (0.25, 3.0)),
    )


def _steam(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    demand = pi.SteamDemand(pi.KnobTable((STEAM_STEP_S,), (MORE_STEAM,)), STEAM_STEP_S)
    return _transient(
        core.problem(library, replace(_on_plant(), plant_secondary=True)),
        pi.Schedules(steam_demand=demand),
        _times((60.0, 900.0), (0.25, 3.0)),
    )


def _bubble(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    problem = core.problem(
        library,
        replace(
            _on_plant(),
            thermal_power_w=COLD_POWER_W,
            critical_boron=False,
            boron_ppm=2000.0,
            equilibrium_poisons=False,
            inlet_temperature_f=COLD_K * 1.8 - 459.67,
            plant_full_at_k=COLD_K,
        ),
    )
    state = replace(problem.operating_state.operating_state, system_pressure_pa=COLD_PA)
    assert problem.plant is not None
    charging = problem.plant.plant.charging
    assert charging is not None
    assert charging.seal_flow_kg_s is not None
    charged = charging.flow_kg_s
    comes_in = charged + zion_plant.LOOPS * charging.seal_flow_kg_s
    few = ALL_HEATERS_END_H * HOUR
    return _transient(
        replace(problem, operating_state=pi.OperatingStateDocument(state)),
        pi.Schedules(
            # The engine takes the core as critical at the start, and has no neutron source that
            # would keep a shut core alive: the steam generators take what the pressurizer's hot
            # water brings into the loop, so that it stays as warm, and the core as it is. The
            # times of the load lie around the first steam of a run before.
            heat_load_fraction=pi.KnobTable(
                (0.0, few, 1.38 * few, 1.42 * few), (1.0, 1.025, 1.003, WARM_WATER_LOAD)
            ),
            pressurizer_heaters=pi.KnobTable(
                (0.0, MISMATCH_S[1], MISMATCH_S[1], few, few), (0.0, 0.0, 1.0, 1.0, FEW_HEATERS)
            ),
            charging_flow_kg_s=pi.KnobTable((0.0, few, few), (charged, charged, 0.0)),
            letdown_flow_kg_s=pi.KnobTable((MISMATCH_S[0],), (comes_in - 1.0,)),
            letdown_pressure_pa=pi.KnobTable((MISMATCH_S[1],), (COLD_PA,)),
            letdown_water_volume_m3=pi.KnobTable(
                (NO_LOAD_LEVEL_START_H * HOUR,), (ZERO_POWER_WATER_M3,)
            ),
        ),
        _times((MISMATCH_S[1], BUBBLE_END_H * HOUR), (5.0, 120.0)),
    )


def _all_pumps(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    problem = core.problem(library, _on_plant())
    signals = problem.control_signals
    assert signals is not None
    assert signals.rod_bank_position is not None
    scram = {
        bank: pi.KnobTable((0.0, 2.0, 4.0), (step, step, 0.0))
        for bank, step in enumerate(signals.rod_bank_position)
    }
    load = pi.KnobTable((0.0, 2.0, 6.0, 60.0, 300.0, 900.0), (1.0, 1.0, 0.1, 0.04, 0.03, 0.025))
    trips = {name: pi.PumpSchedule(trip_time_s=1.0) for name in PUMPS}
    return _transient(
        problem,
        pi.Schedules(rod_banks=scram, heat_load_fraction=load, pumps=trips),
        _times((60.0, 900.0), (0.25, 3.0)),
    )


def _one_pump(width: float) -> Callable[[Path, Basis], pi.ProblemInput]:
    def build(library: Path, basis: Basis) -> pi.ProblemInput:
        del basis
        return _transient(
            core.problem(library, _on_plant(width)),
            pi.Schedules(
                heat_load_fraction=_ramp(0.7, 30.0), pumps={PUMPS[0]: pi.PumpSchedule(None, 1.0)}
            ),
            _times((60.0, 900.0), (0.25, 3.0)),
        )

    return build


def _dilution(width: float) -> Callable[[Path, Basis], pi.ProblemInput]:
    def build(library: Path, basis: Basis) -> pi.ProblemInput:
        del basis
        return _transient(
            core.problem(library, _on_plant(width)),
            pi.Schedules(charged_boron_ppm=pi.KnobTable((0.0,), (0.0,))),
            _times((20.0, 60.0, 1800.0), (0.25, 0.5, 10.0)),
        )

    return build


def _rods(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    return _transient(
        core.problem(library, _on_plant()),
        pi.Schedules(rod_banks=_bank_d(*ROD_MOVE)),
        _times((60.0, 900.0), (0.25, 3.0)),
    )


def _rods_fixed_inlet(library: Path, basis: Basis) -> pi.ProblemInput:
    del basis
    return _transient(
        core.problem(library, FULL),
        pi.Schedules(rod_banks=_bank_d(*ROD_MOVE)),
        _times((60.0, 900.0), (0.25, 3.0)),
    )


def _boration(library: Path, basis: Basis) -> pi.ProblemInput:
    return _transient(
        core.problem(library, _on_plant()),
        pi.Schedules(
            charged_boron_ppm=pi.KnobTable((0.0,), (BORIC_ACID_PPM,)),
            heat_load_fraction=shutdown_load(basis),
        ),
        _times((1800.0,), (4.0,)),
    )


def rise_start(library: Path, width: float = zion_plant.MIXING_WIDTH) -> pi.ProblemInput:
    """The plant at hot zero power with pump 1 at rest and the pressurizer at its no-load level."""
    case = replace(
        ZERO,
        plant="four_loops",
        mixing_width=width,
        bank_steps={"D": ZERO_POWER_ROD_STEP},
    )
    problem = core.problem(library, case)
    assert problem.plant is not None
    assert problem.control_signals is not None
    state = problem.operating_state.operating_state
    assert state.core_flow_kg_s is not None
    plant = problem.plant.plant
    vessel = plant.components["pressurizer"]
    assert isinstance(vessel, loop.Pressurizer)
    components = {
        **plant.components,
        "pressurizer": replace(vessel, water_volume_m3=ZERO_POWER_WATER_M3),
    }
    return replace(
        problem,
        plant=pi.PlantDocument(replace(plant, components=components)),
        operating_state=pi.OperatingStateDocument(
            replace(state, core_flow_kg_s=THREE_PUMP_FLOW * state.core_flow_kg_s)
        ),
        control_signals=replace(problem.control_signals, pumps_at_rest=(PUMPS[0],)),
    )


def rise(library: Path, basis: Basis, start_heat_load_w: float) -> pi.ProblemInput:
    """From hot zero power to full power, every knob on a schedule written beforehand."""
    start = pi.PumpSchedule(pi.KnobTable((0.0, 600.0, 660.0), (0.0, 0.0, 1.0)))
    options = pi.TransientOptions(
        step_end_time_s=(600.0, 1200.0, 8.0 * HOUR, PROGRAMME_END_H * HOUR),
        step_size_s=(60.0, 5.0, 60.0, 600.0),
        theta=1.0,
        xenon_samarium=pi.PoisonMotion.TRANSIENT,
        power_control=pi.PowerControl.NONE,  # the plant holds the power, not the boron
    )
    return _transient(
        rise_start(library),
        pi.Schedules(
            rod_banks=_bank_d(*_programme_rods()),
            heat_load_fraction=rise_load(start_heat_load_w),
            pumps={PUMPS[0]: start},
            charged_boron_ppm=charged_boron(basis),
        ),
        options,
    )


def _programme_rods() -> tuple[tuple[float, float], ...]:
    return (
        (0.0, ZERO_POWER_ROD_STEP),
        (RISE_START_H * HOUR, ZERO_POWER_ROD_STEP),
        (RODS_END_H * HOUR, FULL_POWER_ROD_STEP),
    )


def _second(
    transient: second_core.TransientCase,
) -> Callable[[Path, Path], Path]:
    def write(directory: Path, library: Path) -> Path:
        return second_core.write_case(
            "second_core",
            directory,
            library,
            replace(second_core.NO_OVERRIDES, boron_ppm=SECOND_BORON_PPM),
            replace(transient, feedback=True),
            plant=True,
            plant_sectors=True,
            plant_metal=True,
            plant_pressurizer=True,
            plant_charging=True,
        )

    return write


BEAVRS_RUNS: Final[Mapping[str, Callable[[Path, Basis], pi.ProblemInput]]] = {
    "load": _load,
    "steam": _steam,
    "bubble": _bubble,
    "all-pumps": _all_pumps,
    "one-pump": _one_pump(zion_plant.MIXING_WIDTH),
    "one-pump-wide": _one_pump(0.5),
    "dilution": _dilution(zion_plant.MIXING_WIDTH),
    "dilution-wide": _dilution(0.5),
    "rods": _rods,
    "rods-fixed-inlet": _rods_fixed_inlet,
    "boration": _boration,
}
SECOND_RUNS: Final[Mapping[str, Callable[[Path, Path], Path]]] = {
    "second-load": _second(
        second_core.TransientCase(60.0, 0.25, heat_load_schedule=_ramp(0.98, 10.0))
    ),
    "second-pump": _second(
        second_core.TransientCase(
            60.0,
            0.25,
            heat_load_schedule=_ramp(0.9, 10.0),
            pumps={"pump_a": pi.PumpSchedule(_ramp(0.8, 10.0))},
        )
    ),
    "second-boron": _second(
        second_core.TransientCase(60.0, 0.25, charged_boron_schedule=pi.KnobTable((0.0,), (0.0,)))
    ),
    "second-rods": _second(
        second_core.TransientCase(
            60.0,
            0.25,
            bank_schedules={"AIC": pi.KnobTable((0.0, 1.0, 11.0), (200.0, 200.0, 188.0))},
        )
    ),
}
SECOND_END_S: Final = 60.0
SCENARIOS: Final = (*BEAVRS_RUNS, "rise", *SECOND_RUNS)


def _load_rows(name: str, h: History, basis: Basis) -> Rows:
    step = np.diff(h.time, prepend=0.0)
    missing = np.cumsum(
        step * (h["heat_load"] + h["charging/heat_loss"] - h["coolant_heat"] - h["pump_power"])
    )
    outlet = h["core_outlet_enthalpy"]
    mean = 0.5 * (h.inlet_change_k() + (outlet - outlet[0]) / 6000.0)
    minute = int(np.searchsorted(h.time, 60.0 - 1e-9))
    pressure_rate = np.diff(h["system_pressure"]) / np.diff(h.time)
    # The load rises for 10 s; water that left the tubes d seconds ago lacks the load of then.
    per_second = 0.1 * h["heat_load"][0] / 10.0 / h["core_flow"][0]
    drop = h["core_inlet_enthalpy"][0] - h.at("core_inlet_enthalpy", 11.0)
    inlet = basis.inlet_change_k(basis.power_defect_pcm[1])
    return [
        Row(
            name,
            "heat missing per kelvin of the mean coolant after 60 s (J/K)",
            float(-missing[minute] / mean[minute]),
            "between water alone and water, metal and surge",
            WATER_HEAT_J_K,
            WATER_METAL_HEAT_J_K,
        ),
        about(name, "delay from the tubes to the core (s)", 10.0 - drop / per_second, 6.8),
        Row(
            name,
            "steepest fall of the pressure (Pa/s)",
            float(pressure_rate.min()),
            "at most 0.17 MPa/s",
            -0.17e6,
            0.0,
        ),
        _same("power over the load at the end", name, h, 1.1),
        about(name, "change of the inlet at the end (K)", float(h.inlet_change_k()[-1]), inlet),
    ]


def _steam_rows(name: str, h: History, basis: Basis) -> Rows:
    demand, steam_k = h["steam/demand"], h["secondary_temperature"]
    # Just after the step the boiling water gives the missing heat, its shell conducting too slowly;
    # as it cools the tubes bring more.
    after = 7.0
    missing = float(demand[-1] - demand[0]) * STEAM_HEAT_J_KG / TUBES_W_K
    fall = missing * (1.0 - np.exp(-after * TUBES_W_K / BOILING_HEAT_J_K))
    load = float(h.over_start("heat_load")[-1])
    # No rod moves: colder water makes up for the power's own reactivity. Above the steam the inlet
    # stands at the core's temperature rise over e^N - 1, N the transfer units of the tubes.
    inlet = basis.inlet_change_k(basis.power_defect_pcm[1] * (load - 1.0) / 0.1)
    span = (h["core_outlet_enthalpy"] - h["core_inlet_enthalpy"]) / INLET_CP_J_KG_K
    units = TUBES_W_K / (h["core_flow"][0] * INLET_CP_J_KG_K)
    return [
        about(name, f"fall of the steam temperature {after:g} s after the step (K)",
              float(steam_k[0] - h.at("secondary_temperature", STEAM_STEP_S + after)), float(fall)),
        Row(name, "heat load at the end over the heat of the steam drawn",
            float(h["heat_load"][-1] / (demand[-1] * STEAM_HEAT_J_KG)), "1 within 2 %", 0.98, 1.02),
        _same("power over the load at the end", name, h, load),
        about(name, "change of the inlet at the end (K)", float(h.inlet_change_k()[-1]), inlet),
        about(name, "change of the steam temperature at the end (K)",
              float(steam_k[-1] - steam_k[0]),
              float(inlet - (span[-1] - span[0]) / (np.exp(units) - 1.0))),
    ]  # fmt: skip


def _bubble_rows(name: str, h: History, basis: Basis) -> Rows:
    del basis
    pressure, steam = h["system_pressure"], h["pressurizer/steam_mass"]
    start, end = (h.at("system_pressure", time) for time in MISMATCH_S)
    first = int(np.argmax(steam > 0.0))
    heat = np.cumsum(h["pressurizer/heater_power"] * np.diff(h.time, prepend=0.0))
    boiling = (h.time > ALL_HEATERS_END_H * HOUR + 600.0) & (steam > 0.0)
    boiling &= h.time < NO_LOAD_LEVEL_START_H * HOUR
    held = boiling & (h["charging/letdown_flow"] < zion_plant.largest_letdown_kg_s())
    holding = (h.time > MISMATCH_S[1]) & (h.time < NO_LOAD_LEVEL_START_H * HOUR)
    # Steam of 80 litres a kilogram in the place of water of 835 kg/m3.
    out = FEW_HEATERS * HEATERS_W / 1.84e6 * 0.0800 * 835.0
    taken = h["charging/letdown_flow"] - h["charging/flow"] - h["charging/seal_flow"]
    return [
        about(name, "rise of the pressure in a minute by 1 kg/s too much (Pa)", end - start,
              PRESSURE_PER_KG_PA * (MISMATCH_S[1] - MISMATCH_S[0])),
        Row(name, "first steam, in hours of all heaters",
            float(heat[first] / HEATERS_W / HOUR) if steam[first] > 0.0 else float("nan"),
            "5 to 6 h", 5.0, 6.0),
        about(name, "water driven out by the steam (kg/s)",
              float(np.mean(taken[held])) if held.any() else float("nan"), out),
        Row(name, "pressure held from the first long step to the level, largest miss (Pa)",
            float(np.max(np.abs(pressure[holding] - COLD_PA))),
            "0", 0.0, 1e-9 * COLD_PA),
        Row(name, "water held in the pressurizer at the end (m3)",
            float(h["pressurizer/water_volume"][-1]), f"{ZERO_POWER_WATER_M3:.4g}",
            (1.0 - 1e-9) * ZERO_POWER_WATER_M3, (1.0 + 1e-9) * ZERO_POWER_WATER_M3),
    ]  # fmt: skip


def _same(quantity: str, name: str, h: History, load: float) -> Row:
    """The thermal power at the end over the power that the load asks for, within 1 %."""
    ratio = float(h.over_start("thermal_power")[-1]) / load
    return Row(name, quantity, ratio, "1 within 1 %", 0.99, 1.01)


def _all_pumps_rows(name: str, h: History, basis: Basis) -> Rows:
    del basis
    heat = float(h["coolant_heat"][-1])
    share = heat / (0.03 * 3411.0e6)
    rise_j_kg = h["core_outlet_enthalpy"][-1] - h["core_inlet_enthalpy"][-1]
    flow = h.over_start("core_flow")
    return [
        about(name, "time from the trip to half the flow (s)", crossing(h.time, flow, 0.5) - 1.0,
              12.6),
        about(name, "natural circulation at the end (kg/s)", float(h["core_flow"][-1]),
              960.0 * share ** (1.0 / 3.0)),
        about(name, "temperature rise over the core at the end (K)",
              float(rise_j_kg) / INLET_CP_J_KG_K, 20.0 * share ** (2.0 / 3.0)),
    ]  # fmt: skip


def _one_pump_rows(name: str, h: History, basis: Basis) -> Rows:
    del basis
    running = np.mean([h.over_start(f"pumps/{pump}/flow")[-1] for pump in PUMPS[1:]])
    return [
        about(name, "core flow at the end over the start's", float(h.over_start("core_flow")[-1]),
              0.73),
        about(name, "flow of a running loop over the start's", float(running), 1.11),
        about(name, "flow of the stopped loop over the start's",
              float(h.over_start(f"pumps/{PUMPS[0]}/flow")[-1]), -0.41),
        _same("power over the load at the end", name, h, 0.7),
    ]  # fmt: skip


def _dilution_rows(name: str, h: History, basis: Basis) -> Rows:
    inlet = h["boron/core_inlet"]
    rows = [
        about(
            name,
            "fall of the boron over 30 min (ppm/min)",
            float(inlet[0] - inlet[-1]) / 30.0,
            CHARGED_KG_S * basis.boron_ppm / sum(ALL_WATER_KG) * 2.0 * 60.0,
        )
    ]
    if name == "dilution":  # wider mixing spreads the front over the loops
        plateau = 3.47 * basis.boron_ppm / (h["core_flow"][0] / zion_plant.LOOPS)
        front = crossing(h.time, h["boron/lowest_inlet"], inlet[0] - 0.5 * plateau)
        rows.append(about(name, "half of the front at the core (s)", front, 2.0))
    return rows


def _rods_rows(name: str, h: History, basis: Basis) -> Rows:
    inlet = basis.inlet_change_k(basis.rod_worth_pcm)
    power = h.over_start("power")
    return [
        Row(name, "lowest power over the start's", float(power.min()), "a dip", 0.0, 0.99),
        _same("power over the load at the end", name, h, 1.0),
        about(name, "change of the inlet at the end (K)", float(h.inlet_change_k()[-1]), inlet),
    ]


def _fixed_inlet_rows(name: str, h: History, basis: Basis) -> Rows:
    change = 0.1 * basis.rod_worth_pcm / basis.power_defect_pcm[0]
    computed = float(h.over_start("thermal_power")[-1]) - 1.0
    return [about(name, "change of the power at the end, inlet held", computed, change)]


def _boration_rows(name: str, h: History, basis: Basis) -> Rows:
    fission = h.over_start("power")
    boron = h["boron/core_inlet"]
    gain = 1.0 - np.exp(-CHARGED_KG_S * 1800.0 / (sum(ALL_WATER_KG) / 2.0))
    rate = CHARGED_KG_S * (BORIC_ACID_PPM - basis.boron_ppm) / LOOP_WATER_KG
    last = 10.0 + (basis.power_boron_ppm[0] - basis.boron_ppm) / rate
    return [
        about(name, "rise of the boron over 30 min (ppm)", float(boron[-1] - boron[0]),
              float((BORIC_ACID_PPM - basis.boron_ppm) * gain)),
        about(name, "fission power below 5 % (s)", crossing(h.time, fission, 0.05), float(last)),
        Row(name, "change of the inlet at the end (K)", float(h.inlet_change_k()[-1]),
            "0 within 6 K", -6.0, 6.0),
        about(name, "least water in the pressurizer (m3)",
              float(h["pressurizer/water_volume"].min()), 16.0),
    ]  # fmt: skip


def _rise_rows(name: str, h: History, basis: Basis) -> Rows:
    inlet = h.inlet_change_k()
    volume = h["pressurizer/water_volume"]
    boron = np.interp(h.time / HOUR, basis.programme_h, basis.programme_ppm)
    return [
        Row(name, "power at the end over full power", float(h["thermal_power"][-1] / FULL_POWER_W),
            "1 within 1 %", 0.99, 1.01),
        Row(name, "core flow at the end over full flow",
            float(h["core_flow"][-1] / h["core_flow"][0] * THREE_PUMP_FLOW),
            "1 within 5 %", 0.95, 1.05),
        Row(name, "lowest change of the inlet (K)", float(inlet.min()), "0 within 10 K", -10.0,
            10.0),
        Row(name, "highest change of the inlet (K)", float(inlet.max()), "0 within 10 K", -10.0,
            10.0),
        Row(name, "largest distance of the core's boron from the programme (ppm)",
            float(np.abs(h["boron/core"] - boron).max()), "within 10 ppm", 0.0, 10.0),
        about(name, "water that enters the pressurizer (m3)", float(volume[-1] - volume[0]), 14.7),
        Row(name, "xenon at the end over the programme's",
            float(h["xenon_density"][-1] / basis.programme_xenon_cm3), "1 within 3 %", 0.97, 1.03),
    ]  # fmt: skip


def _sign(name: str, quantity: str, value: float) -> Row:
    return Row(name, quantity, value, "above 0", 1e-12, float("inf"))


def _second_rows(name: str, h: History, basis: Basis) -> Rows:
    del basis
    if name == "second-load":
        return [
            _sign(name, "rise of the inlet (K)", float(h.inlet_change_k()[-1])),
            _sign(name, "fall of the power", float(1.0 - h.over_start("power")[-1])),
        ]
    if name == "second-pump":
        flow = h.over_start("pumps/pump_b/flow")[-1]
        return [
            _sign(name, "fall of the core flow", float(1.0 - h.over_start("core_flow")[-1])),
            _sign(name, "gain of the running loop", float(flow - 1.0)),
        ]
    if name == "second-boron":
        boron = h["boron/core_inlet"]
        return [
            _sign(name, "fall of the boron (ppm)", float(boron[0] - boron[-1])),
            _sign(name, "rise of the power", float(h.over_start("power")[-1] - 1.0)),
        ]
    return [
        _sign(name, "dip of the power", float(1.0 - h.over_start("power").min())),
        _sign(name, "fall of the inlet (K)", float(-h.inlet_change_k()[-1])),
    ]


JUDGES: Final[Mapping[str, Callable[[str, History, Basis], Rows]]] = {
    "load": _load_rows,
    "steam": _steam_rows,
    "bubble": _bubble_rows,
    "all-pumps": _all_pumps_rows,
    "one-pump": _one_pump_rows,
    "one-pump-wide": _one_pump_rows,
    "dilution": _dilution_rows,
    "dilution-wide": _dilution_rows,
    "rods": _rods_rows,
    "rods-fixed-inlet": _fixed_inlet_rows,
    "boration": _boration_rows,
    "rise": _rise_rows,
    **dict.fromkeys(SECOND_RUNS, _second_rows),
}


@dataclass(frozen=True)
class Mark:
    """Points the live view draws with a column of the progress file."""

    column: str
    name: str
    points: Sequence[tuple[float, float]]  # time in s, value
    relative: bool = False  # values over the column's first


@dataclass(frozen=True)
class Engine:
    """`urus` with its threads, and the folder of the runs."""

    urus: Path
    directory: Path
    threads: int
    jobs: int

    def output(self, name: str) -> Path:
        return self.directory / name / "output.h5"

    def solve(self, name: str, problem: Path) -> str:
        """Run `problem`; return an empty text, or why the run is not usable."""
        output = self.output(name)
        progress = output.with_name(live_view.PROGRESS_FILE)
        output.unlink(missing_ok=True)
        progress.unlink(missing_ok=True)
        result = subprocess.run(
            [
                str(self.urus),
                str(problem),
                "-o",
                str(output),
                "--threads",
                str(self.threads),
                "--progress",
                str(progress),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        (output.parent / "log.txt").write_text(result.stdout + result.stderr, encoding="utf-8")
        if result.returncode != 0:
            return f"exit status {result.returncode}: {result.stderr.strip()[-300:]}"
        return ""

    def write(self, name: str, problem: pi.ProblemInput, marks: Sequence[Mark] = ()) -> Path:
        """Write `problem`, and beside it what the live view draws with it."""
        path = self.directory / name / "problem.h5"
        path.parent.mkdir(parents=True, exist_ok=True)
        pi.write_problem_input(problem, path)
        if problem.settings is not None and problem.settings.transient is not None:
            self.announce(name, problem.settings.transient.step_end_time_s[-1], marks)
        return path

    def announce(self, name: str, end_s: float, marks: Sequence[Mark] = ()) -> None:
        folder = self.directory / name
        (folder / live_view.END_FILE).write_text(f"{end_s}\n", encoding="utf-8")
        text = json.dumps([vars(mark) for mark in marks])
        (folder / live_view.MARKS_FILE).write_text(text + "\n", encoding="utf-8")

    def solve_all(self, problems: Mapping[str, Path]) -> dict[str, str]:
        with ThreadPoolExecutor(self.jobs) as pool:
            return dict(
                zip(problems, pool.map(self.solve, problems, problems.values()), strict=True)
            )


def scalar(path: Path, name: str) -> float:
    return float(_array(path, name))


def _array(path: Path, name: str) -> Array:
    with h5py.File(str(path), "r") as file:
        return np.asarray(cast(h5py.Dataset, file[name])[()], dtype=np.float64)


def _solved(engine: Engine, problems: Mapping[str, pi.ProblemInput]) -> None:
    """Solve steady problems or the programme; raise RuntimeError when one fails."""
    paths = {name: engine.write(name, problem) for name, problem in problems.items()}
    failed = {name: why for name, why in engine.solve_all(paths).items() if why}
    if failed:
        raise RuntimeError("; ".join(f"{name}: {why}" for name, why in failed.items()))


def find_basis(engine: Engine, library: Path) -> Basis:
    """Solve the states the estimates rest on."""
    zero_power = replace(ZERO, bank_steps={"D": ZERO_POWER_ROD_STEP})
    programme = _transient(
        core.problem(library, zero_power),
        pi.Schedules(
            rod_banks=_bank_d(*_programme_rods()),
            power_fraction=pi.KnobTable(
                (0.0, RISE_START_H * HOUR, RISE_END_H * HOUR),
                (1.0, 1.0, FULL_POWER_W / ZERO_POWER_W),
            ),
        ),
        pi.TransientOptions(
            step_end_time_s=(8.0 * HOUR, PROGRAMME_END_H * HOUR),
            step_size_s=(600.0, HOUR),
            theta=1.0,
            xenon_samarium=pi.PoisonMotion.TRANSIENT,
        ),
    )
    _solved(engine, {"basis-full": core.problem(library, FULL), "basis-programme": programme})
    full = engine.output("basis-full")
    boron = scalar(full, "critical_boron/boron")
    xenon = _array(full, "fields/xenon_density")
    samarium = _array(full, "fields/samarium_density")

    def frozen(case: core.CoreCase) -> pi.ProblemInput:
        problem = core.problem(library, replace(case, equilibrium_poisons=False))
        state = replace(
            problem.operating_state.operating_state,
            xenon_density_cm3=xenon,
            samarium_density_cm3=samarium,
        )
        assert problem.settings is not None
        return replace(
            problem,
            operating_state=pi.OperatingStateDocument(state),
            settings=replace(problem.settings, xenon_samarium=pi.PoisonOption.INPUT),
        )

    fixed = replace(FULL, boron_ppm=boron, critical_boron=False)
    fahrenheit = 1.8
    cases = {
        "basis-same": fixed,
        "basis-rods": replace(fixed, bank_steps={"D": ROD_STEP}),
        "basis-power-low": replace(fixed, thermal_power_w=0.9 * FULL_POWER_W),
        "basis-power-high": replace(fixed, thermal_power_w=1.1 * FULL_POWER_W),
    }
    for change in INLET_POINTS_K:
        cases[f"basis-inlet{change:+.0f}"] = replace(
            fixed, inlet_temperature_f=fixed.inlet_temperature_f + fahrenheit * change
        )
    for power in POWER_POINTS:
        cases[f"basis-boron-{power}"] = replace(
            fixed, critical_boron=True, thermal_power_w=power * FULL_POWER_W
        )
    _solved(engine, {name: frozen(case) for name, case in cases.items()})

    def rho(name: str) -> float:
        k = [scalar(engine.output(run), "eigenvalue/k_eff") for run in ("basis-same", name)]
        return 1e5 * (1.0 / k[0] - 1.0 / k[1])

    path = engine.output("basis-programme")
    history = History(path)
    knots = np.concatenate((np.arange(0.0, 8.0, 0.5), np.arange(8.0, PROGRAMME_END_H + 0.5, 2.0)))
    start = scalar(path, "critical_boron/boron")
    wanted = start + np.interp(knots * HOUR, history.time, history["boron_change"])
    powers = tuple(sorted(POWER_POINTS))
    return Basis(
        rod_worth_pcm=rho("basis-rods"),
        power_defect_pcm=(rho("basis-power-low"), rho("basis-power-high")),
        inlet_k=INLET_POINTS_K,
        inlet_pcm=tuple(rho(f"basis-inlet{change:+.0f}") for change in INLET_POINTS_K),
        boron_ppm=boron,
        power=(*powers, 1.0),
        power_boron_ppm=(
            *(scalar(engine.output(f"basis-boron-{p}"), "critical_boron/boron") for p in powers),
            boron,
        ),
        programme_h=tuple(knots.tolist()),
        programme_ppm=tuple(wanted.tolist()),
        programme_xenon_cm3=float(history["xenon_density"][-1]),
    )


def read_basis(path: Path) -> Basis:
    stored = cast(dict[str, float | list[float]], json.loads(path.read_text(encoding="utf-8")))
    values = {k: tuple(v) if isinstance(v, list) else v for k, v in stored.items()}
    return Basis(**cast(dict[str, Any], values))


@dataclass(frozen=True)
class RunState:
    """How a run ended, with its largest defects over all steps."""

    failure: str
    steps: int = 0
    passes: int = 0
    core_energy: float = float("nan")
    loop_energy: float = float("nan")
    loop_mass: float = float("nan")
    boron: float = float("nan")
    clamps: int = 0
    wall_time_s: float = float("nan")


def read_state(failure: str, output: Path) -> RunState:
    if not output.is_file():
        return RunState(failure or "no output")
    h = History(output)
    if not failure and scalar(output, "run_record/transient_convergence/converged") != 1.0:
        failure = "not converged"

    def largest(name: str) -> float:
        return float(np.abs(h[name]).max()) if name in h.members else float("nan")

    return RunState(
        failure,
        h.time.size - 1,
        int(largest("coupled_passes")),
        largest("energy_defect"),
        largest("loop_energy_defect"),
        largest("loop_mass_defect"),
        largest("boron/defect"),
        int(largest("clamped_nodes")),
        scalar(output, "run_record/provenance/solve_wall_time"),
    )


def state_table(states: Mapping[str, RunState]) -> list[str]:
    """The convergence state and the largest defects of every run."""
    head = [
        "| Run | State | Steps | Most passes | Core energy | Loop energy | Loop mass | Boron "
        "| Clamps | Wall time (s) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    return head + [
        f"| {name} | {s.failure or 'converged'} | {s.steps} | {s.passes} | {s.core_energy:.1e} "
        f"| {s.loop_energy:.1e} | {s.loop_mass:.1e} | {s.boron:.1e} | {s.clamps} "
        f"| {s.wall_time_s:.0f} |"
        for name, s in states.items()
    ]


def report(rows: Sequence[Row], states: Mapping[str, RunState]) -> str:
    """The Markdown report; a run that failed judges nothing."""
    lines = [
        "# Scenarios of the primary loop against hand estimates",
        "",
        "| Scenario | Quantity | Computed | Estimate | Accepted | Verdict |",
        "|---|---|---|---|---|---|",
    ]
    lines += [
        f"| {r.scenario} | {r.quantity} | {r.computed:.5g} | {r.estimate} "
        f"| {r.low:.4g} to {r.high:.4g} | {'pass' if r.passed else 'FAIL'} |"
        for r in rows
    ]
    return "\n".join((*lines, "", *state_table(states))) + "\n"


def run(
    engine: Engine, library: Path, second_library: Path, basis: Basis, names: Sequence[str]
) -> tuple[Rows, dict[str, RunState]]:
    """Write, run and judge the scenarios `names`."""
    problems: dict[str, Path] = {}
    if "rise" in names:
        _solved(engine, {"rise-start": rise_start(library)})
        heat_load = scalar(engine.output("rise-start"), "primary_loop/heat_load")
        hours = [HOUR * h for h in basis.programme_h]
        wanted = Mark("boron/core", "programme", list(zip(hours, basis.programme_ppm, strict=True)))
        problems["rise"] = engine.write("rise", rise(library, basis, heat_load), [wanted])
    for name in names:
        if name in BEAVRS_RUNS:
            problems[name] = engine.write(name, BEAVRS_RUNS[name](library, basis))
        elif name in SECOND_RUNS:
            problems[name] = SECOND_RUNS[name](engine.directory / name, second_library)
            engine.announce(name, SECOND_END_S)
    failures = engine.solve_all(problems)
    states = {name: read_state(failures[name], engine.output(name)) for name in names}
    rows: Rows = []
    for name in names:
        if not states[name].failure:
            rows += JUDGES[name](name, History(engine.output(name)), basis)
    return rows, states


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.comparisons.plant_scenarios",
        description="Run the scenarios of the primary loop and judge them by hand estimates.",
    )
    parser.add_argument("action", choices=("basis", "run"))
    parser.add_argument("--library", type=Path, required=True, help="BEAVRS nodal library")
    parser.add_argument(
        "--second-library",
        type=Path,
        default=Path("external/BEAVRS_minimal/second_core_library.hdf5"),
    )
    parser.add_argument("--urus", type=Path, required=True, help="the engine's program")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--scenarios", nargs="+", choices=SCENARIOS, default=list(SCENARIOS))
    parser.add_argument("--jobs", type=int, default=3, help="runs at a time")
    parser.add_argument("--threads", type=int, default=6, help="threads of each run")
    args = parser.parse_args(argv)
    directory: Path = args.output_dir
    directory.mkdir(parents=True, exist_ok=True)
    engine = Engine(args.urus.resolve(), directory, args.threads, args.jobs)
    file = directory / "basis.json"
    if args.action == "basis":
        basis = find_basis(engine, args.library)
        file.write_text(json.dumps(vars(basis), indent=2) + "\n", encoding="utf-8")
        print(file.read_text(encoding="utf-8"))
        return 0
    basis = read_basis(file)
    rows, states = run(engine, args.library, args.second_library, basis, args.scenarios)
    text = report(rows, states)
    (directory / "report.md").write_text(text, encoding="utf-8")
    print(text)
    failed = any(state.failure for state in states.values()) or not all(r.passed for r in rows)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
