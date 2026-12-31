# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The primary loop against startup tests of four-loop Westinghouse plants (milestone 4 plan §5.2).

BEAVRS on the generic four-loop plant with Zion's data, set beside measurements at Salem 2
(ML18086A357), McGuire 1 and 2 and Catawba 1 (ML010040120):

- pump coastdowns, hot and at next to no power: N of M running pumps lose their motors, the core
  flow over its start for 10 s, judged at every full second;
- natural circulation: all pumps tripped, the heat load constant, until the plant is steady; the
  temperature rise of the loops at 2.89 % of full power is judged, flows and other powers listed.

None of the plants is Zion but for three listed points of its own test of 1973. The curves were
read from the printed figures, within about 0.01 of the starting flow. The plants' pumps are taken
to have the moment of inertia of Zion's, which other plants of the maker print too [INFERENCE].

CLI: `python3 -m tools.comparisons.plant_tests --library <file> --urus <program>
--output-dir <dir> [--jobs N] [--threads N]`. Exit status 0 only when every run converged and
every judged row passes.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Final

import numpy as np

from tools.comparisons import plant_scenarios as ps
from tools.inputs import beavrs_core as core
from tools.inputs import problem_input as pi

FLOW_LIMIT: Final = 0.05  # of the starting flow
RISE_LIMIT: Final = 0.20
RATED_POWER_W: Final = 3411.0e6
TEST_TEMPERATURE_F: Final = 556.0
TEST_CP_J_KG_K: Final = 5250.0  # water at 556 to 590 F
NOMINAL_FLOW_KG_S: Final = 18070.0  # Salem's 95,600 gal/min per loop at 556 F
THREE_PUMPS: Final = 0.72  # first guess of the flow of three pumps over that of four


@dataclass(frozen=True)
class Coastdown:
    """`tripped` of `running` pumps lose their motors; the core flow at 0, 1, ... 10 s."""

    plant: str
    tripped: int
    running: int
    flow: tuple[float, ...]

    @property
    def run(self) -> str:
        return f"coastdown-{self.tripped}-of-{self.running}"


SALEM: Final = "Salem 2"
DUKE: Final = "McGuire, Catawba"
MCGUIRE: Final = "McGuire 1, 2"
_C: Final = Coastdown
COASTDOWNS: Final = (  # Salem: report Figs. 3.3.1 to 3.3.4; the others: Figs. 5.3.1-4, -7, -9, -11
    _C(SALEM, 4, 4, (1, 0.92, 0.858, 0.797, 0.743, 0.697, 0.656, 0.62, 0.587, 0.563, 0.545)),
    _C(DUKE, 4, 4, (1, 0.935, 0.868, 0.804, 0.745, 0.697, 0.652, 0.617, 0.582, 0.549, 0.524)),
    _C(SALEM, 2, 4, (1, 0.953, 0.913, 0.879, 0.845, 0.814, 0.787, 0.765, 0.748, 0.738, 0.737)),
    _C(DUKE, 1, 4, (1, 0.985, 0.968, 0.948, 0.935, 0.921, 0.908, 0.899, 0.888, 0.87, 0.862)),
    _C(SALEM, 3, 3, (1, 0.925, 0.858, 0.8, 0.745, 0.696, 0.656, 0.62, 0.592, 0.567, 0.547)),
    _C(MCGUIRE, 3, 3, (1, 0.94, 0.87, 0.808, 0.752, 0.705, 0.66, 0.625, 0.593, 0.562, 0.53)),
    _C(SALEM, 2, 3, (1, 0.94, 0.9, 0.858, 0.817, 0.779, 0.746, 0.716, 0.691, 0.673, 0.659)),
    _C(MCGUIRE, 1, 3, (1, 0.975, 0.948, 0.93, 0.911, 0.893, 0.878, 0.865, 0.85, 0.839, 0.837)),
)  # fmt: skip

JUDGED_POWER: Final = 2.89  # percent, by a flux map; the steam generators gave 2.56
JUDGED_RISE_F: Final = 40.0  # "approximately", Salem report §6.1
CIRCULATION_POWERS: Final = (1.0, JUDGED_POWER, 5.27)
# Percent of full power, percent of the nominal flow: Salem report Fig. 6.0.1.
CIRCULATION_FLOWS: Final = {
    "Salem 2": ((0.79, 3.10), (0.89, 3.45), (1.38, 3.53), (1.46, 3.60), (1.91, 4.20), (2.24, 4.70),
                (2.63, 5.11), (2.89, 5.22), (3.16, 5.14)),
    "Zion 1": ((2.51, 5.00), (4.51, 5.99), (5.27, 6.65)),
}  # fmt: skip
# Percent of full power ("very approximate"), rise in F: ML010040120 Fig. 5.3.2-1.
CIRCULATION_RISES: Final = {
    "McGuire 1": ((1.0, 13.7), (1.0, 20.0), (3.0, 26.0)),
    "Catawba 1": ((3.0, 29.3),),
}


@dataclass(frozen=True)
class Listed:
    """One line of the report; `limit` None is shown and not judged."""

    quantity: str
    plant: str
    computed: float
    measured: float
    limit: float | None  # absolute

    @property
    def verdict(self) -> str:
        if self.limit is None:
            return "listed"
        return "pass" if abs(self.computed - self.measured) <= self.limit else "FAIL"


def _plant(library: Path, power_w: float, flow: float, resting: int) -> pi.ProblemInput:
    """The plant hot at `power_w` with `flow` times the full core flow."""
    case = replace(
        core.POINTS[core.Point.HOT_ZERO_POWER],
        thermal_power_w=power_w,
        inlet_temperature_f=TEST_TEMPERATURE_F,
        nodes_per_assembly=2,
        plant="four_loops",
    )
    problem = core.problem(library, case)
    state = problem.operating_state.operating_state
    assert state.core_flow_kg_s is not None
    assert problem.control_signals is not None
    return replace(
        problem,
        operating_state=pi.OperatingStateDocument(
            replace(state, core_flow_kg_s=flow * state.core_flow_kg_s)
        ),
        control_signals=replace(
            problem.control_signals, pumps_at_rest=ps.PUMPS[len(ps.PUMPS) - resting :]
        ),
    )


def _trip(
    problem: pi.ProblemInput,
    pumps: int,
    options: pi.TransientOptions,
    heat_load: pi.KnobTable | None = None,
) -> pi.ProblemInput:
    assert problem.control_signals is not None
    assert problem.settings is not None
    schedules = pi.Schedules(
        pumps={name: pi.PumpSchedule(trip_time_s=0.0) for name in ps.PUMPS[:pumps]},
        heat_load_fraction=heat_load,
    )
    return replace(
        problem,
        control_signals=replace(problem.control_signals, schedules=schedules),
        settings=replace(problem.settings, transient=options),
    )


def coastdown_rows(test: Coastdown, history: ps.History) -> list[Listed]:
    """The full seconds from 1 s on; the first row is the second with the largest miss."""
    seconds = np.arange(1.0, 11.0)
    flow = np.interp(seconds, history.time, history.over_start("core_flow"))
    measured = np.asarray(test.flow[1:])
    worst = int(np.argmax(np.abs(flow - measured)))
    what = f"core flow, {test.tripped} of {test.running} pumps tripped"
    return [
        Listed(f"{what}, largest miss, at {seconds[worst]:.0f} s", test.plant, float(flow[worst]),
               float(measured[worst]), FLOW_LIMIT),
        Listed(f"{what}, at 10 s", test.plant, float(flow[-1]), float(measured[-1]), None),
    ]  # fmt: skip


def circulation_rows(points: Mapping[float, tuple[float, float]]) -> list[Listed]:
    """`points`: percent of power against flow (kg/s) and temperature rise (F). Between the powers
    run, both go as straight lines of their logarithms."""
    powers = sorted(points)
    flows = [100.0 * points[p][0] / NOMINAL_FLOW_KG_S for p in powers]
    rises = [points[p][1] for p in powers]

    def between(power: float, values: Sequence[float]) -> float:
        slope = np.diff(np.log(values)) / np.diff(np.log(powers))
        n = int(np.clip(np.searchsorted(powers, power) - 1, 0, len(powers) - 2))
        return float(values[n] * (power / powers[n]) ** slope[n])

    rows = [
        Listed(f"temperature rise at {JUDGED_POWER} % (F)", SALEM, between(JUDGED_POWER, rises),
               JUDGED_RISE_F, RISE_LIMIT * JUDGED_RISE_F)
    ]  # fmt: skip
    for plant, listed in CIRCULATION_RISES.items():
        rows += [
            Listed(f"temperature rise at {p:g} % (F)", plant, between(p, rises), rise, None)
            for p, rise in listed
        ]
    for plant, listed in CIRCULATION_FLOWS.items():
        rows += [
            Listed(f"flow at {p:g} % (% of nominal)", plant, between(p, flows), flow, None)
            for p, flow in listed
        ]
    return rows


def _rated_flow(engine: ps.Engine, library: Path, resting: int) -> float:
    """The core flow, over the full one, at which the running pumps have their rated speed."""
    guess = THREE_PUMPS if resting else 1.0
    for attempt in range(2):
        name = f"start-{4 - resting}-{attempt}"
        problem = _plant(library, ps.ZERO_POWER_W, guess, resting)
        failure = engine.solve(name, engine.write(name, problem))
        if failure:
            raise RuntimeError(f"{name}: {failure}")
        guess /= ps.scalar(engine.output(name), "primary_loop/relative_pump_speed")
    return guess


def compare(engine: ps.Engine, library: Path) -> tuple[list[Listed], dict[str, ps.RunState]]:
    """Run and judge every test."""
    flow = {0: _rated_flow(engine, library, 0), 1: _rated_flow(engine, library, 1)}
    problems: dict[str, Path] = {}
    short = pi.TransientOptions(step_end_time_s=(10.0,), step_size_s=(0.1,))
    for test in COASTDOWNS:
        if test.run not in problems:
            resting = len(ps.PUMPS) - test.running
            start = _plant(library, ps.ZERO_POWER_W, flow[resting], resting)
            marks = [
                ps.Mark("core_flow", t.plant, [*enumerate(t.flow)], relative=True)
                for t in COASTDOWNS
                if t.run == test.run
            ]
            problems[test.run] = engine.write(test.run, _trip(start, test.tripped, short), marks)
    long = pi.TransientOptions(step_end_time_s=(60.0, 600.0, 7200.0), step_size_s=(0.5, 5.0, 30.0))
    pumps = ps.PUMP_HEAT_W - ps.CHARGING_LOSS_W
    circulation = {percent: f"circulation-{percent:g}" for percent in CIRCULATION_POWERS}
    for percent, name in circulation.items():
        power = percent / 100.0 * RATED_POWER_W
        # Without pumps the steam generators take the core's power, less what the charging takes.
        load = (power - ps.CHARGING_LOSS_W) / (power + pumps)
        table = pi.KnobTable((0.0, 30.0), (1.0, load))
        start = _plant(library, power, flow[0], 0)
        problems[name] = engine.write(name, _trip(start, 4, long, table))
    failures = engine.solve_all(problems)
    states = {name: ps.read_state(failures[name], engine.output(name)) for name in problems}
    rows: list[Listed] = []
    for test in COASTDOWNS:
        if not states[test.run].failure:
            rows += coastdown_rows(test, ps.History(engine.output(test.run)))
    if not any(states[name].failure for name in circulation.values()):
        points: dict[float, tuple[float, float]] = {}
        for name in circulation.values():
            h = ps.History(engine.output(name))
            rise = (h["core_outlet_enthalpy"][-1] - h["core_inlet_enthalpy"][-1]) / TEST_CP_J_KG_K
            reached = 100.0 * float(h["coolant_heat"][-1]) / RATED_POWER_W
            points[reached] = (float(h["core_flow"][-1]), 1.8 * float(rise))
        rows += circulation_rows(points)
    return rows, states


def report(rows: Sequence[Listed], states: Mapping[str, ps.RunState]) -> str:
    lines = [
        "# The primary loop against startup tests",
        "",
        "| Quantity | Plant | Computed | Measured | Difference | Limit | Verdict |",
        "|---|---|---|---|---|---|---|",
    ]
    lines += [
        f"| {r.quantity} | {r.plant} | {r.computed:.3f} | {r.measured:.3f} "
        f"| {r.computed - r.measured:+.3f} | {'' if r.limit is None else f'{r.limit:g}'} "
        f"| {r.verdict} |"
        for r in rows
    ]
    return "\n".join((*lines, "", *ps.state_table(states))) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.comparisons.plant_tests",
        description="Compare the primary loop with startup tests of four-loop plants.",
    )
    parser.add_argument("--library", type=Path, required=True, help="BEAVRS nodal library")
    parser.add_argument("--urus", type=Path, required=True, help="the engine's program")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=3, help="runs at a time")
    parser.add_argument("--threads", type=int, default=6, help="threads of each run")
    args = parser.parse_args(argv)
    directory: Path = args.output_dir
    directory.mkdir(parents=True, exist_ok=True)
    engine = ps.Engine(args.urus.resolve(), directory, args.threads, args.jobs)
    rows, states = compare(engine, args.library)
    text = report(rows, states)
    (directory / "report.md").write_text(text, encoding="utf-8")
    print(text)
    failed = any(state.failure for state in states.values())
    return 1 if failed or any(row.verdict == "FAIL" for row in rows) else 0


if __name__ == "__main__":
    raise SystemExit(main())
