# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""BEAVRS cold on residual heat removal, every coolant pump at rest, against the hand estimates of
the milestone 5 plan (§3 5.4); and the share of the core's bypass, as a pipe, at full power.

The bypass valves of the trains are opened by what the exchanger valves of a first run close, so
that the trains carry their design flow. An estimate is no measurement.

CLI: `python3 -m tools.comparisons.cold_plant --library <file> --urus <program>
--output-dir <dir> [--threads N]`. Writes `<dir>/report.md` and prints it. Exit status 0 when every
run converged and every row passes but the one the plan lists as missed.
"""

from __future__ import annotations

import argparse
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Final, cast

import h5py

from tools.inputs import beavrs_core as core
from tools.inputs import problem_input as pi
from tools.inputs import residual_heat

COLD_K: Final = 333.15
COLD_PA: Final = 2.5e6
BORON_PPM: Final = 2000.0
FULL_POWER_W: Final = 3411.0e6
FIRST_FLOW_KG_S: Final = 320.0
PUMPS: Final = tuple(f"pump_{number}" for number in range(1, 5))
TRAINS: Final = ("rhr_1", "rhr_4")
TRAIN_FLOW_KG_S: Final = 471.0  # both, the estimate
WITHIN: Final = 0.3
# Power (W), a first guess of the opening, and the estimated flow through core and bypass (kg/s).
STATES: Final = {
    "0 MW": (1.0, 0.0126, 320.0),
    "8 MW": (8.0e6, 0.1265, 390.0),
    "20 MW": (2.0e7, 0.3, 490.0),
}


@dataclass(frozen=True)
class Row:
    run: str
    quantity: str
    computed: float
    low: float
    high: float
    known_miss: bool = False

    @property
    def passed(self) -> bool:
        return self.low <= self.computed <= self.high

    def line(self) -> str:
        verdict = "pass" if self.passed else "known miss" if self.known_miss else "MISS"
        return (
            f"| {self.run} | {self.quantity} | {self.computed:.4g} | {self.low:.4g} to "
            f"{self.high:.4g} | {verdict} |"
        )


def cold(library: Path, power_w: float, opening: float) -> pi.ProblemInput:
    case = core.CoreCase(
        thermal_power_w=power_w,
        boron_ppm=BORON_PPM,
        critical_boron=False,
        equilibrium_poisons=False,
        inlet_temperature_f=COLD_K * 1.8 - 459.67,
        nodes_per_assembly=2,
        plant="four_loops",
        plant_full_at_k=COLD_K,
        plant_low_flow=True,
        plant_trains=residual_heat.zion_trains(opening, holds_temperature=True),
        pumps_at_rest=PUMPS,
    )
    problem = core.problem(library, case)
    state = replace(
        problem.operating_state.operating_state,
        system_pressure_pa=COLD_PA,
        core_flow_kg_s=FIRST_FLOW_KG_S,
    )
    return replace(problem, operating_state=pi.OperatingStateDocument(state))


def full_power(library: Path) -> pi.ProblemInput:
    case = core.CoreCase(
        thermal_power_w=FULL_POWER_W,
        boron_ppm=975.0,
        critical_boron=True,
        nodes_per_assembly=2,
        plant="four_loops",
        plant_low_flow=True,
    )
    return core.problem(library, case)


def solve(urus: Path, problem: pi.ProblemInput, folder: Path, threads: int) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    pi.write_problem_input(problem, folder / "problem.h5")
    output = folder / "output.h5"
    output.unlink(missing_ok=True)
    command = [urus, folder / "problem.h5", "-o", output, "--threads", str(threads)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    (folder / "log.txt").write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode != 0:
        raise RuntimeError(f"{folder.name}: exit {result.returncode}: {result.stderr[-300:]}")
    return output


def into(output: Path, component: str) -> float:
    """The flow (kg/s) through all connections that lead to `component`."""
    with h5py.File(str(output)) as file:
        group = cast("Any", file["primary_loop/connections"])
        ends = [text.decode().partition(".")[0] for text in group["to"][()]]
        flows = group["flow"][()]
    return float(sum(w for end, w in zip(ends, flows, strict=True) if end == component))


def opening(output: Path) -> float:
    with h5py.File(str(output)) as file:
        value = cast("Any", file[f"primary_loop/components/{TRAINS[0]}_valve/opening"])
        return float(value[()])


def convergence(output: Path) -> str:
    with h5py.File(str(output)) as file:
        record = cast("Any", file["run_record"])
        eigenvalue, fields = record["convergence/converged"], record["coupled_convergence"]
        loop = record["loop_convergence"]
        residuals = ", ".join(
            f"{name} {loop[f'{name}_residual'][()]:.1e}" for name in ("mass", "energy", "momentum")
        )
        return (
            f"converged {eigenvalue[()]}, fields {fields['fields_converged'][()]}; loop residuals "
            f"{residuals} at tolerance {loop['tolerance'][()]:.0e}"
        )


def cold_rows(name: str, output: Path, vessel: float) -> list[Row]:
    bypass = into(output, "core_bypass")
    trains = sum(into(output, f"{train}_pump") for train in TRAINS)
    up = name != "20 MW"
    whole = bypass + into(output, "core")
    return [
        Row(name, "through the trains (kg/s)", trains,
            (1.0 - WITHIN) * TRAIN_FLOW_KG_S, (1.0 + WITHIN) * TRAIN_FLOW_KG_S),
        Row(name, "through core and bypass (kg/s)", whole,
            (1.0 - WITHIN) * vessel, (1.0 + WITHIN) * vessel),
        Row(name, "bypass, upwards (kg/s)", bypass,
            0.0 if up else -vessel, vessel if up else 0.0, known_miss=not up),
        Row(name, "opening of the exchanger valves", opening(output), 0.0, 1.0),
    ]  # fmt: skip


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").partition("\n\n")[0])
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--urus", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args(argv)
    library = cast("Path", args.library).resolve()
    urus = cast("Path", args.urus).resolve()
    directory = cast("Path", args.output_dir)
    threads = cast("int", args.threads)

    rows: list[Row] = []
    states: list[str] = []
    for name, (power_w, guess, vessel) in STATES.items():
        folder = directory / name.replace(" ", "_").lower()
        first = solve(urus, cold(library, power_w, guess), folder / "first", threads)
        problem = cold(library, power_w, opening(first))
        output = solve(urus, problem, folder / "design_flow", threads)
        rows += cold_rows(name, output, vessel)
        states.append(f"- {name}: {convergence(output)}")
    output = solve(urus, full_power(library), directory / "full_power", threads)
    share = into(output, "core_bypass") / (into(output, "core_bypass") + into(output, "core"))
    rows.append(Row("full power", "bypass, share of the flow", share, 0.0475, 0.0525))
    states.append(f"- full power: {convergence(output)}")
    report = "\n".join(
        [
            "| Run | Quantity | Computed | Expected | |",
            "|---|---|---|---|---|",
            *(row.line() for row in rows),
            "",
            *states,
            "",
        ]
    )
    (directory / "report.md").write_text(report, encoding="utf-8")
    print(report)
    return 0 if all(row.passed or row.known_miss for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
