# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The six NEACRP rod ejections against their references (milestone 3 plan §3 3.8, §5).

`python3 -m tools.comparisons.neacrp --urus PROGRAM --output-dir DIRECTORY [options]` writes and
runs each case, then the state after its ejection for the worth. It prints one table and exits
with 1 when a run did not converge or a number is outside its tolerance.
"""

from __future__ import annotations

import argparse
import dataclasses
import subprocess
import sys
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Final, NamedTuple, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import neacrp
from tools.inputs import problem_input as pi


class Row(NamedTuple):
    """A judged number: its reference and tolerance; a tolerance of None is listed only."""

    quantity: str
    unit: str
    reference: float
    tolerance: float | None


_UNITS: Final[Mapping[str, str]] = {
    "critical boron": "ppm",
    "ejected worth": "pcm",
    "ejected worth, temperatures held": "pcm",
    "peak power": "%",
    "time of the peak": "s",
    "power at 5 s": "%",
    "Doppler temperature at 5 s": "degC",
    "largest centre temperature at 5 s": "degC",
}
# Steady: the refined PANTHER solution (Knight and Bryce 1997) as quoted by Cui et al. (2025),
# Table 3. Transient: NEA/NSC/DOC(93)25, Table 3.2; the tolerances from its Tables 5.5 to 5.10.
REFERENCES: Final[Mapping[str, tuple[tuple[float, float | None], ...]]] = {
    "A1": ((561.20, 5), (824.31, 6), (117.9, 33.4), (0.560, 0.09), (19.6, 1.2), (324.3, 3.5),
           (673.3, 25.6)),
    "A2": ((1156.63, 5), (91.58, 6), (108.0, 0.3), (0.10, None), (103.5, 0.1), (554.6, 12.0),
           (1691.8, 19.8)),
    "B1": ((1247.98, 5), (826.18, 6), (244.1, 20.0), (0.517, 0.02), (32.0, 1.5), (349.9, 5.6),
           (559.8, 16.9)),
    "B2": ((1183.83, 5), (99.45, 6), (106.3, 0.3), (0.12, None), (103.8, 0.3), (552.0, 12.0),
           (1588.1, 10.9)),
    "C1": ((1128.29, 5), (949.09, 6), (477.3, 79.9), (0.268, 0.02), (14.6, 0.9), (315.9, 3.0),
           (676.1, 34.6)),
    "C2": ((1156.63, 5), (79.23, 6), (107.1, 0.6), (0.10, None), (103.0, 0.2), (553.5, 12.1),
           (1733.5, 26.8)),
}  # fmt: skip


def rows(case: str) -> list[Row]:
    boron, worth, *transient = REFERENCES[case]
    pairs = (boron, worth, (worth[0], None), *transient)
    return [
        Row(quantity, unit, *pair)
        for (quantity, unit), pair in zip(_UNITS.items(), pairs, strict=True)
    ]


def peak(time: NDArray[np.float64], power: NDArray[np.float64]) -> tuple[float, float]:
    """The maximum and its time, by the parabola through the highest point and its neighbours."""
    top = int(power.argmax())
    # No parabola across the kink at the end of the ejection.
    if top in (0, len(power) - 1) or abs(time[top] - neacrp.EJECTION_S) < 1.0e-9:
        return float(power[top]), float(time[top])
    (left, middle, right) = (float(time[n] - time[top]) for n in (top - 1, top, top + 1))
    rise = float(power[top] - power[top - 1]) / (middle - left)
    fall = float(power[top + 1] - power[top]) / (right - middle)
    bend = (fall - rise) / (right - left)  # half the second derivative
    slope = rise - bend * left  # at the highest point
    shift = -slope / (2.0 * bend)
    return float(power[top]) + shift * (slope + shift * bend), float(time[top]) + shift


def _array(file: h5py.File, name: str) -> NDArray[np.float64]:
    return np.asarray(cast(Any, file[name])[()], dtype=np.float64)


def _run(urus: Path, problem: Path, threads: int) -> Path:
    output = problem.with_name(problem.stem + "_output.h5")
    command = [str(urus), str(problem), "-o", str(output), "--threads", str(threads)]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise RuntimeError(f"{problem}: exit status {done.returncode}\n{done.stdout}{done.stderr}")
    return output


def _worths_pcm(urus: Path, problem: Path, output: Path, threads: int) -> tuple[float, float]:
    """1/k before less 1/k after the ejection at the boron and power of the start: with the
    temperatures settled after it, and with those of the start held.

    The reference does not define its worth. The settled one is judged [INFERENCE: it alone fits the
    reference's own powers at full power; milestone 3 plan §3 3.8]; at zero power they are equal.
    """
    base = pi.read_problem_input(problem)
    signals = base.control_signals
    settings = base.settings
    if signals is None or settings is None or signals.schedules is None:
        raise ValueError("the case has no ejection")
    (bank, table), *_ = signals.schedules.rod_banks.items()
    before = cast(tuple[float, ...], signals.rod_bank_position)
    after = tuple(table.value[-1] if index == bank else step for index, step in enumerate(before))
    with h5py.File(str(output)) as file:
        boron = float(_array(file, "critical_boron/boron"))
        start = float(_array(file, "eigenvalue/k_eff"))
        # Outside the map the fields hold NaN, which the input may not.
        doppler, density, moderator = (
            np.nan_to_num(_array(file, f"fields/{name}"), nan=600.0)
            for name in ("doppler_temperature", "moderator_density", "moderator_temperature")
        )
    settled = dataclasses.replace(base.operating_state.operating_state, boron_ppm=boron)
    held = pi.OperatingState(
        thermal_power_w=settled.thermal_power_w,
        boron_ppm=boron,
        doppler_temperature_k=doppler,
        moderator_density_kg_m3=density,
        moderator_temperature_k=moderator,
    )
    worths: list[float] = []
    for name, state, coupling in (
        ("settled", settled, settings.coupling_options),
        ("held", held, pi.CouplingOptions(feedback=False)),
    ):
        ejected = dataclasses.replace(
            base,
            operating_state=pi.OperatingStateDocument(operating_state=state),
            control_signals=pi.ControlSignalsDocument(rod_bank_position=after),
            settings=pi.SettingsDocument(
                solver_options=settings.solver_options, coupling_options=coupling
            ),
        )
        path = problem.with_name(f"{name}.h5")
        pi.write_problem_input(ejected, path)
        with h5py.File(str(_run(urus, path, threads))) as file:
            worths.append(1.0e5 * (1.0 / start - 1.0 / float(_array(file, "eigenvalue/k_eff"))))
    return worths[0], worths[1]


def evaluate(urus: Path, case: str, directory: Path, numerics: neacrp.Numerics,
             threads: int) -> list[float]:  # fmt: skip
    """The computed value of each row of the case. Raises RuntimeError when a run fails."""
    problem = neacrp.write_case(case, directory, numerics)
    output = _run(urus, problem, threads)
    with h5py.File(str(output)) as file:
        boron = float(_array(file, "critical_boron/boron"))
        time = _array(file, "transient/history/time")
        power = 100.0 * _array(file, "transient/history/power") / neacrp.NOMINAL_POWER_W
        centre = _array(file, "transient/history/fuel_centre_temperature")
        doppler = _array(file, "transient/fields/doppler_temperature")[-1]
        fuel = np.nan_to_num(_array(file, "transient/fields/power")[-1]) > 0.0
    with h5py.File(str(problem)) as file:
        height = _array(file, "reactor/geometry/width_z")
    volume = np.broadcast_to(height[:, None, None], fuel.shape)[fuel]
    mean = float(np.average(doppler[fuel], weights=volume))
    worths = _worths_pcm(urus, problem, output, threads)
    zero = 273.15
    return [boron, *worths, *peak(time, power), float(power[-1]), mean - zero,
            float(centre[-1]) - zero]  # fmt: skip


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m tools.comparisons.neacrp")
    parser.add_argument("--urus", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--cases", nargs="+", choices=sorted(REFERENCES), default=list(REFERENCES))
    parser.add_argument(
        "--nodes-per-assembly", type=int, default=neacrp.Numerics.nodes_per_assembly
    )
    parser.add_argument(
        "--layer-limit", type=float, default=neacrp.Numerics.layer_limit_cm, metavar="CM"
    )
    parser.add_argument("--step", type=float, default=neacrp.Numerics.step_s, metavar="S")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args(argv)
    numerics = neacrp.Numerics(
        nodes_per_assembly=args.nodes_per_assembly,
        layer_limit_cm=args.layer_limit,
        step_s=args.step,
    )
    print(
        f"{numerics.nodes_per_assembly} x {numerics.nodes_per_assembly} nodes per assembly, layers "
        f"of at most {numerics.layer_limit_cm} cm, steps of {numerics.step_s} s\n"
    )
    print("| Case | Quantity | Unit | Computed | Reference | Difference | Tolerance | Verdict |")
    print("|---|---|---|---|---|---|---|---|")
    passed = True
    for case in args.cases:
        try:
            values = evaluate(args.urus, case, args.output_dir / case, numerics, args.threads)
        except RuntimeError as error:
            print(f"error: {error}", file=sys.stderr)
            passed = False
            continue
        for row, value in zip(rows(case), values, strict=True):
            difference = value - row.reference
            verdict = "listed"
            if row.tolerance is not None:
                verdict = "pass" if abs(difference) <= row.tolerance else "FAIL"
            passed = passed and verdict != "FAIL"
            limit = "" if row.tolerance is None else f"{row.tolerance:g}"
            print(
                f"| {case} | {row.quantity} | {row.unit} | {value:.3f} | {row.reference:g} "
                f"| {difference:+.3f} | {limit} | {verdict} |",
                flush=True,
            )
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
