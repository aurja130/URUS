# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The rodded assembly study: the engine against OpenMC on 3 x 3 assemblies (DM1 plan, DM1.6-x1).

Reads the study library that `dm1_sizing.rodded_study` (external/BEAVRS_minimal) writes, solves each
case with four choices of nodal data and compares the worth of the middle assembly's rod:

1. `lattice`: every assembly from the lattice library;
2. `sections`: the middle one with its cross sections from the 3 x 3 run;
3. `factors`: the middle one with its discontinuity factors from there as well;
4. `run`: every assembly from there. The factors are built to give the run back, so this step checks
   the data and the solver, within the tallies' noise.

CLI: `python3 -m tools.comparisons.rodded_study --study <file> --urus <program> --output-dir <dir>`.
Exit status 0 when every run converged and step 4 gives every worth within 2 %; 1 otherwise.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Final, cast

import h5py
import numpy as np

from tools.inputs import problem_input as pi

SET_NAME: Final = "rodded_study"
STEPS: Final = ("lattice", "sections", "factors", "run")
FUELS: Final = ("A16", "B24", "C31")
RODS: Final = ("AIC", "B4C")
PCM: Final = 1.0e5
WORTH_TOLERANCE: Final = 0.02  # of the worth, step 4 (the Captain, 2026-12-26)
SLICE_CM: Final = 10.0


@dataclass(frozen=True)
class Reference:
    """The OpenMC eigenvalue of a case."""

    k_eff: float
    std_dev: float


@dataclass(frozen=True)
class Solve:
    """An engine run: its eigenvalue and convergence state."""

    k_eff: float
    converged: bool
    eigenvalue_change: float
    residual: float


def source(step: str, i: int, j: int) -> str:
    """The data source of node (i, j) at a step."""
    middle = i == 1 and j == 1
    if step == "run":
        return "run"
    if step == "lattice" or not middle:
        return "lattice"
    return "sections" if step == "sections" else "run"


def problem(study: Path, pitch_cm: float, case: str, step: str) -> pi.ProblemInput:
    """The nine assemblies of a case, reflective on every side, without feedback."""
    keys = [f"{case}/{i}{j}/{source(step, i, j)}" for j in range(3) for i in range(3)]
    reflective = pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE)
    return pi.ProblemInput(
        reactor=pi.ReactorDocument(
            reactor=pi.ReactorDescription(
                width_x_cm=(pitch_cm,) * 3,
                width_y_cm=(pitch_cm,) * 3,
                width_z_cm=(SLICE_CM,),
                composition_map=np.arange(9, dtype=np.int64).reshape(1, 3, 3),
                x_minus=reflective,
                x_plus=reflective,
                y_minus=reflective,
                y_plus=reflective,
                z_minus=reflective,
                z_plus=reflective,
            ),
            library=pi.LibraryBinding(
                library_file=study.resolve(),
                compositions=tuple(
                    pi.InputComposition(library_set=SET_NAME, library_composition=key)
                    for key in keys
                ),
            ),
        ),
        operating_state=pi.OperatingStateDocument(
            operating_state=pi.OperatingState(
                thermal_power_w=1.0e6,
                boron_ppm=975.0,
                doppler_temperature_k=600.0,
                moderator_density_kg_m3=800.0,
                moderator_temperature_k=550.0,
            )
        ),
        settings=pi.SettingsDocument(
            solver_options=pi.SolverOptions(
                # Every node analytic: the runs' factors are built on that kernel's shape.
                kernel=pi.KernelChoice.HYBRID,
                kernel_switch_threshold=0.0,
                eigenvalue_tolerance=1.0e-9,
                fission_source_l2_tolerance=1.0e-8,
                fission_source_linf_tolerance=1.0e-8,
            ),
            coupling_options=pi.CouplingOptions(feedback=False),
        ),
    )


def solve(urus: Path, directory: Path, case_problem: pi.ProblemInput) -> Solve:
    """Write and run one problem."""
    directory.mkdir(parents=True, exist_ok=True)
    path, output = directory / "problem.h5", directory / "out.h5"
    output.unlink(missing_ok=True)
    pi.write_problem_input(case_problem, path)
    result = subprocess.run(
        [str(urus), str(path), "-o", str(output)], capture_output=True, text=True, check=False
    )
    if not output.is_file():
        raise RuntimeError(f"{directory.name}: exit status {result.returncode}: {result.stderr}")
    with h5py.File(str(output), "r") as file:

        def number(name: str) -> float:
            return float(cast(h5py.Dataset, file[name])[()])

        record = "run_record/convergence"
        return Solve(
            k_eff=number("eigenvalue/k_eff"),
            converged=bool(number(f"{record}/converged")) and result.returncode == 0,
            eigenvalue_change=number(f"{record}/eigenvalue_change"),
            residual=number(f"{record}/residual"),
        )


def worth_pcm(unrodded: float, rodded: float) -> float:
    """The worth of a rod from the eigenvalues without and with it."""
    return (1.0 / rodded - 1.0 / unrodded) * PCM


def read_references(study: Path) -> tuple[float, dict[str, Reference]]:
    """The assembly pitch and the OpenMC eigenvalue of every case of the study."""
    with h5py.File(str(study), "r") as file:
        group = cast(h5py.Group, file["study"])
        pitch = float(np.asarray(group.attrs["pitch_cm"]))
        return pitch, {
            name: Reference(
                float(np.asarray(group[name].attrs["k_eff"])),
                float(np.asarray(group[name].attrs["k_eff_std_dev"])),
            )
            for name in group
        }


def report(
    references: dict[str, Reference], solves: dict[tuple[str, str], Solve]
) -> tuple[list[str], bool]:
    """The tables of eigenvalues and worths, and whether step 4 gives every worth."""
    lines = ["k of the engine minus OpenMC, pcm", "", f"| Case | OpenMC | {' | '.join(STEPS)} |"]
    lines.append("|---|---|" + "---|" * len(STEPS))
    for case, reference in references.items():
        errors = [
            f"{(solves[case, s].k_eff - reference.k_eff) / reference.k_eff**2 * PCM:+.0f}"
            for s in STEPS
        ]
        lines.append(f"| {case} | {reference.k_eff:.5f} ± {reference.std_dev:.5f} | "
                     + " | ".join(errors) + " |")  # fmt: skip
    lines += ["", "Rod worth, pcm (difference from OpenMC)", ""]
    lines += [f"| Rod | OpenMC | {' | '.join(STEPS)} |", "|---|---|" + "---|" * len(STEPS)]
    good = True
    compared = 0
    for fuel in FUELS:
        for rod in RODS:
            rodded = f"{fuel}-{rod}"
            if fuel not in references or rodded not in references:
                continue
            compared += 1
            out, into = references[fuel], references[rodded]
            true = worth_pcm(out.k_eff, into.k_eff)
            sd = PCM * float(np.hypot(out.std_dev / out.k_eff**2, into.std_dev / into.k_eff**2))
            errors = [
                worth_pcm(solves[fuel, s].k_eff, solves[rodded, s].k_eff) / true - 1.0
                for s in STEPS
            ]
            good = good and abs(errors[-1]) <= WORTH_TOLERANCE
            cells = " | ".join(f"{100.0 * e:+.1f} %" for e in errors)
            lines.append(f"| {rodded} | {true:.0f} ± {sd:.0f} | {cells} |")
    converged = all(s.converged for s in solves.values())
    change = max(s.eigenvalue_change for s in solves.values())
    residual = max(s.residual for s in solves.values())
    lines += [
        "",
        f"{len(solves)} engine runs, {'all' if converged else 'NOT all'} converged; largest "
        f"eigenvalue change {change:.1e}, largest residual {residual:.1e}.",
    ]
    return lines, good and converged and compared > 0


def main(argv: list[str] | None = None) -> int:
    """Solve every case at every step and print the report."""
    parser = argparse.ArgumentParser(description="The rodded assembly study against OpenMC.")
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--urus", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    study = cast(Path, args.study)
    pitch, references = read_references(study)
    solves = {
        (case, step): solve(
            cast(Path, args.urus),
            cast(Path, args.output_dir) / f"{case}-{step}",
            problem(study, pitch, case, step),
        )
        for case in references
        for step in STEPS
    }
    lines, good = report(references, solves)
    text = "\n".join(lines)
    (cast(Path, args.output_dir) / "report.md").write_text(text + "\n", encoding="utf-8")
    print(text)
    print("PASS" if good else "FAIL")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
