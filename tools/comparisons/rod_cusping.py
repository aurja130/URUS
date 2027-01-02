# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""k over the position of a rod tip inside a node, against the same core with the node split at the
tip (TM §8.3; milestone 5 plan §3 5.6).

Without thermal hydraulics, at one state of all nodes. `second` is the verification core of the
second core with its centre rod, `beavrs` is BEAVRS with one bank in. Each position is solved on the
split mesh without correction, and on the given one without and with the correction.

CLI: `python3 -m tools.comparisons.rod_cusping {second,beavrs} --library <file> --urus <program>
--output-dir <dir> --tips CM [CM ...] [--bank D] [--threads N]`. Prints a table.
"""

from __future__ import annotations

import argparse
import subprocess
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any, Final, cast

import h5py
import numpy as np

from tools.inputs import beavrs_core, second_core
from tools.inputs import problem_input as pi

STATE: Final = beavrs_core.UniformState(
    doppler_temperature_k=900.0, moderator_temperature_k=580.0, moderator_density_kg_m3=710.0
)


def second(library: Path, tip_cm: float) -> pi.ProblemInput:
    documents = second_core.CASES["verification_core_rod_bank"](library, second_core.NO_OVERRIDES)
    bank = documents.reactor.rod_banks[0]
    state = replace(
        documents.state,
        doppler_temperature_k=STATE.doppler_temperature_k,
        moderator_density_kg_m3=STATE.moderator_density_kg_m3,
        moderator_temperature_k=STATE.moderator_temperature_k,
        system_pressure_pa=None,
        inlet_temperature_k=None,
        core_flow_kg_s=None,
    )
    problem = pi.ProblemInput(
        reactor=documents.reactor,
        operating_state=pi.OperatingStateDocument(operating_state=state),
        settings=replace(documents.settings, coupling_options=pi.CouplingOptions(feedback=False)),
        control_signals=documents.control_signals,
    )
    return with_tip(problem, bank.name, tip_cm)


def beavrs(library: Path, bank: str, tip_cm: float) -> pi.ProblemInput:
    case = beavrs_core.CoreCase(
        thermal_power_w=3411.0e6, boron_ppm=700.0, fixed_state=STATE, nodes_per_assembly=2
    )
    return with_tip(beavrs_core.problem(library, case), bank, tip_cm)


def with_tip(problem: pi.ProblemInput, name: str, tip_cm: float) -> pi.ProblemInput:
    """Bank `name` with its tip at `tip_cm`, its weights left to the engine."""
    banks = tuple(replace(bank, flux_weighting_factor=None) for bank in problem.reactor.rod_banks)
    signals = problem.control_signals
    assert signals is not None
    assert signals.rod_bank_position is not None
    steps = tuple(
        (tip_cm - bank.tip_elevation_at_step_zero_cm) / bank.step_length_cm
        if bank.name == name
        else step
        for bank, step in zip(banks, signals.rod_bank_position, strict=True)
    )
    return replace(
        problem,
        reactor=replace(problem.reactor, rod_banks=banks),
        control_signals=replace(signals, rod_bank_position=steps),
    )


def split_at(problem: pi.ProblemInput, heights_cm: Sequence[float]) -> pi.ProblemInput:
    """Without thermal hydraulics: the layers that hold one of the heights, cut there."""
    reactor = problem.reactor.reactor
    edges = np.concatenate([[0.0], np.cumsum(np.array(reactor.width_z_cm))])
    layers = np.array(reactor.composition_map)
    for height in heights_cm:
        k = int(np.searchsorted(edges, height, side="right")) - 1
        if 0 <= k < len(edges) - 1 and min(abs(edges[k : k + 2] - height)) > 1e-6:
            edges = np.insert(edges, k + 1, height)
            layers = np.insert(layers, k, layers[k], axis=0)
    cut = replace(
        reactor,
        width_z_cm=tuple(float(width) for width in np.diff(edges)),
        composition_map=layers,
    )
    return replace(problem, reactor=replace(problem.reactor, reactor=cut, thermal_hydraulics=None))


def borders_cm(problem: pi.ProblemInput, name: str) -> list[float]:
    """Every height at which the absorber of the bank changes."""
    index = [bank.name for bank in problem.reactor.rod_banks].index(name)
    bank = problem.reactor.rod_banks[index]
    assert problem.control_signals is not None
    assert problem.control_signals.rod_bank_position is not None
    step = problem.control_signals.rod_bank_position[index]
    tip = bank.tip_elevation_at_step_zero_cm + step * bank.step_length_cm
    return [tip, *(tip + float(length) for length in np.cumsum(bank.zone_length_cm))]


def with_options(problem: pi.ProblemInput, correction: bool) -> pi.ProblemInput:
    assert problem.settings is not None
    options = problem.settings.solver_options or pi.SolverOptions()
    options = replace(
        options,
        kernel=pi.KernelChoice.HYBRID,
        cusping_correction=correction,
        eigenvalue_tolerance=1e-8,
        fission_source_l2_tolerance=1e-7,
        fission_source_linf_tolerance=1e-6,
    )
    return replace(problem, settings=replace(problem.settings, solver_options=options))


def solve(
    urus: Path, problem: pi.ProblemInput, path: Path, threads: int
) -> tuple[float, str, bool]:
    """k, what the solve took, and whether it converged."""
    pi.write_problem_input(problem, path)
    output = path.with_suffix(".out.h5")
    output.unlink(missing_ok=True)
    command = [urus, path, "-o", output, "--threads", str(threads)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if not output.exists():
        return float("nan"), result.stderr.strip()[-200:], False
    with h5py.File(str(output)) as file:
        k = float(cast("Any", file["eigenvalue/k_eff"])[()])
        record = cast("Any", file["run_record"])
        seconds = float(record["provenance/solve_wall_time"][()])
        outer = int(record["convergence/outer_iterations"][()])
    state = "" if result.returncode == 0 else f", exit {result.returncode}"
    return k, f"{outer} outer, {seconds:.1f} s{state}", result.returncode == 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=(__doc__ or "").partition("\n\n")[0])
    parser.add_argument("core", choices=("second", "beavrs"))
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--urus", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--tips", type=float, nargs="+", required=True, metavar="CM")
    parser.add_argument("--bank", default="D")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args(argv)
    library = cast("Path", args.library).resolve()
    urus = cast("Path", args.urus).resolve()
    directory = cast("Path", args.output_dir)
    directory.mkdir(parents=True, exist_ok=True)
    threads = cast("int", args.threads)
    print("| Tip (cm) | k, split node | Without (pcm) | With (pcm) | Runs |")
    print("|---|---|---|---|---|")
    converged = True
    for tip in cast("list[float]", args.tips):
        bank = "CTR" if args.core == "second" else cast("str", args.bank)
        problem = second(library, tip) if args.core == "second" else beavrs(library, bank, tip)
        plain = split_at(problem, [])
        runs = {
            "split": with_options(split_at(problem, borders_cm(problem, bank)), False),
            "without": with_options(plain, False),
            "with": with_options(plain, True),
        }
        found = {
            name: solve(urus, run, directory / f"{name}.h5", threads) for name, run in runs.items()
        }
        k = found["split"][0]
        cells = [f"{1e5 * (found[name][0] / k - 1.0):+.1f}" for name in list(runs)[1:]]
        states = "; ".join(state for _, state, _ in found.values())
        converged = converged and all(run[2] for run in found.values())
        print(f"| {tip:g} | {k:.6f} | {' | '.join(cells)} | {states} |", flush=True)
    return 0 if converged else 1


if __name__ == "__main__":
    raise SystemExit(main())
