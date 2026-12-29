# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""BEAVRS cycle 1 against the plant and the full-core references (milestone 2 plan §5, 2.8).

Writes the inputs of `tools/inputs/beavrs_core.py`, runs `urus` on each and sets the results beside
the measurements of the BEAVRS specification (Tables 22 and 25) and, with `--reference`, the
full-core reference file (docs/contracts/full_core_reference.md). The sections:

- `boron`: critical boron at hot zero power in five rod configurations;
- `worths`: rod bank worths in the insertion sequence, each at the mean of the critical borons
  computed before and after the insertion, as the boron falls while the banks go in; the worths at
  a fixed 975 ppm are listed and not judged;
- `itc`: isothermal temperature coefficients, a central difference over +-2.5 F of inlet
  temperature at the critical boron computed for the same rod configuration;
- `power`: hot full power boron at 25 EFPD, the boron swing from hot zero power, and the parts of
  the power defect from stated-state runs that change one field at a time;
- `reference`: eigenvalue, assembly and node powers at the uniform state against the references.

A row is judged only when every run behind it is valid (exit status 0) and its reference passed
its own checks, but for problems accepted word for word with `--accept-reference-problems`.
`report.md` and `report.json` in the output directory hold the rows with the convergence state of
every run. The report is headed as a code-path exercise unless `--validation` states that the
library is the production library.

CLI: `python3 -m tools.comparisons.beavrs_plant --library <file> --urus <program>
--output-dir <dir> [--sections S ...] [--reference <file>] [--accept-reference-problems P ...]
[--burnup-bias RHO SIGMA] [--jobs N] [--threads N] [--nodes-per-assembly M] [--validation]`.
Exit status 0 only when every run is valid and every row passes or is only reported; 1 otherwise.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Final, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import beavrs_core as core
from tools.inputs.beavrs import PROBLEM_FILE

type Array = NDArray[np.float64]

SECTIONS: Final = ("boron", "worths", "itc", "power", "reference")
PCM: Final = 1.0e5
SEQUENCE: Final = ("D", "C", "B", "A", "SE", "SD", "SC")

# BEAVRS specification Table 22: measured critical boron, ppm. The first row is the state of
# Table 21, bank D at step 213; the others have the first n banks of SEQUENCE inserted.
MEASURED_BORON_PPM: Final = {0: 975.0, 1: 902.0, 2: 810.0, 4: 686.0, 7: 508.0}
MEASURED_WORTH_PCM: Final = {
    "D": 788.0, "C": 1203.0, "B": 1171.0, "A": 548.0, "SE": 461.0, "SD": 772.0, "SC": 1099.0,
}  # fmt: skip
MEASURED_ITC_PCM_PER_F: Final = {0: -1.75, 1: -2.75, 2: -8.01}
MEASURED_FULL_POWER_BORON_PPM: Final = 598.0  # Table 25, 25 EFPD
FIXED_WORTH_BORON_PPM: Final = 975.0  # of the listed worths; NUREG/IA-0529 Table 3-8
ITC_HALF_STEP_F: Final = 2.5

# Tolerances of milestone 2 plan §5, with their justification there.
BORON_TOLERANCE_PPM: Final = 50.0
UNCORRECTED_FULL_POWER_TOLERANCE_PPM: Final = 90.0  # indicative, without the burnup bias
WORTH_TOLERANCE: Final = (0.15, 100.0)  # relative, pcm: the larger
TOTAL_WORTH_TOLERANCE: Final = 0.10
ITC_TOLERANCE_PCM_PER_F: Final = 2.0
REFERENCE_K_TOLERANCE_PCM: Final = 150.0
ASSEMBLY_RMS_TOLERANCE: Final = 0.02
ASSEMBLY_MAX_TOLERANCE: Final = 0.05


@dataclass(frozen=True)
class RunState:
    """The convergence state of one run, from its run record."""

    name: str
    exit_status: int
    reason: str
    k_eff: float
    outer_iterations: int
    eigenvalue_change: float
    fission_source_linf_change: float
    residual: float
    coupled_passes: int | None
    clamped_nodes: int
    solve_wall_time_s: float


@dataclass(frozen=True)
class Row:
    """One compared quantity. `tolerance` None is reported and not judged."""

    section: str
    quantity: str
    unit: str
    computed: float
    reference: float | None
    tolerance: float | None
    runs: tuple[str, ...]
    note: str = ""
    unusable_reference: str = ""  # why the reference cannot judge the row

    @property
    def difference(self) -> float | None:
        return None if self.reference is None else self.computed - self.reference


class RunError(RuntimeError):
    """`urus` wrote no output for a run."""


def _values(file: h5py.File, name: str) -> Array:
    return np.asarray(cast(h5py.Dataset, file[name])[()], dtype=np.float64)


def _scalar(file: h5py.File, name: str) -> float:
    return float(_values(file, name))


def reactivity_pcm(k_eff: float) -> float:
    return (1.0 - 1.0 / k_eff) * PCM


class Campaign:
    """The runs of one comparison: written, solved and read by name."""

    def __init__(
        self,
        urus: Path,
        library: Path,
        output_dir: Path,
        jobs: int,
        threads: int,
        nodes_per_assembly: int = 1,
    ):
        self.urus = urus
        self.library = library
        self.output_dir = output_dir
        self.jobs = jobs
        self.threads = threads
        self.nodes_per_assembly = nodes_per_assembly  # of every run
        self.states: dict[str, RunState] = {}

    def output(self, name: str) -> Path:
        return self.output_dir / name / "output.h5"

    def run(self, cases: Mapping[str, core.CoreCase]) -> None:
        """Solve `cases`, several at a time; raises RunError when one writes no output."""
        # Written one by one: reading the core map swaps modules in `sys.modules`.
        for name, case in cases.items():
            divided = replace(case, nodes_per_assembly=self.nodes_per_assembly)
            core.write_case(self.output_dir / name, self.library, divided)
        with ThreadPoolExecutor(self.jobs) as pool:
            states = list(pool.map(self._solve, cases))
        self.states.update({state.name: state for state in states})

    def _solve(self, name: str) -> RunState:
        problem = self.output_dir / name / PROBLEM_FILE
        output = self.output(name)
        output.unlink(missing_ok=True)
        result = subprocess.run(
            [str(self.urus), str(problem), "-o", str(output), "--threads", str(self.threads)],
            capture_output=True,
            text=True,
            check=False,
        )
        if not output.is_file():
            raise RunError(f"{name}: exit status {result.returncode}: {result.stderr.strip()}")
        return read_state(name, output)

    def k_eff(self, name: str) -> float:
        return self.states[name].k_eff

    def boron(self, name: str) -> float:
        with h5py.File(str(self.output(name)), "r") as file:
            return _scalar(file, "critical_boron/boron")

    def boron_worth_pcm_per_ppm(self, name: str) -> float | None:
        """The reactivity a ppm removes, from the ends of the search history of `name`.

        None when the search did not move the boron.
        """
        with h5py.File(str(self.output(name)), "r") as file:
            boron = _values(file, "critical_boron/history/boron")
            k_eff = _values(file, "critical_boron/history/k_eff")
        far = int(np.argmax(np.abs(boron - boron[-1])))
        if boron[far] == boron[-1]:
            return None
        change = reactivity_pcm(float(k_eff[far])) - reactivity_pcm(float(k_eff[-1]))
        return -change / float(boron[far] - boron[-1])


def read_state(name: str, output: Path) -> RunState:
    """The convergence state in the run record of `output`."""
    with h5py.File(str(output), "r") as file:
        record = cast(h5py.Group, file["run_record"])
        convergence = "run_record/convergence"
        passes = "run_record/coupled_convergence/coupled_passes"
        return RunState(
            name=name,
            exit_status=int(cast(int, record.attrs["exit_status"])),
            reason=str(record.attrs["reason"]),
            k_eff=_scalar(file, "eigenvalue/k_eff"),
            outer_iterations=int(_scalar(file, f"{convergence}/outer_iterations")),
            eigenvalue_change=_scalar(file, f"{convergence}/eigenvalue_change"),
            fission_source_linf_change=_scalar(file, f"{convergence}/fission_source_linf_change"),
            residual=_scalar(file, f"{convergence}/residual"),
            coupled_passes=int(_scalar(file, passes)) if passes in file else None,
            clamped_nodes=int(_values(file, "run_record/table_clamps/counts").sum()),
            solve_wall_time_s=_scalar(file, "run_record/provenance/solve_wall_time"),
        )


def inserted(count: int) -> dict[str, float]:
    """The first `count` banks of the insertion sequence at step 0, the others withdrawn."""
    return dict.fromkeys(SEQUENCE[:count], 0.0)


def configuration(count: int) -> str:
    return "all rods out" if count == 0 else f"{', '.join(SEQUENCE[:count])} in"


HOT_ZERO_POWER: Final = core.POINTS[core.Point.HOT_ZERO_POWER]


def boron_cases() -> dict[str, core.CoreCase]:
    return {
        f"boron-{n}": HOT_ZERO_POWER
        if n == 0
        else replace(HOT_ZERO_POWER, bank_steps=inserted(n), boron_ppm=measured)
        for n, measured in MEASURED_BORON_PPM.items()
    }


def boron_rows(campaign: Campaign) -> list[Row]:
    return [
        Row(
            section="boron",
            quantity="critical boron, " + ("D at step 213" if n == 0 else configuration(n)),
            unit="ppm",
            computed=campaign.boron(f"boron-{n}"),
            reference=measured,
            tolerance=BORON_TOLERANCE_PPM,
            runs=(f"boron-{n}",),
        )
        for n, measured in MEASURED_BORON_PPM.items()
    ]


def worth_cases() -> dict[str, core.CoreCase]:
    """Every configuration of the insertion sequence at its critical boron and at the fixed one."""
    cases: dict[str, core.CoreCase] = {}
    for n in range(len(SEQUENCE) + 1):
        critical = replace(HOT_ZERO_POWER, bank_steps=inserted(n))
        cases[f"worth-boron-{n}"] = critical
        cases[f"worth-fixed-{n}"] = replace(
            critical, boron_ppm=FIXED_WORTH_BORON_PPM, critical_boron=False
        )
    return cases


def worth_step_boron(campaign: Campaign, n: int) -> float:
    """The mean of the critical borons before and after bank `n` of the sequence goes in."""
    return 0.5 * (campaign.boron(f"worth-boron-{n}") + campaign.boron(f"worth-boron-{n + 1}"))


def worth_step_cases(campaign: Campaign) -> dict[str, core.CoreCase]:
    return {
        f"worth-{bank}-{side}": replace(
            HOT_ZERO_POWER,
            bank_steps=inserted(count),
            boron_ppm=worth_step_boron(campaign, n),
            critical_boron=False,
        )
        for n, bank in enumerate(SEQUENCE)
        for side, count in (("out", n), ("in", n + 1))
    }


def worth_rows(campaign: Campaign) -> list[Row]:
    judged: list[Row] = []
    listed: list[Row] = []
    for n, bank in enumerate(SEQUENCE):
        measured = MEASURED_WORTH_PCM[bank]
        quantity = f"worth of bank {bank}" + (f" with {', '.join(SEQUENCE[:n])} in" if n else "")
        runs = (f"worth-{bank}-out", f"worth-{bank}-in")
        fixed = (f"worth-fixed-{n}", f"worth-fixed-{n + 1}")
        searches = (f"worth-boron-{n}", f"worth-boron-{n + 1}")
        judged.append(
            Row(
                section="worths",
                quantity=quantity,
                unit="pcm",
                computed=_worth(campaign, *runs),
                reference=measured,
                tolerance=max(WORTH_TOLERANCE[0] * measured, WORTH_TOLERANCE[1]),
                runs=(*searches, *runs),
                note=f"at {worth_step_boron(campaign, n):.1f} ppm",
            )
        )
        listed.append(
            Row(
                section="worths",
                quantity=quantity,
                unit="pcm",
                computed=_worth(campaign, *fixed),
                reference=measured,
                tolerance=None,
                runs=fixed,
                note=f"at a fixed {FIXED_WORTH_BORON_PPM:.0f} ppm, not judged",
            )
        )
    total = sum(MEASURED_WORTH_PCM.values())
    judged.append(
        Row(
            section="worths",
            quantity="worth of all seven banks",
            unit="pcm",
            computed=sum(row.computed for row in judged),
            reference=total,
            tolerance=TOTAL_WORTH_TOLERANCE * total,
            runs=tuple(dict.fromkeys(name for row in judged for name in row.runs)),
            note="sum of the seven",
        )
    )
    return judged + listed


def _worth(campaign: Campaign, out: str, into: str) -> float:
    return reactivity_pcm(campaign.k_eff(out)) - reactivity_pcm(campaign.k_eff(into))


# The search that gives each configuration its boron; `boron-0` has bank D at step 213, so all rods
# out has a run of its own.
ITC_BORON_RUN: Final = {0: "boron-aro", 1: "boron-1", 2: "boron-2"}


def itc_cases(campaign: Campaign) -> dict[str, core.CoreCase]:
    return {
        f"itc-{n}-{side}": replace(
            HOT_ZERO_POWER,
            bank_steps=inserted(n),
            boron_ppm=campaign.boron(ITC_BORON_RUN[n]),
            critical_boron=False,
            inlet_temperature_f=HOT_ZERO_POWER.inlet_temperature_f + sign * ITC_HALF_STEP_F,
        )
        for n in MEASURED_ITC_PCM_PER_F
        for side, sign in (("minus", -1.0), ("plus", 1.0))
    }


def itc_rows(campaign: Campaign) -> list[Row]:
    rows: list[Row] = []
    for n, measured in MEASURED_ITC_PCM_PER_F.items():
        runs = (f"itc-{n}-minus", f"itc-{n}-plus")
        low, high = (reactivity_pcm(campaign.k_eff(name)) for name in runs)
        rows.append(
            Row(
                section="itc",
                quantity=f"isothermal temperature coefficient, {configuration(n)}",
                unit="pcm/F",
                computed=(high - low) / (2.0 * ITC_HALF_STEP_F),
                reference=measured,
                tolerance=ITC_TOLERANCE_PCM_PER_F,
                runs=(ITC_BORON_RUN[n], *runs),
            )
        )
    return rows


def full_power_case(burnup_bias: tuple[float, float] | None) -> core.CoreCase:
    """Hot full power, searched to the eigenvalue the burnup bias asks of fresh fuel."""
    case = core.POINTS[core.Point.HOT_FULL_POWER]
    if burnup_bias is None:
        return case
    return replace(case, target_eigenvalue=1.0 / (1.0 + burnup_bias[0]))


DEFECT_PARTS: Final = ("moderator", "Doppler", "xenon", "samarium")


def _fields(output: Path) -> core.NodeFields:
    with h5py.File(str(output), "r") as file:
        poisons = "fields/xenon_density" in file
        # Excluded positions hold NaN in the output; the input reads no value there.
        return core.NodeFields(
            doppler_temperature_k=_values(file, "fields/doppler_temperature"),
            moderator_temperature_k=_values(file, "fields/moderator_temperature"),
            moderator_density_kg_m3=_values(file, "fields/moderator_density"),
            xenon_density_cm3=_values(file, "fields/xenon_density") if poisons else None,
            samarium_density_cm3=_values(file, "fields/samarium_density") if poisons else None,
        )


def defect_cases(campaign: Campaign) -> dict[str, core.CoreCase]:
    """Stated-state runs from the zero-power fields to the full-power ones, one part at a time.

    All at the critical boron and rod positions of full power.
    """
    zero = _fields(campaign.output("boron-0"))
    full = _fields(campaign.output("full-power"))
    if full.xenon_density_cm3 is None:
        raise ValueError("the full-power run has no xenon")
    moderator = replace(
        zero,
        moderator_temperature_k=full.moderator_temperature_k,
        moderator_density_kg_m3=full.moderator_density_kg_m3,
    )
    doppler = replace(moderator, doppler_temperature_k=full.doppler_temperature_k)
    no_samarium = np.where(np.isnan(full.xenon_density_cm3), np.nan, 0.0)
    xenon = replace(
        doppler, xenon_density_cm3=full.xenon_density_cm3, samarium_density_cm3=no_samarium
    )
    base = replace(
        core.POINTS[core.Point.HOT_FULL_POWER],
        boron_ppm=campaign.boron("full-power"),
        critical_boron=False,
        equilibrium_poisons=False,
        # A coupled run may clamp and says so; its fields restated are rejected unless allowed.
        allow_table_clamps=True,
    )
    states = (zero, moderator, doppler, xenon, full)
    return {f"defect-{n}": replace(base, fixed_state=state) for n, state in enumerate(states)}


def power_rows(campaign: Campaign, burnup_bias: tuple[float, float] | None) -> list[Row]:
    boron = campaign.boron("full-power")
    if burnup_bias is None:
        tolerance = UNCORRECTED_FULL_POWER_TOLERANCE_PPM
        note = "indicative: no burnup bias"
    else:
        worth = campaign.boron_worth_pcm_per_ppm("full-power")
        bias, sigma = (value * PCM for value in burnup_bias)
        tolerance = BORON_TOLERANCE_PPM
        note = f"burnup bias {bias:.1f} +- {sigma:.1f} pcm in k_target"
        if worth is None:
            note += ", its sigma left out of the tolerance: the search gave no boron worth"
        else:
            tolerance += 2.0 * sigma / worth
    swing = MEASURED_BORON_PPM[0] - MEASURED_FULL_POWER_BORON_PPM
    rows = [
        Row(
            section="power",
            quantity="critical boron, hot full power at 25 EFPD",
            unit="ppm",
            computed=boron,
            reference=MEASURED_FULL_POWER_BORON_PPM,
            tolerance=tolerance,
            runs=("full-power",),
            note=note,
        ),
        Row(
            section="power",
            quantity="boron swing, hot zero to hot full power",
            unit="ppm",
            computed=campaign.boron("boron-0") - boron,
            reference=swing,
            tolerance=tolerance,
            runs=("boron-0", "full-power"),
            note=note,
        ),
    ]
    rho = [reactivity_pcm(campaign.k_eff(f"defect-{n}")) for n in range(len(DEFECT_PARTS) + 1)]
    rows += [
        Row(
            section="power",
            quantity=f"power defect, {part} part",
            unit="pcm",
            computed=rho[n] - rho[n + 1],
            reference=None,
            tolerance=None,
            runs=(f"defect-{n}", f"defect-{n + 1}"),
            note="reported",
        )
        for n, part in enumerate(DEFECT_PARTS)
    ]
    return rows


# The reference cases without spacer grids and the bank steps that give them.
REFERENCE_CASES: Final = {"core-aro": core.WITHDRAWN, "core-d-in": 0.0}


def reference_cases() -> dict[str, core.CoreCase]:
    uniform = core.POINTS[core.Point.UNIFORM]
    return {
        name: replace(uniform, bank_steps={"D": step}) for name, step in REFERENCE_CASES.items()
    }


def _check_reference(file: h5py.File, name: str, problem: Path) -> None:
    """Raise ValueError unless the reference and the run share mesh and state."""
    with h5py.File(str(problem), "r") as run:
        heights = _values(run, "reactor/geometry/width_z")
        pitch = _values(run, "reactor/geometry/width_x")
    bottom = core.FUEL_BOTTOM_CM - heights[0]
    edges = bottom + np.concatenate(([0.0], np.cumsum(heights)))
    if not np.allclose(_values(file, "mesh/node_z_edges"), edges, rtol=0.0, atol=1e-6):
        raise ValueError("the reference's axial mesh is not the BEAVRS axial mesh of the input")
    across = np.concatenate(([0.0], np.cumsum(pitch))) - pitch.sum() / 2.0
    if not np.allclose(_values(file, "mesh/node_xy_edges"), across, rtol=0.0, atol=1e-6):
        raise ValueError("the reference's radial mesh is not that of the input")
    uniform = core.UniformState()
    expected = {
        "fuel_temperature": uniform.doppler_temperature_k,
        "moderator_temperature": uniform.moderator_temperature_k,
        "moderator_density": uniform.moderator_density_kg_m3 / 1000.0,  # g cm^-3
        "boron": core.POINTS[core.Point.UNIFORM].boron_ppm,
    }
    for quantity, value in expected.items():
        stated = _scalar(file, f"cases/{name}/state/{quantity}")
        if not math.isclose(stated, value, rel_tol=1e-9):
            raise ValueError(f"reference case {name}: {quantity} is {stated}, the run's {value}")


def relative_powers(output: Path) -> tuple[Array, Array]:
    """The node power density `[19, 17, 17]` and assembly power `[17, 17]` over the core average.

    NaN outside the fuel, as in the reference file.
    """
    with h5py.File(str(output), "r") as file:
        density = _values(file, "fields/power_density")[1:-1]
        power = _values(file, "fields/power")[1:-1]
    volume = np.where(power > 0.0, power / np.where(density > 0.0, density, 1.0), np.nan)
    average = np.nansum(power) / np.nansum(volume)
    fuel = np.isfinite(volume)
    assembly = np.where(fuel.any(axis=0), np.nansum(np.where(fuel, power, 0.0), axis=0), np.nan)
    return np.where(fuel, density / average, np.nan), assembly / np.nanmean(assembly)


def reference_rows(campaign: Campaign, reference: Path, accepted: Sequence[str] = ()) -> list[Row]:
    """The rows of each reference case; `accepted` lists reference problems that do not count."""
    rows: list[Row] = []
    with h5py.File(str(reference), "r") as file:
        marks = "smoke runs, not data" if int(cast(int, file.attrs["smoke"])) else ""
        for name in REFERENCE_CASES:
            _check_reference(file, name, campaign.output_dir / name / PROBLEM_FILE)
            group = f"cases/{name}"
            problems = str(cast(h5py.Group, file[group]).attrs["problems"]).split("; ")
            failed = "; ".join(p for p in problems if p and p not in accepted)
            waived = "; ".join(p for p in problems if p in accepted)
            note = f"accepted: {waived}" if waived else ""
            unusable = marks or (f"reference checks failed: {failed}" if failed else "")
            node, assembly = relative_powers(campaign.output(name))

            def difference(
                quantity: str, computed: Array, group: str = group
            ) -> tuple[Array, Array]:
                """Relative differences and relative standard deviations over the fuel."""
                expected = _values(file, f"{group}/{quantity}")
                sigma = _values(file, f"{group}/{quantity}_std_dev")
                fuel = np.isfinite(expected)
                if not np.array_equal(fuel, np.isfinite(computed)):
                    raise ValueError(f"{group}/{quantity}: fuel positions differ from the run's")
                return computed[fuel] / expected[fuel] - 1.0, sigma[fuel] / expected[fuel]

            k_reference = _scalar(file, f"{group}/k_eff")
            k_sigma = _scalar(file, f"{group}/k_eff_std_dev")
            delta, sigma = difference("assembly_power", assembly)
            # The 5.08 cm layer, the lowest, holds the noisiest references (DM2 plan §2.3).
            node_delta, node_sigma = difference("node_power", node)
            worst = int(np.argmax(np.abs(delta)))

            def rms(values: Array) -> float:
                return float(np.sqrt(np.mean(values**2)))

            def row(
                quantity: str,
                unit: str,
                computed: float,
                tolerance: float | None,
                name: str = name,
                unusable: str = unusable,
                note: str = note,
            ) -> Row:
                return Row("reference", f"{name}: {quantity}", unit, computed, 0.0, tolerance,
                           (name,), note, unusable_reference=unusable)  # fmt: skip

            rows += [
                row("eigenvalue difference", "pcm", (campaign.k_eff(name) - k_reference) * PCM,
                    REFERENCE_K_TOLERANCE_PCM + 2.0 * k_sigma * PCM),
                row("assembly power difference, rms", "%", 100.0 * rms(delta),
                    100.0 * (ASSEMBLY_RMS_TOLERANCE + 2.0 * rms(sigma))),
                row("assembly power difference, largest", "%", 100.0 * float(delta[worst]),
                    100.0 * (ASSEMBLY_MAX_TOLERANCE + 2.0 * float(sigma[worst]))),
                row(f"node power difference, rms (reference sigma {100.0 * rms(node_sigma):.2f} %)",
                    "%", 100.0 * rms(node_delta), None),
            ]  # fmt: skip
    return rows


def verdict(row: Row, states: Mapping[str, RunState]) -> str:
    invalid = [name for name in row.runs if states[name].exit_status != 0]
    if invalid:
        return "not judged: " + ", ".join(
            f"{name} exit status {states[name].exit_status}" for name in invalid
        )
    if row.unusable_reference:
        return f"not judged: {row.unusable_reference}"
    if row.tolerance is None or row.difference is None:
        return "reported"
    return "pass" if abs(row.difference) <= row.tolerance else "FAIL"


def succeeded(rows: Sequence[Row], states: Mapping[str, RunState]) -> bool:
    """Every run valid and every row passed or only reported: a row not judged is no pass."""
    return all(state.exit_status == 0 for state in states.values()) and all(
        verdict(row, states) in ("pass", "reported") for row in rows
    )


def _number(value: float | None, digits: int = 2) -> str:
    return "" if value is None else f"{value:.{digits}f}"


def report(
    rows: Sequence[Row],
    states: Mapping[str, RunState],
    library: Path,
    validation: bool,
    nodes_per_assembly: int = 1,
) -> str:
    """The Markdown report: the rows, then the convergence state of every run."""
    heading = "Validation" if validation else "Code-path exercise, not a validation result"
    lines = [
        "# BEAVRS cycle 1 comparison",
        "",
        f"**{heading}.** Library `{library}`. Nodes per assembly: {nodes_per_assembly} x "
        f"{nodes_per_assembly}. Tolerances: milestone 2 plan §5.",
        "",
        "| Quantity | Unit | Computed | Reference | Difference | Tolerance | Verdict | Note |",
        "|---|---|---|---|---|---|---|---|",
    ]
    lines += [
        f"| {row.quantity} | {row.unit} | {_number(row.computed)} | {_number(row.reference)} "
        f"| {_number(row.difference)} | {_number(row.tolerance)} | {verdict(row, states)} "
        f"| {row.note} |"
        for row in rows
    ]
    lines += [
        "",
        "| Run | Exit status | k_eff | Outer iterations | Coupled passes | dk | dL_inf | Residual "
        "| Clamps | Solve time (s) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    lines += [
        f"| {s.name} | {s.exit_status} ({s.reason}) | {s.k_eff:.7f} | {s.outer_iterations} "
        f"| {'' if s.coupled_passes is None else s.coupled_passes} | {s.eigenvalue_change:.2e} "
        f"| {s.fission_source_linf_change:.2e} | {s.residual:.2e} | {s.clamped_nodes} "
        f"| {s.solve_wall_time_s:.1f} |"
        for s in states.values()
    ]
    return "\n".join(lines) + "\n"


def compare(
    campaign: Campaign,
    sections: Sequence[str],
    reference: Path | None,
    burnup_bias: tuple[float, float] | None,
    accepted_problems: Sequence[str] = (),
) -> list[Row]:
    """Run the cases of `sections` and return their rows, in the order of SECTIONS."""
    chosen = set(sections)
    first: dict[str, core.CoreCase] = {}
    if chosen & {"boron", "itc", "power"}:
        first |= boron_cases()
    if "itc" in chosen:
        first[ITC_BORON_RUN[0]] = replace(HOT_ZERO_POWER, bank_steps={})
    if "worths" in chosen:
        first |= worth_cases()
    if "power" in chosen:
        first["full-power"] = full_power_case(burnup_bias)
    if "reference" in chosen:
        first |= reference_cases()
    campaign.run(first)
    second: dict[str, core.CoreCase] = {}
    if "worths" in chosen:
        second |= worth_step_cases(campaign)
    if "itc" in chosen:
        second |= itc_cases(campaign)
    if "power" in chosen:
        second |= defect_cases(campaign)
    campaign.run(second)

    rows: list[Row] = []
    if "boron" in chosen:
        rows += boron_rows(campaign)
    if "worths" in chosen:
        rows += worth_rows(campaign)
    if "itc" in chosen:
        rows += itc_rows(campaign)
    if "power" in chosen:
        rows += power_rows(campaign, burnup_bias)
    if "reference" in chosen and reference is not None:
        rows += reference_rows(campaign, reference, accepted_problems)
    return rows


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.comparisons.beavrs_plant",
        description="Compare BEAVRS cycle 1 with the plant and the full-core references.",
    )
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--urus", type=Path, required=True, help="the engine's program")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--sections",
        nargs="+",
        choices=SECTIONS,
        help="default: all, `reference` only with --reference",
    )
    parser.add_argument("--reference", type=Path, help="full-core reference file")
    parser.add_argument(
        "--accept-reference-problems",
        nargs="+",
        default=[],
        metavar="PROBLEM",
        help="failed checks of the reference, word for word, that do not keep it from judging",
    )
    parser.add_argument(
        "--burnup-bias",
        nargs=2,
        type=float,
        metavar=("RHO", "SIGMA"),
        help="burnup bias at 25 EFPD and its standard deviation, as reactivities (not pcm)",
    )
    parser.add_argument("--jobs", type=int, default=4, help="runs at a time")
    parser.add_argument("--threads", type=int, default=4, help="threads of each run")
    parser.add_argument(
        "--nodes-per-assembly",
        type=int,
        choices=range(1, 9),
        default=1,
        help="solve nodes per side of each assembly node, in every run",
    )
    parser.add_argument(
        "--validation", action="store_true", help="the library is the production library"
    )
    args = parser.parse_args(argv)
    reference: Path | None = args.reference
    sections: list[str] = args.sections or [
        s for s in SECTIONS if s != "reference" or reference is not None
    ]
    if ("reference" in sections) != (reference is not None):
        parser.error("the section 'reference' and --reference go together")
    bias = None if args.burnup_bias is None else (args.burnup_bias[0], args.burnup_bias[1])
    output_dir: Path = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    nodes_per_assembly: int = args.nodes_per_assembly
    campaign = Campaign(
        args.urus, args.library, output_dir, args.jobs, args.threads, nodes_per_assembly
    )
    try:
        rows = compare(campaign, sections, reference, bias, args.accept_reference_problems)
    except RunError as error:
        print(error)
        return 1
    states = campaign.states
    text = report(rows, states, args.library, args.validation, nodes_per_assembly)
    (output_dir / "report.md").write_text(text, encoding="utf-8")
    data = {
        "validation": args.validation,
        "library": str(args.library),
        "nodes_per_assembly": nodes_per_assembly,
        "rows": [asdict(row) | {"verdict": verdict(row, states)} for row in rows],
        "runs": [asdict(state) for state in states.values()],
    }
    (output_dir / "report.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(text)
    return 0 if succeeded(rows, states) else 1


if __name__ == "__main__":
    raise SystemExit(main())
