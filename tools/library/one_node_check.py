# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""One-node check of a nodal library (DM1 plan §6 DM1.4, C1).

For every valid entry (one composition at one branch state) of a library, the engine solves a
problem of one node with reflective faces at the entry's state. With reflective faces there is
no leakage, and the engine's steady eigenvalue reduces to the infinite-medium balance of the
entry's two-group data (TM §3.1, §4; the CMFD rows of src/nts/cmfd/cmfd_system.cpp):

    k_inf = (νΣ_f1 + νΣ_f2 Σ_12 / Σ_a2) / (Σ_a1 + Σ_12)

The engine's cross-section model (src/nts/xs/cross_section_model.cpp) adds no poison, boron or
other correction to the library's entry, and a point of an axis is an exact corner of the
interpolation, so the two must agree.

CLI: `python3 -m tools.library.one_node_check <library.h5> --urus <urus> [--set NAME]
[--composition NAME]... [--work-dir DIR]`. Exit status 0 only when every checked entry passes.
"""

from __future__ import annotations

import argparse
import subprocess
from collections.abc import Collection, Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import problem_input as pi
from tools.inputs.cases import (
    VERIFICATION_EIGENVALUE_TOLERANCE,
    VERIFICATION_L2_TOLERANCE,
    VERIFICATION_LINF_TOLERANCE,
)

FORMAT_VERSIONS: Final = (1, 2)  # library contract §2: the versions the engine reads

# The state axes of library contract §3.1, in dimension order, with their units. The problem
# input's operating state uses the same units (problem input contract §7).
AXIS_UNITS: Final[dict[str, str]] = {
    "fuel_temperature": "K",
    "moderator_density": "kg m^-3",
    "moderator_temperature": "K",
    "boron": "ppm",
}
QUANTITY_UNITS: Final = "cm^-1"  # library contract §3.3, for every quantity below
REQUIRED_QUANTITIES: Final = ("nu_Sigma_f1", "nu_Sigma_f2", "Sigma_a1", "Sigma_a2", "Sigma_s12")

NODE_WIDTH_CM: Final = 20.0  # the size does not matter with reflective faces
THERMAL_POWER_W: Final = 1.0e8  # positive; feedback is off without thermal-hydraulics
# The same balance solved on one node at the verification eigenvalue tolerance (1e-12), so the
# engine's k agrees with the closed form to far better than this relative bound.
RELATIVE_TOLERANCE: Final = 1e-10
DEFAULT_WORK_DIR: Final = Path("one_node_check")


@dataclass(frozen=True)
class TwoGroupData:
    """The two-group data of an entry, in cm^-1 (library contract §3.3)."""

    nu_sigma_f1: float
    nu_sigma_f2: float
    sigma_a1: float
    sigma_a2: float
    sigma_s12: float

    def k_infinity(self) -> float:
        """The infinite-medium eigenvalue: all fission neutrons born fast, no up-scatter."""
        production = self.nu_sigma_f1 + self.nu_sigma_f2 * self.sigma_s12 / self.sigma_a2
        return production / (self.sigma_a1 + self.sigma_s12)


@dataclass(frozen=True)
class CompositionSet:
    """One composition set of a library: its axes, compositions, validity and quantities."""

    name: str
    axes: tuple[tuple[str, NDArray[np.float64]], ...]  # (axis, points), vocabulary order
    names: tuple[str, ...]
    valid: NDArray[np.uint8]  # [N, axes...]
    values: dict[str, NDArray[np.float64]]  # REQUIRED_QUANTITIES, each [N, axes...]

    @property
    def shape(self) -> tuple[int, ...]:
        """The state shape: the lengths of the axes."""
        return tuple(points.size for _, points in self.axes)


@dataclass(frozen=True)
class Entry:
    """One valid entry: a composition at one branch state."""

    library_set: str
    composition: str
    state: tuple[tuple[str, float], ...]  # (axis, point), vocabulary order
    data: TwoGroupData

    def label(self) -> str:
        axes = ", ".join(f"{axis}={point:g} {AXIS_UNITS[axis]}" for axis, point in self.state)
        return f"{self.library_set} '{self.composition}' [{axes}]"


@dataclass(frozen=True)
class EngineSolution:
    """The eigenvalue and convergence state of an output file (output contract §4, §6)."""

    k_eff: float
    converged: bool
    reason: str
    outer_iterations: int
    inner_iterations: int


@dataclass(frozen=True)
class CheckResult:
    """The one-node check of one entry. `solution` is None when urus wrote no output."""

    entry: Entry
    k_inf: float
    solution: EngineSolution | None
    failure: str | None
    diagnostics: tuple[str, ...]

    @property
    def relative_difference(self) -> float | None:
        if self.solution is None:
            return None
        return self.solution.k_eff / self.k_inf - 1.0

    @property
    def passed(self) -> bool:
        difference = self.relative_difference
        return (
            self.failure is None
            and difference is not None
            and abs(difference) <= RELATIVE_TOLERANCE
        )


def _text(value: object) -> str:
    """Decode a stored string; h5py returns bytes for variable-length strings."""
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _group(parent: h5py.Group, name: str, where: str) -> h5py.Group:
    if name not in parent:
        raise ValueError(f"{where}/{name}: missing")
    member = parent[name]
    if not isinstance(member, h5py.Group):
        raise ValueError(f"{where}/{name}: not a group")
    return member


def _dataset(parent: h5py.Group, name: str, where: str) -> h5py.Dataset:
    if name not in parent:
        raise ValueError(f"{where}/{name}: missing")
    member = parent[name]
    if not isinstance(member, h5py.Dataset):
        raise ValueError(f"{where}/{name}: not a dataset")
    return member


def _check_units(obj: h5py.Group | h5py.Dataset, expected: str, where: str) -> None:
    if "units" not in obj.attrs:
        raise ValueError(f"{where}: attribute units is missing")
    units: object = obj.attrs["units"]
    if _text(units) != expected:
        raise ValueError(f"{where}: units {_text(units)!r}, expected {expected!r}")


def _read_axes(
    path: Path, axes: h5py.Group, where: str
) -> tuple[tuple[str, NDArray[np.float64]], ...]:
    unknown = sorted(key for key in axes if key not in AXIS_UNITS)
    if unknown:
        raise ValueError(f"{where}/{unknown[0]}: not an axis of the library contract ({path})")
    result: list[tuple[str, NDArray[np.float64]]] = []
    for axis, units in AXIS_UNITS.items():
        if axis not in axes:
            continue
        dataset = _dataset(axes, axis, where)
        _check_units(dataset, units, f"{where}/{axis}")
        if dataset.dtype != np.float64 or dataset.ndim != 1 or dataset.shape[0] < 1:
            raise ValueError(f"{where}/{axis}: want a float64 axis of length of at least 1")
        result.append((axis, np.asarray(dataset[()], dtype=np.float64)))
    return tuple(result)


def _read_quantity(
    group: h5py.Group, quantity: str, shape: tuple[int, ...], where: str
) -> NDArray[np.float64]:
    quantity_group = _group(group, quantity, where)
    _check_units(quantity_group, QUANTITY_UNITS, f"{where}/{quantity}")
    value = _dataset(quantity_group, "value", f"{where}/{quantity}")
    if value.dtype != np.float64 or value.shape != shape:
        raise ValueError(f"{where}/{quantity}/value: want float64 of shape {shape}")
    return np.asarray(value[()], dtype=np.float64)


def _read_set(path: Path, sets: h5py.Group, name: str) -> CompositionSet:
    where = f"{path}: /composition_sets/{name}"
    group = _group(sets, name, f"{path}: /composition_sets")
    axes = _read_axes(path, _group(group, "axes", where), f"{where}/axes")
    names_dataset = _dataset(group, "names", where)
    names = tuple(_text(value) for value in cast(Iterable[object], names_dataset[()]))
    shape = tuple(points.size for _, points in axes)
    valid_dataset = _dataset(group, "valid", where)
    if valid_dataset.dtype != np.uint8 or valid_dataset.shape != (len(names), *shape):
        raise ValueError(f"{where}/valid: want uint8 of shape {(len(names), *shape)}")
    valid = np.asarray(valid_dataset[()], dtype=np.uint8)
    values = {
        quantity: _read_quantity(group, quantity, (len(names), *shape), where)
        for quantity in REQUIRED_QUANTITIES
    }
    return CompositionSet(name=name, axes=axes, names=names, valid=valid, values=values)


def read_library(path: Path) -> tuple[CompositionSet, ...]:
    """The composition sets of a nodal library, in name order (library contract §3, §8)."""
    with h5py.File(str(path), "r") as library:
        version: object = library.attrs.get("format_version")
        if version not in FORMAT_VERSIONS:
            raise ValueError(f"{path}: format_version {version!r} is not read; want 1 or 2")
        sets = _group(library, "composition_sets", str(path))
        return tuple(_read_set(path, sets, name) for name in sorted(sets.keys()))


def select_entries(
    sets: Sequence[CompositionSet], compositions: Collection[str]
) -> Iterator[Entry]:
    """Every valid entry of `sets` whose composition is in `compositions` (all when empty)."""
    for composition_set in sets:
        present = {axis for axis, _ in composition_set.axes}
        missing = [axis for axis in AXIS_UNITS if axis not in present]
        if missing:
            raise ValueError(
                f"set {composition_set.name}: no axis {missing[0]}; the one-node operating "
                "state needs every axis of the library contract"
            )
        for c, composition in enumerate(composition_set.names):
            if compositions and composition not in compositions:
                continue
            for index in np.ndindex(*composition_set.shape):
                if composition_set.valid[(c, *index)] != 1:
                    continue
                state = tuple(
                    (axis, float(points[i]))
                    for (axis, points), i in zip(composition_set.axes, index, strict=True)
                )
                values = {
                    quantity: float(composition_set.values[quantity][(c, *index)])
                    for quantity in REQUIRED_QUANTITIES
                }
                data = TwoGroupData(
                    nu_sigma_f1=values["nu_Sigma_f1"],
                    nu_sigma_f2=values["nu_Sigma_f2"],
                    sigma_a1=values["Sigma_a1"],
                    sigma_a2=values["Sigma_a2"],
                    sigma_s12=values["Sigma_s12"],
                )
                yield Entry(composition_set.name, composition, state, data)


def operating_state(entry: Entry) -> pi.OperatingState:
    """The entry's branch state as the operating state of a problem input (problem input §7)."""
    point = dict(entry.state)
    return pi.OperatingState(
        thermal_power_w=THERMAL_POWER_W,
        boron_ppm=point["boron"],
        doppler_temperature_k=point["fuel_temperature"],
        moderator_density_kg_m3=point["moderator_density"],
        moderator_temperature_k=point["moderator_temperature"],
    )


def one_node_problem(library: Path, entry: Entry) -> pi.ProblemInput:
    """A one-node problem with reflective faces, bound to the entry's composition and state."""
    reflective = pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE)
    reactor = pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(NODE_WIDTH_CM,),
            width_y_cm=(NODE_WIDTH_CM,),
            width_z_cm=(NODE_WIDTH_CM,),
            composition_map=np.zeros((1, 1, 1), dtype=np.int64),
            x_minus=reflective,
            x_plus=reflective,
            y_minus=reflective,
            y_plus=reflective,
            z_minus=reflective,
            z_plus=reflective,
        ),
        library=pi.LibraryBinding(
            library_file=library,
            compositions=(
                pi.InputComposition(
                    library_set=entry.library_set, library_composition=entry.composition
                ),
            ),
        ),
    )
    options = pi.SolverOptions(
        kernel=pi.KernelChoice.FINITE_DIFFERENCE,
        eigenvalue_tolerance=VERIFICATION_EIGENVALUE_TOLERANCE,
        fission_source_l2_tolerance=VERIFICATION_L2_TOLERANCE,
        fission_source_linf_tolerance=VERIFICATION_LINF_TOLERANCE,
    )
    return pi.ProblemInput(
        reactor=reactor,
        operating_state=pi.OperatingStateDocument(operating_state=operating_state(entry)),
        settings=pi.SettingsDocument(solver_options=options),
    )


def _scalar(output: h5py.File, name: str, path: Path) -> float:
    if name not in output:
        raise ValueError(f"{path}: /{name} is missing")
    member = output[name]
    if not isinstance(member, h5py.Dataset) or member.shape != ():
        raise ValueError(f"{path}: /{name} is not a scalar dataset")
    return float(np.asarray(member[()]))


def read_solution(path: Path) -> EngineSolution:
    """The eigenvalue and convergence state of an output file (output contract §4, §6)."""
    with h5py.File(str(path), "r") as output:
        run_record = _group(output, "run_record", str(path))
        reason: object = run_record.attrs.get("reason", "")
        return EngineSolution(
            k_eff=_scalar(output, "eigenvalue/k_eff", path),
            converged=_scalar(output, "run_record/convergence/converged", path) == 1.0,
            reason=_text(reason),
            outer_iterations=int(_scalar(output, "run_record/convergence/outer_iterations", path)),
            inner_iterations=int(_scalar(output, "run_record/convergence/inner_iterations", path)),
        )


def check_entry(
    library: Path, entry: Entry, urus: Path, work_dir: Path, number: int
) -> CheckResult:
    """Write the entry's one-node problem, run `urus` on it and compare with k_inf."""
    problem_path = work_dir / f"entry_{number:05d}_problem.h5"
    output_path = work_dir / f"entry_{number:05d}_output.h5"
    pi.write_problem_input(one_node_problem(library, entry), problem_path)
    k_inf = entry.data.k_infinity()
    completed = subprocess.run(
        [str(urus), str(problem_path), "-o", str(output_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    diagnostics = tuple(line for line in completed.stderr.splitlines() if line)
    if completed.returncode != 0:
        failure = f"urus exit status {completed.returncode}"
        return CheckResult(entry, k_inf, None, failure, diagnostics)
    solution = read_solution(output_path)
    failure = None if solution.converged else f"not converged: {solution.reason}"
    return CheckResult(entry, k_inf, solution, failure, diagnostics)


def format_result(result: CheckResult) -> str:
    difference = result.relative_difference
    if result.solution is None or difference is None:
        return f"{result.entry.label()}: FAIL {result.failure}"
    verdict = "PASS" if result.passed else "FAIL"
    failure = "" if result.failure is None else f" {result.failure};"
    return (
        f"{result.entry.label()}: k_engine={result.solution.k_eff:.12f} "
        f"k_inf={result.k_inf:.12f} relative_difference={difference:+.3e} "
        f"outer_iterations={result.solution.outer_iterations} "
        f"inner_iterations={result.solution.inner_iterations}{failure} {verdict}"
    )


def parse_arguments(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.library.one_node_check",
        description=(
            "Solve one node with reflective faces at each valid entry of a nodal library and "
            "compare the engine's eigenvalue with the entry's k_inf (DM1 plan DM1.4, C1)."
        ),
    )
    parser.add_argument("library", type=Path, help="nodal library file (format version 2)")
    parser.add_argument("--urus", type=Path, required=True, help="the urus executable")
    parser.add_argument("--set", dest="set_name", help="only this composition set")
    parser.add_argument(
        "--composition", action="append", default=[], help="only this composition (repeatable)"
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=DEFAULT_WORK_DIR,
        help="directory of the problem inputs and outputs (default: one_node_check)",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_arguments(argv)
    library = args.library.resolve()
    sets = read_library(library)
    if args.set_name is not None:
        known = [composition_set.name for composition_set in sets]
        sets = tuple(s for s in sets if s.name == args.set_name)
        if not sets:
            raise ValueError(f"{library}: no composition set {args.set_name!r}; sets: {known}")
    requested = frozenset(args.composition)
    available = {name for composition_set in sets for name in composition_set.names}
    unknown = sorted(requested - available)
    if unknown:
        raise ValueError(f"{library}: no composition {unknown[0]!r} in the selected sets")
    entries = list(select_entries(sets, requested))
    if not entries:
        raise ValueError(f"{library}: no valid entry to check")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    results: list[CheckResult] = []
    for number, entry in enumerate(entries):
        result = check_entry(library, entry, args.urus, args.work_dir, number)
        results.append(result)
        print(format_result(result))
        for line in result.diagnostics:
            print(f"  urus: {line}")
    passed = sum(result.passed for result in results)
    print(
        f"one-node check: {passed} of {len(results)} entries pass "
        f"(relative tolerance {RELATIVE_TOLERANCE:g})"
    )
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
