# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS full-core assembly lattice as a coupled problem input (milestone 2 plan §3 2.6).

The 193 fuel assemblies of the BEAVRS core, one node per assembly and axial layer: 17 equal
layers over 36.748-402.508 cm, vacuum on every face, no reflector. Each node takes the assembly
composition of the library set `beavrs_assemblies` with its rods withdrawn: the enrichment
(1.6 % A16, 2.4 % B24, 3.1 % C31) with its burnable-absorber layout, if it has one. The assembly
pitch is read from the library's provenance. The state is hot zero power (`hzp`) or hot full
power (`hfp`), with feedback and the critical boron search on, the boron started at the BEAVRS
value. Hot full power starts with the xenon and samarium in equilibrium (TM §10.5).

CLI: `python3 -m tools.inputs.beavrs_lattice --library <file> --output-dir <dir>
--kernel {hybrid,finite_difference} [--state {hzp,hfp}]`, writing `<dir>/problem.h5`.
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path
from typing import Final, Protocol, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import beavrs
from tools.inputs import problem_input as pi

LIBRARY_SET: Final = "beavrs_assemblies"
LATTICE_PROVENANCE: Final = "provenance/lattice"
PITCH_ATTRIBUTE: Final = "assembly_pitch_cm"
AXIAL_BOTTOM_CM: Final = 36.748
AXIAL_TOP_CM: Final = 402.508
LAYERS: Final = 17
ENRICHMENT_ASSEMBLY: Final = {"1.6%": "A16", "2.4%": "B24", "3.1%": "C31"}


class _Attributed(Protocol):
    """An h5py object; its attribute manager is read as a mapping."""

    attrs: dict[str, object]


class _CoreAssignments(Protocol):
    """The assignment tables of the submodule's `Core` class, filled by its setter methods."""

    enr_positions: dict[str, str]
    ba_positions: dict[str, str]

    def _set_enrichment_positions(self) -> None: ...

    def _set_bpra_positions(self) -> None: ...


def assembly_pitch_cm(library: Path) -> float:
    """The assembly pitch of the library's lattice, in cm."""
    with h5py.File(str(library), "r") as raw:
        lattice = cast(_Attributed, raw[LATTICE_PROVENANCE])
        return float(np.asarray(lattice.attrs[PITCH_ATTRIBUTE], dtype=np.float64))


def _core_assignments() -> tuple[dict[str, str], dict[str, str]]:
    """Enrichment and burnable-absorber assignment of every core position, by position name."""
    with beavrs.core_module() as module:
        core = cast(_CoreAssignments, object.__new__(module.Core))
        core._set_enrichment_positions()  # pyright: ignore[reportPrivateUsage]
        core._set_bpra_positions()  # pyright: ignore[reportPrivateUsage]
        return dict(core.enr_positions), dict(core.ba_positions)


def library_composition(enrichment: str, burnable: str | None) -> str:
    """Name of the unrodded assembly composition in the library set.

    The burnable-absorber layout names the assembly: `C31-16`, `B24-12`; the 6-series layouts are
    written `06E` to `06W` in the library. No burnable absorber gives the bare enrichment name.
    """
    base = ENRICHMENT_ASSEMBLY[enrichment]
    if burnable is None:
        return base
    suffix = f"0{burnable}" if burnable.startswith("6") else burnable
    return f"{base}-{suffix}"


def assembly_compositions(
    fuel: NDArray[np.bool_], template: Sequence[Sequence[str]]
) -> dict[tuple[int, int], str]:
    """Library composition of each fuel assembly, keyed by mesh (x, y); rods withdrawn."""
    enrichment, burnable = _core_assignments()
    names: dict[tuple[int, int], str] = {}
    for y, x in zip(*np.nonzero(fuel), strict=True):
        position = template[beavrs.TEMPLATE_LAST - int(y)][int(x) + beavrs.TEMPLATE_FIRST]
        names[int(x), int(y)] = library_composition(enrichment[position], burnable.get(position))
    return names


def _reactor(library: Path) -> pi.ReactorDocument:
    """The assembly lattice: one node per assembly and layer, vacuum on every face."""
    template = beavrs.core_lattice_template()
    fuel = beavrs.fuel_mask(template)
    names = assembly_compositions(fuel, template)
    nodes = beavrs.fuel_nodes(fuel)
    composition_map = np.full((LAYERS, *fuel.shape), -1, dtype=np.int64)  # [z][y][x]
    for index, (z, y, x) in enumerate(nodes):
        composition_map[z, y, x] = index
    compositions = tuple(
        pi.InputComposition(library_set=LIBRARY_SET, library_composition=names[x, y])
        for _, y, x in nodes
    )
    pitch = assembly_pitch_cm(library)
    layer_cm = (AXIAL_TOP_CM - AXIAL_BOTTOM_CM) / LAYERS
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(pitch,) * fuel.shape[1],
            width_y_cm=(pitch,) * fuel.shape[0],
            width_z_cm=(layer_cm,) * LAYERS,
            composition_map=composition_map,
            x_minus=vacuum,
            x_plus=vacuum,
            y_minus=vacuum,
            y_plus=vacuum,
            z_minus=vacuum,
            z_plus=vacuum,
            exterior=vacuum,
        ),
        library=pi.LibraryBinding(library_file=library.resolve(), compositions=compositions),
        thermal_hydraulics=beavrs.thermal_hydraulics_of(
            fuel, LAYERS, *beavrs.heated_grids_between(AXIAL_BOTTOM_CM, AXIAL_TOP_CM)
        ),
    )


def problem(
    library: Path,
    kernel: pi.KernelChoice,
    point: beavrs.BeavrsState = beavrs.BeavrsState.HOT_ZERO_POWER,
) -> pi.ProblemInput:
    """The lattice at `point`, with feedback and the critical boron search. Hot full power has
    the xenon and samarium in equilibrium; hot zero power has no poison."""
    conditions = beavrs.STATE_CONDITIONS[point]
    poison = pi.PoisonOption.EQUILIBRIUM if point is beavrs.BeavrsState.HOT_FULL_POWER else None
    state = pi.OperatingState(
        thermal_power_w=conditions.thermal_power_w,
        boron_ppm=beavrs.BORON_PPM,
        system_pressure_pa=beavrs.SYSTEM_PRESSURE_PSIA * beavrs.PSI_TO_PA,
        inlet_temperature_k=beavrs.fahrenheit_to_kelvin(conditions.inlet_temperature_f),
        core_flow_kg_s=beavrs.CORE_FLOW_KG_PER_HOUR / beavrs.SECONDS_PER_HOUR,
    )
    return pi.ProblemInput(
        reactor=_reactor(library),
        operating_state=pi.OperatingStateDocument(operating_state=state),
        settings=pi.SettingsDocument(
            solver_options=pi.SolverOptions(kernel=kernel),
            coupling_options=pi.CouplingOptions(
                feedback=True,
                friction_coefficient=beavrs.FRICTION_COEFFICIENT,
                friction_exponent=beavrs.FRICTION_EXPONENT,
                power_relaxation=beavrs.POWER_RELAXATION,
            ),
            critical_boron_options=pi.CriticalBoronOptions(critical_boron_search=True),
            xenon_samarium=poison,
        ),
    )


def write_beavrs_lattice(
    output_dir: Path,
    library: Path,
    kernel: pi.KernelChoice,
    point: beavrs.BeavrsState = beavrs.BeavrsState.HOT_ZERO_POWER,
) -> Path:
    """Write the lattice problem input into `output_dir`; return its path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / beavrs.PROBLEM_FILE
    pi.write_problem_input(problem(library, kernel, point), problem_path)
    return problem_path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.inputs.beavrs_lattice",
        description="Write the BEAVRS assembly-lattice problem input.",
    )
    parser.add_argument("--library", type=Path, required=True, help="nodal library file")
    parser.add_argument(
        "--kernel",
        required=True,
        choices=[pi.KernelChoice.HYBRID.value, pi.KernelChoice.FINITE_DIFFERENCE.value],
    )
    parser.add_argument(
        "--state",
        choices=[point.value for point in beavrs.BeavrsState],
        default=beavrs.BeavrsState.HOT_ZERO_POWER.value,
        help="hot zero power (default) or hot full power, with equilibrium poison",
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    point = beavrs.BeavrsState(args.state)
    write_beavrs_lattice(args.output_dir, args.library, pi.KernelChoice(args.kernel), point)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
