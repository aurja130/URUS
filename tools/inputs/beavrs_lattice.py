# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS full-core assembly lattice as a coupled problem input (milestone 2 plan §3 2.6).

The 193 fuel assemblies of the BEAVRS core, one node per assembly and axial layer: 17 equal
layers over 36.748-402.508 cm, vacuum on every face, no reflector. Each node takes the assembly
composition of the library set `beavrs_assemblies` with its rods withdrawn: the enrichment
(1.6 % A16, 2.4 % B24, 3.1 % C31) with its burnable-absorber layout, if it has one. The assembly
pitch is read from the library's provenance. The state is hot zero power with feedback, the
critical boron search on, and the boron started at the BEAVRS value.

CLI: `python3 -m tools.inputs.beavrs_lattice --library <file> --output-dir <dir>
--kernel {hybrid,finite_difference}`, writing `<dir>/problem.h5`.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.util
import sys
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
    """Enrichment and burnable-absorber assignment of every core position, by position name.

    Imported from the submodule's own path, as `beavrs.core_lattice_template` does; the package
    modules import each other as `beavrs.x`, so the previous `beavrs` entries are restored
    afterwards and no bytecode is written into the submodule.
    """
    saved = {
        name: sys.modules.pop(name)
        for name in list(sys.modules)
        if name == "beavrs" or name.startswith("beavrs.")
    }
    dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location(
            "beavrs",
            beavrs.BEAVRS_PACKAGE / "__init__.py",
            submodule_search_locations=[str(beavrs.BEAVRS_PACKAGE)],
        )
        if spec is None or spec.loader is None:
            raise ImportError(f"cannot load the BEAVRS package at {beavrs.BEAVRS_PACKAGE}")
        package = importlib.util.module_from_spec(spec)
        sys.modules["beavrs"] = package
        spec.loader.exec_module(package)
        core_module = importlib.import_module("beavrs.core")
        core = cast(_CoreAssignments, object.__new__(core_module.Core))
        core._set_enrichment_positions()  # pyright: ignore[reportPrivateUsage]
        core._set_bpra_positions()  # pyright: ignore[reportPrivateUsage]
        return dict(core.enr_positions), dict(core.ba_positions)
    finally:
        for name in [n for n in sys.modules if n == "beavrs" or n.startswith("beavrs.")]:
            del sys.modules[name]
        sys.modules.update(saved)
        sys.dont_write_bytecode = dont_write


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


def _heated_grids() -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Grid elevations (m above the bottom of the heated length) and loss coefficients.

    A grid counts when its mid elevation lies in the heated length (as `beavrs.heated_grids`).
    """
    last = len(beavrs.GRID_SPANS_CM) - 1
    elevations: list[float] = []
    losses: list[float] = []
    for index, (low_cm, high_cm) in enumerate(beavrs.GRID_SPANS_CM):
        mid_cm = 0.5 * (low_cm + high_cm)
        if AXIAL_BOTTOM_CM <= mid_cm <= AXIAL_TOP_CM:
            elevations.append((mid_cm - AXIAL_BOTTOM_CM) / 100.0)
            is_end = index in (0, last)
            losses.append(
                beavrs.END_GRID_LOSS_COEFFICIENT if is_end else beavrs.MID_GRID_LOSS_COEFFICIENT
            )
    return tuple(elevations), tuple(losses)


def _thermal_hydraulics(fuel: NDArray[np.bool_]) -> pi.ThermalHydraulics:
    """The coolant description: one channel per assembly, every layer heated."""
    channel_map = np.full(fuel.shape, -1, dtype=np.int64)  # [y][x]
    channel_map[fuel] = 0
    grid_elevation_m, grid_loss_coefficient = _heated_grids()
    assembly = pi.AssemblyType(
        fuel_rod_count=beavrs.FUEL_RODS_PER_ASSEMBLY,
        guide_tube_count=beavrs.TUBE_POSITIONS_PER_ASSEMBLY,
        guide_tube_outer_radius_m=beavrs.GUIDE_TUBE_OUTER_RADIUS_M,
        pellet_radius_m=beavrs.PELLET_RADIUS_M,
        clad_inner_radius_m=beavrs.CLAD_INNER_RADIUS_M,
        clad_outer_radius_m=beavrs.CLAD_OUTER_RADIUS_M,
        grid_elevation_m=grid_elevation_m,
        grid_loss_coefficient=grid_loss_coefficient,
        inlet_loss_coefficient=beavrs.NOZZLE_LOSS_COEFFICIENT,
        outlet_loss_coefficient=beavrs.NOZZLE_LOSS_COEFFICIENT,
        fuel_conductivity_model=pi.FuelConductivityModel.FINK,
        fuel_density_kg_m3=beavrs.FUEL_DENSITY_KG_M3,
        clad_conductivity_model=pi.CladConductivityModel.MATPRO,
        gap_model=pi.GapModel.CONSTANT,
        gap_conductance=beavrs.GAP_CONDUCTANCE_W_M2_K,
    )
    return pi.ThermalHydraulics(
        channel_map=channel_map,
        first_heated_layer=0,
        last_heated_layer=LAYERS - 1,
        bypass_fraction=beavrs.BYPASS_FRACTION,
        bypass_flow_area_m2=beavrs.BYPASS_FLOW_AREA_M2,
        bypass_wetted_perimeter_m=beavrs.BYPASS_WETTED_PERIMETER_M,
        assembly_types=(assembly,),
    )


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
        thermal_hydraulics=_thermal_hydraulics(fuel),
    )


def problem(library: Path, kernel: pi.KernelChoice) -> pi.ProblemInput:
    """The lattice at hot zero power, with feedback and the critical boron search."""
    conditions = beavrs.STATE_CONDITIONS[beavrs.BeavrsState.HOT_ZERO_POWER]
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
        ),
    )


def write_beavrs_lattice(output_dir: Path, library: Path, kernel: pi.KernelChoice) -> Path:
    """Write the lattice problem input into `output_dir`; return its path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / beavrs.PROBLEM_FILE
    pi.write_problem_input(problem(library, kernel), problem_path)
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
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    write_beavrs_lattice(args.output_dir, args.library, pi.KernelChoice(args.kernel))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
