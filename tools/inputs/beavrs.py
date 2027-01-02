# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS full core as a problem input, on the present nodal library (milestone 1 plan §3 1.7).

The core is the 15 x 15 x 17 tally mesh of the library (`provenance/tally_mesh`). Its fuel
positions come from the lattice template of the BEAVRS package in the submodule
`external/BEAVRS_minimal`: the fuel assemblies of the template are the names matching
`^[A-R]_+[0-9]+$`; baffle and reflector pieces are excluded. Every fuel node takes its own
unrodded composition of the library's set `beavrs_full_core`.

CLI: `python3 -m tools.inputs.beavrs --library <file> --kernel {hybrid,finite_difference}
--output-dir <dir> [--state {hzp,hfp}]` writes `<dir>/problem.h5`. Without `--state` the problem
is the feedback-off eigenvalue problem; with it, the coupled problem of that operating state.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.util
import re
import sys
from collections.abc import Generator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from types import ModuleType
from typing import ClassVar, Final, Protocol, cast

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import problem_input as pi

REPOSITORY_ROOT: Final = Path(__file__).resolve().parents[2]
BEAVRS_PACKAGE: Final = REPOSITORY_ROOT / "external" / "BEAVRS_minimal" / "beavrs"

PROBLEM_FILE: Final = "problem.h5"
COMPOSITION_SET: Final = "beavrs_full_core"
MESH_NAME: Final = "provenance/tally_mesh"
MESH_DIMENSION: Final = (15, 15, 17)  # x, y, z tally-mesh nodes (library contract §7.3)
MESH_X: Final = MESH_DIMENSION[0]
MESH_Y: Final = MESH_DIMENSION[1]
MESH_Z: Final = MESH_DIMENSION[2]

# Lattice template (`Core.core_lattice_template`, 19 x 19): the core occupies rows and columns
# 2..16. Row 0 is the north edge (largest y), as in an OpenMC lattice, so mesh y = 16 - row and
# mesh x = column - 2 (the west edge, smallest x, is column 2). The fuel mask is symmetric under
# every flip and transpose, so this orientation does not change the result.
TEMPLATE_FIRST: Final = 2
TEMPLATE_LAST: Final = 16
FUEL_ASSEMBLY: Final = re.compile(r"^[A-R]_+[0-9]+$")
FUEL_POSITIONS: Final = 193
EXCLUDED_POSITIONS: Final = 32

# BEAVRS 2.0.2 specification, Table 1 'Core Power': 3411 MWth.
THERMAL_POWER_W: Final = 3411.0e6
FUEL_TEMPERATURE_K: Final = 750.0  # inside the library's fuel_temperature axis [293, 2000]
MODERATOR_DENSITY_KG_M3: Final = 740.0  # inside the moderator_density axis [77.4, 1005.2]
# Not an axis of the set: the library records the moderator temperature only as provenance,
# aligned with the density axis (contract §7.3). 575 K is the BEAVRS hot full power moderator.
MODERATOR_TEMPERATURE_K: Final = 575.0
BORON_PPM: Final = 975.0  # the set's only boron point

# Coupled operating states (plan §3 2.4). Table 1 of the BEAVRS specification, 'Performance':
# 2250 psia, 61.5e6 kg/h core flow with 5 % bypass.
PSI_TO_PA: Final = 6894.757293168361
SYSTEM_PRESSURE_PSIA: Final = 2250.0
CORE_FLOW_KG_PER_HOUR: Final = 61.5e6
SECONDS_PER_HOUR: Final = 3600.0
BYPASS_FRACTION: Final = 0.05  # Table 1 footnote ‡: 5 % of the core flow goes into the bypass
# [OURS] placeholders: this model has no reflector node, so no node takes the bypass state.
BYPASS_FLOW_AREA_M2: Final = 0.02
BYPASS_WETTED_PERIMETER_M: Final = 0.3

# BEAVRS specification geometry: Table 2 (264 fuel rods; 24 guide tube and 1 instrument tube
# positions), Figure 2 (fuel pin radii, Sources 8-10) and Figure 4 (guide tube outer radius).
FUEL_RODS_PER_ASSEMBLY: Final = 264
TUBE_POSITIONS_PER_ASSEMBLY: Final = 25
GUIDE_TUBE_OUTER_RADIUS_M: Final = 0.0060198  # Figure 4, Source 14 (Zircaloy)
ROD_PITCH_M: Final = 0.0125984  # Table 2
PELLET_RADIUS_M: Final = 0.0039218
CLAD_INNER_RADIUS_M: Final = 0.0040005
CLAD_OUTER_RADIUS_M: Final = 0.0045720
# Grid spacers: bottom and top elevations in cm (BEAVRS specification §2.3, axial table).
# Grids 1 and 8 are the end grids, grids 2-7 the intermediate ones.
GRID_SPANS_CM: Final = (
    (37.1621, 40.5200),
    (98.0250, 103.740),
    (150.222, 155.937),
    (202.419, 208.134),
    (254.616, 260.331),
    (306.813, 312.528),
    (359.010, 364.725),
    (411.806, 415.164),
)

# Model choices of the coupled runs (plan §8.1); [OURS] where marked.
FRICTION_COEFFICIENT: Final = 0.204  # MC-2: CTF's a with the exponent b below
FRICTION_EXPONENT: Final = 0.2  # MC-2
NOZZLE_LOSS_COEFFICIENT: Final = 0.0  # MC-8
END_GRID_LOSS_COEFFICIENT: Final = 0.9070  # MC-1: VERA Watts Bar Unit 1 end grids
MID_GRID_LOSS_COEFFICIENT: Final = 0.9065  # MC-1: mid grids
# [OURS]: the 2.4 % enriched pellet of Table 5 (10.29748 g/cc) stands for the one assembly type.
FUEL_DENSITY_KG_M3: Final = 10297.48
GAP_CONDUCTANCE_W_M2_K: Final = 1.0e4  # MC-9: NUREG Table 2-10, constant
# [OURS]: without relaxation the hot full power passes oscillate (after 200 passes the moderator
# density still changes by 8 % and the Doppler temperature by 24 % per pass); with 0.5 the
# release build converges in 13 passes, with 0.3 in 18.
POWER_RELAXATION: Final = 0.5


class BeavrsState(StrEnum):
    """The coupled operating states: hot zero power and hot full power."""

    HOT_ZERO_POWER = "hzp"
    HOT_FULL_POWER = "hfp"


@dataclass(frozen=True)
class StateConditions:
    """Thermal power and inlet temperature of an operating state."""

    thermal_power_w: float
    inlet_temperature_f: float


# Hot zero power: 25 MWth at 560 °F (plan §3 2.4, BEAVRS Table 21). Hot full power: 3411 MWth
# at 561.6 °F (Table 25, the 100 % rows).
STATE_CONDITIONS: Final = {
    BeavrsState.HOT_ZERO_POWER: StateConditions(thermal_power_w=25.0e6, inlet_temperature_f=560.0),
    BeavrsState.HOT_FULL_POWER: StateConditions(
        thermal_power_w=3411.0e6, inlet_temperature_f=561.6
    ),
}


class _Template(Protocol):
    """The class attribute `Core.core_lattice_template` of the BEAVRS package."""

    core_lattice_template: ClassVar[list[list[str]]]


class _Attributed(Protocol):
    """An h5py object; its attribute manager is read as a mapping."""

    attrs: dict[str, object]


def _beavrs_module_names() -> list[str]:
    return [name for name in sys.modules if name == "beavrs" or name.startswith("beavrs.")]


@contextmanager
def core_module() -> Generator[ModuleType]:
    """The submodule's `beavrs.core` module, imported from the submodule's own path.

    A plain `import beavrs` may find another checkout. The package's modules import each other
    as `beavrs.x`, so `sys.modules` holds the submodule package while the module is in use; the
    previous `beavrs` entries are restored on exit. No bytecode is written into the submodule.
    """
    saved = {name: sys.modules.pop(name) for name in _beavrs_module_names()}
    dont_write = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec = importlib.util.spec_from_file_location(
            "beavrs",
            BEAVRS_PACKAGE / "__init__.py",
            submodule_search_locations=[str(BEAVRS_PACKAGE)],
        )
        if spec is None or spec.loader is None:
            raise ImportError(f"cannot load the BEAVRS package at {BEAVRS_PACKAGE}")
        package = importlib.util.module_from_spec(spec)
        sys.modules["beavrs"] = package
        spec.loader.exec_module(package)
        yield importlib.import_module("beavrs.core")
    finally:
        for name in _beavrs_module_names():
            del sys.modules[name]
        sys.modules.update(saved)
        sys.dont_write_bytecode = dont_write


def core_lattice_template() -> tuple[tuple[str, ...], ...]:
    """The 19 x 19 lattice template of the submodule's BEAVRS package, as tuples of names."""
    with core_module() as module:
        core_class = cast(type[_Template], module.Core)
        return tuple(tuple(row) for row in core_class.core_lattice_template)


def fuel_mask(template: Sequence[Sequence[str]]) -> NDArray[np.bool_]:
    """Fuel positions [y][x] of the mesh: True where the template holds a fuel assembly.

    Raises ValueError unless the mask holds FUEL_POSITIONS fuel and EXCLUDED_POSITIONS
    excluded positions.
    """
    mask = np.zeros((MESH_Y, MESH_X), dtype=np.bool_)
    for row in range(TEMPLATE_FIRST, TEMPLATE_LAST + 1):
        for column in range(TEMPLATE_FIRST, TEMPLATE_LAST + 1):
            is_fuel = FUEL_ASSEMBLY.match(template[row][column]) is not None
            mask[TEMPLATE_LAST - row, column - TEMPLATE_FIRST] = is_fuel
    fuel = int(mask.sum())
    excluded = mask.size - fuel
    if fuel != FUEL_POSITIONS or excluded != EXCLUDED_POSITIONS:
        raise ValueError(
            f"BEAVRS fuel mask has {fuel} fuel and {excluded} excluded positions; "
            f"expected {FUEL_POSITIONS} and {EXCLUDED_POSITIONS}"
        )
    return mask


def fuel_nodes(mask: NDArray[np.bool_]) -> tuple[tuple[int, int, int], ...]:
    """The fuel nodes (z, y, x) in position order, x fastest; one input composition each."""
    return tuple(
        (z, y, x) for z in range(MESH_Z) for y in range(MESH_Y) for x in range(MESH_X) if mask[y, x]
    )


def unrodded_name(x: int, y: int, z: int) -> str:
    """Name of the unrodded composition of mesh node (x, y, z) in the library (contract §7.3)."""
    return f"unrodded_x{x:02d}_y{y:02d}_z{z:02d}"


def mesh_widths_cm(
    library: Path,
) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
    """Node widths along x, y and z in cm: (upper_right - lower_left) / dimension per axis."""
    with h5py.File(str(library), "r") as raw:
        mesh = cast(_Attributed, raw[MESH_NAME])
        dimension = np.asarray(mesh.attrs["dimension"], dtype=np.int64)
        lower_left = np.asarray(mesh.attrs["lower_left"], dtype=np.float64)
        upper_right = np.asarray(mesh.attrs["upper_right"], dtype=np.float64)
    if tuple(int(n) for n in dimension) != MESH_DIMENSION:
        raise ValueError(
            f"{library}: {MESH_NAME} dimension {tuple(int(n) for n in dimension)} "
            f"is not {MESH_DIMENSION}"
        )
    widths = (upper_right - lower_left) / dimension
    return (
        tuple(float(widths[0]) for _ in range(MESH_X)),
        tuple(float(widths[1]) for _ in range(MESH_Y)),
        tuple(float(widths[2]) for _ in range(MESH_Z)),
    )


def fahrenheit_to_kelvin(fahrenheit: float) -> float:
    """Temperature in K from °F: (F - 32) · 5/9 + 273.15."""
    return (fahrenheit - 32.0) * 5.0 / 9.0 + 273.15


def _axial_extent_cm(library: Path) -> tuple[float, float]:
    """Lower and upper z of the tally mesh in cm: the heated length of the core."""
    with h5py.File(str(library), "r") as raw:
        mesh = cast(_Attributed, raw[MESH_NAME])
        lower_left = np.asarray(mesh.attrs["lower_left"], dtype=np.float64)
        upper_right = np.asarray(mesh.attrs["upper_right"], dtype=np.float64)
    return float(lower_left[2]), float(upper_right[2])


def heated_grids_between(
    bottom_cm: float, top_cm: float
) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Grid elevations (m above `bottom_cm`) and loss coefficients of the heated-length grids.

    A grid counts when its mid elevation lies between `bottom_cm` and `top_cm` (both in cm); grid
    8, above the top of the active fuel, is left out.
    """
    last = len(GRID_SPANS_CM) - 1
    elevations: list[float] = []
    losses: list[float] = []
    for index, (low_cm, high_cm) in enumerate(GRID_SPANS_CM):
        mid_cm = 0.5 * (low_cm + high_cm)
        if bottom_cm <= mid_cm <= top_cm:
            elevations.append((mid_cm - bottom_cm) / 100.0)
            is_end = index in (0, last)
            losses.append(END_GRID_LOSS_COEFFICIENT if is_end else MID_GRID_LOSS_COEFFICIENT)
    return tuple(elevations), tuple(losses)


def thermal_hydraulics_of(
    fuel: NDArray[np.bool_],
    layers: int,
    grid_elevation_m: tuple[float, ...],
    grid_loss_coefficient: tuple[float, ...],
) -> pi.ThermalHydraulics:
    """The coolant description: one channel per fuel position [y][x], `layers` heated layers."""
    channel_map = np.full(fuel.shape, -1, dtype=np.int64)  # [y][x]
    channel_map[fuel] = 0
    assembly = pi.AssemblyType(
        fuel_rod_count=FUEL_RODS_PER_ASSEMBLY,
        guide_tube_count=TUBE_POSITIONS_PER_ASSEMBLY,
        guide_tube_outer_radius_m=GUIDE_TUBE_OUTER_RADIUS_M,
        pellet_radius_m=PELLET_RADIUS_M,
        clad_inner_radius_m=CLAD_INNER_RADIUS_M,
        clad_outer_radius_m=CLAD_OUTER_RADIUS_M,
        grid_elevation_m=grid_elevation_m,
        grid_loss_coefficient=grid_loss_coefficient,
        inlet_loss_coefficient=NOZZLE_LOSS_COEFFICIENT,
        outlet_loss_coefficient=NOZZLE_LOSS_COEFFICIENT,
        fuel_conductivity_model=pi.FuelConductivityModel.FINK,
        fuel_density_kg_m3=FUEL_DENSITY_KG_M3,
        clad_conductivity_model=pi.CladConductivityModel.MATPRO,
        gap_model=pi.GapModel.CONSTANT,
        gap_conductance=GAP_CONDUCTANCE_W_M2_K,
    )
    return pi.ThermalHydraulics(
        channel_map=channel_map,
        first_heated_layer=0,
        last_heated_layer=layers - 1,
        bypass_fraction=BYPASS_FRACTION,
        bypass_flow_area_m2=BYPASS_FLOW_AREA_M2,
        bypass_wetted_perimeter_m=BYPASS_WETTED_PERIMETER_M,
        assembly_types=(assembly,),
    )


def thermal_hydraulics(library: Path) -> pi.ThermalHydraulics:
    """The coolant description of the coupled runs: 193 channels, every layer heated."""
    bottom_cm, top_cm = _axial_extent_cm(library)
    grid_elevation_m, grid_loss_coefficient = heated_grids_between(bottom_cm, top_cm)
    return thermal_hydraulics_of(
        fuel_mask(core_lattice_template()), MESH_Z, grid_elevation_m, grid_loss_coefficient
    )


def _reactor(library: Path, thermal: pi.ThermalHydraulics | None = None) -> pi.ReactorDocument:
    """The BEAVRS reactor: the fuel map on the 15 x 15 x 17 mesh, vacuum on every face."""
    nodes = fuel_nodes(fuel_mask(core_lattice_template()))
    composition_map = np.full((MESH_Z, MESH_Y, MESH_X), -1, dtype=np.int64)  # [z][y][x]
    for index, (z, y, x) in enumerate(nodes):
        composition_map[z, y, x] = index
    compositions = tuple(
        pi.InputComposition(library_set=COMPOSITION_SET, library_composition=unrodded_name(x, y, z))
        for z, y, x in nodes
    )
    width_x_cm, width_y_cm, width_z_cm = mesh_widths_cm(library)
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=width_x_cm,
            width_y_cm=width_y_cm,
            width_z_cm=width_z_cm,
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
        thermal_hydraulics=thermal,
    )


def _coupled_state(conditions: StateConditions) -> pi.OperatingStateDocument:
    """The operating state of a coupled run: feedback-1 members, boron, no node states."""
    state = pi.OperatingState(
        thermal_power_w=conditions.thermal_power_w,
        boron_ppm=BORON_PPM,
        system_pressure_pa=SYSTEM_PRESSURE_PSIA * PSI_TO_PA,
        inlet_temperature_k=fahrenheit_to_kelvin(conditions.inlet_temperature_f),
        core_flow_kg_s=CORE_FLOW_KG_PER_HOUR / SECONDS_PER_HOUR,
    )
    return pi.OperatingStateDocument(operating_state=state)


def problem(
    library: Path, kernel: pi.KernelChoice, state: BeavrsState | None = None
) -> pi.ProblemInput:
    """The BEAVRS problem with the adjoint flux (TM §9.1): feedback off, or coupled at `state`."""
    solver_options = pi.SolverOptions(kernel=kernel, adjoint=True)
    if state is None:
        operating = pi.OperatingState(
            thermal_power_w=THERMAL_POWER_W,
            doppler_temperature_k=FUEL_TEMPERATURE_K,
            moderator_density_kg_m3=MODERATOR_DENSITY_KG_M3,
            moderator_temperature_k=MODERATOR_TEMPERATURE_K,
            boron_ppm=BORON_PPM,
        )
        return pi.ProblemInput(
            reactor=_reactor(library),
            operating_state=pi.OperatingStateDocument(operating_state=operating),
            settings=pi.SettingsDocument(solver_options=solver_options),
        )
    return pi.ProblemInput(
        reactor=_reactor(library, thermal_hydraulics(library)),
        operating_state=_coupled_state(STATE_CONDITIONS[state]),
        settings=pi.SettingsDocument(
            solver_options=solver_options,
            coupling_options=pi.CouplingOptions(
                feedback=True,
                friction_coefficient=FRICTION_COEFFICIENT,
                friction_exponent=FRICTION_EXPONENT,
                power_relaxation=POWER_RELAXATION,
            ),
        ),
    )


def write_beavrs(
    output_dir: Path, library: Path, kernel: pi.KernelChoice, state: BeavrsState | None = None
) -> Path:
    """Write the BEAVRS problem input into `output_dir`; return its path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / PROBLEM_FILE
    pi.write_problem_input(problem(library, kernel, state), problem_path)
    return problem_path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.inputs.beavrs",
        description="Write the BEAVRS full-core problem input.",
    )
    parser.add_argument("--library", type=Path, required=True, help="nodal library file")
    parser.add_argument(
        "--kernel",
        required=True,
        choices=[pi.KernelChoice.HYBRID.value, pi.KernelChoice.FINITE_DIFFERENCE.value],
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--state",
        choices=[state.value for state in BeavrsState],
        default=None,
        help="coupled operating state; omit for the feedback-off problem",
    )
    args = parser.parse_args(argv)
    state = BeavrsState(args.state) if args.state is not None else None
    write_beavrs(args.output_dir, args.library, pi.KernelChoice(args.kernel), state)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
