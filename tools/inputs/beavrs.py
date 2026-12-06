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
--output-dir <dir>` writes `<dir>/problem.h5`.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.util
import re
import sys
from collections.abc import Sequence
from pathlib import Path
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


class _Template(Protocol):
    """The class attribute `Core.core_lattice_template` of the BEAVRS package."""

    core_lattice_template: ClassVar[list[list[str]]]


class _Attributed(Protocol):
    """An h5py object; its attribute manager is read as a mapping."""

    attrs: dict[str, object]


def _beavrs_module_names() -> list[str]:
    return [name for name in sys.modules if name == "beavrs" or name.startswith("beavrs.")]


def core_lattice_template() -> tuple[tuple[str, ...], ...]:
    """The 19 x 19 lattice template of the submodule's BEAVRS package, as tuples of names.

    Imported from the submodule's own path: a plain `import beavrs` may find another checkout.
    The package's modules import each other as `beavrs.x`, so `sys.modules` holds the submodule
    package during the import; the previous `beavrs` entries are restored afterwards. No
    bytecode is written into the submodule.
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
        core_module = importlib.import_module("beavrs.core")
        core_class = cast(type[_Template], core_module.Core)
        template = tuple(tuple(row) for row in core_class.core_lattice_template)
    finally:
        for name in _beavrs_module_names():
            del sys.modules[name]
        sys.modules.update(saved)
        sys.dont_write_bytecode = dont_write
    return template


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


def _reactor(library: Path) -> pi.ReactorDocument:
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
    )


def problem(library: Path, kernel: pi.KernelChoice) -> pi.ProblemInput:
    """The BEAVRS problem at its operating state, with the adjoint flux (TM §9.1)."""
    state = pi.OperatingState(
        thermal_power_w=THERMAL_POWER_W,
        doppler_temperature_k=FUEL_TEMPERATURE_K,
        moderator_density_kg_m3=MODERATOR_DENSITY_KG_M3,
        moderator_temperature_k=MODERATOR_TEMPERATURE_K,
        boron_ppm=BORON_PPM,
    )
    settings = pi.SettingsDocument(solver_options=pi.SolverOptions(kernel=kernel, adjoint=True))
    return pi.ProblemInput(
        reactor=_reactor(library),
        operating_state=pi.OperatingStateDocument(operating_state=state),
        settings=settings,
    )


def write_beavrs(output_dir: Path, library: Path, kernel: pi.KernelChoice) -> Path:
    """Write the BEAVRS problem input into `output_dir`; return its path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / PROBLEM_FILE
    pi.write_problem_input(problem(library, kernel), problem_path)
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
    args = parser.parse_args(argv)
    write_beavrs(args.output_dir, args.library, pi.KernelChoice(args.kernel))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
