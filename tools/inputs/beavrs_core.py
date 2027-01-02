# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""BEAVRS cycle 1 with reflectors and rod banks as a problem input (milestone 2 plan §3 2.8).

The core of the plant comparison: the 193 assemblies on the BEAVRS axial mesh (19 heated layers
between two reflector layers one assembly pitch high), the 64 radial reflector positions around
them, and the nine rod banks. Fuel comes from the library set `beavrs_assemblies`, reflectors from
`beavrs_reflectors`, each radial one in the orientation of its fuel faces. Every outer face is
`vacuum`, the edge the reflectors' factor matrices are made with (library contract §7.6).

The map is 17 x 17 in the library frame: y ascends to the north (BEAVRS row 1), x to the east
(BEAVRS column A).

Operating points: `hzp` (BEAVRS Table 21, bank D at step 213, no xenon), `hfp` (Table 25 at 25
EFPD: 98.5 % power, bank D at step 207, equilibrium xenon and samarium), both with feedback and the
critical boron search; `uniform`, the state of the full-core references (DM2 plan §2.1), without
feedback, all rods out.

CLI: `python3 -m tools.inputs.beavrs_core --library <file> --output-dir <dir>
--point {hzp,hfp,uniform} [--kernel K] [--bank NAME=STEP]... [--boron PPM] [--fixed-boron]
[--target-eigenvalue K] [--inlet-temperature-f T] [--plant {four_loops,merged}]`, writing
`<dir>/problem.h5`.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from enum import StrEnum
from itertools import accumulate
from pathlib import Path
from typing import Final, Protocol, cast

import numpy as np
from numpy.typing import NDArray

from tools.inputs import beavrs, residual_heat, zion_plant
from tools.inputs import beavrs_lattice as lattice
from tools.inputs import plant as loop
from tools.inputs import problem_input as pi

type Position = tuple[int, int]  # (i, j): x and y index of the 17 x 17 map

REFLECTOR_SET: Final = "beavrs_reflectors"
MAP_SIZE: Final = 17

# The BEAVRS axial mesh (DEFINITIONS; the Captain's decision of 2026-12-23), in the BEAVRS frame:
# the active fuel, the tip of a fully inserted absorber and its Ag-In-Cd/B4C interface (BEAVRS
# specification Figure 36) lie on layer boundaries.
FUEL_BOTTOM_CM: Final = 36.748
TIP_AT_STEP_ZERO_CM: Final = 41.828
INTERFACE_AT_STEP_ZERO_CM: Final = 143.428
FUEL_TOP_CM: Final = 402.508
LAYERS_BELOW_INTERFACE: Final = 5
LAYERS_ABOVE_INTERFACE: Final = 13
HEATED_LAYERS: Final = 1 + LAYERS_BELOW_INTERFACE + LAYERS_ABOVE_INTERFACE

# Rod banks (BEAVRS specification §2.3.5): 228 steps of 1.58193 cm.
STEP_LENGTH_CM: Final = 1.58193
WITHDRAWN: Final = 228.0
BANKS: Final = ("A", "B", "C", "D", "SA", "SB", "SC", "SD", "SE")

# The bypass between core and barrel [OURS]: the area inside the barrel (BEAVRS Table 2: inner
# radius 187.96 cm, baffle 2.2225 cm thick) outside the assemblies and the baffle; the wetted
# perimeter is the baffle's outline and the barrel. The guide-tube part of the 5 % is not modelled.
BARREL_INNER_RADIUS_M: Final = 1.8796
BAFFLE_WIDTH_M: Final = 0.022225
# The bypass as a pipe of the plant (milestone 5 plan §3 5.4) takes its 5 % at full power: there the
# engine finds this pressure between the plena, less the weight of the bypass's water [OURS].
BYPASS_DROP_PA: Final = 1.1425e5
BYPASS_DENSITY_KG_M3: Final = 739.9
CORE_FLOW_KG_S: Final = beavrs.CORE_FLOW_KG_PER_HOUR / beavrs.SECONDS_PER_HOUR

FACES: Final[Mapping[str, Position]] = {"XM": (-1, 0), "XP": (1, 0), "YM": (0, -1), "YP": (0, 1)}


class Point(StrEnum):
    """The operating points of the comparison."""

    HOT_ZERO_POWER = "hzp"
    HOT_FULL_POWER = "hfp"
    UNIFORM = "uniform"


@dataclass(frozen=True)
class UniformState:
    """A state without feedback, the same in every node."""

    doppler_temperature_k: float = 600.0
    moderator_temperature_k: float = 550.0
    moderator_density_kg_m3: float = 800.0


@dataclass(frozen=True)
class NodeFields:
    """Node states without feedback, each `[z][y][x]`; the poisons only when stated."""

    doppler_temperature_k: NDArray[np.float64]
    moderator_temperature_k: NDArray[np.float64]
    moderator_density_kg_m3: NDArray[np.float64]
    xenon_density_cm3: NDArray[np.float64] | None = None
    samarium_density_cm3: NDArray[np.float64] | None = None


@dataclass(frozen=True)
class CoreCase:
    """One BEAVRS run. `fixed_state` None runs with feedback at the inlet temperature."""

    thermal_power_w: float
    boron_ppm: float
    inlet_temperature_f: float = 560.0
    bank_steps: Mapping[str, float] = field(default_factory=dict[str, float])  # others withdrawn
    critical_boron: bool = False
    target_eigenvalue: float | None = None
    equilibrium_poisons: bool = False
    fixed_state: UniformState | NodeFields | None = None
    allow_table_clamps: bool = False  # else a stated state outside the tables is rejected
    kernel: pi.KernelChoice = pi.KernelChoice.HYBRID
    nodes_per_assembly: int = 1  # §3: fine nodes per side of each assembly node
    transient: pi.TransientOptions | None = None
    bank_schedules: Mapping[str, pi.KnobTable] = field(default_factory=dict[str, pi.KnobTable])
    plant: str | None = None  # "four_loops" or "merged": the generic four-loop plant
    mixing_width: float = zion_plant.MIXING_WIDTH  # of its sectors
    plant_sectors: bool = True
    plant_metal: bool = True
    plant_pressurizer: bool = True
    plant_charging: bool = True
    plant_secondary: bool = False
    plant_full_at_k: float | None = None  # a cold plant, its pressurizer full of water
    # For coolant pumps at rest: the bypass a pipe of the plant, heat transfer in slow flow.
    plant_low_flow: bool = False
    plant_trains: Mapping[str, residual_heat.Train] = field(
        default_factory=dict[str, residual_heat.Train]
    )
    pumps_at_rest: tuple[str, ...] = ()


POINTS: Final[Mapping[Point, CoreCase]] = {
    Point.HOT_ZERO_POWER: CoreCase(
        thermal_power_w=25.0e6,
        boron_ppm=975.0,
        bank_steps={"D": 213.0},
        critical_boron=True,
    ),
    Point.HOT_FULL_POWER: CoreCase(
        thermal_power_w=0.985 * beavrs.THERMAL_POWER_W,
        boron_ppm=598.0,
        inlet_temperature_f=561.5,
        bank_steps={"D": 207.0},
        critical_boron=True,
        equilibrium_poisons=True,
    ),
    Point.UNIFORM: CoreCase(
        thermal_power_w=beavrs.THERMAL_POWER_W, boron_ppm=975.0, fixed_state=UniformState()
    ),
}


def reference_transient(step_s: float = 0.1) -> CoreCase:
    """The reference transient, whose run time every milestone gate records (milestone 3 plan §3
    3.8): bank D withdrawn at 72 steps per minute for 10 s from hot zero power."""
    return replace(
        POINTS[Point.HOT_ZERO_POWER],
        bank_steps={"D": 120.0},
        nodes_per_assembly=2,
        transient=pi.TransientOptions(step_end_time_s=(10.0,), step_size_s=(step_s,)),
        bank_schedules={"D": pi.KnobTable(time=(0.0, 10.0), value=(120.0, 132.0))},
    )


class _RodPositions(Protocol):
    """The rod bank table of the submodule's `Core` class, filled by its setter method."""

    rcca_positions: dict[str, str]

    def _set_rcca_positions(self) -> None: ...


def layer_heights_cm(pitch_cm: float) -> tuple[float, ...]:
    """The 21 layer heights, bottom reflector first."""

    def equal(bottom: float, top: float, count: int) -> tuple[float, ...]:
        return ((top - bottom) / count,) * count

    return (
        pitch_cm,
        TIP_AT_STEP_ZERO_CM - FUEL_BOTTOM_CM,
        *equal(TIP_AT_STEP_ZERO_CM, INTERFACE_AT_STEP_ZERO_CM, LAYERS_BELOW_INTERFACE),
        *equal(INTERFACE_AT_STEP_ZERO_CM, FUEL_TOP_CM, LAYERS_ABOVE_INTERFACE),
        pitch_cm,
    )


def _length_reaching(start_cm: float, end_cm: float, *, exactly: bool) -> float:
    """The shortest length L with start + L equal to `end_cm`, or at least `end_cm`, as floats.

    The engine adds the zone lengths to the tip elevation; without this a zone could miss its layer
    boundary by one rounding and mark a layer partly rodded (TM §8.1). Raises ValueError when no
    length ends exactly there.
    """
    length = end_cm - start_cm
    while start_cm + length >= end_cm:
        length = math.nextafter(length, 0.0)
    while start_cm + length < end_cm:
        length = math.nextafter(length, math.inf)
    if exactly and start_cm + length != end_cm:
        raise ValueError(f"no length from {start_cm} cm ends at {end_cm} cm")
    return length


def fuel_map() -> NDArray[np.bool_]:
    """The fuel positions [y][x] of the 17 x 17 map."""
    return np.pad(beavrs.fuel_mask(beavrs.core_lattice_template()), 1)


def _shifted(position: Position, step: Position) -> Position:
    return position[0] + step[0], position[1] + step[1]


def radial_reflectors(fuel: NDArray[np.bool_]) -> dict[Position, str]:
    """The reflector composition of each radial reflector position.

    A position beside one or two fuel faces takes the flat-face or inner-corner composition of that
    orientation. One that touches fuel only at a corner takes the flat-face cross sections (DM1
    plan §3.1) without a factor matrix, since it has no fuel face.
    """
    size = fuel.shape[0]

    def is_fuel(position: Position) -> bool:
        i, j = position
        return 0 <= i < size and 0 <= j < size and bool(fuel[j, i])

    ring: dict[Position, tuple[str, ...]] = {}
    for position in ((i, j) for j in range(size) for i in range(size)):
        touches = any(
            is_fuel(_shifted(position, (di, dj))) for di in (-1, 0, 1) for dj in (-1, 0, 1)
        )
        if touches and not is_fuel(position):
            ring[position] = tuple(
                name for name, step in FACES.items() if is_fuel(_shifted(position, step))
            )
    names: dict[Position, str] = {}
    for position, faces in ring.items():
        if len(faces) == 1:
            names[position] = f"REFLECTOR-FACE-{faces[0]}"
        elif len(faces) == 2 and faces[0][0] == "X" and faces[1][0] == "Y":
            names[position] = f"REFLECTOR-CORNER-{faces[0]}{faces[1]}"
        elif not faces:
            names[position] = "REFLECTOR-CORNER-ONLY"
        else:
            raise ValueError(f"reflector position {position} has fuel on faces {faces}")
    return names


def rod_bank_positions() -> dict[str, tuple[Position, ...]]:
    """The assembly positions of each rod bank (BEAVRS specification Figure 30)."""
    with beavrs.core_module() as module:
        core = cast(_RodPositions, object.__new__(module.Core))
        core._set_rcca_positions()  # pyright: ignore[reportPrivateUsage]
        bank_of = dict(core.rcca_positions)
    positions: dict[str, list[Position]] = {name: [] for name in BANKS}
    first = beavrs.TEMPLATE_FIRST - 1
    last = beavrs.TEMPLATE_LAST + 1
    for row, names in enumerate(beavrs.core_lattice_template()):
        for column, name in enumerate(names):
            if name in bank_of:
                positions[bank_of[name]].append((column - first, last - row))
    return {name: tuple(sorted(found)) for name, found in positions.items()}


def _rod_banks(
    heights_cm: Sequence[float],
    fuel_names: Mapping[Position, str],
    index: Mapping[tuple[str, str], int],
) -> tuple[pi.RodBank, ...]:
    """The nine banks: Ag-In-Cd below B4C, from the tip to the top of the fuel at step 0."""
    # The layer boundaries as the engine sums them (TM §8.1).
    edges = tuple(accumulate(heights_cm, initial=0.0))
    tip = edges[2]
    lower = _length_reaching(tip, edges[2 + LAYERS_BELOW_INTERFACE], exactly=True)
    # A rounding past the top of the fuel is harmless: no zone acts on the top reflector.
    upper = _length_reaching(tip + lower, edges[-2], exactly=False)
    compositions = sorted(index, key=lambda key: index[key])

    def rodded_row(absorber: str) -> tuple[int, ...]:
        return tuple(index.get((name, f"{comp}-{absorber}"), -1) for name, comp in compositions)

    rodded = (rodded_row("AIC"), rodded_row("B4C"))
    banks: list[pi.RodBank] = []
    for name, positions in rod_bank_positions().items():
        without = [
            p for p in positions if (lattice.LIBRARY_SET, f"{fuel_names[p]}-AIC") not in index
        ]
        if without:
            raise ValueError(f"rod bank {name}: no rodded composition at {without}")
        banks.append(
            pi.RodBank(
                name=name,
                assembly_positions=positions,
                step_length_cm=STEP_LENGTH_CM,
                tip_elevation_at_step_zero_cm=tip,
                maximum_step=WITHDRAWN,
                zone_length_cm=(lower, upper),
                rodded_composition=rodded,
            )
        )
    return tuple(banks)


def _thermal_hydraulics(fuel: NDArray[np.bool_], pitch_cm: float) -> pi.ThermalHydraulics:
    """193 channels over the heated layers, the grids over the fuel, and the bypass."""
    above_fuel_bottom_m, losses = beavrs.heated_grids_between(FUEL_BOTTOM_CM, FUEL_TOP_CM)
    grids_m = tuple(pitch_cm / 100.0 + z for z in above_fuel_bottom_m)
    pitch_m = pitch_cm / 100.0
    outline_faces = sum(int(np.count_nonzero(np.diff(fuel, axis=axis))) for axis in (0, 1))
    outline_m = outline_faces * pitch_m
    core_m2 = int(fuel.sum()) * pitch_m**2
    barrel_m2 = math.pi * BARREL_INNER_RADIUS_M**2
    return replace(
        beavrs.thermal_hydraulics_of(fuel, HEATED_LAYERS, grids_m, losses),
        first_heated_layer=1,
        last_heated_layer=HEATED_LAYERS,
        bypass_flow_area_m2=barrel_m2 - core_m2 - outline_m * BAFFLE_WIDTH_M,
        bypass_wetted_perimeter_m=outline_m + 2.0 * math.pi * BARREL_INNER_RADIUS_M,
    )


def reactor(library: Path, nodes_per_assembly: int = 1) -> pi.ReactorDocument:
    """The BEAVRS core with reflectors and rod banks on the nodal library `library`, with each
    assembly node divided into `nodes_per_assembly` x `nodes_per_assembly` solve nodes (§3)."""
    pitch_cm = lattice.assembly_pitch_cm(library)
    heights_cm = layer_heights_cm(pitch_cm)
    fuel = fuel_map()
    template = beavrs.core_lattice_template()
    inner = lattice.assembly_compositions(beavrs.fuel_mask(template), template)
    fuel_names = {(i + 1, j + 1): name for (i, j), name in inner.items()}
    reflectors = radial_reflectors(fuel)

    rodded = [f"{base}-{absorber}" for base in ("A16", "B24", "C31") for absorber in ("AIC", "B4C")]
    keys = [(lattice.LIBRARY_SET, name) for name in sorted({*fuel_names.values(), *rodded})]
    keys += [
        (REFLECTOR_SET, name)
        for name in sorted({*reflectors.values(), "REFLECTOR-BOTTOM", "REFLECTOR-TOP"})
    ]
    index = {key: n for n, key in enumerate(keys)}

    composition_map = np.full((len(heights_cm), MAP_SIZE, MAP_SIZE), -1, dtype=np.int64)
    for (i, j), name in reflectors.items():
        composition_map[:, j, i] = index[REFLECTOR_SET, name]
    for (i, j), name in fuel_names.items():
        composition_map[1:-1, j, i] = index[lattice.LIBRARY_SET, name]
        composition_map[0, j, i] = index[REFLECTOR_SET, "REFLECTOR-BOTTOM"]
        composition_map[-1, j, i] = index[REFLECTOR_SET, "REFLECTOR-TOP"]

    outer = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    return pi.ReactorDocument(
        reactor=pi.ReactorDescription(
            width_x_cm=(pitch_cm,) * MAP_SIZE,
            width_y_cm=(pitch_cm,) * MAP_SIZE,
            width_z_cm=heights_cm,
            composition_map=composition_map,
            x_minus=outer,
            x_plus=outer,
            y_minus=outer,
            y_plus=outer,
            z_minus=outer,
            z_plus=outer,
            exterior=outer,
            nodes_per_assembly=nodes_per_assembly,
        ),
        library=pi.LibraryBinding(
            library_file=library.resolve(),
            compositions=tuple(
                pi.InputComposition(library_set=name, library_composition=comp)
                for name, comp in keys
            ),
        ),
        thermal_hydraulics=_thermal_hydraulics(fuel, pitch_cm),
        rod_banks=_rod_banks(heights_cm, fuel_names, index),
    )


def _operating_state(case: CoreCase) -> pi.OperatingState:
    fixed = case.fixed_state
    if fixed is None:
        return pi.OperatingState(
            thermal_power_w=case.thermal_power_w,
            boron_ppm=case.boron_ppm,
            system_pressure_pa=beavrs.SYSTEM_PRESSURE_PSIA * beavrs.PSI_TO_PA,
            inlet_temperature_k=beavrs.fahrenheit_to_kelvin(case.inlet_temperature_f),
            core_flow_kg_s=CORE_FLOW_KG_S,
        )
    state = pi.OperatingState(
        thermal_power_w=case.thermal_power_w,
        boron_ppm=case.boron_ppm,
        doppler_temperature_k=fixed.doppler_temperature_k,
        moderator_temperature_k=fixed.moderator_temperature_k,
        moderator_density_kg_m3=fixed.moderator_density_kg_m3,
    )
    if isinstance(fixed, NodeFields):
        return replace(
            state,
            xenon_density_cm3=fixed.xenon_density_cm3,
            samarium_density_cm3=fixed.samarium_density_cm3,
        )
    return state


def _poison_option(case: CoreCase) -> pi.PoisonOption:
    if case.equilibrium_poisons:
        return pi.PoisonOption.EQUILIBRIUM
    fixed = case.fixed_state
    if isinstance(fixed, NodeFields) and fixed.xenon_density_cm3 is not None:
        return pi.PoisonOption.INPUT
    return pi.PoisonOption.NONE


def _for_low_flow(core: pi.ReactorDocument) -> pi.ReactorDocument:
    """The core without its own bypass, with the pitch of its rods."""
    hydraulics = core.thermal_hydraulics
    assert hydraulics is not None
    return replace(
        core,
        thermal_hydraulics=replace(
            hydraulics,
            bypass_fraction=0.0,
            bypass_flow_area_m2=None,
            bypass_wetted_perimeter_m=None,
            assembly_types=tuple(
                replace(assembly, rod_pitch_m=beavrs.ROD_PITCH_M)
                for assembly in hydraulics.assembly_types
            ),
        ),
    )


def _plant(case: CoreCase, core: pi.ReactorDocument) -> loop.Plant | None:
    if case.plant is None:
        return None
    plant = zion_plant.plant(
        pi.heated_length_m(core),
        merged=case.plant == "merged",
        mixing_width=case.mixing_width,
        sectors=case.plant_sectors,
        metal=case.plant_metal,
        pressurizer=case.plant_pressurizer,
        charging=case.plant_charging,
        secondary=case.plant_secondary,
        full_at_k=case.plant_full_at_k,
    )
    hydraulics = core.thermal_hydraulics
    if case.plant_low_flow:
        assert hydraulics is not None
        assert hydraulics.bypass_flow_area_m2 is not None
        plant = residual_heat.with_bypass_pipe(
            plant,
            pi.heated_length_m(core),
            residual_heat.BypassPipe(
                flow_kg_s=beavrs.BYPASS_FRACTION * CORE_FLOW_KG_S,
                flow_area_m2=hydraulics.bypass_flow_area_m2,
                drop_pa=BYPASS_DROP_PA,
                density_kg_m3=BYPASS_DENSITY_KG_M3,
            ),
        )
    return residual_heat.with_residual_heat_removal(plant, case.plant_trains)


def problem(library: Path, case: CoreCase) -> pi.ProblemInput:
    """The problem input of `case` on `library`. Raises ValueError for an unknown rod bank."""
    unknown = sorted(set(case.bank_steps) - set(BANKS))
    if unknown:
        raise ValueError(f"unknown rod bank {', '.join(unknown)}; the banks are {', '.join(BANKS)}")
    schedules = None
    if case.transient is not None:
        order: list[str] = list(BANKS)
        schedules = pi.Schedules(
            rod_banks={order.index(name): table for name, table in case.bank_schedules.items()}
        )
    core = reactor(library, case.nodes_per_assembly)
    plant = _plant(case, core)
    state = _operating_state(case)
    if case.plant_low_flow:
        core = _for_low_flow(core)
        assert state.core_flow_kg_s is not None
        through_core = (1.0 - beavrs.BYPASS_FRACTION) * state.core_flow_kg_s
        state = replace(state, core_flow_kg_s=through_core)
    return pi.ProblemInput(
        reactor=core,
        plant=None if plant is None else pi.PlantDocument(plant),
        operating_state=pi.OperatingStateDocument(operating_state=state),
        control_signals=pi.ControlSignalsDocument(
            rod_bank_position=tuple(case.bank_steps.get(name, WITHDRAWN) for name in BANKS),
            pumps_at_rest=case.pumps_at_rest,
            schedules=schedules,
        ),
        settings=pi.SettingsDocument(
            solver_options=pi.SolverOptions(kernel=case.kernel),
            coupling_options=pi.CouplingOptions(
                feedback=case.fixed_state is None,
                friction_coefficient=beavrs.FRICTION_COEFFICIENT,
                friction_exponent=beavrs.FRICTION_EXPONENT,
                power_relaxation=beavrs.POWER_RELAXATION,
            ),
            critical_boron_options=pi.CriticalBoronOptions(
                critical_boron_search=case.critical_boron,
                target_eigenvalue=case.target_eigenvalue,
            ),
            allow_table_clamps=case.allow_table_clamps,
            xenon_samarium=_poison_option(case),
            transient=case.transient,
        ),
    )


def write_case(output_dir: Path, library: Path, case: CoreCase) -> Path:
    """Write the problem input of `case` into `output_dir`; return its path."""
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / beavrs.PROBLEM_FILE
    pi.write_problem_input(problem(library, case), path)
    return path


def _bank_step(text: str) -> tuple[str, float]:
    name, separator, step = text.partition("=")
    if not separator:
        raise argparse.ArgumentTypeError(f"'{text}' is not NAME=STEP")
    return name, float(step)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.inputs.beavrs_core",
        description="Write the BEAVRS core with reflectors and rod banks as a problem input.",
    )
    parser.add_argument("--library", type=Path, required=True, help="nodal library file")
    parser.add_argument("--output-dir", type=Path, required=True)
    start = parser.add_mutually_exclusive_group(required=True)
    start.add_argument("--point", type=Point, choices=list(Point))
    start.add_argument(
        "--reference-transient",
        type=float,
        nargs="?",
        const=0.1,
        metavar="STEP_S",
        help="the reference transient, in steps of STEP_S (0.1); only --library and --output-dir "
        "act with it",
    )
    parser.add_argument(
        "--kernel", type=pi.KernelChoice, choices=list(pi.KernelChoice), default="hybrid"
    )
    parser.add_argument(
        "--bank",
        type=_bank_step,
        action="append",
        default=[],
        metavar="NAME=STEP",
        help="steps withdrawn of a rod bank, 0 to 228, repeatable; others keep the point's",
    )
    parser.add_argument("--boron", type=float, metavar="PPM", help="the start of the search")
    parser.add_argument("--fixed-boron", action="store_true", help="no critical boron search")
    parser.add_argument("--target-eigenvalue", type=float, help="k_target of the search")
    parser.add_argument(
        "--nodes-per-assembly",
        type=int,
        default=1,
        help="solve nodes per side of each assembly node, 1 to 8 (§3)",
    )
    parser.add_argument("--inlet-temperature-f", type=float, metavar="T")
    parser.add_argument(
        "--plant",
        choices=("four_loops", "merged"),
        help="the generic four-loop plant around the core, or its loops merged into one",
    )
    parser.add_argument(
        "--mixing-width",
        type=float,
        default=zion_plant.MIXING_WIDTH,
        help="with --plant: blurs the borders between the loops' sectors, over the core radius",
    )
    parser.add_argument(
        "--no-sectors", action="store_true", help="with --plant: the plena mix perfectly"
    )
    parser.add_argument(
        "--no-metal", action="store_true", help="with --plant: the metal stores no heat"
    )
    parser.add_argument(
        "--no-pressurizer", action="store_true", help="with --plant: the pressure is imposed"
    )
    parser.add_argument(
        "--no-charging", action="store_true", help="with --plant: no charging, seal water, letdown"
    )
    parser.add_argument(
        "--secondary", action="store_true", help="with --plant: secondary sides, steam demand"
    )
    args = parser.parse_args(argv)
    if args.reference_transient is not None:
        print(
            write_case(args.output_dir, args.library, reference_transient(args.reference_transient))
        )
        return 0
    case = POINTS[args.point]
    case = replace(
        case,
        kernel=args.kernel,
        nodes_per_assembly=args.nodes_per_assembly,
        bank_steps={**case.bank_steps, **dict(args.bank)},
        boron_ppm=case.boron_ppm if args.boron is None else args.boron,
        critical_boron=case.critical_boron and not args.fixed_boron,
        target_eigenvalue=args.target_eigenvalue,
        plant=args.plant,
        mixing_width=args.mixing_width,
        plant_sectors=not args.no_sectors,
        plant_metal=not args.no_metal,
        plant_pressurizer=not args.no_pressurizer,
        plant_charging=not args.no_charging,
        plant_secondary=args.secondary,
        inlet_temperature_f=(
            case.inlet_temperature_f
            if args.inlet_temperature_f is None
            else args.inlet_temperature_f
        ),
    )
    try:
        print(write_case(args.output_dir, args.library, case))
    except ValueError as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
