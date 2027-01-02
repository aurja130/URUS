# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The second core and the verification core as coupled problem inputs (milestone 2 plan §3 2.4).

Both cores are written with `problem_input.py` against the second-core library
(`external/BEAVRS_minimal/second_core_library.hdf5`, nodal library format 2, composition set
`second_core`), with the input compositions `A16`, `B24`, `C31` and `reflector` in that order,
then `A16-AIC` and `A16-B4C` for the rod banks. Both run the steady coupled solve (`feedback` 1,
TM §18.2). The verification core is a 5 x 5 x 6 test at the verification tolerances; the second
core is an 11 x 11 x 14 core at the production tolerances, whose middle axial zone holds the
radial loading. The second core and the second core at the verification tolerances carry the rod
banks of milestone 2.5 (ROD_BANKS), withdrawn unless `--bank-position` moves them;
`second_core_rodded_map` is the second core with A16-AIC at the AIC positions and no banks.
`verification_core_rod_bank` is the verification core with the rod bank CTR at its centre, and
`verification_core_rodded_map` the same core with A16-AIC at its centre in the heated layers.

CLI: `python3 -m tools.inputs.second_core <case> <output_dir> --library <file>
[--kernel hybrid|finite_difference] [--nodal-update-period N] [--power-relaxation OMEGA]
[--initial-power-shape flat|cosine] [--thermal-power-w P] [--no-bypass]
[--bank-position NAME=STEP]... [--no-rod-banks] [--boron PPM] [--critical-boron]
[--target-eigenvalue K] [--xenon-samarium none|equilibrium] [--plant]
[--transient END_S STEP_S [--transient-feedback] [--bank-schedule NAME=S:STEP,...]...
[--boron-schedule S:PPM,...] [--power-schedule S:FRACTION,...]]`
writes `<output_dir>/problem.h5`, prints its path and exits 0. Options left out keep the case's
values. `--transient` makes the case a transient with physical delayed fractions (this library has
no effective ones), without `--transient-feedback` at `feedback` 0 and the node states TRANSIENT_*.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Final

import numpy as np
from numpy.typing import NDArray

from tools.inputs import problem_input as pi
from tools.inputs import residual_heat, second_plant

type Position = tuple[int, int]  # (i, j): x and y index, zero-based (contract §1)

PROBLEM_FILE: Final = "problem.h5"
COMPOSITION_SET: Final = "second_core"
# Input compositions, in the order of the library's set: the map values 0 to 5 index them.
# The rodded compositions A16-AIC and A16-B4C are bound only by the cases with rods or rodded maps.
INPUT_COMPOSITIONS: Final = ("A16", "B24", "C31", "reflector", "A16-AIC", "A16-B4C")
VERIFICATION_COMPOSITIONS: Final = INPUT_COMPOSITIONS[:4]
A16: Final = 0
B24: Final = 1
C31: Final = 2
REFLECTOR: Final = 3
A16_AIC: Final = 4
A16_B4C: Final = 5
EXCLUDED: Final = -1  # composition map value of an excluded position (contract §3)


# Rod banks of milestone 2.5 (contract §6a) on the 11 x 11 map of the second core: the steps and
# the tip of every bank are [OURS] values of this core; zone 0 is the lowest (the tip).
ROD_STEP_CM: Final = 1.5
ROD_TIP_AT_STEP_ZERO_CM: Final = 20.0
ROD_MAXIMUM_STEP: Final = 200.0  # steps: the tip is withdrawn to 320 cm
ROD_UNCHANGED: Final = -1  # rodded composition of a zone that leaves an input composition as is
ROD_FLUX_WEIGHT: Final = (1.0, 1.0)  # [OURS] alpha of groups 1 and 2 in every zone
# Zero-based (i, j) of the AIC rods.
_AIC_POSITIONS: Final = ((5, 5), (5, 3), (3, 5), (7, 5), (5, 7))


def _rodded_row(composition: int) -> tuple[int, ...]:
    """The rodded row of one zone: `composition` replaces A16 (index 0), the rest are unchanged."""
    return (composition, *(ROD_UNCHANGED,) * (len(INPUT_COMPOSITIONS) - 1))


def _rod_bank(
    name: str,
    positions: tuple[Position, ...],
    zone_length_cm: tuple[float, ...],
    zone_compositions: tuple[int, ...],
) -> pi.RodBank:
    """A rod bank at `positions`, one zone per entry of `zone_compositions`, zone 0 the tip."""
    return pi.RodBank(
        name=name,
        assembly_positions=positions,
        step_length_cm=ROD_STEP_CM,
        tip_elevation_at_step_zero_cm=ROD_TIP_AT_STEP_ZERO_CM,
        maximum_step=ROD_MAXIMUM_STEP,
        zone_length_cm=zone_length_cm,
        rodded_composition=tuple(_rodded_row(composition) for composition in zone_compositions),
        flux_weighting_factor=(ROD_FLUX_WEIGHT,) * len(zone_compositions),
    )


ROD_BANKS: Final = (
    _rod_bank("AIC", _AIC_POSITIONS, (340.0,), (A16_AIC,)),
    _rod_bank("B4C", ((3, 3), (3, 7), (7, 3), (7, 7)), (20.0, 320.0), (A16_AIC, A16_B4C)),
)

# The verification core's rod bank CTR (contract §6a, as ROD_BANKS): one bank at the centre
# (2, 2), where A16 is in every heated layer (VERIFICATION_LOADING). Its tip at step 0 is 20 cm,
# the bottom of heated layer 1; its one zone, 340 cm long, covers heated layers 1 to 4 at step 0.
# Layers 0 and 5 are reflector at the centre, which the rodded row leaves unchanged.
VERIFICATION_CENTRE: Final = (2, 2)
VERIFICATION_ROD_BANKS: Final = (_rod_bank("CTR", (VERIFICATION_CENTRE,), (340.0,), (A16_AIC,)),)

# BEAVRS specification (rev. 2.0.2), Section 2: fuel assembly parameters, Table 2 (lattice pitch
# 21.50364 cm, 264 fuel rods, 24 guide tube and 1 instrument tube positions).
PITCH_CM: Final = 21.50364
FUEL_ROD_COUNT: Final = 264
GUIDE_TUBE_COUNT: Final = 25
# BEAVRS specification: pellet radius 0.39218 cm (Figure 23, fuel pincell arrow 1), cladding inner
# radius 0.40005 cm (Source 9), cladding outer radius 0.45720 cm (Source 10). The guide tube outer
# radius 0.60198 cm is BEAVRS specification Table 14 (guide tube outer radius).
PELLET_RADIUS_M: Final = 0.0039218
CLAD_INNER_RADIUS_M: Final = 0.0040005
CLAD_OUTER_RADIUS_M: Final = 0.0045720
GUIDE_TUBE_OUTER_RADIUS_M: Final = 0.0060198
# [OURS]: one density for all three fuels (1.6 %, 2.4 %, 3.1 %: 10313.41, 10297.48, 10301.66
# kg m^-3, BEAVRS specification Tables 4-6); this is the 2.4 % value.
FUEL_DENSITY_KG_M3: Final = 10297.48
# Gas gap: the radial gap between pellet and cladding, filled with pure helium.
GAP_WIDTH_M: Final = CLAD_INNER_RADIUS_M - PELLET_RADIUS_M
HELIUM_ONLY: Final = (1.0, 0.0, 0.0, 0.0, 0.0)  # helium, argon, nitrogen, xenon, krypton
FUEL_EMISSIVITY: Final = 0.8  # [OURS]
CLAD_EMISSIVITY: Final = 0.8  # [OURS]
INLET_LOSS_COEFFICIENT: Final = 1.5  # [OURS]: typical 17 x 17 value
OUTLET_LOSS_COEFFICIENT: Final = 1.0  # [OURS]: typical 17 x 17 value
GRID_LOSS_COEFFICIENT: Final = 0.9  # [OURS]: per grid, typical 17 x 17 value

BYPASS_FRACTION: Final = 0.06  # [OURS]: 6 % of the core flow goes into the bypass
# [OURS]: the total coolant area and wetted perimeter of the reflector ring, per position.
BYPASS_AREA_PER_POSITION_M2: Final = 0.02
BYPASS_PERIMETER_PER_POSITION_M: Final = 0.3

SYSTEM_PRESSURE_PA: Final = 15.5e6
INLET_TEMPERATURE_K: Final = 565.0
BORON_PPM: Final = 1000.0  # inside the boron axis [0, 2500] ppm


# The tolerance sets of milestone 2 plan §2.1 (contract §8 defaults and the verification values).
@dataclass(frozen=True)
class Tolerances:
    """The solver and coupling tolerances of a case."""

    eigenvalue: float
    fission_source_l2: float
    fission_source_linf: float
    field: float
    fuel_rod: float
    channel: float
    boron: float


PRODUCTION_TOLERANCES: Final = Tolerances(
    eigenvalue=5e-6,
    fission_source_l2=5e-5,
    fission_source_linf=5e-4,
    field=5e-4,
    fuel_rod=1e-3,
    channel=1e-10,
    boron=0.05,
)
VERIFICATION_TOLERANCES: Final = Tolerances(
    eigenvalue=1e-12,
    fission_source_l2=1e-11,
    fission_source_linf=1e-10,
    field=1e-10,
    fuel_rod=1e-9,
    channel=1e-12,
    boron=1e-8,
)

# The node states of a transient without feedback [OURS]: near the core averages at power.
TRANSIENT_DOPPLER_K: Final = 850.0
TRANSIENT_DENSITY_KG_M3: Final = 720.0
TRANSIENT_MODERATOR_K: Final = 578.0

VERIFICATION_SIZE: Final = 5
VERIFICATION_LOADING: Final[Mapping[Position, int]] = {
    (2, 2): A16,
    (2, 1): B24,
    (1, 2): B24,
    (3, 2): B24,
    (2, 3): B24,
    (1, 1): C31,
    (3, 1): C31,
    (1, 3): C31,
    (3, 3): C31,
}
# Heated layers of 25, 35, 30, 30 cm: non-uniform, and no thicker than 35 cm. A 45 cm layer
# among 30 cm ones makes the nodal iteration of the feedback-off problem diverge on this core
# (fission source not positive), a 40 cm one needs 788 outer iterations.
VERIFICATION_LAYER_CM: Final = (20.0, 25.0, 35.0, 30.0, 30.0, 20.0)
VERIFICATION_HEATED: Final = (1, 4)
VERIFICATION_GRIDS_M: Final = (0.20, 0.60, 1.00)  # above the bottom of the heated length
VERIFICATION_POWER_W: Final = 4.8e7
VERIFICATION_FLOW_KG_S: Final = 630.0

SECOND_CORE_SIZE: Final = 11
# Layers 0 to 13: bottom reflector, zone 1 (layers 1 to 3), zone 2 (4 to 9), zone 3 (10 to 12),
# top reflector. Heated length 300 cm.
SECOND_CORE_LAYER_CM: Final = (20.0,) * 4 + (30.0,) * 6 + (20.0,) * 4
SECOND_CORE_HEATED: Final = (1, 12)
SECOND_CORE_GRIDS_M: Final = (0.15, 0.75, 1.35, 1.95, 2.55)  # above the heated bottom
SECOND_CORE_POWER_W: Final = 8.5e8
SECOND_CORE_FLOW_KG_S: Final = 5000.0

_STEPS_4: Final = ((-1, 0), (1, 0), (0, -1), (0, 1))
_STEPS_8: Final = (*_STEPS_4, (-1, -1), (-1, 1), (1, -1), (1, 1))


@dataclass(frozen=True)
class Overrides:
    """The command-line options: None keeps the case's own value."""

    kernel: pi.KernelChoice | None = None
    adjoint: bool = False
    nodal_update_period: int | None = None
    power_relaxation: float | None = None
    initial_power_shape: pi.InitialPowerShape | None = None
    thermal_power_w: float | None = None
    no_bypass: bool = False
    critical_boron: bool = False
    target_eigenvalue: float | None = None
    boron_ppm: float | None = None
    # bank name -> step
    bank_positions: Mapping[str, float] = field(default_factory=dict[str, float])
    no_rod_banks: bool = False
    cusping_correction: bool = False  # in the place of the weights of the banks
    # the poison option; none (the default) is not written
    xenon_samarium: pi.PoisonOption = pi.PoisonOption.NONE


NO_OVERRIDES: Final = Overrides()


@dataclass(frozen=True)
class TransientCase:
    """The transient of `--transient`: its end, its largest step and its schedules."""

    end_s: float
    step_s: float
    bank_schedules: Mapping[str, pi.KnobTable] = field(default_factory=dict[str, pi.KnobTable])
    boron_schedule: pi.KnobTable | None = None
    power_schedule: pi.KnobTable | None = None  # with moving xenon, whose power boron holds
    # With a plant (contract §9).
    heat_load_schedule: pi.KnobTable | None = None
    flow_schedule: pi.KnobTable | None = None
    pressure_schedule: pi.KnobTable | None = None
    pumps: Mapping[str, pi.PumpSchedule] = field(default_factory=dict[str, pi.PumpSchedule])
    heaters_schedule: pi.KnobTable | None = None  # of the pressurizer, as the next two
    spray_schedule: pi.KnobTable | None = None
    relief_valves_schedule: pi.KnobTable | None = None
    charging_schedule: pi.KnobTable | None = None  # kg/s, with charging, as the next one
    charged_boron_schedule: pi.KnobTable | None = None  # ppm
    auxiliary_spray_schedule: pi.KnobTable | None = None  # of the charging flow
    letdown_schedule: pi.KnobTable | None = None  # kg/s
    letdown_pressure_schedule: pi.KnobTable | None = None  # Pa, held, as the next one
    letdown_water_schedule: pi.KnobTable | None = None  # m^3 in the pressurizer
    # With secondary sides; the demand leaves that of the start at `steam_demand_hold_s`.
    steam_demand_schedule: pi.KnobTable | None = None
    steam_demand_hold_s: float | None = None
    steam_valves: Mapping[str, pi.KnobTable] = field(default_factory=dict[str, pi.KnobTable])
    feedback: bool = False


@dataclass(frozen=True)
class CaseDocuments:
    """The documents of one case, before they are assembled into a problem input."""

    reactor: pi.ReactorDocument
    state: pi.OperatingState
    settings: pi.SettingsDocument
    control_signals: pi.ControlSignalsDocument | None = None


type CaseBuilder = Callable[[Path, Overrides], CaseDocuments]


def _pick[T](override: T | None, default: T) -> T:
    return default if override is None else override


def _around(position: Position, size: int, steps: Sequence[Position]) -> list[Position]:
    """The in-map positions at the offsets `steps` from `position`."""
    i, j = position
    return [(i + di, j + dj) for di, dj in steps if 0 <= i + di < size and 0 <= j + dj < size]


def _second_core_fuel() -> frozenset[Position]:
    """The 9 x 9 block i, j in 1..9 minus the corner and its two edge neighbours at each corner."""
    last = SECOND_CORE_SIZE - 1
    removed = {
        (x, y) for i, j in ((1, 1), (2, 1), (1, 2)) for x in (i, last - i) for y in (j, last - j)
    }
    return frozenset(
        (i, j) for i in range(1, last) for j in range(1, last) if (i, j) not in removed
    )


def _ring(fuel: frozenset[Position], size: int) -> frozenset[Position]:
    """The non-fuel positions with a fuel position among their 8 neighbours: the reflector."""
    positions = [(i, j) for i in range(size) for j in range(size)]
    return frozenset(
        p for p in positions if p not in fuel and any(q in fuel for q in _around(p, size, _STEPS_8))
    )


def _grid(size: int, loading: Mapping[Position, int], default: int) -> NDArray[np.int64]:
    """The [y][x] map of `size` x `size` positions: `loading` where given, `default` elsewhere."""
    radial = np.full((size, size), default, dtype=np.int64)
    for (i, j), composition in loading.items():
        radial[j, i] = composition
    return radial


def _second_core_radial() -> NDArray[np.int64]:
    """The radial loading [y][x]: fuel, reflector ring, and excluded elsewhere.

    A fuel position with a non-fuel 4-neighbour is C31 (the rodded and fresh edge); the rest are a
    checkerboard, A16 where i + j is even and B24 where it is odd, mirror symmetric in x and y.
    """
    fuel = _second_core_fuel()
    loading: dict[Position, int] = {p: REFLECTOR for p in _ring(fuel, SECOND_CORE_SIZE)}
    for i, j in fuel:
        if any(q not in fuel for q in _around((i, j), SECOND_CORE_SIZE, _STEPS_4)):
            loading[(i, j)] = C31
        else:
            loading[(i, j)] = A16 if (i + j) % 2 == 0 else B24
    return _grid(SECOND_CORE_SIZE, loading, EXCLUDED)


def _verification_radial() -> NDArray[np.int64]:
    """The 3 x 3 loading of the 5 x 5 verification core, the ring of 16 positions reflector."""
    size = VERIFICATION_SIZE
    loading = {(i, j): REFLECTOR for i in range(size) for j in range(size)}
    loading.update(VERIFICATION_LOADING)
    return _grid(size, loading, EXCLUDED)


def _fuel_mask(radial: NDArray[np.int64]) -> NDArray[np.bool_]:
    return np.isin(radial, (A16, B24, C31))


def _reflector_layer(radial: NDArray[np.int64]) -> NDArray[np.int64]:
    """An axial reflector layer: reflector at every non-excluded position."""
    return np.where(radial == EXCLUDED, EXCLUDED, REFLECTOR).astype(np.int64)


def _a16_layer(radial: NDArray[np.int64]) -> NDArray[np.int64]:
    """A low-enrichment axial zone: A16 at every fuel position, reflector elsewhere. [OURS]"""
    return np.where(_fuel_mask(radial), A16, _reflector_layer(radial)).astype(np.int64)


def _channel_map(radial: NDArray[np.int64]) -> NDArray[np.int64]:
    """One channel, of assembly type 0, at every fuel position; -1 (no channel) elsewhere."""
    return np.where(_fuel_mask(radial), 0, -1).astype(np.int64)


def _thermal(
    radial: NDArray[np.int64],
    layer_cm: Sequence[float],
    heated: tuple[int, int],
    grids_above_heated_m: Sequence[float],
    options: Overrides,
) -> pi.ThermalHydraulics:
    """The thermal-hydraulic description; grid elevations are measured from the z_minus face."""
    first, last = heated
    bottom_m = sum(layer_cm[:first]) / 100.0
    grids = tuple(bottom_m + grid for grid in grids_above_heated_m)
    ring_positions = int(np.count_nonzero(radial == REFLECTOR))
    if options.no_bypass:
        fraction, area, perimeter = 0.0, None, None
    else:
        fraction = BYPASS_FRACTION
        area = BYPASS_AREA_PER_POSITION_M2 * ring_positions
        perimeter = BYPASS_PERIMETER_PER_POSITION_M * ring_positions
    assembly = pi.AssemblyType(
        fuel_rod_count=FUEL_ROD_COUNT,
        guide_tube_count=GUIDE_TUBE_COUNT,
        guide_tube_outer_radius_m=GUIDE_TUBE_OUTER_RADIUS_M,
        pellet_radius_m=PELLET_RADIUS_M,
        clad_inner_radius_m=CLAD_INNER_RADIUS_M,
        clad_outer_radius_m=CLAD_OUTER_RADIUS_M,
        grid_elevation_m=grids,
        grid_loss_coefficient=(GRID_LOSS_COEFFICIENT,) * len(grids),
        inlet_loss_coefficient=INLET_LOSS_COEFFICIENT,
        outlet_loss_coefficient=OUTLET_LOSS_COEFFICIENT,
        fuel_conductivity_model=pi.FuelConductivityModel.FINK,
        fuel_density_kg_m3=FUEL_DENSITY_KG_M3,
        clad_conductivity_model=pi.CladConductivityModel.MATPRO,
        gap_model=pi.GapModel.GAS,
        gap_width_m=GAP_WIDTH_M,
        gap_gas_mole_fractions=HELIUM_ONLY,
        fuel_emissivity=FUEL_EMISSIVITY,
        clad_emissivity=CLAD_EMISSIVITY,
    )
    return pi.ThermalHydraulics(
        channel_map=_channel_map(radial),
        first_heated_layer=first,
        last_heated_layer=last,
        bypass_fraction=fraction,
        bypass_flow_area_m2=area,
        bypass_wetted_perimeter_m=perimeter,
        assembly_types=(assembly,),
    )


def _reactor(
    library: Path,
    radial: NDArray[np.int64],
    layers: Sequence[NDArray[np.int64]],
    layer_cm: Sequence[float],
    heated: tuple[int, int],
    grids_above_heated_m: Sequence[float],
    options: Overrides,
    input_names: Sequence[str],
) -> pi.ReactorDocument:
    """The reactor document: vacuum on every face and on the exterior, one assembly type."""
    size_y, size_x = radial.shape
    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    geometry = pi.ReactorDescription(
        width_x_cm=(PITCH_CM,) * size_x,
        width_y_cm=(PITCH_CM,) * size_y,
        width_z_cm=tuple(layer_cm),
        composition_map=np.stack(layers).astype(np.int64),  # [z][y][x]
        x_minus=vacuum,
        x_plus=vacuum,
        y_minus=vacuum,
        y_plus=vacuum,
        z_minus=vacuum,
        z_plus=vacuum,
        exterior=vacuum,
    )
    compositions = tuple(
        pi.InputComposition(library_set=COMPOSITION_SET, library_composition=name)
        for name in input_names
    )
    return pi.ReactorDocument(
        reactor=geometry,
        library=pi.LibraryBinding(library_file=library, compositions=compositions),
        thermal_hydraulics=_thermal(radial, layer_cm, heated, grids_above_heated_m, options),
    )


def _critical_boron(tolerances: Tolerances, options: Overrides) -> pi.CriticalBoronOptions:
    """The critical boron search of `--critical-boron`, at the case's boron tolerance. Without
    the flag the search is off and its options are not written."""
    if not options.critical_boron:
        return pi.CriticalBoronOptions()
    return pi.CriticalBoronOptions(
        critical_boron_search=True,
        target_eigenvalue=options.target_eigenvalue,
        boron_tolerance=tolerances.boron,
    )


def _poison(option: pi.PoisonOption) -> pi.PoisonOption | None:
    """The poison option as written: none, the default, is not written."""
    return None if option is pi.PoisonOption.NONE else option


def _settings(tolerances: Tolerances, options: Overrides) -> pi.SettingsDocument:
    """The coupled settings: the hybrid kernel and the initial power shape cosine by default."""
    return pi.SettingsDocument(
        solver_options=pi.SolverOptions(
            kernel=_pick(options.kernel, pi.KernelChoice.HYBRID),
            adjoint=True if options.adjoint else None,
            nodal_update_period=options.nodal_update_period,
            eigenvalue_tolerance=tolerances.eigenvalue,
            fission_source_l2_tolerance=tolerances.fission_source_l2,
            fission_source_linf_tolerance=tolerances.fission_source_linf,
        ),
        coupling_options=pi.CouplingOptions(
            feedback=True,
            field_tolerance=tolerances.field,
            fuel_rod_tolerance=tolerances.fuel_rod,
            channel_tolerance=tolerances.channel,
            initial_power_shape=_pick(options.initial_power_shape, pi.InitialPowerShape.COSINE),
            power_relaxation=options.power_relaxation,
        ),
        critical_boron_options=_critical_boron(tolerances, options),
        xenon_samarium=_poison(options.xenon_samarium),
    )


def _documents(
    library: Path,
    options: Overrides,
    *,
    radial: NDArray[np.int64],
    layers: Sequence[NDArray[np.int64]],
    layer_cm: Sequence[float],
    heated: tuple[int, int],
    grids_above_heated_m: Sequence[float],
    thermal_power_w: float,
    core_flow_kg_s: float,
    tolerances: Tolerances,
    input_names: Sequence[str],
) -> CaseDocuments:
    """The documents of a coupled core: the reactor, its operating state and its settings."""
    reactor = _reactor(
        library, radial, layers, layer_cm, heated, grids_above_heated_m, options, input_names
    )
    state = pi.OperatingState(
        thermal_power_w=_pick(options.thermal_power_w, thermal_power_w),
        boron_ppm=_pick(options.boron_ppm, BORON_PPM),
        system_pressure_pa=SYSTEM_PRESSURE_PA,
        inlet_temperature_k=INLET_TEMPERATURE_K,
        core_flow_kg_s=core_flow_kg_s,
    )
    return CaseDocuments(reactor, state, _settings(tolerances, options))


def _verification_core(
    library: Path,
    options: Overrides,
    *,
    input_names: Sequence[str] = VERIFICATION_COMPOSITIONS,
    aic_positions: Sequence[Position] = (),
) -> CaseDocuments:
    """The 5 x 5 x 6 verification core: heated layers 1 to 4, the 3 x 3 loading, the verification
    tolerances. A16-AIC is mapped at `aic_positions` in the heated layers (rodded map)."""
    radial = _verification_radial()
    reflector = _reflector_layer(radial)
    layers = [reflector, *([radial] * 4), reflector]
    layers = _with_aic_in_heated(layers, VERIFICATION_HEATED, aic_positions)
    return _documents(
        library,
        options,
        radial=radial,
        layers=layers,
        layer_cm=VERIFICATION_LAYER_CM,
        heated=VERIFICATION_HEATED,
        grids_above_heated_m=VERIFICATION_GRIDS_M,
        thermal_power_w=VERIFICATION_POWER_W,
        core_flow_kg_s=VERIFICATION_FLOW_KG_S,
        tolerances=VERIFICATION_TOLERANCES,
        input_names=input_names,
    )


def _with_aic(layer: NDArray[np.int64], positions: Sequence[Position]) -> NDArray[np.int64]:
    """A copy of an axial layer with A16-AIC at `positions` (rodded map)."""
    mapped = layer.copy()
    for i, j in positions:
        mapped[j, i] = A16_AIC  # [y][x]
    return mapped


def _with_aic_in_heated(
    layers: Sequence[NDArray[np.int64]], heated: tuple[int, int], positions: Sequence[Position]
) -> list[NDArray[np.int64]]:
    """The axial layers with A16-AIC at `positions` in the heated layers `heated`, both ends in."""
    heated_first, heated_last = heated
    return [
        _with_aic(layer, positions) if heated_first <= k <= heated_last else layer
        for k, layer in enumerate(layers)
    ]


def _with_rod_banks(
    documents: CaseDocuments, options: Overrides, banks: tuple[pi.RodBank, ...]
) -> CaseDocuments:
    """The documents with the rod `banks`, each at its step (withdrawn by default)."""
    if options.no_rod_banks:
        return documents
    if options.cusping_correction:
        banks = tuple(replace(bank, flux_weighting_factor=None) for bank in banks)
    steps = tuple(options.bank_positions.get(bank.name, bank.maximum_step) for bank in banks)
    return replace(
        documents,
        reactor=replace(documents.reactor, rod_banks=banks),
        control_signals=pi.ControlSignalsDocument(rod_bank_position=steps),
    )


def _second_core_with(
    library: Path,
    options: Overrides,
    tolerances: Tolerances,
    *,
    rodded_map: bool = False,
) -> CaseDocuments:
    """The 11 x 11 x 14 second core: A16 in zones 1 and 3, the radial loading in zone 2.

    The rod banks are added unless `rodded_map`, which maps A16-AIC at the AIC positions of the
    heated layers instead and carries no banks.
    """
    radial = _second_core_radial()
    reflector = _reflector_layer(radial)
    a16 = _a16_layer(radial)
    layers = [reflector, *([a16] * 3), *([radial] * 6), *([a16] * 3), reflector]
    if rodded_map:
        layers = _with_aic_in_heated(layers, SECOND_CORE_HEATED, _AIC_POSITIONS)
    documents = _documents(
        library,
        options,
        radial=radial,
        layers=layers,
        layer_cm=SECOND_CORE_LAYER_CM,
        heated=SECOND_CORE_HEATED,
        grids_above_heated_m=SECOND_CORE_GRIDS_M,
        thermal_power_w=SECOND_CORE_POWER_W,
        core_flow_kg_s=SECOND_CORE_FLOW_KG_S,
        tolerances=tolerances,
        input_names=INPUT_COMPOSITIONS,
    )
    return documents if rodded_map else _with_rod_banks(documents, options, ROD_BANKS)


def _second_core(library: Path, options: Overrides) -> CaseDocuments:
    """The second core at the production tolerances."""
    return _second_core_with(library, options, PRODUCTION_TOLERANCES)


def _second_core_verification(library: Path, options: Overrides) -> CaseDocuments:
    """The second core at the verification tolerances (the symmetry check)."""
    return _second_core_with(library, options, VERIFICATION_TOLERANCES)


def _second_core_rodded_map(library: Path, options: Overrides) -> CaseDocuments:
    """The second core with A16-AIC at the AIC positions of the heated layers, and no banks."""
    return _second_core_with(library, options, PRODUCTION_TOLERANCES, rodded_map=True)


def _verification_core_rod_bank(library: Path, options: Overrides) -> CaseDocuments:
    """The verification core with the rod bank CTR at its centre, withdrawn by default."""
    documents = _verification_core(library, options, input_names=INPUT_COMPOSITIONS)
    return _with_rod_banks(documents, options, VERIFICATION_ROD_BANKS)


def _verification_core_rodded_map(library: Path, options: Overrides) -> CaseDocuments:
    """The verification core with A16-AIC at its centre in the heated layers, and no banks."""
    return _verification_core(
        library, options, input_names=INPUT_COMPOSITIONS, aic_positions=(VERIFICATION_CENTRE,)
    )


def _missing_thermal_hydraulics(library: Path, options: Overrides) -> CaseDocuments:
    documents = _verification_core(library, options)
    return replace(documents, reactor=replace(documents.reactor, thermal_hydraulics=None))


def _invalid_coupling_option(library: Path, options: Overrides) -> CaseDocuments:
    documents = _verification_core(library, options)
    coupling = replace(documents.settings.coupling_options, field_tolerance=0.0)
    return replace(documents, settings=replace(documents.settings, coupling_options=coupling))


def _missing_core_flow(library: Path, options: Overrides) -> CaseDocuments:
    documents = _verification_core(library, options)
    return replace(documents, state=replace(documents.state, core_flow_kg_s=None))


CASES: Final[dict[str, CaseBuilder]] = {
    "verification_core": _verification_core,
    "verification_core_rod_bank": _verification_core_rod_bank,
    "verification_core_rodded_map": _verification_core_rodded_map,
    "second_core": _second_core,
    "second_core_rodded_map": _second_core_rodded_map,
    "second_core_verification": _second_core_verification,
    "missing_thermal_hydraulics": _missing_thermal_hydraulics,
    "invalid_coupling_option": _invalid_coupling_option,
    "missing_core_flow": _missing_core_flow,
}


def _as_transient(documents: CaseDocuments, transient: TransientCase) -> CaseDocuments:
    """The documents with the transient; without feedback, at the TRANSIENT_* node states.

    Fields are output at the end. Raises ValueError for a schedule of an unknown rod bank.
    """
    index = {bank.name: number for number, bank in enumerate(documents.reactor.rod_banks)}
    for name in transient.bank_schedules:
        if name not in index:
            raise ValueError(f"no rod bank {name!r}; known banks: {', '.join(index) or 'none'}")
    signals = documents.control_signals or pi.ControlSignalsDocument()
    settings = documents.settings
    state = documents.state
    if not transient.feedback:
        state = replace(
            state,
            doppler_temperature_k=TRANSIENT_DOPPLER_K,
            moderator_density_kg_m3=TRANSIENT_DENSITY_KG_M3,
            moderator_temperature_k=TRANSIENT_MODERATOR_K,
            system_pressure_pa=None,
            inlet_temperature_k=None,
            core_flow_kg_s=None,
        )
        settings = replace(settings, coupling_options=pi.CouplingOptions(feedback=False))
    return replace(
        documents,
        state=state,
        settings=replace(
            settings,
            transient=pi.TransientOptions(
                step_end_time_s=(transient.end_s,),
                step_size_s=(transient.step_s,),
                field_time_s=(transient.end_s,),
                xenon_samarium=(
                    pi.PoisonMotion.TRANSIENT if transient.power_schedule is not None else None
                ),
                delayed_fractions=pi.DelayedFractions.PHYSICAL,
            ),
        ),
        control_signals=replace(
            signals,
            schedules=pi.Schedules(
                rod_banks={index[name]: table for name, table in transient.bank_schedules.items()},
                boron_change=transient.boron_schedule,
                power_fraction=transient.power_schedule,
                heat_load_fraction=transient.heat_load_schedule,
                flow_fraction=transient.flow_schedule,
                pressure_change_pa=transient.pressure_schedule,
                pumps=dict(transient.pumps),
                pressurizer_heaters=transient.heaters_schedule,
                pressurizer_spray=transient.spray_schedule,
                pressurizer_relief_valves=transient.relief_valves_schedule,
                charging_flow_kg_s=transient.charging_schedule,
                charged_boron_ppm=transient.charged_boron_schedule,
                auxiliary_spray=transient.auxiliary_spray_schedule,
                letdown_flow_kg_s=transient.letdown_schedule,
                letdown_pressure_pa=transient.letdown_pressure_schedule,
                letdown_water_volume_m3=transient.letdown_water_schedule,
                steam_demand=(
                    None
                    if transient.steam_demand_schedule is None
                    else pi.SteamDemand(
                        transient.steam_demand_schedule, transient.steam_demand_hold_s
                    )
                ),
                steam_valves=dict(transient.steam_valves),
            ),
        ),
    )


def write_case(
    case_name: str,
    output_dir: Path,
    library: Path,
    options: Overrides = NO_OVERRIDES,
    transient: TransientCase | None = None,
    *,
    plant: bool = False,
    plant_sectors: bool = False,
    plant_metal: bool = False,
    plant_pressurizer: bool = False,
    plant_charging: bool = False,
    plant_secondary: bool = False,
    plant_full_at_k: float | None = None,
    plant_train: bool = False,
    pumps_at_rest: tuple[str, ...] = (),
) -> Path:
    """Write case `case_name` into `output_dir`; return the path of its problem input.

    The library path is written resolved (absolute). With `plant` the case has the two loops of
    `second_plant`, with sectors, walls, a pressurizer, charging, secondary sides and a train of
    residual heat removal, whose valve holds the temperature, on request;
    `pumps_at_rest` of its pumps stand still at the start.
    """
    if case_name not in CASES:
        known = ", ".join(sorted(CASES))
        raise ValueError(f"unknown case {case_name!r}; known cases: {known}")
    documents = CASES[case_name](library.resolve(), options)
    banks = {bank.name for bank in documents.reactor.rod_banks}
    if options.no_rod_banks and options.bank_positions:
        raise ValueError("--bank-position and --no-rod-banks cannot be combined")
    for name in options.bank_positions:
        if name not in banks:
            known = ", ".join(sorted(banks)) or "none"
            raise ValueError(f"case {case_name!r} has no rod bank {name!r}; known banks: {known}")
    if pumps_at_rest:
        signals = documents.control_signals or pi.ControlSignalsDocument()
        documents = replace(
            documents, control_signals=replace(signals, pumps_at_rest=pumps_at_rest)
        )
    if transient is not None:
        documents = _as_transient(documents, transient)
    output_dir.mkdir(parents=True, exist_ok=True)
    problem_path = output_dir / PROBLEM_FILE
    problem = pi.ProblemInput(
        reactor=documents.reactor,
        operating_state=pi.OperatingStateDocument(operating_state=documents.state),
        settings=documents.settings,
        control_signals=documents.control_signals,
        plant=(
            pi.PlantDocument(
                second_plant.plant(
                    pi.heated_length_m(documents.reactor),
                    sectors=plant_sectors,
                    metal=plant_metal,
                    core_metal=plant_metal and not options.no_bypass,
                    pressurizer=plant_pressurizer,
                    charging=plant_charging,
                    secondary=plant_secondary,
                    full_at_k=plant_full_at_k,
                )
            )
            if plant
            else None
        ),
    )
    if plant_train and problem.plant is not None:
        problem = replace(problem, plant=_with_train(problem.plant))
    pi.write_problem_input(problem, problem_path)
    return problem_path


def _with_train(document: pi.PlantDocument) -> pi.PlantDocument:
    """A tenth of Wolf Creek's train, from the hot leg of loop a to both cold legs [OURS]."""
    opening = 0.3
    train = residual_heat.Train(
        "hot_a",
        ("cold_a", "cold_b"),
        holds_temperature=True,
        opening=opening,
        bypass_opening=residual_heat.bypass_opening(opening),
        size=0.1,
    )
    return replace(
        document,
        plant=residual_heat.with_residual_heat_removal(document.plant, {"train": train}),
    )


def _bank_position(text: str) -> tuple[str, float]:
    """A `NAME=STEP` option value: the rod bank name and its step."""
    name, separator, step = text.partition("=")
    if not separator or not name:
        raise argparse.ArgumentTypeError(f"expected NAME=STEP, got {text!r}")
    try:
        value = float(step)
    except ValueError as error:
        raise argparse.ArgumentTypeError(f"expected NAME=STEP, got {text!r}") from error
    return name, value


def _schedule(text: str) -> pi.KnobTable:
    """An `S:VALUE,S:VALUE,...` option value: times in s and the knob's values."""
    try:
        points = [tuple(float(part) for part in point.split(":")) for point in text.split(",")]
        times, values = zip(*((time, value) for time, value in points), strict=True)
    except ValueError as error:
        raise argparse.ArgumentTypeError(f"expected S:VALUE,..., got {text!r}") from error
    return pi.KnobTable(time=times, value=values)


def _bank_schedule(text: str) -> tuple[str, pi.KnobTable]:
    """A `NAME=S:STEP,...` option value."""
    name, separator, points = text.partition("=")
    if not separator or not name:
        raise argparse.ArgumentTypeError(f"expected NAME=S:STEP,..., got {text!r}")
    return name, _schedule(points)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python3 -m tools.inputs.second_core",
        description="Write a second-core or verification-core problem input.",
    )
    parser.add_argument("case", choices=sorted(CASES))
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--library", type=Path, required=True, help="nodal library file")
    parser.add_argument(
        "--kernel",
        type=pi.KernelChoice,
        choices=(pi.KernelChoice.HYBRID, pi.KernelChoice.FINITE_DIFFERENCE),
    )
    parser.add_argument(
        "--adjoint",
        action="store_true",
        help="solve the adjoint flux, and with a transient write its reactivity edits",
    )
    parser.add_argument("--nodal-update-period", type=int)
    parser.add_argument("--power-relaxation", type=float)
    parser.add_argument(
        "--initial-power-shape",
        type=pi.InitialPowerShape,
        choices=(pi.InitialPowerShape.FLAT, pi.InitialPowerShape.COSINE),
    )
    parser.add_argument("--thermal-power-w", type=float)
    parser.add_argument("--no-bypass", action="store_true")
    parser.add_argument(
        "--bank-position",
        action="append",
        type=_bank_position,
        metavar="NAME=STEP",
        help="position of a rod bank in steps, repeatable; the banks are withdrawn by default",
    )
    parser.add_argument("--no-rod-banks", action="store_true")
    parser.add_argument(
        "--cusping-correction",
        action="store_true",
        help="the weights of a node with a rod tip from the flux around it",
    )
    parser.add_argument(
        "--critical-boron",
        action="store_true",
        help="search the boron that makes k_eff the target; the case's boron is the start",
    )
    parser.add_argument("--boron", type=float, metavar="PPM", help="the case's boron in ppm")
    parser.add_argument("--target-eigenvalue", type=float, help="k_target of the search")
    parser.add_argument(
        "--xenon-samarium",
        type=pi.PoisonOption,
        choices=(pi.PoisonOption.NONE, pi.PoisonOption.EQUILIBRIUM),
        default=pi.PoisonOption.NONE,
        help="poison option: none (default) or equilibrium xenon and samarium (TM §10)",
    )
    parser.add_argument(
        "--transient",
        nargs=2,
        type=float,
        metavar=("END_S", "STEP_S"),
        help="a transient to END_S in steps of at most STEP_S",
    )
    parser.add_argument(
        "--transient-feedback",
        action="store_true",
        help="keep the feedback of the case in the transient",
    )
    parser.add_argument(
        "--bank-schedule",
        action="append",
        default=[],
        type=_bank_schedule,
        metavar="NAME=S:STEP,...",
        help="positions of a rod bank over time, repeatable; the first is its --bank-position",
    )
    parser.add_argument(
        "--power-schedule",
        type=_schedule,
        metavar="S:FRACTION,...",
        help="moving xenon with the power, as a fraction of the start's, held by boron",
    )
    parser.add_argument(
        "--boron-schedule",
        type=_schedule,
        metavar="S:PPM,...",
        help="change of the boron over time against the steady state, from 0",
    )
    for name, values, text in (
        ("heat-load", "FRACTION", "heat load of the steam generators, a fraction of the start's"),
        ("flow", "FRACTION", "core flow, a fraction of the start's"),
        ("pressure", "PA", "change of the system pressure, from 0"),
        ("heaters", "FRACTION", "heaters of the pressurizer by hand, of their capacity"),
        ("spray", "FRACTION", "spray of the pressurizer by hand, of its capacity, from 0"),
        ("relief-valves", "FRACTION", "relief valves by hand, of their capacity, from 0"),
        ("charging", "KG_S", "charging flow, from that of the plant"),
        ("charged-boron", "PPM", "boron of the charged water, from its first time on"),
        ("auxiliary-spray", "FRACTION", "part of the charging flow sprayed into the pressurizer"),
        ("letdown", "KG_S", "letdown by hand, from its first time on"),
        ("letdown-pressure", "PA", "pressure the letdown holds, from its first time on"),
        ("letdown-water", "M3", "water volume in the pressurizer it holds, from its first time on"),
        ("steam-demand", "FRACTION", "steam demand, of the full steam flow, from the start's"),
    ):
        parser.add_argument(
            f"--{name}-schedule",
            type=_schedule,
            metavar=f"S:{values},...",
            help=f"with --plant: {text}",
        )
    parser.add_argument(
        "--steam-demand-hold",
        type=float,
        metavar="S",
        help="with --steam-demand-schedule: until then the demand stays that of the start",
    )
    parser.add_argument(
        "--steam-valve",
        action="append",
        default=[],
        type=_bank_schedule,
        metavar="NAME=S:OPENING,...",
        help="with --plant-secondary: a steam valve by hand from its first time on, repeatable",
    )
    parser.add_argument(
        "--pump-speed",
        action="append",
        default=[],
        type=_bank_schedule,
        metavar="NAME=S:FRACTION,...",
        help="with --plant: speed of a pump, a fraction of the running pumps' at the start, "
        "repeatable",
    )
    parser.add_argument(
        "--pump-trip",
        action="append",
        default=[],
        type=_bank_position,
        metavar="NAME=S",
        help="with --plant: the time a pump loses its motor, repeatable",
    )
    parser.add_argument(
        "--pump-at-rest",
        action="append",
        default=[],
        metavar="NAME",
        help="with --plant: a pump that stands still at the start, repeatable",
    )
    parser.add_argument(
        "--plant", action="store_true", help="the made-up plant of two loops around the core"
    )
    parser.add_argument(
        "--plant-sectors",
        action="store_true",
        help="with --plant: the loops share the assemblies in sectors",
    )
    parser.add_argument(
        "--plant-metal", action="store_true", help="with --plant: walls of metal store heat"
    )
    parser.add_argument(
        "--plant-pressurizer",
        action="store_true",
        help="with --plant: a pressurizer in the place of the pressure boundary",
    )
    parser.add_argument(
        "--plant-charging",
        action="store_true",
        help="with --plant: charging, seal water and letdown",
    )
    parser.add_argument(
        "--plant-full-at",
        type=float,
        metavar="K",
        help="with --plant-pressurizer: it is full of water of this temperature",
    )
    parser.add_argument(
        "--plant-train",
        action="store_true",
        help="with --plant: a train of residual heat removal that holds the temperature",
    )
    parser.add_argument(
        "--plant-secondary",
        action="store_true",
        help="with --plant: secondary sides of the steam generators, steam demand",
    )
    args = parser.parse_args(argv)
    if args.target_eigenvalue is not None and not args.critical_boron:
        parser.error("--target-eigenvalue requires --critical-boron")
    if args.steam_demand_hold is not None and args.steam_demand_schedule is None:
        parser.error("--steam-demand-hold requires --steam-demand-schedule")
    if args.transient is None and (
        args.bank_schedule
        or args.boron_schedule is not None
        or args.power_schedule is not None
        or args.heat_load_schedule is not None
        or args.flow_schedule is not None
        or args.pressure_schedule is not None
        or args.heaters_schedule is not None
        or args.spray_schedule is not None
        or args.relief_valves_schedule is not None
        or args.charging_schedule is not None
        or args.charged_boron_schedule is not None
        or args.auxiliary_spray_schedule is not None
        or args.letdown_schedule is not None
        or args.letdown_pressure_schedule is not None
        or args.letdown_water_schedule is not None
        or args.steam_demand_schedule is not None
        or args.steam_demand_hold is not None
        or args.steam_valve
        or args.pump_speed
        or args.pump_trip
        or args.transient_feedback
    ):
        parser.error(
            "the schedules of the bank, the boron, the power, the heat load, the flow, the "
            "pressure, the pumps, the pressurizer and the charging, and --transient-feedback "
            "require --transient"
        )
    if {name for name, _ in args.pump_speed} & {name for name, _ in args.pump_trip}:
        parser.error("a pump takes --pump-speed or --pump-trip, not both")
    transient = None
    if args.transient is not None:
        transient = TransientCase(
            end_s=args.transient[0],
            step_s=args.transient[1],
            bank_schedules=dict(args.bank_schedule),
            boron_schedule=args.boron_schedule,
            power_schedule=args.power_schedule,
            heat_load_schedule=args.heat_load_schedule,
            flow_schedule=args.flow_schedule,
            pressure_schedule=args.pressure_schedule,
            pumps={
                **{name: pi.PumpSchedule(speed_fraction=table) for name, table in args.pump_speed},
                **{name: pi.PumpSchedule(trip_time_s=time) for name, time in args.pump_trip},
            },
            heaters_schedule=args.heaters_schedule,
            spray_schedule=args.spray_schedule,
            relief_valves_schedule=args.relief_valves_schedule,
            charging_schedule=args.charging_schedule,
            charged_boron_schedule=args.charged_boron_schedule,
            auxiliary_spray_schedule=args.auxiliary_spray_schedule,
            letdown_schedule=args.letdown_schedule,
            letdown_pressure_schedule=args.letdown_pressure_schedule,
            letdown_water_schedule=args.letdown_water_schedule,
            steam_demand_schedule=args.steam_demand_schedule,
            steam_demand_hold_s=args.steam_demand_hold,
            steam_valves=dict(args.steam_valve),
            feedback=args.transient_feedback,
        )
    options = Overrides(
        kernel=args.kernel,
        adjoint=args.adjoint,
        nodal_update_period=args.nodal_update_period,
        power_relaxation=args.power_relaxation,
        initial_power_shape=args.initial_power_shape,
        thermal_power_w=args.thermal_power_w,
        no_bypass=args.no_bypass,
        bank_positions=dict(args.bank_position or ()),
        no_rod_banks=args.no_rod_banks,
        cusping_correction=args.cusping_correction,
        critical_boron=args.critical_boron,
        target_eigenvalue=args.target_eigenvalue,
        boron_ppm=args.boron,
        xenon_samarium=args.xenon_samarium,
    )
    try:
        print(
            write_case(
                args.case,
                args.output_dir,
                args.library,
                options,
                transient,
                plant=args.plant,
                plant_sectors=args.plant_sectors,
                plant_metal=args.plant_metal,
                plant_pressurizer=args.plant_pressurizer,
                plant_charging=args.plant_charging,
                plant_secondary=args.plant_secondary,
                plant_train=args.plant_train,
                plant_full_at_k=args.plant_full_at,
                pumps_at_rest=tuple(args.pump_at_rest),
            )
        )
    except ValueError as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
