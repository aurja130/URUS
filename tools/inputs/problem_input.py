# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Problem input files, format version 3 (docs/contracts/problem_input.md).

A problem input holds up to five documents (`DocumentKind`): the reactor, the operating state,
the control signals, the settings and the plant. Each document is written in place in the problem
input, or in a document file of its own that the problem input links to, so that one reactor can
serve many operating states and settings.

- `write_problem_input` writes a whole problem input; `document_files` names the documents to
  write to their own files.
- `write_document` writes one document alone to a file, for linking from many problem inputs.
- `link_problem_input` writes a problem input that only links existing document files.
- `read_problem_input` reads either form, resolving links against the problem input's directory.

The writers do not validate: the engine (src/nts/io/problem.hpp) reads and checks every file
and is the authority. A member that is None is not written, so a document can be written in
any combination of members, including combinations the engine rejects.

Node-state fields, the composition map and the thermal-hydraulic arrays are NumPy arrays, so
`==` on `ProblemInput`, `ReactorDescription` or `ThermalHydraulics` is ambiguous. Compare those
fields with `numpy.testing`.
"""

from __future__ import annotations

import os
from collections.abc import Callable, Iterable, Mapping, Sequence
from contextlib import ExitStack
from dataclasses import dataclass, field, fields
from enum import StrEnum
from pathlib import Path
from typing import TYPE_CHECKING, ClassVar, Protocol, cast, runtime_checkable

import h5py
import numpy as np
from numpy.typing import NDArray

from tools.inputs import plant as loop

if TYPE_CHECKING:
    from _typeshed import DataclassInstance

FORMAT_VERSION = 3  # contract §2
OPERATING_STATE_SOURCE = "stated"  # contract §7

type NodeValue = float | NDArray[np.float64]


class DocumentKind(StrEnum):
    """The input documents, named by their members of the problem input root (contract §2)."""

    REACTOR = "reactor"
    OPERATING_STATE = "operating_state"
    CONTROL_SIGNALS = "control_signals"
    SETTINGS = "settings"
    PLANT = "plant"


class BoundaryKind(StrEnum):
    """Kind of a face condition (contract §4)."""

    REFLECTIVE = "reflective"
    VACUUM = "vacuum"
    ZERO_FLUX = "zero_flux"
    ALBEDO = "albedo"
    LIBRARY = "library"  # the albedo of each node's own composition in the library


class KernelChoice(StrEnum):
    """Nodal kernel of the solver options (contract §8)."""

    FINITE_DIFFERENCE = "finite_difference"
    NEM = "nem"
    ANM = "anm"
    HYBRID = "hybrid"


class TransverseLeakage(StrEnum):
    """Transverse leakage of the solver options (TM §5.2): quadratic, or flat (no shape)."""

    QUADRATIC = "quadratic"
    FLAT = "flat"


class WielandtShiftRule(StrEnum):
    """Eigenvalue shift rule of the solver options (TM §4.7): safeguarded (Eq. (4.12)) or parcs."""

    SAFEGUARDED = "safeguarded"
    PARCS = "parcs"


class InitialPowerShape(StrEnum):
    """Initial power shape of the coupling options (contract §8)."""

    COSINE = "cosine"
    FLAT = "flat"


class InletFlowSplit(StrEnum):
    """Split of the core inlet flow among the channels of the coupling options (contract §8)."""

    EQUAL_PRESSURE_DROP = "equal_pressure_drop"
    UNIFORM_MASS_FLUX = "uniform_mass_flux"


class FuelConductivityModel(StrEnum):
    """Fuel thermal conductivity model of an assembly type (contract §6)."""

    FINK = "fink"
    NEACRP = "neacrp"  # the NEACRP benchmark's own
    CONSTANT = "constant"


class CladConductivityModel(StrEnum):
    """Cladding thermal conductivity model of an assembly type (contract §6)."""

    MATPRO = "matpro"
    CONSTANT = "constant"


class GapModel(StrEnum):
    """Pellet-cladding gap model of an assembly type (contract §6)."""

    CONSTANT = "constant"
    GAS = "gas"


class PoisonMotion(StrEnum):
    """The densities of a transient (contract §8.1)."""

    FROZEN = "frozen"
    TRANSIENT = "transient"


class PowerControl(StrEnum):
    """What holds the power of a transient (contract §8.1)."""

    BORON = "boron"
    NONE = "none"


class PoisonOption(StrEnum):
    """The poison option of the settings (contract §8, TM §10.5)."""

    NONE = "none"
    EQUILIBRIUM = "equilibrium"
    INPUT = "input"


class CouplingSequence(StrEnum):
    """How a time step couples neutronics and coolant (contract §8.1)."""

    CONVERGED = "converged"
    PARCS = "parcs"


class DelayedFractions(StrEnum):
    """The delayed fractions of the transient (contract §8.1, TM §9.3)."""

    EFFECTIVE = "effective"
    PHYSICAL = "physical"


@dataclass(frozen=True)
class BoundaryCondition:
    """Condition of one face. `albedo` is (fast, thermal) and is written when set."""

    kind: BoundaryKind
    albedo: tuple[float, float] | None = None


@dataclass(frozen=True)
class ReactorDescription:
    """Geometry, composition map and face conditions (contract §3 and §4).

    `composition_map[k, j, i]` is the input composition at x index i, y index j and
    z index k, or -1 for an excluded position. `exterior` is required by the engine
    when the map excludes a position.
    """

    width_x_cm: tuple[float, ...]
    width_y_cm: tuple[float, ...]
    width_z_cm: tuple[float, ...]
    composition_map: NDArray[np.int64]
    x_minus: BoundaryCondition
    x_plus: BoundaryCondition
    y_minus: BoundaryCondition
    y_plus: BoundaryCondition
    z_minus: BoundaryCondition
    z_plus: BoundaryCondition
    exterior: BoundaryCondition | None = None
    # §3: the solve mesh divides every coarse node into nodes_per_assembly x nodes_per_assembly
    # fine nodes; 1 is not written, the engine's default.
    nodes_per_assembly: int = 1


@dataclass(frozen=True)
class InputComposition:
    """Input composition: a composition of a library set (contract §5)."""

    library_set: str
    library_composition: str


@dataclass(frozen=True)
class LibraryBinding:
    """Nodal library file and the input compositions the map indexes (contract §5).

    `library_file` is written as given. The engine resolves a relative path against the
    directory of the file that holds the reactor document (the problem input, or the reactor's
    document file when linked), not the current directory.
    """

    library_file: Path
    compositions: tuple[InputComposition, ...]


@dataclass(frozen=True, kw_only=True)
class AssemblyType:
    """One assembly type of the thermal-hydraulic description (contract §6), in SI units.

    The model-dependent members are None when the contract's model does not take them, and
    are then not written. `grid_elevation_m` and `grid_loss_coefficient` may be empty.
    """

    fuel_rod_count: int
    guide_tube_count: int
    guide_tube_outer_radius_m: float
    pellet_radius_m: float
    clad_inner_radius_m: float
    clad_outer_radius_m: float
    grid_elevation_m: tuple[float, ...]
    grid_loss_coefficient: tuple[float, ...]
    inlet_loss_coefficient: float
    outlet_loss_coefficient: float
    fuel_conductivity_model: FuelConductivityModel
    fuel_conductivity: float | None = None  # W m^-1 K^-1
    fuel_density_kg_m3: float | None = None  # kg m^-3
    clad_conductivity_model: CladConductivityModel
    clad_conductivity: float | None = None  # W m^-1 K^-1
    gap_model: GapModel
    gap_conductance: float | None = None  # W m^-2 K^-1
    gap_width_m: float | None = None  # m
    gap_gas_mole_fractions: tuple[float, ...] | None = None  # five values, 1
    fuel_emissivity: float | None = None  # 1
    clad_emissivity: float | None = None  # 1
    rod_pitch_m: float | None = None  # m; given, heat transfer in slow flow as in a rod bundle


@dataclass(frozen=True)
class ThermalHydraulics:
    """The thermal-hydraulic description of the reactor (contract §6), in SI units.

    `channel_map[j, i]` is the coolant channel index at x index i and y index j; the channel
    count and the assembly types are the engine's to check. `assembly_types[t]` is written to
    `assembly_types/<t>`.
    """

    channel_map: NDArray[np.int64]
    first_heated_layer: int
    last_heated_layer: int
    bypass_fraction: float  # 1
    bypass_flow_area_m2: float | None = None  # m^2
    bypass_wetted_perimeter_m: float | None = None  # m
    assembly_types: tuple[AssemblyType, ...] = ()


@dataclass(frozen=True)
class RodBank:
    """A rod bank (contract §6a, TM §8.1): the assembly positions whose rods move together.

    Each rod is a stack of absorber zones, zone 0 the lowest. `rodded_composition[a][c]` is the
    input composition that zone a makes of input composition c, or -1 when zone a leaves c
    unchanged. `flux_weighting_factor[a]` is (alpha_{a,1}, alpha_{a,2}); None is not written, and
    the engine then takes every alpha as 1.
    """

    name: str
    assembly_positions: tuple[tuple[int, int], ...]  # (i, j), zero-based
    step_length_cm: float  # cm
    tip_elevation_at_step_zero_cm: float  # cm, from the z_minus face
    maximum_step: float  # 1
    zone_length_cm: tuple[float, ...]  # cm, zone 0 the lowest
    rodded_composition: tuple[tuple[int, ...], ...]  # [zone][input composition]
    flux_weighting_factor: tuple[tuple[float, float], ...] | None = None  # [zone]: (alpha1, alpha2)


@dataclass(frozen=True)
class OperatingState:
    """Node states of the operating state document (contract §7). An array is [z][y][x].

    `thermal_power_w` and `boron_ppm` are always stated. The feedback-0 members (doppler,
    moderator density and temperature) are stated when the coupling is off and are rejected when
    it is on; the feedback-1 members (system pressure, inlet temperature, core flow) are the
    reverse. None members are not written.
    """

    thermal_power_w: float  # W
    boron_ppm: NodeValue  # ppm
    doppler_temperature_k: NodeValue | None = None  # K, feedback 0
    moderator_density_kg_m3: NodeValue | None = None  # kg m^-3, feedback 0
    moderator_temperature_k: NodeValue | None = None  # K, feedback 0
    system_pressure_pa: float | None = None  # Pa, feedback 1
    inlet_temperature_k: float | None = None  # K, feedback 1
    core_flow_kg_s: float | None = None  # kg s^-1, feedback 1
    xenon_density_cm3: NodeValue | None = None  # cm^-3, with xenon_samarium input (contract §7)
    samarium_density_cm3: NodeValue | None = None  # cm^-3, with xenon_samarium input
    iodine_density_cm3: NodeValue | None = None  # the same, when the transient moves them
    promethium_density_cm3: NodeValue | None = None


@dataclass(frozen=True)
class SolverOptions:
    """Solver options (contract §8). None members are not written: the default applies."""

    kernel: KernelChoice | None = None
    kernel_switch_threshold: float | None = None
    transverse_leakage: TransverseLeakage | None = None
    wielandt_shift_rule: WielandtShiftRule | None = None
    wielandt_shift: float | None = None
    eigenvalue_tolerance: float | None = None
    fission_source_l2_tolerance: float | None = None
    fission_source_linf_tolerance: float | None = None
    inner_reduction: float | None = None
    inner_iteration_limit: int | None = None
    outer_iteration_limit: int | None = None
    nodal_update_period: int | None = None
    coupling_relaxation: float | None = None
    adjoint: bool | None = None
    cusping_correction: bool | None = None
    cusping_meshes: int | None = None


@dataclass(frozen=True)
class CouplingOptions:
    """Coupling options (contract §8). None members are not written: the default applies."""

    feedback: bool | None = None  # written as the integer 0 or 1
    field_tolerance: float | None = None
    fuel_rod_tolerance: float | None = None
    channel_tolerance: float | None = None
    initial_power_shape: InitialPowerShape | None = None
    power_relaxation: float | None = None
    inlet_flow_split: InletFlowSplit | None = None
    friction_coefficient: float | None = None
    friction_exponent: float | None = None
    direct_heating_fraction: float | None = None
    doppler_weight: float | None = None
    pellet_rings: int | None = None
    clad_rings: int | None = None


@dataclass(frozen=True)
class CriticalBoronOptions:
    """Critical boron options (contract §8), used when `critical_boron_search` is 1.

    None members are not written: the default applies.
    """

    critical_boron_search: bool | None = None  # written as the integer 0 or 1
    target_eigenvalue: float | None = None
    boron_worth_estimate: float | None = None  # decrease of k_eff per ppm
    boron_step_limit: float | None = None  # ppm
    boron_tolerance: float | None = None  # ppm


@dataclass(frozen=True)
class TransientOptions:
    """Transient options (contract §8.1). None members are not written: the default applies."""

    step_end_time_s: tuple[float, ...]  # s, strictly increasing; the last ends the transient
    step_size_s: tuple[float, ...]  # s, the largest step up to each end time
    field_time_s: tuple[float, ...] | None = None  # s, the times whose fields are output
    theta: float | tuple[float, ...] | None = None  # one, or one per step_end_time_s
    exponential_transform: bool | None = None  # written as the integer 0 or 1
    transform_exponent_limit: float | None = None
    transform_step_ratio_limit: float | None = None
    step_residual_tolerance: float | None = None
    step_iteration_limit: int | None = None
    nodal_update_threshold: float | None = None  # 0 updates the coupling corrections in every step
    nodal_update_tolerance: float | None = None
    nodal_update_limit: int | None = None
    delayed_fractions: DelayedFractions | None = None
    coupled_tolerance: float | None = None
    coupled_pass_limit: int | None = None
    coupling_sequence: CouplingSequence | None = None
    decay_heat: bool | None = None  # default: on when the library has the data
    step_control: bool | None = None
    step_power_change_limit: float | None = None
    step_halving_limit: int | None = None
    step_easy_count: int | None = None
    xenon_samarium: PoisonMotion | None = None
    power_control: PowerControl | None = None  # default: boron with moving xenon, else none


@dataclass(frozen=True)
class ReactorDocument:
    """The reactor document: geometry, boundary conditions, library, compositions (§3-§6a)."""

    kind: ClassVar[DocumentKind] = DocumentKind.REACTOR
    reactor: ReactorDescription
    library: LibraryBinding
    thermal_hydraulics: ThermalHydraulics | None = None
    rod_banks: tuple[RodBank, ...] = ()


@dataclass(frozen=True)
class OperatingStateDocument:
    """The operating state document (contract §7), written with `source` = `stated`."""

    kind: ClassVar[DocumentKind] = DocumentKind.OPERATING_STATE
    operating_state: OperatingState


@dataclass(frozen=True)
class KnobTable:
    """A schedule of one knob (contract §9): `time` in s from 0, not decreasing, and `value`.

    Two points at one time are a jump; the engine rejects three. A knob is linear in time
    between points and keeps its last value after the last one.
    """

    time: tuple[float, ...]  # s
    value: tuple[float, ...]  # steps for a rod bank, ppm for the boron change


@dataclass(frozen=True)
class PumpSchedule:
    """The knob of one pump (contract §9): the course of its speed or the time of its trip."""

    speed_fraction: KnobTable | None = None  # of the steady speed of the running pumps
    trip_time_s: float | None = None  # exactly one of the two


@dataclass(frozen=True)
class SteamDemand:
    """The steam demand over the full steam flow (contract §9): that of the steady state up to
    `hold_until_s`, then linear to the first point of `fraction`."""

    fraction: KnobTable
    hold_until_s: float | None = None  # the start when None


@dataclass(frozen=True)
class Schedules:
    """The schedules group of the control signals (contract §9). A None member is not written."""

    rod_banks: dict[int, KnobTable] = field(default_factory=dict)  # by bank index
    boron_change: KnobTable | None = None  # ppm, against the steady state
    power_fraction: KnobTable | None = None  # of the steady state's, with the power held
    # With a plant only.
    heat_load_fraction: KnobTable | None = None  # of the steady state's
    flow_fraction: KnobTable | None = None  # of the operating state's core flow; imposes it
    pressure_change_pa: KnobTable | None = None  # against the operating state
    pumps: dict[str, PumpSchedule] = field(default_factory=dict[str, PumpSchedule])  # by name
    # Devices of the pressurizer by hand, as fractions of their capacity.
    pressurizer_heaters: KnobTable | None = None
    pressurizer_spray: KnobTable | None = None
    pressurizer_relief_valves: KnobTable | None = None
    # Of a plant with charging. The water that comes in has the loop's boron up to the first time.
    charging_flow_kg_s: KnobTable | None = None
    charged_boron_ppm: KnobTable | None = None
    auxiliary_spray: KnobTable | None = None  # of the charging flow, into the pressurizer
    # The letdown, each from its first time on until another begins: a flow, or the pressure or the
    # water volume of the pressurizer that it holds. Before that as much as comes in.
    letdown_flow_kg_s: KnobTable | None = None
    letdown_pressure_pa: KnobTable | None = None
    letdown_water_volume_m3: KnobTable | None = None
    # Of the parts of the plant, by name: the opening of a valve, whose first value is that of the
    # plant; the fraction of the steady heat of a pipe and of the steady flow of a water source.
    valves: dict[str, KnobTable] = field(default_factory=dict[str, KnobTable])
    heaters: dict[str, KnobTable] = field(default_factory=dict[str, KnobTable])
    water_sources: dict[str, KnobTable] = field(default_factory=dict[str, KnobTable])
    # Of a plant with a secondary side, in the place of the heat load.
    steam_demand: SteamDemand | None = None
    steam_valves: dict[str, KnobTable] = field(default_factory=dict[str, KnobTable])  # by hand
    feedwater_temperature_k: KnobTable | None = None


@dataclass(frozen=True)
class ControlSignalsDocument:
    """The control signals document (contract §9): rod bank positions and their schedules."""

    kind: ClassVar[DocumentKind] = DocumentKind.CONTROL_SIGNALS
    rod_bank_position: tuple[float, ...] | None = None  # 1, one per rod bank (contract §9)
    pumps_at_rest: tuple[str, ...] = ()  # with a plant: pumps that stand still at the start
    schedules: Schedules | None = None  # with a transient only (contract §9)


@dataclass(frozen=True)
class SettingsDocument:
    """The settings document (contract §8). A None `allow_table_clamps` is not written."""

    kind: ClassVar[DocumentKind] = DocumentKind.SETTINGS
    solver_options: SolverOptions = field(default_factory=SolverOptions)
    coupling_options: CouplingOptions = field(default_factory=CouplingOptions)
    critical_boron_options: CriticalBoronOptions = field(default_factory=CriticalBoronOptions)
    allow_table_clamps: bool | None = None
    xenon_samarium: PoisonOption | None = None  # written as its value when given (contract §8)
    transient: TransientOptions | None = None  # the transient group (contract §8.1)


@dataclass(frozen=True)
class PlantDocument:
    """The plant document: the primary loop (contract §9a)."""

    kind: ClassVar[DocumentKind] = DocumentKind.PLANT
    plant: loop.Plant


type Document = (
    ReactorDocument
    | OperatingStateDocument
    | ControlSignalsDocument
    | SettingsDocument
    | PlantDocument
)


@dataclass(frozen=True)
class ProblemInput:
    """A whole problem input, format version 3. A None optional document is not written."""

    reactor: ReactorDocument
    operating_state: OperatingStateDocument
    control_signals: ControlSignalsDocument | None = None
    settings: SettingsDocument | None = None
    plant: PlantDocument | None = None


class _Attrs(Protocol):
    def __contains__(self, name: object, /) -> bool: ...

    def __getitem__(self, name: str, /) -> object: ...

    def __setitem__(self, name: str, value: object, /) -> None: ...


class _Dataset(Protocol):
    @property
    def attrs(self) -> _Attrs: ...

    def __getitem__(self, key: object, /) -> object: ...


class _Group(Protocol):
    @property
    def attrs(self) -> _Attrs: ...

    def __contains__(self, name: object, /) -> bool: ...

    def __getitem__(self, name: str, /) -> object: ...

    def __setitem__(self, name: str, value: object, /) -> None: ...

    def keys(self) -> Iterable[str]: ...

    def get(self, name: str, /, *, getlink: bool) -> object: ...

    def create_group(self, name: str, /) -> _Group: ...

    def create_dataset(self, name: str, /, *, data: object, dtype: object) -> _Dataset: ...


@runtime_checkable
class _ExternalLink(Protocol):
    """An `h5py.ExternalLink`; the installed h5py stubs do not declare the class."""

    @property
    def filename(self) -> str: ...

    @property
    def path(self) -> str: ...


# B009: attribute access would fail basedpyright, since the stubs lack `ExternalLink`.
_EXTERNAL_LINK = cast(Callable[[str, str], object], getattr(h5py, "ExternalLink"))  # noqa: B009


def heated_length_m(reactor: ReactorDocument) -> float:
    """The heated length of the core, where a plant puts the core's outlet (contract §9a)."""
    thermal = reactor.thermal_hydraulics
    if thermal is None:
        raise ValueError("the reactor has no thermal-hydraulic description")
    heated = slice(thermal.first_heated_layer, thermal.last_heated_layer + 1)
    return sum(reactor.reactor.width_z_cm[heated]) / 100.0


def write_problem_input(
    problem: ProblemInput,
    path: Path,
    *,
    document_files: Mapping[DocumentKind, Path] | None = None,
) -> None:
    """Write `problem` to `path`, replacing any file there. Nothing is validated.

    A document named in `document_files` is written to that file, at its root, and linked from
    `path`; the other documents are written in place. Each link name is relative to the
    directory of `path`, or absolute when no relative name exists. A relative library path is
    resolved against the reactor document's own file, so linking the reactor elsewhere changes
    which library the engine opens. Raises ValueError, writing nothing, when `document_files`
    names a document that `problem` does not have, or names one file for two documents.
    """
    files = dict(document_files or {})
    documents = _present_documents(problem)
    absent = [kind.value for kind in files if kind not in documents]
    if absent:
        raise ValueError(f"document file given for absent document {', '.join(absent)}")
    resolved = [document_file.resolve() for document_file in files.values()]
    if len(set(resolved)) != len(resolved):
        raise ValueError("document_files names the same file for two documents")
    members: dict[DocumentKind, Document | Path] = {}
    for kind, document in documents.items():
        if kind in files:
            write_document(document, files[kind])
            members[kind] = files[kind]
        else:
            members[kind] = document
    _write_root(path, members)


def write_document(document: Document, path: Path) -> None:
    """Write one document alone to the file `path`, at the file's root, replacing any file there.

    The file is a document file: link it from a problem input with `write_problem_input`'s
    `document_files` or `link_problem_input`.
    """
    with h5py.File(str(path), "w") as raw:
        _fill_document(cast(_Group, raw), document)


def link_problem_input(path: Path, documents: Mapping[DocumentKind, Path]) -> None:
    """Write a problem input at `path` whose members link the existing document files.

    Only the links and the format version are written; each file must hold its document (see
    `write_document`) for the problem input to be read.
    """
    _write_root(path, documents)


def write_plant_problem(
    path: Path,
    plant: loop.Plant,
    *,
    step_end_time_s: tuple[float, ...] = (),
    step_size_s: tuple[float, ...] = (),
    pumps_at_rest: tuple[str, ...] = (),
    schedules: Schedules | None = None,
) -> None:
    """Write the problem input of a plant without a reactor (contract §9b), with a transient when
    step ends are given."""
    documents: dict[DocumentKind, Document | Path] = {DocumentKind.PLANT: PlantDocument(plant)}
    if pumps_at_rest or schedules is not None:
        documents[DocumentKind.CONTROL_SIGNALS] = ControlSignalsDocument(
            pumps_at_rest=pumps_at_rest, schedules=schedules
        )
    _write_root(path, documents)
    if step_end_time_s:
        with h5py.File(str(path), "a") as raw:
            settings = cast(_Group, raw).create_group(DocumentKind.SETTINGS.value)
            settings.attrs["document"] = DocumentKind.SETTINGS.value
            settings.attrs["format_version"] = FORMAT_VERSION
            transient = settings.create_group("transient")
            _put_float(transient, "step_end_time", _floats(step_end_time_s))
            _put_float(transient, "step_size", _floats(step_size_s))


def read_problem_input(path: Path) -> ProblemInput:
    """Read back a problem input written in place, linked, or mixed.

    External links are resolved here, against the directory of `path`. Checks the format
    versions, the document kinds and the members this reads; the engine is the authority.
    """
    with h5py.File(str(path), "r") as raw, ExitStack() as files:
        root = cast(_Group, raw)
        _check_format_version(root)
        reactor = _open_required(root, path, DocumentKind.REACTOR, files)
        operating_state = _open_required(root, path, DocumentKind.OPERATING_STATE, files)
        control_signals = _open_document(root, path, DocumentKind.CONTROL_SIGNALS, files)
        settings = _open_document(root, path, DocumentKind.SETTINGS, files)
        plant = _open_document(root, path, DocumentKind.PLANT, files)
        return ProblemInput(
            reactor=_read_reactor_document(reactor),
            operating_state=OperatingStateDocument(
                operating_state=_read_operating_state(operating_state),
            ),
            control_signals=(
                None if control_signals is None else _read_control_signals(control_signals)
            ),
            settings=None if settings is None else _read_settings(settings),
            plant=None if plant is None else PlantDocument(_read_plant(plant)),
        )


def _present_documents(problem: ProblemInput) -> dict[DocumentKind, Document]:
    """The documents `problem` has, in the order of the problem input's root."""
    parts = (
        problem.reactor,
        problem.operating_state,
        problem.control_signals,
        problem.settings,
        problem.plant,
    )
    documents: dict[DocumentKind, Document] = {
        document.kind: document for document in parts if document is not None
    }
    return documents


def _write_root(path: Path, members: Mapping[DocumentKind, Document | Path]) -> None:
    """Write the problem input root: a document in place, or a link to a document file."""
    with h5py.File(str(path), "w") as raw:
        root = cast(_Group, raw)
        root.attrs["format_version"] = FORMAT_VERSION
        for kind, member in members.items():
            if isinstance(member, Path):
                root[kind.value] = _EXTERNAL_LINK(_link_name(path, member), "/")
            else:
                _fill_document(root.create_group(kind.value), member)


def _link_name(problem_path: Path, document_file: Path) -> str:
    """`document_file` relative to the directory of `problem_path`, absolute if unrelatable.

    Both paths are resolved first, so a symbolic link in either path does not change the name.
    """
    document = document_file.resolve()
    directory = problem_path.parent.resolve()
    try:
        return Path(os.path.relpath(document, directory)).as_posix()
    except ValueError:  # no relative path exists, e.g. on another drive
        return document.as_posix()


def _fill_document(root: _Group, document: Document) -> None:
    """Write the attributes and members of `document` into its root group `root`."""
    root.attrs["document"] = document.kind.value
    root.attrs["format_version"] = FORMAT_VERSION
    match document:
        case ReactorDocument():
            _write_geometry(root, document.reactor)
            _write_boundary_conditions(root, document.reactor)
            _write_library(root, document.library)
            if document.thermal_hydraulics is not None:
                _write_thermal_hydraulics(root, document.thermal_hydraulics)
            if document.rod_banks:
                _write_rod_banks(root, document.rod_banks)
        case OperatingStateDocument():
            root.attrs["source"] = OPERATING_STATE_SOURCE
            _write_operating_state(root, document.operating_state)
        case SettingsDocument():
            _write_settings(root, document)
        case ControlSignalsDocument():
            if document.rod_bank_position is not None:
                _put(
                    root,
                    "rod_bank_position",
                    np.asarray(document.rod_bank_position, dtype=np.float64),
                    units="1",
                )
            if document.pumps_at_rest:
                names = np.asarray(document.pumps_at_rest, dtype=object)
                _put(root, "pumps_at_rest", names, dtype=h5py.string_dtype())
            if document.schedules is not None:
                _write_schedules(root.create_group("schedules"), document.schedules)
        case PlantDocument():
            _write_plant(root, document.plant)


def _write_plant(root: _Group, plant: loop.Plant) -> None:
    components = root.create_group("components")
    for name, component in plant.components.items():
        group = components.create_group(name)
        group.attrs["kind"] = component.KIND
        _write_members(group, component)
    connections = root.create_group("connections")
    for position, name in enumerate(("from", "to")):
        ends = [connection[position] for connection in plant.connections]
        _put(connections, name, np.asarray(ends, dtype=object), dtype=h5py.string_dtype())
    if plant.charging is not None:
        _write_members(root.create_group("charging"), plant.charging)
    if plant.heat_connections:
        heat = root.create_group("heat_connections")
        for name, connection in plant.heat_connections.items():
            _write_members(heat.create_group(name), connection)
    if plant.steam_side is not None:
        steam = root.create_group("steam_side")
        _write_members(steam.create_group("feedwater"), plant.steam_side.feedwater)
        if plant.steam_side.valves:
            valves = steam.create_group("valves")
            for name, valve in plant.steam_side.valves.items():
                _write_members(valves.create_group(name), valve)


def _write_members(group: _Group, owner: DataclassInstance) -> None:
    """Write each member of `owner` that is set, under its dataset name. Walls and the
    records of `plant.RECORDS` are groups of their own; an empty walls group is not written."""
    for stored in fields(owner):
        dataset = cast(str, stored.metadata[loop.DATASET])
        units = cast("str | None", stored.metadata[loop.UNITS])
        value = cast(object, getattr(owner, stored.name))
        if value is None:
            continue
        if isinstance(value, loop.HomologousCurve):
            curve = group.create_group(dataset)
            for branch in fields(value):
                points = np.asarray(getattr(value, branch.name), dtype=np.float64)
                _put(curve, branch.name, points, units=units)
        elif isinstance(value, Mapping):
            if value:
                walls = group.create_group(dataset)
                for wall_name, wall in cast(Mapping[str, loop.Wall], value).items():
                    _write_members(walls.create_group(wall_name), wall)
        elif dataset in loop.RECORDS:
            _write_members(group.create_group(dataset), cast("DataclassInstance", value))
        elif isinstance(value, str):
            _put(group, dataset, value, dtype=h5py.string_dtype())
        elif isinstance(value, tuple) and units is None:
            _put(group, dataset, np.asarray(value, dtype=object), dtype=h5py.string_dtype())
        elif isinstance(value, tuple):
            _put(group, dataset, np.asarray(value, dtype=np.float64), units=units)
        elif units is None:
            if stored.name != "count" or value != 1:
                _put(group, dataset, np.asarray(value, dtype=np.int64))
        else:
            _put(group, dataset, np.asarray(value, dtype=np.float64), units=units)


def _put(
    group: _Group,
    name: str,
    data: object,
    *,
    dtype: object = None,
    units: str | None = None,
) -> None:
    """Create dataset `name` in `group`, with a `units` attribute when given."""
    dataset = group.create_dataset(name, data=data, dtype=dtype)
    if units is not None:
        dataset.attrs["units"] = units


def _put_float(
    group: _Group,
    name: str,
    value: NodeValue,
    *,
    units: str | None = None,
) -> None:
    """Write a float64 scalar or array."""
    _put(group, name, np.asarray(value, dtype=np.float64), units=units)


def _put_float_if(
    group: _Group,
    name: str,
    value: NodeValue | None,
    *,
    units: str | None = None,
) -> None:
    """Write a float64 scalar or array when `value` is given; a None value is not written."""
    if value is not None:
        _put_float(group, name, value, units=units)


def _write_geometry(root: _Group, reactor: ReactorDescription) -> None:
    geometry = root.create_group("geometry")
    _put(geometry, "width_x", np.asarray(reactor.width_x_cm, dtype=np.float64), units="cm")
    _put(geometry, "width_y", np.asarray(reactor.width_y_cm, dtype=np.float64), units="cm")
    _put(geometry, "width_z", np.asarray(reactor.width_z_cm, dtype=np.float64), units="cm")
    _put(geometry, "composition_map", np.asarray(reactor.composition_map, dtype=np.int64))
    if reactor.nodes_per_assembly != 1:
        _put(geometry, "nodes_per_assembly", np.asarray(reactor.nodes_per_assembly, dtype=np.int64))


def _write_boundary_conditions(root: _Group, reactor: ReactorDescription) -> None:
    faces = root.create_group("boundary_conditions")
    _write_face(faces, "x_minus", reactor.x_minus)
    _write_face(faces, "x_plus", reactor.x_plus)
    _write_face(faces, "y_minus", reactor.y_minus)
    _write_face(faces, "y_plus", reactor.y_plus)
    _write_face(faces, "z_minus", reactor.z_minus)
    _write_face(faces, "z_plus", reactor.z_plus)
    if reactor.exterior is not None:
        _write_face(faces, "exterior", reactor.exterior)


def _write_face(faces: _Group, name: str, condition: BoundaryCondition) -> None:
    face = faces.create_group(name)
    face.attrs["kind"] = condition.kind.value
    if condition.albedo is not None:
        _put(face, "albedo", np.asarray(condition.albedo, dtype=np.float64), units="1")


def _write_library(root: _Group, binding: LibraryBinding) -> None:
    library = root.create_group("library")
    library.attrs["path"] = str(binding.library_file)
    compositions = root.create_group("compositions")
    _put(
        compositions,
        "library_set",
        [entry.library_set for entry in binding.compositions],
        dtype=h5py.string_dtype(),
    )
    _put(
        compositions,
        "library_composition",
        [entry.library_composition for entry in binding.compositions],
        dtype=h5py.string_dtype(),
    )


def _write_thermal_hydraulics(root: _Group, hydraulics: ThermalHydraulics) -> None:
    group = root.create_group("thermal_hydraulics")
    _put(group, "channel_map", np.asarray(hydraulics.channel_map, dtype=np.int64))
    _put(group, "first_heated_layer", np.asarray(hydraulics.first_heated_layer, dtype=np.int64))
    _put(group, "last_heated_layer", np.asarray(hydraulics.last_heated_layer, dtype=np.int64))
    _put_float(group, "bypass_fraction", hydraulics.bypass_fraction, units="1")
    _put_float_if(group, "bypass_flow_area", hydraulics.bypass_flow_area_m2, units="m^2")
    _put_float_if(
        group,
        "bypass_wetted_perimeter",
        hydraulics.bypass_wetted_perimeter_m,
        units="m",
    )
    types = group.create_group("assembly_types")
    for index, assembly in enumerate(hydraulics.assembly_types):
        _write_assembly_type(types.create_group(str(index)), assembly)


def _write_assembly_type(group: _Group, assembly: AssemblyType) -> None:
    _put(group, "fuel_rod_count", np.asarray(assembly.fuel_rod_count, dtype=np.int64))
    _put(group, "guide_tube_count", np.asarray(assembly.guide_tube_count, dtype=np.int64))
    _put_float(group, "guide_tube_outer_radius", assembly.guide_tube_outer_radius_m, units="m")
    _put_float_if(group, "rod_pitch", assembly.rod_pitch_m, units="m")
    _put_float(group, "pellet_radius", assembly.pellet_radius_m, units="m")
    _put_float(group, "clad_inner_radius", assembly.clad_inner_radius_m, units="m")
    _put_float(group, "clad_outer_radius", assembly.clad_outer_radius_m, units="m")
    _put(
        group,
        "grid_elevation",
        np.asarray(assembly.grid_elevation_m, dtype=np.float64),
        units="m",
    )
    _put(
        group,
        "grid_loss_coefficient",
        np.asarray(assembly.grid_loss_coefficient, dtype=np.float64),
        units="1",
    )
    _put_float(group, "inlet_loss_coefficient", assembly.inlet_loss_coefficient, units="1")
    _put_float(group, "outlet_loss_coefficient", assembly.outlet_loss_coefficient, units="1")
    _put(
        group,
        "fuel_conductivity_model",
        assembly.fuel_conductivity_model.value,
        dtype=h5py.string_dtype(),
    )
    _put_float_if(group, "fuel_conductivity", assembly.fuel_conductivity, units="W m^-1 K^-1")
    _put_float_if(group, "fuel_density", assembly.fuel_density_kg_m3, units="kg m^-3")
    _put(
        group,
        "clad_conductivity_model",
        assembly.clad_conductivity_model.value,
        dtype=h5py.string_dtype(),
    )
    _put_float_if(group, "clad_conductivity", assembly.clad_conductivity, units="W m^-1 K^-1")
    _put(group, "gap_model", assembly.gap_model.value, dtype=h5py.string_dtype())
    _put_float_if(group, "gap_conductance", assembly.gap_conductance, units="W m^-2 K^-1")
    _put_float_if(group, "gap_width", assembly.gap_width_m, units="m")
    if assembly.gap_gas_mole_fractions is not None:
        _put(
            group,
            "gap_gas_mole_fractions",
            np.asarray(assembly.gap_gas_mole_fractions, dtype=np.float64),
            units="1",
        )
    _put_float_if(group, "fuel_emissivity", assembly.fuel_emissivity, units="1")
    _put_float_if(group, "clad_emissivity", assembly.clad_emissivity, units="1")


def _write_rod_banks(root: _Group, banks: Sequence[RodBank]) -> None:
    group = root.create_group("rod_banks")
    for index, bank in enumerate(banks):
        _write_rod_bank(group.create_group(str(index)), bank)


def _write_rod_bank(group: _Group, bank: RodBank) -> None:
    _put(group, "name", bank.name, dtype=h5py.string_dtype())
    _put(group, "assembly_positions", np.asarray(bank.assembly_positions, dtype=np.int64))
    _put_float(group, "step_length", bank.step_length_cm, units="cm")
    _put_float(group, "tip_elevation_at_step_zero", bank.tip_elevation_at_step_zero_cm, units="cm")
    _put_float(group, "maximum_step", bank.maximum_step, units="1")
    _put(group, "zone_length", np.asarray(bank.zone_length_cm, dtype=np.float64), units="cm")
    _put(group, "rodded_composition", np.asarray(bank.rodded_composition, dtype=np.int64))
    if bank.flux_weighting_factor is not None:
        _put(
            group,
            "flux_weighting_factor",
            np.asarray(bank.flux_weighting_factor, dtype=np.float64),
            units="1",
        )


def _write_operating_state(root: _Group, state: OperatingState) -> None:
    _put_float(root, "thermal_power", state.thermal_power_w, units="W")
    _put_float(root, "boron", state.boron_ppm, units="ppm")
    _put_float_if(root, "doppler_temperature", state.doppler_temperature_k, units="K")
    _put_float_if(root, "moderator_density", state.moderator_density_kg_m3, units="kg m^-3")
    _put_float_if(root, "moderator_temperature", state.moderator_temperature_k, units="K")
    _put_float_if(root, "system_pressure", state.system_pressure_pa, units="Pa")
    _put_float_if(root, "inlet_temperature", state.inlet_temperature_k, units="K")
    _put_float_if(root, "core_flow", state.core_flow_kg_s, units="kg s^-1")
    _put_float_if(root, "xenon_density", state.xenon_density_cm3, units="cm^-3")
    _put_float_if(root, "samarium_density", state.samarium_density_cm3, units="cm^-3")
    _put_float_if(root, "iodine_density", state.iodine_density_cm3, units="cm^-3")
    _put_float_if(root, "promethium_density", state.promethium_density_cm3, units="cm^-3")


def _write_settings(root: _Group, settings: SettingsDocument) -> None:
    options = settings.solver_options
    if options.kernel is not None:
        _put(root, "kernel", options.kernel.value, dtype=h5py.string_dtype())
    if options.transverse_leakage is not None:
        _put(
            root, "transverse_leakage", options.transverse_leakage.value, dtype=h5py.string_dtype()
        )
    if options.wielandt_shift_rule is not None:
        _put(
            root,
            "wielandt_shift_rule",
            options.wielandt_shift_rule.value,
            dtype=h5py.string_dtype(),
        )
    for name, threshold in (
        ("kernel_switch_threshold", options.kernel_switch_threshold),
        ("wielandt_shift", options.wielandt_shift),
        ("eigenvalue_tolerance", options.eigenvalue_tolerance),
        ("fission_source_l2_tolerance", options.fission_source_l2_tolerance),
        ("fission_source_linf_tolerance", options.fission_source_linf_tolerance),
        ("inner_reduction", options.inner_reduction),
        ("coupling_relaxation", options.coupling_relaxation),
    ):
        if threshold is not None:
            _put_float(root, name, threshold)
    for name, limit in (
        ("inner_iteration_limit", options.inner_iteration_limit),
        ("outer_iteration_limit", options.outer_iteration_limit),
        ("nodal_update_period", options.nodal_update_period),
    ):
        if limit is not None:
            _put(root, name, np.asarray(limit, dtype=np.int64))
    if options.adjoint is not None:
        _put(root, "adjoint", np.asarray(options.adjoint, dtype=np.int64))
    if options.cusping_correction is not None:
        _put(root, "cusping_correction", np.asarray(options.cusping_correction, dtype=np.int64))
    if options.cusping_meshes is not None:
        _put(root, "cusping_meshes", np.asarray(options.cusping_meshes, dtype=np.int64))
    _write_coupling_options(root, settings.coupling_options)
    _write_critical_boron_options(root, settings.critical_boron_options)
    if settings.allow_table_clamps is not None:
        _put(
            root,
            "allow_table_clamps",
            np.asarray(settings.allow_table_clamps, dtype=np.int64),
        )
    if settings.xenon_samarium is not None:
        _put(root, "xenon_samarium", settings.xenon_samarium.value, dtype=h5py.string_dtype())
    if settings.transient is not None:
        _write_transient(root, settings.transient)


def _write_coupling_options(root: _Group, options: CouplingOptions) -> None:
    if options.feedback is not None:
        _put(root, "feedback", np.asarray(options.feedback, dtype=np.int64))
    for name, tolerance in (
        ("field_tolerance", options.field_tolerance),
        ("fuel_rod_tolerance", options.fuel_rod_tolerance),
        ("channel_tolerance", options.channel_tolerance),
        ("power_relaxation", options.power_relaxation),
        ("friction_coefficient", options.friction_coefficient),
        ("friction_exponent", options.friction_exponent),
        ("direct_heating_fraction", options.direct_heating_fraction),
        ("doppler_weight", options.doppler_weight),
    ):
        if tolerance is not None:
            _put_float(root, name, tolerance)
    for name, rings in (("pellet_rings", options.pellet_rings), ("clad_rings", options.clad_rings)):
        if rings is not None:
            _put(root, name, np.asarray(rings, dtype=np.int64))
    if options.initial_power_shape is not None:
        _put(
            root,
            "initial_power_shape",
            options.initial_power_shape.value,
            dtype=h5py.string_dtype(),
        )
    if options.inlet_flow_split is not None:
        _put(root, "inlet_flow_split", options.inlet_flow_split.value, dtype=h5py.string_dtype())


def _write_critical_boron_options(root: _Group, options: CriticalBoronOptions) -> None:
    if options.critical_boron_search is not None:
        _put(
            root,
            "critical_boron_search",
            np.asarray(options.critical_boron_search, dtype=np.int64),
        )
    for name, value in (
        ("target_eigenvalue", options.target_eigenvalue),
        ("boron_worth_estimate", options.boron_worth_estimate),
        ("boron_step_limit", options.boron_step_limit),
        ("boron_tolerance", options.boron_tolerance),
    ):
        if value is not None:
            _put_float(root, name, value)


def _floats(values: Sequence[float]) -> NDArray[np.float64]:
    return np.asarray(values, dtype=np.float64)


def _write_transient(root: _Group, options: TransientOptions) -> None:
    """The transient group (contract §8.1); None members are not written."""
    group = root.create_group("transient")
    _put_float(group, "step_end_time", _floats(options.step_end_time_s))
    _put_float(group, "step_size", _floats(options.step_size_s))
    if options.field_time_s is not None:
        _put_float(group, "field_time", _floats(options.field_time_s))
    if isinstance(options.theta, tuple):
        _put_float(group, "theta", _floats(options.theta))
    else:
        _put_float_if(group, "theta", options.theta)
    if options.xenon_samarium is not None:
        _put(
            group,
            "xenon_samarium",
            options.xenon_samarium.value,
            dtype=h5py.string_dtype(),
        )
    if options.power_control is not None:
        _put(
            group,
            "power_control",
            options.power_control.value,
            dtype=h5py.string_dtype(),
        )
    if options.exponential_transform is not None:
        _put(
            group,
            "exponential_transform",
            np.asarray(options.exponential_transform, dtype=np.int64),
        )
    _put_float_if(group, "transform_exponent_limit", options.transform_exponent_limit)
    _put_float_if(group, "transform_step_ratio_limit", options.transform_step_ratio_limit)
    _put_float_if(group, "step_residual_tolerance", options.step_residual_tolerance)
    if options.step_iteration_limit is not None:
        _put(
            group,
            "step_iteration_limit",
            np.asarray(options.step_iteration_limit, dtype=np.int64),
        )
    _put_float_if(group, "nodal_update_threshold", options.nodal_update_threshold)
    _put_float_if(group, "nodal_update_tolerance", options.nodal_update_tolerance)
    if options.nodal_update_limit is not None:
        _put(
            group,
            "nodal_update_limit",
            np.asarray(options.nodal_update_limit, dtype=np.int64),
        )
    if options.delayed_fractions is not None:
        _put(
            group,
            "delayed_fractions",
            options.delayed_fractions.value,
            dtype=h5py.string_dtype(),
        )
    _put_float_if(group, "coupled_tolerance", options.coupled_tolerance)
    _put_float_if(group, "step_power_change_limit", options.step_power_change_limit)
    if options.coupling_sequence is not None:
        _put(
            group,
            "coupling_sequence",
            options.coupling_sequence.value,
            dtype=h5py.string_dtype(),
        )
    integers = {
        "coupled_pass_limit": options.coupled_pass_limit,
        "decay_heat": options.decay_heat,
        "step_control": options.step_control,
        "step_halving_limit": options.step_halving_limit,
        "step_easy_count": options.step_easy_count,
    }
    for name, value in integers.items():
        if value is not None:
            _put(group, name, np.asarray(value, dtype=np.int64))


def _write_schedules(root: _Group, schedules: Schedules) -> None:
    """The schedules group (contract §9): one group per knob that changes."""
    if schedules.rod_banks:
        banks = root.create_group("rod_banks")
        for index, table in schedules.rod_banks.items():
            _write_knob(banks.create_group(str(index)), table, value_name="position", units="1")
    if schedules.boron_change is not None:
        _write_knob(
            root.create_group("boron"),
            schedules.boron_change,
            value_name="change",
            units="ppm",
        )
    for name, table, value_name, units in (
        ("power", schedules.power_fraction, "fraction", "1"),
        ("heat_load", schedules.heat_load_fraction, "fraction", "1"),
        ("flow", schedules.flow_fraction, "fraction", "1"),
        ("pressure", schedules.pressure_change_pa, "change", "Pa"),
        ("feedwater_temperature", schedules.feedwater_temperature_k, "temperature", "K"),
    ):
        if table is not None:
            _write_knob(root.create_group(name), table, value_name=value_name, units=units)
    for kind, tables, value_name in (
        ("valves", schedules.valves, "opening"),
        ("heaters", schedules.heaters, "fraction"),
        ("water_sources", schedules.water_sources, "fraction"),
        ("steam_valves", schedules.steam_valves, "opening"),
    ):
        if tables:
            parts = root.create_group(kind)
            for name, table in tables.items():
                _write_knob(parts.create_group(name), table, value_name=value_name, units="1")
    if schedules.steam_demand is not None:
        demand = root.create_group("steam_demand")
        _write_knob(demand, schedules.steam_demand.fraction, value_name="fraction", units="1")
        if schedules.steam_demand.hold_until_s is not None:
            _put_float(demand, "hold_until", schedules.steam_demand.hold_until_s, units="s")
    if schedules.pumps:
        pumps = root.create_group("pumps")
        for name, pump in schedules.pumps.items():
            own = pumps.create_group(name)
            if pump.speed_fraction is not None:
                _write_knob(own, pump.speed_fraction, value_name="speed", units="1")
            if pump.trip_time_s is not None:
                _put_float(own, "trip_time", pump.trip_time_s, units="s")
    by_hand = {
        "heaters": schedules.pressurizer_heaters,
        "spray": schedules.pressurizer_spray,
        "relief_valves": schedules.pressurizer_relief_valves,
    }
    if any(table is not None for table in by_hand.values()):
        devices = root.create_group("pressurizer")
        for name, table in by_hand.items():
            if table is not None:
                _write_knob(devices.create_group(name), table, value_name="fraction", units="1")
    charged = {
        "flow": (schedules.charging_flow_kg_s, "kg s^-1"),
        "boron": (schedules.charged_boron_ppm, "ppm"),
        "auxiliary_spray": (schedules.auxiliary_spray, "1"),
    }
    if any(table is not None for table, _ in charged.values()):
        charging = root.create_group("charging")
        for name, (table, units) in charged.items():
            if table is not None:
                value_name = "fraction" if name == "auxiliary_spray" else name
                _write_knob(charging.create_group(name), table, value_name=value_name, units=units)
    letdown = {
        "flow": (schedules.letdown_flow_kg_s, "kg s^-1"),
        "pressure": (schedules.letdown_pressure_pa, "Pa"),
        "water_volume": (schedules.letdown_water_volume_m3, "m^3"),
    }
    if any(table is not None for table, _ in letdown.values()):
        group = root.create_group("letdown")
        for name, (table, units) in letdown.items():
            if table is not None:
                _write_knob(group.create_group(name), table, value_name=name, units=units)


def _write_knob(group: _Group, table: KnobTable, *, value_name: str, units: str) -> None:
    _put_float(group, "time", _floats(table.time), units="s")
    _put_float(group, value_name, _floats(table.value), units=units)


def _check_format_version(root: _Group) -> None:
    if "format_version" not in root.attrs:
        raise ValueError("format_version attribute is missing")
    version = root.attrs["format_version"]
    if not isinstance(version, int | np.integer) or version != FORMAT_VERSION:
        raise ValueError(f"unsupported format_version {version!r}; expected {FORMAT_VERSION}")


def _check_document(root: _Group, kind: DocumentKind) -> None:
    """The document attribute names `kind`, and the document's format version is 3."""
    if "document" not in root.attrs:
        raise ValueError(f"{kind.value}: document attribute is missing")
    name = _text(root.attrs["document"])
    if name != kind.value:
        raise ValueError(f"document kind '{name}' is not '{kind.value}'")
    _check_format_version(root)


def _linked_path(problem_path: Path, filename: str) -> Path:
    """A relative link name is resolved against the directory of the problem input."""
    link = Path(filename)
    return link if link.is_absolute() else problem_path.parent / link


def _open_document(
    problem: _Group,
    problem_path: Path,
    kind: DocumentKind,
    files: ExitStack,
) -> _Group | None:
    """The root group of document `kind`, in place or in its linked file; None when absent."""
    member = problem.get(kind.value, getlink=True)
    if member is None:
        return None
    if isinstance(member, _ExternalLink):
        if member.path != "/":
            raise ValueError(
                f"/{kind.value}: the external link must name the root group '/' of a document file"
            )
        document_file = _linked_path(problem_path, member.filename)
        root = cast(_Group, files.enter_context(h5py.File(str(document_file), "r")))
    else:
        root = _group(problem, kind.value)
    _check_document(root, kind)
    return root


def _open_required(
    problem: _Group,
    problem_path: Path,
    kind: DocumentKind,
    files: ExitStack,
) -> _Group:
    root = _open_document(problem, problem_path, kind, files)
    if root is None:
        raise ValueError(f"{kind.value} document is missing")
    return root


def _group(parent: _Group, name: str) -> _Group:
    member = parent[name]
    if not isinstance(member, h5py.Group):
        raise TypeError(f"{name} must be a group")
    return cast(_Group, member)


def _dataset(parent: _Group, name: str) -> _Dataset:
    member = parent[name]
    if not isinstance(member, h5py.Dataset):
        raise TypeError(f"{name} must be a dataset")
    return cast(_Dataset, member)


def _text(value: object) -> str:
    """Decode a stored string; h5py returns bytes for variable-length strings."""
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _texts(group: _Group, name: str) -> tuple[str, ...]:
    values = cast(Iterable[object], _dataset(group, name)[()])
    return tuple(_text(value) for value in values)


def _float_scalar(group: _Group, name: str) -> float:
    value = np.asarray(_dataset(group, name)[()])
    if value.ndim != 0 or not np.issubdtype(value.dtype, np.floating):
        raise TypeError(f"{name} must be a floating-point scalar")
    return float(value)


def _int_scalar(group: _Group, name: str) -> int:
    value = np.asarray(_dataset(group, name)[()])
    if value.ndim != 0 or not np.issubdtype(value.dtype, np.integer):
        raise TypeError(f"{name} must be an integer scalar")
    return int(value)


def _node_value(group: _Group, name: str) -> NodeValue:
    values = np.asarray(_dataset(group, name)[()], dtype=np.float64)
    if values.ndim == 0:
        return float(values)
    return values


def _float_tuple(group: _Group, name: str) -> tuple[float, ...]:
    values = np.asarray(_dataset(group, name)[()], dtype=np.float64)
    if values.ndim != 1:
        raise ValueError(f"{name} must be a one-dimensional array")
    return tuple(float(value) for value in values)


def _face(faces: _Group, name: str) -> BoundaryCondition:
    face = _group(faces, name)
    kind = BoundaryKind(_text(face.attrs["kind"]))
    if "albedo" not in face:
        return BoundaryCondition(kind=kind)
    albedo = np.asarray(_dataset(face, "albedo")[()], dtype=np.float64)
    if albedo.shape != (2,):
        raise ValueError(f"{name}/albedo must have shape (2,)")
    return BoundaryCondition(kind=kind, albedo=(float(albedo[0]), float(albedo[1])))


def _read_reactor_document(root: _Group) -> ReactorDocument:
    thermal = _group(root, "thermal_hydraulics") if "thermal_hydraulics" in root else None
    return ReactorDocument(
        reactor=_read_reactor(root),
        library=_read_library(root),
        thermal_hydraulics=None if thermal is None else _read_thermal_hydraulics(thermal),
        rod_banks=_read_rod_banks(root),
    )


def _read_reactor(root: _Group) -> ReactorDescription:
    geometry = _group(root, "geometry")
    faces = _group(root, "boundary_conditions")
    return ReactorDescription(
        width_x_cm=_float_tuple(geometry, "width_x"),
        width_y_cm=_float_tuple(geometry, "width_y"),
        width_z_cm=_float_tuple(geometry, "width_z"),
        composition_map=np.asarray(_dataset(geometry, "composition_map")[()], dtype=np.int64),
        nodes_per_assembly=_int_scalar(geometry, "nodes_per_assembly")
        if "nodes_per_assembly" in geometry
        else 1,
        x_minus=_face(faces, "x_minus"),
        x_plus=_face(faces, "x_plus"),
        y_minus=_face(faces, "y_minus"),
        y_plus=_face(faces, "y_plus"),
        z_minus=_face(faces, "z_minus"),
        z_plus=_face(faces, "z_plus"),
        exterior=_face(faces, "exterior") if "exterior" in faces else None,
    )


def _read_library(root: _Group) -> LibraryBinding:
    library = _group(root, "library")
    compositions = _group(root, "compositions")
    sets = _texts(compositions, "library_set")
    names = _texts(compositions, "library_composition")
    return LibraryBinding(
        library_file=Path(_text(library.attrs["path"])),
        compositions=tuple(
            InputComposition(library_set=set_name, library_composition=name)
            for set_name, name in zip(sets, names, strict=True)
        ),
    )


def _read_thermal_hydraulics(group: _Group) -> ThermalHydraulics:
    types = _group(group, "assembly_types")
    count = len(tuple(types.keys()))
    return ThermalHydraulics(
        channel_map=np.asarray(_dataset(group, "channel_map")[()], dtype=np.int64),
        first_heated_layer=_int_scalar(group, "first_heated_layer"),
        last_heated_layer=_int_scalar(group, "last_heated_layer"),
        bypass_fraction=_float_scalar(group, "bypass_fraction"),
        bypass_flow_area_m2=_optional_float(group, "bypass_flow_area"),
        bypass_wetted_perimeter_m=_optional_float(group, "bypass_wetted_perimeter"),
        assembly_types=tuple(
            _read_assembly_type(_group(types, str(index))) for index in range(count)
        ),
    )


def _read_assembly_type(group: _Group) -> AssemblyType:
    return AssemblyType(
        fuel_rod_count=_int_scalar(group, "fuel_rod_count"),
        guide_tube_count=_int_scalar(group, "guide_tube_count"),
        guide_tube_outer_radius_m=_float_scalar(group, "guide_tube_outer_radius"),
        pellet_radius_m=_float_scalar(group, "pellet_radius"),
        clad_inner_radius_m=_float_scalar(group, "clad_inner_radius"),
        clad_outer_radius_m=_float_scalar(group, "clad_outer_radius"),
        grid_elevation_m=_float_tuple(group, "grid_elevation"),
        grid_loss_coefficient=_float_tuple(group, "grid_loss_coefficient"),
        inlet_loss_coefficient=_float_scalar(group, "inlet_loss_coefficient"),
        outlet_loss_coefficient=_float_scalar(group, "outlet_loss_coefficient"),
        fuel_conductivity_model=FuelConductivityModel(
            _text(_dataset(group, "fuel_conductivity_model")[()])
        ),
        fuel_conductivity=_optional_float(group, "fuel_conductivity"),
        fuel_density_kg_m3=_optional_float(group, "fuel_density"),
        clad_conductivity_model=CladConductivityModel(
            _text(_dataset(group, "clad_conductivity_model")[()])
        ),
        clad_conductivity=_optional_float(group, "clad_conductivity"),
        gap_model=GapModel(_text(_dataset(group, "gap_model")[()])),
        gap_conductance=_optional_float(group, "gap_conductance"),
        gap_width_m=_optional_float(group, "gap_width"),
        gap_gas_mole_fractions=(
            _float_tuple(group, "gap_gas_mole_fractions")
            if "gap_gas_mole_fractions" in group
            else None
        ),
        fuel_emissivity=_optional_float(group, "fuel_emissivity"),
        clad_emissivity=_optional_float(group, "clad_emissivity"),
        rod_pitch_m=_optional_float(group, "rod_pitch"),
    )


def _int_rows(group: _Group, name: str) -> tuple[tuple[int, ...], ...]:
    """A two-dimensional integer dataset as rows of ints."""
    values = np.asarray(_dataset(group, name)[()], dtype=np.int64)
    if values.ndim != 2:
        raise ValueError(f"{name} must be a two-dimensional array")
    return tuple(tuple(int(value) for value in row) for row in values)


def _read_rod_banks(root: _Group) -> tuple[RodBank, ...]:
    """The rod banks of `/rod_banks/`, in the order of their group names; () when absent."""
    if "rod_banks" not in root:
        return ()
    group = _group(root, "rod_banks")
    return tuple(_read_rod_bank(_group(group, name)) for name in sorted(group.keys(), key=int))


def _read_rod_bank(group: _Group) -> RodBank:
    weights: tuple[tuple[float, float], ...] | None = None
    if "flux_weighting_factor" in group:
        factors = np.asarray(_dataset(group, "flux_weighting_factor")[()], dtype=np.float64)
        if factors.ndim != 2 or factors.shape[1] != 2:
            raise ValueError("flux_weighting_factor must have shape [Z][2]")
        weights = tuple((float(alpha1), float(alpha2)) for alpha1, alpha2 in factors)
    return RodBank(
        name=_text(_dataset(group, "name")[()]),
        assembly_positions=tuple((i, j) for i, j in _int_rows(group, "assembly_positions")),
        step_length_cm=_float_scalar(group, "step_length"),
        tip_elevation_at_step_zero_cm=_float_scalar(group, "tip_elevation_at_step_zero"),
        maximum_step=_float_scalar(group, "maximum_step"),
        zone_length_cm=_float_tuple(group, "zone_length"),
        rodded_composition=_int_rows(group, "rodded_composition"),
        flux_weighting_factor=weights,
    )


def _read_control_signals(group: _Group) -> ControlSignalsDocument:
    return ControlSignalsDocument(
        rod_bank_position=(
            _float_tuple(group, "rod_bank_position") if "rod_bank_position" in group else None
        ),
        pumps_at_rest=_texts(group, "pumps_at_rest") if "pumps_at_rest" in group else (),
        schedules=(_read_schedules(_group(group, "schedules")) if "schedules" in group else None),
    )


def _read_plant(root: _Group) -> loop.Plant:
    group = _group(root, "components")
    connections = _group(root, "connections")
    return loop.Plant(
        components={name: _read_component(_group(group, name)) for name in sorted(group.keys())},
        connections=tuple(zip(_texts(connections, "from"), _texts(connections, "to"), strict=True)),
        charging=(
            _read_record(_group(root, "charging"), loop.Charging) if "charging" in root else None
        ),
        heat_connections=(
            {
                name: _read_record(_group(root, f"heat_connections/{name}"), loop.HeatConnection)
                for name in sorted(_group(root, "heat_connections").keys())
            }
            if "heat_connections" in root
            else {}
        ),
        steam_side=_read_steam_side(_group(root, "steam_side")) if "steam_side" in root else None,
    )


def _read_steam_side(group: _Group) -> loop.SteamSide:
    names = sorted(_group(group, "valves").keys()) if "valves" in group else []
    return loop.SteamSide(
        feedwater=_read_record(_group(group, "feedwater"), loop.Feedwater),
        valves={
            name: _read_record(_group(group, f"valves/{name}"), loop.SteamValve) for name in names
        },
    )


def _read_component(group: _Group) -> loop.Component:
    kind = loop.COMPONENT_KINDS[_text(group.attrs["kind"])]
    return _read_record(group, kind)


def _read_record[T: DataclassInstance](group: _Group, cls: type[T]) -> T:
    """The dataclass `cls` of the members that `group` stores; the others take their defaults."""
    return cast(Callable[..., T], cls)(**_read_members(group, cls))


def _read_members(group: _Group, cls: type[DataclassInstance]) -> dict[str, object]:
    values: dict[str, object] = {}
    for stored in fields(cls):
        dataset = cast(str, stored.metadata[loop.DATASET])
        if dataset not in group:
            continue
        units = cast("str | None", stored.metadata[loop.UNITS])
        if dataset == loop.WALLS:
            walls = _group(group, dataset)
            values[stored.name] = {
                name: _read_record(_group(walls, name), loop.Wall) for name in sorted(walls.keys())
            }
        elif dataset in loop.RECORDS:
            values[stored.name] = _read_record(_group(group, dataset), loop.RECORDS[dataset])
        elif dataset.endswith("_curve"):
            curve = _group(group, dataset)
            values[stored.name] = loop.HomologousCurve(
                by_speed=_points(curve, "by_speed"),
                by_forward_flow=_points(curve, "by_forward_flow"),
                by_reversed_flow=_points(curve, "by_reversed_flow"),
            )
        else:
            values[stored.name] = _stored_value(group, dataset, units)
    return values


def _stored_value(group: _Group, name: str, units: str | None) -> object:
    """A stored string, integer or float; a scalar or an array."""
    value = np.asarray(_dataset(group, name)[()])
    if value.dtype.kind in "OSU":
        return _texts(group, name) if value.ndim else _text(_dataset(group, name)[()])
    if units is None:
        return _int_scalar(group, name)
    return _float_tuple(group, name) if value.ndim else _float_scalar(group, name)


def _points(group: _Group, name: str) -> tuple[loop.Point, ...]:
    values = np.asarray(_dataset(group, name)[()], dtype=np.float64)
    return tuple((float(argument), float(value)) for argument, value in values)


def _read_schedules(group: _Group) -> Schedules:
    banks: dict[int, KnobTable] = {}
    if "rod_banks" in group:
        bank_group = _group(group, "rod_banks")
        for name in sorted(bank_group.keys(), key=int):
            banks[int(name)] = _read_knob(_group(bank_group, name), "position")

    def knob(name: str, value_name: str) -> KnobTable | None:
        return _read_knob(_group(group, name), value_name) if name in group else None

    def by_hand(name: str) -> KnobTable | None:
        return knob(f"pressurizer/{name}", "fraction")

    def by_name(kind: str, value_name: str) -> dict[str, KnobTable]:
        names = sorted(_group(group, kind).keys()) if kind in group else []
        return {name: _read_knob(_group(group, f"{kind}/{name}"), value_name) for name in names}

    return Schedules(
        rod_banks=banks,
        boron_change=knob("boron", "change"),
        power_fraction=knob("power", "fraction"),
        heat_load_fraction=knob("heat_load", "fraction"),
        flow_fraction=knob("flow", "fraction"),
        pressure_change_pa=knob("pressure", "change"),
        pumps=_read_pumps(_group(group, "pumps")) if "pumps" in group else {},
        pressurizer_heaters=by_hand("heaters"),
        pressurizer_spray=by_hand("spray"),
        pressurizer_relief_valves=by_hand("relief_valves"),
        charging_flow_kg_s=knob("charging/flow", "flow"),
        charged_boron_ppm=knob("charging/boron", "boron"),
        auxiliary_spray=knob("charging/auxiliary_spray", "fraction"),
        letdown_flow_kg_s=knob("letdown/flow", "flow"),
        letdown_pressure_pa=knob("letdown/pressure", "pressure"),
        letdown_water_volume_m3=knob("letdown/water_volume", "water_volume"),
        valves=by_name("valves", "opening"),
        heaters=by_name("heaters", "fraction"),
        water_sources=by_name("water_sources", "fraction"),
        steam_demand=(
            SteamDemand(
                fraction=_read_knob(_group(group, "steam_demand"), "fraction"),
                hold_until_s=_optional_float(_group(group, "steam_demand"), "hold_until"),
            )
            if "steam_demand" in group
            else None
        ),
        steam_valves=by_name("steam_valves", "opening"),
        feedwater_temperature_k=knob("feedwater_temperature", "temperature"),
    )


def _read_pumps(group: _Group) -> dict[str, PumpSchedule]:
    pumps: dict[str, PumpSchedule] = {}
    for name in sorted(group.keys()):
        own = _group(group, name)
        pumps[name] = PumpSchedule(
            speed_fraction=_read_knob(own, "speed") if "speed" in own else None,
            trip_time_s=_optional_float(own, "trip_time"),
        )
    return pumps


def _read_knob(group: _Group, value_name: str) -> KnobTable:
    return KnobTable(time=_float_tuple(group, "time"), value=_float_tuple(group, value_name))


def _theta(group: _Group) -> float | tuple[float, ...] | None:
    if "theta" in group and np.asarray(_dataset(group, "theta")[()]).ndim == 1:
        return _float_tuple(group, "theta")
    return _optional_float(group, "theta")


def _read_transient(group: _Group) -> TransientOptions:
    return TransientOptions(
        step_end_time_s=_float_tuple(group, "step_end_time"),
        step_size_s=_float_tuple(group, "step_size"),
        field_time_s=_float_tuple(group, "field_time") if "field_time" in group else None,
        theta=_theta(group),
        xenon_samarium=_optional_enum(group, "xenon_samarium", PoisonMotion),
        power_control=_optional_enum(group, "power_control", PowerControl),
        exponential_transform=_optional_flag(group, "exponential_transform"),
        transform_exponent_limit=_optional_float(group, "transform_exponent_limit"),
        transform_step_ratio_limit=_optional_float(group, "transform_step_ratio_limit"),
        step_residual_tolerance=_optional_float(group, "step_residual_tolerance"),
        step_iteration_limit=_optional_int(group, "step_iteration_limit"),
        nodal_update_threshold=_optional_float(group, "nodal_update_threshold"),
        nodal_update_tolerance=_optional_float(group, "nodal_update_tolerance"),
        nodal_update_limit=_optional_int(group, "nodal_update_limit"),
        delayed_fractions=_optional_enum(group, "delayed_fractions", DelayedFractions),
        coupled_tolerance=_optional_float(group, "coupled_tolerance"),
        coupled_pass_limit=_optional_int(group, "coupled_pass_limit"),
        coupling_sequence=_optional_enum(group, "coupling_sequence", CouplingSequence),
        decay_heat=_optional_flag(group, "decay_heat"),
        step_control=_optional_flag(group, "step_control"),
        step_power_change_limit=_optional_float(group, "step_power_change_limit"),
        step_halving_limit=_optional_int(group, "step_halving_limit"),
        step_easy_count=_optional_int(group, "step_easy_count"),
    )


def _read_operating_state(root: _Group) -> OperatingState:
    return OperatingState(
        thermal_power_w=_float_scalar(root, "thermal_power"),
        boron_ppm=_node_value(root, "boron"),
        doppler_temperature_k=_optional_node_value(root, "doppler_temperature"),
        moderator_density_kg_m3=_optional_node_value(root, "moderator_density"),
        moderator_temperature_k=_optional_node_value(root, "moderator_temperature"),
        system_pressure_pa=_optional_float(root, "system_pressure"),
        inlet_temperature_k=_optional_float(root, "inlet_temperature"),
        core_flow_kg_s=_optional_float(root, "core_flow"),
        xenon_density_cm3=_optional_node_value(root, "xenon_density"),
        samarium_density_cm3=_optional_node_value(root, "samarium_density"),
        iodine_density_cm3=_optional_node_value(root, "iodine_density"),
        promethium_density_cm3=_optional_node_value(root, "promethium_density"),
    )


def _optional_node_value(group: _Group, name: str) -> NodeValue | None:
    return _node_value(group, name) if name in group else None


def _optional_float(group: _Group, name: str) -> float | None:
    return _float_scalar(group, name) if name in group else None


def _optional_int(group: _Group, name: str) -> int | None:
    return _int_scalar(group, name) if name in group else None


def _optional_enum[E: StrEnum](group: _Group, name: str, enum: type[E]) -> E | None:
    if name not in group:
        return None
    return enum(_text(_dataset(group, name)[()]))


def _optional_flag(group: _Group, name: str) -> bool | None:
    """A 0/1 integer member, read as a bool; None when absent."""
    if name not in group:
        return None
    value = _int_scalar(group, name)
    if value not in (0, 1):
        raise ValueError(f"{name} must be 0 or 1")
    return value == 1


def _read_solver_options(group: _Group) -> SolverOptions:
    return SolverOptions(
        kernel=_optional_enum(group, "kernel", KernelChoice),
        kernel_switch_threshold=_optional_float(group, "kernel_switch_threshold"),
        transverse_leakage=_optional_enum(group, "transverse_leakage", TransverseLeakage),
        wielandt_shift_rule=_optional_enum(group, "wielandt_shift_rule", WielandtShiftRule),
        wielandt_shift=_optional_float(group, "wielandt_shift"),
        eigenvalue_tolerance=_optional_float(group, "eigenvalue_tolerance"),
        fission_source_l2_tolerance=_optional_float(group, "fission_source_l2_tolerance"),
        fission_source_linf_tolerance=_optional_float(group, "fission_source_linf_tolerance"),
        inner_reduction=_optional_float(group, "inner_reduction"),
        inner_iteration_limit=_optional_int(group, "inner_iteration_limit"),
        outer_iteration_limit=_optional_int(group, "outer_iteration_limit"),
        nodal_update_period=_optional_int(group, "nodal_update_period"),
        coupling_relaxation=_optional_float(group, "coupling_relaxation"),
        adjoint=_optional_flag(group, "adjoint"),
        cusping_correction=_optional_flag(group, "cusping_correction"),
        cusping_meshes=_optional_int(group, "cusping_meshes"),
    )


def _read_coupling_options(group: _Group) -> CouplingOptions:
    return CouplingOptions(
        feedback=_optional_flag(group, "feedback"),
        field_tolerance=_optional_float(group, "field_tolerance"),
        fuel_rod_tolerance=_optional_float(group, "fuel_rod_tolerance"),
        channel_tolerance=_optional_float(group, "channel_tolerance"),
        initial_power_shape=_optional_enum(group, "initial_power_shape", InitialPowerShape),
        power_relaxation=_optional_float(group, "power_relaxation"),
        inlet_flow_split=_optional_enum(group, "inlet_flow_split", InletFlowSplit),
        friction_coefficient=_optional_float(group, "friction_coefficient"),
        friction_exponent=_optional_float(group, "friction_exponent"),
        direct_heating_fraction=_optional_float(group, "direct_heating_fraction"),
        doppler_weight=_optional_float(group, "doppler_weight"),
        pellet_rings=_optional_int(group, "pellet_rings"),
        clad_rings=_optional_int(group, "clad_rings"),
    )


def _read_critical_boron_options(group: _Group) -> CriticalBoronOptions:
    return CriticalBoronOptions(
        critical_boron_search=_optional_flag(group, "critical_boron_search"),
        target_eigenvalue=_optional_float(group, "target_eigenvalue"),
        boron_worth_estimate=_optional_float(group, "boron_worth_estimate"),
        boron_step_limit=_optional_float(group, "boron_step_limit"),
        boron_tolerance=_optional_float(group, "boron_tolerance"),
    )


def _read_settings(group: _Group) -> SettingsDocument:
    return SettingsDocument(
        solver_options=_read_solver_options(group),
        coupling_options=_read_coupling_options(group),
        critical_boron_options=_read_critical_boron_options(group),
        allow_table_clamps=_optional_flag(group, "allow_table_clamps"),
        xenon_samarium=_optional_enum(group, "xenon_samarium", PoisonOption),
        transient=(_read_transient(_group(group, "transient")) if "transient" in group else None),
    )
