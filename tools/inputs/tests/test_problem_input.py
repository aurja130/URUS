# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Round-trip and raw-layout tests for the problem input (format version 3)."""

from __future__ import annotations

import dataclasses
import itertools
from collections.abc import Callable
from pathlib import Path
from typing import Any, Protocol, cast

import h5py
import numpy as np
import pytest
from numpy.testing import assert_array_equal
from numpy.typing import NDArray

from tools.inputs import problem_input as pi
from tools.inputs import second_plant, zion_plant

# B009: attribute access would fail basedpyright, since the stubs lack `ExternalLink`.
_EXTERNAL_LINK = cast(Callable[[str, str], object], getattr(h5py, "ExternalLink"))  # noqa: B009

SHAPE = (2, 3, 4)  # composition map and node arrays, [z][y][x]
FACES = ("x_minus", "x_plus", "y_minus", "y_plus", "z_minus", "z_plus")
NODE_FIELDS = (
    "doppler_temperature_k",
    "moderator_density_kg_m3",
    "moderator_temperature_k",
    "boron_ppm",
)
SOLVER_KEYS = {
    "kernel",
    "kernel_switch_threshold",
    "transverse_leakage",
    "wielandt_shift_rule",
    "wielandt_shift",
    "eigenvalue_tolerance",
    "fission_source_l2_tolerance",
    "fission_source_linf_tolerance",
    "inner_reduction",
    "inner_iteration_limit",
    "outer_iteration_limit",
    "nodal_update_period",
    "coupling_relaxation",
    "adjoint",
}
COUPLING_KEYS = {
    "feedback",
    "field_tolerance",
    "fuel_rod_tolerance",
    "channel_tolerance",
    "initial_power_shape",
    "power_relaxation",
    "inlet_flow_split",
    "friction_coefficient",
    "friction_exponent",
    "direct_heating_fraction",
    "doppler_weight",
    "pellet_rings",
    "clad_rings",
}
VACUUM = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
LIBRARY = pi.LibraryBinding(
    library_file=Path("nodal_library.h5"),
    compositions=(
        pi.InputComposition(library_set="test_set", library_composition="fuel"),
        pi.InputComposition(library_set="test_set", library_composition="reflector"),
    ),
)
SOLVER_OPTION_CASES: list[tuple[str, object]] = [
    ("kernel", pi.KernelChoice.FINITE_DIFFERENCE),
    ("kernel", pi.KernelChoice.NEM),
    ("kernel", pi.KernelChoice.ANM),
    ("kernel", pi.KernelChoice.HYBRID),
    ("kernel_switch_threshold", 0.05),
    ("transverse_leakage", pi.TransverseLeakage.FLAT),
    ("transverse_leakage", pi.TransverseLeakage.QUADRATIC),
    ("wielandt_shift_rule", pi.WielandtShiftRule.SAFEGUARDED),
    ("wielandt_shift_rule", pi.WielandtShiftRule.PARCS),
    ("wielandt_shift", 0.1),
    ("eigenvalue_tolerance", 1.0e-7),
    ("fission_source_l2_tolerance", 1.0e-6),
    ("fission_source_linf_tolerance", 1.0e-5),
    ("inner_reduction", 0.001),
    ("coupling_relaxation", 0.5),
    ("inner_iteration_limit", 3),
    ("outer_iteration_limit", 50),
    ("nodal_update_period", 2),
    ("adjoint", False),
    ("adjoint", True),
]
COUPLING_OPTION_CASES: list[tuple[str, object]] = [
    ("feedback", False),
    ("feedback", True),
    ("field_tolerance", 1.0e-3),
    ("fuel_rod_tolerance", 2.0e-3),
    ("channel_tolerance", 1.0e-9),
    ("initial_power_shape", pi.InitialPowerShape.COSINE),
    ("initial_power_shape", pi.InitialPowerShape.FLAT),
    ("power_relaxation", 0.7),
    ("inlet_flow_split", pi.InletFlowSplit.EQUAL_PRESSURE_DROP),
    ("inlet_flow_split", pi.InletFlowSplit.UNIFORM_MASS_FLUX),
    ("friction_coefficient", 0.2),
    ("friction_exponent", 0.25),
    ("direct_heating_fraction", 0.03),
    ("doppler_weight", 0.5),
    ("pellet_rings", 10),
    ("clad_rings", 3),
]
CRITICAL_BORON_OPTION_CASES: list[tuple[str, object]] = [
    ("critical_boron_search", False),
    ("critical_boron_search", True),
    ("target_eigenvalue", 0.98),
    ("boron_worth_estimate", 1.2e-4),
    ("boron_step_limit", 250.0),
    ("boron_tolerance", 0.01),
]
CRITICAL_BORON_KEYS = {
    "critical_boron_search",
    "target_eigenvalue",
    "boron_worth_estimate",
    "boron_step_limit",
    "boron_tolerance",
}
PLANT = pi.PlantDocument(zion_plant.plant(3.6576, merged=True))
# Every subset of the documents may be linked; the rest are written in place.
LINKED_CASES: list[tuple[pi.DocumentKind, ...]] = [
    subset
    for size in range(len(pi.DocumentKind) + 1)
    for subset in itertools.combinations(pi.DocumentKind, size)
]


class _LinkGroup(Protocol):
    """`h5py.Group.get` with `getlink`, which the installed h5py stubs omit."""

    def get(self, name: str, /, *, getlink: bool) -> object: ...


class _Link(Protocol):
    @property
    def filename(self) -> str: ...

    @property
    def path(self) -> str: ...


def _zero_map() -> NDArray[np.int64]:
    return np.zeros(SHAPE, dtype=np.int64)


def _field(base: float) -> NDArray[np.float64]:
    """Distinct node values in [z][y][x] order, starting at `base`."""
    return base + 0.5 * np.arange(24, dtype=np.float64).reshape(SHAPE)


def _reactor(composition_map: NDArray[np.int64]) -> pi.ReactorDescription:
    """Vacuum on every bounding face, no exterior; widths follow the map shape."""
    nz, ny, nx = composition_map.shape
    return pi.ReactorDescription(
        width_x_cm=tuple(1.5 + 0.25 * i for i in range(nx)),
        width_y_cm=tuple(2.0 + 0.5 * j for j in range(ny)),
        width_z_cm=tuple(10.0 + k for k in range(nz)),
        composition_map=composition_map,
        x_minus=VACUUM,
        x_plus=VACUUM,
        y_minus=VACUUM,
        y_plus=VACUUM,
        z_minus=VACUUM,
        z_plus=VACUUM,
    )


def _scalar_state() -> pi.OperatingState:
    return pi.OperatingState(
        thermal_power_w=1.0e6,
        doppler_temperature_k=900.0,
        moderator_density_kg_m3=740.0,
        moderator_temperature_k=580.0,
        boron_ppm=0.0,
    )


def _feedback_state() -> pi.OperatingState:
    """The feedback-1 form: no node temperatures or density; a pressure, inlet and core flow."""
    return pi.OperatingState(
        thermal_power_w=3.0e9,
        boron_ppm=600.0,
        system_pressure_pa=15.5e6,
        inlet_temperature_k=560.0,
        core_flow_kg_s=1.8e4,
    )


def _problem(reactor: pi.ReactorDescription) -> pi.ProblemInput:
    """A problem input with the reactor and operating state documents only."""
    return pi.ProblemInput(
        reactor=pi.ReactorDocument(reactor=reactor, library=LIBRARY),
        operating_state=pi.OperatingStateDocument(operating_state=_scalar_state()),
    )


def _minimal_problem() -> pi.ProblemInput:
    return _problem(_reactor(_zero_map()))


def _with_state(problem: pi.ProblemInput, state: pi.OperatingState) -> pi.ProblemInput:
    return dataclasses.replace(problem, operating_state=pi.OperatingStateDocument(state))


def _with_settings(problem: pi.ProblemInput, settings: pi.SettingsDocument) -> pi.ProblemInput:
    return dataclasses.replace(problem, settings=settings)


def _assembly_types() -> tuple[pi.AssemblyType, ...]:
    """A fink/gas assembly with the model-dependent members set, and a constant one without."""
    fink_gas = pi.AssemblyType(
        fuel_rod_count=264,
        guide_tube_count=24,
        guide_tube_outer_radius_m=0.00613,
        pellet_radius_m=0.00410,
        clad_inner_radius_m=0.00418,
        clad_outer_radius_m=0.00475,
        grid_elevation_m=(0.1, 0.6, 1.1),
        grid_loss_coefficient=(0.5, 0.6, 0.7),
        inlet_loss_coefficient=0.3,
        outlet_loss_coefficient=0.4,
        fuel_conductivity_model=pi.FuelConductivityModel.FINK,
        fuel_density_kg_m3=10_400.0,
        clad_conductivity_model=pi.CladConductivityModel.MATPRO,
        gap_model=pi.GapModel.GAS,
        gap_width_m=8.0e-5,
        gap_gas_mole_fractions=(0.0, 0.0, 0.0, 1.0, 0.0),
        fuel_emissivity=0.8,
        clad_emissivity=0.8,
    )
    constant = pi.AssemblyType(
        fuel_rod_count=0,
        guide_tube_count=0,
        guide_tube_outer_radius_m=0.00613,
        pellet_radius_m=0.00410,
        clad_inner_radius_m=0.00418,
        clad_outer_radius_m=0.00475,
        grid_elevation_m=(),
        grid_loss_coefficient=(),
        inlet_loss_coefficient=0.0,
        outlet_loss_coefficient=0.0,
        fuel_conductivity_model=pi.FuelConductivityModel.CONSTANT,
        fuel_conductivity=3.0,
        clad_conductivity_model=pi.CladConductivityModel.CONSTANT,
        clad_conductivity=21.0,
        gap_model=pi.GapModel.CONSTANT,
        gap_conductance=5000.0,
    )
    return (fink_gas, constant)


def _thermal_hydraulics() -> pi.ThermalHydraulics:
    return pi.ThermalHydraulics(
        channel_map=np.array([[0, 0, 1, 1], [0, 0, 1, 1], [2, 2, 1, 1]], dtype=np.int64),
        first_heated_layer=1,
        last_heated_layer=2,
        bypass_fraction=0.02,
        bypass_flow_area_m2=1.0e-3,
        bypass_wetted_perimeter_m=0.25,
        assembly_types=_assembly_types(),
    )


def _coupling_options() -> pi.CouplingOptions:
    return pi.CouplingOptions(
        feedback=True,
        field_tolerance=1.0e-3,
        fuel_rod_tolerance=2.0e-3,
        channel_tolerance=1.0e-9,
        initial_power_shape=pi.InitialPowerShape.FLAT,
        power_relaxation=0.7,
        inlet_flow_split=pi.InletFlowSplit.UNIFORM_MASS_FLUX,
        friction_coefficient=0.2,
        friction_exponent=0.25,
        direct_heating_fraction=0.03,
        doppler_weight=0.5,
        pellet_rings=10,
        clad_rings=3,
    )


def _full_problem() -> pi.ProblemInput:
    """Every document set: mixed faces, an exterior, array node states with a NaN."""
    composition_map = _zero_map()
    composition_map[1] = 1
    composition_map[0, 0, 0] = -1
    doppler = _field(900.0)
    doppler[0, 0, 0] = np.nan
    reactor = dataclasses.replace(
        _reactor(composition_map),
        x_minus=pi.BoundaryCondition(pi.BoundaryKind.ALBEDO, albedo=(0.25, 0.5)),
        x_plus=pi.BoundaryCondition(pi.BoundaryKind.REFLECTIVE),
        y_minus=pi.BoundaryCondition(pi.BoundaryKind.ALBEDO, albedo=(0.1, 0.2)),
        y_plus=pi.BoundaryCondition(pi.BoundaryKind.ZERO_FLUX),
        z_minus=pi.BoundaryCondition(pi.BoundaryKind.ALBEDO, albedo=(0.3, 0.4)),
        exterior=pi.BoundaryCondition(pi.BoundaryKind.ALBEDO, albedo=(0.0, 0.125)),
    )
    return pi.ProblemInput(
        reactor=pi.ReactorDocument(reactor=reactor, library=LIBRARY),
        operating_state=pi.OperatingStateDocument(
            operating_state=pi.OperatingState(
                thermal_power_w=3.0e9,
                doppler_temperature_k=doppler,
                moderator_density_kg_m3=740.0,
                moderator_temperature_k=_field(580.0),
                boron_ppm=600.0,
            ),
        ),
        control_signals=pi.ControlSignalsDocument(),
        settings=pi.SettingsDocument(
            solver_options=pi.SolverOptions(
                kernel=pi.KernelChoice.NEM,
                kernel_switch_threshold=0.02,
                transverse_leakage=pi.TransverseLeakage.FLAT,
                wielandt_shift_rule=pi.WielandtShiftRule.PARCS,
                wielandt_shift=0.05,
                eigenvalue_tolerance=1.0e-6,
                fission_source_l2_tolerance=1.0e-5,
                fission_source_linf_tolerance=1.0e-4,
                inner_reduction=0.1,
                inner_iteration_limit=2,
                outer_iteration_limit=500,
                nodal_update_period=3,
                coupling_relaxation=0.8,
                adjoint=True,
            ),
            allow_table_clamps=True,
        ),
        plant=PLANT,
    )


def _coupled_problem() -> pi.ProblemInput:
    """Feedback on: the feedback-1 operating state, the thermal-hydraulic description and
    every coupling option."""
    full = _full_problem()
    reactor = dataclasses.replace(full.reactor, thermal_hydraulics=_thermal_hydraulics())
    return pi.ProblemInput(
        reactor=reactor,
        operating_state=pi.OperatingStateDocument(_feedback_state()),
        control_signals=pi.ControlSignalsDocument(),
        settings=pi.SettingsDocument(coupling_options=_coupling_options()),
        plant=PLANT,
    )


def _round_trip(tmp_path: Path, problem: pi.ProblemInput) -> pi.ProblemInput:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(problem, path)
    return pi.read_problem_input(path)


def _document_files(
    folder: Path,
    kinds: tuple[pi.DocumentKind, ...],
) -> dict[pi.DocumentKind, Path]:
    folder.mkdir(parents=True, exist_ok=True)
    return {kind: folder / f"{kind.value}.h5" for kind in kinds}


def _faces(reactor: pi.ReactorDescription) -> tuple[pi.BoundaryCondition | None, ...]:
    return (
        reactor.x_minus,
        reactor.x_plus,
        reactor.y_minus,
        reactor.y_plus,
        reactor.z_minus,
        reactor.z_plus,
        reactor.exterior,
    )


def _assert_node_same(actual: pi.NodeValue, expected: pi.NodeValue) -> None:
    """An array must match in shape and dtype; a scalar must not match an array."""
    if isinstance(expected, np.ndarray):
        assert isinstance(actual, np.ndarray)
        assert_array_equal(actual, expected, strict=True)
    else:
        assert not isinstance(actual, np.ndarray)
        assert actual == expected


def _assert_optional_node_same(
    actual: pi.NodeValue | None,
    expected: pi.NodeValue | None,
) -> None:
    if expected is None:
        assert actual is None
    else:
        assert actual is not None
        _assert_node_same(actual, expected)


def _assert_thermal_same(
    actual: pi.ThermalHydraulics | None,
    expected: pi.ThermalHydraulics | None,
) -> None:
    if expected is None:
        assert actual is None
        return
    assert actual is not None
    assert_array_equal(actual.channel_map, expected.channel_map, strict=True)
    assert actual.first_heated_layer == expected.first_heated_layer
    assert actual.last_heated_layer == expected.last_heated_layer
    assert actual.bypass_fraction == expected.bypass_fraction
    assert actual.bypass_flow_area_m2 == expected.bypass_flow_area_m2
    assert actual.bypass_wetted_perimeter_m == expected.bypass_wetted_perimeter_m
    assert actual.assembly_types == expected.assembly_types


def _assert_same(actual: pi.ProblemInput, expected: pi.ProblemInput) -> None:
    """Compare field by field: `==` is ambiguous for the NumPy-valued fields."""
    got, want = actual.reactor.reactor, expected.reactor.reactor
    assert got.width_x_cm == want.width_x_cm
    assert got.width_y_cm == want.width_y_cm
    assert got.width_z_cm == want.width_z_cm
    assert_array_equal(got.composition_map, want.composition_map, strict=True)
    assert _faces(got) == _faces(want)
    assert actual.reactor.library == expected.reactor.library
    assert actual.reactor.rod_banks == expected.reactor.rod_banks
    _assert_thermal_same(actual.reactor.thermal_hydraulics, expected.reactor.thermal_hydraulics)
    state = actual.operating_state.operating_state
    want_state = expected.operating_state.operating_state
    assert state.thermal_power_w == want_state.thermal_power_w
    _assert_optional_node_same(state.doppler_temperature_k, want_state.doppler_temperature_k)
    _assert_optional_node_same(state.moderator_density_kg_m3, want_state.moderator_density_kg_m3)
    _assert_optional_node_same(state.moderator_temperature_k, want_state.moderator_temperature_k)
    _assert_node_same(state.boron_ppm, want_state.boron_ppm)
    assert state.system_pressure_pa == want_state.system_pressure_pa
    assert state.inlet_temperature_k == want_state.inlet_temperature_k
    assert state.core_flow_kg_s == want_state.core_flow_kg_s
    assert actual.control_signals == expected.control_signals
    assert actual.settings == expected.settings
    assert actual.plant == expected.plant


def _group(parent: h5py.Group, name: str) -> h5py.Group:
    member = parent[name]
    assert isinstance(member, h5py.Group)
    return member


def _dataset(parent: h5py.Group, name: str) -> h5py.Dataset:
    member = parent[name]
    assert isinstance(member, h5py.Dataset)
    return member


def _external_link(parent: h5py.Group, name: str) -> _Link:
    link = cast(_LinkGroup, parent).get(name, getlink=True)
    assert hasattr(link, "filename")
    return cast(_Link, link)


def _attr(member: h5py.Group | h5py.Dataset, name: str) -> object:
    value: object = member.attrs[name]
    return value


def _text(value: object) -> str:
    assert isinstance(value, bytes | str)
    return value.decode() if isinstance(value, bytes) else value


def _check_node_dataset(
    group: h5py.Group,
    name: str,
    shape: tuple[int, ...],
    units: str,
) -> None:
    dataset = _dataset(group, name)
    assert dataset.dtype == np.float64
    assert dataset.shape == shape
    assert _attr(dataset, "units") == units


def _scalar(dataset: h5py.Dataset) -> float:
    value = np.asarray(dataset[()])
    assert value.ndim == 0
    return float(value)


@pytest.mark.parametrize("kind", list(pi.BoundaryKind))
@pytest.mark.parametrize("face", FACES)
def test_every_face_and_kind_round_trips(
    tmp_path: Path,
    face: str,
    kind: pi.BoundaryKind,
) -> None:
    albedo = (0.25, 0.5) if kind is pi.BoundaryKind.ALBEDO else None
    condition = pi.BoundaryCondition(kind, albedo=albedo)
    expected = _problem(dataclasses.replace(_reactor(_zero_map()), **{face: condition}))
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize("kind", list(pi.BoundaryKind))
def test_every_exterior_kind_round_trips(tmp_path: Path, kind: pi.BoundaryKind) -> None:
    composition_map = _zero_map()
    composition_map[0, 0, 0] = -1
    albedo = (0.5, 0.0) if kind is pi.BoundaryKind.ALBEDO else None
    exterior = pi.BoundaryCondition(kind, albedo=albedo)
    expected = _problem(dataclasses.replace(_reactor(composition_map), exterior=exterior))
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize("nodes_per_assembly", [1, 2, 8])
def test_nodes_per_assembly_round_trips(tmp_path: Path, nodes_per_assembly: int) -> None:
    reactor = dataclasses.replace(_reactor(_zero_map()), nodes_per_assembly=nodes_per_assembly)
    expected = _problem(reactor)
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize("field_name", NODE_FIELDS)
@pytest.mark.parametrize("array_valued", [False, True])
def test_node_state_round_trips_as_scalar_or_array(
    tmp_path: Path,
    field_name: str,
    array_valued: bool,
) -> None:
    value: pi.NodeValue = _field(700.0) if array_valued else 700.0
    state = dataclasses.replace(_scalar_state(), **{field_name: value})
    expected = _with_state(_minimal_problem(), state)
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize(("option_name", "value"), SOLVER_OPTION_CASES)
def test_each_solver_option_round_trips_alone(
    tmp_path: Path,
    option_name: str,
    value: object,
) -> None:
    options = dataclasses.replace(pi.SolverOptions(), **{option_name: value})
    expected = _with_settings(_minimal_problem(), pi.SettingsDocument(solver_options=options))
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize(("option_name", "value"), COUPLING_OPTION_CASES)
def test_each_coupling_option_round_trips_alone(
    tmp_path: Path,
    option_name: str,
    value: object,
) -> None:
    options = dataclasses.replace(pi.CouplingOptions(), **{option_name: value})
    expected = _with_settings(_minimal_problem(), pi.SettingsDocument(coupling_options=options))
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize(("option_name", "value"), CRITICAL_BORON_OPTION_CASES)
def test_each_critical_boron_option_round_trips_alone(
    tmp_path: Path,
    option_name: str,
    value: object,
) -> None:
    options = dataclasses.replace(pi.CriticalBoronOptions(), **{option_name: value})
    settings = pi.SettingsDocument(critical_boron_options=options)
    expected = _with_settings(_minimal_problem(), settings)
    _assert_same(_round_trip(tmp_path, expected), expected)


def test_full_problem_round_trips(tmp_path: Path) -> None:
    expected = _full_problem()
    _assert_same(_round_trip(tmp_path, expected), expected)


def test_feedback_one_problem_round_trips(tmp_path: Path) -> None:
    expected = _coupled_problem()
    _assert_same(_round_trip(tmp_path, expected), expected)


def test_feedback_one_operating_state_writes_exactly_its_members(tmp_path: Path) -> None:
    expected = _with_state(_minimal_problem(), _feedback_state())
    path = tmp_path / "problem.h5"
    pi.write_problem_input(expected, path)
    with h5py.File(str(path), "r") as file:
        state = _group(file, "operating_state")
        assert set(state.keys()) == {
            "thermal_power",
            "boron",
            "system_pressure",
            "inlet_temperature",
            "core_flow",
        }
        _check_node_dataset(state, "thermal_power", (), "W")
        _check_node_dataset(state, "boron", (), "ppm")
        _check_node_dataset(state, "system_pressure", (), "Pa")
        _check_node_dataset(state, "inlet_temperature", (), "K")
        _check_node_dataset(state, "core_flow", (), "kg s^-1")
    _assert_same(pi.read_problem_input(path), expected)


def test_thermal_hydraulics_raw_layout_matches_contract_section_6(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_coupled_problem(), path)
    with h5py.File(str(path), "r") as file:
        group = _group(_group(file, "reactor"), "thermal_hydraulics")
        assert set(group.keys()) == {
            "channel_map",
            "first_heated_layer",
            "last_heated_layer",
            "bypass_fraction",
            "bypass_flow_area",
            "bypass_wetted_perimeter",
            "assembly_types",
        }
        assert _dataset(group, "channel_map").dtype.kind == "i"
        assert _dataset(group, "channel_map").shape == (3, 4)
        assert _dataset(group, "first_heated_layer").dtype.kind == "i"
        _check_node_dataset(group, "bypass_fraction", (), "1")
        _check_node_dataset(group, "bypass_flow_area", (), "m^2")
        _check_node_dataset(group, "bypass_wetted_perimeter", (), "m")
        types = _group(group, "assembly_types")
        assert set(types.keys()) == {"0", "1"}

        fink_gas = _group(types, "0")
        assert set(fink_gas.keys()) == {
            "fuel_rod_count",
            "guide_tube_count",
            "guide_tube_outer_radius",
            "pellet_radius",
            "clad_inner_radius",
            "clad_outer_radius",
            "grid_elevation",
            "grid_loss_coefficient",
            "inlet_loss_coefficient",
            "outlet_loss_coefficient",
            "fuel_conductivity_model",
            "fuel_density",
            "clad_conductivity_model",
            "gap_model",
            "gap_width",
            "gap_gas_mole_fractions",
            "fuel_emissivity",
            "clad_emissivity",
        }
        assert _dataset(fink_gas, "fuel_rod_count").dtype.kind == "i"
        _check_node_dataset(fink_gas, "guide_tube_outer_radius", (), "m")
        _check_node_dataset(fink_gas, "grid_elevation", (3,), "m")
        _check_node_dataset(fink_gas, "grid_loss_coefficient", (3,), "1")
        _check_node_dataset(fink_gas, "fuel_density", (), "kg m^-3")
        _check_node_dataset(fink_gas, "gap_gas_mole_fractions", (5,), "1")
        assert _text(_dataset(fink_gas, "fuel_conductivity_model")[()]) == "fink"
        assert _text(_dataset(fink_gas, "gap_model")[()]) == "gas"

        constant = _group(types, "1")
        assert set(constant.keys()) == {
            "fuel_rod_count",
            "guide_tube_count",
            "guide_tube_outer_radius",
            "pellet_radius",
            "clad_inner_radius",
            "clad_outer_radius",
            "grid_elevation",
            "grid_loss_coefficient",
            "inlet_loss_coefficient",
            "outlet_loss_coefficient",
            "fuel_conductivity_model",
            "fuel_conductivity",
            "clad_conductivity_model",
            "clad_conductivity",
            "gap_model",
            "gap_conductance",
        }
        _check_node_dataset(constant, "grid_elevation", (0,), "m")
        _check_node_dataset(constant, "gap_conductance", (), "W m^-2 K^-1")
        _check_node_dataset(constant, "fuel_conductivity", (), "W m^-1 K^-1")


def test_coupling_options_are_stored_with_their_types_and_units(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_coupled_problem(), path)
    with h5py.File(str(path), "r") as file:
        settings = _group(file, "settings")
        assert set(settings.keys()) == COUPLING_KEYS
        assert _dataset(settings, "feedback").dtype.kind == "i"
        assert _scalar(_dataset(settings, "feedback")) == 1
        assert _dataset(settings, "pellet_rings").dtype.kind == "i"
        assert _dataset(settings, "clad_rings").dtype.kind == "i"
        for name in (
            "field_tolerance",
            "fuel_rod_tolerance",
            "channel_tolerance",
            "power_relaxation",
            "friction_coefficient",
            "friction_exponent",
            "direct_heating_fraction",
            "doppler_weight",
        ):
            dataset = _dataset(settings, name)
            assert dataset.dtype == np.float64
            assert dataset.shape == ()
            assert "units" not in dataset.attrs
        assert _text(_dataset(settings, "initial_power_shape")[()]) == "flat"
        assert _text(_dataset(settings, "inlet_flow_split")[()]) == "uniform_mass_flux"


def test_critical_boron_options_are_stored_with_their_types_and_units(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    options = pi.CriticalBoronOptions(
        critical_boron_search=True,
        target_eigenvalue=1.0,
        boron_worth_estimate=1.0e-4,
        boron_step_limit=500.0,
        boron_tolerance=0.05,
    )
    settings = pi.SettingsDocument(critical_boron_options=options)
    pi.write_problem_input(_with_settings(_minimal_problem(), settings), path)
    with h5py.File(str(path), "r") as file:
        group = _group(file, "settings")
        assert set(group.keys()) == CRITICAL_BORON_KEYS
        search = _dataset(group, "critical_boron_search")
        assert search.dtype == np.dtype(np.int64)
        assert _scalar(search) == 1
        for name in CRITICAL_BORON_KEYS - {"critical_boron_search"}:
            dataset = _dataset(group, name)
            assert dataset.dtype == np.float64
            assert dataset.shape == ()
            assert "units" not in dataset.attrs


def test_critical_boron_options_are_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    options = pi.CriticalBoronOptions(boron_tolerance=0.01)
    settings = pi.SettingsDocument(critical_boron_options=options)
    pi.write_problem_input(_with_settings(_minimal_problem(), settings), path)
    with h5py.File(str(path), "r") as file:
        assert set(_group(file, "settings").keys()) == {"boron_tolerance"}


def test_feedback_outside_zero_or_one_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    settings = pi.SettingsDocument(coupling_options=pi.CouplingOptions(feedback=True))
    pi.write_problem_input(_with_settings(_minimal_problem(), settings), path)
    with h5py.File(str(path), "r+") as file:
        group = _group(file, "settings")
        del group["feedback"]
        group.create_dataset("feedback", data=np.asarray(2, dtype=np.int64))
    with pytest.raises(ValueError, match="feedback must be 0 or 1"):
        pi.read_problem_input(path)


def test_transverse_leakage_is_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    settings = pi.SettingsDocument(solver_options=pi.SolverOptions(kernel=pi.KernelChoice.NEM))
    pi.write_problem_input(_with_settings(_minimal_problem(), settings), path)
    with h5py.File(str(path), "r") as file:
        assert "transverse_leakage" not in _group(file, "settings")


def test_wielandt_shift_rule_is_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    settings = pi.SettingsDocument(solver_options=pi.SolverOptions(kernel=pi.KernelChoice.NEM))
    pi.write_problem_input(_with_settings(_minimal_problem(), settings), path)
    with h5py.File(str(path), "r") as file:
        assert "wielandt_shift_rule" not in _group(file, "settings")


def test_minimal_problem_round_trips_with_absent_optional_documents(tmp_path: Path) -> None:
    expected = _minimal_problem()
    actual = _round_trip(tmp_path, expected)
    _assert_same(actual, expected)
    assert actual.reactor.reactor.exterior is None
    assert actual.reactor.thermal_hydraulics is None
    assert actual.control_signals is None
    assert actual.settings is None


@pytest.mark.parametrize("allow", [None, False, True])
def test_allow_table_clamps_round_trips(tmp_path: Path, allow: bool | None) -> None:
    expected = _with_settings(_minimal_problem(), pi.SettingsDocument(allow_table_clamps=allow))
    actual = _round_trip(tmp_path, expected)
    assert actual.settings == expected.settings
    with h5py.File(str(tmp_path / "problem.h5"), "r") as file:
        settings = _group(file, "settings")
        if allow is None:
            assert "allow_table_clamps" not in settings
        else:
            assert _scalar(_dataset(settings, "allow_table_clamps")) == int(allow)


def test_empty_control_signals_round_trip(tmp_path: Path) -> None:
    expected = dataclasses.replace(
        _minimal_problem(),
        control_signals=pi.ControlSignalsDocument(),
    )
    actual = _round_trip(tmp_path, expected)
    assert actual.control_signals == pi.ControlSignalsDocument()
    with h5py.File(str(tmp_path / "problem.h5"), "r") as file:
        assert set(_group(file, "control_signals").keys()) == set()


def _rod_bank(flux: tuple[tuple[float, float], ...] | None) -> pi.RodBank:
    return pi.RodBank(
        name="AIC",
        assembly_positions=((1, 0), (2, 2)),
        step_length_cm=1.5,
        tip_elevation_at_step_zero_cm=20.0,
        maximum_step=200.0,
        zone_length_cm=(20.0, 320.0),
        rodded_composition=((4, -1, -1, -1, -1, -1), (5, -1, -1, -1, -1, -1)),
        flux_weighting_factor=flux,
    )


def _rod_problem(flux: tuple[tuple[float, float], ...] | None) -> pi.ProblemInput:
    base = _minimal_problem()
    return dataclasses.replace(
        base,
        reactor=dataclasses.replace(base.reactor, rod_banks=(_rod_bank(flux),)),
        control_signals=pi.ControlSignalsDocument(rod_bank_position=(200.0,)),
    )


@pytest.mark.parametrize("flux", [None, ((0.5, 1.0), (1.0, 0.25))])
def test_rod_banks_round_trip(tmp_path: Path, flux: tuple[tuple[float, float], ...] | None) -> None:
    expected = _rod_problem(flux)
    _assert_same(_round_trip(tmp_path, expected), expected)


def test_rod_banks_raw_layout_matches_contract_section_6a(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_rod_problem(((0.5, 1.0), (1.0, 0.25))), path)
    with h5py.File(str(path), "r") as file:
        banks = _group(_group(file, "reactor"), "rod_banks")
        assert set(banks.keys()) == {"0"}
        bank = _group(banks, "0")
        assert set(bank.keys()) == {
            "name",
            "assembly_positions",
            "step_length",
            "tip_elevation_at_step_zero",
            "maximum_step",
            "zone_length",
            "rodded_composition",
            "flux_weighting_factor",
        }
        name = _dataset(bank, "name")
        assert name.shape == ()
        assert name.dtype.kind == "O"
        assert name.asstr()[()] == "AIC"
        assert _dataset(bank, "assembly_positions").dtype.kind == "i"
        assert _dataset(bank, "assembly_positions").shape == (2, 2)
        _check_node_dataset(bank, "step_length", (), "cm")
        _check_node_dataset(bank, "tip_elevation_at_step_zero", (), "cm")
        _check_node_dataset(bank, "maximum_step", (), "1")
        _check_node_dataset(bank, "zone_length", (2,), "cm")
        assert _dataset(bank, "rodded_composition").dtype.kind == "i"
        assert _dataset(bank, "rodded_composition").shape == (2, 6)
        _check_node_dataset(bank, "flux_weighting_factor", (2, 2), "1")
        _check_node_dataset(_group(file, "control_signals"), "rod_bank_position", (1,), "1")


def test_absent_flux_weighting_factor_is_not_written(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_rod_problem(None), path)
    with h5py.File(str(path), "r") as file:
        bank = _group(_group(_group(file, "reactor"), "rod_banks"), "0")
        assert "flux_weighting_factor" not in bank


def test_problem_without_rod_banks_writes_no_rod_group(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r") as file:
        assert "rod_banks" not in _group(file, "reactor")
        assert "control_signals" not in file
    assert pi.read_problem_input(path).reactor.rod_banks == ()


def test_rewrite_replaces_the_previous_file(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_full_problem(), path)
    expected = _minimal_problem()
    pi.write_problem_input(expected, path)
    with h5py.File(str(path), "r") as file:
        assert "settings" not in file
        assert "control_signals" not in file
        assert "exterior" not in _group(_group(file, "reactor"), "boundary_conditions")
    _assert_same(pi.read_problem_input(path), expected)


def test_composition_map_is_stored_as_z_y_x_with_x_fastest(tmp_path: Path) -> None:
    composition_map = np.arange(24, dtype=np.int64).reshape(4, 2, 3)
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_problem(_reactor(composition_map)), path)
    with h5py.File(str(path), "r") as file:
        stored = _dataset(_group(_group(file, "reactor"), "geometry"), "composition_map")
        assert stored.shape == (4, 2, 3)
        assert_array_equal(np.asarray(stored[()]), composition_map)


def test_raw_layout_matches_format_version_3(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_full_problem(), path)
    with h5py.File(str(path), "r") as file:
        assert _attr(file, "format_version") == 3
        assert set(file.keys()) == {kind.value for kind in pi.DocumentKind}

        reactor = _group(file, "reactor")
        assert _attr(reactor, "document") == "reactor"
        assert _attr(reactor, "format_version") == 3
        assert set(reactor.keys()) == {
            "geometry",
            "boundary_conditions",
            "library",
            "compositions",
        }

        geometry = _group(reactor, "geometry")
        for name, length in (("width_x", 4), ("width_y", 3), ("width_z", 2)):
            width = _dataset(geometry, name)
            assert width.dtype == np.float64
            assert width.shape == (length,)
            assert _attr(width, "units") == "cm"
        composition_map = _dataset(geometry, "composition_map")
        assert composition_map.dtype.kind == "i"
        assert composition_map.shape == SHAPE
        assert "units" not in composition_map.attrs

        faces = _group(reactor, "boundary_conditions")
        assert set(faces.keys()) == {*FACES, "exterior"}
        x_minus = _group(faces, "x_minus")
        assert _attr(x_minus, "kind") == "albedo"
        albedo = _dataset(x_minus, "albedo")
        assert albedo.dtype == np.float64
        assert albedo.shape == (2,)
        assert _attr(albedo, "units") == "1"
        assert_array_equal(np.asarray(albedo[()]), [0.25, 0.5])
        assert _attr(_group(faces, "x_plus"), "kind") == "reflective"
        assert "albedo" not in _group(faces, "x_plus")
        assert _attr(_group(faces, "exterior"), "kind") == "albedo"

        assert _attr(_group(reactor, "library"), "path") == "nodal_library.h5"

        compositions = _group(reactor, "compositions")
        for name, expected_values in (
            ("library_set", ["test_set", "test_set"]),
            ("library_composition", ["fuel", "reflector"]),
        ):
            strings = _dataset(compositions, name)
            assert strings.dtype.kind == "O"
            assert strings.shape == (2,)
            assert [_text(value) for value in strings[()]] == expected_values

        operating = _group(file, "operating_state")
        assert _attr(operating, "document") == "operating_state"
        assert _attr(operating, "format_version") == 3
        assert _attr(operating, "source") == "stated"
        _check_node_dataset(operating, "thermal_power", (), "W")
        _check_node_dataset(operating, "doppler_temperature", SHAPE, "K")
        _check_node_dataset(operating, "moderator_density", (), "kg m^-3")
        _check_node_dataset(operating, "moderator_temperature", SHAPE, "K")
        _check_node_dataset(operating, "boron", (), "ppm")

        control = _group(file, "control_signals")
        assert _attr(control, "document") == "control_signals"
        assert _attr(control, "format_version") == 3
        assert set(control.keys()) == set()

        settings = _group(file, "settings")
        assert _attr(settings, "document") == "settings"
        assert _attr(settings, "format_version") == 3
        assert set(settings.keys()) == {*SOLVER_KEYS, "allow_table_clamps"}
        assert _text(_dataset(settings, "kernel")[()]) == "nem"
        assert _text(_dataset(settings, "transverse_leakage")[()]) == "flat"
        assert _text(_dataset(settings, "wielandt_shift_rule")[()]) == "parcs"
        assert _dataset(settings, "adjoint").dtype.kind == "i"
        assert _dataset(settings, "adjoint")[()] == 1
        assert _dataset(settings, "outer_iteration_limit").dtype.kind == "i"
        assert _dataset(settings, "wielandt_shift").dtype == np.float64
        assert _dataset(settings, "allow_table_clamps")[()] == 1
        for name in settings:
            assert "units" not in _dataset(settings, name).attrs


def test_int_and_float32_inputs_are_stored_as_float64(tmp_path: Path) -> None:
    reactor = dataclasses.replace(
        _reactor(_zero_map()),
        width_x_cm=(1, 2, 3, 4),
        width_y_cm=(2, 3, 4),
        width_z_cm=(10, 11),
        x_minus=pi.BoundaryCondition(pi.BoundaryKind.ALBEDO, albedo=(0, 1)),
    )
    doppler = cast(pi.NodeValue, _field(900.0).astype(np.float32))
    state = pi.OperatingState(
        thermal_power_w=1_000_000,
        doppler_temperature_k=doppler,
        moderator_density_kg_m3=740,
        moderator_temperature_k=580,
        boron_ppm=0,
    )
    problem = pi.ProblemInput(
        reactor=pi.ReactorDocument(reactor=reactor, library=LIBRARY),
        operating_state=pi.OperatingStateDocument(operating_state=state),
        settings=pi.SettingsDocument(solver_options=pi.SolverOptions(coupling_relaxation=1)),
    )
    path = tmp_path / "problem.h5"
    pi.write_problem_input(problem, path)
    with h5py.File(str(path), "r") as file:
        geometry = _group(_group(file, "reactor"), "geometry")
        for name in ("width_x", "width_y", "width_z"):
            assert _dataset(geometry, name).dtype == np.dtype(np.float64)
        faces = _group(_group(file, "reactor"), "boundary_conditions")
        albedo = _dataset(_group(faces, "x_minus"), "albedo")
        assert albedo.dtype == np.dtype(np.float64)
        operating = _group(file, "operating_state")
        for name in (
            "thermal_power",
            "doppler_temperature",
            "moderator_density",
            "moderator_temperature",
            "boron",
        ):
            assert _dataset(operating, name).dtype == np.dtype(np.float64)
        coupling = _dataset(_group(file, "settings"), "coupling_relaxation")
        assert coupling.dtype == np.dtype(np.float64)
    twin = dataclasses.replace(
        problem,
        operating_state=pi.OperatingStateDocument(
            operating_state=dataclasses.replace(state, doppler_temperature_k=_field(900.0)),
        ),
    )
    _assert_same(pi.read_problem_input(path), twin)


def test_full_problem_stores_each_value_under_its_contract_name(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_full_problem(), path)
    with h5py.File(str(path), "r") as file:
        operating = _group(file, "operating_state")
        doppler = _field(900.0)
        doppler[0, 0, 0] = np.nan  # excluded position: not read, may be NaN (contract §7)
        stored_doppler = np.asarray(_dataset(operating, "doppler_temperature")[()])
        assert_array_equal(stored_doppler, doppler, strict=True)
        stored_moderator = np.asarray(_dataset(operating, "moderator_temperature")[()])
        assert_array_equal(stored_moderator, _field(580.0), strict=True)
        assert _scalar(_dataset(operating, "moderator_density")) == 740.0
        assert _scalar(_dataset(operating, "boron")) == 600.0
        assert _scalar(_dataset(operating, "thermal_power")) == 3.0e9

        faces = _group(_group(file, "reactor"), "boundary_conditions")
        kinds = {
            "x_minus": "albedo",
            "x_plus": "reflective",
            "y_minus": "albedo",
            "y_plus": "zero_flux",
            "z_minus": "albedo",
            "z_plus": "vacuum",
            "exterior": "albedo",
        }
        for face, kind in kinds.items():
            assert _attr(_group(faces, face), "kind") == kind
        albedos = {
            "x_minus": (0.25, 0.5),
            "y_minus": (0.1, 0.2),
            "z_minus": (0.3, 0.4),
            "exterior": (0.0, 0.125),
        }
        for face, albedo in albedos.items():
            stored = np.asarray(_dataset(_group(faces, face), "albedo")[()])
            assert_array_equal(stored, albedo, strict=True)

        settings = _group(file, "settings")
        assert _text(_dataset(settings, "kernel")[()]) == "nem"
        for name, value in (
            ("kernel_switch_threshold", 0.02),
            ("wielandt_shift", 0.05),
            ("eigenvalue_tolerance", 1.0e-6),
            ("fission_source_l2_tolerance", 1.0e-5),
            ("fission_source_linf_tolerance", 1.0e-4),
            ("inner_reduction", 0.1),
            ("coupling_relaxation", 0.8),
            ("inner_iteration_limit", 2),
            ("outer_iteration_limit", 500),
            ("nodal_update_period", 3),
            ("adjoint", 1),
            ("allow_table_clamps", 1),
        ):
            assert _scalar(_dataset(settings, name)) == value


def test_group_members_and_attributes_match_contract(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_full_problem(), path)
    with h5py.File(str(path), "r") as file:
        assert set(file.attrs.keys()) == {"format_version"}
        reactor = _group(file, "reactor")
        assert set(reactor.attrs.keys()) == {"document", "format_version"}
        geometry = _group(reactor, "geometry")
        assert set(geometry.keys()) == {"width_x", "width_y", "width_z", "composition_map"}
        library = _group(reactor, "library")
        assert set(library.attrs.keys()) == {"path"}
        assert set(library.keys()) == set()
        compositions = _group(reactor, "compositions")
        assert set(compositions.keys()) == {"library_set", "library_composition"}
        operating = _group(file, "operating_state")
        assert set(operating.attrs.keys()) == {"document", "format_version", "source"}
        assert set(operating.keys()) == {
            "thermal_power",
            "doppler_temperature",
            "moderator_density",
            "moderator_temperature",
            "boron",
        }
        control = _group(file, "control_signals")
        assert set(control.attrs.keys()) == {"document", "format_version"}
        settings = _group(file, "settings")
        assert set(settings.attrs.keys()) == {"document", "format_version"}
        faces = _group(reactor, "boundary_conditions")
        albedo_faces = {"x_minus", "y_minus", "z_minus", "exterior"}
        for face in (*FACES, "exterior"):
            group = _group(faces, face)
            assert set(group.attrs.keys()) == {"kind"}
            expected: set[str] = {"albedo"} if face in albedo_faces else set()
            assert set(group.keys()) == expected


def test_unset_optional_members_are_omitted(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r") as file:
        assert "settings" not in file
        assert "control_signals" not in file
        reactor = _group(file, "reactor")
        assert "thermal_hydraulics" not in reactor
        faces = _group(reactor, "boundary_conditions")
        assert "exterior" not in faces
        assert "albedo" not in _group(faces, "x_minus")


def test_missing_format_version_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        del file.attrs["format_version"]
    with pytest.raises(ValueError, match="format_version"):
        pi.read_problem_input(path)


@pytest.mark.parametrize("version", [0, 1, 2, 4])
def test_unsupported_format_version_is_rejected(tmp_path: Path, version: int) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        file.attrs["format_version"] = version
    with pytest.raises(ValueError, match="format_version"):
        pi.read_problem_input(path)


@pytest.mark.parametrize("version", [1, 2])
def test_document_format_version_is_rejected(tmp_path: Path, version: int) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        _group(file, "operating_state").attrs["format_version"] = version
    with pytest.raises(ValueError, match="format_version"):
        pi.read_problem_input(path)


def test_document_of_the_wrong_kind_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(
        _with_settings(_minimal_problem(), pi.SettingsDocument(allow_table_clamps=True)),
        path,
    )
    with h5py.File(str(path), "r+") as file:
        _group(file, "settings").attrs["document"] = "reactor"
    with pytest.raises(ValueError, match="document kind 'reactor' is not 'settings'"):
        pi.read_problem_input(path)


def test_wrong_kind_in_a_linked_document_file_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    settings_file = tmp_path / "settings.h5"
    pi.write_problem_input(
        _with_settings(_minimal_problem(), pi.SettingsDocument(allow_table_clamps=True)),
        path,
        document_files={pi.DocumentKind.SETTINGS: settings_file},
    )
    with h5py.File(str(settings_file), "r+") as file:
        file.attrs["document"] = "reactor"
    with pytest.raises(ValueError, match="document kind 'reactor' is not 'settings'"):
        pi.read_problem_input(path)


@pytest.mark.parametrize("name", ["reactor", "operating_state"])
def test_missing_required_document_is_rejected(tmp_path: Path, name: str) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        del file[name]
    with pytest.raises(ValueError, match=f"{name} document is missing"):
        pi.read_problem_input(path)


def test_unknown_boundary_kind_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        file["reactor/boundary_conditions/x_minus"].attrs["kind"] = "periodic"
    with pytest.raises(ValueError, match="periodic"):
        pi.read_problem_input(path)


def test_document_file_for_an_absent_document_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    settings_file = tmp_path / "settings.h5"
    with pytest.raises(ValueError, match="settings"):
        pi.write_problem_input(
            _minimal_problem(),
            path,
            document_files={pi.DocumentKind.SETTINGS: settings_file},
        )
    assert not path.exists()
    assert not settings_file.exists()


@pytest.mark.parametrize("linked", LINKED_CASES)
def test_linked_and_mixed_forms_read_the_same_problem(
    tmp_path: Path,
    linked: tuple[pi.DocumentKind, ...],
) -> None:
    expected = _coupled_problem()
    path = tmp_path / "problem.h5"
    files = _document_files(tmp_path / "documents", linked)
    pi.write_problem_input(expected, path, document_files=files)
    _assert_same(pi.read_problem_input(path), expected)
    with h5py.File(str(path), "r") as file:
        for kind in pi.DocumentKind:
            if kind in files:
                link = _external_link(file, kind.value)
                assert link.filename == f"documents/{kind.value}.h5"
                assert link.path == "/"
                assert files[kind].is_file()
            else:
                assert _attr(_group(file, kind.value), "document") == kind.value


def test_linked_document_files_hold_each_document_at_their_root(tmp_path: Path) -> None:
    files = _document_files(tmp_path / "documents", tuple(pi.DocumentKind))
    pi.write_problem_input(_full_problem(), tmp_path / "problem.h5", document_files=files)
    for kind, document_file in files.items():
        with h5py.File(str(document_file), "r") as file:
            assert _attr(file, "document") == kind.value
            assert _attr(file, "format_version") == 3
    with h5py.File(str(files[pi.DocumentKind.REACTOR]), "r") as file:
        assert set(file.keys()) == {"geometry", "boundary_conditions", "library", "compositions"}
    with h5py.File(str(files[pi.DocumentKind.OPERATING_STATE]), "r") as file:
        assert _attr(file, "source") == "stated"
        assert "thermal_power" in file
    with h5py.File(str(files[pi.DocumentKind.SETTINGS]), "r") as file:
        assert "kernel" in file
        assert "allow_table_clamps" in file
    with h5py.File(str(files[pi.DocumentKind.CONTROL_SIGNALS]), "r") as file:
        assert len(file) == 0


def test_one_reactor_document_serves_two_problem_inputs(tmp_path: Path) -> None:
    shared = tmp_path / "shared"
    shared.mkdir()
    reactor_file = shared / "reactor.h5"
    full = _full_problem()
    pi.write_document(full.reactor, reactor_file)
    cold = _scalar_state()
    hot = dataclasses.replace(cold, thermal_power_w=3.0e9)
    for case, state in (("cold", cold), ("hot", hot)):
        folder = tmp_path / case
        folder.mkdir()
        state_file = folder / "operating_state.h5"
        pi.write_document(pi.OperatingStateDocument(operating_state=state), state_file)
        problem_path = folder / "problem.h5"
        pi.link_problem_input(
            problem_path,
            {
                pi.DocumentKind.REACTOR: reactor_file,
                pi.DocumentKind.OPERATING_STATE: state_file,
            },
        )
        with h5py.File(str(problem_path), "r") as file:
            assert _external_link(file, "reactor").filename == "../shared/reactor.h5"
        actual = pi.read_problem_input(problem_path)
        assert actual.operating_state.operating_state.thermal_power_w == state.thermal_power_w
        _assert_same(
            actual,
            pi.ProblemInput(
                reactor=full.reactor,
                operating_state=pi.OperatingStateDocument(operating_state=state),
            ),
        )


def test_the_plant_document_holds_every_component_and_connection(tmp_path: Path) -> None:
    plant = zion_plant.plant(3.6576)
    path = tmp_path / "plant.h5"
    pi.write_document(pi.PlantDocument(plant), path)
    with h5py.File(str(path), "r") as file:
        assert _attr(file, "document") == "plant"
        leg = _group(file, "components/hot_leg_4")
        assert _attr(leg, "kind") == "pipe"
        assert "side_position" in leg
        assert "side_position" not in _group(file, "components/hot_leg_2")
        assert "count" not in leg
        assert len(_group(file, "components")) == len(plant.components)
        core = _group(file, "components/core")
        assert set(core.keys()) == {"inlet_loss_coefficient", "inlet_flow_area", "walls"}
        assert len(_group(file, "components/downcomer_1/walls")) == 7
        assert "walls" not in _group(file, "components/head_outlet")
        assert set(_group(file, "components/lower_plenum/sectors").keys()) == {
            "component",
            "direction",
            "mixing_width",
        }


def test_write_document_writes_the_document_at_the_file_root(tmp_path: Path) -> None:
    path = tmp_path / "operating_state.h5"
    pi.write_document(_full_problem().operating_state, path)
    with h5py.File(str(path), "r") as file:
        assert _attr(file, "document") == "operating_state"
        assert _attr(file, "format_version") == 3
        assert _attr(file, "source") == "stated"
        assert set(file.keys()) == {
            "thermal_power",
            "doppler_temperature",
            "moderator_density",
            "moderator_temperature",
            "boron",
        }


def test_linked_problem_reads_from_any_working_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    expected = _full_problem()
    files = _document_files(Path("case/documents"), tuple(pi.DocumentKind))
    pi.write_problem_input(expected, Path("case/problem.h5"), document_files=files)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    _assert_same(pi.read_problem_input(tmp_path / "case" / "problem.h5"), expected)


def _decoy_reactor() -> pi.ReactorDocument:
    """The full problem's reactor with other widths, to tell a searched copy from the real one."""
    real = _full_problem().reactor
    return pi.ReactorDocument(
        reactor=dataclasses.replace(
            real.reactor,
            width_x_cm=tuple(9.0 for _ in real.reactor.width_x_cm),
        ),
        library=real.library,
    )


def test_reader_resolves_links_itself_not_through_the_hdf5_search_path(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    expected = _full_problem()
    case = tmp_path / "case"
    files = _document_files(case / "documents", (pi.DocumentKind.REACTOR,))
    pi.write_problem_input(expected, case / "problem.h5", document_files=files)
    (tmp_path / "prefix" / "documents").mkdir(parents=True)
    pi.write_document(_decoy_reactor(), tmp_path / "prefix" / "documents" / "reactor.h5")
    monkeypatch.setenv("HDF5_EXT_PREFIX", str(tmp_path / "prefix"))
    _assert_same(pi.read_problem_input(case / "problem.h5"), expected)


def test_missing_linked_file_is_not_searched_for_in_the_working_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    case = tmp_path / "case"
    files = _document_files(case / "documents", (pi.DocumentKind.REACTOR,))
    pi.write_problem_input(_full_problem(), case / "problem.h5", document_files=files)
    files[pi.DocumentKind.REACTOR].unlink()
    cwd = tmp_path / "cwd"
    (cwd / "documents").mkdir(parents=True)
    pi.write_document(_decoy_reactor(), cwd / "documents" / "reactor.h5")
    monkeypatch.delenv("HDF5_EXT_PREFIX", raising=False)
    monkeypatch.chdir(cwd)
    with pytest.raises(FileNotFoundError):
        pi.read_problem_input(case / "problem.h5")


def test_symlinked_problem_directory_gets_links_that_resolve(tmp_path: Path) -> None:
    expected = _full_problem()
    (tmp_path / "scratch" / "runs" / "case").mkdir(parents=True)
    (tmp_path / "home").mkdir()
    (tmp_path / "home" / "runs").symlink_to(
        tmp_path / "scratch" / "runs",
        target_is_directory=True,
    )
    reactor_file = tmp_path / "home" / "reactors" / "reactor.h5"
    reactor_file.parent.mkdir()
    problem_path = tmp_path / "home" / "runs" / "case" / "problem.h5"
    pi.write_problem_input(
        expected,
        problem_path,
        document_files={pi.DocumentKind.REACTOR: reactor_file},
    )
    _assert_same(pi.read_problem_input(problem_path), expected)


def test_two_kinds_naming_one_file_are_rejected(tmp_path: Path) -> None:
    shared = tmp_path / "shared.h5"
    path = tmp_path / "problem.h5"
    with pytest.raises(ValueError, match="same file"):
        pi.write_problem_input(
            _full_problem(),
            path,
            document_files={pi.DocumentKind.REACTOR: shared, pi.DocumentKind.SETTINGS: shared},
        )
    assert not path.exists()
    assert not shared.exists()


def test_document_root_without_its_document_attribute_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    with h5py.File(str(path), "r+") as file:
        del _group(file, "operating_state").attrs["document"]
    with pytest.raises(ValueError):
        pi.read_problem_input(path)


def test_link_to_a_member_other_than_the_root_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    reactor_file = tmp_path / "documents" / "reactor.h5"
    reactor_file.parent.mkdir()
    pi.write_document(_full_problem().reactor, reactor_file)
    with h5py.File(str(path), "r+") as file:
        del file["reactor"]
        file["reactor"] = _EXTERNAL_LINK("documents/reactor.h5", "/reactor")
    with pytest.raises(ValueError, match="must name the root group"):
        pi.read_problem_input(path)


def _dataset_names(path: Path) -> dict[str, tuple[np.dtype[Any], tuple[int, ...], object]]:
    """Each dataset's name, dtype, shape and units; read while the file is open."""
    found: dict[str, tuple[np.dtype[Any], tuple[int, ...], object]] = {}

    def visit(name: str, member: h5py.Group | h5py.Dataset | h5py.Datatype) -> None:
        if isinstance(member, h5py.Dataset):
            key = name.rsplit("/", 1)[-1]
            units = _text(member.attrs["units"]) if "units" in member.attrs else None
            found[key] = (member.dtype, member.shape, units)

    with h5py.File(str(path), "r") as file:
        file.visititems(visit)
    return found


def test_poison_densities_are_written_in_cm3_and_round_trip(tmp_path: Path) -> None:
    state = dataclasses.replace(
        _scalar_state(),
        xenon_density_cm3=_field(1.0e14),
        samarium_density_cm3=_field(2.0e13),
    )
    settings = pi.SettingsDocument(xenon_samarium=pi.PoisonOption.INPUT)
    problem = _with_settings(_with_state(_minimal_problem(), state), settings)
    path = tmp_path / "problem.h5"
    pi.write_problem_input(problem, path)
    datasets = _dataset_names(path)
    for name in ("xenon_density", "samarium_density"):
        dtype, shape, units = datasets[name]
        assert dtype == np.float64
        assert shape == SHAPE
        assert units == "cm^-3"
    read = pi.read_problem_input(path)
    got = read.operating_state.operating_state
    assert got.xenon_density_cm3 is not None and state.xenon_density_cm3 is not None
    assert got.samarium_density_cm3 is not None and state.samarium_density_cm3 is not None
    _assert_node_same(got.xenon_density_cm3, state.xenon_density_cm3)
    _assert_node_same(got.samarium_density_cm3, state.samarium_density_cm3)
    assert read.settings is not None
    assert read.settings.xenon_samarium is pi.PoisonOption.INPUT


def test_poison_densities_and_option_are_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    names = set(_dataset_names(path))
    assert not {"xenon_density", "samarium_density", "xenon_samarium"} & names


def _transient_options() -> pi.TransientOptions:
    return pi.TransientOptions(
        step_end_time_s=(1.0, 5.0, 10.0),
        step_size_s=(0.1, 0.5, 1.0),
        field_time_s=(2.5, 10.0),
        theta=0.6,
        exponential_transform=False,
        transform_exponent_limit=0.8,
        transform_step_ratio_limit=3.0,
        step_residual_tolerance=1e-7,
        step_iteration_limit=250,
        nodal_update_threshold=0.0,
        nodal_update_tolerance=1e-6,
        nodal_update_limit=20,
        delayed_fractions=pi.DelayedFractions.PHYSICAL,
        coupled_tolerance=1e-5,
        coupled_pass_limit=20,
        coupling_sequence=pi.CouplingSequence.PARCS,
        decay_heat=False,
        step_control=True,
        step_power_change_limit=0.05,
        step_halving_limit=0,
        step_easy_count=2,
        xenon_samarium=pi.PoisonMotion.TRANSIENT,
        power_control=pi.PowerControl.NONE,
    )


def _schedules() -> pi.Schedules:
    return pi.Schedules(
        rod_banks={
            0: pi.KnobTable(time=(0.0, 2.0, 2.0, 6.0), value=(200.0, 200.0, 150.0, 150.0)),
        },
        boron_change=pi.KnobTable(time=(0.0, 4.0), value=(0.0, -50.0)),
    )


def _transient_problem(
    options: pi.TransientOptions | None,
    schedules: pi.Schedules | None,
) -> pi.ProblemInput:
    base = _with_settings(_minimal_problem(), pi.SettingsDocument(transient=options))
    return dataclasses.replace(
        base,
        control_signals=pi.ControlSignalsDocument(schedules=schedules, pumps_at_rest=("pump_3",)),
        plant=pi.PlantDocument(zion_plant.plant(3.6576)),
    )


TRANSIENT_OPTION_CASES: list[tuple[str, object]] = [
    ("field_time_s", (5.0,)),
    ("theta", 0.5),
    ("theta", 1.0),
    ("exponential_transform", True),
    ("exponential_transform", False),
    ("transform_exponent_limit", 1.0),
    ("transform_step_ratio_limit", 1.0),
    ("step_residual_tolerance", 1e-6),
    ("step_iteration_limit", 500),
    ("nodal_update_threshold", 2e-3),
    ("nodal_update_tolerance", 1e-4),
    ("nodal_update_limit", 3),
    ("delayed_fractions", pi.DelayedFractions.EFFECTIVE),
    ("delayed_fractions", pi.DelayedFractions.PHYSICAL),
    ("coupled_tolerance", 1e-6),
    ("coupled_pass_limit", 5),
    ("coupling_sequence", pi.CouplingSequence.CONVERGED),
    ("coupling_sequence", pi.CouplingSequence.PARCS),
    ("decay_heat", True),
    ("decay_heat", False),
    ("step_control", True),
    ("step_power_change_limit", 0.2),
    ("step_halving_limit", 30),
    ("step_easy_count", 1),
]

SCHEDULE_CASES: list[pi.Schedules] = [
    pi.Schedules(rod_banks={0: pi.KnobTable(time=(0.0, 3.0), value=(200.0, 150.0))}),
    pi.Schedules(boron_change=pi.KnobTable(time=(0.0, 4.0), value=(0.0, -50.0))),
    pi.Schedules(power_fraction=pi.KnobTable(time=(0.0, 4.0), value=(1.0, 0.5))),
    pi.Schedules(
        heat_load_fraction=pi.KnobTable(time=(0.0, 4.0), value=(1.0, 0.0)),
        flow_fraction=pi.KnobTable(time=(0.0, 4.0), value=(1.0, 0.9)),
        pressure_change_pa=pi.KnobTable(time=(0.0, 4.0), value=(0.0, -1.0e5)),
    ),
    pi.Schedules(
        pumps={
            "pump_1": pi.PumpSchedule(trip_time_s=1.5),
            "pump_2": pi.PumpSchedule(
                speed_fraction=pi.KnobTable(time=(0.0, 4.0), value=(1.0, 0.0))
            ),
        }
    ),
    pi.Schedules(
        pressurizer_heaters=pi.KnobTable(time=(0.0, 4.0), value=(0.25, 1.0)),
        pressurizer_spray=pi.KnobTable(time=(0.0, 4.0), value=(0.0, 0.5)),
        pressurizer_relief_valves=pi.KnobTable(time=(0.0,), value=(0.0,)),
    ),
    pi.Schedules(
        charging_flow_kg_s=pi.KnobTable(time=(0.0, 4.0), value=(3.47, 6.0)),
        charged_boron_ppm=pi.KnobTable(time=(1.0,), value=(7000.0,)),
    ),
    _schedules(),
]


def test_transient_and_schedules_round_trip_in_place(tmp_path: Path) -> None:
    expected = _transient_problem(_transient_options(), _schedules())
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize("linked", LINKED_CASES)
def test_transient_problem_round_trips_for_every_linked_form(
    tmp_path: Path,
    linked: tuple[pi.DocumentKind, ...],
) -> None:
    expected = _transient_problem(_transient_options(), _schedules())
    path = tmp_path / "problem.h5"
    files = _document_files(tmp_path / "documents", linked)
    pi.write_problem_input(expected, path, document_files=files)
    _assert_same(pi.read_problem_input(path), expected)


@pytest.mark.parametrize(("option_name", "value"), TRANSIENT_OPTION_CASES)
def test_each_transient_option_round_trips_alone(
    tmp_path: Path,
    option_name: str,
    value: object,
) -> None:
    base = pi.TransientOptions(step_end_time_s=(10.0,), step_size_s=(1.0,))
    options = dataclasses.replace(base, **{option_name: value})
    expected = _transient_problem(options, None)
    _assert_same(_round_trip(tmp_path, expected), expected)


@pytest.mark.parametrize("schedules", SCHEDULE_CASES)
def test_schedules_round_trip_alone(tmp_path: Path, schedules: pi.Schedules) -> None:
    expected = _transient_problem(None, schedules)
    _assert_same(_round_trip(tmp_path, expected), expected)


def test_transient_raw_layout_matches_contract_section_8_1(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_transient_problem(_transient_options(), None), path)
    datasets = _dataset_names(path)
    for name, length in (("step_end_time", 3), ("step_size", 3), ("field_time", 2)):
        dtype, shape, units = datasets[name]
        assert dtype == np.float64
        assert shape == (length,)
        assert units is None  # a setting has no units
    assert datasets["exponential_transform"][0] == np.int64


def test_schedules_raw_layout_matches_contract_section_9(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_transient_problem(None, _schedules()), path)
    with h5py.File(str(path), "r") as file:
        schedules = _group(_group(file, "control_signals"), "schedules")
        bank = _group(_group(schedules, "rod_banks"), "0")
        _check_node_dataset(bank, "time", (4,), "s")
        _check_node_dataset(bank, "position", (4,), "1")
        boron = _group(schedules, "boron")
        _check_node_dataset(boron, "time", (2,), "s")
        _check_node_dataset(boron, "change", (2,), "ppm")


def test_the_devices_of_the_pressurizer_have_a_schedule_each(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    spray = pi.Schedules(pressurizer_spray=pi.KnobTable(time=(0.0, 4.0), value=(0.0, 0.5)))
    pi.write_problem_input(_transient_problem(None, spray), path)
    with h5py.File(str(path), "r") as file:
        devices = _group(file, "control_signals/schedules/pressurizer")
        assert set(devices.keys()) == {"spray"}
        _check_node_dataset(_group(devices, "spray"), "time", (2,), "s")
        _check_node_dataset(_group(devices, "spray"), "fraction", (2,), "1")
        vessel = _group(file, "plant/components/pressurizer")
        assert _attr(vessel, "kind") == "pressurizer"
        assert set(_group(vessel, "spray").keys()) == {"capacity", "none_at", "full_at", "from"}


def test_a_plant_with_charging_round_trips(tmp_path: Path) -> None:
    plant = second_plant.plant(3.6576, charging=True)
    expected = dataclasses.replace(_minimal_problem(), plant=pi.PlantDocument(plant))
    read = _round_trip(tmp_path, expected)
    assert read.plant is not None
    assert read.plant.plant.charging == second_plant.CHARGING


def test_transient_and_schedules_are_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    pi.write_problem_input(_minimal_problem(), path)
    assert not {"step_end_time", "step_size", "time", "position", "change"} & set(
        _dataset_names(path)
    )


def test_theta_per_interval_round_trips(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    options = pi.TransientOptions(
        step_end_time_s=(10.0, 7200.0), step_size_s=(0.1, 3600.0), theta=(0.5, 1.0)
    )
    pi.write_problem_input(_transient_problem(options, None), path)
    settings = pi.read_problem_input(path).settings
    assert settings is not None
    assert settings.transient is not None
    assert settings.transient.theta == (0.5, 1.0)


def test_optional_transient_members_are_written_only_when_given(tmp_path: Path) -> None:
    path = tmp_path / "problem.h5"
    options = pi.TransientOptions(step_end_time_s=(10.0,), step_size_s=(1.0,))
    pi.write_problem_input(_transient_problem(options, None), path)
    names = set(_dataset_names(path))
    assert {"step_end_time", "step_size"} <= names
    optional = {
        "field_time",
        "theta",
        "exponential_transform",
        "transform_exponent_limit",
        "transform_step_ratio_limit",
        "step_residual_tolerance",
        "step_iteration_limit",
        "nodal_update_threshold",
        "nodal_update_tolerance",
        "nodal_update_limit",
        "delayed_fractions",
    }
    assert not optional & names


def test_a_plant_with_a_secondary_side_and_its_schedules_round_trip(tmp_path: Path) -> None:
    plant = second_plant.plant(3.6576, metal=True, secondary=True)
    schedules = pi.Schedules(
        steam_demand=pi.SteamDemand(pi.KnobTable((2.0, 5.0), (0.5, 1.1)), 1.0),
        steam_valves={"dump": pi.KnobTable((3.0,), (1.0,))},
        feedwater_temperature_k=pi.KnobTable((0.5,), (400.0,)),
    )
    expected = dataclasses.replace(
        _minimal_problem(),
        plant=pi.PlantDocument(plant),
        control_signals=pi.ControlSignalsDocument(schedules=schedules),
    )
    read = _round_trip(tmp_path, expected)
    assert read.plant is not None
    assert read.plant.plant == plant
    assert read.control_signals is not None
    assert read.control_signals.schedules == schedules


def test_a_full_pressurizer_and_the_water_content_schedules_round_trip(tmp_path: Path) -> None:
    plant = second_plant.plant(3.6576, pressurizer=True, charging=True, full_at_k=400.0)
    schedules = pi.Schedules(
        pressurizer_heaters=pi.KnobTable((0.0,), (1.0,)),
        auxiliary_spray=pi.KnobTable((3.0,), (0.5,)),
        letdown_flow_kg_s=pi.KnobTable((0.0, 1.0), (1.0, 2.0)),
        letdown_pressure_pa=pi.KnobTable((1.5,), (2.5e6,)),
        letdown_water_volume_m3=pi.KnobTable((2.0,), (4.0,)),
    )
    expected = dataclasses.replace(
        _minimal_problem(),
        plant=pi.PlantDocument(plant),
        control_signals=pi.ControlSignalsDocument(schedules=schedules),
    )
    read = _round_trip(tmp_path, expected)
    assert read.plant is not None
    assert read.plant.plant == plant
    assert read.control_signals is not None
    assert read.control_signals.schedules == schedules
