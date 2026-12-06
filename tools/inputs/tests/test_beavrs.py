# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS full-core problem input: fuel map, widths, library binding and state."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path
from typing import Final

import h5py
import numpy as np
import pytest
from numpy.typing import NDArray

from tools.inputs import beavrs
from tools.inputs import problem_input as pi

SUBMODULE: Final = beavrs.REPOSITORY_ROOT / "external" / "BEAVRS_minimal"
LIBRARY: Final = SUBMODULE / "beavrs_kinetics_library.hdf5"
SET_PATH: Final = f"composition_sets/{beavrs.COMPOSITION_SET}"
EXPECTED_NODES: Final = 3281  # fuel positions times 17 axial nodes
EXPECTED_INVALID_ENTRIES: Final = 227  # all in the 32 excluded columns
NAME_PATTERN: Final = re.compile(r"_x(\d\d)_y(\d\d)_z(\d\d)$")

pytestmark = pytest.mark.skipif(not LIBRARY.exists(), reason=f"nodal library {LIBRARY} is absent")


def _dataset(raw: h5py.File, path: str) -> h5py.Dataset:
    member = raw[path]
    assert isinstance(member, h5py.Dataset), path
    return member


def _mesh_attributes() -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    with h5py.File(str(LIBRARY), "r") as raw:
        mesh = raw["provenance/tally_mesh"]
        assert isinstance(mesh, h5py.Group)
        dimension = np.asarray(mesh.attrs["dimension"], dtype=np.float64)
        lower_left = np.asarray(mesh.attrs["lower_left"], dtype=np.float64)
        upper_right = np.asarray(mesh.attrs["upper_right"], dtype=np.float64)
    return dimension, lower_left, upper_right


def _names() -> list[str]:
    with h5py.File(str(LIBRARY), "r") as raw:
        values = np.asarray(_dataset(raw, f"{SET_PATH}/names")[()]).tolist()
    return [value.decode() if isinstance(value, bytes) else str(value) for value in values]


def _valid() -> NDArray[np.uint8]:
    with h5py.File(str(LIBRARY), "r") as raw:
        return np.asarray(_dataset(raw, f"{SET_PATH}/valid")[()], dtype=np.uint8)


def _axis(name: str) -> NDArray[np.float64]:
    with h5py.File(str(LIBRARY), "r") as raw:
        return np.asarray(_dataset(raw, f"{SET_PATH}/axes/{name}")[()], dtype=np.float64)


def _submodule_status() -> str:
    result = subprocess.run(
        ["git", "-C", str(SUBMODULE), "status", "--porcelain"],
        capture_output=True,
        text=True,
        check=True,
    )
    return result.stdout


def _beavrs_modules() -> dict[str, object]:
    return {
        name: module
        for name, module in sys.modules.items()
        if name == "beavrs" or name.startswith("beavrs.")
    }


def _mask() -> NDArray[np.bool_]:
    return beavrs.fuel_mask(beavrs.core_lattice_template())


def test_fuel_mask_has_193_fuel_and_32_excluded_positions() -> None:
    mask = _mask()
    assert mask.shape == (15, 15)
    assert int(mask.sum()) == 193
    assert int((~mask).sum()) == 32


def test_fuel_mask_is_symmetric_under_flips_and_transpose() -> None:
    mask = _mask()
    assert np.array_equal(mask, mask[:, ::-1])
    assert np.array_equal(mask, mask[::-1, :])
    assert np.array_equal(mask, mask.T)


def test_each_corner_quadrant_has_8_excluded_positions_and_the_middle_none() -> None:
    excluded = ~_mask()
    assert excluded[8:, :7].sum() == 8  # north-west
    assert excluded[8:, 8:].sum() == 8  # north-east
    assert excluded[:7, :7].sum() == 8  # south-west
    assert excluded[:7, 8:].sum() == 8  # south-east
    assert not excluded[7, :].any()
    assert not excluded[:, 7].any()


def test_import_leaves_submodule_and_module_table_unchanged() -> None:
    status_before = _submodule_status()
    modules_before = _beavrs_modules()
    dont_write_before = sys.dont_write_bytecode
    template = beavrs.core_lattice_template()
    assert len(template) == 19
    assert all(len(row) == 19 for row in template)
    assert _submodule_status() == status_before
    assert _beavrs_modules().keys() == modules_before.keys()
    for name, module in modules_before.items():
        assert sys.modules[name] is module
    assert sys.dont_write_bytecode == dont_write_before


def test_widths_are_the_mesh_extents_per_node() -> None:
    dimension, lower_left, upper_right = _mesh_attributes()
    extents = upper_right - lower_left
    assert tuple(int(n) for n in dimension) == (15, 15, 17)
    width_x_cm, width_y_cm, width_z_cm = beavrs.mesh_widths_cm(LIBRARY)
    assert len(width_x_cm) == 15
    assert len(width_y_cm) == 15
    assert len(width_z_cm) == 17
    assert sum(width_x_cm) == pytest.approx(extents[0], abs=1e-9)
    assert sum(width_y_cm) == pytest.approx(extents[1], abs=1e-9)
    assert sum(width_z_cm) == pytest.approx(extents[2], abs=1e-9)


def test_written_problem_reads_back_with_map_compositions_faces_and_state(
    tmp_path: Path,
) -> None:
    path = beavrs.write_beavrs(tmp_path, LIBRARY, pi.KernelChoice.HYBRID)
    problem = pi.read_problem_input(path)
    reactor = problem.reactor.reactor
    mask = _mask()

    composition_map = reactor.composition_map
    assert composition_map.shape == (17, 15, 15)
    assert int((composition_map == -1).sum()) == 32 * 17
    assert np.all(composition_map[:, ~mask] == -1)
    assert np.array_equal(np.sort(composition_map[:, mask].ravel()), np.arange(EXPECTED_NODES))

    compositions = problem.reactor.library.compositions
    assert len(compositions) == EXPECTED_NODES
    for z in range(17):
        for y in range(15):
            for x in range(15):
                index = int(composition_map[z, y, x])
                if not mask[y, x]:
                    assert index == -1
                    continue
                entry = compositions[index]
                assert entry.library_set == beavrs.COMPOSITION_SET
                assert entry.library_composition == f"unrodded_x{x:02d}_y{y:02d}_z{z:02d}"

    assert problem.reactor.library.library_file == LIBRARY.resolve()
    assert problem.reactor.library.library_file.is_absolute()

    vacuum = pi.BoundaryCondition(pi.BoundaryKind.VACUUM)
    for face in (
        reactor.x_minus,
        reactor.x_plus,
        reactor.y_minus,
        reactor.y_plus,
        reactor.z_minus,
        reactor.z_plus,
        reactor.exterior,
    ):
        assert face == vacuum

    assert len(reactor.width_x_cm) == 15
    assert len(reactor.width_z_cm) == 17

    state = problem.operating_state.operating_state
    assert float(np.asarray(state.thermal_power_w)) == pytest.approx(3411e6)
    assert float(np.asarray(state.doppler_temperature_k)) == pytest.approx(750.0)
    assert float(np.asarray(state.moderator_density_kg_m3)) == pytest.approx(740.0)
    assert float(np.asarray(state.moderator_temperature_k)) == pytest.approx(575.0)
    assert float(np.asarray(state.boron_ppm)) == pytest.approx(975.0)

    assert problem.settings is not None
    options = problem.settings.solver_options
    assert options.kernel == pi.KernelChoice.HYBRID
    assert options.adjoint is True


def test_cli_writes_the_finite_difference_problem(tmp_path: Path) -> None:
    status = beavrs.main(
        [
            "--library",
            str(LIBRARY),
            "--kernel",
            "finite_difference",
            "--output-dir",
            str(tmp_path),
        ]
    )
    assert status == 0
    problem = pi.read_problem_input(tmp_path / beavrs.PROBLEM_FILE)
    assert problem.settings is not None
    assert problem.settings.solver_options.kernel == pi.KernelChoice.FINITE_DIFFERENCE


def test_used_compositions_are_in_the_library_and_entirely_valid() -> None:
    names = _names()
    valid = _valid()
    index_of = {name: index for index, name in enumerate(names)}
    mask = _mask()
    for y in range(15):
        for x in range(15):
            if not mask[y, x]:
                continue
            for z in range(17):
                name = beavrs.unrodded_name(x, y, z)
                assert name in index_of, f"{name} is not in the library"
                assert np.all(valid[index_of[name]] == 1), f"{name} holds invalid entries"


def test_invalid_entries_lie_in_the_excluded_columns() -> None:
    names = _names()
    valid = _valid()
    mask = _mask()
    invalid_compositions = np.argwhere(valid == 0)
    assert len(invalid_compositions) == EXPECTED_INVALID_ENTRIES
    for composition, *_ in invalid_compositions:
        name = names[int(composition)]
        match = NAME_PATTERN.search(name)
        assert match is not None, name
        x, y = int(match.group(1)), int(match.group(2))
        assert not mask[y, x], f"invalid entry of {name} in a fuel column"


def test_state_lies_inside_the_library_axes() -> None:
    for axis, point in (
        ("fuel_temperature", beavrs.FUEL_TEMPERATURE_K),
        ("moderator_density", beavrs.MODERATOR_DENSITY_KG_M3),
        ("boron", beavrs.BORON_PPM),
    ):
        points = _axis(axis)
        assert points[0] <= point <= points[-1], axis


def test_fahrenheit_converts_to_kelvin_at_the_table_inlets() -> None:
    assert beavrs.fahrenheit_to_kelvin(32.0) == pytest.approx(273.15)
    assert beavrs.fahrenheit_to_kelvin(560.0) == pytest.approx(566.4833, abs=1e-4)
    assert beavrs.fahrenheit_to_kelvin(561.6) == pytest.approx(567.3722, abs=1e-4)


@pytest.mark.parametrize(
    ("state", "power_w", "inlet_k"),
    [
        (beavrs.BeavrsState.HOT_ZERO_POWER, 25.0e6, 566.4833),
        (beavrs.BeavrsState.HOT_FULL_POWER, 3411.0e6, 567.3722),
    ],
)
def test_coupled_state_carries_the_table_conditions_and_no_node_states(
    tmp_path: Path, state: beavrs.BeavrsState, power_w: float, inlet_k: float
) -> None:
    path = beavrs.write_beavrs(tmp_path, LIBRARY, pi.KernelChoice.HYBRID, state)
    operating = pi.read_problem_input(path).operating_state.operating_state

    assert float(np.asarray(operating.thermal_power_w)) == pytest.approx(power_w)
    assert float(np.asarray(operating.boron_ppm)) == pytest.approx(975.0)
    # 2250 psia at 6894.757293168361 Pa per psi, and 61.5e6 kg/h at 3600 s per hour.
    assert float(np.asarray(operating.system_pressure_pa)) == pytest.approx(15.5132e6, rel=1e-5)
    assert float(np.asarray(operating.inlet_temperature_k)) == pytest.approx(inlet_k, abs=1e-3)
    assert float(np.asarray(operating.core_flow_kg_s)) == pytest.approx(17083.33, rel=1e-5)
    assert operating.doppler_temperature_k is None
    assert operating.moderator_density_kg_m3 is None
    assert operating.moderator_temperature_k is None


@pytest.mark.parametrize(
    "state", [beavrs.BeavrsState.HOT_ZERO_POWER, beavrs.BeavrsState.HOT_FULL_POWER]
)
def test_coupled_settings_turn_the_feedback_on_with_the_friction_law(
    tmp_path: Path, state: beavrs.BeavrsState
) -> None:
    path = beavrs.write_beavrs(tmp_path, LIBRARY, pi.KernelChoice.HYBRID, state)
    problem = pi.read_problem_input(path)
    assert problem.settings is not None
    coupling = problem.settings.coupling_options

    assert coupling.feedback
    assert coupling.friction_coefficient == pytest.approx(0.204)
    assert coupling.friction_exponent == pytest.approx(0.2)
    assert coupling.power_relaxation == 0.5
    assert problem.settings.solver_options.adjoint is True


def test_coupled_channels_fill_the_fuel_positions_with_every_layer_heated(tmp_path: Path) -> None:
    path = beavrs.write_beavrs(
        tmp_path, LIBRARY, pi.KernelChoice.HYBRID, beavrs.BeavrsState.HOT_FULL_POWER
    )
    thermal = pi.read_problem_input(path).reactor.thermal_hydraulics
    assert thermal is not None
    channel_map = thermal.channel_map
    mask = _mask()

    assert channel_map.shape == (15, 15)
    assert np.array_equal(channel_map >= 0, mask)
    assert int(np.count_nonzero(channel_map >= 0)) == beavrs.FUEL_POSITIONS == 193
    assert (thermal.first_heated_layer, thermal.last_heated_layer) == (0, 16)
    assert thermal.bypass_fraction == pytest.approx(0.05)
    assert thermal.bypass_flow_area_m2 == pytest.approx(0.02)
    assert thermal.bypass_wetted_perimeter_m == pytest.approx(0.3)
    assert len(thermal.assembly_types) == 1


def test_coupled_grids_lie_in_the_heated_length_with_the_mc1_losses(tmp_path: Path) -> None:
    path = beavrs.write_beavrs(
        tmp_path, LIBRARY, pi.KernelChoice.HYBRID, beavrs.BeavrsState.HOT_FULL_POWER
    )
    problem = pi.read_problem_input(path)
    thermal = problem.reactor.thermal_hydraulics
    assert thermal is not None
    (assembly,) = thermal.assembly_types
    height_m = sum(problem.reactor.reactor.width_z_cm) / 100.0
    elevations = np.asarray(assembly.grid_elevation_m, dtype=np.float64)
    losses = np.asarray(assembly.grid_loss_coefficient, dtype=np.float64)

    # Grid 8 (mid 413.5 cm) lies above the top of the active fuel (402.508 cm) and is left out.
    assert elevations.size == 7
    assert np.all((elevations > 0.0) & (elevations < height_m))
    assert np.all(np.diff(elevations) > 0.0)
    # The mid of grid 1 is 38.841 cm, 2.093 cm above the bottom of the mesh at 36.748 cm.
    assert elevations[0] == pytest.approx(0.0209305, abs=1e-9)
    assert elevations[-1] == pytest.approx(3.251195, abs=1e-9)
    assert losses[0] == pytest.approx(0.9070)
    assert np.allclose(losses[1:], 0.9065)


def test_cli_writes_the_coupled_hot_zero_power_problem(tmp_path: Path) -> None:
    status = beavrs.main(
        [
            "--library",
            str(LIBRARY),
            "--kernel",
            "hybrid",
            "--output-dir",
            str(tmp_path),
            "--state",
            "hzp",
        ]
    )
    assert status == 0
    problem = pi.read_problem_input(tmp_path / beavrs.PROBLEM_FILE)
    assert problem.settings is not None
    assert problem.settings.coupling_options.feedback
    assert problem.reactor.thermal_hydraulics is not None
