# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS core with reflectors and rod banks, on a library file with only its pitch."""

from __future__ import annotations

from collections import Counter
from dataclasses import replace
from itertools import accumulate
from pathlib import Path

import h5py
import numpy as np
import pytest

from tools.inputs import beavrs, beavrs_core
from tools.inputs import problem_input as pi

PITCH_CM = 21.50364
# BEAVRS specification Figure 30: clusters per bank.
CLUSTERS = {"A": 4, "B": 8, "C": 8, "D": 5, "SA": 8, "SB": 8, "SC": 4, "SD": 4, "SE": 4}


@pytest.fixture
def library(tmp_path: Path) -> Path:
    path = tmp_path / "library.h5"
    with h5py.File(str(path), "w") as raw:
        raw.create_group("provenance/lattice").attrs["assembly_pitch_cm"] = PITCH_CM
    return path


def _names(document: pi.ReactorDocument) -> list[str]:
    return [entry.library_composition for entry in document.library.compositions]


def _at(document: pi.ReactorDocument, i: int, j: int, k: int) -> str | None:
    index = int(document.reactor.composition_map[k, j, i])
    return None if index < 0 else _names(document)[index]


def test_axial_mesh_is_the_beavrs_axial_mesh() -> None:
    edges = np.array(list(accumulate(beavrs_core.layer_heights_cm(PITCH_CM), initial=15.24436)))
    assert edges.size == 22
    expected = [15.24436, 36.748, 41.828, 62.148, 82.468, 102.788, 123.108, 143.428]
    np.testing.assert_allclose(edges[:8], expected, rtol=0.0, atol=1e-9)
    np.testing.assert_allclose(np.diff(edges[7:21]), 259.08 / 13, rtol=1e-12)
    np.testing.assert_allclose(edges[20:], [402.508, 424.01164], rtol=0.0, atol=1e-9)


def test_reflector_positions_take_the_composition_of_their_fuel_faces() -> None:
    names = beavrs_core.radial_reflectors(beavrs_core.fuel_map())
    counts = Counter(
        name if name.endswith("-ONLY") else name.rsplit("-", 1)[0] for name in names.values()
    )
    assert counts == {"REFLECTOR-FACE": 36, "REFLECTOR-CORNER": 12, "REFLECTOR-CORNER-ONLY": 16}
    # On the core's middle row and column the fuel is on the inner side.
    assert names[16, 8] == "REFLECTOR-FACE-XM"
    assert names[0, 8] == "REFLECTOR-FACE-XP"
    assert names[8, 16] == "REFLECTOR-FACE-YM"
    assert names[8, 0] == "REFLECTOR-FACE-YP"
    # The north-east inner corner of DM1 plan §3.1: six pitches east and north of the centre.
    assert names[14, 14] == "REFLECTOR-CORNER-XMYM"
    assert names[2, 14] == "REFLECTOR-CORNER-XPYM"
    assert names[14, 2] == "REFLECTOR-CORNER-XMYP"
    assert names[2, 2] == "REFLECTOR-CORNER-XPYP"


def test_only_a_position_without_a_fuel_face_is_corner_only() -> None:
    fuel = beavrs_core.fuel_map()
    names = beavrs_core.radial_reflectors(fuel)
    for (i, j), name in names.items():
        beside = [
            (i + di, j + dj)
            for di, dj in beavrs_core.FACES.values()
            if 0 <= i + di < 17 and 0 <= j + dj < 17 and fuel[j + dj, i + di]
        ]
        assert (name == "REFLECTOR-CORNER-ONLY") == (not beside)


def test_rod_banks_stand_where_the_specification_puts_them() -> None:
    positions = beavrs_core.rod_bank_positions()
    assert {name: len(found) for name, found in positions.items()} == CLUSTERS
    # Column H and row 8 are the centre (8, 8); column R is west, row 1 north.
    assert set(positions["D"]) == {(8, 8), (4, 12), (12, 12), (4, 4), (12, 4)}
    assert set(positions["A"]) == {(8, 10), (6, 8), (10, 8), (8, 6)}
    assert (6, 13) not in positions["SC"]
    assert (11, 13) in positions["SC"]  # E-3
    assert (5, 13) in positions["SD"]  # L-3


def test_map_layers_and_orientation(library: Path) -> None:
    document = beavrs_core.reactor(library)
    shape = document.reactor.composition_map.shape
    assert shape == (21, 17, 17)
    assert int((document.reactor.composition_map >= 0).sum()) == 21 * (193 + 64)
    assert _at(document, 8, 8, 0) == "REFLECTOR-BOTTOM"
    assert _at(document, 8, 8, 20) == "REFLECTOR-TOP"
    assert _at(document, 8, 8, 1) == "A16"
    assert _at(document, 16, 8, 0) == _at(document, 16, 8, 20) == "REFLECTOR-FACE-XM"
    assert _at(document, 0, 0, 5) is None
    # Milestone 2 plan §3 2.8: C31-06S at K-1 and C31-15SE at N-3.
    assert _at(document, 6, 15, 5) == "C31-06S"
    assert _at(document, 3, 13, 5) == "C31-15SE"
    faces = document.reactor
    for face in (faces.x_minus, faces.y_plus, faces.z_minus, faces.z_plus, faces.exterior):
        assert face is not None
        assert face.kind is pi.BoundaryKind.VACUUM


def test_inserted_absorbers_end_on_layer_boundaries(library: Path) -> None:
    """The engine's sums (TM §8.1) with the tip at step 0: no fuel layer partly rodded."""
    document = beavrs_core.reactor(library)
    edges = list(accumulate(document.reactor.width_z_cm, initial=0.0))
    for bank in document.rod_banks:
        lower, upper = bank.zone_length_cm
        tip = bank.tip_elevation_at_step_zero_cm
        assert tip == edges[2]
        assert tip + lower == edges[7]
        assert edges[20] <= tip + lower + upper < edges[20] + 1e-9
        assert lower == pytest.approx(101.6)
        assert upper == pytest.approx(259.08)
    # Fully withdrawn, the tip is at the top of the fuel within the step length's rounding.
    tip = edges[2] + 228 * beavrs_core.STEP_LENGTH_CM
    assert tip == pytest.approx(edges[20], abs=1e-3)


def test_every_banked_assembly_has_its_rodded_compositions(library: Path) -> None:
    document = beavrs_core.reactor(library)
    names = _names(document)
    bank = document.rod_banks[0]
    for absorber, row in zip(("AIC", "B4C"), bank.rodded_composition, strict=True):
        rodded = {names[c]: names[r] for c, r in enumerate(row) if r >= 0}
        assert rodded == {base: f"{base}-{absorber}" for base in ("A16", "B24", "C31")}


def test_grids_and_bypass(library: Path) -> None:
    thermal = beavrs_core.reactor(library).thermal_hydraulics
    assert thermal is not None
    assert (thermal.first_heated_layer, thermal.last_heated_layer) == (1, 19)
    assert int((thermal.channel_map >= 0).sum()) == beavrs.FUEL_POSITIONS
    grids = thermal.assembly_types[0].grid_elevation_m
    assert len(grids) == 7  # grid 8 is above the fuel
    assert grids[0] == pytest.approx((38.84105 - 15.24436) / 100.0)
    # Hand values: 11.0990 - 8.9245 - 60 faces x 0.2150364 x 0.022225; 12.9022 + 11.8099 m.
    assert thermal.bypass_flow_area_m2 == pytest.approx(1.8878, abs=1e-4)
    assert thermal.bypass_wetted_perimeter_m == pytest.approx(24.7121, abs=1e-4)


def test_points_round_trip(library: Path, tmp_path: Path) -> None:
    problems = {
        point: pi.read_problem_input(beavrs_core.write_case(tmp_path / point, library, case))
        for point, case in beavrs_core.POINTS.items()
    }
    zero = problems[beavrs_core.Point.HOT_ZERO_POWER]
    full = problems[beavrs_core.Point.HOT_FULL_POWER]
    uniform = problems[beavrs_core.Point.UNIFORM]
    assert zero.control_signals is not None
    assert zero.control_signals.rod_bank_position == (228, 228, 228, 213, 228, 228, 228, 228, 228)
    assert full.operating_state.operating_state.inlet_temperature_k == pytest.approx(567.3167)
    assert full.operating_state.operating_state.thermal_power_w == pytest.approx(3359.835e6)
    assert full.settings is not None
    assert full.settings.xenon_samarium is pi.PoisonOption.EQUILIBRIUM
    state = uniform.operating_state.operating_state
    assert (state.doppler_temperature_k, state.moderator_temperature_k) == (600.0, 550.0)
    assert (state.moderator_density_kg_m3, state.boron_ppm) == (800.0, 975.0)
    assert uniform.settings is not None
    assert uniform.settings.coupling_options.feedback is False


def test_cli_overrides_the_point(library: Path, tmp_path: Path) -> None:
    argv = ["--library", str(library), "--output-dir", str(tmp_path / "out"), "--point", "hzp"]
    assert beavrs_core.main([*argv, "--bank", "C=0", "--fixed-boron", "--boron", "810"]) == 0
    problem = pi.read_problem_input(tmp_path / "out" / beavrs.PROBLEM_FILE)
    assert problem.control_signals is not None
    assert problem.control_signals.rod_bank_position is not None
    assert problem.control_signals.rod_bank_position[2:4] == (0.0, 213.0)
    assert problem.operating_state.operating_state.boron_ppm == 810.0
    assert problem.settings is not None
    assert problem.settings.critical_boron_options.critical_boron_search is False


def test_cli_sets_the_kernel_and_the_nodal_mesh(library: Path, tmp_path: Path) -> None:
    argv = ["--library", str(library), "--output-dir", str(tmp_path / "out"), "--point", "uniform"]
    assert beavrs_core.main([*argv, "--kernel", "nem", "--nodes-per-assembly", "2"]) == 0
    problem = pi.read_problem_input(tmp_path / "out" / beavrs.PROBLEM_FILE)
    assert problem.settings is not None
    assert problem.settings.solver_options.kernel is pi.KernelChoice.NEM
    assert problem.reactor.reactor.nodes_per_assembly == 2


def test_an_unknown_bank_is_rejected(library: Path) -> None:
    case = replace(beavrs_core.POINTS[beavrs_core.Point.UNIFORM], bank_steps={"E": 0.0})
    with pytest.raises(ValueError, match="unknown rod bank E"):
        beavrs_core.problem(library, case)


def test_the_reference_transient_withdraws_bank_d_from_zero_power(library: Path) -> None:
    problem = beavrs_core.problem(library, beavrs_core.reference_transient(0.05))
    signals = problem.control_signals
    settings = problem.settings
    assert signals is not None and signals.schedules is not None and signals.rod_bank_position
    assert settings is not None and settings.transient is not None
    ((bank, table),) = signals.schedules.rod_banks.items()
    assert problem.reactor.rod_banks[bank].name == "D"
    assert (table.time, table.value) == ((0.0, 10.0), (120.0, 132.0))
    assert signals.rod_bank_position[bank] == 120.0
    assert {step for n, step in enumerate(signals.rod_bank_position) if n != bank} == {228.0}
    assert settings.transient.step_size_s == (0.05,)
    assert problem.operating_state.operating_state.thermal_power_w == 25.0e6
