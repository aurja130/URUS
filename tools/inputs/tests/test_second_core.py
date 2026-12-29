# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the second-core and verification-core case writer."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Final, cast

import numpy as np
import pytest
from numpy.typing import NDArray

from tools.inputs import problem_input as pi
from tools.inputs import second_core as sc

_ABSENT: Final = object()
_SECOND_FUEL_CENTRE: Final = (5, 5)
_ZONE_2_LAYER: Final = 6


def _library(tmp_path: Path) -> Path:
    # The writer does not open the library; a path is enough.
    return tmp_path / "second_core_library.hdf5"


def _write(tmp_path: Path, case: str, *options: str) -> Path:
    out = tmp_path / "-".join((case, *options))
    argv = [case, str(out), "--library", str(_library(tmp_path)), *options]
    assert sc.main(argv) == 0
    return out / sc.PROBLEM_FILE


def _read(tmp_path: Path, case: str, *options: str) -> pi.ProblemInput:
    return pi.read_problem_input(_write(tmp_path, case, *options))


def _fuel_positions() -> set[tuple[int, int]]:
    """Independent statement of the second-core fuel: 9 x 9 minus the corner triples."""
    removed: set[tuple[int, int]] = set()
    for i, j in ((1, 1), (2, 1), (1, 2)):
        for x in (i, 10 - i):
            for y in (j, 10 - j):
                removed.add((x, y))
    return {(i, j) for i in range(1, 10) for j in range(1, 10)} - removed


def _neighbours(
    position: tuple[int, int], steps: tuple[tuple[int, int], ...]
) -> list[tuple[int, int]]:
    i, j = position
    return [(i + di, j + dj) for di, dj in steps if 0 <= i + di <= 10 and 0 <= j + dj <= 10]


_FOUR: Final = ((-1, 0), (1, 0), (0, -1), (0, 1))
_EIGHT: Final = (*_FOUR, (-1, -1), (-1, 1), (1, -1), (1, 1))


def _ring_positions() -> set[tuple[int, int]]:
    """Independent statement of the reflector: non-fuel with a fuel 8-neighbour."""
    fuel = _fuel_positions()
    return {
        (i, j)
        for i in range(11)
        for j in range(11)
        if (i, j) not in fuel and any(q in fuel for q in _neighbours((i, j), _EIGHT))
    }


def _flatten(value: object, prefix: str = "") -> dict[str, object]:
    """Every member of a problem input as a path; arrays as (shape, dtype, bytes)."""
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        flat: dict[str, object] = {}
        for field in dataclasses.fields(value):
            flat |= _flatten(getattr(value, field.name), f"{prefix}{field.name}/")
        return flat
    if isinstance(value, np.ndarray):
        arr = cast("NDArray[np.generic]", value)
        return {prefix.rstrip("/"): (arr.shape, arr.dtype.str, arr.tobytes())}
    if isinstance(value, tuple):
        items = cast("tuple[object, ...]", value)
        if any(dataclasses.is_dataclass(item) for item in items):
            nested: dict[str, object] = {}
            for index, item in enumerate(items):
                nested |= _flatten(item, f"{prefix}{index}/")
            return nested
    return {prefix.rstrip("/"): value}


def _differences(base: pi.ProblemInput, other: pi.ProblemInput) -> set[str]:
    left, right = _flatten(base), _flatten(other)
    return {
        key
        for key in left.keys() | right.keys()
        if left.get(key, _ABSENT) != right.get(key, _ABSENT)
    }


def _map(problem: pi.ProblemInput) -> NDArray[np.int64]:
    return np.asarray(problem.reactor.reactor.composition_map)


def _channels(problem: pi.ProblemInput) -> NDArray[np.int64]:
    thermal = problem.reactor.thermal_hydraulics
    assert thermal is not None
    return np.asarray(thermal.channel_map)


# --- second core -------------------------------------------------------------------------------


def test_second_core_has_69_fuel_positions_in_zone_2(tmp_path: Path) -> None:
    layer = _map(_read(tmp_path, "second_core"))[_ZONE_2_LAYER]
    fuel = {(i, j) for j in range(11) for i in range(11) if layer[j, i] in (sc.A16, sc.B24, sc.C31)}
    assert len(fuel) == 69
    assert fuel == _fuel_positions()


def test_excluded_and_reflector_positions_follow_the_ring_rule(tmp_path: Path) -> None:
    layer = _map(_read(tmp_path, "second_core"))[_ZONE_2_LAYER]
    ring = _ring_positions()
    for j in range(11):
        for i in range(11):
            if (i, j) in _fuel_positions():
                continue
            expected = sc.REFLECTOR if (i, j) in ring else sc.EXCLUDED
            assert layer[j, i] == expected, (i, j)
    # Literal spot checks: the corner is excluded; the corner triple is reflector.
    assert layer[0, 0] == sc.EXCLUDED
    assert layer[1, 0] == sc.EXCLUDED
    assert layer[1, 1] == sc.REFLECTOR
    assert layer[2, 1] == sc.REFLECTOR
    assert layer[1, 2] == sc.REFLECTOR


def test_composition_map_is_mirror_symmetric(tmp_path: Path) -> None:
    grid = _map(_read(tmp_path, "second_core"))
    np.testing.assert_array_equal(grid, grid[:, :, ::-1])
    np.testing.assert_array_equal(grid, grid[:, ::-1, :])


def test_radial_loading_is_c31_at_non_fuel_neighbours_else_checkerboard(tmp_path: Path) -> None:
    layer = _map(_read(tmp_path, "second_core"))[_ZONE_2_LAYER]
    fuel = _fuel_positions()
    for i, j in fuel:
        edge = any(q not in fuel for q in _neighbours((i, j), _FOUR))
        if edge:
            assert layer[j, i] == sc.C31, (i, j)
        else:
            expected = sc.A16 if (i + j) % 2 == 0 else sc.B24
            assert layer[j, i] == expected, (i, j)
    assert layer[_SECOND_FUEL_CENTRE[1], _SECOND_FUEL_CENTRE[0]] == sc.A16


def test_axial_zones_one_and_three_are_a16_and_zone_two_is_the_radial_loading(
    tmp_path: Path,
) -> None:
    grid = _map(_read(tmp_path, "second_core"))
    fuel = _fuel_positions()
    for layer in (1, 2, 3, 10, 11, 12):
        for i, j in fuel:
            assert grid[layer, j, i] == sc.A16, (layer, i, j)
    for layer in range(4, 10):
        np.testing.assert_array_equal(grid[layer], grid[_ZONE_2_LAYER])
    for i, j in fuel:
        assert grid[0, j, i] == sc.REFLECTOR
        assert grid[13, j, i] == sc.REFLECTOR


def test_fourteen_layers_sum_to_340_cm_with_heated_layers_1_to_12(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core")
    assert _map(problem).shape[0] == 14
    widths = problem.reactor.reactor.width_z_cm
    assert sum(widths) == pytest.approx(340.0)
    thermal = problem.reactor.thermal_hydraulics
    assert thermal is not None
    assert (thermal.first_heated_layer, thermal.last_heated_layer) == (1, 12)
    assert sum(widths[1:13]) == pytest.approx(300.0)


def test_channels_are_numbered_in_position_order(tmp_path: Path) -> None:
    channels = _channels(_read(tmp_path, "second_core"))
    located = [(i, j) for j in range(11) for i in range(11) if channels[j, i] >= 0]
    assert len(located) == 69
    assert located == sorted(_fuel_positions(), key=lambda p: (p[1], p[0]))
    assert set(np.unique(channels).tolist()) == {-1, 0}


def test_grids_sit_at_the_stated_heights_above_the_heated_bottom(tmp_path: Path) -> None:
    thermal = _read(tmp_path, "second_core").reactor.thermal_hydraulics
    assert thermal is not None
    grids = thermal.assembly_types[0].grid_elevation_m
    # Heated bottom is 0.20 m (layer 0 is 20 cm); the first grid 0.15 m above it, then 0.6 m apart.
    np.testing.assert_allclose(grids, [0.35, 0.95, 1.55, 2.15, 2.75])


def test_second_core_production_tolerances_and_feedback(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core")
    assert problem.settings is not None
    solver = problem.settings.solver_options
    coupling = problem.settings.coupling_options
    assert solver.kernel == pi.KernelChoice.HYBRID
    assert solver.eigenvalue_tolerance == 5e-6
    assert solver.fission_source_l2_tolerance == 5e-5
    assert solver.fission_source_linf_tolerance == 5e-4
    assert coupling.field_tolerance == 5e-4
    assert coupling.fuel_rod_tolerance == 1e-3
    assert coupling.channel_tolerance == 1e-10
    assert coupling.feedback is True


def test_bypass_area_and_perimeter_scale_with_the_reflector_ring(tmp_path: Path) -> None:
    thermal = _read(tmp_path, "second_core").reactor.thermal_hydraulics
    assert thermal is not None
    ring = len(_ring_positions())
    assert thermal.bypass_fraction == pytest.approx(0.06)
    assert thermal.bypass_flow_area_m2 == pytest.approx(0.02 * ring)
    assert thermal.bypass_wetted_perimeter_m == pytest.approx(0.3 * ring)


_AIC_POSITIONS: Final = ((5, 5), (5, 3), (3, 5), (7, 5), (5, 7))
_B4C_POSITIONS: Final = ((3, 3), (3, 7), (7, 3), (7, 7))


def _usage_error(tmp_path: Path, case: str, *options: str) -> int:
    with pytest.raises(SystemExit) as info:
        sc.main([case, str(tmp_path / "out"), "--library", str(_library(tmp_path)), *options])
    return int(cast("int", info.value.code))


def test_rod_banks_are_mirror_symmetric_zone_2_fuel_positions(tmp_path: Path) -> None:
    fuel = _fuel_positions()
    banks = _read(tmp_path, "second_core").reactor.rod_banks
    assert {bank.name: set(bank.assembly_positions) for bank in banks} == {
        "AIC": set(_AIC_POSITIONS),
        "B4C": set(_B4C_POSITIONS),
    }
    for bank in banks:
        positions = set(bank.assembly_positions)
        assert positions <= fuel
        assert positions == {(10 - i, j) for i, j in positions}
        assert positions == {(i, 10 - j) for i, j in positions}


def test_rod_bank_geometry_and_rodded_rows_follow_section_6a(tmp_path: Path) -> None:
    banks = {bank.name: bank for bank in _read(tmp_path, "second_core").reactor.rod_banks}
    aic, b4c = banks["AIC"], banks["B4C"]
    assert aic.zone_length_cm == (340.0,)
    assert aic.rodded_composition == ((4, -1, -1, -1, -1, -1),)
    assert b4c.zone_length_cm == (20.0, 320.0)
    assert b4c.rodded_composition == ((4, -1, -1, -1, -1, -1), (5, -1, -1, -1, -1, -1))
    for bank in (aic, b4c):
        assert bank.step_length_cm == 1.5
        assert bank.tip_elevation_at_step_zero_cm == 20.0
        assert bank.maximum_step == 200.0
        assert bank.flux_weighting_factor == ((1.0, 1.0),) * len(bank.zone_length_cm)


@pytest.mark.parametrize("case", ["second_core", "second_core_verification"])
def test_rod_banks_are_withdrawn_at_maximum_step_by_default(tmp_path: Path, case: str) -> None:
    problem = _read(tmp_path, case)
    assert [bank.name for bank in problem.reactor.rod_banks] == ["AIC", "B4C"]
    assert problem.control_signals == pi.ControlSignalsDocument(rod_bank_position=(200.0, 200.0))


def test_bank_position_option_moves_only_its_bank(tmp_path: Path) -> None:
    base = _read(tmp_path, "second_core")
    moved = _read(tmp_path, "second_core", "--bank-position", "B4C=30")
    assert _differences(base, moved) == {"control_signals/rod_bank_position"}
    assert moved.control_signals == pi.ControlSignalsDocument(rod_bank_position=(200.0, 30.0))


def test_no_rod_banks_option_writes_neither_banks_nor_positions(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core", "--no-rod-banks")
    assert problem.reactor.rod_banks == ()
    assert problem.control_signals is None


def test_rodded_map_changes_only_a16_aic_at_aic_positions_in_heated_layers(
    tmp_path: Path,
) -> None:
    base = _map(_read(tmp_path, "second_core"))
    rodded_problem = _read(tmp_path, "second_core_rodded_map")
    rodded = _map(rodded_problem)
    changed = base != rodded
    assert {tuple(int(v) for v in index) for index in np.argwhere(changed)} == {
        (k, j, i) for k in range(1, 13) for i, j in _AIC_POSITIONS
    }
    assert np.all(rodded[changed] == sc.A16_AIC)
    assert rodded_problem.reactor.rod_banks == ()
    assert rodded_problem.control_signals is None


def test_bank_options_reject_invalid_combinations_with_usage_error(tmp_path: Path) -> None:
    assert _usage_error(tmp_path, "second_core", "--bank-position", "NOPE=10") == 2
    assert _usage_error(tmp_path, "verification_core", "--bank-position", "AIC=10") == 2
    assert _usage_error(tmp_path, "second_core", "--bank-position", "AIC=10", "--no-rod-banks") == 2
    assert _usage_error(tmp_path, "second_core", "--bank-position", "AIC") == 2


# --- verification core -------------------------------------------------------------------------


def test_verification_core_3x3_loading_with_reflector_ring(tmp_path: Path) -> None:
    grid = _map(_read(tmp_path, "verification_core"))
    layer = grid[2]
    assert layer.shape == (5, 5)
    assert layer[2, 2] == sc.A16
    for i, j in ((2, 1), (1, 2), (3, 2), (2, 3)):
        assert layer[j, i] == sc.B24
    for i, j in ((1, 1), (3, 1), (1, 3), (3, 3)):
        assert layer[j, i] == sc.C31
    for j in range(5):
        for i in range(5):
            if not (1 <= i <= 3 and 1 <= j <= 3):
                assert layer[j, i] == sc.REFLECTOR


def test_verification_core_six_layers_heated_1_to_4_and_grids_in_metres(tmp_path: Path) -> None:
    problem = _read(tmp_path, "verification_core")
    assert _map(problem).shape[0] == 6
    assert problem.reactor.reactor.width_z_cm == (20.0, 25.0, 35.0, 30.0, 30.0, 20.0)
    thermal = problem.reactor.thermal_hydraulics
    assert thermal is not None
    assert (thermal.first_heated_layer, thermal.last_heated_layer) == (1, 4)
    np.testing.assert_allclose(thermal.assembly_types[0].grid_elevation_m, [0.40, 0.80, 1.20])
    channels = _channels(problem)
    located = {(i, j) for j in range(5) for i in range(5) if channels[j, i] >= 0}
    assert located == {(i, j) for i in range(1, 4) for j in range(1, 4)}


def test_verification_core_tolerances_and_feedback(tmp_path: Path) -> None:
    problem = _read(tmp_path, "verification_core")
    assert problem.settings is not None
    solver = problem.settings.solver_options
    coupling = problem.settings.coupling_options
    assert solver.eigenvalue_tolerance == 1e-12
    assert solver.fission_source_l2_tolerance == 1e-11
    assert solver.fission_source_linf_tolerance == 1e-10
    assert coupling.field_tolerance == 1e-10
    assert coupling.fuel_rod_tolerance == 1e-9
    assert coupling.channel_tolerance == 1e-12
    assert coupling.feedback is True


def test_verification_rod_bank_is_one_centre_bank_withdrawn_by_default(tmp_path: Path) -> None:
    problem = _read(tmp_path, "verification_core_rod_bank")
    assert [bank.name for bank in problem.reactor.rod_banks] == ["CTR"]
    bank = problem.reactor.rod_banks[0]
    assert bank.assembly_positions == ((2, 2),)
    assert bank.zone_length_cm == (340.0,)
    assert bank.rodded_composition == ((4, -1, -1, -1, -1, -1),)
    assert bank.tip_elevation_at_step_zero_cm == sc.VERIFICATION_LAYER_CM[0]
    assert problem.control_signals == pi.ControlSignalsDocument(rod_bank_position=(200.0,))


def test_verification_rod_bank_option_moves_it_and_no_rod_banks_removes_it(tmp_path: Path) -> None:
    banked = _read(tmp_path, "verification_core_rod_bank")
    moved = _read(tmp_path, "verification_core_rod_bank", "--bank-position", "CTR=0")
    assert moved.control_signals == pi.ControlSignalsDocument(rod_bank_position=(0.0,))
    plain = _read(tmp_path, "verification_core_rod_bank", "--no-rod-banks")
    assert plain.reactor.rod_banks == ()
    assert plain.control_signals is None
    assert _differences(banked, plain)
    assert all(
        key.startswith(("reactor/rod_banks", "control_signals"))
        for key in _differences(banked, plain)
    )


def test_verification_rodded_map_maps_a16_aic_at_the_centre_in_heated_layers_only(
    tmp_path: Path,
) -> None:
    rodded_problem = _read(tmp_path, "verification_core_rodded_map")
    rodded = _map(rodded_problem)
    assert {tuple(int(v) for v in index) for index in np.argwhere(rodded == sc.A16_AIC)} == {
        (k, 2, 2) for k in range(1, 5)
    }
    assert rodded_problem.reactor.rod_banks == ()
    assert rodded_problem.control_signals is None


# --- command-line options ----------------------------------------------------------------------

_BYPASS_KEYS: Final = {
    "reactor/thermal_hydraulics/bypass_fraction",
    "reactor/thermal_hydraulics/bypass_flow_area_m2",
    "reactor/thermal_hydraulics/bypass_wetted_perimeter_m",
}


@pytest.mark.parametrize(
    ("options", "changed"),
    [
        (
            ("--kernel", "finite_difference"),
            {"settings/solver_options/kernel": "finite_difference"},
        ),
        (("--nodal-update-period", "3"), {"settings/solver_options/nodal_update_period": 3}),
        (("--power-relaxation", "0.5"), {"settings/coupling_options/power_relaxation": 0.5}),
        (
            ("--initial-power-shape", "flat"),
            {"settings/coupling_options/initial_power_shape": "flat"},
        ),
        (
            ("--thermal-power-w", "1e8"),
            {"operating_state/operating_state/thermal_power_w": 1e8},
        ),
        (
            ("--no-bypass",),
            {
                "reactor/thermal_hydraulics/bypass_fraction": 0.0,
                "reactor/thermal_hydraulics/bypass_flow_area_m2": None,
                "reactor/thermal_hydraulics/bypass_wetted_perimeter_m": None,
            },
        ),
    ],
)
def test_each_option_changes_exactly_its_member(
    tmp_path: Path, options: tuple[str, ...], changed: dict[str, object]
) -> None:
    base = _read(tmp_path, "verification_core")
    other = _read(tmp_path, "verification_core", *options)
    assert _differences(base, other) == set(changed)
    flat = _flatten(other)
    for key, value in changed.items():
        assert flat[key] == value, key


def test_no_bypass_removes_the_bypass_area_and_perimeter(tmp_path: Path) -> None:
    thermal = _read(tmp_path, "second_core", "--no-bypass").reactor.thermal_hydraulics
    assert thermal is not None
    assert thermal.bypass_fraction == 0.0
    assert thermal.bypass_flow_area_m2 is None
    assert thermal.bypass_wetted_perimeter_m is None


def test_critical_boron_flag_turns_the_search_on_and_keeps_the_start_boron(tmp_path: Path) -> None:
    base = _read(tmp_path, "second_core")
    problem = _read(tmp_path, "second_core", "--critical-boron")
    assert problem.settings is not None
    options = problem.settings.critical_boron_options
    assert options.critical_boron_search is True
    assert options.target_eigenvalue is None
    assert options.boron_tolerance == 0.05
    assert problem.operating_state.operating_state.boron_ppm == sc.BORON_PPM
    changed = {
        "settings/critical_boron_options/critical_boron_search",
        "settings/critical_boron_options/boron_tolerance",
    }
    assert _differences(base, problem) == changed


def test_target_eigenvalue_flag_sets_k_target_of_the_search(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core", "--critical-boron", "--target-eigenvalue", "0.98")
    assert problem.settings is not None
    assert problem.settings.critical_boron_options.target_eigenvalue == 0.98


def test_verification_tolerances_set_the_boron_tolerance_of_the_search(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core_verification", "--critical-boron")
    assert problem.settings is not None
    assert problem.settings.solver_options.eigenvalue_tolerance == 1e-12
    assert problem.settings.critical_boron_options.boron_tolerance == 1e-8


def test_critical_boron_options_are_absent_without_the_flag(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core")
    assert problem.settings is not None
    assert problem.settings.critical_boron_options == pi.CriticalBoronOptions()


def test_target_eigenvalue_without_critical_boron_is_a_usage_error(tmp_path: Path) -> None:
    assert _usage_error(tmp_path, "second_core", "--target-eigenvalue", "0.98") == 2


def test_boron_option_overrides_the_stated_boron_exactly(tmp_path: Path) -> None:
    base = _read(tmp_path, "second_core")
    problem = _read(tmp_path, "second_core", "--boron", "512.3")
    assert problem.operating_state.operating_state.boron_ppm == 512.3
    assert _differences(base, problem) == {"operating_state/operating_state/boron_ppm"}


def test_boron_option_is_the_search_start_with_critical_boron(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core", "--critical-boron", "--boron", "700")
    assert problem.operating_state.operating_state.boron_ppm == 700.0
    assert problem.settings is not None
    options = problem.settings.critical_boron_options
    assert options is not None
    assert options.critical_boron_search is True


# --- error cases -------------------------------------------------------------------------------


def test_missing_thermal_hydraulics_drops_exactly_the_thermal_group(tmp_path: Path) -> None:
    base = _read(tmp_path, "verification_core")
    other = _read(tmp_path, "missing_thermal_hydraulics")
    group = "reactor/thermal_hydraulics"
    expected = {group} | {k for k in _flatten(base) if k.startswith(group + "/")}
    assert "reactor/thermal_hydraulics/channel_map" in expected
    assert _differences(base, other) == expected
    assert other.reactor.thermal_hydraulics is None


def test_invalid_coupling_option_sets_field_tolerance_to_zero(tmp_path: Path) -> None:
    base = _read(tmp_path, "verification_core")
    other = _read(tmp_path, "invalid_coupling_option")
    assert _differences(base, other) == {"settings/coupling_options/field_tolerance"}
    assert other.settings is not None
    assert other.settings.coupling_options.field_tolerance == 0.0


def test_missing_core_flow_leaves_only_the_flow_unset(tmp_path: Path) -> None:
    base = _read(tmp_path, "verification_core")
    other = _read(tmp_path, "missing_core_flow")
    assert _differences(base, other) == {"operating_state/operating_state/core_flow_kg_s"}
    assert other.operating_state.operating_state.core_flow_kg_s is None


# --- cases and CLI -----------------------------------------------------------------------------


@pytest.mark.parametrize("case", sorted(sc.CASES))
def test_every_case_writes_a_readable_problem_input(tmp_path: Path, case: str) -> None:
    problem = _read(tmp_path, case)
    assert problem.reactor is not None


def test_unknown_case_exits_nonzero(tmp_path: Path) -> None:
    with pytest.raises(SystemExit) as info:
        sc.main(["no_such_case", str(tmp_path / "out"), "--library", str(_library(tmp_path))])
    assert info.value.code != 0


def test_xenon_samarium_equilibrium_flag_writes_only_the_poison_option(tmp_path: Path) -> None:
    base = _read(tmp_path, "second_core")
    problem = _read(tmp_path, "second_core", "--xenon-samarium", "equilibrium")
    assert problem.settings is not None
    assert problem.settings.xenon_samarium is pi.PoisonOption.EQUILIBRIUM
    assert _differences(base, problem) == {"settings/xenon_samarium"}


def test_xenon_samarium_none_is_not_written(tmp_path: Path) -> None:
    problem = _read(tmp_path, "second_core", "--xenon-samarium", "none")
    assert problem.settings is not None
    assert problem.settings.xenon_samarium is None


def test_transient_writes_the_schedules_and_turns_the_feedback_off(tmp_path: Path) -> None:
    problem = _read(
        tmp_path,
        "second_core",
        *("--transient", "2", "0.1", "--bank-position", "B4C=100"),
        *("--bank-schedule", "B4C=0:100,1:90", "--boron-schedule", "0:0,1:0,1:-20"),
    )
    assert problem.settings is not None
    assert problem.settings.coupling_options.feedback is False
    assert problem.settings.solver_options.kernel is pi.KernelChoice.HYBRID
    assert problem.settings.transient == pi.TransientOptions(
        step_end_time_s=(2.0,),
        step_size_s=(0.1,),
        field_time_s=(2.0,),
        delayed_fractions=pi.DelayedFractions.PHYSICAL,
    )
    assert problem.control_signals is not None
    assert problem.control_signals.rod_bank_position == (200.0, 100.0)
    assert problem.control_signals.schedules == pi.Schedules(
        rod_banks={1: pi.KnobTable(time=(0.0, 1.0), value=(100.0, 90.0))},
        boron_change=pi.KnobTable(time=(0.0, 1.0, 1.0), value=(0.0, 0.0, -20.0)),
    )


def test_transient_feedback_keeps_the_coupled_case(tmp_path: Path) -> None:
    steady = _read(tmp_path / "steady", "second_core")
    problem = _read(
        tmp_path / "transient", "second_core", "--transient", "2", "0.1", "--transient-feedback"
    )
    assert problem.settings is not None
    assert steady.settings is not None
    assert problem.settings.coupling_options == steady.settings.coupling_options
    assert problem.settings.coupling_options.feedback is True
    assert problem.operating_state == steady.operating_state
    assert problem.settings.transient is not None


@pytest.mark.parametrize(
    "options",
    [
        ("--boron-schedule", "0:0"),
        ("--power-schedule", "0:1"),
        ("--transient", "1", "0.1", "--bank-schedule", "D=0:200"),
        ("--transient", "1", "0.1", "--boron-schedule", "0:0:0"),
        ("--transient-feedback",),
    ],
)
def test_schedules_that_cannot_be_written_are_usage_errors(
    tmp_path: Path, options: tuple[str, ...]
) -> None:
    assert _usage_error(tmp_path, "second_core", *options) == 2
