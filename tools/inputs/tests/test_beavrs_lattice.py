# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The BEAVRS assembly-lattice problem input: compositions, pitch and state, on a fake library."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Final

import h5py
import pytest

from tools.inputs import beavrs, beavrs_lattice
from tools.inputs import problem_input as pi

LIBRARY_NAMES: Final = frozenset(
    {
        "A16", "A16-AIC", "A16-B4C", "B24", "B24-12", "B24-16", "B24-AIC", "B24-B4C", "C31",
        "C31-06E", "C31-06N", "C31-06S", "C31-06W", "C31-15NE", "C31-15NW", "C31-15SE",
        "C31-15SW", "C31-16", "C31-20", "C31-AIC", "C31-B4C",
    }
)  # fmt: skip
# The unrodded assemblies of the 193 fuel positions: rods withdrawn, so no AIC or B4C names.
EXPECTED_COUNTS: Final = {
    "A16": 65,
    "B24": 4,
    "B24-12": 28,
    "B24-16": 32,
    "C31": 32,
    "C31-06E": 3,
    "C31-06N": 3,
    "C31-06S": 3,
    "C31-06W": 3,
    "C31-15NE": 1,
    "C31-15NW": 1,
    "C31-15SE": 1,
    "C31-15SW": 1,
    "C31-16": 8,
    "C31-20": 8,
}
PITCH_CM: Final = 21.50364


def _fake_library(path: Path) -> Path:
    """A library file with only the lattice provenance the writer reads."""
    with h5py.File(str(path), "w") as raw:
        raw.create_group("provenance/lattice").attrs["assembly_pitch_cm"] = PITCH_CM
    return path


@pytest.mark.parametrize(
    ("enrichment", "burnable", "expected"),
    [
        ("1.6%", None, "A16"),
        ("2.4%", None, "B24"),
        ("2.4%", "12", "B24-12"),
        ("3.1%", "16", "C31-16"),
        ("3.1%", "6S", "C31-06S"),
        ("3.1%", "15NE", "C31-15NE"),
    ],
)
def test_library_composition_names_the_assembly_with_its_absorber_layout(
    enrichment: str, burnable: str | None, expected: str
) -> None:
    assert beavrs_lattice.library_composition(enrichment, burnable) == expected
    assert expected in LIBRARY_NAMES


def test_fuel_assemblies_take_the_unrodded_library_compositions() -> None:
    template = beavrs.core_lattice_template()
    fuel = beavrs.fuel_mask(template)
    names = beavrs_lattice.assembly_compositions(fuel, template)
    assert len(names) == beavrs.FUEL_POSITIONS
    assert set(names.values()) <= LIBRARY_NAMES
    assert Counter(names.values()) == Counter(EXPECTED_COUNTS)


def test_pitch_is_the_library_provenance_value(tmp_path: Path) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    assert beavrs_lattice.assembly_pitch_cm(library) == PITCH_CM


def test_lattice_problem_is_hot_zero_power_with_feedback_and_the_boron_search(
    tmp_path: Path,
) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    problem_path = beavrs_lattice.write_beavrs_lattice(
        tmp_path / "out", library, pi.KernelChoice.HYBRID
    )
    problem = pi.read_problem_input(problem_path)
    reactor = problem.reactor.reactor
    assert reactor.composition_map.shape == (beavrs_lattice.LAYERS, 15, 15)
    assert problem.reactor.library is not None
    assert len(problem.reactor.library.compositions) == beavrs.FUEL_POSITIONS * (
        beavrs_lattice.LAYERS
    )
    assert problem.reactor.library.library_file == library.resolve()
    assert set(reactor.width_x_cm) == {PITCH_CM}
    assert set(reactor.width_z_cm) == {
        (beavrs_lattice.AXIAL_TOP_CM - beavrs_lattice.AXIAL_BOTTOM_CM) / beavrs_lattice.LAYERS
    }
    state = problem.operating_state.operating_state
    conditions = beavrs.STATE_CONDITIONS[beavrs.BeavrsState.HOT_ZERO_POWER]
    assert state.thermal_power_w == conditions.thermal_power_w
    assert state.boron_ppm == beavrs.BORON_PPM
    assert problem.settings is not None
    assert problem.settings.coupling_options is not None
    assert problem.settings.coupling_options.feedback is True
    assert problem.settings.critical_boron_options.critical_boron_search is True


def test_cli_writes_the_problem_input(tmp_path: Path) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    argv = ["--library", str(library), "--output-dir", str(tmp_path / "cli"), "--kernel", "hybrid"]
    assert beavrs_lattice.main(argv) == 0
    assert (tmp_path / "cli" / beavrs.PROBLEM_FILE).is_file()


def test_hot_full_power_lattice_is_at_hfp_conditions_with_equilibrium_poison(
    tmp_path: Path,
) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    problem_path = beavrs_lattice.write_beavrs_lattice(
        tmp_path / "hfp", library, pi.KernelChoice.HYBRID, beavrs.BeavrsState.HOT_FULL_POWER
    )
    problem = pi.read_problem_input(problem_path)
    state = problem.operating_state.operating_state
    conditions = beavrs.STATE_CONDITIONS[beavrs.BeavrsState.HOT_FULL_POWER]
    assert state.thermal_power_w == conditions.thermal_power_w
    assert state.inlet_temperature_k == beavrs.fahrenheit_to_kelvin(conditions.inlet_temperature_f)
    assert state.boron_ppm == beavrs.BORON_PPM
    assert state.xenon_density_cm3 is None
    assert state.samarium_density_cm3 is None
    assert problem.settings is not None
    assert problem.settings.xenon_samarium is pi.PoisonOption.EQUILIBRIUM
    assert problem.settings.critical_boron_options.critical_boron_search is True


def test_hot_zero_power_lattice_has_no_poison_option(tmp_path: Path) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    problem_path = beavrs_lattice.write_beavrs_lattice(
        tmp_path / "hzp", library, pi.KernelChoice.HYBRID
    )
    problem = pi.read_problem_input(problem_path)
    assert problem.settings is not None
    assert problem.settings.xenon_samarium is None


def test_cli_state_option_selects_hot_full_power(tmp_path: Path) -> None:
    library = _fake_library(tmp_path / "lattice.hdf5")
    out = tmp_path / "cli_hfp"
    argv = ["--library", str(library), "--output-dir", str(out), "--kernel", "hybrid"]
    assert beavrs_lattice.main([*argv, "--state", "hfp"]) == 0
    problem = pi.read_problem_input(out / beavrs.PROBLEM_FILE)
    assert problem.settings is not None
    assert problem.settings.xenon_samarium is pi.PoisonOption.EQUILIBRIUM
