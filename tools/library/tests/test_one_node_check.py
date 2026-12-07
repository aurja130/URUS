# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the one-node check: the problem it writes, the balance it compares, the entries."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import h5py
import numpy as np
import pytest
from numpy.typing import NDArray

from tools.inputs import problem_input as pi
from tools.library.one_node_check import (
    AXIS_UNITS,
    NODE_WIDTH_CM,
    THERMAL_POWER_W,
    TwoGroupData,
    one_node_problem,
    read_library,
    select_entries,
)


def _write_library(
    path: Path,
    *,
    axes: Mapping[str, Sequence[float]],
    names: Sequence[str],
    valid: NDArray[np.uint8],
    quantities: Mapping[str, float],
) -> None:
    """A one-set library whose quantities are constant over the states of every composition."""
    shape = (len(names), *(len(points) for points in axes.values()))
    with h5py.File(str(path), "w") as library:
        library.attrs["format_version"] = 2
        group = library.create_group("composition_sets/beavrs")
        axes_group = group.create_group("axes")
        for axis, points in axes.items():
            dataset = axes_group.create_dataset(axis, data=np.asarray(points, dtype=np.float64))
            dataset.attrs["units"] = AXIS_UNITS[axis]
        group.create_dataset("names", data=list(names), dtype=h5py.string_dtype())
        group.create_dataset("valid", data=valid)
        for quantity, value in quantities.items():
            quantity_group = group.create_group(quantity)
            quantity_group.attrs["units"] = "cm^-1"
            quantity_group.create_dataset("value", data=np.full(shape, value))
            quantity_group.create_dataset("std_dev", data=np.zeros(shape))


_QUANTITIES = {
    "nu_Sigma_f1": 0.01,
    "nu_Sigma_f2": 0.2,
    "Sigma_a1": 0.02,
    "Sigma_a2": 0.1,
    "Sigma_s12": 0.03,
}


def _scalar(value: object) -> float:
    return float(np.asarray(value, dtype=np.float64).item())


def test_problem_input_of_an_entry_reads_back_as_a_reflective_one_node_problem(
    tmp_path: Path,
) -> None:
    library = tmp_path / "library.h5"
    _write_library(
        library,
        axes={
            "fuel_temperature": [900.0],
            "moderator_density": [740.0],
            "moderator_temperature": [580.0],
            "boron": [1000.0],
        },
        names=["UO2_3.1"],
        valid=np.ones((1, 1, 1, 1, 1), dtype=np.uint8),
        quantities=_QUANTITIES,
    )
    entry = next(select_entries(read_library(library), ()))
    problem_path = tmp_path / "problem.h5"

    pi.write_problem_input(one_node_problem(library.resolve(), entry), problem_path)
    problem = pi.read_problem_input(problem_path)

    reactor = problem.reactor.reactor
    assert reactor.width_x_cm == (NODE_WIDTH_CM,)
    assert reactor.width_y_cm == (NODE_WIDTH_CM,)
    assert reactor.width_z_cm == (NODE_WIDTH_CM,)
    assert reactor.composition_map.shape == (1, 1, 1)
    assert not np.any(reactor.composition_map)
    faces = (
        reactor.x_minus,
        reactor.x_plus,
        reactor.y_minus,
        reactor.y_plus,
        reactor.z_minus,
        reactor.z_plus,
    )
    assert all(face.kind is pi.BoundaryKind.REFLECTIVE for face in faces)
    assert reactor.exterior is None
    binding = problem.reactor.library
    assert binding.library_file == library.resolve()
    assert binding.compositions == (
        pi.InputComposition(library_set="beavrs", library_composition="UO2_3.1"),
    )
    state = problem.operating_state.operating_state
    assert _scalar(state.thermal_power_w) == THERMAL_POWER_W
    assert _scalar(state.boron_ppm) == 1000.0
    assert _scalar(state.doppler_temperature_k) == 900.0
    assert _scalar(state.moderator_density_kg_m3) == 740.0
    assert _scalar(state.moderator_temperature_k) == 580.0


def test_k_infinity_is_the_two_group_balance() -> None:
    data = TwoGroupData(
        nu_sigma_f1=0.01, nu_sigma_f2=0.2, sigma_a1=0.02, sigma_a2=0.1, sigma_s12=0.03
    )
    # Group 2 balance: phi_2 = sigma_s12 phi_1 / sigma_a2 = 0.3 phi_1. Production per unit
    # phi_1 is 0.01 + 0.2 * 0.3 = 0.07, removal is 0.02 + 0.03 = 0.05, so k_inf = 1.4.
    assert data.k_infinity() == pytest.approx(1.4, rel=1e-12)


def test_entries_are_the_valid_states_of_each_composition(tmp_path: Path) -> None:
    library = tmp_path / "library.h5"
    # Composition A is valid at boron 1000 only; composition B at both boron points.
    valid = np.array([0, 1, 1, 1], dtype=np.uint8).reshape(2, 1, 1, 1, 2)
    _write_library(
        library,
        axes={
            "fuel_temperature": [900.0],
            "moderator_density": [740.0],
            "moderator_temperature": [580.0],
            "boron": [0.0, 1000.0],
        },
        names=["A", "B"],
        valid=valid,
        quantities=_QUANTITIES,
    )

    entries = list(select_entries(read_library(library), ()))

    assert [(entry.composition, dict(entry.state)["boron"]) for entry in entries] == [
        ("A", 1000.0),
        ("B", 0.0),
        ("B", 1000.0),
    ]
