# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The NEACRP input: its library against the specification's formula, its rods and its core."""

from __future__ import annotations

from pathlib import Path
from typing import cast

import numpy as np
import pytest
from numpy.typing import NDArray

from tools.inputs import neacrp
from tools.inputs import problem_input as pi


def _between(points: NDArray[np.float64]) -> NDArray[np.float64]:
    return 0.5 * (points[1:] + points[:-1])


def test_the_table_meets_the_formula_between_its_points() -> None:
    """Milestone 3 plan §3 3.8: within 1e-4 for D at the middle of every cell."""
    axes = [neacrp.AXES[name][0] for name in neacrp.AXES]
    roots = [np.sqrt(axes[0]), axes[1], axes[2], axes[3]]
    for name in neacrp.composition_names():
        doppler, density, moderator, boron = np.meshgrid(*axes, indexing="ij")
        table = neacrp.cross_sections(name, boron, moderator, density / 1000.0, doppler)
        middle = np.meshgrid(*(_between(points) for points in roots), indexing="ij")
        exact = neacrp.cross_sections(
            name, middle[3], middle[2], middle[1] / 1000.0, middle[0] ** 2
        )
        for index in range(9):
            diffusion = index in (0, 5)
            values = 1.0 / table[index] if diffusion else table[index]
            for axis in range(4):
                values = np.apply_along_axis(_between, axis, values)
            wanted = 1.0 / exact[index] if diffusion else exact[index]
            limit = 1.0e-4 if diffusion else 1.0e-12
            assert values == pytest.approx(wanted, rel=limit, abs=1e-18), (name, index)


@pytest.mark.parametrize("case", sorted(neacrp.CASES))
def test_every_rod_stands_over_a_fuel_it_can_change(case: str, tmp_path: Path) -> None:
    problem = pi.read_problem_input(neacrp.write_case(case, tmp_path, neacrp.Numerics()))
    core = problem.reactor.reactor.composition_map[20]
    names = neacrp.composition_names()
    positions = [place for bank in problem.reactor.rod_banks for place in bank.assembly_positions]
    assert len(positions) == len(set(positions)) == 49
    for bank in problem.reactor.rod_banks:
        absorber = bank.rodded_composition[0]
        for i, j in bank.assembly_positions:
            assert names[absorber[int(core[j, i])]].startswith(names[int(core[j, i])] + "+CA")
    schedules = problem.control_signals and problem.control_signals.schedules
    assert schedules is not None
    ((ejected, table),) = schedules.rod_banks.items()
    assert table.value[-1] == neacrp.STEPS
    count = len(problem.reactor.rod_banks[ejected].assembly_positions)
    assert count == {"A": 1, "B": 4, "C": 1}[case[0]]


def test_the_core_has_157_assemblies_of_the_height_given(tmp_path: Path) -> None:
    numerics = neacrp.Numerics(layer_limit_cm=5.0)
    reactor = pi.read_problem_input(neacrp.write_case("A1", tmp_path, numerics)).reactor
    hydraulics = cast(pi.ThermalHydraulics, reactor.thermal_hydraulics)
    assert int((hydraulics.channel_map >= 0).sum()) == 157
    widths = reactor.reactor.width_z_cm
    heated = widths[hydraulics.first_heated_layer : hydraulics.last_heated_layer + 1]
    assert sum(heated) == pytest.approx(367.3)
    assert max(widths) <= 5.0


def test_table_entries_and_ejections_are_those_of_the_specification(tmp_path: Path) -> None:
    """By hand from Tables 2.6.4, 2.6.11 and 2.5.1 and from Figures 3.1 to 3.6."""
    at_reference = (1200.2, 579.75, 0.7125, 891.45)
    assert neacrp.cross_sections("4", *at_reference)[7] == pytest.approx(0.0839026)
    assert neacrp.cross_sections("4+CA1", *at_reference)[6] == pytest.approx(0.0652550 + 0.0255875)
    hotter = neacrp.cross_sections("11", 1200.2, 579.75, 0.8125, 891.45)[1]
    assert hotter == pytest.approx(0.0166175 + 0.1 * 0.0278259)
    centre, edge = (8, 8), (14, 8)
    ejections = {"A1": (centre, 0.0), "A2": (centre, 100.0), "B1": (edge, 0.0),
                 "B2": (edge, 150.0), "C1": (edge, 0.0), "C2": (edge, 100.0)}  # fmt: skip
    for case, (place, step) in ejections.items():
        problem = pi.read_problem_input(neacrp.write_case(case, tmp_path, neacrp.Numerics()))
        signals = problem.control_signals
        assert signals is not None and signals.schedules is not None
        ((bank, table),) = signals.schedules.rod_banks.items()
        assert place in problem.reactor.rod_banks[bank].assembly_positions
        assert (table.time, table.value) == ((0.0, 0.1), (step, 228.0)), case
