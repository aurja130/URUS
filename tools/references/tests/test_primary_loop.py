# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the steady primary loop."""

from __future__ import annotations

import csv
import math
from dataclasses import replace
from pathlib import Path

import pytest

from tools.inputs import plant as loop
from tools.references import primary_loop as reference


def test_root_finds_a_simple_and_a_flat_root() -> None:
    assert reference.root(lambda x: x * x - 2.0, 0.0, 2.0) == pytest.approx(
        math.sqrt(2.0), rel=1e-15
    )
    assert reference.root(lambda x: (x - 0.3) ** 3, 0.0, 1.0) == pytest.approx(0.3, abs=1e-4)


def test_the_pump_curve_gives_the_rated_head_and_scales_with_the_square() -> None:
    pump = reference.cases()["zion_merged"].plant.components["pump"]
    assert isinstance(pump, loop.Pump)
    assert reference.curve(pump.head_curve, 1.0, 1.0) == 1.0
    assert reference.curve(pump.head_curve, 0.5, 0.5) == pytest.approx(0.25)
    assert reference.curve(pump.head_curve, 1.0, 0.0) == -0.96


def test_the_check_sees_a_wrong_result() -> None:
    """A pressure, an enthalpy and a flow, each changed by a part in 1e6."""
    case = reference.cases()["unequal_loops"]
    solution = reference.solve(case)
    pressure = {name: list(values) for name, values in solution.pressure.items()}
    pressure["cold_a"][1] *= 1.0 + 1e-6
    assert reference.residuals(case, replace(solution, pressure=pressure))["momentum"] > 1e-6
    enthalpy = {name: list(values) for name, values in solution.enthalpy.items()}
    enthalpy["boiler_b"][3] *= 1.0 + 1e-6
    assert reference.residuals(case, replace(solution, enthalpy=enthalpy))["energy"] > 1e-7
    flow = [value * (1.0 + 1e-6 * (n == 6)) for n, value in enumerate(solution.flow)]
    assert reference.residuals(case, replace(solution, flow=flow))["mass"] > 1e-7
    # Another core flow than the imposed one, everywhere alike.
    flow = [value * (1.0 + 1e-6) for value in solution.flow]
    assert reference.residuals(case, replace(solution, flow=flow))["mass"] > 1e-7


def test_committed_file_is_current_and_balances(tmp_path: Path) -> None:
    path = tmp_path / "reference.csv"
    assert reference.main([str(path)]) == 0
    assert path.read_text() == reference.REFERENCE_CSV.read_text()

    with path.open() as file:
        rows = list(csv.DictReader(file))
    for name in reference.cases():
        value = {
            (row["object"], row["member"]): row["value"]
            for row in rows
            if row["case"] == name and row["index"] == "0"
        }
        # The heat load is the core's heat and the pumps' power.
        heat = float(value["core_state", "heat"]) + float(value["result", "pump_power"])
        assert float(value["result", "heat_load"]) == pytest.approx(heat, rel=1e-13)
