# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the steady primary loop."""

from __future__ import annotations

import csv
import math
from dataclasses import replace
from functools import cache
from itertools import groupby

import pytest

from tools.inputs import plant as loop
from tools.references import primary_loop as reference


@cache
def _marched(name: str) -> reference.Solution:
    return reference.solve(reference.cases()[name])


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
    solution = _marched("unequal_loops")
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


def _file_rows() -> list[dict[str, str]]:
    with reference.REFERENCE_CSV.open() as file:
        return list(csv.DictReader(file))


def test_committed_file_is_current_and_balances() -> None:
    """The input of every case and the results of those that are marched, bit for bit; the results
    of the others, which take a minute, by their balances."""
    rows = _file_rows()
    assert [name for name, _ in groupby(row["case"] for row in rows)] == list(reference.cases())
    for name, case in reference.cases().items():
        own = [tuple(row.values()) for row in rows if row["case"] == name]
        value = {(row[1], row[2], int(row[3])): row[4] for row in own}
        solution = _solution_in(value, case) if case.layout is None else _marched(name)
        expected = reference.plant_rows(name, case.plant)
        expected += reference.result_rows(name, case, solution)
        assert own == [tuple(map(str, row)) for row in expected]
        assert max(reference.residuals(case, solution).values()) < reference.RESIDUAL_LIMIT
        # The heat load is the core's heat and the pumps' power.
        heat = float(value["core_state", "heat", 0]) + float(value["result", "pump_power", 0])
        assert float(value["result", "heat_load", 0]) == pytest.approx(heat, rel=1e-10)


def _solution_in(
    value: dict[tuple[str, str, int], str], case: reference.Case
) -> reference.Solution:
    def series(name: str, member: str) -> list[float]:
        found: list[float] = []
        while (name, member, len(found)) in value:
            found.append(float(value[name, member, len(found)]))
        return found

    parts = [name for name in case.plant.components if ("result/" + name, "enthalpy", 0) in value]
    return reference.Solution(
        relative_speed=series("result", "relative_speed")[0],
        secondary_temperature=series("result", "secondary_temperature")[0],
        heat_load=series("result", "heat_load")[0],
        pump_power=series("result", "pump_power")[0],
        enthalpy={name: series(f"result/{name}", "enthalpy") for name in parts},
        pressure={name: series(f"result/{name}", "pressure") for name in parts}
        | {"core": series("result/core", "inlet_pressure")},
        flow=series("result/connections", "flow"),
    )


def test_without_pumps_the_flow_goes_with_the_cube_root_of_the_power() -> None:
    flow = {
        row["case"]: float(row["value"])
        for row in _file_rows()
        if row["object"] == "result/connections" and row["index"] == "1"
    }
    for percent in (3, 5):
        ratio = flow[f"circulation_{percent}"] / flow["circulation_2"]
        assert ratio == pytest.approx((percent / 2) ** (1 / 3), rel=0.05)


def test_a_pump_at_rest_lets_its_loop_run_backwards() -> None:
    case = reference.cases()["one_pump_at_rest"]
    flows = [
        float(row["value"])
        for row in _file_rows()
        if row["case"] == "one_pump_at_rest"
        and row["object"] == "result/connections"
        and row["member"] == "flow"
    ]
    of = dict(zip((source for source, _ in case.plant.connections), flows, strict=True))
    assert of["pump_d.outlet"] < -0.05 * case.core.flow_kg_s
    assert of["pump.outlet"] > case.core.flow_kg_s


def test_a_mixing_plane_keeps_the_enthalpy_of_a_lone_stream() -> None:
    stream = reference.Stream(10.0, 1.2e6, (1.0, 0.0))
    leaving = [reference.Stream(4.0, 0.0, (0.0, 1.0)), reference.Stream(6.0, 0.0, (1.0, 0.0))]
    assert reference.mixed([stream], leaving, 0.2) == pytest.approx([1.2e6, 1.2e6])


def test_a_mixing_plane_conserves_the_energy_of_its_streams() -> None:
    entering = [
        reference.Stream(5.0, 1.0e6, (1.0, 0.0)),
        reference.Stream(3.0, 1.3e6, (0.0, 1.0)),
        reference.Stream(2.0, 1.1e6, (-1.0, 0.0)),
    ]
    leaving = [
        reference.Stream(4.0, 0.0, (1.0, 0.0)),
        reference.Stream(3.0, 0.0, (0.0, 1.0)),
        reference.Stream(3.0, 0.0, (-0.6, 0.8)),
    ]
    out = reference.mixed(entering, leaving, 0.2)
    heat_in = sum(s.flow * s.enthalpy for s in entering)
    heat_out = sum(s.flow * h for s, h in zip(leaving, out, strict=True))
    assert heat_out == pytest.approx(heat_in, rel=1e-12)


def _case_solution(name: str) -> reference.Solution:
    value = {
        (row["object"], row["member"], int(row["index"])): row["value"]
        for row in _file_rows()
        if row["case"] == name
    }
    return _solution_in(value, reference.cases()[name])


def test_a_sector_loop_with_a_stronger_generator_returns_colder_water() -> None:
    solution = _case_solution("sectors_cold_loop")
    cold = {n: solution.enthalpy[f"downcomer_{n}"][-1] for n in range(1, 5)}
    assert all(cold[1] < cold[n] for n in (2, 3, 4))


def test_a_sector_loop_with_its_pump_at_rest_runs_backwards() -> None:
    case = reference.cases()["sectors_pump_at_rest"]
    solution = _case_solution("sectors_pump_at_rest")
    of = dict(zip((source for source, _ in case.plant.connections), solution.flow, strict=True))
    assert of["pump_1.outlet"] < 0.0
    assert all(of[f"pump_{n}.outlet"] > 0.0 for n in (2, 3, 4))
