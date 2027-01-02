# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The reference of a loop without coolant pumps: its file is current and balances."""

from __future__ import annotations

import csv
from functools import cache

import numpy as np
import pytest

from tools.references import low_flow_loop as reference

CASES = tuple(reference.cases())


@cache
def _file_rows() -> tuple[tuple[str, ...], ...]:
    with reference.REFERENCE_CSV.open(newline="") as file:
        return tuple(tuple(row) for row in csv.reader(file))[1:]


def _state(name: str) -> np.ndarray:
    return np.array([float(row[4]) for row in _file_rows() if row[:2] == (name, "state")])


def _flows(name: str) -> dict[tuple[str, str], float]:
    connections = reference.cases()[name].plant.connections
    flows = [float(r[4]) for r in _file_rows() if r[:2] == (name, "result/connections")]
    return dict(zip(connections, flows, strict=True))


@pytest.mark.parametrize("name", CASES)
def test_committed_file_is_current_and_balances(name: str) -> None:
    case = reference.cases()[name]
    network = reference.Network(case)
    x = _state(name)
    rows = [tuple(map(str, row)) for row in reference.file_rows(name, case, network, x)]
    assert rows == [row for row in _file_rows() if row[0] == name]
    assert np.abs(network.misses(x)).max() < reference.RESIDUAL_LIMIT


def test_the_check_sees_a_wrong_result() -> None:
    network = reference.Network(reference.cases()["train_warm"])
    x = _state("train_warm")
    for column in (0, len(network.cells) + 1, 2 * len(network.cells) + 2, len(x) - 1):
        wrong = x.copy()
        wrong[column] *= 1.0 + 1e-6
        assert np.abs(network.misses(wrong)).max() > 1e-9


def test_little_heat_leaves_the_loops_to_the_train_and_more_heat_turns_them() -> None:
    cold, warm = _flows("train_cold"), _flows("train_warm")
    for name in ("a", "b"):
        through_boiler = (f"boiler_{name}.outlet", f"suction_{name}.inlet")
        assert cold[through_boiler] < -10.0
        assert warm[through_boiler] > 10.0
