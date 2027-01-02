# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2027 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The reference of the three-node problem by itself."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from tools.references import three_node as reference

CASES = reference.cases()


def _values(solution: reference.Solution) -> reference.Array:
    return np.concatenate(
        [solution.current_below, solution.current_above, *solution.materials], dtype=np.float64
    )


def test_committed_file_is_current() -> None:
    """Digits that round-off of the linear algebra may change count as equal."""
    rows = reference.rows()
    committed = reference.REFERENCE_CSV.read_text().splitlines()
    assert len(rows) == len(committed)
    for row, line in zip(rows[1:], committed[1:], strict=True):
        name, value = row.rsplit(",", 1)
        committed_name, committed_value = line.rsplit(",", 1)
        assert name == committed_name
        assert float(value) == pytest.approx(float(committed_value), rel=1e-9, abs=1e-12)


@pytest.mark.parametrize("name", CASES)
def test_the_fine_solution_approaches_the_exact_one_at_second_order(name: str) -> None:
    exact = _values(reference.exact(CASES[name]))
    miss = [
        float(np.abs(_values(reference.fine(CASES[name], meshes)) - exact).max())
        for meshes in (20, 40, 80)
    ]
    assert np.log2(miss[0] / miss[1]) == pytest.approx(2.0, abs=0.1)
    assert np.log2(miss[1] / miss[2]) == pytest.approx(2.0, abs=0.1)


def test_water_of_one_kind_between_equal_neighbours() -> None:
    """Constant leakage and three equal nodes: the flux is that of the source, no current."""
    water = reference.Material((1.5, 0.3), (0.04, 0.02), 0.035, (0.0, 0.0))
    source = (4.0e-3, 2.0e-3)
    fast = source[0] / 0.04
    flux = (fast, (source[1] + 0.035 * fast) / 0.02)
    node = reference.Node(
        20.0, flux, ((-source[0], -source[1]), (0.0, 0.0), (0.0, 0.0)), ((1.0, water),)
    )
    halves = replace(node, materials=((0.3, water), (1.0, water)))
    case = reference.Case(node, halves, node)
    for solution in (reference.fine(case, 8), reference.exact(case)):
        assert np.abs([solution.current_below, solution.current_above]).max() < 1e-12
        for mean in solution.materials:
            assert mean == pytest.approx(flux)
