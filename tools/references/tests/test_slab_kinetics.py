# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the slab kinetics reference script."""

from __future__ import annotations

import csv

import pytest

from tools.references import slab_kinetics as sk


def test_committed_table_is_what_the_script_gives() -> None:
    with sk.TABLE.open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file))
    expected = sk.table()
    assert len(rows) == len(expected)
    for row, values in zip(rows, expected, strict=True):
        for name, value in zip(sk.COLUMNS, values, strict=True):
            assert float(row[name]) == pytest.approx(value, rel=1e-8)


def test_the_cells_converge_at_second_order_to_the_table() -> None:
    """The solve on cells twice as wide has about four times the error."""
    reference = sk.table()
    wide = sk.solve(2.0 * sk.CELL_CM)
    narrow = sk.solve(sk.CELL_CM)
    for (_, power, _), w, n in zip(reference, wide, narrow, strict=True):
        assert (w[0] - power) / (n[0] - power) == pytest.approx(4.0, abs=0.2)


def test_nothing_changes_without_a_ramp(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(sk, "RAMP_PPM", 0.0)
    for power, share in sk.solve(5.0):
        assert power == pytest.approx(1.0, abs=1e-9)
        assert share == pytest.approx(0.5, abs=1e-9)
