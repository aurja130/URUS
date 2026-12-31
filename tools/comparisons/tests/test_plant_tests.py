# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The startup test comparison on made-up results; no engine runs."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pytest

from tools.comparisons import plant_scenarios as ps
from tools.comparisons import plant_tests as pt


def _history(tmp_path: Path, flow: list[float]) -> ps.History:
    path = tmp_path / "output.h5"
    with h5py.File(str(path), "w") as file:
        file["transient/history/time"] = np.arange(0.0, 10.5, 0.5)
        file["transient/history/core_flow"] = 17000.0 * np.asarray(flow)
    return ps.History(path)


def test_a_coastdown_is_judged_at_its_largest_miss(tmp_path: Path) -> None:
    test = pt.Coastdown("made up", 4, 4, tuple(1.0 - 0.05 * n for n in range(11)))
    flow = [1.0 - 0.025 * n for n in range(21)]
    flow[14] -= 0.06  # at 7 s
    judged, listed = pt.coastdown_rows(test, _history(tmp_path, flow))
    assert "at 7 s" in judged.quantity
    assert judged.computed - judged.measured == pytest.approx(-0.06)
    assert judged.verdict == "FAIL"
    assert (listed.verdict, listed.computed) == ("listed", pytest.approx(0.5))


def test_circulation_between_the_powers_follows_a_power_law() -> None:
    points = {
        p: (0.04 * pt.NOMINAL_FLOW_KG_S * p ** (1.0 / 3.0), 20.0 * p ** (2.0 / 3.0))
        for p in (1.0, 2.8, 5.3)
    }
    rows = pt.circulation_rows(points)
    assert rows[0].computed == pytest.approx(20.0 * pt.JUDGED_POWER ** (2.0 / 3.0))
    assert rows[0].verdict == "pass"
    below = next(row for row in rows if row.quantity.startswith("flow at 0.79 %"))
    assert below.computed == pytest.approx(4.0 * 0.79 ** (1.0 / 3.0))
    assert [row.verdict for row in rows].count("listed") == len(rows) - 1
