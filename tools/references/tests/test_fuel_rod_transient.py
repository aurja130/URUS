# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the fuel rod's heat capacities."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from tools.references import fuel_rod_transient as reference


def fink(t: float) -> float:
    """Fink et al. (1981) without its defect term, Kolev Eq. (17.2.21), J/(kg K); below 1000 K."""
    x = 516.11 / t
    return 289.67 * x**2 * math.exp(x) / (math.exp(x) - 1.0) ** 2 + 2.8604e-2 * t


@pytest.mark.parametrize("temperature_k", [300.0, 450.0, 600.0, 900.0])
def test_specific_heat_agrees_with_finks_fit(temperature_k: float) -> None:
    # Against the measurements Kolev states 0.9 % for Fink's fit below 1000 K and 3 J/(kg K) for
    # MATPRO's; two fits may differ by the sum.
    specific_heat = reference.uo2(temperature_k) / reference.uo2_density()
    expected = fink(temperature_k)
    assert specific_heat == pytest.approx(expected, abs=0.009 * expected + 3.0)


def test_committed_file_is_current(tmp_path: Path) -> None:
    path = tmp_path / "reference.csv"
    assert reference.main([str(path)]) == 0
    assert path.read_text() == reference.REFERENCE_CSV.read_text()
