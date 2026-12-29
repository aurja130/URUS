# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of the decay heat."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from tools.references import decay_heat as reference


def test_stored_energy_of_slow_and_fast_groups() -> None:
    # A group that barely decays gains what it is fed; one that decays at once follows the power.
    assert reference.stored_energy(1.0, 1.0e-12) == pytest.approx(1.0e12 + 3.0 - 5.0, abs=1.0e-3)
    fast = reference.stored_energy(1.0, 1.0e4)
    slope = (reference.END_POWER_W - 1.0) / reference.STEP_S
    assert fast == pytest.approx(reference.END_POWER_W / 1.0e4 - slope / 1.0e8, rel=1.0e-9)
    assert math.isfinite(fast)


def test_committed_file_is_current(tmp_path: Path) -> None:
    path = tmp_path / "reference.csv"
    assert reference.main([str(path)]) == 0
    assert path.read_text() == reference.REFERENCE_CSV.read_text()
