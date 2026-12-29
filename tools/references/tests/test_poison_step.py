# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""Tests of the reference of one step of the poisons."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from tools.references import poison_step as reference


def test_a_long_step_reaches_the_equilibrium() -> None:
    end = reference.step(reference.EMPTY, reference.FULL, "1.3e-4", "2.0e-6", "1e9")
    iodine, xenon, promethium = (float(x) for x in reference.FULL)
    expected = [
        iodine / float(reference.IODINE_DECAY),
        (iodine + xenon) / (float(reference.XENON_DECAY) + 1.3e-4),
        promethium / float(reference.PROMETHIUM_DECAY),
        promethium / 2.0e-6,
    ]
    assert end == pytest.approx(expected, rel=1.0e-14)


def test_a_single_nuclide_decays() -> None:
    end = reference.step(("1", "0", "0", "0"), reference.NONE, "0", "0", "30000")
    assert end[0] == pytest.approx(math.exp(-30000 * 2.93e-5), rel=1.0e-15)


def test_committed_file_is_current(tmp_path: Path) -> None:
    path = tmp_path / "reference.csv"
    assert reference.main([str(path)]) == 0
    assert path.read_text() == reference.REFERENCE_CSV.read_text()
