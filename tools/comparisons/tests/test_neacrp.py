# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The NEACRP comparison: the peak of a power history."""

from __future__ import annotations

import numpy as np
import pytest

from tools.comparisons import neacrp


def test_the_peak_of_a_parabola_is_found_between_unequal_steps() -> None:
    time = np.array([0.0, 0.12, 0.25, 0.30, 0.45])
    power = 120.0 - 500.0 * (time - 0.22) ** 2
    height, when = neacrp.peak(time, power)
    assert height == pytest.approx(120.0, abs=1e-10)
    assert when == pytest.approx(0.22, abs=1e-12)


def test_a_peak_at_the_end_is_taken_as_it_is() -> None:
    assert neacrp.peak(np.array([0.0, 1.0]), np.array([1.0, 2.0])) == (2.0, 1.0)


def test_no_parabola_crosses_the_end_of_the_ejection() -> None:
    time = np.array([0.095, 0.100, 0.105])
    assert neacrp.peak(time, np.array([107.0, 108.0, 107.99])) == (108.0, 0.1)
