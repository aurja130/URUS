# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.
"""The scenarios' schedules and verdicts on made-up numbers; no engine runs."""

from __future__ import annotations

import math

import numpy as np
import pytest

from tools.comparisons import plant_scenarios as ps

BASIS = ps.Basis(
    rod_worth_pcm=-100.0,
    power_defect_pcm=(130.0, -130.0),
    inlet_k=(-10.0, -5.0, 5.0),
    inlet_pcm=(160.0, 80.0, -90.0),
    boron_ppm=630.0,
    power=(0.02, 0.5, 1.0),
    power_boron_ppm=(715.0, 676.0, 630.0),
    programme_h=(0.0, 2.0, 6.0, 48.0),
    programme_ppm=(900.0, 900.0, 820.0, 650.0),
    programme_xenon_cm3=1.7e15,
)


def test_a_loss_of_reactivity_is_made_up_by_colder_water() -> None:
    assert BASIS.inlet_change_k(-80.0) == pytest.approx(-5.0)
    assert BASIS.inlet_change_k(-120.0) == pytest.approx(-7.5)
    assert BASIS.inlet_change_k(45.0) == pytest.approx(2.5)


def test_the_margin_holds_on_both_sides_of_a_negative_estimate() -> None:
    assert ps.about("s", "q", -0.30, -0.41).passed
    assert not ps.about("s", "q", -0.28, -0.41).passed
    assert not ps.about("s", "q", 0.41, -0.41).passed
    assert not ps.about("s", "q", math.nan, 1.0).passed


def test_a_crossing_lies_between_two_steps() -> None:
    time = np.array([0.0, 1.0, 3.0])
    assert ps.crossing(time, np.array([1.0, 0.8, 0.4]), 0.5) == pytest.approx(2.5)
    assert ps.crossing(time, np.array([1.0, 0.8, 0.7]), 0.5) == math.inf


def test_the_charged_boron_carries_a_mixed_volume_along_the_programme() -> None:
    hours = np.arange(0.0, 48.5, 0.5)
    wanted = 900.0 - 250.0 * (1.0 - np.exp(-hours / 15.0))
    basis = ps.replace(
        BASIS, programme_h=tuple(hours.tolist()), programme_ppm=tuple(wanted.tolist())
    )
    table = ps.charged_boron(basis)
    boron, step = 900.0, 60.0
    for time in np.arange(0.0, 48.0 * ps.HOUR, step):
        share = np.clip((time / ps.HOUR - ps.RISE_START_H) / 6.0, 0.0, 1.0)
        water = ps.ALL_WATER_KG[0] + (ps.ALL_WATER_KG[1] - ps.ALL_WATER_KG[0]) * share
        charged = np.interp(time, table.time, table.value)
        boron += step * ps.CHARGED_KG_S / water * (charged - boron)
    assert boron == pytest.approx(wanted[-1], abs=1.0)


def test_the_shutdown_load_ends_at_the_decay_heat() -> None:
    table = ps.shutdown_load(BASIS)
    assert (table.time[0], table.value[0]) == (0.0, 1.0)
    assert all(np.diff(table.time) > 0.0)
    assert min(table.value) > 0.0
    # Some 25 minutes after a shutdown, about 2 %, and the pumps' 0.4 %.
    assert table.value[-1] == pytest.approx(0.024, abs=0.003)


def test_a_failed_run_is_named_in_the_report() -> None:
    rows = [ps.about("load", "delay (s)", 9.0, 5.0)]
    text = ps.report(rows, {"load": ps.RunState(""), "rise": ps.RunState("exit status 3: full")})
    assert "| load | delay (s) | 9 | 5 | 3.5 to 6.5 | FAIL |" in text
    assert "| rise | exit status 3: full |" in text


def test_every_scenario_is_judged() -> None:
    assert set(ps.JUDGES) == set(ps.SCENARIOS)
